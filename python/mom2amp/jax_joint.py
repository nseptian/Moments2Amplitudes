"""
Exact vectorized GPU/JAX evaluator & optimizer for Joint Multi-t-bin K-matrix/P-vector fits.

Supports:
  - Loading exact acceptance-corrected unnormalized moments & covariances from
    BruFit MCMCTree ROOT files (matching ``include/MomentHelper.h`` and ``src/Chi2Engine.cpp``).
  - Exact BruFit ``PhotoTwoSpin0Amps`` bilinear moment tensor (H_0, H_1, H_2 for L<=4).
  - Direct vectorized ``K``-matrix / ``P``-vector evaluation (NumPy or JAX ``jnp``) with
    no SymPy expression blowup, plus exact ``float64`` parity verification.
  - Pure gradient-free GPU optimization (``evosax`` DE / Sep-CMA-ES / block-wise DE)
    and optional autodiff comparison (``jax.value_and_grad`` + ``optax.adam``/``lbfgs``).
"""

from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import symbolic as _sym
from .config import load_config


# Canonical 18 partial-wave amplitudes for Lmax=2, Mmax=2, Nrefl=2
# Matches BruFit ConfigureAmpsNoValues(2, 2, 2)
AMP_ORDER: List[Tuple[str, int, int]] = [
    (refl, ell, m)
    for refl in ("a", "b")
    for ell in (0, 1, 2)
    for m in range(-ell, ell + 1)
]
AMP_INDEX: Dict[Tuple[str, int, int], int] = {k: i for i, k in enumerate(AMP_ORDER)}


def parse_brufit_moments_file(path: str | Path) -> Tuple[List[str], np.ndarray]:
    """
    Parse BruFit ``H_a_L_M ||| expr`` dump into:
      - ``moment_names``: list of moment names (excluding H_3_* not in MCMCTree)
      - ``C``: real array of shape ``(n_moments, 18, 18)`` (symmetric in i, j) such that
            ``H[k] = sum_{i,j} C[k, i, j] * Re(A[i] * conj(A[j]))``
    """
    txt = Path(path).read_text().splitlines()
    moment_names: List[str] = []
    mats: List[np.ndarray] = []

    term_re_sq = re.compile(
        r"([+-]?\d*\.?\d+(?:[eE][+-]?\d+)?)(?:\*([+-]?\d*\.?\d+(?:[eE][+-]?\d+)?))?"
        r"\*\(([ab])_(\d+)_(-?\d+)\*([ab])_(\d+)_(-?\d+)\)"
    )
    term_re_cos = re.compile(
        r"([+-]?\d*\.?\d+(?:[eE][+-]?\d+)?)"
        r"\*\(TMath::Abs\(([ab])_(\d+)_(-?\d+)\)\*TMath::Abs\(([ab])_(\d+)_(-?\d+)\)"
        r"\*cos\(([ab]phi_\d+_-?\d+-[ab]phi_\d+_-?\d+)\)\)"
    )

    for line in txt:
        line = line.strip()
        if not line or "|||" not in line:
            continue
        name, expr = [p.strip() for p in line.split("|||", 1)]
        if name.startswith("H_3_"):
            continue
        mat = np.zeros((len(AMP_ORDER), len(AMP_ORDER)), dtype=np.float64)
        # Normalize "+-" -> "-" for clean parsing
        norm_expr = expr.replace("+-", "+-").replace("--", "+")
        matched_spans: List[Tuple[int, int]] = []

        for m in term_re_cos.finditer(norm_expr):
            coeff = float(m.group(1))
            i = AMP_INDEX[(m.group(2), int(m.group(3)), int(m.group(4)))]
            j = AMP_INDEX[(m.group(5), int(m.group(6)), int(m.group(7)))]
            mat[i, j] += 0.5 * coeff
            mat[j, i] += 0.5 * coeff
            matched_spans.append(m.span())

        for m in term_re_sq.finditer(norm_expr):
            c1 = float(m.group(1))
            c2 = float(m.group(2)) if m.group(2) is not None else 1.0
            coeff = c1 * c2
            i = AMP_INDEX[(m.group(3), int(m.group(4)), int(m.group(5)))]
            j = AMP_INDEX[(m.group(6), int(m.group(7)), int(m.group(8)))]
            mat[i, j] += 0.5 * coeff
            mat[j, i] += 0.5 * coeff
            matched_spans.append(m.span())

        if not matched_spans:
            raise ValueError(f"Failed to parse any terms for moment {name}: {expr[:120]}")

        moment_names.append(name)
        mats.append(mat)

    return moment_names, np.stack(mats, axis=0)


def load_joint_dataset_cache(
    config_path: str | Path,
    brufit_moments_path: str | Path,
    cache_path: Optional[str | Path] = None,
) -> Dict[str, np.ndarray]:
    """
    Load all t-bins / mass-bins from ROOT files into packed float64 numpy arrays
    matching ``include/MomentHelper.h`` and ``src/Chi2Engine.cpp`` exactly.
    """
    if cache_path and Path(cache_path).is_file():
        data = np.load(cache_path, allow_pickle=True)
        return {k: data[k] for k in data.files}

    import uproot

    cfg = load_config(config_path)
    moment_names, C = parse_brufit_moments_file(brufit_moments_path)
    n_mom = len(moment_names)
    tbins = list(cfg.dataset.t_bins)
    mass_bins: List[float] = []
    cur = cfg.dataset.mass_bins.min
    while cur <= cfg.dataset.mass_bins.max + 1e-6:
        mass_bins.append(round(cur, 4))
        cur += cfg.dataset.mass_bins.step
    masses = np.asarray(mass_bins, dtype=np.float64)
    n_t = len(tbins)
    n_m = len(masses)

    H_data = np.zeros((n_t, n_m, n_mom), dtype=np.float64)
    W_inv = np.zeros((n_t, n_m, n_mom, n_mom), dtype=np.float64)
    L_chol = np.zeros((n_t, n_m, n_mom, n_mom), dtype=np.float64)

    base_dir = Path(str(cfg.dataset.moments_dir))
    res_fname = cfg.dataset.results_filename
    bin_prefix = cfg.dataset.bin_prefix
    var_bin_prefix = cfg.dataset.var_bin_prefix
    use_cov = bool(cfg.dataset.use_covariance)

    for ti, tb in enumerate(tbins):
        tb_dir = base_dir / tb
        for mi, mval in enumerate(masses):
            m_dir = tb_dir / f"{bin_prefix}{mval:.6f}_{var_bin_prefix}"
            cs_path = m_dir / "ResultsCrossSection.root"
            mom_path = m_dir / res_fname
            if not cs_path.is_file() or not mom_path.is_file():
                raise FileNotFoundError(f"Missing ROOT file(s) in {m_dir}")

            with uproot.open(cs_path) as uf:
                acc = float(uf["CrossSection"]["Acceptance"].array(library="np")[0])
            if not np.isfinite(acc) or acc <= 0.0:
                raise ValueError(f"Invalid acceptance={acc} in {cs_path}")

            with uproot.open(mom_path) as uf:
                tree = uf["MCMCTree"]
                yld = tree["Yld_Moments"].array(library="np").astype(np.float64)
                if "weight" in tree:
                    w = tree["weight"].array(library="np").astype(np.float64)
                else:
                    w = np.ones_like(yld)
                sum_w = float(np.sum(w))
                sum_w2 = float(np.sum(w * w))
                if sum_w <= 0.0:
                    sum_w = float(len(w))
                denom = sum_w - (sum_w2 / sum_w)
                if denom <= 0.0:
                    denom = (sum_w - 1.0) if sum_w > 1.0 else 1.0

                samples = np.empty((n_mom, len(yld)), dtype=np.float64)
                for k, mn in enumerate(moment_names):
                    if mn == "H_0_0_0":
                        samples[k] = (2.0 * yld) / acc
                    else:
                        vals = tree[mn].array(library="np").astype(np.float64)
                        samples[k] = (yld * vals) / acc

                means = (samples @ w) / sum_w
                H_data[ti, mi] = means

                if use_cov:
                    diff = samples - means[:, None]
                    V = (diff * w[None, :]) @ diff.T / denom
                    V = 0.5 * (V + V.T)
                    try:
                        det = np.linalg.det(V)
                        invV = np.linalg.inv(V)
                        if not (np.all(np.isfinite(invV)) and det != 0.0 and np.isfinite(det)):
                            raise np.linalg.LinAlgError("Singular covariance")
                    except np.linalg.LinAlgError:
                        diag = np.diag(V)
                        diag = np.where(diag > 0.0, diag, 1.0)
                        invV = np.diag(1.0 / diag)
                    invV = 0.5 * (invV + invV.T)
                else:
                    diff = samples - means[:, None]
                    var = np.sum((diff * diff) * w[None, :], axis=1) / sum_w
                    var = np.where(var > 0.0, var, 1.0)
                    invV = np.diag(1.0 / var)

                W_inv[ti, mi] = invV
                try:
                    # W = L @ L.T  ->  r = L.T @ d  =>  ||r||^2 = d.T @ W @ d
                    L_chol[ti, mi] = np.linalg.cholesky(invV)
                except np.linalg.LinAlgError:
                    evals, evecs = np.linalg.eigh(invV)
                    evals = np.maximum(evals, 0.0)
                    L_chol[ti, mi] = evecs * np.sqrt(evals)[None, :]

    # Store only upper-triangular packed indices? 40x18x18 is tiny (~100 KB).
    out = {
        "tbins": np.asarray(tbins),
        "masses": masses,
        "moment_names": np.asarray(moment_names),
        "C": C,
        "H_data": H_data,
        "W_inv": W_inv,
        "L_chol": L_chol,
    }
    if cache_path:
        Path(cache_path).parent.mkdir(parents=True, exist_ok=True)
        np.savez(cache_path, **out)
    return out


# ---------------------------------------------------------------------------
# Pure NumPy / JAX K-matrix + P-vector evaluator (matches Joint S2 exactly)
# ---------------------------------------------------------------------------

MASS_ETA = _sym.MASS_ETA
MASS_PI0 = _sym.MASS_PI0
MASS_KP = _sym.MASS_K_PLUS
MASS_ETAP = _sym.MASS_ETA_PRIME
MESON_R = 5.0677


def _cm_sigma_np(s_c: np.ndarray, m1: float, m2: float) -> np.ndarray:
    s_plus = (m1 + m2) ** 2
    s_minus = (m1 - m2) ** 2
    rho = np.sqrt((1.0 - s_plus / s_c) * (1.0 - s_minus / s_c))
    xi = 1.0 - (m1 * m1 + m2 * m2) / s_c
    sig = rho * np.log((rho - xi) / (rho + xi)) / np.pi
    if abs(m1 - m2) > 1e-12:
        diff = xi * ((m2 - m1) / (m1 + m2)) * np.log(m2 / m1) / np.pi
        xi_thr = 1.0 - (m1 * m1 + m2 * m2) / s_plus
        sub_thr = xi_thr * ((m2 - m1) / (m1 + m2)) * np.log(m2 / m1) / np.pi
        sig = sig + diff - sub_thr
    return sig


def _rho_np(s_c: np.ndarray, m1: float, m2: float) -> np.ndarray:
    return np.sqrt((1.0 - ((m1 + m2) ** 2) / s_c) * (1.0 - ((m1 - m2) ** 2) / s_c))


def _barrier_np(s_c: np.ndarray, m1: float, m2: float, ell: int, r: float = MESON_R) -> np.ndarray:
    if ell == 0:
        return np.ones_like(s_c)
    s_plus = (m1 + m2) ** 2
    s_minus = (m1 - m2) ** 2
    q2 = (s_c - s_plus) * (s_c - s_minus) / (4.0 * s_c)
    z2 = q2 * (r * r)
    if ell == 1:
        # Normalized so B_1^2(inf) = 1: z^2 / (1 + z^2)
        return np.sqrt(z2 / (1.0 + z2))
    if ell == 2:
        # Normalized so B_2^2(inf) = 1: z^4 / (9 + 3 z^2 + z^4)
        return np.sqrt((z2 * z2) / (9.0 + 3.0 * z2 + z2 * z2))
    raise ValueError(f"Unsupported ell={ell}")


def _phasespace_sqrt_np(masses: np.ndarray, m1: float, m2: float) -> np.ndarray:
    s = masses * masses
    s_plus = (m1 + m2) ** 2
    s_minus = (m1 - m2) ** 2
    above = s > s_plus
    rho = np.zeros_like(masses, dtype=np.float64)
    k = np.sqrt(np.maximum((s - s_plus) * (s - s_minus), 0.0)) / (2.0 * masses)
    rho[above] = 2.0 * k[above] / masses[above]
    return np.sqrt(rho)


def build_joint_s2_param_spec(joint_root_path: str | Path) -> Dict[str, Any]:
    """
    Read exact global parameter registry from a ``JointResults_*.root`` file
    so the JAX/NumPy vector matches Minuit2 index-for-index.
    """
    import uproot

    with uproot.open(joint_root_path) as uf:
        pt = uf["joint_params"]
        names = [str(x) for x in pt["name"].array(library="np")]
        vals = pt["value"].array(library="np").astype(np.float64)
        is_shared = pt["is_shared"].array(library="np").astype(bool)
        is_fixed = pt["is_fixed"].array(library="np").astype(bool)
        ct = uf["joint_chi2"]
        ref_chi2 = {
            "total": float(ct["total_chi2"].array(library="np")[0]),
            "moments": float(ct["moments_chi2"].array(library="np")[0]),
            "penalty": float(ct["constraint_penalty"].array(library="np")[0]),
        }
        for k in ct.keys():
            if k.startswith("chi2_"):
                ref_chi2[k] = float(ct[k].array(library="np")[0])

    return {
        "names": names,
        "index": {n: i for i, n in enumerate(names)},
        "values": vals,
        "is_shared": is_shared,
        "is_fixed": is_fixed,
        "ref_chi2": ref_chi2,
    }


def eval_joint_s2_numpy(
    gpars: np.ndarray,
    data: Dict[str, np.ndarray],
    spec: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Exact float64 NumPy evaluation of Joint S2 chi2 (parity reference before GPU/JAX).
    """
    idx = spec["index"]
    tbins = [str(t) for t in data["tbins"]]
    masses = data["masses"].astype(np.float64)
    C = data["C"]
    H_data = data["H_data"]
    W_inv = data["W_inv"]

    n_t = len(tbins)
    n_m = len(masses)
    s_c = masses * masses + 1e-12j
    ps_sqrt = _phasespace_sqrt_np(masses, MASS_ETA, MASS_PI0)

    # Shared parameters
    m_a0 = gpars[idx["MD_shared_a0_980_Mass_a0_980"]]
    g_a0 = gpars[idx["MD_shared_a0_980_g_a0_980_etapi"]]
    m_pi1 = gpars[idx["MD_shared_pi1_1600_Mass_pi1_1600"]]
    g_pi1 = gpars[idx["MD_shared_pi1_1600_g_pi1_1600_etapi"]]
    m_a2_1 = gpars[idx["MD_shared_a2_1320_1700_Mass_a2_1320"]]
    g_a2_1 = gpars[idx["MD_shared_a2_1320_1700_g_a2_1320_etapi"]]
    m_a2_2 = gpars[idx["MD_shared_a2_1320_1700_Mass_a2_1700"]]
    g_a2_2 = gpars[idx["MD_shared_a2_1320_1700_g_a2_1700_etapi"]]

    # Precompute mass-dependent propagators & inverse [I - i*K*rho] matrices (n_m, 3, 3)
    # S-wave (L=0, Chew-Mandelstam, r_KK=0.892, r_etaprimepi=0.587)
    sig_s = np.stack([
        _cm_sigma_np(s_c, MASS_ETA, MASS_PI0),
        _cm_sigma_np(s_c, MASS_KP, MASS_KP),
        _cm_sigma_np(s_c, MASS_ETAP, MASS_PI0),
    ], axis=-1)  # (n_m, 3)
    g_s = np.array([g_a0, 0.892 * g_a0, 0.587 * g_a0], dtype=np.float64)
    denom_s = m_a0 * m_a0 - s_c  # (n_m,)
    K_s = (g_s[None, :, None] * g_s[None, None, :]) / denom_s[:, None, None]
    M_s = np.eye(3, dtype=np.complex128)[None, :, :] - K_s * sig_s[:, None, :]
    M_s_inv = np.linalg.inv(M_s)  # (n_m, 3, 3)
    s_thr_etapi = (MASS_ETA + MASS_PI0) ** 2
    sq_diff = np.sqrt(s_c - s_thr_etapi)
    sq_exp = np.sqrt(1.20 * 1.20 - s_thr_etapi)
    z_s = (sq_diff - sq_exp) / (sq_diff + sq_exp)  # (n_m,)

    # P-wave (L=1, plain i*rho, r_etaprimepi=1.60, channels=[etapi, etaprimepi])
    rho_p = np.stack([
        _rho_np(s_c, MASS_ETA, MASS_PI0),
        _rho_np(s_c, MASS_ETAP, MASS_PI0),
    ], axis=-1)
    B_p = np.stack([
        _barrier_np(s_c, MASS_ETA, MASS_PI0, 1),
        _barrier_np(s_c, MASS_ETAP, MASS_PI0, 1),
    ], axis=-1)
    g_p = np.array([g_pi1, 1.60 * g_pi1], dtype=np.float64)[None, :] * B_p
    denom_p = m_pi1 * m_pi1 - s_c
    K_p = (g_p[:, :, None] * g_p[:, None, :]) / denom_p[:, None, None]
    M_p = np.eye(2, dtype=np.complex128)[None, :, :] - 1j * K_p * rho_p[:, None, :]
    M_p_inv = np.linalg.inv(M_p)  # (n_m, 2, 2)

    # D-wave (L=2, 2 poles, plain i*rho, r_KK=0.724, r_etaprimepi=0.444)
    rho_d = np.stack([
        _rho_np(s_c, MASS_ETA, MASS_PI0),
        _rho_np(s_c, MASS_KP, MASS_KP),
        _rho_np(s_c, MASS_ETAP, MASS_PI0),
    ], axis=-1)
    B_d = np.stack([
        _barrier_np(s_c, MASS_ETA, MASS_PI0, 2),
        _barrier_np(s_c, MASS_KP, MASS_KP, 2),
        _barrier_np(s_c, MASS_ETAP, MASS_PI0, 2),
    ], axis=-1)
    g_d1 = np.array([g_a2_1, 0.724 * g_a2_1, 0.444 * g_a2_1], dtype=np.float64)[None, :] * B_d
    g_d2 = np.array([g_a2_2, 0.724 * g_a2_2, 0.444 * g_a2_2], dtype=np.float64)[None, :] * B_d
    d_d1 = m_a2_1 * m_a2_1 - s_c
    d_d2 = m_a2_2 * m_a2_2 - s_c
    K_d = (
        (g_d1[:, :, None] * g_d1[:, None, :]) / d_d1[:, None, None]
        + (g_d2[:, :, None] * g_d2[:, None, :]) / d_d2[:, None, None]
    )
    M_d = np.eye(3, dtype=np.complex128)[None, :, :] - 1j * K_d * rho_d[:, None, :]
    M_d_inv = np.linalg.inv(M_d)  # (n_m, 3, 3)

    chi2_by_t = {}
    total_mom = 0.0
    for ti, tb in enumerate(tbins):
        A = np.zeros((n_m, len(AMP_ORDER)), dtype=np.complex128)
        for refl in ("a", "b"):
            # S-wave (0, 0)
            gp_s = gpars[idx[f"{tb}::MD_shared{refl}_a0_980_globalphase"]]
            b_s = gpars[idx[f"{tb}::MD_{refl}_0_0_a0_980_beta_a0_980"]]
            ph_s = gpars[idx[f"{tb}::MD_{refl}_0_0_a0_980_phase"]]
            c0 = gpars[idx[f"{tb}::MD_{refl}_0_0_a0_980_re_0"]] + 1j * gpars[idx[f"{tb}::MD_{refl}_0_0_a0_980_im_0"]]
            c1 = gpars[idx[f"{tb}::MD_{refl}_0_0_a0_980_re_1"]] + 1j * gpars[idx[f"{tb}::MD_{refl}_0_0_a0_980_im_1"]]
            c2 = gpars[idx[f"{tb}::MD_{refl}_0_0_a0_980_re_2"]] + 1j * gpars[idx[f"{tb}::MD_{refl}_0_0_a0_980_im_2"]]
            P_s = (b_s * g_s[None, :]) / denom_s[:, None]
            P_s[:, 0] += c0 + c1 * z_s + c2 * (z_s * z_s)
            F_s0 = np.einsum("mj,mj->m", M_s_inv[:, 0, :], P_s)
            A[:, AMP_INDEX[(refl, 0, 0)]] = ps_sqrt * F_s0 * np.exp(1j * (ph_s + gp_s))

            # P-wave (1, m)
            gp_p = gpars[idx[f"{tb}::MD_shared{refl}_pi1_1600_globalphase"]]
            for m in (-1, 0, 1):
                b_p = gpars[idx[f"{tb}::MD_{refl}_1_{m}_pi1_1600_beta_pi1_1600"]]
                ph_p = gpars[idx[f"{tb}::MD_{refl}_1_{m}_pi1_1600_phase"]]
                P_p = (b_p * g_p) / denom_p[:, None]
                F_p0 = np.einsum("mj,mj->m", M_p_inv[:, 0, :], P_p)
                A[:, AMP_INDEX[(refl, 1, m)]] = ps_sqrt * F_p0 * np.exp(1j * (ph_p + gp_p))

            # D-wave (2, m)
            gp_d = gpars[idx[f"{tb}::MD_shared{refl}_a2_1320_1700_globalphase"]]
            for m in (-2, -1, 0, 1, 2):
                b1 = gpars[idx[f"{tb}::MD_{refl}_2_{m}_a2_1320_1700_beta_a2_1320"]]
                b2 = gpars[idx[f"{tb}::MD_{refl}_2_{m}_a2_1320_1700_beta_a2_1700"]]
                ph2 = gpars[idx[f"{tb}::MD_{refl}_2_{m}_a2_1320_1700_phase_a2_1700"]]
                c0_d = (
                    gpars[idx[f"{tb}::MD_{refl}_2_{m}_a2_1320_1700_re_0"]]
                    + 1j * gpars[idx[f"{tb}::MD_{refl}_2_{m}_a2_1320_1700_im_0"]]
                )
                P_d = (b1 * g_d1) / d_d1[:, None] + (b2 * np.exp(1j * gp_d) * g_d2) / d_d2[:, None]
                P_d[:, 0] += c0_d * B_d[:, 0]
                F_d0 = np.einsum("mj,mj->m", M_d_inv[:, 0, :], P_d)
                A[:, AMP_INDEX[(refl, 2, m)]] = ps_sqrt * F_d0

        # Bilinear moments: H[m, k] = sum_{i,j} C[k,i,j] * Re(A[m,i]*conj(A[m,j]))
        re_A = A.real
        im_A = A.imag
        RR = re_A[:, :, None] * re_A[:, None, :] + im_A[:, :, None] * im_A[:, None, :]
        H_mod = np.einsum("kij,mij->mk", C, RR)
        delta = H_mod - H_data[ti]
        c_t = float(np.einsum("mi,mij,mj->", delta, W_inv[ti], delta))
        chi2_by_t[tb] = c_t
        total_mom += c_t

    # Exact Gaussian constraints from Joint S2 YAML
    priors = [
        ("MD_shared_a0_980_Mass_a0_980", 0.923, 0.010),
        ("MD_shared_a0_980_g_a0_980_etapi", 0.341, 0.025),
        ("MD_shared_pi1_1600_Mass_pi1_1600", 1.661, 0.020),
        ("MD_shared_pi1_1600_g_pi1_1600_etapi", 0.431, 0.015),
        ("MD_shared_a2_1320_1700_g_a2_1320_etapi", 0.199, 0.050),
        ("MD_shared_a2_1320_1700_Mass_a2_1700", 1.706, 0.012),
        ("MD_shared_a2_1320_1700_g_a2_1700_etapi", 0.756, 0.040),
    ]
    pen = 0.0
    for pname, mu, sig in priors:
        d = gpars[idx[pname]] - mu
        pen += (d / sig) ** 2

    return {
        "total": total_mom + pen,
        "moments": total_mom,
        "penalty": pen,
        "by_tbin": chi2_by_t,
    }


# ---------------------------------------------------------------------------
# Pure-GPU 3-stage Joint S2 solver (zero Minuit2!) + JointResults ROOT export
# ---------------------------------------------------------------------------

SHARED_NAMES_S2 = [
    "MD_shared_a0_980_Mass_a0_980",
    "MD_shared_a0_980_g_a0_980_etapi",
    "MD_shared_pi1_1600_Mass_pi1_1600",
    "MD_shared_pi1_1600_g_pi1_1600_etapi",
    "MD_shared_a2_1320_1700_Mass_a2_1320",
    "MD_shared_a2_1320_1700_g_a2_1320_etapi",
    "MD_shared_a2_1320_1700_Mass_a2_1700",
    "MD_shared_a2_1320_1700_g_a2_1700_etapi",
]
SHARED_LO_S2 = np.array([0.80, 0.15, 1.50, 0.25, 1.20, 0.05, 1.55, 0.30], dtype=np.float64)
SHARED_HI_S2 = np.array([0.99, 0.70, 1.80, 1.20, 1.45, 2.00, 1.85, 1.50], dtype=np.float64)
PRIORS_IDX_S2 = np.array([0, 1, 2, 3, 5, 6, 7], dtype=np.int32)
PRIORS_MU_S2 = np.array([0.923, 0.341, 1.661, 0.431, 0.199, 1.706, 0.756], dtype=np.float64)
PRIORS_INV_SIG2_S2 = np.array(
    [1 / 0.010**2, 1 / 0.025**2, 1 / 0.020**2, 1 / 0.015**2, 1 / 0.050**2, 1 / 0.012**2, 1 / 0.040**2],
    dtype=np.float64,
)


def build_joint_s2_free_layout(spec: Dict[str, Any]) -> Tuple[List[str], np.ndarray, np.ndarray]:
    """Return ``(free_names, ref_vec, scales)`` for the 338 free Joint S2 parameters."""
    idx = spec["index"]
    tbins = ["t010020", "t020032", "t032050", "t050075", "t075100"]
    names = list(SHARED_NAMES_S2)
    scales = [0.05, 0.1, 0.05, 0.1, 0.05, 0.1, 0.05, 0.1]
    for tb in tbins:
        for refl in ("a", "b"):
            for suff, sc in (
                ("beta_a0_980", 50.0), ("re_0", 100.0), ("im_0", 100.0),
                ("re_1", 300.0), ("im_1", 300.0), ("re_2", 500.0), ("im_2", 500.0),
            ):
                names.append(f"{tb}::MD_{refl}_0_0_a0_980_{suff}")
                scales.append(sc)
            names.append(f"{tb}::MD_shared{refl}_a0_980_globalphase")
            scales.append(np.pi)
        for refl in ("a", "b"):
            for m in (-1, 0, 1):
                names.append(f"{tb}::MD_{refl}_1_{m}_pi1_1600_beta_pi1_1600")
                scales.append(40.0)
            names.append(f"{tb}::MD_shared{refl}_pi1_1600_globalphase")
            scales.append(np.pi)
        for refl in ("a", "b"):
            for m in (-2, -1, 0, 1, 2):
                for suff, sc in (
                    ("beta_a2_1320", 40.0), ("beta_a2_1700", 40.0),
                    ("re_0", 20.0), ("im_0", 20.0),
                ):
                    names.append(f"{tb}::MD_{refl}_2_{m}_a2_1320_1700_{suff}")
                    scales.append(sc)
            names.append(f"{tb}::MD_shared{refl}_a2_1320_1700_globalphase")
            scales.append(np.pi)
    ref_vec = np.array([spec["values"][idx[n]] for n in names], dtype=np.float64)
    return names, ref_vec, np.array(scales, dtype=np.float64)


def write_joint_results_root(
    out_path: str | Path,
    spec: Dict[str, Any],
    global_values: np.ndarray,
    global_errors: np.ndarray,
    chi2_breakdown: Dict[str, Any],
    *,
    edm: float,
    status: int,
    is_valid: bool,
    at_limit: bool,
    param_at_limit: np.ndarray,
    seed: int = 0,
) -> Path:
    """Write a standard ``JointResults_*.root`` readable by ``export_joint.py`` and ``mom2amp plot``."""
    import uproot

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    chi2_dict = {
        "seed": np.array([seed], dtype=np.int32),
        "total_chi2": np.array([chi2_breakdown["total"]], dtype=np.float64),
        "moments_chi2": np.array([chi2_breakdown["moments"]], dtype=np.float64),
        "constraint_penalty": np.array([chi2_breakdown["penalty"]], dtype=np.float64),
        "edm": np.array([edm], dtype=np.float64),
        "status": np.array([status], dtype=np.int32),
        "is_valid": np.array([1 if is_valid else 0], dtype=np.int32),
        "at_limit": np.array([1 if at_limit else 0], dtype=np.int32),
    }
    for tb, val in chi2_breakdown["by_tbin"].items():
        chi2_dict[f"chi2_{tb}"] = np.array([val], dtype=np.float64)

    params_dict = {
        "name": list(spec["names"]),
        "value": np.asarray(global_values, dtype=np.float64),
        "error": np.asarray(global_errors, dtype=np.float64),
        "is_shared": np.asarray(spec["is_shared"], dtype=bool),
        "is_fixed": np.asarray(spec["is_fixed"], dtype=bool),
        "at_limit": np.asarray(param_at_limit, dtype=bool),
    }

    with uproot.recreate(out_path) as rf:
        rf["joint_params"] = params_dict
        rf["joint_chi2"] = chi2_dict
    return out_path


def default_brufit_moments_path() -> Path:
    """Return the bundled ConfigureAmpsNoValues(2,2,2) moment equation table."""
    return Path(__file__).resolve().parent / "data" / "brufit_moments_L2_M2_R2.txt"


def build_joint_s2_param_spec_from_yaml(config_path: str | Path) -> Dict[str, Any]:
    """
    Build the exact 428-parameter Joint S2 global registry directly from YAML
    (no reference ``JointResults_*.root`` required).
    """
    cfg = load_config(config_path)
    waves_by_l = {w.l: [r.name for r in w.resonances] for w in cfg.waves}
    if waves_by_l != {0: ["a0_980"], 1: ["pi1_1600"], 2: ["a2_1320", "a2_1700"]}:
        raise ValueError(
            f"jax_joint currently supports S2 a0_980 + pi1_1600 + a2_1320/a2_1700 only; got waves={waves_by_l}"
        )
    res_map = {(w.l, r.name): r for w in cfg.waves for r in w.resonances}
    tbins = list(cfg.dataset.get_t_bins())

    names: List[str] = list(SHARED_NAMES_S2)
    vals: List[float] = [
        float(res_map[(0, "a0_980")].mass),
        float(res_map[(0, "a0_980")].g_etapi),
        float(res_map[(1, "pi1_1600")].mass),
        float(res_map[(1, "pi1_1600")].g_etapi),
        float(res_map[(2, "a2_1320")].mass),
        float(res_map[(2, "a2_1320")].g_etapi),
        float(res_map[(2, "a2_1700")].mass),
        float(res_map[(2, "a2_1700")].g_etapi),
    ]
    is_shared: List[bool] = [True] * 8
    is_fixed: List[bool] = [False] * 8

    for tb in tbins:
        for refl in ("a", "b"):
            for suff in ("beta_a0_980", "re_0", "im_0", "re_1", "im_1", "re_2", "im_2"):
                names.append(f"{tb}::MD_{refl}_0_0_a0_980_{suff}")
                vals.append(0.0); is_shared.append(False); is_fixed.append(False)
            names.append(f"{tb}::MD_{refl}_0_0_a0_980_phase")
            vals.append(0.0); is_shared.append(False); is_fixed.append(True)
        for refl in ("a", "b"):
            for m in (-1, 0, 1):
                names.append(f"{tb}::MD_{refl}_1_{m}_pi1_1600_beta_pi1_1600")
                vals.append(0.0); is_shared.append(False); is_fixed.append(False)
                names.append(f"{tb}::MD_{refl}_1_{m}_pi1_1600_phase")
                vals.append(0.0); is_shared.append(False); is_fixed.append(True)
        for refl in ("a", "b"):
            for m in (-2, -1, 0, 1, 2):
                for suff in ("beta_a2_1320", "beta_a2_1700", "re_0", "im_0"):
                    names.append(f"{tb}::MD_{refl}_2_{m}_a2_1320_1700_{suff}")
                    vals.append(0.0); is_shared.append(False); is_fixed.append(False)
                names.append(f"{tb}::MD_{refl}_2_{m}_a2_1320_1700_phase_a2_1700")
                vals.append(0.0); is_shared.append(False); is_fixed.append(True)
        for refl in ("a", "b"):
            names.append(f"{tb}::MD_shared{refl}_a0_980_globalphase")
            vals.append(0.0); is_shared.append(False); is_fixed.append(False)
        for refl in ("a", "b"):
            names.append(f"{tb}::MD_shared{refl}_pi1_1600_globalphase")
            vals.append(0.0); is_shared.append(False); is_fixed.append(False)
        for refl in ("a", "b"):
            names.append(f"{tb}::MD_shared{refl}_a2_1320_1700_globalphase")
            vals.append(0.0); is_shared.append(False); is_fixed.append(False)

    return {
        "names": names,
        "index": {n: i for i, n in enumerate(names)},
        "values": np.asarray(vals, dtype=np.float64),
        "is_shared": np.asarray(is_shared, dtype=bool),
        "is_fixed": np.asarray(is_fixed, dtype=bool),
        "ref_chi2": {},
    }


def _select_diverse_basins(
    u_all: np.ndarray,
    v_all: np.ndarray,
    n_shared: int,
    k_max: int = 5,
    min_shared_dist: float = 0.25,
) -> List[int]:
    """
    Pick up to ``k_max`` lowest-chi2 Stage 1b candidates that are separated in
    normalized shared-parameter space (fallback: fill remaining slots by chi2 rank).
    """
    order = np.argsort(np.where(np.isfinite(v_all), v_all, 1e18))
    selected: List[int] = []
    for idx_i in order:
        if len(selected) >= k_max:
            break
        i = int(idx_i)
        if not np.isfinite(v_all[i]) or v_all[i] >= 1e17:
            break
        if all(float(np.linalg.norm(u_all[i, :n_shared] - u_all[j, :n_shared])) >= min_shared_dist for j in selected):
            selected.append(i)
    for idx_i in order:
        if len(selected) >= k_max:
            break
        i = int(idx_i)
        if i not in selected and np.isfinite(v_all[i]) and v_all[i] < 1e17:
            selected.append(i)
    return selected or [int(order[0])]


def _print_basin_table(title: str, basins: Sequence[Dict[str, Any]], best_idx: int, plateau_tol: float = 0.5) -> None:
    """Print ranked summary of polished candidate basins and plateau replication count."""
    best = basins[best_idx]
    best_chi2 = best["total"]
    n_rep = sum(1 for b in basins if b["is_valid"] and abs(b["total"] - best_chi2) <= plateau_tol)
    print(f"\n=== {title} (plateau within Δχ²≤{plateau_tol}: {n_rep}/{len(basins)}) ===", flush=True)
    for r, b in enumerate(basins):
        tag = "BEST" if r == best_idx else ("OK" if b["is_valid"] else ("LIMIT" if b["at_limit"] else "CHECK"))
        print(
            f"  Basin {r+1:2d} | chi2={b['total']:10.4f} (Δ={b['total']-best_chi2:+7.2f}) | "
            f"mom={b['moments']:9.2f} pen={b['penalty']:6.2f} | EDM={b['edm']:.1e} | "
            f"posdef={int(b['posdef'])} | {tag}",
            flush=True,
        )


def run_gpu_joint_s2(
    config_path: str | Path,
    brufit_moments_path: Optional[str | Path] = None,
    *,
    ref_root_path: Optional[str | Path] = None,
    out_root_path: Optional[str | Path] = None,
    cache_path: Optional[str | Path] = None,
    seeds_per_gpu: int = 1024,
    n_adam: int = 2000,
    lbfgs_top_per_gpu: int = 64,
    n_lbfgs_stage2: int = 1000,
    recomb_batch: int = 2048,
    recomb_adam: int = 1000,
    recomb_lbfgs: int = 400,
    n_recomb_basins: int = 5,
    plateau_delta_chi2: float = 0.5,
    rng_seed: int = 20261231,
) -> Dict[str, Any]:
    """
    3-stage 100%-GPU Joint S2 solver (zero Minuit2):
      1. Multi-GPU ``Adam`` (`float32`) → ``L-BFGS`` (`float64`) global basin search
      2. Per-t-bin independent recombination (escapes combinatorial local minima)
      3. Joint ``L-BFGS`` + Damped Newton with exact analytical ``jax.hessian`` (`float64`),
         computing exact Hesse covariance errors ``sqrt(2 * diag(H^{-1}))`` and EDM,
         and exporting ``JointResults_*.root``.
    """
    import time
    import jax
    import jax.numpy as jnp
    import optax
    from common.ui import GPUStageProgress, print_gpu_summary_table, print_header

    jax.config.update("jax_enable_x64", True)
    devs = jax.devices()
    n_dev = len(devs)

    cfg_hdr = load_config(config_path)
    if brufit_moments_path is None:
        brufit_moments_path = default_brufit_moments_path()
    if out_root_path is None:
        out_root_path = Path(cfg_hdr.multi_start.output_dir or f"logs_joint_{cfg_hdr.project.name}") / "fit" / "starts" / "JointResults_jax_best.root"
    if cache_path is None:
        out_p_tmp = Path(out_root_path)
        cache_path = out_p_tmp.parent.parent / ".jax_joint_cache.npz"

    data = load_joint_dataset_cache(config_path, brufit_moments_path, cache_path=cache_path)
    spec = build_joint_s2_param_spec(ref_root_path) if ref_root_path else build_joint_s2_param_spec_from_yaml(config_path)
    names, _, scales = build_joint_s2_free_layout(spec)
    D = len(names)
    tbins = [str(t) for t in data["tbins"]]
    print_header(
        "Moments2Amplitudes Joint Multi-t Fit (JAX GPU)",
        subtitle="\n".join([
            f"Project:       {cfg_hdr.project.name}",
            f"Input Data:    {cfg_hdr.dataset.moments_dir}",
            f"Output ROOT:   {out_root_path}",
            f"t-Bins ({len(tbins)}):    {', '.join(tbins)} (shared Mass_* & g_*)",
            f"Params:        {D} free (8 shared + {len(tbins)}x66 local)",
            f"Execution:     {n_dev} GPU(s) | {n_dev * seeds_per_gpu} Adam f32 -> {n_dev * lbfgs_top_per_gpu} L-BFGS f64 -> Newton",
            "Partial Waves:",
            *[f"  L={w.l} ({w.name}): {w.formula}" for w in cfg_hdr.waves],
        ]),
        style="blue",
    )

    masses_np = data["masses"].astype(np.float64)
    s_np = masses_np * masses_np
    sp_e = (MASS_ETA + MASS_PI0) ** 2
    sm_e = (MASS_ETA - MASS_PI0) ** 2
    rho_real = np.where(s_np > sp_e, np.sqrt(np.maximum((s_np - sp_e) * (s_np - sm_e), 0.0)) / s_np, 0.0)
    ps_sqrt_np = np.sqrt(rho_real)

    def _make_full_chi2(dtype, eps_imag: float):
        cdtype = jnp.complex128 if dtype == jnp.float64 else jnp.complex64
        s_c_np = s_np + 1j * eps_imag
        ps_sqrt = jnp.asarray(ps_sqrt_np, dtype=dtype)
        s_c = jnp.asarray(s_c_np, dtype=cdtype)
        sig_s = jnp.asarray(np.stack([
            _cm_sigma_np(s_c_np, MASS_ETA, MASS_PI0),
            _cm_sigma_np(s_c_np, MASS_KP, MASS_KP),
            _cm_sigma_np(s_c_np, MASS_ETAP, MASS_PI0),
        ], axis=-1), dtype=cdtype)
        rho_p = jnp.asarray(np.stack([_rho_np(s_c_np, MASS_ETA, MASS_PI0), _rho_np(s_c_np, MASS_ETAP, MASS_PI0)], axis=-1), dtype=cdtype)
        B_p = jnp.asarray(np.stack([_barrier_np(s_c_np, MASS_ETA, MASS_PI0, 1), _barrier_np(s_c_np, MASS_ETAP, MASS_PI0, 1)], axis=-1), dtype=cdtype)
        rho_d = jnp.asarray(np.stack([_rho_np(s_c_np, MASS_ETA, MASS_PI0), _rho_np(s_c_np, MASS_KP, MASS_KP), _rho_np(s_c_np, MASS_ETAP, MASS_PI0)], axis=-1), dtype=cdtype)
        B_d = jnp.asarray(np.stack([_barrier_np(s_c_np, MASS_ETA, MASS_PI0, 2), _barrier_np(s_c_np, MASS_KP, MASS_KP, 2), _barrier_np(s_c_np, MASS_ETAP, MASS_PI0, 2)], axis=-1), dtype=cdtype)
        sq_diff, sq_exp = np.sqrt(s_c_np - sp_e), np.sqrt(1.44 - sp_e)
        z_s = jnp.asarray((sq_diff - sq_exp) / (sq_diff + sq_exp), dtype=cdtype)
        z_s2 = z_s * z_s
        C = jnp.asarray(data["C"], dtype=dtype)
        H_data = jnp.asarray(data["H_data"], dtype=dtype)
        W_inv = jnp.asarray(data["W_inv"], dtype=dtype)
        I3, I2 = jnp.eye(3, dtype=cdtype), jnp.eye(2, dtype=cdtype)
        r_s = jnp.asarray([1.0, 0.892, 0.587], dtype=dtype)
        r_p = jnp.asarray([1.0, 1.60], dtype=dtype)
        r_d = jnp.asarray([1.0, 0.724, 0.444], dtype=dtype)
        p_idx = jnp.asarray(PRIORS_IDX_S2)
        p_mu = jnp.asarray(PRIORS_MU_S2, dtype=dtype)
        p_is2 = jnp.asarray(PRIORS_INV_SIG2_S2, dtype=dtype)

        def chi2_fn(x):
            sh, loc = x[:8], x[8:].reshape(5, 66)
            m_a0, g_a0, m_pi1, g_pi1, m_a2_1, g_a2_1, m_a2_2, g_a2_2 = sh
            g_s = g_a0 * r_s
            denom_s = m_a0 * m_a0 - s_c
            K_s = (g_s[None, :, None] * g_s[None, None, :]) / denom_s[:, None, None]
            M_s_inv0 = jnp.linalg.inv(I3[None] - K_s * sig_s[:, None, :])[:, 0, :]

            g_p = (g_pi1 * r_p)[None, :] * B_p
            denom_p = m_pi1 * m_pi1 - s_c
            K_p = (g_p[:, :, None] * g_p[:, None, :]) / denom_p[:, None, None]
            M_p_inv0 = jnp.linalg.inv(I2[None] - 1j * K_p * rho_p[:, None, :])[:, 0, :]

            g_d1 = (g_a2_1 * r_d)[None, :] * B_d
            g_d2 = (g_a2_2 * r_d)[None, :] * B_d
            d_d1, d_d2 = m_a2_1 * m_a2_1 - s_c, m_a2_2 * m_a2_2 - s_c
            K_d = (g_d1[:, :, None] * g_d1[:, None, :]) / d_d1[:, None, None] + (g_d2[:, :, None] * g_d2[:, None, :]) / d_d2[:, None, None]
            M_d_inv0 = jnp.linalg.inv(I3[None] - 1j * K_d * rho_d[:, None, :])[:, 0, :]

            s_loc = loc[:, :16].reshape(5, 2, 8)
            p_loc = loc[:, 16:24].reshape(5, 2, 4)
            d_loc = loc[:, 24:66].reshape(5, 2, 21)

            P_s = (s_loc[:, :, 0:1, None] * g_s[None, None, None, :]) / denom_s[None, None, :, None]
            bg_s = (
                (s_loc[:, :, 1:2] + 1j * s_loc[:, :, 2:3])
                + (s_loc[:, :, 3:4] + 1j * s_loc[:, :, 4:5]) * z_s[None, None, :]
                + (s_loc[:, :, 5:6] + 1j * s_loc[:, :, 6:7]) * z_s2[None, None, :]
            )
            P_s = P_s.at[:, :, :, 0].add(bg_s)
            A_s = ps_sqrt[None, None, :] * jnp.einsum("mj,trmj->trm", M_s_inv0, P_s) * jnp.exp(1j * s_loc[:, :, 7:8])

            F_p0_unit = jnp.einsum("mj,mj->m", M_p_inv0, g_p / denom_p[:, None])
            A_p = ps_sqrt[None, None, None, :] * p_loc[:, :, :3, None] * F_p0_unit[None, None, None, :] * jnp.exp(1j * p_loc[:, :, 3:4, None])

            d_m = d_loc[:, :, :20].reshape(5, 2, 5, 4)
            F_d_b1 = jnp.einsum("mj,mj->m", M_d_inv0, g_d1 / d_d1[:, None])
            F_d_b2 = jnp.einsum("mj,mj->m", M_d_inv0, g_d2 / d_d2[:, None])
            F_d_bg = M_d_inv0[:, 0] * B_d[:, 0]
            F_d0 = (
                d_m[:, :, :, 0:1] * F_d_b1[None, None, None, :]
                + (d_m[:, :, :, 1:2] * jnp.exp(1j * d_loc[:, :, 20:21, None])) * F_d_b2[None, None, None, :]
                + (d_m[:, :, :, 2:3] + 1j * d_m[:, :, :, 3:4]) * F_d_bg[None, None, None, :]
            )
            A_d = ps_sqrt[None, None, None, :] * F_d0

            A_a = jnp.concatenate([A_s[:, 0:1, :], A_p[:, 0, :, :], A_d[:, 0, :, :]], axis=1)
            A_b = jnp.concatenate([A_s[:, 1:2, :], A_p[:, 1, :, :], A_d[:, 1, :, :]], axis=1)
            A = jnp.transpose(jnp.concatenate([A_a, A_b], axis=1), (0, 2, 1))
            RR = A.real[:, :, :, None] * A.real[:, :, None, :] + A.imag[:, :, :, None] * A.imag[:, :, None, :]
            H_mod = jnp.einsum("kij,tmij->tmk", C, RR)
            delta = H_mod - H_data
            mom = jnp.einsum("tmi,tmij,tmj->", delta, W_inv, delta)
            d_pr = sh[p_idx] - p_mu
            return mom + jnp.sum(d_pr * d_pr * p_is2)

        return chi2_fn

    def _make_tbin_chi2(ti: int, sh_fixed: np.ndarray, dtype, eps_imag: float):
        cdtype = jnp.complex128 if dtype == jnp.float64 else jnp.complex64
        s_c_np = s_np + 1j * eps_imag
        m_a0, g_a0, m_pi1, g_pi1, m_a2_1, g_a2_1, m_a2_2, g_a2_2 = sh_fixed
        sig_s = np.stack([_cm_sigma_np(s_c_np, MASS_ETA, MASS_PI0), _cm_sigma_np(s_c_np, MASS_KP, MASS_KP), _cm_sigma_np(s_c_np, MASS_ETAP, MASS_PI0)], axis=-1)
        g_s = g_a0 * np.array([1.0, 0.892, 0.587])
        denom_s = m_a0 * m_a0 - s_c_np
        M_s_inv0 = np.linalg.inv(np.eye(3)[None] - ((g_s[None, :, None] * g_s[None, None, :]) / denom_s[:, None, None]) * sig_s[:, None, :])[:, 0, :]
        sq_diff, sq_exp = np.sqrt(s_c_np - sp_e), np.sqrt(1.44 - sp_e)
        z_s = (sq_diff - sq_exp) / (sq_diff + sq_exp)
        rho_p = np.stack([_rho_np(s_c_np, MASS_ETA, MASS_PI0), _rho_np(s_c_np, MASS_ETAP, MASS_PI0)], axis=-1)
        B_p = np.stack([_barrier_np(s_c_np, MASS_ETA, MASS_PI0, 1), _barrier_np(s_c_np, MASS_ETAP, MASS_PI0, 1)], axis=-1)
        g_p = (g_pi1 * np.array([1.0, 1.60]))[None, :] * B_p
        denom_p = m_pi1 * m_pi1 - s_c_np
        M_p_inv0 = np.linalg.inv(np.eye(2)[None] - 1j * ((g_p[:, :, None] * g_p[:, None, :]) / denom_p[:, None, None]) * rho_p[:, None, :])[:, 0, :]
        F_p0_unit = np.einsum("mj,mj->m", M_p_inv0, g_p / denom_p[:, None])
        rho_d = np.stack([_rho_np(s_c_np, MASS_ETA, MASS_PI0), _rho_np(s_c_np, MASS_KP, MASS_KP), _rho_np(s_c_np, MASS_ETAP, MASS_PI0)], axis=-1)
        B_d = np.stack([_barrier_np(s_c_np, MASS_ETA, MASS_PI0, 2), _barrier_np(s_c_np, MASS_KP, MASS_KP, 2), _barrier_np(s_c_np, MASS_ETAP, MASS_PI0, 2)], axis=-1)
        g_d1 = (g_a2_1 * np.array([1.0, 0.724, 0.444]))[None, :] * B_d
        g_d2 = (g_a2_2 * np.array([1.0, 0.724, 0.444]))[None, :] * B_d
        d_d1, d_d2 = m_a2_1 * m_a2_1 - s_c_np, m_a2_2 * m_a2_2 - s_c_np
        K_d = (g_d1[:, :, None] * g_d1[:, None, :]) / d_d1[:, None, None] + (g_d2[:, :, None] * g_d2[:, None, :]) / d_d2[:, None, None]
        M_d_inv0 = np.linalg.inv(np.eye(3)[None] - 1j * K_d * rho_d[:, None, :])[:, 0, :]
        S_b_unit = jnp.asarray(ps_sqrt_np * np.einsum("mj,mj->m", M_s_inv0, g_s[None, :] / denom_s[:, None]), dtype=cdtype)
        S_c0_unit = jnp.asarray(ps_sqrt_np * M_s_inv0[:, 0], dtype=cdtype)
        S_c1_unit = jnp.asarray(ps_sqrt_np * M_s_inv0[:, 0] * z_s, dtype=cdtype)
        S_c2_unit = jnp.asarray(ps_sqrt_np * M_s_inv0[:, 0] * z_s * z_s, dtype=cdtype)
        P_unit = jnp.asarray(ps_sqrt_np * F_p0_unit, dtype=cdtype)
        D_b1_unit = jnp.asarray(ps_sqrt_np * np.einsum("mj,mj->m", M_d_inv0, g_d1 / d_d1[:, None]), dtype=cdtype)
        D_b2_unit = jnp.asarray(ps_sqrt_np * np.einsum("mj,mj->m", M_d_inv0, g_d2 / d_d2[:, None]), dtype=cdtype)
        D_bg_unit = jnp.asarray(ps_sqrt_np * M_d_inv0[:, 0] * B_d[:, 0], dtype=cdtype)
        C = jnp.asarray(data["C"], dtype=dtype)
        H_t = jnp.asarray(data["H_data"][ti], dtype=dtype)
        W_t = jnp.asarray(data["W_inv"][ti], dtype=dtype)

        def chi2_t(loc66):
            s_loc, p_loc, d_loc = loc66[:16].reshape(2, 8), loc66[16:24].reshape(2, 4), loc66[24:66].reshape(2, 21)
            A_s = (
                s_loc[:, 0:1] * S_b_unit[None, :]
                + (s_loc[:, 1:2] + 1j * s_loc[:, 2:3]) * S_c0_unit[None, :]
                + (s_loc[:, 3:4] + 1j * s_loc[:, 4:5]) * S_c1_unit[None, :]
                + (s_loc[:, 5:6] + 1j * s_loc[:, 6:7]) * S_c2_unit[None, :]
            ) * jnp.exp(1j * s_loc[:, 7:8])
            A_p = p_loc[:, :3, None] * P_unit[None, None, :] * jnp.exp(1j * p_loc[:, 3:4, None])
            d_m = d_loc[:, :20].reshape(2, 5, 4)
            A_d = (
                d_m[:, :, 0:1] * D_b1_unit[None, None, :]
                + (d_m[:, :, 1:2] * jnp.exp(1j * d_loc[:, 20:21, None])) * D_b2_unit[None, None, :]
                + (d_m[:, :, 2:3] + 1j * d_m[:, :, 3:4]) * D_bg_unit[None, None, :]
            )
            A = jnp.concatenate([jnp.concatenate([A_s[0:1], A_p[0], A_d[0]]), jnp.concatenate([A_s[1:2], A_p[1], A_d[1]])]).T
            RR = A.real[:, :, None] * A.real[:, None, :] + A.imag[:, :, None] * A.imag[:, None, :]
            delta = jnp.einsum("kij,mij->mk", C, RR) - H_t
            return jnp.einsum("mi,mij,mj->", delta, W_t, delta)

        return chi2_t

    t_start = time.perf_counter()
    # Stage 1: Multi-GPU Adam (float32) -> L-BFGS (float64)
    lo_s32, hi_s32, sc_l32 = jnp.asarray(SHARED_LO_S2, jnp.float32), jnp.asarray(SHARED_HI_S2, jnp.float32), jnp.asarray(scales[8:], jnp.float32)
    chi2_f32 = _make_full_chi2(jnp.float32, 1e-5)
    loss_f32 = lambda u: chi2_f32(jnp.concatenate([lo_s32 + (hi_s32 - lo_s32) * jax.nn.sigmoid(u[:8]), u[8:] * sc_l32]))
    vg32 = jax.vmap(jax.value_and_grad(loss_f32))
    opt = optax.chain(optax.clip_by_global_norm(1e4), optax.adam(optax.cosine_decay_schedule(0.15, n_adam, 0.01)))

    def adam_chunk(u0, st0, n_steps):
        def step(c, _):
            u, st = c
            v, g = vg32(u)
            g = jnp.where(jnp.isfinite(g), g, 0.0)
            upd, st = jax.vmap(opt.update)(g, st, u)
            return (jax.vmap(optax.apply_updates)(u, upd), st), v
        (uf, stf), h = jax.lax.scan(step, (u0, st0), None, length=n_steps)
        return uf, stf, jnp.where(jnp.isfinite(h[-1]), h[-1], 1e18)

    u0_all = jax.random.normal(jax.random.PRNGKey(rng_seed), (n_dev, seeds_per_gpu, D), jnp.float32)
    u0_all = u0_all.at[:, :, 8:].multiply(1.2)
    st_all = jax.pmap(jax.vmap(opt.init))(u0_all)
    chunk_a = min(200, n_adam)
    n_chunks_a = max(1, (n_adam + chunk_a - 1) // chunk_a)
    adam_chunk_pmap = jax.pmap(lambda u, s: adam_chunk(u, s, chunk_a))
    with GPUStageProgress([
        ("Stage 1a: Adam f32", n_adam),
        ("Stage 1b: L-BFGS f64", n_lbfgs_stage2),
        ("Stage 2: Recomb", len(tbins)),
        ("Stage 3: Newton+Hesse", 1),
    ]) as gprog:
        t0 = time.perf_counter()
        ua = u0_all
        done_a = 0
        for ci in range(n_chunks_a):
            ua, st_all, va = adam_chunk_pmap(ua, st_all)
            va.block_until_ready()
            done_a = min(n_adam, done_a + chunk_a)
            gprog.update("Stage 1a: Adam f32", completed=done_a, info=f"best={float(jnp.min(va)):.2f}")

        va_np, ua_np = np.asarray(va), np.asarray(ua)
        top_u64 = np.stack([ua_np[d, np.argsort(va_np[d])[:lbfgs_top_per_gpu]].astype(np.float64) for d in range(n_dev)], axis=0)
        lo_s64, hi_s64, sc_l64 = jnp.asarray(SHARED_LO_S2, jnp.float64), jnp.asarray(SHARED_HI_S2, jnp.float64), jnp.asarray(scales[8:], jnp.float64)
        chi2_f64 = _make_full_chi2(jnp.float64, 1e-12)
        unpack_f64 = lambda u: jnp.concatenate([lo_s64 + (hi_s64 - lo_s64) * jax.nn.sigmoid(u[:8]), u[8:] * sc_l64])
        loss_f64 = lambda u: chi2_f64(unpack_f64(u))
        vg64 = jax.value_and_grad(loss_f64)
        lbfgs = optax.lbfgs()

        def lb_one(ui, n_steps):
            st = lbfgs.init(ui)
            v0, _ = vg64(ui)
            bu, bv = ui, jnp.where(jnp.isfinite(v0), v0, 1e18)
            def step(c, _):
                u, st, bu, bv = c
                v, g = vg64(u)
                g = jnp.where(jnp.isfinite(g), g, 0.0)
                upd, stn = lbfgs.update(g, st, u, value=v, grad=g, value_fn=loss_f64)
                un = optax.apply_updates(u, upd)
                ok = jnp.isfinite(v) & jnp.all(jnp.isfinite(un))
                u = jnp.where(ok, un, u)
                st = jax.tree.map(lambda a, b: jnp.where(ok, a, b), stn, st)
                imp = jnp.isfinite(v) & (v < bv)
                return (u, st, jnp.where(imp, u, bu), jnp.where(imp, v, bv)), bv
            (_, _, bu, bv), _ = jax.lax.scan(step, (ui, st, bu, bv), None, length=n_steps)
            return bu, bv

        chunk_b = min(200, n_lbfgs_stage2)
        n_chunks_b = max(1, (n_lbfgs_stage2 + chunk_b - 1) // chunk_b)
        def lb_chunk(ui, st, bu, bv):
            def step(c, _):
                u, st, bu, bv = c
                v, g = vg64(u)
                g = jnp.where(jnp.isfinite(g), g, 0.0)
                upd, stn = lbfgs.update(g, st, u, value=v, grad=g, value_fn=loss_f64)
                un = optax.apply_updates(u, upd)
                ok = jnp.isfinite(v) & jnp.all(jnp.isfinite(un))
                u = jnp.where(ok, un, u)
                st = jax.tree.map(lambda a, b: jnp.where(ok, a, b), stn, st)
                imp = jnp.isfinite(v) & (v < bv)
                return (u, st, jnp.where(imp, u, bu), jnp.where(imp, v, bv)), bv
            (uf, stf, buf, bvf), _ = jax.lax.scan(step, (ui, st, bu, bv), None, length=chunk_b)
            return uf, stf, buf, bvf

        u_lb = jnp.asarray(top_u64)
        st_lb = jax.pmap(jax.vmap(lbfgs.init))(u_lb)
        bu_lb = u_lb
        bv_lb = jax.pmap(jax.vmap(lambda u: jnp.where(jnp.isfinite(loss_f64(u)), loss_f64(u), 1e18)))(u_lb)
        lb_chunk_pmap = jax.pmap(jax.vmap(lb_chunk))
        done_b = 0
        for ci in range(n_chunks_b):
            u_lb, st_lb, bu_lb, bv_lb = lb_chunk_pmap(u_lb, st_lb, bu_lb, bv_lb)
            bv_lb.block_until_ready()
            done_b = min(n_lbfgs_stage2, done_b + chunk_b)
            gprog.update("Stage 1b: L-BFGS f64", completed=done_b, info=f"best={float(jnp.min(bv_lb)):.4f}")
        vp_all = np.where(np.isfinite(np.asarray(bv_lb).reshape(-1)), np.asarray(bv_lb).reshape(-1), 1e18)
        up_all = np.asarray(bu_lb).reshape(-1, D)
        basin_indices = _select_diverse_basins(up_all, vp_all, n_shared=8, k_max=max(1, int(n_recomb_basins)))

        # Stage 2 + 3: Per-t-bin recombination + exact Damped Newton across top-K diverse basins
        sc_t = scales[8:74]
        sc_t32, sc_t64 = jnp.asarray(sc_t, jnp.float32), jnp.asarray(sc_t, jnp.float64)
        vg_u64, hess_u64 = jax.jit(jax.value_and_grad(loss_f64)), jax.jit(jax.hessian(loss_f64))
        grad_phys_jit, hess_phys_jit = jax.jit(jax.grad(chi2_f64)), jax.jit(jax.hessian(chi2_f64))
        polished_basins: List[Dict[str, Any]] = []

        for kb, bidx in enumerate(basin_indices):
            x_cur = np.asarray(unpack_f64(jnp.asarray(up_all[bidx])), dtype=np.float64).copy()
            sh_fixed = x_cur[:8]
            for ti, tb in enumerate(tbins):
                fn32 = _make_tbin_chi2(ti, sh_fixed, jnp.float32, 1e-5)
                l32 = lambda u: fn32(u * sc_t32)
                vt32 = jax.vmap(jax.value_and_grad(l32))
                opt_t = optax.chain(optax.clip_by_global_norm(1e4), optax.adam(optax.cosine_decay_schedule(0.15, recomb_adam, 0.01)))
                def ad_t(u0):
                    st0 = jax.vmap(opt_t.init)(u0)
                    def step(c, _):
                        u, st = c
                        v, g = vt32(u)
                        g = jnp.where(jnp.isfinite(g), g, 0.0)
                        upd, st = jax.vmap(opt_t.update)(g, st, u)
                        return (jax.vmap(optax.apply_updates)(u, upd), st), v
                    (uf, _), h = jax.lax.scan(step, (u0, st0), None, length=recomb_adam)
                    return uf, jnp.where(jnp.isfinite(h[-1]), h[-1], 1e18)
                u0_t = jax.random.normal(jax.random.PRNGKey(rng_seed + 1000 * kb + 100 + ti), (recomb_batch, 66), jnp.float32) * 1.2
                u0_t = u0_t.at[0].set(jnp.asarray(x_cur[8 + ti * 66 : 8 + (ti + 1) * 66] / sc_t, jnp.float32))
                uf, vf = jax.jit(ad_t)(u0_t)
                ord_t = np.argsort(np.asarray(vf))
                fn64 = _make_tbin_chi2(ti, sh_fixed, jnp.float64, 1e-12)
                l64 = lambda u: fn64(u * sc_t64)
                vg64_t = jax.value_and_grad(l64)
                def lbt(ui):
                    st = lbfgs.init(ui)
                    v0, _ = vg64_t(ui)
                    bu, bv = ui, jnp.where(jnp.isfinite(v0), v0, 1e18)
                    def step(c, _):
                        u, st, bu, bv = c
                        v, g = vg64_t(u)
                        g = jnp.where(jnp.isfinite(g), g, 0.0)
                        upd, stn = lbfgs.update(g, st, u, value=v, grad=g, value_fn=l64)
                        un = optax.apply_updates(u, upd)
                        ok = jnp.isfinite(v) & jnp.all(jnp.isfinite(un))
                        u = jnp.where(ok, un, u)
                        st = jax.tree.map(lambda a, b: jnp.where(ok, a, b), stn, st)
                        imp = jnp.isfinite(v) & (v < bv)
                        return (u, st, jnp.where(imp, u, bu), jnp.where(imp, v, bv)), bv
                    (_, _, bu, bv), _ = jax.lax.scan(step, (ui, st, bu, bv), None, length=recomb_lbfgs)
                    return bu, bv
                upt, vpt = jax.jit(jax.vmap(lbt))(jnp.asarray(uf[ord_t[:32]], jnp.float64))
                vpt_np = np.asarray(vpt)
                bi = int(np.argmin(np.where(np.isfinite(vpt_np), vpt_np, 1e18)))
                x_cur[8 + ti * 66 : 8 + (ti + 1) * 66] = np.asarray(upt[bi]) * sc_t
                if kb == 0:
                    gprog.update("Stage 2: Recomb", completed=ti + 1, info=f"basin 1/{len(basin_indices)} {tb} best={float(vpt_np[bi]):.2f}")

            sh_t = np.clip((x_cur[:8] - SHARED_LO_S2) / (SHARED_HI_S2 - SHARED_LO_S2), 1e-6, 1 - 1e-6)
            u_cur = jnp.asarray(np.concatenate([np.log(sh_t / (1.0 - sh_t)), x_cur[8:] / scales[8:]]), jnp.float64)
            u_cur, _ = jax.jit(lambda u: lb_one(u, 300))(u_cur)
            lam = 1e-6
            for it in range(25):
                v_cur, g_cur = vg_u64(u_cur)
                H = np.asarray(hess_u64(u_cur))
                H = 0.5 * (H + H.T)
                g_np, v_np = np.asarray(g_cur), float(v_cur)
                try:
                    step = -np.linalg.solve(H + lam * np.eye(D), g_np)
                except np.linalg.LinAlgError:
                    lam *= 100.0
                    continue
                accepted = False
                alpha = 1.0
                for _ in range(10):
                    u_try = u_cur + alpha * jnp.asarray(step)
                    v_try = float(loss_f64(u_try))
                    if np.isfinite(v_try) and v_try < v_np:
                        u_cur, dv, lam, accepted = u_try, v_np - v_try, max(1e-10, lam * 0.3), True
                        break
                    alpha *= 0.5
                if accepted and dv < 1e-9 and float(np.max(np.abs(g_np))) < 1e-5:
                    break
                if not accepted:
                    lam = min(1e6, lam * 10.0)
                    if lam >= 1e6:
                        break

            x_cand = jnp.asarray(unpack_f64(u_cur), jnp.float64)
            g_phys = np.asarray(grad_phys_jit(x_cand))
            H_phys = np.asarray(hess_phys_jit(x_cand))
            H_phys = 0.5 * (H_phys + H_phys.T)
            evals_c = np.linalg.eigvalsh(H_phys)
            posdef_c = bool(evals_c[0] > 0.0)
            errs_c = np.sqrt(np.maximum(np.diag(2.0 * np.linalg.inv(H_phys)), 0.0)) if posdef_c else np.zeros(D)
            edm_c = 0.5 * float(g_phys @ np.linalg.solve(H_phys, g_phys)) if posdef_c else 1e9
            gvals_c = spec["values"].copy()
            x_c_np = np.asarray(x_cand)
            plim_c = np.zeros(len(gvals_c), dtype=bool)
            for fi, (n, v) in enumerate(zip(names, x_c_np)):
                gi = spec["index"][n]
                gvals_c[gi] = float(v)
                if fi < 8:
                    tol = max(1e-5, 1e-4 * (SHARED_HI_S2[fi] - SHARED_LO_S2[fi]))
                    if abs(v - SHARED_LO_S2[fi]) <= tol or abs(SHARED_HI_S2[fi] - v) <= tol:
                        plim_c[gi] = True
            at_lim_c = bool(np.any(plim_c))
            valid_c = posdef_c and (not at_lim_c) and (edm_c < 1e-3)
            bd_c = eval_joint_s2_numpy(gvals_c, data, spec)
            polished_basins.append({
                "total": bd_c["total"], "moments": bd_c["moments"], "penalty": bd_c["penalty"],
                "bd": bd_c, "x_np": x_c_np, "errs_free": errs_c, "plim": plim_c,
                "edm": edm_c, "min_eig": float(evals_c[0]), "posdef": posdef_c,
                "at_limit": at_lim_c, "is_valid": valid_c,
            })
            gprog.update("Stage 3: Newton+Hesse", info=f"basin {kb+1}/{len(basin_indices)} chi2={bd_c['total']:.4f}")
        gprog.update("Stage 3: Newton+Hesse", completed=1, info="done")

    best_idx = min(range(len(polished_basins)), key=lambda i: (0 if polished_basins[i]["is_valid"] else 1, polished_basins[i]["total"]))
    _print_basin_table("Joint S2 Candidate Basins", polished_basins, best_idx, plateau_tol=plateau_delta_chi2)
    win = polished_basins[best_idx]
    x_np, errs_free, param_at_limit = win["x_np"], win["errs_free"], win["plim"]
    edm, evals, posdef, at_limit, is_valid, bd = win["edm"], [win["min_eig"]], win["posdef"], win["at_limit"], win["is_valid"], win["bd"]

    global_vals = spec["values"].copy()
    global_errs = np.zeros_like(global_vals)
    for fi, (n, v, e) in enumerate(zip(names, x_np, errs_free)):
        gi = spec["index"][n]
        global_vals[gi] = float(v)
        global_errs[gi] = float(e)
    out_p = write_joint_results_root(
        out_root_path, spec, global_vals, global_errs, bd,
        edm=edm, status=0 if is_valid else 1, is_valid=is_valid, at_limit=at_limit,
        param_at_limit=param_at_limit, seed=rng_seed % 100000,
    )
    total_time = time.perf_counter() - t_start
    print_gpu_summary_table(
        "Joint Multi-t Fit Summary (JAX GPU)",
        total_chi2=bd["total"],
        moments_chi2=bd["moments"],
        penalty=bd["penalty"],
        edm=edm,
        min_eig=float(evals[0]),
        is_valid=is_valid,
        time_s=total_time,
        block_chi2=bd["by_tbin"],
        out_path=str(out_p),
    )
    return {"total_chi2": bd["total"], "edm": edm, "min_eig": float(evals[0]), "is_valid": is_valid, "time_s": total_time, "out_root": str(out_p)}


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description="100% GPU Joint S2 K-matrix/P-vector fitter (zero Minuit2).")
    ap.add_argument("config", help="Path to Joint S2 YAML config.")
    ap.add_argument("--brufit-moments", required=True, help="Path to dumped ConfigureAmpsNoValues(2,2,2) formulas.")
    ap.add_argument("--ref-root", required=True, help="Reference JointResults_*.root for exact global param layout.")
    ap.add_argument("--out-root", required=True, help="Output JointResults_*.root path.")
    ap.add_argument("--cache", default=None, help="Optional .npz data cache path.")
    ap.add_argument("--seeds-per-gpu", type=int, default=1024)
    ap.add_argument("--n-adam", type=int, default=2000)
    args = ap.parse_args()
    run_gpu_joint_s2(
        args.config, args.brufit_moments,
        ref_root_path=args.ref_root, out_root_path=args.out_root,
        cache_path=args.cache, seeds_per_gpu=args.seeds_per_gpu, n_adam=args.n_adam,
    )
