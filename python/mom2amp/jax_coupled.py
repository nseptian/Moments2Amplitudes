"""
100% GPU JAX solver for Coupled-Channel (eta pi0 + eta' pi0) simultaneous multi-t-bin
K-matrix / P-vector fits (zero Minuit2).

Matches ``mom2amp.coupled`` and ``mom2amp.symbolic`` post-`ref_channel_index` fix:
  - ``r_KK`` anchors to ``g_*_etapi`` in BOTH ``etapi`` and ``etaprimepi`` channels
    (single universal K-matrix across all channels and t-bins).
  - Universal shared parameters (``MD_shared_*``): ``Mass_*`` and free ``g_*``.
  - Independent production couplings (``beta_*``, ``re_*``/``im_*``, ``globalphase``)
    per ``(channel, tbin)`` block, with D-wave ``globalphase`` rotating ``a2_1700`` only
    (matching ``include/FitInternalUtils.h``).
  - Per-channel ``pvec_order_by_l``, ``use_covariance``, ``mass_bins``, and ``scale``.
  - Exports standard ``CoupledResults_*.root`` readable by ``mom2amp.export_joint``.
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import yaml

from . import symbolic as _sym
from .coupled import _load_channels_from_yaml, _mass_bins_list
from .jax_joint import (
    AMP_INDEX,
    AMP_ORDER,
    MASS_ETA,
    MASS_ETAP,
    MASS_KP,
    MASS_PI0,
    _barrier_np,
    _cm_sigma_np,
    _print_basin_table,
    _rho_np,
    _select_diverse_basins,
    parse_brufit_moments_file,
)


def _load_channel_block_data(
    ch_ds: Any,
    moment_names: Sequence[str],
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Load ``(masses, H_data, W_inv)`` for one ``ChannelDataset`` matching ``MomentHelper.h``."""
    import uproot

    masses = np.asarray(_mass_bins_list(ch_ds.mass_min, ch_ds.mass_max, ch_ds.mass_step), dtype=np.float64)
    n_t = len(ch_ds.t_bins)
    n_m = len(masses)
    n_mom = len(moment_names)
    H_data = np.zeros((n_t, n_m, n_mom), dtype=np.float64)
    W_inv = np.zeros((n_t, n_m, n_mom, n_mom), dtype=np.float64)
    base_dir = Path(ch_ds.moments_dir)

    for ti, tb in enumerate(ch_ds.t_bins):
        tb_dir = base_dir / tb
        for mi, mval in enumerate(masses):
            m_dir = tb_dir / f"{ch_ds.bin_prefix}{mval:.6f}_{ch_ds.var_bin_prefix}"
            cs_path = m_dir / "ResultsCrossSection.root"
            mom_path = m_dir / ch_ds.results_filename
            if not cs_path.is_file() or not mom_path.is_file():
                raise FileNotFoundError(f"Missing ROOT file(s) in {m_dir}")

            with uproot.open(cs_path) as uf:
                acc = float(uf["CrossSection"]["Acceptance"].array(library="np")[0])
            if not np.isfinite(acc) or acc <= 0.0:
                raise ValueError(f"Invalid acceptance={acc} in {cs_path}")

            with uproot.open(mom_path) as uf:
                tree = uf["MCMCTree"]
                yld = tree["Yld_Moments"].array(library="np").astype(np.float64)
                w = tree["weight"].array(library="np").astype(np.float64) if "weight" in tree else np.ones_like(yld)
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
                diff = samples - means[:, None]
                if ch_ds.use_covariance:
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
                    W_inv[ti, mi] = 0.5 * (invV + invV.T)
                else:
                    var = np.sum((diff * diff) * w[None, :], axis=1) / denom
                    var = np.where(var > 0.0, var, 1.0)
                    W_inv[ti, mi] = np.diag(1.0 / var)

    return masses, H_data, W_inv


def load_coupled_dataset_cache(
    config_path: str | Path,
    brufit_moments_path: str | Path,
    cache_path: Optional[str | Path] = None,
) -> Dict[str, Any]:
    """Load and optionally cache all coupled-channel datasets into numpy arrays."""
    if cache_path and Path(cache_path).is_file():
        npz = np.load(cache_path, allow_pickle=True)
        return json.loads(str(npz["meta"])) | {k: npz[k] for k in npz.files if k != "meta"}

    from .config import load_config

    cfg = load_config(config_path)
    channels = _load_channels_from_yaml(config_path, cfg)
    moment_names, C = parse_brufit_moments_file(brufit_moments_path)

    payload: Dict[str, Any] = {
        "moment_names": np.asarray(moment_names),
        "C": C,
    }
    ch_meta = []
    for ch in channels:
        masses, H_data, W_inv = _load_channel_block_data(ch, moment_names)
        payload[f"{ch.name}_masses"] = masses
        payload[f"{ch.name}_H_data"] = H_data
        payload[f"{ch.name}_W_inv"] = W_inv
        ch_meta.append({
            "name": ch.name,
            "t_bins": list(ch.t_bins),
            "m1": float(ch.m1),
            "m2": float(ch.m2),
            "scale": float(ch.scale),
            "pvec_order_by_l": {str(k): int(v) for k, v in ch.pvec_order_by_l.items()},
        })
    payload["channels_meta"] = ch_meta

    if cache_path:
        Path(cache_path).parent.mkdir(parents=True, exist_ok=True)
        save_d = {k: v for k, v in payload.items() if k != "channels_meta"}
        save_d["meta"] = np.asarray(json.dumps({"channels_meta": ch_meta}))
        np.savez(cache_path, **save_d)
    return payload


def _build_coupled_s2_layout(config_path: str | Path, data: Dict[str, Any]) -> Dict[str, Any]:
    """
    Build exact shared + per-(channel, tbin) free parameter registry for the
    coupled-channel S2/PnoBG/D0 K-matrix/P-vector configuration.
    """
    from .config import load_config

    cfg = load_config(config_path)
    shared_defs = [
        ("MD_shared_a0_980_Mass_a0_980", 0, "a0_980", "mass"),
        ("MD_shared_a0_980_g_a0_980_etapi", 0, "a0_980", "g_etapi"),
        ("MD_shared_pi1_1600_Mass_pi1_1600", 1, "pi1_1600", "mass"),
        ("MD_shared_pi1_1600_g_pi1_1600_etapi", 1, "pi1_1600", "g_etapi"),
        ("MD_shared_pi1_1600_g_pi1_1600_etaprimepi", 1, "pi1_1600", "g_etaprimepi"),
        ("MD_shared_a2_1320_1700_Mass_a2_1320", 2, "a2_1320", "mass"),
        ("MD_shared_a2_1320_1700_g_a2_1320_etapi", 2, "a2_1320", "g_etapi"),
        ("MD_shared_a2_1320_1700_g_a2_1320_etaprimepi", 2, "a2_1320", "g_etaprimepi"),
        ("MD_shared_a2_1320_1700_Mass_a2_1700", 2, "a2_1700", "mass"),
        ("MD_shared_a2_1320_1700_g_a2_1700_etapi", 2, "a2_1700", "g_etapi"),
        ("MD_shared_a2_1320_1700_g_a2_1700_etaprimepi", 2, "a2_1700", "g_etaprimepi"),
    ]
    res_map = {(w.l, r.name): r for w in cfg.waves for r in w.resonances}

    shared_names, shared_init, shared_lo, shared_hi, shared_scales = [], [], [], [], []
    priors_idx, priors_mu, priors_inv_sig2 = [], [], []
    for i, (pname, ell, rname, field) in enumerate(shared_defs):
        r = res_map[(ell, rname)]
        val = float(getattr(r, field))
        lim = getattr(r, f"{field}_limits")
        shared_names.append(pname)
        shared_init.append(val)
        shared_lo.append(float(lim[0]))
        shared_hi.append(float(lim[1]))
        shared_scales.append(0.05 if field == "mass" else 0.15)
        gc_map = getattr(r, "gaussian_constraints", None) or {}
        if field in gc_map:
            c = gc_map[field]
            mu, sig = (c["mean"], c["sigma"]) if isinstance(c, dict) else (c[0], c[1])
            priors_idx.append(i)
            priors_mu.append(float(mu))
            priors_inv_sig2.append(1.0 / (float(sig) ** 2))

    # Fixed g_a0_980_etaprimepi from YAML
    g_a0_etap_fixed = float(res_map[(0, "a0_980")].g_etaprimepi)

    free_names = list(shared_names)
    free_scales = list(shared_scales)
    blocks = []
    offset = len(shared_names)
    for cm in data["channels_meta"]:
        ch_name = cm["name"]
        pvec_s = int(cm["pvec_order_by_l"].get("0", 2))
        s_terms = ["beta_a0_980"]
        s_scs = [50.0]
        for ord_i in range(pvec_s + 1):
            sc = 100.0 if ord_i == 0 else (300.0 if ord_i == 1 else 500.0)
            s_terms.extend([f"re_{ord_i}", f"im_{ord_i}"])
            s_scs.extend([sc, sc])
        for tb in cm["t_bins"]:
            label = f"{ch_name}_{tb}"
            blk_start = offset
            for refl in ("a", "b"):
                for suff, sc in zip(s_terms, s_scs):
                    free_names.append(f"{label}::MD_{refl}_0_0_a0_980_{suff}")
                    free_scales.append(sc)
                free_names.append(f"{label}::MD_shared{refl}_a0_980_globalphase")
                free_scales.append(np.pi)
            for refl in ("a", "b"):
                for m in (-1, 0, 1):
                    free_names.append(f"{label}::MD_{refl}_1_{m}_pi1_1600_beta_pi1_1600")
                    free_scales.append(40.0)
                free_names.append(f"{label}::MD_shared{refl}_pi1_1600_globalphase")
                free_scales.append(np.pi)
            for refl in ("a", "b"):
                for m in (-2, -1, 0, 1, 2):
                    for suff, sc in (("beta_a2_1320", 40.0), ("beta_a2_1700", 40.0), ("re_0", 20.0), ("im_0", 20.0)):
                        free_names.append(f"{label}::MD_{refl}_2_{m}_a2_1320_1700_{suff}")
                        free_scales.append(sc)
                free_names.append(f"{label}::MD_shared{refl}_a2_1320_1700_globalphase")
                free_scales.append(np.pi)
            blk_len = len(free_names) - blk_start
            blocks.append({
                "label": label,
                "channel": ch_name,
                "tbin": tb,
                "start": blk_start,
                "size": blk_len,
                "pvec_s": pvec_s,
            })
            offset = len(free_names)

    return {
        "shared_names": shared_names,
        "shared_init": np.asarray(shared_init, dtype=np.float64),
        "shared_lo": np.asarray(shared_lo, dtype=np.float64),
        "shared_hi": np.asarray(shared_hi, dtype=np.float64),
        "priors_idx": np.asarray(priors_idx, dtype=np.int32),
        "priors_mu": np.asarray(priors_mu, dtype=np.float64),
        "priors_inv_sig2": np.asarray(priors_inv_sig2, dtype=np.float64),
        "g_a0_etap_fixed": g_a0_etap_fixed,
        "free_names": free_names,
        "free_scales": np.asarray(free_scales, dtype=np.float64),
        "blocks": blocks,
    }


def write_coupled_results_root(
    out_path: str | Path,
    all_names: Sequence[str],
    all_vals: np.ndarray,
    all_errs: np.ndarray,
    all_shared: np.ndarray,
    all_fixed: np.ndarray,
    all_at_limit: np.ndarray,
    *,
    total_chi2: float,
    moments_chi2: float,
    penalty: float,
    block_chi2: Dict[str, float],
    edm: float,
    status: int,
    is_valid: bool,
    at_limit: bool,
    seed: int = 0,
) -> Path:
    """Write a standard ``CoupledResults_*.root`` readable by ``mom2amp.export_joint``."""
    import uproot

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    chi2_dict = {
        "seed": np.array([seed], dtype=np.int32),
        "total_chi2": np.array([total_chi2], dtype=np.float64),
        "moments_chi2": np.array([moments_chi2], dtype=np.float64),
        "constraint_penalty": np.array([penalty], dtype=np.float64),
        "edm": np.array([edm], dtype=np.float64),
        "status": np.array([status], dtype=np.int32),
        "is_valid": np.array([1 if is_valid else 0], dtype=np.int32),
        "at_limit": np.array([1 if at_limit else 0], dtype=np.int32),
    }
    for label, val in block_chi2.items():
        chi2_dict[f"chi2_{label}"] = np.array([val], dtype=np.float64)
    params_dict = {
        "name": list(all_names),
        "value": np.asarray(all_vals, dtype=np.float64),
        "error": np.asarray(all_errs, dtype=np.float64),
        "is_shared": np.asarray(all_shared, dtype=bool),
        "is_fixed": np.asarray(all_fixed, dtype=bool),
        "at_limit": np.asarray(all_at_limit, dtype=bool),
    }
    with uproot.recreate(out_path) as rf:
        rf["coupled_params"] = params_dict
        rf["coupled_chi2"] = chi2_dict
    return out_path


def run_gpu_coupled_s2(
    config_path: str | Path,
    brufit_moments_path: str | Path,
    *,
    out_root_path: Optional[str | Path] = None,
    cache_path: Optional[str | Path] = None,
    seeds_per_gpu: int = 512,
    n_adam: int = 2000,
    lbfgs_top_per_gpu: int = 32,
    n_lbfgs_stage2: int = 800,
    recomb_batch: int = 1024,
    recomb_adam: int = 800,
    recomb_lbfgs: int = 300,
    n_recomb_basins: int = 5,
    plateau_delta_chi2: float = 0.5,
    rng_seed: int = 20261231,
) -> Dict[str, Any]:
    """
    3-stage 100%-GPU Coupled-Channel (eta pi0 + eta' pi0) S2 solver (zero Minuit2).
    Exports standard ``CoupledResults_jax_best.root``.
    """
    import jax
    import jax.numpy as jnp
    import optax
    from common.ui import GPUStageProgress, print_gpu_summary_table, print_header
    from .config import load_config

    jax.config.update("jax_enable_x64", True)
    devs = jax.devices()
    n_dev = len(devs)
    cfg = load_config(config_path)
    if out_root_path is None:
        out_dir = Path(cfg.multi_start.output_dir or f"logs_coupled_{cfg.project.name}")
        out_root_path = out_dir / "fit" / "starts" / "CoupledResults_jax_best.root"

    data = load_coupled_dataset_cache(config_path, brufit_moments_path, cache_path=cache_path)
    layout = _build_coupled_s2_layout(config_path, data)
    sh_lo, sh_hi = layout["shared_lo"], layout["shared_hi"]
    sh_init = layout["shared_init"]
    n_sh = len(sh_lo)
    scales = layout["free_scales"]
    D = len(layout["free_names"])
    g_a0_etap = layout["g_a0_etap_fixed"]
    print_header(
        "Moments2Amplitudes Coupled-Channel Fit (JAX GPU)",
        subtitle="\n".join([
            f"Project:       {cfg.project.name}",
            f"Channels ({len(data['channels_meta'])}):  " + ", ".join(f"{c['name']} ({len(c['t_bins'])} t-bins)" for c in data["channels_meta"]),
            f"Output ROOT:   {out_root_path}",
            f"Params:        {D} free ({n_sh} shared + {len(layout['blocks'])} blocks)",
            f"Execution:     {n_dev} GPU(s) | {n_dev * seeds_per_gpu} Adam f32 -> {n_dev * lbfgs_top_per_gpu} L-BFGS f64 -> Newton",
            "Partial Waves:",
            *[f"  L={w.l} ({w.name}): {w.formula}" for w in cfg.waves],
        ]),
        style="blue",
    )

    # Build per-channel precomputed kinematic tensors
    ch_kin = {}
    for cm in data["channels_meta"]:
        cn = cm["name"]
        m_arr = data[f"{cn}_masses"].astype(np.float64)
        s_arr = m_arr * m_arr
        m1, m2 = cm["m1"], cm["m2"]
        sp_c, sm_c = (m1 + m2) ** 2, (m1 - m2) ** 2
        rho_r = np.where(s_arr > sp_c, np.sqrt(np.maximum((s_arr - sp_c) * (s_arr - sm_c), 0.0)) / s_arr, 0.0)
        ch_kin[cn] = {
            "masses": m_arr,
            "s": s_arr,
            "m1": m1,
            "m2": m2,
            "sp_c": sp_c,
            "ps_sqrt": np.sqrt(rho_r) * float(cm["scale"]),
            "H_data": data[f"{cn}_H_data"],
            "W_inv": data[f"{cn}_W_inv"],
            "t_bins": cm["t_bins"],
            "pvec_s": int(cm["pvec_order_by_l"].get("0", 2)),
        }

    def _make_ch_consts(cn: str, dtype, eps_imag: float):
        cdtype = jnp.complex128 if dtype == jnp.float64 else jnp.complex64
        ck = ch_kin[cn]
        s_c_np = ck["s"] + 1j * eps_imag
        sig_s = np.stack([
            _cm_sigma_np(s_c_np, MASS_ETA, MASS_PI0),
            _cm_sigma_np(s_c_np, MASS_KP, MASS_KP),
            _cm_sigma_np(s_c_np, MASS_ETAP, MASS_PI0),
        ], axis=-1)
        rho_p = np.stack([_rho_np(s_c_np, MASS_ETA, MASS_PI0), _rho_np(s_c_np, MASS_ETAP, MASS_PI0)], axis=-1)
        B_p = np.stack([_barrier_np(s_c_np, MASS_ETA, MASS_PI0, 1), _barrier_np(s_c_np, MASS_ETAP, MASS_PI0, 1)], axis=-1)
        rho_d = np.stack([_rho_np(s_c_np, MASS_ETA, MASS_PI0), _rho_np(s_c_np, MASS_KP, MASS_KP), _rho_np(s_c_np, MASS_ETAP, MASS_PI0)], axis=-1)
        B_d = np.stack([_barrier_np(s_c_np, MASS_ETA, MASS_PI0, 2), _barrier_np(s_c_np, MASS_KP, MASS_KP, 2), _barrier_np(s_c_np, MASS_ETAP, MASS_PI0, 2)], axis=-1)
        sq_diff, sq_exp = np.sqrt(s_c_np - ck["sp_c"]), np.sqrt(1.44 - ck["sp_c"])
        z_s = (sq_diff - sq_exp) / (sq_diff + sq_exp)
        return {
            "s_c": jnp.asarray(s_c_np, dtype=cdtype),
            "ps_sqrt": jnp.asarray(ck["ps_sqrt"], dtype=dtype),
            "sig_s": jnp.asarray(sig_s, dtype=cdtype),
            "rho_p": jnp.asarray(rho_p, dtype=cdtype),
            "B_p": jnp.asarray(B_p, dtype=cdtype),
            "rho_d": jnp.asarray(rho_d, dtype=cdtype),
            "B_d": jnp.asarray(B_d, dtype=cdtype),
            "z_s": jnp.asarray(z_s, dtype=cdtype),
            "z_s2": jnp.asarray(z_s * z_s, dtype=cdtype),
            "H_data": jnp.asarray(ck["H_data"], dtype=dtype),
            "W_inv": jnp.asarray(ck["W_inv"], dtype=dtype),
            "out_idx": 0 if cn == "etapi" else (2 if cn == "etaprimepi" else 1),
            "p_idx": 0 if cn == "etapi" else 1,
            "pvec_s": ck["pvec_s"],
        }

    def _make_full_chi2(dtype, eps_imag: float):
        cdtype = jnp.complex128 if dtype == jnp.float64 else jnp.complex64
        C = jnp.asarray(data["C"], dtype=dtype)
        I3, I2 = jnp.eye(3, dtype=cdtype), jnp.eye(2, dtype=cdtype)
        p_idx = jnp.asarray(layout["priors_idx"])
        p_mu = jnp.asarray(layout["priors_mu"], dtype=dtype)
        p_is2 = jnp.asarray(layout["priors_inv_sig2"], dtype=dtype)
        consts = {cm["name"]: _make_ch_consts(cm["name"], dtype, eps_imag) for cm in data["channels_meta"]}
        g_a0_ep_j = jnp.asarray(g_a0_etap, dtype=dtype)

        def _eval_block_chi2(sh, loc_blk, cc, ti: int):
            m_a0, g_a0_ep = sh[0], sh[1]
            m_pi1, g_pi1_e, g_pi1_ep = sh[2], sh[3], sh[4]
            m_a2_1, g_a2_1_e, g_a2_1_ep = sh[5], sh[6], sh[7]
            m_a2_2, g_a2_2_e, g_a2_2_ep = sh[8], sh[9], sh[10]
            s_c = cc["s_c"]
            oi = cc["out_idx"]
            pi_ = cc["p_idx"]
            ps = cc["ps_sqrt"]

            # Universal K-matrix: r_KK ALWAYS anchors to g_*_etapi!
            g_s = jnp.stack([g_a0_ep, jnp.asarray(0.892, dtype) * g_a0_ep, g_a0_ep_j])
            denom_s = m_a0 * m_a0 - s_c
            K_s = (g_s[None, :, None] * g_s[None, None, :]) / denom_s[:, None, None]
            M_s_inv0 = jnp.linalg.inv(I3[None] - K_s * cc["sig_s"][:, None, :])[:, oi, :]

            g_p = jnp.stack([g_pi1_e, g_pi1_ep])[None, :] * cc["B_p"]
            denom_p = m_pi1 * m_pi1 - s_c
            K_p = (g_p[:, :, None] * g_p[:, None, :]) / denom_p[:, None, None]
            M_p_inv0 = jnp.linalg.inv(I2[None] - 1j * K_p * cc["rho_p"][:, None, :])[:, pi_, :]

            g_d1 = jnp.stack([g_a2_1_e, jnp.asarray(0.724, dtype) * g_a2_1_e, g_a2_1_ep])[None, :] * cc["B_d"]
            g_d2 = jnp.stack([g_a2_2_e, jnp.asarray(0.724, dtype) * g_a2_2_e, g_a2_2_ep])[None, :] * cc["B_d"]
            d_d1, d_d2 = m_a2_1 * m_a2_1 - s_c, m_a2_2 * m_a2_2 - s_c
            K_d = (g_d1[:, :, None] * g_d1[:, None, :]) / d_d1[:, None, None] + (g_d2[:, :, None] * g_d2[:, None, :]) / d_d2[:, None, None]
            M_d_inv0 = jnp.linalg.inv(I3[None] - 1j * K_d * cc["rho_d"][:, None, :])[:, oi, :]

            pvec_s = cc["pvec_s"]
            n_s_per_r = 1 + 2 * (pvec_s + 1) + 1
            s_loc = loc_blk[: 2 * n_s_per_r].reshape(2, n_s_per_r)
            p_loc = loc_blk[2 * n_s_per_r : 2 * n_s_per_r + 8].reshape(2, 4)
            d_loc = loc_blk[2 * n_s_per_r + 8 :].reshape(2, 21)

            P_s = (s_loc[:, 0:1, None] * g_s[None, None, :]) / denom_s[None, :, None]
            bg_s = s_loc[:, 1:2] + 1j * s_loc[:, 2:3]
            if pvec_s >= 1:
                bg_s = bg_s + (s_loc[:, 3:4] + 1j * s_loc[:, 4:5]) * cc["z_s"][None, :]
            if pvec_s >= 2:
                bg_s = bg_s + (s_loc[:, 5:6] + 1j * s_loc[:, 6:7]) * cc["z_s2"][None, :]
            P_s = P_s.at[:, :, oi].add(bg_s)
            A_s = ps[None, :] * jnp.einsum("mj,rmj->rm", M_s_inv0, P_s) * jnp.exp(1j * s_loc[:, -1:])

            F_p0_u = jnp.einsum("mj,mj->m", M_p_inv0, g_p / denom_p[:, None])
            A_p = ps[None, None, :] * p_loc[:, :3, None] * F_p0_u[None, None, :] * jnp.exp(1j * p_loc[:, 3:4, None])

            d_m = d_loc[:, :20].reshape(2, 5, 4)
            F_d_b1 = jnp.einsum("mj,mj->m", M_d_inv0, g_d1 / d_d1[:, None])
            F_d_b2 = jnp.einsum("mj,mj->m", M_d_inv0, g_d2 / d_d2[:, None])
            F_d_bg = M_d_inv0[:, oi] * cc["B_d"][:, oi]
            F_d0 = (
                d_m[:, :, 0:1] * F_d_b1[None, None, :]
                + (d_m[:, :, 1:2] * jnp.exp(1j * d_loc[:, 20:21, None])) * F_d_b2[None, None, :]
                + (d_m[:, :, 2:3] + 1j * d_m[:, :, 3:4]) * F_d_bg[None, None, :]
            )
            A_d = ps[None, None, :] * F_d0

            A = jnp.concatenate([
                jnp.concatenate([A_s[0:1], A_p[0], A_d[0]], axis=0),
                jnp.concatenate([A_s[1:2], A_p[1], A_d[1]], axis=0),
            ], axis=0).T
            RR = A.real[:, :, None] * A.real[:, None, :] + A.imag[:, :, None] * A.imag[:, None, :]
            delta = jnp.einsum("kij,mij->mk", C, RR) - cc["H_data"][ti]
            return jnp.einsum("mi,mij,mj->", delta, cc["W_inv"][ti], delta)

        def chi2_fn(x):
            sh = x[:n_sh]
            total_mom = jnp.asarray(0.0, dtype=dtype)
            for bi, blk in enumerate(layout["blocks"]):
                ti = ch_kin[blk["channel"]]["t_bins"].index(blk["tbin"])
                total_mom = total_mom + _eval_block_chi2(sh, x[blk["start"] : blk["start"] + blk["size"]], consts[blk["channel"]], ti)
            d_pr = sh[p_idx] - p_mu
            return total_mom + jnp.sum(d_pr * d_pr * p_is2)

        def chi2_breakdown(x):
            sh = x[:n_sh]
            by_blk = {}
            tot_mom = 0.0
            for blk in layout["blocks"]:
                ti = ch_kin[blk["channel"]]["t_bins"].index(blk["tbin"])
                cv = float(_eval_block_chi2(sh, x[blk["start"] : blk["start"] + blk["size"]], consts[blk["channel"]], ti))
                by_blk[blk["label"]] = cv
                tot_mom += cv
            d_pr = sh[p_idx] - p_mu
            pen = float(jnp.sum(d_pr * d_pr * p_is2))
            return {"total": tot_mom + pen, "moments": tot_mom, "penalty": pen, "by_block": by_blk}

        return chi2_fn, chi2_breakdown, _eval_block_chi2, consts

    t_start = time.perf_counter()
    # Stage 1a: Multi-GPU Adam (float32)
    lo32, hi32, sc32 = jnp.asarray(sh_lo, jnp.float32), jnp.asarray(sh_hi, jnp.float32), jnp.asarray(scales[n_sh:], jnp.float32)
    chi2_f32, _, _, _ = _make_full_chi2(jnp.float32, 1e-5)
    loss_f32 = lambda u: chi2_f32(jnp.concatenate([lo32 + (hi32 - lo32) * jax.nn.sigmoid(u[:n_sh]), u[n_sh:] * sc32]))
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

    sh_t0 = np.clip((sh_init - sh_lo) / (sh_hi - sh_lo), 1e-3, 1 - 1e-3)
    u_sh0 = np.log(sh_t0 / (1.0 - sh_t0))
    u0_all = jax.random.normal(jax.random.PRNGKey(rng_seed), (n_dev, seeds_per_gpu, D), jnp.float32)
    u0_all = u0_all.at[:, :, :n_sh].set(jnp.asarray(u_sh0, jnp.float32)[None, None, :] + 0.5 * u0_all[:, :, :n_sh])
    u0_all = u0_all.at[:, :, n_sh:].multiply(1.2)
    st_all = jax.pmap(jax.vmap(opt.init))(u0_all)
    chunk_a = min(200, n_adam)
    n_chunks_a = max(1, (n_adam + chunk_a - 1) // chunk_a)
    adam_chunk_pmap = jax.pmap(lambda u, s: adam_chunk(u, s, chunk_a))
    with GPUStageProgress([
        ("Stage 1a: Adam f32", n_adam),
        ("Stage 1b: L-BFGS f64", 1),
        ("Stage 2: Recomb", len(layout["blocks"])),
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

        # Stage 1b: L-BFGS (float64)
        va_np, ua_np = np.asarray(va), np.asarray(ua)
        top_u64 = np.stack([ua_np[d, np.argsort(va_np[d])[:lbfgs_top_per_gpu]].astype(np.float64) for d in range(n_dev)], axis=0)
        lo64, hi64, sc64 = jnp.asarray(sh_lo, jnp.float64), jnp.asarray(sh_hi, jnp.float64), jnp.asarray(scales[n_sh:], jnp.float64)
        chi2_f64, breakdown_f64, eval_blk_f64, consts_f64 = _make_full_chi2(jnp.float64, 1e-12)
        unpack_f64 = lambda u: jnp.concatenate([lo64 + (hi64 - lo64) * jax.nn.sigmoid(u[:n_sh]), u[n_sh:] * sc64])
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

        gprog.update("Stage 1b: L-BFGS f64", info="running...")
        up, vp = jax.pmap(jax.vmap(lambda u: lb_one(u, n_lbfgs_stage2)))(jnp.asarray(top_u64))
        vp.block_until_ready()
        vp_all = np.where(np.isfinite(np.asarray(vp).reshape(-1)), np.asarray(vp).reshape(-1), 1e18)
        up_all = np.asarray(up).reshape(-1, D)
        basin_indices = _select_diverse_basins(up_all, vp_all, n_shared=n_sh, k_max=max(1, int(n_recomb_basins)))
        gprog.update("Stage 1b: L-BFGS f64", completed=1, info=f"best={float(vp_all[basin_indices[0]]):.4f} (top {len(basin_indices)} basins)")

        # Stage 2 + 3: Per-block recombination + exact Damped Newton across top-K diverse basins
        _, _, eval_blk_f32, consts_f32 = _make_full_chi2(jnp.float32, 1e-5)
        vg_u64, hess_u64 = jax.jit(jax.value_and_grad(loss_f64)), jax.jit(jax.hessian(loss_f64))
        grad_phys_jit, hess_phys_jit = jax.jit(jax.grad(chi2_f64)), jax.jit(jax.hessian(chi2_f64))
        polished_basins: List[Dict[str, Any]] = []

        for kb, bidx in enumerate(basin_indices):
            x_cur = np.asarray(unpack_f64(jnp.asarray(up_all[bidx])), dtype=np.float64).copy()
            sh_fix32 = jnp.asarray(x_cur[:n_sh], jnp.float32)
            sh_fix64 = jnp.asarray(x_cur[:n_sh], jnp.float64)
            for bi, blk in enumerate(layout["blocks"]):
                cn, tb = blk["channel"], blk["tbin"]
                ti = ch_kin[cn]["t_bins"].index(tb)
                bs, bsz = blk["start"], blk["size"]
                sc_b = scales[bs : bs + bsz]
                sc_b32, sc_b64 = jnp.asarray(sc_b, jnp.float32), jnp.asarray(sc_b, jnp.float64)
                l32 = lambda u, _ti=ti, _c=consts_f32[cn], _sc=sc_b32: eval_blk_f32(sh_fix32, u * _sc, _c, _ti)
                vt32 = jax.vmap(jax.value_and_grad(l32))
                opt_b = optax.chain(optax.clip_by_global_norm(1e4), optax.adam(optax.cosine_decay_schedule(0.15, recomb_adam, 0.01)))
                def ad_b(u0):
                    st0 = jax.vmap(opt_b.init)(u0)
                    def step(c, _):
                        u, st = c
                        v, g = vt32(u)
                        g = jnp.where(jnp.isfinite(g), g, 0.0)
                        upd, st = jax.vmap(opt_b.update)(g, st, u)
                        return (jax.vmap(optax.apply_updates)(u, upd), st), v
                    (uf, _), h = jax.lax.scan(step, (u0, st0), None, length=recomb_adam)
                    return uf, jnp.where(jnp.isfinite(h[-1]), h[-1], 1e18)
                u0_b = jax.random.normal(jax.random.PRNGKey(rng_seed + 1000 * kb + 500 + bi), (recomb_batch, bsz), jnp.float32) * 1.2
                u0_b = u0_b.at[0].set(jnp.asarray(x_cur[bs : bs + bsz] / sc_b, jnp.float32))
                uf, vf = jax.jit(ad_b)(u0_b)
                ord_b = np.argsort(np.asarray(vf))
                l64 = lambda u, _ti=ti, _c=consts_f64[cn], _sc=sc_b64: eval_blk_f64(sh_fix64, u * _sc, _c, _ti)
                vg64_b = jax.value_and_grad(l64)
                def lbb(ui):
                    st = lbfgs.init(ui)
                    v0, _ = vg64_b(ui)
                    bu, bv = ui, jnp.where(jnp.isfinite(v0), v0, 1e18)
                    def step(c, _):
                        u, st, bu, bv = c
                        v, g = vg64_b(u)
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
                upb, vpb = jax.jit(jax.vmap(lbb))(jnp.asarray(uf[ord_b[:32]], jnp.float64))
                vpb_np = np.asarray(vpb)
                best_bi = int(np.argmin(np.where(np.isfinite(vpb_np), vpb_np, 1e18)))
                x_cur[bs : bs + bsz] = np.asarray(upb[best_bi]) * sc_b
                if kb == 0:
                    gprog.update("Stage 2: Recomb", completed=bi + 1, info=f"basin 1/{len(basin_indices)} {blk['label']} best={float(vpb_np[best_bi]):.2f}")

            sh_t = np.clip((x_cur[:n_sh] - sh_lo) / (sh_hi - sh_lo), 1e-6, 1 - 1e-6)
            u_cur = jnp.asarray(np.concatenate([np.log(sh_t / (1.0 - sh_t)), x_cur[n_sh:] / scales[n_sh:]]), jnp.float64)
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
            x_c_np = np.asarray(x_cand)
            lim_c = [False] * (D + 1)
            for fi in range(n_sh):
                tol = max(1e-5, 1e-4 * (sh_hi[fi] - sh_lo[fi]))
                if abs(x_c_np[fi] - sh_lo[fi]) <= tol or abs(sh_hi[fi] - x_c_np[fi]) <= tol:
                    lim_c[fi] = True
            at_lim_c = bool(any(lim_c))
            valid_c = posdef_c and (not at_lim_c) and (edm_c < 1e-3)
            bd_c = breakdown_f64(x_cand)
            polished_basins.append({
                "total": bd_c["total"], "moments": bd_c["moments"], "penalty": bd_c["penalty"],
                "bd": bd_c, "x_np": x_c_np, "errs_free": errs_c, "all_lim": lim_c,
                "edm": edm_c, "min_eig": float(evals_c[0]), "posdef": posdef_c,
                "at_limit": at_lim_c, "is_valid": valid_c,
            })
            gprog.update("Stage 3: Newton+Hesse", info=f"basin {kb+1}/{len(basin_indices)} chi2={bd_c['total']:.4f}")
        gprog.update("Stage 3: Newton+Hesse", completed=1, info="done")

    best_idx = min(range(len(polished_basins)), key=lambda i: (0 if polished_basins[i]["is_valid"] else 1, polished_basins[i]["total"]))
    _print_basin_table("Coupled-Channel Candidate Basins", polished_basins, best_idx, plateau_tol=plateau_delta_chi2)
    win = polished_basins[best_idx]
    all_names = list(layout["free_names"]) + ["MD_shared_a0_980_g_a0_980_etaprimepi"]
    all_vals = list(win["x_np"]) + [g_a0_etap]
    all_errs = list(win["errs_free"]) + [0.0]
    all_shared = [i < n_sh for i in range(D)] + [True]
    all_fixed = [False] * D + [True]
    all_lim = win["all_lim"]
    at_limit, is_valid, edm, evals, bd = win["at_limit"], win["is_valid"], win["edm"], [win["min_eig"]], win["bd"]
    out_p = write_coupled_results_root(
        out_root_path, all_names, np.asarray(all_vals), np.asarray(all_errs),
        np.asarray(all_shared), np.asarray(all_fixed), np.asarray(all_lim),
        total_chi2=bd["total"], moments_chi2=bd["moments"], penalty=bd["penalty"],
        block_chi2=bd["by_block"], edm=edm, status=0 if is_valid else 1,
        is_valid=is_valid, at_limit=at_limit, seed=rng_seed % 100000,
    )
    dt_tot = time.perf_counter() - t_start
    print_gpu_summary_table(
        "Coupled-Channel Fit Summary (JAX GPU)",
        total_chi2=bd["total"],
        moments_chi2=bd["moments"],
        penalty=bd["penalty"],
        edm=edm,
        min_eig=float(evals[0]),
        is_valid=is_valid,
        time_s=dt_tot,
        block_chi2=bd["by_block"],
        out_path=str(out_p),
    )
    return {"total_chi2": bd["total"], "moments_chi2": bd["moments"], "penalty": bd["penalty"],
            "edm": edm, "min_eig": float(evals[0]), "is_valid": is_valid, "time_s": dt_tot, "out_root": str(out_p)}


def _load_mcmc_draws_for_channel_tbin(
    ch_meta: Dict[str, Any],
    tbin: str,
    moment_names: Sequence[str],
    target_entries: int,
    burn_in: int = 0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sample ``(entry_ids, weights, H_draws)`` with shape ``(N, n_m, n_mom)`` for one (channel, tbin)."""
    import uproot

    masses = [float(m) for m in ch_meta["masses"]]
    base_dir = Path(str(ch_meta["moments_dir"])) / tbin
    res_fname = str(ch_meta["results_filename"])
    bin_pref = str(ch_meta["bin_prefix"])
    var_pref = str(ch_meta["var_bin_prefix"])
    scale = float(ch_meta.get("scale", 1.0))

    min_entries = None
    for mv in masses:
        p = base_dir / f"{bin_pref}{mv:.6f}_{var_pref}" / res_fname
        with uproot.open(p) as uf:
            n = uf["MCMCTree"].num_entries
            min_entries = n if min_entries is None else min(min_entries, n)

    avail = max(1, (min_entries or 1) - int(burn_in))
    stride = max(1, avail // max(1, target_entries))
    entry_ids = np.arange(int(burn_in), int(burn_in) + avail, stride, dtype=np.int64)[:target_entries]
    N = len(entry_ids)

    H_draws = np.zeros((N, len(masses), len(moment_names)), dtype=np.float64)
    weights = np.ones(N, dtype=np.float64)
    for mi, mv in enumerate(masses):
        m_dir = base_dir / f"{bin_pref}{mv:.6f}_{var_pref}"
        with uproot.open(m_dir / "ResultsCrossSection.root") as uf:
            acc = float(uf["CrossSection"]["Acceptance"].array(library="np")[0])
        with uproot.open(m_dir / res_fname) as uf:
            t = uf["MCMCTree"]
            yld = t["Yld_Moments"].array(library="np")[entry_ids].astype(np.float64)
            if mi == 0 and "weight" in t:
                weights = t["weight"].array(library="np")[entry_ids].astype(np.float64)
            for k, mn in enumerate(moment_names):
                if mn == "H_0_0_0":
                    H_draws[:, mi, k] = ((2.0 * yld) / acc) * scale
                else:
                    H_draws[:, mi, k] = ((yld * t[mn].array(library="np")[entry_ids].astype(np.float64)) / acc) * scale
    return entry_ids, weights, H_draws


def run_gpu_coupled_propagate(
    config_path: str | Path,
    brufit_moments_path: str | Path,
    *,
    run_dir: Optional[str | Path] = None,
    target_entries: int = 200,
    n_lbfgs_steps: int = 120,
    cache_path: Optional[str | Path] = None,
) -> Dict[str, Any]:
    """
    GPU-accelerated MCMC posterior uncertainty propagation for coupled-channel
    (eta pi0 + eta' pi0) fits using all available GPUs via ``jax.pmap``.

    Reads ``<run_dir>/<channel>/<tbin>/fit/nominal_best.root`` (exported by
    ``export_joint_or_coupled_to_nominal``) and writes standard
    ``<run_dir>/<channel>/<tbin>/mcmc/mcmc_propagated.root`` for every block.
    """
    import jax
    import jax.numpy as jnp
    import optax
    import uproot
    import yaml
    from common.ui import HAS_RICH, GPUStageProgress, _CONSOLE, print_header
    from .config import load_config

    jax.config.update("jax_enable_x64", True)
    devices = jax.devices()
    n_dev = len(devices)
    cfg = load_config(config_path)
    raw_yaml = yaml.safe_load(Path(config_path).read_text()) or {}
    burn_in = int(getattr(cfg.mcmc_propagation, "burn_in", 0) or 0)
    out_root = Path(run_dir or cfg.multi_start.output_dir or f"logs_coupled_{cfg.project.name}")
    if not out_root.is_absolute():
        out_root = Path.cwd() / out_root

    data = load_coupled_dataset_cache(config_path, brufit_moments_path, cache_path=cache_path)
    layout = _build_coupled_s2_layout(config_path, data)
    moment_names = [str(m) for m in data["moment_names"]]
    C_f64 = jnp.asarray(data["C"], dtype=jnp.float64)
    I3 = jnp.eye(3, dtype=jnp.complex128)
    I2 = jnp.eye(2, dtype=jnp.complex128)

    sh_names = layout["shared_names"]
    sh_lo = layout["shared_lo"]
    sh_hi = layout["shared_hi"]
    n_sh = len(sh_names)
    p_idx = jnp.asarray(layout["priors_idx"])
    p_mu = jnp.asarray(layout["priors_mu"], dtype=jnp.float64)
    p_is2 = jnp.asarray(layout["priors_inv_sig2"], dtype=jnp.float64)
    g_a0_etap_fixed = float(layout["g_a0_etap_fixed"])
    g_a0_ep_j = jnp.asarray(g_a0_etap_fixed, dtype=jnp.float64)

    # Map channel name -> YAML dataset metadata needed to read MCMCTree directly
    primary_ch_name = str((raw_yaml.get("system") or {}).get("channel") or "etapi")
    ch_mcmc_meta: Dict[str, Dict[str, Any]] = {}
    for cm in data["channels_meta"]:
        cn = cm["name"]
        if cn == primary_ch_name:
            ch_mcmc_meta[cn] = {
                "moments_dir": str(cfg.dataset.moments_dir),
                "results_filename": str(cfg.dataset.results_filename),
                "bin_prefix": str(cfg.dataset.bin_prefix),
                "var_bin_prefix": str(cfg.dataset.var_bin_prefix),
                "scale": 1.0,
                "masses": np.asarray(data[f"{cn}_masses"], dtype=np.float64),
            }
        else:
            ec = next(e for e in (raw_yaml.get("extra_channels") or []) if str(e.get("name")) == cn)
            ch_mcmc_meta[cn] = {
                "moments_dir": str(ec["moments_dir"]),
                "results_filename": str(ec.get("results_filename", "ResultsBruMcmcFixedCovariance.root")),
                "bin_prefix": str(ec.get("bin_prefix", "")),
                "var_bin_prefix": str(ec.get("var_bin_prefix", "")),
                "scale": float(ec.get("scale", 1.0)),
                "masses": np.asarray(data[f"{cn}_masses"], dtype=np.float64),
            }

    print_header(
        "Coupled-Channel MCMC Propagation (JAX GPU)",
        subtitle="\n".join([
            f"Project:       {cfg.project.name}",
            f"Output Dir:    {out_root}",
            f"Devices ({n_dev}):   {', '.join(d.device_kind + ':' + str(d.id) for d in devices)}",
            f"Blocks ({len(layout['blocks'])}):    {', '.join(b['label'] for b in layout['blocks'])}",
            f"Draws/block:   {target_entries} (L-BFGS f64, {n_lbfgs_steps} steps)",
        ]),
        style="blue",
    )

    out_summary: Dict[str, Any] = {}
    with GPUStageProgress([(b["label"], 1) for b in layout["blocks"]]) as gprog:
        for blk in layout["blocks"]:
            cn = blk["channel"]
            tb = blk["tbin"]
            label = blk["label"]
            ti = next(cm["t_bins"].index(tb) for cm in data["channels_meta"] if cm["name"] == cn)
            cm = next(c for c in data["channels_meta"] if c["name"] == cn)
            nom_path = out_root / cn / tb / "fit" / "nominal_best.root"
            if not nom_path.is_file():
                raise FileNotFoundError(f"Missing nominal_best.root for {label}: {nom_path}")

            t0 = time.perf_counter()
            gprog.update(label, completed=0, info="loading MCMC...")
            bs, bsz = blk["start"], blk["size"]
            loc_names = [n.split("::", 1)[1] for n in layout["free_names"][bs : bs + bsz]]
            loc_scales = layout["free_scales"][bs : bs + bsz]
            free_par_names = list(sh_names) + loc_names
            all_par_names = list(sh_names) + ["MD_shared_a0_980_g_a0_980_etaprimepi"] + loc_names

            with uproot.open(nom_path) as rf:
                ap = rf["all_params"]
                x_free_nom = np.array([float(ap[n].array(library="np")[0]) for n in free_par_names], dtype=np.float64)
                e_free_nom = np.array(
                    [float(ap[f"{n}_error"].array(library="np")[0]) if f"{n}_error" in ap else 0.0 for n in free_par_names],
                    dtype=np.float64,
                )
                g_a0_ep_nom = (
                    float(ap["MD_shared_a0_980_g_a0_980_etaprimepi"].array(library="np")[0])
                    if "MD_shared_a0_980_g_a0_980_etaprimepi" in ap
                    else g_a0_etap_fixed
                )
                ct = rf["chi2"]
                c_chi2 = float(ct["chi2"].array(library="np")[0])

            # Channel kinematics (float64)
            masses_np = np.asarray(data[f"{cn}_masses"], dtype=np.float64)
            s_arr = masses_np * masses_np
            m1, m2 = float(cm["m1"]), float(cm["m2"])
            sp_c, sm_c = (m1 + m2) ** 2, (m1 - m2) ** 2
            rho_r = np.where(s_arr > sp_c, np.sqrt(np.maximum((s_arr - sp_c) * (s_arr - sm_c), 0.0)) / s_arr, 0.0)
            ps_sqrt = jnp.asarray(np.sqrt(rho_r) * float(cm["scale"]), dtype=jnp.float64)
            s_c_np = s_arr + 1j * 1e-12
            s_c = jnp.asarray(s_c_np, dtype=jnp.complex128)
            sig_s = jnp.asarray(np.stack([
                _cm_sigma_np(s_c_np, MASS_ETA, MASS_PI0),
                _cm_sigma_np(s_c_np, MASS_KP, MASS_KP),
                _cm_sigma_np(s_c_np, MASS_ETAP, MASS_PI0),
            ], axis=-1), dtype=jnp.complex128)
            rho_p = jnp.asarray(np.stack([_rho_np(s_c_np, MASS_ETA, MASS_PI0), _rho_np(s_c_np, MASS_ETAP, MASS_PI0)], axis=-1), dtype=jnp.complex128)
            B_p = jnp.asarray(np.stack([_barrier_np(s_c_np, MASS_ETA, MASS_PI0, 1), _barrier_np(s_c_np, MASS_ETAP, MASS_PI0, 1)], axis=-1), dtype=jnp.complex128)
            rho_d = jnp.asarray(np.stack([_rho_np(s_c_np, MASS_ETA, MASS_PI0), _rho_np(s_c_np, MASS_KP, MASS_KP), _rho_np(s_c_np, MASS_ETAP, MASS_PI0)], axis=-1), dtype=jnp.complex128)
            B_d = jnp.asarray(np.stack([_barrier_np(s_c_np, MASS_ETA, MASS_PI0, 2), _barrier_np(s_c_np, MASS_KP, MASS_KP, 2), _barrier_np(s_c_np, MASS_ETAP, MASS_PI0, 2)], axis=-1), dtype=jnp.complex128)
            sq_diff, sq_exp = np.sqrt(s_c_np - sp_c), np.sqrt(1.44 - sp_c)
            z_s = jnp.asarray((sq_diff - sq_exp) / (sq_diff + sq_exp), dtype=jnp.complex128)
            z_s2 = z_s * z_s
            W_t = jnp.asarray(data[f"{cn}_W_inv"][ti], dtype=jnp.float64)
            oi = 0 if cn == "etapi" else (2 if cn == "etaprimepi" else 1)
            pi_ = 0 if cn == "etapi" else 1
            pvec_s = int(blk["pvec_s"])

            lo64 = jnp.asarray(sh_lo, dtype=jnp.float64)
            hi64 = jnp.asarray(sh_hi, dtype=jnp.float64)
            sc64 = jnp.asarray(loc_scales, dtype=jnp.float64)
            g_fix_j = jnp.asarray(g_a0_ep_nom, dtype=jnp.float64)

            def unpack64(u):
                return jnp.concatenate([lo64 + (hi64 - lo64) * jax.nn.sigmoid(u[:n_sh]), u[n_sh:] * sc64])

            def eval_amps_and_moms(x):
                sh = x[:n_sh]
                loc_blk = x[n_sh:]
                m_a0, g_a0_ep = sh[0], sh[1]
                m_pi1, g_pi1_e, g_pi1_ep = sh[2], sh[3], sh[4]
                m_a2_1, g_a2_1_e, g_a2_1_ep = sh[5], sh[6], sh[7]
                m_a2_2, g_a2_2_e, g_a2_2_ep = sh[8], sh[9], sh[10]

                g_s = jnp.stack([g_a0_ep, jnp.asarray(0.892, jnp.float64) * g_a0_ep, g_fix_j])
                denom_s = m_a0 * m_a0 - s_c
                K_s = (g_s[None, :, None] * g_s[None, None, :]) / denom_s[:, None, None]
                M_s_inv0 = jnp.linalg.inv(I3[None] - K_s * sig_s[:, None, :])[:, oi, :]

                g_p = jnp.stack([g_pi1_e, g_pi1_ep])[None, :] * B_p
                denom_p = m_pi1 * m_pi1 - s_c
                K_p = (g_p[:, :, None] * g_p[:, None, :]) / denom_p[:, None, None]
                M_p_inv0 = jnp.linalg.inv(I2[None] - 1j * K_p * rho_p[:, None, :])[:, pi_, :]

                g_d1 = jnp.stack([g_a2_1_e, jnp.asarray(0.724, jnp.float64) * g_a2_1_e, g_a2_1_ep])[None, :] * B_d
                g_d2 = jnp.stack([g_a2_2_e, jnp.asarray(0.724, jnp.float64) * g_a2_2_e, g_a2_2_ep])[None, :] * B_d
                d_d1, d_d2 = m_a2_1 * m_a2_1 - s_c, m_a2_2 * m_a2_2 - s_c
                K_d = (g_d1[:, :, None] * g_d1[:, None, :]) / d_d1[:, None, None] + (g_d2[:, :, None] * g_d2[:, None, :]) / d_d2[:, None, None]
                M_d_inv0 = jnp.linalg.inv(I3[None] - 1j * K_d * rho_d[:, None, :])[:, oi, :]

                n_s_per_r = 1 + 2 * (pvec_s + 1) + 1
                s_loc = loc_blk[: 2 * n_s_per_r].reshape(2, n_s_per_r)
                p_loc = loc_blk[2 * n_s_per_r : 2 * n_s_per_r + 8].reshape(2, 4)
                d_loc = loc_blk[2 * n_s_per_r + 8 :].reshape(2, 21)

                P_s = (s_loc[:, 0:1, None] * g_s[None, None, :]) / denom_s[None, :, None]
                bg_s = s_loc[:, 1:2] + 1j * s_loc[:, 2:3]
                if pvec_s >= 1:
                    bg_s = bg_s + (s_loc[:, 3:4] + 1j * s_loc[:, 4:5]) * z_s[None, :]
                if pvec_s >= 2:
                    bg_s = bg_s + (s_loc[:, 5:6] + 1j * s_loc[:, 6:7]) * z_s2[None, :]
                P_s = P_s.at[:, :, oi].add(bg_s)
                A_s = ps_sqrt[None, :] * jnp.einsum("mj,rmj->rm", M_s_inv0, P_s) * jnp.exp(1j * s_loc[:, -1:])

                F_p0_u = jnp.einsum("mj,mj->m", M_p_inv0, g_p / denom_p[:, None])
                A_p = ps_sqrt[None, None, :] * p_loc[:, :3, None] * F_p0_u[None, None, :] * jnp.exp(1j * p_loc[:, 3:4, None])

                d_m = d_loc[:, :20].reshape(2, 5, 4)
                F_d_b1 = jnp.einsum("mj,mj->m", M_d_inv0, g_d1 / d_d1[:, None])
                F_d_b2 = jnp.einsum("mj,mj->m", M_d_inv0, g_d2 / d_d2[:, None])
                F_d_bg = M_d_inv0[:, oi] * B_d[:, oi]
                F_d0 = (
                    d_m[:, :, 0:1] * F_d_b1[None, None, :]
                    + (d_m[:, :, 1:2] * jnp.exp(1j * d_loc[:, 20:21, None])) * F_d_b2[None, None, :]
                    + (d_m[:, :, 2:3] + 1j * d_m[:, :, 3:4]) * F_d_bg[None, None, :]
                )
                A_d = ps_sqrt[None, None, :] * F_d0

                A = jnp.concatenate([
                    jnp.concatenate([A_s[0:1], A_p[0], A_d[0]], axis=0),
                    jnp.concatenate([A_s[1:2], A_p[1], A_d[1]], axis=0),
                ], axis=0).T
                RR = A.real[:, :, None] * A.real[:, None, :] + A.imag[:, :, None] * A.imag[:, None, :]
                H_mod = jnp.einsum("kij,mij->mk", C_f64, RR)
                return A, H_mod

            def chi2_with_data(x, H_obs):
                _, H_mod = eval_amps_and_moms(x)
                delta = H_mod - H_obs
                mom = jnp.einsum("mi,mij,mj->", delta, W_t, delta)
                d_pr = x[:n_sh][p_idx] - p_mu
                pen = jnp.sum(d_pr * d_pr * p_is2)
                return mom, pen

            entry_ids, weights, H_draws = _load_mcmc_draws_for_channel_tbin(
                ch_mcmc_meta[cn], tb, moment_names, target_entries, burn_in=burn_in
            )
            N = len(entry_ids)
            sh_t = np.clip((x_free_nom[:n_sh] - sh_lo) / (sh_hi - sh_lo), 1e-6, 1 - 1e-6)
            u_nom = jnp.asarray(np.concatenate([np.log(sh_t / (1.0 - sh_t)), x_free_nom[n_sh:] / loc_scales]), jnp.float64)
            lbfgs = optax.lbfgs()

            def fit_draw(H_obs):
                loss = lambda u: sum(chi2_with_data(unpack64(u), H_obs))
                vg = jax.value_and_grad(loss)
                st = lbfgs.init(u_nom)
                v0, _ = vg(u_nom)
                bu, bv = u_nom, jnp.where(jnp.isfinite(v0), v0, 1e18)
                def step(c, _):
                    u, st, bu, bv = c
                    v, g = vg(u)
                    g = jnp.where(jnp.isfinite(g), g, 0.0)
                    upd, stn = lbfgs.update(g, st, u, value=v, grad=g, value_fn=loss)
                    un = optax.apply_updates(u, upd)
                    ok = jnp.isfinite(v) & jnp.all(jnp.isfinite(un))
                    u = jnp.where(ok, un, u)
                    st = jax.tree.map(lambda a, b: jnp.where(ok, a, b), stn, st)
                    imp = jnp.isfinite(v) & (v < bv)
                    return (u, st, jnp.where(imp, u, bu), jnp.where(imp, v, bv)), bv
                (_, _, bu, _), _ = jax.lax.scan(step, (u_nom, st, bu, bv), None, length=n_lbfgs_steps)
                xf = unpack64(bu)
                mom, pen = chi2_with_data(xf, H_obs)
                A_d, H_d = eval_amps_and_moms(xf)
                return xf, mom, pen, A_d, H_d

            gprog.update(label, completed=0, info=f"{N} draws {n_dev}g")
            fit_pmap = jax.pmap(jax.vmap(fit_draw))
            chunk_total = max(n_dev, min(100 * n_dev, N))
            xs_all, moms_all, pens_all, As_all, Hs_all = [], [], [], [], []
            for s0 in range(0, N, chunk_total):
                H_chunk = H_draws[s0 : s0 + chunk_total]
                n_real = len(H_chunk)
                per_dev = (n_real + n_dev - 1) // n_dev
                n_pad = per_dev * n_dev - n_real
                if n_pad > 0:
                    H_chunk = np.concatenate([H_chunk, np.repeat(H_chunk[-1:], n_pad, axis=0)], axis=0)
                H_sh = jnp.asarray(H_chunk.reshape(n_dev, per_dev, *H_chunk.shape[1:]), jnp.float64)
                xf, mom, pen, A_d, H_d = fit_pmap(H_sh)
                xs_all.append(np.asarray(xf).reshape(n_real + n_pad, -1)[:n_real])
                moms_all.append(np.asarray(mom).reshape(n_real + n_pad)[:n_real])
                pens_all.append(np.asarray(pen).reshape(n_real + n_pad)[:n_real])
                As_all.append(np.asarray(A_d).reshape(n_real + n_pad, *A_d.shape[2:])[:n_real])
                Hs_all.append(np.asarray(H_d).reshape(n_real + n_pad, *H_d.shape[2:])[:n_real])

            xs_np = np.concatenate(xs_all, axis=0)
            moms_np = np.concatenate(moms_all, axis=0)
            pens_np = np.concatenate(pens_all, axis=0)
            tot_np = moms_np + pens_np
            As_np = np.concatenate(As_all, axis=0)
            Hs_np = np.concatenate(Hs_all, axis=0)
            valid_np = np.isfinite(tot_np)

            # Write mcmc_propagated.root matching MCMCFitter.cpp schema
            A_nom, H_nom = eval_amps_and_moms(jnp.asarray(x_free_nom, jnp.float64))
            A_nom_np, H_nom_np = np.asarray(A_nom), np.asarray(H_nom)
            n_m = len(masses_np)
            out_path = out_root / cn / tb / "mcmc" / "mcmc_propagated.root"
            out_path.parent.mkdir(parents=True, exist_ok=True)

            cp = {n: np.array([float(v)], np.float64) for n, v in zip(free_par_names, x_free_nom)}
            cp.update({f"{n}_error": np.array([float(e)], np.float64) for n, e in zip(free_par_names, e_free_nom)})
            cp["MD_shared_a0_980_g_a0_980_etaprimepi"] = np.array([g_a0_ep_nom], np.float64)
            cp["MD_shared_a0_980_g_a0_980_etaprimepi_error"] = np.array([0.0], np.float64)

            cr = {"mass_bin": masses_np}
            for (r, l_v, m_v), ai in AMP_INDEX.items():
                cr[f"{r}_{l_v}_{m_v}"] = np.abs(A_nom_np[:, ai]).astype(np.float64)
                cr[f"{r}phi_{l_v}_{m_v}"] = np.angle(A_nom_np[:, ai]).astype(np.float64)
            for k, mn in enumerate(moment_names):
                cr[mn] = H_nom_np[:, k].astype(np.float64)

            mp = {"mcmc_entry": entry_ids, "weight": weights}
            for i, n in enumerate(free_par_names):
                mp[n] = xs_np[:, i]
            mp["MD_shared_a0_980_g_a0_980_etaprimepi"] = np.full(N, g_a0_ep_nom, dtype=np.float64)
            mp.update({
                "chi2": tot_np, "moments_chi2": moms_np, "constraint_penalty": pens_np,
                "Status": np.where(valid_np, 0, 1).astype(np.int32),
                "isValid": valid_np.astype(np.bool_),
                "isValidError": valid_np.astype(np.bool_),
                "atLimit": np.zeros(N, dtype=np.bool_),
            })
            mc = {
                "mcmc_entry": entry_ids, "weight": weights,
                "chi2": tot_np, "moments_chi2": moms_np, "constraint_penalty": pens_np,
                "Status": np.where(valid_np, 0, 1).astype(np.int32),
                "isValid": valid_np.astype(np.bool_),
                "isValidError": valid_np.astype(np.bool_),
                "atLimit": np.zeros(N, dtype=np.bool_),
            }
            mr = {
                "mcmc_entry": np.repeat(entry_ids, n_m),
                "weight": np.repeat(weights, n_m),
                "mass_bin": np.tile(masses_np, N),
            }
            for (r, l_v, m_v), ai in AMP_INDEX.items():
                wa = As_np[:, :, ai].reshape(-1)
                mr[f"{r}_{l_v}_{m_v}"] = np.abs(wa).astype(np.float64)
                mr[f"{r}phi_{l_v}_{m_v}"] = np.angle(wa).astype(np.float64)
            for k, mn in enumerate(moment_names):
                mr[mn] = Hs_np[:, :, k].reshape(-1).astype(np.float64)

            with uproot.recreate(str(out_path)) as fout:
                fout.mktree("central_params", cp)
                fout.mktree("central_chi2", {
                    "chi2": np.array([c_chi2], np.float64),
                    "moments_chi2": np.array([c_chi2], np.float64),
                    "constraint_penalty": np.array([0.0], np.float64),
                    "Status": np.array([0], np.int32),
                    "isValid": np.array([True], np.bool_),
                    "isValidError": np.array([True], np.bool_),
                    "atLimit": np.array([False], np.bool_),
                    "seed": np.array([0], np.int32),
                })
                fout.mktree("central_result", cr)
                fout.mktree("mcmc_params", mp)
                fout.mktree("mcmc_chi2", mc)
                fout.mktree("mcmc_result", mr)

            dt = time.perf_counter() - t0
            med = float(np.nanmedian(tot_np))
            n_ok = int(valid_np.sum())
            gprog.update(label, completed=1, info=f"{n_ok}/{N} med={med:.1f} {dt:.1f}s")
            out_summary[label] = {"n_draws": N, "n_valid": n_ok, "median_chi2": med, "time_s": dt, "output_file": str(out_path)}

    if HAS_RICH and _CONSOLE is not None:
        from rich import box
        from rich.table import Table

        tbl = Table(title="Coupled-Channel Propagation Summary (JAX GPU)", box=box.ROUNDED, header_style="bold cyan", expand=False)
        tbl.add_column("Block", style="bold", no_wrap=True)
        tbl.add_column("Valid", justify="right", no_wrap=True)
        tbl.add_column("Median chi2", justify="right", no_wrap=True)
        tbl.add_column("Time", justify="right", no_wrap=True)
        for lbl, r in out_summary.items():
            tbl.add_row(lbl, f"{r['n_valid']}/{r['n_draws']}", f"{r['median_chi2']:.2f}", f"{r['time_s']:.1f} s")
        _CONSOLE.print(tbl)
        _CONSOLE.print(f"[bold cyan]Output Dir:[/bold cyan] {out_root}")
    else:
        print("\n=== Coupled-Channel Propagation Summary (JAX GPU) ===", flush=True)
        for lbl, r in out_summary.items():
            print(f"  {lbl}: {r['n_valid']}/{r['n_draws']} | med={r['median_chi2']:.2f} | {r['time_s']:.1f}s", flush=True)

    return {"success": True, "blocks": out_summary}


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description="100% GPU Coupled-Channel S2 K-matrix/P-vector fitter (zero Minuit2).")
    ap.add_argument("config", help="Path to Coupled-Channel YAML config.")
    ap.add_argument("--brufit-moments", required=True, help="Path to dumped ConfigureAmpsNoValues(2,2,2) formulas.")
    ap.add_argument("--out-root", default=None, help="Output CoupledResults_*.root path.")
    ap.add_argument("--cache", default=None, help="Optional .npz data cache path.")
    ap.add_argument("--seeds-per-gpu", type=int, default=512)
    ap.add_argument("--n-adam", type=int, default=2000)
    args = ap.parse_args()
    run_gpu_coupled_s2(
        args.config, args.brufit_moments,
        out_root_path=args.out_root, cache_path=args.cache,
        seeds_per_gpu=args.seeds_per_gpu, n_adam=args.n_adam,
    )
