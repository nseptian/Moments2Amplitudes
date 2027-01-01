"""
General YAML-driven K-matrix / P-vector JAX model builder.

Supports arbitrary:
  - Number of resonances (poles) per wave (1, 2, ...).
  - ``pvec_order`` per wave (and per channel for coupled-channel fits): ``-1`` (pure pole), ``0``, ``1``, ``2``, ...
  - ``cm=true`` (threshold-subtracted Chew-Mandelstam loop) or ``cm=false`` (``i * rho``).
  - Coupling ratios ``r_KK``, ``r_etaprimepi``, ``r_etapi`` (always anchored to ``etapi``).
  - ``mass_limits``, ``g_*_limits``, ``*_fixed``, and ``gaussian_constraints`` straight from YAML.

Matches ``include/FitInternalUtils.h`` parameter naming and phase conventions:
  - 1-pole wave: ``MD_shared{a,b}_{tag}_globalphase`` rotates the full wave amplitude.
  - Multi-pole wave: ``MD_shared{a,b}_{tag}_globalphase`` rotates the second/last pole
    inside the P-vector (matching the fixed ``phase_{last_res} = 0`` substitution).
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import yaml

from .jax_joint import (
    MASS_ETA,
    MASS_ETAP,
    MASS_KP,
    MASS_PI0,
    _barrier_np,
    _cm_sigma_np,
    _rho_np,
)


def parse_formula_kv(formula: str) -> Dict[str, str]:
    return {
        m.group(1): m.group(2).strip()
        for m in re.finditer(r"([A-Za-z_]\w*)\s*=\s*([^,)\s]+)", formula or "")
    }


def wave_tag_from_resonances(res_names: Sequence[str]) -> str:
    """
    Reproduce C++ ``ParameterManager`` wave tags:
      - ``['a0_980']`` -> ``'a0_980'``
      - ``['a0_980', 'a0_1450']`` -> ``'a0_980_1450'``
      - ``['a2_1320', 'a2_1700']`` -> ``'a2_1320_1700'``
    """
    if not res_names:
        return "wave"
    first = str(res_names[0])
    if len(res_names) == 1:
        return first
    base_prefix = first.split("_", 1)[0] + "_"
    parts = [first]
    for rn in res_names[1:]:
        rs = str(rn)
        if rs.startswith(base_prefix):
            parts.append(rs[len(base_prefix) :])
        else:
            parts.append(rs)
    return "_".join(parts)


def parse_waves_spec_from_yaml(
    config_path: str | Path,
    *,
    coupled_channels: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    """
    Parse ``waves`` from YAML into a general JAX-friendly specification.

    If ``coupled_channels`` is provided (e.g. ``["etapi", "etaprimepi"]``), free
    ``g_<res>_etaprimepi`` couplings (unless ``g_etaprimepi_fixed: true``) are
    added to the shared parameter vector; otherwise fixed ``r_etaprimepi`` ratios
    relative to ``g_<res>_etapi`` are used.
    """
    raw = yaml.safe_load(Path(config_path).read_text()) or {}
    waves_raw = sorted(raw.get("waves") or [], key=lambda w: int(w["l"]))
    is_coupled = coupled_channels is not None and len(coupled_channels) > 1

    wave_specs: List[Dict[str, Any]] = []
    shared_names: List[str] = []
    shared_init: List[float] = []
    shared_lo: List[float] = []
    shared_hi: List[float] = []
    shared_scales: List[float] = []
    priors_idx: List[int] = []
    priors_mu: List[float] = []
    priors_inv_sig2: List[float] = []
    fixed_shared: Dict[str, float] = {}

    def _add_shared_param(pname: str, val: float, lim: Sequence[float], scale: float, gc_entry: Any):
        idx = len(shared_names)
        shared_names.append(pname)
        shared_init.append(float(val))
        shared_lo.append(float(lim[0]))
        shared_hi.append(float(lim[1]))
        shared_scales.append(float(scale))
        if gc_entry is not None:
            mu, sig = (gc_entry["mean"], gc_entry["sigma"]) if isinstance(gc_entry, dict) else (gc_entry[0], gc_entry[1])
            priors_idx.append(idx)
            priors_mu.append(float(mu))
            priors_inv_sig2.append(1.0 / (float(sig) ** 2))
        return idx

    for w in waves_raw:
        ell = int(w["l"])
        if ell not in (0, 1, 2):
            raise ValueError(f"Unsupported wave L={ell}; jax_model supports L in [0, 1, 2].")
        formula = str(w.get("formula") or "")
        kv = parse_formula_kv(formula)
        res_list = w.get("resonances") or []
        if not res_list:
            raise ValueError(f"Wave L={ell} has no resonances defined.")
        res_names = [str(r["name"]) for r in res_list]
        tag = wave_tag_from_resonances(res_names)

        # Channel list: if r_KK is present or L in (0, 2) by default, use 3-channel (etapi, KK, etaprimepi);
        # P-wave without r_KK uses 2-channel (etapi, etaprimepi).
        has_kk = ("r_KK" in kv) or (ell in (0, 2))
        channels = ("etapi", "KK", "etaprimepi") if has_kk else ("etapi", "etaprimepi")
        use_cm_default = "true" if ell == 0 else "false"
        use_cm = kv.get("cm", use_cm_default).lower() == "true"
        pvec_order = int(kv.get("pvec_order", -1))

        pole_specs: List[Dict[str, Any]] = []
        for r in res_list:
            rn = str(r["name"])
            gc = r.get("gaussian_constraints") or {}
            m_val = float(r["mass"])
            m_fix = bool(r.get("mass_fixed", False))
            m_lim = r.get("mass_limits", [max(0.3, m_val - 0.5), m_val + 0.5])
            if m_fix:
                m_idx = None
                fixed_shared[f"MD_shared_{tag}_Mass_{rn}"] = m_val
            else:
                m_idx = _add_shared_param(f"MD_shared_{tag}_Mass_{rn}", m_val, m_lim, 0.05, gc.get("mass"))

            g_e_val = float(r["g_etapi"])
            g_e_fix = bool(r.get("g_etapi_fixed", False))
            g_e_lim = r.get("g_etapi_limits", [0.05, 2.0])
            if g_e_fix:
                g_e_idx = None
                fixed_shared[f"MD_shared_{tag}_g_{rn}_etapi"] = g_e_val
            else:
                g_e_idx = _add_shared_param(f"MD_shared_{tag}_g_{rn}_etapi", g_e_val, g_e_lim, 0.10, gc.get("g_etapi"))

            # Ratios for fixed channels (anchored to g_etapi)
            r_kk = float(kv["r_KK"]) if "r_KK" in kv else (0.892 if ell == 0 else 0.724)
            r_ep = float(kv["r_etaprimepi"]) if "r_etaprimepi" in kv else (0.587 if ell == 0 else (1.60 if ell == 1 else 0.444))

            g_ep_idx: Optional[int] = None
            g_ep_fixed_val: Optional[float] = None
            if is_coupled:
                if bool(r.get("g_etaprimepi_fixed", False)):
                    g_ep_fixed_val = float(r.get("g_etaprimepi", g_e_val * r_ep))
                    fixed_shared[f"MD_shared_{tag}_g_{rn}_etaprimepi"] = g_ep_fixed_val
                else:
                    g_ep_val = float(r.get("g_etaprimepi", g_e_val * r_ep))
                    g_ep_lim = r.get("g_etaprimepi_limits", [0.01, 2.5])
                    g_ep_idx = _add_shared_param(
                        f"MD_shared_{tag}_g_{rn}_etaprimepi",
                        g_ep_val,
                        g_ep_lim,
                        0.15,
                        gc.get("g_etaprimepi"),
                    )

            pole_specs.append({
                "name": rn,
                "m_idx": m_idx,
                "m_val": m_val,
                "g_etapi_idx": g_e_idx,
                "g_etapi_val": g_e_val,
                "r_KK": r_kk,
                "r_etaprimepi": r_ep,
                "g_etaprimepi_idx": g_ep_idx,
                "g_etaprimepi_fixed": g_ep_fixed_val,
            })

        wave_specs.append({
            "l": ell,
            "tag": tag,
            "channels": channels,
            "use_cm": use_cm,
            "pvec_order": pvec_order,
            "poles": pole_specs,
            "res_names": res_names,
        })

    return {
        "waves": wave_specs,
        "shared_names": shared_names,
        "shared_init": np.asarray(shared_init, dtype=np.float64),
        "shared_lo": np.asarray(shared_lo, dtype=np.float64),
        "shared_hi": np.asarray(shared_hi, dtype=np.float64),
        "shared_scales": np.asarray(shared_scales, dtype=np.float64),
        "priors_idx": np.asarray(priors_idx, dtype=np.int32),
        "priors_mu": np.asarray(priors_mu, dtype=np.float64),
        "priors_inv_sig2": np.asarray(priors_inv_sig2, dtype=np.float64),
        "fixed_shared": fixed_shared,
        "is_coupled": is_coupled,
    }


def build_block_local_layout(
    spec: Dict[str, Any],
    *,
    pvec_override: Optional[Dict[int, int]] = None,
    prefix: str = "",
) -> Tuple[List[str], np.ndarray, List[str], List[Dict[str, Any]]]:
    """
    Build local parameter names, scales, and fixed-zero phase names for one
    ``(channel, tbin)`` block.
    """
    names: List[str] = []
    scales: List[float] = []
    fixed_zeros: List[str] = []
    blk_waves: List[Dict[str, Any]] = []
    cursor = 0

    for w in spec["waves"]:
        ell = w["l"]
        tag = w["tag"]
        n_poles = len(w["poles"])
        pvec = int(pvec_override[ell]) if (pvec_override and ell in pvec_override) else int(w["pvec_order"])
        n_bg = 2 * (pvec + 1) if pvec >= 0 else 0
        w_start = cursor
        m_vals = list(range(-ell, ell + 1))

        for refl in ("a", "b"):
            for mv in m_vals:
                for p in w["poles"]:
                    names.append(f"{prefix}MD_{refl}_{ell}_{mv}_{tag}_beta_{p['name']}")
                    scales.append(50.0 if ell == 0 else 40.0)
                for k in range(pvec + 1):
                    sc = (100.0 * (2.5 ** k)) if ell == 0 else (20.0 * (2.0 ** k))
                    names.append(f"{prefix}MD_{refl}_{ell}_{mv}_{tag}_re_{k}")
                    scales.append(sc)
                    names.append(f"{prefix}MD_{refl}_{ell}_{mv}_{tag}_im_{k}")
                    scales.append(sc)
                if n_poles == 1:
                    fixed_zeros.append(f"{prefix}MD_{refl}_{ell}_{mv}_{tag}_phase")
                else:
                    fixed_zeros.append(f"{prefix}MD_{refl}_{ell}_{mv}_{tag}_phase_{w['poles'][-1]['name']}")
            names.append(f"{prefix}MD_shared{refl}_{tag}_globalphase")
            scales.append(np.pi)

        n_per_m = n_poles + n_bg
        w_size = len(names) - w_start
        blk_waves.append({
            "l": ell,
            "n_m": len(m_vals),
            "n_poles": n_poles,
            "pvec_order": pvec,
            "n_bg": n_bg,
            "n_per_m": n_per_m,
            "start": w_start,
            "size": w_size,
        })
        cursor = len(names)

    return names, np.asarray(scales, dtype=np.float64), fixed_zeros, blk_waves


def build_channel_kinematics(
    masses: np.ndarray,
    channel_name: str,
    m1: float,
    m2: float,
    spec: Dict[str, Any],
    dtype,
    eps_imag: float,
    scale: float = 1.0,
) -> Dict[str, Any]:
    """Precompute per-channel complex loop, barrier, phase-space, and conformal-z arrays."""
    import jax.numpy as jnp

    cdtype = jnp.complex128 if dtype == jnp.float64 else jnp.complex64
    m_arr = np.asarray(masses, dtype=np.float64)
    s_np = m_arr * m_arr
    s_c_np = s_np + 1j * eps_imag
    sp_c, sm_c = (m1 + m2) ** 2, (m1 - m2) ** 2
    rho_r = np.where(s_np > sp_c, np.sqrt(np.maximum((s_np - sp_c) * (s_np - sm_c), 0.0)) / s_np, 0.0)
    ps_sqrt = jnp.asarray(np.sqrt(rho_r) * float(scale), dtype=dtype)
    sq_diff, sq_exp = np.sqrt(s_c_np - sp_c), np.sqrt(1.44 - sp_c)
    z_np = (sq_diff - sq_exp) / (sq_diff + sq_exp)

    ch_masses = {
        "etapi": (MASS_ETA, MASS_PI0),
        "KK": (MASS_KP, MASS_KP),
        "etaprimepi": (MASS_ETAP, MASS_PI0),
    }
    wave_kin = {}
    for w in spec["waves"]:
        ell = w["l"]
        chs = w["channels"]
        loops = []
        barriers = []
        for ch in chs:
            cm1, cm2 = ch_masses[ch]
            if w["use_cm"]:
                loops.append(_cm_sigma_np(s_c_np, cm1, cm2))
            else:
                loops.append(1j * _rho_np(s_c_np, cm1, cm2))
            barriers.append(_barrier_np(s_c_np, cm1, cm2, ell))
        oi = chs.index(channel_name)
        wave_kin[ell] = {
            "loop": jnp.asarray(np.stack(loops, axis=-1), dtype=cdtype),
            "barrier": jnp.asarray(np.stack(barriers, axis=-1), dtype=cdtype),
            "out_idx": oi,
            "n_ch": len(chs),
            "eye": jnp.eye(len(chs), dtype=cdtype),
        }

    return {
        "s_c": jnp.asarray(s_c_np, dtype=cdtype),
        "ps_sqrt": ps_sqrt,
        "z": jnp.asarray(z_np, dtype=cdtype),
        "wave_kin": wave_kin,
    }


def eval_block_amplitudes(
    spec: Dict[str, Any],
    blk_waves: Sequence[Dict[str, Any]],
    sh: Any,
    loc: Any,
    ch_kin: Dict[str, Any],
    dtype,
):
    """
    Evaluate all ``A`` amplitudes with shape ``(n_mass, 18)`` for one ``(channel, tbin)`` block
    matching ``AMP_ORDER``.
    """
    import jax.numpy as jnp

    s_c = ch_kin["s_c"]
    ps = ch_kin["ps_sqrt"]
    z = ch_kin["z"]
    n_m_pts = s_c.shape[0]
    wave_parts_a = []
    wave_parts_b = []

    for w, bw in zip(spec["waves"], blk_waves):
        ell = w["l"]
        wk = ch_kin["wave_kin"][ell]
        n_ch = wk["n_ch"]
        oi = wk["out_idx"]
        B = wk["barrier"]
        loop = wk["loop"]
        I_mat = wk["eye"]
        n_poles = bw["n_poles"]
        pvec = bw["pvec_order"]
        n_m = bw["n_m"]
        n_per_m = bw["n_per_m"]

        # Build K-matrix & pole factor vectors
        K = jnp.zeros((n_m_pts, n_ch, n_ch), dtype=s_c.dtype)
        g_list = []
        d_list = []
        for p in w["poles"]:
            m_val = sh[p["m_idx"]] if p["m_idx"] is not None else jnp.asarray(p["m_val"], dtype=dtype)
            g_e = sh[p["g_etapi_idx"]] if p["g_etapi_idx"] is not None else jnp.asarray(p["g_etapi_val"], dtype=dtype)
            g_comps = []
            for ch in w["channels"]:
                if ch == "etapi":
                    g_comps.append(g_e)
                elif ch == "KK":
                    g_comps.append(jnp.asarray(p["r_KK"], dtype=dtype) * g_e)
                elif ch == "etaprimepi":
                    if p["g_etaprimepi_idx"] is not None:
                        g_comps.append(sh[p["g_etaprimepi_idx"]])
                    elif p["g_etaprimepi_fixed"] is not None:
                        g_comps.append(jnp.asarray(p["g_etaprimepi_fixed"], dtype=dtype))
                    else:
                        g_comps.append(jnp.asarray(p["r_etaprimepi"], dtype=dtype) * g_e)
            g_vec = jnp.stack(g_comps)[None, :] * B  # (n_mass, n_ch)
            denom = m_val * m_val - s_c
            K = K + (g_vec[:, :, None] * g_vec[:, None, :]) / denom[:, None, None]
            g_list.append(g_vec)
            d_list.append(denom)

        M_inv0 = jnp.linalg.inv(I_mat[None] - K * loop[:, None, :])[:, oi, :]  # (n_mass, n_ch)
        F_poles = [jnp.einsum("mj,mj->m", M_inv0, g_v / d_v[:, None]) for g_v, d_v in zip(g_list, d_list)]
        F_bg = M_inv0[:, oi] * B[:, oi]

        w_loc = loc[bw["start"] : bw["start"] + bw["size"]].reshape(2, n_m * n_per_m + 1)
        m_params = w_loc[:, :-1].reshape(2, n_m, n_per_m)
        gphase = w_loc[:, -1:]  # (2, 1)

        if n_poles == 1:
            F = m_params[:, :, 0:1] * F_poles[0][None, None, :]
            if pvec >= 0:
                bg = jnp.zeros((2, n_m, n_m_pts), dtype=s_c.dtype)
                z_pow = jnp.ones((1, 1, n_m_pts), dtype=s_c.dtype)
                for k in range(pvec + 1):
                    re_k = m_params[:, :, n_poles + 2 * k : n_poles + 2 * k + 1]
                    im_k = m_params[:, :, n_poles + 2 * k + 1 : n_poles + 2 * k + 2]
                    bg = bg + (re_k + 1j * im_k) * z_pow
                    z_pow = z_pow * z[None, None, :]
                F = F + bg * F_bg[None, None, :]
            A_w = ps[None, None, :] * F * jnp.exp(1j * gphase[:, :, None])
        else:
            # Multi-pole wave: globalphase rotates ONLY the last pole (matching FitInternalUtils.h)
            F = jnp.zeros((2, n_m, n_m_pts), dtype=s_c.dtype)
            for pi_i in range(n_poles):
                coeff = m_params[:, :, pi_i : pi_i + 1]
                if pi_i == n_poles - 1:
                    coeff = coeff * jnp.exp(1j * gphase[:, :, None])
                F = F + coeff * F_poles[pi_i][None, None, :]
            if pvec >= 0:
                bg = jnp.zeros((2, n_m, n_m_pts), dtype=s_c.dtype)
                z_pow = jnp.ones((1, 1, n_m_pts), dtype=s_c.dtype)
                for k in range(pvec + 1):
                    re_k = m_params[:, :, n_poles + 2 * k : n_poles + 2 * k + 1]
                    im_k = m_params[:, :, n_poles + 2 * k + 1 : n_poles + 2 * k + 2]
                    bg = bg + (re_k + 1j * im_k) * z_pow
                    z_pow = z_pow * z[None, None, :]
                F = F + bg * F_bg[None, None, :]
            A_w = ps[None, None, :] * F

        wave_parts_a.append(A_w[0])  # (n_m, n_mass)
        wave_parts_b.append(A_w[1])  # (n_m, n_mass)

    A = jnp.concatenate([jnp.concatenate(wave_parts_a, axis=0), jnp.concatenate(wave_parts_b, axis=0)], axis=0).T
    return A
