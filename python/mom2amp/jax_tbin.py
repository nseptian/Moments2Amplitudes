"""
100% GPU JAX solver for:
  1. Individual t-bin K-matrix/P-vector fits (``run_gpu_independent_fit``)
  2. GPU-accelerated MCMC posterior uncertainty propagation (``run_gpu_propagate``)

Both write standard Moments2Amplitudes ROOT files directly:
  - ``<run_dir>/<tbin>/fit/nominal_best.root``
  - ``<run_dir>/<tbin>/mcmc/mcmc_propagated.root``
so ``mom2amp plot``, ``mom2amp summary``, and ``mom2amp cs`` work seamlessly.
"""

from __future__ import annotations

import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

from .jax_joint import (
    AMP_INDEX,
    AMP_ORDER,
    MASS_ETA,
    MASS_ETAP,
    MASS_KP,
    MASS_PI0,
    PRIORS_IDX_S2,
    PRIORS_INV_SIG2_S2,
    PRIORS_MU_S2,
    SHARED_HI_S2,
    SHARED_LO_S2,
    SHARED_NAMES_S2,
    _barrier_np,
    _cm_sigma_np,
    _rho_np,
    load_joint_dataset_cache,
)


def _parse_formula_kv(formula: str) -> Dict[str, str]:
    import re
    return {m.group(1): m.group(2).strip() for m in re.finditer(r"([A-Za-z_]\w*)\s*=\s*([^,)\s]+)", formula or "")}


def _build_tbin_spec_from_yaml(config_path: str | Path) -> Dict[str, Any]:
    """
    Build the exact single-t-bin K-matrix/P-vector parameter spec from YAML
    via the general ``mom2amp.jax_model`` builder (supports arbitrary pole counts,
    ``pvec_order``, ``cm=true/false``, ratios, limits, fixed flags, and priors).
    """
    from .jax_model import build_block_local_layout, parse_waves_spec_from_yaml

    wspec = parse_waves_spec_from_yaml(config_path)
    loc_names, loc_scales, fixed_zeros, blk_waves = build_block_local_layout(wspec)
    sh_names = wspec["shared_names"]
    s_wave = next(w for w in wspec["waves"] if w["l"] == 0)
    return {
        "wave_spec": wspec,
        "blk_waves": blk_waves,
        "has_a0_1450": len(s_wave["poles"]) > 1,
        "s_tag": s_wave["tag"],
        "s_label": "+".join(p["name"] for p in s_wave["poles"]),
        "s_pvec": s_wave["pvec_order"],
        "p_pvec": next((w["pvec_order"] for w in wspec["waves"] if w["l"] == 1), -1),
        "d_pvec": next((w["pvec_order"] for w in wspec["waves"] if w["l"] == 2), -1),
        "shared_names": sh_names,
        "shared_lo": wspec["shared_lo"],
        "shared_hi": wspec["shared_hi"],
        "local_names": loc_names,
        "par_names": sh_names + loc_names,
        "fixed_zero_names": fixed_zeros,
        "fixed_shared": wspec["fixed_shared"],
        "scales": np.concatenate([wspec["shared_scales"], loc_scales]),
        "n_shared": len(sh_names),
        "priors_idx": wspec["priors_idx"],
        "priors_mu": wspec["priors_mu"],
        "priors_inv_sig2": wspec["priors_inv_sig2"],
    }


def _tbin_local_names_and_scales() -> Tuple[List[str], np.ndarray]:
    """Legacy 1-pole a0(980) helper kept for backwards compatibility."""
    names: List[str] = []
    scales: List[float] = []
    for refl in ("a", "b"):
        for suff, sc in (
            ("beta_a0_980", 50.0), ("re_0", 100.0), ("im_0", 100.0),
            ("re_1", 300.0), ("im_1", 300.0), ("re_2", 500.0), ("im_2", 500.0),
        ):
            names.append(f"MD_{refl}_0_0_a0_980_{suff}")
            scales.append(sc)
        names.append(f"MD_shared{refl}_a0_980_globalphase")
        scales.append(np.pi)
    for refl in ("a", "b"):
        for m in (-1, 0, 1):
            names.append(f"MD_{refl}_1_{m}_pi1_1600_beta_pi1_1600")
            scales.append(40.0)
        names.append(f"MD_shared{refl}_pi1_1600_globalphase")
        scales.append(np.pi)
    for refl in ("a", "b"):
        for m in (-2, -1, 0, 1, 2):
            for suff, sc in (("beta_a2_1320", 40.0), ("beta_a2_1700", 40.0), ("re_0", 20.0), ("im_0", 20.0)):
                names.append(f"MD_{refl}_2_{m}_a2_1320_1700_{suff}")
                scales.append(sc)
        names.append(f"MD_shared{refl}_a2_1320_1700_globalphase")
        scales.append(np.pi)
    return names, np.asarray(scales, dtype=np.float64)


def _make_single_tbin_free_chi2(
    data: Dict[str, np.ndarray],
    ti: int,
    dtype,
    eps_imag: float,
    spec: Optional[Dict[str, Any]] = None,
):
    """Exact single-t-bin chi2 + amp/moment evaluator in JAX (1-pole a0(980) or 2-pole a0(980)+a0(1450))."""
    import jax.numpy as jnp

    if spec is not None and "wave_spec" in spec:
        from .jax_model import build_channel_kinematics, eval_block_amplitudes

        wspec = spec["wave_spec"]
        blk_waves = spec["blk_waves"]
        n_sh = int(spec["n_shared"])
        ch_kin = build_channel_kinematics(data["masses"], "etapi", MASS_ETA, MASS_PI0, wspec, dtype, eps_imag)
        C = jnp.asarray(data["C"], dtype=dtype)
        H_t = jnp.asarray(data["H_data"][ti], dtype=dtype)
        W_t = jnp.asarray(data["W_inv"][ti], dtype=dtype)
        p_idx = jnp.asarray(spec["priors_idx"])
        p_mu = jnp.asarray(spec["priors_mu"], dtype=dtype)
        p_is2 = jnp.asarray(spec["priors_inv_sig2"], dtype=dtype)

        def eval_amps_and_moms(x):
            A = eval_block_amplitudes(wspec, blk_waves, x[:n_sh], x[n_sh:], ch_kin, dtype)
            RR = A.real[:, :, None] * A.real[:, None, :] + A.imag[:, :, None] * A.imag[:, None, :]
            H_mod = jnp.einsum("kij,mij->mk", C, RR)
            return A, H_mod

        def chi2_with_data(x, H_obs):
            _, H_mod = eval_amps_and_moms(x)
            delta = H_mod - H_obs
            mom = jnp.einsum("mi,mij,mj->", delta, W_t, delta)
            d_pr = x[:n_sh][p_idx] - p_mu
            pen = jnp.sum(d_pr * d_pr * p_is2)
            return mom, pen

        def chi2_fn(x):
            mom, pen = chi2_with_data(x, H_t)
            return mom + pen

        return chi2_fn, chi2_with_data, eval_amps_and_moms

    has_a0_1450 = bool(spec["has_a0_1450"]) if spec is not None else False
    n_sh = int(spec["n_shared"]) if spec is not None else 8

    cdtype = jnp.complex128 if dtype == jnp.float64 else jnp.complex64
    masses_np = data["masses"].astype(np.float64)
    s_np = masses_np * masses_np
    s_c_np = s_np + 1j * eps_imag
    sp_e, sm_e = (MASS_ETA + MASS_PI0) ** 2, (MASS_ETA - MASS_PI0) ** 2
    rho_real = np.where(s_np > sp_e, np.sqrt(np.maximum((s_np - sp_e) * (s_np - sm_e), 0.0)) / s_np, 0.0)
    ps_sqrt = jnp.asarray(np.sqrt(rho_real), dtype=dtype)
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
    H_t = jnp.asarray(data["H_data"][ti], dtype=dtype)
    W_t = jnp.asarray(data["W_inv"][ti], dtype=dtype)
    I3, I2 = jnp.eye(3, dtype=cdtype), jnp.eye(2, dtype=cdtype)
    r_s = jnp.asarray(spec["r_s"] if spec is not None else [1.0, 0.892, 0.587], dtype=dtype)
    r_p = jnp.asarray(spec["r_p"] if spec is not None else [1.0, 1.60], dtype=dtype)
    r_d = jnp.asarray(spec["r_d"] if spec is not None else [1.0, 0.724, 0.444], dtype=dtype)
    p_idx = jnp.asarray(spec["priors_idx"] if spec is not None else PRIORS_IDX_S2)
    p_mu = jnp.asarray(spec["priors_mu"] if spec is not None else PRIORS_MU_S2, dtype=dtype)
    p_is2 = jnp.asarray(spec["priors_inv_sig2"] if spec is not None else PRIORS_INV_SIG2_S2, dtype=dtype)

    def eval_amps_and_moms(x):
        sh, loc = x[:n_sh], x[n_sh:]
        if has_a0_1450:
            m_a0, g_a0, m_a0_2, g_a0_2, m_pi1, g_pi1, m_a2_1, g_a2_1, m_a2_2, g_a2_2 = sh
            g_s1, g_s2 = g_a0 * r_s, g_a0_2 * r_s
            d_s1, d_s2 = m_a0 * m_a0 - s_c, m_a0_2 * m_a0_2 - s_c
            K_s = (g_s1[None, :, None] * g_s1[None, None, :]) / d_s1[:, None, None] + (g_s2[None, :, None] * g_s2[None, None, :]) / d_s2[:, None, None]
            M_s_inv0 = jnp.linalg.inv(I3[None] - K_s * sig_s[:, None, :])[:, 0, :]
            s_loc, p_loc, d_loc = loc[:18].reshape(2, 9), loc[18:26].reshape(2, 4), loc[26:68].reshape(2, 21)
            F_s_b1 = jnp.einsum("mj,mj->m", M_s_inv0, g_s1[None, :] / d_s1[:, None])
            F_s_b2 = jnp.einsum("mj,mj->m", M_s_inv0, g_s2[None, :] / d_s2[:, None])
            bg_s = (
                (s_loc[:, 2:3] + 1j * s_loc[:, 3:4])
                + (s_loc[:, 4:5] + 1j * s_loc[:, 5:6]) * z_s[None, :]
                + (s_loc[:, 6:7] + 1j * s_loc[:, 7:8]) * z_s2[None, :]
            )
            # Matches FitInternalUtils.h: globalphase rotates the second pole (a0_1450) only
            A_s = ps_sqrt[None, :] * (
                s_loc[:, 0:1] * F_s_b1[None, :]
                + (s_loc[:, 1:2] * jnp.exp(1j * s_loc[:, 8:9])) * F_s_b2[None, :]
                + bg_s * M_s_inv0[None, :, 0]
            )
        else:
            m_a0, g_a0, m_pi1, g_pi1, m_a2_1, g_a2_1, m_a2_2, g_a2_2 = sh
            g_s = g_a0 * r_s
            denom_s = m_a0 * m_a0 - s_c
            M_s_inv0 = jnp.linalg.inv(I3[None] - ((g_s[None, :, None] * g_s[None, None, :]) / denom_s[:, None, None]) * sig_s[:, None, :])[:, 0, :]
            s_loc, p_loc, d_loc = loc[:16].reshape(2, 8), loc[16:24].reshape(2, 4), loc[24:66].reshape(2, 21)
            P_s = (s_loc[:, 0:1, None] * g_s[None, None, :]) / denom_s[None, :, None]
            bg_s = (
                (s_loc[:, 1:2] + 1j * s_loc[:, 2:3])
                + (s_loc[:, 3:4] + 1j * s_loc[:, 4:5]) * z_s[None, :]
                + (s_loc[:, 5:6] + 1j * s_loc[:, 6:7]) * z_s2[None, :]
            )
            P_s = P_s.at[:, :, 0].add(bg_s)
            A_s = ps_sqrt[None, :] * jnp.einsum("mj,rmj->rm", M_s_inv0, P_s) * jnp.exp(1j * s_loc[:, 7:8])

        g_p = (g_pi1 * r_p)[None, :] * B_p
        denom_p = m_pi1 * m_pi1 - s_c
        M_p_inv0 = jnp.linalg.inv(I2[None] - 1j * ((g_p[:, :, None] * g_p[:, None, :]) / denom_p[:, None, None]) * rho_p[:, None, :])[:, 0, :]
        g_d1, g_d2 = (g_a2_1 * r_d)[None, :] * B_d, (g_a2_2 * r_d)[None, :] * B_d
        d_d1, d_d2 = m_a2_1 * m_a2_1 - s_c, m_a2_2 * m_a2_2 - s_c
        K_d = (g_d1[:, :, None] * g_d1[:, None, :]) / d_d1[:, None, None] + (g_d2[:, :, None] * g_d2[:, None, :]) / d_d2[:, None, None]
        M_d_inv0 = jnp.linalg.inv(I3[None] - 1j * K_d * rho_d[:, None, :])[:, 0, :]

        F_p0_u = jnp.einsum("mj,mj->m", M_p_inv0, g_p / denom_p[:, None])
        A_p = ps_sqrt[None, None, :] * p_loc[:, :3, None] * F_p0_u[None, None, :] * jnp.exp(1j * p_loc[:, 3:4, None])
        d_m = d_loc[:, :20].reshape(2, 5, 4)
        F_d_b1 = jnp.einsum("mj,mj->m", M_d_inv0, g_d1 / d_d1[:, None])
        F_d_b2 = jnp.einsum("mj,mj->m", M_d_inv0, g_d2 / d_d2[:, None])
        F_d_bg = M_d_inv0[:, 0] * B_d[:, 0]
        F_d0 = (
            d_m[:, :, 0:1] * F_d_b1[None, None, :]
            + (d_m[:, :, 1:2] * jnp.exp(1j * d_loc[:, 20:21, None])) * F_d_b2[None, None, :]
            + (d_m[:, :, 2:3] + 1j * d_m[:, :, 3:4]) * F_d_bg[None, None, :]
        )
        A_d = ps_sqrt[None, None, :] * F_d0
        A = jnp.concatenate([jnp.concatenate([A_s[0:1], A_p[0], A_d[0]]), jnp.concatenate([A_s[1:2], A_p[1], A_d[1]])]).T
        RR = A.real[:, :, None] * A.real[:, None, :] + A.imag[:, :, None] * A.imag[:, None, :]
        H_mod = jnp.einsum("kij,mij->mk", C, RR)
        return A, H_mod

    def chi2_with_data(x, H_obs):
        _, H_mod = eval_amps_and_moms(x)
        delta = H_mod - H_obs
        mom = jnp.einsum("mi,mij,mj->", delta, W_t, delta)
        d_pr = x[:n_sh][p_idx] - p_mu
        pen = jnp.sum(d_pr * d_pr * p_is2)
        return mom, pen

    def chi2_fn(x):
        mom, pen = chi2_with_data(x, H_t)
        return mom + pen

    return chi2_fn, chi2_with_data, eval_amps_and_moms


def _write_nominal_root(
    out_path: Path,
    par_names: Sequence[str],
    vals: np.ndarray,
    errs: np.ndarray,
    masses: np.ndarray,
    A: np.ndarray,
    H_mod: np.ndarray,
    moment_names: Sequence[str],
    chi2_val: float,
    is_valid: bool,
    at_limit: bool,
    status: int,
    fixed_zero_names: Optional[Sequence[str]] = None,
) -> Path:
    import uproot

    out_path.parent.mkdir(parents=True, exist_ok=True)
    all_p = {}
    for n, v, e in zip(par_names, vals, errs):
        all_p[n] = np.array([float(v)], dtype=np.float64)
        all_p[f"{n}_error"] = np.array([float(e)], dtype=np.float64)
    for fn in (fixed_zero_names or ()):
        if fn not in all_p:
            all_p[fn] = np.array([0.0], dtype=np.float64)
            all_p[f"{fn}_error"] = np.array([0.0], dtype=np.float64)

    res_d: Dict[str, np.ndarray] = {"mass_bin": np.asarray(masses, dtype=np.float64)}
    for (r, l_v, m_v), ai in AMP_INDEX.items():
        w_arr = A[:, ai]
        res_d[f"{r}_{l_v}_{m_v}"] = np.abs(w_arr).astype(np.float64)
        res_d[f"{r}phi_{l_v}_{m_v}"] = np.angle(w_arr).astype(np.float64)
    for k, mn in enumerate(moment_names):
        res_d[mn] = H_mod[:, k].astype(np.float64)

    with uproot.recreate(str(out_path)) as fout:
        fout.mktree("all_params", all_p)
        fout.mktree("chi2", {
            "chi2": np.array([float(chi2_val)], dtype=np.float64),
            "isValid": np.array([bool(is_valid)], dtype=np.bool_),
            "isValidError": np.array([bool(is_valid)], dtype=np.bool_),
            "atLimit": np.array([bool(at_limit)], dtype=np.bool_),
            "Status": np.array([int(status)], dtype=np.int32),
        })
        fout.mktree("result", res_d)
    return out_path


def run_gpu_independent_fit(
    config_path: str | Path,
    brufit_moments_path: str | Path,
    *,
    run_dir: Optional[str | Path] = None,
    tbins: Optional[Sequence[str]] = None,
    cache_path: Optional[str | Path] = None,
    n_starts: int = 2048,
    n_adam: int = 1200,
    n_lbfgs_top: int = 64,
    n_lbfgs_steps: int = 600,
    rng_seed: int = 20261231,
) -> Dict[str, Any]:
    """Run independent per-t-bin 100%-GPU fits (zero Minuit2) and write ``nominal_best.root``."""
    import jax
    import jax.numpy as jnp
    import optax
    from common.ui import GPUStageProgress, print_header
    from .config import load_config

    jax.config.update("jax_enable_x64", True)
    cfg = load_config(config_path)
    out_root = Path(run_dir or cfg.multi_start.output_dir or f"logs_{cfg.project.name}")
    if not out_root.is_absolute():
        out_root = Path.cwd() / out_root

    print(f"[JAX-TBIN] Loading dataset (cache={cache_path})...", flush=True)
    data = load_joint_dataset_cache(config_path, brufit_moments_path, cache_path=cache_path)
    all_tbins = [str(t) for t in data["tbins"]]
    target_tbins = list(tbins) if tbins else all_tbins
    moment_names = [str(m) for m in data["moment_names"]]
    spec = _build_tbin_spec_from_yaml(config_path)
    par_names = spec["par_names"]
    sh_lo = spec["shared_lo"]
    sh_hi = spec["shared_hi"]
    scales = spec["scales"]
    n_sh = int(spec["n_shared"])
    D = len(par_names)
    s_label = "a0(980)+a0(1450)" if spec["has_a0_1450"] else "a0(980)"
    devices = jax.devices()
    n_dev = len(devices)
    per_dev_adam = max(1, (int(n_starts) + n_dev - 1) // n_dev)
    total_starts = per_dev_adam * n_dev
    per_dev_lbfgs = max(1, (int(n_lbfgs_top) + n_dev - 1) // n_dev)
    total_lbfgs = per_dev_lbfgs * n_dev
    chunk_adam = min(200, n_adam)
    chunk_lbfgs = min(150, n_lbfgs_steps)
    stage_total = n_adam + n_lbfgs_steps + 1

    print_header(
        "Moments2Amplitudes Independent t-Bin Fit (JAX GPU)",
        subtitle="\n".join([
            f"Project:       {cfg.project.name}",
            f"Output Dir:    {out_root}",
            f"Devices ({n_dev}):   {', '.join(d.device_kind + ':' + str(d.id) for d in devices)}",
            f"t-Bins ({len(target_tbins)}):    {', '.join(target_tbins)}",
            f"Model:         S({spec['s_pvec']}):{spec['s_label']}  P({spec['p_pvec']})  D({spec['d_pvec']})",
            f"Params/t-bin:  {D} free ({n_sh} resonance + {D - n_sh} local)",
            f"Execution:     {total_starts} ({n_dev}x{per_dev_adam}) Adam f32 ({n_adam} steps) -> top {total_lbfgs} ({n_dev}x{per_dev_lbfgs}) L-BFGS f64 -> Newton",
        ]),
        style="blue",
    )

    results = {}
    with GPUStageProgress([(tb, stage_total) for tb in target_tbins]) as gprog:
        for tb in target_tbins:
            ti = all_tbins.index(tb)
            t0 = time.perf_counter()
            gprog.update(tb, completed=0, info=f"Adam {total_starts}x{n_dev}g")
            lo32, hi32, sc32 = jnp.asarray(sh_lo, jnp.float32), jnp.asarray(sh_hi, jnp.float32), jnp.asarray(scales[n_sh:], jnp.float32)
            fn32, _, _ = _make_single_tbin_free_chi2(data, ti, jnp.float32, 1e-5, spec=spec)
            l32 = lambda u: fn32(jnp.concatenate([lo32 + (hi32 - lo32) * jax.nn.sigmoid(u[:n_sh]), u[n_sh:] * sc32]))
            vg32 = jax.vmap(jax.value_and_grad(l32))
            sched_adam = optax.cosine_decay_schedule(0.15, n_adam, 0.01)
            opt = optax.chain(optax.clip_by_global_norm(1e4), optax.adam(sched_adam))

            @jax.pmap
            def adam_init(u0_shard):
                return jax.vmap(opt.init)(u0_shard)

            @jax.pmap
            def adam_chunk(u_shard, st_shard):
                def step(c, _):
                    u, st = c
                    v, g = vg32(u)
                    g = jnp.where(jnp.isfinite(g), g, 0.0)
                    upd, st = jax.vmap(opt.update)(g, st, u)
                    return (jax.vmap(optax.apply_updates)(u, upd), st), v
                (uf, stf), h = jax.lax.scan(step, (u_shard, st_shard), None, length=chunk_adam)
                return uf, stf, jnp.where(jnp.isfinite(h[-1]), h[-1], 1e18)

            @jax.pmap
            def adam_chunk_tail(u_shard, st_shard):
                rem = n_adam % chunk_adam
                def step(c, _):
                    u, st = c
                    v, g = vg32(u)
                    g = jnp.where(jnp.isfinite(g), g, 0.0)
                    upd, st = jax.vmap(opt.update)(g, st, u)
                    return (jax.vmap(optax.apply_updates)(u, upd), st), v
                (uf, stf), h = jax.lax.scan(step, (u_shard, st_shard), None, length=rem)
                return uf, stf, jnp.where(jnp.isfinite(h[-1]), h[-1], 1e18)

            u0 = jax.random.normal(jax.random.PRNGKey(rng_seed + ti * 31), (n_dev, per_dev_adam, D), jnp.float32)
            u0 = u0.at[:, :, n_sh:].multiply(1.2)
            u_sh = u0
            st_sh = adam_init(u_sh)

            done_adam = 0
            vf = None
            while done_adam < n_adam:
                step_len = min(chunk_adam, n_adam - done_adam)
                if step_len == chunk_adam:
                    u_sh, st_sh, vf = adam_chunk(u_sh, st_sh)
                else:
                    u_sh, st_sh, vf = adam_chunk_tail(u_sh, st_sh)
                vf.block_until_ready()
                done_adam += step_len
                cur_best = float(np.min(np.asarray(vf)))
                gprog.update(tb, completed=done_adam, info=f"Adam {cur_best:.1f}")

            uf_np = np.asarray(u_sh).reshape(total_starts, D)
            vf_np = np.asarray(vf).reshape(total_starts)
            ord_t = np.argsort(vf_np)
            top_u0 = jnp.asarray(uf_np[ord_t[:total_lbfgs]], jnp.float64)
            gprog.update(tb, completed=n_adam, info=f"LBFGS {total_lbfgs}x{n_dev}g")

            lo64, hi64, sc64 = jnp.asarray(sh_lo, jnp.float64), jnp.asarray(sh_hi, jnp.float64), jnp.asarray(scales[n_sh:], jnp.float64)
            fn64, _, eval64 = _make_single_tbin_free_chi2(data, ti, jnp.float64, 1e-12, spec=spec)
            unpack64 = lambda u: jnp.concatenate([lo64 + (hi64 - lo64) * jax.nn.sigmoid(u[:n_sh]), u[n_sh:] * sc64])
            l64 = lambda u: fn64(unpack64(u))
            vg64 = jax.value_and_grad(l64)
            lbfgs = optax.lbfgs()

            @jax.pmap
            def lb_init_shard(ui_shard):
                def _init_one(ui):
                    st = lbfgs.init(ui)
                    v0, _ = vg64(ui)
                    return st, ui, jnp.where(jnp.isfinite(v0), v0, 1e18)
                return jax.vmap(_init_one)(ui_shard)

            @jax.pmap
            def lb_chunk_shard(u_shard, st_shard, bu_shard, bv_shard):
                def _run_one(ui, st, bu, bv):
                    def step(c, _):
                        u, st, bu, bv = c
                        v, g = vg64(u)
                        g = jnp.where(jnp.isfinite(g), g, 0.0)
                        upd, stn = lbfgs.update(g, st, u, value=v, grad=g, value_fn=l64)
                        un = optax.apply_updates(u, upd)
                        ok = jnp.isfinite(v) & jnp.all(jnp.isfinite(un))
                        u = jnp.where(ok, un, u)
                        st = jax.tree.map(lambda a, b: jnp.where(ok, a, b), stn, st)
                        imp = jnp.isfinite(v) & (v < bv)
                        return (u, st, jnp.where(imp, u, bu), jnp.where(imp, v, bv)), bv
                    (uf, stf, bu, bv), _ = jax.lax.scan(step, (ui, st, bu, bv), None, length=chunk_lbfgs)
                    return uf, stf, bu, bv
                return jax.vmap(_run_one)(u_shard, st_shard, bu_shard, bv_shard)

            @jax.pmap
            def lb_chunk_tail_shard(u_shard, st_shard, bu_shard, bv_shard):
                rem = n_lbfgs_steps % chunk_lbfgs
                def _run_one(ui, st, bu, bv):
                    def step(c, _):
                        u, st, bu, bv = c
                        v, g = vg64(u)
                        g = jnp.where(jnp.isfinite(g), g, 0.0)
                        upd, stn = lbfgs.update(g, st, u, value=v, grad=g, value_fn=l64)
                        un = optax.apply_updates(u, upd)
                        ok = jnp.isfinite(v) & jnp.all(jnp.isfinite(un))
                        u = jnp.where(ok, un, u)
                        st = jax.tree.map(lambda a, b: jnp.where(ok, a, b), stn, st)
                        imp = jnp.isfinite(v) & (v < bv)
                        return (u, st, jnp.where(imp, u, bu), jnp.where(imp, v, bv)), bv
                    (uf, stf, bu, bv), _ = jax.lax.scan(step, (ui, st, bu, bv), None, length=rem)
                    return uf, stf, bu, bv
                return jax.vmap(_run_one)(u_shard, st_shard, bu_shard, bv_shard)

            ul_sh = top_u0.reshape(n_dev, per_dev_lbfgs, D)
            stl_sh, bul_sh, bvl_sh = lb_init_shard(ul_sh)

            done_lb = 0
            while done_lb < n_lbfgs_steps:
                step_len = min(chunk_lbfgs, n_lbfgs_steps - done_lb)
                if step_len == chunk_lbfgs:
                    ul_sh, stl_sh, bul_sh, bvl_sh = lb_chunk_shard(ul_sh, stl_sh, bul_sh, bvl_sh)
                else:
                    ul_sh, stl_sh, bul_sh, bvl_sh = lb_chunk_tail_shard(ul_sh, stl_sh, bul_sh, bvl_sh)
                bvl_sh.block_until_ready()
                done_lb += step_len
                cur_best = float(np.min(np.where(np.isfinite(np.asarray(bvl_sh)), np.asarray(bvl_sh), 1e18)))
                gprog.update(tb, completed=n_adam + done_lb, info=f"LBFGS {cur_best:.2f}")

            up_np = np.asarray(bul_sh).reshape(total_lbfgs, D)
            vp_np = np.where(np.isfinite(np.asarray(bvl_sh).reshape(total_lbfgs)), np.asarray(bvl_sh).reshape(total_lbfgs), 1e18)
            bi = int(np.argmin(vp_np))
            u_cur = jnp.asarray(up_np[bi], jnp.float64)
            gprog.update(tb, completed=n_adam + n_lbfgs_steps, info=f"Newton {float(vp_np[bi]):.2f}")

            # Exact Damped Newton polish
            vg_u, hess_u = jax.jit(jax.value_and_grad(l64)), jax.jit(jax.hessian(l64))
            lam = 1e-6
            for _ in range(20):
                vc, gc = vg_u(u_cur); H = np.asarray(hess_u(u_cur)); H = 0.5 * (H + H.T)
                gn, vn = np.asarray(gc), float(vc)
                try: step = -np.linalg.solve(H + lam * np.eye(D), gn)
                except np.linalg.LinAlgError: lam *= 100.0; continue
                acc = False; alpha = 1.0
                for _ in range(10):
                    ut = u_cur + alpha * jnp.asarray(step); vt = float(l64(ut))
                    if np.isfinite(vt) and vt < vn:
                        u_cur, dv, lam, acc = ut, vn - vt, max(1e-10, lam * 0.3), True; break
                    alpha *= 0.5
                if acc and dv < 1e-9 and float(np.max(np.abs(gn))) < 1e-5: break
                if not acc:
                    lam = min(1e6, lam * 10.0)
                    if lam >= 1e6: break

            x_best = unpack64(u_cur)
            gp = np.asarray(jax.jit(jax.grad(fn64))(x_best))
            Hp = np.asarray(jax.jit(jax.hessian(fn64))(x_best)); Hp = 0.5 * (Hp + Hp.T)
            ev = np.linalg.eigvalsh(Hp); posdef = bool(ev[0] > 0.0)
            errs = np.sqrt(np.maximum(np.diag(2.0 * np.linalg.inv(Hp)), 0.0)) if posdef else np.zeros(D)
            edm = 0.5 * float(gp @ np.linalg.solve(Hp, gp)) if posdef else 1e9
            A_b, H_b = eval64(x_best)
            chi2_b = float(fn64(x_best))
            x_np = np.asarray(x_best)
            at_lim = any(
                abs(x_np[i] - sh_lo[i]) <= max(1e-5, 1e-4 * (sh_hi[i] - sh_lo[i]))
                or abs(sh_hi[i] - x_np[i]) <= max(1e-5, 1e-4 * (sh_hi[i] - sh_lo[i]))
                for i in range(n_sh)
            )
            valid = posdef and (not at_lim) and (edm < 1e-3)
            nom_path = out_root / tb / "fit" / "nominal_best.root"
            _write_nominal_root(
                nom_path, par_names, x_np, errs, data["masses"],
                np.asarray(A_b), np.asarray(H_b), moment_names,
                chi2_b, valid, at_lim, 0 if valid else 1,
                fixed_zero_names=spec["fixed_zero_names"],
            )
            n_rep = int(np.sum(vp_np <= vp_np[bi] + 1.0))
            dt = time.perf_counter() - t0
            min_eig = float(ev[0])
            gprog.update(tb, completed=stage_total, info=f"{chi2_b:.2f} r={n_rep}/{total_lbfgs} {'OK' if valid else 'CHK'}")
            results[tb] = {
                "chi2": chi2_b,
                "edm": edm,
                "min_eig": min_eig,
                "n_rep": n_rep,
                "n_lbfgs": total_lbfgs,
                "at_limit": at_lim,
                "time_s": dt,
                "is_valid": valid,
                "nominal_root": str(nom_path),
            }

    from common.ui import HAS_RICH, _CONSOLE

    total_chi2_sum = sum(r["chi2"] for r in results.values())
    total_time = sum(r["time_s"] for r in results.values())
    if HAS_RICH and _CONSOLE is not None:
        from rich import box
        from rich.table import Table

        tbl = Table(
            title="Independent t-Bin Fit Summary (JAX GPU)",
            box=box.ROUNDED,
            show_header=True,
            header_style="bold cyan",
            expand=False,
        )
        tbl.add_column("t-Bin", style="bold", no_wrap=True)
        tbl.add_column("Status", no_wrap=True)
        tbl.add_column("chi2", justify="right", no_wrap=True)
        tbl.add_column("EDM", justify="right", no_wrap=True)
        tbl.add_column("min_eig", justify="right", no_wrap=True)
        tbl.add_column("Basin Rep", justify="right", no_wrap=True)
        tbl.add_column("Time", justify="right", no_wrap=True)
        for tb, r in results.items():
            st = "[bold green]OK[/bold green]" if r["is_valid"] else ("[yellow]AT_LIM[/yellow]" if r["at_limit"] else "[yellow]CHECK[/yellow]")
            tbl.add_row(
                tb,
                st,
                f"{r['chi2']:.4f}",
                f"{r['edm']:.2e}",
                f"{r['min_eig']:.2e}",
                f"{r['n_rep']}/{r['n_lbfgs']}",
                f"{r['time_s']:.1f} s",
            )
        tbl.add_section()
        tbl.add_row("Total", "", f"{total_chi2_sum:.4f}", "", "", "", f"{total_time:.1f} s")
        _CONSOLE.print(tbl)
        _CONSOLE.print(f"[bold cyan]Output Dir:[/bold cyan] {out_root}")
    else:
        print("\n=== Independent t-Bin Summary (JAX GPU) ===", flush=True)
        for tb, r in results.items():
            print(
                f"  {tb}: chi2={r['chi2']:10.4f} | EDM={r['edm']:.2e} | min_eig={r['min_eig']:.2e} | "
                f"rep={r['n_rep']}/{r['n_lbfgs']} | {r['time_s']:.1f}s | {'OK' if r['is_valid'] else 'CHECK'}",
                flush=True,
            )
        print(f"  Total chi2={total_chi2_sum:.4f} | Total time={total_time:.1f}s | OUT={out_root}", flush=True)
    return results


def _load_mcmc_draws_for_tbin(config: Any, tb: str, moment_names: Sequence[str], target_entries: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sample ``(entry_ids, weights, H_draws)`` with shape ``(N, n_m, n_mom)`` for one t-bin."""
    import uproot

    masses = []
    cur = config.dataset.mass_bins.min
    while cur <= config.dataset.mass_bins.max + 1e-6:
        masses.append(round(cur, 4))
        cur += config.dataset.mass_bins.step
    base_dir = Path(str(config.dataset.moments_dir)) / tb
    res_fname = config.dataset.results_filename
    bin_pref, var_pref = config.dataset.bin_prefix, config.dataset.var_bin_prefix

    # Determine minimum MCMC entries across mass bins
    min_entries = None
    for mv in masses:
        p = base_dir / f"{bin_pref}{mv:.6f}_{var_pref}" / res_fname
        with uproot.open(p) as uf:
            n = uf["MCMCTree"].num_entries
            min_entries = n if min_entries is None else min(min_entries, n)
    burn_in = int(getattr(config.mcmc_propagation, "burn_in", 0) or 0)
    burn_in_pct = float(getattr(config.mcmc_propagation, "burn_in_percent", 10.0))
    if burn_in <= 0:
        burn_in = int((burn_in_pct / 100.0) * (min_entries or 0))
    avail = max(1, (min_entries or 1) - burn_in)
    stride = max(1, avail // max(1, target_entries))
    entry_ids = np.arange(burn_in, burn_in + avail, stride, dtype=np.int64)[:target_entries]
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
                    H_draws[:, mi, k] = (2.0 * yld) / acc
                else:
                    H_draws[:, mi, k] = (yld * t[mn].array(library="np")[entry_ids].astype(np.float64)) / acc
    return entry_ids, weights, H_draws


def run_gpu_propagate(
    config_path: str | Path,
    brufit_moments_path: str | Path,
    *,
    run_dir: Optional[str | Path] = None,
    tbins: Optional[Sequence[str]] = None,
    target_entries: int = 200,
    n_lbfgs_steps: int = 120,
    cache_path: Optional[str | Path] = None,
) -> Dict[str, Any]:
    """
    GPU-accelerated MCMC posterior uncertainty propagation (zero Minuit2).
    Warm-starts every MCMC draw from ``nominal_best.root`` and fits all draws
    in parallel with ``jax.vmap(optax.lbfgs)`` in ``float64``, writing standard
    ``<run_dir>/<tbin>/mcmc/mcmc_propagated.root`` files.
    """
    import jax
    import jax.numpy as jnp
    import optax
    import uproot
    from common.ui import HAS_RICH, GPUStageProgress, _CONSOLE, print_header
    from .config import load_config

    jax.config.update("jax_enable_x64", True)
    devices = jax.devices()
    n_dev = len(devices)
    cfg = load_config(config_path)
    out_root = Path(run_dir or cfg.multi_start.output_dir or f"logs_{cfg.project.name}")
    if not out_root.is_absolute():
        out_root = Path.cwd() / out_root

    data = load_joint_dataset_cache(config_path, brufit_moments_path, cache_path=cache_path)
    all_tbins = [str(t) for t in data["tbins"]]
    target_tbins = list(tbins) if tbins else all_tbins
    moment_names = [str(m) for m in data["moment_names"]]
    spec = _build_tbin_spec_from_yaml(config_path)
    par_names = spec["par_names"]
    sh_lo = spec["shared_lo"]
    sh_hi = spec["shared_hi"]
    scales = spec["scales"]
    n_sh = int(spec["n_shared"])
    D = len(par_names)
    lo64, hi64, sc64 = jnp.asarray(sh_lo, jnp.float64), jnp.asarray(sh_hi, jnp.float64), jnp.asarray(scales[n_sh:], jnp.float64)
    unpack64 = lambda u: jnp.concatenate([lo64 + (hi64 - lo64) * jax.nn.sigmoid(u[:n_sh]), u[n_sh:] * sc64])

    print_header(
        "Independent t-Bin MCMC Propagation (JAX GPU)",
        subtitle="\n".join([
            f"Project:       {cfg.project.name}",
            f"Output Dir:    {out_root}",
            f"Devices ({n_dev}):   {', '.join(d.device_kind + ':' + str(d.id) for d in devices)}",
            f"t-Bins ({len(target_tbins)}):    {', '.join(target_tbins)}",
            f"Draws/t-bin:   {target_entries} (L-BFGS f64, {n_lbfgs_steps} steps)",
        ]),
        style="blue",
    )

    out_summary = {}
    with GPUStageProgress([(tb, 1) for tb in target_tbins]) as gprog:
      for tb in target_tbins:
        ti = all_tbins.index(tb)
        nom_path = out_root / tb / "fit" / "nominal_best.root"
        if not nom_path.is_file():
            raise FileNotFoundError(f"Missing nominal_best.root for {tb}: {nom_path}")
        gprog.update(tb, completed=0, info="loading MCMC...")
        with uproot.open(nom_path) as rf:
            ap = rf["all_params"]
            x_nom = np.array([float(ap[n].array(library="np")[0]) for n in par_names], dtype=np.float64)
            e_nom = np.array([float(ap[f"{n}_error"].array(library="np")[0]) if f"{n}_error" in ap else 0.0 for n in par_names], dtype=np.float64)
            ct = rf["chi2"]
            c_chi2 = float(ct["chi2"].array(library="np")[0])

        t0 = time.perf_counter()
        entry_ids, weights, H_draws = _load_mcmc_draws_for_tbin(cfg, tb, moment_names, target_entries)
        N = len(entry_ids)
        gprog.update(tb, completed=0, info=f"{N} draws {n_dev}g")

        fn64, fn_data64, eval64 = _make_single_tbin_free_chi2(data, ti, jnp.float64, 1e-12, spec=spec)
        sh_t = np.clip((x_nom[:n_sh] - sh_lo) / (sh_hi - sh_lo), 1e-6, 1 - 1e-6)
        u_nom = jnp.asarray(np.concatenate([np.log(sh_t / (1.0 - sh_t)), x_nom[n_sh:] / scales[n_sh:]]), jnp.float64)
        lbfgs = optax.lbfgs()

        def fit_draw(H_obs):
            loss = lambda u: sum(fn_data64(unpack64(u), H_obs))
            vg = jax.value_and_grad(loss)
            st = lbfgs.init(u_nom)
            v0, _ = vg(u_nom)
            bu, bv = u_nom, jnp.where(jnp.isfinite(v0), v0, 1e18)
            def step(c, _):
                u, st, bu, bv = c; v, g = vg(u); g = jnp.where(jnp.isfinite(g), g, 0.0)
                upd, stn = lbfgs.update(g, st, u, value=v, grad=g, value_fn=loss)
                un = optax.apply_updates(u, upd); ok = jnp.isfinite(v) & jnp.all(jnp.isfinite(un))
                u = jnp.where(ok, un, u); st = jax.tree.map(lambda a, b: jnp.where(ok, a, b), stn, st)
                imp = jnp.isfinite(v) & (v < bv)
                return (u, st, jnp.where(imp, u, bu), jnp.where(imp, v, bv)), bv
            (_, _, bu, _), _ = jax.lax.scan(step, (u_nom, st, bu, bv), None, length=n_lbfgs_steps)
            xf = unpack64(bu)
            mom, pen = fn_data64(xf, H_obs)
            A_d, H_d = eval64(xf)
            return xf, mom, pen, A_d, H_d

        # Shard MCMC draws across all available GPUs (staying well inside 15 GiB VRAM on T4)
        devices = jax.devices()
        n_dev = len(devices)
        chunk_total = max(n_dev, min(100 * n_dev, N))
        xs_all, moms_all, pens_all, As_all, Hs_all = [], [], [], [], []
        fit_pmap = jax.pmap(jax.vmap(fit_draw))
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
        A_nom, H_nom = eval64(jnp.asarray(x_nom, jnp.float64))
        A_nom_np, H_nom_np = np.asarray(A_nom), np.asarray(H_nom)
        masses_np = data["masses"].astype(np.float64)
        n_m = len(masses_np)
        out_path = out_root / tb / "mcmc" / "mcmc_propagated.root"
        out_path.parent.mkdir(parents=True, exist_ok=True)

        cp = {n: np.array([float(v)], np.float64) for n, v in zip(par_names, x_nom)}
        cp.update({f"{n}_error": np.array([float(e)], np.float64) for n, e in zip(par_names, e_nom)})
        for fn in spec["fixed_zero_names"]:
            cp[fn] = np.array([0.0], np.float64)
            cp[f"{fn}_error"] = np.array([0.0], np.float64)
        cr = {"mass_bin": masses_np}
        for (r, l_v, m_v), ai in AMP_INDEX.items():
            cr[f"{r}_{l_v}_{m_v}"] = np.abs(A_nom_np[:, ai]).astype(np.float64)
            cr[f"{r}phi_{l_v}_{m_v}"] = np.angle(A_nom_np[:, ai]).astype(np.float64)
        for k, mn in enumerate(moment_names):
            cr[mn] = H_nom_np[:, k].astype(np.float64)

        mp = {"mcmc_entry": entry_ids, "weight": weights}
        for i, n in enumerate(par_names):
            mp[n] = xs_np[:, i]
        for fn in spec["fixed_zero_names"]:
            mp[fn] = np.zeros(N, dtype=np.float64)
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
                "chi2": np.array([c_chi2], np.float64), "moments_chi2": np.array([c_chi2], np.float64),
                "constraint_penalty": np.array([0.0], np.float64), "Status": np.array([0], np.int32),
                "isValid": np.array([True], np.bool_), "isValidError": np.array([True], np.bool_),
                "atLimit": np.array([False], np.bool_), "seed": np.array([0], np.int32),
            })
            fout.mktree("central_result", cr)
            fout.mktree("mcmc_params", mp)
            fout.mktree("mcmc_chi2", mc)
            fout.mktree("mcmc_result", mr)

        dt = time.perf_counter() - t0
        n_ok = int(valid_np.sum())
        c_min = float(np.nanmin(tot_np))
        c_med = float(np.nanmedian(tot_np))
        c_max = float(np.nanmax(tot_np))
        gprog.update(tb, completed=1, info=f"{n_ok}/{N} med={c_med:.1f} {dt:.1f}s")
        out_summary[tb] = {
            "n_draws": N,
            "n_valid": n_ok,
            "nom_chi2": c_chi2,
            "min_chi2": c_min,
            "median_chi2": c_med,
            "max_chi2": c_max,
            "time_s": dt,
            "output_file": str(out_path),
        }

    if HAS_RICH and _CONSOLE is not None:
        from rich import box
        from rich.table import Table

        tbl = Table(
            title="Independent t-Bin Propagation Summary (JAX GPU)",
            box=box.ROUNDED,
            show_header=True,
            header_style="bold cyan",
            expand=False,
        )
        tbl.add_column("t-Bin", style="bold", no_wrap=True)
        tbl.add_column("Valid", justify="right", no_wrap=True)
        tbl.add_column("Nominal", justify="right", no_wrap=True)
        tbl.add_column("Min chi2", justify="right", no_wrap=True)
        tbl.add_column("Median", justify="right", no_wrap=True)
        tbl.add_column("Max chi2", justify="right", no_wrap=True)
        tbl.add_column("Time", justify="right", no_wrap=True)
        for tb, r in out_summary.items():
            tbl.add_row(
                tb,
                f"{r['n_valid']}/{r['n_draws']}",
                f"{r['nom_chi2']:.2f}",
                f"{r['min_chi2']:.2f}",
                f"{r['median_chi2']:.2f}",
                f"{r['max_chi2']:.2f}",
                f"{r['time_s']:.1f} s",
            )
        _CONSOLE.print(tbl)
        _CONSOLE.print(f"[bold cyan]Output Dir:[/bold cyan] {out_root}")
    else:
        print("\n=== Independent t-Bin Propagation Summary (JAX GPU) ===", flush=True)
        for tb, r in out_summary.items():
            print(
                f"  {tb}: {r['n_valid']}/{r['n_draws']} | nom={r['nom_chi2']:.2f} | "
                f"min={r['min_chi2']:.2f} med={r['median_chi2']:.2f} max={r['max_chi2']:.2f} | {r['time_s']:.1f}s",
                flush=True,
            )

    return {"success": True, "tbins": out_summary}
