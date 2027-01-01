"""
Export best results from simultaneous joint / coupled-channel fits into the
standard per-t-bin ``<out_dir>/<tbin>/fit/nominal_best.root`` layout so that
``mom2amp plot``, ``mom2amp propagate``, ``mom2amp summary``, and ``mom2amp cs``
work seamlessly across ``independent``, ``joint``, and ``coupled`` fit modes.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import yaml


def detect_fit_mode(config_path: str | Path) -> str:
    """Return 'independent', 'joint', or 'coupled' from a YAML config file."""
    raw = yaml.safe_load(Path(config_path).read_text()) or {}
    mode = str(raw.get("fit_mode") or "").strip().lower()
    if mode:
        return mode
    return "coupled" if (raw.get("extra_channels") or []) else "independent"


def _find_best_result_root(starts_dir: Path, mode: str) -> Optional[Path]:
    """Select the best converged JointResults_*.root / CoupledResults_*.root."""
    import uproot

    prefix = "CoupledResults_" if mode == "coupled" else "JointResults_"
    chi2_tree = "coupled_chi2" if mode == "coupled" else "joint_chi2"
    candidates = sorted(starts_dir.glob(f"{prefix}*.root"))
    if not candidates:
        return None

    best_key: Optional[Tuple[int, float]] = None
    best_path: Optional[Path] = None
    for path in candidates:
        try:
            with uproot.open(path) as rf:
                if chi2_tree not in rf:
                    continue
                ct = rf[chi2_tree]
                tot = float(ct["total_chi2"].array()[0])
                is_valid = int(ct["is_valid"].array()[0]) == 1
                at_limit = int(ct["at_limit"].array()[0]) == 1
                status = int(ct["status"].array()[0])
                ok = is_valid and (not at_limit) and (status == 0)
                key = (0 if ok else 1, tot)
                if best_key is None or key < best_key:
                    best_key = key
                    best_path = path
        except Exception:
            continue
    return best_path


def _eval_channel_waves_and_moments(
    cfg: Any,
    params_dict: Dict[str, float],
    masses: np.ndarray,
    channel_name: str,
    m1: float,
    m2: float,
    max_l: int,
    scale: float = 1.0,
    pvec_override: Optional[Dict[int, int]] = None,
) -> Tuple[Dict[Tuple[str, int, int], np.ndarray], Dict[str, np.ndarray]]:
    """Evaluate complex partial-wave amplitudes and unnormalized H_0(L, M) moments."""
    from sympy.physics.quantum.cg import CG
    from . import symbolic as _sym
    from .plotter import _breakup_momentum_vec

    q = _breakup_momentum_vec(masses, m1, m2)
    rho_sys = 2.0 * q / np.where(masses > 0, masses, 1.0)
    kin_prefix = np.sqrt(np.maximum(rho_sys, 0.0)) * float(scale)

    waves: Dict[Tuple[str, int, int], np.ndarray] = {}
    for w in cfg.waves:
        l_val = int(w.l)
        km_m = re.search(r'(?P<fn>kmatrix_pvector(?:_split_kk)?)\s*\((?P<poles>[^)]*)\)', w.formula or "")
        if not km_m:
            continue
        split_kk = "split_kk" in km_m.group("fn")
        raw_args = [p.strip() for p in km_m.group("poles").split(",") if p.strip()]
        pole_names: List[str] = []
        km_l, km_r, km_cm, km_pvec_order, km_pvec_mthr, km_pvec_mexp = 0, 5.0677, True, -1, None, 1.20
        raw_ratio_items: List[tuple] = []
        for tok in raw_args:
            lt = tok.lower()
            if lt.startswith("l="):
                km_l = int(tok.split("=", 1)[1])
            elif lt.startswith("r="):
                km_r = float(tok.split("=", 1)[1])
            elif lt.startswith("cm=") or lt.startswith("chew_mandelstam="):
                km_cm = tok.split("=", 1)[1].strip().lower() in ("1", "true", "yes", "on")
            elif lt.startswith("pvec_order="):
                km_pvec_order = int(tok.split("=", 1)[1])
            elif lt.startswith("pvec_mthr="):
                km_pvec_mthr = float(tok.split("=", 1)[1])
            elif lt.startswith("pvec_mexp="):
                km_pvec_mexp = float(tok.split("=", 1)[1])
            elif lt.startswith("r_") and "=" in tok:
                k_r, v_r = tok.split("=", 1)
                raw_ratio_items.append((k_r[2:].strip(), float(v_r)))
            else:
                pole_names.append(tok)
        km_ratios, km_pole_ratios = _sym.parse_kmatrix_ratios(raw_ratio_items, pole_names)

        if pvec_override and l_val in pvec_override:
            km_pvec_order = int(pvec_override[l_val])

        if len(pole_names) == 1:
            wave_name = pole_names[0]
        else:
            p0 = pole_names[0]
            pfx = p0.split("_", 1)[0] + "_" if "_" in p0 else ""
            wave_name = p0 + "_" + "_".join(
                pn[len(pfx):] if (pfx and pn.startswith(pfx)) else pn for pn in pole_names[1:]
            )

        w_params = [
            pn for pn in (w.parameters or [])
            if not ((pn.startswith("re_") or pn.startswith("im_"))
                    and pn.rsplit("_", 1)[-1].isdigit()
                    and int(pn.rsplit("_", 1)[-1]) > km_pvec_order)
        ]
        phase_m = re.search(r'exp\(\s*i\s*\*\s*([A-Za-z0-9_]+)\s*\)', w.formula or "")
        phase_var = phase_m.group(1) if phase_m else None
        pole_phase_names: Optional[List[Optional[str]]] = None
        if len(pole_names) > 1:
            cands_ph = [f"phase_{pn}" if f"phase_{pn}" in w_params else None for pn in pole_names]
            if any(cands_ph):
                pole_phase_names = cands_ph
                phase_var = None

        all_ch = _sym.a0_980_channels(split_kk=split_kk)
        declared = set(km_ratios.keys())
        for _pr_map in km_pole_ratios.values():
            declared.update(_pr_map.keys())
        for pt in w_params:
            if pt.startswith("g_"):
                for pn in pole_names:
                    if pt.startswith(f"g_{pn}_"):
                        declared.add(pt[len(f"g_{pn}_"):])
        km_channels = [ch for ch in all_ch if ch.name in declared]
        ch_names = [ch.name for ch in km_channels]
        if channel_name not in ch_names:
            continue
        out_idx = ch_names.index(channel_name)

        km_expr = _sym.build_kmatrix_pvector_expr(
            channels=km_channels,
            pole_names=pole_names,
            output_channel_index=out_idx,
            angular_momentum=km_l,
            meson_radius=km_r,
            use_chew_mandelstam=km_cm,
            phase_name=phase_var,
            pole_phase_names=pole_phase_names,
            channel_coupling_ratios=km_ratios or None,
            pole_channel_coupling_ratios=km_pole_ratios or None,
            pvec_poly_order=km_pvec_order,
            pvec_m_threshold=(km_pvec_mthr if km_pvec_mthr is not None else (m1 + m2)),
            pvec_m_expansion=km_pvec_mexp,
            include_phase_space_prefactor=False,
        )
        fn_km = _sym.make_numpy_evaluator(km_expr, w_params, mass_name="mass")
        for r in ("a", "b"):
            for m in range(-l_val, l_val + 1):
                p_vals = []
                for pn in w_params:
                    if pn.startswith("Mass_") or pn.startswith("g_"):
                        v = params_dict[f"MD_shared_{wave_name}_{pn}"]
                    elif pn == "phase" or pn.startswith("phase_"):
                        v = params_dict.get(
                            f"MD_shared{r}_{wave_name}_globalphase",
                            params_dict.get(f"MD_{r}_{l_val}_{m}_{wave_name}_{pn}", 0.0),
                        )
                    else:
                        v = params_dict[f"MD_{r}_{l_val}_{m}_{wave_name}_{pn}"]
                    p_vals.append(v)
                waves[(r, l_val, m)] = kin_prefix * fn_km(masses, *p_vals)

    ls_present = sorted({l for (_, l, _) in waves.keys()})
    moments: Dict[str, np.ndarray] = {}
    for L in range(0, int(max_l) + 1):
        for M in range(0, L + 1):
            acc = np.zeros(len(masses), dtype=float)
            for r in ("a", "b"):
                for l in ls_present:
                    for lp in ls_present:
                        cg0 = float(CG(lp, 0, L, 0, l, 0).doit())
                        if cg0 == 0.0:
                            continue
                        fac = np.sqrt((2 * lp + 1) / (2 * l + 1)) * cg0
                        for m in range(-l, l + 1):
                            mp = m - M
                            if abs(mp) > lp:
                                continue
                            cgm = float(CG(lp, mp, L, M, l, m).doit())
                            if cgm == 0.0:
                                continue
                            acc += fac * cgm * np.real(waves[(r, l, m)] * np.conj(waves[(r, lp, mp)]))
            # Match MassDependentFitter::MakeResultTree convention (2 * sum CG * Re[V V*]),
            # which ExportMomentComparison.C divides by 2.0.
            moments[f"H_0_{L}_{M}"] = 2.0 * acc

            z1 = np.zeros(len(masses), dtype=float)
            z2 = np.zeros(len(masses), dtype=float)
            for r, sgn in (("a", 1.0), ("b", -1.0)):
                for l in ls_present:
                    for lp in ls_present:
                        cg0 = float(CG(lp, 0, L, 0, l, 0).doit())
                        if cg0 == 0.0:
                            continue
                        fac = np.sqrt((2 * lp + 1) / (2 * l + 1)) * cg0
                        for m in range(-l, l + 1):
                            mp1 = m - M
                            if abs(mp1) <= lp:
                                cgm1 = float(CG(lp, mp1, L, M, l, m).doit())
                                if cgm1 != 0.0:
                                    z1 += (
                                        fac
                                        * cgm1
                                        * sgn
                                        * ((-1) ** mp1)
                                        * np.real(waves[(r, l, m)] * np.conj(waves[(r, lp, -mp1)]))
                                    )
                            if M > 0:
                                mp2 = m + M
                                if abs(mp2) <= lp:
                                    cgm2 = float(CG(lp, mp2, L, -M, l, m).doit())
                                    if cgm2 != 0.0:
                                        z2 += (
                                            fac
                                            * cgm2
                                            * sgn
                                            * ((-1) ** mp2)
                                            * np.real(waves[(r, l, m)] * np.conj(waves[(r, lp, -mp2)]))
                                        )
            if M == 0:
                moments[f"H_1_{L}_{M}"] = 2.0 * z1
            else:
                sign_m = (-1) ** M
                moments[f"H_1_{L}_{M}"] = z1 + sign_m * z2
                moments[f"H_2_{L}_{M}"] = -z1 + sign_m * z2
    return waves, moments


def export_joint_or_coupled_to_nominal(
    config_path: str | Path,
    run_dir: Optional[str | Path] = None,
    *,
    force: bool = False,
) -> Dict[str, Path]:
    """
    Export per-t-bin ``nominal_best.root`` files from the best joint/coupled fit.

    Returns a mapping ``{tbin_label: nominal_best_root_path}``.
    """
    import uproot
    from .config import load_config

    cfg_path = Path(config_path)
    raw = yaml.safe_load(cfg_path.read_text()) or {}
    mode = detect_fit_mode(cfg_path)
    if mode not in ("joint", "coupled"):
        return {}

    cfg = load_config(cfg_path)
    out_root = Path(run_dir) if run_dir else Path(cfg.multi_start.output_dir or f"logs_{cfg.project.name}")
    if not out_root.is_absolute():
        out_root = Path.cwd() / out_root
    starts_dir = out_root / "fit" / "starts"
    best_root = _find_best_result_root(starts_dir, mode)
    if best_root is None:
        return {}

    params_tree = "coupled_params" if mode == "coupled" else "joint_params"
    chi2_tree = "coupled_chi2" if mode == "coupled" else "joint_chi2"
    primary_ch = str((raw.get("system") or {}).get("channel") or "etapi")

    with uproot.open(best_root) as rf:
        pt = rf[params_tree]
        ct = rf[chi2_tree]
        names = [str(n) for n in pt["name"].array(library="np")]
        vals = [float(v) for v in pt["value"].array(library="np")]
        errs = [float(e) for e in pt["error"].array(library="np")]
        is_valid = int(ct["is_valid"].array()[0])
        at_limit = int(ct["at_limit"].array()[0])
        status = int(ct["status"].array()[0])
        ct_keys = set(ct.keys())
        chi2_map = {k: float(ct[k].array()[0]) for k in ct_keys if k.startswith("chi2_")}

    shared_vals: Dict[str, float] = {}
    shared_errs: Dict[str, float] = {}
    local_by_scope: Dict[str, Dict[str, Tuple[float, float]]] = {}
    for n, v, e in zip(names, vals, errs):
        if "::" in n:
            scope, local_name = n.split("::", 1)
            local_by_scope.setdefault(scope, {})[local_name] = (v, e)
        else:
            shared_vals[n] = v
            shared_errs[n] = e

    def _needs_write(target_path: Path) -> bool:
        if force or not target_path.is_file():
            return True
        if target_path.stat().st_mtime < best_root.stat().st_mtime:
            return True
        try:
            with uproot.open(target_path) as tf:
                return "result" not in tf
        except Exception:
            return True

    def _write_nominal(
        target_path: Path,
        t_chi2: float,
        loc_map: Dict[str, Tuple[float, float]],
        masses: np.ndarray,
        channel_name: str,
        m1: float,
        m2: float,
        max_l: int,
        scale: float = 1.0,
        pvec_override: Optional[Dict[int, int]] = None,
    ) -> None:
        if not _needs_write(target_path):
            return
        target_path.parent.mkdir(parents=True, exist_ok=True)
        all_p_flat: Dict[str, float] = {}
        for k, v in shared_vals.items():
            all_p_flat[k] = float(v)
            all_p_flat[f"{k}_error"] = float(shared_errs.get(k, 0.0))
        for k, (v, e) in loc_map.items():
            all_p_flat[k] = float(v)
            all_p_flat[f"{k}_error"] = float(e)

        waves, moments = _eval_channel_waves_and_moments(
            cfg, all_p_flat, masses, channel_name, m1, m2, max_l, scale=scale, pvec_override=pvec_override
        )

        wave_keys = sorted(waves.keys(), key=lambda x: (x[1], x[0], x[2]))
        res_dict: Dict[str, np.ndarray] = {"mass_bin": np.asarray(masses, dtype=np.float64)}
        for r, l_v, m_v in wave_keys:
            w_arr = np.asarray(waves[(r, l_v, m_v)], dtype=np.complex128)
            res_dict[f"{r}_{l_v}_{m_v}"] = np.abs(w_arr).astype(np.float64)
            res_dict[f"{r}phi_{l_v}_{m_v}"] = np.angle(w_arr).astype(np.float64)
        for mk in sorted(moments.keys()):
            res_dict[mk] = np.asarray(moments[mk], dtype=np.float64)

        with uproot.recreate(str(target_path)) as fout:
            fout.mktree("all_params", {k: np.array([float(v)], dtype=np.float64) for k, v in all_p_flat.items()})
            fout.mktree(
                "chi2",
                {
                    "chi2": np.array([float(t_chi2)], dtype=np.float64),
                    "isValid": np.array([bool(is_valid)], dtype=np.bool_),
                    "isValidError": np.array([bool(is_valid)], dtype=np.bool_),
                    "atLimit": np.array([bool(at_limit)], dtype=np.bool_),
                    "Status": np.array([int(status)], dtype=np.int32),
                },
            )
            fout.mktree("result", res_dict)

    from .coupled import _load_channels_from_yaml, _mass_bins_list

    if mode == "coupled":
        channels = _load_channels_from_yaml(cfg_path, cfg)
    else:
        channels = []

    if channels:
        ch0 = channels[0]
        m1_prim, m2_prim = ch0.m1, ch0.m2
        masses_prim = np.array(_mass_bins_list(ch0.mass_min, ch0.mass_max, ch0.mass_step), dtype=float)
    else:
        m1_prim, m2_prim = cfg.system.phase_space_masses()
        mb_prim = cfg.dataset.mass_bins
        masses_prim = np.array(_mass_bins_list(mb_prim.min, mb_prim.max, mb_prim.step), dtype=float)

    exported: Dict[str, Path] = {}
    for t_name in cfg.dataset.get_t_bins():
        if mode == "coupled":
            scope_key = f"{primary_ch}_{t_name}"
        else:
            scope_key = t_name
        loc_map = local_by_scope.get(scope_key, {})
        c_key = f"chi2_{scope_key}"
        t_chi2 = chi2_map.get(c_key, chi2_map.get(f"chi2_{t_name}", 0.0))
        dest = (out_root / primary_ch / t_name / "fit" / "nominal_best.root") if mode == "coupled" else (out_root / t_name / "fit" / "nominal_best.root")
        _write_nominal(dest, t_chi2, loc_map, masses_prim, primary_ch, m1_prim, m2_prim, int(cfg.chi2.max_l))
        exported[t_name] = dest

    if mode == "coupled":
        for ch_ds in channels[1:]:
            masses_ec = np.array(_mass_bins_list(ch_ds.mass_min, ch_ds.mass_max, ch_ds.mass_step), dtype=float)
            for t_name in ch_ds.t_bins:
                scope_key = f"{ch_ds.name}_{t_name}"
                loc_map = local_by_scope.get(scope_key, {})
                t_chi2 = chi2_map.get(f"chi2_{scope_key}", 0.0)
                dest = out_root / ch_ds.name / t_name / "fit" / "nominal_best.root"
                _write_nominal(
                    dest, t_chi2, loc_map, masses_ec, ch_ds.name, ch_ds.m1, ch_ds.m2,
                    ch_ds.max_l, scale=ch_ds.scale, pvec_override=ch_ds.pvec_order_by_l,
                )
                exported[scope_key] = dest

    return exported
