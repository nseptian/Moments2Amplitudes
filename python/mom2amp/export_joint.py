"""
Export best results from simultaneous joint / coupled-channel fits into the
standard per-t-bin ``<out_dir>/<tbin>/fit/nominal_best.root`` layout so that
``mom2amp plot``, ``mom2amp propagate``, ``mom2amp summary``, and ``mom2amp cs``
work seamlessly across ``independent``, ``joint``, and ``coupled`` fit modes.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Tuple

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
                key = (0 if ok else (1 if status == 0 else 2), tot)
                if best_key is None or key < best_key:
                    best_key = key
                    best_path = path
        except Exception:
            continue
    return best_path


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

    def _write_nominal(target_path: Path, t_chi2: float, loc_map: Dict[str, Tuple[float, float]]) -> None:
        if target_path.is_file() and (not force) and target_path.stat().st_mtime >= best_root.stat().st_mtime:
            return
        target_path.parent.mkdir(parents=True, exist_ok=True)
        all_p_dict: Dict[str, np.ndarray] = {}
        for k, v in shared_vals.items():
            all_p_dict[k] = np.array([v], dtype=np.float64)
            all_p_dict[f"{k}_error"] = np.array([shared_errs.get(k, 0.0)], dtype=np.float64)
        for k, (v, e) in loc_map.items():
            all_p_dict[k] = np.array([v], dtype=np.float64)
            all_p_dict[f"{k}_error"] = np.array([e], dtype=np.float64)

        chi2_dict = {
            "chi2": np.array([t_chi2], dtype=np.float64),
            "isValid": np.array([is_valid], dtype=np.int32),
            "isValidError": np.array([1 if is_valid else 0], dtype=np.int32),
            "atLimit": np.array([at_limit], dtype=np.int32),
            "Status": np.array([status], dtype=np.int32),
        }
        with uproot.recreate(target_path) as out_f:
            out_f["all_params"] = all_p_dict
            out_f["chi2"] = chi2_dict

    exported: Dict[str, Path] = {}
    for t_name in cfg.dataset.get_t_bins():
        if mode == "coupled":
            scope_key = f"{primary_ch}_{t_name}"
        else:
            scope_key = t_name
        loc_map = local_by_scope.get(scope_key, {})
        c_key = f"chi2_{scope_key}"
        t_chi2 = chi2_map.get(c_key, chi2_map.get(f"chi2_{t_name}", 0.0))
        dest = out_root / t_name / "fit" / "nominal_best.root"
        _write_nominal(dest, t_chi2, loc_map)
        exported[t_name] = dest

    if mode == "coupled":
        for ec in (raw.get("extra_channels") or []):
            ch_name = str(ec.get("name") or "")
            for t_name in (ec.get("tbins") or []):
                scope_key = f"{ch_name}_{t_name}"
                loc_map = local_by_scope.get(scope_key, {})
                t_chi2 = chi2_map.get(f"chi2_{scope_key}", 0.0)
                dest = out_root / "channels" / ch_name / t_name / "fit" / "nominal_best.root"
                _write_nominal(dest, t_chi2, loc_map)
                exported[scope_key] = dest

    return exported
