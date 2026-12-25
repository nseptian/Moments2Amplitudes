"""
Stage 4: Plot unnormalized moments vs mass for Linear Algebra and MCMC individually and overlaid.
"""

from __future__ import annotations

import functools
import os
import pickle
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union

import numpy as np

from common.utils import format_system_mass_label
from .config import MomentFitConfig


def _resolve_momentfit_mass_axis_label(cfg: MomentFitConfig) -> str:
    """Resolve matplotlib mass-axis label from the configured analysis system and unit."""
    mass_cfg = getattr(getattr(cfg, "analysis", None), "mass_binning", None)
    unit = getattr(mass_cfg, "unit", None) if mass_cfg is not None else None
    return format_system_mass_label(cfg, symbol="m", style="subscript", unit=unit)

print = functools.partial(print, flush=True)


def format_moment_label(moment_name: str) -> str:
    """
    Format moment name (e.g. 'H_0_2_0' or 'H0_2_0' or 'gr_unnormalized_moments_0_2_0_vs_mass')
    into a clean LaTeX string: e.g. Re[H_0(2, 0)], Re[H_1(1, 0)], Im[H_2(1, 1)].
    """
    clean = (
        moment_name.replace("gr_unnormalized_moments_", "")
        .replace("_vs_mass", "")
        .replace("h1_norm_", "")
        .replace("H_", "H")
    )
    parts = clean.split("_")
    if len(parts) >= 3:
        alpha_str = parts[0][1:] if parts[0].startswith("H") else parts[0]
        l_str = parts[1]
        m_str = parts[2]
        if alpha_str in ("0", "1"):
            return rf"$\mathrm{{Re}}[H_{{{alpha_str}}}({l_str}, {m_str})]$"
        elif alpha_str == "2":
            return rf"$\mathrm{{Im}}[H_{{{alpha_str}}}({l_str}, {m_str})]$"
        return rf"$H_{{{alpha_str}}}({l_str}, {m_str})$"
    return moment_name


def parse_moment_tuple(moment_name: str) -> Optional[Tuple[int, int, int]]:
    """Parse (alpha, L, M) integer tuple from a moment name."""
    clean = (
        moment_name.replace("gr_unnormalized_moments_", "")
        .replace("_vs_mass", "")
        .replace("h1_norm_", "")
        .replace("H_", "H")
    )
    parts = clean.split("_")
    if len(parts) >= 3:
        try:
            alpha = int(parts[0][1:] if parts[0].startswith("H") else parts[0])
            l = int(parts[1])
            m = int(parts[2])
            return (alpha, l, m)
        except ValueError:
            return None
    return None


def canonical_moment_name(moment_name: str) -> str:
    """Return canonical 'H_alpha_L_M' name from any variant."""
    tup = parse_moment_tuple(moment_name)
    if tup is not None:
        return f"H_{tup[0]}_{tup[1]}_{tup[2]}"
    return moment_name


def _moment_axis_label(moment_name: str) -> str:
    """Format the unnormalized moment name for an overlay y-axis label."""
    moment_indices = parse_moment_tuple(moment_name)
    if moment_indices is None:
        return f"Unnormalized {moment_name}"
    alpha, l_value, m_value = moment_indices
    return rf"Unnormalized $H_{{{alpha}}}({l_value},{m_value})$"


class _CompatPickleStub:
    """Lightweight placeholder for Moments.Main classes when unpickling outside py39."""

    def __init__(self, *args, **kwargs):
        pass

    def __setstate__(self, state):
        if isinstance(state, dict):
            self.__dict__.update(state)
        elif isinstance(state, tuple):
            for item in state:
                if isinstance(item, dict):
                    self.__dict__.update(item)


class _CompatMomentUnpickler(pickle.Unpickler):
    """Unpickler falling back to _CompatPickleStub when Moments.Main / nptyping are unavailable."""

    def find_class(self, module: str, name: str):
        try:
            return super().find_class(module, name)
        except Exception:
            return type(f"Compat_{name}", (_CompatPickleStub,), {})


def _init_moments_main_env(moments_main_dir: str) -> bool:
    """Set up environment to unpickle Moments.Main MomentResults objects."""
    if moments_main_dir and moments_main_dir not in sys.path:
        sys.path.insert(0, moments_main_dir)
    if "MomentCalculator" in sys.modules:
        return True
    try:
        import ROOT
        ROOT.gROOT.SetBatch(True)
        ROOT.gROOT.SetMacroPath(f"{moments_main_dir}:{ROOT.gROOT.GetMacroPath()}")
        import moments.MomentCalculator
        sys.modules["MomentCalculator"] = moments.MomentCalculator
        try:
            from workflow.RootUtilities import loadBasisFunctionsLibrary
            loadBasisFunctionsLibrary()
        except Exception:
            pass
        return True
    except Exception:
        return False


def _extract_moments_from_compat_bin(bin_res) -> List[Tuple[str, float, float]]:
    """Extract (H_alpha_L_M, val, err) tuples from either a live MomentResult or compat stub."""
    rows: List[Tuple[str, float, float]] = []
    indices = getattr(bin_res, "indices", None)
    if indices is None:
        return rows

    if hasattr(indices, "qnIndices") and hasattr(bin_res, "__getitem__"):
        for qn in indices.qnIndices:
            val_obj = bin_res[qn]
            if qn.momentIndex in (0, 1):
                val = float(val_obj.val.real)
                err = float(val_obj.uncertRe)
            else:
                val = float(val_obj.val.imag)
                err = float(val_obj.uncertIm)
            rows.append((f"H_{qn.momentIndex}_{qn.L}_{qn.M}", val, err))
        return rows

    flat_map = getattr(indices, "_qnIndexByFlatIndex", None)
    vals_flat = getattr(bin_res, "_valsFlatIndex", None)
    v_rere = getattr(bin_res, "_V_ReReFlatIndex", None)
    v_imim = getattr(bin_res, "_V_ImImFlatIndex", None)
    if flat_map is None or vals_flat is None:
        return rows

    for map_k, map_v in flat_map.items():
        if isinstance(map_k, (int, np.integer)):
            flat_idx, qn = int(map_k), map_v
        else:
            flat_idx, qn = int(map_v), map_k
        c_val = vals_flat[flat_idx]
        if int(qn.momentIndex) in (0, 1):
            val = float(np.real(c_val))
            var = float(v_rere[flat_idx, flat_idx]) if v_rere is not None else 0.0
        else:
            val = float(np.imag(c_val))
            var = float(v_imim[flat_idx, flat_idx]) if v_imim is not None else 0.0
        err = float(np.sqrt(max(0.0, var)))
        rows.append((f"H_{qn.momentIndex}_{qn.L}_{qn.M}", val, err))
    return rows


def load_linear_algebra_moments(
    pkl_path: Union[str, Path],
    moments_main_dir: str,
) -> Optional[Dict[str, Dict[str, np.ndarray]]]:
    """
    Loads unnormalized physical moments from linear algebra pkl file.

    Returns:
        dict: { 'H_alpha_L_M': {'mass': np.ndarray, 'val': np.ndarray, 'err': np.ndarray} }
        or None if file is missing.
    """
    path = Path(pkl_path)
    if not path.is_file():
        return None

    res = None
    if _init_moments_main_env(moments_main_dir):
        try:
            with open(path, "rb") as f:
                res = pickle.load(f)
        except Exception:
            res = None

    if res is None:
        try:
            with open(path, "rb") as f:
                res = _CompatMomentUnpickler(f).load()
        except Exception as e:
            print(f"  [Warning] Failed to unpickle {path}: {e}")
            return None

    bins_seq = res if isinstance(res, (list, tuple)) else getattr(res, "moments", None)
    if bins_seq is None:
        try:
            bins_seq = list(res)
        except TypeError:
            bins_seq = []

    moments_data: Dict[str, Dict[str, list]] = {}

    for bin_res in bins_seq:
        # Extract mass bin center
        centers = getattr(bin_res, "binCenters", {})
        if not centers:
            continue
        mass = float(next(iter(centers.values())))

        for key, val, err in _extract_moments_from_compat_bin(bin_res):
            if key not in moments_data:
                moments_data[key] = {"mass": [], "val": [], "err": []}
            moments_data[key]["mass"].append(mass)
            moments_data[key]["val"].append(val)
            moments_data[key]["err"].append(err)

    # Convert to sorted numpy arrays
    final_data: Dict[str, Dict[str, np.ndarray]] = {}
    for key, d in moments_data.items():
        masses = np.array(d["mass"], dtype=np.float64)
        vals = np.array(d["val"], dtype=np.float64)
        errs = np.array(d["err"], dtype=np.float64)

        sort_idx = np.argsort(masses)
        final_data[key] = {
            "mass": masses[sort_idx],
            "val": vals[sort_idx],
            "err": errs[sort_idx],
        }

    return final_data


def load_mcmc_moments(
    mcmc_tbin_dir: Union[str, Path],
    max_l: int,
    cfg: Optional[MomentFitConfig] = None,
    tbin: Optional[str] = None,
) -> Optional[Dict[str, Dict[str, np.ndarray]]]:
    """
    Loads unnormalized physical moments from MCMC outputs.
    Uses an explicitly configured results layout when present. Otherwise looks for
    unnormalized_moments_vs_mass*.root or falls back to momentfit.results.MomentsMCMC.

    Returns:
        dict: { 'H_alpha_L_M': {'mass': np.ndarray, 'val': np.ndarray, 'err': np.ndarray} }
        or None if MCMC results are not found.
    """
    if cfg is not None and cfg.plotting.mcmc_results_dir:
        if tbin is None:
            raise ValueError("A t-bin is required when plotting configured external MCMC results.")
        return _load_external_mcmc_moments(cfg, tbin, max_l)

    tbin_dir = Path(mcmc_tbin_dir)
    if not tbin_dir.is_dir():
        return None

    # Reuse the ROOT graphs written by MonitorMomentFit when available.
    root_files = sorted(tbin_dir.glob("UnnormalizedMoments_vs_Mass_*.root"))
    root_file = root_files[0] if root_files else None

    if root_file is not None:
        try:
            import ROOT
            ROOT.gROOT.SetBatch(True)
            f = ROOT.TFile.Open(str(root_file), "READ")
            if f and not f.IsZombie():
                final_data: Dict[str, Dict[str, np.ndarray]] = {}
                keys = f.GetListOfKeys()
                for key_obj in keys:
                    name = key_obj.GetName()
                    if name.startswith("gr_unnormalized_moments_") and name.endswith("_vs_mass"):
                        tup = parse_moment_tuple(name)
                        if tup is None:
                            continue
                        canon = f"H_{tup[0]}_{tup[1]}_{tup[2]}"
                        gr = f.Get(name)
                        if gr and not gr.IsZombie():
                            n_pts = gr.GetN()
                            masses = np.array([gr.GetPointX(i) for i in range(n_pts)], dtype=np.float64)
                            vals = np.array([gr.GetPointY(i) for i in range(n_pts)], dtype=np.float64)
                            errs = np.array([gr.GetErrorY(i) for i in range(n_pts)], dtype=np.float64)
                            sort_idx = np.argsort(masses)
                            final_data[canon] = {
                                "mass": masses[sort_idx],
                                "val": vals[sort_idx],
                                "err": errs[sort_idx],
                            }
                f.Close()
                if final_data:
                    print(f"  [Info] Loaded MCMC moment graphs from {root_file}")
                    return final_data
        except Exception as e:
            print(f"  [Notice] Could not read graphs from {root_file}: {e}")

    # Fallback: compute via momentfit.results directly
    try:
        from . import results as BFR
        mass_cfg = getattr(getattr(cfg, "analysis", None), "mass_binning", None) if cfg is not None else None
        mass_var = (
            (getattr(mass_cfg, "variable", "") if mass_cfg is not None else "")
            or os.environ.get("MOM2AMP_MASS_VAR", "")
        ).strip()
        if not mass_var:
            raise ValueError(
                "analysis.mass_binning.variable must be configured (or MOM2AMP_MASS_VAR set) "
                "to locate mass bin directories."
            )
        dir_pat = re.compile(rf"^{re.escape(mass_var)}([0-9]+(?:\.[0-9]+)?)_?$")
        fit_bin_dirs = sorted(
            path.name
            for path in tbin_dir.iterdir()
            if path.is_dir()
            and ".bak" not in path.name
            and dir_pat.fullmatch(path.name)
        )
        mcmc = BFR.MomentsMCMC(
            fit_result_dir=str(tbin_dir),
            fit_bin_dir=fit_bin_dirs,
            root_filename="ResultsBruMcmcFixedCovariance.root",
        )
        final_data = {}
        all_moments = list(mcmc.get_moment_name_list())
        if "H_0_0_0" not in all_moments:
            all_moments.append("H_0_0_0")

        for m_name in all_moments:
            try:
                m_masses, m_means, m_errs = mcmc.get_unnormalized_moments_vs_mass(m_name, skip_failed=True)
                if len(m_masses) > 0:
                    canon = canonical_moment_name(m_name)
                    sort_idx = np.argsort(m_masses)
                    final_data[canon] = {
                        "mass": np.array(m_masses[sort_idx], dtype=np.float64),
                        "val": np.array(m_means[sort_idx], dtype=np.float64),
                        "err": np.array(m_errs[sort_idx], dtype=np.float64),
                    }
            except Exception:
                continue

        if final_data:
            return final_data
    except Exception as e:
        print(f"  [Notice] Could not load MCMC results directly via momentfit.results: {e}")

    return None


class _RootSchemaError(ValueError):
    """Validation error for missing trees or branches (bypasses reader fallback)."""


class _RootUnavailableError(ImportError):
    """Raised when PyROOT cannot be imported to inspect ROOT TCanvas objects."""


_ANGULAR_VAR_ORDER = ("costheta", "phi", "Phi")


def _classify_angular_canvas_name(name: str) -> Optional[str]:
    """Map a BruFit TCanvas name to 'costheta', 'phi', or 'Phi' (ignoring Pol)."""
    if not name:
        return None
    tail = name.split("__", 1)[-1] if "__" in name else name
    if re.search(r"(?:^|_)Pol(?:$|_)", tail) or tail.lower() == "pol":
        return None
    lower_tail = tail.lower()
    if "costheta" in lower_tail:
        return "costheta"
    if tail == "Phi" or re.search(r"(?:^|_)Phi(?:$|_)", tail):
        return "Phi"
    if re.search(r"(?:^|_)phi(?:$|_)", tail) or "phi_" in lower_tail or "phigj" in lower_tail:
        return "phi"
    return None


def _angular_var_metadata(cfg: MomentFitConfig) -> Dict[str, Dict[str, Any]]:
    """Return display labels, file stems, and axis limits for the 3 decay/polarization angles."""
    frame_raw = str(getattr(getattr(cfg, "analysis", None), "frame", "GJ") or "GJ").strip().upper()
    frame_tag = "HF" if frame_raw in ("HF", "HEL", "HELICITY") else "GJ"
    return {
        "costheta": {
            "stem": "cosTheta",
            "xlabel": rf"$\cos\theta_{{\mathrm{{{frame_tag}}}}}$",
            "title": rf"$\cos\theta_{{\mathrm{{{frame_tag}}}}}$",
            "xlim": (-1.0, 1.0),
        },
        "phi": {
            "stem": "phi",
            "xlabel": rf"$\phi_{{\mathrm{{{frame_tag}}}}}$ [rad]",
            "title": rf"$\phi_{{\mathrm{{{frame_tag}}}}}$",
            "xlim": (-np.pi, np.pi),
        },
        "Phi": {
            "stem": "Phi",
            "xlabel": r"$\Phi$ [rad]",
            "title": r"$\Phi$",
            "xlim": (-np.pi, np.pi),
        },
    }


def _resolve_mcmc_mass_result_files(
    cfg: MomentFitConfig,
    tbin: str,
    max_l: int,
) -> List[Tuple[float, Path]]:
    """Resolve sorted (mass_center, root_file_path) pairs for a (tbin, max_l) fit group."""
    p_cfg = cfg.plotting
    mass_cfg = cfg.analysis.mass_binning
    preferred_fname = getattr(p_cfg, "mcmc_results_filename", "ResultsBruMcmcFixedCovariance.root")
    ext_dir = getattr(p_cfg, "mcmc_results_dir", None)
    results: List[Tuple[float, Path]] = []

    if ext_dir:
        results_dir = Path(ext_dir)
        layout = getattr(p_cfg, "mcmc_results_layout", "nested")
        for idx in range(mass_cfg.n_bins):
            mass = mass_cfg.get_bin_center(idx)
            if layout == "flat_mass_t":
                mass_dir = results_dir / f"{mass_cfg.variable}{mass:.6f}_{tbin}_"
            else:
                mass_dir = results_dir / tbin / f"{mass_cfg.variable}{mass:.6f}_"
            cand = mass_dir / preferred_fname
            if cand.is_file():
                results.append((float(mass), cand))
        results.sort(key=lambda item: item[0])
        return results

    m_min = mass_cfg.min
    m_max = mass_cfg.max
    tbin_dir = Path(cfg.moment_fit.get_run_dir(max_l, m_min, m_max)) / tbin
    if not tbin_dir.is_dir():
        return results

    mass_var = (getattr(mass_cfg, "variable", "") or os.environ.get("MOM2AMP_MASS_VAR", "")).strip()
    if not mass_var:
        raise ValueError(
            "analysis.mass_binning.variable must be configured (or MOM2AMP_MASS_VAR set) "
            "to locate mass bin directories."
        )
    dir_pat = re.compile(rf"^{re.escape(mass_var)}([0-9]+(?:\.[0-9]+)?)_?$")
    cand_names = []
    for name in (preferred_fname, "ResultsBruMcmcFixedCovariance.root", "ResultsBruMcmcCovariance.root"):
        if name and name not in cand_names:
            cand_names.append(name)

    for sub in tbin_dir.iterdir():
        if not sub.is_dir() or ".bak" in sub.name:
            continue
        match = dir_pat.fullmatch(sub.name)
        if not match:
            continue
        mass_val = float(match.group(1))
        for fname in cand_names:
            fpath = sub / fname
            if fpath.is_file():
                results.append((mass_val, fpath))
                break

    results.sort(key=lambda item: item[0])
    return results


def _extract_root_primitive_series(obj: Any, ROOT: Any) -> Optional[Dict[str, np.ndarray]]:
    """Extract x/y arrays (and asymmetric errors when available) from a TGraph/RooHist/RooCurve/TH1."""
    if isinstance(obj, ROOT.TGraph):
        n_pts = int(obj.GetN())
        if n_pts <= 0:
            return None
        x_buf = obj.GetX()
        y_buf = obj.GetY()
        xs = np.array([float(x_buf[i]) for i in range(n_pts)], dtype=np.float64)
        ys = np.array([float(y_buf[i]) for i in range(n_pts)], dtype=np.float64)
        if isinstance(obj, ROOT.TGraphAsymmErrors) or hasattr(obj, "GetErrorYlow"):
            ey_lo = np.array([max(0.0, float(obj.GetErrorYlow(i))) for i in range(n_pts)], dtype=np.float64)
            ey_hi = np.array([max(0.0, float(obj.GetErrorYhigh(i))) for i in range(n_pts)], dtype=np.float64)
            ex_lo = np.array([max(0.0, float(obj.GetErrorXlow(i))) for i in range(n_pts)], dtype=np.float64)
            ex_hi = np.array([max(0.0, float(obj.GetErrorXhigh(i))) for i in range(n_pts)], dtype=np.float64)
        elif isinstance(obj, ROOT.TGraphErrors):
            ey = np.array([max(0.0, float(obj.GetErrorY(i))) for i in range(n_pts)], dtype=np.float64)
            ex = np.array([max(0.0, float(obj.GetErrorX(i))) for i in range(n_pts)], dtype=np.float64)
            ey_lo, ey_hi, ex_lo, ex_hi = ey, ey, ex, ex
        else:
            zeros = np.zeros(n_pts, dtype=np.float64)
            ey_lo, ey_hi, ex_lo, ex_hi = zeros, zeros, zeros, zeros
        return {
            "x": xs,
            "y": ys,
            "ex_lo": ex_lo,
            "ex_hi": ex_hi,
            "ey_lo": ey_lo,
            "ey_hi": ey_hi,
        }

    if isinstance(obj, ROOT.TH1):
        nb = int(obj.GetNbinsX())
        if nb <= 0:
            return None
        xs = np.array([float(obj.GetBinCenter(b)) for b in range(1, nb + 1)], dtype=np.float64)
        ys = np.array([float(obj.GetBinContent(b)) for b in range(1, nb + 1)], dtype=np.float64)
        ey = np.array([max(0.0, float(obj.GetBinError(b))) for b in range(1, nb + 1)], dtype=np.float64)
        ex = np.array([0.5 * float(obj.GetBinWidth(b)) for b in range(1, nb + 1)], dtype=np.float64)
        return {
            "x": xs,
            "y": ys,
            "ex_lo": ex,
            "ex_hi": ex,
            "ey_lo": ey,
            "ey_hi": ey,
        }

    return None


def _collect_pad_primitives(pad: Any, ROOT: Any) -> List[Any]:
    """Recursively collect leaf primitives inside a ROOT TPad."""
    items: List[Any] = []
    if not pad or not hasattr(pad, "GetListOfPrimitives"):
        return items
    prims = pad.GetListOfPrimitives()
    if not prims:
        return items
    for i in range(prims.GetSize()):
        obj = prims.At(i)
        if not obj:
            continue
        if isinstance(obj, ROOT.TPad) and obj is not pad:
            items.extend(_collect_pad_primitives(obj, ROOT))
        else:
            items.append(obj)
    return items


def _extract_angular_canvases_from_root(root_path: Path) -> Dict[str, Dict[str, Any]]:
    """Read BruFit PlotDataModel angular TCanvas data/fit/pull series via PyROOT."""
    try:
        import ROOT
    except ImportError as exc:
        raise _RootUnavailableError(str(exc)) from exc

    ROOT.gROOT.SetBatch(True)
    tfile = ROOT.TFile.Open(str(root_path), "READ")
    if not tfile or tfile.IsZombie():
        if tfile:
            tfile.Close()
        return {}

    extracted: Dict[str, Dict[str, Any]] = {}
    try:
        keys = tfile.GetListOfKeys()
        if not keys:
            return extracted

        for key_idx in range(keys.GetSize()):
            key_obj = keys.At(key_idx)
            if not key_obj or key_obj.GetClassName() != "TCanvas":
                continue
            var_key = _classify_angular_canvas_name(str(key_obj.GetName()))
            if var_key is None or var_key in extracted:
                continue

            canvas = key_obj.ReadObj()
            if not canvas:
                continue

            pad_main = canvas.GetPad(1) or canvas
            main_prims = _collect_pad_primitives(pad_main, ROOT)

            data_obj = None
            fit_obj = None
            for obj in main_prims:
                oname = str(obj.GetName())
                if not (isinstance(obj, ROOT.TGraph) or isinstance(obj, ROOT.TH1)):
                    continue
                if "h_Data" in oname and "pull" not in oname.lower() and "resid" not in oname.lower():
                    data_obj = obj
                elif "TotalPDF" in oname and "pull" not in oname.lower() and "resid" not in oname.lower():
                    fit_obj = obj

            if fit_obj is None:
                for obj in main_prims:
                    oname = str(obj.GetName())
                    if (isinstance(obj, ROOT.TGraph) or isinstance(obj, ROOT.TH1)) and (
                        "PDF" in oname or "Moments" in oname
                    ) and "h_Data" not in oname and "pull" not in oname.lower() and "resid" not in oname.lower():
                        fit_obj = obj
                        break

            data_series = _extract_root_primitive_series(data_obj, ROOT) if data_obj is not None else None
            fit_series = _extract_root_primitive_series(fit_obj, ROOT) if fit_obj is not None else None
            if data_series is None or fit_series is None:
                continue

            # Trim closed polygon return segments if a RooCurve includes envelope loopbacks
            fx = fit_series["x"]
            fy = fit_series["y"]
            if len(fx) >= 2:
                back_idx = np.where(np.diff(fx) < -1e-9)[0]
                if len(back_idx) > 0:
                    cut = int(back_idx[0]) + 1
                    fx = fx[:cut]
                    fy = fy[:cut]

            # Optional pull histogram in subpad 2
            pull_x = data_series["x"]
            pull_y = None
            pull_ey = np.ones_like(data_series["x"])
            pad_pull = canvas.GetPad(2)
            if pad_pull and pad_pull is not pad_main:
                for obj in _collect_pad_primitives(pad_pull, ROOT):
                    oname = str(obj.GetName())
                    if "pull_" in oname and (isinstance(obj, ROOT.TGraph) or isinstance(obj, ROOT.TH1)):
                        p_ser = _extract_root_primitive_series(obj, ROOT)
                        if p_ser is not None and len(p_ser["x"]) > 0:
                            pull_x = p_ser["x"]
                            pull_y = p_ser["y"]
                            pull_ey = np.where(
                                p_ser["ey_lo"] > 0,
                                0.5 * (p_ser["ey_lo"] + p_ser["ey_hi"]),
                                np.ones_like(pull_y),
                            )
                            break

            if pull_y is None:
                fit_at_data = np.interp(data_series["x"], fx, fy)
                err_sym = 0.5 * (data_series["ey_lo"] + data_series["ey_hi"])
                pull_y = np.where(err_sym > 0.0, (data_series["y"] - fit_at_data) / err_sym, 0.0)

            extracted[var_key] = {
                "data_x": data_series["x"],
                "data_y": data_series["y"],
                "data_ey_lo": data_series["ey_lo"],
                "data_ey_hi": data_series["ey_hi"],
                "fit_x": fx,
                "fit_y": fy,
                "pull_x": pull_x,
                "pull_y": pull_y,
                "pull_ey": pull_ey,
            }
    finally:
        tfile.Close()

    return extracted


def load_angular_distributions(
    cfg: MomentFitConfig,
    tbin: str,
    max_l: int,
) -> List[Dict[str, Any]]:
    """Load per-mass-bin angular Data/Fit distributions from BruFit result ROOT files."""
    mass_files = _resolve_mcmc_mass_result_files(cfg, tbin, max_l)
    if not mass_files:
        return []

    records: List[Dict[str, Any]] = []
    for mass, root_path in mass_files:
        try:
            angles = _extract_angular_canvases_from_root(root_path)
        except _RootUnavailableError:
            print(
                "  [Notice] PyROOT is unavailable in this environment; "
                "skipping angular distribution extraction from BruFit canvases."
            )
            return []
        except Exception as exc:
            print(f"  [Warning] Failed reading angular canvases from {root_path}: {exc}")
            continue
        if angles:
            records.append({"mass": mass, "root_path": root_path, "angles": angles})
    return records


def _compute_angular_chi2_ndf(rec: Dict[str, np.ndarray]) -> Tuple[float, int]:
    """Compute diagonal chi2 / ndf between data points and interpolated fit curve."""
    x = rec["data_x"]
    y = rec["data_y"]
    ey = 0.5 * (rec["data_ey_lo"] + rec["data_ey_hi"])
    y_fit = np.interp(x, rec["fit_x"], rec["fit_y"])
    mask = ey > 0.0
    if not np.any(mask):
        return 0.0, 0
    chi2 = float(np.sum(((y[mask] - y_fit[mask]) / ey[mask]) ** 2))
    return chi2, int(np.sum(mask))


def _style_angular_data_fit_panel(
    ax: Any,
    rec: Dict[str, np.ndarray],
    show_legend: bool = True,
    show_chi2: bool = True,
    marker_size: float = 3.2,
    linewidth: float = 1.6,
) -> None:
    """Plot Data errorbars and BruFit TotalPDF fit curve on a single matplotlib axes."""
    ax.errorbar(
        rec["data_x"],
        rec["data_y"],
        yerr=[rec["data_ey_lo"], rec["data_ey_hi"]],
        fmt="o",
        color="black",
        ecolor="black",
        markersize=marker_size,
        elinewidth=0.9,
        capsize=1.5,
        label="Data",
        zorder=3,
    )
    ax.plot(
        rec["fit_x"],
        rec["fit_y"],
        "-",
        color="#d62728",
        linewidth=linewidth,
        label="Moment Fit",
        zorder=4,
    )
    ax.axhline(0.0, color="gray", linestyle="--", linewidth=0.7, alpha=0.5, zorder=1)
    y_min_val = float(np.min(rec["data_y"] - rec["data_ey_lo"]))
    y_max_val = float(max(np.max(rec["data_y"] + rec["data_ey_hi"]), np.max(rec["fit_y"])))
    if y_min_val >= 0.0 and y_max_val > 0.0:
        ax.set_ylim(0.0, y_max_val * 1.18)
    elif y_max_val > y_min_val:
        pad = 0.12 * (y_max_val - y_min_val)
        ax.set_ylim(y_min_val - pad, y_max_val + pad * 1.4)

    if show_chi2:
        chi2, ndf = _compute_angular_chi2_ndf(rec)
        if ndf > 0:
            ax.text(
                0.03,
                0.95,
                rf"$\chi^2/\mathrm{{bins}} = {chi2:.1f}/{ndf}$",
                transform=ax.transAxes,
                ha="left",
                va="top",
                fontsize=7.5,
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none", alpha=0.75),
                zorder=5,
            )
    if show_legend:
        ax.legend(frameon=True, fontsize=7.8, loc="upper right")


def _style_angular_pull_panel(ax: Any, rec: Dict[str, np.ndarray]) -> None:
    """Plot normalized pulls (Data - Fit) / sigma on the bottom subpanel."""
    ax.axhspan(-3.0, 3.0, color="#d0d7de", alpha=0.35, zorder=0)
    ax.axhspan(-1.0, 1.0, color="#a8c2dd", alpha=0.35, zorder=0)
    ax.axhline(0.0, color="black", linestyle="-", linewidth=0.8, zorder=1)
    ax.axhline(3.0, color="gray", linestyle=":", linewidth=0.7, zorder=1)
    ax.axhline(-3.0, color="gray", linestyle=":", linewidth=0.7, zorder=1)
    ax.errorbar(
        rec["pull_x"],
        rec["pull_y"],
        yerr=rec.get("pull_ey"),
        fmt="o",
        color="black",
        ecolor="black",
        markersize=2.5,
        elinewidth=0.7,
        capsize=1.0,
        zorder=3,
    )
    max_abs = float(np.max(np.abs(rec["pull_y"]))) if len(rec["pull_y"]) else 3.5
    lim = max(3.6, min(8.0, max_abs * 1.15))
    ax.set_ylim(-lim, lim)
    ax.set_ylabel("Pull", fontsize=8.5)


def _render_three_angle_pull_figure(
    angle_records: Dict[str, Dict[str, np.ndarray]],
    avail_angles: List[str],
    meta_map: Dict[str, Dict[str, Any]],
    title: str,
    figsize: Tuple[float, float],
    output_targets: List[Path],
    formats: Tuple[str, ...],
    png_dpi: int = 220,
) -> List[Path]:
    """Render a 2 x N_angles Data-vs-Fit + Pull figure and save to requested formats."""
    import matplotlib.pyplot as plt

    n_ang = len(avail_angles)
    fig, axes = plt.subplots(
        2,
        n_ang,
        figsize=figsize,
        sharex="col",
        dpi=150,
        gridspec_kw={
            "height_ratios": [3.0, 1.0],
            "hspace": 0.08,
            "wspace": 0.24,
            "top": 0.89,
            "bottom": 0.12,
            "left": 0.08,
            "right": 0.98,
        },
    )
    axes_arr = np.atleast_2d(axes).reshape(2, n_ang)
    for c_idx, var_key in enumerate(avail_angles):
        meta = meta_map[var_key]
        ax_top = axes_arr[0, c_idx]
        ax_bot = axes_arr[1, c_idx]
        ang_rec = angle_records[var_key]
        _style_angular_data_fit_panel(ax_top, ang_rec, show_legend=(c_idx == 0), show_chi2=True)
        _style_angular_pull_panel(ax_bot, ang_rec)
        ax_top.set_title(meta["title"], fontsize=11, pad=5)
        ax_top.set_xlim(*meta["xlim"])
        ax_bot.set_xlim(*meta["xlim"])
        ax_bot.set_xlabel(meta["xlabel"], fontsize=10.5)
        ax_top.grid(False)
        ax_bot.grid(False)
        if c_idx == 0:
            ax_top.set_ylabel("Weighted Events / Bin", fontsize=10.0)
        else:
            ax_bot.set_ylabel("")

    fig.suptitle(title, fontsize=11.8, y=0.97)
    saved: List[Path] = []
    for target, fmt in zip(output_targets, formats):
        fig.savefig(target, dpi=png_dpi if fmt == "png" else None, bbox_inches="tight")
        saved.append(target)
    plt.close(fig)
    return saved


def plot_angular_distributions(
    cfg: MomentFitConfig,
    tbin: str,
    max_l: int,
    out_dir: str,
    records: List[Dict[str, Any]],
    formats: Tuple[str, ...] = ("pdf", "png"),
    plot_bins: bool = True,
) -> List[Path]:
    """Plot angular distributions (cosTheta, phi, Phi) comparing BruFit fit results and data."""
    if not records:
        return []

    import math
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    saved_paths: List[Path] = []
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    meta_map = _angular_var_metadata(cfg)
    avail_angles = [v for v in _ANGULAR_VAR_ORDER if any(v in rec["angles"] for rec in records)]
    if not avail_angles:
        return saved_paths

    # 1. Mass-integrated 3-panel summary (top: Data vs Fit, bottom: Pull)
    integrated: Dict[str, Dict[str, np.ndarray]] = {}
    for var_key in avail_angles:
        var_recs = [rec["angles"][var_key] for rec in records if var_key in rec["angles"]]
        if not var_recs:
            continue
        # Group by modal bin count so summing stays exact across matching mass bins
        counts_by_len: Dict[int, List[Dict[str, np.ndarray]]] = {}
        for vr in var_recs:
            counts_by_len.setdefault(len(vr["data_x"]), []).append(vr)
        modal_recs = max(counts_by_len.values(), key=len)
        ref = modal_recs[0]
        ref_x = ref["data_x"]
        ref_fx = ref["fit_x"]
        sum_y = np.zeros_like(ref_x, dtype=np.float64)
        sum_var_lo = np.zeros_like(ref_x, dtype=np.float64)
        sum_var_hi = np.zeros_like(ref_x, dtype=np.float64)
        sum_fy = np.zeros_like(ref_fx, dtype=np.float64)
        for vr in modal_recs:
            sum_y += vr["data_y"]
            sum_var_lo += vr["data_ey_lo"] ** 2
            sum_var_hi += vr["data_ey_hi"] ** 2
            sum_fy += np.interp(ref_fx, vr["fit_x"], vr["fit_y"])
        ey_lo = np.sqrt(sum_var_lo)
        ey_hi = np.sqrt(sum_var_hi)
        err_sym = 0.5 * (ey_lo + ey_hi)
        fit_at_x = np.interp(ref_x, ref_fx, sum_fy)
        pull_y = np.where(err_sym > 0.0, (sum_y - fit_at_x) / err_sym, 0.0)
        integrated[var_key] = {
            "data_x": ref_x,
            "data_y": sum_y,
            "data_ey_lo": ey_lo,
            "data_ey_hi": ey_hi,
            "fit_x": ref_fx,
            "fit_y": sum_fy,
            "pull_x": ref_x,
            "pull_y": pull_y,
            "pull_ey": np.ones_like(ref_x),
        }

    if integrated:
        n_ang = len(avail_angles)
        m_lo = records[0]["mass"]
        m_hi = records[-1]["mass"]
        saved_paths.extend(
            _render_three_angle_pull_figure(
                angle_records=integrated,
                avail_angles=avail_angles,
                meta_map=meta_map,
                title=rf"{tbin} (Lmax={max_l}) — Mass-Integrated Angular Distributions ({len(records)} bins, $m\in[{m_lo:.2f}, {m_hi:.2f}]$ GeV)",
                figsize=(4.8 * n_ang, 5.2),
                output_targets=[out_path / f"angular_integrated.{fmt}" for fmt in formats],
                formats=formats,
                png_dpi=250,
            )
        )

    # 2. Multi-bin grid per angular variable
    for var_key in avail_angles:
        meta = meta_map[var_key]
        var_records = [rec for rec in records if var_key in rec["angles"]]
        if not var_records:
            continue
        n_panels = len(var_records)
        ncols = min(6, n_panels)
        nrows = max(1, int(math.ceil(n_panels / float(ncols))))
        fig, axes = plt.subplots(
            nrows, ncols,
            figsize=(3.0 * ncols, 2.4 * nrows),
            sharex=True,
            dpi=150,
            squeeze=False,
        )
        flat_axes = axes.flatten()
        for idx, rec in enumerate(var_records):
            ax = flat_axes[idx]
            ang_rec = rec["angles"][var_key]
            _style_angular_data_fit_panel(
                ax, ang_rec, show_legend=(idx == 0), show_chi2=True, marker_size=2.0, linewidth=1.3
            )
            ax.set_title(f"m = {rec['mass']:.3f} GeV", fontsize=8.8, pad=3)
            ax.set_xlim(*meta["xlim"])
            ax.grid(False)
            row_idx = idx // ncols
            col_idx = idx % ncols
            if row_idx == nrows - 1 or (idx + ncols >= n_panels):
                ax.set_xlabel(meta["xlabel"], fontsize=8.5)
            if col_idx == 0:
                ax.set_ylabel("Events", fontsize=8.5)
        for j in range(n_panels, len(flat_axes)):
            flat_axes[j].set_visible(False)

        fig.suptitle(
            f"{tbin} (Lmax={max_l}) — {meta['title']} Data vs. Moment Fit Across Mass Bins",
            fontsize=12.0,
            y=0.995,
        )
        fig.tight_layout(rect=[0, 0, 1, 0.96])
        for fmt in formats:
            target = out_path / f"angular_{meta['stem']}_grid.{fmt}"
            fig.savefig(target, dpi=220 if fmt == "png" else None, bbox_inches="tight")
            saved_paths.append(target)
        plt.close(fig)

    # 3. Per-mass-bin 3-angle Data vs Fit + Pull figures
    if plot_bins:
        bins_dir = out_path / "bins"
        bins_dir.mkdir(parents=True, exist_ok=True)
        for rec in records:
            bin_angles = [v for v in _ANGULAR_VAR_ORDER if v in rec["angles"]]
            if not bin_angles:
                continue
            n_ang = len(bin_angles)
            saved_paths.extend(
                _render_three_angle_pull_figure(
                    angle_records=rec["angles"],
                    avail_angles=bin_angles,
                    meta_map=meta_map,
                    title=f"{tbin} (Lmax={max_l}, m = {rec['mass']:.3f} GeV) — Angular Distributions: Data vs. Fit",
                    figsize=(4.6 * n_ang, 4.9),
                    output_targets=[bins_dir / f"angular_m{rec['mass']:.3f}.{fmt}" for fmt in formats],
                    formats=formats,
                    png_dpi=220,
                )
            )

    return saved_paths


def _select_external_moment_branches(
    branches: set[str],
    yield_branch: str,
    weight_branch: str,
    max_l: int,
    root_path: Path,
) -> Tuple[List[str], List[str]]:
    if yield_branch not in branches:
        raise _RootSchemaError(
            f"Yield branch {yield_branch!r} not found in {root_path}."
        )
    current_moments = sorted(
        name
        for name in branches
        if re.fullmatch(r"H_\d+_\d+_\d+", name)
        and int(name.split("_")[2]) <= max_l
        and name != "H_0_0_0"
    )
    if not current_moments:
        raise _RootSchemaError(f"No moment branches up to L={max_l} found in {root_path}.")
    columns = [yield_branch, *current_moments]
    if weight_branch:
        if weight_branch not in branches:
            raise _RootSchemaError(
                f"Chain-weight branch {weight_branch!r} not found in {root_path}."
            )
        columns.append(weight_branch)
    return current_moments, columns


def _read_root_tree_columns(
    root_path: Path,
    tree_name: str,
    columns: List[str],
) -> Dict[str, np.ndarray]:
    """Read fixed columns from a ROOT tree via uproot, falling back to PyROOT on reader errors."""
    import uproot

    try:
        with uproot.open(root_path) as root_file:
            if tree_name not in root_file:
                raise _RootSchemaError(f"Tree {tree_name!r} not found in {root_path}.")
            tree = root_file[tree_name]
            missing = set(columns).difference(str(k) for k in tree.keys())
            if missing:
                raise _RootSchemaError(
                    f"Tree {tree_name!r} in {root_path} is missing branches: "
                    f"{', '.join(sorted(missing))}."
                )
            return tree.arrays(columns, library="np")
    except _RootSchemaError:
        raise
    except Exception as uproot_err:
        try:
            import ROOT
        except ImportError:
            raise uproot_err

        ROOT.gROOT.SetBatch(True)
        tfile = ROOT.TFile.Open(str(root_path), "READ")
        if not tfile or tfile.IsZombie():
            if tfile:
                tfile.Close()
            raise uproot_err
        try:
            ttree = tfile.Get(tree_name)
            if not ttree:
                raise _RootSchemaError(f"Tree {tree_name!r} not found in {root_path}.")
            branches = {br.GetName() for br in ttree.GetListOfBranches()}
            missing = set(columns).difference(branches)
            if missing:
                raise _RootSchemaError(
                    f"Tree {tree_name!r} in {root_path} is missing branches: "
                    f"{', '.join(sorted(missing))}."
                )
        finally:
            tfile.Close()
        return ROOT.RDataFrame(tree_name, str(root_path)).AsNumpy(columns)


def _read_external_mcmc_tree(
    root_path: Path,
    tree_name: str,
    yield_branch: str,
    weight_branch: str,
    max_l: int,
) -> Tuple[List[str], Dict[str, np.ndarray]]:
    """Read MCMC moment branches from an external ROOT file via uproot with PyROOT fallback."""
    import uproot

    try:
        with uproot.open(root_path) as root_file:
            if tree_name not in root_file:
                raise _RootSchemaError(
                    f"Tree {tree_name!r} not found in {root_path}."
                )
            tree = root_file[tree_name]
            branches = {str(name) for name in tree.keys()}
            current_moments, columns = _select_external_moment_branches(
                branches, yield_branch, weight_branch, max_l, root_path
            )
            return current_moments, tree.arrays(columns, library="np")
    except _RootSchemaError:
        raise
    except Exception as uproot_err:
        try:
            import ROOT
        except ImportError:
            raise uproot_err

        ROOT.gROOT.SetBatch(True)
        tfile = ROOT.TFile.Open(str(root_path), "READ")
        if not tfile or tfile.IsZombie():
            if tfile:
                tfile.Close()
            raise uproot_err
        try:
            ttree = tfile.Get(tree_name)
            if not ttree:
                raise _RootSchemaError(
                    f"Tree {tree_name!r} not found in {root_path}."
                )
            branches = {br.GetName() for br in ttree.GetListOfBranches()}
        finally:
            tfile.Close()

        current_moments, columns = _select_external_moment_branches(
            branches, yield_branch, weight_branch, max_l, root_path
        )
        return current_moments, ROOT.RDataFrame(tree_name, str(root_path)).AsNumpy(columns)


def _load_external_mcmc_moments(
    cfg: MomentFitConfig,
    tbin: str,
    max_l: int,
) -> Optional[Dict[str, Dict[str, np.ndarray]]]:
    """Load unnormalized moments from configured per-mass BruFit result files."""
    p_cfg = cfg.plotting
    results_dir = Path(p_cfg.mcmc_results_dir)
    if p_cfg.mcmc_results_layout not in ("nested", "flat_mass_t"):
        raise ValueError(
            "plotting.mcmc_results_layout must be 'nested' or 'flat_mass_t', "
            f"got {p_cfg.mcmc_results_layout!r}."
        )

    mass_cfg = cfg.analysis.mass_binning
    masses = [mass_cfg.get_bin_center(i) for i in range(mass_cfg.n_bins)]
    if p_cfg.mcmc_results_layout == "flat_mass_t":
        mass_dirs = [
            results_dir / f"{mass_cfg.variable}{mass:.6f}_{tbin}_"
            for mass in masses
        ]
    else:
        mass_dirs = [
            results_dir / tbin / f"{mass_cfg.variable}{mass:.6f}_"
            for mass in masses
        ]

    t_match = re.fullmatch(
        rf"{re.escape(cfg.analysis.t_variable)}(-?(?:\d+(?:\.\d*)?|\.\d+))",
        tbin,
    )
    if t_match is None:
        raise ValueError(
            f"Cannot parse t value from t-bin {tbin!r} using "
            f"analysis.t_variable={cfg.analysis.t_variable!r}."
        )
    t_value = float(t_match.group(1))

    acceptance_values: Optional[Dict[Tuple[float, float], float]] = None
    acceptance_path = (
        Path(p_cfg.mcmc_acceptance_file)
        if p_cfg.mcmc_acceptance_file
        else results_dir / "acceptance.root"
    )
    if acceptance_path.is_file():
        required = sorted({"mass", "t", "acceptance"})
        try:
            acceptance_data = _read_root_tree_columns(acceptance_path, "acceptance", required)
        except _RootSchemaError as exc:
            msg = str(exc)
            if "Tree 'acceptance' not found" in msg:
                raise ValueError(f"Acceptance tree not found in {acceptance_path}.") from exc
            if "missing branches:" in msg:
                missing_part = msg.split("missing branches:", 1)[1].strip().rstrip(".")
                raise ValueError(
                    f"Acceptance tree in {acceptance_path} is missing branches: {missing_part}."
                ) from exc
            raise
        acceptance_values = {}
        for mass, t_val, acceptance in zip(
            acceptance_data["mass"],
            acceptance_data["t"],
            acceptance_data["acceptance"],
        ):
            key = (round(float(mass), 6), round(float(t_val), 6))
            if key in acceptance_values:
                raise ValueError(
                    f"Duplicate acceptance entry for mass={key[0]:.6f}, t={key[1]:.6f}."
                )
            acceptance_values[key] = float(acceptance)
    elif p_cfg.mcmc_acceptance_file:
        raise FileNotFoundError(
            f"Configured MCMC acceptance file does not exist: {acceptance_path}"
        )
    else:
        print(
            f"  [Warning] Acceptance file not found at {acceptance_path}; "
            "plotting uncorrected unnormalized moments."
        )

    result_lists: Dict[str, Dict[str, List[float]]] = {}
    moment_branches: Optional[List[str]] = None
    missing_files = 0
    loaded_files = 0
    for mass, mass_dir in zip(masses, mass_dirs):
        root_path = mass_dir / p_cfg.mcmc_results_filename
        if not root_path.is_file():
            missing_files += 1
            continue

        current_moments, arrays = _read_external_mcmc_tree(
            root_path=root_path,
            tree_name=p_cfg.mcmc_tree_name,
            yield_branch=p_cfg.mcmc_yield_branch,
            weight_branch=p_cfg.mcmc_weight_branch,
            max_l=max_l,
        )
        if moment_branches is None:
            moment_branches = current_moments
        elif current_moments != moment_branches:
            raise ValueError(
                f"Moment branches differ between mass bins; inconsistent file: {root_path}."
            )

        yields = np.asarray(arrays[p_cfg.mcmc_yield_branch], dtype=np.float64)
        weights = (
            np.asarray(arrays[p_cfg.mcmc_weight_branch], dtype=np.float64)
            if p_cfg.mcmc_weight_branch
            else np.ones_like(yields)
        )
        if yields.size == 0 or weights.shape != yields.shape:
            raise ValueError(f"Empty or inconsistent MCMC samples in {root_path}.")
        if not np.all(np.isfinite(yields)) or not np.all(np.isfinite(weights)) or np.any(weights < 0):
            raise ValueError(f"Non-finite samples or negative chain weights in {root_path}.")
        weight_sum = float(np.sum(weights))
        if weight_sum <= 0:
            raise ValueError(f"Chain weights sum to zero in {root_path}.")

        acceptance = 1.0
        if acceptance_values is not None:
            key = (round(float(mass), 6), round(t_value, 6))
            if key not in acceptance_values:
                raise ValueError(
                    f"No acceptance value for mass={mass:.6f}, t={t_value:.6f} "
                    f"in {acceptance_path}."
                )
            acceptance = acceptance_values[key]
            if not np.isfinite(acceptance) or acceptance <= 0:
                raise ValueError(
                    f"Invalid acceptance {acceptance} for mass={mass:.6f}, t={t_value:.6f}."
                )

        moment_samples = {"H_0_0_0": yields}
        for moment_name in current_moments:
            moment_values = np.asarray(arrays[moment_name], dtype=np.float64)
            if moment_values.shape != yields.shape or not np.all(np.isfinite(moment_values)):
                raise ValueError(f"Invalid samples for {moment_name} in {root_path}.")
            moment_samples[moment_name] = moment_values * yields / 2.0

        for moment_name, samples in moment_samples.items():
            mean = float(np.average(samples, weights=weights))
            variance = float(np.average((samples - mean) ** 2, weights=weights))
            result = result_lists.setdefault(moment_name, {"mass": [], "val": [], "err": []})
            result["mass"].append(mass)
            result["val"].append(mean / acceptance)
            result["err"].append(float(np.sqrt(max(variance, 0.0))) / acceptance)
        loaded_files += 1

    if missing_files:
        print(
            f"  [Warning] Missing {missing_files} of {len(masses)} expected MCMC result "
            f"files for {tbin}; using the available mass bins."
        )
    if not loaded_files:
        return None

    print(
        f"  [Info] Loaded unnormalized MCMC moments from {loaded_files} mass bins "
        f"for {tbin}."
    )
    return {
        name: {key: np.asarray(values, dtype=np.float64) for key, values in series.items()}
        for name, series in result_lists.items()
    }


def _write_mcmc_moment_graphs(
    moments: Dict[str, Dict[str, np.ndarray]],
    output_file: Union[str, Path],
) -> Path:
    """Write MCMC moment data as TGraphErrors for the mom2amp plotting workflow."""
    from array import array

    import ROOT

    ROOT.gROOT.SetBatch(True)
    output_path = Path(output_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary_path = output_path.with_name(
        f".{output_path.stem}.{os.getpid()}.tmp.root"
    )
    root_file = ROOT.TFile.Open(str(temporary_path), "RECREATE")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Could not create unnormalized moment ROOT file: {temporary_path}")

    try:
        root_file.cd()
        written = 0
        for moment_name, values in moments.items():
            indices = parse_moment_tuple(moment_name)
            if indices is None:
                raise ValueError(f"Invalid moment name for ROOT graph export: {moment_name!r}.")

            masses = np.asarray(values["mass"], dtype=np.float64)
            means = np.asarray(values["val"], dtype=np.float64)
            errors = np.asarray(values["err"], dtype=np.float64)
            if (
                masses.size == 0
                or means.shape != masses.shape
                or errors.shape != masses.shape
                or not np.all(np.isfinite(masses))
                or not np.all(np.isfinite(means))
                or not np.all(np.isfinite(errors))
            ):
                raise ValueError(f"Invalid graph data for moment {moment_name!r}.")

            sort_idx = np.argsort(masses)
            graph_name = (
                f"gr_unnormalized_moments_{indices[0]}_{indices[1]}_{indices[2]}_vs_mass"
            )
            graph = ROOT.TGraphErrors(
                len(masses),
                array("d", masses[sort_idx]),
                array("d", means[sort_idx]),
                array("d", np.zeros_like(masses)),
                array("d", errors[sort_idx]),
            )
            graph.SetName(graph_name)
            if graph.Write(graph_name, ROOT.TObject.kOverwrite) <= 0:
                raise OSError(f"Could not write ROOT graph {graph_name!r} to {temporary_path}.")
            written += 1

        if not written:
            raise ValueError("No unnormalized moment graphs were available to export.")
    except Exception:
        root_file.Close()
        temporary_path.unlink(missing_ok=True)
        raise
    else:
        root_file.Close()

    if not temporary_path.is_file() or temporary_path.stat().st_size == 0:
        raise OSError(f"Unnormalized moment ROOT file was not written: {temporary_path}")
    os.replace(temporary_path, output_path)
    return output_path


def plot_multi_max_l_moment(
    moment_name: str,
    tbin: str,
    max_ls: List[int],
    out_dir: str,
    la_by_max_l: Dict[int, Dict[str, np.ndarray]],
    mcmc_by_max_l: Dict[int, Dict[str, np.ndarray]],
    formats: Tuple[str, ...] = ("pdf", "png"),
    mass_axis_label: Optional[str] = None,
) -> List[Path]:
    """Plot Linear Algebra and MCMC results for multiple Lmax values together."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    saved_paths: List[Path] = []
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8.0, 5.2), dpi=150)
    markers = ("o", "^", "s", "D", "v", "P")
    colors = ("#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf")

    has_data = False
    for index, max_l in enumerate(max_ls):
        marker = markers[index % len(markers)]
        for source_index, (data_by_max_l, label) in enumerate(
            (
                (la_by_max_l, "Linear Algebra"),
                (mcmc_by_max_l, "BruFit MCMC"),
            )
        ):
            data = data_by_max_l.get(max_l)
            if data is None or moment_name not in data:
                continue
            moment = data[moment_name]
            if not len(moment.get("mass", [])):
                continue
            ax.errorbar(
                moment["mass"],
                moment["val"],
                yerr=moment["err"],
                fmt=marker,
                color=colors[(index * 2 + source_index) % len(colors)],
                ecolor=colors[(index * 2 + source_index) % len(colors)],
                elinewidth=1.2,
                capsize=3.0,
                markersize=5.0,
                label=f"{label} (Lmax={max_l})",
            )
            has_data = True

    if not has_data:
        plt.close(fig)
        return saved_paths

    ax.axhline(0, color="gray", linestyle="--", linewidth=0.8, alpha=0.7)
    ax.set_xlabel(
        mass_axis_label or format_system_mass_label(symbol="m", style="subscript"),
        fontsize=12,
    )
    ax.set_ylabel(_moment_axis_label(moment_name), fontsize=12)
    ax.set_title(
        f"{format_moment_label(moment_name)} — Linear Algebra vs MCMC "
        f"({tbin}, Lmax={', '.join(map(str, max_ls))})",
        fontsize=13,
        pad=10,
    )
    ax.legend(frameon=True, facecolor="white", edgecolor="#cccccc", fontsize=10.5, loc="best")
    ax.grid(False, which="both")
    plt.tight_layout()

    base_filename = f"moments_overlay_{moment_name}"
    for fmt in formats:
        target = out_path / f"{base_filename}.{fmt}"
        fig.savefig(target, dpi=300 if fmt == "png" else None, bbox_inches="tight")
        saved_paths.append(target)
    plt.close(fig)
    return saved_paths


def plot_moments_across_tbins(
    moments: List[str],
    tbins: List[str],
    max_ls: List[int],
    out_dir: str,
    la_by_tbin: Dict[str, Dict[int, Dict[str, Dict[str, np.ndarray]]]],
    mcmc_by_tbin: Dict[str, Dict[int, Dict[str, Dict[str, np.ndarray]]]],
    formats: Tuple[str, ...] = ("pdf", "png"),
    mass_axis_label: Optional[str] = None,
) -> List[Path]:
    """Plot each moment with one mass-spectrum panel per t-bin."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from common.utils import parse_t_bin_from_string

    ordered_tbins = sorted(
        tbins,
        key=lambda tbin: (
            parse_t_bin_from_string(tbin) or (float("inf"), float("inf")),
            tbins.index(tbin),
        ),
    )
    if len(ordered_tbins) < 2:
        return []

    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    generated: List[Path] = []
    markers = ("o", "^", "s", "D", "v", "P")
    colors = ("#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf")

    for moment_name in moments:
        fig, axes = plt.subplots(
            1,
            len(ordered_tbins),
            figsize=(max(3.8 * len(ordered_tbins), 8.0), 4.2),
            sharey=False,
            dpi=200,
        )
        axes_list = np.atleast_1d(axes)
        has_data = False

        for tbin_index, tbin in enumerate(ordered_tbins):
            ax = axes_list[tbin_index]
            for max_l_index, max_l in enumerate(max_ls):
                marker = markers[max_l_index % len(markers)]
                for source_index, (data_by_tbin, label) in enumerate(
                    (
                        (la_by_tbin, "Linear Algebra"),
                        (mcmc_by_tbin, "BruFit MCMC"),
                    )
                ):
                    data = data_by_tbin.get(tbin, {}).get(max_l, {}).get(moment_name)
                    if data is None or not len(data.get("mass", [])):
                        continue
                    ax.errorbar(
                        data["mass"],
                        data["val"],
                        yerr=data["err"],
                        fmt=marker,
                        color=colors[(max_l_index * 2 + source_index) % len(colors)],
                        ecolor=colors[(max_l_index * 2 + source_index) % len(colors)],
                        elinewidth=1.0,
                        capsize=2.0,
                        markersize=4.0,
                        label=f"{label} (Lmax={max_l})",
                    )
                    has_data = True

            parsed_tbin = parse_t_bin_from_string(tbin)
            if parsed_tbin:
                t_min, t_max = parsed_tbin
                t_label = (
                    rf"${t_min:.3f} < -t < {t_max:.3f}\ "
                    r"\mathrm{GeV}^2$"
                )
            else:
                t_label = tbin
            ax.set_title(t_label, fontsize=10)
            ax.set_xlabel(
                mass_axis_label or format_system_mass_label(symbol="m", style="subscript"),
                fontsize=10,
            )
            ax.set_ylabel(_moment_axis_label(moment_name), fontsize=10)
            ax.axhline(0, color="gray", linestyle="--", linewidth=0.7, alpha=0.6)
            ax.grid(False, which="both")

        if has_data:
            legend_entries = {}
            for ax in axes_list:
                handles, labels = ax.get_legend_handles_labels()
                for handle, label in zip(handles, labels):
                    legend_entries.setdefault(label, handle)
            if legend_entries:
                fig.legend(
                    legend_entries.values(),
                    legend_entries.keys(),
                    loc="upper center",
                    bbox_to_anchor=(0.5, 0.98),
                    ncol=len(legend_entries),
                    frameon=True,
                    fontsize=8,
                )

            fig.tight_layout(rect=[0, 0, 1, 0.9])
            for fmt in formats:
                target = out_path / f"{moment_name}_vs_t.{fmt}"
                fig.savefig(target, bbox_inches="tight")
                generated.append(target)
        plt.close(fig)

    return generated


def plot_single_moment(
    moment_name: str,
    tbin: str,
    max_l: int,
    out_dir: str,
    la_data: Optional[Dict[str, np.ndarray]] = None,
    mcmc_data: Optional[Dict[str, np.ndarray]] = None,
    mode: str = "overlay",  # "linear_algebra", "mcmc", or "overlay"
    formats: Tuple[str, ...] = ("pdf", "png"),
    mass_axis_label: Optional[str] = None,
) -> List[Path]:
    """
    Plot unnormalized moment vs mass for linear algebra, MCMC, or overlaid on top of each other.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    saved_paths: List[Path] = []
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(8.0, 5.2), dpi=150)

    title_tex = format_moment_label(moment_name)
    has_la = (la_data is not None and len(la_data.get("mass", [])) > 0)
    has_mcmc = (mcmc_data is not None and len(mcmc_data.get("mass", [])) > 0)

    if not has_la and not has_mcmc:
        plt.close(fig)
        return saved_paths

    # Draw Linear Algebra
    if (mode in ("linear_algebra", "overlay")) and has_la:
        ax.errorbar(
            la_data["mass"],
            la_data["val"],
            yerr=la_data["err"],
            fmt="o",
            color="#1f77b4",
            ecolor="#1f77b4",
            elinewidth=1.3,
            capsize=3.0,
            capthick=1.0,
            markersize=5.0,
            label="Linear Algebra (Moments.Main)",
            zorder=3,
        )

    # Draw MCMC
    if (mode in ("mcmc", "overlay")) and has_mcmc:
        ax.errorbar(
            mcmc_data["mass"],
            mcmc_data["val"],
            yerr=mcmc_data["err"],
            fmt="s",
            color="#d62728",
            ecolor="#d62728",
            elinewidth=1.3,
            capsize=3.0,
            capthick=1.0,
            markersize=5.0,
            label="BruFit MCMC (Fixed Covariance)",
            zorder=4,
        )

    # Styling and Labels
    ax.axhline(0, color="gray", linestyle="--", linewidth=0.8, alpha=0.7, zorder=1)
    ax.set_xlabel(
        mass_axis_label or format_system_mass_label(symbol="m", style="subscript"),
        fontsize=12,
    )
    ax.set_ylabel("Unnormalized Moment Value", fontsize=12)

    mode_title_map = {
        "linear_algebra": f"{title_tex} — Linear Algebra",
        "mcmc": f"{title_tex} — BruFit MCMC",
        "overlay": f"{title_tex} — Linear Algebra vs MCMC",
    }
    ax.set_title(
        f"{mode_title_map.get(mode, title_tex)} ({tbin}, $L_{{\\max}}={max_l}$)",
        fontsize=13,
        pad=10,
    )

    ax.legend(frameon=True, facecolor="white", edgecolor="#cccccc", fontsize=10.5, loc="best")
    ax.grid(False, which="both")

    plt.tight_layout()

    prefix_map = {
        "linear_algebra": "moments_linalg",
        "mcmc": "moments_mcmc",
        "overlay": "moments_overlay",
    }
    base_filename = f"{prefix_map.get(mode, 'moments')}_{moment_name}"

    for fmt in formats:
        target = out_path / f"{base_filename}.{fmt}"
        fig.savefig(target, dpi=300 if fmt == "png" else None, bbox_inches="tight")
        saved_paths.append(target)

    plt.close(fig)
    return saved_paths


def plot_overview_grids(
    tbin: str,
    max_l: int,
    out_dir: str,
    la_all: Optional[Dict[str, Dict[str, np.ndarray]]] = None,
    mcmc_all: Optional[Dict[str, Dict[str, np.ndarray]]] = None,
    mode: str = "overlay",
    formats: Tuple[str, ...] = ("pdf", "png"),
    mass_axis_label: Optional[str] = None,
) -> List[Path]:
    """
    Generate multi-panel overview grids for H0, H1, and H2 multipoles.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    saved_paths: List[Path] = []
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # Gather all available moments
    all_keys = set()
    if la_all:
        all_keys.update(la_all.keys())
    if mcmc_all:
        all_keys.update(mcmc_all.keys())

    if not all_keys:
        return saved_paths

    # Group by alpha (0, 1, 2)
    alpha_groups: Dict[int, List[str]] = {0: [], 1: [], 2: []}
    for k in sorted(all_keys):
        tup = parse_moment_tuple(k)
        if tup is not None and tup[0] in alpha_groups:
            alpha_groups[tup[0]].append(k)

    prefix_map = {
        "linear_algebra": "overview_linalg_grid",
        "mcmc": "overview_mcmc_grid",
        "overlay": "overview_overlay_grid",
    }

    for alpha, moments_list in alpha_groups.items():
        if not moments_list:
            continue

        n_moments = len(moments_list)
        n_cols = 3
        n_rows = int(np.ceil(n_moments / n_cols))

        fig, axes = plt.subplots(
            n_rows, n_cols,
            figsize=(5.0 * n_cols, 3.6 * n_rows),
            dpi=150,
            sharex=True,
        )
        axes_flat = axes.flatten() if n_moments > 1 else [axes]

        alpha_name = {0: "H_0", 1: "H_1", 2: "H_2"}.get(alpha, f"H_{alpha}")

        for idx, m_key in enumerate(moments_list):
            ax = axes_flat[idx]
            la_data = la_all.get(m_key) if la_all else None
            mcmc_data = mcmc_all.get(m_key) if mcmc_all else None

            has_la = (la_data is not None and len(la_data.get("mass", [])) > 0)
            has_mcmc = (mcmc_data is not None and len(mcmc_data.get("mass", [])) > 0)

            if (mode in ("linear_algebra", "overlay")) and has_la:
                ax.errorbar(
                    la_data["mass"], la_data["val"], yerr=la_data["err"],
                    fmt="o", color="#1f77b4", ecolor="#1f77b4", elinewidth=1.0,
                    capsize=2.0, markersize=3.5, label="Linear Alg.", zorder=3,
                )

            if (mode in ("mcmc", "overlay")) and has_mcmc:
                ax.errorbar(
                    mcmc_data["mass"], mcmc_data["val"], yerr=mcmc_data["err"],
                    fmt="s", color="#d62728", ecolor="#d62728", elinewidth=1.0,
                    capsize=2.0, markersize=3.5, label="BruFit MCMC", zorder=4,
                )

            ax.axhline(0, color="gray", linestyle="--", linewidth=0.7, alpha=0.7)
            ax.set_title(format_moment_label(m_key), fontsize=11, pad=4)
            ax.grid(False, which="both")

            if idx >= (n_rows - 1) * n_cols:
                ax.set_xlabel(
                    mass_axis_label or format_system_mass_label(symbol="m", style="subscript"),
                    fontsize=10,
                )
            if idx % n_cols == 0:
                ax.set_ylabel("Unnormalized Moment Value", fontsize=10)

        # Hide unused subplots
        for idx in range(n_moments, len(axes_flat)):
            axes_flat[idx].set_visible(False)

        # Add single legend to first subplot or top
        handles, labels = axes_flat[0].get_legend_handles_labels()
        if handles:
            fig.legend(handles, labels, loc="upper right", bbox_to_anchor=(0.98, 0.99), frameon=True, fontsize=10)

        fig.suptitle(
            f"Unnormalized ${alpha_name}$ Multipoles ({mode.replace('_', ' ').title()}) — {tbin}, $L_{{\\max}}={max_l}$",
            fontsize=14,
            y=0.995,
        )
        plt.tight_layout(rect=[0, 0, 1, 0.98])

        base_name = f"{prefix_map.get(mode, 'overview')}_{alpha_name}"
        for fmt in formats:
            target = out_path / f"{base_name}.{fmt}"
            fig.savefig(target, dpi=250 if fmt == "png" else None, bbox_inches="tight")
            saved_paths.append(target)

        plt.close(fig)

    return saved_paths


@dataclass
class _Stage4PlotResult:
    tbin: str
    max_l: int
    la_data: Optional[Dict[str, Dict[str, np.ndarray]]]
    mcmc_data: Optional[Dict[str, Dict[str, np.ndarray]]]
    plot_count: int


def _process_stage4_plot_group(
    task: Tuple[
        MomentFitConfig,
        str,
        int,
        Tuple[str, ...],
        Tuple[str, ...],
        bool,
        bool,
    ],
) -> _Stage4PlotResult:
    cfg, tbin, max_l, modes_to_run, active_moments, filter_all, defer_overlay = task
    p_cfg = cfg.plotting
    plot_count = 0
    print(f"\n--- Processing plots for {tbin} (maxL = {max_l}) ---")
    sub_dir = p_cfg.get_output_dir(tbin, max_l)

    need_moments = any(
        mode in modes_to_run for mode in ("linear_algebra", "mcmc", "overlay")
    )
    need_linear_algebra = any(
        mode in modes_to_run for mode in ("linear_algebra", "overlay")
    )
    la_data = None
    if need_linear_algebra:
        la_out_dir = cfg.linear_algebra.get_output_dir(
            tbin, max_l, cfg.analysis.beam_pol_label
        )
        phys_pkl = os.path.join(la_out_dir, "unnorm_moments_phys.pkl")
        la_data = load_linear_algebra_moments(
            phys_pkl, cfg.environment.moments_main_dir
        )
        if la_data is not None:
            print(f"  ✅ Loaded Linear Algebra moments ({len(la_data)} moments) from {phys_pkl}")
        else:
            print(f"  ⚠️  Linear Algebra moments pkl not found: {phys_pkl}")

    m_min = cfg.analysis.mass_binning.min
    m_max = cfg.analysis.mass_binning.max
    mcmc_run_dir = cfg.moment_fit.get_run_dir(max_l, m_min, m_max)
    mcmc_tbin_dir = os.path.join(mcmc_run_dir, tbin)
    mcmc_root_exists = bool(
        list(Path(mcmc_tbin_dir).glob("UnnormalizedMoments_vs_Mass_*.root"))
    )
    mcmc_data = None
    if need_moments:
        mcmc_data = load_mcmc_moments(mcmc_tbin_dir, max_l, cfg=cfg, tbin=tbin)
        if mcmc_data is not None:
            external_results_dir = getattr(cfg.plotting, "mcmc_results_dir", None)
            source_dir = external_results_dir or mcmc_tbin_dir
            print(f"  ✅ Loaded BruFit MCMC moments ({len(mcmc_data)} moments) from {source_dir}")
            if external_results_dir:
                graph_dir = Path(external_results_dir)
                if getattr(cfg.plotting, "mcmc_results_layout", "nested") != "flat_mass_t":
                    graph_dir /= tbin
                graph_path = graph_dir / (
                    f"UnnormalizedMoments_vs_Mass_{tbin}_maxL_{max_l}.root"
                )
                _write_mcmc_moment_graphs(mcmc_data, graph_path)
                print(f"  ✅ Saved mom2amp-compatible moment graphs to {graph_path}")
        else:
            print(f"  ⚠️  BruFit MCMC results not found in: {mcmc_tbin_dir}")

    if "angular" in modes_to_run:
        ang_records = load_angular_distributions(cfg, tbin, max_l)
        if ang_records:
            ang_dir = os.path.join(sub_dir, "angular")
            ang_saved = plot_angular_distributions(
                cfg=cfg,
                tbin=tbin,
                max_l=max_l,
                out_dir=ang_dir,
                records=ang_records,
                formats=tuple(p_cfg.formats),
                plot_bins=bool(getattr(p_cfg, "plot_angular_bins", True)),
            )
            plot_count += len(ang_saved)
            print(f"    [OK] Mode 'angular': generated {len(ang_saved)} plot files in {ang_dir}")
        else:
            print(f"    [Notice] No angular distribution canvases found for {tbin} maxL={max_l}.")

    if not need_moments:
        return _Stage4PlotResult(tbin, max_l, la_data, mcmc_data, plot_count)

    available_moments = set()
    if la_data:
        available_moments.update(la_data)
    if mcmc_data:
        available_moments.update(mcmc_data)
    if not available_moments:
        print(f"  ❌ No moment data available for {tbin} maxL={max_l}. Skipping.")
        return _Stage4PlotResult(tbin, max_l, la_data, mcmc_data, plot_count)

    mass_axis_label = _resolve_momentfit_mass_axis_label(cfg)

    target_moments = sorted(
        available_moments
        if filter_all
        else available_moments.intersection(active_moments)
    )
    print(f"  Available moments for plotting: {len(target_moments)}")

    for mode in modes_to_run:
        if mode == "angular":
            continue
        if mode == "mcmc" and mcmc_root_exists:
            print("    [Skip] MCMC-only plots: MonitorMomentFit ROOT/PDF output already exists.")
            continue
        if mode == "overlay" and defer_overlay:
            print("    [Notice] Deferring overlay to the combined Lmax comparison.")
            continue
        if mode == "linear_algebra" and not la_data:
            print("    [Skip] Linear algebra individual plots: data unavailable.")
            continue
        if mode == "mcmc" and not mcmc_data:
            print("    [Skip] MCMC individual plots: data unavailable.")
            continue
        if mode == "overlay" and (not la_data or not mcmc_data):
            print(
                "    [Notice] Overlay requires both Linear Algebra and MCMC data. "
                f"(LA={la_data is not None}, MCMC={mcmc_data is not None}). Skipping overlay."
            )
            continue

        mode_dir = os.path.join(sub_dir, mode)
        mode_count = 0
        for moment_name in target_moments:
            saved = plot_single_moment(
                moment_name=moment_name,
                tbin=tbin,
                max_l=max_l,
                out_dir=mode_dir,
                la_data=la_data.get(moment_name) if la_data else None,
                mcmc_data=mcmc_data.get(moment_name) if mcmc_data else None,
                mode=mode,
                formats=tuple(p_cfg.formats),
                mass_axis_label=mass_axis_label,
            )
            mode_count += len(saved)

        if p_cfg.grid:
            grid_saved = plot_overview_grids(
                tbin=tbin,
                max_l=max_l,
                out_dir=mode_dir,
                la_all=la_data,
                mcmc_all=mcmc_data,
                mode=mode,
                formats=tuple(p_cfg.formats),
                mass_axis_label=mass_axis_label,
            )
            mode_count += len(grid_saved)

        plot_count += mode_count
        print(f"    [OK] Mode '{mode}': generated {mode_count} plot files in {mode_dir}")

    return _Stage4PlotResult(tbin, max_l, la_data, mcmc_data, plot_count)


def run_stage4(
    cfg: MomentFitConfig,
    tbins_filter: Optional[List[str]] = None,
    max_l_filter: Optional[List[int]] = None,
    plot_type: Optional[str] = None,
    moments_filter: Optional[List[str]] = None,
    dry_run: bool = False,
) -> bool:
    """
    Executes Stage 4: Plot unnormalized moments vs mass for Linear Algebra and MCMC.
    Supports individual plots and overlay comparison plots.
    """
    tbins = tbins_filter if tbins_filter is not None else cfg.analysis.tbins
    max_ls = max_l_filter if max_l_filter is not None else cfg.analysis.max_l
    p_cfg = cfg.plotting

    # Determine plot modes to execute
    # CLI override has highest precedence; otherwise use YAML flags
    modes_to_run: List[str] = []
    if plot_type:
        pt = plot_type.lower().strip()
        if pt in ("all", "both"):
            modes_to_run = ["linear_algebra", "mcmc", "overlay", "angular"]
        elif pt in ("la", "linalg", "linear_algebra"):
            modes_to_run = ["linear_algebra"]
        elif pt in ("mcmc", "brufit"):
            modes_to_run = ["mcmc"]
        elif pt in ("overlay", "comparison", "compare"):
            modes_to_run = ["overlay"]
        elif pt in ("angular", "angles"):
            modes_to_run = ["angular"]
        else:
            print(
                f"❌ Unknown plot-type '{plot_type}'. "
                "Expected: all, linear_algebra, mcmc, overlay, or angular."
            )
            return False
    else:
        if p_cfg.plot_linear_algebra:
            modes_to_run.append("linear_algebra")
        if p_cfg.plot_mcmc:
            modes_to_run.append("mcmc")
        if p_cfg.plot_overlay:
            modes_to_run.append("overlay")
        if getattr(p_cfg, "plot_angular", True):
            modes_to_run.append("angular")

    if not modes_to_run:
        print("ℹ️  No plot types selected in configuration or CLI. Skipping plotting.")
        return True

    # Filter requested moments
    active_moments = moments_filter if moments_filter is not None else p_cfg.moments
    if not active_moments:
        active_moments = ["all"]
    filter_all = any(m.lower().strip() == "all" for m in active_moments)

    print("\n" + "=" * 70)
    print(" STAGE 4: Plot Unnormalized Moments vs Mass")
    print("=" * 70)
    print(f" Target t-bins:      {', '.join(tbins)}")
    print(f" Multipoles Max L:   {max_ls}")
    print(f" Plot Modes:         {', '.join(modes_to_run)}")
    print(f" Moments Filter:     {'All moments' if filter_all else ', '.join(active_moments)}")
    print(f" Overview Grids:     {p_cfg.grid}")
    print(f" Output Base Dir:    {p_cfg.output_dir}")
    print(f" Output Formats:     {p_cfg.formats}")
    print("=" * 70 + "\n")

    if dry_run:
        print("Dry-run requested: skipping file generation.")
        return True

    plot_tasks = [
        (
            cfg,
            tbin,
            max_l,
            tuple(modes_to_run),
            tuple(active_moments),
            filter_all,
            len(max_ls) > 1,
        )
        for tbin in tbins
        for max_l in max_ls
    ]
    max_workers = min(
        len(plot_tasks),
        max(1, p_cfg.max_parallel_workers),
    ) if plot_tasks else 0
    print(f"Running {len(plot_tasks)} t-bin/Lmax plot jobs with {max_workers} worker(s).")
    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=max_workers) as executor:
            plot_results = list(executor.map(_process_stage4_plot_group, plot_tasks))
    else:
        plot_results = [_process_stage4_plot_group(task) for task in plot_tasks]

    total_plots_generated = sum(result.plot_count for result in plot_results)
    la_by_tbin: Dict[str, Dict[int, Dict[str, Dict[str, np.ndarray]]]] = {}
    mcmc_by_tbin: Dict[str, Dict[int, Dict[str, Dict[str, np.ndarray]]]] = {}
    for result in plot_results:
        if result.la_data is not None:
            la_by_tbin.setdefault(result.tbin, {})[result.max_l] = result.la_data
        if result.mcmc_data is not None:
            mcmc_by_tbin.setdefault(result.tbin, {})[result.max_l] = result.mcmc_data

    mass_axis_label = _resolve_momentfit_mass_axis_label(cfg)
    for tbin in tbins:
        if "overlay" not in modes_to_run or len(max_ls) <= 1:
            continue
        la_by_max_l = la_by_tbin.get(tbin, {})
        mcmc_by_max_l = mcmc_by_tbin.get(tbin, {})
        comparison_dir = os.path.join(
            p_cfg.output_dir, tbin, f"maxL_{'_'.join(map(str, max_ls))}", "overlay"
        )
        all_moments = set()
        for data_by_max_l in (la_by_max_l, mcmc_by_max_l):
            for moments in data_by_max_l.values():
                all_moments.update(moments)
        target_moments = sorted(
            all_moments if filter_all else all_moments.intersection(active_moments)
        )
        print(
            f"\n--- Generating combined Lmax overlay for {tbin} "
            f"({', '.join(map(str, max_ls))}) ---"
        )
        for moment_name in target_moments:
            saved = plot_multi_max_l_moment(
                moment_name=moment_name,
                tbin=tbin,
                max_ls=max_ls,
                out_dir=comparison_dir,
                la_by_max_l=la_by_max_l,
                mcmc_by_max_l=mcmc_by_max_l,
                formats=tuple(p_cfg.formats),
                mass_axis_label=mass_axis_label,
            )
            total_plots_generated += len(saved)
        print(f"    [OK] Combined overlay plots generated in {comparison_dir}")

    if len(tbins) > 1:
        selected_la_by_tbin = (
            la_by_tbin
            if any(mode in ("linear_algebra", "overlay") for mode in modes_to_run)
            else {}
        )
        selected_mcmc_by_tbin = (
            mcmc_by_tbin
            if any(mode in ("mcmc", "overlay") for mode in modes_to_run)
            else {}
        )
        all_moments = set()
        for data_by_tbin in (selected_la_by_tbin, selected_mcmc_by_tbin):
            for data_by_max_l in data_by_tbin.values():
                for moments in data_by_max_l.values():
                    all_moments.update(moments)
        target_moments = sorted(
            all_moments if filter_all else all_moments.intersection(active_moments)
        )
        t_comparison_dir = os.path.join(
            p_cfg.output_dir, "moments_vs_t", f"maxL_{'_'.join(map(str, max_ls))}"
        )
        t_plots = plot_moments_across_tbins(
            moments=target_moments,
            tbins=tbins,
            max_ls=max_ls,
            out_dir=t_comparison_dir,
            la_by_tbin=selected_la_by_tbin,
            mcmc_by_tbin=selected_mcmc_by_tbin,
            formats=tuple(p_cfg.formats),
            mass_axis_label=mass_axis_label,
        )
        total_plots_generated += len(t_plots)
        print(
            f"✅ Generated {len(t_plots)} moments-vs-t plot files in "
            f"{t_comparison_dir}"
        )

    print("\n" + "=" * 70)
    print(f"✅ Stage 4 complete! Total plot files generated: {total_plots_generated}")
    print("=" * 70 + "\n")
    return True
