"""
Coupled-channel simultaneous multi-t-bin K-matrix / P-vector fitter for Moments2Amplitudes.

Fits multiple final-state channels (e.g. ``eta pi0`` + ``eta' pi0``) across all
configured t-bins simultaneously using the **same** unitary K-matrix and P-vector:

    K_ab(s) = sum_R  g_{R,a}(s) g_{R,b}(s) / (M_R^2 - s)
    P_a(s)  = sum_R  beta_R     g_{R,a}(s) / (M_R^2 - s) + p_a(z)
    F_c(s)  = ([I - i K(s) rho(s)]^{-1} P(s))_c

Sharing rules:
  - ``MD_shared_<wave>_Mass_<pole>`` and ``MD_shared_<wave>_g_<pole>_<ch>`` are
    shared across **all channels and all t-bins**.
  - Production couplings ``beta_*``, direct P-vector backgrounds ``re_*``/``im_*``,
    and reflectivity-shared relative phases ``MD_shared{a,b}_*_globalphase`` are
    independent per channel and t-bin (prefixed with ``<ch>_<tbin>::``).
  - Gaussian constraints on shared resonance parameters are evaluated **once**.

Zero C++ library recompilation required — generates a self-contained ROOT macro
``coupled_worker.C`` backed by ``MassDependentFitter::Chi2Function``.
"""

from __future__ import annotations

import concurrent.futures
import re
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import yaml

from . import driver as _driver
from . import symbolic as _sym
from .config import load_config
from .driver import (
    _ensure_proc_registry,
    execute_root_command,
    get_repo_root,
    terminate_active_subprocesses,
)
from .joint import _extract_kmatrix_poles, _kmatrix_wave_name
from .schema import FitConfig, resolve_daughter_mass
from common.ui import MultiTBinProgress, print_header, print_interrupt_status


@dataclass
class ChannelDataset:
    name: str  # matches ChannelSpec.name, e.g. "etapi" or "etaprimepi"
    moments_dir: str
    results_filename: str
    bin_prefix: str
    var_bin_prefix: str
    mass_min: float
    mass_max: float
    mass_step: float
    m1: float
    m2: float
    t_bins: List[str]
    included_l: List[int]
    max_l: int
    use_covariance: bool = True
    scale: float = 1.0  # optional relative normalization factor between datasets
    pvec_order_by_l: Dict[int, int] = field(default_factory=dict)  # optional per-L pvec_order override


def _parse_kmatrix_spec(formula: str, parameters: Sequence[str], split_kk_default: bool = False) -> Dict[str, Any]:
    km_m = re.search(r'(?P<fn>kmatrix_pvector(?:_split_kk)?)\s*\((?P<poles>[^)]*)\)', formula)
    if not km_m:
        raise ValueError(f"Coupled-channel fitter requires kmatrix_pvector formula, got: {formula}")
    split_kk = split_kk_default or ("split_kk" in km_m.group("fn"))
    raw_args = [p.strip() for p in km_m.group("poles").split(",") if p.strip()]
    pole_names: List[str] = []
    km_l = 0
    km_r = 5.0677
    km_cm = True
    raw_ratio_items: List[tuple] = []
    km_pvec_order = -1
    km_pvec_mthr: Optional[float] = None
    km_pvec_mexp = 1.20
    for tok in raw_args:
        low_tok = tok.lower()
        if low_tok.startswith("l="):
            km_l = int(tok.split("=", 1)[1].strip())
        elif low_tok.startswith("r="):
            km_r = float(tok.split("=", 1)[1].strip())
        elif low_tok.startswith("chew_mandelstam=") or low_tok.startswith("cm="):
            km_cm = tok.split("=", 1)[1].strip().lower() in ("1", "true", "yes", "on")
        elif low_tok.startswith("pvec_order="):
            km_pvec_order = int(tok.split("=", 1)[1].strip())
        elif low_tok.startswith("pvec_mthr="):
            km_pvec_mthr = float(tok.split("=", 1)[1].strip())
        elif low_tok.startswith("pvec_mexp="):
            km_pvec_mexp = float(tok.split("=", 1)[1].strip())
        elif low_tok.startswith("r_") and "=" in tok:
            ch_key, val_s = tok.split("=", 1)
            raw_ratio_items.append((ch_key[2:].strip(), float(val_s.strip())))
        else:
            pole_names.append(tok)
    km_ratios, km_pole_ratios = _sym.parse_kmatrix_ratios(raw_ratio_items, pole_names)

    phase_m = re.search(r'exp\(\s*i\s*\*\s*([A-Za-z0-9_]+)\s*\)', formula)
    phase_var = phase_m.group(1) if phase_m else None
    pole_phase_names: Optional[List[Optional[str]]] = None
    if len(pole_names) > 1:
        candidates = [f"phase_{pn}" if f"phase_{pn}" in parameters else None for pn in pole_names]
        if any(candidates):
            pole_phase_names = candidates
            phase_var = None

    all_channels = _sym.a0_980_channels(split_kk=split_kk)
    declared_chs = set(km_ratios.keys())
    for _pr_map in km_pole_ratios.values():
        declared_chs.update(_pr_map.keys())
    for p_tok in parameters:
        if p_tok.startswith("g_"):
            for pn in pole_names:
                pref_g = f"g_{pn}_"
                if p_tok.startswith(pref_g):
                    declared_chs.add(p_tok[len(pref_g):])
    km_channels = [ch for ch in all_channels if ch.name in declared_chs] if declared_chs else all_channels

    return {
        "pole_names": pole_names,
        "wave_name": _kmatrix_wave_name(pole_names),
        "channels": km_channels,
        "angular_momentum": km_l,
        "meson_radius": km_r,
        "use_chew_mandelstam": km_cm,
        "phase_name": phase_var,
        "pole_phase_names": pole_phase_names,
        "ratios": km_ratios,
        "pole_ratios": km_pole_ratios,
        "pvec_order": km_pvec_order,
        "pvec_mthr": km_pvec_mthr,
        "pvec_mexp": km_pvec_mexp,
    }


def _load_channels_from_yaml(config_path: str | Path, config: FitConfig) -> List[ChannelDataset]:
    raw = yaml.safe_load(Path(config_path).read_text()) or {}
    m1_sys, m2_sys = config.system.phase_space_masses()
    primary_name = raw.get("system", {}).get("channel", "etapi")
    channels: List[ChannelDataset] = [
        ChannelDataset(
            name=primary_name,
            moments_dir=str(config.dataset.moments_dir),
            results_filename=config.dataset.results_filename,
            bin_prefix=config.dataset.bin_prefix,
            var_bin_prefix=config.dataset.var_bin_prefix,
            mass_min=config.dataset.mass_bins.min,
            mass_max=config.dataset.mass_bins.max,
            mass_step=config.dataset.mass_bins.step,
            m1=m1_sys,
            m2=m2_sys,
            t_bins=list(config.dataset.t_bins),
            included_l=list(config.chi2.included_L),
            max_l=int(config.chi2.max_l),
            use_covariance=bool(config.dataset.use_covariance),
            scale=1.0,
        )
    ]
    for ec in raw.get("extra_channels", []) or []:
        d_raw = ec.get("daughters") or []
        if len(d_raw) != 2:
            raise ValueError(f"extra_channels entry '{ec.get('name')}' must specify 2 daughters.")
        m1_ec = d_raw[0]["mass"] if isinstance(d_raw[0], dict) and d_raw[0].get("mass") is not None else resolve_daughter_mass(d_raw[0]["name"] if isinstance(d_raw[0], dict) else str(d_raw[0]))
        m2_ec = d_raw[1]["mass"] if isinstance(d_raw[1], dict) and d_raw[1].get("mass") is not None else resolve_daughter_mass(d_raw[1]["name"] if isinstance(d_raw[1], dict) else str(d_raw[1]))
        mb = ec.get("mass_bins", {}) or {}
        raw_pvec = ec.get("pvec_order_by_l") or {}
        pvec_map = {int(k): int(v) for k, v in raw_pvec.items()} if isinstance(raw_pvec, dict) else {}
        if "pvec_order" in ec and not pvec_map:
            default_po = int(ec["pvec_order"])
            pvec_map = {l_k: default_po for l_k in (0, 1, 2, 3, 4)}
        channels.append(
            ChannelDataset(
                name=str(ec["name"]),
                moments_dir=str(ec["moments_dir"]),
                results_filename=str(ec.get("results_filename", config.dataset.results_filename)),
                bin_prefix=str(ec.get("bin_prefix", config.dataset.bin_prefix)),
                var_bin_prefix=str(ec.get("var_bin_prefix", config.dataset.var_bin_prefix)),
                mass_min=float(mb.get("min", config.dataset.mass_bins.min)),
                mass_max=float(mb.get("max", config.dataset.mass_bins.max)),
                mass_step=float(mb.get("step", config.dataset.mass_bins.step)),
                m1=float(m1_ec),
                m2=float(m2_ec),
                t_bins=list(ec.get("tbins", config.dataset.t_bins)),
                included_l=list(ec.get("included_L", config.chi2.included_L)),
                max_l=int(ec.get("max_l", config.chi2.max_l)),
                use_covariance=bool(ec.get("use_covariance", config.dataset.use_covariance)),
                scale=float(ec.get("scale", 1.0)),
                pvec_order_by_l=pvec_map,
            )
        )
    return channels


def _mass_bins_list(m_min: float, m_max: float, m_step: float) -> List[float]:
    bins: List[float] = []
    cur = m_min
    while cur <= m_max + 1e-6:
        bins.append(round(cur, 4))
        cur += m_step
    return bins


def _load_warm_start_from_joint(init_from_joint: Optional[str | Path], primary_ch: str) -> Dict[str, float]:
    """Load shared + primary-channel per-t-bin parameters from a joint fit ROOT result."""
    if not init_from_joint:
        return {}
    p = Path(init_from_joint)
    if not p.is_absolute():
        p = get_repo_root() / p

    joint_root: Optional[Path] = None
    if p.is_file():
        joint_root = p
    elif p.is_dir():
        from .export_joint import _find_best_result_root
        starts_d = (p / "fit" / "starts") if (p / "fit" / "starts").is_dir() else p
        joint_root = _find_best_result_root(starts_d, "joint")

    if joint_root is None or not joint_root.is_file():
        print(f"[CC][WARN] init_from_joint='{init_from_joint}' had no JointResults_*.root; using random initialization.")
        return {}

    import uproot
    warm: Dict[str, float] = {}
    try:
        with uproot.open(joint_root) as rf:
            if "joint_params" not in rf:
                return {}
            pt = rf["joint_params"]
            names = [str(n) for n in pt["name"].array(library="np")]
            vals = [float(v) for v in pt["value"].array(library="np")]
        for n, v in zip(names, vals):
            if "::" in n:
                tb, loc = n.split("::", 1)
                warm[f"{primary_ch}_{tb}::{loc}"] = v
            else:
                warm[n] = v
        print(f"[CC] Warm-starting {len(warm)} shared+{primary_ch} parameters from: {joint_root}")
    except Exception as exc:
        print(f"[CC][WARN] Failed to load warm-start from {joint_root}: {exc}")
        return {}
    return warm


def generate_coupled_macro(
    config: FitConfig,
    channels: Sequence[ChannelDataset],
    output_macro_path: Path,
    init_from_joint: Optional[str | Path] = None,
) -> Path:
    """Generate a self-contained coupled-channel multi-t-bin ROOT macro."""
    shared_constraints: List[Tuple[str, float, float]] = []
    wave_specs: List[Dict[str, Any]] = []
    primary_ch_name = channels[0].name if channels else None
    # Map (ch_name, wave_l) -> compiled C++ function metadata
    func_map: Dict[Tuple[str, int], Dict[str, Any]] = {}

    for w in config.waves:
        params = list(w.parameters or [])
        spec = _parse_kmatrix_spec(w.formula or "", params)
        wn = spec["wave_name"]
        wave_specs.append({"wave": w, "spec": spec, "parameters": params, "wave_name": wn})

        ch_names_in_k = [ch.name for ch in spec["channels"]]
        for ch_ds in channels:
            if ch_ds.name not in ch_names_in_k:
                continue
            out_idx = ch_names_in_k.index(ch_ds.name)
            ref_idx = ch_names_in_k.index(primary_ch_name) if (primary_ch_name and primary_ch_name in ch_names_in_k) else 0
            ch_pvec_order = ch_ds.pvec_order_by_l.get(w.l, spec["pvec_order"])
            ch_formula = w.formula or ""
            if ch_pvec_order != spec["pvec_order"]:
                ch_formula = re.sub(r'pvec_order\s*=\s*-?\d+', f'pvec_order={ch_pvec_order}', ch_formula)
            ch_params = [
                pn for pn in params
                if not ((pn.startswith("re_") or pn.startswith("im_"))
                        and pn.rsplit("_", 1)[-1].isdigit()
                        and int(pn.rsplit("_", 1)[-1]) > ch_pvec_order)
            ]
            expr = _sym.build_kmatrix_pvector_expr(
                channels=spec["channels"],
                pole_names=spec["pole_names"],
                output_channel_index=out_idx,
                mass_name="mass",
                angular_momentum=spec["angular_momentum"],
                meson_radius=spec["meson_radius"],
                use_chew_mandelstam=spec["use_chew_mandelstam"],
                phase_name=spec["phase_name"],
                pole_phase_names=spec["pole_phase_names"],
                channel_coupling_ratios=spec["ratios"] or None,
                pole_channel_coupling_ratios=spec.get("pole_ratios") or None,
                ref_channel_index=ref_idx,
                pvec_poly_order=ch_pvec_order,
                pvec_m_threshold=spec["pvec_mthr"],
                pvec_m_expansion=spec["pvec_mexp"],
                include_phase_space_prefactor=False,
            )
            p_lines, expr_code = _sym.compile_sympy_to_cpp(expr, ch_params, mass_name="mass")
            if ch_ds.scale != 1.0:
                expr_code = f"({ch_ds.scale}) * ({expr_code})"
            full_code = (
                f"std::sqrt(m2pw::MassDependentFunction::PhaseSpaceFactor(mass, {ch_ds.m1}, {ch_ds.m2})) * ({expr_code})"
            )
            fn_name = f"eval_cc_{ch_ds.name}_{w.l}_{wn}"
            func_map[(ch_ds.name, w.l)] = {
                "func_name": fn_name,
                "p_lines": p_lines,
                "expr_code": full_code,
                "wave_name": wn,
                "out_idx": out_idx,
                "parameters": ch_params,
                "formula": ch_formula,
            }

        # Collect unique Gaussian constraints on shared resonance parameters ONCE
        res_by_name = {r.name: r for r in w.resonances}

        def _find_res(pole_name: str):
            if pole_name in res_by_name:
                return res_by_name[pole_name]
            for r in w.resonances:
                if pole_name in r.name or r.name in pole_name:
                    return r
            raise ValueError(f"No resonance matching pole '{pole_name}' in wave L={w.l}.")

        for p_name in params:
            if p_name.startswith("Mass_"):
                r_obj = _find_res(p_name[5:])
                gc_map = getattr(r_obj, "gaussian_constraints", None) or {}
                if "mass" in gc_map and not r_obj.mass_fixed:
                    c = gc_map["mass"]
                    mu, sig = (c["mean"], c["sigma"]) if isinstance(c, dict) else (c[0], c[1])
                    shared_constraints.append((f"MD_shared_{wn}_{p_name}", float(mu), float(sig)))
            elif p_name.startswith("g_"):
                ch_suffix = p_name.rsplit("_", 1)[-1]
                pole = p_name[2 : -(len(ch_suffix) + 1)]
                r_obj = _find_res(pole)
                gc_map = getattr(r_obj, "gaussian_constraints", None) or {}
                gc_key = f"g_{ch_suffix}"
                g_fixed = getattr(r_obj, f"g_{ch_suffix}_fixed", False)
                if gc_key in gc_map and not g_fixed:
                    c = gc_map[gc_key]
                    mu, sig = (c["mean"], c["sigma"]) if isinstance(c, dict) else (c[0], c[1])
                    shared_constraints.append((f"MD_shared_{wn}_{p_name}", float(mu), float(sig)))

    shared_phase_flags = [
        bool(getattr(r, "shared_phase", True))
        for w in config.waves
        for r in (w.resonances or [])
    ]
    phase_option = 2 if (all(shared_phase_flags) if shared_phase_flags else True) else 0

    lines: List[str] = [
        "// Auto-generated by mom2amp.coupled — coupled-channel multi-t-bin K-matrix fit",
        "#include <algorithm>",
        "#include <cmath>",
        "#include <complex>",
        "#include <iostream>",
        "#include <map>",
        "#include <memory>",
        "#include <stdexcept>",
        "#include <string>",
        "#include <vector>",
        "#include <TFile.h>",
        "#include <TRandom3.h>",
        "#include <TStopwatch.h>",
        "#include <TString.h>",
        "#include <TTree.h>",
        '#include "Math/Factory.h"',
        '#include "Math/Functor.h"',
        '#include "Math/Minimizer.h"',
        '#include "MassDependentFitter.h"',
        '#include "MassDependentFunction.h"',
        '#include "MassDependentMoments.h"',
        '#include "ConfigureAmpsNoValues.C"',
        "",
        "using namespace m2pw;",
        "",
    ]

    for (ch_name, wl), fm in func_map.items():
        lines.append(f"// Channel={ch_name} (idx={fm['out_idx']}) L={wl} {fm['wave_name']}")
        lines.append(f"std::complex<double> {fm['func_name']}(double mass, const std::vector<double>& p) {{")
        for pl in fm["p_lines"]:
            lines.append(f"    {pl}")
        lines.append(f"    return {fm['expr_code']};")
        lines.append("}")
        lines.append("")

    lines.extend([
        "struct CCConstraint { int globalIdx; TString name; double mean; double invSigmaSq; };",
        "struct CCBlock {",
        "    TString label;",
        "    TString channel;",
        "    TString tbin;",
        "    std::unique_ptr<MassDependentMoments> moms;",
        "    std::unique_ptr<MassDependentFitter> fitter;",
        "    std::unique_ptr<MassDependentFitter::ParameterManager> pm;",
        "    std::unique_ptr<MassDependentFitter::Chi2Function> chi2Fn;",
        "    std::vector<int> localToGlobal;",
        "    mutable std::vector<double> localBuf;",
        "};",
        "struct CCChi2Functor {",
        "    std::vector<CCBlock*>& blocks;",
        "    const std::vector<CCConstraint>& constraints;",
        "    mutable std::vector<double> lastBlockChi2;",
        "    mutable double lastMomentsChi2 = 0.0;",
        "    mutable double lastPenalty = 0.0;",
        "    CCChi2Functor(std::vector<CCBlock*>& b, const std::vector<CCConstraint>& c)",
        "        : blocks(b), constraints(c), lastBlockChi2(b.size(), 0.0) {}",
        "    double operator()(const double* gpars) const {",
        "        double sumChi2 = 0.0;",
        "        for (size_t i = 0; i < blocks.size(); ++i) {",
        "            auto& blk = *blocks[i];",
        "            const size_t nLoc = blk.localToGlobal.size();",
        "            for (size_t j = 0; j < nLoc; ++j) blk.localBuf[j] = gpars[blk.localToGlobal[j]];",
        "            const double c_i = (*blk.chi2Fn)(blk.localBuf.data());",
        "            if (!std::isfinite(c_i)) return 1e12;",
        "            lastBlockChi2[i] = c_i;",
        "            sumChi2 += c_i;",
        "        }",
        "        double pen = 0.0;",
        "        for (const auto& gc : constraints) {",
        "            const double d = gpars[gc.globalIdx] - gc.mean;",
        "            pen += d * d * gc.invSigmaSq;",
        "        }",
        "        lastMomentsChi2 = sumChi2;",
        "        lastPenalty = pen;",
        "        return sumChi2 + pen;",
        "    }",
        "};",
        "",
        'void RunCoupledWorker(int seed = 1, const char* outDir = ".") {',
        "    TStopwatch timer; timer.Start();",
        "    std::vector<std::unique_ptr<CCBlock>> ownedBlocks;",
        "    std::vector<CCBlock*> blocks;",
        "    std::vector<TString> globalNames;",
        "    std::vector<double> globalInit, globalLower, globalUpper;",
        "    std::vector<bool> globalFixed, globalIsShared, globalHasLimits;",
        "    std::map<TString, int> globalIndex;",
        "",
    ])

    # Emit one block per (channel, t-bin)
    blk_idx = 0
    for ch_ds in channels:
        mbins = _mass_bins_list(ch_ds.mass_min, ch_ds.mass_max, ch_ds.mass_step)
        mbins_str = ", ".join(f"{x:.4f}" for x in mbins)
        inc_l_str = ", ".join(str(x) for x in ch_ds.included_l)
        active_ws = [ws for ws in wave_specs if (ch_ds.name, ws["wave"].l) in func_map]
        if not active_ws:
            continue
        md_ell_str = ", ".join(str(ws["wave"].l) for ws in active_ws)
        for ti, tb in enumerate(ch_ds.t_bins):
            blk_idx += 1
            lines.extend([
                f"    {{ // Block {blk_idx}: channel={ch_ds.name}, tbin={tb}",
                f"        const std::vector<double> massBins = {{{mbins_str}}};",
                f'        const TString momentsDir = "{ch_ds.moments_dir}/{tb}";',
                "        auto blk = std::make_unique<CCBlock>();",
                f'        blk->label = "{ch_ds.name}_{tb}";',
                f'        blk->channel = "{ch_ds.name}";',
                f'        blk->tbin = "{tb}";',
                f'        blk->moms = std::make_unique<MassDependentMoments>(massBins, momentsDir, "{ch_ds.results_filename}", "{ch_ds.bin_prefix}", "{ch_ds.var_bin_prefix}", "MCMCTree", "Yld_Moments", "weight");',
                "        MassDependentFitter::MassDependenceConfig mdc;",
                "        mdc.massDependentWaves.clear();",
                "        mdc.massIndependentL = {};",
            ])
            for ws in active_ws:
                w = ws["wave"]
                wn = ws["wave_name"]
                p_str = ", ".join(f'"{p}"' for p in ws["parameters"])
                lines.append(
                    f'        mdc.massDependentWaves[{w.l}].push_back({{"{wn}", MassDependentFitter::MassDependenceConfig::ModelType::CustomFormula, -1, "{w.formula}", {{{p_str}}}}});'
                )
            lines.extend([
                "        MassDependentFitter::MomentsConfig mc;",
                "        mc.includeAll = false;",
                f"        mc.includedL = {{{inc_l_str}}};",
                "        auto& fitSetup = ConfigureAmpsNoValues(2, 2, 2);",
                f"        blk->fitter = std::make_unique<MassDependentFitter>(fitSetup, massBins, {ch_ds.max_l}, 0.0, std::vector<TString>{{}}, mdc, mc);",
                f"        blk->fitter->SetUseCovarianceMatrix({'true' if ch_ds.use_covariance else 'false'});",
                "        blk->fitter->SetEquationValues(*blk->moms);",
            ])
            for ws in active_ws:
                w = ws["wave"]
                fm = func_map[(ch_ds.name, w.l)]
                lines.append(
                    f'        blk->fitter->SetWaveCustomFormula({w.l}, "{fm["wave_name"]}", {fm["func_name"]}, "{fm["formula"]}", {ch_ds.m1}, {ch_ds.m2});'
                )
            lines.extend([
                "        blk->pm = std::make_unique<MassDependentFitter::ParameterManager>(*blk->fitter);",
                f"        const int tbSeed = static_cast<int>(seed * 1009 + ({ti} + 1) * 97);",
                "        TRandom3 tbRng(static_cast<UInt_t>(tbSeed * 31 + 13));",
            ])
            for ws in active_ws:
                w = ws["wave"]
                if w.init and w.init.coupling:
                    cmin, cmax = w.init.coupling.min_val, w.init.coupling.max_val
                    lines.append(
                        f"        {{ MassDependentFitter::MDInitRule r; r.couplingMin = {cmin}; r.couplingMax = {cmax}; "
                        f"r.randomizeFloatingPhases = true; blk->pm->SetMDInitRule({w.l}, r); }}"
                    )
            lines.extend([
                f"        blk->pm->AddMassDependentParameter({{{md_ell_str}}}, tbSeed, {phase_option});",
                "        std::map<TString, std::pair<double, double>> locLimits;",
                "        std::map<TString, bool> locFixed;",
            ])
            for ws in active_ws:
                w = ws["wave"]
                wn = ws["wave_name"]
                res_by_name = {r.name: r for r in w.resonances}

                def _find_r(pole_name: str):
                    if pole_name in res_by_name:
                        return res_by_name[pole_name]
                    for r in w.resonances:
                        if pole_name in r.name or r.name in pole_name:
                            return r
                    raise ValueError(f"No resonance matching pole '{pole_name}' in wave L={w.l}.")

                for p_name in func_map[(ch_ds.name, w.l)]["parameters"]:
                    if p_name.startswith("Mass_"):
                        r_obj = _find_r(p_name[5:])
                        par = f"MD_shared_{wn}_{p_name}"
                        lines.append(f'        if (blk->pm->HasParameter("{par}")) {{ blk->pm->SetParameterInitialValue("{par}", {r_obj.mass});')
                        if r_obj.mass_fixed:
                            lines.append(f'            blk->pm->FixParameter("{par}"); locFixed["{par}"] = true;')
                        elif r_obj.mass_limits and len(r_obj.mass_limits) == 2:
                            lines.append(f'            blk->pm->SetParameterLimits("{par}", {r_obj.mass_limits[0]}, {r_obj.mass_limits[1]}); locLimits["{par}"] = {{{r_obj.mass_limits[0]}, {r_obj.mass_limits[1]}}};')
                        lines.append("        }")
                    elif p_name.startswith("g_"):
                        ch_suffix = p_name.rsplit("_", 1)[-1]
                        pole = p_name[2 : -(len(ch_suffix) + 1)]
                        r_obj = _find_r(pole)
                        g_val = getattr(r_obj, f"g_{ch_suffix}", None)
                        g_fixed = getattr(r_obj, f"g_{ch_suffix}_fixed", False)
                        g_limits = getattr(r_obj, f"g_{ch_suffix}_limits", None)
                        if g_val is None:
                            raise ValueError(f"Missing g_{ch_suffix} on resonance '{r_obj.name}'.")
                        par = f"MD_shared_{wn}_{p_name}"
                        lines.append(f'        if (blk->pm->HasParameter("{par}")) {{ blk->pm->SetParameterInitialValue("{par}", {g_val});')
                        if g_fixed:
                            lines.append(f'            blk->pm->FixParameter("{par}"); locFixed["{par}"] = true;')
                        elif g_limits and len(g_limits) == 2:
                            lines.append(f'            blk->pm->SetParameterLimits("{par}", {g_limits[0]}, {g_limits[1]}); locLimits["{par}"] = {{{g_limits[0]}, {g_limits[1]}}};')
                        lines.append("        }")
                    elif p_name.startswith("beta_"):
                        cmin, cmax = w.init.coupling.min_val, w.init.coupling.max_val
                        lines.extend([
                            f"        for (int m = -{w.l}; m <= {w.l}; ++m) for (const char* prefix : {{\"a\", \"b\"}}) {{",
                            f'            TString bName = Form("MD_%s_%d_%d_{wn}_{p_name}", prefix, {w.l}, m);',
                            f"            if (blk->pm->HasParameter(bName)) blk->pm->SetParameterInitialValue(bName, tbRng.Uniform({cmin}, {cmax}));",
                            "        }",
                        ])
                    elif p_name.startswith("re_") or p_name.startswith("im_"):
                        pscale = float(getattr(w.init, "poly_scale", 10.0) or 10.0)
                        pgrowth = float(getattr(w.init, "poly_growth", 1.0) or 1.0)
                        pord = int(p_name.rsplit("_", 1)[-1]) if p_name.rsplit("_", 1)[-1].isdigit() else 0
                        span = pscale * (pgrowth ** pord)
                        lines.extend([
                            f"        for (int m = -{w.l}; m <= {w.l}; ++m) for (const char* prefix : {{\"a\", \"b\"}}) {{",
                            f'            TString pName = Form("MD_%s_%d_%d_{wn}_{p_name}", prefix, {w.l}, m);',
                            f"            if (blk->pm->HasParameter(pName)) blk->pm->SetParameterInitialValue(pName, tbRng.Uniform({-span}, {span}));",
                            "        }",
                        ])
                    elif p_name == "phase" or p_name.startswith("phase_"):
                        lines.extend([
                            f"        for (int m = -{w.l}; m <= {w.l}; ++m) for (const char* prefix : {{\"a\", \"b\"}}) {{",
                            f'            TString phName = Form("MD_%s_%d_%d_{wn}_{p_name}", prefix, {w.l}, m);',
                            '            if (blk->pm->HasParameter(phName)) { blk->pm->SetParameterInitialValue(phName, 0.0); blk->pm->FixParameter(phName); locFixed[phName] = true; }',
                            "        }",
                        ])

            lines.extend([
                "        // Universal K-matrix poles: MD_shared_* (Mass_*, g_*) shared across ALL channels & t-bins;",
                "        // production couplings (beta_*, re_*/im_*, globalphase) are independent per channel & t-bin!",
                "        const auto& locNames = blk->pm->GetParameterNames();",
                "        const auto locVals = blk->pm->GetValues();",
                "        blk->localToGlobal.resize(locNames.size());",
                "        blk->localBuf.resize(locNames.size(), 0.0);",
                "        for (size_t j = 0; j < locNames.size(); ++j) {",
                "            const TString& lName = locNames[j];",
                '            const bool isShared = lName.BeginsWith("MD_shared_");',
                '            const TString gName = isShared ? lName : (blk->label + "::" + lName);',
                "            auto it = globalIndex.find(gName);",
                "            if (it == globalIndex.end()) {",
                "                const int gid = static_cast<int>(globalNames.size());",
                "                globalIndex[gName] = gid;",
                "                globalNames.push_back(gName);",
                "                globalInit.push_back(locVals[j]);",
                "                globalFixed.push_back(locFixed.count(lName) > 0);",
                "                globalIsShared.push_back(isShared);",
                "                if (locLimits.count(lName) > 0) { globalHasLimits.push_back(true); globalLower.push_back(locLimits[lName].first); globalUpper.push_back(locLimits[lName].second); }",
                "                else { globalHasLimits.push_back(false); globalLower.push_back(0.0); globalUpper.push_back(0.0); }",
                "                blk->localToGlobal[j] = gid;",
                "            } else {",
                "                blk->localToGlobal[j] = it->second;",
                "            }",
                "        }",
                "        blk->chi2Fn = std::make_unique<MassDependentFitter::Chi2Function>(*blk->fitter, locNames, *blk->pm);",
                "        blocks.push_back(blk.get());",
                "        ownedBlocks.push_back(std::move(blk));",
                "    }",
                "",
            ])

    lines.append("    std::vector<CCConstraint> constraints;")
    for gc_par, gc_mu, gc_sig in shared_constraints:
        lines.append(
            f'    if (globalIndex.count("{gc_par}")) constraints.push_back({{globalIndex["{gc_par}"], "{gc_par}", {gc_mu}, {1.0/(gc_sig*gc_sig):.12g}}});'
        )

    primary_ch = channels[0].name if channels else "etapi"
    warm_map = _load_warm_start_from_joint(init_from_joint, primary_ch)
    if warm_map:
        lines.append("    std::map<TString, double> warmInit;")
        for wk, wv in warm_map.items():
            lines.append(f'    warmInit["{wk}"] = {wv:.12g};')
        lines.extend([
            "    size_t nWarm = 0;",
            "    for (size_t i = 0; i < globalNames.size(); ++i) {",
            "        if (globalFixed[i]) continue;",
            "        auto itW = warmInit.find(globalNames[i]);",
            "        if (itW != warmInit.end()) {",
            "            double v = itW->second;",
            "            if (globalHasLimits[i]) v = std::min(globalUpper[i], std::max(globalLower[i], v));",
            "            globalInit[i] = v;",
            "            ++nWarm;",
            "        }",
            "    }",
            '    std::cout << "[CC][WARM_START] seed=" << seed << " applied=" << nWarm << " parameters from joint fit." << std::endl;',
        ])

    lines.extend([
        '    std::cout << "[CC][INIT] seed=" << seed << " n_blocks=" << blocks.size()',
        '              << " n_global_params=" << globalNames.size()',
        '              << " n_shared_constraints=" << constraints.size() << std::endl;',
        "    CCChi2Functor functor(blocks, constraints);",
        "    ROOT::Math::Functor wrapped(functor, static_cast<unsigned int>(globalNames.size()));",
        '    std::unique_ptr<ROOT::Math::Minimizer> min(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));',
        f"    min->SetPrintLevel({config.minimizer.print_level});",
        f"    min->SetMaxFunctionCalls(std::max<unsigned int>({config.minimizer.max_calls}u, 5000u * static_cast<unsigned int>(globalNames.size())));",
        "    min->SetMaxIterations(std::max<unsigned int>(100000u, 500u * static_cast<unsigned int>(globalNames.size())));",
        f"    min->SetTolerance({config.minimizer.tolerance});",
        f"    min->SetStrategy({config.minimizer.strategy});",
        "    min->SetFunction(wrapped);",
        "    for (size_t i = 0; i < globalNames.size(); ++i) {",
        "        const double step = globalFixed[i] ? 0.0 : (globalIsShared[i] ? 0.01 : 1.0);",
        "        if (globalHasLimits[i]) min->SetLimitedVariable(static_cast<unsigned int>(i), globalNames[i].Data(), globalInit[i], step, globalLower[i], globalUpper[i]);",
        "        else if (globalFixed[i]) min->SetFixedVariable(static_cast<unsigned int>(i), globalNames[i].Data(), globalInit[i]);",
        "        else min->SetVariable(static_cast<unsigned int>(i), globalNames[i].Data(), globalInit[i], step);",
        "    }",
        "    const bool ok = min->Minimize();",
        "    const double* xbest = min->X();",
        "    const double* xerr = min->Errors();",
        "    const double totalChi2 = functor(xbest);",
        "    const int status = min->Status();",
        "    const double edm = min->Edm();",
        "    bool atLimit = false;",
        "    std::vector<bool> paramAtLimit(globalNames.size(), false);",
        "    for (size_t i = 0; i < globalNames.size(); ++i) {",
        "        if (!globalFixed[i] && globalHasLimits[i]) {",
        "            const double tol = std::max(1e-5, 1e-4 * (globalUpper[i] - globalLower[i]));",
        "            if (std::abs(xbest[i] - globalLower[i]) <= tol || std::abs(globalUpper[i] - xbest[i]) <= tol) { atLimit = true; paramAtLimit[i] = true; }",
        "        }",
        "    }",
        "    const bool isValid = ok && (status == 0) && (!atLimit);",
        '    for (size_t i = 0; i < globalNames.size(); ++i) if (globalIsShared[i]) std::cout << "[CC][SHARED] " << globalNames[i] << " = " << xbest[i] << " +/- " << xerr[i] << (paramAtLimit[i] ? " [AT_LIMIT]" : "") << std::endl;',
        '    for (size_t i = 0; i < blocks.size(); ++i) std::cout << "[CC][BLOCK] " << blocks[i]->label << " chi2=" << functor.lastBlockChi2[i] << std::endl;',
        '    const TString outPath = Form("%s/CoupledResults_%d.root", outDir, seed);',
        '    TFile jf(outPath, "RECREATE");',
        '    TTree pt("coupled_params", "Coupled-channel fit parameters");',
        "    std::string pNameStr; double pVal = 0, pErr = 0; bool pShared = false, pFixed = false, pLim = false;",
        '    pt.Branch("name", &pNameStr); pt.Branch("value", &pVal); pt.Branch("error", &pErr); pt.Branch("is_shared", &pShared); pt.Branch("is_fixed", &pFixed); pt.Branch("at_limit", &pLim);',
        "    for (size_t i = 0; i < globalNames.size(); ++i) { pNameStr = globalNames[i].Data(); pVal = xbest[i]; pErr = xerr[i]; pShared = globalIsShared[i]; pFixed = globalFixed[i]; pLim = paramAtLimit[i]; pt.Fill(); }",
        "    pt.Write();",
        '    TTree ct("coupled_chi2", "Coupled-channel fit chi2");',
        "    double cTot = totalChi2, cMom = functor.lastMomentsChi2, cPen = functor.lastPenalty, cEdm = edm;",
        "    int cStatus = status, cValid = isValid ? 1 : 0, cLim = atLimit ? 1 : 0, cSeed = seed;",
        "    std::vector<double> cBlks = functor.lastBlockChi2;",
        '    ct.Branch("seed", &cSeed); ct.Branch("total_chi2", &cTot); ct.Branch("moments_chi2", &cMom); ct.Branch("constraint_penalty", &cPen); ct.Branch("edm", &cEdm); ct.Branch("status", &cStatus); ct.Branch("is_valid", &cValid); ct.Branch("at_limit", &cLim);',
        '    for (size_t i = 0; i < blocks.size(); ++i) ct.Branch(Form("chi2_%s", blocks[i]->label.Data()), &cBlks[i]);',
        "    ct.Fill(); ct.Write(); jf.Close();",
        '    std::cout << "[CC][RESULT] SEED=" << seed << " CHI2=" << Form("%.4f", totalChi2) << " MOM_CHI2=" << Form("%.4f", functor.lastMomentsChi2) << " PENALTY=" << Form("%.4f", functor.lastPenalty) << " EDM=" << Form("%.3e", edm) << " VALID=" << (isValid ? 1 : 0) << " AT_LIMIT=" << (atLimit ? 1 : 0) << " STATUS=" << status << " TIME=" << Form("%.2f", timer.RealTime()) << " OUT=" << outPath << std::endl;',
        "}",
        "",
        'void coupled_worker(int seed = 1, const char* outDir = ".") { RunCoupledWorker(seed, outDir); }',
    ])

    output_macro_path.parent.mkdir(parents=True, exist_ok=True)
    output_macro_path.write_text("\n".join(lines) + "\n")
    return output_macro_path


def run_coupled_multi_start(
    config_path: str | Path,
    *,
    n_starts: Optional[int] = None,
    n_threads: Optional[int] = None,
    output_dir: Optional[str] = None,
    timeout: Optional[int] = None,
) -> Dict[str, Any]:
    config = load_config(config_path)
    channels = _load_channels_from_yaml(config_path, config)
    out_root = Path(output_dir or config.multi_start.output_dir or f"logs_coupled_{config.project.name}")
    if not out_root.is_absolute():
        out_root = get_repo_root() / out_root
    starts_dir = out_root / "fit" / "starts"
    starts_dir.mkdir(parents=True, exist_ok=True)
    macro_path = out_root / "coupled_worker.C"

    # Ensure ACLiC shared libraries are compiled once sequentially before parallel workers launch
    _driver.ensure_aclic_updated(config)

    raw_cfg = yaml.safe_load(Path(config_path).read_text()) or {}
    init_joint = raw_cfg.get("init_from_joint") or (raw_cfg.get("multi_start") or {}).get("init_from_joint")
    generate_coupled_macro(config, channels, macro_path, init_from_joint=init_joint)

    seeds = config.multi_start.get_seeds(n_starts_override=n_starts)
    skip_existing = bool(getattr(config.multi_start, "skip_existing", False))
    skipped_results: List[Dict[str, Any]] = []
    pending_seeds: List[int] = []
    if skip_existing:
        import uproot
        for s in seeds:
            rf = starts_dir / f"CoupledResults_{s}.root"
            log_f = starts_dir / f"coupled_seed_{s}.log"
            loaded = False
            if rf.is_file() and rf.stat().st_size > 0:
                try:
                    with uproot.open(rf) as uf:
                        if "coupled_chi2" in uf:
                            ct = uf["coupled_chi2"]
                            skipped_results.append({
                                "seed": s,
                                "chi2": float(ct["total_chi2"].array(library="np")[0]),
                                "moments_chi2": float(ct["moments_chi2"].array(library="np")[0]),
                                "penalty": float(ct["constraint_penalty"].array(library="np")[0]),
                                "edm": float(ct["edm"].array(library="np")[0]),
                                "is_valid": int(ct["is_valid"].array(library="np")[0]) == 1,
                                "at_limit": int(ct["at_limit"].array(library="np")[0]) == 1,
                                "status": int(ct["status"].array(library="np")[0]),
                                "ret_code": 0,
                                "log_file": str(log_f),
                            })
                            loaded = True
                except Exception:
                    loaded = False
            if not loaded:
                pending_seeds.append(s)
    else:
        pending_seeds = list(seeds)

    threads = n_threads or config.multi_start.n_threads or min(max(len(pending_seeds), 1), 10)
    exec_line = f"{len(seeds)} starts (seeds {seeds[0]}-{seeds[-1]}) | {threads} threads"
    if skip_existing:
        exec_line += f" | skip_existing=True (skipping {len(skipped_results)}, running {len(pending_seeds)})"
    print_header(
        "Moments2Amplitudes Coupled-Channel Fit",
        subtitle="\n".join([
            f"Project:       {config.project.name}",
            f"Channels ({len(channels)}):  " + ", ".join(f"{c.name} ({len(c.t_bins)} t-bins)" for c in channels),
            f"Output Dir:    {out_root}",
            f"Execution:     {exec_line}",
            "Partial Waves:",
            *[f"  L={w.l} ({w.name}): {w.formula}" for w in config.waves],
        ]),
        style="blue",
    )

    _ensure_proc_registry()
    _driver._STOP_REQUESTED.clear()
    results: List[Dict[str, Any]] = list(skipped_results)
    interrupted = False

    def _run_seed(seed_val: int, prog: MultiTBinProgress) -> Dict[str, Any]:
        log_f = starts_dir / f"coupled_seed_{seed_val}.log"
        prog.mark_seed_started("coupled")
        ret_code, output = execute_root_command(macro_path, (seed_val, str(starts_dir)), log_f, config, timeout=timeout)
        chi2, mom_chi2, pen, edm = 1e9, 1e9, 0.0, 1e9
        is_valid, at_limit, status = False, False, -1
        for line in output.splitlines():
            if "[CC][RESULT]" in line and f"SEED={seed_val}" in line:
                toks = dict(p.split("=", 1) for p in line.split() if "=" in p)
                chi2 = float(toks.get("CHI2", 1e9))
                mom_chi2 = float(toks.get("MOM_CHI2", chi2))
                pen = float(toks.get("PENALTY", 0.0))
                edm = float(toks.get("EDM", 1e9))
                is_valid = toks.get("VALID") == "1"
                at_limit = toks.get("AT_LIMIT") == "1"
                status = int(toks.get("STATUS", -1))
        return {
            "seed": seed_val, "chi2": chi2, "moments_chi2": mom_chi2, "penalty": pen,
            "edm": edm, "is_valid": is_valid, "at_limit": at_limit, "status": status,
            "ret_code": ret_code, "log_file": str(log_f),
        }

    with MultiTBinProgress(["coupled"], total_per_tbin=len(seeds)) as prog:
        for r in skipped_results:
            outcome = "limit" if (r["at_limit"] and not r["is_valid"]) else ("ok" if (r["is_valid"] and r["status"] == 0) else "fail")
            prog.record_seed("coupled", outcome=outcome, chi2=r["chi2"])
        executor = concurrent.futures.ThreadPoolExecutor(max_workers=threads)
        try:
            fmap = {executor.submit(_run_seed, s, prog): s for s in pending_seeds}
            for fut in concurrent.futures.as_completed(fmap):
                r = fut.result()
                results.append(r)
                outcome = "limit" if (r["at_limit"] and not r["is_valid"]) else ("ok" if (r["is_valid"] and r["status"] == 0) else "fail")
                prog.record_seed("coupled", outcome=outcome, chi2=r["chi2"])
        except KeyboardInterrupt:
            interrupted = True
            prog.mark_stopping("coupled")
            terminate_active_subprocesses()
            executor.shutdown(wait=False, cancel_futures=True)
            prog.mark_stopped("coupled")
        else:
            executor.shutdown(wait=True)

    if interrupted:
        print_interrupt_status("■ Stopped coupled-channel fit (Ctrl+C).", style="red")
        raise KeyboardInterrupt

    results.sort(key=lambda r: r["chi2"])
    valid = [r for r in results if r["is_valid"] and not r["at_limit"] and r["status"] == 0]
    print(f"\nCoupled-Channel Summary: {len(valid)}/{len(results)} converged")
    for r in results:
        tag = "OK" if (r["is_valid"] and not r["at_limit"] and r["status"] == 0) else ("AT_LIMIT" if r["at_limit"] else "FAIL")
        print(f"  Seed {r['seed']:3d} | total={r['chi2']:10.2f} (mom={r['moments_chi2']:10.2f}, pen={r['penalty']:6.2f}) | edm={r['edm']:.2e} | st={r['status']} | {tag}")
    return {"results": results, "valid_results": valid, "out_dir": str(out_root)}


if __name__ == "__main__":
    import argparse, sys

    ap = argparse.ArgumentParser(description="Run coupled-channel multi-t-bin K-matrix fit.")
    ap.add_argument("config", help="Path to YAML fit config (with extra_channels:).")
    ap.add_argument("--n-starts", type=int, default=None)
    ap.add_argument("--n-threads", type=int, default=None)
    ap.add_argument("--output-dir", default=None)
    ap.add_argument("--timeout", type=int, default=None)
    args = ap.parse_args()
    try:
        run_coupled_multi_start(args.config, n_starts=args.n_starts, n_threads=args.n_threads, output_dir=args.output_dir, timeout=args.timeout)
    except KeyboardInterrupt:
        sys.exit(130)
