"""
Simultaneous multi-t-bin joint fit driver for Moments2Amplitudes.

Shares resonance pole parameters (``MD_shared_<wave>_Mass_<pole>`` and
``MD_shared_<wave>_g_<pole>_<ch>``) across all configured t-bins while letting
production couplings (``beta_*``), direct P-vector backgrounds (``re_*``, ``im_*``),
and reflectivity-shared relative phases (``MD_shared{a,b}_*_globalphase``) float
independently in each t-bin.

Gaussian constraints on shared resonance parameters are evaluated **once** in
the joint objective (not multiplied by the number of t-bins).

Per-t-bin result ROOT files are written via ``MassDependentFitter::MakeResultTree``
so existing plotting and summary utilities work directly.
"""

from __future__ import annotations

import concurrent.futures
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .config import load_config
from . import driver as _driver
from .driver import (
    _ensure_proc_registry,
    execute_root_command,
    get_repo_root,
    terminate_active_subprocesses,
    translate_formula_to_cpp,
)
from .schema import FitConfig, ModelType
from common.ui import MultiTBinProgress, print_header, print_interrupt_status


def _kmatrix_wave_name(pole_names: Sequence[str]) -> str:
    if len(pole_names) == 1:
        return pole_names[0]
    p0 = pole_names[0]
    pfx = p0.split("_", 1)[0] + "_" if "_" in p0 else ""
    return p0 + "_" + "_".join(
        pn[len(pfx):] if (pfx and pn.startswith(pfx)) else pn for pn in pole_names[1:]
    )


def _extract_kmatrix_poles(formula: str) -> List[str]:
    import re

    km_m = re.search(r"kmatrix_pvector(?:_split_kk)?\s*\(([^)]*)\)", formula)
    if not km_m:
        return []
    poles: List[str] = []
    for tok in (t.strip() for t in km_m.group(1).split(",") if t.strip()):
        low = tok.lower()
        if "=" in low:
            continue
        poles.append(tok)
    return poles


def generate_joint_macro(
    config: FitConfig,
    tbins: Sequence[str],
    output_macro_path: Path,
) -> Path:
    """Generate a self-contained ROOT C++ macro that fits all t-bins jointly."""
    m_min = config.dataset.mass_bins.min
    m_max = config.dataset.mass_bins.max
    m_step = config.dataset.mass_bins.step
    mass_bins: List[float] = []
    cur = m_min
    while cur <= m_max + 1e-6:
        mass_bins.append(round(cur, 4))
        cur += m_step
    mass_bins_str = ", ".join(f"{x:.4f}" for x in mass_bins)

    included_l_str = ", ".join(str(l) for l in config.chi2.included_L)
    m1_sys, m2_sys = config.system.phase_space_masses()
    tbin_vec_str = ", ".join(f'"{t}"' for t in tbins)

    # Pre-compile wave formulas once (cached in driver.py)
    wave_defs: List[Dict[str, Any]] = []
    shared_constraints: List[Tuple[str, float, float]] = []
    for w in config.waves:
        if not w.formula:
            raise ValueError(f"Joint fitter requires formula on wave L={w.l} ({w.name}).")
        params = list(w.parameters or [])
        poles = _extract_kmatrix_poles(w.formula)
        if not poles:
            raise ValueError(f"Joint fitter currently supports kmatrix_pvector waves (got L={w.l}: {w.formula}).")
        wave_name = _kmatrix_wave_name(poles)
        p_lines, expr_code = translate_formula_to_cpp(w.formula, params, config.system)
        func_name = f"eval_joint_{w.l}_{wave_name}"
        wave_defs.append({
            "l": w.l,
            "name": w.name,
            "wave_name": wave_name,
            "poles": poles,
            "formula": w.formula,
            "parameters": params,
            "poly_order": int(w.poly_order if w.poly_order is not None else -1),
            "func_name": func_name,
            "p_lines": p_lines,
            "expr_code": expr_code,
            "wave": w,
        })

        # Collect unique Gaussian constraints on shared resonance parameters (evaluated ONCE in joint chi2)
        res_by_name = {r.name: r for r in w.resonances}

        def _find_res(pole_name: str):
            if pole_name in res_by_name:
                return res_by_name[pole_name]
            for r in w.resonances:
                if pole_name in r.name or r.name in pole_name:
                    return r
            raise ValueError(f"No resonance entry matching pole '{pole_name}' in wave L={w.l}.")

        for p_name in params:
            if p_name.startswith("Mass_"):
                r_obj = _find_res(p_name[5:])
                gc_map = getattr(r_obj, "gaussian_constraints", None) or {}
                if "mass" in gc_map and not r_obj.mass_fixed:
                    constr = gc_map["mass"]
                    mu, sig = (constr["mean"], constr["sigma"]) if isinstance(constr, dict) else (constr[0], constr[1])
                    shared_constraints.append((f"MD_shared_{wave_name}_{p_name}", float(mu), float(sig)))
            elif p_name.startswith("g_"):
                ch_suffix = p_name.rsplit("_", 1)[-1]
                pole = p_name[2 : -(len(ch_suffix) + 1)]
                r_obj = _find_res(pole)
                gc_map = getattr(r_obj, "gaussian_constraints", None) or {}
                gc_key = f"g_{ch_suffix}"
                g_fixed = getattr(r_obj, f"g_{ch_suffix}_fixed", False)
                if gc_key in gc_map and not g_fixed:
                    constr = gc_map[gc_key]
                    mu, sig = (constr["mean"], constr["sigma"]) if isinstance(constr, dict) else (constr[0], constr[1])
                    shared_constraints.append((f"MD_shared_{wave_name}_{p_name}", float(mu), float(sig)))

    # Determine phase option (0=per wave/m, 1=per wave, 2=shared per reflectivity)
    shared_phase_flags = [
        bool(getattr(r, "shared_phase", True))
        for w in config.waves
        for r in (w.resonances or [])
    ]
    phase_option = 2 if (all(shared_phase_flags) if shared_phase_flags else True) else 0

    lines: List[str] = [
        "// Auto-generated by mom2amp.joint — simultaneous multi-t-bin K-matrix fit",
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

    for wd in wave_defs:
        lines.append(f"// Explicit formula for L={wd['l']} {wd['wave_name']}: {wd['formula']}")
        lines.append(f"std::complex<double> {wd['func_name']}(double mass, const std::vector<double>& p) {{")
        for pl in wd["p_lines"]:
            lines.append(f"    {pl}")
        lines.append(f"    return {wd['expr_code']};")
        lines.append("}")
        lines.append("")

    # Joint chi2 functor
    lines.extend([
        "struct JointConstraint {",
        "    int globalIdx;",
        "    TString name;",
        "    double mean;",
        "    double invSigmaSq;",
        "};",
        "",
        "struct TBinBlock {",
        "    TString name;",
        "    std::unique_ptr<MassDependentMoments> moms;",
        "    std::unique_ptr<MassDependentFitter> fitter;",
        "    std::unique_ptr<MassDependentFitter::ParameterManager> pm;",
        "    std::unique_ptr<MassDependentFitter::Chi2Function> chi2Fn;",
        "    std::vector<int> localToGlobal;",
        "    mutable std::vector<double> localBuf;",
        "};",
        "",
        "struct JointChi2Functor {",
        "    std::vector<TBinBlock*>& blocks;",
        "    const std::vector<JointConstraint>& constraints;",
        "    mutable std::vector<double> lastBinChi2;",
        "    mutable double lastMomentsChi2 = 0.0;",
        "    mutable double lastPenalty = 0.0;",
        "    mutable int evalCount = 0;",
        "",
        "    JointChi2Functor(std::vector<TBinBlock*>& b, const std::vector<JointConstraint>& c)",
        "        : blocks(b), constraints(c), lastBinChi2(b.size(), 0.0) {}",
        "",
        "    double operator()(const double* gpars) const {",
        "        ++evalCount;",
        "        double sumChi2 = 0.0;",
        "        for (size_t i = 0; i < blocks.size(); ++i) {",
        "            auto& blk = *blocks[i];",
        "            const size_t nLoc = blk.localToGlobal.size();",
        "            for (size_t j = 0; j < nLoc; ++j) {",
        "                blk.localBuf[j] = gpars[blk.localToGlobal[j]];",
        "            }",
        "            const double c_i = (*blk.chi2Fn)(blk.localBuf.data());",
        "            if (!std::isfinite(c_i)) {",
        "                return 1e12;",
        "            }",
        "            lastBinChi2[i] = c_i;",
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
        "void RunJointWorker(int seed = 1, const char* outDir = \".\") {",
        "    TStopwatch timer;",
        "    timer.Start();",
        f"    const std::vector<double> massBins = {{{mass_bins_str}}};",
        f'    const TString baseMomentsDir = "{config.dataset.moments_dir}";',
        f'    const TString resultsFile = "{config.dataset.results_filename}";',
        f'    const TString binPrefix = "{config.dataset.bin_prefix}";',
        f'    const TString varBinPrefix = "{config.dataset.var_bin_prefix}";',
        f"    const std::vector<TString> tbinNames = {{{tbin_vec_str}}};",
        f"    const double lMax = {config.chi2.max_l};",
        "    const double noise = 0.0;",
        "    const std::vector<TString> noUse = {};",
        f"    const std::vector<int> targetELL = {{{included_l_str}}};",
        "    const std::vector<int> mdELL = {" + ", ".join(str(wd["l"]) for wd in wave_defs) + "};",
        "",
        "    TRandom3 sharedRng(static_cast<UInt_t>(seed * 7919 + 17));",
        "    std::vector<std::unique_ptr<TBinBlock>> ownedBlocks;",
        "    std::vector<TBinBlock*> blocks;",
        "",
        "    // Global parameter registry",
        "    std::vector<TString> globalNames;",
        "    std::vector<double> globalInit;",
        "    std::vector<bool> globalFixed;",
        "    std::vector<bool> globalIsShared;",
        "    std::vector<bool> globalHasLimits;",
        "    std::vector<double> globalLower;",
        "    std::vector<double> globalUpper;",
        "    std::map<TString, int> globalIndex;",
        "",
        "    for (size_t ti = 0; ti < tbinNames.size(); ++ti) {",
        "        const TString& tb = tbinNames[ti];",
        '        const TString momentsDir = baseMomentsDir + "/" + tb;',
        "        auto blk = std::make_unique<TBinBlock>();",
        "        blk->name = tb;",
        '        blk->moms = std::make_unique<MassDependentMoments>(massBins, momentsDir, resultsFile, binPrefix, varBinPrefix, "MCMCTree", "Yld_Moments", "weight");',
        "        MassDependentFitter::MassDependenceConfig massDepConfig;",
        "        massDepConfig.massDependentWaves.clear();",
        "        massDepConfig.massIndependentL = {};",
    ])

    for wd in wave_defs:
        p_str = ", ".join(f'"{p}"' for p in wd["parameters"])
        lines.append(
            f'        massDepConfig.massDependentWaves[{wd["l"]}].push_back({{"{wd["wave_name"]}", '
            f'MassDependentFitter::MassDependenceConfig::ModelType::CustomFormula, {wd["poly_order"]}, '
            f'"{wd["formula"]}", {{{p_str}}}}});'
        )

    lines.extend([
        "        MassDependentFitter::MomentsConfig momentsConfig;",
        "        momentsConfig.includeAll = false;",
        f"        momentsConfig.includedL = {{{included_l_str}}};",
        "        auto& fitSetup = ConfigureAmpsNoValues(2, 2, 2);",
        "        blk->fitter = std::make_unique<MassDependentFitter>(fitSetup, massBins, lMax, noise, noUse, massDepConfig, momentsConfig);",
        f"        blk->fitter->SetUseCovarianceMatrix({'true' if config.dataset.use_covariance else 'false'});",
        "        blk->fitter->SetEquationValues(*blk->moms);",
    ])

    for wd in wave_defs:
        lines.append(
            f'        blk->fitter->SetWaveCustomFormula({wd["l"]}, "{wd["wave_name"]}", '
            f'{wd["func_name"]}, "{wd["formula"]}", {m1_sys}, {m2_sys});'
        )

    lines.extend([
        "        blk->pm = std::make_unique<MassDependentFitter::ParameterManager>(*blk->fitter);",
        "        const int tbSeed = static_cast<int>(seed * 1009 + (ti + 1) * 97);",
    ])

    for wd in wave_defs:
        w = wd["wave"]
        if w.init and w.init.coupling:
            cmin, cmax = w.init.coupling.min_val, w.init.coupling.max_val
            lines.append(f"        {{ MassDependentFitter::MDInitRule r; r.couplingMin = {cmin}; r.couplingMax = {cmax}; "
                         f"r.randomizeFloatingPhases = true; blk->pm->SetMDInitRule({wd['l']}, r); }}")

    lines.append(f"        blk->pm->AddMassDependentParameter(mdELL, tbSeed, {phase_option});")
    lines.append("        TRandom3 tbRng(static_cast<UInt_t>(tbSeed * 31 + 13));")

    # Initialize parameters per t-bin: shared Mass_*/g_* use exact config values/limits/fixed;
    # beta_*, re_*, im_* get distinct random starts per t-bin and seed.
    lines.append("        std::map<TString, std::pair<double, double>> locLimits;")
    lines.append("        std::map<TString, bool> locFixed;")

    for wd in wave_defs:
        w = wd["wave"]
        wn = wd["wave_name"]
        res_by_name = {r.name: r for r in w.resonances}

        def _find_r(pole_name: str):
            if pole_name in res_by_name:
                return res_by_name[pole_name]
            for r in w.resonances:
                if pole_name in r.name or r.name in pole_name:
                    return r
            raise ValueError(f"No resonance entry matching pole '{pole_name}' in wave L={w.l}.")

        for p_name in wd["parameters"]:
            if p_name.startswith("Mass_"):
                r_obj = _find_r(p_name[5:])
                par = f"MD_shared_{wn}_{p_name}"
                lines.append(f'        if (blk->pm->HasParameter("{par}")) {{')
                lines.append(f'            blk->pm->SetParameterInitialValue("{par}", {r_obj.mass});')
                if r_obj.mass_fixed:
                    lines.append(f'            blk->pm->FixParameter("{par}");')
                    lines.append(f'            locFixed["{par}"] = true;')
                elif r_obj.mass_limits and len(r_obj.mass_limits) == 2:
                    lines.append(f'            blk->pm->SetParameterLimits("{par}", {r_obj.mass_limits[0]}, {r_obj.mass_limits[1]});')
                    lines.append(f'            locLimits["{par}"] = {{{r_obj.mass_limits[0]}, {r_obj.mass_limits[1]}}};')
                lines.append("        }")
            elif p_name.startswith("g_"):
                ch_suffix = p_name.rsplit("_", 1)[-1]
                pole = p_name[2 : -(len(ch_suffix) + 1)]
                r_obj = _find_r(pole)
                g_val = getattr(r_obj, f"g_{ch_suffix}", None)
                g_fixed = getattr(r_obj, f"g_{ch_suffix}_fixed", False)
                g_limits = getattr(r_obj, f"g_{ch_suffix}_limits", None)
                if g_val is None:
                    raise ValueError(f"Missing g_{ch_suffix} on resonance '{r_obj.name}' for '{p_name}'.")
                par = f"MD_shared_{wn}_{p_name}"
                lines.append(f'        if (blk->pm->HasParameter("{par}")) {{')
                lines.append(f'            blk->pm->SetParameterInitialValue("{par}", {g_val});')
                if g_fixed:
                    lines.append(f'            blk->pm->FixParameter("{par}");')
                    lines.append(f'            locFixed["{par}"] = true;')
                elif g_limits and len(g_limits) == 2:
                    lines.append(f'            blk->pm->SetParameterLimits("{par}", {g_limits[0]}, {g_limits[1]});')
                    lines.append(f'            locLimits["{par}"] = {{{g_limits[0]}, {g_limits[1]}}};')
                lines.append("        }")
            elif p_name.startswith("beta_"):
                cmin, cmax = w.init.coupling.min_val, w.init.coupling.max_val
                lines.extend([
                    f"        for (int m = -{w.l}; m <= {w.l}; ++m) {{",
                    '            for (const char* prefix : {"a", "b"}) {',
                    f'                TString bName = Form("MD_%s_%d_%d_{wn}_{p_name}", prefix, {w.l}, m);',
                    "                if (blk->pm->HasParameter(bName)) {",
                    f"                    blk->pm->SetParameterInitialValue(bName, tbRng.Uniform({cmin}, {cmax}));",
                    "                }",
                    "            }",
                    "        }",
                ])
            elif p_name.startswith("re_") or p_name.startswith("im_"):
                pscale = float(getattr(w.init, "poly_scale", 10.0) or 10.0)
                pgrowth = float(getattr(w.init, "poly_growth", 1.0) or 1.0)
                try:
                    pord = int(p_name.rsplit("_", 1)[-1])
                except ValueError:
                    pord = 0
                span = pscale * (pgrowth ** pord)
                lines.extend([
                    f"        for (int m = -{w.l}; m <= {w.l}; ++m) {{",
                    '            for (const char* prefix : {"a", "b"}) {',
                    f'                TString pName = Form("MD_%s_%d_%d_{wn}_{p_name}", prefix, {w.l}, m);',
                    "                if (blk->pm->HasParameter(pName)) {",
                    f"                    blk->pm->SetParameterInitialValue(pName, tbRng.Uniform({-span}, {span}));",
                    "                }",
                    "            }",
                    "        }",
                ])
            elif p_name == "phase" or p_name.startswith("phase_"):
                lines.extend([
                    f"        for (int m = -{w.l}; m <= {w.l}; ++m) {{",
                    '            for (const char* prefix : {"a", "b"}) {',
                    f'                TString phName = Form("MD_%s_%d_%d_{wn}_{p_name}", prefix, {w.l}, m);',
                    "                if (blk->pm->HasParameter(phName)) {",
                    "                    blk->pm->SetParameterInitialValue(phName, 0.0);",
                    "                    blk->pm->FixParameter(phName);",
                    "                    locFixed[phName] = true;",
                    "                }",
                    "            }",
                    "        }",
                ])

    lines.extend([
        "        // Map local parameters into global vector (MD_shared_* shared across all t-bins!)",
        "        const auto& locNames = blk->pm->GetParameterNames();",
        "        const auto locVals = blk->pm->GetValues();",
        "        blk->localToGlobal.resize(locNames.size());",
        "        blk->localBuf.resize(locNames.size(), 0.0);",
        "        for (size_t j = 0; j < locNames.size(); ++j) {",
        "            const TString& lName = locNames[j];",
        '            const bool isShared = lName.BeginsWith("MD_shared_");',
        '            const TString gName = isShared ? lName : (tb + "::" + lName);',
        "            auto it = globalIndex.find(gName);",
        "            if (it == globalIndex.end()) {",
        "                const int gid = static_cast<int>(globalNames.size());",
        "                globalIndex[gName] = gid;",
        "                globalNames.push_back(gName);",
        "                globalInit.push_back(locVals[j]);",
        "                globalFixed.push_back(locFixed.count(lName) > 0);",
        "                globalIsShared.push_back(isShared);",
        "                if (locLimits.count(lName) > 0) {",
        "                    globalHasLimits.push_back(true);",
        "                    globalLower.push_back(locLimits[lName].first);",
        "                    globalUpper.push_back(locLimits[lName].second);",
        "                } else {",
        "                    globalHasLimits.push_back(false);",
        "                    globalLower.push_back(0.0);",
        "                    globalUpper.push_back(0.0);",
        "                }",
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
        "    // Register shared Gaussian constraints ONCE",
        "    std::vector<JointConstraint> constraints;",
    ])

    for gc_par, gc_mu, gc_sig in shared_constraints:
        inv_sig_sq = 1.0 / (gc_sig * gc_sig)
        lines.extend([
            f'    if (globalIndex.count("{gc_par}")) {{',
            f'        constraints.push_back({{globalIndex["{gc_par}"], "{gc_par}", {gc_mu}, {inv_sig_sq:.12g}}});',
            "    }",
        ])

    lines.extend([
        '    std::cout << "[JOINT][INIT] seed=" << seed << " n_tbins=" << blocks.size()',
        '              << " n_global_params=" << globalNames.size()',
        '              << " n_shared_constraints=" << constraints.size() << std::endl;',
        "",
        "    int nShared = 0, nFree = 0;",
        "    for (size_t i = 0; i < globalNames.size(); ++i) {",
        "        if (globalIsShared[i]) ++nShared;",
        "        if (!globalFixed[i]) ++nFree;",
        "    }",
        '    std::cout << "[JOINT][INIT] n_shared_params=" << nShared << " n_free_params=" << nFree << std::endl;',
        "",
        "    JointChi2Functor functor(blocks, constraints);",
        "    ROOT::Math::Functor wrapped(functor, static_cast<unsigned int>(globalNames.size()));",
        f'    std::unique_ptr<ROOT::Math::Minimizer> min(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));',
        f"    min->SetPrintLevel({config.minimizer.print_level});",
        f"    min->SetMaxFunctionCalls(std::max<unsigned int>({config.minimizer.max_calls}u, 5000u * static_cast<unsigned int>(nFree)));",
        "    min->SetMaxIterations(std::max<unsigned int>(100000u, 500u * static_cast<unsigned int>(nFree)));",
        f"    min->SetTolerance({config.minimizer.tolerance});",
        f"    min->SetStrategy({config.minimizer.strategy});",
        "    min->SetFunction(wrapped);",
        "",
        "    for (size_t i = 0; i < globalNames.size(); ++i) {",
        "        const double step = globalFixed[i] ? 0.0 : (globalIsShared[i] ? 0.01 : 1.0);",
        "        if (globalHasLimits[i]) {",
        "            min->SetLimitedVariable(static_cast<unsigned int>(i), globalNames[i].Data(), globalInit[i], step, globalLower[i], globalUpper[i]);",
        "        } else if (globalFixed[i]) {",
        "            min->SetFixedVariable(static_cast<unsigned int>(i), globalNames[i].Data(), globalInit[i]);",
        "        } else {",
        "            min->SetVariable(static_cast<unsigned int>(i), globalNames[i].Data(), globalInit[i], step);",
        "        }",
        "    }",
        "",
        "    const bool ok = min->Minimize();",
        "    const double* xbest = min->X();",
        "    const double* xerr = min->Errors();",
        "    const double totalChi2 = functor(xbest);",
        "    const int status = min->Status();",
        "    const double edm = min->Edm();",
        "",
        "    bool atLimit = false;",
        "    std::vector<bool> paramAtLimit(globalNames.size(), false);",
        "    for (size_t i = 0; i < globalNames.size(); ++i) {",
        "        if (!globalFixed[i] && globalHasLimits[i]) {",
        "            const double span = globalUpper[i] - globalLower[i];",
        "            const double tol = std::max(1e-5, 1e-4 * span);",
        "            if (std::abs(xbest[i] - globalLower[i]) <= tol || std::abs(globalUpper[i] - xbest[i]) <= tol) {",
        "                atLimit = true;",
        "                paramAtLimit[i] = true;",
        '                std::cout << "[JOINT][LIMIT] param=" << globalNames[i] << " val=" << xbest[i]',
        '                          << " limits=[" << globalLower[i] << "," << globalUpper[i] << "]" << std::endl;',
        "            }",
        "        }",
        "    }",
        "    const bool isValid = ok && (status == 0) && (!atLimit);",
        "",
        "    // Print shared resonance parameter results",
        "    for (size_t i = 0; i < globalNames.size(); ++i) {",
        "        if (globalIsShared[i]) {",
        '            std::cout << "[JOINT][SHARED] " << globalNames[i] << " = " << xbest[i]',
        '                      << " +/- " << xerr[i] << (paramAtLimit[i] ? " [AT_LIMIT]" : "") << std::endl;',
        "        }",
        "    }",
        "    for (size_t ti = 0; ti < blocks.size(); ++ti) {",
        '        std::cout << "[JOINT][TBIN] " << blocks[ti]->name << " chi2=" << functor.lastBinChi2[ti] << std::endl;',
        "    }",
        "",
        "    // Save joint ROOT output",
        '    const TString jointOut = Form("%s/JointResults_%d.root", outDir, seed);',
        '    TFile jf(jointOut, "RECREATE");',
        '    TTree pt("joint_params", "Joint fit parameters");',
        "    std::string pNameStr; double pVal = 0, pErr = 0; bool pShared = false, pFixed = false, pLim = false;",
        '    pt.Branch("name", &pNameStr);',
        '    pt.Branch("value", &pVal);',
        '    pt.Branch("error", &pErr);',
        '    pt.Branch("is_shared", &pShared);',
        '    pt.Branch("is_fixed", &pFixed);',
        '    pt.Branch("at_limit", &pLim);',
        "    for (size_t i = 0; i < globalNames.size(); ++i) {",
        "        pNameStr = globalNames[i].Data();",
        "        pVal = xbest[i]; pErr = xerr[i];",
        "        pShared = globalIsShared[i]; pFixed = globalFixed[i]; pLim = paramAtLimit[i];",
        "        pt.Fill();",
        "    }",
        "    pt.Write();",
        "",
        '    TTree ct("joint_chi2", "Joint fit chi2 summary");',
        "    double cTot = totalChi2, cMom = functor.lastMomentsChi2, cPen = functor.lastPenalty, cEdm = edm;",
        "    int cStatus = status, cValid = isValid ? 1 : 0, cLim = atLimit ? 1 : 0, cSeed = seed;",
        "    std::vector<double> cBins = functor.lastBinChi2;",
        '    ct.Branch("seed", &cSeed);',
        '    ct.Branch("total_chi2", &cTot);',
        '    ct.Branch("moments_chi2", &cMom);',
        '    ct.Branch("constraint_penalty", &cPen);',
        '    ct.Branch("edm", &cEdm);',
        '    ct.Branch("status", &cStatus);',
        '    ct.Branch("is_valid", &cValid);',
        '    ct.Branch("at_limit", &cLim);',
        "    for (size_t ti = 0; ti < blocks.size(); ++ti) {",
        '        ct.Branch(Form("chi2_%s", blocks[ti]->name.Data()), &cBins[ti]);',
        "    }",
        "    ct.Fill();",
        "    ct.Write();",
        "    jf.Close();",
        "",
        '    std::cout << "[JOINT][RESULT] SEED=" << seed',
        '              << " CHI2=" << Form("%.4f", totalChi2)',
        '              << " MOM_CHI2=" << Form("%.4f", functor.lastMomentsChi2)',
        '              << " PENALTY=" << Form("%.4f", functor.lastPenalty)',
        '              << " EDM=" << Form("%.3e", edm)',
        '              << " VALID=" << (isValid ? 1 : 0)',
        '              << " AT_LIMIT=" << (atLimit ? 1 : 0)',
        '              << " STATUS=" << status',
        '              << " CALLS=" << functor.evalCount',
        '              << " TIME=" << Form("%.2f", timer.RealTime())',
        '              << " OUT=" << jointOut << std::endl;',
        "}",
        "",
        'void joint_worker(int seed = 1, const char* outDir = ".") {',
        "    RunJointWorker(seed, outDir);",
        "}",
    ])

    output_macro_path.parent.mkdir(parents=True, exist_ok=True)
    output_macro_path.write_text("\n".join(lines) + "\n")
    return output_macro_path


def run_joint_multi_start(
    config_path: str | Path,
    *,
    n_starts: Optional[int] = None,
    n_threads: Optional[int] = None,
    tbins: Optional[Sequence[str]] = None,
    output_dir: Optional[str] = None,
    timeout: Optional[int] = None,
) -> Dict[str, Any]:
    """Run parallel multi-start simultaneous multi-t-bin fits."""
    config = load_config(config_path)
    tbin_list = list(tbins or config.dataset.t_bins)
    out_root = Path(output_dir or config.multi_start.output_dir or f"logs_joint_{config.project.name}")
    if not out_root.is_absolute():
        out_root = get_repo_root() / out_root
    starts_dir = out_root / "fit" / "starts"
    starts_dir.mkdir(parents=True, exist_ok=True)
    macro_path = out_root / "joint_worker.C"

    # Ensure ACLiC shared libraries are compiled once sequentially before parallel workers launch
    _driver.ensure_aclic_updated(config)

    generate_joint_macro(config, tbin_list, macro_path)

    seeds = config.multi_start.get_seeds(n_starts_override=n_starts)
    threads = n_threads or config.multi_start.n_threads or min(len(seeds), 10)
    wave_lines = [f"  L={w.l} ({w.name}): {w.formula}" for w in config.waves]
    print_header(
        "Moments2Amplitudes Joint Multi-t Fit",
        subtitle="\n".join([
            f"Project:       {config.project.name}",
            f"Input Data:    {config.dataset.moments_dir}",
            f"Output Dir:    {out_root}",
            f"t-Bins ({len(tbin_list)}):    {', '.join(tbin_list)} (shared Mass_* & g_*)",
            f"Moments:       L={config.chi2.included_L} | cov={config.dataset.use_covariance}",
            f"Execution:     {len(seeds)} starts (seeds {seeds[0]}-{seeds[-1]}) | {threads} threads",
            "Partial Waves:",
            *wave_lines,
        ]),
        style="blue",
    )

    _ensure_proc_registry()
    _driver._STOP_REQUESTED.clear()
    results: List[Dict[str, Any]] = []
    interrupted = False

    def _run_seed(seed_val: int, prog: MultiTBinProgress) -> Dict[str, Any]:
        log_f = starts_dir / f"joint_seed_{seed_val}.log"
        prog.mark_seed_started("joint")
        ret_code, output = execute_root_command(
            macro_path,
            (seed_val, str(starts_dir)),
            log_f,
            config,
            timeout=timeout,
        )
        chi2, mom_chi2, pen, edm = 1e9, 1e9, 0.0, 1e9
        is_valid, at_limit, status = False, False, -1
        out_file = str(starts_dir / f"JointResults_{seed_val}.root")
        for line in output.splitlines():
            if "[JOINT][RESULT]" in line and f"SEED={seed_val}" in line:
                toks = dict(p.split("=", 1) for p in line.split() if "=" in p)
                chi2 = float(toks.get("CHI2", 1e9))
                mom_chi2 = float(toks.get("MOM_CHI2", chi2))
                pen = float(toks.get("PENALTY", 0.0))
                edm = float(toks.get("EDM", 1e9))
                is_valid = toks.get("VALID") == "1"
                at_limit = toks.get("AT_LIMIT") == "1"
                status = int(toks.get("STATUS", -1))
                out_file = toks.get("OUT", out_file)
        return {
            "seed": seed_val,
            "chi2": chi2,
            "moments_chi2": mom_chi2,
            "penalty": pen,
            "edm": edm,
            "is_valid": is_valid,
            "at_limit": at_limit,
            "status": status,
            "ret_code": ret_code,
            "root_file": out_file,
            "log_file": str(log_f),
        }

    t0 = time.time()
    with MultiTBinProgress(["joint"], total_per_tbin=len(seeds)) as prog:
        executor = concurrent.futures.ThreadPoolExecutor(max_workers=threads)
        try:
            fmap = {executor.submit(_run_seed, s, prog): s for s in seeds}
            for fut in concurrent.futures.as_completed(fmap):
                r = fut.result()
                results.append(r)
                if r["at_limit"] and not r["is_valid"]:
                    outcome = "limit"
                elif r["is_valid"] and r["status"] == 0:
                    outcome = "ok"
                else:
                    outcome = "fail"
                prog.record_seed("joint", outcome=outcome, chi2=r["chi2"])
        except KeyboardInterrupt:
            interrupted = True
            prog.mark_stopping("joint")
            terminate_active_subprocesses()
            executor.shutdown(wait=False, cancel_futures=True)
            prog.mark_stopped("joint")
        else:
            executor.shutdown(wait=True)

    if interrupted:
        print_interrupt_status("■ Stopped joint fit (Ctrl+C).", style="red")
        raise KeyboardInterrupt

    results.sort(key=lambda r: r["chi2"])
    valid = [r for r in results if r["is_valid"] and not r["at_limit"] and r["status"] == 0]
    elapsed = time.time() - t0
    print(f"\nJoint Multi-t Summary: {len(valid)}/{len(results)} converged in {elapsed:.1f}s")
    for r in results:
        tag = "OK" if (r["is_valid"] and not r["at_limit"] and r["status"] == 0) else ("AT_LIMIT" if r["at_limit"] else "FAIL")
        print(
            f"  Seed {r['seed']:3d} | total={r['chi2']:10.2f} (mom={r['moments_chi2']:10.2f}, pen={r['penalty']:6.2f}) "
            f"| edm={r['edm']:.2e} | st={r['status']} | {tag}"
        )
    return {
        "results": results,
        "valid_results": valid,
        "best": valid[0] if valid else (results[0] if results else None),
        "out_dir": str(out_root),
    }


if __name__ == "__main__":
    import argparse, sys

    ap = argparse.ArgumentParser(description="Run simultaneous multi-t-bin joint K-matrix fit.")
    ap.add_argument("config", help="Path to YAML fit config.")
    ap.add_argument("--n-starts", type=int, default=None)
    ap.add_argument("--n-threads", type=int, default=None)
    ap.add_argument("--output-dir", default=None)
    ap.add_argument("--timeout", type=int, default=None)
    args = ap.parse_args()
    try:
        run_joint_multi_start(
            args.config,
            n_starts=args.n_starts,
            n_threads=args.n_threads,
            output_dir=args.output_dir,
            timeout=args.timeout,
        )
    except KeyboardInterrupt:
        sys.exit(130)
