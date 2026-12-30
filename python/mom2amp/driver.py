"""
Execution driver and ROOT macro generator for Moments2Amplitudes fits.
Translates declarative YAML FitConfig into C++ engine execution, orchestrates
parallel multi-start fits, and propagates MCMC posterior uncertainties.
"""

from __future__ import annotations
import os
import sys
import copy
import time
import subprocess
import threading
import shlex
from pathlib import Path
from typing import List, Dict, Tuple, Optional, Any
import numpy as np

import re
from .schema import (
    FitConfig,
    WaveType,
    ModelType,
    InitStrategy,
    SystemConfig,
    get_two_bw_wave_name,
    resolve_gaussian_constraint_param,
)
from .rundir import RunDirectory, get_run_directory, resolve_init_file_for_tbin
from .plotter import (
    plot_multistart_landscape,
    plot_multistart_landscape_all_tbins,
    generate_multistart_landscape_all_tbins_plot,
    plot_amplitudes_and_bands,
    run_all_diagnostics_and_plots,
)
from .summary import FitSummary
from common.environment import (
    get_root_binary,
    get_root_subprocess_env,
    resolve_rootsys,
    resolve_brufit,
    get_repo_root,
    get_default_max_workers,
)
from .compiler import ensure_aclic_updated


def resolve_mcmc_tree_path(raw_path: str, t_bin: Optional[str] = None) -> str:
    """Resolve MCMC tree file path for a specific t-bin."""
    if not raw_path or not t_bin:
        return raw_path
    if "{tbin}" in raw_path or "{t_bin}" in raw_path or "{t-bin}" in raw_path:
        return raw_path.replace("{t_bin}", t_bin).replace("{tbin}", t_bin).replace("{t-bin}", t_bin)
    # If the path explicitly embeds a t-bin name like /t010020/, replace it with /<t_bin>/
    subbed = re.sub(r"/t\d{6}/", f"/{t_bin}/", raw_path)
    if Path(subbed).is_file():
        return subbed
    return raw_path


_BARRIER_BW_VARIANT_MAP = {
    "": "BarrierBreitWigner",
    "peak_": "PeakNormalizedBarrierBreitWigner",
    "const_": "ConstantWidthBarrierBreitWigner",
    "peak_const_": "PeakNormalizedConstantWidthBarrierBreitWigner",
    "const_peak_": "PeakNormalizedConstantWidthBarrierBreitWigner",
}


def _barrier_bw_cpp_fn(variant: Optional[str]) -> str:
    return _BARRIER_BW_VARIANT_MAP.get(variant or "", "BarrierBreitWigner")


def _translate_subexpr(expr: str, system: Optional[SystemConfig] = None) -> str:
    res = expr.strip()
    # Power replacement: X^2 -> (X * X)
    res = re.sub(r'([A-Za-z0-9_]+)\^2', r'(\1 * \1)', res)
    res = re.sub(r'([A-Za-z0-9_]+)\^([0-9]+)', r'std::pow(\1, \2)', res)

    # Breakup momentum / phase space factors
    phase_space_masses = (system or SystemConfig()).phase_space_masses()
    res = res.replace(
        "rho_system",
        "m2pw::MassDependentFunction::PhaseSpaceFactor("
        f"mass, {phase_space_masses[0]:.7g}, {phase_space_masses[1]:.7g})",
    )
    res = res.replace("rho_etapi", "m2pw::MassDependentFunction::PhaseSpaceFactor(mass, 0.547853, 0.1349768)")
    res = res.replace("rho_KK", "m2pw::MassDependentFunction::PhaseSpaceFactor(mass, 0.493677, 0.493677)")
    res = res.replace("rho_etaprimepi", "m2pw::MassDependentFunction::PhaseSpaceFactor(mass, 0.95778, 0.1349768)")
    res = res.replace("q_etapi", "m2pw::MassDependentFunction::BreakupMomentum(mass, 0.547853, 0.1349768)")

    # Flatté amplitude helper calls: flatte[_etapi](k, M, g_etapi[, g_KK[, g_etaprimepi]])
    res = re.sub(
        r'\bflatte(?:_etapi)?\s*\(\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*\)',
        r'm2pw::MassDependentFunction::Flatte(mass, \1, \2, \3, \4, \5)',
        res,
    )
    res = re.sub(
        r'\bflatte(?:_etapi)?\s*\(\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*\)',
        r'm2pw::MassDependentFunction::Flatte(mass, \1, \2, \3, \4)',
        res,
    )
    res = re.sub(
        r'\bflatte(?:_etapi)?\s*\(\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*\)',
        r'm2pw::MassDependentFunction::Flatte(mass, \1, \2, \3)',
        res,
    )

    # Non-barrier Breit-Wigner helper calls: (peak_)?(bw|breit_wigner)(_etapi)?(k, M, width)
    res = re.sub(
        r'\bpeak_(?:bw|breit_wigner)(?:_etapi)?\s*\(\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*\)',
        r'm2pw::MassDependentFunction::PeakNormalizedBreitWigner(mass, \1, \2, \3)',
        res,
    )
    res = re.sub(
        r'\b(?:bw|breit_wigner)(?:_etapi)?\s*\(\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*\)',
        r'm2pw::MassDependentFunction::BreitWigner(mass, \1, \2, \3)',
        res,
    )

    # Barrier Breit-Wigner helper calls:
    # (peak_const_|const_peak_|const_|peak_)?barrier_bw(?:_etapi)?(k, M, width[, L])
    res = re.sub(
        r'\b(?P<var>peak_const_|const_peak_|const_|peak_)?barrier_bw(?:_etapi)?\s*\(\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*\)',
        lambda m: f"m2pw::MassDependentFunction::{_barrier_bw_cpp_fn(m.group('var'))}(mass, {m.group(2)}, {m.group(3)}, {m.group(4)}, {m.group(5)})",
        res,
    )
    res = re.sub(
        r'\b(?P<var>peak_const_|const_peak_|const_|peak_)?barrier_bw(?:_etapi)?\s*\(\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*\)',
        lambda m: f"m2pw::MassDependentFunction::{_barrier_bw_cpp_fn(m.group('var'))}(mass, {m.group(2)}, {m.group(3)}, {m.group(4)}, 2)",
        res,
    )

    # barrier_ratio_etapi(M, L) or barrier_ratio_etapi(M) or barrier_ratio(M, L)
    res = re.sub(
        r'\bbarrier_ratio(?:_etapi)?\s*\(\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*\)',
        r'm2pw::MassDependentFunction::BlattWeisskopfBarrierRatio(mass, \1, \2)',
        res
    )
    res = re.sub(
        r'\bbarrier_ratio(?:_etapi)?\s*\(\s*([^,\s)]+)\s*\)',
        r'm2pw::MassDependentFunction::BlattWeisskopfBarrierRatio(mass, \1, 2)',
        res
    )

    # dynamic_width_etapi(M, width, L) or dynamic_width(M, width, L)
    res = re.sub(
        r'\bdynamic_width(?:_etapi)?\s*\(\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*\)',
        r'm2pw::MassDependentFunction::DynamicBreitWignerWidth(mass, \1, \2, \3)',
        res
    )
    res = re.sub(
        r'\bdynamic_width(?:_etapi)?\s*\(\s*([^,\s)]+)\s*,\s*([^,\s)]+)\s*\)',
        r'm2pw::MassDependentFunction::DynamicBreitWignerWidth(mass, \1, \2, 2)',
        res
    )

    # BlattWeisskopfBarrier / BreakupMomentum direct calls
    res = re.sub(r'\bBlattWeisskopfBarrierSq\(', 'm2pw::MassDependentFunction::BlattWeisskopfBarrierSq(', res)
    res = re.sub(r'\bBlattWeisskopfBarrier\(', 'm2pw::MassDependentFunction::BlattWeisskopfBarrier(', res)
    res = re.sub(r'\bBreakupMomentum\(', 'm2pw::MassDependentFunction::BreakupMomentum(', res)

    # Complex imaginary unit and phase factor replacements
    res = re.sub(r'\bexp\(\s*i\s*\*\s*([A-Za-z0-9_]+)\s*\)', r'std::polar(1.0, \1)', res)
    res = re.sub(r'\bi\s*\*\s*', 'std::complex<double>(0.0, 1.0) * ', res)
    res = re.sub(r'\bi\b', 'std::complex<double>(0.0, 1.0)', res)
    res = re.sub(r'\bexp\(', 'std::exp(', res)
    res = re.sub(r'\bsqrt\(', 'std::sqrt(', res)
    return res


def translate_formula_to_cpp(
    formula: str,
    parameters: List[str],
    system: Optional[SystemConfig] = None,
) -> Tuple[List[str], str]:
    """
    Translate a mathematical formula into C++ statements and return expression.
    Supports optional kinematic factor prefixes, e.g. sqrt(rho_etapi) * k / (M^2 - s - i*M*width).
    """
    param_lines = ["const double s = mass * mass;"]
    for i, p in enumerate(parameters):
        param_lines.append(f"const double {p} = (p.size() > {i}) ? p[{i}] : 0.0;")

    # Check if formula matches Two Barrier Breit-Wigner form (allowing dynamic/constant/peak-normalized variants)
    two_barrier_bw_regex = re.compile(
        r'^\s*(?:(?P<prefix>.+?)\s*\*\s*)?(?:\(\s*)?'
        r'(?P<v1>peak_const_|const_peak_|const_|peak_)?barrier_bw(?:_etapi)?\s*\(\s*(?P<k1>[A-Za-z0-9_]+)\s*,\s*(?P<m1>[A-Za-z0-9_]+)\s*,\s*(?P<w1>[A-Za-z0-9_]+)(?:\s*,\s*(?P<l1>[0-9]+))?\s*\)'
        r'(?:\s*\*\s*exp\(\s*i\s*\*\s*(?P<phase1>[A-Za-z0-9_]+)\s*\))?\s*\+\s*'
        r'(?:\(\s*)?(?P<v2>peak_const_|const_peak_|const_|peak_)?barrier_bw(?:_etapi)?\s*\(\s*(?P<k2>[A-Za-z0-9_]+)\s*,\s*(?P<m2>[A-Za-z0-9_]+)\s*,\s*(?P<w2>[A-Za-z0-9_]+)(?:\s*,\s*(?P<l2>[0-9]+))?\s*\)'
        r'(?:\s*\*\s*exp\(\s*i\s*\*\s*(?P<phase2>[A-Za-z0-9_]+)\s*\))?'
        r'(?:\s*\))?\s*$'
    )
    two_bbw_m = two_barrier_bw_regex.match(formula)
    if two_bbw_m:
        prefix = two_bbw_m.group("prefix")
        cpp_fn1 = _barrier_bw_cpp_fn(two_bbw_m.group("v1"))
        k1 = two_bbw_m.group("k1")
        m1 = two_bbw_m.group("m1")
        w1 = two_bbw_m.group("w1")
        l1 = two_bbw_m.group("l1") or "2"
        cpp_fn2 = _barrier_bw_cpp_fn(two_bbw_m.group("v2"))
        k2 = two_bbw_m.group("k2")
        m2_var = two_bbw_m.group("m2")
        w2 = two_bbw_m.group("w2")
        l2 = two_bbw_m.group("l2") or "2"
        phase1_var = two_bbw_m.group("phase1")
        phase2_var = two_bbw_m.group("phase2")
        if phase1_var and phase2_var and "phase1" in parameters and "phase2" in parameters:
            param_lines = [
                "const double s = mass * mass;",
                f"const double {k1} = (p.size() > 0) ? p[0] : 0.0;",
                f"const double {m1} = (p.size() > 1) ? p[1] : 0.0;",
                f"const double {w1} = (p.size() > 2) ? p[2] : 0.0;",
                f"const double {k2} = (p.size() > 3) ? p[3] : 0.0;",
                f"const double {m2_var} = (p.size() > 4) ? p[4] : 0.0;",
                f"const double {w2} = (p.size() > 5) ? p[5] : 0.0;",
                f"const double {phase1_var} = (p.size() > 7) ? p[6] : 0.0; // Reference phase (fixed to 0)",
                f"const double {phase2_var} = (p.size() > 7) ? p[7] : ((p.size() > 6) ? p[6] : 0.0); // Relative phase",
            ]

        bw1_str = f"m2pw::MassDependentFunction::{cpp_fn1}(mass, {k1}, {m1}, {w1}, {l1})"
        if phase1_var:
            bw1_str = f"({bw1_str} * std::polar(1.0, {phase1_var}))"
        bw2_str = f"m2pw::MassDependentFunction::{cpp_fn2}(mass, {k2}, {m2_var}, {w2}, {l2})"
        if phase2_var:
            bw2_str = f"({bw2_str} * std::polar(1.0, {phase2_var}))"
        core_expr = f"{bw1_str} + {bw2_str}"
        if prefix:
            trans_prefix = _translate_subexpr(prefix, system)
            return param_lines, f"{trans_prefix} * ({core_expr})"
        return param_lines, core_expr

    # Check if formula matches single Barrier Breit-Wigner form
    barrier_bw_regex = re.compile(
        r'^\s*(?:(?P<prefix>.+?)\s*\*\s*)?(?:\(\s*)?'
        r'(?P<v>peak_const_|const_peak_|const_|peak_)?barrier_bw(?:_etapi)?\s*\(\s*(?P<k>[A-Za-z0-9_]+)\s*,\s*(?P<m>[A-Za-z0-9_]+)\s*,\s*(?P<w>[A-Za-z0-9_]+)(?:\s*,\s*(?P<l>[0-9]+))?\s*\)'
        r'(?:\s*\*\s*exp\(\s*i\s*\*\s*(?P<phase>[A-Za-z0-9_]+)\s*\))?'
        r'(?:\s*\))?\s*$'
    )
    bbw_m = barrier_bw_regex.match(formula)
    if bbw_m:
        prefix = bbw_m.group("prefix")
        cpp_fn = _barrier_bw_cpp_fn(bbw_m.group("v"))
        k_var = bbw_m.group("k")
        m_var = bbw_m.group("m")
        w_var = bbw_m.group("w")
        l_val = bbw_m.group("l") or "2"
        phase_var = bbw_m.group("phase")
        bw_str = f"m2pw::MassDependentFunction::{cpp_fn}(mass, {k_var}, {m_var}, {w_var}, {l_val})"
        if phase_var:
            bw_str = f"({bw_str} * std::polar(1.0, {phase_var}))"
        if prefix:
            trans_prefix = _translate_subexpr(prefix, system)
            return param_lines, f"{trans_prefix} * ({bw_str})"
        return param_lines, bw_str

    # Check if formula matches Two Breit-Wigner form (with optional prefix, e.g. sqrt(rho_etapi) * (...))
    two_bw_regex = re.compile(
        r'^\s*(?:(?P<prefix>.+?)\s*\*\s*)?(?:\(\s*)?'
        r'(?:\(\s*)?(?P<k1>[A-Za-z0-9_]+)\s*/\s*\(\s*(?P<m1>[A-Za-z0-9_]+)(?:\^2|\s*\*\s*(?P=m1))\s*-\s*s\s*-\s*i\s*\*\s*(?:(?P=m1)\s*\*\s*(?P<w1>[A-Za-z0-9_]+)|(?P<w1_b>[A-Za-z0-9_]+)\s*\*\s*(?P=m1))\s*\)(?:\s*\))?'
        r'(?:\s*\*\s*exp\(\s*i\s*\*\s*(?P<phase1>[A-Za-z0-9_]+)\s*\))?\s*\+\s*'
        r'(?:\(\s*)?(?P<k2>[A-Za-z0-9_]+)\s*/\s*\(\s*(?P<m2>[A-Za-z0-9_]+)(?:\^2|\s*\*\s*(?P=m2))\s*-\s*s\s*-\s*i\s*\*\s*(?:(?P=m2)\s*\*\s*(?P<w2>[A-Za-z0-9_]+)|(?P<w2_b>[A-Za-z0-9_]+)\s*\*\s*(?P=m2))\s*\)(?:\s*\))?'
        r'(?:\s*\*\s*exp\(\s*i\s*\*\s*(?P<phase2>[A-Za-z0-9_]+)\s*\))?'
        r'(?:\s*\))?\s*$'
    )
    two_bw_m = two_bw_regex.match(formula)
    if two_bw_m:
        prefix = two_bw_m.group("prefix")
        k1 = two_bw_m.group("k1")
        m1 = two_bw_m.group("m1")
        w1 = two_bw_m.group("w1") or two_bw_m.group("w1_b")
        k2 = two_bw_m.group("k2")
        m2_var = two_bw_m.group("m2")
        w2 = two_bw_m.group("w2") or two_bw_m.group("w2_b")
        phase1_var = two_bw_m.group("phase1")
        phase2_var = two_bw_m.group("phase2")
        if phase1_var and phase2_var and "phase1" in parameters and "phase2" in parameters:
            # When both phase1 and phase2 are listed in parameters, support both 8-param custom
            # callers and 7-param TwoBreitWigner callers where phase1 is reference (fixed to 0)
            # and phase2 is the relative phase passed as p[6].
            param_lines = [
                "const double s = mass * mass;",
                f"const double {k1} = (p.size() > 0) ? p[0] : 0.0;",
                f"const double {m1} = (p.size() > 1) ? p[1] : 0.0;",
                f"const double {w1} = (p.size() > 2) ? p[2] : 0.0;",
                f"const double {k2} = (p.size() > 3) ? p[3] : 0.0;",
                f"const double {m2_var} = (p.size() > 4) ? p[4] : 0.0;",
                f"const double {w2} = (p.size() > 5) ? p[5] : 0.0;",
                f"const double {phase1_var} = (p.size() > 7) ? p[6] : 0.0; // Reference phase (fixed to 0)",
                f"const double {phase2_var} = (p.size() > 7) ? p[7] : ((p.size() > 6) ? p[6] : 0.0); // Relative phase",
            ]

        if phase1_var:
            bw1_str = f"({k1} / std::complex<double>(({m1} * {m1}) - s, -{m1} * {w1})) * std::polar(1.0, {phase1_var})"
        else:
            bw1_str = f"{k1} / std::complex<double>(({m1} * {m1}) - s, -{m1} * {w1})"
        if phase2_var:
            bw2_str = f"({k2} / std::complex<double>(({m2_var} * {m2_var}) - s, -{m2_var} * {w2})) * std::polar(1.0, {phase2_var})"
        else:
            bw2_str = f"{k2} / std::complex<double>(({m2_var} * {m2_var}) - s, -{m2_var} * {w2})"
        core_expr = f"{bw1_str} + {bw2_str}"
        if prefix:
            trans_prefix = _translate_subexpr(prefix, system)
            return param_lines, f"{trans_prefix} * ({core_expr})"
        return param_lines, core_expr

    # Check if formula matches canonical Breit-Wigner form (with optional prefix, e.g. sqrt(rho_etapi) * k / ...)
    bw_regex = re.compile(
        r'^\s*(?:(?P<prefix>.+?)\s*\*\s*)?(?:\(\s*)?'
        r'(?P<k>[A-Za-z0-9_]+)\s*/\s*\(\s*(?P<m>[A-Za-z0-9_]+)(?:\^2|\s*\*\s*(?P=m))\s*-\s*s\s*-\s*i\s*\*\s*(?:(?P=m)\s*\*\s*(?P<w>[A-Za-z0-9_]+)|(?P<w_b>[A-Za-z0-9_]+)\s*\*\s*(?P=m))\s*\)(?:\s*\))?'
        r'(?:\s*\*\s*exp\(\s*i\s*\*\s*(?P<phase>[A-Za-z0-9_]+)\s*\))?'
        r'\s*$'
    )
    bw_m = bw_regex.match(formula)
    if bw_m:
        prefix = bw_m.group("prefix")
        k_var = bw_m.group("k")
        m_var = bw_m.group("m")
        w_var = bw_m.group("w") or bw_m.group("w_b")
        phase_var = bw_m.group("phase")
        bw_str = f"{k_var} / std::complex<double>(({m_var} * {m_var}) - s, -{m_var} * {w_var})"
        if phase_var:
            bw_str = f"({bw_str} * std::polar(1.0, {phase_var}))"
        if prefix:
            trans_prefix = _translate_subexpr(prefix, system)
            return param_lines, f"{trans_prefix} * ({bw_str})"
        return param_lines, bw_str

    # When both phase1 and phase2 are listed before the second resonance in a two-BW parameter list,
    # map them to C++ trailing phase slots p[6], p[7] for consistency with 7/8-param TwoBreitWigner callers.
    if (
        "phase1" in parameters
        and "phase2" in parameters
        and parameters.index("phase1") < 6
        and re.search(r'\b(?:peak_)?(?:bw|breit_wigner)(?:_etapi)?\s*\(', formula)
        and formula.count("(") >= 2
        and len(parameters) >= 8
    ):
        k1, m1, w1 = parameters[0], parameters[1], parameters[2]
        k2, m2_var, w2 = parameters[4], parameters[5], parameters[6]
        param_lines = [
            "const double s = mass * mass;",
            f"const double {k1} = (p.size() > 0) ? p[0] : 0.0;",
            f"const double {m1} = (p.size() > 1) ? p[1] : 0.0;",
            f"const double {w1} = (p.size() > 2) ? p[2] : 0.0;",
            f"const double {k2} = (p.size() > 3) ? p[3] : 0.0;",
            f"const double {m2_var} = (p.size() > 4) ? p[4] : 0.0;",
            f"const double {w2} = (p.size() > 5) ? p[5] : 0.0;",
            "const double phase1 = (p.size() > 7) ? p[6] : 0.0; // Reference phase (fixed to 0)",
            "const double phase2 = (p.size() > 7) ? p[7] : ((p.size() > 6) ? p[6] : 0.0); // Relative phase",
        ]

    # Check if formula requests symbolic coupled-channel K-matrix / P-vector via ampform/sympy
    km_m = re.search(
        r'\b(?P<fn>kmatrix_pvector(?:_split_kk)?)\s*\(\s*(?P<poles>[^)]+)\s*\)',
        formula,
    )
    if km_m:
        import threading as _th
        from . import symbolic as _sym

        split_kk = "split_kk" in km_m.group("fn")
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
                phase_var = None  # Use per-pole phase inside P-vector (e.g. a2_1320 fixed at 0, a2_1700 rotates)
        all_channels = _sym.a0_980_channels(split_kk=split_kk)
        # Filter channels to those actually declared via g_<pole>_<ch> in wave parameters or fixed r_<ch> ratios
        declared_chs = set(km_ratios.keys())
        for _pr_map in km_pole_ratios.values():
            declared_chs.update(_pr_map.keys())
        for p_tok in parameters:
            if p_tok.startswith("g_"):
                for pn in pole_names:
                    prefix_g = f"g_{pn}_"
                    if p_tok.startswith(prefix_g):
                        declared_chs.add(p_tok[len(prefix_g):])
        if declared_chs:
            km_channels = [ch for ch in all_channels if ch.name in declared_chs]
            if not km_channels:
                raise ValueError(f"No matching K-matrix channels found for declared couplings: {sorted(declared_chs)}")
        else:
            km_channels = all_channels

        global _KM_CPP_CACHE, _KM_CPP_LOCK
        try:
            _KM_CPP_LOCK
        except NameError:
            _KM_CPP_LOCK = _th.Lock()
            _KM_CPP_CACHE = {}

        cache_key = (
            tuple((ch.name, ch.m1, ch.m2, ch.weight) for ch in km_channels),
            tuple(pole_names),
            km_l,
            km_r,
            km_cm,
            phase_var,
            tuple(pole_phase_names) if pole_phase_names else None,
            tuple(sorted(km_ratios.items())),
            tuple((pn, tuple(sorted(m.items()))) for pn, m in sorted(km_pole_ratios.items())),
            km_pvec_order,
            km_pvec_mthr,
            km_pvec_mexp,
            tuple(parameters),
        )
        with _KM_CPP_LOCK:
            cached = _KM_CPP_CACHE.get(cache_key)
            if cached is None:
                km_expr = _sym.build_kmatrix_pvector_expr(
                    channels=km_channels,
                    pole_names=pole_names,
                    angular_momentum=km_l,
                    meson_radius=km_r,
                    use_chew_mandelstam=km_cm,
                    phase_name=phase_var,
                    pole_phase_names=pole_phase_names,
                    channel_coupling_ratios=km_ratios or None,
                    pole_channel_coupling_ratios=km_pole_ratios or None,
                    pvec_poly_order=km_pvec_order,
                    pvec_m_threshold=km_pvec_mthr,
                    pvec_m_expansion=km_pvec_mexp,
                    include_phase_space_prefactor=False,
                )
                cached = _sym.compile_sympy_to_cpp(km_expr, parameters, mass_name="mass")
                _KM_CPP_CACHE[cache_key] = cached
        sym_lines, sym_code = list(cached[0]), cached[1]
        prefix_m = re.match(r'^\s*(?P<prefix>.+?)\s*\*\s*kmatrix_pvector', formula)
        if prefix_m:
            trans_prefix = _translate_subexpr(prefix_m.group("prefix"), system)
            return sym_lines, f"{trans_prefix} * ({sym_code})"
        return sym_lines, sym_code

    # Check if formula requests symbolic dispersive Flatté + BW (e.g. a0(980) + a0(1450))
    disp_bw_m = re.search(
        r'\b(?P<fn>dispersive_flatte_bw(?:_split_kk)?)\s*\(\s*'
        r'(?P<kfl>[A-Za-z0-9_]+)\s*,\s*(?P<mfl>[A-Za-z0-9_]+)\s*,\s*'
        r'(?P<g1>[A-Za-z0-9_]+)\s*,\s*(?P<g2>[A-Za-z0-9_]+)\s*,\s*(?P<g3>[A-Za-z0-9_]+)\s*,\s*'
        r'(?P<kbw>[A-Za-z0-9_]+)\s*,\s*(?P<mbw>[A-Za-z0-9_]+)\s*,\s*(?P<wbw>[A-Za-z0-9_]+)\s*\)',
        formula,
    )
    if disp_bw_m:
        from . import symbolic as _sym

        split_kk = "split_kk" in disp_bw_m.group("fn")
        channels = [
            _sym.ChannelSpec(
                ch.name,
                ch.m1,
                ch.m2,
                disp_bw_m.group("g1") if ch.name == "etapi" else (disp_bw_m.group("g2") if ch.name in ("KK", "kpkm", "k0k0b") else disp_bw_m.group("g3")),
                weight=ch.weight,
            )
            for ch in _sym.a0_980_channels(split_kk=split_kk)
        ]
        expr_fb = _sym.build_flatte_bw_expr(
            channels=channels,
            dispersive=True,
            k_fl_name=disp_bw_m.group("kfl"),
            m_fl_name=disp_bw_m.group("mfl"),
            phase_fl_name="phase_flatte" if "phase_flatte" in parameters else None,
            k_bw_name=disp_bw_m.group("kbw"),
            m_bw_name=disp_bw_m.group("mbw"),
            w_bw_name=disp_bw_m.group("wbw"),
            phase_bw_name="phase_bw" if "phase_bw" in parameters else None,
            include_phase_space_prefactor=False,
        )
        sym_lines, sym_code = _sym.compile_sympy_to_cpp(expr_fb, parameters, mass_name="mass")
        prefix_m = re.match(r'^\s*(?P<prefix>.+?)\s*\*\s*dispersive_flatte_bw', formula)
        if prefix_m:
            trans_prefix = _translate_subexpr(prefix_m.group("prefix"), system)
            return sym_lines, f"{trans_prefix} * ({sym_code})"
        return sym_lines, sym_code

    # Check if formula requests symbolic dispersive (Chew-Mandelstam) Flatté via ampform/sympy
    disp_m = re.search(
        r'\b(?P<fn>dispersive_flatte(?:_split_kk)?)\s*\(\s*'
        r'(?P<k>[A-Za-z0-9_]+)\s*,\s*(?P<m0>[A-Za-z0-9_]+)\s*,\s*'
        r'(?P<g1>[A-Za-z0-9_]+)\s*,\s*(?P<g2>[A-Za-z0-9_]+)\s*,\s*(?P<g3>[A-Za-z0-9_]+)\s*\)',
        formula,
    )
    if disp_m:
        from . import symbolic as _sym

        split_kk = disp_m.group("fn") == "dispersive_flatte_split_kk"
        channels = _sym.a0_980_channels(split_kk=split_kk)
        phase_m = re.search(r'exp\(\s*i\s*\*\s*([A-Za-z0-9_]+)\s*\)', formula)
        phase_var = phase_m.group(1) if phase_m else None
        # Update coupling param names if formula uses custom aliases (e.g. g_s)
        channels = [
            _sym.ChannelSpec(
                ch.name,
                ch.m1,
                ch.m2,
                disp_m.group("g1") if ch.name == "etapi" else (disp_m.group("g2") if ch.name in ("KK", "kpkm", "k0k0b") else disp_m.group("g3")),
                weight=ch.weight,
            )
            for ch in channels
        ]
        disp_expr = _sym.build_dispersive_flatte_expr(
            channels=channels,
            k_name=disp_m.group("k"),
            m0_name=disp_m.group("m0"),
            phase_name=phase_var,
            include_phase_space_prefactor=False,
        )
        sym_lines, sym_code = _sym.compile_sympy_to_cpp(disp_expr, parameters, mass_name="mass")
        prefix_m = re.match(r'^\s*(?P<prefix>.+?)\s*\*\s*dispersive_flatte', formula)
        if prefix_m:
            trans_prefix = _translate_subexpr(prefix_m.group("prefix"), system)
            return sym_lines, f"{trans_prefix} * ({sym_code})"
        return sym_lines, sym_code

    # Check if formula matches legacy symbolic Flatté fraction (skip when function-style flatte(...) or multi-term '+' is used)
    has_func_flatte = bool(re.search(r'\bflatte(?:_etapi)?\s*\(', formula, re.IGNORECASE))
    if not has_func_flatte and (("g_etapi" in formula and "rho" in formula) or ("g_s" in formula and "rho" in formula)) and "+" not in formula.split("rho_etaprimepi")[-1]:
        gs_param = "g_s" if ("g_s" in parameters or "g_s" in formula) else "g_etapi"
        param_lines.extend([
            f"const double g_etapi_sqr = {gs_param} * {gs_param};",
            "const double g_KK_sqr = (g_KK < 0.0) ? (g_etapi_sqr * m2pw::MassDependentFunction::kDefaultFlatteRatioKK) : (g_KK * g_KK);",
            "const double g_etaprimepi_sqr = (g_etaprimepi < 0.0) ? (g_etapi_sqr * m2pw::MassDependentFunction::kDefaultFlatteRatioEtaPrimePi) : (g_etaprimepi * g_etaprimepi);",
            "const double rho_etapi = m2pw::MassDependentFunction::PhaseSpaceFactor(mass, m2pw::MassDependentFunction::kMassEta, m2pw::MassDependentFunction::kMassPi0);",
            "const double rho_KK = m2pw::MassDependentFunction::PhaseSpaceFactor(mass, m2pw::MassDependentFunction::kMassKPlus, m2pw::MassDependentFunction::kMassKPlus);",
            "const double rho_etaprimepi = m2pw::MassDependentFunction::PhaseSpaceFactor(mass, m2pw::MassDependentFunction::kMassEtaPrime, m2pw::MassDependentFunction::kMassPi0);",
            "const double gamma_total = g_etapi_sqr * rho_etapi + g_KK_sqr * rho_KK + g_etaprimepi_sqr * rho_etaprimepi;",
        ])
        mass_param = "Mass" if "Mass" in parameters else ("M0" if "M0" in parameters else "M")
        k_param = "k" if "k" in parameters else "k_fl"
        flatte_str = f"{k_param} / std::complex<double>(({mass_param} * {mass_param}) - s, -gamma_total)"
        phase_m = re.search(r'exp\(\s*i\s*\*\s*([A-Za-z0-9_]+)\s*\)', formula)
        if phase_m:
            phase_var = phase_m.group(1)
            flatte_str = f"({flatte_str} * std::polar(1.0, {phase_var}))"
        prefix_m = re.match(r'^\s*(?P<prefix>.+?)\s*\*\s*(?:\(\s*)?[A-Za-z0-9_]+\s*/\s*\(', formula)
        if prefix_m:
            trans_prefix = _translate_subexpr(prefix_m.group("prefix"), system)
            return param_lines, f"{trans_prefix} * ({flatte_str})"
        return param_lines, flatte_str

    return param_lines, _translate_subexpr(formula, system)


_resolve_gaussian_constraint_param = resolve_gaussian_constraint_param
_get_two_bw_wave_name = get_two_bw_wave_name


def _append_gaussian_constraints(
    lines: List[str],
    res: Any,
    wave_name: Optional[str] = None,
    res_idx: Optional[int] = None,
    gs_key: str = "g_etapi",
    model: Optional[ModelType] = None,
) -> None:
    """Append checked SetGaussianConstraint C++ calls for a resonance."""
    if not getattr(res, "gaussian_constraints", None):
        return
    for par_key, constr in res.gaussian_constraints.items():
        if isinstance(constr, dict) and "mean" in constr and "sigma" in constr:
            mean_v, sigma_v = constr["mean"], constr["sigma"]
        elif isinstance(constr, (list, tuple)) and len(constr) == 2:
            mean_v, sigma_v = constr[0], constr[1]
        else:
            continue
        resolved_par = resolve_gaussian_constraint_param(
            par_key,
            res.name,
            wave_name=wave_name,
            res_idx=res_idx,
            gs_key=gs_key,
            model=model,
        )
        lines.append(
            f'    if (!paramManager.SetGaussianConstraint("{resolved_par}", {mean_v}, {sigma_v})) {{ '
            f'throw std::runtime_error("Failed to apply Gaussian constraint for parameter: {resolved_par}"); }}'
        )


def generate_root_macro(config: FitConfig, output_macro_path: Path) -> Path:
    """
    Generate a self-contained, robust C++ ROOT macro that initializes and runs
    MassDependentFitter according to the FitConfig specifications.
    """
    output_macro_path = Path(output_macro_path).resolve()
    output_macro_path.parent.mkdir(parents=True, exist_ok=True)

    mass_bins = config.get_mass_bins(config.dataset.t_bin)
    n_bins = len(mass_bins)
    mass_bins_str = ", ".join(f"{b:.6f}" for b in mass_bins)

    # Moments config
    inc_L_str = ", ".join(str(L) for L in config.chi2.included_L)

    # Classify waves into mass-dependent and piecewise
    md_waves = [w for w in config.waves if w.type == WaveType.MASS_DEPENDENT]
    mi_waves = [w for w in config.waves if w.type == WaveType.PIECEWISE]

    mi_l_list = [w.l for w in mi_waves]
    mi_l_str = ", ".join(str(l) for l in mi_l_list)

    max_wave_l = max((w.l for w in config.waves), default=2)

    # Determine project directory and brufit path
    repo_root = os.environ.get("MOMS2AMPS", str(Path(__file__).resolve().parent.parent.parent))
    brufit_path = resolve_brufit(config)

    # Explicit formula functions at file scope to avoid Cling lambda-mangler issues
    formula_functions: List[str] = []
    formula_registrations: List[str] = []

    for w in md_waves:
        if not w.formula:
            continue
        form_esc = w.formula.replace('"', '\\"')
        param_lines, expr = translate_formula_to_cpp(w.formula, w.parameters, config.system)
        param_code = "\n    ".join(param_lines)

        if w.model in (ModelType.TWO_BREIT_WIGNER, ModelType.BARRIER_TWO_BREIT_WIGNER, ModelType.FLATTE_BREIT_WIGNER) or (
            w.formula and "kmatrix_pvector" in w.formula and len(w.resonances) > 1
        ):
            wave_name = _get_two_bw_wave_name(w)
            safe_name = f"{w.l}_{wave_name.replace('-', '_')}"
            func_name = f"eval_formula_{safe_name}"

            formula_functions.extend([
                f"// Explicit formula for L={w.l} {wave_name}: {w.formula}",
                f"std::complex<double> {func_name}(double mass, const std::vector<double>& p) {{",
                f"    {param_code}",
                f"    return {expr};",
                "}",
                "",
            ])
            formula_registrations.extend([
                f'    // Explicit formula configured for L={w.l} {wave_name}: {w.formula}',
                f'    fitter.SetWaveCustomFormula({w.l}, "{wave_name}", {func_name}, "{form_esc}", '
                f'{config.system.phase_space_masses()[0]:.7g}, {config.system.phase_space_masses()[1]:.7g});',
            ])
        else:
            target_res = w.resonances if w.resonances else [None]
            for res in target_res:
                r_name = res.name if res else f"wave_{w.l}"
                safe_name = f"{w.l}_{r_name.replace('-', '_')}"
                func_name = f"eval_formula_{safe_name}"

                formula_functions.extend([
                    f"// Explicit formula for L={w.l} {r_name}: {w.formula}",
                    f"std::complex<double> {func_name}(double mass, const std::vector<double>& p) {{",
                    f"    {param_code}",
                    f"    return {expr};",
                    "}",
                    "",
                ])
                formula_registrations.extend([
                    f'    // Explicit formula configured for L={w.l} {r_name}: {w.formula}',
                    f'    fitter.SetWaveCustomFormula({w.l}, "{r_name}", {func_name}, "{form_esc}", '
                    f'{config.system.phase_space_masses()[0]:.7g}, {config.system.phase_space_masses()[1]:.7g});',
                ])

    lines: List[str] = [
        "// Auto-generated ROOT driver macro by Moments2Amplitudes",
        f"// Project: {config.project.name}",
        "#include <iostream>",
        "#include <stdexcept>",
        "#include <vector>",
        "#include <map>",
        "#include <TString.h>",
        "#include <TSystem.h>",
        "#include <TFile.h>",
        "#include <TTree.h>",
        "#include <TStopwatch.h>",
        "",
        '#include "Setup.h"',
        '#include "ConfigureAmpsNoValues.C"',
        '#include "MomentHelper.h"',
        '#include "MassDependentMoments.h"',
        '#include "MassDependentFitter.h"',
        "",
        "using namespace m2pw;",
        "using namespace std;",
        "",
        "void EnsureLoaded() {",
        '    if (TClass::GetClass("m2pw::MassDependentFitter")) return;',
        f'    gSystem->Setenv("MOMS2AMPS", "{repo_root}");',
        f'    gSystem->Setenv("BRUFIT", "{brufit_path}");',
        f'    TString loadScript = Form("{repo_root}/macros/Load.C");',
        '    if (gSystem->AccessPathName(loadScript) == 0) {',
        '        gROOT->ProcessLine(Form(".x %s", loadScript.Data()));',
        "    }",
        "}",
        "",
    ]

    lines.extend(formula_functions)

    if getattr(config.chi2, "no_use", None) is not None:
        no_use_items = config.chi2.no_use
    elif 3 in config.chi2.included_L:
        no_use_items = []
    else:
        no_use_items = ["H_3"]
    no_use_str = ", ".join(f'"{x}"' for x in no_use_items)

    lines.extend([
        "void RunWorker(const char* mode = \"single\", int seed = 1, int mcmcStart = 0, int mcmcEnd = -1, const char* outDir = \".\", const char* bestParamsFile = \"\", int mcmcStride = 1) {",
        "    EnsureLoaded();",
        "    TStopwatch timer;",
        "    timer.Start();",
        "",
        "    // Setup mass bins",
        f"    const std::vector<double> massBins = {{{mass_bins_str}}};",
        f"    const double lMax = {config.chi2.max_l};",
        "    const double noise = 0.0;",
        f"    const std::vector<TString> noUse = {{{no_use_str}}};",
        "",
        "    // Setup MassDependentMoments",
        f'    const TString momentsDir = "{config.dataset.get_moments_dir()}";',
        f'    const TString resultsFile = "{config.dataset.results_filename}";',
        f'    const TString binPrefix = "{config.dataset.bin_prefix}";',
        f'    const TString varBinPrefix = "{config.dataset.resolve_var_bin_prefix()}";',
        f'    const TString mcmcTreeName = "{config.dataset.mcmc_tree_name}";',
        f'    const TString yieldBranch = "{config.dataset.yield_branch}";',
        f'    const TString chainWeightBranch = "{config.dataset.chain_weight_branch}";',
        "",
        "    std::cout << \"[Worker] Loading dataset moments across \" << massBins.size() << \" mass bins...\" << std::endl;",
        "    MassDependentMoments moms(massBins, momentsDir, resultsFile, binPrefix, varBinPrefix, mcmcTreeName, yieldBranch, chainWeightBranch);",
        "",
        "    // Configure mass-dependent models and moments selection",
        "    MassDependentFitter::MassDependenceConfig massDepConfig;",
        "    massDepConfig.massDependentWaves.clear();",
        f"    massDepConfig.massIndependentL = {{{mi_l_str}}};",
    ])

    # Mass-dependent wave models
    for w in md_waves:
        if w.model == ModelType.CUSTOM:
            m_type = "MassDependentFitter::MassDependenceConfig::ModelType::CustomFormula"
        elif w.model in (ModelType.TWO_BREIT_WIGNER, ModelType.BARRIER_TWO_BREIT_WIGNER):
            if w.model == ModelType.BARRIER_TWO_BREIT_WIGNER:
                m_type = "MassDependentFitter::MassDependenceConfig::ModelType::TwoBarrierBreitWignerPlusPolynomial"
            else:
                m_type = "MassDependentFitter::MassDependenceConfig::ModelType::TwoBreitWignerPlusPolynomial"
        elif w.model == ModelType.FLATTE_BREIT_WIGNER:
            m_type = "MassDependentFitter::MassDependenceConfig::ModelType::FlatteBreitWignerPlusPolynomial"
        elif w.model == ModelType.FLATTE:
            m_type = "MassDependentFitter::MassDependenceConfig::ModelType::FlattePlusPolynomial"
        elif w.model == ModelType.POLYNOMIAL:
            m_type = "MassDependentFitter::MassDependenceConfig::ModelType::Polynomial"
        elif w.model == ModelType.BARRIER_BREIT_WIGNER:
            m_type = "MassDependentFitter::MassDependenceConfig::ModelType::BarrierBreitWignerPlusPolynomial"
        else:
            m_type = "MassDependentFitter::MassDependenceConfig::ModelType::BreitWignerPlusPolynomial"

        form_str = (w.formula or "").replace('"', '\\"')
        param_list_str = ", ".join(f'"{p}"' for p in w.parameters) if w.parameters else ""

        if w.model in (ModelType.TWO_BREIT_WIGNER, ModelType.BARRIER_TWO_BREIT_WIGNER, ModelType.FLATTE_BREIT_WIGNER) or (
            w.formula and "kmatrix_pvector" in w.formula and len(w.resonances) > 1
        ):
            wave_name = _get_two_bw_wave_name(w)
            lines.append(f'    massDepConfig.massDependentWaves[{w.l}].push_back({{"{wave_name}", {m_type}, {w.poly_order}, "{form_str}", {{{param_list_str}}}}});')
            if getattr(getattr(w, "non_resonances", None), "compass_bkg", None) and w.non_resonances.compass_bkg.enabled:
                lines.append(f'    massDepConfig.massDependentWaves[{w.l}].back().hasCompassBkg = true;')
        else:
            target_res = w.resonances if w.resonances else [None]
            for res in target_res:
                r_name = res.name if res else f"wave_{w.l}"
                lines.append(f'    massDepConfig.massDependentWaves[{w.l}].push_back({{"{r_name}", {m_type}, {w.poly_order}, "{form_str}", {{{param_list_str}}}}});')
                if getattr(getattr(w, "non_resonances", None), "compass_bkg", None) and w.non_resonances.compass_bkg.enabled:
                    lines.append(f'    massDepConfig.massDependentWaves[{w.l}].back().hasCompassBkg = true;')

    # Moments selection
    lines.extend([
        "",
        "    MassDependentFitter::MomentsConfig momentsConfig;",
        f"    momentsConfig.includeAll = {str(config.chi2.include_all).lower()};",
        f"    momentsConfig.includedL = {{{inc_L_str}}};",
        "",
        "    // Create fitter instance with configured partial wave setup",
        f"    auto& fitSetup = ConfigureAmpsNoValues({max_wave_l}, {max_wave_l}, 2);",
        "    MassDependentFitter fitter(fitSetup, massBins, lMax, noise, noUse, massDepConfig, momentsConfig);",
        f"    fitter.SetUseCovarianceMatrix({str(config.dataset.use_covariance).lower()});",
        f"    fitter.SetMinimizerPrintLevel({config.minimizer.print_level});",
        f"    fitter.SetMaxFunctionCalls({config.minimizer.max_calls});",
        f"    fitter.SetMaxIterations({config.minimizer.max_iterations});",
        f"    fitter.SetMinimizerTolerance({config.minimizer.tolerance});",
        f"    fitter.SetMinimizerStrategy({config.minimizer.strategy});",
        f"    fitter.SetRejectBoundaryLimits({str(getattr(config.minimizer, 'reject_at_limit', True)).lower()});",
        f"    fitter.SetBoundaryLimitTolerance({getattr(config.minimizer, 'limit_tolerance', 1e-5)});",
        "    fitter.SetEquationValues(moms);",
    ])

    # Assign explicit formulas to wave models
    lines.extend(formula_registrations)

    lines.extend([
        "",
        "    // Initialize ParameterManager",
        "    MassDependentFitter::ParameterManager paramManager(fitter);",
    ])

    # Wave initialization rules for piecewise waves
    for w in mi_waves:
        eff_rel_spread = (
            w.init.magnitude_spread
            if w.init.magnitude_spread is not None
            else (
                w.init.magnitude.spread
                if w.init.magnitude.spread is not None
                else (w.init.spread if w.init.spread is not None else 0.0)
            )
        )
        eff_phase_spread = (
            w.init.phase_spread
            if w.init.phase_spread is not None
            else (
                w.init.phase.spread
                if w.init.phase.spread is not None
                else (min(float(np.pi), w.init.spread * float(np.pi)) if (w.init.spread and w.init.spread > 0) else 0.0)
            )
        )
        if w.init.fixed_zero:
            lines.append(f"    paramManager.SetWaveInitRule({w.l}, MassDependentFitter::WaveInitRule(MassDependentFitter::WaveInitRule::Strategy::FixedZero, 0.0, 0.0, 0.0, true));")
        elif w.init.strategy == InitStrategy.FIXED_VALUE:
            lines.append(f"    paramManager.SetWaveInitRule({w.l}, MassDependentFitter::WaveInitRule(MassDependentFitter::WaveInitRule::Strategy::FixedValue, 0.0, 0.0, {w.init.magnitude.value}, true));")
        else:
            phase_is_fixed = bool(w.init.phase.is_fixed or w.phase_fixed)
            if w.init.phase.strategy == InitStrategy.RANDOM and not phase_is_fixed:
                lines.append(
                    f"    paramManager.SetWaveInitRule({w.l}, MassDependentFitter::WaveInitRule("
                    f"MassDependentFitter::WaveInitRule::Strategy::RandomFullPhase, "
                    f"{w.init.magnitude.min_val}, {w.init.magnitude.max_val}, 0.0, false, "
                    f"{w.init.phase.min_val}, {w.init.phase.max_val}, "
                    f"{eff_rel_spread}, {w.init.abs_floor}, {eff_phase_spread}));"
                )
            else:
                lines.append(
                    f"    paramManager.SetWaveInitRule({w.l}, MassDependentFitter::WaveInitRule("
                    f"MassDependentFitter::WaveInitRule::Strategy::RandomPositiveMagnitudeZeroPhase, "
                    f"{w.init.magnitude.min_val}, {w.init.magnitude.max_val}, {w.init.phase.value}, false, "
                    f"{w.init.phase.min_val}, {w.init.phase.max_val}, "
                    f"{eff_rel_spread}, {w.init.abs_floor}, {0.0 if phase_is_fixed else eff_phase_spread}));"
                )

    # Add piecewise parameters
    mi_from_file = [w for w in mi_waves if w.init.strategy == InitStrategy.FROM_FILE and w.init.file_path]
    mi_random = [w for w in mi_waves if not (w.init.strategy == InitStrategy.FROM_FILE and w.init.file_path)]

    for w in mi_from_file:
        init_file = resolve_init_file_for_tbin(w.init.file_path, config.dataset.t_bin, repo_root)
        lines.append(f'    paramManager.AddMassIndependentParameter({{{w.l}}}, "{init_file}", seed);')

    if mi_random:
        rand_l_str = ", ".join(str(w.l) for w in mi_random)
        lines.append(f"    paramManager.AddMassIndependentParameter({{{rand_l_str}}}, seed);")

    # Fix phase for piecewise waves only when explicitly requested; never apply Minuit box limits
    # to periodic piecewise phases so minimization has no artificial hard walls in chi2 space.
    for w in mi_waves:
        if w.init.phase.is_fixed or w.phase_fixed:
            val = w.init.phase.value if w.init.phase.is_fixed else (w.phase if w.phase is not None else 0.0)
            lines.extend([
                f"    // Fixed phase for piecewise wave L={w.l}",
                "    for (const double mb : massBins) {",
                f"        for (int m = -{w.l}; m <= {w.l}; ++m) {{",
                f'            TString aPhaseName = Form("MI_%1.6f_aphi_{w.l}_%d", mb, m);',
                f'            TString bPhaseName = Form("MI_%1.6f_bphi_{w.l}_%d", mb, m);',
                "            if (paramManager.HasParameter(aPhaseName)) {",
                f"                paramManager.SetParameterInitialValue(aPhaseName, {val});",
                "                paramManager.FixParameter(aPhaseName);",
                "            }",
                "            if (paramManager.HasParameter(bPhaseName)) {",
                f"                paramManager.SetParameterInitialValue(bPhaseName, {val});",
                "                paramManager.FixParameter(bPhaseName);",
                "            }",
                "        }",
                "    }",
            ])

    # Add mass-dependent parameters
    for w in md_waves:
        eff_c_spread = (
            w.init.coupling_spread
            if w.init.coupling_spread is not None
            else (
                w.init.coupling.spread
                if w.init.coupling.spread is not None
                else (w.init.spread if w.init.spread is not None else 0.0)
            )
        )
        eff_p_spread = (
            w.init.phase_spread
            if w.init.phase_spread is not None
            else (
                w.init.phase.spread
                if w.init.phase.spread is not None
                else (min(float(np.pi), w.init.spread * float(np.pi)) if (w.init.spread and w.init.spread > 0) else 0.0)
            )
        )
        rand_loaded_couplings = (
            w.init.strategy == InitStrategy.FROM_FILE and w.init.coupling.strategy == InitStrategy.RANDOM
        )
        rand_md_phases = (w.init.phase.strategy == InitStrategy.RANDOM)
        lines.extend([
            f"    MassDependentFitter::MDInitRule mdRule_{w.l};",
            f"    mdRule_{w.l}.couplingMin = {w.init.coupling.min_val};",
            f"    mdRule_{w.l}.couplingMax = {w.init.coupling.max_val};",
            f"    mdRule_{w.l}.polyScale = {w.init.poly_scale};",
            f"    mdRule_{w.l}.polyGrowth = {w.init.poly_growth};",
            f"    mdRule_{w.l}.fileRelSpread = {eff_c_spread};",
            f"    mdRule_{w.l}.fileCouplingFloor = {w.init.coupling_floor};",
            f"    mdRule_{w.l}.filePhaseSpread = {eff_p_spread};",
            f"    mdRule_{w.l}.randomizeLoadedCouplings = {str(rand_loaded_couplings).lower()};",
            f"    mdRule_{w.l}.randomizeFloatingPhases = {str(rand_md_phases).lower()};",
            f"    paramManager.SetMDInitRule({w.l}, mdRule_{w.l});",
        ])
        if w.init.strategy == InitStrategy.FROM_FILE and w.init.file_path:
            init_file = resolve_init_file_for_tbin(w.init.file_path, config.dataset.t_bin, repo_root)
            lines.append(f'    paramManager.AddMassDependentParameter({{{w.l}}}, "{init_file}", {w.init.option}, seed);')
        else:
            lines.append(f"    paramManager.AddMassDependentParameter({{{w.l}}}, seed, {w.init.option});")

        is_from_file = bool(w.init.strategy == InitStrategy.FROM_FILE and w.init.file_path)

        # Set COMPASS nonresonant background parameter defaults/limits/fixes (independent per amplitude)
        if getattr(getattr(w, "non_resonances", None), "compass_bkg", None) and w.non_resonances.compass_bkg.enabled:
            bkg = w.non_resonances.compass_bkg
            if w.model in (ModelType.TWO_BREIT_WIGNER, ModelType.BARRIER_TWO_BREIT_WIGNER, ModelType.FLATTE_BREIT_WIGNER) or (
            w.formula and "kmatrix_pvector" in w.formula and len(w.resonances) > 1
        ):
                bkg_wave_names = [_get_two_bw_wave_name(w)]
            else:
                bkg_wave_names = [res.name for res in w.resonances] if w.resonances else [f"wave_{w.l}"]
            for bkg_wname in bkg_wave_names:
                lines.append(f'    for (const TString& pName : paramManager.GetParameterNames()) {{')
                lines.append(f'        if (!pName.BeginsWith("MD_") || !pName.Contains("_{bkg_wname}_bkg_")) continue;')
                for suffix, val, fixed, limits in [
                    ("re", bkg.re, bkg.re_fixed, bkg.re_limits),
                    ("im", bkg.im, bkg.im_fixed, bkg.im_limits),
                    ("b", bkg.b, bkg.b_fixed, bkg.b_limits),
                    ("c0", bkg.c0, bkg.c0_fixed, bkg.c0_limits),
                ]:
                    lines.append(f'        if (pName.EndsWith("_bkg_{suffix}")) {{')
                    if val is not None:
                        if is_from_file:
                            lines.append(f'            if (!paramManager.WasLoadedFromFile(pName)) paramManager.SetParameterInitialValue(pName, {val});')
                        else:
                            lines.append(f'            paramManager.SetParameterInitialValue(pName, {val});')
                    if fixed:
                        lines.append(f'            paramManager.FixParameter(pName);')
                    elif limits and len(limits) == 2:
                        lines.append(f'            paramManager.SetParameterLimits(pName, {limits[0]}, {limits[1]});')
                    lines.append('        }')
                lines.append('    }')

        # Set resonance parameters defaults/limits/fixes
        if w.model in (ModelType.TWO_BREIT_WIGNER, ModelType.BARRIER_TWO_BREIT_WIGNER) and len(w.resonances) >= 2:
            res1 = w.resonances[0]
            res2 = w.resonances[1]
            wave_name = _get_two_bw_wave_name(w)

            # Resonance 1 (e.g. a2_1320)
            res1_mass_name = f"MD_shared_{wave_name}_Mass1"
            res1_width_name = f"MD_shared_{wave_name}_Width1"
            if is_from_file:
                lines.append(f'    if (!paramManager.WasLoadedFromFile("{res1_mass_name}")) paramManager.SetParameterInitialValue("{res1_mass_name}", {res1.mass});')
                lines.append(f'    if (!paramManager.WasLoadedFromFile("{res1_width_name}")) paramManager.SetParameterInitialValue("{res1_width_name}", {res1.width});')
            else:
                lines.append(f'    paramManager.SetParameterInitialValue("{res1_mass_name}", {res1.mass});')
                lines.append(f'    paramManager.SetParameterInitialValue("{res1_width_name}", {res1.width});')
            if res1.mass_fixed:
                lines.append(f'    paramManager.FixParameter("{res1_mass_name}");')
            elif res1.mass_limits and len(res1.mass_limits) == 2:
                lines.append(f'    paramManager.SetParameterLimits("{res1_mass_name}", {res1.mass_limits[0]}, {res1.mass_limits[1]});')

            if res1.width_fixed:
                lines.append(f'    paramManager.FixParameter("{res1_width_name}");')
            elif res1.width_limits and len(res1.width_limits) == 2:
                lines.append(f'    paramManager.SetParameterLimits("{res1_width_name}", {res1.width_limits[0]}, {res1.width_limits[1]});')

            _append_gaussian_constraints(lines, res1, wave_name=wave_name, res_idx=1, model=w.model)

            # Resonance 2 (e.g. a2_1700)
            res2_mass_name = f"MD_shared_{wave_name}_Mass2"
            res2_width_name = f"MD_shared_{wave_name}_Width2"
            if is_from_file:
                lines.append(f'    if (!paramManager.WasLoadedFromFile("{res2_mass_name}")) paramManager.SetParameterInitialValue("{res2_mass_name}", {res2.mass});')
                lines.append(f'    if (!paramManager.WasLoadedFromFile("{res2_width_name}")) paramManager.SetParameterInitialValue("{res2_width_name}", {res2.width});')
            else:
                lines.append(f'    paramManager.SetParameterInitialValue("{res2_mass_name}", {res2.mass});')
                lines.append(f'    paramManager.SetParameterInitialValue("{res2_width_name}", {res2.width});')
            if res2.mass_fixed:
                lines.append(f'    paramManager.FixParameter("{res2_mass_name}");')
            elif res2.mass_limits and len(res2.mass_limits) == 2:
                lines.append(f'    paramManager.SetParameterLimits("{res2_mass_name}", {res2.mass_limits[0]}, {res2.mass_limits[1]});')

            if res2.width_fixed:
                lines.append(f'    paramManager.FixParameter("{res2_width_name}");')
            elif res2.width_limits and len(res2.width_limits) == 2:
                lines.append(f'    paramManager.SetParameterLimits("{res2_width_name}", {res2.width_limits[0]}, {res2.width_limits[1]});')

            _append_gaussian_constraints(lines, res2, wave_name=wave_name, res_idx=2, model=w.model)

            # Phase handling for TwoBreitWigner:
            # Resonance 1 has globalphase1 (typically fixed to 0 as phase reference).
            # Resonance 2 has globalphase2 (relative phase floating).
            for res_idx, res_obj in enumerate([res1, res2], start=1):
                p_suffix = f"globalphase{res_idx}"
                res_shared_opt = 2
                if res_obj.shared_phase is not None:
                    if isinstance(res_obj.shared_phase, bool):
                        res_shared_opt = 2 if res_obj.shared_phase else 0
                    elif isinstance(res_obj.shared_phase, str):
                        s = res_obj.shared_phase.strip().lower()
                        if s in ("true", "1", "yes", "reflectivity", "by_reflectivity", "per_reflectivity"):
                            res_shared_opt = 2
                        elif s in ("l", "by_l", "same_l", "same-l"):
                            res_shared_opt = 1
                        else:
                            res_shared_opt = 0
                    elif isinstance(res_obj.shared_phase, (int, float)):
                        res_shared_opt = int(res_obj.shared_phase)
                elif w.init.option > 0:
                    res_shared_opt = w.init.option

                pnames_list: List[str] = []
                if res_shared_opt == 2:
                    pnames_list.extend([
                        f'"MD_shareda_{wave_name}_{p_suffix}"',
                        f'"MD_sharedb_{wave_name}_{p_suffix}"',
                        f'"MD_shareda_{res_obj.name}_{p_suffix}"',
                        f'"MD_sharedb_{res_obj.name}_{p_suffix}"',
                    ])
                    # If this is resonance 2 (relative phase) and legacy single globalphase exists:
                    if res_idx == 2:
                        pnames_list.extend([
                            f'"MD_shareda_{wave_name}_globalphase"',
                            f'"MD_sharedb_{wave_name}_globalphase"',
                        ])
                elif res_shared_opt == 1:
                    pnames_list.extend([
                        f'"MD_{wave_name}_{p_suffix}"',
                        f'"MD_{res_obj.name}_{p_suffix}"',
                    ])
                    if res_idx == 2:
                        pnames_list.extend([
                            f'"MD_{wave_name}_globalphase"',
                        ])
                pnames_list.extend([
                    f'"MD_{res_obj.name}_phase"',
                    f'"MD_{res_obj.name}_{p_suffix}"',
                ])
                cand_pnames_str = ",\n        ".join(pnames_list)

                if res_obj.phase_fixed:
                    fix_val = res_obj.fixed_phase if res_obj.fixed_phase is not None else (res_obj.phase if res_obj.phase is not None else 0.0)
                    lines.extend([
                        f'    // Fixed phase for {wave_name} {p_suffix} ({res_obj.name}, fixed to {fix_val})',
                        f'    for (const char* pName : {{',
                        f'        {cand_pnames_str}',
                        f'    }}) {{',
                        f'        if (paramManager.HasParameter(pName)) {{',
                        f'            paramManager.SetParameterInitialValue(pName, {fix_val});',
                        f'            paramManager.FixParameter(pName);',
                        f'        }}',
                        f'    }}',
                    ])
                elif res_obj.phase is not None and not rand_md_phases:
                    init_val = res_obj.phase
                    guard = " && !paramManager.WasLoadedFromFile(pName)" if is_from_file else ""
                    lines.extend([
                        f'    // Initial phase for {wave_name} {p_suffix} ({res_obj.name})',
                        f'    for (const char* pName : {{',
                        f'        {cand_pnames_str}',
                        f'    }}) {{',
                        f'        if (paramManager.HasParameter(pName){guard}) {{',
                        f'            paramManager.SetParameterInitialValue(pName, {init_val});',
                        f'        }}',
                        f'    }}',
                    ])

                if res_obj.phase_limits and len(res_obj.phase_limits) == 2 and not res_obj.phase_fixed:
                    lines.extend([
                        f'    // Set phase limits for {wave_name} {p_suffix} ({res_obj.name})',
                        f'    for (const char* pName : {{',
                        f'        {cand_pnames_str}',
                        f'    }}) {{',
                        f'        if (paramManager.HasParameter(pName)) {{',
                        f'            paramManager.SetParameterLimits(pName, {res_obj.phase_limits[0]}, {res_obj.phase_limits[1]});',
                        f'        }}',
                        f'    }}',
                    ])

            # Fixed zero coupling (k1, k2) for TwoBreitWigner
            if w.init.fixed_zero or res1.fixed_zero:
                lines.extend([
                    f'    // Fixed zero coupling for {wave_name} resonance 1 ({res1.name})',
                    f'    for (int m = -{w.l}; m <= {w.l}; ++m) {{',
                    f'        for (const char* prefix : {{"a", "b"}}) {{',
                    f'            TString k1Name = Form("MD_%s_%d_%d_{wave_name}_k1", prefix, {w.l}, m);',
                    f'            if (paramManager.HasParameter(k1Name)) {{',
                    f'                paramManager.SetParameterInitialValue(k1Name, 0.0);',
                    f'                paramManager.FixParameter(k1Name);',
                    f'            }}',
                    f'        }}',
                    f'    }}',
                ])
            if w.init.fixed_zero or res2.fixed_zero:
                lines.extend([
                    f'    // Fixed zero coupling for {wave_name} resonance 2 ({res2.name})',
                    f'    for (int m = -{w.l}; m <= {w.l}; ++m) {{',
                    f'        for (const char* prefix : {{"a", "b"}}) {{',
                    f'            TString k2Name = Form("MD_%s_%d_%d_{wave_name}_k2", prefix, {w.l}, m);',
                    f'            if (paramManager.HasParameter(k2Name)) {{',
                    f'                paramManager.SetParameterInitialValue(k2Name, 0.0);',
                    f'                paramManager.FixParameter(k2Name);',
                    f'            }}',
                    f'        }}',
                    f'    }}',
                ])
        elif w.model == ModelType.FLATTE_BREIT_WIGNER and len(w.resonances) >= 2:
            res_fl = w.resonances[0]
            res_bw = w.resonances[1]
            wave_name = _get_two_bw_wave_name(w)

            def _emit_flatte_bw_shared(param_suffix: str, val: Optional[float], fixed: bool, limits: Optional[List[float]]) -> None:
                pname = f"MD_shared_{wave_name}_{param_suffix}"
                if val is not None:
                    if is_from_file:
                        lines.append(f'    if (!paramManager.WasLoadedFromFile("{pname}")) paramManager.SetParameterInitialValue("{pname}", {val});')
                    else:
                        lines.append(f'    paramManager.SetParameterInitialValue("{pname}", {val});')
                if fixed:
                    lines.append(f'    paramManager.FixParameter("{pname}");')
                elif limits and len(limits) == 2:
                    lines.append(f'    paramManager.SetParameterLimits("{pname}", {limits[0]}, {limits[1]});')

            # Flatté component (resonance 1)
            gs_key = "g_s" if (w.parameters and "g_s" in w.parameters and "g_etapi" not in w.parameters) else "g_etapi"
            _emit_flatte_bw_shared("MassFlatte", res_fl.mass, res_fl.mass_fixed, res_fl.mass_limits)
            _emit_flatte_bw_shared(
                gs_key,
                res_fl.g_etapi if res_fl.g_etapi is not None else res_fl.g_s,
                res_fl.g_etapi_fixed or res_fl.g_s_fixed,
                res_fl.g_etapi_limits if res_fl.g_etapi_limits is not None else res_fl.g_s_limits,
            )
            _emit_flatte_bw_shared("g_KK", res_fl.g_KK, res_fl.g_KK_fixed, res_fl.g_KK_limits)
            _emit_flatte_bw_shared("g_etaprimepi", res_fl.g_etaprimepi, res_fl.g_etaprimepi_fixed, res_fl.g_etaprimepi_limits)
            _append_gaussian_constraints(lines, res_fl, wave_name=wave_name, res_idx=1, gs_key=gs_key, model=w.model)

            # Breit-Wigner component (resonance 2)
            bw_width = res_bw.width if res_bw.width is not None else 0.258
            _emit_flatte_bw_shared("MassBW", res_bw.mass, res_bw.mass_fixed, res_bw.mass_limits)
            _emit_flatte_bw_shared("WidthBW", bw_width, res_bw.width_fixed, res_bw.width_limits)
            _append_gaussian_constraints(lines, res_bw, wave_name=wave_name, res_idx=2, gs_key=gs_key, model=w.model)

            # Component phases: globalphase_flatte and globalphase_bw
            for comp_suffix, res_obj in [("globalphase_flatte", res_fl), ("globalphase_bw", res_bw)]:
                res_shared_opt = 2
                if res_obj.shared_phase is not None:
                    if isinstance(res_obj.shared_phase, bool):
                        res_shared_opt = 2 if res_obj.shared_phase else 0
                    elif isinstance(res_obj.shared_phase, str):
                        s = res_obj.shared_phase.strip().lower()
                        if s in ("true", "1", "yes", "reflectivity", "by_reflectivity", "per_reflectivity"):
                            res_shared_opt = 2
                        elif s in ("l", "by_l", "same_l", "same-l"):
                            res_shared_opt = 1
                        else:
                            res_shared_opt = 0
                    elif isinstance(res_obj.shared_phase, (int, float)):
                        res_shared_opt = int(res_obj.shared_phase)
                elif w.init.option > 0:
                    res_shared_opt = w.init.option

                pnames_list: List[str] = []
                if res_shared_opt == 2:
                    pnames_list.extend([
                        f'"MD_shareda_{wave_name}_{comp_suffix}"',
                        f'"MD_sharedb_{wave_name}_{comp_suffix}"',
                    ])
                elif res_shared_opt == 1:
                    pnames_list.append(f'"MD_{wave_name}_{comp_suffix}"')
                pnames_list.append(f'"MD_{res_obj.name}_{comp_suffix}"')
                cand_pnames_str = ",\n        ".join(pnames_list)

                if res_obj.phase_fixed:
                    fix_val = res_obj.fixed_phase if res_obj.fixed_phase is not None else (res_obj.phase if res_obj.phase is not None else 0.0)
                    lines.extend([
                        f'    // Fixed phase for {wave_name} {comp_suffix} ({res_obj.name}, fixed to {fix_val})',
                        f'    for (const char* pName : {{',
                        f'        {cand_pnames_str}',
                        f'    }}) {{',
                        f'        if (paramManager.HasParameter(pName)) {{',
                        f'            paramManager.SetParameterInitialValue(pName, {fix_val});',
                        f'            paramManager.FixParameter(pName);',
                        f'        }}',
                        f'    }}',
                    ])
                elif res_obj.phase is not None and not rand_md_phases:
                    init_val = res_obj.phase
                    guard = " && !paramManager.WasLoadedFromFile(pName)" if is_from_file else ""
                    lines.extend([
                        f'    // Initial phase for {wave_name} {comp_suffix} ({res_obj.name})',
                        f'    for (const char* pName : {{',
                        f'        {cand_pnames_str}',
                        f'    }}) {{',
                        f'        if (paramManager.HasParameter(pName){guard}) {{',
                        f'            paramManager.SetParameterInitialValue(pName, {init_val});',
                        f'        }}',
                        f'    }}',
                    ])

                if res_obj.phase_limits and len(res_obj.phase_limits) == 2 and not res_obj.phase_fixed:
                    lines.extend([
                        f'    // Set phase limits for {wave_name} {comp_suffix} ({res_obj.name})',
                        f'    for (const char* pName : {{',
                        f'        {cand_pnames_str}',
                        f'    }}) {{',
                        f'        if (paramManager.HasParameter(pName)) {{',
                        f'            paramManager.SetParameterLimits(pName, {res_obj.phase_limits[0]}, {res_obj.phase_limits[1]});',
                        f'        }}',
                        f'    }}',
                    ])

            if w.init.fixed_zero or res_fl.fixed_zero:
                lines.extend([
                    f'    // Fixed zero coupling for {wave_name} Flatté component ({res_fl.name})',
                    f'    for (int m = -{w.l}; m <= {w.l}; ++m) {{',
                    f'        for (const char* prefix : {{"a", "b"}}) {{',
                    f'            TString kFlName = Form("MD_%s_%d_%d_{wave_name}_k_fl", prefix, {w.l}, m);',
                    f'            if (paramManager.HasParameter(kFlName)) {{',
                    f'                paramManager.SetParameterInitialValue(kFlName, 0.0);',
                    f'                paramManager.FixParameter(kFlName);',
                    f'            }}',
                    f'        }}',
                    f'    }}',
                ])
            if w.init.fixed_zero or res_bw.fixed_zero:
                lines.extend([
                    f'    // Fixed zero coupling for {wave_name} BW component ({res_bw.name})',
                    f'    for (int m = -{w.l}; m <= {w.l}; ++m) {{',
                    f'        for (const char* prefix : {{"a", "b"}}) {{',
                    f'            TString kBwName = Form("MD_%s_%d_%d_{wave_name}_k_bw", prefix, {w.l}, m);',
                    f'            if (paramManager.HasParameter(kBwName)) {{',
                    f'                paramManager.SetParameterInitialValue(kBwName, 0.0);',
                    f'                paramManager.FixParameter(kBwName);',
                    f'            }}',
                    f'        }}',
                    f'    }}',
                ])
        elif w.formula and "kmatrix_pvector" in w.formula:
            wave_name = _get_two_bw_wave_name(w) if len(w.resonances) > 1 else (w.resonances[0].name if w.resonances else w.name)
            res_by_name = {r.name: r for r in w.resonances}

            def _find_res_for_pole(pole_name: str):
                if pole_name in res_by_name:
                    return res_by_name[pole_name]
                for r in w.resonances:
                    if pole_name in r.name or r.name in pole_name:
                        return r
                raise ValueError(
                    f"K-matrix pole '{pole_name}' in wave L={w.l} has no matching entry in resonances: "
                    f"{[r.name for r in w.resonances]}. Declare it explicitly in the YAML config."
                )

            lines.append(f'    // K-matrix / P-vector parameter initialization for {wave_name} (from YAML config)')
            lines.append(f'    if (seed > 0) gRandom->SetSeed(static_cast<UInt_t>(seed * 10007 + {w.l} * 31 + 1));')
            for p_name in (w.parameters or []):
                if p_name.startswith("Mass_"):
                    pole = p_name[5:]
                    res_obj = _find_res_for_pole(pole)
                    if res_obj.mass is None:
                        raise ValueError(f"K-matrix pole '{pole}' in wave L={w.l} must specify 'mass' in YAML config.")
                    par = f"MD_shared_{wave_name}_{p_name}"
                    lines.append(f'    if (paramManager.HasParameter("{par}")) {{')
                    lines.append(f'        paramManager.SetParameterInitialValue("{par}", {res_obj.mass});')
                    if res_obj.mass_fixed:
                        lines.append(f'        paramManager.FixParameter("{par}");')
                    elif res_obj.mass_limits and len(res_obj.mass_limits) == 2:
                        lines.append(f'        paramManager.SetParameterLimits("{par}", {res_obj.mass_limits[0]}, {res_obj.mass_limits[1]});')
                    gc_map = getattr(res_obj, "gaussian_constraints", None) or {}
                    if "mass" in gc_map and not res_obj.mass_fixed:
                        constr = gc_map["mass"]
                        if isinstance(constr, dict) and "mean" in constr and "sigma" in constr:
                            gc_mean, gc_sigma = constr["mean"], constr["sigma"]
                        elif isinstance(constr, (list, tuple)) and len(constr) == 2:
                            gc_mean, gc_sigma = constr[0], constr[1]
                        else:
                            raise ValueError(f"Invalid gaussian_constraints['mass'] on resonance '{res_obj.name}': {constr}")
                        lines.append(
                            f'        if (!paramManager.SetGaussianConstraint("{par}", {gc_mean}, {gc_sigma})) {{ '
                            f'throw std::runtime_error("Failed to apply Gaussian constraint for parameter: {par}"); }}'
                        )
                    lines.append('    }')
                elif p_name.startswith("g_"):
                    # Expected pattern: g_<pole>_<channel>
                    ch_suffix = p_name.rsplit("_", 1)[-1]
                    pole = p_name[2 : -(len(ch_suffix) + 1)]
                    res_obj = _find_res_for_pole(pole)
                    ch_map = {
                        "etapi": (res_obj.g_etapi, res_obj.g_etapi_fixed, res_obj.g_etapi_limits),
                        "KK": (res_obj.g_KK, res_obj.g_KK_fixed, res_obj.g_KK_limits),
                        "kpkm": (res_obj.g_KK, res_obj.g_KK_fixed, res_obj.g_KK_limits),
                        "k0k0b": (res_obj.g_KK, res_obj.g_KK_fixed, res_obj.g_KK_limits),
                        "etaprimepi": (res_obj.g_etaprimepi, res_obj.g_etaprimepi_fixed, res_obj.g_etaprimepi_limits),
                    }
                    if ch_suffix not in ch_map:
                        raise ValueError(f"Unknown K-matrix channel '{ch_suffix}' in parameter '{p_name}'.")
                    g_val, g_fixed, g_limits = ch_map[ch_suffix]
                    if g_val is None:
                        raise ValueError(
                            f"K-matrix coupling '{p_name}' in wave L={w.l} must specify 'g_{ch_suffix}' on resonance '{res_obj.name}' in YAML config."
                        )
                    par = f"MD_shared_{wave_name}_{p_name}"
                    lines.append(f'    if (paramManager.HasParameter("{par}")) {{')
                    lines.append(f'        paramManager.SetParameterInitialValue("{par}", {g_val});')
                    if g_fixed:
                        lines.append(f'        paramManager.FixParameter("{par}");')
                    elif g_limits and len(g_limits) == 2:
                        lines.append(f'        paramManager.SetParameterLimits("{par}", {g_limits[0]}, {g_limits[1]});')
                    gc_map = getattr(res_obj, "gaussian_constraints", None) or {}
                    gc_key = f"g_{ch_suffix}"
                    if gc_key in gc_map and not g_fixed:
                        constr = gc_map[gc_key]
                        if isinstance(constr, dict) and "mean" in constr and "sigma" in constr:
                            gc_mean, gc_sigma = constr["mean"], constr["sigma"]
                        elif isinstance(constr, (list, tuple)) and len(constr) == 2:
                            gc_mean, gc_sigma = constr[0], constr[1]
                        else:
                            raise ValueError(f"Invalid gaussian_constraints['{gc_key}'] on resonance '{res_obj.name}': {constr}")
                        lines.append(
                            f'        if (!paramManager.SetGaussianConstraint("{par}", {gc_mean}, {gc_sigma})) {{ '
                            f'throw std::runtime_error("Failed to apply Gaussian constraint for parameter: {par}"); }}'
                        )
                    lines.append('    }')
                elif p_name.startswith("beta_"):
                    if not (w.init and w.init.coupling):
                        raise ValueError(f"K-matrix wave L={w.l} must specify init.coupling bounds for '{p_name}' in YAML config.")
                    cmin = w.init.coupling.min_val
                    cmax = w.init.coupling.max_val
                    lines.extend([
                        f'    for (int m = -{w.l}; m <= {w.l}; ++m) {{',
                        f'        for (const char* prefix : {{"a", "b"}}) {{',
                        f'            TString bName = Form("MD_%s_%d_%d_{wave_name}_{p_name}", prefix, {w.l}, m);',
                        f'            if (paramManager.HasParameter(bName)) {{',
                        f'                paramManager.SetParameterInitialValue(bName, gRandom->Uniform({cmin}, {cmax}));',
                        f'            }}',
                        f'        }}',
                        f'    }}',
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
                        f'    for (int m = -{w.l}; m <= {w.l}; ++m) {{',
                        f'        for (const char* prefix : {{"a", "b"}}) {{',
                        f'            TString pName = Form("MD_%s_%d_%d_{wave_name}_{p_name}", prefix, {w.l}, m);',
                        f'            if (paramManager.HasParameter(pName)) {{',
                        f'                paramManager.SetParameterInitialValue(pName, gRandom->Uniform({-span}, {span}));',
                        f'            }}',
                        f'        }}',
                        f'    }}',
                    ])
                elif p_name == "phase" or p_name.startswith("phase_"):
                    # When shared_phase=true, BuildWaveParametersGeneric maps phase / phase_<pole>
                    # to MD_shared{a,b}_<wave>_globalphase (shared across m in same reflectivity).
                    # Fix the unused local MD_{a,b}_L_m_<wave>_<p_name> slot so Minuit2 has no flat direction.
                    lines.extend([
                        f'    for (int m = -{w.l}; m <= {w.l}; ++m) {{',
                        f'        for (const char* prefix : {{"a", "b"}}) {{',
                        f'            TString phName = Form("MD_%s_%d_%d_{wave_name}_{p_name}", prefix, {w.l}, m);',
                        f'            if (paramManager.HasParameter(phName)) {{',
                        f'                paramManager.SetParameterInitialValue(phName, 0.0);',
                        f'                paramManager.FixParameter(phName);',
                        f'            }}',
                        f'        }}',
                        f'    }}',
                    ])
        else:
            for res in w.resonances:
                if w.model in (ModelType.FLATTE, ModelType.FLATTE_BREIT_WIGNER) or (w.formula and "flatte" in w.formula.lower()):
                    res_mass_name = f"MD_shared_{res.name}_Mass"
                    if is_from_file:
                        lines.append(f'    if (!paramManager.WasLoadedFromFile("{res_mass_name}")) paramManager.SetParameterInitialValue("{res_mass_name}", {res.mass});')
                    else:
                        lines.append(f'    paramManager.SetParameterInitialValue("{res_mass_name}", {res.mass});')
                    if res.mass_fixed:
                        lines.append(f'    paramManager.FixParameter("{res_mass_name}");')
                    elif res.mass_limits and len(res.mass_limits) == 2:
                        lines.append(f'    paramManager.SetParameterLimits("{res_mass_name}", {res.mass_limits[0]}, {res.mass_limits[1]});')

                    # Coupling g_s / g_etapi (no width parameter in Flatté)
                    gs_key = "g_s" if (w.parameters and "g_s" in w.parameters and "g_etapi" not in w.parameters) else "g_etapi"
                    res_gs_name = f"MD_shared_{res.name}_{gs_key}"
                    getapi_val = res.g_etapi if res.g_etapi is not None else res.g_s
                    getapi_fixed = res.g_etapi_fixed or res.g_s_fixed
                    getapi_limits = res.g_etapi_limits if res.g_etapi_limits is not None else res.g_s_limits
                    if getapi_val is not None:
                        if is_from_file:
                            lines.append(f'    if (!paramManager.WasLoadedFromFile("{res_gs_name}")) paramManager.SetParameterInitialValue("{res_gs_name}", {getapi_val});')
                        else:
                            lines.append(f'    paramManager.SetParameterInitialValue("{res_gs_name}", {getapi_val});')
                    if getapi_fixed:
                        lines.append(f'    paramManager.FixParameter("{res_gs_name}");')
                    elif getapi_limits and len(getapi_limits) == 2:
                        lines.append(f'    paramManager.SetParameterLimits("{res_gs_name}", {getapi_limits[0]}, {getapi_limits[1]});')

                    # Coupling g_KK
                    res_gkk_name = f"MD_shared_{res.name}_g_KK"
                    if res.g_KK is not None:
                        if is_from_file:
                            lines.append(f'    if (!paramManager.WasLoadedFromFile("{res_gkk_name}")) paramManager.SetParameterInitialValue("{res_gkk_name}", {res.g_KK});')
                        else:
                            lines.append(f'    paramManager.SetParameterInitialValue("{res_gkk_name}", {res.g_KK});')
                    if res.g_KK_fixed:
                        lines.append(f'    paramManager.FixParameter("{res_gkk_name}");')
                    elif res.g_KK_limits and len(res.g_KK_limits) == 2:
                        lines.append(f'    paramManager.SetParameterLimits("{res_gkk_name}", {res.g_KK_limits[0]}, {res.g_KK_limits[1]});')

                    # Coupling g_etaprimepi
                    res_getaprimepi_name = f"MD_shared_{res.name}_g_etaprimepi"
                    if res.g_etaprimepi is not None:
                        if is_from_file:
                            lines.append(f'    if (!paramManager.WasLoadedFromFile("{res_getaprimepi_name}")) paramManager.SetParameterInitialValue("{res_getaprimepi_name}", {res.g_etaprimepi});')
                        else:
                            lines.append(f'    paramManager.SetParameterInitialValue("{res_getaprimepi_name}", {res.g_etaprimepi});')
                    if res.g_etaprimepi_fixed:
                        lines.append(f'    paramManager.FixParameter("{res_getaprimepi_name}");')
                    elif res.g_etaprimepi_limits and len(res.g_etaprimepi_limits) == 2:
                        lines.append(f'    paramManager.SetParameterLimits("{res_getaprimepi_name}", {res.g_etaprimepi_limits[0]}, {res.g_etaprimepi_limits[1]});')
                else:
                    res_w = res.width if res.width is not None else 0.105
                    res_mass_name = f"MD_shared_{res.name}_Mass"
                    res_width_name = f"MD_shared_{res.name}_Width"
                    if is_from_file:
                        lines.append(f'    if (!paramManager.WasLoadedFromFile("{res_mass_name}")) paramManager.SetParameterInitialValue("{res_mass_name}", {res.mass});')
                        lines.append(f'    if (!paramManager.WasLoadedFromFile("{res_width_name}")) paramManager.SetParameterInitialValue("{res_width_name}", {res_w});')
                    else:
                        lines.append(f'    paramManager.ConfigureBreitWignerDefaultsForWave("{res.name}", {res.mass}, {res_w});')
                    if res.mass_fixed:
                        lines.append(f'    paramManager.FixParameter("{res_mass_name}");')
                    elif res.mass_limits and len(res.mass_limits) == 2:
                        lines.append(f'    paramManager.SetParameterLimits("{res_mass_name}", {res.mass_limits[0]}, {res.mass_limits[1]});')

                    if res.width_fixed:
                        lines.append(f'    paramManager.FixParameter("{res_width_name}");')
                    elif res.width_limits and len(res.width_limits) == 2:
                        lines.append(f'    paramManager.SetParameterLimits("{res_width_name}", {res.width_limits[0]}, {res.width_limits[1]});')

                # Gaussian constraints
                gs_key_val = "g_s" if (w.parameters and "g_s" in w.parameters and "g_etapi" not in w.parameters) else "g_etapi"
                _append_gaussian_constraints(lines, res, gs_key=gs_key_val, model=w.model)

                # Phase handling for resonance
                res_shared_opt = 2
                if res.shared_phase is not None:
                    if isinstance(res.shared_phase, bool):
                        res_shared_opt = 2 if res.shared_phase else 0
                    elif isinstance(res.shared_phase, str):
                        s = res.shared_phase.strip().lower()
                        if s in ("true", "1", "yes", "reflectivity", "by_reflectivity", "per_reflectivity"):
                            res_shared_opt = 2
                        elif s in ("l", "by_l", "same_l", "same-l"):
                            res_shared_opt = 1
                        else:
                            res_shared_opt = 0
                    elif isinstance(res.shared_phase, (int, float)):
                        res_shared_opt = int(res.shared_phase)
                elif w.init.option > 0:
                    res_shared_opt = w.init.option

                pnames_list: List[str] = []
                if res_shared_opt == 2:
                    pnames_list.extend([
                        f'"MD_shareda_{res.name}_globalphase"',
                        f'"MD_sharedb_{res.name}_globalphase"',
                        f'"MD_shareda_{res.name}_globalphase_flatte"',
                        f'"MD_shareda_{res.name}_globalphase_bw"',
                        f'"MD_sharedb_{res.name}_globalphase_flatte"',
                        f'"MD_sharedb_{res.name}_globalphase_bw"',
                        f'"MD_shareda_{res.name}_globalphase1"',
                        f'"MD_shareda_{res.name}_globalphase2"',
                        f'"MD_sharedb_{res.name}_globalphase1"',
                        f'"MD_sharedb_{res.name}_globalphase2"',
                    ])
                elif res_shared_opt == 1:
                    pnames_list.extend([
                        f'"MD_{res.name}_globalphase"',
                        f'"MD_{res.name}_globalphase_flatte"',
                        f'"MD_{res.name}_globalphase_bw"',
                        f'"MD_{res.name}_globalphase1"',
                        f'"MD_{res.name}_globalphase2"',
                    ])
                pnames_list.extend([
                    f'"MD_{res.name}_phase"',
                    f'"MD_{res.name}_phase1"',
                    f'"MD_{res.name}_phase2"',
                ])
                cand_pnames_str = ",\n        ".join(pnames_list)

                if res.phase_fixed:
                    fix_val = res.fixed_phase if res.fixed_phase is not None else (res.phase if res.phase is not None else 0.0)
                    lines.extend([
                        f'    // Fixed phase for resonance {res.name} (phases fixed to {fix_val})',
                        f'    for (const char* pName : {{',
                        f'        {cand_pnames_str}',
                        f'    }}) {{',
                        f'        if (paramManager.HasParameter(pName)) {{',
                        f'            paramManager.SetParameterInitialValue(pName, {fix_val});',
                        f'            paramManager.FixParameter(pName);',
                        f'        }}',
                        f'    }}',
                    ])
                elif res.phase is not None and not rand_md_phases:
                    init_val = res.phase
                    guard = " && !paramManager.WasLoadedFromFile(pName)" if is_from_file else ""
                    lines.extend([
                        f'    // Initial phase for resonance {res.name}',
                        f'    for (const char* pName : {{',
                        f'        {cand_pnames_str}',
                        f'    }}) {{',
                        f'        if (paramManager.HasParameter(pName){guard}) {{',
                        f'            paramManager.SetParameterInitialValue(pName, {init_val});',
                        f'        }}',
                        f'    }}',
                    ])

                if res.phase_limits and len(res.phase_limits) == 2 and not res.phase_fixed:
                    lines.extend([
                        f'    // Set phase limits for resonance {res.name}',
                        f'    for (const char* pName : {{',
                        f'        {cand_pnames_str}',
                        f'    }}) {{',
                        f'        if (paramManager.HasParameter(pName)) {{',
                        f'            paramManager.SetParameterLimits(pName, {res.phase_limits[0]}, {res.phase_limits[1]});',
                        f'        }}',
                        f'    }}',
                    ])

                # Fixed zero coupling (k) for resonance
                res_fixed_zero = w.init.fixed_zero or (res is not None and res.fixed_zero)
                if res_fixed_zero:
                    lines.extend([
                        f'    // Fixed zero coupling for mass-dependent wave L={w.l} ({res.name})',
                        f'    for (int m = -{w.l}; m <= {w.l}; ++m) {{',
                        f'        for (const char* prefix : {{"a", "b"}}) {{',
                        f'            TString kName = Form("MD_%s_%d_%d_{res.name}_k", prefix, {w.l}, m);',
                        f'            if (paramManager.HasParameter(kName)) {{',
                        f'                paramManager.SetParameterInitialValue(kName, 0.0);',
                        f'                paramManager.FixParameter(kName);',
                        f'            }}',
                        f'        }}',
                        f'    }}',
                    ])

            if not w.resonances and w.init.fixed_zero:
                lines.extend([
                    f'    // Fixed zero coupling for mass-dependent wave L={w.l}',
                    f'    for (int m = -{w.l}; m <= {w.l}; ++m) {{',
                    f'        for (const char* prefix : {{"a", "b"}}) {{',
                    f'            TString kName = Form("MD_%s_%d_%d_wave_{w.l}_k", prefix, {w.l}, m);',
                    f'            if (paramManager.HasParameter(kName)) {{',
                    f'                paramManager.SetParameterInitialValue(kName, 0.0);',
                    f'                paramManager.FixParameter(kName);',
                    f'            }}',
                    f'        }}',
                    f'    }}',
                ])

    # Determine burn-in and target draws for MCMC propagation in C++
    mcmc_burn_in = getattr(config.mcmc_propagation, "burn_in", 0) if config.mcmc_propagation else 0
    raw_target = (
        getattr(config.mcmc_propagation, "target_entries", None)
        if config.mcmc_propagation
        else None
    )
    if raw_target is None and config.mcmc_propagation:
        raw_target = getattr(config.mcmc_propagation, "max_entries", None)
    mcmc_target_draws = raw_target if (raw_target is not None and raw_target > 0) else 200

    # If bestParamsFile is provided in MCMC mode, load best parameters into paramManager
    lines.extend([
        "",
        '    if (TString(mode) == "mcmc" && TString(bestParamsFile).Length() > 0) {',
        '        TFile bestF(bestParamsFile, "READ");',
        "        if (bestF.IsOpen() && !bestF.IsZombie()) {",
        '            TTree* bTree = dynamic_cast<TTree*>(bestF.Get("result"));',
        "            if (bTree && bTree->GetEntries() > 0) {",
        "                bTree->GetEntry(0);",
        "                for (const auto& pName : paramManager.GetParameterNames()) {",
        "                    TLeaf* leaf = bTree->GetLeaf(pName);",
        "                    if (leaf) {",
        "                        paramManager.SetParameterInitialValue(pName, leaf->GetValue());",
        "                    }",
        "                }",
        "            }",
        "            bestF.Close();",
        "        }",
        "    }",
        "",
        '    if (TString(mode) == "single") {',
        "        std::cout << \"[Worker] Running minimization with seed=\" << seed << std::endl;",
        "        fitter.MinimizeChi2(paramManager);",
        "",
        "        const double chi2 = fitter.GetLastChi2();",
        "        const bool isValid = fitter.IsMinimizerValid();",
        "        const bool atLimit = fitter.HasMinimizerHitLimit();",
        "        const int status = fitter.GetMinimizerStatus();",
        "",
        '        TString outFile = Form("%s/MassDependentResults_%d.root", outDir, seed);',
        "        fitter.MakeResultTree(paramManager, outFile);",
        "",
        '        std::cout << "[RESULT] SEED=" << seed',
        '                  << " CHI2=" << Form("%.4f", chi2)',
        '                  << " VALID=" << (isValid ? 1 : 0)',
        '                  << " AT_LIMIT=" << (atLimit ? 1 : 0)',
        '                  << " STATUS=" << status',
        '                  << " TIME=" << Form("%.2f", timer.RealTime())',
        '                  << " OUT=" << outFile << std::endl;',
        '    } else if (TString(mode) == "mcmc") {',
        '        TString outFile = Form("%s/mcmc_worker_%d.root", outDir, seed);',
        f'        Long64_t totalAvailable = moms.GetMCMCEntries();',
        f'        Long64_t burnIn = {mcmc_burn_in};',
        '        int stride = mcmcStride;',
        '        Long64_t startEntry = mcmcStart;',
        '        Long64_t nEntriesToFit = mcmcEnd - mcmcStart;',
        '        if (stride <= 0) {',
        f'            Long64_t targetDraws = {mcmc_target_draws};',
        '            Long64_t avail = totalAvailable - burnIn;',
        '            stride = (avail > 0 && targetDraws > 0) ? (int)(avail / targetDraws) : 1;',
        '            if (stride < 1) stride = 1;',
        '            startEntry = burnIn + mcmcStart * stride;',
        '            nEntriesToFit = (mcmcEnd - mcmcStart) * stride;',
        '        } else {',
        '            startEntry = burnIn + mcmcStart * stride;',
        '            nEntriesToFit = (mcmcEnd - mcmcStart) * stride;',
        '        }',
        '        std::cout << "[Worker " << seed << "] Running MCMC propagation draws ["',
        '                  << mcmcStart << ", " << mcmcEnd << ") -> entries ["',
        '                  << startEntry << ", " << (startEntry + nEntriesToFit)',
        '                  << ") stride=" << stride << " (avail=" << totalAvailable << ")..." << std::endl;',
        '        fitter.FitMCMCTree(paramManager, moms, outFile, startEntry, nEntriesToFit, stride, outDir);',
        '        std::cout << "[RESULT_MCMC] WORKER=" << seed',
        '                  << " ENTRIES=" << (mcmcEnd - mcmcStart)',
        '                  << " TIME=" << Form("%.2f", timer.RealTime())',
        '                  << " OUT=" << outFile << std::endl;',
        "    }",
        "}",
        "",
        f"void {output_macro_path.stem}(const char* mode = \"single\", int seed = 1, int mcmcStart = 0, int mcmcEnd = -1, const char* outDir = \".\", const char* bestParamsFile = \"\", int mcmcStride = 1) {{",
        "    RunWorker(mode, seed, mcmcStart, mcmcEnd, outDir, bestParamsFile, mcmcStride);",
        "}",
    ])

    if output_macro_path.stem != "worker":
        lines.extend([
            "",
            "void worker(const char* mode = \"single\", int seed = 1, int mcmcStart = 0, int mcmcEnd = -1, const char* outDir = \".\", const char* bestParamsFile = \"\", int mcmcStride = 1) {",
            "    RunWorker(mode, seed, mcmcStart, mcmcEnd, outDir, bestParamsFile, mcmcStride);",
            "}",
        ])

    with open(output_macro_path, "w") as f:
        f.write("\n".join(lines) + "\n")

    return output_macro_path


_ACTIVE_PROCS_LOCK = None
_STOP_REQUESTED = None
_ACTIVE_PROCS: set = set()


def _ensure_proc_registry():
    global _ACTIVE_PROCS_LOCK, _STOP_REQUESTED, _ACTIVE_PROCS
    if _ACTIVE_PROCS_LOCK is None:
        import threading as _th
        _ACTIVE_PROCS_LOCK = _th.Lock()
        _STOP_REQUESTED = _th.Event()
        _ACTIVE_PROCS = set()


def terminate_active_subprocesses(grace_seconds: float = 0.5) -> int:
    """Terminate all active ROOT subprocesses spawned by execute_root_command."""
    import signal

    _ensure_proc_registry()
    _STOP_REQUESTED.set()
    with _ACTIVE_PROCS_LOCK:
        procs = list(_ACTIVE_PROCS)
    killed = 0
    for proc in procs:
        if proc.poll() is None:
            try:
                os.killpg(proc.pid, signal.SIGTERM)
                killed += 1
            except ProcessLookupError:
                pass
            except Exception:
                try:
                    proc.terminate()
                    killed += 1
                except Exception:
                    pass
    if killed:
        deadline = time.time() + grace_seconds
        for proc in procs:
            rem = max(0.0, deadline - time.time())
            if proc.poll() is None:
                try:
                    proc.wait(timeout=rem)
                except subprocess.TimeoutExpired:
                    try:
                        os.killpg(proc.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    except Exception:
                        try:
                            proc.kill()
                        except Exception:
                            pass
    return killed


def execute_root_command(
    macro_path: Path,
    args: Tuple,
    log_path: Path,
    config: Optional[FitConfig] = None,
    timeout: Optional[int] = None,
) -> Tuple[int, str]:
    """Execute a single ROOT invocation in batch mode and capture output using ROOT 6.36."""
    _ensure_proc_registry()
    if _STOP_REQUESTED.is_set():
        return -1, "[STOPPED] Execution cancelled by user interrupt"

    arg_strs = []
    for a in args:
        if isinstance(a, str):
            arg_strs.append(f'"{a}"')
        else:
            arg_strs.append(str(a))
    call_expr = f'{macro_path.name}({", ".join(arg_strs)})'

    repo_root = Path(os.environ.get("MOMS2AMPS", str(Path(__file__).resolve().parent.parent.parent)))
    load_script = repo_root / "macros" / "Load.C"

    root_bin = get_root_binary(config)

    cmd = [
        root_bin,
        "-l",
        "-b",
        "-q",
    ]
    if load_script.is_file() and macro_path.resolve() != load_script.resolve():
        cmd.append(str(load_script))
    cmd.append(f"{macro_path}{call_expr[len(macro_path.name):]}")

    log_path.parent.mkdir(parents=True, exist_ok=True)
    env = get_root_subprocess_env(config)

    ret_code = -1
    log_content = ""
    proc: Optional[subprocess.Popen] = None
    try:
        with open(log_path, "w") as log_f:
            proc = subprocess.Popen(
                cmd,
                stdin=subprocess.DEVNULL,
                stdout=log_f,
                stderr=subprocess.STDOUT,
                cwd=str(macro_path.parent),
                text=True,
                env=env,
                start_new_session=True,
            )
            with _ACTIVE_PROCS_LOCK:
                _ACTIVE_PROCS.add(proc)
            try:
                ret_code = proc.wait(timeout=timeout)
            finally:
                with _ACTIVE_PROCS_LOCK:
                    _ACTIVE_PROCS.discard(proc)
    except subprocess.TimeoutExpired:
        if proc is not None and proc.poll() is None:
            import signal
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except Exception:
                proc.kill()
            proc.wait()
        with open(log_path, "a") as log_f:
            log_f.write(f"\n[ERROR] Process timed out after {timeout} seconds\n")
        log_content = f"[TIMEOUT] Execution timed out after {timeout} seconds"
        return -1, log_content

    # Read log
    if log_path.is_file():
        with open(log_path, "r") as f:
            log_content = f.read()

    return ret_code, log_content


def _cleanup_empty_gen_bru_amps(macro_path: Path) -> None:
    """Remove BruFit's unused empty genBruAmps directory created during macro execution."""
    gen_dir = macro_path.parent / "genBruAmps"
    if gen_dir.is_dir():
        try:
            gen_dir.rmdir()
        except OSError:
            pass


def run_multi_start(
    config: FitConfig,
    n_starts: Optional[int] = None,
    seed_start: Optional[int] = None,
    seed_end: Optional[int] = None,
    seed_range: Optional[Union[List[int], Tuple[int, int], str]] = None,
    skip_existing: Optional[bool] = None,
    n_threads: Optional[int] = None,
    output_dir: Optional[str] = None,
    config_source_path: Optional[Path | str] = None,
    tag: str = "",
    multi_progress: Optional[object] = None,
    tbin_label: Optional[str] = None,
) -> Dict[str, Any]:
    """
    Run parallel multi-start randomized fits to find the central global minimum.
    Generates summary plots, identifies the plateau, and saves central_best_params.root.
    """
    rundir = get_run_directory(config, output_dir)
    rundir.ensure_directories()

    # Ensure C++ ACLiC shared libraries are compiled and up-to-date before parallel workers launch
    ensure_aclic_updated(config)

    if config_source_path:
        rundir.save_config_snapshot(config_source_path)

    # Propagate t-bin and resolve initial parameters files
    repo_root = get_repo_root()
    for w in config.waves:
        if w.init.strategy == InitStrategy.FROM_FILE and w.init.file_path:
            init_file = resolve_init_file_for_tbin(w.init.file_path, config.dataset.t_bin, repo_root)
            w.init.file_path = str(init_file)

    if seed_range is not None:
        config.multi_start.seed_range = seed_range
    if seed_start is not None:
        config.multi_start.seed_start = seed_start
    if seed_end is not None:
        config.multi_start.seed_end = seed_end
    if skip_existing is not None:
        config.multi_start.skip_existing = skip_existing

    half_cpus = get_default_max_workers()
    seeds = config.multi_start.get_seeds(n_starts_override=n_starts)
    starts = len(seeds)
    threads = n_threads if n_threads is not None else config.multi_start.n_threads
    if threads is None:
        threads = half_cpus

    macro_path = rundir.worker_macro
    generate_root_macro(config, macro_path)

    seed_desc = f"{seeds[0]}-{seeds[-1]}" if seeds else "none"
    header_tag = f" {tag}" if tag else ""
    raw_seed_timeout = getattr(config.minimizer, "timeout", None) if config and hasattr(config, "minimizer") else None
    seed_timeout = int(raw_seed_timeout) if (raw_seed_timeout is not None and raw_seed_timeout > 0) else None
    timeout_desc = f"{seed_timeout}s" if seed_timeout is not None else "none (unlimited)"
    quiet_banner = bool(multi_progress is not None and getattr(multi_progress, "enabled", False))
    t_key_display = tbin_label or tag.strip("[]") or config.dataset.t_bin or "fit"
    if not quiet_banner:
        from common.ui import print_header

        mass_range_str = f"{config.dataset.mass_bins.min:.2f}-{config.dataset.mass_bins.max:.2f} GeV (step {config.dataset.mass_bins.step:.2f})"
        wave_lines = []
        for w in config.waves:
            if w.type != WaveType.MASS_DEPENDENT:
                wave_lines.append(f"  L={w.l} ({w.name}): {w.type.value}")
            elif w.formula:
                poly_tag = f"poly={w.poly_order}" if w.poly_order is not None else ""
                wave_lines.append(f"  L={w.l} ({w.name}): {w.formula}" + (f" [{poly_tag}]" if poly_tag else ""))
            else:
                wave_lines.append(f"  L={w.l} ({w.name}): {w.type.value}")
        subtitle_lines = [
            f"Project:       {config.project.name}",
            f"Input Data:    {config.dataset.moments_dir}",
            f"Output Dir:    {rundir.root}",
            f"Moments:       L={config.chi2.included_L} | Mass: {mass_range_str} | cov={config.dataset.use_covariance}",
            f"Execution:     {t_key_display} | {starts} starts (seeds {seed_desc}) | {threads} threads/fit | timeout={timeout_desc}",
            "Partial Waves:",
            *wave_lines,
        ]
        print_header(
            "Moments2Amplitudes Multi-Start Fits",
            subtitle="\n".join(subtitle_lines),
            style="blue",
        )

    results: List[Dict[str, Any]] = []

    # Parallel execution using concurrent.futures
    import concurrent.futures

    def run_seed_task(seed_val: int) -> Dict[str, Any]:
        log_f = rundir.get_seed_log_file(seed_val)
        out_root = str(rundir.fit_starts_dir / f"MassDependentResults_{seed_val}.root")

        # Skip existing converged fit if skip_existing is active
        if config.multi_start.skip_existing and log_f.is_file() and Path(out_root).is_file():
            try:
                with open(log_f, "r") as lf:
                    content = lf.read()
                for line in content.splitlines():
                    if "[RESULT]" in line and f"SEED={seed_val}" in line:
                        toks = dict(part.split("=") for part in line.strip().split() if "=" in part)
                        at_limit_cached = (toks.get("AT_LIMIT") == "1")
                        if toks.get("VALID") == "1" and toks.get("STATUS") == "0" and not at_limit_cached:
                            return {
                                "seed": seed_val,
                                "chi2": float(toks.get("CHI2", 1e9)),
                                "is_valid": True,
                                "at_limit": False,
                                "status": 0,
                                "ret_code": 0,
                                "root_file": out_root,
                                "log_file": str(log_f),
                                "skipped": True,
                            }
            except Exception:
                pass

        _t_key = tbin_label or tag.strip("[]") or config.dataset.t_bin or "fit"
        _mp = active_mp if "active_mp" in locals() else multi_progress
        if _mp is not None and getattr(_mp, "enabled", False) and _t_key:
            _mp.mark_seed_started(_t_key)
        ret_code, output = execute_root_command(
            macro_path,
            ("single", seed_val, 0, -1, str(rundir.fit_starts_dir), ""),
            log_f,
            config,
            timeout=seed_timeout,
        )

        # Parse [RESULT] line
        chi2 = 1e9
        is_valid = False
        at_limit = False
        status = -1
        out_root = str(rundir.fit_starts_dir / f"MassDependentResults_{seed_val}.root")

        for line in output.splitlines():
            if "[RESULT]" in line and f"SEED={seed_val}" in line:
                for token in line.split():
                    if token.startswith("CHI2="):
                        try:
                            chi2 = float(token.split("=")[1])
                        except ValueError:
                            pass
                    elif token.startswith("VALID="):
                        is_valid = token.split("=")[1] == "1"
                    elif token.startswith("AT_LIMIT="):
                        at_limit = token.split("=")[1] == "1"
                    elif token.startswith("STATUS="):
                        try:
                            status = int(token.split("=")[1])
                        except ValueError:
                            pass
                    elif token.startswith("OUT="):
                        out_root = token.split("=")[1]

        if at_limit and getattr(config.minimizer, "reject_at_limit", True):
            is_valid = False

        return {
            "seed": seed_val,
            "chi2": chi2,
            "is_valid": is_valid,
            "at_limit": at_limit,
            "status": status,
            "ret_code": ret_code,
            "root_file": out_root,
            "log_file": str(log_f),
        }

    start_time = time.time()
    completed = 0
    n_converged = 0
    best_chi2_seen = float("inf")
    t_key = tbin_label or tag.strip("[]") or config.dataset.t_bin or "fit"
    owns_progress = not (multi_progress is not None and getattr(multi_progress, "enabled", False))
    active_mp = multi_progress
    interrupted = False

    if owns_progress:
        _ensure_proc_registry()
        _STOP_REQUESTED.clear()

    try:
        from contextlib import nullcontext
        from common.ui import MultiTBinProgress, print_interrupt_status

        if owns_progress:
            active_mp = MultiTBinProgress([t_key], total_per_tbin=starts)
            mp_ctx = active_mp
        else:
            mp_ctx = nullcontext(multi_progress)

        with mp_ctx as prog_obj:
            active_mp = prog_obj
            use_mp = active_mp is not None and getattr(active_mp, "enabled", False)
            executor = concurrent.futures.ThreadPoolExecutor(max_workers=threads)
            try:
                future_map = {executor.submit(run_seed_task, s): s for s in seeds}
                for future in concurrent.futures.as_completed(future_map):
                    res = future.result()
                    results.append(res)
                    completed += 1
                    if res.get("skipped"):
                        status_tag = "CACHED"
                        outcome = "cached"
                    elif res.get("at_limit") and not res["is_valid"]:
                        status_tag = "FAIL (AT_LIMIT)"
                        outcome = "limit"
                    elif res["is_valid"] and res["status"] == 0:
                        status_tag = "CONVERGED"
                        outcome = "ok"
                    else:
                        status_tag = "FAIL"
                        outcome = "fail"
                    if outcome == "ok" and res["chi2"] < 1e8:
                        n_converged += 1
                        if res["chi2"] < best_chi2_seen:
                            best_chi2_seen = res["chi2"]
                    if use_mp:
                        active_mp.record_seed(t_key, outcome=outcome, chi2=res["chi2"])
                    else:
                        prefix = f"{tag} " if tag else ""
                        print(
                            f"{prefix}[{completed:3d}/{starts:3d}] Seed {res['seed']:4d} | "
                            f"Chi2: {res['chi2']:10.2f} | Status: {status_tag} ({res['status']})"
                        )
            except KeyboardInterrupt:
                interrupted = True
                if use_mp:
                    active_mp.mark_stopping(t_key)
                terminate_active_subprocesses()
                executor.shutdown(wait=False, cancel_futures=True)
                if owns_progress and use_mp:
                    active_mp.mark_stopped(t_key)
                if not owns_progress:
                    raise
            else:
                executor.shutdown(wait=True)
        if interrupted and owns_progress:
            print_interrupt_status("■ Stopped running fits (Ctrl+C).", style="red")
            raise KeyboardInterrupt
    finally:
        _cleanup_empty_gen_bru_amps(macro_path)

    elapsed = time.time() - start_time
    current_valid = [r for r in results if r["is_valid"] and not r.get("at_limit", False) and r["status"] == 0 and r["chi2"] < 1e8]

    # Map from seed -> result dict to deduplicate and aggregate
    all_seeds_map: Dict[int, Dict[str, Any]] = {r["seed"]: r for r in results}

    # Discover any previous completed runs in fit_starts_dir to evaluate global landscape & plateau
    if rundir.fit_starts_dir.is_dir():
        for log_f in rundir.fit_starts_dir.glob("fit_seed_*.log"):
            try:
                seed_str = log_f.stem.replace("fit_seed_", "")
                if not seed_str.isdigit():
                    continue
                s_val = int(seed_str)
                if s_val in all_seeds_map:
                    continue
                root_cand = rundir.fit_starts_dir / f"MassDependentResults_{s_val}.root"
                if not root_cand.is_file():
                    continue
                with open(log_f, "r") as lf:
                    for line in lf:
                        if "[RESULT]" in line and f"SEED={s_val}" in line:
                            toks = dict(p.split("=") for p in line.strip().split() if "=" in p)
                            if "CHI2" in toks and "VALID" in toks and "STATUS" in toks:
                                is_v = (toks["VALID"] == "1")
                                at_lim = (toks.get("AT_LIMIT") == "1")
                                if at_lim and getattr(config.minimizer, "reject_at_limit", True):
                                    is_v = False
                                st = int(toks["STATUS"])
                                ch = float(toks["CHI2"])
                                if is_v and st == 0 and ch < 1e8:
                                    all_seeds_map[s_val] = {
                                        "seed": s_val,
                                        "chi2": ch,
                                        "is_valid": is_v,
                                        "at_limit": at_lim,
                                        "status": st,
                                        "ret_code": 0,
                                        "root_file": str(root_cand),
                                        "log_file": str(log_f),
                                    }
                            break
            except Exception:
                pass

    all_results = list(all_seeds_map.values())
    valid_results = [r for r in all_results if r["is_valid"] and not r.get("at_limit", False) and r["status"] == 0 and r["chi2"] < 1e8]
    valid_results.sort(key=lambda x: x["chi2"])

    n_at_limit = sum(1 for r in all_results if r.get("at_limit", False))
    summary_tag = f" {tag}" if tag else ""
    if not quiet_banner:
        print("\n-------------------------------------------------------")
        if len(all_results) > len(results):
            print(f" Multi-Start Summary{summary_tag}: {len(current_valid)}/{starts} converged in current run ({len(valid_results)}/{len(all_results)} total converged in directory) in {elapsed:.1f}s")
        else:
            print(f" Multi-Start Summary{summary_tag}: {len(valid_results)}/{starts} converged in {elapsed:.1f}s")
        if n_at_limit > 0:
            print(f" Boundary Limit Rejections{summary_tag}: {n_at_limit} start(s) terminated at parameter limits (marked not converged)")

    if not valid_results:
        if not quiet_banner:
            print(f"[ERROR]{summary_tag} No fits converged cleanly. Check logs in:", rundir.fit_starts_dir)
            for r in results:
                if r.get("log_file") and Path(r["log_file"]).is_file():
                    try:
                        with open(r["log_file"], "r") as lf:
                            log_text = lf.read()
                        for line in log_text.splitlines():
                            if "*** Break ***" in line or "illegal instruction" in line or "segmentation violation" in line or "bus error" in line or "fatal error" in line:
                                print(f"[ERROR]{summary_tag} Process crashed with fatal error: {line.strip()}")
                                break
                        break
                    except Exception:
                        pass
        return {"converged": False, "results": results, "rundir": rundir}

    min_chi2 = valid_results[0]["chi2"]
    best_seed = valid_results[0]["seed"]
    best_file = valid_results[0]["root_file"]

    plateau_thresh = min_chi2 + config.multi_start.plateau_delta_chi2
    plateau_fits = [r for r in valid_results if r["chi2"] <= plateau_thresh]

    if not quiet_banner:
        print(f" Best Minimum Chi2:    {min_chi2:.4f} (Seed {best_seed})")
        print(f" Plateau Count (<= {plateau_thresh:.4f}): {len(plateau_fits)}/{len(valid_results)}")
        print("-------------------------------------------------------\n")

    # Save nominal best root file
    best_target = rundir.save_nominal_best(best_file)
    # Also write central_best_params.root in root dir for backward compatibility
    legacy_best = rundir.root / "central_best_params.root"
    if Path(best_file).is_file():
        import shutil
        shutil.copyfile(best_file, legacy_best)
        if not quiet_banner:
            print(f"[OK]{summary_tag} Saved nominal best parameters to: {best_target}")

    # Plot multi-start landscape using plotter
    try:
        plot_multistart_landscape(
            valid_results,
            output_dir=rundir.plots_dir,
            project_name=config.project.name,
            plateau_delta=config.multi_start.plateau_delta_chi2,
            show_grid=getattr(config.plotting, "show_grid", False) if getattr(config, "plotting", None) else False,
            bins=getattr(config.plotting, "chi2_landscape_bins", None) if getattr(config, "plotting", None) else None,
        )
    except Exception as e:
        print(f"[WARNING]{summary_tag} Could not generate multi-start plot: {e}")

    # Generate summary report tables
    summary = FitSummary(config, rundir)
    summary.chi2 = min_chi2
    summary.status = valid_results[0]["status"]
    summary.is_valid = valid_results[0]["is_valid"]
    summary.at_limit = valid_results[0].get("at_limit", False)
    summary.best_seed = best_seed
    summary.total_starts = len(all_results)
    summary.converged_starts = len(valid_results)
    summary.plateau_count = len(plateau_fits)
    summary.elapsed_seconds = elapsed

    summary.load_from_root(best_target)
    if not summary.parameters and valid_results[0].get("log_file"):
        summary.load_from_log(valid_results[0]["log_file"])
    txt_rep, md_rep = summary.save_reports()
    print(f"\n{summary.generate_ascii_table()}\n")

    return {
        "converged": True,
        "best_seed": best_seed,
        "best_chi2": min_chi2,
        "plateau_count": len(plateau_fits),
        "best_file": str(best_target),
        "summary_file": str(txt_rep),
        "markdown_report": str(md_rep),
        "valid_count": len(valid_results),
        "rundir": rundir,
        "results": valid_results,
    }


def run_multi_start_tbins(
    config: FitConfig,
    tbins: Optional[List[str]] = None,
    n_starts: Optional[int] = None,
    seed_start: Optional[int] = None,
    seed_end: Optional[int] = None,
    seed_range: Optional[Union[List[int], Tuple[int, int], str]] = None,
    skip_existing: Optional[bool] = None,
    n_threads: Optional[int] = None,
    n_tbin_workers: Optional[int] = None,
    output_dir: Optional[str] = None,
    config_source_path: Optional[Path | str] = None,
) -> Dict[str, Any]:
    """
    Run multi-start fits across one or more t-bins.
    When multiple t-bins are provided, executes them in parallel across concurrent worker threads.
    """
    import copy
    import concurrent.futures

    tbins_list = tbins if tbins is not None else config.dataset.get_t_bins()

    # Single t-bin fallback
    if len(tbins_list) <= 1:
        single_cfg = copy.deepcopy(config)
        if tbins_list:
            single_cfg.dataset.t_bin = tbins_list[0]
            if output_dir:
                resolved_out = output_dir.replace("{t_bin}", tbins_list[0]).replace("{tbin}", tbins_list[0])
            else:
                resolved_out = None
        else:
            resolved_out = output_dir
        return run_multi_start(
            single_cfg,
            n_starts=n_starts,
            seed_start=seed_start,
            seed_end=seed_end,
            seed_range=seed_range,
            skip_existing=skip_existing,
            n_threads=n_threads,
            output_dir=resolved_out,
            config_source_path=config_source_path,
        )

    # Ensure C++ ACLiC shared libraries are compiled before multi-tbin workers start
    ensure_aclic_updated(config)

    # Multi-t-bin parallel execution
    half_cpus = get_default_max_workers()
    max_tbin_workers = (
        n_tbin_workers
        or getattr(config.multi_start, "n_tbin_workers", None)
        or min(len(tbins_list), half_cpus)
    )
    max_tbin_workers = max(1, min(len(tbins_list), max_tbin_workers, half_cpus))

    sample_cfg = copy.deepcopy(config)
    if seed_range is not None:
        sample_cfg.multi_start.seed_range = seed_range
    if seed_start is not None:
        sample_cfg.multi_start.seed_start = seed_start
    if seed_end is not None:
        sample_cfg.multi_start.seed_end = seed_end
    if skip_existing is not None:
        sample_cfg.multi_start.skip_existing = skip_existing
    sample_seeds = sample_cfg.multi_start.get_seeds(n_starts_override=n_starts)
    starts = len(sample_seeds)
    seed_desc = f"{sample_seeds[0]}-{sample_seeds[-1]}" if sample_seeds else "none"

    threads = n_threads if n_threads is not None else config.multi_start.n_threads
    if threads is None:
        threads = max(1, half_cpus // max_tbin_workers)

    from common.ui import print_header

    out_display = output_dir or config.multi_start.output_dir or f"runs/{config.project.name}_<t_bin>"
    mass_bins_disp = config.get_mass_bins()
    mass_range_str = f"{len(mass_bins_disp)} bins [{mass_bins_disp[0]:.3f}, {mass_bins_disp[-1]:.3f}] GeV" if mass_bins_disp else "none"
    wave_lines = []
    for w in config.waves:
        if w.init and w.init.fixed_zero:
            wave_lines.append(f"  L={w.l} ({w.name}): fixed_zero")
        elif w.formula:
            poly_tag = f"poly={w.poly_order}" if w.poly_order is not None else ""
            wave_lines.append(f"  L={w.l} ({w.name}): {w.formula}" + (f" [{poly_tag}]" if poly_tag else ""))
        else:
            wave_lines.append(f"  L={w.l} ({w.name}): {w.type.value}")

    subtitle_lines = [
        f"Project:       {config.project.name}",
        f"Input Data:    {config.dataset.moments_dir}",
        f"Output Dir:    {out_display}",
        f"Moments:       L={config.chi2.included_L} | Mass: {mass_range_str} | cov={config.dataset.use_covariance}",
        f"Execution:     {len(tbins_list)} t-bins ({', '.join(tbins_list)}) | {starts} starts/t-bin (seeds {seed_desc}) | {threads} threads/fit | {max_tbin_workers} concurrent",
        "Partial Waves:",
        *wave_lines,
    ]
    print_header(
        "Moments2Amplitudes Multi-Start Fits",
        subtitle="\n".join(subtitle_lines),
        style="blue",
    )

    def run_single_tbin(t_name: str) -> Dict[str, Any]:
        cfg_t = copy.deepcopy(config)
        cfg_t.dataset.t_bin = t_name

        # Propagate t_bin to wave initialization paths
        repo_root = get_repo_root()
        for w in cfg_t.waves:
            if w.init.strategy == InitStrategy.FROM_FILE and w.init.file_path:
                resolved_f = resolve_init_file_for_tbin(w.init.file_path, t_name, repo_root)
                w.init.file_path = str(resolved_f)

        if cfg_t.mcmc_propagation.mcmc_tree_path:
            cfg_t.mcmc_propagation.mcmc_tree_path = resolve_mcmc_tree_path(
                cfg_t.mcmc_propagation.mcmc_tree_path, t_name
            )

        if output_dir:
            if "{t_bin}" in output_dir or "{tbin}" in output_dir:
                t_out = output_dir.replace("{t_bin}", t_name).replace("{tbin}", t_name)
            else:
                t_out = str(Path(output_dir) / t_name)
        elif cfg_t.multi_start.output_dir and cfg_t.multi_start.output_dir not in ("logs", "run/central_fits", ""):
            raw_out = cfg_t.multi_start.output_dir
            if "{t_bin}" in raw_out or "{tbin}" in raw_out:
                t_out = raw_out.replace("{t_bin}", t_name).replace("{tbin}", t_name)
            else:
                t_out = str(Path(raw_out) / t_name)
        else:
            t_out = str(Path("runs") / f"{cfg_t.project.name}_{t_name}")

        res = run_multi_start(
            cfg_t,
            n_starts=n_starts,
            seed_start=seed_start,
            seed_end=seed_end,
            seed_range=seed_range,
            skip_existing=skip_existing,
            n_threads=threads,
            output_dir=t_out,
            config_source_path=config_source_path,
            tag=f"[{t_name}]",
            multi_progress=multi_prog,
            tbin_label=t_name,
        )
        res["t_bin"] = t_name
        return res

    from common.ui import MultiTBinProgress, print_interrupt_status

    _ensure_proc_registry()
    _STOP_REQUESTED.clear()
    total_seeds_display = len(config.multi_start.get_seeds()) if n_starts is None else n_starts
    results_by_tbin: Dict[str, Dict[str, Any]] = {}
    interrupted = False
    with MultiTBinProgress(tbins_list, total_per_tbin=total_seeds_display) as multi_prog:
        executor = concurrent.futures.ThreadPoolExecutor(max_workers=max_tbin_workers)
        try:
            future_to_tbin = {executor.submit(run_single_tbin, t): t for t in tbins_list}
            for future in concurrent.futures.as_completed(future_to_tbin):
                t_name = future_to_tbin[future]
                try:
                    res = future.result()
                    results_by_tbin[t_name] = res
                except Exception as e:
                    if multi_prog.enabled:
                        multi_prog.mark_error(t_name, str(e))
                    else:
                        print(f"[ERROR] Failed fit for t-bin {t_name}: {e}")
                    results_by_tbin[t_name] = {"t_bin": t_name, "converged": False, "error": str(e)}
        except KeyboardInterrupt:
            interrupted = True
            multi_prog.mark_stopping()
            terminate_active_subprocesses()
            executor.shutdown(wait=False, cancel_futures=True)
            multi_prog.mark_stopped()
        else:
            executor.shutdown(wait=True)
    if interrupted:
        print_interrupt_status("■ Stopped running fits (Ctrl+C).", style="red")
        raise KeyboardInterrupt

    # Consolidated summary table across t-bins
    from common.ui import print_table
    all_converged = True
    summary_rows = []
    for t_name in tbins_list:
        res = results_by_tbin.get(t_name, {})
        conv = res.get("converged", False)
        if not conv:
            all_converged = False
        status_str = "[bold green]CONVERGED[/bold green]" if conv else "[bold red]FAILED[/bold red]"
        rundir_obj = res.get("rundir")
        r_dir_str = str(rundir_obj.root) if rundir_obj else "-"
        best_seed_str = str(res.get("best_seed", "-"))
        chi2_val = res.get("best_chi2")
        chi2_str = f"{chi2_val:.4f}" if chi2_val is not None else "-"
        plateau_count = res.get("plateau_count", "-")
        valid_count = res.get("valid_count", "-")
        plat_str = f"{plateau_count}/{valid_count}" if plateau_count != "-" else "-"
        summary_rows.append((t_name, chi2_str, best_seed_str, plat_str, status_str, r_dir_str))
    print_table(
        f"Parallel t-Bins Execution Summary ({len(tbins_list)} t-bins)",
        ["t-bin", "Chi2", "Best Seed", "Plateau", "Status", "Run Directory"],
        summary_rows,
        col_styles=["bold cyan", None, None, None, None, "dim"],
        justify=["left", "right", "right", "center", "center", "left"],
    )

    # Generate combined multi-start landscape plot across all t-bins in one figure
    if len(tbins_list) > 1:
        try:
            ms_combined_plots = generate_multistart_landscape_all_tbins_plot(
                config,
                tbins=tbins_list,
                output_dir=output_dir,
                results_by_tbin=results_by_tbin,
            )
            if ms_combined_plots:
                print(f"[OK] Generated combined multi-start landscape plot across {len(tbins_list)} t-bins: {ms_combined_plots[0]}")
        except Exception as e:
            print(f"[WARNING] Could not generate combined multi-start plot across t-bins: {e}")

    return {
        "converged": all_converged,
        "tbins": results_by_tbin,
    }


# Process-level lock to ensure thread-safe plotting when multiple t-bins complete propagation concurrently
_mcmc_plot_lock = threading.Lock()


def run_mcmc_propagation(
    config: FitConfig,
    best_params_file: Optional[str] = None,
    n_workers: Optional[int] = None,
    target_entries: Optional[int] = None,
    max_entries: Optional[int] = None,
    stride: Optional[int] = None,
    auto_stride: Optional[bool] = None,
    output_file: Optional[str] = None,
    run_dir: Optional[str] = None,
    tag: str = "",
    timeout: Optional[int] = None,
) -> Dict[str, Any]:
    """
    Run parallel MCMC posterior uncertainty propagation across workers and merge with hadd.
    Workers are partitioned in draw space [0, target_draws), and adaptive stride is computed
    directly in C++ inside worker.C via moms.GetMCMCEntries().
    """
    rundir = get_run_directory(config, run_dir)
    rundir.ensure_directories()

    # Ensure C++ ACLiC shared libraries are compiled before MCMC workers start
    ensure_aclic_updated(config)

    half_cpus = get_default_max_workers()
    workers = n_workers if n_workers is not None else (config.mcmc_propagation.n_workers or half_cpus)
    if n_workers is None:
        workers = min(workers, half_cpus)

    burn_in = config.mcmc_propagation.burn_in
    raw_entries = target_entries if target_entries is not None else (
        max_entries if max_entries is not None else config.mcmc_propagation.target_entries
    )
    if raw_entries is not None and raw_entries > 0:
        target_draws = raw_entries
    else:
        target_draws = 200

    manual_stride = stride if stride is not None else getattr(config.mcmc_propagation, "stride", None)
    eff_stride = max(1, manual_stride) if (manual_stride is not None and manual_stride > 0) else 0

    workers = max(1, min(workers, target_draws))
    out_file = Path(output_file or rundir.mcmc_propagated_root).resolve()

    # Determine best parameters file
    repo_root = get_repo_root()
    if not best_params_file:
        if rundir.nominal_best_root.is_file():
            best_params_file = str(rundir.nominal_best_root)
        elif (rundir.root / "central_best_params.root").is_file():
            best_params_file = str(rundir.root / "central_best_params.root")
        elif config.multi_start.output_dir:
            cand_p = resolve_init_file_for_tbin(config.multi_start.output_dir, config.dataset.t_bin, repo_root)
            if cand_p.is_file():
                best_params_file = str(cand_p)
        if not best_params_file:
            raise FileNotFoundError(f"Best parameters file not found in {rundir.root}. Run multi-start fit first or pass --best-params.")
    else:
        resolved_best = resolve_init_file_for_tbin(best_params_file, config.dataset.t_bin, repo_root)
        if resolved_best.is_file():
            best_params_file = str(resolved_best)

    macro_path = rundir.worker_macro
    generate_root_macro(config, macro_path)

    from common.ui import create_progress_bar, print_header

    tag_str = f"{tag} " if tag else ""
    stride_str = f"{eff_stride}" if eff_stride > 0 else "auto"
    if not tag:
        print_header(
            "Moments2Amplitudes MCMC Propagation",
            subtitle="\n".join([
                f"Project:       {config.project.name}",
                f"t-Bin:         {config.dataset.t_bin}",
                f"Target Draws:  {target_draws} (stride={stride_str}, burn-in={burn_in})",
                f"Workers:       {workers}",
                f"Best Params:   {best_params_file}",
                f"Output File:   {out_file}",
            ]),
            style="blue",
        )

    # Partition draws evenly across workers in draw space [0, target_draws)
    draws_per_worker = target_draws // workers
    rem_draws = target_draws % workers
    worker_tasks: List[Tuple[int, int, int]] = []  # (worker_id, start_draw, end_draw)
    curr_draw = 0
    for w in range(workers):
        w_draws = draws_per_worker + (1 if w < rem_draws else 0)
        w_end = curr_draw + w_draws
        worker_tasks.append((w, curr_draw, w_end))
        curr_draw = w_end

    worker_outputs: List[str] = []
    import concurrent.futures

    raw_mcmc_timeout = timeout if timeout is not None else (getattr(config.mcmc_propagation, "timeout", None) if hasattr(config, "mcmc_propagation") else None)
    eff_mcmc_timeout = int(raw_mcmc_timeout) if (raw_mcmc_timeout is not None and raw_mcmc_timeout > 0) else None

    def run_worker_task(w_info: Tuple[int, int, int]) -> Dict[str, Any]:
        wid, wstart, wend = w_info
        log_f = rundir.get_mcmc_worker_log_file(wid)
        ret_code, output = execute_root_command(
            macro_path,
            ("mcmc", wid, wstart, wend, str(rundir.mcmc_workers_dir), str(best_params_file), eff_stride),
            log_f,
            config,
            timeout=eff_mcmc_timeout,
        )
        out_root = str(rundir.mcmc_workers_dir / f"mcmc_worker_{wid}.root")
        n_draws = wend - wstart
        return {"worker_id": wid, "ret_code": ret_code, "output_file": out_root, "entries": n_draws}

    start_time = time.time()
    try:
        with create_progress_bar(
            f"{config.dataset.t_bin or 'MCMC'}",
            total=len(worker_tasks),
            force_plain=bool(tag),
        ) as (prog, task_id):
            with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as executor:
                futures = [executor.submit(run_worker_task, task) for task in worker_tasks]
                for f in concurrent.futures.as_completed(futures):
                    res = f.result()
                    if prog is not None and task_id is not None:
                        prog.update(
                            task_id,
                            advance=1,
                            info=f"worker {res['worker_id']} ({res['entries']} draws, rc={res['ret_code']})",
                        )
                    else:
                        print(f"{tag}[Worker {res['worker_id']}] Completed {res['entries']} entries (exit {res['ret_code']})")
                    if Path(res["output_file"]).is_file():
                        worker_outputs.append(res["output_file"])
    finally:
        _cleanup_empty_gen_bru_amps(macro_path)

    elapsed = time.time() - start_time
    print(f"\n{tag}[OK] All MCMC workers finished in {elapsed:.1f}s.")

    # Merge worker outputs using hadd
    if len(worker_outputs) == 0:
        raise RuntimeError("No MCMC worker root files were generated.")

    print(f"{tag}[Merge] Merging {len(worker_outputs)} root files with hadd -> {out_file}...")
    rootsys = resolve_rootsys(config)
    thisroot = Path(rootsys) / "bin" / "thisroot.sh"
    inputs_str = " ".join(shlex.quote(w) for w in worker_outputs)
    if thisroot.is_file():
        hadd_cmd = ["bash", "-c", f'source "{thisroot}" && hadd -f "{out_file}" {inputs_str}']
    else:
        hadd_cmd = ["hadd", "-f", str(out_file)] + worker_outputs
    hadd_env = get_root_subprocess_env(config)
    hadd_res = subprocess.run(hadd_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=hadd_env)
    if hadd_res.returncode != 0:
        print("[WARNING] hadd output:\n", hadd_res.stderr)
        raise RuntimeError(f"hadd failed with exit code {hadd_res.returncode}")

    print(f"{tag}[SUCCESS] Successfully created merged MCMC propagation results: {out_file}")

    # Generate full diagnostics and plots with MCMC error bands
    print(f"{tag}[Plot] Generating amplitude diagnostic plots and MCMC posterior bands...")
    try:
        with _mcmc_plot_lock:
            diag_res = run_all_diagnostics_and_plots(config, rundir)
        print(f"{tag}[OK] Generated amplitude plots and updated diagnostics in: {rundir.plots_dir}")
    except Exception as e:
        print(f"{tag}[WARNING] Diagnostic plot generation encountered: {e}")

    return {"output_file": str(out_file), "merged_workers": len(worker_outputs), "rundir": rundir}


def run_mcmc_propagation_tbins(
    config: FitConfig,
    tbins: Optional[List[str]] = None,
    best_params_file: Optional[str] = None,
    n_workers: Optional[int] = None,
    target_entries: Optional[int] = None,
    max_entries: Optional[int] = None,
    stride: Optional[int] = None,
    auto_stride: Optional[bool] = None,
    output_file: Optional[str] = None,
    run_dir: Optional[str] = None,
    n_tbin_workers: Optional[int] = None,
    timeout: Optional[int] = None,
) -> Dict[str, Any]:
    """
    Run parallel MCMC posterior uncertainty propagation concurrently across multiple t-bins.
    """
    import concurrent.futures

    req_entries = target_entries if target_entries is not None else max_entries
    tbins_list = tbins if tbins is not None else config.dataset.get_t_bins()
    if len(tbins_list) <= 1:
        single_cfg = copy.deepcopy(config)
        if tbins_list:
            single_cfg.dataset.t_bin = tbins_list[0]
        return run_mcmc_propagation(
            single_cfg,
            best_params_file=best_params_file,
            n_workers=n_workers,
            target_entries=req_entries,
            stride=stride,
            auto_stride=auto_stride,
            output_file=output_file,
            run_dir=run_dir,
            timeout=timeout,
        )

    # Ensure C++ ACLiC shared libraries are compiled before MCMC workers start
    ensure_aclic_updated(config)

    half_cpus = get_default_max_workers()
    max_tbin_workers = (
        n_tbin_workers
        or getattr(config.mcmc_propagation, "n_tbin_workers", None)
        or getattr(config.multi_start, "n_tbin_workers", None)
        or min(len(tbins_list), half_cpus)
    )
    max_tbin_workers = max(1, min(len(tbins_list), max_tbin_workers, half_cpus))

    effective_workers = n_workers
    if effective_workers is None:
        cfg_workers = getattr(config.mcmc_propagation, "n_workers", None) or half_cpus
        effective_workers = min(cfg_workers, max(1, half_cpus // max_tbin_workers))

    from common.ui import create_progress_bar, print_header, print_table

    print_header(
        "Moments2Amplitudes MCMC Propagation",
        subtitle="\n".join([
            f"Project:       {config.project.name}",
            f"t-Bins ({len(tbins_list)}):    {', '.join(tbins_list)}",
            f"Execution:     {max_tbin_workers} concurrent t-bins | {effective_workers} workers/t-bin",
            f"Input Dir:     {config.dataset.moments_dir}",
            f"Output Dir:    {run_dir or config.multi_start.output_dir or 'runs'}",
        ]),
        style="blue",
    )

    repo_root = get_repo_root()

    def run_single_tbin_mcmc(t_name: str) -> Dict[str, Any]:
        cfg_t = copy.deepcopy(config)
        cfg_t.dataset.t_bin = t_name
        if cfg_t.mcmc_propagation.mcmc_tree_path:
            cfg_t.mcmc_propagation.mcmc_tree_path = resolve_mcmc_tree_path(
                cfg_t.mcmc_propagation.mcmc_tree_path, t_name
            )

        t_rundir = get_run_directory(cfg_t, run_dir)
        t_best_params = None
        if best_params_file:
            t_best_params = str(resolve_init_file_for_tbin(best_params_file, t_name, repo_root))
        elif t_rundir.nominal_best_root.is_file():
            t_best_params = str(t_rundir.nominal_best_root)
        elif (t_rundir.root / "central_best_params.root").is_file():
            t_best_params = str(t_rundir.root / "central_best_params.root")

        t_outfile = None
        if output_file:
            t_outfile = output_file.replace("{t_bin}", t_name).replace("{tbin}", t_name)

        res = run_mcmc_propagation(
            cfg_t,
            best_params_file=t_best_params,
            n_workers=effective_workers,
            target_entries=req_entries,
            stride=stride,
            auto_stride=auto_stride,
            output_file=t_outfile,
            run_dir=str(t_rundir.root),
            tag=f"[{t_name}]",
            timeout=timeout,
        )
        res["t_bin"] = t_name
        return res

    results_by_tbin: Dict[str, Dict[str, Any]] = {}
    with create_progress_bar("MCMC t-bins", total=len(tbins_list)) as (prog, task_id):
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_tbin_workers) as executor:
            future_to_tbin = {executor.submit(run_single_tbin_mcmc, t): t for t in tbins_list}
            for future in concurrent.futures.as_completed(future_to_tbin):
                t_name = future_to_tbin[future]
                try:
                    res = future.result()
                    results_by_tbin[t_name] = res
                    if prog is not None and task_id is not None:
                        prog.update(task_id, advance=1, info=f"[bold green]✓ {t_name}[/bold green]")
                except Exception as e:
                    if prog is not None and task_id is not None:
                        prog.update(task_id, advance=1, info=f"[bold red]✗ {t_name}[/bold red]")
                    else:
                        print(f"[ERROR] [{t_name}] MCMC propagation failed: {e}")
                    results_by_tbin[t_name] = {"t_bin": t_name, "error": str(e)}

    # Summary across t-bins
    all_success = True
    summary_rows = []
    for t_name in tbins_list:
        res = results_by_tbin.get(t_name, {})
        succ = "output_file" in res
        if not succ:
            all_success = False
        status_str = "[bold green]✓ SUCCESS[/bold green]" if succ else "[bold red]✗ FAILED[/bold red]"
        out_f = res.get("output_file", res.get("error", "-"))
        summary_rows.append((t_name, status_str, out_f))
    print_table(
        f"Parallel MCMC Propagation Summary ({len(tbins_list)} t-bins)",
        ["t-bin", "Status", "MCMC Output File"],
        summary_rows,
        col_styles=["bold cyan", None, "dim"],
        justify=["left", "center", "left"],
    )

    return {
        "success": all_success,
        "tbins": results_by_tbin,
    }


