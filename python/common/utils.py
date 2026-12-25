"""
Shared physics/formatting helpers used across both `mom2amp` and `momentfit`.
"""

from __future__ import annotations

import re
from typing import Any, Dict, List, Optional, Tuple


_PARTICLE_LATEX_MAP: Dict[str, str] = {
    "eta": r"\eta",
    "etaprime": r"\eta'",
    "eta'": r"\eta'",
    "etap": r"\eta'",
    "eta_prime": r"\eta'",
    "pi0": r"\pi^0",
    "pi+": r"\pi^+",
    "pip": r"\pi^+",
    "pi-": r"\pi^-",
    "pim": r"\pi^-",
    "pi": r"\pi",
    "k0s": r"K_S^0",
    "ks": r"K_S^0",
    "k0l": r"K_L^0",
    "kl": r"K_L^0",
    "k0": r"K^0",
    "k+": r"K^+",
    "kp": r"K^+",
    "k-": r"K^-",
    "km": r"K^-",
    "k": r"K",
    "omega": r"\omega",
    "phi": r"\phi",
    "rho0": r"\rho^0",
    "rho+": r"\rho^+",
    "rho-": r"\rho^-",
    "rho": r"\rho",
    "pbar": r"\bar{p}",
    "proton": r"p",
    "p": r"p",
    "n": r"n",
    "gamma": r"\gamma",
}

_SYSTEM_TOKEN_RE = re.compile(
    r"eta(?:prime|_prime|'|p(?![i]))|"
    r"pi[0+-]|pi[pm](?=$|[^a-z])|pi|"
    r"k0?[sl]|k[0+-]|k[pm](?=$|[^a-z])|k|"
    r"omega|phi|rho[0+-]|rho|pbar|proton|gamma|p|n",
    re.IGNORECASE,
)


def format_particle_latex(name: str) -> str:
    """Format a particle name (e.g. 'Eta', 'Pi0', 'K+') into matplotlib LaTeX."""
    raw = str(name or "").strip()
    if not raw:
        return ""
    key = raw.lower()
    if key in _PARTICLE_LATEX_MAP:
        return _PARTICLE_LATEX_MAP[key]
    escaped = raw.replace("_", r"\_")
    return rf"\mathrm{{{escaped}}}"


def _format_system_name_latex(name: str, default: str = r"\eta\pi^0") -> str:
    """Parse a system identifier like 'EtaPi0' or 'Pi0Pi0' into LaTeX particles."""
    raw = str(name or "").strip()
    if not raw:
        return default
    matches = list(_SYSTEM_TOKEN_RE.finditer(raw))
    if matches:
        remainder_parts: List[str] = []
        cursor = 0
        for m in matches:
            remainder_parts.append(raw[cursor:m.start()])
            cursor = m.end()
        remainder_parts.append(raw[cursor:])
        residual = re.sub(r"[\s_\-/]+", "", "".join(remainder_parts))
        if not residual:
            return "".join(format_particle_latex(m.group(0)) for m in matches)
    escaped = raw.replace("_", r"\_")
    return rf"\mathrm{{{escaped}}}"


def format_system_particles_latex(
    system_or_config: Optional[Any] = None,
    *,
    default: str = r"\eta\pi^0",
) -> str:
    """Return LaTeX particle string (e.g. r'\\pi^0\\pi^0') from config, system, or string."""
    if system_or_config is None:
        return default
    if isinstance(system_or_config, str):
        return _format_system_name_latex(system_or_config, default=default)

    system = getattr(system_or_config, "system", None)
    if system is None:
        analysis = getattr(system_or_config, "analysis", None)
        if analysis is not None:
            system = getattr(analysis, "subsystem", None)
        elif hasattr(system_or_config, "subsystem"):
            system = getattr(system_or_config, "subsystem", None)
        else:
            system = system_or_config

    if system is None:
        return default
    if isinstance(system, str):
        return _format_system_name_latex(system, default=default)

    sys_name = str(getattr(system, "name", "") or "").strip()
    daughters = getattr(system, "daughters", None) or []
    daughter_names = [
        str(getattr(d, "name", "") or "").strip()
        for d in daughters
        if getattr(d, "name", None)
    ]
    is_default_daughters = [n.lower() for n in daughter_names] == ["eta", "pi0"]
    norm_sys = re.sub(r"[\s_-]+", "", sys_name).lower()
    if sys_name and (
        len(daughter_names) != 2
        or (is_default_daughters and norm_sys not in ("etapi0", "etapi", "pi0eta", "pieta"))
    ):
        return _format_system_name_latex(sys_name, default=default)
    if len(daughter_names) >= 2:
        return "".join(format_particle_latex(n) for n in daughter_names[:2])
    if sys_name:
        return _format_system_name_latex(sys_name, default=default)
    return default


def _format_mass_unit_latex(unit: Optional[str]) -> str:
    """Convert ROOT TLatex or plain-text mass units into matplotlib LaTeX."""
    raw = str(unit or "").strip()
    if not raw or raw in ("GeV/#it{c}^{2}", "GeV/c^2", "GeV/c2", r"\mathrm{GeV}/c^2"):
        return r"\mathrm{GeV}/c^2"
    if raw in ("MeV/#it{c}^{2}", "MeV/c^2", "MeV/c2", r"\mathrm{MeV}/c^2"):
        return r"\mathrm{MeV}/c^2"
    if raw == "GeV":
        return r"\mathrm{GeV}"
    if raw == "MeV":
        return r"\mathrm{MeV}"
    cleaned = re.sub(r"#it\{([^}]+)\}", r"\1", raw)
    cleaned = re.sub(r"\b(GeV|MeV|TeV|keV|eV)\b", r"\\mathrm{\1}", cleaned)
    return cleaned


def format_system_mass_label(
    system_or_config: Optional[Any] = None,
    *,
    symbol: str = "M",
    style: str = "parens",
    unit: Optional[str] = r"\mathrm{GeV}/c^2",
) -> str:
    """Format an invariant-mass axis label matching the configured system."""
    sys_tex = format_system_particles_latex(system_or_config)
    unit_tex = _format_mass_unit_latex(unit)
    expr = f"{symbol}({sys_tex})" if style == "parens" else f"{symbol}_{{{sys_tex}}}"
    return rf"${expr}\ [{unit_tex}]$"


# Known canonical GlueX -t bins (single source of truth)
STANDARD_TBIN_RANGES: Dict[str, Tuple[float, float]] = {
    "t010020": (0.10, 0.20),
    "t020032": (0.20, 0.325),
    "t032050": (0.325, 0.50),
    "t050075": (0.50, 0.75),
    "t075100": (0.75, 1.00),
}
STANDARD_TBINS: List[str] = list(STANDARD_TBIN_RANGES.keys())
TBIN_INDEX_TO_NAME: Dict[int, str] = {i: name for i, name in enumerate(STANDARD_TBINS)}
TBIN_NAME_TO_INDEX: Dict[str, int] = {name: i for i, name in enumerate(STANDARD_TBINS)}


def parse_t_bin_from_string(text: str) -> Optional[Tuple[float, float]]:
    """
    Parse (t_min, t_max) in GeV^2 from canonical strings or directory names:
    - t010020 -> (0.10, 0.20)
    - t020032 -> (0.20, 0.325)
    - t032050 -> (0.325, 0.50)
    - t050075 -> (0.50, 0.75)
    - t075100 -> (0.75, 1.00)
    - 0.1:0.2 or 0.1_0.2 -> (0.1, 0.2)
    """
    if not text:
        return None

    for k, v in STANDARD_TBIN_RANGES.items():
        if k in text.lower():
            return v

    # Regex for t(\d+)_(\d+) or t(\d{3})(\d{3})
    m_six = re.search(r"t(\d{3})(\d{3})", text)
    if m_six:
        v1 = int(m_six.group(1)) / 100.0 if int(m_six.group(1)) < 100 else int(m_six.group(1)) / 1000.0
        v2 = int(m_six.group(2)) / 100.0 if int(m_six.group(2)) < 100 else int(m_six.group(2)) / 1000.0
        return (v1, v2)

    # Regex for float:float or float_float
    m_pair = re.search(r"(\d+\.\d+)[:_\-](\d+\.\d+)", text)
    if m_pair:
        return (float(m_pair.group(1)), float(m_pair.group(2)))

    return None
