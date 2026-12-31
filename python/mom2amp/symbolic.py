"""
Symbolic amplitude modeling and C++17 code generation using SymPy and AmpForm.

Provides a unified symbolic AST for mass-dependent lineshapes (relativistic
Breit-Wigner, generalized N-channel Flatte, and subtracted dispersive /
Chew-Mandelstam coupled-channel propagators) that compiles to both:
  1. C++17 evaluator snippets for ``MassDependentFunction::SetCustomFormula``
  2. LaTeX equations for fit summaries and technical notes.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

try:
    import sympy as sp
    from sympy.printing.cxx import CXX17CodePrinter

    HAS_SYMPY = True
except ImportError:
    sp = None  # type: ignore[assignment]
    CXX17CodePrinter = None  # type: ignore[assignment]
    HAS_SYMPY = False

try:
    import ampform  # noqa: F401
    from ampform.dynamics import (
        BlattWeisskopfSquared,
        BreakupMomentumSquared,
        SimpleBreitWigner,
    )

    HAS_AMPFORM = True
except ImportError:
    BlattWeisskopfSquared = None  # type: ignore[assignment]
    BreakupMomentumSquared = None  # type: ignore[assignment]
    SimpleBreitWigner = None  # type: ignore[assignment]
    HAS_AMPFORM = False


try:
    from particle import Particle as _PDGParticle

    HAS_PARTICLE = True
except ImportError:
    _PDGParticle = None  # type: ignore[assignment]
    HAS_PARTICLE = False


def get_pdg_mass(identifier: int | str) -> float:
    """
    Look up a meson mass (in GeV/c^2) from the PDG ``particle`` library.

    Accepts either a PDG ID (e.g. 221 for eta, 111 for pi0) or a particle name
    (e.g. "eta", "pi0", "K+", "K0", "eta'(958)").
    """
    if not HAS_PARTICLE:
        raise ImportError(
            "The 'particle' package is required for PDG mass lookup. "
            "Install it in the py312 environment (`pixi install` or `pip install 'moments2amplitudes[symbolic]'`)."
        )
    p = (
        _PDGParticle.from_pdgid(identifier)
        if isinstance(identifier, int)
        else _PDGParticle.from_name(identifier)
    )
    if p.mass is None:
        raise ValueError(f"PDG particle '{identifier}' has no tabulated mass.")
    return float(p.mass) / 1000.0


# Canonical PDG meson masses (GeV/c^2) sourced dynamically from `particle`
_FALLBACK_MASSES = {
    221: 0.547862,    # eta
    111: 0.1349768,   # pi0
    321: 0.493677,    # K+
    311: 0.497611,    # K0
    331: 0.95778,     # eta'(958)
}


def _pdg_mass_or_fallback(pdgid: int) -> float:
    return get_pdg_mass(pdgid) if HAS_PARTICLE else _FALLBACK_MASSES[pdgid]


MASS_ETA = _pdg_mass_or_fallback(221)
MASS_PI0 = _pdg_mass_or_fallback(111)
MASS_K_PLUS = _pdg_mass_or_fallback(321)
MASS_K_ZERO = _pdg_mass_or_fallback(311)
MASS_ETA_PRIME = _pdg_mass_or_fallback(331)


@dataclass(frozen=True)
class ChannelSpec:
    """Two-body decay channel definition for coupled-channel lineshapes."""

    name: str
    m1: float
    m2: float
    coupling_param: str
    weight: float = 1.0  # e.g. 0.5 for split K+K- / K0K0bar isospin-averaged channels


def is_sympy_available() -> bool:
    """Return True if SymPy is importable."""
    return HAS_SYMPY


def is_ampform_available() -> bool:
    """Return True if both SymPy and AmpForm are importable."""
    return HAS_SYMPY and HAS_AMPFORM


def require_sympy() -> None:
    if not HAS_SYMPY:
        raise ImportError(
            "SymPy is required for symbolic amplitude code generation. "
            "Install it in the py312 environment (`pixi install` or `pip install 'moments2amplitudes[symbolic]'`)."
        )


def require_ampform() -> None:
    require_sympy()
    if not HAS_AMPFORM:
        raise ImportError(
            "AmpForm is required for ampform.dynamics amplitude builders. "
            "Install it in the py312 environment (`pixi install` or `pip install 'moments2amplitudes[symbolic]'`)."
        )


def a0_980_channels(split_kk: bool = False) -> List[ChannelSpec]:
    """
    Default coupled-channel specification for a0(980) -> eta pi0, K Kbar, eta' pi0.

    When ``split_kk=True``, splits K Kbar into equal-weight K+K- and K0K0bar
    channels (each weighted 0.5 so total g_KK^2 matches the single-channel case).
    """
    if split_kk:
        return [
            ChannelSpec("etapi", MASS_ETA, MASS_PI0, "g_etapi"),
            ChannelSpec("kpkm", MASS_K_PLUS, MASS_K_PLUS, "g_KK", weight=0.5),
            ChannelSpec("k0k0b", MASS_K_ZERO, MASS_K_ZERO, "g_KK", weight=0.5),
            ChannelSpec("etaprimepi", MASS_ETA_PRIME, MASS_PI0, "g_etaprimepi"),
        ]
    return [
        ChannelSpec("etapi", MASS_ETA, MASS_PI0, "g_etapi"),
        ChannelSpec("KK", MASS_K_PLUS, MASS_K_PLUS, "g_KK"),
        ChannelSpec("etaprimepi", MASS_ETA_PRIME, MASS_PI0, "g_etaprimepi"),
    ]


def two_body_rho_complex(s_expr, m1: float, m2: float):
    """
    Analytic two-body phase-space factor rho(s) = sqrt((1 - s_+/s)(1 - s_-/s)).

    Evaluates as real positive above threshold s > (m1+m2)^2 and continues
    smoothly into pure imaginary below threshold on the physical sheet
    (with small +i*eps regulator handled numerically in C++).
    """
    require_sympy()
    s_plus = (m1 + m2) ** 2
    s_minus = (m1 - m2) ** 2
    return sp.sqrt((1 - s_plus / s_expr) * (1 - s_minus / s_expr))


def chew_mandelstam_sigma(s_expr, m1: float, m2: float):
    """
    Closed-form two-body Chew-Mandelstam self-energy Sigma(s; m1, m2).

    Normalized so that above threshold s > (m1 + m2)^2:
        Im[Sigma(s)] = rho(s) = 2 * q(s) / sqrt(s)
    Matches the standard dispersion relation representation (up to an additive
    real constant removed by subtraction at s = M0^2).
    """
    require_sympy()
    m1_s = sp.Float(m1)
    m2_s = sp.Float(m2)
    s_plus = (m1_s + m2_s) ** 2
    s_minus = (m1_s - m2_s) ** 2
    rho = sp.sqrt((1 - s_plus / s_expr) * (1 - s_minus / s_expr))
    # Standard JPAC / Basdevant-Berger Chew-Mandelstam form:
    # With s = m^2 + i*eps and xi = 1 - (m1^2 + m2^2)/s:
    # above threshold xi > rho > 0 so (rho - xi)/(rho + xi) < 0 with Im > 0,
    # giving Im[log((rho - xi)/(rho + xi))] = +pi and therefore Im[Sigma(s)] = +rho(s).
    xi = 1 - (m1_s**2 + m2_s**2) / s_expr
    log_term = rho * sp.log((rho - xi) / (rho + xi))
    if abs(m1 - m2) > 1e-12:
        diff_term = xi * ((m2_s - m1_s) / (m1_s + m2_s)) * sp.log(m2_s / m1_s)
        sigma = (log_term + diff_term) / sp.pi
        # Subtract at threshold s_thr = (m1 + m2)^2 so Re[Sigma_c(s_thr)] = 0 identically.
        xi_thr = 1 - (m1_s**2 + m2_s**2) / s_plus
        sub_thr = xi_thr * ((m2_s - m1_s) / (m1_s + m2_s)) * sp.log(m2_s / m1_s) / sp.pi
        return sigma - sub_thr
    return log_term / sp.pi


def build_breit_wigner_expr(
    mass_name: str = "mass",
    k_name: str = "k",
    m0_name: str = "Mass",
    width_name: str = "Width",
    phase_name: Optional[str] = None,
    *,
    peak_normalized: bool = False,
):
    """Build a symbolic relativistic Breit-Wigner using ``ampform.dynamics.SimpleBreitWigner``."""
    require_ampform()
    m = sp.Symbol(mass_name, real=True, positive=True)
    k = sp.Symbol(k_name, real=True)
    m0 = sp.Symbol(m0_name, real=True, positive=True)
    w0 = sp.Symbol(width_name, real=True, positive=True)

    expr = k * SimpleBreitWigner(
        s=m**2,
        mass=m0,
        width=w0,
        numerator="mass-width" if peak_normalized else "unity",
    )
    if phase_name:
        phase = sp.Symbol(phase_name, real=True)
        expr = expr * sp.exp(sp.I * phase)
    return expr


def build_barrier_breit_wigner_expr(
    mass_name: str = "mass",
    k_name: str = "k",
    m0_name: str = "Mass",
    width_name: str = "Width",
    phase_name: Optional[str] = None,
    *,
    angular_momentum: int = 2,
    m1: float = MASS_ETA,
    m2: float = MASS_PI0,
    meson_radius: float = 5.0677,
    dynamic_width: bool = True,
    peak_normalized: bool = False,
):
    """
    Build a relativistic Breit-Wigner with Blatt-Weisskopf centrifugal barrier
    factor using ``ampform.dynamics.BlattWeisskopfSquared`` and ``BreakupMomentumSquared``.

    Supports dynamic or constant width and optional ``M0 * Gamma0`` peak normalization.
    """
    require_ampform()
    m = sp.Symbol(mass_name, real=True, positive=True)
    k = sp.Symbol(k_name, real=True)
    m0 = sp.Symbol(m0_name, real=True, positive=True)
    w0 = sp.Symbol(width_name, real=True, positive=True)
    s = m**2
    s0 = m0**2
    m1_f, m2_f = sp.Float(m1), sp.Float(m2)
    r_f = sp.Float(meson_radius)

    q_sq = BreakupMomentumSquared(s, m1_f, m2_f).doit()
    q0_sq = BreakupMomentumSquared(s0, m1_f, m2_f).doit()
    q = sp.sqrt(q_sq)
    q0 = sp.sqrt(q0_sq)

    bw_sq = BlattWeisskopfSquared(q_sq * r_f**2, angular_momentum=angular_momentum).doit()
    bw0_sq = BlattWeisskopfSquared(q0_sq * r_f**2, angular_momentum=angular_momentum).doit()
    barrier_ratio = sp.sqrt(bw_sq / bw0_sq)

    gamma = w0 * (m0 / m) * (q / q0) * (bw_sq / bw0_sq) if dynamic_width else w0
    expr = k * barrier_ratio * SimpleBreitWigner(
        s=s,
        mass=m0,
        width=gamma,
        numerator="mass-width" if peak_normalized else "unity",
    )
    if peak_normalized and dynamic_width:
        # Scale peak numerator consistently to M0 * Gamma0 (not M0 * Gamma(s))
        expr = k * barrier_ratio * m0 * w0 * SimpleBreitWigner(
            s=s, mass=m0, width=gamma, numerator="unity"
        )
    if phase_name:
        phase = sp.Symbol(phase_name, real=True)
        expr = expr * sp.exp(sp.I * phase)
    return expr


def build_two_breit_wigner_expr(
    mass_name: str = "mass",
    *,
    k1_name: str = "k1",
    m1_name: str = "Mass1",
    w1_name: str = "Width1",
    phase1_name: Optional[str] = "phase1",
    k2_name: str = "k2",
    m2_name: str = "Mass2",
    w2_name: str = "Width2",
    phase2_name: Optional[str] = "phase2",
    barrier: bool = True,
    angular_momentum: int = 2,
    m1: float = MASS_ETA,
    m2: float = MASS_PI0,
    meson_radius: float = 5.0677,
    dynamic_width1: bool = True,
    peak_normalized1: bool = False,
    dynamic_width2: bool = False,
    peak_normalized2: bool = True,
):
    """Build a coherent sum of two (barrier or plain) Breit-Wigner resonances."""
    require_ampform()
    if barrier:
        bw1 = build_barrier_breit_wigner_expr(
            mass_name, k1_name, m1_name, w1_name, phase1_name,
            angular_momentum=angular_momentum, m1=m1, m2=m2, meson_radius=meson_radius,
            dynamic_width=dynamic_width1, peak_normalized=peak_normalized1,
        )
        bw2 = build_barrier_breit_wigner_expr(
            mass_name, k2_name, m2_name, w2_name, phase2_name,
            angular_momentum=angular_momentum, m1=m1, m2=m2, meson_radius=meson_radius,
            dynamic_width=dynamic_width2, peak_normalized=peak_normalized2,
        )
    else:
        bw1 = build_breit_wigner_expr(
            mass_name, k1_name, m1_name, w1_name, phase1_name,
            peak_normalized=peak_normalized1,
        )
        bw2 = build_breit_wigner_expr(
            mass_name, k2_name, m2_name, w2_name, phase2_name,
            peak_normalized=peak_normalized2,
        )
    return bw1 + bw2


def build_flatte_bw_expr(
    channels: Sequence[ChannelSpec],
    mass_name: str = "mass",
    *,
    dispersive: bool = True,
    k_fl_name: str = "k_fl",
    m_fl_name: str = "MassFlatte",
    phase_fl_name: Optional[str] = "phase_flatte",
    k_bw_name: str = "k_bw",
    m_bw_name: str = "MassBW",
    w_bw_name: str = "WidthBW",
    phase_bw_name: Optional[str] = "phase_bw",
    bw_peak_normalized: bool = False,
    include_phase_space_prefactor: bool = False,
):
    """
    Build a coherent sum of an N-channel Flatté (standard or dispersive
    Chew-Mandelstam) and a relativistic Breit-Wigner (e.g. a0(980) + a0(1450)).
    """
    require_ampform()
    fl_builder = build_dispersive_flatte_expr if dispersive else build_flatte_expr
    fl = fl_builder(
        channels=channels,
        mass_name=mass_name,
        k_name=k_fl_name,
        m0_name=m_fl_name,
        phase_name=phase_fl_name,
        include_phase_space_prefactor=include_phase_space_prefactor,
    )
    bw = build_breit_wigner_expr(
        mass_name=mass_name,
        k_name=k_bw_name,
        m0_name=m_bw_name,
        width_name=w_bw_name,
        phase_name=phase_bw_name,
        peak_normalized=bw_peak_normalized,
    )
    return fl + bw


def parse_kmatrix_ratios(
    raw_ratio_items: Sequence[tuple],
    pole_names: Sequence[str],
) -> tuple:
    """
    Split parsed ``r_<key>=<val>`` tokens into:
      - ``shared_ratios``: ``{ch_name: ratio}`` (applies to all poles unless overridden)
      - ``pole_ratios``:   ``{pole_name: {ch_name: ratio}}`` (per-pole override via ``r_<ch>_<pole>=<val>``)
    """
    shared: Dict[str, float] = {}
    per_pole: Dict[str, Dict[str, float]] = {}
    sorted_poles = sorted(pole_names, key=len, reverse=True)
    for key_after_r, val in raw_ratio_items:
        matched_pole = None
        matched_ch = None
        for pn in sorted_poles:
            suffix = f"_{pn}"
            if key_after_r.endswith(suffix) and len(key_after_r) > len(suffix):
                matched_pole = pn
                matched_ch = key_after_r[: -len(suffix)]
                break
        if matched_pole is not None and matched_ch:
            per_pole.setdefault(matched_pole, {})[matched_ch] = float(val)
        else:
            shared[key_after_r] = float(val)
    return shared, per_pole


def build_kmatrix_pvector_expr(
    channels: Sequence[ChannelSpec],
    pole_names: Sequence[str],
    output_channel_index: int = 0,
    mass_name: str = "mass",
    *,
    angular_momentum: int = 0,
    meson_radius: float = 5.0677,
    use_chew_mandelstam: bool = True,
    phase_name: Optional[str] = None,
    pole_phase_names: Optional[Sequence[Optional[str]]] = None,
    channel_coupling_ratios: Optional[Dict[str, float]] = None,
    pole_channel_coupling_ratios: Optional[Dict[str, Dict[str, float]]] = None,
    ref_channel_index: int = 0,
    pvec_poly_order: int = -1,
    pvec_m_threshold: Optional[float] = None,
    pvec_m_expansion: float = 1.20,
    include_phase_space_prefactor: bool = False,
):
    """
    Build a unitary coupled-channel K-matrix / P-vector amplitude using
    ``ampform.dynamics.kmatrix.RelativisticPVector.formulate``:

        K_ab(s) = sum_R  (g_{R,a}(s) * g_{R,b}(s)) / (M_R^2 - s)
        P_a(s)  = sum_R  (beta_R * g_{R,a}(s)) / (M_R^2 - s)
        F(s)    = [I - i * K(s) * rho(s)]^{-1} P(s)

    When ``angular_momentum > 0``, weights each channel coupling by the
    Blatt-Weisskopf centrifugal barrier factor ``B_L(q_a(s), R)`` from
    ``ampform.dynamics`` so P-wave (~q) and D-wave (~q^2) obey proper
    threshold behavior.

    When ``use_chew_mandelstam=True``, substitutes ``rho_a -> -i * Sigma_a(s)``
    with the subtracted Chew-Mandelstam self-energy (``Im Sigma_a = +rho_a``
    above threshold) so ``I - i*K*rho == I - K*Sigma``. When ``False``,
    uses ``ampform.dynamics.phasespace.PhaseSpaceFactorComplex`` (with the
    ``2q/sqrt(s)`` convention matching ``two_body_rho_complex``).

    Returns ``F[output_channel_index]`` (optionally multiplied by
    ``sqrt(Re rho_out)`` and ``exp(i * phase)``).
    """
    require_ampform()
    from ampform.dynamics.kmatrix import RelativisticPVector

    n_ch = len(channels)
    if n_ch == 0:
        raise ValueError("channels must be non-empty for K-matrix / P-vector builder.")
    if not pole_names:
        raise ValueError("pole_names must be non-empty for K-matrix / P-vector builder.")
    if not (0 <= ref_channel_index < n_ch):
        raise ValueError(f"ref_channel_index={ref_channel_index} out of range for {n_ch} channels.")

    m = sp.Symbol(mass_name, real=True, positive=True)
    s = m**2
    r_f = sp.Float(meson_radius)

    # Diagonal phase-space / self-energy vector and optional Blatt-Weisskopf barrier B_L(q_a(s), R)
    # Uses AmpForm's RelativisticPVector convention: F = [I - i * K * rho]^{-1} P
    rho_list = []
    barriers = []
    for ch in channels:
        if use_chew_mandelstam:
            # RelativisticPVector uses [I - i*K*rho]^{-1} P, so rho = -i*Sigma gives [I - K*Sigma]^{-1} P
            rho_list.append(-sp.I * sp.Float(ch.weight) * chew_mandelstam_sigma(s, ch.m1, ch.m2))
        else:
            rho_list.append(sp.Float(ch.weight) * two_body_rho_complex(s, ch.m1, ch.m2))
        if angular_momentum > 0:
            q_sq = BreakupMomentumSquared(s, sp.Float(ch.m1), sp.Float(ch.m2)).doit()
            b_sq = BlattWeisskopfSquared(q_sq * r_f**2, angular_momentum=angular_momentum).doit()
            # AmpForm normalizes B_L^2(z^2=1) = 1 (so B_1^2 -> 2, B_2^2 -> 13 as z -> inf).
            # Divide by the asymptotic limit B_L^2(inf) = sum(coeffs) so B_L^2 in [0, 1]
            # without sub-threshold q0 singularities and without inflating P/D widths by 2x/13x.
            b_inf_sq = sp.limit(
                BlattWeisskopfSquared(sp.Symbol("_z2", positive=True), angular_momentum=angular_momentum).doit(),
                sp.Symbol("_z2", positive=True),
                sp.oo,
            )
            barriers.append(sp.sqrt(b_sq / b_inf_sq))
        else:
            barriers.append(sp.Integer(1))

    # Reference AmpForm RelativisticPVector equation [I - i*K*rho]^{-1} P,
    # solved directly with LUsolve to avoid exponential xreplace blowup on 3x3 Chew-Mandelstam logs.
    _ = RelativisticPVector  # ensure ampform.dynamics.kmatrix is imported & available
    k_mat = sp.zeros(n_ch, n_ch)
    p_vec = sp.zeros(n_ch, 1)
    for i, rname in enumerate(pole_names):
        m_r = sp.Symbol(f"Mass_{rname}", real=True, positive=True)
        beta_r = sp.Symbol(f"beta_{rname}", real=True)
        if pole_phase_names and i < len(pole_phase_names) and pole_phase_names[i]:
            beta_r = beta_r * sp.exp(sp.I * sp.Symbol(pole_phase_names[i], real=True))
        denom = m_r**2 - s
        ref_ch = channels[ref_channel_index].name
        g_vec = []
        for a, ch in enumerate(channels):
            ratio_val: Optional[float] = None
            if ch.name != ref_ch:
                if (
                    pole_channel_coupling_ratios
                    and rname in pole_channel_coupling_ratios
                    and ch.name in pole_channel_coupling_ratios[rname]
                ):
                    ratio_val = pole_channel_coupling_ratios[rname][ch.name]
                elif channel_coupling_ratios and ch.name in channel_coupling_ratios:
                    ratio_val = channel_coupling_ratios[ch.name]
            if ratio_val is not None:
                g_sym = sp.Float(ratio_val) * sp.Symbol(f"g_{rname}_{ref_ch}", real=True)
            else:
                g_sym = sp.Symbol(f"g_{rname}_{ch.name}", real=True)
            g_vec.append(g_sym * barriers[a])
        for a in range(n_ch):
            p_vec[a, 0] += (beta_r * g_vec[a]) / denom
            for b in range(n_ch):
                k_mat[a, b] += (g_vec[a] * g_vec[b]) / denom

    # Optional direct nonresonant production polynomial inside P_out(s) for strict unitarity
    if pvec_poly_order >= 0:
        ch_out = channels[output_channel_index]
        m_thr = pvec_m_threshold if pvec_m_threshold is not None else (ch_out.m1 + ch_out.m2)
        s_thr = sp.Float(m_thr**2)
        s_exp = sp.Float(pvec_m_expansion**2)
        sqrt_s_diff = sp.sqrt(s - s_thr)
        sqrt_exp_diff = sp.sqrt(s_exp - s_thr)
        z_var = (sqrt_s_diff - sqrt_exp_diff) / (sqrt_s_diff + sqrt_exp_diff)
        direct_bg = sp.Integer(0)
        for n in range(pvec_poly_order + 1):
            c_re = sp.Symbol(f"re_{n}", real=True)
            c_im = sp.Symbol(f"im_{n}", real=True)
            direct_bg += (c_re + sp.I * c_im) * (z_var**n)
        p_vec[output_channel_index, 0] += direct_bg * barriers[output_channel_index]

    m_mat = sp.eye(n_ch) - sp.I * k_mat * sp.diag(*rho_list)
    f_vec = m_mat.LUsolve(p_vec)
    amp = f_vec[output_channel_index, 0]

    if include_phase_space_prefactor:
        ch_out = channels[output_channel_index]
        amp = sp.sqrt(sp.re(two_body_rho_complex(s, ch_out.m1, ch_out.m2))) * amp
    if phase_name:
        amp = amp * sp.exp(sp.I * sp.Symbol(phase_name, real=True))
    return amp


def make_numpy_evaluator(
    expr,
    parameters: Sequence[str],
    mass_name: str = "mass",
):
    """
    Compile a SymPy amplitude expression into a vectorized NumPy callable
    ``f(mass_array, *param_values) -> np.ndarray[complex128]``.

    Uses complex ``+i*eps`` promotion for ``mass^2`` so branch cuts match the
    generated C++17 evaluator identically in plots and cross-section integrals.
    """
    require_sympy()
    import numpy as np

    expanded = expr.doit() if hasattr(expr, "doit") else expr
    m_sym = sp.Symbol(mass_name, real=True, positive=True)
    p_syms = [sp.Symbol(name, real=True) for name in parameters]
    fn = sp.lambdify((m_sym, *p_syms), expanded, modules="numpy")

    def _eval(mass, *param_vals):
        m_arr = np.asarray(mass, dtype=np.complex128)
        m_reg = np.sqrt(m_arr * m_arr + 1e-12j)
        return np.asarray(fn(m_reg, *param_vals), dtype=np.complex128)

    return _eval


def build_flatte_expr(
    channels: Sequence[ChannelSpec],
    mass_name: str = "mass",
    k_name: str = "k",
    m0_name: str = "Mass",
    phase_name: Optional[str] = None,
    *,
    include_phase_space_prefactor: bool = True,
):
    """
    Build a generalized N-channel Flatté amplitude with analytic continuation
    of rho_alpha(s) below threshold (no unphysical truncation to 0).
    """
    require_sympy()
    m = sp.Symbol(mass_name, real=True, positive=True)
    k = sp.Symbol(k_name, real=True)
    m0 = sp.Symbol(m0_name, real=True, positive=True)
    s = m**2

    self_energy = sp.Integer(0)
    for ch in channels:
        g_sym = sp.Symbol(ch.coupling_param, real=True)
        rho_ch = two_body_rho_complex(s, ch.m1, ch.m2)
        self_energy += sp.Float(ch.weight) * (g_sym**2) * rho_ch

    amp = k / (m0**2 - s - sp.I * self_energy)
    if include_phase_space_prefactor and channels:
        rho_prod = two_body_rho_complex(s, channels[0].m1, channels[0].m2)
        amp = sp.sqrt(sp.re(rho_prod)) * amp
    if phase_name:
        phase = sp.Symbol(phase_name, real=True)
        amp = amp * sp.exp(sp.I * phase)
    return amp


def build_dispersive_flatte_expr(
    channels: Sequence[ChannelSpec],
    mass_name: str = "mass",
    k_name: str = "k",
    m0_name: str = "Mass",
    phase_name: Optional[str] = None,
    *,
    include_phase_space_prefactor: bool = True,
):
    """
    Build a subtracted dispersive (Chew-Mandelstam) N-channel propagator:

        A(s) = k / (M0^2 - s - sum_a w_a * g_a^2 * [Sigma_a(s) - Re Sigma_a(M0^2)])

    Subtracted at s = M0^2 so the bare pole position remains at M0 while
    retaining the full dispersive real shift and analytic threshold cusps
    (e.g. following BESIII PRD 95, 032002 / arXiv:1610.02479 for a0(980)).
    """
    require_sympy()
    m = sp.Symbol(mass_name, real=True, positive=True)
    k = sp.Symbol(k_name, real=True)
    m0 = sp.Symbol(m0_name, real=True, positive=True)
    s = m**2
    s0 = m0**2

    self_energy = sp.Integer(0)
    for ch in channels:
        g_sym = sp.Symbol(ch.coupling_param, real=True)
        sig_s = chew_mandelstam_sigma(s, ch.m1, ch.m2)
        sig_s0 = sp.re(chew_mandelstam_sigma(s0, ch.m1, ch.m2))
        self_energy += sp.Float(ch.weight) * (g_sym**2) * (sig_s - sig_s0)

    amp = k / (m0**2 - s - self_energy)
    if include_phase_space_prefactor and channels:
        rho_prod = two_body_rho_complex(s, channels[0].m1, channels[0].m2)
        amp = sp.sqrt(sp.re(rho_prod)) * amp
    if phase_name:
        phase = sp.Symbol(phase_name, real=True)
        amp = amp * sp.exp(sp.I * phase)
    return amp


def compile_sympy_to_cpp(
    expr,
    parameters: Sequence[str],
    mass_name: str = "mass",
    *,
    cse: bool = True,
) -> Tuple[List[str], str]:
    """
    Compile a SymPy complex amplitude expression into C++17 lines suitable for
    ``MassDependentFunction::SetCustomFormula``:
        ``(double mass, const std::vector<double>& p) -> std::complex<double>``.

    Uses ``sympy.printing.cxx.cxxcode`` with optional Common Subexpression
    Elimination (CSE) for fast evaluation inside ``Chi2Engine``.
    """
    require_sympy()
    # Expand unevaluated AmpForm dynamics expressions (e.g. SimpleBreitWigner)
    expanded = expr.doit() if hasattr(expr, "doit") else expr

    # Substitute mass^2 and Mass^2 with explicit complex +i*eps variables
    # so std::sqrt / std::log evaluate on the physical sheet across thresholds.
    s_sym = sp.Symbol("s_c")
    s0_sym = sp.Symbol("s0_c")
    m_sym = sp.Symbol(mass_name, real=True, positive=True)
    expanded = expanded.subs(m_sym**2, s_sym)
    for m0_cand in ("Mass", "M0", "M"):
        if m0_cand in parameters:
            expanded = expanded.subs(sp.Symbol(m0_cand, real=True, positive=True) ** 2, s0_sym)

    lines: List[str] = []
    for i, pname in enumerate(parameters):
        lines.append(f"const double {pname} = (p.size() > {i}) ? p[{i}] : 0.0;")
    lines.append(f"const std::complex<double> s_c({mass_name} * {mass_name}, 1e-12);")
    if s0_sym in expanded.free_symbols:
        m0_name = next((n for n in ("Mass", "M0", "M") if n in parameters), "Mass")
        lines.append(f"const std::complex<double> s0_c({m0_name} * {m0_name}, 1e-12);")

    # Custom C++17 printer supporting std::real / std::imag / complex I / float literals
    class _M2ACXX17Printer(CXX17CodePrinter):
        def _print_re(self, node):
            return f"std::real({self._print(node.args[0])})"

        def _print_im(self, node):
            return f"std::imag({self._print(node.args[0])})"

        def _print_Abs(self, node):
            return f"std::abs({self._print(node.args[0])})"

        def _print_ImaginaryUnit(self, _node):
            return "std::complex<double>(0.0, 1.0)"

        def _print_Integer(self, node):
            # Avoid `int +/- std::complex<double>` overload errors in C++17
            return f"{int(node.p)}.0"

        def _print_Pow(self, node):
            if node.exp == -1:
                return f"(1.0 / ({self._print(node.base)}))"
            if node.exp == sp.Rational(1, 2):
                return f"std::sqrt({self._print(node.base)})"
            if node.exp == sp.Rational(-1, 2):
                return f"(1.0 / std::sqrt({self._print(node.base)}))"
            return super()._print_Pow(node)

    printer = _M2ACXX17Printer()
    repls: List[Tuple[object, object]] = []
    final_expr = expanded
    if cse:
        repls, reduced = sp.cse(expanded, symbols=sp.numbered_symbols("_t"))
        final_expr = reduced[0]

    for sym, sub in repls:
        lines.append(f"const std::complex<double> {sym} = {printer.doprint(sub)};")

    expr_code = printer.doprint(final_expr)
    return lines, expr_code


def export_latex(expr) -> str:
    """Export a symbolic amplitude expression to LaTeX for fit reports."""
    require_sympy()
    return sp.latex(expr)


def describe_channels_latex(channels: Sequence[ChannelSpec]) -> Dict[str, str]:
    """Return a concise mapping of channel names to threshold masses for reports."""
    return {
        ch.name: f"m_1={ch.m1:.6f}, m_2={ch.m2:.6f}, w={ch.weight:g} ({ch.coupling_param})"
        for ch in channels
    }
