"""
Physical K-matrix pole finder on the complex sqrt(s)-plane.

Analytically continues the coupled-channel K-matrix denominator

    D(s) = det[I - i * K(s) * rho^{sheet}(s)] = 0

onto the nearest unphysical Riemann sheet (flipping open channels below the pole
by ``Sigma_c^{II}(s) = Sigma_c^{I}(s) - 2*i*rho_c(s)`` for Chew-Mandelstam, or
``rho_c^{II}(s) = -rho_c^{I}(s)`` for plain phase space), and solves for

    sqrt(s_pole) = M_pole - i * Gamma_pole / 2.

Works directly on ``logs_*/t*/fit/starts/fit_seed_*.log`` or ``nominal_best.root``.
"""

from __future__ import annotations

import cmath
import math
import re
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .config import load_config
from .coupled import _parse_kmatrix_spec
from .schema import FitConfig
from .symbolic import ChannelSpec


def _rho_complex(s: complex, m1: float, m2: float) -> complex:
    """Two-body phase-space factor 2q/sqrt(s) with physical-sheet branch cut."""
    s_thr = (m1 + m2) ** 2
    s_diff = (m1 - m2) ** 2
    return cmath.sqrt((1.0 - s_thr / s) * (1.0 - s_diff / s))


def _chew_mandelstam_sigma(s: complex, m1: float, m2: float) -> complex:
    """Threshold-subtracted Chew-Mandelstam loop (Im Sigma = +rho above thr, Re Sigma(s_thr) = 0)."""
    rho = _rho_complex(s, m1, m2)
    xi = 1.0 - (m1 * m1 + m2 * m2) / s
    log_term = rho * cmath.log((rho - xi) / (rho + xi))
    if abs(m1 - m2) > 1e-12:
        s_thr = (m1 + m2) ** 2
        fac = ((m2 - m1) / (m1 + m2)) * math.log(m2 / m1)
        xi_thr = 1.0 - (m1 * m1 + m2 * m2) / s_thr
        return (log_term + (xi - xi_thr) * fac) / math.pi
    return log_term / math.pi


def _bar_b2(s: complex, m1: float, m2: float, L: int, R: float) -> complex:
    """Normalized Blatt-Weisskopf barrier squared bar{B}_L^2(q^2 R^2) in [0, 1]."""
    if L == 0:
        return 1.0 + 0.0j
    s_thr = (m1 + m2) ** 2
    s_diff = (m1 - m2) ** 2
    q2 = (s - s_thr) * (s - s_diff) / (4.0 * s)
    z2 = q2 * (R * R)
    if L == 1:
        return z2 / (z2 + 1.0)
    if L == 2:
        return (z2 * z2) / (z2 * z2 + 3.0 * z2 + 9.0)
    raise ValueError(f"Unsupported angular momentum L={L} for pole finder.")


def _eval_kmatrix_det(
    w_complex: complex,
    channels: Sequence[ChannelSpec],
    pole_names: Sequence[str],
    masses: Dict[str, float],
    couplings_etapi: Dict[str, float],
    ratios: Dict[str, float],
    L: int,
    R: float,
    use_cm: bool,
    flip_mask: Sequence[bool],
    pole_ratios: Optional[Dict[str, Dict[str, float]]] = None,
) -> complex:
    """Evaluate det[I - i*K(s)*rho^{sheet}(s)] at sqrt(s) = w_complex."""
    s = w_complex * w_complex
    n_ch = len(channels)
    ref_ch = channels[0].name

    # Build diagonal loop matrix (Sigma on chosen Riemann sheet)
    sig_diag = []
    barriers = []
    for a, ch in enumerate(channels):
        rho = _rho_complex(s, ch.m1, ch.m2)
        if use_cm:
            sig = _chew_mandelstam_sigma(s, ch.m1, ch.m2)
            # In the lower half-plane (Im w < 0), Sigma_I sits on the opposite side of the right-hand
            # cut (Im Sigma_I = -rho). Adding +2j*rho continues smoothly from the physical upper rim
            # (Im Sigma = +rho) onto the nearest unphysical sheet!
            if flip_mask[a]:
                sig = sig + 2.0j * rho
        else:
            # For plain i*rho, Im(s) < 0 keeps rho continuous across the cut without sign flip
            # for open channels below the pole; flip closed channels (which stay real below threshold).
            rho_sheet = rho if flip_mask[a] else -rho
            sig = 1.0j * rho_sheet
        sig_diag.append(ch.weight * sig)
        barriers.append(cmath.sqrt(_bar_b2(s, ch.m1, ch.m2, L, R)))

    # Build K(s)
    k_mat = np.zeros((n_ch, n_ch), dtype=np.complex128)
    for pn in pole_names:
        m_r = masses[pn]
        denom = m_r * m_r - s
        if abs(denom) < 1e-18:
            return complex(1e30, 0.0)
        g_ref = couplings_etapi[pn]
        g_vec = []
        for a, ch in enumerate(channels):
            ratio_val: Optional[float] = None
            if ch.name != ref_ch:
                if pole_ratios and pn in pole_ratios and ch.name in pole_ratios[pn]:
                    ratio_val = pole_ratios[pn][ch.name]
                elif ch.name in ratios:
                    ratio_val = ratios[ch.name]
            g_vec.append((ratio_val * g_ref if ratio_val is not None else g_ref) * barriers[a])
        for a in range(n_ch):
            for b in range(n_ch):
                k_mat[a, b] += (g_vec[a] * g_vec[b]) / denom

    m_mat = np.eye(n_ch, dtype=np.complex128)
    for a in range(n_ch):
        for b in range(n_ch):
            m_mat[a, b] -= k_mat[a, b] * sig_diag[b]
    return complex(np.linalg.det(m_mat))


def find_kmatrix_pole(
    channels: Sequence[ChannelSpec],
    pole_names: Sequence[str],
    target_pole: str,
    masses: Dict[str, float],
    couplings_etapi: Dict[str, float],
    ratios: Dict[str, float],
    L: int = 0,
    R: float = 5.0677,
    use_cm: bool = True,
    flip_mask: Optional[Sequence[bool]] = None,
    init_w: Optional[complex] = None,
    max_iter: int = 80,
    tol: float = 1e-11,
    pole_ratios: Optional[Dict[str, Dict[str, float]]] = None,
) -> Tuple[Optional[complex], float]:
    """
    Solve det[I - K(s)*Sigma^{sheet}(s)] = 0 for sqrt(s_pole) = M - i*Gamma/2.

    Returns ``(w_pole, residual)``.
    """
    m0 = masses[target_pole]
    if flip_mask is None:
        # Nearest sheet: flip every channel whose threshold is below m0
        flip_mask = [(ch.m1 + ch.m2) < m0 for ch in channels]

    def f(w: complex) -> complex:
        return _eval_kmatrix_det(
            w, channels, pole_names, masses, couplings_etapi, ratios, L, R, use_cm, flip_mask, pole_ratios=pole_ratios
        )

    # Try starting guesses near the bare mass in the lower half-plane (including very narrow poles)
    starts = [init_w] if init_w is not None else [
        complex(m0, -0.015),
        complex(m0, -0.05),
        complex(m0 + 0.05, -0.06),
        complex(m0 + 0.08, -0.10),
        complex(m0, -0.15),
    ]
    other_masses = [masses[p] for p in pole_names if p != target_pole]

    def _is_nearest_target(w_cand: complex) -> bool:
        d_self = abs(w_cand.real - m0)
        return all(d_self <= abs(w_cand.real - m_o) for m_o in other_masses)

    best_w: Optional[complex] = None
    best_res = float("inf")
    h = 1e-6
    for w0 in starts:
        w = w0
        for _ in range(max_iter):
            fv = f(w)
            res = abs(fv)
            if res < best_res and _is_nearest_target(w):
                best_res = res
                best_w = w
            if res < tol and _is_nearest_target(w):
                return w, res
            df = (f(w + h) - f(w - h)) / (2.0 * h)
            if abs(df) < 1e-18:
                break
            step = fv / df
            # Damp large jumps
            if abs(step) > 0.10:
                step *= 0.10 / abs(step)
            w_next = w - step
            if w_next.real < 0.6 or w_next.real > 2.4 or w_next.imag > 0.0 or w_next.imag < -0.6:
                break
            w = w_next
        if best_res < 1e-7:
            return best_w, best_res
    return best_w, best_res


def _read_best_params_from_tbin_dir(tbin_dir: Path) -> Tuple[Optional[int], Optional[float], Dict[str, float]]:
    starts = tbin_dir / "fit" / "starts"
    if not starts.is_dir():
        return None, None, {}
    best_row = None
    best_log = None
    for log_f in sorted(starts.glob("fit_seed_*.log")):
        txt = log_f.read_text(errors="ignore")
        mm = re.search(r"\[RESULT\]\s+SEED=(\d+)\s+CHI2=([^\s]+)\s+VALID=(\d+)\s+AT_LIMIT=(\d+)\s+STATUS=(\d+)", txt)
        if not mm:
            continue
        chi2 = float(mm.group(2))
        seed = int(mm.group(1))
        ok = (mm.group(3) == "1" and mm.group(4) == "0" and mm.group(5) == "0")
        key = (0 if ok else 1, chi2)
        if best_row is None or key < best_row[0]:
            best_row = (key, seed, chi2)
            best_log = txt
    if best_row is None or best_log is None:
        return None, None, {}
    pars: Dict[str, float] = {}
    for m in re.finditer(r"param=(MD_[^\s]+)\s+value=([^\s]+)", best_log):
        try:
            pars[m.group(1)] = float(m.group(2))
        except ValueError:
            pass
    return best_row[1], best_row[2], pars


def extract_and_plot_poles(
    config_path: str | Path,
    run_dir: str | Path,
    output_png: Optional[str | Path] = None,
) -> Dict[str, List[Dict[str, float]]]:
    """Extract physical K-matrix poles across all t-bins and plot on the complex sqrt(s)-plane."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cfg = load_config(config_path)
    run_path = Path(run_dir)
    if not run_path.is_absolute():
        run_path = Path.cwd() / run_path

    # Parse t-bin midpoints for plotting
    tbin_ranges = {
        "t010020": (0.10, 0.20),
        "t020032": (0.20, 0.32),
        "t032050": (0.32, 0.50),
        "t050075": (0.50, 0.75),
        "t075100": (0.75, 1.00),
    }

    poles_out: Dict[str, List[Dict[str, float]]] = {}
    for w in cfg.waves:
        if not w.formula or "kmatrix_pvector" not in w.formula.lower():
            continue
        spec = _parse_kmatrix_spec(w.formula, list(w.parameters or []))
        wn = spec["wave_name"]
        for tb in cfg.dataset.t_bins:
            seed, chi2, pars = _read_best_params_from_tbin_dir(run_path / tb)
            if not pars:
                continue
            masses = {}
            couplings = {}
            ok_pars = True
            for pn in spec["pole_names"]:
                mk = f"MD_shared_{wn}_Mass_{pn}"
                gk = f"MD_shared_{wn}_g_{pn}_etapi"
                if mk not in pars or gk not in pars:
                    ok_pars = False
                    break
                masses[pn] = pars[mk]
                couplings[pn] = pars[gk]
            if not ok_pars:
                continue
            tlo, thi = tbin_ranges.get(tb, (0.0, 0.0))
            tmid = 0.5 * (tlo + thi)
            for pn in spec["pole_names"]:
                # For a0(980) specifically, check sheet II (-, +, +) right between etapi and KK thresholds
                if pn == "a0_980":
                    fmask = [ch.name == "etapi" for ch in spec["channels"]]
                else:
                    fmask = [(ch.m1 + ch.m2) < masses[pn] for ch in spec["channels"]]
                w_pole, res = find_kmatrix_pole(
                    channels=spec["channels"],
                    pole_names=spec["pole_names"],
                    target_pole=pn,
                    masses=masses,
                    couplings_etapi=couplings,
                    ratios=spec["ratios"],
                    pole_ratios=spec.get("pole_ratios"),
                    L=spec["angular_momentum"],
                    R=spec["meson_radius"],
                    use_cm=spec["use_chew_mandelstam"],
                    flip_mask=fmask,
                )
                if w_pole is None or res > 1e-4:
                    continue
                poles_out.setdefault(pn, []).append({
                    "tbin": tb,
                    "tmid": tmid,
                    "tlo": tlo,
                    "thi": thi,
                    "seed": seed,
                    "chi2": chi2,
                    "m_bare": masses[pn],
                    "g_etapi": couplings[pn],
                    "m_pole": w_pole.real,
                    "gamma_pole": -2.0 * w_pole.imag,
                    "res": res,
                })

    # Print crisp summary table
    for pn, rows in poles_out.items():
        print(f"\n=== Physical Pole: {pn} ===")
        print(f"  {'t-bin':<8} {'seed':>4} {'M_bare':>8} {'M_pole':>8} {'Gamma_pole':>10} {'g_etapi':>8} {'|det|':>9}")
        for r in rows:
            print(
                f"  {r['tbin']:<8} {r['seed']:4d} {r['m_bare']:8.4f} {r['m_pole']:8.4f} "
                f"{r['gamma_pole']:10.4f} {r['g_etapi']:8.4f} {r['res']:9.1e}"
            )

    if output_png is None:
        output_png = run_path / "plots" / "amplitudes_vs_t" / "physical_poles_complex_plane.png"
    out_p = Path(output_png)
    out_p.parent.mkdir(parents=True, exist_ok=True)

    # Plot 1: Complex sqrt(s)-plane overview + zoom for each pole
    n_poles = len(poles_out)
    if n_poles == 0:
        print("No converged poles found.")
        return poles_out

    fig, axes = plt.subplots(2, max(n_poles, 1), figsize=(4.2 * max(n_poles, 1), 7.2), squeeze=False)
    for col, (pn, rows) in enumerate(poles_out.items()):
        tmids = [r["tmid"] for r in rows]
        mpoles = [r["m_pole"] for r in rows]
        mbares = [r["m_bare"] for r in rows]
        halfg = [0.5 * r["gamma_pole"] for r in rows]
        xerrs = [0.5 * (r["thi"] - r["tlo"]) for r in rows]

        # Top row: Complex sqrt(s)-plane
        ax_top = axes[0, col]
        sc = ax_top.scatter(mpoles, halfg, c=tmids, cmap="viridis", s=70, edgecolor="black", zorder=3)
        ax_top.scatter(mbares, [0.0] * len(mbares), marker="x", color="tab:red", s=55, label=r"$M_{\mathrm{bare}}$", zorder=2)
        for r in rows:
            ax_top.plot([r["m_bare"], r["m_pole"]], [0.0, 0.5 * r["gamma_pole"]], linestyle=":", color="grey", alpha=0.7)
        ax_top.set_title(f"{pn} pole on $\\sqrt{{s}}$-plane")
        ax_top.set_xlabel(r"$\mathrm{Re}\sqrt{s} = M_{\mathrm{pole}}$ [GeV]")
        ax_top.set_ylabel(r"$-\mathrm{Im}\sqrt{s} = \Gamma_{\mathrm{pole}}/2$ [GeV]")
        ax_top.grid(True, linestyle=":", alpha=0.45)
        ax_top.legend(fontsize=8)

        # Bottom row: M_pole vs M_bare across -t
        ax_bot = axes[1, col]
        ax_bot.errorbar(tmids, mpoles, xerr=xerrs, fmt="o-", color="tab:blue", label=r"$M_{\mathrm{pole}}$")
        ax_bot.errorbar(tmids, mbares, xerr=xerrs, fmt="s--", color="tab:red", label=r"$M_{\mathrm{bare}}$")
        ax_bot.set_xlabel(r"$-t$ [GeV$^2$]")
        ax_bot.set_ylabel(r"Mass [GeV]")
        ax_bot.set_title(f"{pn}: $M_{{pole}}$ vs $M_{{bare}}$")
        ax_bot.grid(True, linestyle=":", alpha=0.45)
        ax_bot.legend(fontsize=8)

    fig.suptitle(f"Physical K-matrix Poles — {run_path.name}", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_p, dpi=150)
    plt.close(fig)
    print(f"\n[OK] Saved complex-plane pole plot to: {out_p}")
    return poles_out


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Compute and plot physical K-matrix poles on the complex sqrt(s)-plane.")
    ap.add_argument("config", help="Path to YAML fit config.")
    ap.add_argument("run_dir", help="Path to run output directory (containing t*/fit/starts/).")
    ap.add_argument("-o", "--output", default=None, help="Output PNG path.")
    args = ap.parse_args()
    extract_and_plot_poles(args.config, args.run_dir, args.output)
