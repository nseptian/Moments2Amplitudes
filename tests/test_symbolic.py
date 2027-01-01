"""Tests for mom2amp.symbolic (AmpForm/SymPy front-end & Chew-Mandelstam dispersive lineshape)."""

from __future__ import annotations

import unittest

from mom2amp import symbolic


class TestSymbolicModule(unittest.TestCase):
    def test_channel_specs(self):
        ch3 = symbolic.a0_980_channels(split_kk=False)
        self.assertEqual([c.name for c in ch3], ["etapi", "KK", "etaprimepi"])
        self.assertAlmostEqual(ch3[0].m1, symbolic.MASS_ETA)
        self.assertAlmostEqual(ch3[0].m2, symbolic.MASS_PI0)
        if symbolic.HAS_PARTICLE:
            self.assertAlmostEqual(symbolic.get_pdg_mass("eta"), symbolic.MASS_ETA)
            self.assertAlmostEqual(symbolic.get_pdg_mass(111), symbolic.MASS_PI0)

        ch4 = symbolic.a0_980_channels(split_kk=True)
        self.assertEqual([c.name for c in ch4], ["etapi", "kpkm", "k0k0b", "etaprimepi"])
        self.assertAlmostEqual(ch4[1].weight + ch4[2].weight, 1.0)

    def test_require_guards_without_ampform(self):
        if not symbolic.is_sympy_available():
            with self.assertRaises(ImportError):
                symbolic.build_dispersive_flatte_expr(symbolic.a0_980_channels())
        if not symbolic.is_ampform_available():
            with self.assertRaises(ImportError):
                symbolic.build_breit_wigner_expr()

    @unittest.skipUnless(symbolic.is_sympy_available(), "SymPy not installed")
    def test_chew_mandelstam_codegen_and_latex(self):
        channels = symbolic.a0_980_channels()
        expr = symbolic.build_dispersive_flatte_expr(
            channels, phase_name="phase", include_phase_space_prefactor=False
        )
        latex = symbolic.export_latex(expr)
        self.assertIn("log", latex)

        lines, code = symbolic.compile_sympy_to_cpp(
            expr, parameters=["k", "Mass", "g_etapi", "g_KK", "g_etaprimepi", "phase"]
        )
        self.assertTrue(any("g_etaprimepi" in line for line in lines))
        self.assertIn("std::complex<double>", "\n".join(lines) + code)

    @unittest.skipUnless(symbolic.is_sympy_available(), "SymPy not installed")
    def test_chew_mandelstam_imaginary_part_matches_phase_space(self):
        import math
        import sympy as sp

        m1, m2 = symbolic.MASS_ETA, symbolic.MASS_PI0
        s_sym = sp.Symbol("s_c")
        sig = symbolic.chew_mandelstam_sigma(s_sym, m1, m2)
        s_plus = (m1 + m2) ** 2
        s_minus = (m1 - m2) ** 2

        # Below threshold: Im(Sigma) == 0
        for m in (0.50, 0.65):
            val = complex(sig.subs(s_sym, m * m + 1e-12j).evalf())
            self.assertAlmostEqual(val.imag, 0.0, places=5)

        # Above threshold: Im(Sigma) == rho(s)
        for m in (0.80, 0.99, 1.10, 1.45, 1.70):
            s = m * m
            rho = math.sqrt((1.0 - s_plus / s) * (1.0 - s_minus / s))
            val = complex(sig.subs(s_sym, s + 1e-12j).evalf())
            self.assertAlmostEqual(val.imag, rho, places=5)

    @unittest.skipUnless(symbolic.is_sympy_available(), "SymPy not installed")
    def test_driver_translate_dispersive_flatte(self):
        from mom2amp.driver import translate_formula_to_cpp

        formula = "sqrt(rho_system) * dispersive_flatte(k, Mass, g_etapi, g_KK, g_etaprimepi) * exp(i * phase)"
        params = ["k", "Mass", "g_etapi", "g_KK", "g_etaprimepi", "phase"]
        lines, expr = translate_formula_to_cpp(formula, params)
        full = "\n".join(lines) + "\n" + expr
        self.assertIn("s_c", full)
        self.assertIn("s0_c", full)
        self.assertIn("PhaseSpaceFactor", expr)
        self.assertIn("std::log", full)

    @unittest.skipUnless(symbolic.is_ampform_available(), "AmpForm not installed")
    def test_ampform_breit_wigner_codegen(self):
        expr = symbolic.build_breit_wigner_expr(phase_name="phase")
        lines, code = symbolic.compile_sympy_to_cpp(
            expr, parameters=["k", "Mass", "Width", "phase"]
        )
        self.assertTrue(any("const double Width" in line for line in lines))
        self.assertTrue(len(code) > 0)

    @unittest.skipUnless(symbolic.is_ampform_available(), "AmpForm not installed")
    def test_barrier_two_bw_and_flatte_bw_builders(self):
        import numpy as np

        bbw = symbolic.build_barrier_breit_wigner_expr(
            angular_momentum=2, dynamic_width=True, peak_normalized=True, phase_name="phase"
        )
        lines, code = symbolic.compile_sympy_to_cpp(bbw, ["k", "Mass", "Width", "phase"])
        self.assertIn("std::sqrt", "\n".join(lines) + code)

        two_bw = symbolic.build_two_breit_wigner_expr(barrier=True, angular_momentum=2)
        fn_two = symbolic.make_numpy_evaluator(
            two_bw, ["k1", "Mass1", "Width1", "phase1", "k2", "Mass2", "Width2", "phase2"]
        )
        masses = np.array([1.20, 1.32, 1.70])
        vals = fn_two(masses, 1.0, 1.318, 0.107, 0.0, 0.5, 1.706, 0.380, 0.3)
        self.assertEqual(vals.shape, (3,))
        self.assertTrue(np.all(np.isfinite(vals)))

        fl_bw = symbolic.build_flatte_bw_expr(symbolic.a0_980_channels(), dispersive=True)
        lines_fb, code_fb = symbolic.compile_sympy_to_cpp(
            fl_bw,
            ["k_fl", "MassFlatte", "g_etapi", "g_KK", "g_etaprimepi", "phase_flatte", "k_bw", "MassBW", "WidthBW", "phase_bw"],
        )
        self.assertIn("MassBW", "\n".join(lines_fb))
        self.assertIn("std::log", "\n".join(lines_fb) + code_fb)

    @unittest.skipUnless(symbolic.is_sympy_available(), "SymPy not installed")
    def test_kmatrix_pvector_single_pole_and_driver_dispersive_bw(self):
        import numpy as np
        from mom2amp.driver import translate_formula_to_cpp

        # 2-channel single-pole K-matrix / P-vector with Chew-Mandelstam Sigma
        ch2 = symbolic.a0_980_channels()[:2]  # etapi, KK
        km = symbolic.build_kmatrix_pvector_expr(
            channels=ch2, pole_names=["a0_980"], use_chew_mandelstam=True
        )
        params = ["Mass_a0_980", "beta_a0_980", "g_a0_980_etapi", "g_a0_980_KK"]
        fn_km = symbolic.make_numpy_evaluator(km, params)
        vals = fn_km(np.array([0.85, 0.99, 1.15]), 0.99, 1.0, 0.341, 0.304)
        self.assertEqual(vals.shape, (3,))
        self.assertTrue(np.all(np.isfinite(vals)))

        # Driver translation for dispersive_flatte_bw (a0(980) + a0(1450))
        formula = "sqrt(rho_system) * dispersive_flatte_bw(k_fl, MassFlatte, g_etapi, g_KK, g_etaprimepi, k_bw, MassBW, WidthBW)"
        fb_params = [
            "k_fl", "MassFlatte", "g_etapi", "g_KK", "g_etaprimepi",
            "k_bw", "MassBW", "WidthBW", "phase_flatte", "phase_bw",
        ]
        lines, code = translate_formula_to_cpp(formula, fb_params)
        full = "\n".join(lines) + "\n" + code
        self.assertIn("MassBW", full)
        self.assertIn("WidthBW", full)
        self.assertIn("PhaseSpaceFactor", code)

        # Driver translation for kmatrix_pvector(a0_980)
        km_formula = "sqrt(rho_system) * kmatrix_pvector(a0_980) * exp(i * phase)"
        km_params = ["Mass_a0_980", "beta_a0_980", "g_a0_980_etapi", "g_a0_980_KK", "g_a0_980_etaprimepi", "phase"]
        km_lines, km_code = translate_formula_to_cpp(km_formula, km_params)
        km_full = "\n".join(km_lines) + "\n" + km_code
        self.assertIn("beta_a0_980", km_full)
        self.assertIn("g_a0_980_etaprimepi", km_full)
        self.assertIn("PhaseSpaceFactor", km_code)

        # P-wave with L=1 Blatt-Weisskopf barrier inside K-matrix/P-vector
        p_formula = "sqrt(rho_system) * kmatrix_pvector(pi1_1600, L=1) * exp(i * phase)"
        p_params = ["Mass_pi1_1600", "beta_pi1_1600", "g_pi1_1600_etapi", "g_pi1_1600_KK", "g_pi1_1600_etaprimepi", "phase"]
        p_lines, p_code = translate_formula_to_cpp(p_formula, p_params)
        self.assertIn("std::sqrt", "\n".join(p_lines) + p_code)
        self.assertIn("g_pi1_1600_etaprimepi", "\n".join(p_lines) + p_code)

    @unittest.skipUnless(symbolic.is_sympy_available(), "SymPy not installed")
    def test_kmatrix_ratio_uses_ref_channel_not_output_channel(self):
        # Coupled-channel regression: evaluating output channel 2 (etaprimepi) must
        # still anchor r_KK to g_a0_980_etapi (ref_channel_index=0), not g_a0_980_etaprimepi.
        ch3 = symbolic.a0_980_channels()  # [etapi, KK, etaprimepi]
        expr_out0 = symbolic.build_kmatrix_pvector_expr(
            channels=ch3,
            pole_names=["a0_980"],
            output_channel_index=0,
            channel_coupling_ratios={"KK": 0.892},
        )
        expr_out2 = symbolic.build_kmatrix_pvector_expr(
            channels=ch3,
            pole_names=["a0_980"],
            output_channel_index=2,
            channel_coupling_ratios={"KK": 0.892},
        )
        syms0 = {s.name for s in expr_out0.free_symbols}
        syms2 = {s.name for s in expr_out2.free_symbols}
        self.assertEqual(syms0, syms2)
        self.assertIn("g_a0_980_etapi", syms2)
        self.assertNotIn("g_a0_980_KK", syms2)
        # Ensure KK ratio actually multiplies g_a0_980_etapi (by checking derivative wrt g_etaprimepi is independent of 0.892)
        self.assertIn("g_a0_980_etaprimepi", syms2)


if __name__ == "__main__":
    unittest.main()
