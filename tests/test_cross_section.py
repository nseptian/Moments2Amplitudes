"""
Tests for reflectivity-separated resonance cross-section evaluation.
"""

import unittest
import math
from mom2amp.schema import CrossSectionConfig
from mom2amp.cross_section import (
    parse_t_bin_from_string,
    compute_bw_integral,
    blatt_weisskopf_sq,
    breakup_momentum,
    dynamic_breit_wigner_width,
    blatt_weisskopf_barrier_ratio,
    WaveResonanceYield,
    CrossSectionResult,
    format_cross_section_table,
    propagate_mcmc_cross_section,
    find_mcmc_root_file,
    plot_cross_section_vs_t,
)
import numpy as np


class TestCrossSection(unittest.TestCase):
    def test_parse_t_bin(self):
        self.assertEqual(parse_t_bin_from_string("t010020"), (0.10, 0.20))
        self.assertEqual(parse_t_bin_from_string("run/t020032/Mom2Amp"), (0.20, 0.325))
        self.assertEqual(parse_t_bin_from_string("MomentFit_m080200/t032050"), (0.325, 0.50))
        self.assertEqual(parse_t_bin_from_string("t050075"), (0.50, 0.75))
        self.assertEqual(parse_t_bin_from_string("t075100"), (0.75, 1.00))
        self.assertEqual(parse_t_bin_from_string("0.15:0.35"), (0.15, 0.35))
        self.assertIsNone(parse_t_bin_from_string("arbitrary_string"))

    def test_compute_bw_integral(self):
        # Integral of BW with k=10.0, M=1.318, Gamma=0.107 over [0.8, 2.0] / 0.04
        integral = compute_bw_integral(10.0, 1.318, 0.107, 0.8, 2.0, 0.04)
        self.assertGreater(integral, 1000.0)
        # Yield scales strictly as k^2
        integral_2x = compute_bw_integral(20.0, 1.318, 0.107, 0.8, 2.0, 0.04)
        self.assertAlmostEqual(integral_2x / integral, 4.0, places=4)

    def test_compute_bw_integral_uses_configured_system_masses(self):
        rho_etapi = compute_bw_integral(
            10.0, 1.2754, 0.1858, 0.8, 2.0, 0.0344, has_kinematic=True
        )
        rho_pi0pi0 = compute_bw_integral(
            10.0,
            1.2754,
            0.1858,
            0.8,
            2.0,
            0.0344,
            has_kinematic=True,
            m_d1=0.1349768,
            m_d2=0.1349768,
        )
        self.assertNotAlmostEqual(rho_etapi, rho_pi0pi0, places=3)

    def test_cross_section_result_math(self):
        res = CrossSectionResult(
            resonance="a2_1320",
            mass=1.318,
            mass_error=0.001,
            width=0.107,
            width_error=0.002,
            t_min=0.1,
            t_max=0.2,
            t_center=0.15,
            delta_t=0.1,
            luminosity=257.4,
            branching_ratio=0.0565,
            den_factor=1e6,
            pos_refl_yield=100000.0,
            pos_refl_yield_err=5000.0,
            neg_refl_yield=50000.0,
            neg_refl_yield_err=2500.0,
            total_yield=150000.0,
            total_yield_err=math.sqrt(5000**2 + 2500**2),
            cs_pos=0.06876,
            cs_pos_err=0.00344,
            cs_neg=0.03438,
            cs_neg_err=0.00172,
            cs_total=0.10314,
            cs_total_err=0.00385,
            pos_refl_fraction=100000.0 / 150000.0,
            wave_yields={
                "a_2_1": WaveResonanceYield("a_2_1", 1, 10.0, 0.5, 50000.0, 5000.0),
                "b_2_1": WaveResonanceYield("b_2_1", -1, 7.07, 0.35, 50000.0, 4950.0),
            }
        )

        self.assertAlmostEqual(res.pos_refl_fraction, 2.0 / 3.0, places=4)
        tbl = format_cross_section_table(res)
        self.assertIn("A2_1320", tbl)
        self.assertIn("Positive Reflectivity (+)", tbl)
        self.assertIn("Negative Reflectivity (-)", tbl)
        self.assertIn("Total Cross Section", tbl)

    def test_propagate_mcmc_cross_section(self):
        res = CrossSectionResult(
            resonance="a2_1320",
            mass=1.318,
            mass_error=0.001,
            width=0.107,
            width_error=0.002,
            t_min=0.1,
            t_max=0.2,
            t_center=0.15,
            delta_t=0.1,
            luminosity=257.4,
            branching_ratio=0.0565,
            den_factor=1e6,
            pos_refl_yield=100000.0,
            pos_refl_yield_err=5000.0,
            neg_refl_yield=50000.0,
            neg_refl_yield_err=2500.0,
            total_yield=150000.0,
            total_yield_err=5590.0,
            cs_pos=0.06876,
            cs_pos_err=0.00344,
            cs_neg=0.03438,
            cs_neg_err=0.00172,
            cs_total=0.10314,
            cs_total_err=0.00385,
            pos_refl_fraction=100000.0 / 150000.0,
            wave_yields={
                "a_2_1": WaveResonanceYield("a_2_1", 1, 10.0, 0.5, 50000.0, 5000.0),
                "b_2_1": WaveResonanceYield("b_2_1", -1, 7.07, 0.35, 50000.0, 4950.0),
            }
        )

        # Generate synthetic MCMC samples (N=100)
        np.random.seed(42)
        n_samples = 100
        mock_mcmc = {
            "resonance": "a2_1320",
            "entries_count": n_samples,
            "waves": ["a_2_1", "b_2_1"],
            "reflectivities": [1, -1],
            "is_valid": [1] * n_samples,
            "status": [0] * n_samples,
            "mass": [1.318] * n_samples,
            "width": [0.107] * n_samples,
            "couplings": {
                "a_2_1": list(np.random.normal(10.0, 0.4, n_samples)),
                "b_2_1": list(np.random.normal(7.07, 0.3, n_samples)),
            }
        }

        updated_res = propagate_mcmc_cross_section(res, mock_mcmc, mass_limits=(0.8, 2.0), bin_width=0.04)
        self.assertTrue(updated_res.has_mcmc)
        self.assertEqual(updated_res.mcmc_samples_count, 100)
        self.assertGreater(updated_res.cs_pos_mcmc_err, 0.0)
        self.assertGreater(updated_res.cs_neg_mcmc_err, 0.0)
        self.assertGreater(updated_res.cs_total_mcmc_err, 0.0)
        self.assertGreater(updated_res.pos_refl_fraction_mcmc_err, 0.0)
        self.assertGreater(updated_res.cs_total_mcmc_err_lo, 0.0)
        self.assertGreater(updated_res.cs_total_mcmc_err_hi, 0.0)

        # Check wave yield errors updated
        self.assertGreater(updated_res.wave_yields["a_2_1"].yield_mcmc_err, 0.0)
        self.assertGreater(updated_res.wave_yields["b_2_1"].yield_mcmc_err, 0.0)

        # Check ASCII table formatting includes MCMC lines
        tbl = format_cross_section_table(updated_res)
        self.assertIn("MCMC Propagation:     Enabled (100 samples", tbl)
        self.assertIn("(MCMC)", tbl)
        self.assertIn("MCMC 68% CI", tbl)

    def test_mcmc_invalid_filtering(self):
        res = CrossSectionResult(
            resonance="a2_1320", mass=1.318, mass_error=0.0, width=0.107, width_error=0.0,
            t_min=0.1, t_max=0.2, t_center=0.15, delta_t=0.1, luminosity=257.4,
            branching_ratio=0.0565, den_factor=1e6, pos_refl_yield=1000.0, pos_refl_yield_err=10.0,
            neg_refl_yield=500.0, neg_refl_yield_err=5.0, total_yield=1500.0, total_yield_err=15.0,
            cs_pos=0.001, cs_pos_err=0.0001, cs_neg=0.0005, cs_neg_err=0.00005,
            cs_total=0.0015, cs_total_err=0.00015, pos_refl_fraction=0.67,
            wave_yields={"a_2_1": WaveResonanceYield("a_2_1", 1, 10.0, 0.1, 1000.0, 10.0)}
        )

        mock_mcmc = {
            "resonance": "a2_1320",
            "entries_count": 5,
            "waves": ["a_2_1"],
            "reflectivities": [1],
            "is_valid": [1, 0, 1, 1, 0],
            "status": [0, 0, 0, 1, 0],
            "mass": [1.318] * 5,
            "width": [0.107] * 5,
            "couplings": {"a_2_1": [10.0, 999.0, 10.2, 888.0, 777.0]}
        }

        updated = propagate_mcmc_cross_section(res, mock_mcmc, filter_valid=True)
        # Only entry 0 and 2 have is_valid=1 and status=0 -> 2 valid samples
        self.assertEqual(updated.mcmc_samples_count, 2)

    def test_propagate_mcmc_cross_section_with_weights(self):
        res = CrossSectionResult(
            resonance="a2_1320", mass=1.318, mass_error=0.0, width=0.107, width_error=0.0,
            t_min=0.1, t_max=0.2, t_center=0.15, delta_t=0.1, luminosity=257.4,
            branching_ratio=0.0565, den_factor=1e6, pos_refl_yield=1000.0, pos_refl_yield_err=10.0,
            neg_refl_yield=0.0, neg_refl_yield_err=0.0, total_yield=1000.0, total_yield_err=10.0,
            cs_pos=0.001, cs_pos_err=0.0001, cs_neg=0.0, cs_neg_err=0.0,
            cs_total=0.001, cs_total_err=0.0001, pos_refl_fraction=1.0,
            wave_yields={"a_2_1": WaveResonanceYield("a_2_1", 1, 10.0, 0.1, 1000.0, 10.0)}
        )

        mock_mcmc = {
            "resonance": "a2_1320",
            "entries_count": 2,
            "waves": ["a_2_1"],
            "reflectivities": [1],
            "is_valid": [1, 1],
            "status": [0, 0],
            "mass": [1.318, 1.318],
            "width": [0.107, 0.107],
            "weights": [9.0, 1.0],
            "couplings": {"a_2_1": [10.0, 20.0]}
        }

        # Weighted mean of coupling: (9*10 + 1*20)/10 = 11.0
        # Weighted mean of coupling^2: (9*100 + 1*400)/10 = 130.0
        # Unweighted mean of coupling^2: (100 + 400)/2 = 250.0
        updated = propagate_mcmc_cross_section(res, mock_mcmc, mass_limits=(0.8, 2.0), bin_width=0.04)
        self.assertTrue(updated.has_mcmc)
        weighted_cs_mean = updated.cs_pos_mcmc_mean

        # Yield is (k^2)*I0. The ratio of MCMC yield mean between weighted and unweighted would be 130/250 = 0.52
        mock_unweighted = dict(mock_mcmc)
        mock_unweighted["weights"] = [1.0, 1.0]
        import copy
        res_unweighted = copy.deepcopy(res)
        updated_unweighted = propagate_mcmc_cross_section(res_unweighted, mock_unweighted, mass_limits=(0.8, 2.0), bin_width=0.04)
        ratio = weighted_cs_mean / updated_unweighted.cs_pos_mcmc_mean
        self.assertAlmostEqual(ratio, 130.0 / 250.0, places=4)
        # Weighted std of couplings: sqrt( (9*(10-11)^2 + 1*(20-11)^2)/10 ) = sqrt( (9 + 81)/10 ) = sqrt(9) = 3.0
        self.assertAlmostEqual(updated.wave_yields["a_2_1"].coupling_mcmc_err, 3.0, places=4)

    def test_blatt_weisskopf_barrier_math(self):
        # L=0 is always 1.0
        self.assertEqual(blatt_weisskopf_sq(0, 0.5), 1.0)
        self.assertEqual(blatt_weisskopf_sq(0, 0.0), 1.0)
        # q <= 0 gives 0.0 for L > 0
        self.assertEqual(blatt_weisskopf_sq(2, 0.0), 0.0)

        # Breakup momentum for eta-pi at threshold
        m_th = 0.547853 + 0.1349768
        self.assertEqual(breakup_momentum(m_th - 0.01), 0.0)
        self.assertGreater(breakup_momentum(1.318), 0.0)

        # Barrier ratio and dynamic width at resonance peak M = M0
        M0 = 1.318
        Gamma0 = 0.107
        self.assertAlmostEqual(blatt_weisskopf_barrier_ratio(M0, M0, l=2), 1.0, places=5)
        self.assertAlmostEqual(dynamic_breit_wigner_width(M0, M0, Gamma0, l=2), Gamma0, places=5)

        # Below threshold: returns 0.0
        self.assertEqual(blatt_weisskopf_barrier_ratio(0.5, M0, l=2), 0.0)
        self.assertEqual(dynamic_breit_wigner_width(0.5, M0, Gamma0, l=2), 0.0)

    def test_compute_bw_integral_with_barrier(self):
        # Test BW integral with barrier factor enabled
        integral_std = compute_bw_integral(10.0, 1.318, 0.107, 0.8, 2.0, 0.04, has_barrier=False)
        integral_barrier = compute_bw_integral(10.0, 1.318, 0.107, 0.8, 2.0, 0.04, has_barrier=True, barrier_l=2)
        self.assertGreater(integral_barrier, 0.0)
        # Yield scales strictly as k^2
        integral_barrier_2x = compute_bw_integral(20.0, 1.318, 0.107, 0.8, 2.0, 0.04, has_barrier=True, barrier_l=2)
        self.assertAlmostEqual(integral_barrier_2x / integral_barrier, 4.0, places=4)

        # With both kinematic factor and barrier factor
        integral_kin_barrier = compute_bw_integral(10.0, 1.318, 0.107, 0.8, 2.0, 0.04,
                                                    has_kinematic=True, has_barrier=True, barrier_l=2)
        self.assertGreater(integral_kin_barrier, 0.0)

    def test_cross_section_table_formatting_with_barrier(self):
        res = CrossSectionResult(
            resonance="a2_1318",
            mass=1.318,
            mass_error=0.001,
            width=0.107,
            width_error=0.002,
            t_min=0.1,
            t_max=0.2,
            t_center=0.15,
            delta_t=0.1,
            luminosity=257.4,
            branching_ratio=0.0565,
            den_factor=1e6,
            pos_refl_yield=100000.0,
            pos_refl_yield_err=5000.0,
            neg_refl_yield=50000.0,
            neg_refl_yield_err=2500.0,
            total_yield=150000.0,
            total_yield_err=math.sqrt(5000**2 + 2500**2),
            cs_pos=0.06876,
            cs_pos_err=0.00344,
            cs_neg=0.03438,
            cs_neg_err=0.00172,
            cs_total=0.10314,
            cs_total_err=math.sqrt(0.00344**2 + 0.00172**2),
            pos_refl_fraction=100000.0 / 150000.0,
            wave_yields={},
            has_kinematic=True,
            has_barrier=True,
            barrier_l=2,
        )
        table = format_cross_section_table(res)
        self.assertIn("Blatt-Weisskopf (L=2) enabled", table)
        self.assertIn("sqrt(rho_etapi) enabled", table)
        res.phase_space_factor = "rho_Pi0Pi0"
        self.assertIn("sqrt(rho_Pi0Pi0) enabled", format_cross_section_table(res))

    def test_plot_cross_section_vs_t_theoretical_model_toggle(self):
        import tempfile
        from pathlib import Path
        from unittest.mock import patch
        import matplotlib.pyplot as plt

        res_a2 = CrossSectionResult(
            resonance="a2_1320",
            mass=1.318,
            mass_error=0.001,
            width=0.107,
            width_error=0.002,
            t_min=0.1,
            t_max=0.2,
            t_center=0.15,
            delta_t=0.1,
            luminosity=257.4,
            branching_ratio=0.0565,
            den_factor=1e6,
            pos_refl_yield=100000.0,
            pos_refl_yield_err=5000.0,
            neg_refl_yield=50000.0,
            neg_refl_yield_err=2500.0,
            total_yield=150000.0,
            total_yield_err=5590.0,
            cs_pos=0.06876,
            cs_pos_err=0.00344,
            cs_neg=0.03438,
            cs_neg_err=0.00172,
            cs_total=0.10314,
            cs_total_err=0.00385,
            pos_refl_fraction=100000.0 / 150000.0,
            wave_yields={},
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            model_file = tmp_path / "custom_model.txt"
            model_file.write_text("# t min max\n0.10 0.20 0.30\n0.20 0.15 0.25\n")
            ext_file = tmp_path / "custom_ext.txt"
            ext_file.write_text("# t_center tot tot_stat tot_syst\n0.15 0.25 0.02 0.03\n0.25 0.12 0.01 0.02\n")

            captured_labels = []
            orig_subplots = plt.subplots

            def spy_subplots(*args, **kwargs):
                fig, ax = orig_subplots(*args, **kwargs)
                orig_savefig = fig.savefig

                def record_and_save(*s_args, **s_kwargs):
                    _, lbls = ax.get_legend_handles_labels()
                    captured_labels.append(list(lbls))
                    return orig_savefig(*s_args, **s_kwargs)

                fig.savefig = record_and_save
                return fig, ax

            with patch.object(plt, "subplots", side_effect=spy_subplots):
                # 1. plot_theoretical_model=False: must NOT plot model band even when file is passed
                plot_cross_section_vs_t(
                    [res_a2],
                    tmp_path / "no_model",
                    formats=("png",),
                    plot_external_values=True,
                    plot_theoretical_model=False,
                    theoretical_model_file=str(model_file),
                )
                lbls1 = captured_labels[-1]
                self.assertFalse(any("Theoretical Model" in l for l in lbls1), lbls1)
                self.assertTrue(any("Published PWA" in l for l in lbls1), lbls1)

                # 2. plot_external_values=False + plot_theoretical_model=True: plots model band only
                plot_cross_section_vs_t(
                    [res_a2],
                    tmp_path / "model_only",
                    formats=("png",),
                    plot_external_values=False,
                    external_values_file=str(ext_file),
                    plot_theoretical_model=True,
                    theoretical_model_file=str(model_file),
                )
                lbls2 = captured_labels[-1]
                self.assertTrue(any("Theoretical Model" in l for l in lbls2), lbls2)
                self.assertFalse(any("Published PWA" in l for l in lbls2), lbls2)

                # 3. Non-a2 resonance with plot_external_values=True and custom external_values_file plots external values
                res_f2 = CrossSectionResult(**{**res_a2.__dict__, "resonance": "f2_1270"})
                plot_cross_section_vs_t(
                    [res_f2],
                    tmp_path / "f2_custom_ext",
                    formats=("png",),
                    plot_external_values=True,
                    external_values_file=str(ext_file),
                    plot_theoretical_model=True,
                    theoretical_model_file=None,
                )
                lbls3 = captured_labels[-1]
                self.assertFalse(any("Theoretical Model" in l for l in lbls3), lbls3)
                self.assertTrue(any("Published PWA" in l for l in lbls3), lbls3)


if __name__ == "__main__":
    unittest.main()

