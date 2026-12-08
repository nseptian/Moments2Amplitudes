"""
Unit tests for MomentFit workflow (Linear Algebra -> Covariance Export -> BruFit MomentFit).
"""

from __future__ import annotations

import os
import unittest
from pathlib import Path

from moments2amplitudes.momentfit.config import (
    MomentFitConfig,
    load_momentfit_config,
    validate_momentfit_config,
)
from moments2amplitudes.momentfit.runner import normalize_stage_names, normalize_tbin_filter
from moments2amplitudes.momentfit.stage3_moment_fit import (
    TBIN_INDEX_MAP,
    build_moment_fit_command,
    check_stage2_prerequisites,
)


class TestMomentFit(unittest.TestCase):
    def setUp(self):
        self.config_path = Path("configs/momentfit_nominal.yaml")

    def test_load_and_validate_nominal_momentfit_config(self):
        self.assertTrue(self.config_path.is_file(), f"Config file not found: {self.config_path}")
        cfg = load_momentfit_config(self.config_path)
        self.assertIsInstance(cfg, MomentFitConfig)

        # Check stages
        self.assertEqual(cfg.stages, ["linear_algebra", "export_covariance", "moment_fit", "plot"])

        # Check analysis settings
        self.assertEqual(cfg.analysis.subsystem, "EtaPi0")
        self.assertEqual(cfg.analysis.frame, "GJ")
        self.assertIn("t010020", cfg.analysis.tbins)
        self.assertIn(4, cfg.analysis.max_l)

        # Check mass binning
        self.assertEqual(cfg.analysis.mass_binning.n_bins, 30)
        self.assertAlmostEqual(cfg.analysis.mass_binning.min, 0.8)
        self.assertAlmostEqual(cfg.analysis.mass_binning.max, 2.0)
        self.assertAlmostEqual(cfg.analysis.mass_binning.bin_width, 0.04)

        # Check weight branch configuration
        self.assertEqual(cfg.input_data.weight_branch, "weightASBS")
        self.assertEqual(cfg.linear_algebra.weight_branch, "weightASBS")
        self.assertNotIn("eventWeight", cfg.input_data.columns)

        # Check moment_fit input data configuration
        data_cfg = cfg.moment_fit.data
        self.assertTrue(data_cfg.base_dir.endswith("nominal_tbins"))
        self.assertIn("{tbin}", data_cfg.data)
        self.assertIn("{tbin}", data_cfg.mcrecon)
        self.assertIn("{tbin}", data_cfg.mcgen)
        self.assertIn("{tbin}", data_cfg.weight)
        self.assertEqual(data_cfg.tree_name, "kin")
        self.assertEqual(data_cfg.weight_species, "Acc")
        self.assertEqual(data_cfg.weight_name, "weight")
        self.assertTrue(data_cfg.use_generated_mc)

        # Check path resolution for tbin
        data_p = data_cfg.get_data_path("t010020")
        mcrecon_p = data_cfg.get_mcrecon_path("t010020")
        mcgen_p = data_cfg.get_mcgen_path("t010020")
        weight_p = data_cfg.get_weight_path("t010020")
        self.assertTrue(data_p.endswith("data_merged_t010020.root"))
        self.assertTrue(mcrecon_p.endswith("reconmc_merged_t010020.root"))
        self.assertTrue(mcgen_p.endswith("genmc_merged_t010020.root"))
        self.assertTrue(weight_p.endswith("weights_data_merged_t010020.root"))

        # Check plotting configuration
        self.assertTrue(cfg.plotting.enabled)
        self.assertTrue(cfg.plotting.plot_linear_algebra)
        self.assertTrue(cfg.plotting.plot_mcmc)
        self.assertTrue(cfg.plotting.plot_overlay)
        self.assertEqual(cfg.plotting.max_parallel_workers, 30)
        self.assertEqual(cfg.plotting.moments, ["all"])

        # Check validation (syntax and configuration values)
        errors = validate_momentfit_config(cfg, check_files=False)
        self.assertEqual(errors, [], f"Validation failed with errors: {errors}")

    def test_stage_normalization(self):
        self.assertEqual(
            normalize_stage_names(["1", "2", "3", "4"]),
            ["linear_algebra", "export_covariance", "moment_fit", "plot"],
        )
        self.assertEqual(
            normalize_stage_names(["linear_algebra", "plot"]),
            ["linear_algebra", "plot"],
        )
        self.assertEqual(
            normalize_stage_names(["monitor", "collect"]),
            ["monitor", "collect"],
        )
        self.assertEqual(
            normalize_stage_names(["status", "diagnostics"]),
            ["monitor", "collect"],
        )
        self.assertEqual(
            normalize_stage_names(["all"]),
            ["linear_algebra", "export_covariance", "moment_fit", "plot"],
        )
        self.assertEqual(normalize_stage_names(["3", "collect"]), ["collect"])
        self.assertEqual(normalize_stage_names(["moment_fit", "collect"]), ["collect"])
        self.assertEqual(normalize_stage_names(["3", "monitor"]), ["monitor"])
        self.assertEqual(normalize_stage_names(["3", "monitor", "collect"]), ["monitor", "collect"])
        with self.assertRaises(ValueError):
            normalize_stage_names(["invalid_stage"])

    def test_stage_3_collect_skips_fitting(self):
        from unittest.mock import patch
        from moments2amplitudes.momentfit.runner import parse_args, run_momentfit

        args = parse_args(["configs/momentfit_test.yaml", "--stage", "3", "collect"])
        self.assertEqual(args.stage, ["3", "collect"])
        self.assertEqual(normalize_stage_names(args.stage), ["collect"])

        with patch("moments2amplitudes.momentfit.stage3_moment_fit.run_stage3") as mock_stage3, \
             patch("moments2amplitudes.momentfit.runner.run_collector", return_value=True) as mock_collect:
            rc = run_momentfit(config_path=args.config, stages=args.stage, dry_run=True)

        self.assertEqual(rc, 0)
        mock_stage3.assert_not_called()
        mock_collect.assert_called_once()

    def test_tbin_filter_normalization(self):
        self.assertIsNone(normalize_tbin_filter(None))
        self.assertIsNone(normalize_tbin_filter(["all"]))
        self.assertEqual(normalize_tbin_filter(["t010020", "t020032"]), ["t010020", "t020032"])
        self.assertEqual(normalize_tbin_filter(["0", "1"]), ["t010020", "t020032"])

    def test_tbin_index_mapping(self):
        self.assertEqual(TBIN_INDEX_MAP["t010020"], 0)
        self.assertEqual(TBIN_INDEX_MAP["t020032"], 1)
        self.assertEqual(TBIN_INDEX_MAP["t032050"], 2)
        self.assertEqual(TBIN_INDEX_MAP["t050075"], 3)
        self.assertEqual(TBIN_INDEX_MAP["t075100"], 4)

    def test_build_moment_fit_command(self):
        cfg = load_momentfit_config(self.config_path)
        cmd, run_dir = build_moment_fit_command(cfg, max_l=4, tbin_arg="0")

        self.assertEqual(cmd[0], "bash")
        self.assertTrue(cmd[1].endswith("RunMomentFit.sh"))
        self.assertIn("--cov-dir", cmd)
        self.assertIn("--max-l", cmd)
        self.assertIn("4", cmd)
        self.assertIn("--tbin", cmd)
        self.assertIn("0", cmd)
        self.assertIn("--data-dir", cmd)
        self.assertIn("--data-pattern", cmd)
        self.assertIn("--mcrecon-pattern", cmd)
        self.assertIn("--mcgen-pattern", cmd)
        self.assertIn("--weight-pattern", cmd)
        self.assertIn("MomentFit_m080200_nominal_FixedCov_Lmax4", run_dir)

    def test_brufit_data_config_parsing_and_aliases(self):
        from moments2amplitudes.momentfit.config import _parse_brufit_data_config, BruFitDataConfig

        # Test dictionary with alternate aliases
        custom_dict = {
            "data_dir": "/custom/path/data",
            "data_file": "{data_dir}/custom_data_{tbin}.root",
            "reconmc": "{data_dir}/custom_recon_{tbin}.root",
            "genmc": "{data_dir}/custom_gen_{tbin}.root",
            "weights": "{data_dir}/custom_weight_{tbin}.root",
            "tree": "custom_kin",
            "species": "Sig",
            "weight_name": "w",
            "use_generated_mc": False,
        }
        data_cfg = _parse_brufit_data_config(custom_dict)
        self.assertEqual(data_cfg.base_dir, "/custom/path/data")
        self.assertEqual(data_cfg.data, "{data_dir}/custom_data_{tbin}.root")
        self.assertEqual(data_cfg.mcrecon, "{data_dir}/custom_recon_{tbin}.root")
        self.assertEqual(data_cfg.mcgen, "{data_dir}/custom_gen_{tbin}.root")
        self.assertEqual(data_cfg.weight, "{data_dir}/custom_weight_{tbin}.root")
        self.assertEqual(data_cfg.tree_name, "custom_kin")
        self.assertEqual(data_cfg.weight_species, "Sig")
        self.assertEqual(data_cfg.weight_name, "w")
        self.assertFalse(data_cfg.use_generated_mc)

        # Test path resolution
        self.assertEqual(
            data_cfg.get_data_path("t020032"),
            "/custom/path/data/custom_data_t020032.root",
        )
        self.assertEqual(
            data_cfg.get_mcrecon_path("t020032"),
            "/custom/path/data/custom_recon_t020032.root",
        )

    def test_parse_args_requires_config(self):
        from moments2amplitudes.momentfit.runner import parse_args
        # Should exit with error if no config and no run-dir provided
        with self.assertRaises(SystemExit):
            parse_args([])

        # With positional config
        args = parse_args(["configs/momentfit_nominal.yaml"])
        self.assertEqual(args.config, "configs/momentfit_nominal.yaml")

        # With -c flag
        args_flag = parse_args(["-c", "configs/momentfit_nominal.yaml"])
        self.assertEqual(args_flag.config, "configs/momentfit_nominal.yaml")

        # Monitoring with --run-dir does not require config file
        args_mon = parse_args(["--run-dir", "/tmp/run_dir", "--monitor"])
        self.assertIsNone(args_mon.config)
        self.assertEqual(args_mon.run_dir, "/tmp/run_dir")
        self.assertTrue(args_mon.monitor)
        self.assertEqual(args_mon.stage, ["monitor"])

        # Collecting with --auto-retry and config
        args_col = parse_args(["configs/momentfit_nominal.yaml", "--collect", "--auto-retry"])
        self.assertEqual(args_col.config, "configs/momentfit_nominal.yaml")
        self.assertTrue(args_col.collect)
        self.assertTrue(args_col.auto_retry)
        self.assertEqual(args_col.stage, ["collect"])

    def test_mcmc_plot_flags_only_run_requested_monitor_plots(self):
        from unittest.mock import patch
        from moments2amplitudes.momentfit.runner import parse_args, run_momentfit

        args = parse_args(
            [
                "configs/momentfit_nominal.yaml",
                "--max-l",
                "6",
                "--plot-traces",
                "--plot-posteriors",
            ]
        )
        self.assertEqual(args.stage, ["monitor"])

        with patch(
            "moments2amplitudes.momentfit.runner.run_monitor", return_value=True
        ) as mock_monitor, patch(
            "moments2amplitudes.momentfit.stage4_plot_moments.run_stage4"
        ) as mock_stage4:
            result = run_momentfit(
                config_path=args.config,
                stages=args.stage,
                max_l_filter=args.max_l,
                plot_traces=args.plot_traces,
                plot_posteriors=args.plot_posteriors,
            )

        self.assertEqual(result, 0)
        mock_stage4.assert_not_called()
        mock_monitor.assert_called_once()
        monitor_options = mock_monitor.call_args.kwargs
        self.assertTrue(monitor_options["plot"])
        self.assertFalse(monitor_options["skip_trace"])
        self.assertFalse(monitor_options["skip_posterior"])
        self.assertTrue(monitor_options["skip_moments"])
        self.assertTrue(monitor_options["skip_acceptance"])

    def test_plotting_helpers_and_single_moment_overlay(self):
        import tempfile
        import numpy as np
        from moments2amplitudes.momentfit.stage4_plot_moments import (
            parse_moment_tuple,
            canonical_moment_name,
            format_moment_label,
            plot_single_moment,
        )

        self.assertEqual(parse_moment_tuple("H_0_2_0"), (0, 2, 0))
        self.assertEqual(parse_moment_tuple("H2_1_1"), (2, 1, 1))
        self.assertEqual(canonical_moment_name("gr_unnormalized_moments_0_2_0_vs_mass"), "H_0_2_0")
        self.assertIn("Re", format_moment_label("H_0_2_0"))
        self.assertIn("Im", format_moment_label("H_2_1_1"))

        # Test plot_single_moment with synthetic LA and MCMC data
        with tempfile.TemporaryDirectory() as tmpdir:
            la_data = {
                "mass": np.array([0.82, 0.86, 0.90]),
                "val": np.array([1000.0, 1500.0, 2000.0]),
                "err": np.array([50.0, 60.0, 70.0]),
            }
            mcmc_data = {
                "mass": np.array([0.82, 0.86, 0.90]),
                "val": np.array([980.0, 1520.0, 1990.0]),
                "err": np.array([45.0, 55.0, 65.0]),
            }

            # 1. Linear algebra individually
            la_plots = plot_single_moment(
                moment_name="H_0_0_0",
                tbin="t010020",
                max_l=4,
                out_dir=os.path.join(tmpdir, "la"),
                la_data=la_data,
                mcmc_data=None,
                mode="linear_algebra",
                formats=("png", "pdf"),
            )
            self.assertEqual(len(la_plots), 2)
            for p in la_plots:
                self.assertTrue(p.is_file(), f"Expected plot file not created: {p}")

            # 2. MCMC individually
            mcmc_plots = plot_single_moment(
                moment_name="H_0_0_0",
                tbin="t010020",
                max_l=4,
                out_dir=os.path.join(tmpdir, "mcmc"),
                la_data=None,
                mcmc_data=mcmc_data,
                mode="mcmc",
                formats=("png", "pdf"),
            )
            self.assertEqual(len(mcmc_plots), 2)
            for p in mcmc_plots:
                self.assertTrue(p.is_file(), f"Expected plot file not created: {p}")

            # 3. Overlay (on top of each other)
            overlay_plots = plot_single_moment(
                moment_name="H_0_0_0",
                tbin="t010020",
                max_l=4,
                out_dir=os.path.join(tmpdir, "overlay"),
                la_data=la_data,
                mcmc_data=mcmc_data,
                mode="overlay",
                formats=("png", "pdf"),
            )
            self.assertEqual(len(overlay_plots), 2)
            for p in overlay_plots:
                self.assertTrue(p.is_file(), f"Expected plot file not created: {p}")

    def test_load_mcmc_moments_prefers_monitor_root_file(self):
        import tempfile
        import types
        from unittest.mock import Mock, patch

        import numpy as np
        from moments2amplitudes.momentfit.stage4_plot_moments import load_mcmc_moments

        with tempfile.TemporaryDirectory() as tmpdir:
            root_path = Path(tmpdir) / "UnnormalizedMoments_vs_Mass_t010020.root"
            root_path.touch()

            class FakeGraph:
               def IsZombie(self):
                   return False

               def GetN(self):
                   return 2

               def GetPointX(self, index):
                   return [0.9, 0.8][index]

               def GetPointY(self, index):
                   return [20.0, 10.0][index]

               def GetErrorY(self, index):
                   return [2.0, 1.0][index]

            class FakeFile:
               def IsZombie(self):
                   return False

               def GetListOfKeys(self):
                   return [types.SimpleNamespace(GetName=lambda: "gr_unnormalized_moments_0_2_0_vs_mass")]

               def Get(self, _name):
                   return FakeGraph()

               def Close(self):
                   pass

            fake_root = types.SimpleNamespace(
               gROOT=types.SimpleNamespace(SetBatch=Mock()),
               TFile=types.SimpleNamespace(Open=Mock(return_value=FakeFile())),
            )
            fake_brufit = types.ModuleType("BruFitResults")
            fake_brufit.MomentsMCMC = Mock(side_effect=AssertionError("Should use saved ROOT graphs"))

            with patch.dict("sys.modules", {"ROOT": fake_root, "BruFitResults": fake_brufit}):
               data = load_mcmc_moments(tmpdir, max_l=4)

        self.assertEqual(list(data), ["H_0_2_0"])
        np.testing.assert_array_equal(data["H_0_2_0"]["mass"], [0.8, 0.9])
        np.testing.assert_array_equal(data["H_0_2_0"]["val"], [10.0, 20.0])

    def test_load_mcmc_moments_from_flat_pi0pi0_results(self):
        import numpy as np
        import tempfile
        import uproot
        from moments2amplitudes.momentfit.stage4_plot_moments import load_mcmc_moments

        with tempfile.TemporaryDirectory() as tmpdir:
            cfg = MomentFitConfig()
            cfg.analysis.t_variable = "tDist"
            cfg.analysis.mass_binning.variable = "Pi0Pi0_M"
            cfg.analysis.mass_binning.min = 1.0
            cfg.analysis.mass_binning.max = 1.2
            cfg.analysis.mass_binning.n_bins = 2
            cfg.plotting.mcmc_results_dir = tmpdir
            cfg.plotting.mcmc_results_layout = "flat_mass_t"
            cfg.plotting.mcmc_results_filename = "ResultsBruMcmcCovariance.root"
            cfg.plotting.mcmc_yield_branch = "Yld_PWA"
            cfg.plotting.mcmc_weight_branch = "weight"
            cfg.plotting.mcmc_acceptance_file = str(Path(tmpdir) / "acceptance.root")

            masses = [1.05, 1.15]
            tbin = "tDist-0.092500"
            for mass in masses:
                mass_dir = Path(tmpdir) / f"Pi0Pi0_M{mass:.6f}_{tbin}_"
                mass_dir.mkdir()
                with uproot.recreate(mass_dir / cfg.plotting.mcmc_results_filename) as root_file:
                    root_file["MCMCTree"] = {
                        "H_0_2_0": np.array([0.2, 0.3, 0.4]),
                        "H_0_4_0": np.array([0.1, 0.2, 0.3]),
                        "Yld_PWA": np.array([100.0, 200.0, 300.0]),
                        "weight": np.array([1.0, 2.0, 1.0]),
                    }

            with uproot.recreate(cfg.plotting.mcmc_acceptance_file) as root_file:
                root_file["acceptance"] = {
                    "mass": np.array(masses),
                    "t": np.array([-0.0925, -0.0925]),
                    "acceptance": np.array([0.5, 0.25]),
                }

            data = load_mcmc_moments(
                Path(tmpdir) / "unused",
                max_l=2,
                cfg=cfg,
                tbin=tbin,
            )

        self.assertEqual(list(data), ["H_0_0_0", "H_0_2_0"])
        np.testing.assert_allclose(data["H_0_2_0"]["mass"], masses)
        self.assertAlmostEqual(data["H_0_2_0"]["val"][0], 65.0)
        self.assertAlmostEqual(data["H_0_0_0"]["val"][0], 400.0)

    def test_load_mcmc_moments_flat_uproot_error_falls_back_to_pyroot(self):
        import numpy as np
        import tempfile
        import types
        from unittest.mock import patch, Mock
        import uproot
        from moments2amplitudes.momentfit.stage4_plot_moments import load_mcmc_moments

        with tempfile.TemporaryDirectory() as tmpdir:
            cfg = MomentFitConfig()
            cfg.analysis.t_variable = "tDist"
            cfg.analysis.mass_binning.variable = "Pi0Pi0_M"
            cfg.analysis.mass_binning.min = 1.0
            cfg.analysis.mass_binning.max = 1.1
            cfg.analysis.mass_binning.n_bins = 1
            cfg.plotting.mcmc_results_dir = tmpdir
            cfg.plotting.mcmc_results_layout = "flat_mass_t"
            cfg.plotting.mcmc_results_filename = "ResultsBruMcmcCovariance.root"
            cfg.plotting.mcmc_yield_branch = "Yld_PWA"
            cfg.plotting.mcmc_weight_branch = "weight"

            tbin = "tDist-0.257500"
            mass_dir = Path(tmpdir) / f"Pi0Pi0_M1.050000_{tbin}_"
            mass_dir.mkdir()
            (mass_dir / cfg.plotting.mcmc_results_filename).write_bytes(b"corrupt_for_uproot")

            class FakeBranch:
                def __init__(self, name):
                    self._name = name

                def GetName(self):
                    return self._name

            class FakeTree:
                def GetListOfBranches(self):
                    return [FakeBranch(n) for n in ("H_0_2_0", "Yld_PWA", "weight")]

            class FakeFile:
                def IsZombie(self):
                    return False

                def Get(self, name):
                    return FakeTree() if name == "MCMCTree" else None

                def Close(self):
                    pass

            class FakeRdf:
                def __init__(self, *_args):
                    pass

                def AsNumpy(self, _cols):
                    return {
                        "Yld_PWA": np.array([100.0, 200.0]),
                        "weight": np.array([1.0, 1.0]),
                        "H_0_2_0": np.array([0.2, 0.4]),
                    }

            fake_root = types.SimpleNamespace(
                gROOT=types.SimpleNamespace(SetBatch=Mock()),
                TFile=types.SimpleNamespace(Open=Mock(return_value=FakeFile())),
                RDataFrame=FakeRdf,
            )

            with patch.object(uproot, "open", side_effect=ValueError("read length must be non-negative or -1")), \
                 patch.dict("sys.modules", {"ROOT": fake_root}):
                data = load_mcmc_moments(Path(tmpdir) / "unused", max_l=2, cfg=cfg, tbin=tbin)

        self.assertIsNotNone(data)
        self.assertEqual(list(data), ["H_0_0_0", "H_0_2_0"])
        self.assertAlmostEqual(float(data["H_0_0_0"]["val"][0]), 150.0)
        self.assertAlmostEqual(float(data["H_0_2_0"]["val"][0]), 25.0)

    def test_stage4_exports_flat_mcmc_moments_for_mom2amp(self):
        import tempfile
        from types import SimpleNamespace
        from unittest.mock import patch

        import numpy as np
        try:
            import ROOT
        except ImportError:
            self.skipTest("PyROOT is required for ROOT TGraphErrors export test")

        from moments2amplitudes.momentfit.stage4_plot_moments import (
            _process_stage4_plot_group,
        )
        from moments2amplitudes.plotter import resolve_unnormalized_moments_file
        from moments2amplitudes.rundir import RunDirectory
        from moments2amplitudes.schema import FitConfig

        tbin = "tDist-0.092500"
        with tempfile.TemporaryDirectory() as tmpdir:
            source_dir = Path(tmpdir) / "CutData"
            source_dir.mkdir()
            cfg = SimpleNamespace(
                analysis=SimpleNamespace(
                    subsystem="Pi0Pi0",
                    beam_pol_label="All",
                    mass_binning=SimpleNamespace(
                        min=1.0, max=1.2, label="m(pi0 pi0)", unit="GeV"
                    ),
                ),
                moment_fit=SimpleNamespace(
                    get_run_dir=lambda *_args: str(Path(tmpdir) / "run"),
                ),
                plotting=SimpleNamespace(
                    mcmc_results_dir=str(source_dir),
                    mcmc_results_layout="flat_mass_t",
                    output_dir=str(Path(tmpdir) / "plots"),
                    get_output_dir=lambda *_args: str(Path(tmpdir) / "plots"),
                    formats=["png"],
                    grid=False,
                ),
                linear_algebra=SimpleNamespace(
                    get_output_dir=lambda *_args: str(Path(tmpdir) / "linear_algebra"),
                ),
                environment=SimpleNamespace(moments_main_dir=""),
            )
            moment_data = {
                "H_0_0_0": {
                    "mass": np.array([1.15, 1.05]),
                    "val": np.array([200.0, 100.0]),
                    "err": np.array([20.0, 10.0]),
                },
                "H_0_2_0": {
                    "mass": np.array([1.15, 1.05]),
                    "val": np.array([12.0, 6.0]),
                    "err": np.array([2.0, 1.0]),
                },
            }
            task = (cfg, tbin, 4, ("mcmc",), (), True, False)
            with patch(
                "moments2amplitudes.momentfit.stage4_plot_moments.load_linear_algebra_moments",
                return_value=None,
            ) as load_linear_algebra, patch(
                "moments2amplitudes.momentfit.stage4_plot_moments.load_mcmc_moments",
                return_value=moment_data,
            ), patch(
                "moments2amplitudes.momentfit.stage4_plot_moments.plot_single_moment",
            ):
                _process_stage4_plot_group(task)
            load_linear_algebra.assert_not_called()

            graph_path = (
                source_dir / f"UnnormalizedMoments_vs_Mass_{tbin}_maxL_4.root"
            )
            self.assertTrue(graph_path.is_file())
            root_file = ROOT.TFile.Open(str(graph_path), "READ")
            try:
                graph = root_file.Get("gr_unnormalized_moments_0_2_0_vs_mass")
                self.assertIsNotNone(graph)
                self.assertEqual(graph.GetN(), 2)
                self.assertEqual(graph.GetPointX(0), 1.05)
            finally:
                root_file.Close()

            fit_cfg = FitConfig()
            fit_cfg.dataset.moments_dir = str(source_dir)
            fit_cfg.dataset.bin_layout = "flat_mass_t"
            fit_cfg.dataset.t_bin = tbin
            fit_cfg.chi2.max_l = 4
            self.assertEqual(
                resolve_unnormalized_moments_file(fit_cfg),
                graph_path,
            )
            fit_cfg.dataset.t_bin = None
            self.assertEqual(
                resolve_unnormalized_moments_file(
                    fit_cfg,
                    RunDirectory(Path(tmpdir) / tbin),
                ),
                graph_path,
            )

    def test_pi0pi0_acceptance_config_sets_external_plot_source(self):
        cfg = load_momentfit_config("configs/momentfit_pi0pi0_acceptance.yaml")
        self.assertNotIn("linear_algebra", cfg.stages)
        self.assertFalse(cfg.plotting.plot_linear_algebra)
        self.assertFalse(cfg.plotting.plot_overlay)
        self.assertEqual(cfg.plotting.mcmc_results_dir, cfg.moment_fit.acceptance_source_dir)
        self.assertEqual(cfg.plotting.mcmc_results_layout, "flat_mass_t")
        self.assertEqual(cfg.plotting.mcmc_results_filename, "ResultsBruMcmcCovariance.root")
        self.assertEqual(cfg.plotting.mcmc_tree_name, "MCMCTree")
        self.assertEqual(cfg.plotting.mcmc_yield_branch, "Yld_PWA")

    def test_load_mcmc_moments_excludes_retry_backup_bins(self):
        import tempfile
        import types
        from unittest.mock import Mock, patch

        import numpy as np
        from moments2amplitudes.momentfit.stage4_plot_moments import load_mcmc_moments

        with tempfile.TemporaryDirectory() as tmpdir:
            for name in (
               "Mpi0eta0.820000_",
               "Mpi0eta0.860000_",
               "Mpi0eta0.900000_.bak_retry",
            ):
               (Path(tmpdir) / name).mkdir()

            discovered_bins = []

            class FakeMCMC:
               def __init__(self, **kwargs):
                   self.fit_bin_dirs = kwargs["fit_bin_dir"]
                   discovered_bins.extend(self.fit_bin_dirs)

               def get_moment_name_list(self):
                   return ["H_0_2_0"]

               def get_unnormalized_moments_vs_mass(self, _name, skip_failed):
                   self.skip_failed = skip_failed
                   return (
                       np.array([0.82, 0.86]),
                       np.array([1.0, 2.0]),
                       np.array([0.1, 0.2]),
                   )

            fake_brufit = types.ModuleType("BruFitResults")
            fake_brufit.MomentsMCMC = FakeMCMC

            with patch.dict("sys.modules", {"ROOT": None, "BruFitResults": fake_brufit}):
               data = load_mcmc_moments(tmpdir, max_l=4)

        self.assertEqual(list(data), ["H_0_2_0", "H_0_0_0"])
        np.testing.assert_array_equal(data["H_0_2_0"]["val"], [1.0, 2.0])
        self.assertEqual(discovered_bins, ["Mpi0eta0.820000_", "Mpi0eta0.860000_"])

    def test_multi_lmax_overlay_has_four_series_and_skips_cached_mcmc_plots(self):
        import tempfile
        from types import SimpleNamespace
        from unittest.mock import Mock, patch

        import numpy as np
        from matplotlib.axes import Axes
        from matplotlib.figure import Figure
        from moments2amplitudes.momentfit.stage4_plot_moments import (
            plot_multi_max_l_moment,
            plot_moments_across_tbins,
            run_stage4,
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            data_by_max_l = {
                max_l: {
                    "H_0_2_0": {
                        "mass": np.array([0.82, 0.86]),
                        "val": np.array([1.0, 2.0]),
                        "err": np.array([0.1, 0.2]),
                    }
                }
                for max_l in (4, 6)
            }
            plot_dir = Path(tmpdir) / "comparison"
            original_errorbar = Axes.errorbar
            original_set_ylabel = Axes.set_ylabel
            with patch.object(
                Axes, "errorbar", autospec=True, side_effect=original_errorbar
            ) as mock_errorbar, patch.object(
                Axes, "set_ylabel", autospec=True, side_effect=original_set_ylabel
            ) as mock_ylabel:
                plot_paths = plot_multi_max_l_moment(
                    moment_name="H_0_2_0",
                    tbin="t010020",
                    max_ls=[4, 6],
                    out_dir=str(plot_dir),
                    la_by_max_l=data_by_max_l,
                    mcmc_by_max_l=data_by_max_l,
                    formats=("png",),
                )
            self.assertEqual(mock_errorbar.call_count, 4)
            self.assertEqual(
                {call.kwargs["label"] for call in mock_errorbar.call_args_list},
                {
                    "Linear Algebra (Lmax=4)",
                    "BruFit MCMC (Lmax=4)",
                    "Linear Algebra (Lmax=6)",
                    "BruFit MCMC (Lmax=6)",
                },
            )
            self.assertEqual(
                len({call.kwargs["color"] for call in mock_errorbar.call_args_list}),
                4,
            )
            self.assertEqual(mock_ylabel.call_args.args[1], r"Unnormalized $H_{0}(2,0)$")
            self.assertTrue(plot_paths[0].is_file())

            tbin_data = {
                tbin: data_by_max_l
                for tbin in ("t010020", "t020032")
            }
            t_plot_dir = Path(tmpdir) / "moments_vs_t"
            original_errorbar = Axes.errorbar
            original_grid = Axes.grid
            original_set_title = Axes.set_title
            original_suptitle = Figure.suptitle
            original_figure_legend = Figure.legend
            original_axes_legend = Axes.legend
            with patch.object(
                Axes, "errorbar", autospec=True, side_effect=original_errorbar
            ) as mock_errorbar, patch.object(
                Axes, "grid", autospec=True, side_effect=original_grid
            ) as mock_grid, patch.object(
                Axes, "set_title", autospec=True, side_effect=original_set_title
            ) as mock_axis_title, patch.object(
                Figure, "suptitle", autospec=True, side_effect=original_suptitle
            ) as mock_figure_title, patch.object(
                Figure, "legend", autospec=True, side_effect=original_figure_legend
            ) as mock_figure_legend, patch.object(
                Axes, "legend", autospec=True, side_effect=original_axes_legend
            ) as mock_axes_legend:
                t_plot_paths = plot_moments_across_tbins(
                    moments=["H_0_2_0"],
                    tbins=["t020032", "t010020"],
                    max_ls=[4, 6],
                    out_dir=str(t_plot_dir),
                    la_by_tbin=tbin_data,
                    mcmc_by_tbin=tbin_data,
                    formats=("png",),
                )
            self.assertEqual(mock_errorbar.call_count, 8)
            self.assertEqual(
                len({call.kwargs["color"] for call in mock_errorbar.call_args_list}),
                4,
            )
            self.assertEqual(
                {call.args[1] for call in mock_ylabel.call_args_list},
                {r"Unnormalized $H_{0}(2,0)$"},
            )
            grid_calls = [
                call for call in mock_grid.call_args_list
                if call.kwargs.get("which") == "both"
            ]
            self.assertEqual(len(grid_calls), 2)
            self.assertTrue(all(call.args[1] is False for call in grid_calls))
            self.assertEqual(
                [call.args[1] for call in mock_axis_title.call_args_list],
                [
                    r"$0.100 < -t < 0.200\ \mathrm{GeV}^2$",
                    r"$0.200 < -t < 0.325\ \mathrm{GeV}^2$",
                ],
            )
            mock_figure_title.assert_not_called()
            mock_figure_legend.assert_called_once()
            self.assertEqual(mock_figure_legend.call_args.kwargs["loc"], "upper center")
            self.assertEqual(
                mock_figure_legend.call_args.kwargs["bbox_to_anchor"], (0.5, 0.98)
            )
            self.assertEqual(mock_figure_legend.call_args.kwargs["ncol"], 4)
            mock_axes_legend.assert_not_called()
            self.assertTrue(t_plot_paths[0].is_file())

            run_dirs = {}
            for max_l in (4, 6):
                run_dir = Path(tmpdir) / f"run_lmax_{max_l}"
                for tbin in ("t010020", "t020032"):
                    tbin_dir = run_dir / tbin
                    tbin_dir.mkdir(parents=True)
                    (tbin_dir / f"UnnormalizedMoments_vs_Mass_{tbin}.root").touch()
                run_dirs[max_l] = run_dir

            cfg = SimpleNamespace(
                analysis=SimpleNamespace(
                    subsystem="EtaPi0",
                    tbins=["t010020", "t020032"],
                    max_l=[4, 6],
                    beam_pol_label="All",
                    mass_binning=SimpleNamespace(min=0.8, max=2.0),
                ),
                plotting=SimpleNamespace(
                    plot_linear_algebra=False,
                    plot_mcmc=True,
                    plot_overlay=True,
                    moments=["all"],
                    grid=False,
                    output_dir=str(Path(tmpdir) / "stage4"),
                    formats=["png"],
                    get_output_dir=lambda tbin, max_l: str(Path(tmpdir) / "stage4" / tbin / f"maxL_{max_l}"),
                    max_parallel_workers=1,
                ),
                linear_algebra=SimpleNamespace(
                    get_output_dir=lambda _tbin, max_l, _label: str(Path(tmpdir) / f"la_{max_l}")
                ),
                environment=SimpleNamespace(moments_main_dir=""),
                moment_fit=SimpleNamespace(
                    get_run_dir=lambda max_l, _m_min, _m_max: str(run_dirs[max_l]),
                ),
            )

            with patch(
                "moments2amplitudes.momentfit.stage4_plot_moments.load_linear_algebra_moments",
                return_value=data_by_max_l[4],
            ), patch(
                "moments2amplitudes.momentfit.stage4_plot_moments.load_mcmc_moments",
                side_effect=[
                    data_by_max_l[4],
                    data_by_max_l[6],
                    data_by_max_l[4],
                    data_by_max_l[6],
                ],
            ), patch(
                "moments2amplitudes.momentfit.stage4_plot_moments.plot_single_moment"
            ) as mock_single_plot, patch(
                "moments2amplitudes.momentfit.stage4_plot_moments.plot_multi_max_l_moment",
                return_value=[Path("combined.png")],
            ) as mock_multi_plot, patch(
                "moments2amplitudes.momentfit.stage4_plot_moments.plot_moments_across_tbins",
                return_value=[Path("moments_vs_t.png")],
            ) as mock_t_plot:
                self.assertTrue(run_stage4(cfg))

            mock_single_plot.assert_not_called()
            self.assertEqual(mock_multi_plot.call_count, 2)
            self.assertEqual(
                set(mock_multi_plot.call_args.kwargs["la_by_max_l"]),
                {4, 6},
            )
            self.assertEqual(
                set(mock_multi_plot.call_args.kwargs["mcmc_by_max_l"]),
                {4, 6},
            )
            mock_t_plot.assert_called_once()
            self.assertEqual(
                set(mock_t_plot.call_args.kwargs["la_by_tbin"]),
                {"t010020", "t020032"},
            )

    def test_stage4_processes_tbin_lmax_jobs_in_parallel(self):
        import tempfile
        from moments2amplitudes.momentfit.stage4_plot_moments import run_stage4

        with tempfile.TemporaryDirectory() as tmpdir:
            cfg = MomentFitConfig()
            cfg.analysis.tbins = ["t010020", "t020032"]
            cfg.analysis.max_l = [4, 6]
            cfg.environment.moments_main_dir = ""
            cfg.linear_algebra.output_base_dir = os.path.join(tmpdir, "linear")
            cfg.moment_fit.output_dir_template = os.path.join(
                tmpdir, "mcmc_m{tag_min:03d}{tag_max:03d}_L{maxL}"
            )
            cfg.plotting.output_dir = os.path.join(tmpdir, "plots")
            cfg.plotting.max_parallel_workers = 2
            cfg.plotting.plot_linear_algebra = True
            cfg.plotting.plot_mcmc = False
            cfg.plotting.plot_overlay = False
            cfg.plotting.grid = False
            cfg.plotting.formats = ["png"]

            self.assertTrue(run_stage4(cfg))

    def test_parse_args_plot_cov(self):
        from moments2amplitudes.momentfit.runner import parse_args, normalize_stage_names

        args = parse_args(["configs/momentfit_nominal.yaml", "--plot-cov", "--plot-cov-bins", "1.300", "1.340"])
        self.assertTrue(args.plot_cov)
        self.assertEqual(args.plot_cov_bins, ["1.300", "1.340"])
        self.assertEqual(args.stage, ["plot_covariance"])

        self.assertEqual(
            normalize_stage_names(["plot_cov", "cov", "plot_covariance"]),
            ["plot_covariance"],
        )

    def test_covariance_plotting_and_spd_diagnostics(self):
        import tempfile
        from moments2amplitudes.momentfit.plot_covariance import (
            cov_to_correlation,
            check_positive_definite,
            plot_covariance_comparison_single_bin,
            plot_covariance_for_directory,
        )

        # Check existing nominal covariance file pair if available
        cov_dir = "Moments.out/nominal/t010020/All.maxL_8"
        raw_p = os.path.join(cov_dir, "covariance_matrix_Mpi0eta_1.300.root")
        aligned_p = os.path.join(cov_dir, "BruCovMatrix_Mpi0eta_1.300.root")

        if os.path.isfile(raw_p) and os.path.isfile(aligned_p):
            with tempfile.TemporaryDirectory() as tmpdir:
                res = plot_covariance_comparison_single_bin(
                    raw_path=raw_p,
                    aligned_path=aligned_p,
                    output_dir=tmpdir,
                    mass_bin_label="Mpi0eta_1.300",
                    tbin="t010020",
                    max_l=8,
                    formats=["png", "pdf"],
                )
                self.assertIsNotNone(res)
                self.assertFalse(res["raw_is_spd"], "Raw covariance was expected to be indefinite")
                self.assertTrue(res["aligned_is_spd"], "Aligned covariance must be strictly SPD")
                self.assertGreater(res["aligned_min_eigenval"], 0.0)
                self.assertEqual(len(res["saved_plots"]), 4)
                for p in res["saved_plots"]:
                    self.assertTrue(os.path.isfile(p), f"Plot file not created: {p}")

                # Test plot_covariance_for_directory with filter
                dir_plots = plot_covariance_for_directory(
                    cov_dir=cov_dir,
                    output_dir=tmpdir,
                    mass_bins_filter=["1.300"],
                    tbin="t010020",
                    max_l=8,
                    formats=["png"],
                )
                self.assertGreaterEqual(len(dir_plots), 1)

    def test_covariance_plot_uses_clear_group_axis_labels(self):
        import tempfile
        from unittest.mock import patch

        import numpy as np
        from matplotlib.axes import Axes
        from moments2amplitudes.momentfit.plot_covariance import (
            plot_covariance_comparison_single_bin,
        )

        raw_cov = np.array(
            [
                [-1.0, 1.4, 0.1, 0.0],
                [1.4, 1.0, 0.0, 0.1],
                [0.1, 0.0, 1.0, 0.0],
                [0.0, 0.1, 0.0, 1.0],
            ]
        )
        aligned_cov = np.eye(4)
        parameter_names = ["H_0_0_0", "H_0_2_0", "H_1_1_0", "Yield"]
        original_set_xticks = Axes.set_xticks
        original_text = Axes.text
        original_axvspan = Axes.axvspan
        original_scatter = Axes.scatter
        original_imshow = Axes.imshow

        with tempfile.TemporaryDirectory() as tmpdir, patch(
            "moments2amplitudes.momentfit.plot_covariance.load_covariance_matrix",
            side_effect=[
                (raw_cov, parameter_names),
                (aligned_cov, parameter_names),
            ],
        ), patch.object(
            Axes, "set_xticks", autospec=True, side_effect=original_set_xticks
        ) as mock_set_xticks, patch.object(
            Axes, "text", autospec=True, side_effect=original_text
        ) as mock_text, patch.object(
            Axes, "axvspan", autospec=True, side_effect=original_axvspan
        ) as mock_negative_modes, patch.object(
            Axes, "scatter", autospec=True, side_effect=original_scatter
        ) as mock_negative_diagonal, patch.object(
            Axes, "imshow", autospec=True, side_effect=original_imshow
        ) as mock_imshow:
            result = plot_covariance_comparison_single_bin(
                raw_path="raw.root",
                aligned_path="aligned.root",
                output_dir=tmpdir,
                mass_bin_label="Mpi0eta_1.620",
                formats=["png"],
            )
            plot_was_saved = Path(result["saved_plots"][0]).is_file()
            covariance_plot_was_saved = Path(result["saved_plots"][1]).is_file()

        self.assertIsNotNone(result)
        self.assertEqual(mock_text.call_count, 0)
        self.assertEqual(mock_negative_modes.call_count, 1)
        self.assertEqual(mock_negative_modes.call_args.args[1], 0.5)
        self.assertGreater(mock_negative_modes.call_args.args[2], 0.5)
        self.assertIn("Non-positive raw modes", mock_negative_modes.call_args.kwargs["label"])
        self.assertEqual(mock_negative_diagonal.call_count, 1)
        self.assertEqual(mock_negative_diagonal.call_args.args[1].tolist(), [0])
        self.assertEqual(mock_imshow.call_count, 5)
        self.assertTrue(
            all(
                call.kwargs["origin"] == "lower"
                for call in mock_imshow.call_args_list[:3]
            )
        )
        self.assertTrue(
            all(
                call.kwargs["origin"] == "upper"
                for call in mock_imshow.call_args_list[3:]
            )
        )
        self.assertEqual(
            [call.kwargs["labels"] for call in mock_set_xticks.call_args_list],
            [
                ["H 0", "H 1", "Yield"],
                ["H 0", "H 1", "Yield"],
                ["H 0", "H 1", "Yield"],
                ["H 0", "H 1", "Yield"],
                ["H 0", "H 1", "Yield"],
            ],
        )
        self.assertTrue(plot_was_saved)
        self.assertTrue(covariance_plot_was_saved)

    def test_covariance_mass_bin_plots_run_in_parallel_before_summary(self):
        import tempfile
        from unittest.mock import Mock, patch

        from moments2amplitudes.momentfit.plot_covariance import plot_covariance_for_directory

        with tempfile.TemporaryDirectory() as tmpdir:
            cov_dir = Path(tmpdir) / "cov"
            cov_dir.mkdir()
            mass_labels = ["Mpi0eta_0.820", "Mpi0eta_0.860", "Mpi0eta_0.900"]
            for label in mass_labels:
                (cov_dir / f"covariance_matrix_{label}.root").touch()
                (cov_dir / f"BruCovMatrix_{label}.root").touch()

            jobs_finished = []
            worker_limits = []
            worker_results = [
                {
                    "mass_label": label,
                    "raw_n_neg_eigenvals": 1,
                    "aligned_is_spd": True,
                    "aligned_min_eigenval": 0.1,
                    "saved_plots": [f"{label}.png"],
                }
                for label in mass_labels
            ]

            class InlineExecutor:
                def __init__(self, max_workers):
                    self.max_workers = max_workers
                    worker_limits.append(max_workers)

                def __enter__(self):
                    return self

                def __exit__(self, *_args):
                    return False

                def map(self, worker, jobs):
                    results = [worker(job) for job in jobs]
                    jobs_finished.append(True)
                    return results

            bin_worker = Mock(side_effect=worker_results)

            def summarize_after_bins(**_kwargs):
                self.assertTrue(jobs_finished)
                return ["summary.png"]

            with patch(
                "moments2amplitudes.momentfit.plot_covariance.ProcessPoolExecutor",
                InlineExecutor,
            ), patch(
                "moments2amplitudes.momentfit.plot_covariance._plot_covariance_bin_job",
                bin_worker,
            ), patch(
                "moments2amplitudes.momentfit.plot_covariance.plot_covariance_summary_across_mass",
                side_effect=summarize_after_bins,
            ) as summary_plot:
                saved = plot_covariance_for_directory(
                    cov_dir=str(cov_dir),
                    formats=["png"],
                    max_workers=2,
                )

        self.assertEqual(bin_worker.call_count, 3)
        self.assertEqual(worker_limits, [2])
        self.assertEqual(summary_plot.call_count, 1)
        self.assertEqual(len(saved), 4)

    def test_vectorized_chain_diagnostics_and_collector_cache(self):
        import importlib.util
        import tempfile
        import numpy as np
        import uproot
        from unittest.mock import patch
        import BruFitResults as BFR

        spec = importlib.util.spec_from_file_location("MomentFitCollector", "macros/MomentFitCollector.py")
        mfc = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mfc)

        with tempfile.TemporaryDirectory() as tmpdir:
            run_dir = Path(tmpdir)
            tbin_dir = run_dir / "t010020"
            bin0_dir = tbin_dir / "Mpi0eta0.820000_"
            bin0_dir.mkdir(parents=True)
            root_path = bin0_dir / "ResultsBruMcmcFixedCovariance.root"

            rng = np.random.default_rng(123)
            n_entries = 1200
            weights = rng.integers(1, 5, size=n_entries).astype(np.float64)
            h_0_0_0 = np.cumsum(rng.normal(0.0, 0.2, size=n_entries)).astype(np.float64)
            h_0_2_0 = rng.normal(1.5, 0.3, size=n_entries).astype(np.float64)
            h_0_2_0_err = rng.uniform(0.01, 0.05, size=n_entries).astype(np.float64)

            with uproot.recreate(root_path) as uf:
                uf["MCMCTree"] = {
                    "weight": weights,
                    "H_0_0_0": h_0_0_0,
                    "H_0_2_0": h_0_2_0,
                    "H_0_2_0_err": h_0_2_0_err,
                }
            self.assertGreater(root_path.stat().st_size, 10240)

            # Compare vectorized uproot diagnostics against reference scalar ACF formula
            bfr_diag = BFR.compute_chain_diagnostics_from_root(str(root_path), burn_in=200)
            mfc_diag = mfc.compute_bin_diagnostics_from_root(str(root_path), burn_in=200)
            self.assertIsNotNone(bfr_diag)
            self.assertIsNotNone(mfc_diag)
            self.assertEqual(set(bfr_diag["per_moment"].keys()), {"H_0_0_0", "H_0_2_0"})

            int_w = np.maximum(1, np.round(weights)).astype(int)
            for name, raw_arr in [("H_0_0_0", h_0_0_0), ("H_0_2_0", h_0_2_0)]:
                d = np.repeat(raw_arr, int_w)[200:]
                acf = BFR._compute_autocorrelation_fft(d, max_lag=len(d) // 2)
                tau_ref = 0.5
                for lag in range(1, len(acf)):
                    if acf[lag] <= 0:
                        break
                    tau_ref += acf[lag]
                ess_ref = min(float(len(d)), len(d) / (2.0 * tau_ref))
                self.assertAlmostEqual(bfr_diag["per_moment"][name]["tau"], tau_ref, places=10)
                self.assertAlmostEqual(bfr_diag["per_moment"][name]["ess"], ess_ref, places=10)
                self.assertAlmostEqual(mfc_diag["per_moment"][name]["tau"], tau_ref, places=10)
                self.assertAlmostEqual(mfc_diag["per_moment"][name]["ess"], ess_ref, places=10)

            # Evaluate tbin populates .collector_diag_cache.json
            evals1 = mfc.evaluate_tbin(
                tbin_idx=0, tbin_name="t010020", tbin_dir=str(tbin_dir), run_dir=str(run_dir),
                m_min=0.8, m_max=2.0, n_bins=30, ess_threshold=20.0, burn_in=200,
            )
            self.assertEqual(len(evals1), 30)
            self.assertEqual(evals1[0]["status"], "SUCCESS")
            self.assertAlmostEqual(evals1[0]["mean_ess"], mfc_diag["ess_mean"], places=10)
            cache_file = tbin_dir / ".collector_diag_cache.json"
            self.assertTrue(cache_file.is_file())

            # Second call with same ROOT file hits cache without invoking _inspect_root_bin_task
            with patch.object(mfc, "_inspect_root_bin_task", side_effect=AssertionError("Should hit cache")) as mock_insp:
                evals2 = mfc.evaluate_tbin(
                    tbin_idx=0, tbin_name="t010020", tbin_dir=str(tbin_dir), run_dir=str(run_dir),
                    m_min=0.8, m_max=2.0, n_bins=30, ess_threshold=100000.0, burn_in=200,
                )
                mock_insp.assert_not_called()
            # Threshold recomputed dynamically from cached per_moment_ess
            self.assertFalse(evals2[0]["is_successful"])
            self.assertEqual(evals2[0]["n_low_ess"], 2)

            # Single-job fast path evaluates only requested bin_idx
            evals_single = mfc.evaluate_tbin(
                tbin_idx=0, tbin_name="t010020", tbin_dir=str(tbin_dir), run_dir=str(run_dir),
                m_min=0.8, m_max=2.0, n_bins=30, ess_threshold=20.0, burn_in=200, target_bin_idx=0,
            )
            self.assertEqual(len(evals_single), 1)
            self.assertEqual(evals_single[0]["bin_idx"], 0)

            # End-to-end CLI subprocess run exercising ProcessPoolExecutor (> 2 uncached bins)
            import subprocess, sys, json
            for b_i, b_center in [(1, 0.86), (2, 0.90), (3, 0.94)]:
                bdir = tbin_dir / f"Mpi0eta{b_center:.6f}_"
                bdir.mkdir(parents=True)
                with uproot.recreate(bdir / "ResultsBruMcmcFixedCovariance.root") as uf:
                    uf["MCMCTree"] = {
                        "weight": weights,
                        "H_0_0_0": h_0_0_0,
                        "H_0_2_0": h_0_2_0,
                    }
            summary_json = run_dir / "summary_4bins.json"
            proc = subprocess.run(
                [
                    sys.executable, "macros/MomentFitCollector.py",
                    "--run-dir", str(run_dir), "--tbin", "0",
                    "--m-min", "0.8", "--m-max", "0.96", "--n-bins", "4",
                    "--burn-in", "200", "--ess-threshold", "1.0",
                    "--non-interactive", "--no-exec",
                    "--summary-json", str(summary_json),
                ],
                capture_output=True, text=True, check=True,
            )
            self.assertEqual(proc.returncode, 0)
            summary = json.loads(summary_json.read_text())
            self.assertEqual(summary["total_bins"], 4)
            self.assertEqual(summary["successful_count"], 4)

    def test_mcmc_and_diagnostics_config_yaml_and_validation(self):
        import tempfile
        import yaml

        for yaml_path in ["configs/momentfit_nominal.yaml", "configs/momentfit_test.yaml"]:
            cfg = load_momentfit_config(yaml_path)
            self.assertTrue(cfg.moment_fit.mcmc.fixed_covariance)
            self.assertTrue(cfg.moment_fit.mcmc.use_covariance)
            self.assertTrue(cfg.moment_fit.mcmc.set_init_value)
            self.assertTrue(cfg.moment_fit.mcmc.use_gj_frame)
            self.assertEqual(cfg.moment_fit.mcmc.min_acceptance, 0.05)
            self.assertEqual(cfg.moment_fit.mcmc.max_acceptance, 0.15)
            self.assertEqual(cfg.moment_fit.mcmc.get_target_acceptance(), 0.10)
            self.assertEqual(cfg.moment_fit.mcmc.tune_mode, "MappedRhat")
            self.assertEqual(cfg.moment_fit.mcmc.mc_integration_bins, 50)
            self.assertEqual(cfg.moment_fit.diagnostics.max_retry_iters, 200000)
            self.assertAlmostEqual(cfg.moment_fit.diagnostics.burnin_fraction, 0.10)
            self.assertAlmostEqual(cfg.moment_fit.diagnostics.low_acceptance_threshold, 0.03)
            self.assertAlmostEqual(cfg.moment_fit.diagnostics.gibbs_low_acceptance_threshold, 0.12)
            self.assertAlmostEqual(cfg.moment_fit.diagnostics.high_acceptance_threshold, 0.35)
            self.assertFalse(cfg.moment_fit.diagnostics.recondition_covariance)
            self.assertIsNone(cfg.moment_fit.diagnostics.min_ess_threshold)
            self.assertEqual(validate_momentfit_config(cfg, check_files=False), [])

        with tempfile.TemporaryDirectory() as tmpdir:
            custom_yaml = Path(tmpdir) / "custom.yaml"
            raw = yaml.safe_load(Path("configs/momentfit_test.yaml").read_text())
            raw["moment_fit"]["mcmc"]["gibbs_block_size"] = 0
            raw["moment_fit"]["mcmc"]["gibbs_block_size_by_max_l"] = {"6": 12, 8: 16}
            raw["moment_fit"]["mcmc"]["fixed_covariance"] = False
            raw["moment_fit"]["diagnostics"]["recondition_covariance"] = True
            raw["moment_fit"]["diagnostics"]["recondition_shrinkage"] = 0.25
            custom_yaml.write_text(yaml.safe_dump(raw))

            cfg_custom = load_momentfit_config(custom_yaml)
            self.assertEqual(cfg_custom.moment_fit.mcmc.get_gibbs_block_size(4), 0)
            self.assertEqual(cfg_custom.moment_fit.mcmc.get_gibbs_block_size(6), 12)
            self.assertEqual(cfg_custom.moment_fit.mcmc.get_gibbs_block_size(8), 16)
            self.assertFalse(cfg_custom.moment_fit.mcmc.fixed_covariance)
            self.assertTrue(cfg_custom.moment_fit.diagnostics.recondition_covariance)
            self.assertEqual(validate_momentfit_config(cfg_custom, check_files=False), [])

            # Invalid bounds caught by validation
            cfg_bad = load_momentfit_config(custom_yaml)
            cfg_bad.moment_fit.mcmc.min_acceptance = 0.3
            cfg_bad.moment_fit.mcmc.max_acceptance = 0.2
            cfg_bad.moment_fit.diagnostics.burnin_fraction = 0.6
            cfg_bad.moment_fit.diagnostics.recondition_shrinkage = 1.5
            errs = validate_momentfit_config(cfg_bad, check_files=False)
            self.assertGreaterEqual(len(errs), 3)

    def test_stage3_and_collector_forwarding_with_gibbs_overrides(self):
        from unittest.mock import patch, MagicMock
        from moments2amplitudes.momentfit.runner import run_collector

        cfg = load_momentfit_config("configs/momentfit_test.yaml")
        cfg.moment_fit.mcmc.gibbs_block_size = 0
        cfg.moment_fit.mcmc.gibbs_block_size_by_max_l = {8: 16}
        cfg.moment_fit.mcmc.fixed_covariance = False
        cfg.moment_fit.diagnostics.recondition_covariance = True

        cmd_l4, _ = build_moment_fit_command(cfg, max_l=4, tbin_arg="0")
        cmd_l8, _ = build_moment_fit_command(cfg, max_l=8, tbin_arg="0")
        self.assertEqual(cmd_l4[cmd_l4.index("--gibbs-block-size") + 1], "0")
        self.assertEqual(cmd_l8[cmd_l8.index("--gibbs-block-size") + 1], "16")
        self.assertIn("--no-fixed-covariance", cmd_l8)
        self.assertIn("--recondition-covariance", cmd_l8)
        self.assertIn("--burnin-fraction", cmd_l8)
        self.assertIn("--low-acceptance-threshold", cmd_l8)

        with patch("moments2amplitudes.momentfit.runner.subprocess.run", return_value=MagicMock(returncode=0)) as mock_run:
            ok = run_collector(cfg=cfg, max_l_filter=[8], no_exec=True, dry_run=False)
        self.assertTrue(ok)
        mock_run.assert_called_once()
        col_cmd = mock_run.call_args[0][0]
        self.assertEqual(col_cmd[col_cmd.index("--gibbs-block-size") + 1], "16")
        self.assertEqual(col_cmd[col_cmd.index("--max-retry-iters") + 1], "200000")
        self.assertIn("--no-fixed-covariance", col_cmd)
        self.assertIn("--recondition-covariance", col_cmd)

    def test_aligned_acceptance_dynamic_burnin_and_reconditioning(self):
        import importlib.util
        import tempfile
        from unittest.mock import patch
        import numpy as np
        import uproot

        spec = importlib.util.spec_from_file_location("moment_fit_collector", "macros/MomentFitCollector.py")
        mfc = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mfc)

        # Full-vector acceptance (6%) stays inside [0.03, 0.35]: keep calibrated step, scale iters
        _, step_fv, iters_fv, _ = mfc.recommend_low_ess_params(
            bin_scale=1.0, bin_step=1.0, bin_iters=50000, burn_in=2000,
            eval_ess=10.0, ess_threshold=20.0, mean_tau=3000.0, bin_acceptance=0.06,
            bin_gibbs=0, low_acceptance_threshold=0.03, gibbs_low_acceptance_threshold=0.12,
        )
        self.assertEqual(step_fv, 1.0)
        self.assertGreater(iters_fv, 50000)

        # Low acceptance in finished chains (2% full-vector or 8% Gibbs) is fine: keep step, scale iters
        _, step_low, iters_low, _ = mfc.recommend_low_ess_params(
            bin_scale=1.0, bin_step=1.0, bin_iters=50000, burn_in=2000,
            eval_ess=5.0, ess_threshold=20.0, mean_tau=5000.0, bin_acceptance=0.02,
            bin_gibbs=0, low_acceptance_threshold=0.03, gibbs_low_acceptance_threshold=0.12,
        )
        self.assertEqual(step_low, 1.0)
        self.assertGreater(iters_low, 50000)

        _, step_gibbs, iters_gibbs, _ = mfc.recommend_low_ess_params(
            bin_scale=1.0, bin_step=1.0, bin_iters=50000, burn_in=2000,
            eval_ess=8.0, ess_threshold=20.0, mean_tau=4000.0, bin_acceptance=0.08,
            bin_gibbs=12, low_acceptance_threshold=0.03, gibbs_low_acceptance_threshold=0.12,
        )
        self.assertEqual(step_gibbs, 1.0)
        self.assertGreater(iters_gibbs, 50000)

        # Dynamic burn-in scaling
        self.assertEqual(mfc.compute_retry_burnin(2000, 200000, 0.10), 20000)
        self.assertEqual(mfc.compute_retry_burnin(2000, 10000, 0.10), 2000)
        self.assertEqual(mfc.compute_retry_burnin(2000, 200000, 0.0), 2000)

        # Shrinkage + SPD projection with correlated prior & rank-deficient empirical sample
        rng = np.random.default_rng(7)
        base = rng.normal(0.0, 1.0, size=(300, 1))
        samples = np.hstack([base, base * 2.0, rng.normal(1000.0, 250.0, size=(300, 1))])
        weights = rng.integers(1, 4, size=300)
        names = ["H_0_0_0", "H_0_2_0", "Yld_Moments"]
        prior = np.array([[1.0, 0.2, 0.0], [0.2, 4.0, 0.0], [0.0, 0.0, 62500.0]])
        spd = mfc._compute_shrinkage_spd_covariance(
            samples, weights, names, prior_cov=prior, shrinkage=0.25, min_eigen_floor=1e-3,
        )
        self.assertEqual(spd.shape, (3, 3))
        self.assertAlmostEqual(spd[0, 2], 0.0)
        self.assertAlmostEqual(spd[2, 0], 0.0)
        np.linalg.cholesky(spd)

        # End-to-end recondition_covariance_for_bin + retry script emission (mocked ROOT matrix I/O)
        with tempfile.TemporaryDirectory() as tmpdir:
            run_dir = Path(tmpdir) / "run"
            tbin_dir = run_dir / "t010020" / "Mpi0eta0.820000_"
            src_cov_dir = Path(tmpdir) / "cov" / "t010020" / "All.maxL_4"
            tbin_dir.mkdir(parents=True)
            src_cov_dir.mkdir(parents=True)
            root_path = tbin_dir / "ResultsBruMcmcFixedCovariance.root"
            with uproot.recreate(root_path) as uf:
                uf["MCMCTree"] = {
                    "weight": np.full(600, 2, dtype=np.float64),
                    "H_0_0_0": rng.normal(1.0, 0.4, size=600),
                    "H_0_2_0": rng.normal(0.5, 0.3, size=600),
                    "Yld_Moments": rng.normal(1000.0, 50.0, size=600),
                }
            (src_cov_dir / "BruCovMatrix_Mpi0eta_0.820.root").write_bytes(b"stage2")
            (src_cov_dir / "covariance_matrix_Mpi0eta_0.820.root").write_bytes(b"init2")

            bin_rec = {
                "tbin_idx": 0,
                "tbin_name": "t010020",
                "bin_idx": 0,
                "mass_center": 0.82,
                "bin_dir_path": str(tbin_dir),
                "root_file": str(root_path),
                "failure_type": "LOW_ESS",
                "rec_scale": 1.0,
                "rec_step": 1.0,
                "rec_iters": 150000,
                "rec_burnin": 15000,
                "rec_gibbs": 0,
            }

            saved_paths = []

            def fake_save(out_path, cov_array, param_names, matrix_name="MyCovMatrix"):
                Path(out_path).parent.mkdir(parents=True, exist_ok=True)
                Path(out_path).write_text("mock_spd")
                saved_paths.append((out_path, cov_array.copy(), list(param_names)))
                return True

            with patch.object(mfc, "_load_bru_cov_matrix_root", return_value=(prior, names)), \
                 patch.object(mfc, "_save_bru_cov_matrix_root", side_effect=fake_save):
                recond_dir = mfc.recondition_covariance_for_bin(
                    bin_record=bin_rec,
                    run_dir=str(run_dir),
                    src_cov_dir=str(Path(tmpdir) / "cov"),
                    max_l=4,
                    burn_in=200,
                    shrinkage=0.2,
                )

            self.assertIsNotNone(recond_dir)
            self.assertIn("t010020", recond_dir)
            self.assertEqual(len(saved_paths), 1)
            self.assertTrue((Path(recond_dir) / "covariance_matrix_Mpi0eta_0.820.root").is_file())
            self.assertEqual((src_cov_dir / "BruCovMatrix_Mpi0eta_0.820.root").read_bytes(), b"stage2")

            bin_rec["rec_cov_dir"] = recond_dir
            retry_path = mfc.generate_retry_script(
                run_dir=str(run_dir),
                unsuccessful_bins=[bin_rec],
                macro_path="/d/home/septian/Moments2Amplitudes/macros/MomentFit.C",
                max_l=4,
                burn_in=2000,
                cov_dir=str(Path(tmpdir) / "cov"),
                fixed_covariance=True,
                recondition_covariance=True,
            )
            script_txt = Path(retry_path).read_text()
            self.assertIn("MOM2AMP_FIXED_COV=\"true\"", script_txt)
            self.assertIn(recond_dir, script_txt)
            self.assertIn(", 150000, 15000,", script_txt)

    def test_momentfit_retry_cli_and_bounded_loop(self):
        import json
        import tempfile
        from unittest.mock import patch, MagicMock
        from moments2amplitudes.momentfit.runner import parse_args, run_momentfit, run_retry

        # Supported CLI forms for retry
        args_flag = parse_args(["configs/momentfit_test.yaml", "--retry", "--max-l", "8", "--max-retries", "3", "-j", "4"])
        self.assertTrue(args_flag.retry)
        self.assertEqual(args_flag.stage, ["retry"])
        self.assertEqual(args_flag.max_retries, 3)
        self.assertEqual(args_flag.max_parallel, 4)

        args_sub = parse_args(["retry", "configs/momentfit_test.yaml", "--max-l", "8", "--tbin", "0"])
        self.assertEqual(args_sub.config, "configs/momentfit_test.yaml")
        self.assertTrue(args_sub.retry)
        self.assertEqual(args_sub.stage, ["retry"])

        args_trail = parse_args(["configs/momentfit_test.yaml", "retry", "--max-l", "8"])
        self.assertEqual(args_trail.config, "configs/momentfit_test.yaml")
        self.assertEqual(args_trail.stage, ["retry"])

        args_rundir = parse_args(["retry", "--run-dir", "/tmp/some_run_Lmax8"])
        self.assertIsNone(args_rundir.config)
        self.assertEqual(args_rundir.run_dir, "/tmp/some_run_Lmax8")
        self.assertEqual(args_rundir.stage, ["retry"])

        self.assertEqual(normalize_stage_names(["3", "retry"]), ["retry"])
        self.assertEqual(normalize_stage_names(["refit"]), ["retry"])

        with patch("moments2amplitudes.momentfit.stage3_moment_fit.run_stage3") as mock_s3, \
             patch("moments2amplitudes.momentfit.runner.run_retry", return_value=True) as mock_retry:
            rc = run_momentfit(
                config_path="configs/momentfit_test.yaml",
                stages=["retry"],
                max_retries=2,
                max_parallel=4,
                dry_run=True,
            )
        self.assertEqual(rc, 0)
        mock_s3.assert_not_called()
        mock_retry.assert_called_once()
        self.assertEqual(mock_retry.call_args.kwargs["max_retries"], 2)
        self.assertEqual(mock_retry.call_args.kwargs["max_parallel"], 4)

        # Verify bounded retry loop stops once unsuccessful_count drops to 0
        with tempfile.TemporaryDirectory() as tmpdir:
            rdir = Path(tmpdir) / "MomentFit_m104160_FixedCov_Lmax8_InitValueScale1.0_step1.0"
            rdir.mkdir(parents=True)
            summary_path = rdir / "unsuccessful_bins_summary.json"
            retry_script = rdir / "RunMomentFit_retry.sh"
            retry_script.write_text("#!/bin/bash\nexit 0\n")

            calls = []

            def fake_subproc(cmd, **kwargs):
                calls.append((list(cmd), dict(kwargs.get("env", {}))))
                if "MomentFitCollector.py" in " ".join(cmd):
                    col_count = sum(1 for c, _ in calls if "MomentFitCollector.py" in " ".join(c))
                    summary_path.write_text(json.dumps({"unsuccessful_count": 3 if col_count == 1 else 0}))
                return MagicMock(returncode=0)

            cfg = load_momentfit_config("configs/momentfit_test.yaml")
            with patch("moments2amplitudes.momentfit.runner.subprocess.run", side_effect=fake_subproc):
                ok = run_retry(
                    cfg=cfg,
                    run_dir=str(rdir),
                    tbins_filter=["t010020"],
                    max_retries=3,
                    max_parallel=4,
                    dry_run=False,
                )
            self.assertTrue(ok)
            collector_calls = [c for c, _ in calls if "MomentFitCollector.py" in " ".join(c)]
            bash_calls = [(c, env) for c, env in calls if c[0] == "bash"]
            self.assertEqual(len(collector_calls), 2)
            self.assertEqual(len(bash_calls), 1)
            self.assertIn("--non-interactive", bash_calls[0][0])
            self.assertIn("--no-exec", bash_calls[0][0])
            self.assertEqual(bash_calls[0][1].get("MAX_PARALLEL"), "4")

        # Verify cli.py mom2amp momentfit parser supports retry options
        import sys
        from moments2amplitudes import cli as mom_cli
        with patch("moments2amplitudes.momentfit.runner.run_momentfit", return_value=0) as mock_run_mf, \
             patch.object(sys, "argv", ["mom2amp", "momentfit", "retry", "configs/momentfit_test.yaml", "--max-retries", "2", "-j", "3", "--dry-run"]):
            with self.assertRaises(SystemExit) as cm:
                mom_cli.main()
            self.assertEqual(cm.exception.code, 0)
            mock_run_mf.assert_called_once()
            self.assertEqual(mock_run_mf.call_args.kwargs["stages"], ["retry"])
            self.assertEqual(mock_run_mf.call_args.kwargs["max_retries"], 2)
            self.assertEqual(mock_run_mf.call_args.kwargs["max_parallel"], 3)


class TestGeneralScriptAndAcceptanceRouting(unittest.TestCase):
    """Verify legacy _m080200.sh cleanup, RunMomentFit.sh --config routing, and acceptance CLI options."""

    @staticmethod
    def _repo_root() -> Path:
        return Path(__file__).resolve().parents[1]

    def _write_sandbox_safe_config(
        self,
        tmpdir: str,
        calculate_acceptance: str | None = None,
        use_legacy_alias: bool = False,
    ) -> tuple[Path, Path]:
        import yaml

        root = self._repo_root()
        tmp = Path(tmpdir)
        mm_cpp = tmp / "moments_main" / "cpp"
        mm_cpp.mkdir(parents=True, exist_ok=True)
        (mm_cpp / "basisFunctions.C").write_text("// stub\n", encoding="utf-8")

        data_dir = tmp / "input_data" / "t010020"
        data_dir.mkdir(parents=True, exist_ok=True)
        (data_dir / "data_flat_All.root").write_text("", encoding="utf-8")

        mfit_data_dir = tmp / "mfit_data"
        mfit_data_dir.mkdir(parents=True, exist_ok=True)

        run_dir = tmp / "run_out"
        run_dir.mkdir(parents=True, exist_ok=True)

        cfg_data = yaml.safe_load((root / "configs" / "momentfit_test.yaml").read_text(encoding="utf-8"))
        cfg_data["environment"]["moments_main_dir"] = str(tmp / "moments_main")
        cfg_data["analysis"]["tbins"] = ["t010020"]
        cfg_data["analysis"]["max_l"] = [4]
        cfg_data["input_data"]["base_dir"] = str(tmp / "input_data")
        cfg_data["linear_algebra"]["output_base_dir"] = str(tmp / "moments_out")
        cfg_data["moment_fit"]["data"]["base_dir"] = str(mfit_data_dir)
        cfg_data["moment_fit"]["output_dir_template"] = str(
            tmp / "run_m{tag_min:03d}{tag_max:03d}_L{maxL}_s{init_scale:.1f}_st{step:.1f}/"
        )
        if use_legacy_alias:
            cfg_data["moment_fit"].pop("calculate_acceptance", None)
            cfg_data["moment_fit"]["acceptance_macro"] = (
                calculate_acceptance or str(root / "macros" / "CalculateAcceptance.C")
            )
        elif calculate_acceptance is not None:
            cfg_data["moment_fit"]["calculate_acceptance"] = calculate_acceptance

        cfg_path = tmp / "momentfit_sandbox.yaml"
        cfg_path.write_text(yaml.safe_dump(cfg_data), encoding="utf-8")
        return cfg_path, run_dir

    def test_legacy_m080200_shell_script_removed(self):
        root = self._repo_root()
        leftover_m080200 = list((root / "macros").rglob("*_m080200*"))
        self.assertEqual(leftover_m080200, [], f"Unexpected _m080200 files under macros/: {leftover_m080200}")
        calc_acc = root / "macros" / "CalculateAcceptance.C"
        self.assertTrue(calc_acc.is_file())
        self.assertIn("void CalculateAcceptance(", calc_acc.read_text(encoding="utf-8"))

        for rel_path in [
            "macros/RunMomentFit.sh",
            "macros/MonitorMomentFit.py",
            "macros/MomentFit.C",
            "macros/CalculateAcceptance.C",
            "python/moments2amplitudes/momentfit/config.py",
            "python/moments2amplitudes/momentfit/stage3_moment_fit.py",
            "python/moments2amplitudes/momentfit/runner.py",
            "python/moments2amplitudes/cli.py",
            "configs/momentfit_nominal.yaml",
            "configs/momentfit_test.yaml",
            "docs/MOMENTFIT.md",
        ]:
            content = (root / rel_path).read_text(encoding="utf-8")
            self.assertNotIn("RunMomentFit_m080200", content, f"Unexpected RunMomentFit_m080200 in {rel_path}")
            self.assertNotIn("MomentFit_m080200(", content, f"Unexpected MomentFit_m080200( in {rel_path}")
            self.assertNotIn("CalculateAcceptance_m080200", content, f"Unexpected CalculateAcceptance_m080200 in {rel_path}")
            self.assertNotIn("--acceptance-macro", content, f"Unexpected --acceptance-macro in {rel_path}")

    def test_acceptance_options_validate_stage3_and_monitor(self):
        import contextlib
        import io
        import tempfile
        from moments2amplitudes.momentfit.config import load_momentfit_config, validate_momentfit_config
        from moments2amplitudes.momentfit.stage3_moment_fit import build_moment_fit_command
        from moments2amplitudes.momentfit.runner import run_calculate_acceptance, run_monitor, run_momentfit

        with tempfile.TemporaryDirectory() as tmpdir:
            cfg_path, rdir = self._write_sandbox_safe_config(tmpdir)
            cfg = load_momentfit_config(str(cfg_path))
            self.assertTrue(cfg.moment_fit.calculate_acceptance.endswith("CalculateAcceptance.C"))
            self.assertEqual(cfg.moment_fit.acceptance_macro, cfg.moment_fit.calculate_acceptance)
            self.assertFalse(cfg.moment_fit.skip_acceptance)
            self.assertFalse(cfg.moment_fit.force_acceptance)
            self.assertEqual(validate_momentfit_config(cfg), [])

            # Legacy YAML key `acceptance_macro` still works as alias
            alias_cfg_path, _ = self._write_sandbox_safe_config(tmpdir, use_legacy_alias=True)
            alias_cfg = load_momentfit_config(str(alias_cfg_path))
            self.assertTrue(alias_cfg.moment_fit.calculate_acceptance.endswith("CalculateAcceptance.C"))

            # Stage 3 command forwarding
            cfg.moment_fit.skip_acceptance = True
            cfg.moment_fit.force_acceptance = True
            cmd, _ = build_moment_fit_command(cfg, max_l=4, tbin_arg="0")
            self.assertNotIn("--acceptance-macro", cmd)
            self.assertIn("--skip-acceptance", cmd)
            self.assertIn("--force-acceptance", cmd)

            # Invalid calculate_acceptance macro path caught by validator
            cfg.moment_fit.calculate_acceptance = str(Path(tmpdir) / "nonexistent_acc.C")
            errors = validate_momentfit_config(cfg)
            self.assertTrue(any("Acceptance macro not found" in err for err in errors), errors)

            # run_calculate_acceptance and run_momentfit forwarding (both boolean and explicit path)
            buf_acc = io.StringIO()
            with contextlib.redirect_stdout(buf_acc):
                ok_acc = run_calculate_acceptance(
                    cfg=load_momentfit_config(str(cfg_path)),
                    run_dir=str(rdir),
                    calculate_acceptance="/tmp/custom_acceptance.C",
                    skip_acceptance=True,
                    force_acceptance=True,
                    dry_run=True,
                )
            self.assertTrue(ok_acc)
            out_acc = buf_acc.getvalue()
            self.assertIn("--calculate-acceptance /tmp/custom_acceptance.C", out_acc)
            self.assertIn("--skip-acceptance", out_acc)
            self.assertIn("--force-acceptance", out_acc)
            self.assertIn(f"--data-dir {cfg.moment_fit.data.base_dir}", out_acc)

            buf_stage = io.StringIO()
            with contextlib.redirect_stdout(buf_stage):
                rc_acc = run_momentfit(
                    config_path=str(cfg_path),
                    stages=["calculate_acceptance"],
                    run_dir=str(rdir),
                    calculate_acceptance=True,
                    dry_run=True,
                )
            self.assertEqual(rc_acc, 0)
            self.assertIn("CalculateAcceptance.C", buf_stage.getvalue())

            buf_mon = io.StringIO()
            with contextlib.redirect_stdout(buf_mon):
                rc_mon = run_momentfit(
                    config_path=str(cfg_path),
                    stages=["monitor"],
                    run_dir=str(rdir),
                    min_ess_threshold=5.0,
                    skip_acceptance=True,
                    dry_run=True,
                )
            self.assertEqual(rc_mon, 0)
            self.assertIn("--skip-acceptance", buf_mon.getvalue())

    def test_run_momentfit_sh_config_routing_and_cli_flags(self):
        import os
        import subprocess
        import sys
        import tempfile
        from unittest.mock import patch
        from moments2amplitudes import cli as mom_cli

        root = self._repo_root()
        with tempfile.TemporaryDirectory() as tmpdir:
            cfg_path, rdir = self._write_sandbox_safe_config(tmpdir)
            env = os.environ.copy()
            env["PYTHONPATH"] = f"{root / 'python'}:{env.get('PYTHONPATH', '')}".rstrip(":")

            for flag in ("--config", "-c"):
                res = subprocess.run(
                    [
                        "bash",
                        str(root / "macros" / "RunMomentFit.sh"),
                        flag,
                        str(cfg_path),
                        "--max-l",
                        "4",
                        "--tbin",
                        "0",
                        "--skip-acceptance",
                        "--force-acceptance",
                        "--dry-run",
                    ],
                    cwd=str(root),
                    env=env,
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(res.returncode, 0, f"{flag} failed:\n{res.stdout}\n{res.stderr}")
                self.assertIn("--skip-acceptance", res.stdout)
                self.assertIn("--force-acceptance", res.stdout)
                self.assertIn("[DRY-RUN]", res.stdout)
                self.assertNotIn("RuntimeWarning", res.stderr)

            # RunMomentFit.sh --config with --calculate-acceptance [path]
            res_acc = subprocess.run(
                [
                    "bash",
                    str(root / "macros" / "RunMomentFit.sh"),
                    "-c",
                    str(cfg_path),
                    "--run-dir",
                    str(rdir),
                    "--calculate-acceptance",
                    "/tmp/custom_acc.C",
                    "--dry-run",
                ],
                cwd=str(root),
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(res_acc.returncode, 0, f"calculate-acceptance failed:\n{res_acc.stdout}\n{res_acc.stderr}")
            self.assertIn("--calculate-acceptance /tmp/custom_acc.C", res_acc.stdout)

        # CLI tests: --calculate-acceptance with path, without path, and before config.yaml
        with patch("moments2amplitudes.momentfit.runner.run_momentfit", return_value=0) as mock_run_mf, \
             patch.object(
                 sys,
                 "argv",
                 [
                     "mom2amp",
                     "momentfit",
                     "configs/momentfit_test.yaml",
                     "--calculate-acceptance",
                     "/tmp/acc_override.C",
                     "--skip-acceptance",
                     "--force-acceptance",
                     "--dry-run",
                 ],
             ):
            with self.assertRaises(SystemExit) as cm:
                mom_cli.main()
            self.assertEqual(cm.exception.code, 0)
            self.assertEqual(mock_run_mf.call_args.kwargs["stages"], ["calculate_acceptance"])
            self.assertEqual(mock_run_mf.call_args.kwargs["calculate_acceptance"], "/tmp/acc_override.C")
            self.assertTrue(mock_run_mf.call_args.kwargs["skip_acceptance"])
            self.assertTrue(mock_run_mf.call_args.kwargs["force_acceptance"])

        with patch("moments2amplitudes.momentfit.runner.run_momentfit", return_value=0) as mock_run_mf, \
             patch.object(
                 sys,
                 "argv",
                 [
                     "mom2amp",
                     "momentfit",
                     "--calculate-acceptance",
                     "configs/momentfit_test.yaml",
                     "--dry-run",
                 ],
             ):
            with self.assertRaises(SystemExit) as cm:
                mom_cli.main()
            self.assertEqual(cm.exception.code, 0)
            self.assertEqual(mock_run_mf.call_args.kwargs["config_path"], "configs/momentfit_test.yaml")
            self.assertEqual(mock_run_mf.call_args.kwargs["stages"], ["calculate_acceptance"])
            self.assertIs(mock_run_mf.call_args.kwargs["calculate_acceptance"], True)

    def test_evaluate_single_job_ess_formatting(self):
        import contextlib
        import importlib.util
        import io
        import tempfile
        from unittest.mock import patch

        spec = importlib.util.spec_from_file_location("moment_fit_collector", "macros/MomentFitCollector.py")
        mfc = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mfc)

        with tempfile.TemporaryDirectory() as tmpdir:
            run_dir = Path(tmpdir)
            (run_dir / "t020032").mkdir(parents=True)

            # 1. Mean ESS passed (>= 20.0), Min ESS floor failed (< 10.0)
            mock_eval_floor_fail = [{
                "bin_idx": 20,
                "mass_center": 1.620,
                "mean_ess": 24.4,
                "min_ess": 4.9,
                "mean_tau": 3127.3,
                "acceptance": 0.021,
                "failure_type": "LOW_ESS",
                "is_successful": False,
                "diagnosis_reason": "Mean ESS passed",
                "worst_moment": "H_0_4_2",
                "current_step": 0.300,
                "rec_step": 0.180,
                "current_iters": 12000,
                "rec_iters": 15000,
            }]
            buf = io.StringIO()
            with patch.object(mfc, "evaluate_tbin", return_value=mock_eval_floor_fail), \
                 contextlib.redirect_stdout(buf):
                code = mfc.evaluate_single_job(
                    run_dir=str(run_dir),
                    tbin_str="t020032",
                    bin_idx=20,
                    ess_threshold=20.0,
                    ess_metric="mean",
                    min_ess_threshold=10.0,
                )
            out1 = buf.getvalue()
            self.assertEqual(code, 1)
            self.assertIn("Mean ESS = 24.4 >= 20.0", out1)
            self.assertNotIn("24.4 < 20.0", out1)
            self.assertIn("Min ESS = 4.9 < 10.0", out1)
            self.assertIn("Min ESS floor failed (4.9 < 10.0 on H_0_4_2)", out1)

            # 2. Mean ESS failed (< 20.0) and acc is None safe formatting
            mock_eval_mean_fail = [{
                "bin_idx": 24,
                "mass_center": 1.780,
                "mean_ess": 9.8,
                "min_ess": 3.4,
                "mean_tau": 209757.4,
                "acceptance": None,
                "failure_type": "LOW_ESS",
                "is_successful": False,
                "diagnosis_reason": "Low mean ESS",
                "worst_moment": "H_0_4_0",
                "current_step": 0.900,
                "rec_step": 0.540,
                "current_iters": 188000,
                "rec_iters": 200000,
            }]
            buf2 = io.StringIO()
            with patch.object(mfc, "evaluate_tbin", return_value=mock_eval_mean_fail), \
                 contextlib.redirect_stdout(buf2):
                code2 = mfc.evaluate_single_job(
                    run_dir=str(run_dir),
                    tbin_str="t020032",
                    bin_idx=24,
                    ess_threshold=20.0,
                    ess_metric="mean",
                    min_ess_threshold=10.0,
                )
            out2 = buf2.getvalue()
            self.assertEqual(code2, 1)
            self.assertIn("Mean ESS = 9.8 < 20.0", out2)
            self.assertIn("Min ESS = 3.4 < 10.0", out2)
            self.assertIn("(N/A)", out2)

            # 3. ess_metric='min' with Good ESS
            mock_eval_min_ok = [{
                "bin_idx": 5,
                "mass_center": 1.020,
                "mean_ess": 80.0,
                "min_ess": 24.4,
                "mean_tau": 200.0,
                "acceptance": 0.10,
                "failure_type": "NONE",
                "is_successful": True,
                "diagnosis_reason": "Good",
                "current_step": 1.0,
                "rec_step": 1.0,
                "current_iters": 10000,
                "rec_iters": 10000,
            }]
            buf3 = io.StringIO()
            with patch.object(mfc, "evaluate_tbin", return_value=mock_eval_min_ok), \
                 contextlib.redirect_stdout(buf3):
                code3 = mfc.evaluate_single_job(
                    run_dir=str(run_dir),
                    tbin_str="t020032",
                    bin_idx=5,
                    ess_threshold=20.0,
                    ess_metric="min",
                    min_ess_threshold=None,
                )
            out3 = buf3.getvalue()
            self.assertEqual(code3, 0)
            self.assertIn("Min ESS = 24.4 >= 20.0", out3)
            self.assertIn("Mean ESS = 80.0", out3)

    def test_collector_infer_run_paths_and_retry_script(self):
        import tempfile
        import sys
        macros_dir = str(Path(__file__).resolve().parent.parent / "macros")
        if macros_dir not in sys.path:
            sys.path.insert(0, macros_dir)
        import MomentFitCollector as mfc

        with tempfile.TemporaryDirectory() as tmpdir:
            proj_dir = Path(tmpdir) / "ExternalAnalysis"
            data_dir = proj_dir / "data" / "nominal_tbins"
            cov_dir = proj_dir / "Moments.out" / "nominal"
            cov_sub = cov_dir / "t075100" / "All.maxL_6"
            run_dir = proj_dir / "run" / "MomentFit_m080200_FixedCov_Lmax6_InitValueScale1.0_step0.5"
            tbin_dir = run_dir / "t075100"
            data_dir.mkdir(parents=True)
            cov_sub.mkdir(parents=True)
            tbin_dir.mkdir(parents=True)
            (data_dir / "data_merged_t075100.root").write_text("dummy")

            # Broken log from previous failed retry should be ignored in favor of working log
            (tbin_dir / "logRooFit0.txt").write_text(
                "\n".join([
                    "Input Files Directory: /wrong/nonexistent/data/nominal/",
                    f"  Fixed Covariance Directory: {cov_sub}",
                    "=== CHECKING INPUT FILES ===",
                    "  MISSING: Data (data)",
                    "ERROR: Missing input data files. Please verify paths above.",
                ])
            )
            (tbin_dir / "logRooFit3.txt").write_text(
                "\n".join([
                    f"Input Files Directory: {data_dir}/",
                    "Input Files:",
                    "  Data: data_merged_t075100.root",
                    f"  Fixed Covariance Directory: {cov_sub}",
                    "=== CHECKING INPUT FILES ===",
                    "  Found: Data",
                ])
            )

            inferred = mfc.infer_run_paths(str(run_dir), max_l=6)
            self.assertEqual(inferred["data_dir"], str(data_dir))
            self.assertEqual(inferred["cov_dir"], str(cov_dir))

            retry_script = mfc.generate_retry_script(
                run_dir=str(run_dir),
                unsuccessful_bins=[{
                    "tbin_idx": 4,
                    "tbin_name": "t075100",
                    "bin_idx": 0,
                    "mass_center": 0.82,
                    "bin_dir_path": str(tbin_dir / "Mpi0eta0.820000_"),
                    "failure_type": "LOW_ESS",
                    "rec_scale": 1.0,
                    "rec_step": 0.5,
                    "rec_iters": 20000,
                    "rec_burnin": 2000,
                    "rec_gibbs": 6,
                }],
                macro_path="/d/home/septian/Moments2Amplitudes/macros/MomentFit.C",
                max_l=6,
            )
            txt = Path(retry_script).read_text()
            self.assertIn(f'"{str(cov_dir)}"', txt)
            self.assertIn(f'"{str(data_dir)}"', txt)
            self.assertIn(f'--cov-dir "{cov_dir}"', txt)
            self.assertIn(f'--data-dir "{data_dir}"', txt)

            # Fallback without logs: infer sibling <proj>/data/nominal_tbins and <proj>/Moments.out/nominal
            (tbin_dir / "logRooFit0.txt").unlink()
            (tbin_dir / "logRooFit3.txt").unlink()
            inferred_fallback = mfc.infer_run_paths(str(run_dir), max_l=6)
            self.assertEqual(inferred_fallback["data_dir"], str(data_dir))
            self.assertEqual(inferred_fallback["cov_dir"], str(cov_dir))

            # Explicit caller overrides always win
            inferred_explicit = mfc.infer_run_paths(
                str(run_dir), max_l=6, data_dir="/explicit/data", cov_dir="/explicit/cov"
            )
            self.assertEqual(inferred_explicit["data_dir"], "/explicit/data")
            self.assertEqual(inferred_explicit["cov_dir"], "/explicit/cov")

    def test_step_only_lowered_on_phase1_zero_acc_and_mean_ess_default(self):
        import importlib.util
        import tempfile
        import numpy as np
        import uproot

        spec = importlib.util.spec_from_file_location("moment_fit_collector", "macros/MomentFitCollector.py")
        mfc = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mfc)

        with tempfile.TemporaryDirectory() as tmpdir:
            run_dir = Path(tmpdir) / "MomentFit_m080088_FixedCov_Lmax4_InitValueScale1.0_step0.8"
            tbin_dir = run_dir / "t010020"
            tbin_dir.mkdir(parents=True)

            # Bin 0: Converged with mean_ess >= 20, min_ess < 10 -> SUCCESS by default (no floor ESS)
            b0_dir = tbin_dir / "Mpi0eta0.820000_"
            b0_dir.mkdir(parents=True)
            rng = np.random.default_rng(12)
            # Independent normal draws -> high ESS (~250+), while H_0_2_0 is a slow random walk -> low min ESS (< 10)
            n_draw = 1200
            slow = np.cumsum(rng.normal(0.0, 0.01, size=n_draw))
            with uproot.recreate(b0_dir / "ResultsBruMcmcFixedCovariance.root") as uf:
                uf["MCMCTree"] = {
                    "weight": np.ones(n_draw, dtype=np.float64),
                    "H_0_0_0": rng.normal(1.0, 0.1, size=n_draw),
                    "H_0_1_0": rng.normal(0.2, 0.05, size=n_draw),
                    "H_0_3_0": rng.normal(0.1, 0.05, size=n_draw),
                    "H_0_2_0": slow,
                }
            # Bin 0 diagnostics cached: mean_ess >= 20, min_ess < 10, acc=0.2% (low acceptance is fine)
            (tbin_dir / "MomentFit_Diagnostics_t010020.txt").write_text(
                "\n".join([
                    "=== Fit Status Summary ===",
                    "Bin   Mass     Status",
                    "0     0.820    SUCCESS",
                ])
            )

            # Bin 1: Stuck in Phase 1 (ZERO_ACC_PH1) -> MUST lower step size
            (tbin_dir / "logRooFit1.txt").write_text(
                "\n".join([
                    "*** Starting Phase 1",
                    "1DStep Failed! Retrying (10/10)",
                    "Scale step size: 0.8",
                    "Number of samples: 10000, 10000, 10000",
                ])
            )

            # Bin 2: Stuck in Phase 2 covariance chain (STUCK_COVARIANCE) -> keep step size unchanged
            (tbin_dir / "logRooFit2.txt").write_text(
                "\n".join([
                    "*** Launching Official Covariance Chain",
                    "Bailout triggered with acceptance 0.001",
                    "Scale step size: 0.8",
                    "Number of samples: 10000, 10000, 10000",
                ])
            )

            evals = mfc.evaluate_tbin(
                tbin_idx=0,
                tbin_name="t010020",
                tbin_dir=str(tbin_dir),
                run_dir=str(run_dir),
                m_min=0.80,
                m_max=0.92,
                n_bins=3,
                ess_threshold=20.0,
                ess_metric="mean",
                burn_in=200,
                current_scale=1.0,
                current_step=0.8,
                current_iters=10000,
                max_l=4,
            )
            by_bin = {e["bin_idx"]: e for e in evals}

            # Bin 0: mean ESS >= 20 passes even though H_0_2_0 min_ess < 10 (no floor ESS by default)
            self.assertGreaterEqual(by_bin[0]["mean_ess"], 20.0)
            self.assertLess(by_bin[0]["min_ess"], 10.0)
            self.assertTrue(by_bin[0]["is_successful"])

            # Bin 1: ZERO_ACC_PH1 lowers step size
            self.assertEqual(by_bin[1]["failure_type"], "ZERO_ACC_PH1")
            self.assertLess(by_bin[1]["rec_step"], 0.8)

            # Bin 2: STUCK_COVARIANCE keeps step size unchanged
            self.assertEqual(by_bin[2]["failure_type"], "STUCK_COVARIANCE")
            self.assertEqual(by_bin[2]["rec_step"], 0.8)

    def test_stage4_load_linear_algebra_moments_compat_unpickler(self):
        import io
        import pickle
        import tempfile
        import types
        from unittest.mock import patch
        import numpy as np
        from moments2amplitudes.momentfit.stage4_plot_moments import load_linear_algebra_moments

        class _FakeQn:
            def __init__(self, momentIndex, L, M):
                self.momentIndex = momentIndex
                self.L = L
                self.M = M

        class _FakeIndices:
            def __init__(self, qns):
                self._qnIndexByFlatIndex = {i: q for i, q in enumerate(qns)}

        class _FakeBin:
            def __init__(self, mass, qns, vals, vre, vim):
                self.binCenters = {"M": mass}
                self.indices = _FakeIndices(qns)
                self._valsFlatIndex = vals
                self._V_ReReFlatIndex = vre
                self._V_ImImFlatIndex = vim

        class _FakeResults:
            def __init__(self, moments):
                self.moments = moments

        # Temporarily register classes under a fake unavailable module so pickle emits foreign globals
        fake_mod = types.ModuleType("missing_nptyping_mod")
        for cls in (_FakeQn, _FakeIndices, _FakeBin, _FakeResults):
            cls.__module__ = "missing_nptyping_mod"
            cls.__qualname__ = cls.__name__
            setattr(fake_mod, cls.__name__, cls)

        qns = [_FakeQn(0, 0, 0), _FakeQn(2, 2, 1)]
        b0 = _FakeBin(
            mass=1.02,
            qns=qns,
            vals=np.array([500.0 + 10.0j, -20.0 + 45.0j], dtype=np.complex128),
            vre=np.diag([100.0, 25.0]),
            vim=np.diag([9.0, 16.0]),
        )
        res = _FakeResults([b0])

        import sys as _sys
        _sys.modules["missing_nptyping_mod"] = fake_mod
        try:
            payload = pickle.dumps(res)
        finally:
            _sys.modules.pop("missing_nptyping_mod", None)

        with tempfile.TemporaryDirectory() as tmpdir:
            pkl_path = Path(tmpdir) / "unnorm_moments_phys.pkl"
            pkl_path.write_bytes(payload)

            with patch("moments2amplitudes.momentfit.stage4_plot_moments._init_moments_main_env", return_value=False):
                out = load_linear_algebra_moments(pkl_path, "/nonexistent/moments_main")

        self.assertIsNotNone(out)
        self.assertIn("H_0_0_0", out)
        self.assertIn("H_2_2_1", out)
        self.assertAlmostEqual(float(out["H_0_0_0"]["mass"][0]), 1.02)
        self.assertAlmostEqual(float(out["H_0_0_0"]["val"][0]), 500.0)
        self.assertAlmostEqual(float(out["H_0_0_0"]["err"][0]), 10.0)
        self.assertAlmostEqual(float(out["H_2_2_1"]["val"][0]), 45.0)
        self.assertAlmostEqual(float(out["H_2_2_1"]["err"][0]), 4.0)

    def test_stage4_and_covariance_mass_labels_follow_subsystem(self):
        """Stage 4 multi-tbin/multi-Lmax plots and covariance summary follow analysis.subsystem."""
        import tempfile
        from types import SimpleNamespace
        from unittest.mock import patch
        import numpy as np
        from moments2amplitudes.momentfit.stage4_plot_moments import run_stage4
        from moments2amplitudes.momentfit.plot_covariance import plot_covariance_summary_across_mass
        from matplotlib.axes import Axes

        with tempfile.TemporaryDirectory() as tmpdir:
            out_dir = Path(tmpdir) / "plots"
            cfg = SimpleNamespace(
                analysis=SimpleNamespace(
                    subsystem="Pi0Pi0",
                    beam_pol_label="All",
                    tbins=["tDist-0.092500", "tDist-0.257500"],
                    max_l=[4, 6],
                    mass_binning=SimpleNamespace(
                        min=0.28, max=2.0, label="m(pi0 pi0)", unit="GeV"
                    ),
                ),
                moment_fit=SimpleNamespace(
                    get_run_dir=lambda *_args: str(Path(tmpdir) / "run"),
                ),
                plotting=SimpleNamespace(
                    mcmc_results_dir=None,
                    mcmc_results_layout="nested",
                    output_dir=str(out_dir),
                    get_output_dir=lambda tbin, l: str(out_dir / tbin / f"maxL_{l}"),
                    formats=["png"],
                    grid=False,
                    plot_linear_algebra=False,
                    plot_mcmc=False,
                    plot_overlay=True,
                    moments=["H_0_0_0"],
                    max_parallel_workers=1,
                ),
                linear_algebra=SimpleNamespace(
                    get_output_dir=lambda *_args: str(Path(tmpdir) / "linear_algebra"),
                ),
                environment=SimpleNamespace(moments_main_dir=""),
            )
            fake_mom = {
                "H_0_0_0": {
                    "mass": np.array([0.5, 0.7]),
                    "val": np.array([10.0, 20.0]),
                    "err": np.array([1.0, 2.0]),
                }
            }
            captured_xlabels = []
            orig_set_xlabel = Axes.set_xlabel

            def _capture_xlabel(ax_self, xlabel, *args, **kwargs):
                if xlabel:
                    captured_xlabels.append(xlabel)
                return orig_set_xlabel(ax_self, xlabel, *args, **kwargs)

            with patch.object(Axes, "set_xlabel", _capture_xlabel), patch(
                "moments2amplitudes.momentfit.stage4_plot_moments.load_linear_algebra_moments",
                return_value=fake_mom,
            ), patch(
                "moments2amplitudes.momentfit.stage4_plot_moments.load_mcmc_moments",
                return_value=fake_mom,
            ):
                ok = run_stage4(cfg)
            self.assertTrue(ok)
            self.assertIn(r"$m_{\pi^0\pi^0}\ [\mathrm{GeV}]$", captured_xlabels)
            self.assertFalse(any(r"\eta\pi^0" in lbl for lbl in captured_xlabels))

            # Covariance summary plot vs mass respects custom mass_axis_label
            cov_xlabels = []
            def _capture_cov_xlabel(ax_self, xlabel, *args, **kwargs):
                if xlabel:
                    cov_xlabels.append(xlabel)
                return orig_set_xlabel(ax_self, xlabel, *args, **kwargs)

            bin_results = [
                {
                    "mass_label": "Pi0Pi0_M_0.500",
                    "raw_min_eigenval": -0.01,
                    "aligned_min_eigenval": 1e-4,
                    "raw_n_neg_eigenvals": 1,
                    "max_corr_diff": 0.02,
                    "mean_abs_corr_diff": 0.005,
                },
                {
                    "mass_label": "Pi0Pi0_M_0.700",
                    "raw_min_eigenval": 0.01,
                    "aligned_min_eigenval": 0.01,
                    "raw_n_neg_eigenvals": 0,
                    "max_corr_diff": 0.0,
                    "mean_abs_corr_diff": 0.0,
                },
            ]
            with patch.object(Axes, "set_xlabel", _capture_cov_xlabel):
                plot_covariance_summary_across_mass(
                    bin_results,
                    str(out_dir / "cov"),
                    formats=["png"],
                    mass_axis_label=r"Invariant Mass $m(\pi^0\pi^0)$ [GeV/$c^2$]",
                )
            self.assertEqual(
                cov_xlabels,
                [r"Invariant Mass $m(\pi^0\pi^0)$ [GeV/$c^2$]"],
            )

    def test_angular_canvas_classification_and_resolution(self):
        import tempfile
        from moments2amplitudes.momentfit.config import PlottingConfig
        from moments2amplitudes.momentfit.runner import parse_args
        from moments2amplitudes.momentfit.stage4_plot_moments import (
            _classify_angular_canvas_name,
            _resolve_mcmc_mass_result_files,
        )

        # Config defaults & CLI flag
        p_default = PlottingConfig()
        self.assertTrue(p_default.plot_angular)
        self.assertTrue(p_default.plot_angular_bins)
        args = parse_args(["configs/momentfit_test.yaml", "--plot", "--plot-type", "angular"])
        self.assertEqual(args.plot_type, "angular")

        # Case-sensitive distinction between phi and Phi, and Pol exclusion
        self.assertEqual(_classify_angular_canvas_name("Mpi0eta1.060000__cosTheta_eta_gj"), "costheta")
        self.assertEqual(_classify_angular_canvas_name("Mpi0eta1.060000__cosTheta_eta_hel"), "costheta")
        self.assertEqual(_classify_angular_canvas_name("Mpi0eta1.060000__phi_eta_gj"), "phi")
        self.assertEqual(_classify_angular_canvas_name("Mpi0eta1.060000__phi_eta_hel"), "phi")
        self.assertEqual(_classify_angular_canvas_name("Mpi0eta1.060000__Phi"), "Phi")
        self.assertIsNone(_classify_angular_canvas_name("Mpi0eta1.060000__Pol"))

        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            cfg = MomentFitConfig()
            cfg.analysis.tbins = ["t010020"]
            cfg.analysis.max_l = [4]
            cfg.analysis.mass_binning.min = 1.04
            cfg.analysis.mass_binning.max = 1.12
            cfg.analysis.mass_binning.n_bins = 2
            cfg.moment_fit.output_dir_template = str(root / "run_L{maxL}")
            for mass in (1.06, 1.10):
                bdir = root / "run_L4" / "t010020" / f"Mpi0eta{mass:.6f}_"
                bdir.mkdir(parents=True, exist_ok=True)
                (bdir / "ResultsBruMcmcFixedCovariance.root").touch()
            (root / "run_L4" / "t010020" / "Mpi0eta1.060000_.bak_123").mkdir()

            resolved = _resolve_mcmc_mass_result_files(cfg, "t010020", 4)
            self.assertEqual(len(resolved), 2)
            self.assertAlmostEqual(resolved[0][0], 1.06)
            self.assertAlmostEqual(resolved[1][0], 1.10)

            # External flat_mass_t layout
            ext_dir = root / "ext"
            for mass in (1.06, 1.10):
                edir = ext_dir / f"Mpi0eta{mass:.6f}_t010020_"
                edir.mkdir(parents=True, exist_ok=True)
                (edir / "ResultsBruMcmcCovariance.root").touch()
            cfg.plotting.mcmc_results_dir = str(ext_dir)
            cfg.plotting.mcmc_results_layout = "flat_mass_t"
            cfg.plotting.mcmc_results_filename = "ResultsBruMcmcCovariance.root"
            resolved_ext = _resolve_mcmc_mass_result_files(cfg, "t010020", 4)
            self.assertEqual(len(resolved_ext), 2)
            self.assertEqual(resolved_ext[0][1].name, "ResultsBruMcmcCovariance.root")

    def test_stage4_angular_distribution_plots_and_root_fallback(self):
        import tempfile
        from unittest.mock import patch
        import numpy as np
        from matplotlib.axes import Axes
        from moments2amplitudes.momentfit.stage4_plot_moments import (
            _RootUnavailableError,
            load_angular_distributions,
            run_stage4,
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            cfg = MomentFitConfig()
            cfg.analysis.frame = "HF"
            cfg.analysis.tbins = ["t010020"]
            cfg.analysis.max_l = [4]
            cfg.analysis.mass_binning.min = 1.04
            cfg.analysis.mass_binning.max = 1.12
            cfg.analysis.mass_binning.n_bins = 2
            cfg.moment_fit.output_dir_template = str(root / "run_L{maxL}")
            cfg.plotting.output_dir = str(root / "plots")
            cfg.plotting.formats = ["png"]
            cfg.plotting.max_parallel_workers = 1
            cfg.plotting.plot_linear_algebra = False
            cfg.plotting.plot_mcmc = False
            cfg.plotting.plot_overlay = False
            cfg.plotting.plot_angular = True
            cfg.plotting.plot_angular_bins = True

            for mass in (1.06, 1.10):
                bdir = root / "run_L4" / "t010020" / f"Mpi0eta{mass:.6f}_"
                bdir.mkdir(parents=True, exist_ok=True)
                (bdir / "ResultsBruMcmcFixedCovariance.root").touch()

            # 1. Missing PyROOT skips gracefully without error
            with patch(
                "moments2amplitudes.momentfit.stage4_plot_moments._extract_angular_canvases_from_root",
                side_effect=_RootUnavailableError("No module named 'ROOT'"),
            ):
                self.assertEqual(load_angular_distributions(cfg, "t010020", 4), [])
                self.assertTrue(run_stage4(cfg, plot_type="angular"))

            # 2. Valid extracted canvases produce integrated, grid, and per-bin Data vs Fit + Pull plots
            def _fake_extract(rpath: Path):
                scale = 1.2 if "1.100000" in str(rpath) else 1.0
                cx = np.linspace(-0.9, 0.9, 10)
                cfx = np.linspace(-1.0, 1.0, 50)
                px = np.linspace(-2.8, 2.8, 10)
                pfx = np.linspace(-np.pi, np.pi, 50)
                return {
                    "costheta": {
                        "data_x": cx,
                        "data_y": scale * (100.0 + 25.0 * cx**2),
                        "data_ey_lo": np.full_like(cx, 8.0),
                        "data_ey_hi": np.full_like(cx, 8.0),
                        "fit_x": cfx,
                        "fit_y": scale * (100.0 + 25.0 * cfx**2),
                        "pull_x": cx,
                        "pull_y": np.linspace(-1.0, 1.0, len(cx)),
                        "pull_ey": np.ones_like(cx),
                    },
                    "phi": {
                        "data_x": px,
                        "data_y": scale * (80.0 + 15.0 * np.cos(px)),
                        "data_ey_lo": np.full_like(px, 6.0),
                        "data_ey_hi": np.full_like(px, 6.0),
                        "fit_x": pfx,
                        "fit_y": scale * (80.0 + 15.0 * np.cos(pfx)),
                        "pull_x": px,
                        "pull_y": np.zeros_like(px),
                        "pull_ey": np.ones_like(px),
                    },
                    "Phi": {
                        "data_x": px,
                        "data_y": scale * (90.0 + 12.0 * np.cos(2.0 * px)),
                        "data_ey_lo": np.full_like(px, 6.5),
                        "data_ey_hi": np.full_like(px, 6.5),
                        "fit_x": pfx,
                        "fit_y": scale * (90.0 + 12.0 * np.cos(2.0 * pfx)),
                        "pull_x": px,
                        "pull_y": np.zeros_like(px),
                        "pull_ey": np.ones_like(px),
                    },
                }

            captured_xlabels = []
            captured_grid_args = []
            orig_set_xlabel = Axes.set_xlabel
            orig_grid = Axes.grid

            def _capture_xlabel(ax_self, xlabel, *args, **kwargs):
                if xlabel:
                    captured_xlabels.append(xlabel)
                return orig_set_xlabel(ax_self, xlabel, *args, **kwargs)

            def _capture_grid(ax_self, visible=None, *args, **kwargs):
                captured_grid_args.append(visible)
                return orig_grid(ax_self, visible=visible, *args, **kwargs)

            with patch.object(Axes, "set_xlabel", _capture_xlabel), patch.object(
                Axes, "grid", _capture_grid
            ), patch(
                "moments2amplitudes.momentfit.stage4_plot_moments._extract_angular_canvases_from_root",
                side_effect=_fake_extract,
            ):
                self.assertTrue(run_stage4(cfg, plot_type="angular"))

            self.assertTrue(captured_grid_args)
            self.assertTrue(all(v is False for v in captured_grid_args))

            ang_out = root / "plots" / "t010020" / "maxL_4" / "angular"
            for expected in (
                ang_out / "angular_integrated.png",
                ang_out / "angular_cosTheta_grid.png",
                ang_out / "angular_phi_grid.png",
                ang_out / "angular_Phi_grid.png",
                ang_out / "bins" / "angular_m1.060.png",
                ang_out / "bins" / "angular_m1.100.png",
            ):
                self.assertTrue(expected.is_file(), f"Missing expected angular plot: {expected}")
                self.assertGreater(expected.stat().st_size, 1000)

            self.assertIn(r"$\cos\theta_{\mathrm{HF}}$", captured_xlabels)
            self.assertIn(r"$\phi_{\mathrm{HF}}$ [rad]", captured_xlabels)
            self.assertIn(r"$\Phi$ [rad]", captured_xlabels)


if __name__ == "__main__":
    unittest.main()
