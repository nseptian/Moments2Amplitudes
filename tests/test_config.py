"""
Tests for YAML configuration loading and validation across all configurations.
"""

import unittest
from pathlib import Path
from mom2amp.config import load_config, validate_config
from mom2amp.schema import FitConfig, ModelType, WaveType


class TestConfig(unittest.TestCase):
    def test_load_all_existing_configs(self):
        config_dir = Path("configs")
        config_files = list(config_dir.glob("*.yaml"))
        self.assertGreaterEqual(len(config_files), 4)

        for cfg_file in config_files:
            if cfg_file.name.startswith("momentfit_"):
                from momentfit.config import load_momentfit_config, validate_momentfit_config
                p_cfg = load_momentfit_config(cfg_file)
                p_errors = validate_momentfit_config(p_cfg, check_files=False)
                self.assertEqual(len(p_errors), 0, f"MomentFit config {cfg_file.name} had errors: {p_errors}")
                continue
            cfg = load_config(cfg_file)
            self.assertIsInstance(cfg, FitConfig)
            self.assertNotEqual(cfg.project.name, "")
            errors = validate_config(cfg)
            self.assertEqual(len(errors), 0, f"Config {cfg_file.name} had errors: {errors}")

    def test_barrier_config_parsing(self):
        from mom2amp.config import parse_wave_config
        # Single barrier BW
        wave_dict = {
            "l": 2,
            "name": "D-wave",
            "type": "mass_dependent",
            "model": "barrier_breit_wigner",
            "resonances": [{"name": "a2_1320", "mass": 1.318, "width": 0.107}],
        }
        w = parse_wave_config(wave_dict)
        self.assertEqual(w.model, ModelType.BARRIER_BREIT_WIGNER)
        self.assertTrue(w.barrier)
        self.assertEqual(w.barrier_l, 2)
        self.assertIn("barrier_bw_etapi", w.formula)

        # Two barrier BW
        wave2_dict = {
            "l": 2,
            "name": "D-wave",
            "type": "mass_dependent",
            "model": "barrier_two_breit_wigner",
            "resonances": [
                {"name": "a2_1320", "mass": 1.318, "width": 0.107},
                {"name": "a2_1700", "mass": 1.706, "width": 0.380},
            ],
        }
        w2 = parse_wave_config(wave2_dict)
        self.assertEqual(w2.model, ModelType.BARRIER_TWO_BREIT_WIGNER)
        self.assertTrue(w2.barrier)
        self.assertIn("barrier_bw_etapi", w2.formula)

    def test_validation_errors(self):
        cfg = FitConfig()
        cfg.dataset.moments_dir = ""
        errors = validate_config(cfg)
        self.assertTrue(any("moments_dir" in e for e in errors))

    def test_t_bin_resolution_and_aliases(self):
        import tempfile

        yaml_content = """
project:
  name: "TestTBins"
dataset:
  moments_dir: "/path/to/data"
  tbins: ["t010020", "t020032", "t032050", "t050075", "t075100"]
  mass_bins:
    min: 1.0
    max: 1.2
    step: 0.1
waves:
  - l: 0
    name: "S-wave"
    type: "piecewise"
"""
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(yaml_content)
            f.flush()
            cfg = load_config(f.name)
        self.assertEqual(len(cfg.dataset.get_t_bins()), 5)
        self.assertEqual(cfg.dataset.get_t_bins()[0], "t010020")
        self.assertTrue(cfg.dataset.get_moments_dir().endswith("t010020"))
        self.assertTrue(cfg.dataset.get_moments_dir("t020032").endswith("t020032"))

        # Do not duplicate if moments_dir already ends with t_bin
        cfg.dataset.moments_dir = "/path/to/data/t010020"
        cfg.dataset.t_bin = "t010020"
        self.assertEqual(cfg.dataset.get_moments_dir(), "/path/to/data/t010020")

        # Absolute t_bin
        cfg.dataset.t_bin = "/custom/path/to/t020032"
        self.assertEqual(cfg.dataset.get_moments_dir(), "/custom/path/to/t020032")

    def test_parse_t_bins_forms(self):
        from mom2amp.config import parse_t_bins_input, STANDARD_TBINS

        self.assertEqual(parse_t_bins_input("all"), STANDARD_TBINS)
        self.assertEqual(parse_t_bins_input(["all"]), STANDARD_TBINS)
        self.assertEqual(parse_t_bins_input([0, 1, 2]), ["t010020", "t020032", "t032050"])
        self.assertEqual(parse_t_bins_input("t010020,t020032"), ["t010020", "t020032"])
        self.assertEqual(parse_t_bins_input(["t010020", "t032050"]), ["t010020", "t032050"])
        self.assertEqual(parse_t_bins_input(3), ["t050075"])

    def test_fixed_phase_and_shared_phase_options(self):
        from mom2amp.config import parse_wave_config

        # Explicit fixed phase at 0 with shared_phase
        d_wave = parse_wave_config({
            "l": 2,
            "name": "D-wave",
            "type": "mass_dependent",
            "resonances": [{"name": "a2_1320", "phase": 0.0, "phase_fixed": True, "shared_phase": True}],
        })
        res = d_wave.resonances[0]
        self.assertEqual(res.name, "a2_1320")
        self.assertTrue(res.phase_fixed)
        self.assertEqual(res.fixed_phase, 0.0)
        self.assertEqual(res.phase, 0.0)
        self.assertEqual(d_wave.init.option, 2)
        self.assertTrue(bool(d_wave.init.shared_phase))

        # 2. Test shared_phase variations and string keywords

        # reflectivity keyword
        w1 = parse_wave_config({
            "l": 2, "name": "D-wave", "type": "mass_dependent", "shared_phase": "reflectivity",
            "resonances": [{"name": "a2_1320"}]
        })
        self.assertEqual(w1.init.option, 2)

        # L keyword
        w2 = parse_wave_config({
            "l": 2, "name": "D-wave", "type": "mass_dependent", "shared_phase": "l",
            "resonances": [{"name": "a2_1320"}]
        })
        self.assertEqual(w2.init.option, 1)

        # Resonance with fixed phase automatically defaults to option 2 if unspecified
        w3 = parse_wave_config({
            "l": 2, "name": "D-wave", "type": "mass_dependent",
            "resonances": [{"name": "a2_1320", "phase": 0.0, "phase_fixed": True}]
        })
        self.assertEqual(w3.init.option, 2)
        self.assertTrue(w3.resonances[0].phase_fixed)
        self.assertEqual(w3.resonances[0].fixed_phase, 0.0)

        # Wave-level phase
        w4 = parse_wave_config({
            "l": 2, "name": "D-wave", "type": "mass_dependent", "phase": 0.0, "phase_fixed": True,
            "resonances": [{"name": "a2_1320"}, {"name": "a2_1700"}]
        })
        self.assertTrue(w4.resonances[0].phase_fixed)
        self.assertTrue(w4.resonances[1].phase_fixed)
        self.assertEqual(w4.init.option, 2)

        # General phase scalar 0.0 directly sets fixed
        w6 = parse_wave_config({
            "l": 2, "name": "D-wave", "type": "mass_dependent",
            "resonances": [{"name": "a2_1320", "phase": 0.0}]
        })
        self.assertTrue(w6.resonances[0].phase_fixed)

        # 3. Test resonance-level shared_phase options
        w7 = parse_wave_config({
            "l": 2, "name": "D-wave", "type": "mass_dependent",
            "resonances": [
                {"name": "a2_1320", "phase": 0.0, "phase_fixed": True, "shared_phase": True},
                {"name": "a2_1700", "phase": 0.0, "phase_fixed": False, "shared_phase": False}
            ]
        })
        self.assertTrue(w7.resonances[0].shared_phase)
        self.assertFalse(w7.resonances[1].shared_phase)
        self.assertEqual(w7.init.option, 2)

        w8 = parse_wave_config({
            "l": 2, "name": "D-wave", "type": "mass_dependent",
            "resonances": [
                {"name": "a2_1320", "shared_phase": "l"}
            ]
        })
        self.assertEqual(w8.resonances[0].shared_phase, "l")
        self.assertEqual(w8.init.option, 1)
        self.assertEqual(w6.resonances[0].fixed_phase, 0.0)

        # General floating phase
        w7 = parse_wave_config({
            "l": 2, "name": "D-wave", "type": "mass_dependent",
            "resonances": [{"name": "a2_1700", "phase": 1.57, "phase_fixed": False}]
        })
        self.assertFalse(w7.resonances[0].phase_fixed)
        self.assertIsNone(w7.resonances[0].fixed_phase)
        self.assertEqual(w7.resonances[0].phase, 1.57)

    def test_multi_start_seed_range_config_parsing(self):
        import tempfile

        base_yaml = """
        project:
          name: "TestProject"
        dataset:
          moments_dir: "data/test"
          t_bin: "t010020"
        mass_bins:
          min: 1.0
          max: 1.2
          step: 0.1
        waves:
          - l: 0
            name: "S0"
            type: "piecewise"
        multi_start:
          n_starts: 100
          seed_range: [5001, 10000]
          skip_existing: true
        """
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(base_yaml)
            f.flush()
            cfg = load_config(f.name)

        self.assertEqual(cfg.multi_start.seed_range, (5001, 10000))
        self.assertTrue(cfg.multi_start.skip_existing)
        self.assertEqual(cfg.multi_start.get_seed_range(), (5001, 10000))
        self.assertEqual(len(cfg.multi_start.get_seeds()), 5000)

        # String range
        yaml_str = base_yaml.replace("[5001, 10000]", '"5001:6000"')
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(yaml_str)
            f.flush()
            cfg_str = load_config(f.name)
        self.assertEqual(cfg_str.multi_start.get_seed_range(), (5001, 6000))
        self.assertEqual(len(cfg_str.multi_start.get_seeds()), 1000)

        # seed_start & seed_end
        yaml_se = base_yaml.replace("seed_range: [5001, 10000]", "seed_start: 2001\n          seed_end: 2500")
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(yaml_se)
            f.flush()
            cfg_se = load_config(f.name)
        self.assertEqual(cfg_se.multi_start.get_seed_range(), (2001, 2500))
        self.assertEqual(len(cfg_se.multi_start.get_seeds()), 500)

        # Validation failure on invalid range
        yaml_bad = base_yaml.replace("seed_range: [5001, 10000]", "seed_start: 3000\n          seed_end: 2000")
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(yaml_bad)
            f.flush()
            cfg_bad = load_config(f.name)
        errors = validate_config(cfg_bad)
        self.assertTrue(any("seed" in e for e in errors))

    def test_cli_overrides_seed_range(self):
        import argparse
        from mom2amp.cli import apply_cli_overrides

        cfg = FitConfig()
        args = argparse.Namespace(
            tbins=None,
            t_bin=None,
            style=None,
            distribution_bins=None,
            chi2_bins=None,
            stride=None,
            n_starts=None,
            trials=2500,
            seed_range="5001:7500",
            seed_start=None,
            seed_end=None,
            skip_existing=True,
        )
        apply_cli_overrides(cfg, args)
        self.assertEqual(cfg.multi_start.n_starts, 2500)
        self.assertEqual(cfg.multi_start.seed_range, "5001:7500")
        self.assertTrue(cfg.multi_start.skip_existing)
        self.assertEqual(cfg.multi_start.get_seed_range(), (5001, 7500))
        self.assertEqual(len(cfg.multi_start.get_seeds()), 2500)

    def test_plotting_reference_amplitude_config_and_cli(self):
        import tempfile
        import argparse
        from mom2amp.cli import apply_cli_overrides

        yaml_content = """
project:
  name: "TestAnchor"
plotting:
  reference_amplitude: "a_2_1"
"""
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(yaml_content)
            f.flush()
            cfg = load_config(f.name)

        self.assertEqual(cfg.plotting.reference_amplitude, "a_2_1")
        self.assertEqual(cfg.plotting.anchor_amplitude, "a_2_1")

        # Test CLI override
        args = argparse.Namespace(
            reference_amplitude="a_2_2",
            anchor_amplitude=None,
        )
        apply_cli_overrides(cfg, args)
        self.assertEqual(cfg.plotting.reference_amplitude, "a_2_2")
        self.assertEqual(cfg.plotting.anchor_amplitude, "a_2_2")

    def test_gaussian_constraints_parsing_and_validation(self):
        import tempfile

        valid_yaml = """
project:
  name: "TestGaussConstraints"
dataset:
  moments_dir: "data/test"
  t_bin: "t010020"
  mass_bins:
    min: 1.0
    max: 1.2
    step: 0.1
waves:
  - l: 2
    name: "D-wave"
    type: "mass_dependent"
    model: "barrier_two_breit_wigner"
    resonances:
      - name: "a2_1320"
        mass: 1.318
        width: 0.107
        gaussian_constraints:
          mass: [1.3182, 0.0006]
          width:
            mean: 0.107
            sigma: 0.005
      - name: "a2_1700"
        mass: 1.706
        width: 0.380
        gaussian_constraints:
  - l: 1
    name: "P-wave"
    type: "mass_dependent"
    model: "breit_wigner"
    resonances:
      - name: "pi1_1400"
        mass: 1.354
        width: 0.330
        gaussian_constraints:
          MD_shared_pi1_1400_Mass: [1.354, 0.02]
"""
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(valid_yaml)
            f.flush()
            cfg = load_config(f.name)

        self.assertEqual(validate_config(cfg), [])
        d_wave = next(w for w in cfg.waves if w.l == 2)
        self.assertEqual(d_wave.resonances[0].gaussian_constraints["mass"], [1.3182, 0.0006])
        self.assertEqual(d_wave.resonances[0].gaussian_constraints["width"], [0.107, 0.005])
        self.assertEqual(d_wave.resonances[1].gaussian_constraints, {})

        # Invalid shorthand key, non-positive sigma, boolean, non-dict, mismatched model param
        bad_cases = [
            ("maas: [1.318, 0.005]", "recognized parameter"),
            ("mass: [1.318, 0.0]", "sigma must be > 0"),
            ("mass: [1.318, -0.005]", "sigma must be > 0"),
            ("mass: [1.318, true]", "numeric"),
            ("mass: [1.318]", "must be [mean, sigma]"),
            ("g_KK: [0.4, 0.05]", "Breit-Wigner"),
        ]
        base_bad_yaml = """
project:
  name: "BadGauss"
dataset:
  moments_dir: "data/test"
  mass_bins:
    min: 1.0
    max: 1.2
    step: 0.1
waves:
  - l: 2
    name: "D-wave"
    type: "mass_dependent"
    model: "breit_wigner"
    resonances:
      - name: "a2_1320"
        mass: 1.318
        width: 0.107
        gaussian_constraints:
          {gc_block}
"""
        for gc_block, expected_substr in bad_cases:
            with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
                f.write(base_bad_yaml.format(gc_block=gc_block))
                f.flush()
                bad_cfg = load_config(f.name)
            errs = validate_config(bad_cfg)
            self.assertTrue(any(expected_substr in e for e in errs), f"Expected '{expected_substr}' in {errs}")

        # Non-dict gaussian_constraints
        non_dict_yaml = base_bad_yaml.replace("gaussian_constraints:\n          {gc_block}", "gaussian_constraints: [1.318, 0.005]")
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(non_dict_yaml)
            f.flush()
            nd_cfg = load_config(f.name)
        errs_nd = validate_config(nd_cfg)
        self.assertTrue(any("mapping" in e for e in errs_nd), f"Expected 'mapping' in {errs_nd}")

    def test_minimizer_reject_at_limit_options(self):
        import tempfile
        yaml_str = """
project:
  name: "TestMinLimit"
dataset:
  moments_dir: "data/test"
  mass_bins:
    min: 1.0
    max: 1.2
    step: 0.1
waves:
  - l: 0
    name: "S0"
    type: "piecewise"
minimizer:
  reject_at_limit: false
  limit_tolerance: 1.0e-4
"""
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(yaml_str)
            f.flush()
            cfg = load_config(f.name)
        self.assertFalse(cfg.minimizer.reject_at_limit)
        self.assertAlmostEqual(cfg.minimizer.limit_tolerance, 1.0e-4)
        self.assertEqual(validate_config(cfg), [])

        cfg.minimizer.limit_tolerance = 0.0
        self.assertTrue(any("limit_tolerance" in e for e in validate_config(cfg)))

    def test_improved_init_defaults_and_unbounded_piecewise_phase_validation(self):
        import tempfile
        yaml_ok = """
project:
  name: "TestInitRules"
dataset:
  moments_dir: "data/test"
  t_bin: "t010020"
  mass_bins:
    min: 1.0
    max: 1.2
    step: 0.1
waves:
  - l: 0
    name: "S0"
    type: "piecewise"
    init:
      strategy: "random"
      phase:
        strategy: "random"
        min: -3.14159265
        max: 3.14159265
        fixed: false
  - l: 2
    name: "D-wave"
    type: "mass_dependent"
    model: "barrier_breit_wigner"
    resonances:
      - name: "a2_1320"
        mass: 1.318
        width: 0.107
    init:
      strategy: "from_file"
      file_path: "logs_a2CS_dbw/{tbin}/fit/nominal_best.root"
      spread: 0.25
      coupling:
        strategy: "random"
        min: -80.0
        max: 80.0
      poly:
        scale: 250.0
        growth: 3.8
"""
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(yaml_ok)
            f.flush()
            cfg = load_config(f.name)
        self.assertEqual(validate_config(cfg), [])
        s_wave = next(w for w in cfg.waves if w.l == 0)
        d_wave = next(w for w in cfg.waves if w.l == 2)
        self.assertEqual(s_wave.init.magnitude.max_val, 350.0)
        self.assertEqual(d_wave.init.spread, 0.25)
        self.assertEqual(d_wave.init.coupling.min_val, -80.0)
        self.assertEqual(d_wave.init.coupling.max_val, 80.0)
        self.assertEqual(d_wave.init.poly_scale, 250.0)
        self.assertEqual(d_wave.init.poly_growth, 3.8)

        # Limiting piecewise phase creates hard walls in chi2 space and must fail validation
        yaml_bad_pw_phase_limit = yaml_ok.replace(
            "        fixed: false",
            "        fixed: false\n        limits: [-3.14159, 3.14159]",
        )
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(yaml_bad_pw_phase_limit)
            f.flush()
            cfg_bad = load_config(f.name)
        errs = validate_config(cfg_bad)
        self.assertTrue(any("hard wall" in e and "unbounded" in e for e in errs), f"Expected unbounded phase error, got {errs}")

        # Negative spread invalid
        cfg.waves[1].init.spread = -0.1
        self.assertTrue(any("spread" in e for e in validate_config(cfg)))

    def test_cross_section_theoretical_model_and_phase1_parsing(self):
        import tempfile

        base_yaml = """
project:
  name: "TestCS"
dataset:
  t_bins: ["t010020"]
waves: []
cross_section:
  enabled: true
  resonance: "f2_1270"
  plot_external_values: false
  external_values_file: null
  plot_theoretical_model: false
  theoretical_model_file: "data/theory_pred/Bands_TMD_A2_cs.txt"
"""
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(base_yaml)
            f.flush()
            cfg = load_config(f.name)
        self.assertFalse(cfg.cross_section.plot_external_values)
        self.assertFalse(cfg.cross_section.phase1_comparison)
        self.assertIsNone(cfg.cross_section.external_values_file)
        self.assertFalse(cfg.cross_section.plot_theoretical_model)
        self.assertEqual(cfg.cross_section.theoretical_model_file, "data/theory_pred/Bands_TMD_A2_cs.txt")
        self.assertEqual(cfg.cross_section.theory_band_file, "data/theory_pred/Bands_TMD_A2_cs.txt")

        # Backward compatibility aliases: theory_band_file and phase1_comparison
        alias_yaml = base_yaml.replace(
            '  theoretical_model_file: "data/theory_pred/Bands_TMD_A2_cs.txt"',
            '  theory_band_file: "custom/theory.txt"',
        ).replace(
            "  plot_external_values: false\n  external_values_file: null",
            '  phase1_comparison: false\n  external_values_file: "custom/external.txt"',
        )
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(alias_yaml)
            f.flush()
            cfg_alias = load_config(f.name)
        self.assertEqual(cfg_alias.cross_section.theoretical_model_file, "custom/theory.txt")
        self.assertEqual(cfg_alias.cross_section.theory_band_file, "custom/theory.txt")
        self.assertFalse(cfg_alias.cross_section.plot_external_values)
        self.assertEqual(cfg_alias.cross_section.external_values_file, "custom/external.txt")

    def test_timeout_config_parsing_validation_and_cli_overrides(self):
        import argparse
        import tempfile
        from mom2amp.cli import apply_cli_overrides

        base_yaml = """
project:
  name: "TestTimeout"
dataset:
  moments_dir: "data/test"
  t_bins: ["t010020"]
  mass_bins:
    min: 1.0
    max: 1.2
    step: 0.1
waves:
  - l: 0
    name: "S-wave"
    type: "piecewise"
"""
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(base_yaml)
            f.flush()
            cfg = load_config(f.name)
        self.assertIsNone(cfg.minimizer.timeout)
        self.assertIsNone(cfg.mcmc_propagation.timeout)

        # Explicit positive timeouts
        pos_yaml = base_yaml + """
minimizer:
  timeout: 1200
mcmc_propagation:
  enabled: true
  timeout: 3600
"""
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(pos_yaml)
            f.flush()
            cfg_pos = load_config(f.name)
        self.assertEqual(cfg_pos.minimizer.timeout, 1200)
        self.assertEqual(cfg_pos.mcmc_propagation.timeout, 3600)
        self.assertEqual(validate_config(cfg_pos), [])

        # Zero disables timeout (-> None)
        zero_yaml = base_yaml + """
minimizer:
  timeout: 0
mcmc_propagation:
  timeout: 0
"""
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(zero_yaml)
            f.flush()
            cfg_zero = load_config(f.name)
        self.assertIsNone(cfg_zero.minimizer.timeout)
        self.assertIsNone(cfg_zero.mcmc_propagation.timeout)

        # CLI overrides: set and disable with 0
        args_set = argparse.Namespace(timeout=900, mcmc_timeout=1800)
        apply_cli_overrides(cfg, args_set)
        self.assertEqual(cfg.minimizer.timeout, 900)
        self.assertEqual(cfg.mcmc_propagation.timeout, 1800)

        args_disable = argparse.Namespace(timeout=0, mcmc_timeout=0)
        apply_cli_overrides(cfg, args_disable)
        self.assertIsNone(cfg.minimizer.timeout)
        self.assertIsNone(cfg.mcmc_propagation.timeout)

        # Negative timeouts must fail validation
        neg_yaml = base_yaml + """
minimizer:
  timeout: -10
mcmc_propagation:
  timeout: -5
"""
        with tempfile.NamedTemporaryFile("w", suffix=".yaml") as f:
            f.write(neg_yaml)
            f.flush()
            cfg_neg = load_config(f.name)
        errs = validate_config(cfg_neg)
        self.assertTrue(any("minimizer.timeout" in e for e in errs), errs)
        self.assertTrue(any("mcmc_propagation.timeout" in e for e in errs), errs)



    def test_compass_bkg_and_non_resonances_parsing_and_driver_generation(self):
        import tempfile
        from pathlib import Path
        from mom2amp.config import load_config
        from mom2amp.driver import generate_root_macro

        yaml_content = """
project:
  name: "TestCompassBkg"
system:
  name: "EtaPi0"
  daughters:
    - name: "Eta"
      mass: 0.547853
    - name: "Pi0"
      mass: 0.1349768
dataset:
  moments_dir: "/tmp"
  t_bin: "t010020"
  mass_bins:
    min: 0.86
    max: 1.94
    step: 0.04
waves:
  - l: 0
    name: "S-wave"
    type: "mass_dependent"
    model: "flatte"
    non_resonances:
      poly_order: 2
    resonances:
      - name: "a0_980"
        mass: 0.9874
  - l: 1
    name: "P-wave"
    type: "mass_dependent"
    model: "barrier_breit_wigner"
    non_resonances:
      compass_bkg:
        enabled: true
        b: 1.5
        b_limits: [0.0, 8.0]
        c0: 2.0
        c0_fixed: true
    resonances:
      - name: "pi1_1600"
        mass: 1.645
        width: 0.370
  - l: 2
    name: "D-wave"
    type: "mass_dependent"
    model: "barrier_two_breit_wigner"
    non_resonances:
      compass_bkg: true
    resonances:
      - name: "a2_1320"
        mass: 1.318
        width: 0.107
      - name: "a2_1700"
        mass: 1.706
        width: 0.380
"""
        with tempfile.NamedTemporaryFile("w", suffix=".yaml", delete=False) as tf:
            tf.write(yaml_content)
            tmp_path = tf.name
        try:
            cfg = load_config(tmp_path)
            s_wave, p_wave, d_wave = cfg.waves
            self.assertEqual(s_wave.poly_order, 2)
            self.assertEqual(s_wave.non_resonances.poly_order, 2)
            self.assertFalse(s_wave.non_resonances.compass_bkg.enabled)

            self.assertEqual(p_wave.barrier_l, 1)
            self.assertEqual(p_wave.barrier_radius, 5.0677)
            self.assertTrue(p_wave.non_resonances.compass_bkg.enabled)
            self.assertEqual(p_wave.non_resonances.compass_bkg.b, 1.5)
            self.assertEqual(p_wave.non_resonances.compass_bkg.b_limits, [0.0, 8.0])
            self.assertEqual(p_wave.non_resonances.compass_bkg.c0, 2.0)
            self.assertTrue(p_wave.non_resonances.compass_bkg.c0_fixed)

            self.assertEqual(d_wave.barrier_l, 2)
            self.assertEqual(d_wave.barrier_radius, 5.0677)
            self.assertTrue(d_wave.non_resonances.compass_bkg.enabled)
            self.assertEqual(d_wave.non_resonances.compass_bkg.b_limits, [0.0, 10.0])
            self.assertEqual(d_wave.non_resonances.compass_bkg.c0_limits, [0.0, 50.0])

            macro_path = Path(tmp_path).with_suffix(".C")
            generate_root_macro(cfg, macro_path)
            macro = macro_path.read_text()
            macro_path.unlink(missing_ok=True)
            self.assertIn("hasCompassBkg = true;", macro)
            self.assertIn("_pi1_1600_bkg_", macro)
            self.assertIn("_a2_1320_1700_bkg_", macro)
            self.assertIn('pName.EndsWith("_bkg_re")', macro)
            self.assertIn('pName.EndsWith("_bkg_im")', macro)
            self.assertIn('pName.EndsWith("_bkg_b")', macro)
            self.assertIn('pName.EndsWith("_bkg_c0")', macro)
            self.assertIn("paramManager.SetParameterLimits(pName, 0.0, 8.0);", macro)
            self.assertIn("paramManager.FixParameter(pName);", macro)
        finally:
            Path(tmp_path).unlink(missing_ok=True)


if __name__ == "__main__":
    unittest.main()
