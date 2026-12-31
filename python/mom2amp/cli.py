"""
Command-line interface (CLI) for Moments2Amplitudes (mom2amp).
"""

from __future__ import annotations
import sys
import os
import copy
import argparse
from pathlib import Path

from .config import load_config, validate_config, parse_t_bins_input
from .driver import run_multi_start, run_multi_start_tbins, run_mcmc_propagation, run_mcmc_propagation_tbins
from .rundir import get_run_directory, RunDirectory
from .summary import FitSummary
from .plotter import (
    run_all_diagnostics_and_plots,
    plot_tbins_parallel,
    plot_moments_across_tbins,
    plot_amplitudes_across_tbins,
    plot_multistart_landscape_all_tbins,
    generate_multistart_landscape_all_tbins_plot,
)
from common.environment import get_default_max_workers
from .schema import FitConfig, parse_seed_range


def apply_cli_overrides(cfg: FitConfig, args: argparse.Namespace) -> None:
    """Apply common CLI overrides such as t-bins and multi-start seed range to configuration."""
    tbin_arg = getattr(args, "tbin", None)
    tbins_arg = getattr(args, "tbins", None)
    t_bin_legacy = getattr(args, "t_bin", None)

    if tbin_arg is not None:
        parsed = parse_t_bins_input(tbin_arg)
        if parsed:
            cfg.dataset.t_bins = parsed
            cfg.dataset.t_bin = parsed[0]
    elif tbins_arg is not None:
        parsed = parse_t_bins_input(tbins_arg)
        if parsed:
            cfg.dataset.t_bins = parsed
            cfg.dataset.t_bin = parsed[0]
    elif t_bin_legacy is not None:
        parsed = parse_t_bins_input(t_bin_legacy)
        if parsed:
            cfg.dataset.t_bin = parsed[0]
            cfg.dataset.t_bins = parsed

    # Multi-start CLI overrides
    if getattr(cfg, "multi_start", None) is not None:
        n_starts_arg = getattr(args, "n_starts", None) or getattr(args, "trials", None)
        if n_starts_arg is not None:
            cfg.multi_start.n_starts = int(n_starts_arg)

        seed_range_arg = getattr(args, "seed_range", None)
        if seed_range_arg is not None:
            cfg.multi_start.seed_range = seed_range_arg

        seed_start_arg = getattr(args, "seed_start", None)
        if seed_start_arg is not None:
            cfg.multi_start.seed_start = int(seed_start_arg)

        seed_end_arg = getattr(args, "seed_end", None)
        if seed_end_arg is not None:
            cfg.multi_start.seed_end = int(seed_end_arg)

        skip_existing_arg = getattr(args, "skip_existing", None)
        if skip_existing_arg is not None:
            cfg.multi_start.skip_existing = bool(skip_existing_arg)

    style_arg = getattr(args, "style", None)
    if style_arg is not None and getattr(cfg, "plotting", None) is not None:
        cfg.plotting.style = style_arg

    dist_bins_arg = getattr(args, "distribution_bins", None)
    if dist_bins_arg is not None and getattr(cfg, "plotting", None) is not None:
        cfg.plotting.distribution_bins = int(dist_bins_arg)

    chi2_bins_arg = getattr(args, "chi2_bins", None)
    if chi2_bins_arg is not None and getattr(cfg, "plotting", None) is not None:
        cfg.plotting.chi2_landscape_bins = int(chi2_bins_arg)

    ref_amp_arg = getattr(args, "reference_amplitude", None) or getattr(args, "anchor_amplitude", None)
    if ref_amp_arg is not None and getattr(cfg, "plotting", None) is not None:
        cfg.plotting.reference_amplitude = str(ref_amp_arg).strip()
        cfg.plotting.anchor_amplitude = str(ref_amp_arg).strip()

    stride_arg = getattr(args, "stride", None)
    if stride_arg is not None and getattr(cfg, "mcmc_propagation", None) is not None:
        cfg.mcmc_propagation.stride = stride_arg

    timeout_arg = getattr(args, "timeout", None)
    if timeout_arg is not None and getattr(cfg, "minimizer", None) is not None:
        t_val = int(timeout_arg)
        cfg.minimizer.timeout = None if t_val == 0 else t_val

    mcmc_timeout_arg = getattr(args, "mcmc_timeout", None)
    if mcmc_timeout_arg is not None and getattr(cfg, "mcmc_propagation", None) is not None:
        mt_val = int(mcmc_timeout_arg)
        cfg.mcmc_propagation.timeout = None if mt_val == 0 else mt_val


def cmd_validate(args: argparse.Namespace) -> int:
    """Validate a YAML configuration file."""
    from common.ui import render_validation_tree

    config_path = Path(args.config)
    try:
        cfg = load_config(config_path)
    except Exception as e:
        render_validation_tree(str(config_path), ok=False, metadata=[], errors=[f"Failed to load configuration: {e}"])
        return 1

    apply_cli_overrides(cfg, args)

    errors = validate_config(cfg)
    if errors:
        render_validation_tree(str(config_path), ok=False, metadata=[], errors=errors)
        return 1

    tbins = cfg.dataset.get_t_bins()
    mass_bins = cfg.get_mass_bins()
    threads_display = (
        cfg.multi_start.n_threads
        if cfg.multi_start.n_threads is not None
        else get_default_max_workers()
    )
    seeds = cfg.multi_start.get_seeds()
    s_start, s_end = cfg.multi_start.get_seed_range()
    skip_str = ", skip_existing=True" if cfg.multi_start.skip_existing else ""
    min_to_str = f"{cfg.minimizer.timeout}s" if cfg.minimizer.timeout is not None else "none (unlimited)"
    mcmc_to_str = f"{cfg.mcmc_propagation.timeout}s" if cfg.mcmc_propagation.timeout is not None else "none (unlimited)"
    daughters_str = ", ".join(f"{d.name} ({d.mass:.5f} GeV)" for d in cfg.system.daughters)
    brufit_disp = (
        (cfg.environment.brufit_dir if cfg.environment and cfg.environment.brufit_dir else None)
        or os.environ.get("BRUFIT", "not set (using system default)")
    )

    metadata = [
        ("Project", cfg.project.name),
        ("System", f"{cfg.system.name} -> {daughters_str}"),
        ("Mass Bins", f"{len(mass_bins)} bins ({mass_bins[0]:.3f} to {mass_bins[-1]:.3f} GeV)"),
        ("Use Covariance", str(cfg.dataset.use_covariance)),
        ("Chi2 Included L", str(cfg.chi2.included_L)),
        ("Multi-start", f"{len(seeds)} trials (seeds {s_start}..{s_end}{skip_str}) on {threads_display} threads"),
        ("Minimizer", f"{cfg.minimizer.algorithm} (seed timeout={min_to_str})"),
        ("MCMC Prop", f"enabled={cfg.mcmc_propagation.enabled} ({cfg.mcmc_propagation.target_entries} entries on {cfg.mcmc_propagation.n_workers} workers, timeout={mcmc_to_str})"),
        ("BruFit Path", str(brufit_disp)),
    ]
    tbin_items = [(t, str(cfg.dataset.get_moments_dir(t))) for t in tbins]
    wave_items = [
        (
            f"L={w.l} ({w.name})",
            f"type={w.type.value}, model={w.model.value}, poly={w.poly_order}, resonances={[r.name for r in w.resonances] if w.resonances else 'none'}",
        )
        for w in cfg.waves
    ]
    render_validation_tree(str(config_path), ok=True, metadata=metadata, waves=wave_items, tbins=tbin_items)
    return 0


def _maybe_reexec_gpu_env() -> Optional[int]:
    """
    If ``jax`` is not importable in the current interpreter, transparently re-exec
    the current ``mom2amp`` command inside the optional ``gpu`` Pixi environment.

    Returns ``None`` when already running in a JAX-capable interpreter (or when
    no GPU env is found, returning exit code ``1`` after printing an error).
    """
    import importlib.util
    import os
    import shutil

    if importlib.util.find_spec("jax") is not None:
        return None
    if os.environ.get("MOM2AMP_GPU_REEXEC") == "1":
        print("[ERROR] backend='jax' requested, but 'jax' is not importable in the gpu environment.")
        return 1

    repo_root = Path(__file__).resolve().parents[2]
    gpu_python = repo_root / ".pixi" / "envs" / "gpu" / "bin" / "python"
    env = os.environ.copy()
    env["MOM2AMP_GPU_REEXEC"] = "1"
    py_dir = str(repo_root / "python")
    existing_pp = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{py_dir}:{existing_pp}" if existing_pp else py_dir

    if gpu_python.is_file():
        print("[JAX] Auto-switching to GPU environment (.pixi/envs/gpu/bin/python)...", flush=True)
        os.execve(str(gpu_python), [str(gpu_python), "-m", "mom2amp.cli", *sys.argv[1:]], env)

    pixi_bin = shutil.which("pixi")
    if pixi_bin:
        print("[JAX] Auto-switching to GPU environment via `pixi run -e gpu`...", flush=True)
        os.execve(pixi_bin, [pixi_bin, "run", "-e", "gpu", "mom2amp", *sys.argv[1:]], env)

    print("[ERROR] backend='jax' requested, but neither .pixi/envs/gpu/bin/python nor `pixi` was found. Run `pixi install -e gpu`.")
    return 1


def cmd_fit(args: argparse.Namespace) -> int:
    """Run parallel multi-start randomized fit (and optional MCMC propagation with --propagate)."""
    config_path = Path(args.config)
    try:
        cfg = load_config(config_path)
    except Exception as e:
        print(f"[ERROR] Failed to load configuration: {e}")
        return 1

    apply_cli_overrides(cfg, args)

    errors = validate_config(cfg)
    if errors:
        print(f"[ERROR] Invalid configuration: {errors}")
        return 1

    tbins = cfg.dataset.get_t_bins()
    n_tbin_workers = getattr(args, "tbin_workers", None)
    run_dir = getattr(args, "run_dir", None) or getattr(args, "output_dir", None)
    n_starts_eff = getattr(args, "n_starts", None) or getattr(args, "trials", None)

    # Dispatch based on YAML fit_mode ("independent" | "joint" | "coupled").
    # If fit_mode is omitted, auto-select "coupled" when extra_channels is non-empty.
    import yaml

    raw_yaml = yaml.safe_load(config_path.read_text()) or {}
    fit_mode = str(raw_yaml.get("fit_mode") or "").strip().lower()
    if not fit_mode:
        fit_mode = "coupled" if (raw_yaml.get("extra_channels") or []) else "independent"

    backend = str(getattr(args, "backend", None) or raw_yaml.get("backend") or "minuit2").strip().lower()
    if backend == "jax":
        reexec_rc = _maybe_reexec_gpu_env()
        if reexec_rc is not None:
            return reexec_rc
        from .jax_joint import default_brufit_moments_path
        bm_path = getattr(args, "brufit_moments", None) or str(default_brufit_moments_path())
        jax_cache = getattr(args, "jax_cache", None)
        if fit_mode == "coupled":
            from .jax_coupled import run_gpu_coupled_s2
            out_dir = Path(run_dir or cfg.multi_start.output_dir or f"logs_coupled_{cfg.project.name}")
            if not out_dir.is_absolute():
                out_dir = Path.cwd() / out_dir
            res = run_gpu_coupled_s2(
                config_path,
                bm_path,
                out_root_path=out_dir / "fit" / "starts" / "CoupledResults_jax_best.root",
                cache_path=jax_cache or str(out_dir / ".jax_coupled_cache.npz"),
            )
            return 0 if res.get("is_valid") else 1
        if fit_mode == "joint":
            from .jax_joint import run_gpu_joint_s2
            ref_root = getattr(args, "ref_root", None)
            out_dir = Path(run_dir or cfg.multi_start.output_dir or f"logs_joint_{cfg.project.name}")
            if not out_dir.is_absolute():
                out_dir = Path.cwd() / out_dir
            res = run_gpu_joint_s2(
                config_path,
                bm_path,
                ref_root_path=ref_root,
                out_root_path=out_dir / "fit" / "starts" / "JointResults_jax_best.root",
                cache_path=jax_cache or str(out_dir / ".jax_joint_cache.npz"),
            )
            return 0 if res.get("is_valid") else 1
        if fit_mode == "independent":
            from .jax_tbin import run_gpu_independent_fit
            out_dir = Path(run_dir or cfg.multi_start.output_dir or f"logs_{cfg.project.name}")
            if not out_dir.is_absolute():
                out_dir = Path.cwd() / out_dir
            eff_cache = jax_cache or str(out_dir / ".jax_tbin_cache.npz")
            res_map = run_gpu_independent_fit(
                config_path,
                bm_path,
                run_dir=str(out_dir),
                tbins=tbins if tbins else None,
                cache_path=eff_cache,
                n_starts=n_starts_eff or 2048,
            )
            if not all(r.get("is_valid") for r in res_map.values()):
                return 1
            if getattr(args, "propagate", False):
                from .jax_tbin import run_gpu_propagate
                req_entries = getattr(args, "target_entries", None) or 200
                run_gpu_propagate(
                    config_path,
                    bm_path,
                    run_dir=str(out_dir),
                    tbins=tbins if tbins else None,
                    target_entries=req_entries,
                    cache_path=eff_cache,
                )
            return 0

    if fit_mode == "coupled":
        from .coupled import run_coupled_multi_start

        res = run_coupled_multi_start(
            config_path,
            n_starts=n_starts_eff,
            n_threads=args.n_threads,
            output_dir=run_dir,
        )
        return 0 if res.get("valid_results") else 1

    if fit_mode == "joint":
        from .joint import run_joint_multi_start

        res = run_joint_multi_start(
            config_path,
            n_starts=n_starts_eff,
            n_threads=args.n_threads,
            output_dir=run_dir,
            tbins=tbins if tbins else None,
        )
        return 0 if res.get("valid_results") else 1

    if fit_mode != "independent":
        print(f"[ERROR] Unknown fit_mode='{fit_mode}' (expected 'independent', 'joint', or 'coupled').")
        return 1

    res = run_multi_start_tbins(
        cfg,
        tbins=tbins,
        n_starts=n_starts_eff,
        seed_start=getattr(args, "seed_start", None),
        seed_end=getattr(args, "seed_end", None),
        seed_range=getattr(args, "seed_range", None),
        skip_existing=getattr(args, "skip_existing", None),
        n_threads=args.n_threads,
        n_tbin_workers=n_tbin_workers,
        output_dir=run_dir,
    )

    if not res.get("converged", False):
        return 1

    if getattr(args, "propagate", False):
        print("\n>>> Running MCMC Posterior Uncertainty Propagation (--propagate)...")
        if getattr(args, "mcmc_tree", None):
            cfg.mcmc_propagation.mcmc_tree_path = args.mcmc_tree
        req_entries = (
            getattr(args, "target_entries", None)
            if getattr(args, "target_entries", None) is not None
            else getattr(args, "max_entries", None)
        )
        res_mcmc = run_mcmc_propagation_tbins(
            cfg,
            tbins=tbins,
            best_params_file=getattr(args, "best_params", None),
            n_workers=getattr(args, "n_workers", None),
            n_tbin_workers=n_tbin_workers,
            target_entries=req_entries,
            stride=getattr(args, "stride", None),
            output_file=getattr(args, "output_file", None),
            run_dir=run_dir,
        )
        if not (res_mcmc.get("success", False) or "output_file" in res_mcmc):
            return 1

    return 0


def cmd_propagate(args: argparse.Namespace) -> int:
    """Run parallel MCMC posterior uncertainty propagation."""
    config_path = Path(args.config)
    try:
        cfg = load_config(config_path)
    except Exception as e:
        print(f"[ERROR] Failed to load configuration: {e}")
        return 1

    apply_cli_overrides(cfg, args)

    cfg.mcmc_propagation.enabled = True
    if args.mcmc_tree:
        cfg.mcmc_propagation.mcmc_tree_path = args.mcmc_tree

    errors = validate_config(cfg)
    if errors:
        print(f"[ERROR] Invalid configuration: {errors}")
        return 1

    tbins = cfg.dataset.get_t_bins()
    n_tbin_workers = getattr(args, "tbin_workers", None)
    req_entries = getattr(args, "target_entries", None) if getattr(args, "target_entries", None) is not None else getattr(args, "max_entries", None)
    run_dir = getattr(args, "run_dir", None) or getattr(args, "output_dir", None)
    from .export_joint import detect_fit_mode, export_joint_or_coupled_to_nominal
    prop_fit_mode = detect_fit_mode(config_path)
    if prop_fit_mode in ("joint", "coupled"):
        export_joint_or_coupled_to_nominal(config_path, run_dir=run_dir)
    import yaml
    raw_yaml_p = yaml.safe_load(config_path.read_text()) or {}
    prop_backend = str(getattr(args, "backend", None) or raw_yaml_p.get("backend") or "minuit2").strip().lower()
    if prop_backend == "jax":
        reexec_rc = _maybe_reexec_gpu_env()
        if reexec_rc is not None:
            return reexec_rc
        from .jax_joint import default_brufit_moments_path
        bm_path = getattr(args, "brufit_moments", None) or str(default_brufit_moments_path())
        out_dir = Path(run_dir or cfg.multi_start.output_dir or f"logs_{cfg.project.name}")
        if not out_dir.is_absolute():
            out_dir = Path.cwd() / out_dir
        if prop_fit_mode == "coupled":
            from .jax_coupled import run_gpu_coupled_propagate
            res = run_gpu_coupled_propagate(
                config_path,
                bm_path,
                run_dir=str(out_dir),
                target_entries=req_entries or 200,
                cache_path=getattr(args, "jax_cache", None) or str(out_dir / ".jax_coupled_cache.npz"),
            )
        else:
            from .jax_tbin import run_gpu_propagate
            res = run_gpu_propagate(
                config_path,
                bm_path,
                run_dir=str(out_dir),
                tbins=tbins,
                target_entries=req_entries or 200,
                cache_path=getattr(args, "jax_cache", None) or str(out_dir / ".jax_tbin_cache.npz"),
            )
    else:
        res = run_mcmc_propagation_tbins(
            cfg,
            tbins=tbins,
            best_params_file=args.best_params,
            n_workers=args.n_workers,
            n_tbin_workers=n_tbin_workers,
            target_entries=req_entries,
            stride=getattr(args, "stride", None),
            output_file=args.output_file,
            run_dir=run_dir,
        )

    success = res.get("success", False) or "output_file" in res
    if success and getattr(args, "draw_plots", False):
        print("\n>>> Automatically drawing propagated amplitude plots and distributions...")
        args.only_propagated = True
        cmd_plot(args)

    return 0 if success else 1


def cmd_plot(args: argparse.Namespace) -> int:
    """Generate publication amplitude and phase plots with MCMC error bands."""
    config_path = Path(args.config)
    try:
        cfg = load_config(config_path)
    except Exception as e:
        print(f"[ERROR] Failed to load configuration: {e}")
        return 1

    apply_cli_overrides(cfg, args)

    if hasattr(args, "n_lowest_chi2") and args.n_lowest_chi2 is not None:
        cfg.plotting.n_lowest_chi2 = args.n_lowest_chi2
    if hasattr(args, "unnormalized_moments_file") and args.unnormalized_moments_file:
        cfg.plotting.unnormalized_moments_file = args.unnormalized_moments_file
    if hasattr(args, "moments") and args.moments:
        cfg.plotting.moments = [m.strip() for m in args.moments.split(",")]

    formats = tuple(args.formats.split(",")) if hasattr(args, "formats") and args.formats else ("png", "pdf")
    tbins = cfg.dataset.get_t_bins()

    from .export_joint import detect_fit_mode, export_joint_or_coupled_to_nominal
    fit_mode = detect_fit_mode(config_path)
    if fit_mode in ("joint", "coupled"):
        export_joint_or_coupled_to_nominal(
            config_path,
            run_dir=getattr(args, "run_dir", None) or getattr(args, "output_dir", None),
        )

    base_run_dir = getattr(args, "run_dir", None) or getattr(args, "output_dir", None)
    if fit_mode == "coupled":
        _base = Path(base_run_dir or cfg.multi_start.output_dir or f"logs_{cfg.project.name}")
        if not _base.is_absolute():
            _base = Path.cwd() / _base
        primary_ch_name = getattr(cfg.system, "channel", None) or "etapi"
        primary_run_dir = str(_base / primary_ch_name)
    else:
        primary_run_dir = base_run_dir

    if getattr(args, "moments_vs_t", False):
        res_plots = plot_moments_across_tbins(
            cfg,
            tbins=tbins,
            run_dir=primary_run_dir,
            formats=formats,
            style=getattr(args, "style", None),
            sharey=getattr(args, "moments_vs_t_sharey", False),
        )
        print(f"[SUCCESS] Generated {len(res_plots)} multi-t-bin moment comparison plot files.")
        return 0 if res_plots else 1

    if getattr(args, "amplitudes_vs_t", False):
        res_plots = plot_amplitudes_across_tbins(
            cfg,
            tbins=tbins,
            run_dir=primary_run_dir,
            formats=formats,
            style=getattr(args, "style", None),
            sharey=getattr(args, "amplitudes_vs_t_sharey", False),
        )
        print(f"[SUCCESS] Generated {len(res_plots)} multi-t-bin amplitude comparison plot files.")
        return 0 if res_plots else 1

    if getattr(args, "chi2_landscape", False) or getattr(args, "multistart_landscape", False):
        res_plots = generate_multistart_landscape_all_tbins_plot(
            cfg,
            tbins=tbins,
            run_dir=base_run_dir,
            formats=formats,
            style=getattr(args, "style", None),
            bins=getattr(args, "chi2_bins", None),
        )
        if res_plots:
            print(f"[SUCCESS] Generated multi-start Chi2 landscape plot across {len(tbins)} t-bins: {res_plots[0]}")
            return 0
        else:
            parent_out = Path(base_run_dir) if base_run_dir else Path(cfg.multi_start.output_dir if cfg.multi_start.output_dir else "runs")
            print(f"[WARNING] No multi-start fit starts found to plot in {parent_out}")
            return 1

    only_prop = getattr(args, "only_propagated", False)
    only_dist = getattr(args, "only_distributions", False)
    only_amp = getattr(args, "only_amplitudes", False)

    if len(tbins) > 1 and not (getattr(args, "tbin", None) or getattr(args, "t_bin", None)):
        max_workers = getattr(args, "n_workers", None) or getattr(cfg.multi_start, "n_tbin_workers", None)
        res = plot_tbins_parallel(
            cfg,
            tbins=tbins,
            run_dir=primary_run_dir,
            formats=formats,
            max_workers=max_workers,
            only_propagated=only_prop,
            only_distributions=only_dist,
            only_amplitudes=only_amp,
        )

        # Automatically generate multi-start Chi2 landscape across all t-bins if starts exist and not filtered
        if not (only_prop or only_dist or only_amp):
            res_plots = generate_multistart_landscape_all_tbins_plot(
                cfg,
                tbins=tbins,
                run_dir=base_run_dir,
                formats=formats,
                style=getattr(args, "style", None),
                bins=getattr(args, "chi2_bins", None),
            )
            if res_plots:
                print(f"[OK] Saved multi-start Chi2 landscape across all {len(tbins)} t-bins to: {res_plots[0]}")

        # For coupled-channel fits, also plot moments & amplitudes for every extra channel (e.g. etaprimepi)
        if detect_fit_mode(config_path) == "coupled":
            import yaml
            from .schema import SystemParticleConfig

            raw_cc = yaml.safe_load(config_path.read_text()) or {}
            base_out = Path(
                getattr(args, "run_dir", None)
                or getattr(args, "output_dir", None)
                or cfg.multi_start.output_dir
                or f"logs_{cfg.project.name}"
            )
            if not base_out.is_absolute():
                base_out = Path.cwd() / base_out
            for ec in (raw_cc.get("extra_channels") or []):
                ch_name = str(ec.get("name") or "")
                ch_tbins = list(ec.get("tbins") or [])
                if not ch_name or not ch_tbins:
                    continue
                cfg_ec = copy.deepcopy(cfg)
                cfg_ec.system.channel = ch_name
                cfg_ec.system.name = ch_name
                d_raw = ec.get("daughters") or []
                if len(d_raw) == 2:
                    cfg_ec.system.daughters = [
                        SystemParticleConfig(
                            name=str(d["name"] if isinstance(d, dict) else d),
                            mass=(float(d["mass"]) if isinstance(d, dict) and d.get("mass") is not None else None),
                        )
                        for d in d_raw
                    ]
                cfg_ec.dataset.moments_dir = str(ec["moments_dir"])
                cfg_ec.dataset.results_filename = str(ec.get("results_filename", cfg.dataset.results_filename))
                cfg_ec.dataset.bin_prefix = str(ec.get("bin_prefix", cfg.dataset.bin_prefix))
                cfg_ec.dataset.var_bin_prefix = str(ec.get("var_bin_prefix", cfg.dataset.var_bin_prefix))
                cfg_ec.dataset.t_bins = ch_tbins
                cfg_ec.dataset.t_bin = ch_tbins[0]
                cfg_ec.dataset.use_covariance = bool(ec.get("use_covariance", cfg.dataset.use_covariance))
                mb = ec.get("mass_bins") or {}
                if "min" in mb:
                    cfg_ec.dataset.mass_bins.min = float(mb["min"])
                if "max" in mb:
                    cfg_ec.dataset.mass_bins.max = float(mb["max"])
                if "step" in mb:
                    cfg_ec.dataset.mass_bins.step = float(mb["step"])
                if "included_L" in ec:
                    cfg_ec.chi2.included_L = list(ec["included_L"])
                if "max_l" in ec:
                    cfg_ec.chi2.max_l = int(ec["max_l"])
                raw_pvec = ec.get("pvec_order_by_l") or {}
                pvec_map = {int(k): int(v) for k, v in raw_pvec.items()} if isinstance(raw_pvec, dict) else {}
                if "pvec_order" in ec and not pvec_map:
                    default_po = int(ec["pvec_order"])
                    pvec_map = {l_k: default_po for l_k in (0, 1, 2, 3, 4)}
                if pvec_map:
                    import re as _re
                    for w_ec in cfg_ec.waves:
                        if int(w_ec.l) in pvec_map:
                            po_val = pvec_map[int(w_ec.l)]
                            if w_ec.formula:
                                w_ec.formula = _re.sub(r'pvec_order\s*=\s*-?\d+', f'pvec_order={po_val}', w_ec.formula)
                            w_ec.parameters = [
                                pn for pn in (w_ec.parameters or [])
                                if not ((pn.startswith("re_") or pn.startswith("im_"))
                                        and pn.rsplit("_", 1)[-1].isdigit()
                                        and int(pn.rsplit("_", 1)[-1]) > po_val)
                            ]

                ch_root = base_out / ch_name
                if len(ch_tbins) == 1:
                    cfg_ec.dataset.t_bin = ch_tbins[0]
                    ec_rundir = get_run_directory(cfg_ec, str(ch_root))
                    if ec_rundir.nominal_best_root.is_file():
                        ec_res = run_all_diagnostics_and_plots(
                            cfg_ec,
                            ec_rundir,
                            formats=formats,
                            only_propagated=only_prop,
                            only_distributions=only_dist,
                            only_amplitudes=only_amp,
                        )
                        print(f"[OK] [{ch_name}/{ch_tbins[0]}] Generated {len(ec_res['plots'])} plot files in: {ec_rundir.plots_dir}")
                    if not (only_prop or only_dist):
                        ec_amp_t = plot_amplitudes_across_tbins(
                            cfg_ec,
                            tbins=ch_tbins,
                            run_dir=str(ch_root),
                            formats=formats,
                            style=getattr(args, "style", None),
                            sharey=getattr(args, "amplitudes_vs_t_sharey", False),
                            allow_single_tbin=True,
                        )
                        if ec_amp_t:
                            print(f"[OK] [{ch_name}] Generated {len(ec_amp_t)} spd/amplitudes summary plot files in: {ch_root / 'plots' / 'amplitudes_vs_t'}")
                else:
                    plot_tbins_parallel(
                        cfg_ec,
                        tbins=ch_tbins,
                        run_dir=str(ch_root),
                        formats=formats,
                        max_workers=max_workers,
                        only_propagated=only_prop,
                        only_distributions=only_dist,
                        only_amplitudes=only_amp,
                    )

        return 0 if (res.get("success", False) or res.get("total_plots", 0) > 0) else 1

    from common.ui import print_header

    run_dir = getattr(args, "run_dir", None) or getattr(args, "output_dir", None)
    rundir = get_run_directory(cfg, run_dir)
    print_header(
        "Moments2Amplitudes Plots",
        subtitle="\n".join([
            f"Project:       {cfg.project.name}",
            f"t-Bin:         {cfg.dataset.t_bin}",
            f"Formats:       {', '.join(formats)}",
            f"Output Dir:    {rundir.plots_dir}",
        ]),
        style="blue",
    )
    
    if not rundir.nominal_best_root.is_file():
        legacy_best = rundir.root / "central_best_params.root"
        if legacy_best.is_file():
            rundir.save_nominal_best(legacy_best)
        elif rundir.mcmc_propagated_root.is_file():
            rundir.save_nominal_best(rundir.mcmc_propagated_root)
        else:
            print(f"[ERROR] No nominal best fit found at {rundir.nominal_best_root}")
            return 1

    res = run_all_diagnostics_and_plots(
        cfg,
        rundir,
        formats=formats,
        only_propagated=only_prop,
        only_distributions=only_dist,
        only_amplitudes=only_amp,
    )
    print(f"[SUCCESS] Generated {len(res['plots'])} plot files in: {rundir.plots_dir}")
    return 0


def cmd_summary(args: argparse.Namespace) -> int:
    """Display fit summary table and save reports."""
    config_path = Path(args.config)
    try:
        cfg = load_config(config_path)
    except Exception as e:
        print(f"[ERROR] Failed to load configuration: {e}")
        return 1

    apply_cli_overrides(cfg, args)

    from common.ui import print_header, print_table
    from .export_joint import detect_fit_mode, export_joint_or_coupled_to_nominal

    if detect_fit_mode(config_path) in ("joint", "coupled"):
        export_joint_or_coupled_to_nominal(
            config_path,
            run_dir=getattr(args, "run_dir", None) or getattr(args, "output_dir", None),
        )

    tbins = cfg.dataset.get_t_bins()
    if len(tbins) > 1 and not (getattr(args, "tbin", None) or getattr(args, "t_bin", None)):
        print_header(
            "Moments2Amplitudes Fit Summary",
            subtitle="\n".join([
                f"Project:       {cfg.project.name}",
                f"t-Bins ({len(tbins)}):    {', '.join(tbins)}",
                f"Output Dir:    {getattr(args, 'run_dir', None) or getattr(args, 'output_dir', None) or cfg.multi_start.output_dir or 'runs'}",
            ]),
            style="blue",
        )
        overview_rows = []
        for t_name in tbins:
            cfg_t = copy.deepcopy(cfg)
            cfg_t.dataset.t_bin = t_name
            rundir = get_run_directory(cfg_t, getattr(args, "run_dir", None) or getattr(args, "output_dir", None))
            target_root = rundir.nominal_best_root
            if not target_root.is_file():
                legacy_best = rundir.root / "central_best_params.root"
                if legacy_best.is_file():
                    target_root = legacy_best
                else:
                    overview_rows.append((t_name, "-", "-", "-", "[bold yellow]⚠ NO FIT[/bold yellow]", str(rundir.root)))
                    continue
            mcmc_target = rundir.mcmc_propagated_root if rundir.mcmc_propagated_root.is_file() else None
            summary = FitSummary(cfg_t, rundir)
            summary.load_from_root(target_root, mcmc_target)
            if not summary.parameters:
                logs = sorted(rundir.fit_starts_dir.glob("fit_seed_*.log"))
                if logs:
                    summary.load_from_log(logs[0], mcmc_file=mcmc_target)
            txt_path, md_path = summary.save_reports()
            chi2_s = f"{summary.chi2:.2f}" if getattr(summary, "chi2", None) else "-"
            if summary.status == 0 and summary.is_valid and not summary.at_limit:
                status_s = "[bold green]✓ OK[/bold green]"
            elif summary.at_limit:
                status_s = "[bold yellow]⚠ LIMIT[/bold yellow]"
            else:
                status_s = "[bold red]✗ FAIL[/bold red]"
            cov_s = "[bold green]yes[/bold green]" if summary.is_valid_error else "[yellow]no[/yellow]"
            mcmc_s = "yes" if mcmc_target else "no"
            overview_rows.append((t_name, chi2_s, mcmc_s, cov_s, status_s, str(rundir.root)))
            print_header(f"Fit Summary  [{t_name}]", subtitle=f"Run Dir:       {rundir.root}", style="cyan")
            summary.print_rich()
        print_table(
            f"Multi-t-Bin Fit Overview ({len(tbins)} t-bins)",
            ["t-bin", "Min χ²", "MCMC", "Valid Err", "Status", "Run Directory"],
            overview_rows,
            col_styles=["bold cyan", None, None, None, None, "dim"],
            justify=["left", "right", "center", "center", "center", "left"],
        )
        return 0

    run_dir = getattr(args, "run_dir", None) or getattr(args, "output_dir", None)
    rundir = get_run_directory(cfg, run_dir)
    print_header(
        "Moments2Amplitudes Fit Summary",
        subtitle="\n".join([
            f"Project:       {cfg.project.name}",
            f"t-Bin:         {cfg.dataset.t_bin}",
            f"Run Dir:       {rundir.root}",
        ]),
        style="blue",
    )

    target_root = rundir.nominal_best_root
    if not target_root.is_file():
        legacy_best = rundir.root / "central_best_params.root"
        if legacy_best.is_file():
            target_root = legacy_best
        else:
            print(f"[ERROR] No fit results found in {rundir.root}")
            return 1

    mcmc_target = rundir.mcmc_propagated_root if rundir.mcmc_propagated_root.is_file() else None

    summary = FitSummary(cfg, rundir)
    summary.load_from_root(target_root, mcmc_target)
    if not summary.parameters:
        logs = sorted(rundir.fit_starts_dir.glob("fit_seed_*.log"))
        if logs:
            summary.load_from_log(logs[0], mcmc_file=mcmc_target)
    txt_path, md_path = summary.save_reports()
    summary.print_rich()
    print(f"[OK] Saved reports:")
    print(f"  - Text:     {txt_path}")
    print(f"  - Markdown: {md_path}")
    return 0


def cmd_cross_section(args: argparse.Namespace) -> int:
    """Calculate reflectivity-separated cross section for a fitted resonance."""
    config_path = Path(args.config)
    try:
        cfg = load_config(config_path)
    except Exception as e:
        print(f"[ERROR] Failed to load configuration: {e}")
        return 1

    apply_cli_overrides(cfg, args)

    # Overrides
    if hasattr(args, "resonance") and args.resonance:
        cfg.cross_section.resonance = args.resonance
    if hasattr(args, "luminosity") and args.luminosity is not None:
        cfg.cross_section.luminosity = args.luminosity
    if hasattr(args, "branching_ratio") and args.branching_ratio is not None:
        cfg.cross_section.branching_ratio = args.branching_ratio
    if hasattr(args, "t_min") and args.t_min is not None:
        cfg.cross_section.t_min = args.t_min
    if hasattr(args, "t_max") and args.t_max is not None:
        cfg.cross_section.t_max = args.t_max
    if hasattr(args, "delta_t") and args.delta_t is not None:
        cfg.cross_section.delta_t = args.delta_t

    from .cross_section import (
        calculate_resonance_cross_section,
        format_cross_section_table,
        save_cross_section_reports,
        plot_cross_section_vs_t,
        parse_t_bin_from_string,
        CrossSectionResult,
    )

    mcmc_file = getattr(args, "mcmc_file", None)
    propagate_mcmc = not getattr(args, "no_mcmc", False)

    results: List[CrossSectionResult] = []

    target_runs = args.runs if hasattr(args, "runs") and args.runs else None
    if not target_runs and len(cfg.dataset.get_t_bins()) > 1:
        target_runs = []
        for t_name in cfg.dataset.get_t_bins():
            cfg_t = copy.deepcopy(cfg)
            cfg_t.dataset.t_bin = t_name
            rdir = get_run_directory(cfg_t, getattr(args, "run_dir", None) or getattr(args, "output_dir", None))
            target_runs.append(str(rdir.root))

    if target_runs:
        print(f"\nCalculating cross-section across {len(target_runs)} run directories...")
        for r_dir in target_runs:
            rundir = RunDirectory(r_dir)
            cfg_t = copy.deepcopy(cfg)
            configured_t = cfg.dataset.get_t_bin_bounds(rundir.root.name)
            parsed_t = configured_t or parse_t_bin_from_string(rundir.root.name)
            if parsed_t:
                cfg_t.dataset.t_bin = rundir.root.name
                t_lo_val, t_hi_val = parsed_t
            else:
                t_lo_val, t_hi_val = None, None
            try:
                res = calculate_resonance_cross_section(
                    cfg_t,
                    rundir,
                    resonance_name=cfg.cross_section.resonance,
                    t_min=t_lo_val,
                    t_max=t_hi_val,
                    luminosity=cfg.cross_section.luminosity,
                    branching_ratio=cfg.cross_section.branching_ratio,
                    mcmc_root_file=mcmc_file,
                    propagate_mcmc=propagate_mcmc,
                )
                results.append(res)
                err_str = f"± {res.cs_total_mcmc_err:.4f} (MCMC)" if res.has_mcmc else f"± {res.cs_total_err:.4f} (Minuit)"
                print(f"[{res.t_min:.3f} < -t < {res.t_max:.3f}] dsigma/dt: Total={res.cs_total:.4f} {err_str}, Pos={res.cs_pos:.4f}, Neg={res.cs_neg:.4f} mub/GeV^2")
            except Exception as e:
                print(f"[WARNING] Could not process run dir {r_dir}: {e}")

        if not results:
            print("[ERROR] No cross-section results evaluated.")
            return 1

        first_p = Path(target_runs[0])
        project_plots_dir = first_p.parent / "plots" if (first_p.parent.is_dir() and first_p.name.startswith("t")) else RunDirectory(target_runs[0]).plots_dir
        project_plots_dir.mkdir(parents=True, exist_ok=True)
        use_external = False if getattr(args, "no_external_values", False) else cfg.cross_section.plot_external_values
        ext_file = getattr(args, "external_values_file", None) or cfg.cross_section.external_values_file
        use_theory = False if getattr(args, "no_theoretical_model", False) else cfg.cross_section.plot_theoretical_model
        model_file = getattr(args, "theoretical_model_file", None) or cfg.cross_section.theoretical_model_file
        plot_cross_section_vs_t(
            results,
            project_plots_dir,
            plot_external_values=use_external,
            external_values_file=ext_file,
            plot_theoretical_model=use_theory,
            theoretical_model_file=model_file,
            style=getattr(args, "style", None) or getattr(cfg.plotting, "style", "default"),
        )
        return 0

    run_dir = getattr(args, "run_dir", None) or getattr(args, "output_dir", None)
    rundir = get_run_directory(cfg, run_dir)
    print(f"\nCalculating cross section from run directory: {rundir.root}")

    try:
        res = calculate_resonance_cross_section(
            cfg,
            rundir,
            resonance_name=cfg.cross_section.resonance,
            t_min=cfg.cross_section.t_min,
            t_max=cfg.cross_section.t_max,
            luminosity=cfg.cross_section.luminosity,
            branching_ratio=cfg.cross_section.branching_ratio,
            mcmc_root_file=mcmc_file,
            propagate_mcmc=propagate_mcmc,
        )
    except Exception as e:
        print(f"[ERROR] Failed to calculate cross section: {e}")
        return 1

    print(f"\n{format_cross_section_table(res)}\n")
    txt_p, md_p, json_p = save_cross_section_reports(res, rundir.reports_dir)
    print(f"[OK] Saved reports:")
    print(f"  - Text:     {txt_p}")
    print(f"  - Markdown: {md_p}")
    print(f"  - JSON:     {json_p}")

    use_external = False if getattr(args, "no_external_values", False) else cfg.cross_section.plot_external_values
    ext_file = getattr(args, "external_values_file", None) or cfg.cross_section.external_values_file
    use_theory = False if getattr(args, "no_theoretical_model", False) else cfg.cross_section.plot_theoretical_model
    model_file = getattr(args, "theoretical_model_file", None) or cfg.cross_section.theoretical_model_file
    plot_cross_section_vs_t(
        [res],
        rundir.plots_dir,
        plot_external_values=use_external,
        external_values_file=ext_file,
        plot_theoretical_model=use_theory,
        theoretical_model_file=model_file,
        style=getattr(args, "style", None) or getattr(cfg.plotting, "style", "default"),
    )
    return 0


def cmd_compile(args: argparse.Namespace) -> int:
    """Check, clean, and recompile ACLiC C++ shared libraries."""
    from .compiler import is_aclic_updated, clean_aclic_artifacts, compile_aclic_libraries, ensure_aclic_updated

    if getattr(args, "clean", False):
        removed = clean_aclic_artifacts()
        print(f"[ACLiC] Cleaned {len(removed)} build artifacts.")

    if getattr(args, "check", False):
        up_to_date, reason = is_aclic_updated()
        status = "UP-TO-DATE" if up_to_date else "OUTDATED"
        print(f"[ACLiC] Status: {status} ({reason})")
        return 0 if up_to_date else 1

    force = getattr(args, "force", False) or getattr(args, "clean", False)
    up_to_date, reason = is_aclic_updated()
    if up_to_date and not force:
        print(f"[ACLiC] Status: UP-TO-DATE ({reason})")
        print("[ACLiC] All shared libraries in src/ are already built. Use 'mom2amp compile --force' (or -f) to recompile.")
        return 0

    try:
        compile_kwargs = {"force": force}
        comp_timeout = getattr(args, "timeout", None)
        if comp_timeout is not None:
            compile_kwargs["timeout"] = float(comp_timeout)
        ensure_aclic_updated(**compile_kwargs)
        return 0
    except Exception as e:
        print(f"[ERROR] Compilation failed: {e}")
        return 1


def _add_tbin_argument(p: argparse.ArgumentParser) -> None:
    p.add_argument(
        "--tbin", "-t", "--tbins", "--t-bin",
        dest="tbin",
        nargs="+",
        default=None,
        metavar="TBIN",
        help="Filter t-bin(s) (e.g. 't010020', '0 1', or 'all').",
    )


def _add_run_dir_argument(p: argparse.ArgumentParser, help_text: str = "Run / output directory") -> None:
    p.add_argument(
        "--run-dir", "-d", "--output-dir",
        dest="run_dir",
        type=str,
        default=None,
        metavar="DIR",
        help=help_text,
    )


def main():
    epilog = (
        "Examples:\n"
        "  mom2amp validate configs/a2CS_SPiecewise_DBreitWigner.yaml\n"
        "  mom2amp fit configs/a2CS_SPiecewise_DBreitWigner.yaml --tbin t010020 --n-threads 20\n"
        "  mom2amp fit configs/a2CS_SPiecewise_DBreitWigner.yaml --propagate\n"
        "  mom2amp propagate configs/a2CS_SPiecewise_DBreitWigner.yaml --plot\n"
        "  mom2amp summary configs/a2CS_SPiecewise_DBreitWigner.yaml\n"
        "  mom2amp plot configs/a2CS_SPiecewise_DBreitWigner.yaml --n-lowest-chi2 10 --moments L=2\n"
        "  mom2amp cs configs/a2CS_SPiecewise_DBreitWigner.yaml --tbin all\n"
        "  mom2amp compile --check"
    )
    parser = argparse.ArgumentParser(
        prog="mom2amp",
        description="Moments2Amplitudes - Mass-dependent partial wave analysis framework",
        epilog=epilog,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    subparsers = parser.add_subparsers(
        dest="command",
        title="Commands",
        metavar="COMMAND",
        help="Subcommand to run (use `mom2amp COMMAND --help` for details)",
    )

    # Validate
    p_val = subparsers.add_parser(
        "validate",
        help="Validate a YAML fit configuration",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_val.add_argument("config", help="Path to YAML fit configuration file.")
    val_opts = p_val.add_argument_group("Overrides & Kinematic Selection")
    _add_tbin_argument(val_opts)
    val_opts.add_argument("--n-starts", dest="n_starts", type=int, default=None, metavar="N", help="Number of randomized starts.")
    val_opts.add_argument("--seed-range", dest="seed_range", type=str, default=None, metavar="RANGE", help="Seed range start:end (e.g. 5001:10000 or 5001-10000).")
    val_opts.add_argument("--seed-start", dest="seed_start", type=int, default=None, metavar="N", help="Starting seed (1-based, inclusive).")
    val_opts.add_argument("--seed-end", dest="seed_end", type=int, default=None, metavar="N", help="Ending seed (inclusive).")
    val_opts.add_argument("--skip-existing", dest="skip_existing", action="store_true", default=None, help="Skip seeds that have already completed in the output directory.")
    val_opts.add_argument("--no-skip-existing", dest="skip_existing", action="store_false", help="Force re-running existing seeds.")
    val_opts.add_argument("--timeout", type=int, default=None, metavar="SEC", help="Per-seed ROOT fit timeout in seconds (0 disables timeout).")
    val_opts.add_argument("--mcmc-timeout", dest="mcmc_timeout", type=int, default=None, metavar="SEC", help="Per-worker MCMC propagation timeout in seconds (0 disables timeout).")

    # Fit (with optional --propagate)
    p_fit = subparsers.add_parser(
        "fit",
        help="Run multi-start global minimum fit (optionally followed by MCMC propagation)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_fit.add_argument("config", help="Path to YAML fit configuration file.")
    fit_sel = p_fit.add_argument_group("Kinematic Selection & Output")
    _add_tbin_argument(fit_sel)
    _add_run_dir_argument(fit_sel, help_text="Run / output directory (supports {t_bin}).")

    fit_ms = p_fit.add_argument_group("Multi-Start & Parallel Execution")
    fit_ms.add_argument("--n-starts", dest="n_starts", type=int, default=None, metavar="N", help="Number of randomized starts.")
    fit_ms.add_argument("--seed-range", dest="seed_range", type=str, default=None, metavar="RANGE", help="Seed range start:end (e.g. 5001:10000 or 5001-10000).")
    fit_ms.add_argument("--seed-start", dest="seed_start", type=int, default=None, metavar="N", help="Starting seed (1-based, inclusive).")
    fit_ms.add_argument("--seed-end", dest="seed_end", type=int, default=None, metavar="N", help="Ending seed (inclusive).")
    fit_ms.add_argument("--skip-existing", dest="skip_existing", action="store_true", default=None, help="Skip seeds whose fit results already exist.")
    fit_ms.add_argument("--no-skip-existing", dest="skip_existing", action="store_false", help="Force re-running existing seeds.")
    fit_ms.add_argument("--n-threads", type=int, default=None, metavar="N", help="Parallel worker threads per fit.")
    fit_ms.add_argument("--tbin-workers", type=int, default=None, metavar="N", help="Max concurrent t-bins running in parallel.")
    fit_ms.add_argument("--timeout", type=int, default=None, metavar="SEC", help="Per-seed ROOT fit timeout in seconds (0 disables timeout).")
    fit_ms.add_argument("--backend", choices=("minuit2", "jax"), default=None, help="Optimization backend (overrides YAML 'backend:', default 'minuit2').")
    fit_ms.add_argument("--brufit-moments", dest="brufit_moments", type=str, default=None, metavar="FILE", help="Dumped ConfigureAmpsNoValues(2,2,2) moment formulas for --backend jax.")
    fit_ms.add_argument("--jax-cache", dest="jax_cache", type=str, default=None, metavar="FILE", help="Optional .npz cache path for --backend jax.")
    fit_ms.add_argument("--ref-root", dest="ref_root", type=str, default=None, metavar="FILE", help="Reference JointResults_*.root parameter layout for joint --backend jax.")

    fit_prop = p_fit.add_argument_group("Optional MCMC Propagation (--propagate)")
    fit_prop.add_argument("--propagate", action="store_true", help="Also run MCMC uncertainty propagation after fit convergence.")
    fit_prop.add_argument("--best-params", type=str, default=None, metavar="FILE", help="Path to central best parameters ROOT file.")
    fit_prop.add_argument("--mcmc-tree", type=str, default=None, metavar="FILE", help="Path to MCMC tree file.")
    fit_prop.add_argument("--n-workers", type=int, default=None, metavar="N", help="Number of MCMC workers.")
    fit_prop.add_argument("--target-entries", "--max-entries", dest="target_entries", type=int, default=None, metavar="N", help="Target number of posterior entries to propagate.")
    fit_prop.add_argument("--stride", type=int, default=None, metavar="N", help="MCMC thinning stride override.")
    fit_prop.add_argument("--mcmc-timeout", dest="mcmc_timeout", type=int, default=None, metavar="SEC", help="Per-worker MCMC timeout in seconds (0 disables timeout).")
    fit_prop.add_argument("--output-file", type=str, default=None, metavar="FILE", help="Output merged ROOT file.")

    # Propagate
    p_prop = subparsers.add_parser(
        "propagate",
        help="Run MCMC posterior uncertainty propagation",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_prop.add_argument("config", help="Path to YAML fit configuration file.")
    prop_sel = p_prop.add_argument_group("Inputs, Kinematic Selection & Output")
    _add_tbin_argument(prop_sel)
    _add_run_dir_argument(prop_sel, help_text="Run directory.")
    prop_sel.add_argument("--best-params", type=str, default=None, metavar="FILE", help="Path to central best parameters ROOT file.")
    prop_sel.add_argument("--mcmc-tree", type=str, default=None, metavar="FILE", help="Path to MCMC tree file.")
    prop_sel.add_argument("--output-file", type=str, default=None, metavar="FILE", help="Output merged ROOT file.")

    prop_exec = p_prop.add_argument_group("Sampling & Parallel Execution")
    prop_exec.add_argument("--n-workers", type=int, default=None, metavar="N", help="Number of parallel workers per t-bin.")
    prop_exec.add_argument("--tbin-workers", type=int, default=None, metavar="N", help="Max concurrent t-bins running in parallel.")
    prop_exec.add_argument("--target-entries", "--max-entries", dest="target_entries", type=int, default=None, metavar="N", help="Target number of posterior entries to propagate.")
    prop_exec.add_argument("--stride", type=int, default=None, metavar="N", help="MCMC thinning stride override (default: auto-calculated).")
    prop_exec.add_argument("--timeout", dest="mcmc_timeout", type=int, default=None, metavar="SEC", help="Per-worker MCMC propagation timeout in seconds (0 disables timeout).")
    prop_exec.add_argument("--backend", choices=("minuit2", "jax"), default=None, help="Propagation backend (overrides YAML 'backend:', default 'minuit2').")
    prop_exec.add_argument("--brufit-moments", dest="brufit_moments", type=str, default=None, metavar="FILE", help="Dumped ConfigureAmpsNoValues(2,2,2) moment formulas for --backend jax.")
    prop_exec.add_argument("--jax-cache", dest="jax_cache", type=str, default=None, metavar="FILE", help="Optional .npz cache path for --backend jax.")

    prop_plt = p_prop.add_argument_group("Post-Propagation Plotting")
    prop_plt.add_argument("--plot", dest="draw_plots", action="store_true", help="Automatically draw propagated amplitude plots after completion.")
    prop_plt.add_argument("--style", dest="style", type=str, default=None, metavar="STYLE", help="Plot style (default, LHCb1, LHCb2, ROOT, ATLAS, CMS, ALICE, DUNE).")
    prop_plt.add_argument("--reference-amplitude", dest="reference_amplitude", type=str, default=None, metavar="AMP", help="Reference amplitude for relative phase plotting (e.g. a_2_1, a_2_2).")

    # Plot
    p_plot = subparsers.add_parser(
        "plot",
        help="Generate publication amplitude plots and error bands",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_plot.add_argument("config", help="Path to YAML fit configuration file.")
    plt_sel = p_plot.add_argument_group("Inputs, Kinematic Selection & Output")
    _add_tbin_argument(plt_sel)
    _add_run_dir_argument(plt_sel, help_text="Run directory.")
    plt_sel.add_argument("--unnormalized-moments-file", type=str, default=None, metavar="FILE", help="Path to UnnormalizedMoments_vs_Mass.root.")
    plt_sel.add_argument("--formats", type=str, default="png,pdf", metavar="FMT", help="Image output formats (comma-separated, default: png,pdf).")
    plt_sel.add_argument("--style", dest="style", type=str, default=None, metavar="STYLE", help="Plot style (default, LHCb1, LHCb2, ROOT, ATLAS, CMS, ALICE, DUNE).")
    plt_sel.add_argument("--n-workers", "--tbin-workers", dest="n_workers", type=int, default=None, metavar="N", help="Number of parallel worker processes across t-bins.")

    plt_mode = p_plot.add_argument_group("Plot Selection & Filtering")
    plt_mode.add_argument("--moments", type=str, default=None, metavar="SPEC", help="Moments to plot (e.g. 'all', 'L=2', 'H_0_0_0,H_0_2_0').")
    plt_mode.add_argument("--n-lowest-chi2", type=int, default=None, metavar="N", help="Number of lowest chi2 fit curves to draw (default: from config or 10).")
    plt_mode.add_argument("--only-propagated", dest="only_propagated", action="store_true", help="Only draw plots derived from propagated MCMC results.")
    plt_mode.add_argument("--only-distributions", dest="only_distributions", action="store_true", help="Only draw 1D posterior distributions of propagated parameters and yields.")
    plt_mode.add_argument("--only-amplitudes", dest="only_amplitudes", action="store_true", help="Only draw amplitude curves and posterior density bands.")
    plt_mode.add_argument("--chi2-landscape", dest="chi2_landscape", action="store_true", help="Plot multi-start Chi2 landscapes across all t-bins side-by-side.")
    plt_mode.add_argument("--moments-vs-t", dest="moments_vs_t", action="store_true", help="Plot each moment vs mass across all t-bins side-by-side.")
    plt_mode.add_argument("--moments-vs-t-sharey", dest="moments_vs_t_sharey", action="store_true", help="Share y-axis scale across t-bins in --moments-vs-t plots.")
    plt_mode.add_argument("--amplitudes-vs-t", dest="amplitudes_vs_t", action="store_true", help="Plot partial wave amplitudes vs mass across all t-bins side-by-side.")
    plt_mode.add_argument("--amplitudes-vs-t-sharey", dest="amplitudes_vs_t_sharey", action="store_true", help="Share y-axis scale across t-bins in --amplitudes-vs-t plots.")
    plt_mode.add_argument("--reference-amplitude", dest="reference_amplitude", type=str, default=None, metavar="AMP", help="Reference amplitude for relative phase plotting (e.g. a_2_1, a_2_2).")
    plt_mode.add_argument("--distribution-bins", dest="distribution_bins", type=int, default=None, metavar="N", help="Histogram bins for 1D MCMC posterior plots (default: 50).")
    plt_mode.add_argument("--chi2-bins", dest="chi2_bins", type=int, default=None, metavar="N", help="Histogram bins for multi-start Chi2 landscape plots (default: 60).")

    # Summary
    p_sum = subparsers.add_parser(
        "summary",
        help="Display fit parameter summary and save report tables",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_sum.add_argument("config", help="Path to YAML fit configuration file.")
    _add_run_dir_argument(p_sum, help_text="Run directory.")
    _add_tbin_argument(p_sum)

    # Cross-Section
    p_cs = subparsers.add_parser(
        "cross-section",
        aliases=["cs"],
        help="Calculate reflectivity-separated cross-section for a fitted resonance",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_cs.add_argument("config", help="Path to YAML fit configuration file.")
    cs_phys = p_cs.add_argument_group("Physics & Normalization")
    cs_phys.add_argument("--resonance", type=str, default=None, metavar="RES", help="Target resonance name (default: from config or a2_1320).")
    cs_phys.add_argument("--luminosity", type=float, default=None, metavar="LUMI", help="Integrated luminosity in pb^-1.")
    cs_phys.add_argument("--br", "--branching-ratio", dest="branching_ratio", type=float, default=None, metavar="BR", help="Total branching ratio.")
    cs_phys.add_argument("--t-min", type=float, default=None, metavar="T", help="Minimum -t (GeV^2).")
    cs_phys.add_argument("--t-max", type=float, default=None, metavar="T", help="Maximum -t (GeV^2).")
    cs_phys.add_argument("--delta-t", type=float, default=None, metavar="DT", help="Bin width delta t (GeV^2).")

    cs_in = p_cs.add_argument_group("Inputs, Selection & Uncertainty")
    _add_tbin_argument(cs_in)
    _add_run_dir_argument(cs_in, help_text="Run directory.")
    cs_in.add_argument("--runs", nargs="*", default=None, metavar="DIR", help="Multiple run directories to evaluate across t-bins.")
    cs_in.add_argument("--mcmc-file", type=str, default=None, metavar="FILE", help="Path to MCMC propagated ROOT file for posterior uncertainty.")
    cs_in.add_argument("--no-mcmc", action="store_true", help="Disable MCMC uncertainty propagation even if MCMC file is found.")

    cs_plt = p_cs.add_argument_group("Comparison Overlays & Styling")
    cs_plt.add_argument("--theoretical-model", "--theory-band", dest="theoretical_model_file", type=str, default=None, metavar="FILE", help="Path to theoretical model prediction file.")
    cs_plt.add_argument("--no-theoretical-model", action="store_true", help="Disable overlay of theoretical model band.")
    cs_plt.add_argument("--external-values", dest="external_values_file", type=str, default=None, metavar="FILE", help="Path to external published cross-section values file.")
    cs_plt.add_argument("--no-external-values", "--no-phase1", dest="no_external_values", action="store_true", help="Disable overlay of external published values.")
    cs_plt.add_argument("--style", dest="style", type=str, default=None, metavar="STYLE", help="Plot style (default, LHCb1, LHCb2, ROOT, ATLAS, CMS, ALICE, DUNE).")

    # Compile
    p_comp = subparsers.add_parser(
        "compile",
        help="Check, clean, and recompile ACLiC C++ shared libraries",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_comp.add_argument("--clean", action="store_true", help="Clean stale ACLiC build artifacts before compiling.")
    p_comp.add_argument("--force", "-f", action="store_true", help="Force unconditional recompilation.")
    p_comp.add_argument("--check", action="store_true", help="Only check if libraries are up-to-date without compiling.")
    p_comp.add_argument("--timeout", type=float, default=None, metavar="SEC", help="Compilation/lock timeout in seconds (default: 300).")

    args = parser.parse_args()
    if not args.command:
        parser.print_help()
        sys.exit(0)

    if args.command == "compile":
        sys.exit(cmd_compile(args))
    elif args.command == "validate":
        sys.exit(cmd_validate(args))
    elif args.command == "fit":
        sys.exit(cmd_fit(args))
    elif args.command == "propagate":
        sys.exit(cmd_propagate(args))
    elif args.command == "plot":
        sys.exit(cmd_plot(args))
    elif args.command == "summary":
        sys.exit(cmd_summary(args))
    elif args.command in ("cross-section", "cs"):
        sys.exit(cmd_cross_section(args))
    else:
        parser.print_help()
        sys.exit(1)


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        sys.exit(130)

