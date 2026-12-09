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
from .environment import get_default_max_workers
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


def cmd_validate(args: argparse.Namespace) -> int:
    """Validate a YAML configuration file."""
    config_path = Path(args.config)
    print(f"\nValidating configuration: {config_path}")
    try:
        cfg = load_config(config_path)
    except Exception as e:
        print(f"[ERROR] Failed to load configuration: {e}")
        return 1

    apply_cli_overrides(cfg, args)

    errors = validate_config(cfg)
    if errors:
        print("\n[VALIDATION FAILED] Found issues:")
        for err in errors:
            print(f"  - {err}")
        return 1

    print("\n[OK] Configuration is valid!")
    print(f"  Project:        {cfg.project.name}")
    print(f"  Moments Dir:    {cfg.dataset.moments_dir}")
    tbins = cfg.dataset.get_t_bins()
    if len(tbins) > 1:
        print(f"  t-Bins ({len(tbins)}):     {', '.join(tbins)}")
        for t in tbins:
            print(f"    * {t}: {cfg.dataset.get_moments_dir(t)}")
    elif len(tbins) == 1:
        print(f"  t-bin:          {tbins[0]} (resolved dir: {cfg.dataset.get_moments_dir()})")
    print(f"  Mass Bins:      {len(cfg.get_mass_bins())} bins ({cfg.get_mass_bins()[0]:.3f} to {cfg.get_mass_bins()[-1]:.3f} GeV)")
    print(f"  Use Covariance: {cfg.dataset.use_covariance}")
    print(f"  Chi2 Included L:{cfg.chi2.included_L}")
    print(f"  Waves Defined:  {len(cfg.waves)}")
    for w in cfg.waves:
        res_names = [r.name for r in w.resonances] if w.resonances else "none"
        print(f"    * L={w.l} ({w.name}): type={w.type.value}, model={w.model.value}, resonances={res_names}")
    threads_display = (
        cfg.multi_start.n_threads
        if cfg.multi_start.n_threads is not None
        else get_default_max_workers()
    )
    seeds = cfg.multi_start.get_seeds()
    s_start, s_end = cfg.multi_start.get_seed_range()
    skip_str = ", skip_existing=True" if cfg.multi_start.skip_existing else ""
    print(f"  Multi-start:    {len(seeds)} trials (seeds {s_start}..{s_end}{skip_str}) on {threads_display} threads")
    print(f"  MCMC Prop:      enabled={cfg.mcmc_propagation.enabled} ({cfg.mcmc_propagation.target_entries} entries on {cfg.mcmc_propagation.n_workers} workers)")
    brufit_disp = (
        (cfg.environment.brufit_dir if cfg.environment and cfg.environment.brufit_dir else None)
        or os.environ.get("BRUFIT", "not set (using system default)")
    )
    print(f"  BruFit Path:    {brufit_disp}")
    return 0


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

    res = run_multi_start_tbins(
        cfg,
        tbins=tbins,
        n_starts=getattr(args, "n_starts", None) or getattr(args, "trials", None),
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

    if getattr(args, "moments_vs_t", False):
        run_dir = getattr(args, "run_dir", None) or getattr(args, "output_dir", None)
        res_plots = plot_moments_across_tbins(
            cfg,
            tbins=tbins,
            run_dir=run_dir,
            formats=formats,
            style=getattr(args, "style", None),
            sharey=getattr(args, "moments_vs_t_sharey", False),
        )
        print(f"[SUCCESS] Generated {len(res_plots)} multi-t-bin moment comparison plot files.")
        return 0 if res_plots else 1

    if getattr(args, "amplitudes_vs_t", False):
        run_dir = getattr(args, "run_dir", None) or getattr(args, "output_dir", None)
        res_plots = plot_amplitudes_across_tbins(
            cfg,
            tbins=tbins,
            run_dir=run_dir,
            formats=formats,
            style=getattr(args, "style", None),
            sharey=getattr(args, "amplitudes_vs_t_sharey", False),
        )
        print(f"[SUCCESS] Generated {len(res_plots)} multi-t-bin amplitude comparison plot files.")
        return 0 if res_plots else 1

    if getattr(args, "chi2_landscape", False) or getattr(args, "multistart_landscape", False):
        run_dir = getattr(args, "run_dir", None) or getattr(args, "output_dir", None)
        res_plots = generate_multistart_landscape_all_tbins_plot(
            cfg,
            tbins=tbins,
            run_dir=run_dir,
            formats=formats,
            style=getattr(args, "style", None),
            bins=getattr(args, "chi2_bins", None),
        )
        if res_plots:
            print(f"[SUCCESS] Generated multi-start Chi2 landscape plot across {len(tbins)} t-bins: {res_plots[0]}")
            return 0
        else:
            parent_out = Path(run_dir) if run_dir else Path(cfg.multi_start.output_dir if cfg.multi_start.output_dir else "runs")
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
            run_dir=getattr(args, "run_dir", None) or getattr(args, "output_dir", None),
            formats=formats,
            max_workers=max_workers,
            only_propagated=only_prop,
            only_distributions=only_dist,
            only_amplitudes=only_amp,
        )

        # Automatically generate multi-start Chi2 landscape across all t-bins if starts exist and not filtered
        if not (only_prop or only_dist or only_amp):
            run_dir = getattr(args, "run_dir", None) or getattr(args, "output_dir", None)
            res_plots = generate_multistart_landscape_all_tbins_plot(
                cfg,
                tbins=tbins,
                run_dir=run_dir,
                formats=formats,
                style=getattr(args, "style", None),
                bins=getattr(args, "chi2_bins", None),
            )
            if res_plots:
                print(f"[OK] Saved multi-start Chi2 landscape across all {len(tbins)} t-bins to: {res_plots[0]}")

        return 0 if (res.get("success", False) or res.get("total_plots", 0) > 0) else 1

    run_dir = getattr(args, "run_dir", None) or getattr(args, "output_dir", None)
    rundir = get_run_directory(cfg, run_dir)
    print(f"\nGenerating plots from run directory: {rundir.root}")
    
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

    tbins = cfg.dataset.get_t_bins()
    if len(tbins) > 1 and not (getattr(args, "tbin", None) or getattr(args, "t_bin", None)):
        print(f"\nGenerating fit summaries across {len(tbins)} t-bins...")
        for t_name in tbins:
            cfg_t = copy.deepcopy(cfg)
            cfg_t.dataset.t_bin = t_name
            rundir = get_run_directory(cfg_t, getattr(args, "run_dir", None) or getattr(args, "output_dir", None))
            print(f"\n=======================================================")
            print(f" Fit Summary: t-bin [{t_name}] ({rundir.root})")
            print(f"=======================================================")
            target_root = rundir.nominal_best_root
            if not target_root.is_file():
                legacy_best = rundir.root / "central_best_params.root"
                if legacy_best.is_file():
                    target_root = legacy_best
                else:
                    print(f"[WARNING] No fit results found in {rundir.root}. Skipping.")
                    continue
            mcmc_target = rundir.mcmc_propagated_root if rundir.mcmc_propagated_root.is_file() else None
            summary = FitSummary(cfg_t, rundir)
            summary.load_from_root(target_root, mcmc_target)
            if not summary.parameters:
                logs = sorted(rundir.fit_starts_dir.glob("fit_seed_*.log"))
                if logs:
                    summary.load_from_log(logs[0], mcmc_file=mcmc_target)
            txt_path, md_path = summary.save_reports()
            print(f"\n{summary.generate_ascii_table()}\n")
        return 0

    run_dir = getattr(args, "run_dir", None) or getattr(args, "output_dir", None)
    rundir = get_run_directory(cfg, run_dir)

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
    print(f"\n{summary.generate_ascii_table()}\n")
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
        plot_cross_section_vs_t(
            results,
            project_plots_dir,
            phase1_comparison=not getattr(args, "no_phase1", False),
            theory_band_file=getattr(args, "theory_band", None),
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

    plot_cross_section_vs_t(
        [res],
        rundir.plots_dir,
        phase1_comparison=not getattr(args, "no_phase1", False),
        theory_band_file=getattr(args, "theory_band", None),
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
        print("[ACLiC] All shared libraries in src/ are already built. Use 'pixi run mom2amp compile --force' (or -f) to recompile.")
        return 0

    try:
        ensure_aclic_updated(force=force)
        return 0
    except Exception as e:
        print(f"[ERROR] Compilation failed: {e}")
        return 1


def cmd_setup(args: argparse.Namespace) -> int:
    """Guided setup for ROOT 6.36, BruFit, Moments (`py39`), `.deps/` symlinks, and `.env`."""
    from .installer import SetupOptions, run_setup

    cuda_opt: Optional[bool] = None
    if getattr(args, "cuda", False):
        cuda_opt = True
    elif getattr(args, "no_cuda", False):
        cuda_opt = False

    opts = SetupOptions(
        root_dir=getattr(args, "root_dir", None),
        brufit_dir=getattr(args, "brufit_dir", None),
        moments_dir=getattr(args, "moments_dir", None),
        root_tag=getattr(args, "root_tag", None),
        brufit_repo=getattr(args, "brufit_repo", None) or "https://github.com/dglazier/brufit.git",
        brufit_branch=getattr(args, "brufit_branch", None) or "master",
        moments_repo=getattr(args, "moments_repo", None) or "https://github.com/bgrube/Moments.git",
        moments_branch=getattr(args, "moments_branch", None) or "main",
        simd=getattr(args, "simd", "avx2"),
        cuda=cuda_opt,
        build_missing=getattr(args, "build_missing", False),
        skip_compile=getattr(args, "skip_compile", False),
        skip_doctor=getattr(args, "skip_doctor", False),
        jobs=getattr(args, "jobs", None),
        yes=getattr(args, "yes", False),
    )
    return run_setup(opts)


def cmd_doctor(args: argparse.Namespace) -> int:
    """Validate local ROOT 6.36, BruFit, ACLiC, Pixi `py39`, and `Moments` readiness."""
    from .installer import run_doctor

    return run_doctor()


def main():
    parser = argparse.ArgumentParser(
        prog="mom2amp",
        description="Moments2Amplitudes - Mass-dependent partial wave analysis framework",
    )
    subparsers = parser.add_subparsers(dest="command", help="Command to run")

def _add_tbin_argument(p: argparse.ArgumentParser) -> None:
    p.add_argument(
        "--tbin", "-t", "--tbins", "--t-bin",
        dest="tbin",
        nargs="+",
        default=None,
        help="Filter t-bin(s) (e.g. 't010020', '0 1', or 'all')",
    )


def _add_run_dir_argument(p: argparse.ArgumentParser, help_text: str = "Run / output directory") -> None:
    p.add_argument(
        "--run-dir", "-d", "--output-dir",
        dest="run_dir",
        type=str,
        default=None,
        help=help_text,
    )


def main():
    parser = argparse.ArgumentParser(
        prog="mom2amp",
        description="Moments2Amplitudes - Mass-dependent partial wave analysis framework",
    )
    subparsers = parser.add_subparsers(dest="command", help="Command to run")

    # Validate
    p_val = subparsers.add_parser("validate", help="Validate a YAML fit configuration")
    p_val.add_argument("config", help="Path to config.yaml")
    p_val.add_argument("--n-starts", dest="n_starts", type=int, default=None, help="Number of randomized starts")
    p_val.add_argument("--seed-range", dest="seed_range", type=str, default=None, help="Seed range start:end (e.g. 5001:10000 or 5001-10000)")
    p_val.add_argument("--seed-start", dest="seed_start", type=int, default=None, help="Starting seed (1-based, inclusive)")
    p_val.add_argument("--seed-end", dest="seed_end", type=int, default=None, help="Ending seed (inclusive)")
    p_val.add_argument("--skip-existing", dest="skip_existing", action="store_true", default=None, help="Skip seeds that have already completed in the output directory")
    p_val.add_argument("--no-skip-existing", dest="skip_existing", action="store_false", help="Force re-running existing seeds")
    _add_tbin_argument(p_val)

    # Fit (with optional --propagate)
    p_fit = subparsers.add_parser("fit", help="Run multi-start global minimum fit (optionally followed by MCMC propagation)")
    p_fit.add_argument("config", help="Path to config.yaml")
    p_fit.add_argument("--n-starts", dest="n_starts", type=int, default=None, help="Number of randomized starts")
    p_fit.add_argument("--seed-range", dest="seed_range", type=str, default=None, help="Seed range start:end (e.g. 5001:10000 or 5001-10000)")
    p_fit.add_argument("--seed-start", dest="seed_start", type=int, default=None, help="Starting seed (1-based, inclusive)")
    p_fit.add_argument("--seed-end", dest="seed_end", type=int, default=None, help="Ending seed (inclusive)")
    p_fit.add_argument("--skip-existing", dest="skip_existing", action="store_true", default=None, help="Skip seeds whose fit results already exist")
    p_fit.add_argument("--no-skip-existing", dest="skip_existing", action="store_false", help="Force re-running existing seeds")
    p_fit.add_argument("--n-threads", type=int, default=None, help="Parallel worker threads per fit")
    p_fit.add_argument("--tbin-workers", type=int, default=None, help="Max concurrent t-bins running in parallel")
    _add_run_dir_argument(p_fit, help_text="Run / output directory (supports {t_bin})")
    _add_tbin_argument(p_fit)
    p_fit.add_argument("--propagate", action="store_true", help="Also run MCMC uncertainty propagation after fit convergence")
    p_fit.add_argument("--best-params", type=str, default=None, help="Path to central best parameters ROOT file (with --propagate)")
    p_fit.add_argument("--mcmc-tree", type=str, default=None, help="Path to MCMC tree file (with --propagate)")
    p_fit.add_argument("--n-workers", type=int, default=None, help="Number of MCMC workers (with --propagate)")
    p_fit.add_argument("--target-entries", "--max-entries", dest="target_entries", type=int, default=None, help="Target number of posterior entries to propagate (with --propagate)")
    p_fit.add_argument("--stride", type=int, default=None, help="MCMC thinning stride override (with --propagate)")
    p_fit.add_argument("--output-file", type=str, default=None, help="Output merged ROOT file (with --propagate)")

    # Propagate
    p_prop = subparsers.add_parser("propagate", help="Run MCMC posterior uncertainty propagation")
    p_prop.add_argument("config", help="Path to config.yaml")
    p_prop.add_argument("--best-params", type=str, default=None, help="Path to central best parameters ROOT file")
    p_prop.add_argument("--mcmc-tree", type=str, default=None, help="Path to MCMC tree file")
    p_prop.add_argument("--n-workers", type=int, default=None, help="Number of parallel workers per t-bin")
    p_prop.add_argument("--tbin-workers", type=int, default=None, help="Max concurrent t-bins running in parallel")
    p_prop.add_argument("--target-entries", "--max-entries", dest="target_entries", type=int, default=None, help="Target number of posterior entries to propagate")
    p_prop.add_argument("--stride", type=int, default=None, help="MCMC thinning stride override (default: automatically calculated to span chain for target_entries)")
    p_prop.add_argument("--output-file", type=str, default=None, help="Output merged ROOT file")
    _add_run_dir_argument(p_prop, help_text="Run directory")
    _add_tbin_argument(p_prop)
    p_prop.add_argument("--plot", dest="draw_plots", action="store_true", help="Automatically draw propagated amplitude distributions and credible bands after propagation completes")
    p_prop.add_argument("--style", dest="style", type=str, default=None, help="Plot style for --plot (default: from config or 'default'; options: default, LHCb1, LHCb2, ROOT, ATLAS, CMS, ALICE, DUNE)")
    p_prop.add_argument("--reference-amplitude", dest="reference_amplitude", type=str, default=None, help="Reference / anchor amplitude name for relative phase plotting (e.g. 'a_2_1', 'a_2_2', 'a_0_0')")

    # Plot
    p_plot = subparsers.add_parser("plot", help="Generate publication amplitude plots and error bands")
    p_plot.add_argument("config", help="Path to config.yaml")
    _add_run_dir_argument(p_plot, help_text="Run directory")
    p_plot.add_argument("--formats", type=str, default="png,pdf", help="Image output formats (comma-separated, default: png,pdf)")
    p_plot.add_argument("--style", dest="style", type=str, default=None, help="Plot style (default: from config or 'default'; options: default, LHCb1, LHCb2, ROOT, ATLAS, CMS, ALICE, DUNE)")
    p_plot.add_argument("--n-lowest-chi2", type=int, default=None, help="Number of lowest chi2 fit curves to draw (default: from config or 10)")
    p_plot.add_argument("--unnormalized-moments-file", type=str, default=None, help="Path to UnnormalizedMoments_vs_Mass.root")
    p_plot.add_argument("--moments", type=str, default=None, help="Moments to plot (e.g. 'all', 'L=2', 'H_0_0_0,H_0_2_0')")
    _add_tbin_argument(p_plot)
    p_plot.add_argument("--n-workers", "--tbin-workers", dest="n_workers", type=int, default=None, help="Number of parallel worker processes across t-bins")
    p_plot.add_argument("--only-propagated", dest="only_propagated", action="store_true", help="Only draw plots derived from propagated MCMC results (credible bands, individual amplitudes, and posterior distributions)")
    p_plot.add_argument("--only-distributions", dest="only_distributions", action="store_true", help="Only draw 1D posterior distributions of propagated MCMC parameters and yields")
    p_plot.add_argument("--only-amplitudes", dest="only_amplitudes", action="store_true", help="Only draw amplitude curves and credible bands (individual amplitudes and wave overviews)")
    p_plot.add_argument("--chi2-landscape", dest="chi2_landscape", action="store_true", help="Plot combined multi-start Chi2 distribution landscapes across all t-bins side-by-side in one row")
    p_plot.add_argument("--moments-vs-t", dest="moments_vs_t", action="store_true", help="Plot each moment vs mass across all t-bins as a side-by-side plot (N_tbins x 1) to inspect evolution with -t")
    p_plot.add_argument("--moments-vs-t-sharey", dest="moments_vs_t_sharey", action="store_true", help="Share y-axis scale across all t-bins in moments-vs-t plots")
    p_plot.add_argument("--amplitudes-vs-t", dest="amplitudes_vs_t", action="store_true", help="Plot each partial wave amplitude and total intensity vs mass across all t-bins as a side-by-side plot (1 x N_tbins) to inspect evolution with -t")
    p_plot.add_argument("--amplitudes-vs-t-sharey", dest="amplitudes_vs_t_sharey", action="store_true", help="Share y-axis scale across all t-bins in amplitudes-vs-t plots")
    p_plot.add_argument("--reference-amplitude", dest="reference_amplitude", type=str, default=None, help="Reference / anchor amplitude name for relative phase plotting (e.g. 'a_2_1', 'a_2_2', 'a_0_0')")
    p_plot.add_argument("--distribution-bins", dest="distribution_bins", type=int, default=None, help="Number of histogram bins for 1D MCMC parameter and yield posterior distribution plots (default: 50)")
    p_plot.add_argument("--chi2-bins", dest="chi2_bins", type=int, default=None, help="Number of histogram bins for multi-start Chi2 landscape plots (default: 60)")

    # Summary
    p_sum = subparsers.add_parser("summary", help="Display fit parameter summary and save report tables")
    p_sum.add_argument("config", help="Path to config.yaml")
    _add_run_dir_argument(p_sum, help_text="Run directory")
    _add_tbin_argument(p_sum)

    # Cross-Section
    p_cs = subparsers.add_parser("cross-section", aliases=["cs"], help="Calculate reflectivity-separated cross-section for a fitted resonance")
    p_cs.add_argument("config", help="Path to config.yaml")
    p_cs.add_argument("--resonance", type=str, default=None, help="Target resonance name (default: from config or a2_1320)")
    p_cs.add_argument("--luminosity", type=float, default=None, help="Integrated luminosity in pb^-1")
    p_cs.add_argument("--br", "--branching-ratio", dest="branching_ratio", type=float, default=None, help="Total branching ratio")
    p_cs.add_argument("--t-min", type=float, default=None, help="Minimum -t (GeV^2)")
    p_cs.add_argument("--t-max", type=float, default=None, help="Maximum -t (GeV^2)")
    p_cs.add_argument("--delta-t", type=float, default=None, help="Bin width delta t (GeV^2)")
    _add_run_dir_argument(p_cs, help_text="Run directory")
    p_cs.add_argument("--runs", nargs="*", default=None, help="Multiple run directories to calculate cross section across t-bins")
    p_cs.add_argument("--theory-band", type=str, default=None, help="Path to theory prediction band file")
    p_cs.add_argument("--no-phase1", action="store_true", help="Disable overlay of published Phase-1 values")
    p_cs.add_argument("--mcmc-file", type=str, default=None, help="Path to MCMC propagated ROOT file for posterior statistical uncertainty")
    p_cs.add_argument("--no-mcmc", action="store_true", help="Disable MCMC uncertainty propagation even if MCMC file is found")
    _add_tbin_argument(p_cs)
    p_cs.add_argument("--style", dest="style", type=str, default=None, help="Plot style for cross section (default: from config or 'default'; options: default, LHCb1, LHCb2, ROOT, ATLAS, CMS, ALICE, DUNE)")

    # Compile
    p_comp = subparsers.add_parser("compile", help="Check, clean, and recompile ACLiC C++ shared libraries")
    p_comp.add_argument("--clean", action="store_true", help="Clean stale ACLiC build artifacts before compiling")
    p_comp.add_argument("--force", "-f", action="store_true", help="Force unconditional recompilation")
    p_comp.add_argument("--check", action="store_true", help="Only check if libraries are up-to-date without compiling")

    # Setup
    p_setup = subparsers.add_parser("setup", help="Guided installer for ROOT 6.36, BruFit, Moments (`py39`), `.deps/` softlinks, and `.env`")
    p_setup.add_argument("--root-dir", type=str, default=None, help="Existing ROOT 6.36+ installation directory to softlink")
    p_setup.add_argument("--brufit-dir", type=str, default=None, help="Existing BruFit directory to softlink")
    p_setup.add_argument("--moments-dir", type=str, default=None, help="Existing Moments directory to softlink")
    p_setup.add_argument("--root-tag", type=str, default=None, help="Explicit ROOT 6.36 git tag/branch (default: latest stable v6-36-XX)")
    p_setup.add_argument("--brufit-repo", type=str, default="https://github.com/dglazier/brufit.git", help="BruFit git repository URL")
    p_setup.add_argument("--brufit-branch", type=str, default="master", help="BruFit git branch (default: master)")
    p_setup.add_argument("--moments-repo", type=str, default="https://github.com/bgrube/Moments.git", help="Moments git repository URL")
    p_setup.add_argument("--moments-branch", type=str, default="main", help="Moments git branch (default: main)")
    p_setup.add_argument("--simd", choices=["avx2", "native", "none"], default="avx2", help="SIMD compiler flag for ROOT 6.36 & BruFit builds (default: avx2)")
    p_setup.add_argument("--cuda", action="store_true", help="Enable -Dcuda=ON when building ROOT 6.36 from source")
    p_setup.add_argument("--no-cuda", action="store_true", help="Disable CUDA when building ROOT 6.36 from source")
    p_setup.add_argument("--build-missing", action="store_true", help="Automatically build/clone missing components without prompting")
    p_setup.add_argument("--skip-compile", action="store_true", help="Skip ACLiC C++ compilation at the end of setup")
    p_setup.add_argument("--skip-doctor", action="store_true", help="Skip final `mom2amp doctor` check")
    p_setup.add_argument("--jobs", "-j", type=int, default=None, help="Parallel build jobs for ROOT/BruFit compilation")
    p_setup.add_argument("--yes", "-y", action="store_true", help="Non-interactive mode using auto-detected paths or defaults")

    # Doctor
    subparsers.add_parser("doctor", help="Check Python, ROOT 6.36, BruFit, ACLiC, Pixi py39, and Moments readiness")

    args = parser.parse_args()
    if not args.command:
        parser.print_help()
        sys.exit(0)

    if args.command == "compile":
        sys.exit(cmd_compile(args))
    elif args.command == "setup":
        sys.exit(cmd_setup(args))
    elif args.command == "doctor":
        sys.exit(cmd_doctor(args))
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
    main()

