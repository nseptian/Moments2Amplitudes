"""
MomentFit runner and CLI entry point for Moments analysis workflow.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import List, Optional, Tuple, Union

from .config import (
    MomentFitConfig,
    PipelineConfig,
    load_momentfit_config,
    load_pipeline_config,
    validate_momentfit_config,
    validate_pipeline_config,
)
from common.environment import get_root_binary, get_root_subprocess_env


def find_script(script_path: Optional[str], default_rel_path: str, repo_root: Path) -> Optional[str]:
    """Find executable script path by config or relative repository path."""
    if script_path and os.path.isfile(script_path):
        return script_path
    local_path = repo_root / default_rel_path
    if local_path.is_file():
        return str(local_path)
    return None


def _resolve_monitor_targets(
    cfg: Optional[MomentFitConfig],
    run_dir: Optional[str],
    max_l_filter: Optional[List[int]],
) -> List[tuple[Optional[int], str]]:
    """Resolve (max_l, run_dir) targets for monitoring or acceptance calculation."""
    target_entries: List[tuple[Optional[int], str]] = []
    if run_dir:
        explicit_l = max_l_filter[0] if max_l_filter and len(max_l_filter) == 1 else None
        if explicit_l is None:
            m_l = re.search(r"Lmax(\d+)", run_dir)
            explicit_l = int(m_l.group(1)) if m_l else None
        target_entries.append((explicit_l, run_dir))
    elif cfg:
        max_ls = max_l_filter if max_l_filter is not None else cfg.analysis.max_l
        m_min = cfg.analysis.mass_binning.min
        m_max = cfg.analysis.mass_binning.max
        for l in max_ls:
            target_entries.append((l, cfg.moment_fit.get_run_dir(l, m_min, m_max)))
    return target_entries


def _build_monitor_env_and_base_cmd(
    script_path: str,
    rdir: str,
    l_val: Optional[int],
    cfg: Optional[MomentFitConfig],
    tbins_filter: Optional[List[str]],
    root_filename: Optional[str],
    data_dir: Optional[str],
    skip_acceptance: bool,
    force_acceptance: bool,
) -> tuple[List[str], dict, Optional[str]]:
    """Construct common MonitorMomentFit.py command args, environment, and root.sh path."""
    from .moment_fit import apply_subsystem_env

    env = os.environ.copy()
    if cfg and getattr(cfg.environment, "brufit_dir", None) and "BRUFIT" not in env:
        env["BRUFIT"] = cfg.environment.brufit_dir
    apply_subsystem_env(env, cfg)

    root_sh = getattr(cfg.environment, "root_sh", None) if cfg else None
    need_source_root = root_sh if (root_sh and os.path.isfile(root_sh) and not env.get("ROOTSYS")) else None

    cmd = [sys.executable, script_path, "--run-dir", rdir]
    if tbins_filter:
        cmd.extend(["--tbin", tbins_filter[0] if len(tbins_filter) == 1 else " ".join(tbins_filter)])
    elif cfg and getattr(cfg.analysis, "tbins", None):
        cmd.extend(["--tbin", cfg.analysis.tbins[0] if len(cfg.analysis.tbins) == 1 else " ".join(cfg.analysis.tbins)])
    else:
        cmd.extend(["--tbin", "all"])
    if cfg is not None:
        cmd.extend([
            "--m-min", str(cfg.analysis.mass_binning.min),
            "--m-max", str(cfg.analysis.mass_binning.max),
            "--n-bins", str(cfg.analysis.mass_binning.n_bins),
        ])
    if l_val is not None:
        cmd.extend(["--max-l", str(l_val)])
    if cfg is not None:
        cmd.extend([
            "--m-min", str(cfg.analysis.mass_binning.min),
            "--m-max", str(cfg.analysis.mass_binning.max),
            "--n-bins", str(cfg.analysis.mass_binning.n_bins),
        ])
    if root_filename:
        cmd.extend(["--root-filename", root_filename])
    effective_data_dir = data_dir or (cfg.moment_fit.data.base_dir if cfg is not None else None)
    if effective_data_dir:
        cmd.extend(["--data-dir", str(effective_data_dir)])
    if skip_acceptance or (cfg is not None and getattr(cfg.moment_fit, "skip_acceptance", False)):
        cmd.append("--skip-acceptance")
    if force_acceptance or (cfg is not None and getattr(cfg.moment_fit, "force_acceptance", False)):
        cmd.append("--force-acceptance")
    return cmd, env, need_source_root


def run_monitor(
    cfg: Optional[MomentFitConfig] = None,
    run_dir: Optional[str] = None,
    tbins_filter: Optional[List[str]] = None,
    max_l_filter: Optional[List[int]] = None,
    watch: bool = False,
    interval: float = 10.0,
    progress_only: bool = False,
    cancel: bool = False,
    force: bool = False,
    plot: bool = False,
    skip_trace: bool = False,
    skip_posterior: bool = False,
    skip_moments: bool = False,
    downsample_trace: Optional[int] = None,
    replot_from_root: bool = False,
    ess_threshold: Optional[float] = None,
    ess_metric: Optional[str] = None,
    root_filename: Optional[str] = None,
    data_dir: Optional[str] = None,
    calculate_acceptance: Union[bool, str, None] = None,
    skip_acceptance: bool = False,
    force_acceptance: bool = False,
    dry_run: bool = False,
) -> bool:
    """
    Launches MonitorMomentFit.py across target run directories.
    """
    repo_root = Path(__file__).resolve().parent.parent.parent.parent
    configured_script = getattr(cfg.moment_fit, "monitor_script", None) if cfg else None
    script_path = find_script(configured_script, "macros/MonitorMomentFit.py", repo_root)
    if not script_path:
        print("❌ Error: MonitorMomentFit.py script not found.")
        return False

    target_entries = _resolve_monitor_targets(cfg=cfg, run_dir=run_dir, max_l_filter=max_l_filter)
    if not target_entries:
        print("❌ Error: Either a configuration file or --run-dir is required to monitor.")
        return False

    effective_acc_macro = (
        calculate_acceptance
        if isinstance(calculate_acceptance, str)
        else (getattr(cfg.moment_fit, "calculate_acceptance", None) if cfg is not None else None)
    )

    all_ok = True
    for l_val, rdir in target_entries:
        cmd, env, need_source_root = _build_monitor_env_and_base_cmd(
            script_path=script_path,
            rdir=rdir,
            l_val=l_val,
            cfg=cfg,
            tbins_filter=tbins_filter,
            root_filename=root_filename,
            data_dir=data_dir,
            skip_acceptance=skip_acceptance,
            force_acceptance=force_acceptance,
        )
        if effective_acc_macro:
            env["MOM2AMP_CALCULATE_ACCEPTANCE"] = str(effective_acc_macro)
        if cfg is not None:
            cmd.extend(["--burn-in", str(cfg.moment_fit.mcmc.burnin)])
        if watch:
            cmd.append("--watch")
            cmd.extend(["--interval", str(interval)])
        if progress_only:
            cmd.append("--progress-only")
        if cancel:
            cmd.append("--cancel")
        if force:
            cmd.append("--force")
        if plot:
            cmd.append("--plot")
        if skip_trace:
            cmd.append("--skip-trace")
        if skip_posterior:
            cmd.append("--skip-posterior")
        if skip_moments:
            cmd.append("--skip-moments")
        if downsample_trace is not None:
            cmd.extend(["--downsample-trace", str(downsample_trace)])
        if replot_from_root:
            cmd.append("--replot-from-root")
        if ess_threshold is not None:
            cmd.extend(["--ess-threshold", str(ess_threshold)])
        elif cfg and hasattr(cfg.moment_fit, "diagnostics"):
            cmd.extend(["--ess-threshold", str(cfg.moment_fit.diagnostics.ess_threshold)])
        if ess_metric:
            cmd.extend(["--ess-metric", str(ess_metric)])
        elif cfg and hasattr(cfg.moment_fit, "diagnostics"):
            cmd.extend(["--ess-metric", str(cfg.moment_fit.diagnostics.ess_metric)])

        print(f"\n[MONITOR] Launching MonitorMomentFit for run directory:\n  {rdir}")
        if dry_run:
            print(f"  [DRY-RUN] Command: {' '.join(cmd)}")
            continue

        exec_cmd = cmd
        if need_source_root:
            exec_cmd = ["bash", "-c", f"source {shlex.quote(need_source_root)} && exec \"$@\"", "_", *cmd]

        try:
            ret = subprocess.run(exec_cmd, env=env)
            if ret.returncode != 0:
                all_ok = False
        except KeyboardInterrupt:
            print("\n[INFO] Monitoring stopped by user.")
            return True

    return all_ok


def run_calculate_acceptance(
    cfg: Optional[MomentFitConfig] = None,
    run_dir: Optional[str] = None,
    tbins_filter: Optional[List[str]] = None,
    max_l_filter: Optional[List[int]] = None,
    calculate_acceptance: Union[bool, str, None] = None,
    skip_acceptance: bool = False,
    force_acceptance: bool = False,
    root_filename: Optional[str] = None,
    data_dir: Optional[str] = None,
    dry_run: bool = False,
) -> bool:
    """
    Run ROOT acceptance calculation across target run directories via MonitorMomentFit.py.
    """
    repo_root = Path(__file__).resolve().parent.parent.parent.parent
    if cfg and cfg.moment_fit.acceptance_mode == "aggregate_results":
        source_dir = cfg.moment_fit.acceptance_source_dir
        if not source_dir or not Path(source_dir).is_dir():
            print(f"❌ Error: Acceptance aggregation source directory does not exist: {source_dir}")
            return False

        output_file = Path(
            cfg.moment_fit.acceptance_output_file or (Path(source_dir) / "acceptance.root")
        ).resolve()
        macro = find_script(
            calculate_acceptance if isinstance(calculate_acceptance, str) else cfg.moment_fit.calculate_acceptance,
            "macros/CalculateAcceptance.C",
            repo_root,
        )
        if not macro:
            print("❌ Error: CalculateAcceptance.C macro not found.")
            return False

        if not cfg.environment.brufit_dir:
            print("❌ Error: environment.brufit_dir is required for ROOT acceptance aggregation.")
            return False
        load_bru = Path(cfg.environment.brufit_dir) / "macros" / "LoadBru.C"
        if not load_bru.is_file():
            print(f"❌ Error: BruFit loader macro not found: {load_bru}")
            return False

        root_binary = get_root_binary(cfg)
        if not Path(root_binary).is_file():
            print(f"❌ Error: ROOT executable not found: {root_binary}")
            return False

        def cpp_string(value: str) -> str:
            return '"' + value.replace("\\", "\\\\").replace('"', '\\"') + '"'

        output_file.parent.mkdir(parents=True, exist_ok=True)
        if dry_run:
            print(
                "[ACCEPTANCE] Would aggregate per-bin CrossSection.Acceptance values "
                f"from {source_dir} into {output_file}."
            )
            return True

        fd, temp_path = tempfile.mkstemp(
            prefix=f".{output_file.stem}.", suffix=".root", dir=output_file.parent
        )
        os.close(fd)
        os.unlink(temp_path)
        temp_output = Path(temp_path)
        command = [
            root_binary,
            "-l",
            "-b",
            "-q",
            str(load_bru),
            f'{macro}(TString({cpp_string(str(Path(source_dir).resolve()))}),'
            f'TString({cpp_string(str(temp_output))}),'
            f'TString({cpp_string(cfg.analysis.mass_binning.variable)}),'
            f'TString({cpp_string(cfg.analysis.t_variable)}))',
        ]
        print(
            "[ACCEPTANCE] Aggregating existing per-bin acceptance values "
            f"from {source_dir}."
        )
        try:
            result = subprocess.run(
                command,
                cwd=repo_root,
                env=get_root_subprocess_env(cfg),
                check=False,
            )
            if result.returncode != 0:
                print(f"❌ Error: ROOT acceptance aggregation exited with status {result.returncode}.")
                return False
            if not temp_output.is_file() or temp_output.stat().st_size == 0:
                print("❌ Error: Acceptance macro completed without creating a valid output file.")
                return False
            os.replace(temp_output, output_file)
        except OSError as exc:
            print(f"❌ Error running acceptance aggregation: {exc}")
            return False
        finally:
            temp_output.unlink(missing_ok=True)

        print(f"✅ Consolidated acceptance written to {output_file}")
        return True

    configured_script = getattr(cfg.moment_fit, "monitor_script", None) if cfg else None
    script_path = find_script(configured_script, "macros/MonitorMomentFit.py", repo_root)
    if not script_path:
        print("❌ Error: MonitorMomentFit.py script not found.")
        return False

    target_entries = _resolve_monitor_targets(cfg=cfg, run_dir=run_dir, max_l_filter=max_l_filter)
    if not target_entries:
        print("❌ Error: Either a configuration file or --run-dir is required to calculate acceptance.")
        return False

    effective_acc_macro = (
        calculate_acceptance
        if isinstance(calculate_acceptance, str)
        else (getattr(cfg.moment_fit, "calculate_acceptance", None) if cfg is not None else None)
    )

    all_ok = True
    for l_val, rdir in target_entries:
        cmd, env, need_source_root = _build_monitor_env_and_base_cmd(
            script_path=script_path,
            rdir=rdir,
            l_val=l_val,
            cfg=cfg,
            tbins_filter=tbins_filter,
            root_filename=root_filename,
            data_dir=data_dir,
            skip_acceptance=skip_acceptance,
            force_acceptance=force_acceptance,
        )
        if effective_acc_macro:
            cmd.extend(["--calculate-acceptance", str(effective_acc_macro)])
        else:
            cmd.append("--calculate-acceptance")

        print(f"\n[ACCEPTANCE] Calculating acceptance for run directory:\n  {rdir}")
        if dry_run:
            print(f"  [DRY-RUN] Command: {' '.join(cmd)}")
            continue

        exec_cmd = cmd
        if need_source_root:
            exec_cmd = ["bash", "-c", f"source {shlex.quote(need_source_root)} && exec \"$@\"", "_", *cmd]

        ret = subprocess.run(exec_cmd, env=env)
        if ret.returncode != 0:
            all_ok = False

    return all_ok


def _resolve_collector_targets(
    cfg: Optional[MomentFitConfig],
    run_dir: Optional[str],
    max_l_filter: Optional[List[int]],
) -> List[Tuple[Optional[int], str]]:
    """Resolve (max_l, run_dir) targets from explicit run_dir or YAML config."""
    target_entries: List[Tuple[Optional[int], str]] = []
    if run_dir:
        m_l = re.search(r"Lmax(\d+)", run_dir)
        target_entries.append((int(m_l.group(1)) if m_l else None, run_dir))
    elif cfg:
        max_ls = max_l_filter if max_l_filter is not None else cfg.analysis.max_l
        m_min = cfg.analysis.mass_binning.min
        m_max = cfg.analysis.mass_binning.max
        for l in max_ls:
            target_entries.append((l, cfg.moment_fit.get_run_dir(l, m_min, m_max)))
    return target_entries


def _build_collector_command(
    script_path: str,
    rdir: str,
    dir_max_l: Optional[int],
    cfg: Optional[MomentFitConfig] = None,
    tbins_filter: Optional[List[str]] = None,
    auto_retry: bool = False,
    no_exec: bool = False,
    non_interactive: bool = True,
    ess_threshold: Optional[float] = None,
    ess_metric: Optional[str] = None,
    min_ess_threshold: Optional[float] = None,
    max_parallel: Optional[int] = None,
    macro_path: Optional[str] = None,
) -> List[str]:
    """Build MomentFitCollector.py CLI invocation for a run directory."""
    from .moment_fit import build_mcmc_and_diagnostics_flags

    cmd = [sys.executable, script_path, "--run-dir", rdir]
    if dir_max_l is not None:
        cmd.extend(["--max-l", str(dir_max_l)])
    if tbins_filter:
        cmd.extend(["--tbin", tbins_filter[0] if len(tbins_filter) == 1 else " ".join(tbins_filter)])
    elif cfg and getattr(cfg.analysis, "tbins", None):
        cmd.extend(["--tbin", cfg.analysis.tbins[0] if len(cfg.analysis.tbins) == 1 else " ".join(cfg.analysis.tbins)])
    else:
        cmd.extend(["--tbin", "all"])
    if cfg is not None:
        cmd.extend([
            "--m-min", str(cfg.analysis.mass_binning.min),
            "--m-max", str(cfg.analysis.mass_binning.max),
            "--n-bins", str(cfg.analysis.mass_binning.n_bins),
        ])
    if auto_retry:
        cmd.append("--auto-retry")
    if no_exec:
        cmd.append("--no-exec")
    if non_interactive:
        cmd.append("--non-interactive")
    if ess_threshold is not None:
        cmd.extend(["--ess-threshold", str(ess_threshold)])
    elif cfg and hasattr(cfg.moment_fit, "diagnostics"):
        cmd.extend(["--ess-threshold", str(cfg.moment_fit.diagnostics.ess_threshold)])
    if ess_metric:
        cmd.extend(["--ess-metric", str(ess_metric)])
    elif cfg and hasattr(cfg.moment_fit, "diagnostics"):
        cmd.extend(["--ess-metric", str(cfg.moment_fit.diagnostics.ess_metric)])
    if min_ess_threshold is not None:
        cmd.extend(["--min-ess-threshold", str(min_ess_threshold)])
    elif cfg and hasattr(cfg.moment_fit, "diagnostics"):
        cfg_min_ess = getattr(cfg.moment_fit.diagnostics, "min_ess_threshold", None)
        if cfg_min_ess is not None:
            cmd.extend(["--min-ess-threshold", str(cfg_min_ess)])
    if max_parallel is not None:
        cmd.extend(["--max-parallel", str(max_parallel)])
    elif cfg:
        cmd.extend(["--max-parallel", str(cfg.moment_fit.max_parallel)])
    if macro_path:
        cmd.extend(["--macro-path", macro_path])
    elif cfg and hasattr(cfg.moment_fit, "macro_path"):
        cmd.extend(["--macro-path", cfg.moment_fit.macro_path])
    if cfg and hasattr(cfg, "linear_algebra"):
        cov_dir = cfg.linear_algebra.get_cov_dir(dir_max_l, cfg.analysis.beam_pol_label) if dir_max_l is not None else cfg.linear_algebra.output_base_dir
        if cov_dir:
            cmd.extend(["--cov-dir", cov_dir])
    if cfg and hasattr(cfg.moment_fit, "data"):
        data_cfg = cfg.moment_fit.data
        if getattr(data_cfg, "base_dir", None):
            cmd.extend(["--data-dir", data_cfg.base_dir])
        if getattr(data_cfg, "data", None):
            cmd.extend(["--data-pattern", data_cfg.data])
        if getattr(data_cfg, "mcrecon", None):
            cmd.extend(["--mcrecon-pattern", data_cfg.mcrecon])
        if getattr(data_cfg, "mcgen", None):
            cmd.extend(["--mcgen-pattern", data_cfg.mcgen])
        if getattr(data_cfg, "weight", None):
            cmd.extend(["--weight-pattern", data_cfg.weight])
    if cfg and hasattr(cfg.moment_fit, "mcmc"):
        mcmc_cfg = cfg.moment_fit.mcmc
        cmd.extend([
            "--init-scale", str(mcmc_cfg.init_scale),
            "--step", str(mcmc_cfg.step),
            "--burn-in", str(mcmc_cfg.burnin),
            "--iters", str(mcmc_cfg.iterations),
        ])
        cmd.extend(build_mcmc_and_diagnostics_flags(cfg, max_l=dir_max_l))
    return cmd


def run_collector(
    cfg: Optional[MomentFitConfig] = None,
    run_dir: Optional[str] = None,
    tbins_filter: Optional[List[str]] = None,
    max_l_filter: Optional[List[int]] = None,
    auto_retry: bool = False,
    no_exec: bool = False,
    non_interactive: bool = True,
    ess_threshold: Optional[float] = None,
    ess_metric: Optional[str] = None,
    min_ess_threshold: Optional[float] = None,
    max_parallel: Optional[int] = None,
    macro_path: Optional[str] = None,
    dry_run: bool = False,
) -> bool:
    """
    Launches MomentFitCollector.py across target run directories.
    """
    repo_root = Path(__file__).resolve().parent.parent.parent.parent
    configured_script = getattr(cfg.moment_fit, "collector_script", None) if cfg else None
    script_path = find_script(configured_script, "macros/MomentFitCollector.py", repo_root)
    if not script_path:
        print("❌ Error: MomentFitCollector.py script not found.")
        return False

    target_entries = _resolve_collector_targets(cfg=cfg, run_dir=run_dir, max_l_filter=max_l_filter)
    if not target_entries:
        print("❌ Error: Either a configuration file or --run-dir is required to collect diagnostics.")
        return False

    from .moment_fit import apply_subsystem_env

    env = os.environ.copy()
    if cfg and "BRUFIT" not in env and getattr(cfg.environment, "brufit_dir", None):
        env["BRUFIT"] = cfg.environment.brufit_dir
    apply_subsystem_env(env, cfg)

    all_ok = True
    for dir_max_l, rdir in target_entries:
        cmd = _build_collector_command(
            script_path=script_path,
            rdir=rdir,
            dir_max_l=dir_max_l,
            cfg=cfg,
            tbins_filter=tbins_filter,
            auto_retry=auto_retry,
            no_exec=no_exec,
            non_interactive=non_interactive,
            ess_threshold=ess_threshold,
            ess_metric=ess_metric,
            min_ess_threshold=min_ess_threshold,
            max_parallel=max_parallel,
            macro_path=macro_path,
        )

        print(f"\n[COLLECTOR] Launching MomentFitCollector for run directory:\n  {rdir}")
        if dry_run:
            print(f"  [DRY-RUN] Command: {' '.join(cmd)}")
            continue

        ret = subprocess.run(cmd, env=env)
        if ret.returncode != 0:
            all_ok = False

    return all_ok


def run_retry(
    cfg: Optional[MomentFitConfig] = None,
    run_dir: Optional[str] = None,
    tbins_filter: Optional[List[str]] = None,
    max_l_filter: Optional[List[int]] = None,
    max_retries: Optional[int] = None,
    max_parallel: Optional[int] = None,
    ess_threshold: Optional[float] = None,
    ess_metric: Optional[str] = None,
    min_ess_threshold: Optional[float] = None,
    macro_path: Optional[str] = None,
    dry_run: bool = False,
) -> bool:
    """
    Collect diagnostics and execute targeted single-bin retry rounds (RunMomentFit_retry.sh)
    across target run directories, bounded by max_retries.
    """
    repo_root = Path(__file__).resolve().parent.parent.parent.parent
    configured_script = getattr(cfg.moment_fit, "collector_script", None) if cfg else None
    script_path = find_script(configured_script, "macros/MomentFitCollector.py", repo_root)
    if not script_path:
        print("❌ Error: MomentFitCollector.py script not found.")
        return False

    target_entries = _resolve_collector_targets(cfg=cfg, run_dir=run_dir, max_l_filter=max_l_filter)
    if not target_entries:
        print("❌ Error: Either a configuration file or --run-dir is required to run retries.")
        return False

    if max_retries is not None:
        eff_max_retries = max(0, int(max_retries))
    elif cfg and hasattr(cfg.moment_fit, "diagnostics"):
        eff_max_retries = max(1, int(getattr(cfg.moment_fit.diagnostics, "max_retries", 2)))
    else:
        eff_max_retries = 1

    from .moment_fit import apply_subsystem_env

    env = os.environ.copy()
    if cfg and "BRUFIT" not in env and getattr(cfg.environment, "brufit_dir", None):
        env["BRUFIT"] = cfg.environment.brufit_dir
    apply_subsystem_env(env, cfg)
    if max_parallel is not None:
        env["MAX_PARALLEL"] = str(max_parallel)

    all_ok = True
    for dir_max_l, rdir in target_entries:
        retry_script = os.path.join(rdir, "RunMomentFit_retry.sh")
        summary_json = os.path.join(rdir, "unsuccessful_bins_summary.json")

        collector_cmd = _build_collector_command(
            script_path=script_path,
            rdir=rdir,
            dir_max_l=dir_max_l,
            cfg=cfg,
            tbins_filter=tbins_filter,
            auto_retry=False,
            no_exec=True,
            non_interactive=True,
            ess_threshold=ess_threshold,
            ess_metric=ess_metric,
            min_ess_threshold=min_ess_threshold,
            max_parallel=max_parallel,
            macro_path=macro_path,
        )

        retry_cmd = ["bash", retry_script, "--non-interactive", "--no-exec"]
        if tbins_filter:
            retry_cmd.extend(["--tbin", tbins_filter[0] if len(tbins_filter) == 1 else " ".join(tbins_filter)])

        print(f"\n[RETRY] Target run directory (up to {eff_max_retries} round(s)):\n  {rdir}")
        if dry_run:
            print(f"  [DRY-RUN] Collect command: {' '.join(collector_cmd)}")
            print(f"  [DRY-RUN] Retry script:    {' '.join(retry_cmd)}")
            continue

        if not os.path.isdir(rdir):
            print(f"❌ Error: Run directory not found: {rdir}")
            all_ok = False
            continue

        for round_idx in range(1, eff_max_retries + 1):
            print(f"\n=== [Retry Round {round_idx} / {eff_max_retries}] Collecting & Generating Retry Plan ===")
            col_ret = subprocess.run(collector_cmd, env=env)
            if col_ret.returncode != 0:
                print(f"❌ Error: Diagnostic collector failed (exit code {col_ret.returncode}) for {rdir}.")
                all_ok = False
                break

            unsucc_count = None
            if os.path.isfile(summary_json):
                try:
                    with open(summary_json, "r", encoding="utf-8") as f:
                        unsucc_count = int(json.load(f).get("unsuccessful_count", 0))
                except Exception:
                    unsucc_count = None

            if unsucc_count == 0:
                print(f"🎉 All evaluated mass bins in {rdir} satisfy ESS threshold (0 unsuccessful).")
                break

            if not os.path.isfile(retry_script):
                print(f"ℹ️  No retry script generated at {retry_script}; stopping.")
                break

            print(f"\n=== [Retry Round {round_idx} / {eff_max_retries}] Executing {retry_script} ===")
            retry_ret = subprocess.run(retry_cmd, env=env)
            if retry_ret.returncode != 0:
                print(f"❌ Error: Retry script exited with code {retry_ret.returncode} for {rdir}.")
                all_ok = False
                break
        else:
            if eff_max_retries > 0 and os.path.isfile(summary_json):
                try:
                    with open(summary_json, "r", encoding="utf-8") as f:
                        rem = int(json.load(f).get("unsuccessful_count", 0))
                    if rem == 0:
                        print(f"\n🎉 All evaluated mass bins in {rdir} now satisfy ESS threshold!")
                    else:
                        print(f"\n⚠️  Completed {eff_max_retries} retry round(s) for {rdir}; {rem} unsuccessful bin(s) remain.")
                except Exception:
                    pass

    return all_ok


def preprocess_momentfit_argv(argv: List[str]) -> List[str]:
    """Normalize shorthand `retry`/`refit` and `--calculate-acceptance <config.yaml>` order."""
    raw_argv = list(argv)
    cleaned_argv: List[str] = []
    i = 0
    while i < len(raw_argv):
        tok = raw_argv[i]
        if tok == "--calculate-acceptance" and i + 1 < len(raw_argv) and raw_argv[i + 1].endswith((".yaml", ".yml")):
            cleaned_argv.append(raw_argv[i + 1])
            cleaned_argv.append(tok)
            i += 2
            continue
        cleaned_argv.append(tok)
        i += 1
    raw_argv = cleaned_argv
    if raw_argv:
        if raw_argv[0].lower() in ("retry", "refit"):
            raw_argv = ["--retry"] + raw_argv[1:]
        elif len(raw_argv) >= 2 and raw_argv[0].endswith((".yaml", ".yml")) and raw_argv[1].lower() in ("retry", "refit"):
            raw_argv = [raw_argv[0], "--retry"] + raw_argv[2:]
    return raw_argv


def add_momentfit_arguments(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Register unified CLI arguments for the MomentFit workflow."""
    cfg_group = parser.add_argument_group("Configuration & Kinematic Selection")
    cfg_group.add_argument(
        "config",
        nargs="?",
        default=None,
        help="Path to MomentFit YAML configuration file (e.g. configs/momentfit_nominal.yaml).",
    )
    cfg_group.add_argument(
        "--config", "-c",
        dest="config_opt",
        type=str,
        default=None,
        metavar="YAML",
        help="Path to YAML configuration file override.",
    )
    cfg_group.add_argument(
        "--tbin", "-t",
        nargs="+",
        default=None,
        metavar="TBIN",
        help="Filter specific t-bin(s) to run (e.g. 't010020' or '0').",
    )
    cfg_group.add_argument(
        "--max-l", "-l",
        nargs="+",
        type=int,
        default=None,
        metavar="L",
        help="Filter specific maxL multipole(s) to run (e.g. 4 or 4 6 8).",
    )
    cfg_group.add_argument(
        "--run-dir", "-d",
        type=str,
        default=None,
        metavar="DIR",
        help="Override or specify the base MomentFit run directory directly.",
    )

    stage_group = parser.add_argument_group("Pipeline Stages & Execution")
    stage_group.add_argument(
        "--stage", "-s",
        nargs="+",
        choices=[
            "1", "2", "3", "4",
            "linear_algebra", "export_covariance", "moment_fit", "plot",
            "monitor", "status",
            "calculate_acceptance",
            "collect", "diagnostics",
            "retry", "refit",
            "plot_covariance", "plot_cov",
            "all",
        ],
        metavar="STAGE",
        default=None,
        help=(
            "Stage(s) to run (default: from YAML). Choices: "
            "1|linear_algebra, 2|export_covariance, 3|moment_fit, 4|plot, "
            "monitor|status, calculate_acceptance, collect|diagnostics, "
            "retry|refit, plot_covariance|plot_cov, all."
        ),
    )
    stage_group.add_argument(
        "--validate",
        action="store_true",
        help="Validate configuration file and prerequisite paths, then exit.",
    )
    stage_group.add_argument(
        "--dry-run",
        action="store_true",
        help="Preview tasks and command lines without executing fits.",
    )
    stage_group.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing output directories without prompting.",
    )
    stage_group.add_argument(
        "--force-integral",
        action="store_true",
        help="Force recalculation of acceptance integral matrices in Stage 1.",
    )
    stage_group.add_argument(
        "--max-parallel", "-j",
        type=int,
        default=None,
        metavar="N",
        help="Override maximum concurrent single-bin retry jobs (default: from YAML or CPUs/2).",
    )

    mon_group = parser.add_argument_group("Monitoring, Diagnostics & Targeted Retries")
    mon_group.add_argument(
        "--monitor",
        dest="monitor",
        action="store_true",
        help="Monitor BruFit MomentFit progress, view status tables, and generate diagnostics.",
    )
    mon_group.add_argument(
        "--watch", "-w",
        action="store_true",
        help="Continuously monitor and refresh progress until interrupted (Ctrl+C).",
    )
    mon_group.add_argument(
        "--interval",
        type=float,
        default=10.0,
        metavar="SEC",
        help="Refresh interval in seconds when --watch is enabled (default: 10.0).",
    )
    mon_group.add_argument(
        "--progress-only",
        dest="progress_only",
        action="store_true",
        help="Display status and progress tables only; skip PDF plot generation.",
    )
    mon_group.add_argument(
        "--cancel",
        action="store_true",
        help="Cancel running MomentFit jobs for the specified t-bin(s) or run directory.",
    )
    mon_group.add_argument(
        "--kill",
        dest="force",
        action="store_true",
        help="Force terminate immediately using SIGKILL instead of SIGTERM (with --cancel).",
    )
    mon_group.add_argument(
        "--collect",
        dest="collect",
        action="store_true",
        help="Diagnose MomentFit results across bins and generate RunMomentFit_retry.sh.",
    )
    mon_group.add_argument(
        "--retry",
        dest="retry",
        action="store_true",
        help="Collect diagnostics and execute targeted single-bin retry rounds.",
    )
    mon_group.add_argument(
        "--auto-retry",
        action="store_true",
        help="Automatically execute targeted retries generated by the collector.",
    )
    mon_group.add_argument(
        "--no-exec",
        action="store_true",
        help="Do not execute retry script from within Python (script generation only).",
    )
    mon_group.add_argument(
        "--max-retries",
        type=int,
        default=None,
        metavar="N",
        help="Maximum number of retry rounds when --retry / --stage retry is used.",
    )
    mon_group.add_argument(
        "--ess-threshold",
        type=float,
        default=None,
        metavar="ESS",
        help="Effective Sample Size (ESS) threshold for convergence (default: from YAML or 20.0).",
    )
    mon_group.add_argument(
        "--ess-metric",
        type=str,
        choices=["mean", "min"],
        default=None,
        help="ESS metric evaluated against threshold: mean or min (default: from YAML or mean).",
    )
    mon_group.add_argument(
        "--min-ess-threshold",
        type=float,
        default=None,
        metavar="ESS",
        help="Safety floor on worst-moment ESS even when --ess-metric=mean (default: from YAML or 10.0).",
    )

    plt_group = parser.add_argument_group("Plotting & Acceptance")
    plt_group.add_argument(
        "--plot",
        action="store_true",
        help="Run Stage 4 (plot unnormalized moments vs mass and angular distributions).",
    )
    plt_group.add_argument(
        "--plot-type",
        choices=["all", "linear_algebra", "mcmc", "overlay", "angular"],
        default=None,
        help="Which Stage 4 plots to generate: linear_algebra, mcmc, overlay, angular, or all.",
    )
    plt_group.add_argument(
        "--plot-moments",
        nargs="+",
        default=None,
        metavar="NAME",
        help="Specific moment names to plot (e.g. H_0_0_0 H_0_2_0 or all).",
    )
    plt_group.add_argument(
        "--plot-traces",
        action="store_true",
        help="Generate MCMC trace plots across all moments via MonitorMomentFit.",
    )
    plt_group.add_argument(
        "--plot-posteriors",
        action="store_true",
        help="Generate 1D posterior distributions across all moments via MonitorMomentFit.",
    )
    plt_group.add_argument(
        "--downsample-trace",
        type=int,
        nargs="?",
        const=1000,
        default=1000,
        metavar="N",
        help="Limit MCMC trace plots to N points per moment (default: 1000).",
    )
    plt_group.add_argument(
        "--replot-from-root",
        action="store_true",
        help="Re-render PDF plots from saved ROOT files without re-evaluating MCMC trees.",
    )
    plt_group.add_argument(
        "--plot-cov", "--plot-covariance",
        dest="plot_cov",
        action="store_true",
        help="Plot proposal covariance matrices before and after SPD regularization.",
    )
    plt_group.add_argument(
        "--plot-cov-bins",
        nargs="+",
        default=None,
        metavar="BIN",
        help="Filter specific mass bin labels or centers for --plot-cov (default: all).",
    )
    plt_group.add_argument(
        "--calculate-acceptance",
        dest="calculate_acceptance",
        action="store_true",
        help="Run acceptance calculation directly.",
    )
    plt_group.add_argument(
        "--skip-acceptance",
        action="store_true",
        help="Skip acceptance calculation after monitoring/fitting.",
    )
    plt_group.add_argument(
        "--force-acceptance",
        action="store_true",
        help="Force acceptance calculation even when not all bins meet convergence.",
    )
    return parser


def infer_momentfit_stages(args: argparse.Namespace) -> Optional[List[str]]:
    """Infer MomentFit stage list from action flags when `--stage` is not explicitly given."""
    stages = list(args.stage) if getattr(args, "stage", None) else None

    def _add_stage(name: str) -> None:
        nonlocal stages
        if stages is None:
            stages = [name]
        elif name not in stages:
            stages.append(name)

    if getattr(args, "monitor", False) or getattr(args, "watch", False) or getattr(args, "cancel", False) or getattr(args, "progress_only", False):
        _add_stage("monitor")

    if getattr(args, "calculate_acceptance", False):
        _add_stage("calculate_acceptance")

    if getattr(args, "retry", False):
        _add_stage("retry")
    elif getattr(args, "collect", False) or getattr(args, "auto_retry", False):
        _add_stage("collect")

    if getattr(args, "plot", False):
        if stages is None:
            stages = ["plot"]
        elif "plot" not in stages and "4" not in stages:
            stages.append("plot")

    if getattr(args, "plot_traces", False) or getattr(args, "plot_posteriors", False):
        _add_stage("monitor")

    if getattr(args, "plot_cov", False):
        _add_stage("plot_covariance")

    return stages


def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    epilog = (
        "Examples:\n"
        "  momentfit configs/momentfit_nominal.yaml --validate\n"
        "  momentfit configs/momentfit_nominal.yaml --dry-run -t t010020 -l 4\n"
        "  momentfit configs/momentfit_nominal.yaml\n"
        "  momentfit configs/momentfit_nominal.yaml --stage 1 2 -t t010020 -l 6\n"
        "  momentfit configs/momentfit_nominal.yaml --monitor --watch\n"
        "  momentfit configs/momentfit_nominal.yaml --collect\n"
        "  momentfit configs/momentfit_nominal.yaml --retry -j 4\n"
        "  momentfit configs/momentfit_nominal.yaml --plot --plot-type overlay"
    )
    parser = argparse.ArgumentParser(
        prog="momentfit",
        description="End-to-End MomentFit: Linear Algebra -> Export Covariance -> BruFit MCMC -> Diagnostics & Plotting",
        epilog=epilog,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    add_momentfit_arguments(parser)
    raw_argv = preprocess_momentfit_argv(sys.argv[1:] if argv is None else argv)
    args = parser.parse_args(raw_argv)
    args.stage = infer_momentfit_stages(args)

    cfg_file = args.config_opt or args.config
    if not cfg_file:
        # Allow running monitoring, acceptance, collector, retry, or covariance plotting directly if --run-dir is provided
        if args.run_dir and (
            args.monitor or args.watch or args.collect or args.retry or args.cancel or args.plot_cov
            or args.calculate_acceptance
            or (args.stage and any(s in ("monitor", "collect", "status", "diagnostics", "retry", "refit", "calculate_acceptance", "plot_covariance", "plot_cov") for s in args.stage))
        ):
            args.config = None
            return args

        parser.error(
            "A configuration file is required.\n"
            "Usage:\n"
            "  momentfit <config.yaml> [options]\n"
            "  python -m momentfit.cli <config.yaml> [options]\n"
            "Example:\n"
            "  momentfit configs/momentfit_nominal.yaml"
        )
    args.config = cfg_file
    return args


def normalize_stage_names(stages: List[str]) -> List[str]:
    """Map numeric and alias stage names to canonical names."""
    mapping = {
        "1": "linear_algebra",
        "linear_algebra": "linear_algebra",
        "2": "export_covariance",
        "export_covariance": "export_covariance",
        "3": "moment_fit",
        "moment_fit": "moment_fit",
        "4": "plot",
        "plot": "plot",
        "plotting": "plot",
        "monitor": "monitor",
        "status": "monitor",
        "calculate_acceptance": "calculate_acceptance",
        "calc_acceptance": "calculate_acceptance",
        "acceptance": "calculate_acceptance",
        "collect": "collect",
        "collector": "collect",
        "diagnostics": "collect",
        "retry": "retry",
        "refit": "retry",
        "retries": "retry",
        "plot_covariance": "plot_covariance",
        "plot_cov": "plot_covariance",
        "cov": "plot_covariance",
        "covariance": "plot_covariance",
    }
    canonical = []
    for s in stages:
        s_lower = str(s).lower()
        if s_lower == "all":
            return ["linear_algebra", "export_covariance", "moment_fit", "plot"]
        if s_lower in mapping:
            canonical.append(mapping[s_lower])
        else:
            raise ValueError(f"Unknown stage name: {s}")
    deduped = list(dict.fromkeys(canonical))  # preserve order without duplicates
    # "collect", "monitor", and "retry" operate on Stage 3 (moment_fit) outputs; when passed alongside
    # Stage 3 / moment_fit, skip running the fitting process and execute those stages directly.
    if "moment_fit" in deduped and any(s in ("collect", "monitor", "retry") for s in deduped):
        deduped = [s for s in deduped if s != "moment_fit"]
    return deduped


def normalize_tbin_filter(tbins_in: Optional[List[str]]) -> Optional[List[str]]:
    """Normalize t-bin input (supports indices 0..4 or names t010020..)."""
    if tbins_in is None:
        return None
    index_map = {
        "0": "t010020",
        "1": "t020032",
        "2": "t032050",
        "3": "t050075",
        "4": "t075100",
    }
    normalized = []
    for item in tbins_in:
        for sub in item.replace(",", " ").split():
            if sub.lower() == "all":
                return None
            if sub in index_map:
                normalized.append(index_map[sub])
            else:
                normalized.append(sub)
    return normalized


def run_momentfit(
    config_path: Optional[str] = None,
    stages: Optional[List[str]] = None,
    tbins_filter: Optional[List[str]] = None,
    max_l_filter: Optional[List[int]] = None,
    dry_run: bool = False,
    validate_only: bool = False,
    overwrite: bool = False,
    force_integral: bool = False,
    plot_type: Optional[str] = None,
    moments_filter: Optional[List[str]] = None,
    run_dir: Optional[str] = None,
    watch: bool = False,
    interval: float = 10.0,
    progress_only: bool = False,
    cancel: bool = False,
    force: bool = False,
    auto_retry: bool = False,
    no_exec: bool = False,
    max_retries: Optional[int] = None,
    max_parallel: Optional[int] = None,
    ess_threshold: Optional[float] = None,
    ess_metric: Optional[str] = None,
    min_ess_threshold: Optional[float] = None,
    plot_traces: bool = False,
    plot_posteriors: bool = False,
    downsample_trace: Optional[int] = None,
    replot_from_root: bool = False,
    plot_cov: bool = False,
    plot_cov_bins: Optional[List[str]] = None,
    calculate_acceptance: Union[bool, str, None] = None,
    skip_acceptance: bool = False,
    force_acceptance: bool = False,
) -> int:
    """
    Main MomentFit orchestration routine.
    """
    total_start_time = time.time()
    print("=" * 80)
    print(" MOMENTFIT ANALYSIS WORKFLOW")
    if config_path:
        print(f" Config file: {config_path}")
    if run_dir:
        print(f" Run directory: {run_dir}")
    print("=" * 80)

    cfg: Optional[MomentFitConfig] = None
    if config_path:
        try:
            cfg = load_momentfit_config(config_path)
        except Exception as e:
            print(f"❌ Failed to load configuration: {e}")
            return 1

        # Apply CLI overrides
        if overwrite:
            cfg.moment_fit.overwrite = True
        if force_integral:
            cfg.linear_algebra.force_integral_matrix = True
        if isinstance(calculate_acceptance, str):
            cfg.moment_fit.calculate_acceptance = calculate_acceptance
        if skip_acceptance:
            cfg.moment_fit.skip_acceptance = True
        if force_acceptance:
            cfg.moment_fit.force_acceptance = True
    elif not run_dir:
        print("❌ Error: Either a configuration file or --run-dir is required.")
        return 1

    tbins_norm = normalize_tbin_filter(tbins_filter)

    # Determine which stages to run
    if stages:
        active_stages = normalize_stage_names(stages)
    elif cfg:
        active_stages = normalize_stage_names(cfg.stages)
    else:
        active_stages = ["monitor"]

    # Validate configuration if running core pipeline stages (1, 2, 3)
    if cfg and not set(active_stages).issubset({"monitor", "collect", "retry", "calculate_acceptance", "plot", "plot_covariance"}):
        errors = validate_momentfit_config(cfg)
        if errors:
            print("\n[VALIDATION FAILED] Please address the following issues:")
            for err in errors:
                print(f"  ❌ {err}")
            return 1
        else:
            print("✅ Configuration is valid!")
    elif cfg and validate_only:
        errors = validate_momentfit_config(cfg)
        if errors:
            print("\n[VALIDATION FAILED] Please address the following issues:")
            for err in errors:
                print(f"  ❌ {err}")
            return 1
        print("✅ Configuration is valid!")
        return 0

    if validate_only:
        print("\nValidation mode requested: exiting with success.")
        return 0

    target_tbins_str = tbins_norm if tbins_norm else (cfg.analysis.tbins if cfg else "all")
    target_max_l_str = max_l_filter if max_l_filter else (cfg.analysis.max_l if cfg else "auto")
    print(f"\nPipeline Execution Sequence: {' -> '.join(active_stages)}")
    print(f"Target t-bins:             {target_tbins_str}")
    print(f"Multipoles Max L:          {target_max_l_str}")
    print(f"Dry-run mode:              {dry_run}\n")

    stage_timings = {}
    stage_statuses = {}

    from .linear_algebra import run_stage1
    from .export_covariance import run_stage2
    from .moment_fit import run_stage3
    from .plot_moments import run_stage4

    # --------------------------------------------------------------------------
    # STAGE 1: Linear Algebra Moments Calculation
    # --------------------------------------------------------------------------
    if "linear_algebra" in active_stages:
        if cfg is None:
            print("❌ Error: Stage 1 requires a configuration YAML file.")
            return 1
        t0 = time.time()
        success = run_stage1(
            cfg=cfg,
            tbins_filter=tbins_norm,
            max_l_filter=max_l_filter,
            dry_run=dry_run,
        )
        stage_timings["linear_algebra"] = time.time() - t0
        stage_statuses["linear_algebra"] = "SUCCESS" if success else "FAILED"
        if not success and not dry_run:
            print("❌ Pipeline halted due to error in Stage 1.")
            return 1

    # --------------------------------------------------------------------------
    # STAGE 2: Export Covariance & Format for BruFit
    # --------------------------------------------------------------------------
    if "export_covariance" in active_stages:
        if cfg is None:
            print("❌ Error: Stage 2 requires a configuration YAML file.")
            return 1
        t0 = time.time()
        success = run_stage2(
            cfg=cfg,
            tbins_filter=tbins_norm,
            max_l_filter=max_l_filter,
            dry_run=dry_run,
            plot_cov=plot_cov,
            plot_cov_bins=plot_cov_bins,
        )
        stage_timings["export_covariance"] = time.time() - t0
        stage_statuses["export_covariance"] = "SUCCESS" if success else "FAILED"
        if not success and not dry_run:
            print("❌ Pipeline halted due to error in Stage 2.")
            return 1

    # --------------------------------------------------------------------------
    # STAGE 3: MomentFit with BruFit MCMC
    # --------------------------------------------------------------------------
    if "moment_fit" in active_stages:
        if cfg is None:
            print("❌ Error: Stage 3 requires a configuration YAML file.")
            return 1
        t0 = time.time()
        success = run_stage3(
            cfg=cfg,
            tbins_filter=tbins_norm,
            max_l_filter=max_l_filter,
            dry_run=dry_run,
        )
        stage_timings["moment_fit"] = time.time() - t0
        stage_statuses["moment_fit"] = "SUCCESS" if success else "FAILED"
        if not success and not dry_run:
            print("❌ Workflow halted due to error in Stage 3.")
            return 1

    # --------------------------------------------------------------------------
    # STAGE: Monitoring & Progress Inspection (MonitorMomentFit.py)
    # --------------------------------------------------------------------------
    if "monitor" in active_stages:
        t0 = time.time()
        diagnostic_plots_requested = plot_traces or plot_posteriors
        success = run_monitor(
            cfg=cfg,
            run_dir=run_dir,
            tbins_filter=tbins_norm,
            max_l_filter=max_l_filter,
            watch=watch,
            interval=interval,
            progress_only=progress_only,
            cancel=cancel,
            force=force,
            plot=plot_traces or plot_posteriors,
            skip_trace=not plot_traces if (plot_traces or plot_posteriors) else False,
            skip_posterior=not plot_posteriors if (plot_traces or plot_posteriors) else False,
            skip_moments=diagnostic_plots_requested,
            downsample_trace=downsample_trace,
            replot_from_root=replot_from_root,
            ess_threshold=ess_threshold,
            ess_metric=ess_metric,
            calculate_acceptance=calculate_acceptance,
            skip_acceptance=skip_acceptance or diagnostic_plots_requested,
            force_acceptance=force_acceptance,
            dry_run=dry_run,
        )
        stage_timings["monitor"] = time.time() - t0
        stage_statuses["monitor"] = "SUCCESS" if success else "FAILED"
        if not success and not dry_run:
            print("❌ Workflow halted due to error in Monitor.")
            return 1

    # --------------------------------------------------------------------------
    # STAGE: Collector & Diagnostics / Targeted Retries (MomentFitCollector.py)
    # --------------------------------------------------------------------------
    if "collect" in active_stages:
        t0 = time.time()
        success = run_collector(
            cfg=cfg,
            run_dir=run_dir,
            tbins_filter=tbins_norm,
            max_l_filter=max_l_filter,
            auto_retry=auto_retry,
            no_exec=no_exec,
            ess_threshold=ess_threshold,
            ess_metric=ess_metric,
            min_ess_threshold=min_ess_threshold,
            max_parallel=max_parallel,
            dry_run=dry_run,
        )
        stage_timings["collect"] = time.time() - t0
        stage_statuses["collect"] = "SUCCESS" if success else "FAILED"
        if not success and not dry_run:
            print("❌ Workflow halted due to error in Collector.")
            return 1

    # --------------------------------------------------------------------------
    # STAGE: Bounded Retry Loop (MomentFitCollector + RunMomentFit_retry.sh)
    # --------------------------------------------------------------------------
    if "retry" in active_stages:
        t0 = time.time()
        success = run_retry(
            cfg=cfg,
            run_dir=run_dir,
            tbins_filter=tbins_norm,
            max_l_filter=max_l_filter,
            max_retries=max_retries,
            max_parallel=max_parallel,
            ess_threshold=ess_threshold,
            ess_metric=ess_metric,
            min_ess_threshold=min_ess_threshold,
            dry_run=dry_run,
        )
        stage_timings["retry"] = time.time() - t0
        stage_statuses["retry"] = "SUCCESS" if success else "FAILED"
        if not success and not dry_run:
            print("❌ Workflow halted due to error in Retry.")
            return 1

    # --------------------------------------------------------------------------
    # STAGE: Standalone Acceptance Calculation (MonitorMomentFit.py / ROOT)
    # --------------------------------------------------------------------------
    if "calculate_acceptance" in active_stages:
        t0 = time.time()
        success = run_calculate_acceptance(
            cfg=cfg,
            run_dir=run_dir,
            tbins_filter=tbins_norm,
            max_l_filter=max_l_filter,
            calculate_acceptance=calculate_acceptance,
            skip_acceptance=skip_acceptance,
            force_acceptance=force_acceptance,
            dry_run=dry_run,
        )
        stage_timings["calculate_acceptance"] = time.time() - t0
        stage_statuses["calculate_acceptance"] = "SUCCESS" if success else "FAILED"
        if not success and not dry_run:
            print("❌ Workflow halted due to error in CalculateAcceptance.")
            return 1

    # --------------------------------------------------------------------------
    # STAGE 4: Plot Unnormalized Moments vs Mass
    # --------------------------------------------------------------------------
    if "plot" in active_stages:
        t0 = time.time()
        success = True
        if cfg is not None:
            success = run_stage4(
                cfg=cfg,
                tbins_filter=tbins_norm,
                max_l_filter=max_l_filter,
                plot_type=plot_type,
                moments_filter=moments_filter,
                dry_run=dry_run,
            )
        if (plot_traces or plot_posteriors or replot_from_root) and "monitor" not in active_stages:
            m_ok = run_monitor(
                cfg=cfg,
                run_dir=run_dir,
                tbins_filter=tbins_norm,
                max_l_filter=max_l_filter,
                plot=True,
                skip_moments=True,
                skip_trace=not plot_traces if (plot_traces or plot_posteriors) else False,
                skip_posterior=not plot_posteriors if (plot_traces or plot_posteriors) else False,
                downsample_trace=downsample_trace,
                replot_from_root=replot_from_root,
                ess_threshold=ess_threshold,
                ess_metric=ess_metric,
                dry_run=dry_run,
            )
            success = success and m_ok

        stage_timings["plot"] = time.time() - t0
        stage_statuses["plot"] = "SUCCESS" if success else "FAILED"
        if not success and not dry_run:
            print("❌ Workflow halted due to error in Stage 4.")
            return 1

    # --------------------------------------------------------------------------
    # STAGE: Plot Covariance Matrices (Before and After Alignment)
    # --------------------------------------------------------------------------
    if "plot_covariance" in active_stages:
        t0 = time.time()
        from .plot_covariance import plot_covariance_from_config, plot_covariance_for_directory
        if run_dir:
            plots = plot_covariance_for_directory(
                cov_dir=run_dir,
                mass_bins_filter=plot_cov_bins,
                tbin=tbins_norm[0] if tbins_norm else "",
                max_l=max_l_filter[0] if max_l_filter else "",
                max_workers=getattr(cfg.plotting, "max_parallel_workers", 20) if cfg else 20,
            )
            success = len(plots) > 0
        elif cfg is not None:
            res = plot_covariance_from_config(
                cfg=cfg,
                tbins_filter=tbins_norm,
                max_l_filter=max_l_filter,
                mass_bins_filter=plot_cov_bins,
            )
            success = any(len(p) > 0 for p in res.values())
        else:
            print("❌ Error: Either a configuration file or --run-dir is required to plot covariance matrices.")
            success = False

        stage_timings["plot_covariance"] = time.time() - t0
        stage_statuses["plot_covariance"] = "SUCCESS" if success else "FAILED"
        if not success and not dry_run:
            print("❌ Workflow halted due to error in Covariance Plotting.")
            return 1

    # --------------------------------------------------------------------------
    # Workflow Summary
    # --------------------------------------------------------------------------
    total_time = time.time() - total_start_time
    print("\n" + "=" * 80)
    print(" MOMENTFIT WORKFLOW EXECUTION SUMMARY")
    print("=" * 80)
    print(f" {'Stage':<25} | {'Status':<10} | {'Duration':<12}")
    print("-" * 55)
    for stage in active_stages:
        st = stage_statuses.get(stage, "SKIPPED")
        dur = f"{stage_timings.get(stage, 0.0):.1f} s"
        icon = "✅" if st == "SUCCESS" else ("❌" if st == "FAILED" else "⏭️")
        print(f" {stage:<25} | {icon} {st:<7} | {dur:<12}")
    print("-" * 55)
    print(f" Total Wall Time: {total_time:.1f} s")
    print("=" * 80 + "\n")

    return 0


# Backward-compatible function alias
run_pipeline = run_momentfit


def main():
    args = parse_args()
    ret = run_momentfit(
        config_path=args.config,
        stages=args.stage,
        tbins_filter=args.tbin,
        max_l_filter=args.max_l,
        dry_run=args.dry_run,
        validate_only=args.validate,
        overwrite=args.overwrite,
        force_integral=args.force_integral,
        plot_type=args.plot_type,
        moments_filter=args.plot_moments,
        run_dir=args.run_dir,
        watch=args.watch,
        interval=args.interval,
        progress_only=args.progress_only,
        cancel=args.cancel,
        force=args.force,
        auto_retry=args.auto_retry,
        no_exec=args.no_exec,
        max_retries=args.max_retries,
        max_parallel=args.max_parallel,
        ess_threshold=args.ess_threshold,
        ess_metric=args.ess_metric,
        min_ess_threshold=args.min_ess_threshold,
        plot_traces=args.plot_traces,
        plot_posteriors=args.plot_posteriors,
        downsample_trace=args.downsample_trace,
        replot_from_root=args.replot_from_root,
        plot_cov=args.plot_cov,
        plot_cov_bins=args.plot_cov_bins,
        calculate_acceptance=args.calculate_acceptance,
        skip_acceptance=args.skip_acceptance,
        force_acceptance=args.force_acceptance,
    )
    sys.exit(ret)


if __name__ == "__main__":
    main()
