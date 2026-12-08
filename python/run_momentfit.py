#!/usr/bin/env python3
"""
Executable launcher for the MomentFit Analysis Workflow.

Stages executed in order:
  1. Linear algebra moments calculation (Moments)
  2. Export moments value and covariance (SPD regularization for BruFit)
  3. MomentFit with BruFit MCMC using fixed covariance from linear algebra
  4. Stage 4 moment and angular distribution plotting

Can be invoked directly:
  ./python/run_momentfit.py --config configs/momentfit_nominal.yaml
or via pixi:
  pixi run momentfit --config configs/momentfit_nominal.yaml
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path


def _is_inside_pixi_or_has_root() -> bool:
    """Checks if we are already inside a working ROOT / Moments environment."""
    try:
        import ROOT
        # Check that TMatrixDSym is available
        _ = ROOT.TMatrixDSym
        return True
    except (ImportError, Exception):
        return False


def main():
    python_dir = Path(__file__).resolve().parent
    repo_root = python_dir.parent
    if str(python_dir) not in sys.path:
        sys.path.insert(0, str(python_dir))

    # Detect if we need to dispatch via pixi
    if not _is_inside_pixi_or_has_root():
        pixi_bin = shutil.which("pixi") or os.path.expanduser("~/.pixi/bin/pixi")
        manifest_path = str(repo_root / "pixi.toml") if (repo_root / "pixi.toml").is_file() else None

        if os.path.isfile(pixi_bin) and manifest_path:
            print(f"[*] Dispatching execution into pixi environment ({manifest_path})...")
            cmd = [pixi_bin, "run", "--manifest-path", manifest_path, "python", str(Path(__file__).resolve())] + sys.argv[1:]
            ret = subprocess.run(cmd)
            sys.exit(ret.returncode)
        else:
            print("[!] Warning: Not running in pixi environment and ROOT could not be loaded directly.")

    from moments2amplitudes.momentfit.runner import main as momentfit_main
    momentfit_main()


if __name__ == "__main__":
    main()
