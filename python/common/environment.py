"""
Centralized environment resolution for Moments2Amplitudes.
Resolves external ROOT 6.36, BruFit, and Moments installations cleanly from
config overrides, `.env`, canonical `.deps/` symlinks, or system paths while
isolating external ROOT/BruFit ABIs from Pixi/Conda libraries.
"""

from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple


def get_default_max_workers() -> int:
    """Return default maximum parallel workers/threads (half of available CPU cores)."""
    cpus = os.cpu_count() or 2
    return max(1, cpus // 2)


def get_repo_root() -> Path:
    """Find repository root directory."""
    if "MOMS2AMPS" in os.environ:
        p = Path(os.environ["MOMS2AMPS"]).resolve()
        if p.is_dir():
            return p
    return Path(__file__).resolve().parent.parent.parent


def get_deps_dir() -> Path:
    """Return the canonical `.deps` directory containing external tool symlinks/builds."""
    return get_repo_root() / ".deps"


DEFAULT_ROOTSYS = str(Path(__file__).resolve().parent.parent.parent / ".deps" / "root")
DEFAULT_BRUFIT = str(Path(__file__).resolve().parent.parent.parent / ".deps" / "brufit")
DEFAULT_MOMENTS_MAIN = str(Path(__file__).resolve().parent.parent.parent / ".deps" / "moments")


def load_dot_env() -> Dict[str, str]:
    """Parse `.env` file from repository root if present."""
    env_file = get_repo_root() / ".env"
    env_vars: Dict[str, str] = {}
    if env_file.is_file():
        try:
            with open(env_file, "r", encoding="utf-8") as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#") or "=" not in line:
                        continue
                    key, val = line.split("=", 1)
                    env_vars[key.strip()] = val.strip().strip("'\"")
        except Exception:
            pass
    return env_vars


def is_pixi_or_conda_path(path_str: Optional[str]) -> bool:
    """Return True if path points to a pixi/conda environment rather than external system ROOT."""
    if not path_str:
        return False
    p = str(path_str)
    conda_prefix = os.environ.get("CONDA_PREFIX", "")
    if conda_prefix and p.startswith(conda_prefix):
        return True
    if ".pixi" in p or "miniconda" in p or "anaconda" in p or "envs/default" in p:
        return True
    return False


def _brufit_lib_dirs(brufit_path: Path) -> List[str]:
    """Return existing compiled library directories under a BruFit installation."""
    candidates = [
        brufit_path / "install" / "lib64",
        brufit_path / "install" / "lib",
        brufit_path / "build" / "lib",
        brufit_path / "lib",
    ]
    return [str(p) for p in candidates if p.is_dir()]


def _brufit_include_dirs(brufit_path: Path) -> List[str]:
    """Return existing header directories under a BruFit installation."""
    candidates = [
        brufit_path / "install" / "include",
        brufit_path / "include",
        brufit_path / "core",
        brufit_path / "utility",
    ]
    return [str(p) for p in candidates if p.is_dir()]


def resolve_rootsys(config: Optional[Any] = None) -> str:
    """
    Resolve ROOTSYS with strict preference for external ROOT 6.36 over Pixi's ROOT 6.28.
    Checks config override -> `.env` -> `.deps/root` -> `CONDA_BACKUP_ROOTSYS`
    -> non-pixi `ROOTSYS` -> non-pixi `which root` -> `.deps/root`.
    """
    env_cfg = getattr(config, "environment", None) if config else None
    if env_cfg:
        cand = getattr(env_cfg, "root_dir", None)
        if cand and Path(cand).is_dir():
            return str(cand)
        root_sh = getattr(env_cfg, "root_sh", None)
        if root_sh and Path(root_sh).is_file():
            return str(Path(root_sh).resolve().parent.parent)

    dot_env = load_dot_env()
    if dot_env.get("ROOTSYS") and Path(dot_env["ROOTSYS"]).is_dir():
        return dot_env["ROOTSYS"]

    deps_root = get_deps_dir() / "root"
    if deps_root.is_dir() and not is_pixi_or_conda_path(str(deps_root)):
        return str(deps_root)

    backup_root = os.environ.get("CONDA_BACKUP_ROOTSYS", "")
    if backup_root and Path(backup_root).is_dir() and not is_pixi_or_conda_path(backup_root):
        return backup_root

    env_root = os.environ.get("ROOTSYS", "")
    if env_root and not is_pixi_or_conda_path(env_root) and Path(env_root).is_dir():
        return env_root

    which_root = shutil.which("root")
    if which_root and not is_pixi_or_conda_path(which_root):
        root_prefix = Path(which_root).resolve().parent.parent
        if (root_prefix / "bin" / "thisroot.sh").is_file() and "root" in str(root_prefix).lower():
            return str(root_prefix)

    return str(deps_root)


def resolve_brufit(config: Optional[Any] = None) -> str:
    """
    Resolve BRUFIT directory via config override -> `.env` -> `.deps/brufit` -> `$BRUFIT`.
    """
    env_cfg = getattr(config, "environment", None) if config else None
    if env_cfg:
        cand = getattr(env_cfg, "brufit_dir", None)
        if cand and Path(cand).is_dir():
            return str(cand)

    dot_env = load_dot_env()
    if dot_env.get("BRUFIT") and Path(dot_env["BRUFIT"]).is_dir():
        return dot_env["BRUFIT"]

    deps_brufit = get_deps_dir() / "brufit"
    if deps_brufit.is_dir():
        return str(deps_brufit)

    env_brufit = os.environ.get("BRUFIT", "")
    if env_brufit and Path(env_brufit).is_dir():
        return env_brufit

    return str(deps_brufit)


def resolve_moments_main(config: Optional[Any] = None) -> str:
    """
    Resolve Moments directory (linear algebra `Moments`) via config override
    -> `.env` (`MOMENTS_MAIN`) -> `.deps/moments` -> `$MOMENTS_MAIN`.
    """
    env_cfg = getattr(config, "environment", None) if config else None
    if env_cfg:
        cand = getattr(env_cfg, "moments_main_dir", None)
        if cand and Path(cand).is_dir():
            return str(cand)

    dot_env = load_dot_env()
    if dot_env.get("MOMENTS_MAIN") and Path(dot_env["MOMENTS_MAIN"]).is_dir():
        return dot_env["MOMENTS_MAIN"]

    deps_moments = get_deps_dir() / "moments"
    if deps_moments.is_dir():
        return str(deps_moments)

    env_moments = os.environ.get("MOMENTS_MAIN", "")
    if env_moments and Path(env_moments).is_dir():
        return env_moments

    return str(deps_moments)


def get_root_binary(config: Optional[Any] = None) -> str:
    """Get the path to the external ROOT binary."""
    rootsys = resolve_rootsys(config)
    cand = Path(rootsys) / "bin" / "root"
    if cand.is_file() and os.access(cand, os.X_OK):
        return str(cand)

    which_root = shutil.which("root")
    if which_root and not is_pixi_or_conda_path(which_root):
        return which_root

    pixi_root = Path(sys.prefix) / "bin" / "root"
    if pixi_root.is_file() and os.access(pixi_root, os.X_OK):
        return str(pixi_root)
    if which_root and os.access(which_root, os.X_OK):
        return which_root

    return str(cand)


def filter_pixi_paths(path_str: str) -> str:
    """Filter out any pixi/conda directories from a colon-separated path string."""
    if not path_str:
        return ""
    parts = path_str.split(":")
    clean_parts = [p for p in parts if p and not is_pixi_or_conda_path(p)]
    return ":".join(clean_parts)


def get_clean_system_build_env() -> Dict[str, str]:
    """
    Build a scrubbed environment using host system compilers/libraries instead of
    Pixi/Conda toolchains, so source-built ROOT 6.36 and BruFit link cleanly against
    system ABI rather than `.pixi/envs/default/lib`.
    """
    env = os.environ.copy()
    env["PATH"] = filter_pixi_paths(env.get("PATH", "")) or "/usr/local/bin:/usr/bin:/bin"
    clean_ld = filter_pixi_paths(env.get("LD_LIBRARY_PATH", ""))
    if clean_ld:
        env["LD_LIBRARY_PATH"] = clean_ld
    else:
        env.pop("LD_LIBRARY_PATH", None)

    for var in (
        "CC",
        "CXX",
        "FC",
        "CPP",
        "AR",
        "AS",
        "LD",
        "NM",
        "OBJCOPY",
        "OBJDUMP",
        "RANLIB",
        "READELF",
        "SIZE",
        "STRINGS",
        "STRIP",
        "ADDR2LINE",
        "ELFEDIT",
        "GPROF",
        "GCC",
        "GXX",
        "GCC_AR",
        "GCC_NM",
        "GCC_RANLIB",
        "CC_FOR_BUILD",
        "CXX_FOR_BUILD",
        "CPP_FOR_BUILD",
        "HOST",
        "BUILD",
        "CONDA_TOOLCHAIN_HOST",
        "CONDA_TOOLCHAIN_BUILD",
        "CFLAGS",
        "CXXFLAGS",
        "CPPFLAGS",
        "FFLAGS",
        "FORTRANFLAGS",
        "LDFLAGS",
        "DEBUG_CFLAGS",
        "DEBUG_CXXFLAGS",
        "DEBUG_CPPFLAGS",
        "DEBUG_FFLAGS",
        "CMAKE_ARGS",
        "MESON_ARGS",
        "CMAKE_PREFIX_PATH",
        "PKG_CONFIG_PATH",
        "CONDA_PREFIX",
        "CONDA_DEFAULT_ENV",
        "CONDA_SHLVL",
        "CONDA_BACKUP_ROOTSYS",
        "_CONDA_PYTHON_SYSCONFIGDATA_NAME",
        "ROOTSYS",
        "ROOT_INCLUDE_PATH",
        "PYTHONPATH",
        "PYTHONHOME",
    ):
        env.pop(var, None)

    return env


def get_root_subprocess_env(config: Optional[Any] = None) -> Dict[str, str]:
    """
    Build environment variables for running ROOT macros.
    Ensures external ROOT 6.36 and BruFit take precedence and filters out
    Pixi's conda library paths (`LD_LIBRARY_PATH` and `PATH`) to avoid ABI mismatches.
    """
    env = os.environ.copy()
    rootsys = resolve_rootsys(config)
    brufit = resolve_brufit(config)
    repo_root = get_repo_root()

    env["ROOTSYS"] = rootsys
    env["BRUFIT"] = brufit
    env["MOMS2AMPS"] = str(repo_root)

    clean_path = filter_pixi_paths(env.get("PATH", ""))
    clean_ld = filter_pixi_paths(env.get("LD_LIBRARY_PATH", ""))

    rootsys_bin = str(Path(rootsys) / "bin")
    env["PATH"] = f"{rootsys_bin}:{clean_path}" if clean_path else rootsys_bin

    brufit_p = Path(brufit)
    brufit_ld = _brufit_lib_dirs(brufit_p) or [str(brufit_p / "lib")]
    ld_paths = [str(Path(rootsys) / "lib")] + brufit_ld
    if clean_ld:
        ld_paths.append(clean_ld)
    env["LD_LIBRARY_PATH"] = ":".join(ld_paths)

    brufit_inc = _brufit_include_dirs(brufit_p) or [str(brufit_p / "include")]
    inc_paths = [
        str(repo_root / "include"),
        str(repo_root / "macros"),
    ] + brufit_inc + [
        str(Path(rootsys) / "include"),
    ]
    existing_inc = filter_pixi_paths(env.get("ROOT_INCLUDE_PATH", ""))
    if existing_inc:
        inc_paths.append(existing_inc)
    env["ROOT_INCLUDE_PATH"] = ":".join(inc_paths)

    env["MPLCONFIGDIR"] = "/tmp"
    return env


def get_py39_env(
    mom2amp_dir: Optional[str] = None,
    moments_main_dir: Optional[str] = None,
) -> Dict[str, str]:
    """Construct an isolated environment for Python 3.9 + ROOT 6.28 (`Moments`)."""
    repo_root = Path(mom2amp_dir) if mom2amp_dir else get_repo_root()
    py39_env_dir = repo_root / ".pixi" / "envs" / "py39"
    if not (py39_env_dir / "bin" / "python").is_file():
        custom_py39 = os.environ.get("MOM2AMP_PY39_PYTHON", "")
        if custom_py39 and Path(custom_py39).is_file():
            py39_env_dir = Path(custom_py39).resolve().parent.parent

    resolved_moments = moments_main_dir or resolve_moments_main()
    env = os.environ.copy()
    for k in list(env.keys()):
        if k.startswith("ROOT"):
            env.pop(k, None)
    env["PATH"] = f"{py39_env_dir}/bin:/usr/bin:/bin"
    env["LD_LIBRARY_PATH"] = f"{py39_env_dir}/lib"
    env["PYTHONPATH"] = f"{resolved_moments}:{repo_root}/python"
    env["MOMENTS_MAIN"] = resolved_moments
    env["PYTHONNOUSERSITE"] = "1"
    env["MPLCONFIGDIR"] = "/tmp"
    return env


def find_py39_runner(
    mom2amp_dir: Optional[str] = None,
    moments_main_dir: Optional[str] = None,
) -> Tuple[List[str], Dict[str, str]]:
    """
    Locate the Python 3.9 / ROOT 6.28 command prefix for linear algebra (`Moments`).
    """
    repo_root = Path(mom2amp_dir) if mom2amp_dir else get_repo_root()
    env = get_py39_env(str(repo_root), moments_main_dir=moments_main_dir)

    py39_bin = repo_root / ".pixi" / "envs" / "py39" / "bin" / "python"
    if py39_bin.is_file():
        return [str(py39_bin)], env

    custom_py39 = os.environ.get("MOM2AMP_PY39_PYTHON", "")
    if custom_py39 and Path(custom_py39).is_file():
        return [custom_py39], env

    pixi_bin = shutil.which("pixi") or os.path.expanduser("~/.pixi/bin/pixi")
    manifest_path = repo_root / "pixi.toml"
    if pixi_bin and os.path.isfile(pixi_bin) and manifest_path.is_file():
        return [pixi_bin, "run", "--manifest-path", str(manifest_path), "-e", "py39", "python"], env

    raise RuntimeError(
        "Could not locate a valid Python 3.9 + ROOT 6.28 environment for `Moments` linear algebra.\n"
        "Run `pixi install -e py39` or `pixi run setup` to configure it."
    )


def init_environment() -> None:
    """
    Configure the current process environment when ROOT 6.36 and BruFit exist.
    Called automatically on package import in Python 3.12+; no-ops cleanly on
    paths that have not been configured yet so `pixi run setup` works cold.
    """
    if sys.version_info < (3, 10):
        return

    repo_root = get_repo_root()
    os.environ["MOMS2AMPS"] = str(repo_root)
    os.environ.setdefault("MPLCONFIGDIR", "/tmp")

    rootsys = resolve_rootsys()
    brufit = resolve_brufit()

    if rootsys and Path(rootsys).is_dir():
        os.environ["ROOTSYS"] = rootsys
        rootsys_bin = str(Path(rootsys) / "bin")
        current_path = os.environ.get("PATH", "")
        if Path(rootsys_bin).is_dir() and not current_path.startswith(rootsys_bin):
            os.environ["PATH"] = f"{rootsys_bin}:{current_path}" if current_path else rootsys_bin

    if brufit and Path(brufit).is_dir():
        os.environ["BRUFIT"] = brufit

    ld_additions: List[str] = []
    if rootsys and (Path(rootsys) / "lib").is_dir():
        ld_additions.append(str(Path(rootsys) / "lib"))
    if brufit and Path(brufit).is_dir():
        ld_additions.extend(_brufit_lib_dirs(Path(brufit)))

    if ld_additions:
        existing_parts = [p for p in os.environ.get("LD_LIBRARY_PATH", "").split(":") if p]
        merged = ld_additions + [p for p in existing_parts if p not in ld_additions]
        os.environ["LD_LIBRARY_PATH"] = ":".join(merged)
