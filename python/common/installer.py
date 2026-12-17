"""
Interactive & scripted dependency installer (`pixi run setup`) and pre-flight
diagnostics (`pixi run doctor`) for Moments2Amplitudes.

Supports:
  - Softlinking existing local ROOT 6.36, BruFit, and Moments installations into `.deps/`
  - Guided source build of the latest ROOT 6.36 LTS release matching BruFit requirements
  - Guided CMake build of BruFit against the resolved ROOT 6.36 installation
  - Guided setup of required `py39` Pixi environment + Moments (`main` branch) for linear algebra
  - Automatic `.env` generation, ACLiC library compilation, and environment verification
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from .environment import (
    _brufit_lib_dirs,
    filter_pixi_paths,
    get_clean_system_build_env,
    get_deps_dir,
    get_py39_env,
    get_repo_root,
    get_root_subprocess_env,
    is_pixi_or_conda_path,
    load_dot_env,
    resolve_brufit,
    resolve_moments_main,
    resolve_rootsys,
)

ROOT_GIT_URL = "https://github.com/root-project/root.git"
ROOT_DEFAULT_636_REF = "v6-36-14"
BRUFIT_GIT_URL = "https://github.com/dglazier/brufit.git"
BRUFIT_DEFAULT_BRANCH = "negative"
MOMENTS_GIT_URL = "https://github.com/bgrube/Moments.git"
MOMENTS_DEFAULT_BRANCH = "main"


@dataclass
class ValidationResult:
    """Validation outcome for an external dependency directory."""

    ok: bool
    path: str
    summary: str
    warnings: List[str] = field(default_factory=list)
    errors: List[str] = field(default_factory=list)
    details: Dict[str, str] = field(default_factory=dict)


@dataclass
class SetupOptions:
    """CLI / programmatic configuration options for `pixi run setup`."""

    root_dir: Optional[str] = None
    brufit_dir: Optional[str] = None
    moments_dir: Optional[str] = None
    root_tag: Optional[str] = None
    brufit_repo: str = BRUFIT_GIT_URL
    brufit_branch: str = BRUFIT_DEFAULT_BRANCH
    moments_repo: str = MOMENTS_GIT_URL
    moments_branch: str = MOMENTS_DEFAULT_BRANCH
    simd: str = "avx2"  # "avx2", "native", "none"
    cuda: Optional[bool] = None  # None = auto-detect & prompt
    build_missing: bool = False
    skip_compile: bool = False
    skip_doctor: bool = False
    jobs: Optional[int] = None
    yes: bool = False


def parse_root_tag_version(tag: str) -> Optional[Tuple[int, int, int]]:
    """Parse release tag such as `v6-36-08` into `(6, 36, 8)`; ignore `-rc*` tags."""
    m = re.fullmatch(r"v(\d+)-(\d+)-(\d+)", tag.strip())
    if not m:
        return None
    return (int(m.group(1)), int(m.group(2)), int(m.group(3)))


def select_latest_v636_tag(tags: Sequence[str]) -> Optional[str]:
    """Return the highest stable `v6-36-XX` tag from a sequence of git tag names."""
    best: Optional[Tuple[Tuple[int, int, int], str]] = None
    for raw in tags:
        clean = raw.strip().removeprefix("refs/tags/")
        parsed = parse_root_tag_version(clean)
        if parsed is None or parsed[0] != 6 or parsed[1] != 36:
            continue
        if best is None or parsed > best[0]:
            best = (parsed, clean)
    return best[1] if best else None


def resolve_latest_v636_ref(git_url: str = ROOT_GIT_URL) -> str:
    """
    Query upstream ROOT tags and return the latest stable `v6-36-XX` release tag,
    falling back to `ROOT_DEFAULT_636_REF` (`v6-36-14`) if remote tags are unreachable.
    """
    try:
        res = subprocess.run(
            ["git", "ls-remote", "--tags", "--refs", git_url, "v6-36-*"],
            capture_output=True,
            text=True,
            timeout=20,
            check=False,
        )
        if res.returncode == 0 and res.stdout:
            tags = [
                line.split("\t", 1)[1]
                for line in res.stdout.splitlines()
                if "\t" in line
            ]
            latest = select_latest_v636_tag(tags)
            if latest:
                return latest
    except Exception:
        pass
    return ROOT_DEFAULT_636_REF


def _resolve_system_compilers() -> Tuple[str, str]:
    """Locate host system C and C++ compilers outside Conda/Pixi."""
    clean_env = get_clean_system_build_env()
    cc = shutil.which("cc", path=clean_env.get("PATH", "")) or shutil.which("gcc", path=clean_env.get("PATH", "")) or "/usr/bin/cc"
    cxx = shutil.which("c++", path=clean_env.get("PATH", "")) or shutil.which("g++", path=clean_env.get("PATH", "")) or "/usr/bin/c++"
    return cc, cxx


def _find_python312_executable(repo_root: Optional[Path] = None) -> str:
    """Return Pixi Python 3.12 executable path if present, else current sys.executable."""
    root = repo_root or get_repo_root()
    cand = root / ".pixi" / "envs" / "default" / "bin" / "python"
    if cand.is_file():
        return str(cand)
    return sys.executable


def _simd_cxx_flag(simd: str) -> Optional[str]:
    """Map SIMD profile name to C++ compiler flag."""
    key = simd.strip().lower()
    if key == "avx2":
        return "-mavx2"
    if key == "native":
        return "-march=native"
    if key in ("none", "off", ""):
        return None
    raise ValueError(f"Unsupported SIMD mode '{simd}'. Expected 'avx2', 'native', or 'none'.")


def build_root_cmake_command(
    source_dir: Path,
    build_dir: Path,
    install_dir: Path,
    python_exe: str,
    simd: str = "avx2",
    cuda: bool = False,
    cc: Optional[str] = None,
    cxx: Optional[str] = None,
) -> List[str]:
    """
    Construct the CMake configure command for ROOT 6.36 LTS matching BruFit requirements
    (`C++17`, `MathMore`, `Minuit2`, `RooFit`, `PyROOT`, `VecCore`/`Vc`, and SIMD/CUDA flags).
    """
    sys_cc, sys_cxx = _resolve_system_compilers()
    cmd = [
        "cmake",
        "-S",
        str(source_dir),
        "-B",
        str(build_dir),
        f"-DCMAKE_INSTALL_PREFIX={install_dir}",
        f"-DCMAKE_C_COMPILER={cc or sys_cc}",
        f"-DCMAKE_CXX_COMPILER={cxx or sys_cxx}",
        "-DCMAKE_BUILD_TYPE=Release",
        "-DCMAKE_CXX_STANDARD=17",
        "-Dmathmore=ON",
        "-Droofit=ON",
        "-Dpyroot=ON",
        f"-DPython3_EXECUTABLE={python_exe}",
        "-Dveccore=ON",
        "-Dvc=ON",
        "-Dbuiltin_veccore=ON",
        "-Dbuiltin_vc=ON",
    ]
    cxx_flag = _simd_cxx_flag(simd)
    if cxx_flag:
        cmd.append(f"-DCMAKE_CXX_FLAGS={cxx_flag}")
    if cuda:
        cmd.append("-Dcuda=ON")
    return cmd


def build_brufit_cmake_command(
    brufit_dir: Path,
    simd: str = "avx2",
    cc: Optional[str] = None,
    cxx: Optional[str] = None,
) -> List[str]:
    """Construct the out-of-source CMake configure command for BruFit."""
    sys_cc, sys_cxx = _resolve_system_compilers()
    cmd = [
        "cmake",
        "-S",
        str(brufit_dir),
        "-B",
        str(brufit_dir / "build"),
        f"-DCMAKE_INSTALL_PREFIX={brufit_dir / 'install'}",
        f"-DCMAKE_C_COMPILER={cc or sys_cc}",
        f"-DCMAKE_CXX_COMPILER={cxx or sys_cxx}",
        "-DCMAKE_BUILD_TYPE=Release",
    ]
    cxx_flag = _simd_cxx_flag(simd)
    if cxx_flag:
        cmd.append(f"-DCMAKE_CXX_FLAGS={cxx_flag}")
    return cmd


def check_root_build_prerequisites() -> Tuple[bool, List[str], List[str]]:
    """
    Verify host tools and headers needed to compile ROOT 6.36 LTS from source.
    Returns `(ok, found_notes, missing_items)`.
    """
    env = get_clean_system_build_env()
    sys_path = env.get("PATH", "/usr/bin:/bin")
    notes: List[str] = []
    missing: List[str] = []

    for tool, label in (("git", "git"), ("cmake", "cmake (>= 3.16)"), ("c++", "C++17 compiler (g++/c++)")):
        found = shutil.which(tool, path=sys_path)
        if not found:
            missing.append(label)
        else:
            notes.append(f"{tool}: {found}")

    gsl_ok = bool(shutil.which("gsl-config", path=sys_path)) or any(
        Path(p).is_file() for p in ("/usr/include/gsl/gsl_sf.h", "/usr/local/include/gsl/gsl_sf.h")
    )
    if not gsl_ok:
        missing.append("GSL development headers (required for ROOT `-Dmathmore=ON`)")
    else:
        notes.append("GSL headers found")

    if not any(Path(p).is_file() for p in ("/usr/include/openssl/ssl.h", "/usr/local/include/openssl/ssl.h")):
        missing.append("OpenSSL development headers (`openssl-devel` / `libssl-dev`)")

    return (len(missing) == 0), notes, missing


def validate_root_installation(path_str: str | Path) -> ValidationResult:
    """Validate an existing ROOT installation directory for BruFit & Moments2Amplitudes."""
    raw = str(path_str).strip()
    if not raw:
        return ValidationResult(False, "", "Not provided", errors=["ROOT path is empty."])

    p = Path(os.path.expanduser(raw)).resolve()
    errors: List[str] = []
    warnings: List[str] = []
    details: Dict[str, str] = {}

    if not p.is_dir():
        return ValidationResult(False, str(p), f"Directory not found: {p}", errors=[f"Directory does not exist: {p}"])
    if is_pixi_or_conda_path(str(p)):
        warnings.append(f"Path appears inside Conda/Pixi ({p}); BruFit + ACLiC expect an external ROOT 6.36+ build.")

    thisroot = p / "bin" / "thisroot.sh"
    root_cfg = p / "bin" / "root-config"
    root_bin = p / "bin" / "root"
    if not thisroot.is_file():
        errors.append(f"Missing {thisroot}")
    if not root_bin.is_file():
        errors.append(f"Missing {root_bin}")

    if root_cfg.is_file():
        clean_env = get_clean_system_build_env()
        try:
            ver_res = subprocess.run(
                [str(root_cfg), "--version"],
                env=clean_env,
                capture_output=True,
                text=True,
                timeout=10,
                check=False,
            )
            ver_str = ver_res.stdout.strip()
            if ver_str:
                details["version"] = ver_str
                m = re.match(r"(\d+)\.(\d+)", ver_str)
                if m:
                    maj, min_v = int(m.group(1)), int(m.group(2))
                    if (maj, min_v) < (6, 36):
                        warnings.append(f"ROOT version {ver_str} is older than recommended LTS 6.36+.")
        except Exception as exc:
            warnings.append(f"Could not query root-config --version: {exc}")

        try:
            feat_res = subprocess.run(
                [str(root_cfg), "--features"],
                env=clean_env,
                capture_output=True,
                text=True,
                timeout=10,
                check=False,
            )
            features = set(feat_res.stdout.split())
            if features:
                for req in ("mathmore", "roofit", "pyroot"):
                    if req not in features:
                        errors.append(f"ROOT build lacks required feature '{req}'")
                has_minuit2 = ("minuit2" in features) or any(
                    list((p / lib_dir).glob("libMinuit2.*"))
                    for lib_dir in ("lib", "lib64")
                    if (p / lib_dir).is_dir()
                )
                if not has_minuit2:
                    errors.append("ROOT build lacks Minuit2 (`libMinuit2` not found and 'minuit2' missing in features)")
                details["cuda"] = "yes" if "cuda" in features else "no"
                details["simd"] = "yes" if ("vc" in features or "veccore" in features) else "no"
        except Exception:
            pass

    avx2_lib = p / "lib" / "libRooBatchCompute_AVX2.so"
    details["avx2_batch"] = "yes" if avx2_lib.is_file() else "no"

    ver_disp = details.get("version", "unknown version")
    summary = f"ROOT {ver_disp} ({p})"
    return ValidationResult(
        ok=(len(errors) == 0),
        path=str(p),
        summary=summary,
        warnings=warnings,
        errors=errors,
        details=details,
    )


def validate_brufit_installation(path_str: str | Path) -> ValidationResult:
    """Validate a BruFit checkout/install directory."""
    raw = str(path_str).strip()
    if not raw:
        return ValidationResult(False, "", "Not provided", errors=["BruFit path is empty."])

    p = Path(os.path.expanduser(raw)).resolve()
    errors: List[str] = []
    warnings: List[str] = []
    details: Dict[str, str] = {}

    if not p.is_dir():
        return ValidationResult(False, str(p), f"Directory not found: {p}", errors=[f"Directory does not exist: {p}"])

    load_bru = p / "macros" / "LoadBru.C"
    if not load_bru.is_file():
        errors.append(f"Missing BruFit macro: {load_bru}")

    lib_dirs = _brufit_lib_dirs(p)
    compiled_libs: List[Path] = []
    pcm_files: List[Path] = []
    for d in lib_dirs:
        dp = Path(d)
        compiled_libs.extend(dp.glob("*brufit*.so"))
        pcm_files.extend(dp.glob("*brufit*.pcm"))

    if not compiled_libs:
        if (p / "CMakeLists.txt").is_file():
            details["needs_build"] = "yes"
            errors.append(f"BruFit source found at {p}, but compiled libbrufit.so was not found in install/ or build/.")
        else:
            errors.append(f"No BruFit compiled libraries found under {p}/{{install/lib*,build/lib,lib}}.")
    elif not pcm_files:
        warnings.append("Found libbrufit.so without libbrufit_rdict.pcm (re-running cmake --build && cmake --install usually fixes this).")

    return ValidationResult(
        ok=(len(errors) == 0),
        path=str(p),
        summary=f"BruFit ({p})",
        warnings=warnings,
        errors=errors,
        details=details,
    )


def validate_moments_installation(path_str: str | Path) -> ValidationResult:
    """Validate a `Moments` linear-algebra repository checkout."""
    raw = str(path_str).strip()
    if not raw:
        return ValidationResult(False, "", "Not provided", errors=["Moments path is empty."])

    p = Path(os.path.expanduser(raw)).resolve()
    errors: List[str] = []
    warnings: List[str] = []

    if not p.is_dir():
        return ValidationResult(False, str(p), f"Directory not found: {p}", errors=[f"Directory does not exist: {p}"])

    basis_fn = p / "cpp" / "basisFunctions.C"
    moments_pkg = p / "moments"
    if not basis_fn.is_file():
        errors.append(f"Missing `cpp/basisFunctions.C` under {p}")
    if not moments_pkg.is_dir():
        errors.append(f"Missing `moments/` package directory under {p}")

    return ValidationResult(
        ok=(len(errors) == 0),
        path=str(p),
        summary=f"Moments ({p})",
        warnings=warnings,
        errors=errors,
    )


def create_dep_symlink(name: str, target: Path | str, repo_root: Optional[Path] = None) -> Path:
    """
    Create `.deps/<name>` softlink pointing to `target`.
    Uses a relative symlink if `target` sits inside `.deps/`, otherwise an absolute resolved path.
    Refuses to silently clobber a non-symlink directory containing files.
    """
    root = repo_root or get_repo_root()
    deps_dir = root / ".deps"
    deps_dir.mkdir(parents=True, exist_ok=True)
    link_path = deps_dir / name

    resolved_target = Path(os.path.expanduser(str(target))).resolve()
    if not resolved_target.exists():
        raise FileNotFoundError(f"Symlink target does not exist: {resolved_target}")
    if not link_path.is_symlink() and link_path.exists() and resolved_target == link_path.resolve():
        raise ValueError(f"Refusing self-referential symlink for {link_path}")

    if link_path.is_symlink() or link_path.is_file():
        link_path.unlink()
    elif link_path.is_dir():
        if any(link_path.iterdir()):
            raise RuntimeError(
                f"Cannot replace existing non-empty directory '{link_path}' with symlink to '{resolved_target}'. "
                f"Please move or remove '{link_path}' manually."
            )
        link_path.rmdir()

    try:
        rel = resolved_target.relative_to(deps_dir)
        os.symlink(str(rel), str(link_path))
    except ValueError:
        os.symlink(str(resolved_target), str(link_path))

    return link_path


def write_dot_env(
    rootsys: Optional[str],
    brufit: Optional[str],
    moments_main: Optional[str] = None,
    repo_root: Optional[Path] = None,
    backup_existing: bool = True,
) -> Path:
    """Write `.env` with resolved `ROOTSYS`, `BRUFIT`, and optional `MOMENTS_MAIN` entries."""
    root = repo_root or get_repo_root()
    env_path = root / ".env"

    existing = load_dot_env() if env_path.is_file() else {}
    lines = ["# Generated by `pixi run setup` (Moments2Amplitudes)"]
    final_vals = dict(existing)

    if rootsys:
        final_vals["ROOTSYS"] = rootsys
    if brufit:
        final_vals["BRUFIT"] = brufit
    if moments_main:
        final_vals["MOMENTS_MAIN"] = moments_main

    ordered_keys = ["ROOTSYS", "BRUFIT", "MOMENTS_MAIN"] + [
        k for k in final_vals.keys() if k not in ("ROOTSYS", "BRUFIT", "MOMENTS_MAIN")
    ]
    for k in ordered_keys:
        if final_vals.get(k):
            lines.append(f"{k}={final_vals[k]}")
    new_content = "\n".join(lines) + "\n"

    if env_path.is_file():
        old_content = env_path.read_text(encoding="utf-8")
        if old_content == new_content:
            return env_path
        if backup_existing:
            stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            bak_path = root / f".env.bak.{stamp}"
            shutil.copy2(env_path, bak_path)

    env_path.write_text(new_content, encoding="utf-8")
    return env_path


def install_global_cli_wrappers(
    repo_root: Optional[Path] = None,
    bin_dir: Optional[Path] = None,
) -> List[Path]:
    """Install standalone `momentfit` and `mom2amp` wrappers into ~/.local/bin."""
    root = (Path(repo_root) if repo_root else get_repo_root()).resolve()
    target_dir = Path(bin_dir) if bin_dir else (Path.home() / ".local" / "bin")
    target_dir.mkdir(parents=True, exist_ok=True)

    installed: List[Path] = []
    for cmd_name, module_name in (("momentfit", "momentfit.cli"), ("mom2amp", "mom2amp.cli")):
        wrapper_path = target_dir / cmd_name
        script = (
            "#!/usr/bin/env bash\n"
            "set -e\n"
            f'M2A_ROOT="{root}"\n'
            "unset ROOTSYS LD_LIBRARY_PATH PYTHONPATH\n"
            "export PYTHONNOUSERSITE=1\n"
            'export PIXI_PROJECT_ROOT="$M2A_ROOT"\n'
            'export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp}"\n'
            'export PATH="$M2A_ROOT/.pixi/envs/default/bin:$PATH"\n'
            "# shellcheck disable=SC1091\n"
            'source "$M2A_ROOT/scripts/pixi_activate_py312.sh"\n'
            f'exec "$M2A_ROOT/.pixi/envs/default/bin/python" -m {module_name} "$@"\n'
        )
        wrapper_path.write_text(script, encoding="utf-8")
        wrapper_path.chmod(0o755)
        installed.append(wrapper_path)
    return installed


def uninstall_global_cli_wrappers(
    repo_root: Optional[Path] = None,
    bin_dir: Optional[Path] = None,
    force: bool = False,
) -> List[Path]:
    """Remove global `momentfit` and `mom2amp` wrappers installed for this repo."""
    root = (Path(repo_root) if repo_root else get_repo_root()).resolve()
    target_dir = Path(bin_dir) if bin_dir else (Path.home() / ".local" / "bin")
    removed: List[Path] = []
    marker = f'M2A_ROOT="{root}"'

    for cmd_name in ("momentfit", "mom2amp"):
        wrapper_path = target_dir / cmd_name
        if not wrapper_path.exists() and not wrapper_path.is_symlink():
            continue
        if not force:
            try:
                content = wrapper_path.read_text(encoding="utf-8")
            except OSError:
                continue
            if marker not in content:
                continue
        wrapper_path.unlink()
        removed.append(wrapper_path)
    return removed


def run_uninstall(
    repo_root: Optional[Path] = None,
    bin_dir: Optional[Path] = None,
    remove_deps: bool = False,
    remove_env: bool = False,
    remove_build: bool = False,
    force: bool = False,
    yes: bool = False,
    input_fn: Callable[[str], str] = input,
) -> int:
    """Uninstall global CLI wrappers and optionally `.deps/` links, `.env`, and `.deps/build/`."""
    root = (Path(repo_root) if repo_root else get_repo_root()).resolve()
    print("=== Moments2Amplitudes Uninstaller ===")
    print(f"Repository: {root}")

    if not yes:
        ans = input_fn("Proceed with uninstall? [y/N]: ").strip().lower()
        if ans not in ("y", "yes"):
            print("Cancelled.")
            return 0

    removed_wrappers = uninstall_global_cli_wrappers(repo_root=root, bin_dir=bin_dir, force=force)
    if removed_wrappers:
        for wp in removed_wrappers:
            print(f"  [OK] Removed {wp}")
    else:
        print("  [SKIP] No matching global CLI wrappers found.")

    if remove_deps:
        deps_dir = get_deps_dir(root)
        for name in ("root", "brufit", "moments"):
            link = deps_dir / name
            if link.is_symlink() or link.exists():
                if link.is_symlink() or link.is_file():
                    link.unlink()
                else:
                    shutil.rmtree(link)
                print(f"  [OK] Removed {link}")

    if remove_env:
        env_path = root / ".env"
        if env_path.is_file():
            env_path.unlink()
            print(f"  [OK] Removed {env_path}")

    if remove_build:
        build_dir = get_deps_dir(root) / "build"
        if build_dir.exists():
            shutil.rmtree(build_dir)
            print(f"  [OK] Removed {build_dir}")

    print("[UNINSTALL COMPLETE]")
    return 0


def _detect_root_candidates(repo_root: Path) -> List[str]:
    """Return ordered list of likely local ROOT 6.36 installation paths."""
    cands: List[str] = []
    dot_env = load_dot_env()
    for raw in (
        dot_env.get("ROOTSYS"),
        str(repo_root / ".deps" / "root") if (repo_root / ".deps" / "root").is_dir() else None,
        os.environ.get("CONDA_BACKUP_ROOTSYS"),
        os.environ.get("ROOTSYS"),
    ):
        if raw and not is_pixi_or_conda_path(raw) and Path(raw).is_dir():
            cands.append(str(Path(raw).resolve()))

    clean_path = filter_pixi_paths(os.environ.get("PATH", ""))
    which_root = shutil.which("root", path=clean_path) if clean_path else None
    if which_root and not is_pixi_or_conda_path(which_root):
        prefix = Path(which_root).resolve().parent.parent
        if (prefix / "bin" / "thisroot.sh").is_file():
            cands.append(str(prefix))

    seen = set()
    return [c for c in cands if not (c in seen or seen.add(c))]


def _detect_dep_candidates(env_key: str, deps_name: str, repo_root: Path) -> List[str]:
    """Return existing local directory candidates for BruFit or Moments."""
    cands: List[str] = []
    dot_env = load_dot_env()
    for raw in (
        dot_env.get(env_key),
        str(repo_root / ".deps" / deps_name) if (repo_root / ".deps" / deps_name).is_dir() else None,
        os.environ.get(env_key),
    ):
        if raw and Path(raw).is_dir():
            cands.append(str(Path(raw).resolve()))

    seen = set()
    return [c for c in cands if not (c in seen or seen.add(c))]


def _run_step(cmd: Sequence[str], env: Optional[Dict[str, str]] = None, cwd: Optional[Path] = None) -> int:
    """Execute a subprocess streaming output directly to stdout/stderr."""
    print(f"  $ {' '.join(str(x) for x in cmd)}")
    res = subprocess.run(list(cmd), env=env, cwd=str(cwd) if cwd else None)
    return res.returncode


def _write_root_build_script(
    script_path: Path,
    ref: str,
    src_dir: Path,
    obj_dir: Path,
    install_dir: Path,
    cmake_cmd: Sequence[str],
    jobs: int,
) -> Path:
    """Generate a reproducible shell script for building ROOT 6.36 LTS from source."""
    script_path.parent.mkdir(parents=True, exist_ok=True)
    quoted_cmake = " ".join(f'"{arg}"' if " " in arg else arg for arg in cmake_cmd)
    lines = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        "",
        f'if [ ! -d "{src_dir}/.git" ]; then',
        f'  git clone --depth 1 --branch "{ref}" "{ROOT_GIT_URL}" "{src_dir}"',
        "fi",
        "",
        f'mkdir -p "{obj_dir}" "{install_dir}"',
        quoted_cmake,
        f'cmake --build "{obj_dir}" -- -j"{jobs}"',
        f'cmake --install "{obj_dir}"',
    ]
    script_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    os.chmod(script_path, 0o755)
    return script_path


def _install_root_source(
    repo_root: Path,
    opts: SetupOptions,
    input_fn: Callable[[str], str],
) -> Optional[str]:
    """Guide or execute source build of the latest ROOT 6.36 LTS release."""
    ok_prereqs, notes, missing = check_root_build_prerequisites()
    print("\n  [ROOT 6.36 Source Build Prerequisites]")
    for n in notes:
        print(f"    - OK: {n}")
    if not ok_prereqs:
        print("    [ERROR] Missing host prerequisites for ROOT 6.36 source build:")
        for item in missing:
            print(f"      * {item}")
        print("\n    Install dependencies before building ROOT:")
        print("      RHEL/AlmaLinux/ifarm: sudo dnf install git cmake gcc-c++ gsl-devel openssl-devel libX11-devel libXpm-devel libXft-devel libXext-devel")
        print("      Ubuntu/Debian:        sudo apt-get install git cmake g++ libgsl-dev libssl-dev libx11-dev libxpm-dev libxft-dev libxext-dev")
        return None

    ref = opts.root_tag or resolve_latest_v636_ref()
    print(f"  Resolved ROOT 6.36 LTS target: {ref}")

    simd = opts.simd
    clean_env = get_clean_system_build_env()
    has_nvcc = shutil.which("nvcc", path=clean_env.get("PATH", "")) is not None
    use_cuda = opts.cuda if opts.cuda is not None else False

    if not opts.yes and not opts.build_missing:
        simd_in = input_fn(f"  SIMD vectorization flag [avx2/native/none] (default: {simd}): ").strip().lower()
        if simd_in in ("avx2", "native", "none"):
            simd = simd_in
        if opts.cuda is None and has_nvcc:
            ans = input_fn("  CUDA toolkit (`nvcc`) detected. Enable `-Dcuda=ON`? [Y/n]: ").strip().lower()
            use_cuda = ans in ("", "y", "yes")

    build_base = repo_root / ".deps" / "build"
    src_dir = build_base / "root_src"
    obj_dir = build_base / "root_obj"
    install_dir = build_base / "root_install"
    python_exe = _find_python312_executable(repo_root)
    jobs = opts.jobs or max(1, (os.cpu_count() or 4) // 2)

    cmake_cmd = build_root_cmake_command(
        source_dir=src_dir,
        build_dir=obj_dir,
        install_dir=install_dir,
        python_exe=python_exe,
        simd=simd,
        cuda=use_cuda,
    )
    script_path = _write_root_build_script(
        build_base / "build_root_636.sh",
        ref=ref,
        src_dir=src_dir,
        obj_dir=obj_dir,
        install_dir=install_dir,
        cmake_cmd=cmake_cmd,
        jobs=jobs,
    )

    run_now = opts.build_missing
    if not opts.build_missing and not opts.yes:
        ans = input_fn("  Start cloning and compiling ROOT 6.36 now (typically 20-45 min)? [y/N]: ").strip().lower()
        run_now = ans in ("y", "yes")

    if not run_now:
        print(f"\n  [GUIDE] Saved reproducible ROOT 6.36 build script to: {script_path}")
        print(f"  Run it manually, then re-run `pixi run setup --root-dir {install_dir}`:")
        print(f"    bash {script_path}")
        return None

    build_base.mkdir(parents=True, exist_ok=True)
    if not (src_dir / ".git").is_dir():
        rc = _run_step(["git", "clone", "--depth", "1", "--branch", ref, ROOT_GIT_URL, str(src_dir)], env=clean_env)
        if rc != 0:
            return None

    obj_dir.mkdir(parents=True, exist_ok=True)
    install_dir.mkdir(parents=True, exist_ok=True)

    for step_cmd in (
        cmake_cmd,
        ["cmake", "--build", str(obj_dir), "--", f"-j{jobs}"],
        ["cmake", "--install", str(obj_dir)],
    ):
        if _run_step(step_cmd, env=clean_env) != 0:
            return None

    return str(install_dir)


def _install_brufit_source(
    repo_root: Path,
    rootsys: str,
    opts: SetupOptions,
    existing_src: Optional[Path] = None,
) -> Optional[str]:
    """Clone (unless `existing_src` provided) and compile BruFit against resolved `rootsys`."""
    brufit_dir = existing_src or (repo_root / ".deps" / "build" / "brufit")
    clean_env = get_clean_system_build_env()
    rootsys_p = Path(rootsys)
    clean_env["ROOTSYS"] = str(rootsys_p)
    clean_env["PATH"] = f"{rootsys_p / 'bin'}:{clean_env.get('PATH', '/usr/bin:/bin')}"
    clean_ld = clean_env.get("LD_LIBRARY_PATH", "")
    clean_env["LD_LIBRARY_PATH"] = f"{rootsys_p / 'lib'}:{clean_ld}" if clean_ld else str(rootsys_p / "lib")
    clean_env["CMAKE_PREFIX_PATH"] = str(rootsys_p)

    if not (brufit_dir / "CMakeLists.txt").is_file():
        brufit_dir.parent.mkdir(parents=True, exist_ok=True)
        rc = _run_step(
            ["git", "clone", "--branch", opts.brufit_branch, opts.brufit_repo, str(brufit_dir)],
            env=clean_env,
        )
        if rc != 0:
            return None

    jobs = opts.jobs or max(1, (os.cpu_count() or 4) // 2)
    cmake_cmd = build_brufit_cmake_command(brufit_dir, simd=opts.simd)
    build_cmd = ["cmake", "--build", str(brufit_dir / "build"), "--", f"-j{jobs}"]
    install_cmd = ["cmake", "--install", str(brufit_dir / "build")]

    for step_cmd in (cmake_cmd, build_cmd, install_cmd):
        if _run_step(step_cmd, env=clean_env) != 0:
            return None

    # BruFit README note: `.pcm` dictionary install can lag behind initial install target
    has_pcm = any(
        list((brufit_dir / "install" / sub).glob("*brufit*.pcm"))
        for sub in ("lib", "lib64")
        if (brufit_dir / "install" / sub).is_dir()
    )
    if not has_pcm:
        print("  [BruFit] `.pcm` dictionary missing after pass 1; re-running build/install pass...")
        _run_step(build_cmd, env=clean_env)
        _run_step(install_cmd, env=clean_env)

    return str(brufit_dir)


def _install_moments_source(repo_root: Path, opts: SetupOptions) -> Optional[str]:
    """Install Pixi `py39` environment (if missing) and clone `Moments` (`main` branch)."""
    pixi_bin = shutil.which("pixi") or os.path.expanduser("~/.pixi/bin/pixi")
    py39_py = repo_root / ".pixi" / "envs" / "py39" / "bin" / "python"
    if not py39_py.is_file():
        if pixi_bin and os.path.isfile(pixi_bin):
            print("  Installing Pixi `py39` environment for linear algebra `Moments`...")
            if _run_step([pixi_bin, "install", "--manifest-path", str(repo_root / "pixi.toml"), "-e", "py39"]) != 0:
                print("  [WARNING] `pixi install -e py39` failed; run it manually before Stage 1 linear algebra.")
        else:
            print("  [WARNING] `pixi` not found on PATH; run `pixi install -e py39` for Stage 1 linear algebra.")

    moments_dir = repo_root / ".deps" / "build" / "Moments"
    if not moments_dir.is_dir():
        moments_dir.parent.mkdir(parents=True, exist_ok=True)
        if _run_step(["git", "clone", "--branch", opts.moments_branch, opts.moments_repo, str(moments_dir)]) != 0:
            return None
    return str(moments_dir)


def _prompt_existing_or_install(
    label: str,
    candidates: List[str],
    validator: Callable[[str | Path], ValidationResult],
    opts: SetupOptions,
    input_fn: Callable[[str], str],
    explicit_dir: Optional[str] = None,
) -> Tuple[str, Optional[ValidationResult]]:
    """
    Resolve a dependency interactively or from CLI flag.
    Returns `(mode, ValidationResult | None)` where `mode` is `'local'`, `'install'`, or `'skip'`.
    """
    if explicit_dir:
        res = validator(explicit_dir)
        return ("local", res)

    default_cand = candidates[0] if candidates else ""
    if opts.yes:
        if default_cand:
            res = validator(default_cand)
            if res.ok:
                return ("local", res)
        return ("install" if opts.build_missing else "skip", None)

    print(f"\n--- Configuring {label} ---")
    for attempt in range(3):
        if default_cand and attempt == 0:
            print(f"  Detected candidate: {default_cand}")
            ans = input_fn(f"  Use existing local {label} path? ([Y]es / [n]ew install / path): ").strip()
            if ans == "" or ans.lower() in ("y", "yes"):
                res = validator(default_cand)
            elif ans.lower() in ("n", "no", "install"):
                return ("install", None)
            else:
                res = validator(ans)
        else:
            ans = input_fn(f"  Do you already have {label} installed locally? Enter path (or leave blank to guide install): ").strip()
            if not ans or ans.lower() in ("n", "no", "install"):
                return ("install", None)
            res = validator(ans)

        if res.ok or res.details.get("needs_build") == "yes":
            return ("local", res)
        for err in res.errors:
            print(f"  [ERROR] {err}")

    return ("local", res)


def run_setup(
    opts: Optional[SetupOptions] = None,
    input_fn: Callable[[str], str] = input,
    repo_root: Optional[Path] = None,
) -> int:
    """
    Execute guided `pixi run setup` workflow:
      1. Resolve/symlink or build ROOT 6.36 LTS -> `.deps/root`
      2. Resolve/symlink or build BruFit -> `.deps/brufit`
      3. Setup `py39` + resolve/symlink or clone Moments -> `.deps/moments`
      4. Write `.env`, compile ACLiC libraries, and run `pixi run doctor`
    """
    options = opts or SetupOptions()
    root = repo_root or get_repo_root()
    (root / ".deps").mkdir(parents=True, exist_ok=True)

    print("\n" + "=" * 70)
    print(" Moments2Amplitudes Official Environment Setup")
    print("=" * 70)

    resolved_root: Optional[str] = None
    resolved_brufit: Optional[str] = None
    resolved_moments: Optional[str] = None

    # 1. ROOT 6.36
    mode, vres = _prompt_existing_or_install(
        "ROOT 6.36+",
        _detect_root_candidates(root),
        validate_root_installation,
        options,
        input_fn,
        explicit_dir=options.root_dir,
    )
    if mode == "local" and vres is not None:
        if vres.ok:
            link = create_dep_symlink("root", vres.path, repo_root=root)
            resolved_root = vres.path
            print(f"  [OK] Linked {link.relative_to(root)} -> {vres.path}")
            for w in vres.warnings:
                print(f"  [WARN] {w}")
        else:
            for e in vres.errors:
                print(f"  [ERROR] {e}")
            return 1
    elif mode == "install":
        built_root = _install_root_source(root, options, input_fn)
        if built_root:
            link = create_dep_symlink("root", built_root, repo_root=root)
            resolved_root = str(Path(built_root).resolve())
            print(f"  [OK] Built and linked {link.relative_to(root)} -> {resolved_root}")

    # 2. BruFit
    mode, vres = _prompt_existing_or_install(
        "BruFit",
        _detect_dep_candidates("BRUFIT", "brufit", root),
        validate_brufit_installation,
        options,
        input_fn,
        explicit_dir=options.brufit_dir,
    )
    if mode == "local" and vres is not None:
        if vres.ok:
            link = create_dep_symlink("brufit", vres.path, repo_root=root)
            resolved_brufit = vres.path
            print(f"  [OK] Linked {link.relative_to(root)} -> {vres.path}")
        elif vres.details.get("needs_build") == "yes" and resolved_root:
            do_build = options.build_missing or (
                not options.yes and input_fn("  BruFit source is unbuilt. Compile it now against ROOT? [Y/n]: ").strip().lower() in ("", "y", "yes")
            )
            if do_build:
                built_bf = _install_brufit_source(root, resolved_root, options, existing_src=Path(vres.path))
                if built_bf:
                    link = create_dep_symlink("brufit", built_bf, repo_root=root)
                    resolved_brufit = str(Path(built_bf).resolve())
                    print(f"  [OK] Built and linked {link.relative_to(root)} -> {resolved_brufit}")
        if not resolved_brufit:
            for e in vres.errors:
                print(f"  [ERROR] {e}")
            return 1
    elif mode == "install":
        if not resolved_root:
            print("  [SKIP] BruFit build requires a working ROOT 6.36 installation first.")
        else:
            do_bf = options.build_missing or (
                not options.yes
                and input_fn(f"  Clone `{options.brufit_repo}` ({options.brufit_branch}) and compile BruFit now? [Y/n]: ").strip().lower() in ("", "y", "yes")
            )
            if do_bf:
                built_bf = _install_brufit_source(root, resolved_root, options)
                if not built_bf:
                    print("  [ERROR] BruFit build failed.")
                    return 1
                link = create_dep_symlink("brufit", built_bf, repo_root=root)
                resolved_brufit = str(Path(built_bf).resolve())
                print(f"  [OK] Built and linked {link.relative_to(root)} -> {resolved_brufit}")
            else:
                print(f"  [GUIDE] Clone & build BruFit (`{options.brufit_branch}`):")
                print(f"    git clone -b {options.brufit_branch} {options.brufit_repo} .deps/build/brufit")
                print("    source .deps/root/bin/thisroot.sh && cmake -S .deps/build/brufit -B .deps/build/brufit/build -DCMAKE_INSTALL_PREFIX=.deps/build/brufit/install")
                print("    cmake --build .deps/build/brufit/build -j && cmake --install .deps/build/brufit/build")

    # 3. Moments (Linear Algebra + Pixi `py39`)
    mode, vres = _prompt_existing_or_install(
        "Moments (Linear Algebra)",
        _detect_dep_candidates("MOMENTS_MAIN", "moments", root),
        validate_moments_installation,
        options,
        input_fn,
        explicit_dir=options.moments_dir,
    )
    if mode == "local" and vres is not None:
        if vres.ok:
            link = create_dep_symlink("moments", vres.path, repo_root=root)
            resolved_moments = vres.path
            print(f"  [OK] Linked {link.relative_to(root)} -> {vres.path}")
        else:
            for e in vres.errors:
                print(f"  [ERROR] {e}")
            return 1
        pixi_bin = shutil.which("pixi") or os.path.expanduser("~/.pixi/bin/pixi")
        if not (root / ".pixi" / "envs" / "py39" / "bin" / "python").is_file() and pixi_bin and os.path.isfile(pixi_bin):
            if options.build_missing or (not options.yes and input_fn("  Install Pixi `py39` env for Moments now? [Y/n]: ").strip().lower() in ("", "y", "yes")):
                _run_step([pixi_bin, "install", "--manifest-path", str(root / "pixi.toml"), "-e", "py39"])
    elif mode == "install":
        do_mom = options.build_missing or (
            not options.yes
            and input_fn(f"  Install Pixi `py39` and clone `{options.moments_repo}` ({options.moments_branch}) now? [Y/n]: ").strip().lower() in ("", "y", "yes")
        )
        if do_mom:
            cloned = _install_moments_source(root, options)
            if not cloned:
                print("  [ERROR] Cloning Moments failed.")
                return 1
            link = create_dep_symlink("moments", cloned, repo_root=root)
            resolved_moments = str(Path(cloned).resolve())
            print(f"  [OK] Cloned and linked {link.relative_to(root)} -> {resolved_moments}")
        else:
            print(f"  [GUIDE] pixi install -e py39 && git clone -b {options.moments_branch} {options.moments_repo} .deps/build/Moments")

    # 4. Write `.env`
    if resolved_root or resolved_brufit or resolved_moments:
        env_path = write_dot_env(resolved_root, resolved_brufit, resolved_moments, repo_root=root)
        print(f"\n  [OK] Updated {env_path}")

    # 5. Precompile ACLiC C++ libraries
    if not options.skip_compile and resolved_root and resolved_brufit:
        print("\n--- Precompiling ACLiC C++ libraries ---")
        try:
            from mom2amp.compiler import ensure_aclic_updated

            ensure_aclic_updated(force=True, repo_root=root)
        except Exception as exc:
            print(f"  [WARN] ACLiC precompilation failed: {exc}")
            print("  Inspect with `pixi run mom2amp compile --force`.")

    # 6. Install global CLI wrappers (`momentfit`, `mom2amp`) into ~/.local/bin
    print("\n--- Installing global CLI wrappers ---")
    try:
        wrappers = install_global_cli_wrappers(repo_root=root)
        for wp in wrappers:
            print(f"  [OK] Installed {wp}")
        path_entries = [os.path.normpath(p) for p in os.environ.get("PATH", "").split(os.pathsep) if p]
        if os.path.normpath(str(wrappers[0].parent)) not in path_entries:
            print(f"  [WARN] {wrappers[0].parent} is not in PATH; add it to run `momentfit` globally.")
    except Exception as exc:
        print(f"  [WARN] Could not install global CLI wrappers: {exc}")
    if not os.environ.get("M2A_SKIP_GLOBAL_WRAPPERS"):
        print("\n--- Installing global CLI wrappers ---")
        try:
            wrappers = install_global_cli_wrappers(repo_root=root)
            for wp in wrappers:
                print(f"  [OK] Installed {wp}")
            path_entries = [os.path.normpath(p) for p in os.environ.get("PATH", "").split(os.pathsep) if p]
            if os.path.normpath(str(wrappers[0].parent)) not in path_entries:
                print(f"  [WARN] {wrappers[0].parent} is not in PATH; add it to run `momentfit` globally.")
        except Exception as exc:
            print(f"  [WARN] Could not install global CLI wrappers: {exc}")

    # 7. Run `doctor`
    if not options.skip_doctor:
        return run_doctor(repo_root=root)

    return 0


def _run_doctor_check(
    cmd: Sequence[str],
    env: Dict[str, str],
    timeout: int,
) -> Tuple[int, str, bool]:
    """Run a doctor probe command without crashing on subprocess timeout."""
    try:
        res = subprocess.run(
            list(cmd),
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        return res.returncode, res.stdout, False
    except subprocess.TimeoutExpired:
        return 1, "", True


def run_doctor(repo_root: Optional[Path] = None) -> int:
    """
    Verify runtime readiness across Python dependencies, `.env`/`.deps/` symlinks,
    external ROOT 6.36 + Minuit2/RooFit/MathMore/PyROOT, BruFit, ACLiC libs,
    Pixi `py39` runtime, and `Moments`. Returns `0` when all checks pass, `1` otherwise.
    """
    root = repo_root or get_repo_root()
    print("\n" + "=" * 70)
    print(" Moments2Amplitudes Environment Doctor")
    print("=" * 70)
    failures: List[str] = []

    # 1. Python runtime dependencies
    missing_pkgs: List[str] = []
    for pkg in ("yaml", "numpy", "scipy", "matplotlib", "uproot", "pandas", "bidict", "wurlitzer", "threadpoolctl", "mplhep"):
        try:
            __import__(pkg)
        except Exception:
            missing_pkgs.append(pkg)
    if missing_pkgs:
        failures.append(f"Missing Python packages: {', '.join(missing_pkgs)}")
        print(f"  [FAIL] Python packages missing: {', '.join(missing_pkgs)}")
    else:
        print(f"  [OK]   Python {sys.version.split()[0]} dependencies present")

    # 2. Symlinks & `.env`
    env_file = root / ".env"
    print(f"  [{'OK' if env_file.is_file() else 'WARN'}]  .env: {env_file if env_file.is_file() else 'not found (using .deps/ or shell env)'}")
    for dep in ("root", "brufit", "moments"):
        lp = root / ".deps" / dep
        if lp.is_symlink():
            target = lp.resolve()
            status = "OK" if lp.exists() else "FAIL"
            if not lp.exists():
                failures.append(f"Broken symlink .deps/{dep} -> {target}")
            print(f"  [{status}]  .deps/{dep} -> {target}")
        elif lp.is_dir():
            print(f"  [OK]   .deps/{dep} (directory)")

    # 3. External ROOT 6.36
    rootsys = resolve_rootsys()
    rval = validate_root_installation(rootsys)
    if rval.ok:
        print(f"  [OK]   {rval.summary} (AVX2 batch: {rval.details.get('avx2_batch', 'no')}, CUDA: {rval.details.get('cuda', 'no')})")
        for w in rval.warnings:
            print(f"  [WARN] {w}")
    else:
        failures.extend(rval.errors)
        print(f"  [FAIL] ROOT: {'; '.join(rval.errors)}")

    # 4. External BruFit
    brufit = resolve_brufit()
    bval = validate_brufit_installation(brufit)
    if bval.ok:
        print(f"  [OK]   {bval.summary}")
        for w in bval.warnings:
            print(f"  [WARN] {w}")
    else:
        failures.extend(bval.errors)
        print(f"  [FAIL] BruFit: {'; '.join(bval.errors)}")

    # 5. Live ROOT + BruFit + PyROOT + ACLiC smoke check
    from mom2amp.compiler import is_aclic_updated

    aclic_ok, aclic_reason = is_aclic_updated(root)
    print(f"  [{'OK' if aclic_ok else 'WARN'}]  ACLiC C++ libraries: {'up-to-date' if aclic_ok else aclic_reason}")
    if rval.ok and bval.ok:
        root_env = get_root_subprocess_env()
        avx2_note = ""
        if rval.details.get("avx2_batch") == "yes":
            avx2_note = 'if (gSystem->Load("libRooBatchCompute_AVX2") < 0) gSystem->Exit(2); '
        macro_cmd = [
            str(Path(rootsys) / "bin" / "root"),
            "-l",
            "-b",
            "-q",
            "-e",
            f'{avx2_note}gROOT->ProcessLine(".x {brufit}/macros/LoadBru.C"); gSystem->Exit(TClass::GetClass("RooHSSphHarmonic") ? 0 : 1);',
        ]
        rc, _, timed_out = _run_doctor_check(macro_cmd, env=root_env, timeout=60)
        if rc == 0:
            print("  [OK]   ROOT + BruFit class load (`RooHSSphHarmonic`) passed")
        else:
            msg = "ROOT + BruFit class load (`RooHSSphHarmonic`) timed out" if timed_out else "ROOT failed to load BruFit (`RooHSSphHarmonic`)"
            failures.append(msg)
            print(f"  [FAIL] {msg}")

        # PyROOT import check under configured Python 3.12 executable
        py_exe = _find_python312_executable(root)
        pyroot_env = dict(root_env)
        py_lib = str(Path(rootsys) / "lib")
        pyroot_env["PYTHONPATH"] = f"{py_lib}:{pyroot_env.get('PYTHONPATH', '')}".rstrip(":")
        py_rc, py_out, py_timed_out = _run_doctor_check(
            [py_exe, "-c", "import ROOT; ROOT.gROOT.SetBatch(True); print(ROOT.gROOT.GetVersion())"],
            env=pyroot_env,
            timeout=60,
        )
        if py_rc == 0:
            print(f"  [OK]   PyROOT ({Path(py_exe).name}) -> ROOT {py_out.strip()}")
        else:
            msg = f"PyROOT import timed out with {py_exe}" if py_timed_out else f"PyROOT import failed with {py_exe}"
            failures.append(msg)
            print(f"  [FAIL] {msg}")

    # 6. Pixi `py39` runtime and `Moments` checkout (Stage 1 linear algebra)
    py39_bin = root / ".pixi" / "envs" / "py39" / "bin" / "python"
    if py39_bin.is_file():
        py39_env = get_py39_env(str(root))
        py39_rc, py39_out, py39_timed_out = _run_doctor_check(
            [str(py39_bin), "-c", "import ROOT, iminuit, spherical, py3nj; ROOT.gROOT.SetBatch(True); print(ROOT.gROOT.GetVersion())"],
            env=py39_env,
            timeout=120,
        )
        if py39_rc == 0:
            ver_out = (py39_out.strip().splitlines() or ["6.28"])[-1]
            print(f"  [OK]   Pixi `py39` runtime (ROOT {ver_out}, iminuit, spherical, py3nj)")
        else:
            msg = (
                "Pixi `py39` runtime import timed out"
                if py39_timed_out
                else "Pixi `py39` runtime failed to import ROOT/iminuit/spherical/py3nj"
            )
            failures.append(msg)
            print(f"  [FAIL] {msg}")
    else:
        msg = "Pixi `py39` environment not installed (run `pixi install -e py39`)"
        failures.append(msg)
        print(f"  [FAIL] {msg}")

    moments_dir = resolve_moments_main()
    mval = validate_moments_installation(moments_dir)
    if mval.ok:
        print(f"  [OK]   {mval.summary}")
    else:
        failures.extend(mval.errors)
        print(f"  [FAIL] Moments: {'; '.join(mval.errors)}")

    print("-" * 70)
    if failures:
        print(f"[DOCTOR FAILED] {len(failures)} issue(s) found. Run `pixi run setup` to repair.")
        return 1
    print("[DOCTOR PASSED] Environment is ready.")
    return 0


def _add_setup_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--root-dir", type=str, default=None, help="Existing ROOT 6.36+ installation directory to softlink")
    parser.add_argument("--brufit-dir", type=str, default=None, help="Existing BruFit directory to softlink")
    parser.add_argument("--moments-dir", type=str, default=None, help="Existing Moments directory to softlink")
    parser.add_argument("--root-tag", type=str, default=None, help="Explicit ROOT 6.36 git tag/branch (default: latest stable v6-36-XX)")
    parser.add_argument("--brufit-repo", type=str, default=BRUFIT_GIT_URL, help="BruFit git repository URL")
    parser.add_argument("--brufit-branch", type=str, default=BRUFIT_DEFAULT_BRANCH, help="BruFit git branch (default: master)")
    parser.add_argument("--moments-repo", type=str, default=MOMENTS_GIT_URL, help="Moments git repository URL")
    parser.add_argument("--moments-branch", type=str, default=MOMENTS_DEFAULT_BRANCH, help="Moments git branch (default: main)")
    parser.add_argument("--simd", choices=["avx2", "native", "none"], default="avx2", help="SIMD compiler flag for ROOT 6.36 & BruFit builds (default: avx2)")
    parser.add_argument("--cuda", action="store_true", help="Enable -Dcuda=ON when building ROOT 6.36 from source")
    parser.add_argument("--no-cuda", action="store_true", help="Disable CUDA when building ROOT 6.36 from source")
    parser.add_argument("--build-missing", action="store_true", help="Automatically build/clone missing components without prompting")
    parser.add_argument("--skip-compile", action="store_true", help="Skip ACLiC C++ compilation at the end of setup")
    parser.add_argument("--skip-doctor", action="store_true", help="Skip final `doctor` check")
    parser.add_argument("--jobs", "-j", type=int, default=None, help="Parallel build jobs for ROOT/BruFit compilation")
    parser.add_argument("--yes", "-y", action="store_true", help="Non-interactive mode using auto-detected paths or defaults")


def _run_setup_args(args: argparse.Namespace) -> int:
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
        brufit_repo=getattr(args, "brufit_repo", None) or BRUFIT_GIT_URL,
        brufit_branch=getattr(args, "brufit_branch", None) or BRUFIT_DEFAULT_BRANCH,
        moments_repo=getattr(args, "moments_repo", None) or MOMENTS_GIT_URL,
        moments_branch=getattr(args, "moments_branch", None) or MOMENTS_DEFAULT_BRANCH,
        simd=getattr(args, "simd", "avx2"),
        cuda=cuda_opt,
        build_missing=getattr(args, "build_missing", False),
        skip_compile=getattr(args, "skip_compile", False),
        skip_doctor=getattr(args, "skip_doctor", False),
        jobs=getattr(args, "jobs", None),
        yes=getattr(args, "yes", False),
    )
    return run_setup(opts)


def setup_cli(argv: Optional[Sequence[str]] = None) -> None:
    """Console entry point for `mom2amp-setup` / `pixi run setup`."""
    parser = argparse.ArgumentParser(
        prog="setup",
        description="Guided installer for ROOT 6.36, BruFit, Moments (`py39`), `.deps/` softlinks, and `.env`",
    )
    _add_setup_arguments(parser)
    args = parser.parse_args(argv)
    sys.exit(_run_setup_args(args))


def doctor_cli(argv: Optional[Sequence[str]] = None) -> None:
    """Console entry point for `mom2amp-doctor` / `pixi run doctor`."""
    parser = argparse.ArgumentParser(
        prog="doctor",
        description="Check Python, ROOT 6.36, BruFit, ACLiC, Pixi py39, and Moments readiness",
    )
    parser.parse_args(argv)
    sys.exit(run_doctor())


def uninstall_cli(argv: Optional[Sequence[str]] = None) -> None:
    """Console entry point for `pixi run uninstall`."""
    parser = argparse.ArgumentParser(
        prog="uninstall",
        description="Remove global CLI wrappers and optionally `.deps/` links, `.env`, and `.deps/build/`",
    )
    _add_uninstall_arguments(parser)
    args = parser.parse_args(argv)
    sys.exit(_run_uninstall_args(args))


def _add_uninstall_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--deps", action="store_true", help="Also remove `.deps/{root,brufit,moments}` links")
    parser.add_argument("--env", action="store_true", help="Also remove `.env`")
    parser.add_argument("--all", action="store_true", help="Remove wrappers, `.deps/` links, `.env`, and `.deps/build/`")
    parser.add_argument("--force", action="store_true", help="Remove wrappers even if they point to another repo")
    parser.add_argument("--yes", "-y", action="store_true", help="Non-interactive confirmation")


def _run_uninstall_args(args: argparse.Namespace) -> int:
    all_flag = getattr(args, "all", False)
    return run_uninstall(
        remove_deps=all_flag or getattr(args, "deps", False),
        remove_env=all_flag or getattr(args, "env", False),
        remove_build=all_flag,
        force=getattr(args, "force", False),
        yes=getattr(args, "yes", False),
    )


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Unified entry point (`python -m common.installer {setup,doctor,uninstall}`)."""
    parser = argparse.ArgumentParser(
        prog="python -m common.installer",
        description="Moments2Amplitudes environment installer and diagnostics",
    )
    subparsers = parser.add_subparsers(dest="command", help="Command to run")
    p_setup = subparsers.add_parser(
        "setup",
        help="Guided installer for ROOT 6.36, BruFit, Moments (`py39`), `.deps/` softlinks, and `.env`",
    )
    _add_setup_arguments(p_setup)
    subparsers.add_parser(
        "doctor",
        help="Check Python, ROOT 6.36, BruFit, ACLiC, Pixi py39, and Moments readiness",
    )
    p_uninstall = subparsers.add_parser(
        "uninstall",
        help="Remove global CLI wrappers and optionally `.deps/` links, `.env`, and `.deps/build/`",
    )
    _add_uninstall_arguments(p_uninstall)

    args = parser.parse_args(argv)
    if args.command == "setup":
        sys.exit(_run_setup_args(args))
    elif args.command == "doctor":
        sys.exit(run_doctor())
    elif args.command == "uninstall":
        sys.exit(_run_uninstall_args(args))
    parser.print_help()
    sys.exit(0)


if __name__ == "__main__":
    main()
