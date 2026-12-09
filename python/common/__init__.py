"""
Shared infrastructure utilities for Moments2Amplitudes (`mom2amp` and `momentfit`).
"""

from __future__ import annotations

from .environment import (
    DEFAULT_BRUFIT,
    DEFAULT_MOMENTS_MAIN,
    DEFAULT_ROOTSYS,
    find_py39_runner,
    get_default_max_workers,
    get_deps_dir,
    get_py39_env,
    get_repo_root,
    get_root_binary,
    get_root_subprocess_env,
    init_environment,
    is_pixi_or_conda_path,
    load_dot_env,
    resolve_brufit,
    resolve_moments_main,
    resolve_rootsys,
)
from .utils import (
    format_particle_latex,
    format_system_mass_label,
    format_system_particles_latex,
    parse_t_bin_from_string,
)

__all__ = [
    "DEFAULT_BRUFIT",
    "DEFAULT_MOMENTS_MAIN",
    "DEFAULT_ROOTSYS",
    "find_py39_runner",
    "get_default_max_workers",
    "get_deps_dir",
    "get_py39_env",
    "get_repo_root",
    "get_root_binary",
    "get_root_subprocess_env",
    "init_environment",
    "is_pixi_or_conda_path",
    "load_dot_env",
    "resolve_brufit",
    "resolve_moments_main",
    "resolve_rootsys",
    "format_particle_latex",
    "format_system_mass_label",
    "format_system_particles_latex",
    "parse_t_bin_from_string",
]
