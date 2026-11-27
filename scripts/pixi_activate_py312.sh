#!/usr/bin/env bash
# Pixi activation hook for the default (Python 3.12) environment.
# Loads .env and canonical .deps/{root,brufit,moments} symlinks safely without
# injecting nonexistent paths when invoked before initial setup.

_PIXI_ACT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export MOMS2AMPS="${PIXI_PROJECT_ROOT:-$(cd "${_PIXI_ACT_DIR}/.." && pwd)}"
unset _PIXI_ACT_DIR

if [ -f "${MOMS2AMPS}/.env" ]; then
    set -a
    # shellcheck disable=SC1091
    source "${MOMS2AMPS}/.env"
    set +a
fi

if [ -z "${ROOTSYS:-}" ] && [ -d "${MOMS2AMPS}/.deps/root" ]; then
    export ROOTSYS="${MOMS2AMPS}/.deps/root"
fi

if [ -z "${BRUFIT:-}" ] && [ -d "${MOMS2AMPS}/.deps/brufit" ]; then
    export BRUFIT="${MOMS2AMPS}/.deps/brufit"
fi

if [ -z "${MOMENTS_MAIN:-}" ] && [ -d "${MOMS2AMPS}/.deps/moments" ]; then
    export MOMENTS_MAIN="${MOMS2AMPS}/.deps/moments"
fi

if [ -d "${MOMS2AMPS}/python" ]; then
    export PYTHONPATH="${MOMS2AMPS}/python${PYTHONPATH:+:${PYTHONPATH}}"
fi

if [ -n "${ROOTSYS:-}" ] && [ -d "${ROOTSYS}" ]; then
    if [ -d "${ROOTSYS}/bin" ]; then
        export PATH="${ROOTSYS}/bin:${PATH}"
    fi
    if [ -d "${ROOTSYS}/lib" ]; then
        export LD_LIBRARY_PATH="${ROOTSYS}/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
        export PYTHONPATH="${ROOTSYS}/lib${PYTHONPATH:+:${PYTHONPATH}}"
    fi
    if [ -d "${ROOTSYS}/include" ]; then
        export ROOT_INCLUDE_PATH="${ROOTSYS}/include${ROOT_INCLUDE_PATH:+:${ROOT_INCLUDE_PATH}}"
    fi
fi

if [ -n "${BRUFIT:-}" ] && [ -d "${BRUFIT}" ]; then
    for _bf_lib in "${BRUFIT}/install/lib64" "${BRUFIT}/install/lib" "${BRUFIT}/build/lib" "${BRUFIT}/lib"; do
        if [ -d "${_bf_lib}" ]; then
            export LD_LIBRARY_PATH="${_bf_lib}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
        fi
    done
    for _bf_inc in "${BRUFIT}/install/include" "${BRUFIT}/core" "${BRUFIT}/include" "${BRUFIT}/utility"; do
        if [ -d "${_bf_inc}" ]; then
            export ROOT_INCLUDE_PATH="${_bf_inc}${ROOT_INCLUDE_PATH:+:${ROOT_INCLUDE_PATH}}"
        fi
    done
    unset _bf_lib _bf_inc
fi

export ROOT_INCLUDE_PATH="${MOMS2AMPS}/include:${MOMS2AMPS}/macros${ROOT_INCLUDE_PATH:+:${ROOT_INCLUDE_PATH}}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp}"
