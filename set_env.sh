#!/bin/bash
# Shell environment setup for Moments2Amplitudes.
# Loads `.env` and canonical `.deps/{root,brufit,moments}` symlinks if configured.

_ENV_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export MOMS2AMPS="${_ENV_SCRIPT_DIR}"
unset _ENV_SCRIPT_DIR

if [ -f "${MOMS2AMPS}/.env" ]; then
    set -a
    # shellcheck disable=SC1091
    source "${MOMS2AMPS}/.env"
    set +a
fi

if [ -z "${BRUFIT:-}" ] && [ -d "${MOMS2AMPS}/.deps/brufit" ]; then
    export BRUFIT="${MOMS2AMPS}/.deps/brufit"
fi

if [ -z "${ROOTSYS:-}" ] && [ -d "${MOMS2AMPS}/.deps/root" ]; then
    export ROOTSYS="${MOMS2AMPS}/.deps/root"
fi

if [ -z "${MOMENTS_MAIN:-}" ] && [ -d "${MOMS2AMPS}/.deps/moments" ]; then
    export MOMENTS_MAIN="${MOMS2AMPS}/.deps/moments"
fi

if [ -n "${ROOTSYS:-}" ] && [ -f "${ROOTSYS}/bin/thisroot.sh" ]; then
    # shellcheck disable=SC1091
    source "${ROOTSYS}/bin/thisroot.sh"
fi

if [ -n "${ROOTSYS:-}" ] && [ -d "${ROOTSYS}" ]; then
    [ -d "${ROOTSYS}/bin" ] && export PATH="${ROOTSYS}/bin:${PATH}"
    [ -d "${ROOTSYS}/lib" ] && export LD_LIBRARY_PATH="${ROOTSYS}/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
    [ -d "${ROOTSYS}/lib" ] && export PYTHONPATH="${ROOTSYS}/lib${PYTHONPATH:+:${PYTHONPATH}}"
    [ -d "${ROOTSYS}/include" ] && export ROOT_INCLUDE_PATH="${ROOTSYS}/include${ROOT_INCLUDE_PATH:+:${ROOT_INCLUDE_PATH}}"
fi

if [ -n "${BRUFIT:-}" ] && [ -d "${BRUFIT}" ]; then
    for _bf_lib in "${BRUFIT}/install/lib64" "${BRUFIT}/install/lib" "${BRUFIT}/build/lib" "${BRUFIT}/lib"; do
        [ -d "${_bf_lib}" ] && export LD_LIBRARY_PATH="${_bf_lib}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
    done
    for _bf_inc in "${BRUFIT}/install/include" "${BRUFIT}/core" "${BRUFIT}/include" "${BRUFIT}/utility"; do
        [ -d "${_bf_inc}" ] && export ROOT_INCLUDE_PATH="${_bf_inc}${ROOT_INCLUDE_PATH:+:${ROOT_INCLUDE_PATH}}"
    done
    unset _bf_lib _bf_inc
fi

export ROOT_INCLUDE_PATH="${MOMS2AMPS}/include:${MOMS2AMPS}/macros${ROOT_INCLUDE_PATH:+:${ROOT_INCLUDE_PATH}}"
export PYTHONPATH="${MOMS2AMPS}/python${PYTHONPATH:+:${PYTHONPATH}}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp}"
