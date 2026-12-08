#!/bin/bash
set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

if [ -f "${REPO_ROOT}/.env" ]; then
    set -a
    # shellcheck disable=SC1091
    source "${REPO_ROOT}/.env"
    set +a
fi

if ! command -v root &>/dev/null; then
    if [ -f "${REPO_ROOT}/.deps/root/bin/thisroot.sh" ]; then
        # shellcheck disable=SC1091
        source "${REPO_ROOT}/.deps/root/bin/thisroot.sh"
    fi
fi

if [ -z "${BRUFIT:-}" ] && [ -d "${REPO_ROOT}/.deps/brufit" ]; then
    export BRUFIT="${REPO_ROOT}/.deps/brufit"
fi

dir="$1"
savePath="$2"
outName="$3"

macroPath="${SCRIPT_DIR}/ExportCovarianceC.C"
if [ ! -f "$macroPath" ]; then
    if [ -f "${SCRIPT_DIR}/legacy/ExportCovarianceC.C" ]; then
        macroPath="${SCRIPT_DIR}/legacy/ExportCovarianceC.C"
    elif [ -f "${SCRIPT_DIR}/../macros/ExportCovarianceC.C" ]; then
        macroPath="${SCRIPT_DIR}/../macros/ExportCovarianceC.C"
    fi
fi

if [ -n "$outName" ]; then
    root -l -b -q "${macroPath}(\"${dir}\",\"${savePath}\",\"${outName}\")"
else
    root -l -b -q "${macroPath}(\"${dir}\")"
fi
