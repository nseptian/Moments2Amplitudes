#!/usr/bin/env bash
# Official installer bootstrap for Moments2Amplitudes.
# 1. Installs Pixi if absent
# 2. Installs the default Python 3.12 Pixi environment (including editable `mom2amp`)
# 3. Launches guided setup (`pixi run mom2amp setup`) for ROOT 6.36, BruFit, and Moments

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

find_pixi() {
    if command -v pixi >/dev/null 2>&1; then
        command -v pixi
        return 0
    fi
    if [ -x "${HOME}/.pixi/bin/pixi" ]; then
        echo "${HOME}/.pixi/bin/pixi"
        return 0
    fi
    return 1
}

echo "======================================================================"
echo " Moments2Amplitudes Installer"
echo "======================================================================"

if ! PIXI_BIN="$(find_pixi)"; then
    echo "[*] Pixi not found. Installing Pixi..."
    if command -v curl >/dev/null 2>&1; then
        curl -fsSL https://pixi.sh/install.sh | bash
    elif command -v wget >/dev/null 2>&1; then
        wget -qO- https://pixi.sh/install.sh | bash
    else
        echo "[ERROR] Neither curl nor wget is available to install Pixi."
        echo "        Please install Pixi manually from https://pixi.sh/ and re-run ./install.sh."
        exit 1
    fi
    export PATH="${HOME}/.pixi/bin:${PATH}"
    PIXI_BIN="$(find_pixi)" || {
        echo "[ERROR] Pixi installation finished, but `pixi` was not found on PATH."
        exit 1
    }
fi

echo "[*] Using Pixi: ${PIXI_BIN}"
echo "[*] Installing Python 3.12 (`default`) and Python 3.9 (`py39`) Pixi environments..."
"${PIXI_BIN}" install --manifest-path "${REPO_ROOT}/pixi.toml"
"${PIXI_BIN}" install --manifest-path "${REPO_ROOT}/pixi.toml" -e py39

echo "[*] Launching guided environment setup (`mom2amp setup`)..."
exec "${PIXI_BIN}" run --manifest-path "${REPO_ROOT}/pixi.toml" mom2amp setup "$@"
