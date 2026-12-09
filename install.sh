#!/usr/bin/env bash
# Official installer bootstrap for Moments2Amplitudes.
# 1. Installs Pixi if absent
# 2. Installs the default Python 3.12 Pixi environment (including editable `mom2amp`)
# 3. Launches guided setup (`pixi run setup`) for ROOT 6.36, BruFit, and Moments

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

download_pixi_installer() {
    local dest="$1"
    local urls=(
        "https://pixi.sh/install.sh"
        "https://github.com/prefix-dev/pixi/releases/latest/download/install.sh"
        "https://github.com/prefix-dev/pixi/releases/download/v0.86.0/install.sh"
    )
    local url
    for url in "${urls[@]}"; do
        echo "[*] Trying Pixi installer: ${url}"
        if command -v curl >/dev/null 2>&1; then
            if curl -fsSL "$url" -o "$dest"; then
                return 0
            fi
        elif command -v wget >/dev/null 2>&1; then
            if wget -qO "$dest" "$url"; then
                return 0
            fi
        fi
    done
    return 1
}

echo "======================================================================"
echo " Moments2Amplitudes Installer"
echo "======================================================================"

if ! PIXI_BIN="$(find_pixi)"; then
    echo "[*] Pixi not found. Installing Pixi..."
    if ! command -v curl >/dev/null 2>&1 && ! command -v wget >/dev/null 2>&1; then
        echo "[ERROR] Neither curl nor wget is available to install Pixi."
        echo "        Please install Pixi manually from https://pixi.sh/ and re-run ./install.sh."
        exit 1
    fi
    TMP_PIXI_INSTALLER="$(mktemp)"
    trap 'rm -f "${TMP_PIXI_INSTALLER:-}"' EXIT
    if ! download_pixi_installer "${TMP_PIXI_INSTALLER}"; then
        echo "[ERROR] Failed to download the Pixi installer from all configured URLs."
        echo "        Please install Pixi manually and re-run ./install.sh."
        exit 1
    fi
    bash "${TMP_PIXI_INSTALLER}"
    rm -f "${TMP_PIXI_INSTALLER}"
    export PATH="${HOME}/.pixi/bin:${PATH}"
    PIXI_BIN="$(find_pixi)" || {
        echo "[ERROR] Pixi installation finished, but 'pixi' was not found on PATH."
        exit 1
    }
fi

echo "[*] Using Pixi: ${PIXI_BIN}"
echo "[*] Installing Python 3.12 ('default') and Python 3.9 ('py39') Pixi environments..."
"${PIXI_BIN}" install --manifest-path "${REPO_ROOT}/pixi.toml"
"${PIXI_BIN}" install --manifest-path "${REPO_ROOT}/pixi.toml" -e py39

echo "[*] Launching guided environment setup ('pixi run setup')..."
exec "${PIXI_BIN}" run --manifest-path "${REPO_ROOT}/pixi.toml" setup "$@"
