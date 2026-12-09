#!/bin/bash

# Keep the runtime aligned with Manifest.toml.
ALPHAPEM_JULIA_VERSION=""
JULIA_USE_JULIAUP=false

run_julia() {
    if [ "$JULIA_USE_JULIAUP" = true ]; then
        command julia "+$ALPHAPEM_JULIA_VERSION" "$@"
    else
        command julia "$@"
    fi
}

ensure_alphapem_julia() {
    local julia_version

    if [ ! -f Manifest.toml ]; then
        echo "[ERROR] Manifest.toml is missing; cannot determine the required Julia version."
        return 1
    fi
    ALPHAPEM_JULIA_VERSION=$(awk -F '"' '$1 ~ /^julia_version[[:space:]]*=/ { print $2; exit }' Manifest.toml)
    if [ -z "$ALPHAPEM_JULIA_VERSION" ]; then
        echo "[ERROR] Manifest.toml does not declare julia_version."
        return 1
    fi
    export ALPHAPEM_JULIA_VERSION

    if command -v juliaup >/dev/null 2>&1; then
        if ! juliaup status 2>/dev/null | awk -v channel="$ALPHAPEM_JULIA_VERSION" '$1 == channel { found=1 } END { exit !found }'; then
            echo "[INFO] Installing Julia $ALPHAPEM_JULIA_VERSION via Juliaup..."
            if ! juliaup add "$ALPHAPEM_JULIA_VERSION"; then
                echo "[ERROR] Could not install Julia $ALPHAPEM_JULIA_VERSION with Juliaup."
                return 1
            fi
        fi
        JULIA_USE_JULIAUP=true
    elif ! command -v julia >/dev/null 2>&1; then
        echo "[ERROR] Neither Juliaup nor Julia is available in PATH."
        return 1
    fi

    julia_version=$(run_julia --version) || {
        echo "[ERROR] Could not start Julia."
        return 1
    }
    if [ "$julia_version" != "julia version $ALPHAPEM_JULIA_VERSION" ]; then
        echo "[ERROR] Julia $ALPHAPEM_JULIA_VERSION is required; found: $julia_version"
        return 1
    fi
}
