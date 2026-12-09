#!/bin/bash

activate_alphapem_r() {
    local conda_root=""
    local candidate
    local candidates=(
        "${ALPHAPEM_CONDA_ROOT:-}"
        "$HOME/miniforge3"
        "${PBS_O_HOME:+$PBS_O_HOME/miniforge3}"
        "$HOME/miniconda3"
        "${PBS_O_HOME:+$PBS_O_HOME/miniconda3}"
    )

    for candidate in "${candidates[@]}"; do
        if [ -n "$candidate" ] && [ -f "$candidate/etc/profile.d/conda.sh" ]; then
            conda_root="$candidate"
            break
        fi
    done
    if [ -z "$conda_root" ] && command -v conda >/dev/null 2>&1; then
        conda_root=$(conda info --base 2>/dev/null) || conda_root=""
    fi

    if [ -z "$conda_root" ] || [ ! -f "$conda_root/etc/profile.d/conda.sh" ]; then
        echo "[ERROR] Could not locate Miniforge/Conda (checked ALPHAPEM_CONDA_ROOT and user homes)."
        echo "[ERROR] Install Miniforge and create the r-env environment, or set ALPHAPEM_CONDA_ROOT."
        return 1
    fi
    echo "[INFO] Conda base: $conda_root"

    if ! source "$conda_root/etc/profile.d/conda.sh"; then
        echo "[ERROR] Could not load Conda from $conda_root."
        return 1
    fi
    if ! conda activate r-env; then
        echo "[ERROR] Could not activate the 'r-env' environment under $conda_root."
        conda env list 2>&1 | sed 's/^/[ERROR]   /'
        return 1
    fi

    if ! command -v R >/dev/null 2>&1 || ! command -v Rscript >/dev/null 2>&1; then
        echo "[ERROR] R and Rscript must be available after activating 'r-env'."
        return 1
    fi
    R_HOME=$(R RHOME) || {
        echo "[ERROR] Could not determine R_HOME using 'R RHOME'."
        return 1
    }
    if [ ! -d "$R_HOME" ]; then
        echo "[ERROR] R reported an invalid R_HOME: $R_HOME"
        return 1
    fi

    export R_HOME
    echo "[INFO] Using R: $(Rscript --version 2>&1)"
    echo "[INFO] R_HOME: $R_HOME"
}

build_alphapem_rcall() {
    local lock_file="/gpfs/scratch/$USER/alphapem_rcall_build.lock"
    local lock_fd
    local build_status

    mkdir -p "$(dirname "$lock_file")" || return 1
    exec {lock_fd}>"$lock_file" || {
        echo "[ERROR] Could not open the RCall build lock: $lock_file"
        return 1
    }

    echo "[INFO] Waiting for the shared RCall build lock..."
    if ! flock "$lock_fd"; then
        echo "[ERROR] Could not acquire the RCall build lock."
        exec {lock_fd}>&-
        return 1
    fi

    echo "[INFO] Building RCall against r-env..."
    run_julia --project -e 'using Pkg; Pkg.build("RCall")'
    build_status=$?

    flock -u "$lock_fd"
    exec {lock_fd}>&-
    return "$build_status"
}
