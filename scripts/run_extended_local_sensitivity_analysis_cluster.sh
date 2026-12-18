#!/bin/bash

#################################################################################
# AlphaPEM - HPC Cluster Extended Local Sensitivity Analysis Script
#################################################################################
#
# Description:
#   This PBS script launches the extended local sensitivity analysis of AlphaPEM
#   on an HPC (High Performance Computing) cluster. It configures the environment,
#   installs dependencies, copies the project to a temporary workspace, runs the
#   analysis, and copies results back.
#
# Usage:
#   qsub scripts/run_extended_local_sensitivity_analysis_cluster.sh
#
# Note:
#   - Adapt PBS parameters according to your cluster (ncpus, mem, walltime)
#   - The example driver script re-launches Julia with the desired thread count
#     when PARALLEL=true, but passing --threads=$NCPUS below avoids that restart.
#   - Results are written to results/extended_local_sensitivity by default (configured
#     in examples/run_extended_local_sensitivity_analysis.jl).
#   - The analysis is long. A checkpoint is written regularly and synchronised back
#     to the submission directory (periodically and on SIGTERM). If the walltime is
#     reached, set RESUME = true in examples/run_extended_local_sensitivity_analysis.jl
#     and submit the script again: the run continues from the checkpoint.
#   - When the simulations finish, the complete result is archived as
#     extended_local_sensitivity_result.jld2. Set LOAD_SAVED_RESULT = true in the
#     example script to repeat the analysis without simulating again.
#
# Author: Raphaël Gass
# License: BSD-3-Clause
#################################################################################


# **PBS (Portable Batch System) Configuration:**
# select: number of nodes to allocate
# ncpus: number of CPUs per node (adapt according to your cluster)
# mem: RAM memory allocated per node
#PBS -l select=1:ncpus=32:mem=88gb

# Maximum execution time on cluster (format HH:MM:SS)
#PBS -l walltime=90:00:00

# Standard output and error files
#PBS -o out_extended_local_sensitivity
#PBS -e err_extended_local_sensitivity

# Job name displayed in queue
#PBS -N AlphaPEM_extended_local_sensitivity

# Export environment variables to job
#PBS -V

# Queue name
#PBS -q longq

# Email address for notifications
#PBS -M raphael.gass@univ-reunion.fr

# Notification types: (b)eginning, (e)nd, (a)bortion
# Email sent for each of these states
#PBS -m bea


# **Job Information Display (for debugging):**
echo "================================================================================"
echo "              AlphaPEM Extended Local Sensitivity Analysis - Job Information"
echo "================================================================================"
echo -n 'Job is running on node: '; cat $PBS_NODEFILE
echo "--------------------------------------------------------------------------------"
echo "PBS: qsub launched from:       $PBS_O_HOST"
echo "PBS: originating queue:        $PBS_O_QUEUE"
echo "PBS: executing queue:          $PBS_QUEUE"
echo "PBS: working directory:        $PBS_O_WORKDIR"
echo "PBS: execution mode:           $PBS_ENVIRONMENT"
echo "PBS: job identifier:           $PBS_JOBID"
echo "PBS: job name:                 $PBS_JOBNAME"
echo "PBS: node file:                $PBS_NODEFILE"
echo "PBS: home directory:           $PBS_O_HOME"
echo "PBS: PATH:                     $PBS_O_PATH"
echo "================================================================================"
echo ""


# **Environment Preparation:**
# Pin HOME/USER to the values PBS captured at submission time.
#
# WORKAROUND for a cluster misconfiguration: two accounts share UID/GID 1149
# ("getent passwd 1149" returns both rgass and bthomont). PBS's MoM rebuilds HOME and
# USER on the compute node via getpwuid(), and which of the two entries wins depends on
# the node's resolution order — so HOME randomly lands on the *other* account's home
# directory (and "id" warns "cannot find name for GID 1149" because that GID has no
# group entry at all). PBS_O_HOME/PBS_O_LOGNAME were resolved on the login node, where
# the ordering is correct, so they are the trustworthy values.
#
# This matters far beyond cosmetics: the Julia depot (~/.julia), the pixi/CondaPkg cache
# and /gpfs/scratch/$USER all derive from these variables.
if [ -n "$PBS_O_HOME" ]; then
    export HOME="$PBS_O_HOME"
fi
if [ -n "$PBS_O_LOGNAME" ]; then
    export USER="$PBS_O_LOGNAME"
    export LOGNAME="$PBS_O_LOGNAME"
fi
echo "[INFO] HOME: $HOME"
echo "[INFO] USER: $USER"

# Fail fast rather than much further down if HOME is still unusable.
if [ ! -d "$HOME" ] || [ ! -w "$HOME" ]; then
    echo "[ERROR] HOME ('$HOME') is not a writable directory. Aborting job."
    exit 1
fi

# Change to submission directory
cd "$PBS_O_WORKDIR"

# Identify project structure
PROJECT_ROOT=$(pwd)                           # AlphaPEM project root
PROJECT_NAME=$(basename "$PROJECT_ROOT")      # Project name (AlphaPEM)

echo "[INFO] Project: $PROJECT_NAME"
echo "[INFO] Root: $PROJECT_ROOT"
echo ""

# Create temporary working directory
# (local home directory is often size-limited on clusters)
export PBS_TMPDIR=/gpfs/scratch/$USER/$PBS_JOBID
mkdir -p "$PBS_TMPDIR"
echo "[INFO] Temporary workspace created: $PBS_TMPDIR"

# Ensure the temporary workspace is removed even if the job fails or is killed.
trap 'echo "[INFO] Cleaning temporary workspace (trap)..."; rm -rf "$PBS_TMPDIR"' EXIT

# Clean up stale scratch directories left behind by previous (failed) jobs.
# Project copies can be large; without this they accumulate and fill scratch.
echo "[INFO] Removing scratch job directories older than 7 days..."
find "/gpfs/scratch/$USER" -maxdepth 1 -type d -name '[0-9]*.admin' -mtime +7 -print -exec rm -rf {} + 2>/dev/null || true
echo "[INFO] Stale scratch cleanup completed"

# Move the Julia depot to scratch as well. Package downloads, artifacts and
# precompiled caches go here instead of filling /gpfs/labos/le2p/rgass/.julia.
export JULIA_DEPOT_PATH="/gpfs/scratch/$USER/julia_depot"
mkdir -p "$JULIA_DEPOT_PATH"
echo "[INFO] Julia depot: $JULIA_DEPOT_PATH"

# Copy entire project to temporary directory, excluding .git (read-only objects cause cp errors)
echo "[INFO] Copying project to temporary workspace..."
rsync -a --exclude='.git' "$PROJECT_ROOT/" "$PBS_TMPDIR/$PROJECT_NAME/"
echo "[INFO] Copy completed."
echo ""

# Move to project copy
cd "$PBS_TMPDIR/$PROJECT_NAME"


# **Live Results Synchronization:**
# The job runs on a scratch copy; if it hits the PBS walltime, intermediate
# checkpoints written by Julia would be lost. Synchronize the results directory
# back to the submission directory periodically and on SIGTERM.

RESULTS_SRC="$PBS_TMPDIR/$PROJECT_NAME/results"
SYNC_PID=""

sync_results_back() {
    local reason="$1"
    if [ -d "$RESULTS_SRC" ]; then
        mkdir -p "$PROJECT_ROOT/results"
        rsync -a "$RESULTS_SRC/" "$PROJECT_ROOT/results/"
        echo "[INFO] [$reason] Results sync completed ($(date))"
    fi
}

start_periodic_sync() {
    (
        while true; do
            sleep 1800
            sync_results_back "periodic"
        done
    ) &
    SYNC_PID=$!
    echo "[INFO] Periodic results sync started (PID: $SYNC_PID, interval: 30 min)"
}

stop_periodic_sync() {
    if [ -n "$SYNC_PID" ] && kill -0 "$SYNC_PID" 2>/dev/null; then
        echo "[INFO] Stopping periodic results sync..."
        kill "$SYNC_PID" 2>/dev/null || true
        wait "$SYNC_PID" 2>/dev/null || true
    fi
    SYNC_PID=""
}


# **Conda/glibc Compatibility Workaround:**
# This cluster runs glibc 2.17 (CentOS 7), but conda-forge packages now require glibc >= 2.28.
# Setting CONDA_OVERRIDE_GLIBC=2.28 bypasses the virtual package version check so pixi can
# install modern Python and its dependencies.
export CONDA_OVERRIDE_GLIBC=2.28


# **Headless-Node Workarounds:**
# `#PBS -V` copies the submitting shell's whole environment to the compute node, DISPLAY
# included (typically DISPLAY=localhost:10.0, left over from an X11-forwarded SSH session).
# That display does not exist on the node. This job never draws on screen, so drop the
# variable.
unset DISPLAY

# Suppress the implicit precompilation pass that Pkg runs after each of its operations, so
# the Julia setup below stays explicit and ordered.
export JULIA_PKG_PRECOMPILE_AUTO=0


# **R Environment Setup:**
echo "================================================================================"
echo "              R Environment Setup"
echo "================================================================================"
source scripts/cluster_r.sh || exit 1
activate_alphapem_r || exit 1

# **Julia Environment Configuration:**
echo "================================================================================"
echo "              Julia Environment Configuration"
echo "================================================================================"

source scripts/cluster_julia.sh || exit 1
ensure_alphapem_julia || exit 1

julia_version=$(run_julia --version)
echo "[INFO] Using: $julia_version"

# Sanity check: the Julia depot filesystem must have enough free space for
# downloads, artifacts and precompiled caches (Makie/DifferentialEquations
# caches alone can be several GB).
available_gb=$(df -BG "$JULIA_DEPOT_PATH" | awk 'NR==2 {gsub(/G/,""); print $4}')
echo "[INFO] Free space in Julia depot filesystem: ${available_gb} GB"
if [ "${available_gb:-0}" -lt 10 ]; then
    echo "[ERROR] Less than 10 GB free in Julia depot filesystem (${available_gb} GB). Aborting."
    exit 1
fi

# Refresh the package registries before instantiating. The committed Manifest.toml pins
# versions (e.g. PureKLU 1.1.0) that a stale General clone on the cluster does not know
# about, which fails with "Unsatisfiable requirements detected".
echo "[INFO] Updating Julia registries..."
run_julia --project -e 'using Pkg; Pkg.Registry.update()'

# Instantiate strictly from the committed Manifest.toml.
# Do NOT call Pkg.resolve() here: it re-resolves the whole dependency graph against the
# registry and discards the known-good pinned versions shipped with the project.
echo "[INFO] Instantiating Julia project..."
run_julia --project -e 'using Pkg; Pkg.instantiate()'
if [ $? -ne 0 ]; then
    echo "[ERROR] Instantiation failed. Aborting job."
    exit 1
fi
echo "[INFO] Project instantiated successfully"

# RCall resolves the R installation at build time.
if ! build_alphapem_rcall; then
    echo "[ERROR] Pkg.build(\"RCall\") failed. Aborting job."
    exit 1
fi

# Precompile the whole environment: any failure is a real one and must stop the job.
echo "[INFO] Precompiling packages..."
run_julia --project -e 'using Pkg; Pkg.precompile()'
if [ $? -ne 0 ]; then
    echo "[ERROR] Precompilation failed. Aborting job."
    exit 1
fi

# Warm AlphaPEM's own cache and check the environment actually loads, before paying for
# the real run.
echo "[INFO] Warming AlphaPEM cache..."
run_julia --project -e 'using AlphaPEM'
if [ $? -ne 0 ]; then
    echo "[ERROR] AlphaPEM failed to load. Aborting job."
    exit 1
fi
echo "[INFO] Precompilation completed"
echo ""


# **Extended Local Sensitivity Analysis Execution:**
echo "================================================================================"
echo "              Launching AlphaPEM Extended Local Sensitivity Analysis"
echo "================================================================================"
echo "[INFO] Script: examples/run_extended_local_sensitivity_analysis.jl"
echo "[INFO] Execution start: $(date)"
echo "--------------------------------------------------------------------------------"
echo ""

# Launch the extended local sensitivity script.
# Count CPUs from PBS node file and explicitly set threads.
NCPUS=$(wc -l < $PBS_NODEFILE)

# PBS sends SIGTERM a few minutes before SIGKILL when walltime is reached.
# Intercept it to stop Julia cleanly and perform an emergency backup.
term_handler() {
    echo ""
    echo "[WARNING] SIGTERM received (likely approaching walltime limit)."
    echo "[WARNING] Initiating emergency results backup..."
    stop_periodic_sync
    kill -TERM "$JULIA_PID" 2>/dev/null || true
    wait "$JULIA_PID" 2>/dev/null || true
    sync_results_back "emergency"
    echo "[WARNING] Emergency backup completed. Exiting."
    exit 143
}
trap 'term_handler' TERM

# Start background periodic sync so intermediate checkpoints are preserved
start_periodic_sync

# Launch Julia in the background so the shell can react to SIGTERM
# Keep PDF autosaves, but prevent the interactive plot server from blocking job completion.
export ALPHAPEM_PLOT_BLOCK=false
echo "[INFO] Launching Julia..."
run_julia --threads=$NCPUS --project examples/run_extended_local_sensitivity_analysis.jl &
JULIA_PID=$!

wait "$JULIA_PID"
JULIA_EXIT=$?

stop_periodic_sync

echo ""
echo "[INFO] Julia exited with code $JULIA_EXIT"
echo "--------------------------------------------------------------------------------"
echo "[INFO] Execution end: $(date)"
echo "================================================================================"
echo ""


# **Results Backup:**
echo "================================================================================"
echo "              Results Backup"
echo "================================================================================"

# One last sync of the results directory to catch any writes since the last
# periodic sync (especially important if Julia exited very recently).
sync_results_back "final"

# Copy results back to original directory.
# Excluded: .git (read-only objects cause permission errors) and the root Project.toml /
# Manifest.toml, which must not leak back into the repository.
echo "[INFO] Copying full project tree to original directory..."
cd "$PBS_TMPDIR/$PROJECT_NAME"
rsync -a --exclude='.git' --exclude='/Project.toml' --exclude='/Manifest.toml' . "$PROJECT_ROOT/"
echo "[INFO] Full project copy completed"

# Return to original directory
cd "$PBS_O_WORKDIR"

# Clean up temporary directory (trap already provides a safety net earlier in
# the script, so disable it here to avoid a duplicate cleanup pass on exit).
echo "[INFO] Cleaning temporary workspace..."
trap - EXIT
rm -rf "$PBS_TMPDIR"
echo "[INFO] Cleanup completed"

echo "================================================================================"
# Return Julia's status so PBS does not report a failed analysis as successful.
if [ "$JULIA_EXIT" -eq 0 ]; then
    echo "Job completed successfully"
else
    echo "Job failed with Julia exit code $JULIA_EXIT"
fi
echo "================================================================================"

exit "$JULIA_EXIT"
