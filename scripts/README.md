# AlphaPEM Scripts
This directory contains utility scripts for running AlphaPEM, particularly on HPC (High Performance Computing) clusters.

## Shared Julia runtime
The cluster job scripts use `cluster_julia.sh` to read the required Julia version from the `julia_version` field in `Manifest.toml`. When Juliaup is available, the helper installs that version if needed and invokes it explicitly; otherwise, the Julia already on `PATH` must match. The cluster scripts instantiate the manifest rather than resolving a new dependency graph.

## Shared R runtime
The cluster job scripts use `cluster_r.sh` to locate and activate the existing Conda `r-env` environment, set `R_HOME`, and build RCall before precompilation. Install Miniforge and create `r-env` once on the login node; PBS jobs do not rely on interactive shell startup files such as `.bashrc`.

## `run_calibration_cluster.sh`
PBS (Portable Batch System) script that submits an AlphaPEM calibration job on a cluster. It prepares a temporary workspace, configures Python dependencies, runs the calibration module, and copies results back to the original project directory.

## `run_parameter_validity_cluster.sh`
PBS script that submits the parameter-validity-region analysis. It configures the R environment, runs the analysis, and copies results back to the original project directory.

## `run_extended_local_sensitivity_analysis_cluster.sh`
PBS script that submits the extended local sensitivity analysis (`examples/run_extended_local_sensitivity_analysis.jl`). It prepares a temporary workspace, runs the analysis, and synchronises the results, including the resume checkpoint, back to the project directory periodically and on SIGTERM. After a walltime stop, set `RESUME = true` in the example script and submit again.

## License
This script is part of AlphaPEM (BSD-3-Clause). The calibration module uses PyGAD (BSD-3-Clause); see `src/alphapem/parametrisation/LICENSE-BSD-3-CLAUSE` for details.
