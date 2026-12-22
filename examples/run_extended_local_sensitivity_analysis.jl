# -*- coding: utf-8 -*-

# Usage:
#   julia --project=. examples/run_extended_local_sensitivity_analysis.jl

import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

# ─────────────────────────────────────────────────────────────────────────────
# RUN TIME LIMIT
# ─────────────────────────────────────────────────────────────────────────────

const MAX_RUN_TIME_S = 60.0 # Wall-clock limit of one simulation (s); a slower run is stopped and counted as truncated.

# ─────────────────────────────────────────────────────────────────────────────
# THREADING
# ─────────────────────────────────────────────────────────────────────────────

const PARALLEL  = true
const N_THREADS = 0   # 0 → use all available cores

if PARALLEL
    n_desired = N_THREADS == 0 ? Sys.CPU_THREADS : min(N_THREADS, Sys.CPU_THREADS)
    if Threads.nthreads() < n_desired
        julia_bin = joinpath(Sys.BINDIR, "julia")
        project   = Base.active_project()
        script    = @__FILE__
        @info "Re-launching with $n_desired thread(s) (currently $(Threads.nthreads()))..."
        exit(run(`$julia_bin --threads=$n_desired --project=$project $script $ARGS`).exitcode)
    end
end

@info "Running with $(Threads.nthreads()) thread(s)."

# ─────────────────────────────────────────────────────────────────────────────
# IMPORTS
# ─────────────────────────────────────────────────────────────────────────────

using AlphaPEM.Application: wait_for_interactive_figures!
using AlphaPEM.Parametrisation.ExtendedLocalSensitivityAnalysis

# ─────────────────────────────────────────────────────────────────────────────
# CONFIGURATION
# ─────────────────────────────────────────────────────────────────────────────

const NB_GC = 1                    # Number of gas-channel nodes: 1 for 1D, >1 for 1D+1D.
const N_CANDIDATES = 2^12          # Sobol balance is guaranteed for a power-of-two sample size. A non-power-of-two edit is rounded up automatically.
const MAX_ACCEPTED_CANDIDATES = 50 # Accepted candidates simulated (the first ones in design order); `nothing` simulates all of them.
const N_OPERATING_CASES = 2^6      # Sobol operating cases in the operating-condition bounds. Rounded up to a power of two.
const N_LEVELS = 5                 # Equidistant levels per parameter used for each finite-difference sensitivity.
const CURRENT_DENSITY_GRID = Float64[
    0.0, 0.03, 0.05, 0.1, 0.2, 0.6, 1.0, 1.2, 1.5, 1.7, 1.9, 2.1, 2.3, 2.5
]
const OPERATING_BOUNDS_OVERRIDES = Dict{Symbol, Tuple{Float64, Float64, Symbol}}()
const RESUME = false # Resume an interrupted run from its checkpoint (the screening is not repeated).
const LOAD_SAVED_RESULT = false # Skip the simulations: reload the archived result of a previous run and only repeat the analysis.

cfg = ExtendedLocalSensitivityConfig(
    n_candidates = N_CANDIDATES,                                 # Sobol candidates generated before experimental screening.
    nb_gc = NB_GC,                                               # Gas-channel spatial resolution.
    n_levels = N_LEVELS,                                         # Levels per parameter of each local sensitivity (the first and last are the parameter bounds).
    n_operating_cases = N_OPERATING_CASES,                       # Sobol operating cases drawn in the six operating-condition bounds.
    current_density_grid = CURRENT_DENSITY_GRID,                 # Shared current-density points for every operating case (A/cm²).
    current_density_zones = copy(DEFAULT_CURRENT_DENSITY_ZONES), # Magnitude summaries by current range; copy before customizing zone boundaries.
    pressure_gap = 0.2e5,                                        # Exact pressure difference: Pa_des - Pc_des (Pa).
    operating_bounds_overrides = OPERATING_BOUNDS_OVERRIDES,     # Optional partial bound overrides; empty keeps framework defaults.
    base_operating_conditions = nothing,                         # Use selected fuel-cell nominal conditions as the base; swept fields vary, others stay nominal.
    sensitivity_threshold = 0.1,                                 # FIGURES AND THRESHOLD SELECTION: minimum median voltage-sensitivity magnitude for a parameter to count as non-negligible; a collinear pair needs both parameters above it, and the threshold selection keeps a retained parameter only if it reaches it. Each parameter is judged on its own.
    collinearity_threshold = 0.707,                              # FIGURES: collinearity index above which a pair is highlighted (angle below 45°).
    psi_th = 0.9,                                                # SUBSET SELECTION (both methods): median collinearity above which the less sensitive parameter of a pair is removed from the candidates.
    lambda_threshold = 1.0,                                      # ORTHOGONAL SELECTION: smallest Hessian eigenvalue required of the selected subset. Parameters are ranked by independent influence; the longest ranking prefix above this value is kept. It grows with the number of measurements.
    parallel = PARALLEL,                                         # Run independent simulations concurrently when several Julia threads exist.
    resume = RESUME,                                             # Continue from the checkpoint of an interrupted run.
    checkpoint_frequency = 10,                                   # Save the checkpoint every this many finished work units (0 disables it).
    save_result = true,                                          # Archive the complete result at the end so the analysis can be repeated without simulating.
    screening_datasets = [
        ScreeningDataset(:ZSW_nominal, 2024, :full),             # Candidate must match this experimental polarization curve.
        ScreeningDataset(:ZSW_Pa_1_61_Pc_1_41, 2024, :full),     # Candidate must also match this curve.
    ],                                                           # A candidate is retained only if it passes screening on every listed dataset.
    max_accepted_candidates = MAX_ACCEPTED_CANDIDATES,           # SIMULATION CAP: only the first accepted candidates are simulated; every candidate is still screened.
    max_run_time_s = MAX_RUN_TIME_S,                             # Wall-clock limit of one simulation (s).
    min_accepted_candidates = 50,                              # SCREENING GUARD: the run aborts if fewer candidates pass; the statistics over candidates would not be meaningful below.
)
validate_config(cfg)

# ─────────────────────────────────────────────────────────────────────────────
# RUN
# ─────────────────────────────────────────────────────────────────────────────

println("="^72)
println("  AlphaPEM — Extended Local Sensitivity Analysis")
println("="^72)

# Either simulate (or resume), or reload the archive and repeat only the analysis.
outcome = LOAD_SAVED_RESULT ?
    reanalyze_extended_local_sensitivity(cfg; interactive_figures=false) :
    run_extended_local_sensitivity_analysis(cfg; interactive_figures=false)

# ─────────────────────────────────────────────────────────────────────────────
# DISPLAY SUMMARY
# ─────────────────────────────────────────────────────────────────────────────

result, analysis = outcome.result, outcome.analysis
println()
println("─"^72)
println("  Results summary")
println("─"^72)
println("  Simulated candidates: $(length(result.candidates)) / $(length(outcome.records)) screened ($(count(r -> r.status == :accepted, outcome.records)) accepted)")
println("  Operating cases     : $(length(result.operating_cases))")
println("  Total execution time: $(round(result.execution_time / 3600; digits = 2)) h (including resumed runs if done)")
println("  Output directory    : $(cfg.output_dir)")
isempty(outcome.fixed_parameters) ||
    println("  Fixed parameters    : $(join(string.(outcome.fixed_parameters), ", "))")
println()
println("  Run outcomes        : ", join(("$(k) = $(result.run_status_counts[k])" for k in RUN_STATUSES), ", "))
flagged_bounds = outcome.analysis.pathological_bounds[outcome.analysis.pathological_bounds.diagnosis .!= :ok, :]
if isempty(flagged_bounds)
    println("  Pathological bounds : none detected")
else
    println("  Pathological bounds (details in failure_diagnostics.csv):")
    for row in eachrow(flagged_bounds)
        println("    $(rpad(row.parameter, 16)) $(rpad(row.diagnosis, 12)) failure rate: lower = $(round(row.lower_failure_rate; digits = 2)), interior = $(round(row.interior_failure_rate; digits = 2)), upper = $(round(row.upper_failure_rate; digits = 2))")
    end
end
println()
println("  Collinear pairs above thresholds : $(size(analysis.pairs, 1))")
println("  Removed by the collinearity filter (psi_th = $(cfg.psi_th)):")
for row in eachrow(analysis.collinearity_filter.removed)
    println("    $(rpad(row.removed, 16)) collinear with $(rpad(row.kept, 16)) (psi = $(round(row.psi_median; digits = 2)))")
end
println()
# Both selections are carried out on the parameters left by the collinearity filter.
threshold_selected = analysis.threshold_selection.selected
orthogonal_selected = analysis.orthogonal_selection.selected
println("  Threshold selection (median sensitivity >= $(cfg.sensitivity_threshold)): $(length(threshold_selected)) parameters")
println("    ", join(string.(threshold_selected), ", "))
println()
println("  Orthogonal selection (smallest Hessian eigenvalue >= $(cfg.lambda_threshold)): $(length(orthogonal_selected)) parameters")
println("    ", join(string.(orthogonal_selected), ", "))
println()
println("  Selected by both methods      : ", join(string.(intersect(threshold_selected, orthogonal_selected)), ", "))
println("  Selected by threshold only    : ", join(string.(setdiff(threshold_selected, orthogonal_selected)), ", "))
println("  Selected by orthogonal only   : ", join(string.(setdiff(orthogonal_selected, threshold_selected)), ", "))
println("="^72)

# In scripts, keep the browser page alive after all figures are complete.
wait_for_interactive_figures!(
    "Sensitivity figures are complete. Press Ctrl+C to close the browser plot server.")
