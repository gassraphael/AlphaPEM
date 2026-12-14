# -*- coding: utf-8 -*-

# ============================================================
# FAILURE DIAGNOSTICS PER PARAMETER AND LEVEL
# ============================================================

"""
    run_failure_table(result) -> DataFrame

Tabulate the outcome of every simulated run for each parameter and each sweep level.

Each parameter is swept over `n_levels` equidistant levels of `[0, 1]`; level `1` is its lower bound and
the last level its upper bound. For each `(parameter, level)` pair, the table counts the runs over all
candidates and operating cases by outcome (see `RUN_STATUSES`).

Two rates are derived:
- `failure_rate`: share of runs without any usable point (`:invalid` or `:failed`), typically a DAE that
  cannot be initialised. These runs are lost for the sensitivity estimate.
- `truncation_rate`: share of runs that stopped before the last current of the grid (`:partial`),
  typically a safety stop at high current density. These runs are still used up to their last valid
  current.

Parameters
----------
result : ExtendedLocalSimulationResult
    Finished sensitivity simulations.

Returns
-------
DataFrame
    One row per `(parameter, level)` with the columns `parameter`, `level`, `unit_value`,
    `physical_value`, `n_runs`, `n_complete`, `n_partial`, `n_invalid`, `n_failed`, `failure_rate` and
    `truncation_rate` (rates are `NaN` when no run was recorded).

Raises
------
ArgumentError
    If the stored counts do not match the parameters and levels of the result.
"""
function run_failure_table(result::ExtendedLocalSimulationResult)::DataFrame
    # Preliminary checks
    counts = result.level_run_counts
    params = result.params
    levels = equidistant_levels(result.config.n_levels)
    size(counts) == (length(params), length(levels), length(RUN_STATUSES)) ||
        throw(ArgumentError("level_run_counts does not match the parameters and levels of the result"))

    # One row per (parameter, level)
    index = Dict(status => k for (k, status) in enumerate(RUN_STATUSES))
    table = DataFrame(parameter = Symbol[], level = Int[], unit_value = Float64[],
                      physical_value = Float64[], n_runs = Int[], n_complete = Int[],
                      n_partial = Int[], n_invalid = Int[], n_failed = Int[],
                      failure_rate = Float64[], truncation_rate = Float64[])
    for (parameter_index, parameter) in enumerate(params), (level_index, level) in enumerate(levels)
        by_status = counts[parameter_index, level_index, :]
        n_runs = sum(by_status)
        n_lost = by_status[index[:invalid]] + by_status[index[:failed]]
        push!(table, (
            parameter.name, level_index, level, Float64(from_unit(parameter, level)), n_runs,
            by_status[index[:complete]], by_status[index[:partial]],
            by_status[index[:invalid]], by_status[index[:failed]],
            n_runs == 0 ? NaN : n_lost / n_runs,
            n_runs == 0 ? NaN : by_status[index[:partial]] / n_runs))
    end
    return table
end


"""
    pathological_bounds(table; failure_rate_threshold=0.2, excess_threshold=0.1) -> DataFrame

Identify the parameters whose bounds make the simulations fail.

For each parameter, the failure rate at the lower bound (first level), at the upper bound (last level)
and over the interior levels are compared. The diagnosis is:
- `:all_levels`: the interior levels already fail at least `failure_rate_threshold` of the time. The
  cause is not the bounds of this parameter but the candidates or the operating cases;
- `:lower_bound`, `:upper_bound` or `:both_bounds`: a bound fails at least `failure_rate_threshold` of
  the time and at least `excess_threshold` more often than the interior levels, so narrowing that
  bound would remove the failures;
- `:ok`: no problem detected.

Parameters
----------
table : DataFrame
    Result of [`run_failure_table`](@ref).
failure_rate_threshold : Real, optional
    Failure rate from which a bound or the interior is considered problematic. Default `0.2`.
excess_threshold : Real, optional
    Minimum excess of a bound's failure rate over the interior one. Default `0.1`.

Returns
-------
DataFrame
    One row per parameter, sorted by decreasing worst failure rate, with the columns `parameter`,
    `diagnosis`, `lower_value`, `upper_value` (physical bounds), `lower_failure_rate`,
    `interior_failure_rate`, `upper_failure_rate`, `lower_truncation_rate`, `upper_truncation_rate`, and
    the rates of every level: `failure_rate_L1`, `failure_rate_L2`, ... and `truncation_rate_L1`, ...
    (level 1 is the lower bound, the last level the upper bound).
"""
function pathological_bounds(
    table::DataFrame;
    failure_rate_threshold::Real = 0.2,
    excess_threshold::Real = 0.1,
)::DataFrame
    # Pooled rate of the runs lost (no usable point) or truncated over a set of levels
    pooled(sub, column) = begin
        n_runs = sum(sub.n_runs)
        n_runs == 0 ? NaN : sum(sub[!, column]) / n_runs
    end
    rate_lost(sub) = begin
        n_runs = sum(sub.n_runs)
        n_runs == 0 ? NaN : (sum(sub.n_invalid) + sum(sub.n_failed)) / n_runs
    end

    result = DataFrame(parameter = Symbol[], lower_value = Float64[], upper_value = Float64[],
                       lower_failure_rate = Float64[], interior_failure_rate = Float64[],
                       upper_failure_rate = Float64[], lower_truncation_rate = Float64[],
                       upper_truncation_rate = Float64[], diagnosis = Symbol[])
    level_failure_rates = Vector{Vector{Float64}}()
    level_truncation_rates = Vector{Vector{Float64}}()
    for sub in groupby(table, :parameter)
        sub = sort(DataFrame(sub), :level)
        lower, upper = sub[1:1, :], sub[end:end, :]
        interior = sub[2:end-1, :]
        lower_rate, upper_rate, interior_rate = rate_lost(lower), rate_lost(upper), rate_lost(interior)

        # A bound is problematic if it fails often and clearly more than the interior levels
        is_bound_problem(rate) = isfinite(rate) && rate >= failure_rate_threshold &&
            (!isfinite(interior_rate) || rate - interior_rate >= excess_threshold)
        diagnosis = if isfinite(interior_rate) && interior_rate >= failure_rate_threshold
            :all_levels
        elseif is_bound_problem(lower_rate) && is_bound_problem(upper_rate)
            :both_bounds
        elseif is_bound_problem(lower_rate)
            :lower_bound
        elseif is_bound_problem(upper_rate)
            :upper_bound
        else
            :ok
        end
        push!(result, (sub.parameter[1], sub.physical_value[1], sub.physical_value[end],
                       lower_rate, interior_rate, upper_rate,
                       pooled(lower, :n_partial), pooled(upper, :n_partial), diagnosis))
        push!(level_failure_rates, Vector{Float64}(sub.failure_rate))
        push!(level_truncation_rates, Vector{Float64}(sub.truncation_rate))
    end

    # Rates of every level, one column per level, to see where along the sweep the runs fail
    n_levels = isempty(level_failure_rates) ? 0 : length(first(level_failure_rates))
    for level in 1:n_levels
        result[!, "failure_rate_L$level"] = [rates[level] for rates in level_failure_rates]
    end
    for level in 1:n_levels
        result[!, "truncation_rate_L$level"] = [rates[level] for rates in level_truncation_rates]
    end
    select!(result, :parameter, :diagnosis, Not([:parameter, :diagnosis]))

    # Worst offenders first; missing rates (no run recorded) sort last
    worst = [maximum(replace([r.lower_failure_rate, r.interior_failure_rate, r.upper_failure_rate],
                             NaN => 0.0)) for r in eachrow(result)]
    return result[sortperm(worst; rev = true), :]
end


"""
    export_failure_diagnostics(output_dir, bounds) -> Nothing

Write `failure_diagnostics.csv` in `output_dir`: one row per parameter with the diagnosis of its bounds
and its failure and truncation rates at every level.

Parameters
----------
output_dir : AbstractString
    Destination directory, created if needed.
bounds : DataFrame
    Result of [`pathological_bounds`](@ref).

Returns
-------
Nothing
"""
function export_failure_diagnostics(output_dir::AbstractString, bounds::DataFrame)::Nothing
    mkpath(output_dir)
    CSV.write(joinpath(output_dir, "failure_diagnostics.csv"), bounds)
    return nothing
end
