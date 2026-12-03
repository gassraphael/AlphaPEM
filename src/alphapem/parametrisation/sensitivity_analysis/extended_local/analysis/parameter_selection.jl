# -*- coding: utf-8 -*-

# ============================================================
# PARAMETER-SUBSET SELECTION: COLLINEARITY FILTER
# ============================================================

"""
    CollinearityFilterResult

Outcome of [`filter_collinear_parameters`](@ref).

# Fields
- `retained::Vector{Symbol}`: Names of the parameters kept in the candidate list, in `params` order.
- `removed::DataFrame`: One row per removed parameter, with columns `removed`, `kept` (the partner
  it was collinear with), `psi_median`, `s_removed` and `s_kept` (median sensitivity magnitudes).
"""
struct CollinearityFilterResult
    retained::Vector{Symbol}
    removed::DataFrame
end


"""
    filter_collinear_parameters(summary, params; psi_th=0.9)
        -> CollinearityFilterResult

Remove strongly collinear parameters from the candidate list (eq. 1-2 of the reference below).

Pairs are examined by decreasing median collinearity `ψ_ij`. Whenever `ψ_ij` exceeds the
threshold and both parameters are still in the list, the one with the smaller median sensitivity
magnitude is removed. A parameter that has already been removed no longer takes part in any pair.
A `NaN` magnitude is treated as the weakest possible, so the parameter is removed first.

This threshold is a selection threshold, distinct from the graphical `collinearity_threshold`
used to highlight pairs in the collinearity figure.

Parameters
----------
summary : CollinearitySummary
    Result of [`collinearity_summary`](@ref).
params : Vector{ParameterBound}
    Analysed parameters in summary order.
psi_th : Real, optional
    Median collinearity above which the weaker parameter of a pair is removed. Default is `0.9`
    (Goshtasbi et al.).

Returns
-------
CollinearityFilterResult
    Retained parameter names and the table of removed parameters.

Raises
------
ArgumentError
    If the threshold is not in `(0, 1)` or `summary` does not match `params`.

References
----------
A. Goshtasbi, J. Chen, J. R. Waldecker, S. Hirano, and T. Ersal, "Effective parameterization of pem
fuel cell models—part ii: Robust parameter subset selection, robust optimal experimental design,
and multi-step parameter identification algorithm," Journal of The Electrochemical Society,
vol. 167, p. 044505, Mar. 2020.
"""
function filter_collinear_parameters(
    summary::CollinearitySummary,
    params::Vector{ParameterBound};
    psi_th::Real = 0.9,
)::CollinearityFilterResult
    # Preliminary checks
    n_params = length(params)
    0.0 < psi_th < 1.0 ||
        throw(ArgumentError("psi_th must lie in (0, 1)"))
    size(summary.median_collinearity) == (n_params, n_params) &&
        length(summary.sensitivity_median) == n_params ||
        throw(ArgumentError("summary does not match params"))

    # Strongly collinear pairs, strongest first
    strength(s) = isfinite(s) ? s : -Inf
    pairs = [(i, j) for i in 1:n_params for j in (i + 1):n_params
             if isfinite(summary.median_collinearity[i, j]) &&
                summary.median_collinearity[i, j] > psi_th]
    sort!(pairs; by = p -> summary.median_collinearity[p...], rev = true)

    # Remove the weaker parameter of each pair still fully present
    active = trues(n_params)
    rows = NamedTuple[]
    for (i, j) in pairs
        active[i] && active[j] || continue
        weak, strong = strength(summary.sensitivity_median[i]) <= strength(summary.sensitivity_median[j]) ?
                       (i, j) : (j, i)
        active[weak] = false
        push!(rows, (removed = params[weak].name, kept = params[strong].name,
                     psi_median = summary.median_collinearity[i, j],
                     s_removed = summary.sensitivity_median[weak],
                     s_kept = summary.sensitivity_median[strong]))
    end

    removed = DataFrame(
        removed = Symbol[r.removed for r in rows], kept = Symbol[r.kept for r in rows],
        psi_median = Float64[r.psi_median for r in rows],
        s_removed = Float64[r.s_removed for r in rows],
        s_kept = Float64[r.s_kept for r in rows])
    return CollinearityFilterResult(Symbol[p.name for p in params[active]], removed)
end


# ============================================================
# PARAMETER-SUBSET SELECTION: SENSITIVITY THRESHOLD
# ============================================================

"""
    select_parameters_by_sensitivity(summary, params, retained; sensitivity_threshold=0.1)
        -> NamedTuple{(:selected, :below_threshold)}

Select, among the retained parameters, those whose median sensitivity reaches a threshold.

In plain terms: once the redundant parameters have been removed by filter_collinear_parameters,
every remaining parameter is kept if the voltage reacts strongly enough to it
(median RMS sensitivity magnitude over the sampled points), and discarded
otherwise. A parameter with a non-finite median magnitude is discarded.

This is the simple selection: each parameter is judged on its own, by the strength of the voltage
response to it. It is the "sensitivity magnitude" ranking of Goshtasbi et al. (part I), compared with the
orthogonal method in [`select_parameters_orthogonally`](@ref). Its weakness is that two parameters
with a strong but identical effect are both kept, and that redundancy among three or more parameters
that no single pair reveals is not detected. The number of selected parameters follows from the
threshold, not from the information content of the data. It is not the subset selection of the second
paper of Goshtasbi et al. (singular-value rank and D-optimality), which is not implemented.

Parameters
----------
summary : CollinearitySummary
    Result of [`collinearity_summary`](@ref), providing the median sensitivity magnitudes.
params : Vector{ParameterBound}
    Analysed parameters in summary order.
retained : Vector{Symbol}
    Parameters to choose from, typically `filter_collinear_parameters(...).retained`.
sensitivity_threshold : Real, optional
    Minimum median sensitivity magnitude to be selected. Default is `0.1`.

Returns
-------
NamedTuple
    `selected` and `below_threshold`, both vectors of parameter names in `retained` order.

Raises
------
ArgumentError
    If the threshold is negative or non-finite, `summary` does not match `params`, or `retained`
    contains an unknown parameter.

References
----------
A. Goshtasbi, J. Chen, J. R. Waldecker, S. Hirano, and T. Ersal, "Effective parameterization of pem
fuel cell models—part i: Sensitivity analysis and parameter identifiability," Journal of The
Electrochemical Society, vol. 167, p. 044504, Mar. 2020. https://doi.org/10.1149/1945-7111/ab7091.
(Sensitivity magnitude ranking.)
"""
function select_parameters_by_sensitivity(
    summary::CollinearitySummary,
    params::Vector{ParameterBound},
    retained::Vector{Symbol};
    sensitivity_threshold::Real = 0.1,
)
    # Preliminary checks
    length(summary.sensitivity_median) == length(params) ||
        throw(ArgumentError("summary does not match params"))
    names = Symbol[p.name for p in params]
    indices = Int[something(findfirst(==(name), names), 0) for name in retained]
    all(>(0), indices) ||
        throw(ArgumentError("retained contains a parameter that was not analysed"))

    # Threshold on the median sensitivity magnitude
    influential = influential_mask(summary.sensitivity_median[indices], sensitivity_threshold)
    return (selected = retained[influential], below_threshold = retained[.!influential])
end


# ============================================================
# PARAMETER-SUBSET SELECTION: ORTHOGONAL METHOD
# ============================================================
#
# Overview (non-technical)
# ------------------------
# Ranking parameters by sensitivity alone is misleading when two parameters act on the voltage in
# the same way: both rank high, yet only one of them can be identified, because the data cannot tell
# which one is responsible. The orthogonal method ranks parameters one by one:
#
#   1. take the parameter with the strongest effect on the voltage;
#   2. remove from all other parameters the part of their effect that this parameter already
#      explains (what is left is their independent effect);
#   3. take the parameter with the strongest independent effect, and repeat.
#
# A parameter that mimics an already chosen one has little independent effect left and falls down the
# ranking, even if its own sensitivity is large. Mathematically, this successive removal is a
# Gram-Schmidt orthogonalisation, computed with a QR factorisation with column pivoting.
#
# How many of the ranked parameters can then be identified? The smallest eigenvalue of the matrix
# H = S_I S_Iᵀ of a subset I measures how well its least identifiable combination of parameters is
# determined by the data: if it is close to zero, some combination of the parameters has almost no
# effect on the output and cannot be estimated. The subset kept is the longest ranking prefix whose
# smallest eigenvalue stays above a threshold.

"""
    OrthogonalSelection

Outcome of [`rank_parameters_orthogonally`](@ref) and [`select_parameters_orthogonally`](@ref).

# Fields
- `ranking::Vector{Symbol}`: Parameters from the most to the least independently influential.
- `min_eigenvalues::Vector{Float64}`: Entry `k` is the smallest eigenvalue of `H = S_I S_Iᵀ` for the
  `k` first parameters of `ranking`.
- `selected::Vector{Symbol}`: Longest ranking prefix whose smallest eigenvalue reaches `lambda_threshold`.
- `below_threshold::Vector{Symbol}`: The remaining parameters of `ranking`.
- `lambda_threshold::Float64`: Threshold applied to the smallest eigenvalue.
- `n_measurements::Int`: Number of complete measurements used to build the sensitivity matrix.
"""
struct OrthogonalSelection
    ranking::Vector{Symbol}
    min_eigenvalues::Vector{Float64}
    selected::Vector{Symbol}
    below_threshold::Vector{Symbol}
    lambda_threshold::Float64
    n_measurements::Int
end


"""
    median_sensitivity_matrix(result) -> Matrix{Float64}

Median of the sensitivity matrices of all accepted candidates.

Each entry is the median, over the candidates, of the sensitivity of one parameter at one measurement
(an operating case and a current density). Candidates for which this measurement is missing
(unfinished block or non-finite sensitivity) are ignored for this entry; the measurement is `NaN` if
no candidate has it. The median is robust to the few candidates at which a sensitivity is extreme.

Parameters
----------
result : ExtendedLocalSimulationResult
    Completed sensitivity simulations.

Returns
-------
Matrix{Float64}
    Matrix of size `n_params × (n_operating_cases × n_current_densities)`, measurements ordered by
    operating case, then current density.

Raises
------
ArgumentError
    If a completed block does not have the shape `n_params × n_current_densities`.

References
----------
P. H. Affonso Nóbrega, *marapendi* (PERSEE – Mines Paris – PSL University), MIT licence,
https://github.com/affonsop/marapendi. The median matrix `S_med` is computed in
`src/marapendi/estimation/base_calibration.py` (`compute_global_sensitivity`).
"""
function median_sensitivity_matrix(result::ExtendedLocalSimulationResult)::Matrix{Float64}
    n_params = length(result.params)
    n_candidates, n_cases = size(result.sensitivities)
    n_currents = length(result.config.current_density_grid)
    S_med = fill(NaN, n_params, n_cases * n_currents)
    values = Vector{Float64}(undef, n_candidates)

    for case_index in 1:n_cases
        # Check every completed block of this case before reading it
        for candidate_index in 1:n_candidates
            block = result.sensitivities[candidate_index, case_index]
            block === nothing || size(block) == (n_params, n_currents) ||
                throw(ArgumentError("Sensitivity blocks have inconsistent dimensions"))
        end

        # Median over the candidates that hold a finite value at each parameter and measurement
        for current_index in 1:n_currents, parameter_index in 1:n_params
            n_values = 0
            for candidate_index in 1:n_candidates
                block = result.sensitivities[candidate_index, case_index]
                block === nothing && continue
                value = block[parameter_index, current_index]
                isfinite(value) || continue
                n_values += 1
                values[n_values] = value
            end
            n_values == 0 && continue
            S_med[parameter_index, (case_index - 1) * n_currents + current_index] =
                median!(view(values, 1:n_values))
        end
    end
    return S_med
end


"""
    rank_parameters_orthogonally(S, names; lambda_threshold=1.0) -> OrthogonalSelection

Rank parameters by independent influence and keep those whose subset stays identifiable.

The ranking is a QR factorisation with column pivoting of `Sᵀ`: the first pivot is the parameter of
largest sensitivity, and each following pivot is the parameter whose sensitivity vector has the
largest component orthogonal to those already ranked (Gram-Schmidt orthogonalisation). For each
prefix of `k` ranked parameters, the smallest eigenvalue of `H = S_I S_Iᵀ` is computed; it can only
decrease as parameters are added. The selected subset is the longest prefix whose smallest
eigenvalue reaches `lambda_threshold`.

Compared with the magnitude threshold of [`select_parameters_by_sensitivity`](@ref), a parameter
whose effect is already explained by better ranked parameters is pushed down the ranking even if its
own sensitivity is large. The price is that the result depends on the number of measurements and on the
normalisation of `S`, since the eigenvalues of `S Sᵀ` grow with both; `lambda_threshold` has to be
chosen accordingly.

Parameters
----------
S : AbstractMatrix{<:Real}
    Finite sensitivity matrix of size `n_params × n_measurements`, one row per name.
names : Vector{Symbol}
    Parameter names, in row order.
lambda_threshold : Real, optional
    Smallest eigenvalue of `S_I S_Iᵀ` required for an identifiable subset. Default is `1.0`
    (Goshtasbi et al.).

Returns
-------
OrthogonalSelection
    Ranking, smallest eigenvalue of each prefix, and selected subset.

Raises
------
ArgumentError
    If `S` is empty or has non-finite entries, its rows do not match `names`, or
    `lambda_threshold` is not positive.

References
----------
A. Goshtasbi, J. Chen, J. R. Waldecker, S. Hirano, and T. Ersal, "Effective parameterization of pem
fuel cell models—part i: Sensitivity analysis and parameter identifiability," Journal of The
Electrochemical Society, vol. 167, p. 044504, Mar. 2020. https://doi.org/10.1149/1945-7111/ab7091.
P. H. Affonso Nóbrega, *marapendi* (PERSEE – Mines Paris – PSL University), MIT licence,
https://github.com/affonsop/marapendi. The ranking follows `get_smallest_hessian_eigenvalues` in
`src/marapendi/estimation/base_calibration.py`.
P. H. Affonso Nóbrega, A. Jacob, and C. Beauger, "A new 0D physics-based model for proton-exchange
membrane fuel cell performance simulation," Journal of The Electrochemical Society, vol. 173,
p. 114503, 2026.
"""
function rank_parameters_orthogonally(
    S::AbstractMatrix{<:Real},
    names::Vector{Symbol};
    lambda_threshold::Real = 1.0,
)::OrthogonalSelection
    # Preliminary checks
    size(S, 1) == length(names) || throw(ArgumentError("S must have one row per name"))
    size(S, 2) > 0 || throw(ArgumentError("S must contain at least one measurement"))
    all(isfinite, S) || throw(ArgumentError("S must not contain non-finite entries"))
    lambda_threshold > 0 || throw(ArgumentError("lambda_threshold must be positive"))

    # Ranking by successive orthogonalisation: pivot order of the QR of Sᵀ
    sensitivities = Matrix{Float64}(S)
    pivots = qr(Matrix{Float64}(transpose(sensitivities)), ColumnNorm()).p

    # Smallest eigenvalue of H = S_I S_Iᵀ for every prefix of the ranking
    hessian = sensitivities * transpose(sensitivities)
    min_eigenvalues = [eigmin(Symmetric(hessian[pivots[1:k], pivots[1:k]])) for k in eachindex(pivots)]

    # Longest prefix above the threshold
    n_selected = something(findfirst(<(lambda_threshold), min_eigenvalues),
                           length(min_eigenvalues) + 1) - 1
    ranking = names[pivots]
    return OrthogonalSelection(ranking, min_eigenvalues, ranking[1:n_selected],
                               ranking[(n_selected + 1):end], Float64(lambda_threshold), size(S, 2))
end


"""
    select_parameters_orthogonally(result, retained; lambda_threshold=result.config.lambda_threshold)
        -> OrthogonalSelection

Select, among the retained parameters, the subset chosen by the orthogonal method.

The sensitivities of the retained parameters are summarised by their median over all accepted
candidates ([`median_sensitivity_matrix`](@ref)). Measurements for which a retained parameter has no
finite median are dropped, so the matrix handed to [`rank_parameters_orthogonally`](@ref) is complete.
Using the median of all candidates, instead of the sensitivities of a single point of the parameter
space, makes the ranking robust to the choice of this point.

Parameters
----------
result : ExtendedLocalSimulationResult
    Completed sensitivity simulations.
retained : Vector{Symbol}
    Parameters to choose from, typically `filter_collinear_parameters(...).retained`.
lambda_threshold : Real, optional
    Smallest eigenvalue required for an identifiable subset. Default is `result.config.lambda_threshold`.

Returns
-------
OrthogonalSelection
    Ranking of the retained parameters and selected subset.

Raises
------
ArgumentError
    If `retained` contains a parameter that was not analysed or is empty, or no measurement is complete.

References
----------
A. Goshtasbi, J. Chen, J. R. Waldecker, S. Hirano, and T. Ersal, "Effective parameterization of pem
fuel cell models—part i: Sensitivity analysis and parameter identifiability," Journal of The
Electrochemical Society, vol. 167, p. 044504, Mar. 2020. https://doi.org/10.1149/1945-7111/ab7091.
P. H. Affonso Nóbrega, *marapendi* (PERSEE – Mines Paris – PSL University), MIT licence,
https://github.com/affonsop/marapendi.
"""
function select_parameters_orthogonally(
    result::ExtendedLocalSimulationResult,
    retained::Vector{Symbol};
    lambda_threshold::Real = result.config.lambda_threshold,
)::OrthogonalSelection
    # Preliminary checks
    isempty(retained) && throw(ArgumentError("retained must not be empty"))
    all_names = Symbol[p.name for p in result.params]
    indices = Int[something(findfirst(==(name), all_names), 0) for name in retained]
    all(>(0), indices) ||
        throw(ArgumentError("retained contains a parameter that was not analysed"))

    # Median sensitivity matrix restricted to the retained parameters and complete measurements
    S_med = median_sensitivity_matrix(result)[indices, :]
    complete = [all(isfinite, @view S_med[:, m]) for m in axes(S_med, 2)]
    any(complete) || throw(ArgumentError("no measurement is finite for every retained parameter"))

    return rank_parameters_orthogonally(S_med[:, complete], retained; lambda_threshold)
end
