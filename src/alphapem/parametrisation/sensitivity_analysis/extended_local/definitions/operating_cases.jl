# -*- coding: utf-8 -*-

"""
    OperatingCase(label, operating_conditions)

One operating condition of the Sobol library used by the extended local sensitivity analysis.

# Fields
- `label::String`: Stable identifier in Sobol sequence order (`sobol_001`, `sobol_002`, ...).
- `operating_conditions::OperatingConditions`: Operating conditions for this case.
"""
struct OperatingCase
    label::String
    operating_conditions::OperatingConditions
end


"""
    _effective_operating_condition_bounds(overrides) -> Dict

Merge partial operating-condition bound overrides with AlphaPEM's default bounds.

Parameters
----------
overrides : AbstractDict
    Partial mapping from operating-condition names to `(min, max, type)` tuples.

Returns
-------
Dict{Symbol,Tuple{Float64,Float64,Symbol}}
    A fresh dictionary containing the effective bounds.

Raises
------
ArgumentError
    If an override has an unknown name, invalid range, or incompatible type.
"""
function _effective_operating_condition_bounds(overrides::AbstractDict)
    # Keep the shared defaults intact: each call resolves its own effective bound set.
    bounds = copy(OPERATING_CONDITIONS_BOUNDS)

    # Overrides are partial, so every unspecified operating condition keeps its default range.
    for (name, override) in overrides
        haskey(bounds, name) ||
            throw(ArgumentError("Unknown operating condition in bounds override: $name"))
        override isa Tuple && length(override) == 3 ||
            throw(ArgumentError("Bounds override for $name must be a (min, max, type) tuple"))

        lo, hi, kind = override
        lo isa Real && hi isa Real && kind isa Symbol ||
            throw(ArgumentError("Bounds override for $name must contain two real bounds and a Symbol type"))
        lo_f = Float64(lo)
        hi_f = Float64(hi)
        isfinite(lo_f) && isfinite(hi_f) && lo_f < hi_f ||
            throw(ArgumentError("Bounds override for $name must be finite and have min < max"))
        kind == bounds[name][3] ||
            throw(ArgumentError("Bounds override for $name must retain type $(bounds[name][3])"))

        bounds[name] = (lo_f, hi_f, kind)
    end
    return bounds
end


"""
    _validate_operating_case_conditions(oc, bounds, pressure_constraint, label)

Validate one generated operating case against effective bounds and physical constraints.

Parameters
----------
oc : OperatingConditions
    Generated operating condition.
bounds : AbstractDict
    Effective bounds for bounded operating conditions.
pressure_constraint : OperatingConditionConstraint
    Exact anode-to-cathode pressure-gap constraint.
label : AbstractString
    Case label included in validation errors.

Returns
-------
Nothing
    Returns `nothing` when all checks pass.

Raises
------
ArgumentError
    If the case violates an effective bound, the pressure gap, or a basic physical constraint.
"""
function _validate_operating_case_conditions(
    oc::OperatingConditions,
    bounds::AbstractDict,
    pressure_constraint::OperatingConditionConstraint,
    label::AbstractString,
)
    # Reject invalid numeric data before applying range and physical checks.
    all(isfinite(getfield(oc, field)) for field in fieldnames(OperatingConditions)) ||
        throw(ArgumentError("Operating case $label contains a non-finite operating condition"))

    # Check all effective bounds without silently clamping generated cases.
    for (name, (lo, hi, _)) in bounds
        value = getfield(oc, name)
        lo <= value <= hi ||
            throw(ArgumentError("Operating case $label has $name=$value outside effective bounds [$lo, $hi]"))
    end

    # These physical invariants complement the configured ranges; bounds alone do not guarantee
    # that a generated operating point is meaningful for the fuel-cell model.
    oc.T_des > 273.15 ||
        throw(ArgumentError("Operating case $label must have T_des > 273.15 K"))
    oc.Pa_des > 0.0 && oc.Pc_des > 0.0 ||
        throw(ArgumentError("Operating case $label must have positive anode and cathode pressures"))
    oc.Sa >= 1.0 && oc.Sc >= 1.0 ||
        throw(ArgumentError("Operating case $label must have stoichiometric ratios >= 1"))
    0.0 <= oc.Phi_a_des <= 1.0 && 0.0 <= oc.Phi_c_des <= 1.0 ||
        throw(ArgumentError("Operating case $label must have relative humidities in [0, 1]"))
    0.0 <= oc.y_H2_in <= 1.0 ||
        throw(ArgumentError("Operating case $label must have y_H2_in in [0, 1]"))
    oc.i_min_stoich >= 0.0 ||
        throw(ArgumentError("Operating case $label must have i_min_stoich >= 0"))

    # Pc_des is dependent on Pa_des, so verify the exact relation rather than treating it as
    # an independent parameterized condition.
    expected_pc = pressure_constraint.fn(Dict(:Pa_des => oc.Pa_des))
    isapprox(oc.Pc_des, expected_pc; rtol = 0.0, atol = 1e-9) ||
        throw(ArgumentError("Operating case $label does not satisfy the exact pressure-gap constraint"))
    return nothing
end


"""
    generate_operating_case_library(base::OperatingConditions; operating_bounds_overrides,
                                    pressure_gap, n_cases, seed) -> Vector{OperatingCase}

Generate operating cases with a scrambled Sobol sequence covering the operating-condition bounds.

The six independent conditions (`OPERATING_CONDITIONS_NAMES_FOR_PARAMETRISATION`) are the dimensions
of a Sobol design in the unit hypercube, mapped linearly onto their effective bounds. The cathode
pressure is then derived from the exact anode-to-cathode pressure gap. Cases outside the effective
bounds are rejected rather than silently modified.

The downstream analysis only uses medians over the cases, so what matters is a representative and
balanced coverage of the operating domain, which a low-discrepancy design provides with far fewer
points than a full three-level factorial design (`3^6 = 729` cases) and without restricting the
conditions to their lower bound, midpoint and upper bound.

Parameters
----------
base : OperatingConditions
    Nominal operating conditions; fields not parameterized, such as `i_min_stoich`, are retained.
operating_bounds_overrides : AbstractDict
    Partial overrides to `OPERATING_CONDITIONS_BOUNDS`. Unspecified bounds retain their defaults.
pressure_gap : Real
    Exact difference `Pa_des - Pc_des`, in pascals. Default `0.2e5`.
n_cases : Integer
    Requested number of cases; rounded up to the next power of 2 to preserve the Sobol balance.
    Default `64`.
seed : Integer
    Seed of the Owen scrambling, for a reproducible design. Default `43`.

Returns
-------
Vector{OperatingCase}
    The cases in Sobol sequence order, labelled `sobol_001`, `sobol_002`, ...

Raises
------
ArgumentError
    If `n_cases` is not positive, an override is invalid, or any generated case violates its effective
    bounds or physical operating-condition constraints.

References
----------
A. Goshtasbi, J. Chen, J. R. Waldecker, S. Hirano, and T. Ersal, "Effective parameterization of pem
fuel cell models—part i: Sensitivity analysis and parameter identifiability," Journal of The
Electrochemical Society, vol. 167, p. 044504, Mar. 2020. https://doi.org/10.1149/1945-7111/ab7091.
"""
function generate_operating_case_library(
    base::OperatingConditions;
    operating_bounds_overrides::AbstractDict = Dict{Symbol,Tuple{Float64,Float64,Symbol}}(),
    pressure_gap::Real = 0.2e5,
    n_cases::Integer = 2^6,
    seed::Integer = 43,
)::Vector{OperatingCase}
    # === Preliminary checks and effective constraints ===
    n_cases >= 1 || throw(ArgumentError("n_cases must be positive"))
    # Merge the caller's partial overrides with the default operating-condition bounds.
    bounds = _effective_operating_condition_bounds(operating_bounds_overrides)
    # Create the exact rule that derives cathode pressure from anode pressure.
    pressure_constraint = exact_pressure_gap_constraint(pressure_gap)

    # === Sobol design in the unit hypercube: one column per case, one row per condition ===
    names = OPERATING_CONDITIONS_NAMES_FOR_PARAMETRISATION
    design = generate_unit_design(Int(n_cases), length(names); seed = Int(seed))
    n_generated = size(design, 2)
    label_width = max(3, ndigits(n_generated))

    # === Map each design point onto the operating-condition bounds ===
    cases = OperatingCase[]
    for case_index in 1:n_generated
        operating_condition_values = Dict{Symbol,Float64}()
        for (condition_index, name) in enumerate(names)
            lo, hi, _ = bounds[name]
            # The clamp only absorbs floating-point rounding at the edges of the interval.
            operating_condition_values[name] =
                clamp(lo + design[condition_index, case_index] * (hi - lo), lo, hi)
        end

        # Derive Pc_des from the selected Pa_des; cathode pressure is not independently varied.
        operating_condition_values[:Pc_des] = pressure_constraint.fn(operating_condition_values)

        # Reconstruct a complete OperatingConditions value by visiting every struct field.
        conditions = OperatingConditions(;
            (field => get(operating_condition_values, field, getfield(base, field))
             for field in fieldnames(OperatingConditions))...
        )
        label = "sobol_" * lpad(string(case_index), label_width, '0')

        # Reject the case if it violates effective bounds or physical constraints.
        _validate_operating_case_conditions(conditions, bounds, pressure_constraint, label)
        push!(cases, OperatingCase(label, conditions))
    end
    return cases
end


"""
    generate_operating_case_library(cfg::ExtendedLocalSensitivityConfig) -> Vector{OperatingCase}

Build the Sobol operating-case library using the selected fuel cell's nominal operating conditions
unless an explicit base override is supplied in `cfg`.

Parameters
----------
cfg : ExtendedLocalSensitivityConfig
    Configuration with the selected fuel cell, optional base and bound overrides, exact pressure gap,
    number of cases (`n_operating_cases`) and seed (`seed + 1`).

Returns
-------
Vector{OperatingCase}
    The Sobol operating cases, `n_operating_cases` rounded up to a power of 2.

Raises
------
ArgumentError
    If the configuration or any generated operating case is invalid.

References
----------
A. Goshtasbi, J. Chen, J. R. Waldecker, S. Hirano, and T. Ersal, "Effective parameterization of pem
fuel cell models—part i: Sensitivity analysis and parameter identifiability," Journal of The
Electrochemical Society, vol. 167, p. 044504, Mar. 2020. https://doi.org/10.1149/1945-7111/ab7091.
"""
function generate_operating_case_library(cfg::ExtendedLocalSensitivityConfig)::Vector{OperatingCase}
    # Validate the configuration before using its fields to generate cases.
    validate_config(cfg)
    # Use the selected fuel cell's nominal conditions only when no base override was supplied.
    base = cfg.base_operating_conditions
    if base === nothing
        fuel_cell = create_fuelcell(
            cfg.fuel_cell_type, cfg.voltage_zone; year = cfg.year, nb_gc = cfg.nb_gc)
        base = fuel_cell.operating_conditions
    end

    # A seed distinct from the one of the parameter candidates keeps the two designs independent.
    return generate_operating_case_library(
        base;
        operating_bounds_overrides = cfg.operating_bounds_overrides,
        pressure_gap = cfg.pressure_gap,
        n_cases = cfg.n_operating_cases,
        seed = cfg.seed + 1,
    )
end


