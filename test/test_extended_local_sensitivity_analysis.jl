using AlphaPEM
using Test

const ELSA = AlphaPEM.Parametrisation.ExtendedLocalSensitivityAnalysis

@testset "ExtendedLocalSensitivityAnalysis parameters" begin
    cfg = ELSA.ExtendedLocalSensitivityConfig()
    params, fixed = ELSA.select_parameters(cfg)

    # All PARAMETER_BOUNDS except the integer parameter :e
    @test length(params) == length(AlphaPEM.Config.PARAMETER_BOUNDS) - 1
    @test fixed == [:e]
    @test all(p -> p.min < p.max, params)
    @test all(p -> p.latex != "", params)
    @test any(p -> p.scale == :log, params)

    # Round-trip bijection, linear and log
    for p in params
        θ = [p.min, (p.min + p.max) / 2, p.max]
        @test ELSA.from_unit(p, ELSA.to_unit(p, θ)) ≈ θ
        @test ELSA.to_unit(p, θ[1]) ≈ 0.0 atol = 1e-12
        @test ELSA.to_unit(p, θ[3]) ≈ 1.0 atol = 1e-12
    end

    # :round policy keeps :e and rounds its levels
    cfg_round = ELSA.ExtendedLocalSensitivityConfig(integer_policy = :round)
    params_r, fixed_r = ELSA.select_parameters(cfg_round)
    @test isempty(fixed_r)
    pe = only(filter(p -> p.name == :e, params_r))
    @test ELSA.from_unit(pe, 0.4; round_int = true) == 4.0

    # Subset selection and invalid-input handling
    sub, _ = ELSA.select_parameters(ELSA.ExtendedLocalSensitivityConfig(parameter_subset = [:Hmem, :Re]))
    @test Set(p.name for p in sub) == Set([:Hmem, :Re])
    @test_throws ArgumentError ELSA.select_parameters(
        ELSA.ExtendedLocalSensitivityConfig(parameter_subset = [:nope]))
    bad = AlphaPEM.Parametrisation.Calibration.ParameterBound(:x, 0.0, 10.0, :real, :log, "", "")
    @test_throws ArgumentError ELSA.to_unit(bad, 1.0)
end

@testset "ExtendedLocalSensitivityAnalysis figure labels" begin
    PB = AlphaPEM.Parametrisation.Calibration.ParameterBound
    latex_label = ELSA._parameter_label(PB(:Hmem, 1.0, 2.0, :real, :linear, "", "", "H_{mem}"))
    @test string(latex_label) == "\$H_{mem}\$"
    @test ELSA._parameter_label(PB(:Hmem, 1.0, 2.0, :real, :linear, "", "", "")) == "Hmem"
end

@testset "ExtendedLocalSensitivityAnalysis sensitivity (eq. 7)" begin
    θ_k = [0.3, 0.6, 0.9]

    @test ELSA.equidistant_levels(7) ≈ [0, 1/6, 2/6, 3/6, 4/6, 5/6, 1]

    # Linear model y = 2 + 3θ1 - θ2: exact slope normalised by the mean output over the sweep
    lin(θ) = [2 + 3θ[1] - θ[2]]
    S = ELSA.extended_local_sensitivity_matrix(lin, θ_k, 7)
    @test size(S) == (3, 1)
    @test S[1, 1] ≈ 3 / (2 + 3 * 0.5 - 0.6)
    @test S[2, 1] ≈ -1 / (2 + 3 * 0.3 - 0.5)
    @test S[3, 1] ≈ 0.0 atol = 1e-12

    # Several measurements
    multi(θ) = [1 + θ[1], 4 + 2θ[2]]
    S2 = ELSA.extended_local_sensitivity_matrix(multi, θ_k, 5)
    @test size(S2) == (3, 2)
    @test S2[1, 1] ≈ 1 / 1.5
    @test S2[2, 2] ≈ 2 / 5

    # Failed levels are removed; fewer than 2 valid levels gives NaN
    failing(θ) = θ[1] > 0.5 ? nothing : [2 + 3θ[1]]
    S3 = ELSA.extended_local_sensitivity_matrix(failing, [0.2], 7)
    @test S3[1, 1] ≈ 3 / (2 + 3 * 0.25)   # valid levels 0, 1/6, 2/6, 3/6; mean level 0.25
    onlyone(θ) = θ[1] < 0.01 ? [1.0] : nothing
    @test isnan(ELSA.extended_local_sensitivity_matrix(onlyone, [0.2], 7)[1, 1])

    @test_throws ArgumentError ELSA.extended_local_sensitivity_matrix(θ -> nothing, θ_k, 7)
    @test_throws ArgumentError ELSA.validate_config(ELSA.ExtendedLocalSensitivityConfig(n_levels = 2))
end

@testset "ExtendedLocalSensitivityAnalysis statistics (eq. 8-9)" begin
    # 3 points × 2 parameters × 2 measurements
    S_n = zeros(3, 2, 2)
    S_n[:, 1, :] = [3.0 4.0; 6.0 8.0; 0.0 10.0]   # norms 5, 10, 10
    S_n[:, 2, :] = [1.0 0.0; 1.0 0.0; 1.0 0.0]    # norms 1, 1, 1
    M = ELSA.output_sensitivity_magnitude(S_n)
    @test size(M) == (3, 2)
    @test M[:, 1] ≈ [5.0, 10.0, 10.0]
    @test M[:, 2] ≈ [1.0, 1.0, 1.0]

    s = ELSA.sensitivity_statistics(S_n)
    @test s.median ≈ [10.0, 1.0]
    @test s.std[2] ≈ 0.0 atol = 1e-12
    @test s.std[1] ≈ sqrt(sum((M[:, 1] .- 25 / 3) .^ 2) / 2)

    # Failed points (NaN) are ignored
    S_nan = copy(S_n)
    S_nan[1, 1, :] .= NaN
    s2 = ELSA.sensitivity_statistics(S_nan)
    @test s2.median ≈ [10.0, 1.0]
    @test s2.std[1] ≈ 0.0 atol = 1e-12   # two equal magnitudes (10, 10)
    S_nan[:, 2, :] .= NaN
    @test isnan(ELSA.sensitivity_statistics(S_nan).median[2])
end

@testset "ExtendedLocalSensitivityAnalysis collinearity (eq. 10)" begin
    # Rows: 1 and 2 are collinear, 3 is orthogonal, and 4 is null
    S = [1.0 2.0 0.0;
         3.0 6.0 0.0;
         0.0 0.0 5.0;
         0.0 0.0 0.0]
    Ψ = ELSA.collinearity_index(S)
    @test size(Ψ) == (4, 4)
    @test Ψ[1, 2] ≈ 1.0
    @test Ψ[1, 3] ≈ 0.0 atol = 1e-12
    @test Ψ ≈ Ψ'
    @test Ψ[1, 1] ≈ 1.0
    @test all(Ψ[4, :] .== 0.0)                      # null parameter: floor avoids 0/0
    @test ELSA.collinearity_index([1.0 -2.0; -2.0 4.0])[1, 2] ≈ 1.0
    @test 0.0 <= ELSA.collinearity_index([1.0 2.0 3.0; 2.0 -1.0 0.5])[1, 2] <= 1.0

    # Per-point indices and their median
    S_n = zeros(3, 2, 2)
    S_n[1, :, :] = [1.0 0.0; 1.0 0.0]               # ψ = 1
    S_n[2, :, :] = [1.0 0.0; 0.0 1.0]               # ψ = 0
    S_n[3, :, :] = [1.0 0.0; 1.0 0.0]               # ψ = 1
    Ψs = ELSA.collinearity_indices(S_n)
    @test size(Ψs) == (3, 2, 2)
    @test Ψs[:, 1, 2] ≈ [1.0, 0.0, 1.0]
    @test ELSA.median_collinearity(S_n)[1, 2] ≈ 1.0

    # Failed points are ignored when taking the median
    S_nan = copy(S_n)
    S_nan[1, 1, :] .= NaN
    @test isnan(ELSA.collinearity_indices(S_nan)[1, 1, 2])
    @test ELSA.median_collinearity(S_nan)[1, 2] ≈ 0.5

    @test ELSA.influential_mask([0.5, 0.05, NaN, 0.1], 0.1) == BitVector([true, false, false, true])
    @test ELSA.influential_mask([Inf, -Inf, 0.2], 0.1) == BitVector([false, false, true])
    @test_throws ArgumentError ELSA.influential_mask([0.2], -0.1)
    @test_throws ArgumentError ELSA.influential_mask([0.2], Inf)
end

@testset "ExtendedLocalSensitivityAnalysis sampling and screening" begin
    @testset "scrambled Sobol design" begin
        D1 = ELSA.generate_unit_design(64, 5; seed = 1)
        D2 = ELSA.generate_unit_design(64, 5; seed = 1)
        D3 = ELSA.generate_unit_design(64, 5; seed = 2)
        @test size(D1) == (5, 64)
        @test D1 == D2
        @test D1 != D3
        @test all(0 .<= D1 .<= 1)
        @test !any(all(D1[:, k] .== 0) for k in 1:64)   # never the all-lower-bound point
        @test size(ELSA.generate_unit_design(2^9, 4; seed = 1)) == (4, 2^9)
        @test size(ELSA.generate_unit_design(350, 4; seed = 1)) == (4, 2^9)
        D4 = ELSA.generate_unit_design(8, 3; seed = 1, nominal_unit = [0.5, 0.5, 0.5])
        @test size(D4) == (3, 9)
        @test D4[:, 1] == [0.5, 0.5, 0.5]
        @test_throws ArgumentError ELSA.generate_unit_design(8, 3; seed = 1, nominal_unit = [0.5])
    end

    @testset "physical mapping" begin
        params = ELSA.select_parameters(ELSA.ExtendedLocalSensitivityConfig())[1][1:3]
        D = ELSA.generate_unit_design(16, 3; seed = 3)
        P = ELSA.unit_design_to_physical(D, params)
        for (j, p) in enumerate(params)
            @test all(p.min - 1e-9 .<= P[j, :] .<= p.max + 1e-9)
        end
    end

    @testset "screening" begin
        @test ELSA.screening_error([1.0, 2.0], [1.1, 2.3], :linf) ≈ 0.3
        @test ELSA.screening_error([1.0, 2.0], [1.0, 2.2], :rmse) ≈ sqrt(0.02)
        @test isnan(ELSA.screening_error([NaN, 1.0], [1.0, 1.0], :linf))

        ds = [ELSA.ScreeningDataset(:ZSW_nominal, 2024, :full),
              ELSA.ScreeningDataset(:ZSW_Pa_1_61_Pc_1_41, 2024, :full)]
        # Candidate k has a constant bias θ[1] on every dataset; negative values simulate failure.
        phys = [0.1 0.5 -1.0 0.2; 0.0 0.0 0.0 0.0]
        sim(θ, d) = θ[1] < 0 ? nothing : (fill(0.7 + θ[1], 3), fill(0.7, 3))
        for parallel in (false, true)
            cfg = ELSA.ExtendedLocalSensitivityConfig(parallel = parallel, screening_datasets = ds,
                                                      screening_threshold_V = 0.3,
                                                      min_accepted_candidates = 0)
            rec = ELSA.screen_candidates(phys, ds, cfg; simulate_fn = sim)
            @test [r.status for r in rec] == [:accepted, :rejected, :failed, :accepted]
            @test rec[1].error_V ≈ 0.1
            @test length(rec[1].dataset_errors_V) == 2
            @test [r.id for r in rec] == 1:4
            @test [r.failure_cause for r in rec] == [:none, :none, :unknown, :none]
        end

        # A simulator can report the cause of a failure; it is recorded per record.
        cause_sim(θ, d) = (nothing, :oxygen_starvation)
        cfg_cause = ELSA.ExtendedLocalSensitivityConfig(
            screening_datasets = ds, min_accepted_candidates = 0)
        rec_cause = ELSA.screen_candidates(zeros(1, 4), ds, cfg_cause; simulate_fn = cause_sim)
        @test [r.failure_cause for r in rec_cause] == fill(:oxygen_starvation, 4)
        # An exception thrown by the simulator is classified as a solver error.
        throwing_sim(θ, d) = error("solver blew up")
        rec_throw = ELSA.screen_candidates(zeros(1, 2), ds, cfg_cause; simulate_fn = throwing_sim)
        @test [r.failure_cause for r in rec_throw] == fill(:solver_error, 2)
        # The default record constructor leaves the cause at :none.
        @test ELSA.ScreeningRecord(1, [0.0], :accepted, 0.0, Float64[]).failure_cause == :none
        cfg = ELSA.ExtendedLocalSensitivityConfig(screening_datasets = ds,
                                                  min_accepted_candidates = 1)
        @test_throws ErrorException ELSA.screen_candidates(phys[:, 2:3], ds, cfg; simulate_fn = sim)

        # The guard requires at least min_accepted_candidates accepted candidates.
        threshold_design = zeros(1, 10)
        pass_first(θ, d) = θ[1] == 1.0 ? (fill(0.7, 3), fill(0.7, 3)) :
                                         (fill(1.1, 3), fill(0.7, 3))
        threshold_design[1, 1] = 1.0
        cfg_min1 = ELSA.ExtendedLocalSensitivityConfig(
            screening_datasets = ds, min_accepted_candidates = 1)
        @test length(ELSA.screen_candidates(threshold_design, ds, cfg_min1; simulate_fn = pass_first)) == 10
        cfg_min2 = ELSA.ExtendedLocalSensitivityConfig(
            screening_datasets = ds, min_accepted_candidates = 2)
        @test_throws ErrorException ELSA.screen_candidates(
            threshold_design, ds, cfg_min2; simulate_fn = pass_first)
        @test_throws ArgumentError ELSA.screen_candidates(zeros(1, 0), ds, cfg; simulate_fn = sim)
        @test_throws ArgumentError ELSA.screen_candidates(zeros(1, 1), ELSA.ScreeningDataset[], cfg;
                                                          simulate_fn = sim)
    end

    @testset "configuration" begin
        cfg = ELSA.ExtendedLocalSensitivityConfig()
        @test cfg.n_candidates == 2^9
        @test cfg.include_nominal == false
        @test !hasproperty(cfg, :scramble) && !hasproperty(cfg, :n_target)
        @test ELSA.validate_config(ELSA.ExtendedLocalSensitivityConfig(n_candidates = 350)).n_candidates == 350
        @test_throws Exception ELSA.validate_config(
            ELSA.ExtendedLocalSensitivityConfig(screening_datasets = ELSA.ScreeningDataset[]))
    end
end

@testset "ExtendedLocalSensitivityAnalysis operating cases" begin
    default_bounds = copy(AlphaPEM.Config.OPERATING_CONDITIONS_BOUNDS)
    cfg = ELSA.ExtendedLocalSensitivityConfig()
    cases = ELSA.generate_operating_case_library(cfg)

    @test cfg.n_operating_cases == 64
    @test length(cases) == 64
    @test first(cases).label == "sobol_001"
    @test last(cases).label == "sobol_064"
    @test length(Set(case.label for case in cases)) == 64
    @test all(case -> case.operating_conditions.Pa_des -
                      case.operating_conditions.Pc_des ≈ 0.2e5, cases)
    nominal_base = AlphaPEM.Fuelcell.create_fuelcell(
        cfg.fuel_cell_type, cfg.voltage_zone; year = cfg.year, nb_gc = cfg.nb_gc).operating_conditions
    @test all(case -> case.operating_conditions.i_min_stoich == nominal_base.i_min_stoich, cases)
    @test AlphaPEM.Config.OPERATING_CONDITIONS_BOUNDS == default_bounds
    @test cfg.current_density_grid == ELSA.DEFAULT_CURRENT_DENSITY_GRID

    # The design is reproducible and independent of the seed of the parameter candidates.
    @test [c.operating_conditions for c in ELSA.generate_operating_case_library(cfg)] ==
          [c.operating_conditions for c in cases]
    other_seed = ELSA.generate_operating_case_library(ELSA.ExtendedLocalSensitivityConfig(seed = 7))
    @test [c.operating_conditions for c in other_seed] != [c.operating_conditions for c in cases]

    # Each parameterized condition stays in its bounds and is stratified: a scrambled Sobol design of
    # 2^m points puts exactly one point in each of the 2^m equal slices of every coordinate.
    for name in ELSA.OPERATING_CONDITIONS_NAMES_FOR_PARAMETRISATION
        lo, hi, _ = AlphaPEM.Config.OPERATING_CONDITIONS_BOUNDS[name]
        values = [getfield(case.operating_conditions, name) for case in cases]
        @test all(v -> lo <= v <= hi, values)
        slices = [min(floor(Int, (v - lo) / (hi - lo) * 64) + 1, 64) for v in values]
        @test sort(slices) == collect(1:64)
    end

    # The number of cases is chosen by the user and rounded up to a power of 2.
    @test length(ELSA.generate_operating_case_library(
        ELSA.ExtendedLocalSensitivityConfig(n_operating_cases = 16))) == 16
    @test length(ELSA.generate_operating_case_library(
        ELSA.ExtendedLocalSensitivityConfig(n_operating_cases = 20))) == 32
    @test_throws ArgumentError ELSA.validate_config(
        ELSA.ExtendedLocalSensitivityConfig(n_operating_cases = 0))

    # Explicit base values are retained for operating conditions not included in the parameterization.
    base = AlphaPEM.Config.OperatingConditions(i_min_stoich = 0.7, y_H2_in = 0.9)
    cfg_custom = ELSA.ExtendedLocalSensitivityConfig(
        base_operating_conditions = base,
        pressure_gap = 0.1e5,
        operating_bounds_overrides = Dict(:T_des => (300.0, 340.0, :real)),
    )
    custom_cases = ELSA.generate_operating_case_library(cfg_custom)
    @test all(case -> case.operating_conditions.i_min_stoich == 0.7, custom_cases)
    @test all(case -> case.operating_conditions.y_H2_in == 0.9, custom_cases)
    @test all(case -> case.operating_conditions.Pa_des -
                      case.operating_conditions.Pc_des ≈ 0.1e5, custom_cases)
    @test all(case -> 300.0 <= case.operating_conditions.T_des <= 340.0, custom_cases)

    # Invalid pressure-derived values are rejected rather than clamped.
    cfg_bad_pc_bounds = ELSA.ExtendedLocalSensitivityConfig(
        operating_bounds_overrides = Dict(:Pc_des => (1.4e5, 3.5e5, :real)),
    )
    @test_throws ArgumentError ELSA.generate_operating_case_library(cfg_bad_pc_bounds)
    @test_throws ArgumentError ELSA.validate_config(
        ELSA.ExtendedLocalSensitivityConfig(current_density_grid = [0.0, 0.2, 0.1]))
    @test_throws ArgumentError ELSA.validate_config(
        ELSA.ExtendedLocalSensitivityConfig(operating_bounds_overrides = Dict(:unknown => (0.0, 1.0, :real))))

    pressure_constraint = AlphaPEM.Config.exact_pressure_gap_constraint(0.2e5)
    @test pressure_constraint.target == :Pc_des
    @test pressure_constraint.kind == :(=)
    @test pressure_constraint.fn(Dict(:Pa_des => 2.0e5)) ≈ 1.8e5
    @test length(AlphaPEM.Config.default_operating_condition_constraints()) == 2
    @test_throws ArgumentError AlphaPEM.Config.exact_pressure_gap_constraint(0.0)
    @test_throws ArgumentError AlphaPEM.Config.exact_pressure_gap_constraint(Inf)
end

@testset "ExtendedLocalSensitivityAnalysis ascending current profile" begin
    AscendingParams = AlphaPEM.Config.AscendingPolarizationParams
    AscendingCurrent = AlphaPEM.Currents.AscendingPolarizationCurrent
    current = AlphaPEM.Currents.current

    # Initialize at 1 A/cm², return to OCV, then make one ascending pass.
    p = AscendingParams(delta_t_ini = 20.0, v_load = 1e4, delta_t_break = 10.0,
                        delta_t_break_lower_0_3 = 8.0, delta_t_break_OCV = 6.0,
                        delta_t_measurement = 5.0,
                        i_grid = [0.0, 0.2e4, 1.0e4, 2.0e4])
    c = AscendingCurrent(p)
    @test c.i_targets == p.i_grid
    @test length(c.di_transitions) == 5
    @test c.di_transitions[1:2] == [1.0e4, -1.0e4] # initial rise to 1 A/cm², then return to OCV
    @test all(c.di_transitions[3:end] .> 0.0)       # requested sweep only ascends
    @test sum(c.di_transitions) ≈ 2.0e4
    @test c.t_meas_ends[1] ≈ 1.0 + 20.0 + 1.0 + 6.0 # initial hold, return ramp and OCV hold
    @test c.t_meas_ends[2] - c.t_meas_ends[1] ≈ 0.2 + 8.0    # ramp + stabilisation up to 0.3 A/cm²
    @test c.t_meas_ends[3] - c.t_meas_ends[2] ≈ 0.8 + 10.0   # ramp + stabilisation above 0.3 A/cm²
    @test c.time_interval == (0.0, c.t_meas_ends[end])
    @test all(c.t_meas_ends .- c.t_meas_starts .≈ 5.0)
    for k in eachindex(c.i_targets)
        @test current(c, c.t_meas_starts[k]) ≈ c.i_targets[k] atol = 1e-6
        # The next ramp begins at the window end, with a leading tanh tail below 0.1 % of its step.
        @test current(c, c.t_meas_ends[k]) ≈ c.i_targets[k] atol = 10.0
    end

    # Even when OCV is not a requested data point, initialize at 1 A/cm² and return to OCV first.
    c_ramp = AscendingCurrent(AscendingParams(
        delta_t_ini = 20.0, v_load = 1e4, delta_t_break = 10.0, delta_t_break_lower_0_3 = 10.0,
        delta_t_break_OCV = 10.0, delta_t_measurement = 5.0, i_grid = [0.05e4, 1.0e4]))
    @test length(c_ramp.di_transitions) == 4
    @test c_ramp.t_starts[1:2] == [0.0, 21.0]
    @test c_ramp.t_meas_ends[1] ≈ 1.0 + 20.0 + 1.0 + 10.0 + 0.05 + 10.0

    # Invalid profiles are rejected
    @test_throws ArgumentError AscendingCurrent(AscendingParams())
    @test_throws ArgumentError AscendingCurrent(AscendingParams(i_grid = [1e4, 5e3]))
    @test_throws ArgumentError AscendingCurrent(AscendingParams(i_grid = [-1.0, 5e3]))
    @test_throws ArgumentError AscendingCurrent(AscendingParams(i_grid = [0.0, 1e4], v_load = 0.0))
    @test_throws ArgumentError AscendingCurrent(AscendingParams(
        i_grid = [0.0, 1e4], delta_t_break = 2.0, delta_t_measurement = 5.0))
    @test_throws ArgumentError AscendingCurrent(AscendingParams(
        i_grid = [0.0, 1e4], delta_t_break_OCV = 2.0, delta_t_measurement = 5.0))
    @test AlphaPEM.Currents.create_current(p) isa AscendingCurrent
    sim_cfg = AlphaPEM.Config.SimulationConfig(type_current = p)
    @test AlphaPEM.Config.validate_config(sim_cfg) === sim_cfg

    # The run configuration keeps AlphaPEM's durations and converts the grid from A/cm² to A/m²
    cfg = ELSA.ExtendedLocalSensitivityConfig()
    params = ELSA.ascending_polarization_params(cfg)
    cali = AlphaPEM.Config.PolarizationCalibrationParams()
    @test params.i_grid ≈ cfg.current_density_grid .* 1e4
    @test (params.delta_t_ini, params.v_load, params.delta_t_break,
           params.delta_t_break_lower_0_3, params.delta_t_break_OCV,
           params.delta_t_measurement) ==
          (cali.delta_t_ini, cali.v_load, cali.delta_t_break,
           cali.delta_t_break_lower_0_3, cali.delta_t_break_OCV,
           cali.delta_t_measurement)
    @test length(AscendingCurrent(params).i_targets) == 15
    @test_throws ArgumentError ELSA.validate_config(ELSA.ExtendedLocalSensitivityConfig(v_load = 0.0))
    @test_throws ArgumentError ELSA.validate_config(
        ELSA.ExtendedLocalSensitivityConfig(delta_t_measurement = 400.0))
    @test_throws ArgumentError ELSA.validate_config(
        ELSA.ExtendedLocalSensitivityConfig(delta_t_break_OCV = -1.0))
    @test_throws ArgumentError ELSA.validate_config(
        ELSA.ExtendedLocalSensitivityConfig(delta_t_ini = NaN))
end

@testset "ExtendedLocalSensitivityAnalysis voltage curve" begin
    AscendingParams = AlphaPEM.Config.AscendingPolarizationParams
    c = AlphaPEM.Currents.AscendingPolarizationCurrent(AscendingParams(
        delta_t_ini = 20.0, v_load = 1e4, delta_t_break = 10.0, delta_t_break_lower_0_3 = 8.0,
        delta_t_break_OCV = 6.0,
        delta_t_measurement = 5.0, i_grid = [0.0, 0.2e4, 1.0e4, 2.0e4]))
    t = collect(0.0:0.05:c.time_interval[2])
    U = 0.95 .- 1e-5 .* AlphaPEM.Currents.current.(Ref(c), t)
    expected_U = 0.95 .- 1e-5 .* c.i_targets

    # Complete curve: voltages at the requested current densities, without interpolation
    full = ELSA.voltage_curve_from_history(t, U, c)
    @test full.status == :complete
    @test all(full.valid)
    @test full.current_density == c.i_targets ./ 1e4
    @test full.voltage ≈ expected_U atol = 1e-5   # the last window sample sees the next ramp's tanh tail
    @test full.last_reached_current_density == 2.0

    # Solver stopped during the third stabilisation: the first two points are kept
    stopped = t .<= c.t_meas_starts[3] + 1.0
    partial = ELSA.voltage_curve_from_history(t[stopped], U[stopped], c)
    @test partial.status == :partial
    @test partial.valid == [true, true, false, false]
    @test partial.voltage[1:2] ≈ expected_U[1:2] atol = 1e-5
    @test all(isnan, partial.voltage[3:4])
    @test partial.last_reached_current_density == 0.2

    # Solver stopped before the first measurement window ends, or no output at all
    early = t .<= c.t_meas_ends[1] - 1.0
    @test ELSA.voltage_curve_from_history(t[early], U[early], c).status == :invalid
    no_points = ELSA.voltage_curve_from_history(Float64[], Float64[], c)
    @test no_points.status == :invalid
    @test isnan(no_points.last_reached_current_density)

    # A non-finite voltage ends the valid prefix; later points are never recovered
    U_bad_2 = copy(U)
    U_bad_2[findfirst(t .>= c.t_meas_starts[2] + 1.0)] = NaN
    @test ELSA.voltage_curve_from_history(t, U_bad_2, c).valid == [true, false, false, false]
    U_bad_3 = copy(U)
    U_bad_3[findfirst(t .>= c.t_meas_starts[3] + 1.0)] = Inf
    @test ELSA.voltage_curve_from_history(t, U_bad_3, c).valid == [true, true, false, false]
    U_bad_1 = copy(U)
    U_bad_1[findfirst(t .>= c.t_meas_starts[1] + 1.0)] = NaN
    @test ELSA.voltage_curve_from_history(t, U_bad_1, c).status == :invalid

    # Invalid inputs
    @test_throws ArgumentError ELSA.voltage_curve_from_history(t, U[1:end-1], c)
    @test_throws ArgumentError ELSA.VoltageCurve([1.0], [1.0, 2.0], trues(1))

    # Simulators without outputs give an invalid curve; other profiles are refused
    no_outputs = ELSA.extract_voltage_curve((current_density = c, outputs = nothing))
    @test no_outputs.status == :invalid
    @test length(no_outputs.voltage) == 4
    @test_throws ArgumentError ELSA.extract_voltage_curve((current_density = 1.0, outputs = nothing))
end

@testset "ExtendedLocalSensitivityAnalysis ascending sweep on AlphaPEM" begin
    numerical_params = AlphaPEM.Config.NumericalParams(
        nb_gc = 5, nb_gdl = 2, nb_mpl = 1, nb_man = 1, rtol = 1e-2, atol = 1e-4,
        maxiters = 1e4, max_run_time_s = 60.0, save_freq = 100.0)
    run_sweep(grid; v_load) = begin
        cfg = ELSA.ExtendedLocalSensitivityConfig(
            current_density_grid = grid, delta_t_ini = 10.0, v_load = v_load, delta_t_break = 10.0,
            delta_t_break_lower_0_3 = 10.0, delta_t_break_OCV = 10.0, delta_t_measurement = 5.0)
        sim_cfg = AlphaPEM.Config.SimulationConfig(
            type_fuel_cell = :ZSW_nominal,
            type_current = ELSA.ascending_polarization_params(cfg),
            numerical_parameters = numerical_params,
            voltage_zone = :full,
            operating_conditions = AlphaPEM.Config.OperatingConditions(Sa = 3.0, Sc = 4.0),
            type_display = :no_display)
        return AlphaPEM.Application.run_simulation(sim_cfg)
    end

    # Reachable currents: complete curve with a decreasing polarization voltage
    complete = ELSA.extract_voltage_curve(run_sweep([0.0, 0.05, 0.1]; v_load = 0.01e4))
    @test complete.status == :complete
    @test issorted(complete.voltage; rev = true)
    @test all(0.5 .< complete.voltage .< 1.1)

    # Currents far beyond the cell capability: the solver fails, the reached prefix is kept
    stopped = ELSA.extract_voltage_curve(run_sweep([0.0, 0.5, 4.0, 8.0]; v_load = 0.1e4))
    @test stopped.status == :partial
    @test stopped.valid[1]
    @test !stopped.valid[end]
    @test issorted(stopped.valid; rev = true)
    @test all(isnan, stopped.voltage[.!stopped.valid])
end

@testset "ExtendedLocalSensitivityAnalysis current-density summaries" begin
    bounds = AlphaPEM.Parametrisation.Calibration.ParameterBound
    params = [
        bounds(:Hmem, 0.1, 10.0, :real, :log, "Hmem", "Membrane thickness"),
        bounds(:Re, 0.1, 10.0, :real, :log, "Re", "Electrical resistance"),
    ]
    grid = [0.0, 0.25, 0.5, 0.75, 1.5, 1.6, 2.0]
    S = [
        -1.0  1.0  -2.0  3.0  NaN  -4.0  NaN
        NaN   NaN   NaN   NaN  NaN   NaN  NaN
    ]
    original_S = copy(S)
    cfg = ELSA.ExtendedLocalSensitivityConfig(current_density_grid = grid)

    summary = ELSA.summarize_current_density_sensitivities(S, params, cfg)
    @test size(summary, 1) == length(params) * (1 + length(cfg.current_density_zones))
    @test Set(summary.region) == Set([:all_current_densities; [z.name for z in cfg.current_density_zones]])
    @test isequal(S, original_S) # Keep each positive/negative voltage response unchanged in the raw matrix.

    row(parameter, region) = summary[(summary.parameter .== parameter) .&
                                     (summary.region .== region), :]
    global_hmem = row(:Hmem, :all_current_densities)
    @test only(global_hmem.median_magnitude) == 2.0
    @test only(global_hmem.median_signed) == -1.0
    @test only(global_hmem.valid_points) == 5
    @test only(global_hmem.total_points) == 7
    @test only(global_hmem.coverage) ≈ 5 / 7

    low = row(:Hmem, :low_current_density_or_kinetic)
    @test only(low.median_magnitude) == 1.0
    @test only(low.median_signed) == -1.0
    @test only(low.valid_points) == 3
    @test only(low.total_points) == 3
    @test only(low.coverage) == 1.0

    medium = row(:Hmem, :medium_current_density_or_ohmic)
    @test only(medium.median_magnitude) == 3.0
    @test only(medium.median_signed) == 3.0
    @test only(medium.valid_points) == 1
    @test only(medium.total_points) == 2
    @test only(medium.coverage) == 0.5

    high = row(:Hmem, :high_current_density_or_mass_transport)
    @test only(high.median_magnitude) == 4.0
    @test only(high.median_signed) == -4.0
    @test only(high.valid_points) == 1
    @test only(high.total_points) == 2
    @test only(high.coverage) == 0.5

    empty_region = row(:Re, :all_current_densities)
    @test isnan(only(empty_region.median_magnitude))
    @test isnan(only(empty_region.median_signed))
    @test only(empty_region.valid_points) == 0
    @test only(empty_region.coverage) == 0.0

    no_grid_points_cfg = ELSA.ExtendedLocalSensitivityConfig(
        current_density_grid = grid,
        current_density_zones = [ELSA.CurrentDensityZone(:above_grid, 3.0, Inf)])
    no_grid_points = ELSA.summarize_current_density_sensitivities(S, params, no_grid_points_cfg)
    above_grid = no_grid_points[(no_grid_points.parameter .== :Hmem) .&
                                (no_grid_points.region .== :above_grid), :]
    @test only(above_grid.valid_points) == 0
    @test only(above_grid.total_points) == 0
    @test isnan(only(above_grid.coverage))
    @test isnan(only(above_grid.median_magnitude))

    # Zones may be customized, but overlapping intervals and duplicate names are rejected.
    custom_zones = [ELSA.CurrentDensityZone(:first, 0.0, 1.0),
                    ELSA.CurrentDensityZone(:second, 0.5, 2.0)]
    @test_throws ArgumentError ELSA.validate_config(
        ELSA.ExtendedLocalSensitivityConfig(current_density_zones = custom_zones))
    duplicate_zones = [ELSA.CurrentDensityZone(:same, 0.0, 1.0),
                       ELSA.CurrentDensityZone(:same, 1.0, 2.0)]
    @test_throws ArgumentError ELSA.validate_config(
        ELSA.ExtendedLocalSensitivityConfig(current_density_zones = duplicate_zones))

    @test_throws ArgumentError ELSA.summarize_current_density_sensitivities(
        zeros(1, length(grid)), params, cfg)
    @test_throws ArgumentError ELSA.summarize_current_density_sensitivities(
        zeros(length(params), length(grid) - 1), params, cfg)
end

@testset "ExtendedLocalSensitivityAnalysis simulation engine" begin
    ParameterBound = AlphaPEM.Parametrisation.Calibration.ParameterBound
    params = [
        ParameterBound(:p1, 0.0, 1.0, :real, :linear, "", "p1"),
        ParameterBound(:p2, 0.0, 1.0, :real, :linear, "", "p2"),
    ]
    grid = [0.0, 0.5, 1.5]
    cases = [
        ELSA.OperatingCase("case_001", AlphaPEM.Config.OperatingConditions()),
        ELSA.OperatingCase("case_002", AlphaPEM.Config.OperatingConditions(Sa = 2.0)),
    ]
    records = [
        ELSA.ScreeningRecord(1, [0.2, 0.8], :accepted, 0.0, Float64[]),
        ELSA.ScreeningRecord(2, [0.7, 0.3], :accepted, 0.0, Float64[]),
    ]
    simulate_voltage(theta, operating_case) = begin
        scale = operating_case.label == "case_001" ? 1.0 : 1.5
        voltage = 0.9 .+ scale .* (
            [0.1, 0.2, 0.3] .* theta[1] .+ [-0.05, 0.02, -0.1] .* theta[2])
        ELSA.VoltageCurve(copy(grid), voltage, trues(length(grid)))
    end
    cfg = ELSA.ExtendedLocalSensitivityConfig(
        current_density_grid = grid,
        n_levels = 3,
        parallel = false,
        checkpoint_frequency = 1,
        output_dir = mktempdir(),
    )

    # Cumulative visual-convergence states divide the accepted sample count into six integer steps.
    @test ELSA.convergence_sample_counts(1) == [1]
    @test ELSA.convergence_sample_counts(5) == collect(1:5)
    @test ELSA.convergence_sample_counts(11) == [2, 4, 6, 7, 9, 11]
    @test_throws ArgumentError ELSA.convergence_sample_counts(0)
    @test_throws ArgumentError ELSA.convergence_sample_counts(5; n_states = 0)

    # RMS values combine each sample's available measurements across cases and current densities.
    convergence_blocks = Matrix{Union{Nothing, Matrix{Float64}}}(undef, 3, 2)
    for candidate_index in 1:3
        convergence_blocks[candidate_index, 1] =
            [candidate_index 2candidate_index; 2candidate_index candidate_index]
        convergence_blocks[candidate_index, 2] =
            [candidate_index 2candidate_index; 2candidate_index candidate_index]
    end
    convergence_blocks[2, 2][2, 2] = NaN
    convergence_blocks[3, 2][2, 2] = NaN
    snapshot = ELSA.convergence_snapshot(convergence_blocks, params, 3, 1)
    @test snapshot.sample_count == 3
    @test snapshot.median_magnitude[1] ≈ sqrt(10)
    @test snapshot.standard_deviation[1] ≈ sqrt(2.5)
    @test snapshot.valid_sample_counts == [3, 3]
    @test snapshot.median_coverage == [1.0, 0.75]

    # Build and update the figure without serving a browser, as in non-interactive tests.
    convergence_plot = ELSA.create_sensitivity_convergence_plot(
        params, 5; sensitivity_threshold = 0.25)
    @test convergence_plot.sensitivity_threshold == 0.25
    @test_throws ArgumentError ELSA.create_sensitivity_convergence_plot(
        params, 5; sensitivity_threshold = -0.1)
    for state_index in 1:5
        figure_snapshot = ELSA.SensitivityConvergenceSnapshot(
            state_index, state_index, [1.0, 2.0], [0.1, 0.2],
            [state_index, state_index], [1.0, 0.8])
        @test ELSA.update_sensitivity_convergence_plot!(convergence_plot, figure_snapshot) === nothing
    end
    @test convergence_plot.next_state == 6
    @test_throws ArgumentError ELSA.update_sensitivity_convergence_plot!(
        convergence_plot,
        ELSA.SensitivityConvergenceSnapshot(
            5, 5, [1.0, 2.0], [0.1, 0.2], [5, 5], [1.0, 0.8]))

    # The voltage-sensitivity figure accepts candidate points live and medians only at the end.
    voltage_plot = ELSA.create_voltage_sensitivity_plot(params; sensitivity_threshold = 0.25)
    @test voltage_plot.sensitivity_threshold == 0.25
    @test_throws ArgumentError ELSA.create_voltage_sensitivity_plot(
        params; sensitivity_threshold = Inf)
    ELSA.add_voltage_sensitivity_candidate!(voltage_plot, [1.0, NaN])
    ELSA.add_voltage_sensitivity_candidate!(voltage_plot, [2.0, 3.0])
    @test length(voltage_plot.points[]) == 3
    @test all(isnan, voltage_plot.median_values[])
    @test_throws ArgumentError ELSA.add_voltage_sensitivity_candidate!(voltage_plot, [1.0])
    ELSA.finish_voltage_sensitivity_plot!(voltage_plot, [1.5, 3.0])
    @test voltage_plot.median_values[] == [1.5, 3.0]
    @test voltage_plot.color_range[] == (log10(1.5), log10(3.0))
    @test occursin("physically important", ELSA.SENSITIVITY_INTERPRETATION_WARNING)

    # Autosave overwrites one PDF after every plot update, then keeps only the final file.
    autosave_dir = mktempdir()
    autosave = ELSA.FigureAutosave(autosave_dir, "voltage")
    saved_plot = ELSA.create_voltage_sensitivity_plot(params; autosave)
    ELSA.add_voltage_sensitivity_candidate!(saved_plot, [1.0, 2.0])
    saved_path = joinpath(autosave_dir, "voltage.pdf")
    @test isfile(saved_path)
    first_contents = read(saved_path)
    ELSA.add_voltage_sensitivity_candidate!(saved_plot, [3.0, 4.0])
    @test read(saved_path) != first_contents
    ELSA.finish_voltage_sensitivity_plot!(saved_plot, [2.0, 3.0])
    @test filesize(saved_path) > 0
    @test readdir(autosave_dir) == ["voltage.pdf"]
    @test !ELSA.autosave_figure!(nothing, saved_plot.figure)

    convergence_autosave_dir = mktempdir()
    saved_convergence = ELSA.create_sensitivity_convergence_plot(
        params, 2; autosave = ELSA.FigureAutosave(convergence_autosave_dir, "convergence"))
    ELSA.update_sensitivity_convergence_plot!(
        saved_convergence, ELSA.SensitivityConvergenceSnapshot(1, 1, [1.0, 2.0], [0.1, 0.2], [1, 1], [1.0, 1.0]))
    ELSA.update_sensitivity_convergence_plot!(
        saved_convergence, ELSA.SensitivityConvergenceSnapshot(2, 2, [1.0, 2.0], [0.1, 0.2], [2, 2], [1.0, 1.0]))
    @test isfile(joinpath(convergence_autosave_dir, "convergence.pdf"))

    # Collinearity: identical rows give 1, orthogonal rows 0, and NaN measurements are skipped.
    params3 = [
        ParameterBound(:a, 0.0, 1.0, :real, :linear, "", "a"),
        ParameterBound(:b, 0.0, 1.0, :real, :linear, "", "b"),
        ParameterBound(:c, 0.0, 1.0, :real, :linear, "", "c"),
    ]
    collinearity_blocks = Matrix{Union{Nothing, Matrix{Float64}}}(undef, 1, 1)
    collinearity_blocks[1, 1] = [1.0 2.0 NaN 4.0; 2.0 4.0 9.0 8.0; 1.0 -0.5 0.0 0.0]
    psi = ELSA.candidate_collinearity(collinearity_blocks, params3, 1)
    @test psi[1, 2] ≈ 1.0
    @test psi[1, 3] ≈ 0.0 atol = 1e-12
    @test psi == psi'

    # Summary and pair list require both parameters to have a non-negligible median magnitude.
    summary = ELSA.CollinearitySummary(
        [1.0 0.9 0.8; 0.9 1.0 0.1; 0.8 0.1 1.0], [1.0 0.95 0.9; 0.95 1.0 0.2; 0.9 0.2 1.0],
        [1.0, 0.5, 0.01])
    pairs = ELSA.collinear_pairs(summary, params3)
    @test Tuple.(eachrow(pairs[:, [:i, :j]])) == [(:a, :b)]

    # A (0.9, 0.8) pair is removed only above psi_th; the weaker parameter goes.
    filtered = ELSA.filter_collinear_parameters(summary, params3; psi_th = 0.85)
    @test filtered.retained == [:a, :c]
    @test filtered.removed.removed == [:b] && filtered.removed.kept == [:a]
    @test ELSA.filter_collinear_parameters(summary, params3; psi_th = 0.95).retained == [:a, :b, :c]
    @test_throws ArgumentError ELSA.filter_collinear_parameters(summary, params3; psi_th = 1.0)

    # Threshold selection keeps retained parameters whose median sensitivity reaches the threshold.
    by_threshold = ELSA.select_parameters_by_sensitivity(summary, params3, [:a, :b, :c];
                                                         sensitivity_threshold = 0.1)
    @test by_threshold.selected == [:a, :b] && by_threshold.below_threshold == [:c]
    @test ELSA.select_parameters_by_sensitivity(summary, params3, [:b, :c]).selected == [:b]
    @test_throws ArgumentError ELSA.select_parameters_by_sensitivity(summary, params3, [:z])

    # Orthogonal selection. Row 1 is strong, row 2 is almost the same effect, row 3 is weaker but
    # independent: by magnitude the order is 1, 2, 3; by independent influence it is 1, 3, 2.
    orth_names = [:a, :b, :c]
    S_orth = [4.0 0.0 0.0 0.0
              3.99 0.1 0.0 0.0
              0.0 0.0 1.5 0.0]
    orth = ELSA.rank_parameters_orthogonally(S_orth, orth_names; lambda_threshold = 0.5)
    @test orth.ranking == [:a, :c, :b]
    @test length(orth.min_eigenvalues) == 3 && issorted(orth.min_eigenvalues; rev = true)
    @test orth.min_eigenvalues[1] ≈ 16.0
    @test orth.selected == [:a, :c] && orth.below_threshold == [:b]
    @test ELSA.rank_parameters_orthogonally(S_orth, orth_names; lambda_threshold = 1e-9).selected ==
          [:a, :c, :b]
    @test isempty(ELSA.rank_parameters_orthogonally(S_orth, orth_names; lambda_threshold = 1e6).selected)
    @test_throws ArgumentError ELSA.rank_parameters_orthogonally(S_orth, [:a, :b])
    @test_throws ArgumentError ELSA.rank_parameters_orthogonally(S_orth, orth_names; lambda_threshold = 0.0)
    @test_throws ArgumentError ELSA.rank_parameters_orthogonally(
        [1.0 NaN; 0.0 1.0; 1.0 1.0], orth_names)

    # The minimum eigenvalue of a prefix is the one of S_I S_Iᵀ for the ranked rows.
    prefix = S_orth[[1, 3], :]
    @test orth.min_eigenvalues[2] ≈ ELSA.eigmin(ELSA.Symmetric(prefix * prefix'))

    # The magnitude threshold keeps both near-duplicates, the orthogonal ranking pushes one down.
    magnitude = vec(sqrt.(sum(abs2, S_orth; dims = 2)))
    @test sortperm(magnitude; rev = true) == [1, 2, 3] && orth.ranking[2] == :c

    # The collinearity figure shows only the lower triangle and highlights above-threshold pairs.
    collinearity_plot = ELSA.create_collinearity_plot(params3)
    ELSA.finish_collinearity_plot!(collinearity_plot, summary.median_collinearity,
                                   summary.sensitivity_median)
    @test count(!isnan, collinearity_plot.highlighted_values[]) == 1
    @test isnan(collinearity_plot.faded_values[][1, 1])
    @test_throws ArgumentError ELSA.finish_collinearity_plot!(
        collinearity_plot, ones(2, 2), [1.0, 1.0])
    @test occursin("physically related", ELSA.COLLINEARITY_INTERPRETATION_WARNING)

    # Every candidate/case unit contains one signed sensitivity block per current density.
    convergence_updates = ELSA.SensitivityConvergenceSnapshot[]
    candidate_updates = Tuple{Int, Vector{Float64}}[]
    result = ELSA.run_local_sensitivity_simulations(
        records, params, cases, cfg;
        simulate_fn = simulate_voltage,
        on_convergence_update = snapshot -> push!(convergence_updates, snapshot),
        on_candidate_update = (index, magnitudes) -> push!(candidate_updates, (index, magnitudes)))
    @test size(result.sensitivities) == (2, 2)
    @test size(result.theta) == (2, 2)
    @test result.theta[:, 1] ≈ [0.2, 0.8]
    @test [record.id for record in result.screening_records] == [1, 2]
    @test all(==(:complete), result.statuses)
    @test all(size(block) == (2, 3) for block in result.sensitivities)
    @test all(all(mask) for mask in result.validity_masks)
    @test all(result.sensitivities[1, 1][1, :] .> 0.0)
    @test result.sensitivities[1, 1][2, 1] < 0.0
    @test result.sensitivities[1, 1][2, 2] > 0.0
    @test sum(values(result.run_status_counts)) == 2 * 2 * 2 * 3
    @test isempty(result.run_errors)
    # Every (parameter, level) pair was run once per candidate and operating case, and all completed.
    @test size(result.level_run_counts) == (2, 3, length(ELSA.RUN_STATUSES))
    @test all(result.level_run_counts[:, :, 1] .== 4)
    @test sum(result.level_run_counts[:, :, 2:end]) == 0
    @test result.execution_time >= 0.0
    @test [snapshot.sample_count for snapshot in convergence_updates] == [1, 2]
    @test [snapshot.state_index for snapshot in convergence_updates] == [1, 2]
    @test sort([index for (index, _) in candidate_updates]) == [1, 2]
    @test all(length(magnitudes) == length(params) for (_, magnitudes) in candidate_updates)
    @test !isfile(joinpath(cfg.output_dir, "extended_local_sensitivity_checkpoint.jld2"))

    # The finished run is archived and can be reloaded and re-analysed without simulating again.
    archive_path = ELSA.extended_local_result_path(cfg)
    @test isfile(archive_path)
    reloaded = ELSA.load_extended_local_sensitivity_result(archive_path)
    @test reloaded.sensitivities == result.sensitivities
    @test reloaded.statuses == result.statuses && reloaded.theta == result.theta
    @test [c.id for c in reloaded.candidates] == [c.id for c in result.candidates]
    @test [p.name for p in reloaded.params] == [:p1, :p2]
    # The median matrix aligns measurements by operating case and current density, and ignores
    # unfinished blocks and non-finite entries.
    S_median = ELSA.median_sensitivity_matrix(reloaded)
    @test size(S_median) == (length(params), length(cases) * length(grid))
    @test all(isfinite, S_median)
    block_values(i, c, k) = reloaded.sensitivities[k, c][i, 1]
    @test S_median[2, 1] ≈ ELSA.median([block_values(2, 1, 1), block_values(2, 1, 2)])
    partial = ELSA.ExtendedLocalSimulationResult(
        reloaded.config, reloaded.params, reloaded.screening_records, reloaded.candidates,
        reloaded.theta, reloaded.operating_cases, copy(reloaded.sensitivities),
        reloaded.validity_masks, reloaded.statuses, reloaded.unit_times,
        reloaded.run_status_counts, reloaded.run_errors, reloaded.execution_time)
    partial.sensitivities[1, 1] = nothing
    @test ELSA.median_sensitivity_matrix(partial)[2, 1] ≈ block_values(2, 1, 2)
    wrong_shape = copy(reloaded.sensitivities)
    wrong_shape[1, 1] = zeros(length(params) + 1, length(grid))
    @test_throws ArgumentError ELSA.median_sensitivity_matrix(ELSA.ExtendedLocalSimulationResult(
        reloaded.config, reloaded.params, reloaded.screening_records, reloaded.candidates,
        reloaded.theta, reloaded.operating_cases, wrong_shape, reloaded.validity_masks,
        reloaded.statuses, reloaded.unit_times, reloaded.run_status_counts, reloaded.run_errors,
        reloaded.execution_time))
    orth_result = ELSA.select_parameters_orthogonally(reloaded, [:p1, :p2]; lambda_threshold = 1e-9)
    @test sort(orth_result.ranking) == [:p1, :p2] && orth_result.n_measurements == length(cases) * length(grid)
    @test_throws ArgumentError ELSA.select_parameters_orthogonally(reloaded, [:p1, :unknown])
    @test_throws ArgumentError ELSA.select_parameters_orthogonally(reloaded, Symbol[])
    analysis_dir = mktempdir()
    analysis = ELSA.analyze_extended_local_sensitivity(
        reloaded; output_dir = analysis_dir, figures = false)
    @test isfile(joinpath(analysis_dir, "collinear_pairs.csv"))
    @test isfile(joinpath(analysis_dir, "sensitivity_summary.csv"))
    yaml_summary = AlphaPEM.Parametrisation.ExtendedLocalSensitivityAnalysis.YAML.load_file(
        analysis.summary_yaml)
    @test yaml_summary["design"]["n_parameters"] == 2
    @test yaml_summary["metadata"]["seed"] == result.config.seed
    @test sort(yaml_summary["selection"]["analysed"]) == ["p1", "p2"]
    @test length(yaml_summary["metadata"]["config_sha256"]) == 64
    @test analysis.summary.parameter == [:p1, :p2] && analysis.plots === nothing
    @test sort(vcat(analysis.threshold_selection.selected, analysis.threshold_selection.below_threshold)) ==
          sort(analysis.collinearity_filter.retained)
    @test sort(vcat(analysis.orthogonal_selection.selected, analysis.orthogonal_selection.below_threshold)) ==
          sort(analysis.collinearity_filter.retained)
    @test analysis.summary.selected_by_threshold isa Vector{Bool} &&
          analysis.summary.selected_by_orthogonal isa Vector{Bool}
    @test sort(collect(skipmissing(analysis.summary.orthogonal_rank))) ==
          collect(1:length(analysis.collinearity_filter.retained))
    @test yaml_summary["thresholds"]["lambda_threshold"] == result.config.lambda_threshold
    @test haskey(yaml_summary["selection"], "orthogonal") && haskey(yaml_summary["selection"], "threshold")
    figure_dir = mktempdir()
    with_figures = ELSA.analyze_extended_local_sensitivity(
        reloaded; output_dir = figure_dir, interactive_figures = false)
    @test with_figures.plots !== nothing && isfile(joinpath(figure_dir, "collinearity.pdf"))
    reanalysis = ELSA.reanalyze_extended_local_sensitivity(
        ELSA.ExtendedLocalSensitivityConfig(
            current_density_grid = grid, n_levels = 3, output_dir = figure_dir, psi_th = 0.5);
        path = archive_path, interactive_figures = false)
    @test reanalysis.result.config.psi_th == 0.5
    @test reanalysis.result.sensitivities == result.sensitivities
    @test_throws ArgumentError ELSA.load_extended_local_sensitivity_result(
        joinpath(analysis_dir, "collinear_pairs.csv"))
    @test_throws ArgumentError ELSA.load_extended_local_sensitivity_result(
        joinpath(analysis_dir, "missing.jld2"))
    no_archive_cfg = ELSA.ExtendedLocalSensitivityConfig(
        current_density_grid = grid, n_levels = 3, parallel = false,
        checkpoint_frequency = 0, save_result = false, output_dir = mktempdir())
    ELSA.run_local_sensitivity_simulations(records, params, cases, no_archive_cfg;
                                           simulate_fn = simulate_voltage)
    @test !isfile(ELSA.extended_local_result_path(no_archive_cfg))

    # Current-density summaries can be requested directly from a completed simulation block.
    block_summary = ELSA.summarize_current_density_sensitivities(result, 1, 1)
    @test size(block_summary, 1) == 2 * (1 + length(cfg.current_density_zones))
    @test all(block_summary.valid_points .<= block_summary.total_points)

    # Partial curves keep their valid current prefix; higher-current sensitivities remain NaN.
    partial_simulator(theta, operating_case) = ELSA.VoltageCurve(
        copy(grid), [0.9 + theta[1] * 0.1, 0.8 + theta[2] * 0.1, NaN],
        BitVector([true, true, false]))
    partial_cfg = ELSA.ExtendedLocalSensitivityConfig(
        current_density_grid = grid,
        n_levels = 3,
        parallel = false,
        checkpoint_frequency = 0,
        output_dir = mktempdir(),
    )
    partial_result = ELSA.run_local_sensitivity_simulations(
        records[1:1], params, cases[1:1], partial_cfg; simulate_fn = partial_simulator)
    @test partial_result.statuses[1, 1] == :partial
    @test partial_result.validity_masks[1, 1] == BitMatrix([1 1 0; 1 1 0])
    @test all(isnan, partial_result.sensitivities[1, 1][:, 3])

    # Thrown simulation errors are isolated, counted, and yield an invalid block.
    failing_simulator(theta, operating_case) = error("injected simulation failure")
    failed_result = ELSA.run_local_sensitivity_simulations(
        records[1:1], params, cases[1:1], partial_cfg; simulate_fn = failing_simulator)
    @test failed_result.statuses[1, 1] == :invalid
    @test failed_result.run_status_counts[:failed] == 6
    @test sum(values(failed_result.run_errors)) == 6
    @test all(isnan, failed_result.sensitivities[1, 1])
    @test all(failed_result.level_run_counts[:, :, 4] .== 1)
    @test sum(failed_result.level_run_counts[:, :, 1:3]) == 0

    # The candidate cap simulates only the first accepted candidates, in design order.
    capped_cfg = ELSA.ExtendedLocalSensitivityConfig(
        current_density_grid = grid, n_levels = 3, parallel = false, checkpoint_frequency = 0,
        save_result = false, min_accepted_candidates = 0, max_accepted_candidates = 1,
        output_dir = mktempdir())
    capped = ELSA.run_local_sensitivity_simulations(
        records, params, cases, capped_cfg; simulate_fn = simulate_voltage)
    @test [c.id for c in capped.candidates] == [1]
    @test size(capped.sensitivities) == (1, 2)
    @test [r.id for r in capped.screening_records] == [1, 2]
    @test_throws ArgumentError ELSA.validate_config(
        ELSA.ExtendedLocalSensitivityConfig(max_accepted_candidates = 0))
    @test_throws ArgumentError ELSA.validate_config(   # below the default minimum of 50
        ELSA.ExtendedLocalSensitivityConfig(max_accepted_candidates = 10))
    @test ELSA.validate_config(ELSA.ExtendedLocalSensitivityConfig(
        max_accepted_candidates = 50)).max_accepted_candidates == 50

    # Failure diagnostics: a parameter whose lower bound cannot be simulated is flagged as such.
    diag_cfg = ELSA.ExtendedLocalSensitivityConfig(
        current_density_grid = grid, n_levels = 5, parallel = false, checkpoint_frequency = 0,
        save_result = false, output_dir = mktempdir())
    lower_bound_failing(theta, operating_case) =
        theta[1] == 0.0 ? nothing : simulate_voltage(theta, operating_case)
    diag_result = ELSA.run_local_sensitivity_simulations(
        records, params, cases, diag_cfg; simulate_fn = lower_bound_failing)
    failure_table = ELSA.run_failure_table(diag_result)
    @test size(failure_table, 1) == 2 * 5
    @test failure_table.physical_value[1:5] ≈ [0.0, 0.25, 0.5, 0.75, 1.0]
    first_level = failure_table[(failure_table.parameter .== :p1) .& (failure_table.level .== 1), :]
    @test first_level.n_runs == [4] && first_level.n_invalid == [4] && first_level.failure_rate == [1.0]
    @test sum(failure_table.n_invalid) == 4 && all(failure_table.n_failed .== 0)
    @test all(failure_table.truncation_rate .== 0.0)
    bound_table = ELSA.pathological_bounds(failure_table)
    @test bound_table.parameter == [:p1, :p2]        # worst offender first
    @test bound_table.diagnosis == [:lower_bound, :ok]
    @test bound_table.lower_failure_rate[1] == 1.0 && bound_table.interior_failure_rate[1] == 0.0
    @test bound_table.lower_value[1] == 0.0 && bound_table.upper_value[1] == 1.0
    @test bound_table.failure_rate_L1 == [1.0, 0.0] && bound_table.failure_rate_L3 == [0.0, 0.0]
    @test names(bound_table)[1:2] == ["parameter", "diagnosis"]

    # Failures spread over the interior levels are not attributed to the bounds.
    spread_failing(theta, operating_case) =
        theta[2] >= 0.5 ? nothing : simulate_voltage(theta, operating_case)
    spread_result = ELSA.run_local_sensitivity_simulations(
        records[2:2], params, cases, diag_cfg; simulate_fn = spread_failing)
    spread_bounds = ELSA.pathological_bounds(ELSA.run_failure_table(spread_result))
    @test spread_bounds.diagnosis[spread_bounds.parameter .== :p2] == [:all_levels]

    # The diagnostics are exported, reported in the YAML summary and returned by the analysis.
    diag_dir = mktempdir()
    diag_analysis = @test_logs (:warn, r"make the simulations fail") match_mode = :any ELSA.analyze_extended_local_sensitivity(
        diag_result; output_dir = diag_dir, figures = false)
    # One file only: one row per parameter, with the rates of every level.
    @test isfile(joinpath(diag_dir, "failure_diagnostics.csv"))
    @test !isfile(joinpath(diag_dir, "pathological_bounds.csv"))
    exported = ELSA.CSV.read(joinpath(diag_dir, "failure_diagnostics.csv"), ELSA.DataFrame)
    @test exported.parameter == ["p1", "p2"] && exported.diagnosis == ["lower_bound", "ok"]
    @test exported.failure_rate_L1 == [1.0, 0.0] && all(exported.failure_rate_L5 .== 0.0)
    @test hasproperty(exported, :truncation_rate_L5) && !hasproperty(exported, :failure_rate_L6)
    @test diag_analysis.pathological_bounds.diagnosis == [:lower_bound, :ok]
    diag_yaml = AlphaPEM.Parametrisation.ExtendedLocalSensitivityAnalysis.YAML.load_file(
        diag_analysis.summary_yaml)
    @test diag_yaml["simulations"]["pathological_bounds"] == Dict("p1" => "lower_bound")
    @test diag_yaml["screening"]["n_accepted"] == 2 && diag_yaml["screening"]["n_simulated"] == 2

    # The SUNDIALS messages are muted during the run only, and the previous setting is restored.
    withenv("SUNLOGGER_ERROR_FILENAME" => "keep.log") do
        restore = ELSA._mute_solver_messages!(true)
        @test ENV["SUNLOGGER_ERROR_FILENAME"] in ("/dev/null", "NUL")
        restore()
        @test ENV["SUNLOGGER_ERROR_FILENAME"] == "keep.log"
        ELSA._mute_solver_messages!(false)()
        @test ENV["SUNLOGGER_ERROR_FILENAME"] == "keep.log"
    end
    withenv("SUNLOGGER_ERROR_FILENAME" => nothing) do
        restore = ELSA._mute_solver_messages!(true)
        restore()
        @test !haskey(ENV, "SUNLOGGER_ERROR_FILENAME")
    end

    # Resume skips a committed block and gives the same result as an uninterrupted run.
    resume_dir = mktempdir()
    resume_cfg = ELSA.ExtendedLocalSensitivityConfig(
        current_density_grid = [0.0, 0.1],
        n_levels = 3,
        parallel = false,
        checkpoint_frequency = 1,
        output_dir = resume_dir,
    )
    interrupt_once = Ref(true)
    run_count = Ref(0)
    function interrupting_simulator(theta, operating_case)
        run_count[] += 1
        if interrupt_once[] && run_count[] == 7
            interrupt_once[] = false
            throw(InterruptException())
        end
        v = [0.9 + 0.1 * theta[1], 0.8 + 0.1 * theta[2]]
        return ELSA.VoltageCurve([0.0, 0.1], v, trues(2))
    end
    resume_records = [
        ELSA.ScreeningRecord(1, [0.2, 0.8], :accepted, 0.0, Float64[]),
        ELSA.ScreeningRecord(2, [0.7, 0.3], :accepted, 0.0, Float64[]),
    ]
    resume_cases = [ELSA.OperatingCase("resume_case", AlphaPEM.Config.OperatingConditions())]
    checkpoint_path = joinpath(resume_dir, "extended_local_sensitivity_checkpoint.jld2")
    @test_throws InterruptException ELSA.run_local_sensitivity_simulations(
        resume_records, params, resume_cases, resume_cfg;
        simulate_fn = interrupting_simulator)
    @test isfile(checkpoint_path)
    elapsed_before_resume = ELSA.JLD2.load(checkpoint_path, "elapsed_time")
    @test elapsed_before_resume > 0.0

    resumed_cfg = ELSA.ExtendedLocalSensitivityConfig(
        current_density_grid = [0.0, 0.1],
        n_levels = 3,
        parallel = false,
        resume = true,
        checkpoint_frequency = 1,
        output_dir = resume_dir,
    )
    # A resumed run reuses the screening stored in the checkpoint instead of screening again.
    @test ELSA.restored_screening_records(resume_cfg) === nothing
    restored = ELSA.restored_screening_records(resumed_cfg)
    @test [r.id for r in restored] == [1, 2] && [r.status for r in restored] == [:accepted, :accepted]
    @test ELSA._struct_to_string(resume_cfg.current_density_grid) ==
          ELSA._struct_to_string(resumed_cfg.current_density_grid)
    @test ELSA._struct_to_string(resume_cfg.current_density_zones) ==
          ELSA._struct_to_string(resumed_cfg.current_density_zones)
    resumed = ELSA.run_local_sensitivity_simulations(
        resume_records, params, resume_cases, resumed_cfg;
        simulate_fn = interrupting_simulator)
    @test run_count[] == 13 # Six runs for the saved first block, one interrupted run, and six resumed runs.
    @test all(==(:complete), resumed.statuses)
    @test resumed.execution_time > elapsed_before_resume
    @test !isfile(checkpoint_path)

    uninterrupted_cfg = ELSA.ExtendedLocalSensitivityConfig(
        current_density_grid = [0.0, 0.1],
        n_levels = 3,
        parallel = false,
        checkpoint_frequency = 0,
        output_dir = mktempdir(),
    )
    uninterrupted_simulator(theta, operating_case) =
        ELSA.VoltageCurve([0.0, 0.1], [0.9 + 0.1 * theta[1], 0.8 + 0.1 * theta[2]], trues(2))
    uninterrupted = ELSA.run_local_sensitivity_simulations(
        resume_records, params, resume_cases, uninterrupted_cfg;
        simulate_fn = uninterrupted_simulator)
    @test resumed.statuses == uninterrupted.statuses
    @test resumed.run_status_counts == uninterrupted.run_status_counts
    @test resumed.run_errors == uninterrupted.run_errors
    for candidate_index in eachindex(resume_records)
        @test isequal(resumed.sensitivities[candidate_index, 1],
                      uninterrupted.sensitivities[candidate_index, 1])
    end

    # With multiple Julia threads, scheduler order does not change any block values.
    if Threads.nthreads() > 1
        parallel_cfg = ELSA.ExtendedLocalSensitivityConfig(
            current_density_grid = grid,
            n_levels = 3,
            parallel = true,
            checkpoint_frequency = 0,
            output_dir = mktempdir(),
        )
        parallel_result = ELSA.run_local_sensitivity_simulations(
            records, params, cases, parallel_cfg; simulate_fn = simulate_voltage)
        @test parallel_result.statuses == result.statuses
        for candidate_index in eachindex(records), case_index in eachindex(cases)
            @test isequal(
                parallel_result.sensitivities[candidate_index, case_index],
                result.sensitivities[candidate_index, case_index],
            )
        end

        # Parallel completion events still publish cumulative prefixes in candidate order.
        parallel_updates = ELSA.SensitivityConvergenceSnapshot[]
        ELSA.run_local_sensitivity_simulations(
            records, params, cases, parallel_cfg;
            simulate_fn = simulate_voltage,
            on_convergence_update = snapshot -> push!(parallel_updates, snapshot),
        )
        @test [snapshot.sample_count for snapshot in parallel_updates] == [1, 2]
        @test [snapshot.state_index for snapshot in parallel_updates] == [1, 2]

    end
end

@testset "ExtendedLocalSensitivityAnalysis AlphaPEM engine smoke test" begin
    numerical_params = AlphaPEM.Config.NumericalParams(
        nb_gc = 5, nb_gdl = 2, nb_mpl = 1, nb_man = 1, rtol = 1e-2, atol = 1e-4,
        maxiters = 1e4, max_run_time_s = 60.0, save_freq = 100.0)
    cfg = ELSA.ExtendedLocalSensitivityConfig(
        current_density_grid = [0.0, 0.05, 0.1],
        delta_t_ini = 10.0,
        v_load = 0.01e4,
        delta_t_break = 10.0,
        delta_t_break_lower_0_3 = 10.0,
        delta_t_break_OCV = 10.0,
        delta_t_measurement = 5.0,
        numerical_params = numerical_params,
        parameter_subset = [:Hmem, :Re],
        n_levels = 3,
        max_run_time_s = 60.0,
        parallel = false,
        checkpoint_frequency = 0,
        output_dir = mktempdir(),
    )
    nominal_fuel_cell = AlphaPEM.Fuelcell.create_fuelcell(
        cfg.fuel_cell_type, cfg.voltage_zone; year = cfg.year, nb_gc = cfg.nb_gc)
    default_params, _ = ELSA.select_parameters(cfg)
    params = ELSA.Calibration.ParameterBound[]
    nominal_values = Float64[]
    for default_param in default_params
        nominal = clamp(
            Float64(getfield(nominal_fuel_cell.physical_parameters, default_param.name)),
            default_param.min,
            default_param.max,
        )
        push!(nominal_values, nominal)
        parameter_span = max(abs(nominal) * 0.001, eps(Float64))
        push!(params, ELSA.Calibration.ParameterBound(
            default_param.name,
            max(default_param.min, nominal - parameter_span),
            min(default_param.max, nominal + parameter_span),
            default_param.type,
            :linear,
            default_param.unit,
            default_param.description,
            default_param.latex,
        ))
    end
    records = [ELSA.ScreeningRecord(1, nominal_values, :accepted, 0.0, Float64[])]
    conditions = AlphaPEM.Config.OperatingConditions(
        Pa_des = 2.0e5, Pc_des = 1.8e5, Sa = 3.0, Sc = 4.0)
    cases = [ELSA.OperatingCase("smoke_case", conditions)]

    @test ELSA._numerical_params_for_local_simulation(cfg).max_run_time_s == cfg.max_run_time_s
    result = ELSA.run_local_sensitivity_simulations(records, params, cases, cfg)
    @test size(result.sensitivities) == (1, 1)
    @test size(result.sensitivities[1, 1]) == (2, 3)
    @test result.statuses[1, 1] in (:complete, :partial)
    @test any(result.validity_masks[1, 1])
    @test result.run_status_counts[:complete] == 6
    @test result.run_status_counts[:failed] == 0
end
