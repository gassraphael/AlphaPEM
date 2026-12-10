# -*- coding: utf-8 -*-

"""
Benchmark `run_step`, `run_pola` and `run_eis` across configurable `nb_gc` values.

For each scenario/`nb_gc` combination, the benchmark records:
- Optionally, repeated first calls in separate Julia processes, with the number of trials
  controlled by `BENCHMARK_RUNS`. Each includes JIT compilation and the simulation itself,
  but excludes process startup and package loading.
- Repeated execution times after compilation in the main process, using the same number of trials.

Defaults:
- nb_gc values: 1, 5
- runs per phase and scenario/nb_gc: 5 (BENCHMARK_RUNS=5)
- compilation timing: enabled (toggle `INCLUDE_COMPILATION_TIMING` below)

Outputs:
- Console summary
- CSV file: results/benchmark/benchmark_nb_gc.csv
"""

import Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using Dates
using Printf
using Statistics
using AlphaPEM.Config: SimulationConfig, StepParams, PolarizationParams, EISParams, NumericalParams
using AlphaPEM.Application: run_simulation

const DEFAULT_NB_GC_VALUES = [1, 5]
# Set to false to skip first-call measurements in fresh Julia processes.
const INCLUDE_COMPILATION_TIMING = false
const COLD_RESULT_MARKER = "__ALPHAPEM_COLD_RESULT__"
const BENCHMARK_SCENARIOS = ("step", "pola", "eis")
const BENCHMARK_PHASES = INCLUDE_COMPILATION_TIMING ?
    ("first_run_with_compilation", "measured") : ("measured",)

function parse_nb_gc_values()
    raw = strip(get(ENV, "BENCHMARK_NB_GC", ""))
    isempty(raw) && return DEFAULT_NB_GC_VALUES

    vals = Int[]
    for token in split(raw, ',')
        parsed = tryparse(Int, strip(token))
        parsed === nothing && throw(ArgumentError("Invalid BENCHMARK_NB_GC token: $(token)"))
        parsed >= 1 || throw(ArgumentError("BENCHMARK_NB_GC values must be >= 1."))
        push!(vals, parsed)
    end
    return unique(vals)
end

function make_step_cfg(nb_gc::Int)
    step = StepParams(
        delta_t_ini = 30.0 * 60.0,
        delta_t_load = 30.0,
        delta_t_break = 2.0 * 60.0,
        i_ini = 1.0e4,
        i_step = 1.5e4,
    )
    return SimulationConfig(
        type_fuel_cell = :ZSW_nominal,
        type_current = step,
        numerical_parameters = NumericalParams(nb_gc = nb_gc),
        type_auxiliary = :no_auxiliary,
        type_purge = :no_purge,
        type_display = :no_display,
        display_timing = :postrun,
    )
end

function make_pola_cfg(nb_gc::Int)
    pola = PolarizationParams(
        delta_t_ini = 30.0 * 60.0,
        di_step = 0.05e4,
        v_load = 0.01e4,
        delta_t_break = 5 * 60.0,
        i_max = NaN,
    )
    return SimulationConfig(
        type_fuel_cell = :ZSW_nominal,
        type_current = pola,
        numerical_parameters = NumericalParams(nb_gc = nb_gc),
        voltage_zone = :full,
        type_auxiliary = :no_auxiliary,
        type_purge = :no_purge,
        type_display = :no_display,
        display_timing = :postrun,
    )
end

function make_eis_cfg(nb_gc::Int)
    current_params = EISParams(
        i_EIS = 1.0e4,        # (A/m²). Parameters for the EIS curve.
        ratio = 5.0 / 100.0,  # (.). Parameters for the EIS curve.
        f_power_min = -3.0,   # (.). Power of the minimum frequency for the EIS current density function.
        f_power_max = 5.0,    # (.). Power of the maximum frequency for the EIS current density function.
        nb_f = 90,            # (.). Number of frequencies tested for the EIS current density function.
        nb_points = 50,       # (.). Number of points calculated per specific period for the EIS current density function.
    )

    return SimulationConfig(
        type_fuel_cell = :ZSW_nominal,
        type_current = current_params,
        numerical_parameters = NumericalParams(nb_gc = nb_gc),
        type_auxiliary = :no_auxiliary,
        type_purge = :no_purge,
        type_display = :no_display,
        display_timing = :postrun
    )
end

function make_cfg(scenario::String, nb_gc::Int)
    if scenario == "step"
        return make_step_cfg(nb_gc)
    elseif scenario == "pola"
        return make_pola_cfg(nb_gc)
    elseif scenario == "eis"
        return make_eis_cfg(nb_gc)
    end
    throw(ArgumentError("Unknown benchmark scenario: $(scenario)"))
end

function timed_run(cfg::SimulationConfig)
    GC.gc()
    m = @timed try
        run_simulation(cfg)
        :ok
    catch err
        err
    end
    status = m.value == :ok ? "ok" : "fail"
    err_msg = status == "ok" ? "" : sprint(showerror, m.value)
    return (status = status, err = err_msg, time_s = m.time, alloc_gb = m.bytes / 1e9, gc_s = m.gctime)
end

function run_cold_worker()
    length(ARGS) == 3 || throw(ArgumentError("Cold worker expects a scenario and nb_gc value."))
    scenario = ARGS[2]
    nb_gc = parse(Int, ARGS[3])
    result = timed_run(make_cfg(scenario, nb_gc))
    err = replace(result.err, '\t' => ' ', '\n' => ' ', '\r' => ' ')
    println(
        COLD_RESULT_MARKER, '\t',
        result.status, '\t',
        repr(result.time_s), '\t',
        repr(result.alloc_gb), '\t',
        repr(result.gc_s), '\t',
        err,
    )
end

function cold_timed_run(scenario::String, nb_gc::Int)
    project_dir = normpath(joinpath(@__DIR__, "..", ".."))
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$project_dir $(abspath(@__FILE__)) --cold-worker $scenario $nb_gc`
    output = try
        read(cmd, String)
    catch err
        if err isa Base.ProcessFailedException
            return (
                status = "fail",
                err = "Cold-start subprocess failed: $(sprint(showerror, err))",
                time_s = NaN,
                alloc_gb = NaN,
                gc_s = NaN,
            )
        end
        rethrow()
    end

    result_lines = filter(line -> startswith(line, COLD_RESULT_MARKER * '\t'), split(chomp(output), '\n'))
    length(result_lines) == 1 ||
        throw(ErrorException("Expected one cold-worker result line; received $(length(result_lines))."))
    fields = split(only(result_lines), '\t'; limit=6, keepempty=true)
    length(fields) == 6 || throw(ErrorException("Malformed cold-worker result: $(only(result_lines))"))

    return (
        status = fields[2],
        time_s = parse(Float64, fields[3]),
        alloc_gb = parse(Float64, fields[4]),
        gc_s = parse(Float64, fields[5]),
        err = fields[6],
    )
end

function result_row(phase::String, scenario::String, nb_gc::Int, run_index::Int, result)
    return (
        timestamp = Dates.format(now(), dateformat"yyyy-mm-ddTHH:MM:SS"),
        phase = phase,
        scenario = scenario,
        nb_gc = nb_gc,
        run_index = run_index,
        status = result.status,
        time_s = result.time_s,
        alloc_gb = result.alloc_gb,
        gc_s = result.gc_s,
        err = result.err,
    )
end

function compute_statistics(rows)
    stats = Dict()

    for phase in BENCHMARK_PHASES
        phase_rows = filter(r -> r.phase == phase, rows)
        for scenario in BENCHMARK_SCENARIOS
            scenario_rows = filter(r -> r.scenario == scenario, phase_rows)
            for nb_gc in sort(unique(r.nb_gc for r in scenario_rows))
                subset = filter(r -> r.nb_gc == nb_gc, scenario_rows)
                if !isempty(subset)
                    stats[(phase, scenario, nb_gc)] = (
                        avg_time = mean(r.time_s for r in subset),
                        avg_alloc = mean(r.alloc_gb for r in subset),
                        avg_gc = mean(r.gc_s for r in subset),
                        runs = length(subset),
                    )
                end
            end
        end
    end
    return stats
end

function print_statistics_table(rows)
    stats = compute_statistics(rows)
    isempty(stats) && return

    println("\n=== Summary Statistics (Average across runs) ===")
    @printf("%-30s | %-8s | %-6s | %-8s | %-10s | %-10s | %-10s\n",
        "Phase", "Scenario", "nb_gc", "Runs", "Time (s)", "Alloc (GB)", "GC (s)")
    println("----------------------------------------------------------------------------------------------")

    for phase in BENCHMARK_PHASES
        for scenario in BENCHMARK_SCENARIOS
            for nb_gc in sort(collect(Set(r.nb_gc for r in rows if r.scenario == scenario && r.phase == phase)))
                if haskey(stats, (phase, scenario, nb_gc))
                    s = stats[(phase, scenario, nb_gc)]
                    @printf("%-30s | %-8s | %-6d | %-8d | %-10.4f | %-10.4f | %-10.4f\n",
                        phase, scenario, nb_gc, s.runs, s.avg_time, s.avg_alloc, s.avg_gc)
                end
            end
        end
    end
end

function generate_output_path(base_dir::String, base_filename::String)
    date_str = Dates.format(Dates.today(), dateformat"yyyy-mm-dd")
    base_name = split(base_filename, '.')[1]
    ext = "csv"

    # Try base filename with date
    path = joinpath(base_dir, "$(base_name)_$(date_str).$(ext)")
    if !isfile(path)
        return path
    end

    # If exists, find next available number
    counter = 1
    while isfile(joinpath(base_dir, "$(base_name)_$(date_str)_$(counter).$(ext)"))
        counter += 1
    end

    return joinpath(base_dir, "$(base_name)_$(date_str)_$(counter).$(ext)")
end

function write_csv(path, rows)
    stats = compute_statistics(rows)

    open(path, "w") do io
        date_str = Dates.format(Dates.now(), dateformat"yyyy-mm-dd HH:MM:SS")
        println(io, "# Generated: $(date_str)")
        if !isempty(stats)
            println(io, "# SUMMARY STATISTICS (averages by phase)")
            println(io, "phase,scenario,nb_gc,runs,avg_time_s,avg_alloc_gb,avg_gc_s")
            for phase in BENCHMARK_PHASES
                for scenario in BENCHMARK_SCENARIOS
                    for nb_gc in sort(collect(Set(r.nb_gc for r in rows if r.scenario == scenario && r.phase == phase)))
                        if haskey(stats, (phase, scenario, nb_gc))
                            s = stats[(phase, scenario, nb_gc)]
                            println(io, "$(phase),$(scenario),$(nb_gc),$(s.runs),$(s.avg_time),$(s.avg_alloc),$(s.avg_gc)")
                        end
                    end
                end
            end
            println(io, "")
        end

        println(io, "timestamp,phase,scenario,nb_gc,run_index,status,time_s,alloc_gb,gc_s,error")
        for r in rows
            println(io, string(
                r.timestamp, ",",
                r.phase, ",",
                r.scenario, ",",
                r.nb_gc, ",",
                r.run_index, ",",
                r.status, ",",
                r.time_s, ",",
                r.alloc_gb, ",",
                r.gc_s, ",",
                replace(r.err, "," => ";"),
            ))
        end
    end
end

function print_summary(rows)
    println("\nBenchmark results")
    println("-----------------")
    println("First-call timings include JIT compilation and simulation execution.")
    for phase in BENCHMARK_PHASES
        phase_rows = filter(r -> r.phase == phase, rows)
        isempty(phase_rows) && continue
        title = phase == "first_run_with_compilation" ?
            "First calls (fresh Julia process)" : "Execution after compilation"
        println("\n", title)
        @printf("%-8s | %-6s | %-6s | %-8s | %-10s | %-10s | %-10s\n",
            "Scenario", "nb_gc", "Run", "Status", "Time (s)", "Alloc (GB)", "GC (s)")
        println("--------------------------------------------------------------------------------")
        for r in phase_rows
            @printf("%-8s | %-6d | %-6d | %-8s | %-10.4f | %-10.4f | %-10.4f\n",
                r.scenario, r.nb_gc, r.run_index, r.status, r.time_s, r.alloc_gb, r.gc_s)
        end
    end

    print_statistics_table(rows)
end

function main()
    runs = parse(Int, get(ENV, "BENCHMARK_RUNS", "5"))
    runs >= 1 || throw(ArgumentError("BENCHMARK_RUNS must be >= 1."))
    nb_gc_values = parse_nb_gc_values()

    out_dir = joinpath(@__DIR__, "..", "results", "benchmark")
    mkpath(out_dir)
    out_csv = generate_output_path(out_dir, "benchmark_nb_gc.csv")

    rows = NamedTuple[]

    if INCLUDE_COMPILATION_TIMING
        # Cold-start measurements: one first call per fresh Julia process.
        println("Measuring first calls in fresh Julia processes...")
        for scenario in BENCHMARK_SCENARIOS
            for nb_gc in nb_gc_values
                for i in 1:runs
                    println("First call ", i, "/", runs, " | scenario=", scenario, " nb_gc=", nb_gc)
                    result = cold_timed_run(scenario, nb_gc)
                    push!(rows, result_row("first_run_with_compilation", scenario, nb_gc, i, result))
                end
            end
        end
    end

    # Warm each configuration in this process before timing compiled executions.
    println("\nWarming each scenario/nb_gc configuration before measuring execution...")
    for scenario in BENCHMARK_SCENARIOS
        for nb_gc in nb_gc_values
            println("Warm-up | scenario=", scenario, " nb_gc=", nb_gc)
            result = timed_run(make_cfg(scenario, nb_gc))
            push!(rows, result_row("warmup", scenario, nb_gc, 0, result))
        end
    end

    # Repeated execution measurements after compilation.
    for scenario in BENCHMARK_SCENARIOS
        for nb_gc in nb_gc_values
            for i in 1:runs
                println("Measured run ", i, "/", runs, " | scenario=", scenario, " nb_gc=", nb_gc)
                result = timed_run(make_cfg(scenario, nb_gc))
                push!(rows, result_row("measured", scenario, nb_gc, i, result))
            end
        end
    end

    write_csv(out_csv, rows)
    print_summary(rows)
    println("\nCSV written: ", out_csv)

    failures = filter(r -> r.status != "ok", rows)
    isempty(failures) || error("Some benchmark runs failed. See CSV for details: $(out_csv)")
end

if !isempty(ARGS) && ARGS[1] == "--cold-worker"
    run_cold_worker()
else
    main()
end
