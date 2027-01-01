# -*- coding: utf-8 -*-

"""
    AlphaPEM Web Application Routes

This module defines all HTTP endpoints for the AlphaPEM simulator web interface.
Routes handle:
- Static page serving (HTML/CSS/JS)
- API endpoints for simulations
- Parameter validation and configuration
"""

using Genie, Genie.Router, Genie.Renderer, Genie.Requests, HTTP
using JSON
using Logging

# Helper function to convert JSON string keys to symbols recursively
function string_keys_to_symbols(dict::Dict)
    result = Dict()
    for (k, v) in dict
        key = isa(k, String) ? Symbol(k) : k
        if isa(v, Dict)
            value = string_keys_to_symbols(v)
        elseif isa(v, JSON.Object)
            value = string_keys_to_symbols(v)
        else
            value = v
        end
        result[key] = value
    end
    return result
end

# Overload for JSON.Object (returned by JSON.parse)
function string_keys_to_symbols(obj::JSON.Object)
    string_keys_to_symbols(Dict(obj))
end

include("../SimulatorBackend.jl")

# ------ PAGES DIR ------
const PAGES_DIR = joinpath(@__DIR__, "..", "pages")
const PUBLIC_DIR = joinpath(@__DIR__, "..", "public")

# ------ HELPER FUNCTIONS ------

"""
Return JSON response with proper HTTP headers.
"""
function json(data::Dict; status=200)
    json_string = JSON.json(data)
    HTTP.Response(status, ["Content-Type" => "application/json; charset=utf-8"], json_string)
end

function json(data; status=200)
    json_string = JSON.json(data)
    HTTP.Response(status, ["Content-Type" => "application/json; charset=utf-8"], json_string)
end

# ------ STATIC PAGES ------

# Serve the main index page (landing page of the simulator).
route("/"; method="GET") do
    page_path = joinpath(PAGES_DIR, "index.html")
    page_content = read(page_path, String)
    HTTP.Response(200, ["Content-Type" => "text/html; charset=utf-8"], page_content)
end

# Serve the simulator main page with tabs and controls.
route("/simulator"; method="GET") do
    try
        page_content = read(joinpath(PAGES_DIR, "simulator.html"), String)
        HTTP.Response(200, ["Content-Type" => "text/html; charset=utf-8"], page_content)
    catch e
        @error "Error serving simulator page" error=e
        json(Dict(:error => "Failed to load simulator page: $(string(e))", :status => 500))
    end
end

# Serve results page after simulation completion.
route("/results/:result_id"; method="GET") do
    result_id::String = Router.params()[:result_id]
    page_content = read(joinpath(PAGES_DIR, "results.html"), String)
    HTTP.Response(200, ["Content-Type" => "text/html; charset=utf-8"], page_content)
end

# ------ CSS STYLESHEET ------

# Serve CSS stylesheet.
route("/css/style.css"; method="GET") do
    css_path = joinpath(PUBLIC_DIR, "css", "style.css")
    if isfile(css_path)
        css_content = read(css_path, String)
        HTTP.Response(200, ["Content-Type" => "text/css; charset=utf-8"], css_content)
    else
        json(Dict(:error => "CSS stylesheet not found"))
    end
end

# ------ LOGO IMAGE ------

# Serve the AlphaPEM logo from the documentation assets.
# Keeping the image in docs/src/images/logo.png avoids duplicating the asset.
const LOGO_PATH = joinpath(@__DIR__, "..", "..", "..", "..", "..", "docs", "src", "images", "logo.png")

route("/images/logo.png"; method="GET") do
    if isfile(LOGO_PATH)
        logo_content = read(LOGO_PATH)
        HTTP.Response(200, ["Content-Type" => "image/png"], logo_content)
    else
        HTTP.Response(404, "Logo not found")
    end
end

# Serve the AlphaPEM logo as the browser favicon.
route("/favicon.ico"; method="GET") do
    if isfile(LOGO_PATH)
        HTTP.Response(200, ["Content-Type" => "image/png"], read(LOGO_PATH))
    else
        HTTP.Response(404, "Favicon not found")
    end
end

# ------ API ENDPOINTS FOR SIMULATION ------

# API endpoint: Get available fuel cell presets.
# Returns a JSON dictionary with fuel cell options and their default parameters.
route("/api/fuel_cells"; method="GET") do
    fuel_cells = SimulatorBackend.get_available_fuel_cells()
    json(fuel_cells)
end

# API endpoint: Get default parameters for a selected fuel cell.
#
# Parameters:
# - fuel_cell_type: Symbol or String identifying the fuel cell model
#
# Response:
# JSON object containing all default parameters for the selected fuel cell.
route("/api/fuel_cell_defaults/:fuel_cell_type"; method="GET") do
    fuel_cell_type::String = Router.params()[:fuel_cell_type]
    voltage_zone::String = string(get(Router.params(), :voltage_zone, "before_voltage_drop"))
    nb_gc::Int = max(1, something(tryparse(Int, string(get(Router.params(), :nb_gc, "1"))), 1))

    try
        defaults = SimulatorBackend.get_fuel_cell_defaults_safe(fuel_cell_type; voltage_zone=voltage_zone, nb_gc=nb_gc)
        json(defaults)
    catch e
        json(Dict(:error => "Invalid fuel cell type: $(string(e))"))
    end
end

# API endpoint: Validate user input parameters.
#
# Before launching a simulation, parameters must be validated to ensure:
# - All values are within physically acceptable ranges
# - Required parameters are provided
# - Unit conversions are correct
#
# Request body: JSON object with all parameters
#
# Response:
# - If valid: {:valid => true}
# - If invalid: {:valid => false, :errors => [...]}
route("/api/validate_parameters"; method="POST") do
    try
        params = string_keys_to_symbols(JSON.parse(String(Requests.rawpayload())))
        validation_result = SimulatorBackend.validate_parameters(params)

        if !validation_result[:valid]
            @warn "Parameter validation failed" errors=validation_result[:errors]
        else
            @info "Parameters validated successfully"
        end

        json(validation_result)
    catch e
        @error "Parameter validation error" exception=e
        json(Dict(:error => "Parameter validation failed: $(string(e))", :valid => false))
    end
end

# API endpoint: Launch a STEP CURRENT simulation.
#
# Simulates a step current density change and monitors cell response.
#
# Request body:
# - operating_conditions: Dict with T, Pa, Pc, Sa, Sc, Phi_a, Phi_c, y_H2_in
# - accessible_parameters: Dict with geometric/volume parameters
# - undetermined_parameters: Dict with physical model parameters
# - computing_parameters: Dict with numerical solver settings
# - current_params: Dict with step current profile (Δt_ini, Δt_load, Δt_break, i_step)
#
# Response:
# - If successful: {:success => true, :result_id => "...", :message => "..."}
# - If error: {:success => false, :error => "..."}
route("/api/simulate/step"; method="POST") do
    try
        params = string_keys_to_symbols(JSON.parse(String(Requests.rawpayload())))
        @info "Step simulation requested" fuel_cell_type=get(params, :fuel_cell_type, "unknown")

        # Merge with fuel cell defaults (built for the requested number of GC nodes) before validation
        if haskey(params, :fuel_cell_type)
            try
                defaults = SimulatorBackend.get_fuel_cell_defaults(string(params[:fuel_cell_type]); nb_gc=SimulatorBackend.requested_nb_gc(params))
                for (key, default_value) in defaults
                    if !haskey(params, key)
                        params[key] = default_value
                    elseif isa(default_value, Dict) && isa(params[key], Dict)
                        for (subkey, subvalue) in default_value
                            if !haskey(params[key], subkey)
                                params[key][subkey] = subvalue
                            end
                        end
                    end
                end
            catch e
                @warn "Could not merge fuel cell defaults for step" exception=e
            end
        end

        # Validate before running
        validation = SimulatorBackend.validate_parameters(params)
        if !validation[:valid]
            @error "Step simulation validation failed" errors=validation[:errors]
            return json(Dict(:success => false, :error => validation[:errors]), status=400)
        end

        # Build simulation configuration
        config = SimulatorBackend.build_simulation_config(params, :step)

        # Run simulation
        result = SimulatorBackend.run_step_simulation(config; params=params)

        json(Dict(:success => true, :result_id => result[:id], :message => "Step simulation completed"))
    catch e
        @error "Step simulation error" exception=e
        json(Dict(:success => false, :error => "Step simulation failed: $(string(e))"), status=500)
    end
end

# API endpoint: Launch a POLARIZATION CURVE simulation.
#
# Generates a polarization curve by sweeping current density.
#
# Request body: Same structure as step simulation
#
# Additional parameters:
# - di_step_pola: Current density step size
# - i_max_pola: Maximum current density to reach
#
# Response:
# - If successful: {:success => true, :result_id => "...", :message => "..."}
# - If error: {:success => false, :error => "..."}
route("/api/simulate/polarization"; method="POST") do
    try
        params = string_keys_to_symbols(JSON.parse(String(Requests.rawpayload())))
        @info "Polarization curve simulation requested" fuel_cell_type=get(params, :fuel_cell_type, "unknown")

        # Merge with fuel cell defaults (built for the requested number of GC nodes) before validation
        if haskey(params, :fuel_cell_type)
            try
                defaults = SimulatorBackend.get_fuel_cell_defaults(string(params[:fuel_cell_type]); nb_gc=SimulatorBackend.requested_nb_gc(params))
                for (key, default_value) in defaults
                    if !haskey(params, key)
                        params[key] = default_value
                    elseif isa(default_value, Dict) && isa(params[key], Dict)
                        for (subkey, subvalue) in default_value
                            if !haskey(params[key], subkey)
                                params[key][subkey] = subvalue
                            end
                        end
                    end
                end
            catch e
                @warn "Could not merge fuel cell defaults for polarization" exception=e
            end
        end

        validation = SimulatorBackend.validate_parameters(params)
        if !validation[:valid]
            @error "Polarization simulation validation failed" errors=validation[:errors]
            return json(Dict(:success => false, :error => validation[:errors]), status=400)
        end

        config = SimulatorBackend.build_simulation_config(params, :polarization)
        result = SimulatorBackend.run_polarization_simulation(config; params=params)

        json(Dict(:success => true, :result_id => result[:id], :message => "Polarization curve completed"))
    catch e
        @error "Polarization simulation error" exception=e
        json(Dict(:success => false, :error => "Polarization simulation failed: $(string(e))"), status=500)
    end
end

# API endpoint: Launch an EIS (Electrochemical Impedance Spectroscopy) simulation.
#
# Performs frequency sweep impedance measurement.
#
# Request body: Same structure as other simulations
#
# Additional parameters:
# - i_EIS: DC current density for EIS
# - ratio_EIS: AC current amplitude as ratio of i_EIS
# - f_power_min_EIS: Minimum frequency (as power of 10)
# - f_power_max_EIS: Maximum frequency (as power of 10)
# - nb_f_EIS: Number of frequency points
# - nb_points_EIS: Number of data points per frequency
#
# Response:
# - If successful: {:success => true, :result_id => "...", :message => "..."}
# - If error: {:success => false, :error => "..."}
route("/api/simulate/eis"; method="POST") do
    try
        params = string_keys_to_symbols(JSON.parse(String(Requests.rawpayload())))
        @info "EIS simulation requested" fuel_cell_type=get(params, :fuel_cell_type, "unknown")

        # Merge with fuel cell defaults (built for the requested number of GC nodes) before validation
        if haskey(params, :fuel_cell_type)
            try
                defaults = SimulatorBackend.get_fuel_cell_defaults(string(params[:fuel_cell_type]); nb_gc=SimulatorBackend.requested_nb_gc(params))
                for (key, default_value) in defaults
                    if !haskey(params, key)
                        params[key] = default_value
                    elseif isa(default_value, Dict) && isa(params[key], Dict)
                        for (subkey, subvalue) in default_value
                            if !haskey(params[key], subkey)
                                params[key][subkey] = subvalue
                            end
                        end
                    end
                end
            catch e
                @warn "Could not merge fuel cell defaults for EIS" exception=e
            end
        end

        validation = SimulatorBackend.validate_parameters(params)
        if !validation[:valid]
            @error "EIS simulation validation failed" errors=validation[:errors]
            return json(Dict(:success => false, :error => validation[:errors]), status=400)
        end

        config = SimulatorBackend.build_simulation_config(params, :eis)
        result = SimulatorBackend.run_eis_simulation(config; params=params)

        json(Dict(:success => true, :result_id => result[:id], :message => "EIS simulation completed"))
    catch e
        @error "EIS simulation error" exception=e
        json(Dict(:success => false, :error => "EIS simulation failed: $(string(e))"), status=500)
    end
end

# API endpoint: Get simulation status/progress.
#
# Allows frontend to check if a simulation is still running.
#
# Parameters:
# - result_id: The simulation result ID to check
#
# Response:
# {
#     :status => "running" | "completed" | "failed",
#     :progress => 0-100 (percentage),
#     :message => "Current status message"
# }
route("/api/status/:result_id"; method="GET") do
    result_id::String = Router.params()[:result_id]

    try
        status = SimulatorBackend.get_simulation_status(result_id)
        json(status)
    catch e
        @error "Status check failed" result_id=result_id exception=e
        json(Dict(:status => "error", :message => "Status check failed: $(string(e))"))
    end
end

# API endpoint: Get results data for a completed simulation.
#
# Parameters:
# - result_id: The simulation result ID
#
# Response:
# JSON object containing:
# - simulation_type: "step" | "polarization" | "eis"
# - status: Current status
# - start_time: When simulation started
# - elapsed_time: How long it took
# - data: Time series and other data
# - plots: List of plot image URLs (generated by CairoMakie)
route("/api/results/:result_id"; method="GET") do
    result_id::String = Router.params()[:result_id]

    try
        results = SimulatorBackend.get_detailed_results(result_id)
        # Sanitize NaN -> null before serializing: raw simulation/input data can
        # contain NaN (e.g. an unset i_max), which JSON.json would otherwise emit
        # as the invalid JSON literal `NaN`, breaking JSON.parse on the client
        # (silently, via fetch(...).then(r => r.json()) rejecting).
        json(SimulatorBackend.sanitize_for_json(results))
    catch e
        @error "Result retrieval failed" result_id=result_id exception=e
        json(Dict(:error => "Result retrieval failed: $(string(e))", :status => 500))
    end
end

# API endpoint: Serve an interactive plot HTML generated by WGLMakie.
#
# Parameters:
# - result_id: The simulation result ID
# - filename: The HTML filename (e.g. plot_main.html, plot_gc_profiles.html)
route("/api/plots/:result_id/:filename"; method="GET") do
    result_id::String = Router.params()[:result_id]
    filename::String  = Router.params()[:filename]

    # Only allow safe filenames (no path traversal).
    if occursin(r"[/\\]", filename) || startswith(filename, ".")
        return HTTP.Response(400, "Invalid filename")
    end

    plot_path = joinpath(SimulatorBackend.PLOTS_DIR, result_id, filename)
    if isfile(plot_path)
        # Serve HTML files with proper MIME type
        if endswith(filename, ".html")
            html_content = read(plot_path, String)
            HTTP.Response(200, ["Content-Type" => "text/html; charset=utf-8"], html_content)
        else
            # Serve other file types (unlikely but safe)
            content = read(plot_path)
            content_type = endswith(filename, ".json") ? "application/json" : "application/octet-stream"
            HTTP.Response(200, ["Content-Type" => content_type], content)
        end
    else
        HTTP.Response(404, "Plot not found: $filename")
    end
end

# API endpoint: Download result in specified format.
#
# Parameters:
# - result_id: The simulation result ID
# - format: Export format (csv, json, xlsx) - optional, defaults to json
#
# Response:
# File with appropriate content type
route("/api/download/:result_id"; method="GET") do
    result_id::String = Router.params()[:result_id]
    format = get(Router.params(), :format, "csv")  # Default to CSV
    index = get(Router.params(), :index, nothing)

    try
        # Get export data and suggested filename
        export_res = SimulatorBackend.export_results(result_id, format, index=index)
        export_data = export_res.data
        filename = export_res.filename

        # Determine content type
        content_type = if format == "pdf"
            "application/pdf"
        elseif format in ["csv", "xlsx", "excel", "xls"]
            "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
        else  # json by default
            "application/json; charset=utf-8"
        end

        # Return file with appropriate headers
        HTTP.Response(
            200,
            ["Content-Type" => content_type,
             "Content-Disposition" => "attachment;filename=$(filename)"],
            export_data
        )
    catch e
        json(Dict(:error => "Download failed: $(string(e))", :status => 500))
    end
end

# ------ ERROR HANDLING ------

# Note: Catch-all 404 route commented out for now - may conflict with specific routes
# route("/*"; method="GET") do
#     json(:error => "Endpoint not found")
# end

