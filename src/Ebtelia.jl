module Ebtelia

using OrdinaryDiffEq
using Plots
using Unitful

export Params, run_ebtel, heating_event, plot_sim, calculate_DEM, plot_DEM

include("constants.jl")
include("parameters.jl")
include("helpers.jl")
include("physics.jl")
include("plotting.jl")

function run_ebtel(p; dt=10.0)
    dt > 0 || 
        throw(ArgumentError("dt must be positive"))
    
    T0, n0 = calculate_initial_conditions(p)
    u0 = initial_state(p.version, T0, n0, p)
    
    prob = ODEProblem(ebtel_equations!, u0, p.timespan, p)
    
    solution = solve(prob, Tsit5(); reltol=1e-8, abstol=1e-8,
                isoutofdomain = (u, _, _) -> minimum(u) <= 0,
                tstops=event_times(p.events, p.beam_events, p.timespan)
                )

    return create_results_structure(p.version, solution, p, dt)
    
end

end # module Ebtelia
