module Ebtelia

using OrdinaryDiffEq
using Plots
using Unitful

export Params, run_ebtel, heating_event, plot_sim

include("constants.jl")
include("helpers.jl")
include("physics.jl")
include("parameters.jl")
include("plotting.jl")

function run_ebtel(T0, n0; timespan=(0.0, 1e3), p=Params())

    u0 = initial_state(T0, n0)
    prob = ODEProblem(ebtel_equations!, u0, timespan, p)
    
    solution = solve(prob, Tsit5(); reltol=1e-8, abstol=1e-8,
                isoutofdomain = (u, p, t) -> minimum(u) <= 0,
                tstops=event_times(p.events, timespan)
                )

    return solution
    
end

end # module Ebtelia
