"""
    plot_sim(results)
"""
function plot_sim(results)
    
    p1 = plot(results.time, results.temperature/1e6; ylabel="Temperature [MK]", legend=false)
    p2 = plot(results.time, results.density; ylabel="Density [cm⁻³]", legend=false)
    p3 = plot(results.time, results.pressure; ylabel="Pressure [dyn cm⁻²]", legend=false)
    p4 = plot(results.time, results.velocity/1e5; ylabel="Velocity [km s⁻¹]", legend=false)
    
    plot(p1, p2, p3, p4; layout=(2,2), size=(900,600))

end