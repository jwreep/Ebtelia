"""
    plot_sim(results)
"""
function plot_sim(results)
    
    T_MK = results.temperature / 1e6
    
    p1 = plot(results.time, T_MK; 
        ylabel="Temperature [MK]", legend=false, ylims=(0, 1.05*maximum(T_MK)) ) 
    p2 = plot(results.time, results.density; 
        ylabel="Density [cm⁻³]", legend=false,)
    p3 = plot(results.time, results.pressure; ylabel="Pressure [dyn cm⁻²]", legend=false)
    p4 = plot(results.time, results.velocity/1e5; ylabel="Velocity [km s⁻¹]", legend=false)
    
    plot(p1, p2, p3, p4; layout=(2,2), size=(900,600))

end