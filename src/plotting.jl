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


function plot_DEM(DEM)

    nan_zeros(v) = replace(v, 0.0 => NaN)

    plot(DEM.T_bins, nan_zeros(DEM.DEM_total), xlims=(5.5, 7.0), 
        yscale=:log10, ylims=(1e18,1e22), 
        label="Total", xlabel="log T [K]", ylabel="DEM [cm⁻⁵ K⁻¹]")
    plot!(DEM.T_bins, nan_zeros(DEM.DEM_corona), label="Coronal")
    plot!(DEM.T_bins, nan_zeros(DEM.DEM_TR), label="TR")
    plot!(legend=:topright)

end