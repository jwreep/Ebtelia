"""
    plot_sim(results)
"""
function plot_sim(results)
    
    if typeof(results.params.version) == ebtelplusplus
    
        Te_MK = results.electron_temperature / 1e6
        Ti_MK = results.ion_temperature / 1e6
        
        p1 = plot(results.time, Te_MK; 
                  ylabel="Temperature [MK]", legend=true, 
                  ylims=(0, max(maximum(Te_MK), maximum(Ti_MK))), 
                  label="Electron" ) 
        plot!(p1, results.time, Ti_MK; label="Ion")
        p2 = plot(results.time, results.electron_density; label="Electron",
                  ylabel="Density [cm⁻³]", legend=true,)
        plot!(p2, results.time, results.ion_density; label="Ion")
        p3 = plot(results.time, results.electron_pressure; 
                  ylabel="Pressure [dyn cm⁻²]", legend=true, 
                  label="Electron", xlabel="Time [s]")
        plot!(p3, results.time, results.ion_pressure; label="Ion")
        p4 = plot(results.time, results.velocity/1e5; 
                  ylabel="Velocity [km s⁻¹]", legend=false,
                  xlabel="Time [s]")
        
        plot(p1, p2, p3, p4; layout=(2,2), size=(900,600))

    else
    
        T_MK = results.temperature / 1e6
        
        p1 = plot(results.time, T_MK; 
                  ylabel="Temperature [MK]", legend=false, 
                  ylims=(0, 1.05*maximum(T_MK)) ) 
        p2 = plot(results.time, results.density; 
                  ylabel="Density [cm⁻³]", legend=false,)
        p3 = plot(results.time, results.pressure; 
                  ylabel="Pressure [dyn cm⁻²]", legend=false,
                  xlabel="Time [s]")
        p4 = plot(results.time, results.velocity/1e5; 
                  ylabel="Velocity [km s⁻¹]", legend=false,
                  xlabel="Time [s]")
        
        plot(p1, p2, p3, p4; layout=(2,2), size=(900,600))

    end

end


function plot_DEM(DEM)

    nan_zeros(v) = replace(v, 0.0 => NaN)

    plot(DEM.T_bins, nan_zeros(DEM.DEM_total), xlims=(5.5, 7.0), 
        yscale=:log10, ylims=(1e18,1e25), 
        label="Total", xlabel="log T [K]", ylabel="DEM [cm⁻⁵ K⁻¹]")
    plot!(DEM.T_bins, nan_zeros(DEM.DEM_corona), label="Coronal")
    plot!(DEM.T_bins, nan_zeros(DEM.DEM_TR), label="TR")
    plot!(legend=:topright)

end