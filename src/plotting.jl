"""
    plot_sim(u, params)
"""
function plot_sim(u, params)
    v = velocity(u, params)
    
    p1 = plot(u.t, u[3,:]/1e6; ylabel="Temperature [MK]", legend=false)
    p2 = plot(u.t, u[2,:]; ylabel="Density [cm⁻³]", legend=false)
    p3 = plot(u.t, u[1,:]; ylabel="Pressure [dyn cm⁻²]", legend=false)
    p4 = plot(u.t, v/1e5; ylabel="Velocity [km s⁻¹]", legend=false)
    
    plot(p1, p2, p3, p4; layout=(2,2), size=(900,600))

end