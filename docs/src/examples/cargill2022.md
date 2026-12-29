# Cargill, Bradshaw, Klimchuk, & Barnes 2022

Cargill et al. 2022, MNRAS, 509, 4420 introduced the effect of cross-sectional area expansion.

The set-up requires defining the (relative) area at three positions: the transition region (labeled TR),
the base of the corona (labeled 0), and the coronal average (labeled c).  

On this page, we show how to reproduce some of the figures in this paper with `Ebtelia`.  

#### Figure 7

The seventh figure compared three different simulations: one with uniform cross-sectional area, 
and two with expanding areas.  We show the same comparison here.

```@example C22
using Ebtelia, Plots

# Set up the impulsive heating event
event = heating_event(1.0e-1, 0, 200, 100, 100);

# Set up the parameters of the simulations
p1 = Params(L=4e9, Q0=3e-5, events=[event], timespan=(0,5e3), 
           conduction=:classical, version=:ebtel2, 
           geometry=:expanding, area=(1,1,1));
p2 = Params(L=4e9, Q0=3e-5, events=[event], timespan=(0,5e3), 
           conduction=:classical, version=:ebtel2, 
           geometry=:expanding, area=(1,1,3));
p3 = Params(L=4e9, Q0=3e-5, events=[event], timespan=(0,5e3), 
           conduction=:classical, version=:ebtel2, 
           geometry=:expanding, area=(1,2,3));

# Run the simulation, and produce output at a 1 second cadence
simulation1_results = run_ebtel(p1; dt=1);
simulation2_results = run_ebtel(p2; dt=1);
simulation3_results = run_ebtel(p3; dt=1);

# Plot the results of the simulations
plot1 = plot(simulation1_results.time, simulation1_results.temperature/1e6; 
            ylabel="Temperature [MK]", ylims=(0, 15), legend=true, 
            xlabel="Time [s]", xlims=(0,5e3), label="A=(1,1,1)",)
plot!(plot1, simulation2_results.time, simulation2_results.temperature/1e6, 
        label="A=(1,1,3)", linestyle=:dash)
plot!(plot1, simulation3_results.time, simulation3_results.temperature/1e6, 
        label="A=(1,2,3)", linestyle=:dot)
plot2 = plot(simulation1_results.time, simulation1_results.density/1e9; 
            ylabel="Density [10⁹ cm⁻³]", ylims=(0, 6), legend=false, 
            xlabel="Time [s]", xlims=(0,5e3), label="A=(1,1,1)",)
plot!(plot2, simulation2_results.time, simulation2_results.density/1e9, 
        label="A=(1,1,3)", linestyle=:dash)
plot!(plot2, simulation3_results.time, simulation3_results.density/1e9, 
        label="A=(1,2,3)", linestyle=:dot)
plot3 = plot(simulation1_results.time, simulation1_results.pressure; 
            ylabel="Pressure [dyn cm⁻²]", ylims=(0, 8), legend=false, 
            xlabel="Time [s]", xlims=(0,5e3), label="A=(1,1,1)",)
plot!(plot3, simulation2_results.time, simulation2_results.pressure, 
        label="A=(1,1,3)", linestyle=:dash)
plot!(plot3, simulation3_results.time, simulation3_results.pressure, 
        label="A=(1,2,3)", linestyle=:dot)
plot4 = plot(simulation1_results.temperature, simulation1_results.density,
             ylabel="Density [cm⁻³]", ylims=(7e7, 1e10), yscale=:log10,
             xlabel="Temperature [K]", xlims=(1e5, 2e7), xscale=:log10,
             label="A=(1,1,1)", legend=false)
plot!(plot4, simulation2_results.temperature, simulation2_results.density,
        label="A=(1,1,3)", linestyle=:dash)
plot!(plot4, simulation3_results.temperature, simulation3_results.density,
        label="A=(1,2,3)", linestyle=:dot)

plot(plot1, plot2, plot3, plot4; layout=(2,2), size=(900,900))

savefig("c22_fig7.png"); nothing # hide
```

![](c22_fig7.png)

