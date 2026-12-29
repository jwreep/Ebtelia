# Rajhans, Tripathi, Bradshaw, Kashyap, & Klimchuk 2022

The fourth EBTEL version, confusingly called EBTEL-3, was published in Rajhans et al. 2022, ApJ 924, 13.  This version does 
NOT include the two-fluid changes of ebtel++, but instead diverges from EBTEL-2.  The main difference is that it incorporates
the kinetic energy of mass flowing between the chromosphere and corona, neglected in the earliest versions of EBTEL.

On this page, we show how to reproduce some of the figures in this paper with `Ebtelia`.  

#### Figure 1

The first figure showed a comparison between EBTEL-2 and EBTEL-3 (labeled "EBTEL2+KE" in the paper).  It considers an impulsively
heated loop, comparing the hydrodynamics with and without the kinetic energy term.  

```@example R22
using Ebtelia, Plots
using Plots.PlotMeasures # hide

# Set up the impulsive heating event
event = heating_event(peak=0.5, start=0, duration=200, rise_duration=100, decay_duration=100);

# Set up the parameters of the simulations
p_e2 = Params(L=6.5e9, events=[event], timespan=(0,5e3), conduction=:saturated, 
           version=:ebtel2, initial_state=(2.51e6,1.105e9), Q0=3e-4, );
p_e3 = Params(L=6.5e9, events=[event], timespan=(0,5e3), conduction=:saturated, 
           version=:ebtel3, initial_state=(2.51e6,1.105e9), Q0=3e-4, );

# Run the simulations, and produce output at a 1 second cadence
ebtel2_results = run_ebtel(p_e2; dt=1);
ebtel3_results = run_ebtel(p_e3; dt=1);

# Plot the results of the simulations
plot1 = plot(ebtel2_results.time, ebtel2_results.temperature/1e7; 
            ylabel="T̄ [10 MK]", ylims=(0, 2.6), legend=true, 
            xlabel="Time [s]", xlims=(0,2e3), label="EBTEL-2",)
plot!(plot1, ebtel3_results.time, ebtel3_results.temperature/1e7, 
        label="EBTEL-3",)
plot2 = plot(ebtel2_results.time, ebtel2_results.density/1e10;
            ylabel="n̄ [10¹⁰ cm⁻³]", ylims=(0,1.6), legend=false, 
            xlabel="Time [s]", xlims=(0,4e3))
plot!(plot2, ebtel3_results.time, ebtel3_results.density/1e10)
plot3 = plot(ebtel2_results.time, ebtel2_results.pressure;
            ylabel="P̄ [dyn cm⁻²]", ylims=(0,40), legend=false, 
            xlabel="Time [s]", xlims=(0,2e3))
plot!(plot3, ebtel3_results.time, ebtel3_results.pressure)
plot4 = plot(ebtel2_results.time, ebtel2_results.velocity/1e7;
            ylabel="v [100 km s⁻¹]", ylims=(0,7), legend=false, 
            xlabel="Time [s]", xlims=(0,1e3))
plot!(plot4, ebtel3_results.time, ebtel3_results.velocity/1e7)
        
plot(plot1, plot2, plot3, plot4; layout=(2,2), size=(900,600),
        left_margin = 5mm, right_margin = 5mm)


savefig("r22_fig1.png"); nothing # hide
```

![](r22_fig1.png)

