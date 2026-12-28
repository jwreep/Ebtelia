# Barnes, Cargill, and Bradshaw 2016

The third EBTEL version was published in Barnes et al. 2016, ApJ 829, 31.  This version is referred to as ebtel++
because it was written in C++, rather than IDL as in previous versions.  The largest difference is that the code 
solves for a two-fluid plasma (electrons and ions), rather than assuming single fluid.  It also incorporated an 
adaptive time-step, rather than using fixing cadence time-steps, which significantly reduced numerical error.  There
were a few other minor changes, including a small correction to the `c1` variable.  

On this page, we show how to reproduce some of the figures in this paper with `Ebtelia`.  

#### Figure 3

The third figure shows four simulations with different strengths of impulsive heating, assuming that only the electrons
were heated directly.  This can be called by adding "1.0" to the end of the definition of the heating events.  

```@example B16
using Ebtelia, Plots

# Set up the impulsive heating events for each simulation
event1 = heating_event(1.0, 0, 20, 10, 10, 1.0);
event2 = heating_event(5e-1, 0, 40, 20, 20, 1.0);
event3 = heating_event(1e-1, 0, 200, 100, 100, 1.0);
event4 = heating_event(4e-2, 0, 500, 250, 250, 1.0);

# Set up the parameters of the simulations
p1 = Params(L=4e9, Q0=3.5e-5, events=[event1], timespan=(0,5e3), 
           conduction=:classical, version=:ebtelplusplus);
p2 = Params(L=4e9, Q0=3.5e-5, events=[event2], timespan=(0,5e3), 
           conduction=:classical, version=:ebtelplusplus);
p3 = Params(L=4e9, Q0=3.5e-5, events=[event3], timespan=(0,5e3), 
           conduction=:classical, version=:ebtelplusplus);
p4 = Params(L=4e9, Q0=3.5e-5, events=[event4], timespan=(0,5e3), 
           conduction=:classical, version=:ebtelplusplus);

# Run the simulations, and produce output at a 1 second cadence
simulation1_results = run_ebtel(p1; dt=1);
simulation2_results = run_ebtel(p2; dt=1);
simulation3_results = run_ebtel(p3; dt=1);
simulation4_results = run_ebtel(p4; dt=1);

# Plot all of the various quantities for the four simulations
plot1 = plot(simulation1_results.time, simulation1_results.electron_temperature/1e6;
          ylabel="Tₑ [MK]", legend=true, label="τ = 20 s", 
          ylims=(0, 30), xscale=:log10, xlims=(1, 5e3))
plot!(plot1, simulation2_results.time, simulation2_results.electron_temperature/1e6,
      label="τ = 40 s", )
plot!(plot1, simulation3_results.time, simulation3_results.electron_temperature/1e6,
      label="τ = 200 s", )
plot!(plot1, simulation4_results.time, simulation4_results.electron_temperature/1e6,
      label="τ = 500 s", )
plot!(xticks = 10.0 .^ (0:3), minorticks = 9)

plot2 = plot(simulation1_results.time, simulation1_results.ion_temperature/1e6;
          ylabel="Tᵢ [MK]", legend=false, 
          ylims=(0, 15), xscale=:log10, xlims=(1, 5e3))
plot!(plot2, simulation2_results.time, simulation2_results.ion_temperature/1e6)
plot!(plot2, simulation3_results.time, simulation3_results.ion_temperature/1e6)
plot!(plot2, simulation4_results.time, simulation4_results.ion_temperature/1e6)
plot!(xticks = 10.0 .^ (0:3), minorticks = 9)

plot3 = plot(simulation1_results.time, simulation1_results.electron_density/1e8;
          ylabel="nₑ [10⁸ cm⁻³]", legend=false, 
          ylims=(0, 50), xscale=:log10, xlims=(1, 5e3))
plot!(plot3, simulation2_results.time, simulation2_results.electron_density/1e8)
plot!(plot3, simulation3_results.time, simulation3_results.electron_density/1e8)
plot!(plot3, simulation4_results.time, simulation4_results.electron_density/1e8)
plot!(xticks = 10.0 .^ (0:3), minorticks = 9)

plot(plot1, plot2, plot3; layout=(3,1), size=(450,600))

savefig("b16_fig3.png"); nothing # hide
```

![](b16_fig3.png)

#### Figure 5

The fifth figure is the same as the previous case except that it assumes that only the ions
were heated directly.  This can be called by adding "0.0" to the end of the definition of the heating events.  

```@example B16
# Set up the impulsive heating events for each simulation
event1 = heating_event(1.0, 0, 20, 10, 10, 0.0);
event2 = heating_event(5e-1, 0, 40, 20, 20, 0.0);
event3 = heating_event(1e-1, 0, 200, 100, 100, 0.0);
event4 = heating_event(4e-2, 0, 500, 250, 250, 0.0);

# Set up the parameters of the simulations
p1 = Params(L=4e9, Q0=3.5e-5, events=[event1], timespan=(0,5e3), 
           conduction=:classical, version=:ebtelplusplus);
p2 = Params(L=4e9, Q0=3.5e-5, events=[event2], timespan=(0,5e3), 
           conduction=:classical, version=:ebtelplusplus);
p3 = Params(L=4e9, Q0=3.5e-5, events=[event3], timespan=(0,5e3), 
           conduction=:classical, version=:ebtelplusplus);
p4 = Params(L=4e9, Q0=3.5e-5, events=[event4], timespan=(0,5e3), 
           conduction=:classical, version=:ebtelplusplus);

# Run the simulations, and produce output at a 1 second cadence
simulation1_results = run_ebtel(p1; dt=1);
simulation2_results = run_ebtel(p2; dt=1);
simulation3_results = run_ebtel(p3; dt=1);
simulation4_results = run_ebtel(p4; dt=1);

# Plot all of the various quantities for the four simulations
plot1 = plot(simulation1_results.time, simulation1_results.electron_temperature/1e6;
          ylabel="Tₑ [MK]", legend=false, 
          ylims=(0, 10), xscale=:log10, xlims=(1, 5e3))
plot!(plot1, simulation2_results.time, simulation2_results.electron_temperature/1e6)
plot!(plot1, simulation3_results.time, simulation3_results.electron_temperature/1e6)
plot!(plot1, simulation4_results.time, simulation4_results.electron_temperature/1e6)
plot!(xticks = 10.0 .^ (0:3), minorticks = 9)

plot2 = plot(simulation1_results.time, simulation1_results.ion_temperature/1e6;
          ylabel="Tᵢ [MK]", legend=true, label="τ = 20 s",
          ylims=(0, 160), xscale=:log10, xlims=(1, 5e3))
plot!(plot2, simulation2_results.time, simulation2_results.ion_temperature/1e6,
      label="τ = 40 s", )
plot!(plot2, simulation3_results.time, simulation3_results.ion_temperature/1e6,
      label="τ = 200 s", )
plot!(plot2, simulation4_results.time, simulation4_results.ion_temperature/1e6,
      label="τ = 500 s", )
plot!(xticks = 10.0 .^ (0:3), minorticks = 9)

plot3 = plot(simulation1_results.time, simulation1_results.electron_density/1e8;
          ylabel="nₑ [10⁸ cm⁻³]", legend=false, 
          ylims=(0, 50), xscale=:log10, xlims=(1, 5e3))
plot!(plot3, simulation2_results.time, simulation2_results.electron_density/1e8)
plot!(plot3, simulation3_results.time, simulation3_results.electron_density/1e8)
plot!(plot3, simulation4_results.time, simulation4_results.electron_density/1e8)
plot!(xticks = 10.0 .^ (0:3), minorticks = 9)

plot(plot1, plot2, plot3; layout=(3,1), size=(450,600))

savefig("b16_fig5.png"); nothing # hide
```

![](b16_fig5.png)
