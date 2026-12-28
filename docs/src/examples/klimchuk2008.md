# Klimchuk, Patsourakos, and Cargill 2008

The original version of EBTEL was published in Klimchuk et al. 2008, ApJ 682, 1351.  This version
is sometimes referred to as EBTEL-1, following updates published after the paper.  

It solves the coronally-averaged hydrodynamic equations for a closed coronal loop, namely the coronally-averaged
pressure, density, and temperature, assuming that the ion and electron temperatures are equal and quasi-neutrality, that 
the electron and ion densities are also equal (that is, a pure hydrogen plasma).  

On this page, we show how to reproduce the Figures in this paper with `Ebtelia`.  

#### Figure 1

The first figure considered a single impulsive heating event, with a 500 s triangular time profile, and peak heating rate
of ``1.5 \times 10^{-3}\,\mathrm{erg\,s^{-1}\,cm^{-3}}``.  This is applied to a loop of half-length 
``L = 7.5 \times 10^{9}\,\mathrm{cm}``, with a background heating rate of ``10^{-6}\,\mathrm{erg\,s^{-1}\,cm^{-3}}``.  The 
simulation assumes classical Spitzer-Härm thermal conduction.  The IDL code ran at a fixed cadence of 1 s, while `Ebtelia` 
always runs at an adaptive timestep, so we interpolate the solution to 1 s when running the simulation.

```@example K08
using Ebtelia
using Plots # hide

# Set up the impulsive heating event
event = heating_event(1.5e-3, 0, 500, 250, 250);

# Set up the parameters of the simulation
p = Params(L=7.5e9, Q0=1e-6, events=[event], timespan=(0,5e3), 
           conduction=:classical, version=:ebtel1);

# Run the simulation, and produce output at a 1 second cadence
simulation_results = run_ebtel(p; dt=1);

# Plot the results of the simulation
plot_sim(simulation_results)

savefig("k08_fig1.png"); nothing # hide
```

![](k08_fig1.png)

#### Figure 2

Figure 2 shows the DEM for the simulation in Figure 1, averaged over 10,000 s.  We need to re-run the 
simulation since we previously only ran it for 5,000 s.  

```@example K08
using Plots

# Set up the parameters of the simulation, now with 10,000 s timespan
p = Params(L=7.5e9, Q0=1e-6, events=[event], timespan=(0,1e4), 
           conduction=:classical, version=:ebtel1);

# Re-run the simulation
simulation_results = run_ebtel(p; dt=1);

# Calculate the DEM
DEM = calculate_DEM(simulation_results);

plot(DEM.T_bins, DEM.DEM_total, xlims=(5.5, 7.0), 
     yscale=:log10, ylims=(1e18,1e22), 
     xlabel="log T [K]", ylabel="DEM [cm⁻⁵ K⁻¹]",
     legend=false)

savefig("k08_fig2.png"); nothing # hide
```

![](k08_fig2.png)


#### Figure 3

This figure showed the same results, but with an alternative definition of the DEM.

```@example K08
plot(DEM.T_bins, DEM.DEM_total .* (10.0 .^ (DEM.T_bins)), xlims=(5.5, 7.0), 
     yscale=:log10, ylims=(1e24,1e28), 
     xlabel="log T [K]", ylabel="T * DEM [cm⁻⁵]",
     legend=false)

savefig("k08_fig3.png"); nothing # hide
```

![](k08_fig3.png)

#### Figure 4

This figure breaks down the coronal and transition region (TR) DEM into the components for
the same simulation.

```@example K08
plot(DEM.T_bins, DEM.DEM_total, xlims=(5.5, 7.0), 
     yscale=:log10, ylims=(1e18,1e22), label="Total",
     xlabel="log T [K]", ylabel="DEM [cm⁻⁵]",
     legend=true)
plot!(DEM.T_bins, DEM.DEM_corona, label="Coronal", linestyle=:dash)
plot!(DEM.T_bins, DEM.DEM_TR, label="TR", linestyle=:dashdot)
plot!(legend=:topright)

savefig("k08_fig4.png"); nothing # hide
```

![](k08_fig4.png)

#### Figure 5

The fifth figure considered a stronger impulsive heating event, with a 50 s triangular time profile, and peak heating rate
ten times larger than before.  It otherwise used the same parameters as the first simulation.

```@example K08

# Set up the impulsive heating event
event = heating_event(1.5e-2, 0, 50, 25, 25);

# Set up the parameters of the simulation
p = Params(L=7.5e9, Q0=1e-6, events=[event], timespan=(0,1e4), 
           conduction=:classical, version=:ebtel1);

# Run the simulation, and produce output at a 1 second cadence
simulation2_results = run_ebtel(p; dt=1);

# Plot the results of the simulation
plot_sim(simulation2_results)

savefig("k08_fig5.png"); nothing # hide
```

![](k08_fig5.png)

#### Figure 6

The sixth figure considers a new simulation, with a decaying heating rate followed by an impulsive spike.  The loop
starts from a static equilibrium value, which we can specify with `initial_state=(T, n)` in the parameters.  The actual 
values can be found by running a simulation with a time-fixed heating rate, which Klimchuk et al chose to be `Q0=2e-4`.  

We skip this step, and instead show the final simulation only.

The heating function used in the paper is complicated, but can be fit with a combination of four heating
events, as we do below.  Note that the third section of the heating, where it jumps abruptly, is described as lasting 
4,100 s total, but the plot of the heating rate shows at least 10,000 s more.  We follow the figure.

```@example K08 
# Set up the heating function as a sum of four distinct heating events
event1 = heating_event(2e-4, 0, 5e4, 0, 5e4);
event2 = heating_event(2e-6, 5e4, 5e3, 0, 0);
event3 = heating_event(2e-4, 5.5e4, 14.1e3, 100, 100);
event4 = heating_event(2e-6, 5.91e4, 5e4, 0, 0);

# Set up the parameters of the simulation, specifying the initial temperature and density based on
# static equilibrium
p = Params(L=7.5e9, Q0=2e-8, timespan=(0,1e5), events=[event1,event2,event3,event4], 
            conduction=:classical, version=:ebtel1, initial_state=(2.331e6,6.351e8));

# Run the simulation, only outputting results at 10 s cadence
simulation_results = run_ebtel(p; dt=10);

# Plot the simulation
plot_sim(simulation_results)
savefig("k08_fig6.png"); nothing # hide
```

![](k08_fig6.png)

#### Figure 7

The seventh figure in the Klimchuk paper considers a DEM from a 500 s duration nanoflare simulation, 
similar to the first example, but with ten times the total heating rate.  

```@example K08
# Set up the impulsive heating event
event = heating_event(1.5e-2, 0, 500, 250, 250);

# Set up the parameters of the simulation
p = Params(L=7.5e9, Q0=1e-6, events=[event], timespan=(0,1e4), 
           conduction=:classical, version=:ebtel1);

# Run the simulation, and produce output at a 1 second cadence
simulation_results = run_ebtel(p; dt=1);

# Plot the results of the simulation
plot_sim(simulation_results)

# Calculate the DEM
DEM = calculate_DEM(simulation_results);

plot(DEM.T_bins, DEM.DEM_total, xlims=(5.5, 7.0), 
     yscale=:log10, ylims=(1e19,1e23), label="Total",
     xlabel="log T [K]", ylabel="DEM [cm⁻⁵]",
     legend=true)
plot!(DEM.T_bins, DEM.DEM_corona, label="Coronal", linestyle=:dash)
plot!(DEM.T_bins, DEM.DEM_TR, label="TR", linestyle=:dashdot)
plot!(legend=:topright)

savefig("k08_fig7.png"); nothing # hide
```

![](k08_fig7.png)

#### Figure 8

The eighth and final figure considers the first example, with half of the total energy being placed into an 
electron beam rather than purely thermal heating.  This can be done in `Ebtelia` by defining a `beam_event`.

They then compare the coronal DEM from each simulation.  Note that the TR DEM is unreliable when beams are used,
which is why they do not show this component.

```@example K08
# Set up the impulsive heating events
event1 = heating_event(1.5e-3, 0, 500, 250, 250);
event2 = heating_event(7.5e-4, 0, 500, 250, 250);

# Set up the electron beam heating event
beam = beam_event(mean_energy=50.0, peak_flux=5.625e6, start=0, 
                    duration=500, rise_duration=250, decay_duration=250)

# Set up the parameters of the simulations
p1 = Params(L=7.5e9, Q0=1e-6, events=[event1], timespan=(0,1e4), 
           conduction=:classical, version=:ebtel1);
p2 = Params(L=7.5e9, Q0=1e-6, events=[event2], beam_events=[beam], timespan=(0,1e4), 
           conduction=:classical, version=:ebtel1);

# Run the simulations, and produce output at a 1 second cadence
simulation1_results = run_ebtel(p1; dt=1);
simulation2_results = run_ebtel(p2; dt=1);

# Calculate the DEM
DEM1 = calculate_DEM(simulation1_results);
DEM2 = calculate_DEM(simulation2_results);

plot(DEM1.T_bins, DEM1.DEM_corona, xlims=(5.5, 7.0), 
     yscale=:log10, ylims=(1e18,1e22), label="Thermal Only",
     xlabel="log T [K]", ylabel="DEM [cm⁻⁵]",
     legend=true)
plot!(DEM2.T_bins, DEM2.DEM_corona, label="Thermal + Beam", linestyle=:dash)
plot!(legend=:topright)

savefig("k08_fig8.png"); nothing # hide
```

![](k08_fig8.png)
