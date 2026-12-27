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

