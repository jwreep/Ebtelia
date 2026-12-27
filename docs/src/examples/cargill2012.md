# Cargill, Bradshaw, and Klimchuk 2012

The second EBTEL version was published in Cargill et al. 2012, ApJ 752, 161.  This version is referred to as EBTEL-2,
following some updates to the original version discussed in that paper.  

It modifies the calculation of internal variables, primarily to incorporate the effects of gravity.

On this page, we show how to reproduce some of the figures in this paper with `Ebtelia`.  

#### Figure 2

The second figure considered the same parameters as Example 1 in the Klimchuk et al 2008 paper, using updated values for
the constants `c1`, `c2`, and `c3`.  This can be run in `Ebtelia` by specifying the version as `ebtel2_constant`, meaning 
version 2 using a constant `c1` value.  

```@example C12
using Ebtelia
using Plots # hide

# Set up the impulsive heating event
event = heating_event(1.5e-3, 0, 500, 250, 250);

# Set up the parameters of the simulation
p = Params(L=7.5e9, Q0=1e-6, events=[event], timespan=(0,1e4), 
           conduction=:classical, version=:ebtel2_constant);

# Run the simulation, and produce output at a 1 second cadence
simulation_results = run_ebtel(p; dt=1);

# Plot the results of the simulation
plot_sim(simulation_results)

savefig("c12_fig2.png"); nothing # hide
```

![](c12_fig2.png)

#### Figure 4

The fourth figure considered the same parameters, now using the time-variable `c1` constant as detailed in 
the paper.  This can be specified by simply running with version `ebtel2`.  

```@example C12
# Set up the parameters of the simulation
p = Params(L=7.5e9, Q0=1e-6, events=[event], timespan=(0,1e4), 
           conduction=:classical, version=:ebtel2);

# Run the simulation, and produce output at a 1 second cadence
simulation2_results = run_ebtel(p; dt=1);

# Plot the results of the simulation
plot_sim(simulation2_results)

savefig("c12_fig4.png"); nothing # hide
```

![](c12_fig4.png)

