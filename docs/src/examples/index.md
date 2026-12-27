# Examples

The `Ebtelia` code can be used to reproduce simulations from the various versions of EBTEL
that exist.  The basic set-up of a simulation is the same for any version, configuring the 
geometry of the coronal loop, any heating events, and any options for the different physics 
options.  

For example, to set up a basic simulation using the original version of EBTEL,

```@example basic
using Ebtelia
using Plots # hide

# Configure a heating event, with a maximum heating rate of 1e-2 erg/s/cm^3
# and a triangular time profile, for a total of 100 s
event = heating_event(1.0e-2, 0, 100, 50, 50);

# Set up the configuration of the simulation, a loop of half-length 50 Mm,
# and we run it for 5,000 s.  
p = Params(L=5e9, Q0=1e-6, events=[event], timespan=(0,5e3), 
           conduction=:classical, version=:ebtel1);
           
# Run the simulation, and produce output at a 1 second cadence
simulation_results = run_ebtel(p; dt=1);

# Plot the results of the simulation
plot_sim(simulation_results)

savefig("basic.png"); nothing # hide
```

![](basic.png)