# Ebtelia

[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://jwreep.github.io/Ebtelia/)

An implementation of the 0D EBTEL coronal loop model in Julia.  

The code is currently compatible with EBTEL-1 (Klimchuk et al 2008), EBTEL-2 (Cargill et al 2012), or 
EBTEL-3 (Rajhans et al 2022).  

## Installation

Within the Julia REPL, you can add directly

```julia
pkg> add https://github.com/jwreep/Ebtelia
```

To compile the code for use, within the Julia REPL
```julia
using Ebtelia
```
Like other Julia packages, the first time this compiles locally may take a few minutes.  


## Example 

To reproduce Figure 1 of Klimchuk et al 2008, the original EBTEL paper:

```julia
using Ebtelia
event = heating_event(1.5e-3, 0, 500, 250, 250);
p = Params(L=7.5e9, Q0=1e-6, events=[event], timespan=(0,5e3), conduction=:classical);
sim = run_ebtel(p; dt=1);
plot_sim(sim)
```

To reproduce Figure 2,
```julia
using Ebtelia
event = heating_event(1.5e-3, 0, 500, 250, 250);
p = Params(L=7.5e9, Q0=1e-6, events=[event], timespan=(0,1e4), conduction=:classical);
sim = run_ebtel(p; dt=1);
DEM = calculate_DEM(sim);
plot_DEM(DEM)
```

