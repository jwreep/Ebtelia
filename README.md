# Ebtelia

An implementation of the 0D EBTEL coronal loop model in Julia.

## Installation

Within the Julia REPL, you can add directly

```julia
pkg> add https://github.com/jwreep/Ebtelia
```

## Example 

To reproduce Figure 1 of Klimchuk et al 2008, the original EBTEL paper:

```julia
using Ebtelia
event = heating_event(1.5e-3, 0, 500, 250, 250);
p = Params(L=7.5e9, Q0=1e-6, events=[event], timespan=(0,5e3), conduction=:classical);
sim = run_ebtel(5.2e5, 3e7; p=p, dt=1);
plot_sim(sim)
```

