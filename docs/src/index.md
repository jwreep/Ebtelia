# Ebtelia

A Julia implementation of EBTEL (Enthalpy-based Thermal Evolution of Loops), a code that solves 
the coronally-averaged equations for the temperature, pressure, and density of a coronal loop.

The `Ebtelia` implementation includes backwards-compatibility, meaning that it can run older versions
of the EBTEL code, which are also available in IDL and Python, with various physics incorporated into the 
equations.  It currently is compatible with EBTEL-1 (Klimchuk et al 2008), [EBTEL-2](https://github.com/rice-solar-physics/EBTEL) (Cargill et al 2012), 
[EBTEL-3](https://github.com/rice-solar-physics/EBTEL3) (Rajhans et al 2022), and the original [ebtel++](https://github.com/rice-solar-physics/ebtelplusplus) (Barnes et al 2016).  

Cross-sectional area expansion is incorporated for EBTEL-1, EBTEL-2, and ebtel++ (Cargill et al 2022), but not with EBTEL-3.  The
code defaults to uniform cross-sectional area.

Time-variable elemental abundances are not yet incorporated (Reep et al 2024).  


# Table of Contents

- [Installation](install.md)
- [Examples](examples/index.md)
  - [EBTEL-1 examples from Klimchuk et al. 2008](examples/klimchuk2008.md)
  - [EBTEL-2 examples from Cargill et al. 2012](examples/cargill2012.md)
  - [ebtel++ examples from Barnes et al. 2016](examples/barnes2016.md)
  - [EBTEL-3 examples from Rajhans et al. 2022](examples/rajhans2022.md)
  - [EBTEL-2 examples from Cargill et al. 2022](examples/cargill2022.md)