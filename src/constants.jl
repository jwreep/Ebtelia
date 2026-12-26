using PhysicalConstants.CODATA2022: BoltzmannConstant, ElectronMass, ProtonMass, NewtonianConstantOfGravitation, ElementaryCharge

# Basic physics constants:
const k_B = ustrip(u"erg/K", BoltzmannConstant)
const m_e = ustrip(u"g", ElectronMass)
const m_p = ustrip(u"g", ProtonMass)
const G = ustrip(u"cm^3/g/s^2", NewtonianConstantOfGravitation)
const q_e = ustrip(u"C", ElementaryCharge) * 10 * ustrip(u"m/s", 1u"c") # Unitful doesn't support statC directly
const M_sun = 1.988416e33
const R_sun = 6.957e10
const g_sun = G * M_sun / R_sun^2
const gamma = 5/3   # the adiabatic index = 5/3 for ideal gas

# Conversions:
const keV_to_erg = ustrip(u"erg",1u"keV")
const K_to_eV = ustrip(u"eV/K", BoltzmannConstant)

# Radiative loss constants:

# The coefficients, power indices, and temperature bounds in Klimchuk et al 2008 (K08)
# used in the calculation of the emissivity
const K08_coeff = [0.0, 1.0909e-31, 8.8669e-17, 1.8957e-22, 3.5300e-13, 3.4629e-25, 5.4883e-16, 1.96e-27]
const K08_power = [0.0, 2, -1, 0.0, -1.5, 1/3, -1, 0.5]
const K08_bounds = [4.0, 4.97, 5.67, 6.18, 6.55, 6.90, 7.63]

# The  coefficients, power indices, and temperature bounds in Rosner et al 1978 (RTV)
const RTV_coeff = [0.0, 1.4125e-22, 1.0e-31, 6.3096e-22, 3.9811e-11, 1.1482e-22, 1.8621e-18]
const RTV_power = [0.0, 0.0, 2, 0.0, -2, 0, -2/3]
const RTV_bounds = [4.3, 4.6, 4.9, 5.4, 5.75, 6.3]

# The coefficients used for the "simple" power law fit to derive c1 in versions ≥ 2 
const simple_coeff = [1.1e-31, 1.95e-18]
const simple_power = [2, -2/3]
const simple_bounds = [4.97]

# Other constants used in the code

# The EBTEL version 1 constants defined in Klimchuk et al 2008, held fixed:
const E1_c1 = 4.0       # c1, the ratio of radiative losses in the corona to those in the TR
const E1_c2 = 0.87      # c2, the ratio of average temperature to apex temperature
const E1_c3 = 0.5       # c3, the ratio of coronal base temperature to apex temperature
const E1_kappa0 = 1e-6  # the Spitzer-Harm thermal conduction coefficient
const E1_beta = 1/6     # thermal flux limiting coefficient
const E1_A_He = 0       # helium abundance (n_He / n_H), set to 0 in K08

# The EBTEL version 2 constants defined in Cargill et al 2012a, held fixed:
const E2_c1 = 2.0               # c1, the ratio of radiative losses in the corona to those in the TR
const E2_c2 = 0.89              # c2, the ratio of average temperature to apex temperature
const E2_c3 = 0.6               # c3, the ratio of coronal base temperature to apex temperature
const E2_kappa0 = 8.12e-7       # the Spitzer-Harm thermal conduction coefficient
const E2_beta = 1/6             # thermal flux limiting coefficient
const E2_A_He = 10^(10.914-12)  # helium abundance (n_He / n_H), using Asplund et al 2021

# The EBTEL version 3 constants defined in Rajhans et al 2022
const E3_c1 = 2.0               # c1, the ratio of radiative losses in the corona to those in the TR
const E3_c2 = 0.9               # c2, the ratio of average temperature to apex temperature
const E3_c3 = 0.6               # c3, the ratio of coronal base temperature to apex temperature
const E3_kappa0 = 8.12e-7       # the Spitzer-Harm thermal conduction coefficient
const E3_beta = 1/6             # thermal flux limiting coefficient
const E3_A_He = 10^(10.914-12)  # helium abundance (n_He / n_H), using Asplund et al 2021

# The ebtel++ version constants defined in Barnes et al 2016
const Epp_c1 = 2.0               # c1, the ratio of radiative losses in the corona to those in the TR
const Epp_c2 = 0.9               # c2, the ratio of average temperature to apex temperature
const Epp_c3 = 0.6               # c3, the ratio of coronal base temperature to apex temperature
const Epp_kappa0 = 8.12e-7       # the Spitzer-Harm thermal conduction coefficient (single fluid)
const Epp_kappa_e = 7.8e-7       # the Spitzer-Harm electron thermal conduction coefficient
const Epp_kappa_i = 3.2e-8       # the Spitzer-Harm electron ion conduction coefficient
const Epp_beta = 1/6             # thermal flux limiting coefficient
const Epp_A_He = 10^(10.914-12)  # helium abundance (n_He / n_H), using Asplund et al 2021
