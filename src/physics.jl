"""
    emissivity(temperature; rad_losses=loss_table())

Return the emissivity function ``Lambda(T)`` at a temperature `T` [K].

The function uses a piece-wise power law fit, assuming it is solely a function of temperature,
with the default coefficients and power law indices those specified in Klimchuk et al 2008.

# Arguments
- `temperature`: temperature in K. Must be positive.

# Keywords
- `rad_losses`: an `Ebtelia.loss_table` structure specifying the power law fit to use

# Examples
```julia
julia> Ebtelia.emissivity(2e6)
1.2480434687942565e-22
julia> Ebtelia.emissivity(1e6; rad_losses = Ebtelia.loss_table_list[:RTV])
1.1482e-22
```
"""
function emissivity(temperature; rad_losses::loss_table=loss_table())    
    if temperature < 0
        return 0.0
    end
    index = searchsortedfirst(rad_losses.bounds, log10(temperature))
    return rad_losses.coeff[index] * (temperature^(rad_losses.power[index]))
end


"""
    thermal_conduction(temperature, density, params)

Calculates the single fluid thermal conduction term for a given temperature, density, and loop length.
"""
function thermal_conduction(temperature, density, params)
    (; c2, kappa0, beta, boltzmann_correction) = params.version
    L_c = geometry_factors(params.geometry, params)[1]

    F_c = (-2/7) * kappa0 * (temperature/c2)^(7/2) / L_c
    if params.conduction == :classical
        return F_c
    elseif params.conduction == :saturated
        kT = boltzmann_correction * k_B * temperature  # just silly optimizing 
        F_s = -1.5*beta*density*kT*sqrt(kT/m_e)  # x*sqrt(x) runs faster than x^1.5 -- go figure!
        return -(F_c * F_s)/sqrt(F_c^2 + F_s^2)
    else
        error("unhandled conduction model :$(params.conduction)")
    end    
end
function electron_thermal_conduction(temperature, density, params)
    (; c2, kappa_e, beta) = params.version
    L_c = geometry_factors(params.geometry, params)[1]

    F_c = (-2/7) * kappa_e * (temperature/c2)^(7/2) / L_c
    if params.conduction == :classical
        return F_c
    elseif params.conduction == :saturated
        kT = k_B * temperature  # just silly optimizing 
        F_s = -1.5*beta*density*kT*sqrt(kT/m_e)  # x*sqrt(x) runs faster than x^1.5 -- go figure!
        return -(F_c * F_s)/sqrt(F_c^2 + F_s^2)
    else
        error("unhandled conduction model :$(params.conduction)")
    end    
end
function ion_thermal_conduction(temperature, density, params)
    (; c2, kappa_i, beta, boltzmann_correction) = params.version
    L_c = geometry_factors(params.geometry, params)[1]

    average_mass = calculate_mass_per_electron(params.version)

    F_c = (-2/7) * kappa_i * (temperature/c2)^(7/2) / L_c
    if params.conduction == :classical
        return F_c
    elseif params.conduction == :saturated
        kT = boltzmann_correction * k_B * temperature  # just silly optimizing 
        F_s = -1.5*beta*density*kT*sqrt(kT/average_mass)  # x*sqrt(x) runs faster than x^1.5 -- go figure!
        return -(F_c * F_s)/sqrt(F_c^2 + F_s^2)
    else
        error("unhandled conduction model :$(params.conduction)")
    end    
end


"""
    calculate_initial_conditions(parameters; max_iterations=100)
    
Calculates the initial conditions.
"""
function calculate_initial_conditions(params; max_iterations=100)

    (; c1, c2, kappa0) = params.version

    if params.initial_state != nothing
        return params.initial_state
    end

    # the geometry (expanding area and TR width, if used)
    L_c, L_TR, L_star, A_TR, A_0, A_c = geometry_factors(params.geometry, params)

    T_0 = c2 * (3.5 * (A_TR/A_0) * ((c1 - L_TR/L_c)/(1+c1*A_TR/A_c)) * params.Q0 * L_c^2 / kappa0 )^(2/7)
    n_0 = sqrt( L_star * params.Q0 / ( L_c * (1+c1*A_TR/A_c) * emissivity(T_0; rad_losses = params.rad_losses) ) )
    for _ in 1:max_iterations
        if typeof(params.version) == ebtelplusplus
            c1 = calculate_c1(params.version, params, T_0, T_0, n_0)
        else
            c1 = calculate_c1(params.version, params, T_0, n_0)
        end
        T_new = c2 * (3.5 * (A_TR/A_0) * ((c1 - L_TR/L_c)/(1+c1*A_TR/A_c)) * params.Q0 * L_c^2 / kappa0 )^(2/7)
        n_new = sqrt( L_star * params.Q0 / ( L_c * (1+c1*A_TR/A_c) * emissivity(T_new; rad_losses = params.rad_losses) ) )
        
        if isapprox(T_new, T_0, rtol=1e-4)
            T_0 = T_new
            n_0 = n_new
            break
        end
        
        T_0 = T_new
        n_0 = n_new
    end
    
    return T_0, n_0
    
end


function calculate_mass_per_electron(version::Union{ebtel1, ebtel2, ebtel3, ebtelplusplus})
    (; A_He) = version
    # average ion mass per electron, assuming a H-He plasma
    return m_p*(1 + 4*A_He)/(1 + 2*A_He)
end

"""
    calculate_scale_height(temperature, params)
    
Calculates the gravitational scale height of a coronal loop at a given temperature.
"""
function calculate_scale_height(version::Union{ebtel1, ebtel2, ebtel3}, temperature)
    (; boltzmann_correction) = version
    average_mass = calculate_mass_per_electron(version)
    return (2*boltzmann_correction*k_B*temperature)/(average_mass*g_sun)
end
function calculate_scale_height(version::ebtelplusplus, electron_temperature, ion_temperature)
    (; boltzmann_correction) = version
    average_mass = calculate_mass_per_electron(version)
    return k_B * (electron_temperature + boltzmann_correction*ion_temperature)/(average_mass*g_sun)
end


function calculate_gravity_exp_factor(version::Union{ebtel1, ebtel2, ebtel3}, temperature, params)
    λ = calculate_scale_height(version, temperature)
    return exp( (2*params.L*sin(π/5) ) / (π * λ) )
end
function calculate_gravity_exp_factor(version::ebtelplusplus, electron_temperature, ion_temperature, params)
    λ = calculate_scale_height(version, electron_temperature, ion_temperature)
    return exp( (2*params.L*sin(π/5) ) / (π * λ) )
end


function calculate_c1(version::ebtel1, params, T, n)
    return version.c1
end
function calculate_c1(version::Union{ebtel2, ebtel3}, params, T, n)

    (; c2, kappa0, constant_c1) = version
    
    if constant_c1
        return version.c1
    end
    
    L_c, L_TR, L_star, A_TR, A_0, A_c = geometry_factors(params.geometry, params)
    
    gravity_factor = calculate_gravity_exp_factor(version, T, params)^2
    
    Λ = emissivity(T; rad_losses = params.rad_losses)
    Λ_ratio = emissivity(T; rad_losses=simple) / Λ
    
    c1_eq = 2 * gravity_factor * Λ_ratio
    c1_rad = 0.6 * gravity_factor * Λ_ratio
    
    n_eq_squared = 2 * kappa0 * (T/c2)^(3.5) * A_0 * L_star / (7 * A_TR * L_c^3 * Λ * (c1_eq - L_TR/L_c))
    n_squared_ratio = n^2 / n_eq_squared
    
    if( n_squared_ratio >= 1 )
        return (2*c1_eq + c1_rad*(n_squared_ratio-1)) / (1+n_squared_ratio)
    elseif( n_squared_ratio < 1 )
        return (2*c1_eq + 6*(1/n_squared_ratio - 1) ) / ( 1 + 1/n_squared_ratio )
    else
        return version.c1
    end
    
end
function calculate_c1(version::ebtelplusplus, params, T_e, T_i, n)

    (; c2, constant_c1) = version
    
    if constant_c1
        return version.c1
    end
    
    L_c, L_TR, L_star, A_TR, A_0, A_c = geometry_factors(params.geometry, params)
    
    gravity_factor = calculate_gravity_exp_factor(version, T_e, T_i, params)^2
    
    Λ = emissivity(T_e; rad_losses = params.rad_losses)
    Λ_ratio = emissivity(T_e; rad_losses=simple) / Λ
    
    c1_eq = 2 * gravity_factor * Λ_ratio
    c1_rad = 0.6 * gravity_factor * Λ_ratio
    
    F_e = electron_thermal_conduction(T_e, n, params)
    F_i = ion_thermal_conduction(T_e, n, params) 
        # intentionally using T_e for the ions because it's an equilibrium calculation
    
    n_eq_squared = -(A_0/A_TR)*(L_star/L_c^2)*(F_e + F_i) / ((c1_eq - L_TR/L_c) * Λ) 
    n_squared_ratio = n^2 / n_eq_squared
    
    if( n_squared_ratio >= 1 )
        return (2*c1_eq + c1_rad*(n_squared_ratio-1)) / (1+n_squared_ratio)
    elseif( n_squared_ratio < 1 )
        return (2*c1_eq + 6*(1/n_squared_ratio - 1) ) / ( 1 + 1/n_squared_ratio )
    else
        return version.c1
    end

end


function calculate_n0v0μ(u, params; beam_flux=0.0)

    (; c2, c3, boltzmann_correction, A_He) = params.version
    _, n, T = u
    #μ = m_p * (1+4*A_He)/(1+2*A_He)   # the EBTEL-3 IDL has μ = 1.3 * m_p
    μ = (1 + 4*A_He) * m_p
    
    # the EBTEL-3 IDL has this hard coded at exp(7.4839e-5·L/T) for some reason...
    gravity_factor = calculate_gravity_exp_factor(params.version, T, params)
    
    c1 = calculate_c1(params.version, params, T, n)
    R_c = n^2 * emissivity(T; rad_losses = params.rad_losses) * params.L
    F0 = thermal_conduction(T, n, params)
    
    T0 = (c3/c2) * T
    b = (4*gamma*boltzmann_correction*k_B*T0)/(μ*(gamma-1)) 
        
    n0 = n * (c2/c3) * gravity_factor
    q = 2 * (F0 - beam_flux + c1 * R_c)/(μ * n0)
    Δ = q^2 / 4 + b^3 / 27
    v_c = cbrt(-q/2 + sqrt(Δ)) + cbrt(-q/2 - sqrt(Δ))
    
    κ = 1.5*μ/(2*gamma*boltzmann_correction*k_B*T0)
    f(v) = v^3 + b*v + q*exp(-κ*v^2)
    
    lower_val, upper_val = minmax(0.0, v_c)
    for _ in 1:60
        mid_val = 0.5*(lower_val + upper_val)
        if f(mid_val) < 0.0
            lower_val = mid_val
        else
            upper_val = mid_val
        end
    end
    
    v0 = 0.5*(lower_val + upper_val)
    n0 = n0 * exp(κ*v0^2)
    
    return n0, v0, μ
    
end


function calculate_collision_frequency(electron_temperature, ion_temperature, density, params)
    
    (; A_He) = params.version
    
    T_e = electron_temperature * K_to_eV
    T_i = ion_temperature * K_to_eV
        
    ion_density = density * (1 + A_He) / (1 + 2*A_He)
    
    # Calculate the electron-ion Coulomb log λ_ei
    # From NRL plasma formulary 2023, assumes Z = 1 (pure hydrogen plasma)
    Z = 1  # being explicit in case want to update later
    
    if T_e < (T_i * m_e / m_p)
        λ_ei = 16.0 - 0.5*log(ion_density) - 2.0*log(Z) + 1.5*log(T_i)
    elseif T_e < (10.0 * Z^2) 
        λ_ei = 23.0 - 0.5*log(density) - log(Z) + 1.5*log(T_e)
    else
        λ_ei = 24.0 - 0.5*log(density) + log(T_e)
    end
    
    # This differs from Barnes et al 2016a by a factor of 2.  See the appendix of that paper,
    # where the authors explicitly note that this was a design decision.  We follow the 
    # NRL plasma formulary here, so the equilibration timescale will differ.
    return (8*sqrt(2*π)/3) * (Z^2 * q_e^4 * sqrt(m_e) * ion_density * λ_ei) / (m_p * sqrt(k_B*electron_temperature) * k_B * electron_temperature)
        
end


"""
    ebtel_equations!(version::Union{ebtel1, ebtel2, ebtel3}, du, u, p, t)
    
The definition of the single fluid EBTEL equations solved by the code, following Klimchuk
et al 2008.  

Not meant to be user-facing.
"""
function ebtel_equations!(version::Union{ebtel1, ebtel2, ebtel3}, du, u, p, t)
    # u[1] -> average coronal pressure
    # u[2] -> average coronal number density
    # u[3] -> average coronal temperature
    
    (; c2, c3, boltzmann_correction) = p.version
    c1 = calculate_c1(p.version, p, u[3], u[2])
    
    # radiation:
    R_c = u[2]^2 * emissivity(u[3]; rad_losses = p.rad_losses)
    
    # thermal conduction:
    F_0 = thermal_conduction(u[3], u[2], p)
    
    # heating:
    Q = calculate_heating_rate(p.version, p, t)
        
    # the geometry (expanding area and TR width, if used)
    L_c, L_TR, L_star, A_TR, A_0, A_c = geometry_factors(p.geometry, p)

    # the derivatives:
    du[1] = (gamma-1)*( Q - (L_c / L_star) * R_c * (1.0 + c1 * (A_TR/A_c)) ) 
    
    if typeof(p.version) == ebtel3
        # version 3 modifies the pressure and density equations to account for kinetic energy
        
        # non-thermal electron beam
        total_beam_flux = 0.0
        for event in p.beam_events
            total_beam_flux += calculate_beam_flux(event, t)
        end
        
        n0, v0, μ = calculate_n0v0μ(u, p; beam_flux=total_beam_flux)
        du[1] -= (gamma-1)*n0*μ*v0^3/p.L
        du[2] = n0*v0/p.L

        for event in p.beam_events
            beam_flux = calculate_beam_flux(event, t)
            if beam_flux > 0
                mean_energy = event.mean_energy * keV_to_erg
                du[1] += (gamma-1)*(beam_flux/p.L)*(1 - (0.5*μ*v0^2 + 1.5*boltzmann_correction*k_B*u[3])/mean_energy)
                du[2] -= beam_flux / (mean_energy*p.L)
            end
        end
        
    else
        du[2] = -(c2*(gamma-1))/(2*gamma*c3*boltzmann_correction*k_B*L_c*u[3]) * ((c1-L_TR/L_c) * R_c * ((A_TR * L_c^2)/(A_c * L_star)) + (A_0/A_c)*F_0)
        
        # non-thermal electron beam
        for event in p.beam_events
            beam_flux = calculate_beam_flux(event, t)
            if beam_flux > 0
                mean_energy = event.mean_energy * keV_to_erg
        
                du[1] += (gamma-1)*(beam_flux/p.L)*(1 - 1.5*boltzmann_correction*k_B*u[3]/mean_energy)
                du[2] -= (beam_flux/(mean_energy*p.L))*(1 - ((c2*(gamma-1))/(2*gamma*c3))*mean_energy/(boltzmann_correction*k_B*u[3]))
            end
        end
    end
    
    du[3] = u[3] * ( du[1]/u[1] - du[2]/u[2] )

    # no need to return anything -- the ODE solver parses this automatically
    return nothing

end
"""
    ebtel_equations!(version::ebtelplusplus, du, u, p, t)
    
The definition of the two-fluid EBTEL equations solved by the code, following Barnes
et al 2016a.  

Not meant to be user-facing.
"""
function ebtel_equations!(version::ebtelplusplus, du, u, p, t)
    # u[1] -> average coronal electron pressure
    # u[2] -> average coronal ion pressure
    # u[3] -> average coronal number density
    # u[4] -> average coronal electron temperature
    # u[5] -> average coronal ion temperature 
        
    (; c2, c3) = p.version
    c1 = calculate_c1(p.version, p, u[4], u[5], u[3])
        
    # radiation:
    R_c = u[3]^2 * emissivity(u[4]; rad_losses = p.rad_losses)
    
    # thermal conduction:
    F_e = electron_thermal_conduction(u[4], u[3], p)
    F_i = ion_thermal_conduction(u[5], u[3], p)
    
    # heating:
    Q_e, Q_i = calculate_heating_rate(p.version, p, t)
    
    # collisions
    ν_ei = calculate_collision_frequency(u[4], u[5], u[3], p)
    
    #ψ_c = ((k_B * p.L) / (gamma-1)) * u[3] * ν_ei * (u[5] - u[4])
    ξ = u[1] / u[2]
    ψ_TR = (F_e - ξ * F_i + c1 * R_c * p.L)/(1 + ξ)
    
    du[1] = 0.0
    du[3] = 0.0
    # non-thermal electron beam
    for event in p.beam_events
        beam_flux = calculate_beam_flux(event, t)
        if beam_flux > 0
            ψ_TR -= beam_flux / (1 + ξ)
            mean_energy = event.mean_energy * keV_to_erg
        
            du[1] += (gamma-1)*(beam_flux/p.L)*(1 - 1.5*k_B*u[4]/mean_energy)
            du[3] -= (beam_flux/(mean_energy*p.L))*(1 - ((c2*(gamma-1))/(gamma*c3))*mean_energy/(k_B*u[4]))
        end
    end
    
    # the derivatives:
    du[1] += (gamma-1) * (Q_e + ψ_TR/p.L - R_c * (1+c1) ) + k_B * u[3] * ν_ei * (u[5] - u[4])
    du[2] = (gamma-1) * (Q_i - ψ_TR/p.L) + k_B * u[3] * ν_ei * (u[4] - u[5])
    
    du[3] += (c2*(gamma-1))/(c3*gamma*p.L*k_B*u[4]) * (ψ_TR - F_e - c1*R_c*p.L)

    du[4] = u[4] * ( du[1]/u[1] - du[3]/u[3] )
    du[5] = u[5] * ( du[2]/u[2] - du[3]/u[3] )

    # no need to return anything -- the ODE solver parses this automatically
    return nothing

end