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

Calculates the thermal conduction term for a given temperature, density, and loop length.
"""
function thermal_conduction(temperature, density, params)
    (; c2, kappa0, beta, k_B) = params.version

    F_c = (-2/7) * kappa0 * (temperature/c2)^(7/2) / params.L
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


"""
    ebtel_equations!(du, u, p, t)
    
The definition of the basic EBTEL equations solved by the code, following Klimchuk
et al 2008.  

Not meant to be user-facing.
"""
function ebtel_equations!(du, u, p, t)
    # u[1] -> average coronal pressure
    # u[2] -> average coronal number density
    # u[3] -> average coronal temperature
    
    (; c2, c3, k_B) = p.version
    c1 = calculate_c1(p.version, p, u[3], u[2])
    
    # radiation:
    R_c = u[2]^2 * emissivity(u[3]; rad_losses = p.rad_losses)
    
    # thermal conduction:
    F_0 = thermal_conduction(u[3], u[2], p)
    
    # heating:
    Q = calculate_heating_rate(p, t)
        
    # the derivatives:
    du[1] = (gamma-1)*( Q - R_c * (1.0 + c1) ) 
    
    if typeof(p.version) == ebtel3
        # version 3 modifies the pressure and density equations to account for kinetic energy
        
        # non-thermal electron beam
        beam_fluxes = zeros(length(p.beam_events))
        for (index, event) in enumerate(p.beam_events)
            beam_fluxes[index] = calculate_beam_flux(event, t)
        end
        total_beam_flux = sum(beam_fluxes)
        
        n0, v0, μ = calculate_n0v0μ(u, p; beam_flux=total_beam_flux)
        du[1] -= (gamma-1)*n0*μ*v0^3/p.L
        du[2] = n0*v0/p.L

        for (index, event) in enumerate(p.beam_events)
            if beam_fluxes[index] > 0
                mean_energy = event.mean_energy * keV_to_erg
                du[1] += (gamma-1)*(beam_fluxes[index]/p.L)*(1 - (0.5*μ*v0^2 + 1.5*k_B*u[3])/mean_energy)
                du[2] -= beam_fluxes[index] / (mean_energy*p.L)
            end
        end
        
    else
        du[2] = -(c2*(gamma-1))/(2*gamma*c3*k_B*p.L*u[3]) * (c1 * R_c * p.L + F_0)
        
        # non-thermal electron beam
        for event in p.beam_events
            beam_flux = calculate_beam_flux(event, t)
            if beam_flux > 0
                mean_energy = event.mean_energy * keV_to_erg
        
                du[1] += (gamma-1)*(beam_flux/p.L)*(1 - 1.5*k_B*u[3]/mean_energy)
                du[2] -= (beam_flux/(mean_energy*p.L))*(1 - ((c2*(gamma-1))/(2*gamma*c3))*mean_energy/(k_B*u[3]))
            end
        end
    end
    
    du[3] = u[3] * ( du[1]/u[1] - du[2]/u[2] )

    # no need to return anything -- the ODE solver parses this automatically
    return nothing

end


"""
    velocity(solution, parameters)
    
Calculates the velocity at each time step stored in the solution.
"""
#function velocity(solution, parameters)
#    derived(calculate_velocity, solution, parameters)
#end


"""
    calculate_initial_conditions(parameters; max_iterations=100)
    
Calculates the initial conditions.
"""
function calculate_initial_conditions(params; max_iterations=100)

    (; c1, c2, kappa0) = params.version

    if params.initial_state != nothing
        return params.initial_state
    end

    T_0 = c2 * (3.5 * (c1/(1+c1)) * params.Q0 * params.L^2 / kappa0 )^(2/7)
    n_0 = sqrt( params.Q0 / ( (1+c1) * emissivity(T_0; rad_losses = params.rad_losses) ) )
    for _ in 1:max_iterations
        c1 = calculate_c1(params.version, params, T_0, n_0)
        T_new = c2 * (3.5 * (c1/(1+c1)) * params.Q0 * params.L^2 / kappa0 )^(2/7)
        n_new = sqrt( params.Q0 / ( (1+c1) * emissivity(T_new; rad_losses = params.rad_losses) ) )
        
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


function calculate_average_ion_mass(params)
    (; A_He) = params.version
    return (1 + 4*A_He)*m_p
end


"""
    calculate_scale_height(temperature, params)
    
Calculates the gravitational scale height of a coronal loop at a given temperature.
"""
function calculate_scale_height(temperature, params)
    (; k_B) = params.version
    average_mass = calculate_average_ion_mass(params)
    return (2*k_B*temperature)/(average_mass*g_sun)
end


function calculate_gravity_exp_factor(temperature, params)
    λ = calculate_scale_height(temperature, params)
    return exp( (2*params.L*sin(π/5) ) / (π * λ) )
end

function calculate_c1(version::ebtel1, params, T, n)
    return version.c1
end
function calculate_c1(version::ebtel2, params, T, n)
    
    (; c2, kappa0, constant_c1) = params.version
    
    if constant_c1
        return version.c1
    end
    
    gravity_factor = calculate_gravity_exp_factor(T, params)^2
    
    Λ = emissivity(T; rad_losses = params.rad_losses)
    Λ_ratio = emissivity(T; rad_losses=simple) / Λ
    
    c1_eq = 2 * gravity_factor * Λ_ratio
    c1_rad = 0.6 * gravity_factor * Λ_ratio
    
    n_eq_squared = 2 * kappa0 * (T/c2)^(3.5) / (7 * c1_eq * params.L^2 * Λ)
    n_squared_ratio = n^2 / n_eq_squared
    
    if( n_squared_ratio >= 1 )
        return (2*c1_eq + c1_rad*(n_squared_ratio-1)) / (1+n_squared_ratio)
    elseif( n_squared_ratio < 1 )
        return (2*c1_eq + 6*(1/n_squared_ratio - 1) ) / ( 1 + 1/n_squared_ratio )
    else
        return version.c1
    end
    
end
function calculate_c1(version::ebtel3, params, T, n)
    
    (; c2, kappa0, constant_c1) = params.version
    
    if constant_c1
        return version.c1
    end
    
    gravity_factor = calculate_gravity_exp_factor(T, params)^2
    
    Λ = emissivity(T; rad_losses = params.rad_losses)
    Λ_ratio = emissivity(T; rad_losses=simple) / Λ
    
    c1_eq = 2 * gravity_factor * Λ_ratio
    c1_rad = 0.6 * gravity_factor * Λ_ratio
    
    n_eq_squared = 2 * kappa0 * (T/c2)^(3.5) / (7 * c1_eq * params.L^2 * Λ)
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

    (; c2, c3, k_B, A_He) = params.version
    _, n, T = u
    #μ = m_p * (1+4*A_He)/(1+2*A_He)   # the EBTEL-3 IDL has μ = 1.3 * m_p
    μ = (1 + 4*A_He) * m_p
    
    # the EBTEL-3 IDL has this hard coded at exp(7.4839e-5·L/T) for some reason...
    gravity_factor = calculate_gravity_exp_factor(T, params)
    
    c1 = calculate_c1(params.version, params, T, n)
    R_c = n^2 * emissivity(T; rad_losses = params.rad_losses) * params.L
    F0 = thermal_conduction(T, n, params)
    
    T0 = (c3/c2) * T
    b = (4*gamma*k_B*T0)/(μ*(gamma-1)) 
        
    n0 = n * (c2/c3) * gravity_factor
    q = 2 * (F0 - beam_flux + c1 * R_c)/(μ * n0)
    Δ = q^2 / 4 + b^3 / 27
    v_c = cbrt(-q/2 + sqrt(Δ)) + cbrt(-q/2 - sqrt(Δ))
    
    κ = 1.5*μ/(2*gamma*k_B*T0)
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