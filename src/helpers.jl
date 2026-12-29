"""
    initial_state(version::Union{ebtel1, ebtel2, ebtel3}, temperature, density, params)
    
Creates a vector of [pressure, density, temperature] using the ideal gas law,
for a single fluid model.

Used in the setup of a simulation, and not meant to be user-facing.
"""
function initial_state(version::Union{ebtel1, ebtel2, ebtel3}, temperature, density, params)
    (; boltzmann_correction) = version
    pressure = 2 * boltzmann_correction * k_B * density * temperature
    return [pressure, density, temperature]
end
"""
    initial_state(version::ebtelplusplus, temperature, density, params)
    
Creates a vector of pressures, density, and temperatures using the ideal gas law,
for a two-fluid model.  The electron and ion temperatures are assumed to be initially equilibrated.

Used in the setup of a simulation, and not meant to be user-facing.
"""
function initial_state(version::ebtelplusplus, temperature, density, params)
    (; boltzmann_correction) = version
    pressure_i = boltzmann_correction * k_B * density * temperature
    pressure_e = k_B * density * temperature
    return [pressure_e, pressure_i, density, temperature, temperature]
end



"""
"""
function event_times(events, beam_events, timespan)
    times = Float64[]
    for event in events
        push!(times, event.start, 
                     event.start + event.rise_duration,
                     event.start + event.duration - event.decay_duration,
                     event.start + event.duration
             )
    end
    for event in beam_events
        push!(times, event.start, 
                     event.start + event.rise_duration,
                     event.start + event.duration - event.decay_duration,
                     event.start + event.duration
             )
    end
    sort!(times)
    unique!(times)
    filter!(t -> timespan[1] < t < timespan[2], times)
    return times
end



function heating_envelope(event, current_time)
    
    end_time = event.start + event.duration
    if current_time < event.start || current_time >= end_time
        return 0.0
    end
            
    rise_end = event.start + event.rise_duration
    decay_start = event.start + event.duration - event.decay_duration

    if current_time < rise_end
        return (current_time - event.start) / event.rise_duration
    elseif current_time < decay_start
        return 1.0
    else
        return (end_time - current_time) / event.decay_duration
    end

end
"""
"""
function calculate_heating_rate(version::Union{ebtel1, ebtel2, ebtel3}, params, current_time)
    total_heat = params.Q0
    for event in params.events
        total_heat += event.peak * heating_envelope(event, current_time)
    end
    return total_heat
end
function calculate_heating_rate(version::ebtelplusplus, params, current_time)
    electron_heat = params.Q0 * params.partition0
    ion_heat = params.Q0 * (1 - params.partition0)
    for event in params.events
        
        envelope = heating_envelope(event, current_time)
        electron_heat += event.peak * envelope * event.partition
        ion_heat += event.peak * envelope * (1 - event.partition)
    end
    return electron_heat, ion_heat
end


"""
    calculate_beam_flux(beam_event, current_time)
    
Calculates the current beam flux (erg s⁻¹ cm⁻²) for a given electron beam heating event.
"""
function calculate_beam_flux(beam_event, current_time)
        
    end_time = beam_event.start + beam_event.duration
    if current_time > end_time || current_time < beam_event.start
        return 0.0
    end
        
    rise_end = beam_event.start + beam_event.rise_duration
    decay_start = beam_event.start + beam_event.duration - beam_event.decay_duration
    
    beam_flux = 0.0
    if current_time >= beam_event.start && current_time < rise_end
        beam_flux = (current_time - beam_event.start) * (beam_event.peak_flux / beam_event.rise_duration)
    elseif current_time >= rise_end && current_time < decay_start
        beam_flux = beam_event.peak_flux
    elseif current_time >= decay_start && current_time < end_time
        beam_flux = beam_event.peak_flux * (end_time - current_time) / beam_event.decay_duration
    end

    return beam_flux
end


"""
    calculate_velocity(u, params, time)
    
A helper function to calculate the velocity at a given time.
 (not meant to be user-facing: see the `velocity` function)
"""
function calculate_velocity(version::Union{ebtel1, ebtel2}, u, params, time)
    P, n, T = u
    c1 = calculate_c1(params.version, params, T, n)
        
    L_c, L_TR, L_star, A_TR, A_0, A_c = geometry_factors(params.geometry, params)
    
    # radiation:
    R_TR = (A_TR/A_0)*(L_c^2/L_star)*(c1 - L_TR/L_c) * n^2 * emissivity(T; rad_losses = params.rad_losses)

    # thermal conduction:
    F_0 = thermal_conduction(T, n, params)
        
    return ((1-gamma)/gamma) * (F_0 + R_TR) / P
end
function calculate_velocity(version::ebtel3, u, params, time)
    total_beam_flux = 0.0
    for event in params.beam_events
        total_beam_flux += calculate_beam_flux(event, time)
    end
    _, v0, _ = calculate_n0v0μ(u, params; beam_flux = total_beam_flux)
    return v0
end
function calculate_velocity(version::ebtelplusplus, u, params, time)
    P_e, P_i, n, T_e, T_i = u
    c1 = calculate_c1(params.version, params, T_e, T_i, n)
    
    L_c, L_TR, L_star, A_TR, A_0, A_c = geometry_factors(params.geometry, params)
    
    # radiation:
    R_TR = (A_TR/A_0)*(L_c^2/L_star)*(c1 - L_TR/L_c) * n^2 * emissivity(T_e; rad_losses = params.rad_losses)

    # thermal conduction:
    F_e = electron_thermal_conduction(T_e, n, params)
    F_i = ion_thermal_conduction(T_i, n, params)
        
    return ((1-gamma)/gamma) * (F_e + F_i + R_TR) / (P_e + P_i)

end



function calculate_apex_temperature(version::Union{ebtel1, ebtel2, ebtel3}, u, params)
    _, _, T = u
    (; c2) = version
    
    return (T/c2)
end
function calculate_apex_temperature(version::ebtelplusplus, u, params)
    _, _, _, T_e, T_i = u
    (; c2) = version
    
    return T_e/c2, T_i/c2
end


function calculate_apex_density(version::ebtel1, u, params)
    _, n, _ = u
    (; c2) = version
    
    return (n*c2)
end
function calculate_apex_density(version::Union{ebtel2, ebtel3}, u, params)
    _, n, T = u
    (; c2) = version
    
    λ = calculate_scale_height(version, T)
    
    return (n*c2*exp((-2*params.L*(1-sin(π/5)) )/(π * λ)) )
end
function calculate_apex_density(version::ebtelplusplus, u, params)
    _, _, n, T_e, T_i = u
    (; c2) = version
    
    λ = calculate_scale_height(version, T_e, T_i)
    
    return (n*c2*exp((-2*params.L*(1-sin(π/5)) )/(π * λ)) )
end


function calculate_apex_pressure(version::ebtel1, u, params)
    P, _, _ = u
    return P 
end
function calculate_apex_pressure(version::Union{ebtel2, ebtel3}, u, params)
    P, _, T = u
    λ = calculate_scale_height(version, T)
    return (P * exp((-2*params.L*(1-sin(π/5)) )/(π * λ)) )
end
function calculate_apex_pressure(version::ebtelplusplus, u, params)
    P_e, P_i, _, T_e, T_i = u
    λ = calculate_scale_height(version, T_e, T_i)
    exp_factor = exp((-2*params.L*(1-sin(π/5)) )/(π * λ))
    return P_e * exp_factor, P_i * exp_factor 
end


"""
    calculate_DEM_at_time(u, params)
"""
function calculate_DEM_at_time(version::Union{ebtel1,ebtel2,ebtel3}, u, params; T_bins=range(4, 8.5; step=0.01), new_method=true)
    if !isempty(params.beam_events)
        @warn "Transition region DEM is not reliable when non-thermal beams are included" maxlog=1
    end
    
    (; c2, c3, kappa0, boltzmann_correction) = version
    
    P, n, T = u
    c1 = calculate_c1(version, params, T, n)

    L_c, L_TR, L_star, A_TR, A_0, A_c = geometry_factors(params.geometry, params)

    if typeof(version) != ebtel1 
        # in version 2 and up, the DEM uses the TR pressure, not the coronal-average pressure
        # this redefines P -> P_TR
        P *= calculate_gravity_exp_factor(version, T, params)
    end
    
    total_coronal_DEM = 2 * L_c * n^2
    DEM_corona = zeros(Float64, length(T_bins))
    T_max = log10(T / c2)
    
    # the T_min bound is 0.74 in paper I, but it depends on c2: 
    # c2 in version 1 is 0.87, so (2*0.87-1)=0.74
    T_min = T_max + log10( (2*c2-1) )  
    T_max_TR = log10(c3 * T / c2)
    
    dlogT = step(T_bins)
    in_range = @. (T_bins >= T_min) & (T_bins <= T_max)
    dT = @. 10^T_bins * log(10) * dlogT     # bin width in K
    DEM_corona[in_range] .= total_coronal_DEM / sum(dT[in_range])
    
    # radiation:
    R_TR = (A_TR/A_0)*(L_c^2/L_star)*(c1 - L_TR/L_c) * n^2 * emissivity(T; rad_losses = params.rad_losses)

    # thermal conduction:
    F_0 = thermal_conduction(T, n, params)

    DEM_TR = zeros(Float64, length(T_bins))
    
    if new_method
        b = c2 * (F_0 + R_TR) / (c3 * T)
        for (i, T_bin) in enumerate(T_bins)
            T_bin > T_max_TR && break
            temperature = 10^T_bin
        
            a = kappa0 * temperature * sqrt(temperature)
            
            density_squared = (P/(2*boltzmann_correction*k_B*temperature))^2
                        
            c = -density_squared * emissivity(temperature; rad_losses = params.rad_losses)
            
            discriminant = b^2 - 4*a*c
            if discriminant < 0
                continue
            end
            
            dTds1 = (-b + sqrt(discriminant))/(2*a)
            dTds2 = (-b - sqrt(discriminant))/(2*a)
            dTds = max(dTds1, dTds2)
            
            if dTds <= 0
                continue
            end
            
            DEM_TR[i] = 2 * density_squared / dTds
        end
    else
        
        J_0 = (c2*(1-gamma))/(2*c3*gamma*boltzmann_correction*k_B*T)*(F_0 + R_TR)
        
        in_equilibrium = abs(F_0 + R_TR) < 1e-9 * (abs(F_0) + R_TR)
        
        for (i, T_bin) in enumerate(T_bins)
            T_bin > T_max_TR && break
            temperature = 10^T_bin
            
            Λ = emissivity(temperature; rad_losses = params.rad_losses)
            if Λ <= 0
                continue
            end
            
            # static equilibrium
            DEM_se = sqrt(kappa0/(14*sqrt(temperature)*Λ)) * P / (k_B*boltzmann_correction)

            if in_equilibrium
                DEM_TR[i] = DEM_se
            else
                # the "strong condensation" case
                DEM_con = -(2.0*gamma*boltzmann_correction*k_B*J_0)/((gamma-1)*Λ)
            
                # the "strong evaporation" case
                DEM_ev = ((gamma-1)*kappa0 * P^2)/(8*gamma*(boltzmann_correction*k_B)^3*J_0*sqrt(temperature))

                DEM_TR[i] = 2.0*(F_0*DEM_ev - (F_0*R_TR)/(F_0+R_TR)*DEM_se + R_TR*DEM_con) / (F_0 + R_TR - (F_0*R_TR)/(F_0+R_TR) )
            end
            
        end
    end
    
    return DEM_TR, DEM_corona, DEM_TR .+ DEM_corona
    
end
function calculate_DEM_at_time(version::ebtelplusplus, u, params; T_bins=range(4, 8.5; step=0.01), new_method=true)
    if !isempty(params.beam_events)
        @warn "Transition region DEM is not reliable when non-thermal beams are included" maxlog=1
    end
    
    (; c2, c3, kappa_e, kappa_i, boltzmann_correction) = version
    
    P_e, P_i, n, T_e, T_i = u
    c1 = calculate_c1(version, params, T_e, T_i, n)

    L_c, L_TR, L_star, A_TR, A_0, A_c = geometry_factors(params.geometry, params)

    P = (P_e + P_i) * calculate_gravity_exp_factor(version, T_e, T_i, params)

    total_coronal_DEM = 2 * L_c * n^2
    DEM_corona = zeros(Float64, length(T_bins))
    T_max = log10(T_e / c2)
    
    # the T_min bound is 0.74 in paper I, but it depends on c2: 
    # c2 in version 1 is 0.87, so (2*0.87-1)=0.74
    T_min = T_max + log10( (2*c2-1) )  
    T_max_TR = log10(c3 * T_e / c2)
    
    dlogT = step(T_bins)
    in_range = @. (T_bins >= T_min) & (T_bins <= T_max)
    dT = @. 10^T_bins * log(10) * dlogT     # bin width in K
    DEM_corona[in_range] .= total_coronal_DEM / sum(dT[in_range])
    
    # radiation:
    R_TR = (A_TR/A_0)*(L_c^2/L_star)*(c1 - L_TR/L_c) * n^2 * emissivity(T_e; rad_losses = params.rad_losses)

    # thermal conduction:
    F_e = electron_thermal_conduction(T_e, n, params)
    F_i = ion_thermal_conduction(T_i, n, params)

    DEM_TR = zeros(Float64, length(T_bins))

    ξ = P_e / P_i
    ψ_TR = (F_e - ξ * F_i + R_TR)/(1 + ξ)

    if new_method
        b = (1+boltzmann_correction)* c2 * (F_e + R_TR - ψ_TR) / (c3 * T_e)
        
        for (i, T_bin) in enumerate(T_bins)
            T_bin > T_max_TR && break
            temperature = 10^T_bin
        
            a = (kappa_e + kappa_i) * temperature * sqrt(temperature)
            
            density_squared = (P/((1+boltzmann_correction)*k_B*temperature))^2
                        
            c = -density_squared * emissivity(temperature; rad_losses = params.rad_losses)
            
            discriminant = b^2 - 4*a*c
            if discriminant < 0
                continue
            end
            
            dTds1 = (-b + sqrt(discriminant))/(2*a)
            dTds2 = (-b - sqrt(discriminant))/(2*a)
            dTds = max(dTds1, dTds2)
            
            if dTds <= 0
                continue
            end
            
            DEM_TR[i] = 2 * density_squared / dTds
        end
        
    else
        F_0 = F_e + F_i
        
        J_0 = c2*(1-gamma)/(c3*gamma*k_B*T_e) * (F_e + R_TR - ψ_TR)
        
        in_equilibrium = abs(F_0 + R_TR) < 1e-9 * (abs(F_0) + R_TR)
        
        for (i, T_bin) in enumerate(T_bins)
            T_bin > T_max_TR && break
            temperature = 10^T_bin
            
            Λ = emissivity(temperature; rad_losses = params.rad_losses)
            if Λ <= 0
                continue
            end
            
            # static equilibrium
            DEM_se = sqrt(2*(kappa_e + kappa_i)/(7*sqrt(temperature)*Λ)) * P / ((1 + boltzmann_correction)*k_B)
            
            if in_equilibrium
                DEM_TR[i] = DEM_se
            else
                # the "strong condensation" case
                DEM_con = -(gamma*(1 + boltzmann_correction)*k_B*J_0) / ((gamma-1)*Λ)
                
                # the "strong evaporation" case
                DEM_ev = (gamma-1)*(kappa_e + kappa_i)*P^2 / (gamma*((1 + boltzmann_correction)*k_B)^3*J_0*sqrt(temperature))
                
                DEM_TR[i] = 2.0*(F_0*DEM_ev - (F_0*R_TR)/(F_0+R_TR)*DEM_se + R_TR*DEM_con) / (F_0 + R_TR - (F_0*R_TR)/(F_0+R_TR) )
            end
            
        end

    end

    return DEM_TR, DEM_corona, DEM_TR .+ DEM_corona
end



function calculate_DEM(results; T_bins=range(4, 8.5; step=0.01), timespan=nothing, new_method=true)
    
    # allow custom timespan for DEM calculation, but default to range in params
    if isnothing(timespan)
        timespan = results.params.timespan
    end
    
    total_DEM = zeros(Float64, length(T_bins))
    DEM_corona = zeros(Float64, length(T_bins))
    DEM_TR = zeros(Float64, length(T_bins))
    
    index = findall(t -> timespan[1] <= t <= timespan[2], results.time)
    n_steps = length(index)
    n_steps > 0 ||
        throw(ArgumentError("Need at least one time to calculate the DEM"))
        
    for i in index
        if typeof(results.params.version) == ebtelplusplus
            u = (results.electron_pressure[i], results.ion_pressure[i], results.electron_density[i], results.electron_temperature[i], results.ion_temperature[i])
        else
            u = (results.pressure[i], results.density[i], results.temperature[i])
        end

        TR, corona, TR_plus_corona = calculate_DEM_at_time(results.params.version, u, results.params; T_bins=T_bins, new_method=new_method)
        DEM_TR .+= TR
        DEM_corona .+= corona
        total_DEM .+= TR_plus_corona
    end
    
    DEM_TR ./= n_steps
    DEM_corona ./= n_steps
    total_DEM ./= n_steps
    
    nan_zeros(v) = replace(v, 0.0 => NaN)
    
    DEM_TR = nan_zeros(DEM_TR)
    DEM_corona = nan_zeros(DEM_corona)
    total_DEM = nan_zeros(total_DEM)
    
    return differential_emission_measure(DEM_TR, DEM_corona, total_DEM, collect(T_bins))
    
end


"""
    create_results_structure(version::Union{ebtel1, ebtel2, ebtel3}, solution, params, dt)
    
Creates a structure with simulation results to return to the user at a specified 
time step, rather than using the raw time steps of the ODE solver, though the raw
solution is also bundled with this structure.

Not meant to be a user-facing function.
"""
function create_results_structure(version::Union{ebtel1, ebtel2, ebtel3}, solution, params, dt)

    # create the time range from user-specified dt
    t = range(params.timespan[1], params.timespan[2]; step=dt)
    time = collect(t)
    
    # interpolate the solution to the exact times
    states = solution(t)
    
    P = states[1,:]
    n = states[2,:]
    T = states[3,:]
    v = [calculate_velocity(version, u, params, time[i]) for (i, u) in enumerate(states.u)]
    n_a = [calculate_apex_density(version, u, params) for u in states.u]
    T_a = [calculate_apex_temperature(version, u, params) for u in states.u]
    P_a = [calculate_apex_pressure(version, u, params) for u in states.u]
    
    return single_fluid_simulation_results(
        density = n, 
        temperature = T, 
        pressure = P, 
        velocity = v, 
        apex_density = n_a, 
        apex_temperature = T_a, 
        apex_pressure = P_a, 
        time = time, 
        solution = solution, 
        params = params, 
        dt = dt,
    )
end

function create_results_structure(version::ebtelplusplus, solution, params, dt)

    (; boltzmann_correction) = params.version
    
    # create the time range from user-specified dt
    t = range(params.timespan[1], params.timespan[2]; step=dt)
    time = collect(t)
    
    # interpolate the solution to the exact times
    states = solution(t)
    
    P_e = states[1,:]
    P_i = states[2,:]
    n_e = states[3,:]
    n_i = n_e * boltzmann_correction
    T_e = states[4,:]
    T_i = states[5,:]
    v = [calculate_velocity(version, u, params, time[i]) for (i, u) in enumerate(states.u)]
    n_a = [calculate_apex_density(version, u, params) for u in states.u]
    T_apex = [calculate_apex_temperature(version, u, params) for u in states.u]
    T_a_e = first.(T_apex)
    T_a_i = last.(T_apex)
    P_apex = [calculate_apex_pressure(version, u, params) for u in states.u]
    P_a_e = first.(T_apex)
    P_a_i = last.(T_apex)

    return two_fluid_simulation_results(
        electron_density = n_e, 
        ion_density = n_i, 
        electron_temperature = T_e, 
        ion_temperature = T_i,
        electron_pressure = P_e,
        ion_pressure = P_i,
        velocity = v, 
        apex_density = n_a, 
        apex_electron_temperature = T_a_e, 
        apex_ion_temperature = T_a_i, 
        apex_electron_pressure = P_a_e, 
        apex_ion_pressure = P_a_i, 
        time = time, 
        solution = solution, 
        params = params, 
        dt = dt,
    )
end



