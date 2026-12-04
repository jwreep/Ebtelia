"""
    derived(g, solution, parameters)

A function for zipping up solutions for derived quantities like velocity or DEM
"""
function derived(g, solution, parameters)
    [g(u, parameters) for u in solution.u]
end


"""
    initial_state(temperature, density)
    
Creates a vector of [pressure, density, temperature] using the ideal gas law. 

Used in the setup of a simulation, and not meant to be user-facing.
"""
function initial_state(temperature, density)
    pressure = 2 * k_B * density * temperature
    return [pressure, density, temperature]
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


"""
"""
function calculate_heating_rate(params, current_time)
    total_heat = params.Q0
    for event in params.events
        
        end_time = event.start + event.duration
        if current_time > end_time
            continue
        end
        
        rise_end = event.start + event.rise_duration
        decay_start = event.start + event.duration - event.decay_duration
        
        if current_time >= event.start && current_time < rise_end
            total_heat += (current_time - event.start) * (event.peak / event.rise_duration)
        elseif current_time >= rise_end && current_time < decay_start
            total_heat += event.peak
        elseif current_time >= decay_start && current_time < end_time
            total_heat += event.peak * (end_time - current_time) / event.decay_duration
        end
    end
    return total_heat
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
    calculate_velocity(u, params)
    
A helper function to calculate the velocity at a given time.
 (not meant to be user-facing: see the `velocity` function)
"""
function calculate_velocity(u, params)
    
    P, n, T = u
    
    # radiation:
    R_TR = c1 * n^2 * emissivity(T; rad_losses = params.rad_losses)

    # thermal conduction:
    F_0 = thermal_conduction(T, n, params)
    
    return -2 * (F_0 + R_TR) / (5 * P)
end

"""
    calculate_DEM(u, params)
"""
function calculate_DEM(u, params; T_bins=range(4, 8.5; step=0.01))
    if !isempty(params.beam_events)
        @warn "Transition region DEM is not reliable when non-thermal beams are included" maxlog=1
    end
    
    P, n, T = u
    
    total_coronal_DEM = 2 * params.L * n^2
    DEM_corona = zeros(Float64, length(T_bins))
    T_max = log10(T / c2)
    T_min = T_max + log10(0.74)
    
    dlogT = step(T_bins)
    in_range = @. (T_bins >= T_min) & (T_bins <= T_max)
    dT = @. 10^T_bins * log(10) * dlogT     # bin width in K
    DEM_corona[in_range] .= total_coronal_DEM / sum(dT[in_range])
    
    # radiation:
    R_TR = c1 * n^2 * emissivity(T; rad_losses = params.rad_losses)

    # thermal conduction:
    F_0 = thermal_conduction(T, n, params)

    DEM_TR = zeros(Float64, length(T_bins))
    b = c2 * (F_0 + R_TR) / (c3 * T)
    for (i, T_bin) in enumerate(T_bins)
        T_bin > T_max && break
        
        temperature = 10^T_bin
    
        a = kappa0 * temperature * sqrt(temperature)
        
        density_squared = (P/(2*k_B*temperature))^2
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
        
        DEM_TR[i] = density_squared / dTds
    end
    
    return differential_emission_measure(DEM_TR, DEM_corona, DEM_TR .+ DEM_corona, collect(T_bins))
    
end


"""
    create_results_structure(solution, params, dt)
    
Creates a structure with simulation results to return to the user at a specified 
time step, rather than using the raw time steps of the ODE solver, though the raw
solution is also bundled with this structure.

Not meant to be a user-facing function.
"""
function create_results_structure(solution, params, dt)

    # create the time range from user-specified dt
    t = range(params.timespan[1], params.timespan[2]; step=dt)
    
    # interpolate the solution to the exact times
    states = solution(t)
    
    P = states[1,:]
    n = states[2,:]
    T = states[3,:]
    v = [calculate_velocity(u, params) for u in states.u]
    
    return simulation_results(n, T, P, v, collect(t), solution, params)
end