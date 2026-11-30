Base.@kwdef struct heating_event
    peak::Float64             # peak heating rate [erg/s/cm^3]
    start::Float64            # start of heating event [s]
    duration::Float64         # duration of heating event [s]
    rise_duration::Float64    # duration of rising phase [s]
    decay_duration::Float64   # duration of decay phase [s]
    
    # An inner constructor to make sure the event is valid:
    function heating_event(peak, start, duration, rise_duration, decay_duration)
        duration > 0 || 
            throw(ArgumentError("A heating event's total duration must be positive"))
        peak >=0 || 
            throw(ArgumentError("The peak heating rate must be >= 0"))
        rise_duration + decay_duration <= duration || 
            throw(ArgumentError("The rise and decay durations cannot exceed the total heating duration"))
        (rise_duration >= 0 && decay_duration >= 0) ||
            throw(ArgumentError("The rise and decay durations cannot be negative"))
        return new(peak, start, duration, rise_duration, decay_duration)
    end
end

Base.@kwdef struct Params
    L::Float64 = 5e9                                  # Loop HALF-length [cm]
    Q0::Float64 = 1e-5                                # Loop-averaged background heating rate [erg/s/cm^3]
    events::Vector{heating_event} = heating_event[]   # no heating events by default, append to this vector
    
    function Params(L, Q0, events)
        L > 0 || 
            throw(ArgumentError("The loop length must be positive"))
        Q0 >= 0 ||
            throw(ArgumentError("The background heating rate cannot be negative"))
        return new(L, Q0, events)
    end
end

