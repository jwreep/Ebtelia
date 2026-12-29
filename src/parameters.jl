Base.@kwdef struct heating_event
    peak::Float64             # peak heating rate [erg/s/cm^3]
    start::Float64            # start of heating event [s]
    duration::Float64         # duration of heating event [s]
    rise_duration::Float64    # duration of rising phase [s]
    decay_duration::Float64   # duration of decay phase [s]
    partition::Float64 = 1.0  # fraction of electron and ion heating - only used by two-fluid versions
                                  # 1.0 -> electron-only heating
                                  # 0.0 -> ion-only heating
    
    # An inner constructor to make sure the event is valid:
    function heating_event(peak, start, duration, rise_duration, decay_duration, partition=1.0, )
        duration > 0 || 
            throw(ArgumentError("A heating event's total duration must be positive"))
        peak >=0 || 
            throw(ArgumentError("The peak heating rate must be >= 0"))
        (rise_duration >= 0 && decay_duration >= 0) ||
            throw(ArgumentError("The rise and decay durations cannot be negative"))
        rise_duration + decay_duration <= duration || 
            throw(ArgumentError("The rise and decay durations cannot exceed the total heating duration"))
        (partition >= 0.0 && partition <= 1.0) ||
            throw(ArgumentError("The heating partition must be between 0 and 1 inclusive."))
        return new(peak, start, duration, rise_duration, decay_duration, partition, )
    end
end


Base.@kwdef struct beam_event
    mean_energy::Float64 = 50.0   # the mean energy of the beam electrons [keV]
    peak_flux::Float64            # the peak of the beam's energy flux [erg/s/cm^2]
    start::Float64                # start of beam event [s]
    duration::Float64             # duration of beam event [s]
    rise_duration::Float64        # duration of rising phase [s]
    decay_duration::Float64       # duration of decay phase [s]

    # Inner constructor to validate the event:
    function beam_event(mean_energy, peak_flux, start, duration, rise_duration, decay_duration)
        mean_energy > 0 ||
            throw(ArgumentError("The mean energy of the accelerated electrons must be positive"))
        duration > 0 || 
            throw(ArgumentError("A beam event's total duration must be positive"))
        peak_flux >=0 || 
            throw(ArgumentError("The peak energy flux must be >= 0"))
        (rise_duration >= 0 && decay_duration >= 0) ||
            throw(ArgumentError("The rise and decay durations cannot be negative"))
        rise_duration + decay_duration <= duration || 
            throw(ArgumentError("The rise and decay durations cannot exceed the total beam duration"))
        return new(mean_energy, peak_flux, start, duration, rise_duration, decay_duration)
    end
end


Base.@kwdef struct loss_table
    coeff::Vector{Float64} = K08_coeff     # the power law coefficients used by the radiative loss calculation
    power::Vector{Float64} = K08_power     # the power law indices used by the radiative loss calculation
    bounds::Vector{Float64} = K08_bounds   # the temperature bounds in the power law fits
end

const loss_table_list = Dict(
    :K08 => loss_table(K08_coeff, K08_power, K08_bounds),
    :RTV => loss_table(RTV_coeff, RTV_power, RTV_bounds),
    :simple => loss_table(simple_coeff, simple_power, simple_bounds),
)
Base.convert(::Type{loss_table}, name::Symbol) = loss_table_list[name]
const simple = loss_table_list[:simple]

struct differential_emission_measure
    DEM_TR::Vector{Float64}
    DEM_corona::Vector{Float64}
    DEM_total::Vector{Float64}
    T_bins::Vector{Float64}
end



abstract type ebtel_version end

Base.@kwdef struct ebtel1 <: ebtel_version
    c1::Float64 = E1_c1               # the ratio of radiative losses in the corona to those in the TR
    c2::Float64 = E1_c2               # the ratio of average temperature to apex temperature
    c3::Float64 = E1_c3               # the ratio of coronal base temperature to apex temperature
    kappa0::Float64 = E1_kappa0       # the Spitzer-Harm thermal conduction coefficient
    beta::Float64 = E1_beta           # thermal flux limiting coefficient
    A_He::Float64 = E1_A_He           # Helium abundance
    boltzmann_correction::Float64 = 0.5*(1 + (1+A_He)/(1+2*A_He))
end

Base.@kwdef struct ebtel2 <: ebtel_version
    c1::Float64 = E2_c1               # the ratio of radiative losses in the corona to those in the TR
    c2::Float64 = E2_c2               # the ratio of average temperature to apex temperature
    c3::Float64 = E2_c3               # the ratio of coronal base temperature to apex temperature
    kappa0::Float64 = E2_kappa0       # the Spitzer-Harm thermal conduction coefficient
    beta::Float64 = E2_beta           # thermal flux limiting coefficient
    A_He::Float64 = E2_A_He           # Helium abundance
    constant_c1::Bool = false         # whether to use a constant c1
    boltzmann_correction::Float64 = 0.5*(1 + (1+A_He)/(1+2*A_He))
end

Base.@kwdef struct ebtel3 <: ebtel_version
    c1::Float64 = E3_c1               # the ratio of radiative losses in the corona to those in the TR
    c2::Float64 = E3_c2               # the ratio of average temperature to apex temperature
    c3::Float64 = E3_c3               # the ratio of coronal base temperature to apex temperature
    kappa0::Float64 = E3_kappa0       # the Spitzer-Harm thermal conduction coefficient
    beta::Float64 = E3_beta           # thermal flux limiting coefficient
    A_He::Float64 = E3_A_He           # Helium abundance
    constant_c1::Bool = false         # whether to use a constant c1
    boltzmann_correction::Float64 = 0.5*(1 + (1+A_He)/(1+2*A_He))
end

Base.@kwdef struct ebtelplusplus <: ebtel_version
    c1::Float64 = Epp_c1               # the ratio of radiative losses in the corona to those in the TR
    c2::Float64 = Epp_c2               # the ratio of average temperature to apex temperature
    c3::Float64 = Epp_c3               # the ratio of coronal base temperature to apex temperature
    kappa0::Float64 = Epp_kappa0       # the Spitzer-Harm thermal conduction coefficient (single fluid)
    kappa_e::Float64 = Epp_kappa_e     # the Spitzer-Harm electron thermal conduction coefficient
    kappa_i::Float64 = Epp_kappa_i     # the Spitzer-Harm ion thermal conduction coefficient
    beta::Float64 = Epp_beta           # thermal flux limiting coefficient
    A_He::Float64 = Epp_A_He           # Helium abundance
    constant_c1::Bool = false          # whether to use a constant c1
    boltzmann_correction::Float64 = (1+A_He)/(1+2*A_He)
end


const ebtel_version_list = Dict(
    :ebtel1 => ebtel1(),                                           # EBTEL-1
    :ebtel2 => ebtel2(),                                           # EBTEL-2 using variable c1
    :ebtel2_constant => ebtel2(constant_c1 = true),                # EBTEL-2 using constant c1
    :ebtel3 => ebtel3(),                                           # EBTEL-3 using variable c1
    :ebtel3_constant => ebtel3(constant_c1 = true),                # EBTEL-3 using constant c1
    :ebtelplusplus => ebtelplusplus(),                             # ebtel++ using variable c1
    :ebtelplusplus_constant => ebtelplusplus(constant_c1 = true),  # ebtel++ using constant c1
)
function Base.convert(::Type{ebtel_version}, name::Symbol)
    haskey(ebtel_version_list, name) ||
        throw(ArgumentError("Unknown EBTEL version :$name, choose from $(collect(keys(ebtel_version_list)))"))
    return ebtel_version_list[name]
end



abstract type loop_geometry end
struct uniform_area <: loop_geometry end
struct expanding_area <: loop_geometry end
function geometry_factors(::uniform_area, params)
    return params.L, 0.0, params.L, 1.0, 1.0, 1.0
end
function geometry_factors(::expanding_area, params)
    L_c = (1 - params.TR_fraction) * params.L
    L_TR = params.TR_fraction * params.L
    L_star = L_c + L_TR * (params.area[1] / params.area[3])
    return L_c, L_TR, L_star, params.area[1], params.area[2], params.area[3]
end

# For now, default everything to uniform area, but this will change later!
default_geometry(::ebtel_version) = uniform_area()   
# default_geometry(::ebtelia) = expanding_area()
default_geometry(s::Symbol) = default_geometry(convert(ebtel_version, s))

const geometry_list = Dict(
    :uniform => uniform_area(),
    :expanding => expanding_area(),
)

function Base.convert(::Type{loop_geometry}, name::Symbol)
    haskey(geometry_list, name) ||
        throw(ArgumentError("Unknown geometry :$name, choose from $(collect(keys(geometry_list)))"))
    return geometry_list[name]
end


Base.@kwdef struct Params
    L::Float64 = 5e9                                      # Loop HALF-length [cm]
    Q0::Float64 = 1e-5                                    # Loop-averaged background heating rate [erg/s/cm^3]
    partition0::Float64 = 1.0                             # partition of background heating between electrons and ions
                                                             # only used in two-fluid calculations
    events::Vector{heating_event} = heating_event[]       # no heating events by default, append to this vector
    rad_losses::loss_table = loss_table()                 # radiative loss rate, default to power law fits in Klimchuk et al 2008
    timespan::Tuple{Float64, Float64} = (0.0, 1e3)        # the time range to solve [s]
    beam_events::Vector{beam_event} = beam_event[]        # No beam heating events by default, append to this vector
    conduction::Symbol = :saturated                       # What method of thermal conduction to use in calculations
    version::ebtel_version = ebtel1()                     # What version of EBTEL to use
    initial_state::Union{Nothing, Tuple{Float64, Float64}} = nothing   # initial (T0, n0), or nothing to compute it
    TR_fraction::Float64 = 0.15                           # The fraction of the TR to total loop length, used by expanding area
    area::Tuple{Float64, Float64, Float64} = (1,1,1)       # The cross-sectional area (TR, 0 c)
    geometry::loop_geometry = default_geometry(version)   # whether to use expanding or uniform area

    function Params(L, Q0, partition0, events, rad_losses, timespan, beam_events, conduction, version, initial_state, TR_fraction, area, geometry, )
        L > 0 || 
            throw(ArgumentError("The loop length must be positive"))
        Q0 >= 0 ||
            throw(ArgumentError("The background heating rate cannot be negative"))
        (partition0 >= 0 && partition0 <= 1.0) ||
            throw(ArgumentError("The background heating partition must be between 0 and 1 inclusive"))
        timespan[1] < timespan[2] ||
            throw(ArgumentError("The timespan must go forward in time!"))
        conduction in (:classical, :saturated,) ||
            throw(ArgumentError("The conduction calculation must be either :saturated or :classical"))
        area[1] > 0 && area[2] > 0 && area[3] > 0 ||
            throw(ArgumentError("The cross-sectional areas must be greater than 0"))
        return new(L, Q0, partition0, events, rad_losses, timespan, beam_events, conduction, version, initial_state, TR_fraction, area, geometry, )
    end
end

function Base.show(io::IO, ::MIME"text/plain", p::Params)
    println(io, "The simulation parameters:")
    println(io, "  version:     ", nameof(typeof(p.version)))
    println(io, "  Loop length: ", p.L/1e8, " Mm")
    # TODO Fill this out
end
function Base.show(io::IO, p::Params)
    println(io, "Params(version=", nameof(typeof(p.version)), ", L=", p.L, ", ", length(p.events), " events)")
end

Base.@kwdef struct single_fluid_simulation_results
    density::Vector{Float64}
    temperature::Vector{Float64}
    pressure::Vector{Float64}
    velocity::Vector{Float64}
    apex_density::Vector{Float64}
    apex_temperature::Vector{Float64}
    apex_pressure::Vector{Float64}
    time::Vector{Float64}
    solution                # the raw solution to the ODE
    params::Params          # the params configuration used to solve
    dt::Float64
end
Base.@kwdef struct two_fluid_simulation_results
    electron_density::Vector{Float64}
    ion_density::Vector{Float64}
    electron_temperature::Vector{Float64}
    ion_temperature::Vector{Float64}
    electron_pressure::Vector{Float64}
    ion_pressure::Vector{Float64}
    velocity::Vector{Float64}
    apex_density::Vector{Float64}
    apex_electron_temperature::Vector{Float64}
    apex_ion_temperature::Vector{Float64}
    apex_electron_pressure::Vector{Float64}
    apex_ion_pressure::Vector{Float64}
    time::Vector{Float64}
    solution                # the raw solution to the ODE
    params::Params          # the params configuration used to solve
    dt::Float64
end

