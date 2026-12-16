# rainfall.jl

# rainfall functions

# within this script: rainfall series and rainfall at
# rainfall series defines all of our rainfall regimes at once with distinct names
# rainfall at returns the rain (mm/day) at the day of interest

using Random, Statistics, Distributions

function rainfall_series(days::Int; regime::Symbol = :seasonal,
                         drought_factor::Float64 = 0.75,
                         wet_factor::Float64 = 1.25,
                         max_limit::Float64 = 3.0,
                         rng::AbstractRNG=MersenneTwister(1))
    out = zeros(days)

    for t in 1:days
        # Base seasonal cosine curve (amplitude 0.17)
        base_amp = 0.17
        base = 1.0 + base_amp * cos((2π / 365.0) * t - 0.5)
        
        # Daily smooth variation multiplier (keeps values from looking completely flat)
        daily_noise = rand(rng, Normal(1.0, 0.03))

        if regime == :constant
            out[t] = 1.0

        elseif regime == :seasonal
            out[t] = base * daily_noise
            
        elseif regime == :drought
            out[t] = base * drought_factor * daily_noise
            
        elseif regime == :wetter
            out[t] = base * wet_factor * daily_noise
            
        elseif regime == :s_lite
            # Lite seasonality: Moderate amplitude amplification (1.5x wider swings)
            amp_lite = base_amp * 1.5
            base_lite = 1.0 + amp_lite * cos((2π / 365.0) * t - 0.5)
            out[t] = base_lite * daily_noise
            
        elseif regime == :s_heavy
            # Heavy seasonality: Strong amplitude amplification (2.5x wider swings)
            amp_heavy = base_amp * 2.5
            base_heavy = 1.0 + amp_heavy * cos((2π / 365.0) * t - 0.5)
            out[t] = base_heavy * daily_noise
        end
    end

    # strict physical cap to keep it safely inside Rietkirk bounds [0, 3]
    clamp!(out, 0.0, max_limit)

    # re-normalize to preserve the intended annual mean for that regime
    target_mean = (regime == :drought) ? drought_factor :
                  (regime == :wetter) ? wet_factor : 1.0
                  
    if mean(out) > 0.0
        out .*= target_mean / mean(out)
    end
    
    return out
end

function rainfall_at(rain::AbstractVector, t::Real)
    day = mod(floor(Int, t), length(rain)) + 1
    return rain[day]
end