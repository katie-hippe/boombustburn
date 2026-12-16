# wildfire_v3.jl

# wildfire spread.... final version.... for now

# general workflow: 
# receive time series (i guess we'll do every ten days bc that's what i already have) 
# calculate grid-wide moisture proxy and fire risk 
# then pick cell proportional to fire risk
# then let the fire spread! 
# run this 100 times?
# return a few things: so far it's mean burned, median + IQR, % change of spreading beyond just one cell
# this time, i'll need a time series of this over the year 

# which days? 
# during the eigth year: 2555 (2550) to 2920 (good)
# using the run_simulation results
# okay plan made let's goooooo


using Statistics
using Random

# fire parameters and helpers!
# these numbers are mostly meaningless but slightly influenced by some previous analysis
Base.@kwdef struct FireParamsV3
    P_half::Float64 = 15.0       # effective-fuel half-saturation scale
    W_half::Float64 = 5.0        # soil-water wetness scale
    O_half::Float64 = 1.0        # surface-water wetness scale
    rain_half::Float64 = 1.0     # daily rainfall wetness scale
    dead_weight::Float64 = 2.0   # dead biomass weight in effective fuel
    p_spread::Float64 = 0.55     # maximum cardinal-neighbor spread probability
    eta::Float64 = 0.90          # fraction of live and dead fuel consumed per burned cell
    # Retained for compatibility with the earlier FireParams definition.
    # The instantaneous snapshot model below does not use these three fields.
    tau_dry::Float64 = 5.0
    tau_wet::Float64 = 1.5
    ignition_rate::Float64 = 0.005
end

const DEFAULT_FIRE_V3 = FireParamsV3()

# quick validate function: this makes sure that the fire params are all good and useful
function _validate_fire_params(params::FireParamsV3)
    for (name, value) in (("P_half", params.P_half), ("W_half", params.W_half),
                          ("O_half", params.O_half), ("rain_half", params.rain_half))
        isfinite(value) && value > 0.0 ||
            throw(ArgumentError("$name must be finite and greater than zero"))
    end
    isfinite(params.dead_weight) && params.dead_weight >= 0.0 ||
        throw(ArgumentError("dead_weight must be finite and nonnegative"))
    isfinite(params.p_spread) && 0.0 <= params.p_spread <= 1.0 ||
        throw(ArgumentError("p_spread must be between 0 and 1"))
    isfinite(params.eta) && 0.0 <= params.eta <= 1.0 ||
        throw(ArgumentError("eta must be between 0 and 1"))
    return nothing
end

# saturation function: quick to return the 0-1 saturation value from current data
@inline function _sat(x::Real, half::Real)::Float64
    half > 0 || throw(ArgumentError("half-saturation value must be positive"))
    x_pos = max(Float64(x), 0.0)
    return x_pos / (x_pos + Float64(half))
end

# calibrate parameters based on the existing simulation results 
# actually calculate the median values for X_half
function calibrate_fire_params(sim_results;
                               ref_regime::Symbol=:constant,
                               day_range=(2550, 2920),
                               min_veg_P::Real=1.0,
                               base_params::FireParamsV3=DEFAULT_FIRE_V3)
    _validate_fire_params(base_params)
    haskey(sim_results, ref_regime) ||
        throw(ArgumentError("Reference regime $(ref_regime) not found in sim_results"))

    res = sim_results[ref_regime]
    required = (:days_list, :P_3D, :W_3D, :O_3D, :D_3D)
    all(k -> hasproperty(res, k), required) ||
        throw(ArgumentError("Reference entry must contain days_list, P_3D, W_3D, O_3D, and D_3D"))
    lo, hi = day_range
    lo <= hi || throw(ArgumentError("day_range lower bound must not exceed upper bound"))
    length(res.days_list) == size(res.P_3D, 3) ||
        throw(DimensionMismatch("days_list length must match the snapshot dimension"))
    size(res.P_3D) == size(res.W_3D) == size(res.O_3D) == size(res.D_3D) ||
        throw(DimensionMismatch("P_3D, W_3D, O_3D, and D_3D must have matching dimensions"))

    idx = findall(d -> lo <= d <= hi, res.days_list)
    isempty(idx) && throw(ArgumentError("No snapshots in day_range $(day_range)"))

    P_sub = @view res.P_3D[:, :, idx]
    W_sub = @view res.W_3D[:, :, idx]
    O_sub = @view res.O_3D[:, :, idx]
    D_sub = @view res.D_3D[:, :, idx]
    veg_mask = P_sub .> min_veg_P # only calculate for vegetation above 1.0 g/m2
    n_veg = count(veg_mask)
    n_veg > 0 || throw(ArgumentError("No vegetated cell-snapshots above min_veg_P=$(min_veg_P) in $(ref_regime)"))

    # E: this is a combo of live and dead biomass, dead multiplied by dead weight
    effective_fuel = max.(P_sub, 0.0) .+ base_params.dead_weight .* max.(D_sub, 0.0)
    P_half_cal = max(Float64(median(effective_fuel[veg_mask])), eps(Float64))
    veg_W = W_sub[veg_mask]
    veg_O = O_sub[veg_mask]
    med_W = median(veg_W)
    med_O = median(veg_O)
    W_half_cal = isfinite(med_W) && med_W > eps(Float64) ? Float64(med_W) : base_params.W_half
    O_half_cal = isfinite(med_O) && med_O > eps(Float64) ? Float64(med_O) : base_params.O_half

    # recalculate the parameters
    params_cal = FireParamsV3(
        P_half=P_half_cal,
        W_half=W_half_cal,
        O_half=O_half_cal,
        rain_half=base_params.rain_half,
        dead_weight=base_params.dead_weight,
        p_spread=base_params.p_spread,
        eta=base_params.eta,
        tau_dry=base_params.tau_dry,
        tau_wet=base_params.tau_wet,
        ignition_rate=base_params.ignition_rate,
    )
    return (params=params_cal,
            P_half=P_half_cal,
            W_half=W_half_cal,
            O_half=O_half_cal,
            ref_regime=ref_regime,
            day_range=day_range,
            n_veg_samples=n_veg,
            dead_weight=base_params.dead_weight)
end

# moisture proxy! calculate over the entire grid
function moisture_proxy_grid(W::AbstractMatrix, O::AbstractMatrix, R;
                             params::FireParamsV3=DEFAULT_FIRE_V3)
    # make sure params are okay
    _validate_fire_params(params)
    size(W) == size(O) || throw(DimensionMismatch("W and O must have matching dimensions"))
    R_is_mat = R isa AbstractMatrix
    R_is_mat && size(R) != size(W) &&
        throw(DimensionMismatch("R matrix must match W and O dimensions"))

    # for each cell, make the calculation
    F = Matrix{Float64}(undef, size(W))
    @inbounds for j in axes(F, 2), i in axes(F, 1)
        r_ij = R_is_mat ? R[i, j] : R
        soil_wet = _sat(W[i, j], params.W_half)
        surf_wet = _sat(O[i, j], params.O_half)
        rain_wet = _sat(r_ij, params.rain_half)
        # take the even third of all our saturation values, and make sure within 0/1
        F[i, j] = clamp((soil_wet + surf_wet + rain_wet) / 3.0, 0.0, 1.0)
    end
    return F
end

# fire risk grid: usiing the moisture proxy grid, calculate the fire risk
function fire_risk_grid(P::AbstractMatrix, W::AbstractMatrix, O::AbstractMatrix,
                        D::AbstractMatrix, R;
                        params::FireParamsV3=DEFAULT_FIRE_V3,
                        F::Union{Nothing, AbstractMatrix}=nothing)
    _validate_fire_params(params)
    size(P) == size(W) == size(O) == size(D) ||
        throw(DimensionMismatch("P, W, O, and D must have matching dimensions"))
    F_grid = F === nothing ? moisture_proxy_grid(W, O, R; params=params) : Float64.(F)
    size(F_grid) == size(P) || throw(DimensionMismatch("F must match P dimensions"))

    risk = Matrix{Float64}(undef, size(P))
    @inbounds for j in axes(P, 2), i in axes(P, 1)
        p_pos = max(Float64(P[i, j]), 0.0)
        d_pos = max(Float64(D[i, j]), 0.0)
        eff_fuel = p_pos + params.dead_weight * d_pos
        fuel_term = _sat(eff_fuel, params.P_half)
        # dryness is the 1-moisture
        dryness = 1.0 - clamp(F_grid[i, j], 0.0, 1.0)
        # risk is product (this is vetween 0,1 by construction)
        risk[i, j] = fuel_term * dryness
    end
    return (risk, F_grid)
end

# ignition selection
# sample a cell with probability proportional to positive fire risk; return `nothing` if all risks are nonpositive
# the naming is not great... this selects a cell proportional to risk, NOT the highest risk cell
function select_cell_by_risk(risk::AbstractMatrix{<:Real};
                           rng::AbstractRNG=Random.default_rng())
    total_risk = 0.0
    last_positive = nothing

    # first check that the risks are valid
    @inbounds for j in axes(risk, 2), i in axes(risk, 1)
        r = Float64(risk[i, j])
        isfinite(r) || throw(ArgumentError("risk values must be finite"))
        if r > 0.0
            total_risk += r
            last_positive = (i, j)
        end
    end
    total_risk > 0.0 || return nothing

    # randomly draw
    draw = rand(rng) * total_risk
    cumulative = 0.0
    @inbounds for j in axes(risk, 2), i in axes(risk, 1)
        r = Float64(risk[i, j])
        if r > 0.0
            cumulative += r
            draw < cumulative && return (i, j)
        end
    end

    # protect against floating-point accumulation rounding at the upper endpoint.
    return last_positive
end

# define the distances and locations for the 8 neighbor cells
const FIRE_NEIGHBORS_V3 = (
    (-1, 0, 1.0), (1, 0, 1.0), (0, -1, 1.0), (0, 1, 1.0),
    (-1, -1, inv(sqrt(2.0))), (-1, 1, inv(sqrt(2.0))),
    (1, -1, inv(sqrt(2.0))), (1, 1, inv(sqrt(2.0)))
)

# run one 8-connected, non-wrapping spread event, returning the number of burned cells
function spread_fire!(P::AbstractMatrix, D::AbstractMatrix,
                      fuel_moisture::AbstractMatrix,
                      i0::Int, j0::Int;
                      params::FireParamsV3=DEFAULT_FIRE_V3,
                      rng::AbstractRNG=Random.default_rng())
    _validate_fire_params(params)
    size(P) == size(D) == size(fuel_moisture) ||
        throw(DimensionMismatch("P, D, and fuel_moisture must have matching dimensions"))
    checkbounds(P, i0, j0)
    nx, ny = size(P)
    burned = falses(nx, ny)
    queue = Vector{Tuple{Int,Int}}(undef, nx * ny)
    head, tail = 1, 1
    queue[tail] = (i0, j0)
    burned[i0, j0] = true
    burn_count = 0

    # run through all of the fire neighbors
    while head <= tail
        ci, cj = queue[head]
        head += 1
        burn_count += 1
        burn_keep = 1.0 - params.eta
        P[ci, cj] *= burn_keep
        D[ci, cj] *= burn_keep

        for (di, dj, distance_weight) in FIRE_NEIGHBORS_V3
            ni, nj = ci + di, cj + dj
            if 1 <= ni <= nx && 1 <= nj <= ny && !burned[ni, nj]
                # recalculate the fire risk terms for safety
                p_pos = max(Float64(P[ni, nj]), 0.0)
                d_pos = max(Float64(D[ni, nj]), 0.0)
                eff_fuel = p_pos + params.dead_weight * d_pos
                fuel_term = _sat(eff_fuel, params.P_half)
                dryness = 1.0 - clamp(Float64(fuel_moisture[ni, nj]), 0.0, 1.0)
                risk = fuel_term * dryness
                # calculate final probabilty of spreading
                prob_spread = clamp(params.p_spread * distance_weight * risk, 0.0, 1.0)
                if rand(rng) < prob_spread
                    burned[ni, nj] = true
                    tail += 1
                    queue[tail] = (ni, nj)
                end
            end
        end
    end
    return burn_count
end

# final big monte carlo run function
function run_year8_spread_timeseries(sim_entry;
                                     day_range=(2550, 2920),
                                     n_trials::Int=100,
                                     params::FireParamsV3=DEFAULT_FIRE_V3,
                                     seed::Int=508)
    _validate_fire_params(params)
    n_trials > 0 || throw(ArgumentError("n_trials must be positive"))
    required = (:days_list, :P_3D, :W_3D, :O_3D, :D_3D, :rain)
    all(k -> hasproperty(sim_entry, k), required) ||
        throw(ArgumentError("sim_entry must contain days_list, P_3D, W_3D, O_3D, D_3D, and rain"))
    lo, hi = day_range
    lo <= hi || throw(ArgumentError("day_range lower bound must not exceed upper bound"))
    days_list = sim_entry.days_list
    size(sim_entry.P_3D, 3) == length(days_list) ||
        throw(DimensionMismatch("days_list length must match the snapshot dimension"))
    size(sim_entry.P_3D) == size(sim_entry.W_3D) == size(sim_entry.O_3D) == size(sim_entry.D_3D) ||
        throw(DimensionMismatch("P_3D, W_3D, O_3D, and D_3D must have matching dimensions"))
    isempty(sim_entry.rain) && throw(ArgumentError("rain must not be empty"))

    snap_indices = findall(d -> lo <= d <= hi, days_list)
    isempty(snap_indices) && throw(ArgumentError("No snapshots in day_range $(day_range)"))
    rng = MersenneTwister(seed)
    n_rain = length(sim_entry.rain)

    out_days = Int[]
    mean_burned = Float64[]
    median_burned = Float64[]
    q25_burned = Float64[]
    q75_burned = Float64[]
    iqr_burned = Float64[]
    pct_spread_gt1 = Float64[]

    # for each day in our simulation....
    for k in snap_indices
        day = days_list[k]
        P_snap = @view sim_entry.P_3D[:, :, k]
        W_snap = @view sim_entry.W_3D[:, :, k]
        O_snap = @view sim_entry.O_3D[:, :, k]
        D_snap = @view sim_entry.D_3D[:, :, k]
        # matches rainfall_at(rain, day - 1), which is how run_simulation
        # samples rain for the last model step ending at this integer snapshot day.
        rain_idx = mod(day - 1, n_rain) + 1
        rain_today = sim_entry.rain[rain_idx]

        # calculate risk and moisture grid
        risk_grid, F_grid = fire_risk_grid(P_snap, W_snap, O_snap, D_snap, rain_today;
                                           params=params)
        
        burns = zeros(Float64, n_trials)
        # for each trial....
        for t in 1:n_trials
            # pick a cell 
            ign = select_cell_by_risk(risk_grid; rng=rng)
            if ign !== nothing
                i0, j0 = ign
                P_work = copy(P_snap)
                D_work = copy(D_snap)
                # calculate number of burns!
                # spread fire repeats on all unburned cells until the fire stops spreading
                burns[t] = spread_fire!(P_work, D_work, F_grid, i0, j0;
                                        params=params, rng=rng)
            end
        end

        # keep track of things like quantiles, mean, median, anything from all our trials
        q25, q75 = quantile(burns, (0.25, 0.75))
        push!(out_days, day)
        push!(mean_burned, mean(burns))
        push!(median_burned, median(burns))
        push!(q25_burned, q25)
        push!(q75_burned, q75)
        push!(iqr_burned, q75 - q25)
        push!(pct_spread_gt1, 100.0 * count(>(1.0), burns) / n_trials)
    end

    return (days=out_days,
            mean_burned=mean_burned,
            median_burned=median_burned,
            q25_burned=q25_burned,
            q75_burned=q75_burned,
            iqr_burned=iqr_burned,
            pct_spread_gt1=pct_spread_gt1)
end
