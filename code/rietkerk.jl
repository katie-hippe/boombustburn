# rietkerk.jl

# hydrology models
# this is the implementation of the rietkirk plant/ soil water / surface water model

using Random, Statistics, Distributions, Plots

# constants and parameters, mostly lifted from rietkerk et al 2002
const NX, NY = 200, 200
const DX = 2.0
const DT = 0.005               # about 7 minutes
const DAYS = 3000.0            # about 8 years
#const R = 1.25
const c, gmax, k1, d = 10.0, 0.05, 5.0, 0.25
const Dp, Dw, Do = 0.1, 0.1, 100.0
const a, k2, W0, rw = 0.2, 5.0, 0.2, 0.2
const rain_init = 1.0 # initialize using constant rainfall for consistency
#const litter_fraction = 0.5 # what percentage of the plant mortality enters the dead-fuel pool
#const decay_rate = 0.001 # decay rate (in days) of existing dead biomass

# better way to test different dead fuel parameters
# these defaults come from the dead fuel sensitivity testing 
Base.@kwdef struct DeadFuelParams
    litter_fraction::Float64 = 0.1
    decay_rate::Float64 = 0.025  # day^-1
end

# define the baseline as what we've already gathered from the dead fuel testing
const DEFAULT_DEAD_FUEL = DeadFuelParams()

# intialize model
function initial_state(rng)
    P = zeros(NX, NY)
    W = fill(rain_init / rw, NX, NY)
    O = fill(rain_init / (a * W0), NX, NY)
    D = zeros(NX, NY)
    # include strong plant peaks to make sure we don't fall into complete desolation
    for _ in 1:round(Int, 0.01 * NX * NY)
        P[rand(rng, 1:NX), rand(rng, 1:NY)] = 100.0
    end
    # contiguous inocula make establishment less sensitive to grid size
    for _ in 1:6
        cx, cy = rand(rng, 6:NX-5), rand(rng, 6:NY-5)
        for i in cx-4:cx+4, j in cy-4:cy+4
            if (i-cx)^2 + (j-cy)^2 <= 16
                P[i, j] = 100.0
            end
        end
    end
    return P, W, O, D
end

# step function: how to change from one time step to another
function step!(Pnew, Wnew, Onew, Dnew, P, W, O, D, R;
               deadparams::DeadFuelParams=DEFAULT_DEAD_FUEL)
    invdx2 = 1 / DX^2
    # reflecting (zero-flux) boundaries
    @inbounds for j in 1:NY, i in 1:NX
        im = i == 1 ? i : i-1
        ip = i == NX ? i : i+1
        jm = j == 1 ? j : j-1
        jp = j == NY ? j : j+1
        p, w, o = P[i,j], W[i,j], O[i,j]
        lp = (P[im,j] + P[ip,j] + P[i,jm] + P[i,jp] - 4p) * invdx2
        lw = (W[im,j] + W[ip,j] + W[i,jm] + W[i,jp] - 4w) * invdx2
        lo = (O[im,j] + O[ip,j] + O[i,jm] + O[i,jp] - 4o) * invdx2
        infiltration = a * (p + k2 * W0) / (p + k2) * o
        uptake = gmax * w / (w + k1) * p
        Pnew[i,j] = max(0.0, p + DT * (c * uptake - d * p + Dp * lp))
        Wnew[i,j] = max(0.0, w + DT * (infiltration - uptake - rw * w + Dw * lw))
        Onew[i,j] = max(0.0, o + DT * (R - infiltration + Do * lo))
        # new piece: dead biomass, which is a function of litter and decay rate
        Dnew[i,j] = max(0.0, D[i,j] + DT * (
                deadparams.litter_fraction * d * p -
                deadparams.decay_rate * D[i,j]
            ))
    end
    return nothing
end

# simple run function: just repeats the steps over a given number of days 
# this was just used for some testing purposes
function run(rain, days)
     rng = MersenneTwister(508)
     P, W, O, D = initial_state(rng)
     Pnew, Wnew, Onew, Dnew = similar(P), similar(W), similar(O), similar(D)
     steps = round(Int, days / DT)
     report_every = round(Int, 100 / DT)
     for t in 1:steps
         step!(Pnew, Wnew, Onew, Dnew, P, W, O, D, rainfall_at(rain, (t-1) * DT))
         P, Pnew = Pnew, P
         W, Wnew = Wnew, W
         O, Onew = Onew, O
         D, Dnew = Dnew, D
     end
     return P, W, O, D
end

using Random, Statistics

# more complicated run function: this takes snapshots every 10 days and saved them all 
# in a high-dimensional matrix
function run_simulation(rain;
                        days::Real=DAYS,
                        interval_days::Real=10.0,
                        seed::Int=508,
                        deadparams::DeadFuelParams=DEFAULT_DEAD_FUEL)
    rng = MersenneTwister(seed)
    P, W, O, D = initial_state(rng)
    Pnew, Wnew, Onew, Dnew = similar(P), similar(W), similar(O), similar(D)
    steps = round(Int, days / DT) # figure out step count from number of days
    report_steps = max(1, round(Int, interval_days / DT))

    # establish vectors to hold data in 
    snapshots_P = Vector{Matrix{Float64}}()
    snapshots_W = Vector{Matrix{Float64}}()
    snapshots_O = Vector{Matrix{Float64}}()
    snapshots_D = Vector{Matrix{Float64}}()
    recorded_days = Int[]

    # loop across entire time period
    for t in 1:steps
        R = rainfall_at(rain, (t - 1) * DT)
        step!(Pnew, Wnew, Onew, Dnew, P, W, O, D, R; deadparams=deadparams)
        P, Pnew = Pnew, P
        W, Wnew = Wnew, W
        O, Onew = Onew, O
        D, Dnew = Dnew, D

        # if we're in a snapshot day, record it!
        if t % report_steps == 0
            day = round(Int, t * DT)
            push!(snapshots_P, copy(P))
            push!(snapshots_W, copy(W))
            push!(snapshots_O, copy(O))
            push!(snapshots_D, copy(D))
            push!(recorded_days, day)
        end
    end

    # make into a proper 3D matrix
    P_3D = cat(snapshots_P..., dims=3)
    W_3D = cat(snapshots_W..., dims=3)
    O_3D = cat(snapshots_O..., dims=3)
    D_3D = cat(snapshots_D..., dims=3)

    return P_3D, W_3D, O_3D, D_3D, recorded_days
end



# dead fuel sensitivity function! 
# this produces a time series of litter fractions over time, across some given litter fraction candidates 
# since decomp time is linked to the litter fraction, only one variable to manipulate
function dead_to_live_timeseries(rain::AbstractVector, days::Int;
                                 litter_fractions=[0.1, 0.5, 1.0],
                                 seed::Int=508)
    days > 0 || throw(ArgumentError("days must be positive"))
    !isempty(rain) || throw(ArgumentError("rain must not be empty"))
    all(f -> 0.0 <= f <= 1.0, litter_fractions) ||
        throw(ArgumentError("litter_fractions must be between 0 and 1"))

    steps_per_day = round(Int, 1 / DT)
    isapprox(steps_per_day * DT, 1.0; atol=1e-10) ||
        throw(ArgumentError("DT must divide one day evenly"))

    series_by_litter = Dict{Float64, Vector{@NamedTuple{day::Int, dead_to_live::Float64, P_mean::Float64, D_mean::Float64}}}()

    # for each litter fraction....
    for f in litter_fractions
        decay_rate = f > 0.0 ? f * d : 0.0
        dfp = DeadFuelParams(litter_fraction=f, decay_rate=decay_rate)

        rng = MersenneTwister(seed)
        P, W, O, D = initial_state(rng)
        Pnew, Wnew, Onew, Dnew = similar(P), similar(W), similar(O), similar(D)

        daily_series = Vector{@NamedTuple{day::Int, dead_to_live::Float64, P_mean::Float64, D_mean::Float64}}(undef, days)

        # run the model over the days...
        for day in 1:days
            for sub in 1:steps_per_day
                sim_time = ((day - 1) * steps_per_day + (sub - 1)) * DT
                R = rainfall_at(rain, sim_time)
                step!(Pnew, Wnew, Onew, Dnew, P, W, O, D, R; deadparams=dfp)

                # keep track of each variable...
                P, Pnew = Pnew, P
                W, Wnew = Wnew, W
                O, Onew = Onew, O
                D, Dnew = Dnew, D
            end

            # get the overall ratio
            p_mean = mean(P)
            d_mean = mean(D)
            ratio = p_mean > 0.0 ? d_mean / p_mean : 0.0
            daily_series[day] = (day=day, dead_to_live=ratio, P_mean=p_mean, D_mean=d_mean)
        end

        # make into a time series, attached to each litter fraction
        series_by_litter[f] = daily_series
    end

    return series_by_litter
end

# save animations function 
function save_field_gif(X::AbstractArray{<:Real, 3}, days_list::AbstractVector, regime;
                        var_name::Union{Symbol, AbstractString}="X",
                        out_dir::AbstractString="../figures",
                        color=:Greens,
                        clim_indices=200:300,
                        fps::Int=5)
    mkpath(out_dir)

    valid_idx = intersect(clim_indices, axes(X, 3))
    clim_slice = isempty(valid_idx) ? axes(X, 3) : valid_idx

    # specify bounds ahead of time so they stay static
    min_val = minimum(@view X[:, :, clim_slice])
    max_val = maximum(@view X[:, :, clim_slice])
    if min_val == max_val
        max_val = min_val + eps(Float64)
    end

    # use structure we already made to save an animation, piece by piece
    # this will make it easier to me to put animations in like presentations or whatever
    anim = @animate for i in axes(X, 3)
        current_day = days_list[i]
        heatmap(
            X[:, :, i];
            aspect_ratio = :equal,
            color = color,
            clims = (min_val, max_val),
            title = "$(var_name) ($(regime)) — Day $current_day",
            xlabel = "X coordinate",
            ylabel = "Y coordinate"
        )
    end

    # saving each is mutable
    out_path = joinpath(out_dir, "$(var_name)_$(regime).gif")
    return gif(anim, out_path; fps = fps)
end

# plot the time series of D,P over time 
# this returns a specific plot I wanted for the presentation
function plot_regime_timeseries(
    data::Dict{Symbol, <:NamedTuple},
    regime::Symbol;
    day_range=(10, 3000),
    dt::Int=10,
    plot_size=(1200, 200),
)
    nt = data[regime]
    n_steps = size(nt.P_3D, 3)
    days = collect(dt:dt:(dt * n_steps))

    # Mean over spatial dimensions (1 and 2) -> vector of length n_steps
    p_mean = vec(mean(nt.P_3D, dims=(1, 2)))
    d_mean = vec(mean(nt.D_3D, dims=(1, 2)))

    lo, hi = day_range
    mask = (days .>= lo) .& (days .<= hi)

    days_sub = days[mask]
    p_sub = p_mean[mask]
    d_sub = d_mean[mask]

    plt = plot(
        days_sub,
        p_sub;
        label="Live (P)",
        xlabel="Simulation Day",
        ylabel = "Mean Biomass (g/m²)",
        title="Regime: $(regime)",
        lw=2,
        size=plot_size,
        left_margin=8Plots.mm,
        bottom_margin=8Plots.mm,
        top_margin=5Plots.mm,
    )
    plot!(
        plt,
        days_sub,
        d_sub;
        label="Dead (D)",
        color=:red,
        linestyle=:dash,
        lw=2,
    )

    return days_sub, p_sub, d_sub, plt
end

# plot D:P ratio over time, using the results that we establish in rietkerk_animations.ipynb
# plot each regime over time, with an optional start day as the burn-in period looks pretty weird
function plot_dp_ratio(sim_results;
                       start_day::Real=1000,
                       regime_order=[:constant, :seasonal, :drought, :wetter, :s_lite, :s_heavy])
    max_day = maximum(
        maximum(sim_results[reg].days_list)
        for reg in regime_order if haskey(sim_results, reg)
    )

    plt_dp = plot(
        xlabel = "Simulation Day",
        ylabel = "Dead : Live Biomass Ratio (∑D / ∑P)",
        title = "Domain-Wide D/P Ratio Over Time (Day $(start_day)+)",
        xlims = (start_day, max_day),
        legend = :best,
        legend_columns = 3,
        lw = 1.8
    )

    for reg in regime_order
        haskey(sim_results, reg) || continue
        res = sim_results[reg]

        idx = findall(>=(start_day), res.days_list)
        isempty(idx) && continue

        sum_P = vec(sum(@view(res.P_3D[:, :, idx]); dims=(1, 2)))
        sum_D = vec(sum(@view(res.D_3D[:, :, idx]); dims=(1, 2)))
        dp_ratio = ifelse.(sum_P .> 1e-8, sum_D ./ sum_P, NaN)

        plot!(plt_dp, res.days_list[idx], dp_ratio; label = string(reg))
    end
    
    hline!(plt_dp, [1.0]; linestyle = :dash, color = :black, label = "y = 1.0")

    return plt_dp
end