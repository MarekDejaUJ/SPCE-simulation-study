using Distributions, Random, Statistics

const REGIMES = ("R0", "R1", "R1low", "S1up", "S1down")

pareto_scale(alpha; m_star=1.5) = m_star * 2.0^(-1 / alpha)

function sample_without_replacement(rng::AbstractRNG, x::AbstractVector, k::Integer)
    v = collect(x); n = length(v)
    k <= n || throw(ArgumentError("k=$k > n=$n"))
    @inbounds for i in 1:k
        j = i + floor(Int, rand(rng) * (n - i + 1))
        v[i], v[j] = v[j], v[i]
    end
    return v[1:k]
end

function tiedrank(x)
    p = sortperm(x); r = similar(x, Float64); n = length(x)
    i = 1
    while i <= n
        j = i
        while j < n && x[p[j+1]] == x[p[i]]; j += 1; end
        avg = (i + j) / 2
        for k in i:j; r[p[k]] = avg; end
        i = j + 1
    end
    r
end

"""
    generate_panel(rng, alpha, N; mu_dist="pareto", rho=0.6, sigma_u=0.4, m_star=1.5,
                   T=10, trend_sd=0.0)

Untreated outcomes of `N` units over `T` periods. Unit levels are Pareto with shape `alpha`
and median `m_star` (or lognormal), the log multiplier is a stationary AR(1), and counts are
Poisson, drawn by inverse distribution function from stored uniforms. Draw order: levels,
AR(1) shocks, unit trends, count uniforms, effect heterogeneity.
"""
function generate_panel(rng::AbstractRNG, alpha::Real, N::Integer; mu_dist::String="pareto",
                        rho::Real=0.6, sigma_u::Real=0.4, m_star::Real=1.5, T::Integer=10,
                        trend_sd::Real=0.0)
    (N >= 4 && T >= 5 && abs(rho) < 1 && sigma_u >= 0 && m_star > 0 && trend_sd >= 0) ||
        throw(ArgumentError("invalid parameters"))
    mu = if mu_dist == "pareto"
        (isfinite(alpha) && alpha > 0) || throw(ArgumentError("alpha"))
        pareto_scale(alpha; m_star=m_star) ./ (rand(rng, N) .^ (1 / alpha))
    elseif mu_dist == "lognormal"
        exp.(log(m_star) .+ 0.5 .* randn(rng, N))
    else
        throw(ArgumentError("unknown mu_dist $mu_dist"))
    end
    u = Matrix{Float64}(undef, N, T)
    u[:, 1] = sigma_u .* randn(rng, N)
    sfac = sqrt(1 - rho^2)
    for t in 2:T
        u[:, t] = rho .* u[:, t-1] .+ sfac .* (sigma_u .* randn(rng, N))
    end
    gam = trend_sd > 0 ? trend_sd .* randn(rng, N) : zeros(N)
    tc = (T + 1) / 2
    lam = [mu[i] * (1 + 0.05 * (t - 1)) * exp(u[i, t] - sigma_u^2 / 2) * exp(gam[i] * (t - tc))
           for i in 1:N, t in 1:T]
    U = rand(rng, N, T)
    xi = randn(rng, N)
    counts0 = [Int(quantile(Poisson(lam[i, t]), U[i, t])) for i in 1:N, t in 1:T]
    return (mu=mu, u=u, gam=gam, lam=lam, U=U, xi=xi, counts0=counts0,
            Y0=log1p.(Float64.(counts0)), alpha=alpha, mu_dist=mu_dist, sigma_u=sigma_u,
            N=N, T=T)
end

"""
    assign(rng, panel, n1, regime; beta=NaN, lead=6)

Treatment labels of exactly `n1` units. `R0`: simple random sample. `R1` and `R1low`:
Gumbel-top-k on `±beta * log(mu)`. `S1up` and `S1down`: Gumbel-top-k on
`±beta * u[:, lead] / sigma_u`.
"""
function assign(rng::AbstractRNG, panel, n1::Integer, regime::AbstractString;
                beta::Real=NaN, lead::Integer=6)
    N = panel.N
    (1 <= n1 < N) || throw(ArgumentError("n1"))
    Z = falses(N)
    if regime == "R0"
        Z[sample_without_replacement(rng, collect(1:N), n1)] .= true
        return Z
    end
    isfinite(beta) || throw(ArgumentError("regime $regime needs a finite beta"))
    score = if regime == "R1"
        beta .* log.(panel.mu)
    elseif regime == "R1low"
        -beta .* log.(panel.mu)
    elseif regime == "S1up"
        beta .* panel.u[:, lead] ./ panel.sigma_u
    elseif regime == "S1down"
        -beta .* panel.u[:, lead] ./ panel.sigma_u
    else
        throw(ArgumentError("unknown regime $regime"))
    end
    gumbel = -log.(-log.(rand(rng, N)))
    Z[partialsortperm(score .+ gumbel, 1:n1; rev=true)] .= true
    return Z
end

"""
    apply_effect(panel, Z, delta; kind=:log_additive, post=7:10, het_sd=0.0) -> (Y, truth)

Observed outcomes with an effect on the treated units in `post`: `:log_additive` adds
`delta + het_sd * xi_i` to log(1 + count); `:count_multiplicative` multiplies the Poisson rate
by its exponential and redraws the count from the same uniform. `truth` is the realised
average effect on the treated.
"""
function apply_effect(panel, Z::AbstractVector{Bool}, delta::Real;
                      kind::Symbol=:log_additive, post=7:10, het_sd::Real=0.0)
    Y = copy(panel.Y0)
    tr = findall(Z)
    dl = delta .+ het_sd .* panel.xi
    if delta == 0 && het_sd == 0
        return Y, 0.0
    end
    for i in tr, t in post
        if kind == :log_additive
            Y[i, t] += dl[i]
        elseif kind == :count_multiplicative
            c1 = quantile(Poisson(panel.lam[i, t] * exp(dl[i])), panel.U[i, t])
            Y[i, t] = log1p(Float64(c1))
        else
            throw(ArgumentError("unknown effect kind $kind"))
        end
    end
    truth = isempty(tr) ? NaN : mean(Y[i, t] - panel.Y0[i, t] for i in tr, t in post)
    return Y, truth
end

function realised_effect(panel, Y, units::AbstractVector{<:Integer}, post)
    isempty(units) && return NaN
    return mean(Y[i, t] - panel.Y0[i, t] for i in units, t in post)
end

"""
    generate_groups(rng, alpha, sizes; m_stars) -> (panel, groups)

Untreated panel of subgroups stacked in order; subgroup `g` has `sizes[g]` units and median
level `m_stars[g]`, each drawn by `generate_panel` from `rng` in turn.
"""
function generate_groups(rng::AbstractRNG, alpha::Real, sizes::AbstractVector{<:Integer};
                         m_stars::AbstractVector{<:Real}=fill(1.5, length(sizes)), kw...)
    length(m_stars) == length(sizes) || throw(DimensionMismatch("m_stars"))
    parts = [generate_panel(rng, alpha, sizes[g]; m_star=m_stars[g], kw...) for g in eachindex(sizes)]
    groups = reduce(vcat, [fill(g, sizes[g]) for g in eachindex(sizes)])
    cat(f) = reduce(vcat, [getfield(q, f) for q in parts])
    panel = (mu=cat(:mu), u=cat(:u), gam=cat(:gam), lam=cat(:lam), U=cat(:U), xi=cat(:xi),
             counts0=cat(:counts0), Y0=cat(:Y0), alpha=alpha, mu_dist=parts[1].mu_dist,
             sigma_u=parts[1].sigma_u, N=sum(sizes), T=parts[1].T, parts=parts)
    return panel, groups
end

function assign_groups(rng::AbstractRNG, panel, groups::AbstractVector{<:Integer},
                       n1s::AbstractVector{<:Integer}, regime::AbstractString;
                       beta::Real=NaN, lead::Integer=6)
    Z = falses(panel.N)
    for g in eachindex(n1s)
        idx = findall(==(g), groups)
        Z[idx] = assign(rng, panel.parts[g], n1s[g], regime; beta=beta, lead=lead)
    end
    return Z
end

function apply_effect_groups(panel, Z::AbstractVector{Bool}, groups::AbstractVector{<:Integer},
                             deltas::AbstractVector{<:Real}; post=7:10)
    Y = copy(panel.Y0)
    for i in findall(Z), t in post
        Y[i, t] += deltas[groups[i]]
    end
    truth = [begin
                 u = [i for i in findall(Z) if groups[i] == g]
                 isempty(u) ? NaN : mean(Y[i, t] - panel.Y0[i, t] for i in u, t in post)
             end for g in eachindex(deltas)]
    return Y, truth
end
