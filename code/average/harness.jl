using SyntheticPermutationTests, Random, Statistics, Printf, Dates
const SPT = SyntheticPermutationTests
include(joinpath(@__DIR__, "..", "dgp.jl"))

const SEED_PREFIX = "SPCEv4.0"
const SEED_TOKEN = "5c9a0b66abb343ed"
const DELTA_GRID = [round(d; digits=1) for d in -1.0:0.1:1.0]
const CURVE_COLS = [Symbol(@sprintf("pe_%+.1f", d)) for d in DELTA_GRID]
const BLOCKS = ("main", "large", "pool", "strength", "stress")

"""
    study_config(; B=9999)

Settings of the procedure in protocol 4.0: six pre-intervention periods, three held-out
periods in the differenced comparison, no level strata, all units analysed, 9,999 random
relabellings, and the iteration limit 200 of the weight solver used in the registered runs.
"""
study_config(; B::Int=9999) = SPCEConfig(T_pre=6, B=B, leads=3, nbins=1, q_support=1.0, maxit=200,
                                         tau_grid=[d == 0 ? 0.0 : -d for d in DELTA_GRID])

rep_prefix() = SEED_PREFIX * "|stream=" * SEED_TOKEN

const BETA_R1 = Dict(1.2 => 0.57083129883, 1.5 => 0.72418212891, 2.0 => 0.97595214844,
                     2.5 => 1.1791992188, 3.0 => 1.4433288574, 3.5 => 1.667175293)

Base.@kwdef struct Cell
    id::String
    alpha::Float64
    n1::Int
    n0::Int
    mu_dist::String = "pareto"
    trend_sd::Float64 = 0.0
    effect::Symbol = :log_additive
    het_sd::Float64 = 0.0
    regimes::Vector{String} = ["R0"]
    deltas::Vector{Float64} = [0.0]
    K::Int = 1000
    auc::Float64 = 0.65
end

cell_id(a, n1, n0; tag="") = @sprintf("a%.1f_n%d_d%d%s", a, n1, n0, tag)

"""
    grid(name)

Cells of block `name` (`main`, `large`, `pool`, `strength`, `stress`) of protocol 4.0, or
`smoke` (three small cells of 16 replications for a first run).
"""
function grid(name::AbstractString)
    regs = collect(REGIMES)
    if name == "main"
        return [Cell(id=cell_id(a, n1, 3n1; tag="_main"), alpha=a, n1=n1, n0=3n1, regimes=regs, K=5000)
                for a in (1.5, 2.0, 3.0) for n1 in (10, 20, 30, 40, 50, 100)]
    elseif name == "large"
        return [Cell(id=cell_id(2.0, 200, 600; tag="_large"), alpha=2.0, n1=200, n0=600,
                     regimes=regs, K=2000)]
    elseif name == "pool"
        return [Cell(id=cell_id(2.0, n1, 10n1; tag="_pool"), alpha=2.0, n1=n1, n0=10n1,
                     regimes=regs, K=5000) for n1 in (10, 20, 30)]
    elseif name == "strength"
        return [Cell(id=cell_id(2.0, n1, 3n1; tag="_auc75"), alpha=2.0, n1=n1, n0=3n1, auc=0.75,
                     regimes=regs, K=5000) for n1 in (10, 30, 50)]
    elseif name == "stress"
        sel = ["R0", "R1", "R1low"]; dl = [-0.6, -0.3, 0.0, 0.3, 0.6]
        cells = Cell[]
        for n1 in (10, 30, 50)
            push!(cells, Cell(id=cell_id(2.0, n1, 3n1; tag="_count"), alpha=2.0, n1=n1, n0=3n1,
                              effect=:count_multiplicative, regimes=sel, deltas=dl, K=5000))
            push!(cells, Cell(id=cell_id(2.0, n1, 3n1; tag="_het"), alpha=2.0, n1=n1, n0=3n1,
                              het_sd=0.3, regimes=sel, deltas=dl, K=5000))
            push!(cells, Cell(id=cell_id(2.0, n1, 3n1; tag="_trend"), alpha=2.0, n1=n1, n0=3n1,
                              trend_sd=0.05, regimes=sel, deltas=dl, K=5000))
            push!(cells, Cell(id=cell_id(2.0, n1, 3n1; tag="_lognormal"), alpha=2.0, n1=n1,
                              n0=3n1, mu_dist="lognormal", regimes=sel, deltas=dl, K=5000))
        end
        return cells
    elseif name == "smoke"
        return [Cell(id=cell_id(2.0, 10, 30; tag="_smoke"), alpha=2.0, n1=10, n0=30, regimes=regs, K=16),
                Cell(id=cell_id(2.0, 30, 90; tag="_smoke"), alpha=2.0, n1=30, n0=90, auc=0.75, regimes=regs, K=16),
                Cell(id=cell_id(2.0, 10, 30; tag="_smokecount"), alpha=2.0, n1=10, n0=30,
                     effect=:count_multiplicative, regimes=["R0", "R1"], deltas=[-0.3, 0.0, 0.3], K=16)]
    end
    throw(ArgumentError("unknown block $name"))
end

function _auc(x::AbstractVector{<:Real}, D::AbstractVector{Bool})
    r = tiedrank(Float64.(x)); n1 = count(D); n0 = length(D) - n1
    return (sum(r[D]) - n1 * (n1 + 1) / 2) / (n1 * n0)
end

"""
    calibrate_beta_shock(; target=0.65, prevalence=0.25, N=100_000)

Selection coefficient of the regimes `S1up` and `S1down`: the AUC of the standardised shock
between treated and untreated units equals `target` at the given prevalence.
"""
function calibrate_beta_shock(; target=0.65, prevalence=0.25, N=100_000)
    z = randn(Xoshiro(SPT.seed64(SEED_PREFIX * "|calib=shock|z")), N)
    gum = -log.(-log.(rand(Xoshiro(SPT.seed64(SEED_PREFIX * "|calib=shock|g")), N)))
    k = round(Int, prevalence * N)
    auc(β) = begin
        D = falses(N); D[partialsortperm(β .* z .+ gum, 1:k; rev=true)] .= true
        _auc(z, D)
    end
    lo, hi = 0.0, 5.0
    for _ in 1:40
        mid = (lo + hi) / 2
        auc(mid) < target ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

"""
    calibrate_beta_level(alpha; target, prevalence=0.25, N=100_000)

Selection coefficient of the regimes `R1` and `R1low` at a selection strength other than
0.65: the AUC of the log level between treated and untreated units equals `target`.
"""
function calibrate_beta_level(alpha::Real; target::Real, prevalence=0.25, N=100_000)
    tagc = @sprintf("|calib=level|alpha=%.1f", alpha)
    x = -log.(rand(Xoshiro(SPT.seed64(SEED_PREFIX * tagc * "|x")), N)) ./ alpha
    gum = -log.(-log.(rand(Xoshiro(SPT.seed64(SEED_PREFIX * tagc * "|g")), N)))
    k = round(Int, prevalence * N)
    auc(β) = begin
        D = falses(N); D[partialsortperm(β .* x .+ gum, 1:k; rev=true)] .= true
        _auc(x, D)
    end
    lo, hi = 0.0, 20.0
    for _ in 1:40
        mid = (lo + hi) / 2
        auc(mid) < target ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

const _BETA_CACHE = Dict{Tuple{String,Float64,Float64},Float64}()
const _BETA_LOCK = ReentrantLock()

function _beta_cached(kind::String, alpha::Float64, auc::Float64)
    lock(_BETA_LOCK) do
        get!(_BETA_CACHE, (kind, alpha, auc)) do
            kind == "shock" ? calibrate_beta_shock(target=auc) : calibrate_beta_level(alpha; target=auc)
        end
    end
end

beta_shock(auc::Float64=0.65) = _beta_cached("shock", 0.0, auc)

function beta_for(cell::Cell, regime::String)
    regime == "R0" && return NaN
    if regime in ("R1", "R1low")
        a = cell.mu_dist == "lognormal" ? 2.0 : cell.alpha
        if cell.auc == 0.65
            haskey(BETA_R1, a) || throw(ArgumentError("no calibration for alpha $a"))
            return BETA_R1[a]
        end
        return _beta_cached("level", a, cell.auc)
    end
    return beta_shock(cell.auc)
end

const COLUMNS = [:cell, :rep, :regime, :delta, :effect, :het_sd, :method, :route,
    :evaluable, :failure, :n1, :n1U, :n0U, :nstrata, :retention, :truth, :truth_U,
    :estimate, :p, :reject, :p_plain, :reject_plain, :ci_lo, :ci_hi, :ci_bounded, :covered,
    :ci_width, :ci_plain_lo, :ci_plain_hi, :covered_plain, :p_global, :p_fals,
    :p_fals_plain, :gamma_star, :lambda, :n_failed, :max_kkt, :seconds, CURVE_COLS...]

function _row(; curve=nothing, kw...)
    d = Dict{Symbol,Any}(kw)
    if curve !== nothing
        length(curve) == length(CURVE_COLS) || throw(DimensionMismatch("curve"))
        for (c, v) in zip(CURVE_COLS, curve)
            d[c] = v
        end
    end
    return [get(d, c, missing) for c in COLUMNS]
end

_fmt(x::Missing) = "NA"
_fmt(x::AbstractFloat) = isnan(x) ? "NA" : isinf(x) ? (x > 0 ? "Inf" : "-Inf") : repr(x)
_fmt(x::Bool) = x ? "true" : "false"
_fmt(x::Symbol) = String(x)
_fmt(x) = replace(string(x), "," => ";")

_covered(lo, hi, t) = (isfinite(t) && !isnan(lo) && !isnan(hi)) ? (lo <= t <= hi) : missing

function _route_row(cell, rep, regime, δ, rt, truth, panel, Y, Z, res, fals, seconds)
    tU = rt.evaluable ? realised_effect(panel, Y, findall(rt.inU .& Z), 7:10) : NaN
    alpha = 0.05
    return _row(cell=cell.id, rep=rep, regime=regime, delta=δ, effect=cell.effect,
        het_sd=cell.het_sd, method="spce2", route=rt.comparison, evaluable=rt.evaluable,
        failure=rt.failure, n1=cell.n1, n1U=rt.n1U, n0U=rt.n0U, nstrata=rt.nstrata,
        retention=rt.n1U / cell.n1, truth=truth, truth_U=tU, estimate=rt.estimate,
        p=rt.p, reject=rt.evaluable && rt.p <= alpha, p_plain=rt.p_plain,
        reject_plain=rt.evaluable && rt.p_plain <= alpha, ci_lo=rt.ci_lo, ci_hi=rt.ci_hi,
        ci_bounded=rt.ci_bounded, covered=_covered(rt.ci_lo, rt.ci_hi, tU),
        ci_width=rt.ci_hi - rt.ci_lo, ci_plain_lo=rt.ci_plain_lo, ci_plain_hi=rt.ci_plain_hi,
        covered_plain=_covered(rt.ci_plain_lo, rt.ci_plain_hi, tU), p_global=rt.p_global,
        p_fals=fals.p, p_fals_plain=fals.p_plain, gamma_star=rt.gamma_star, lambda=rt.lambda,
        n_failed=res.n_failed, max_kkt=res.max_kkt, seconds=seconds, curve=rt.p_tau)
end

function _fail_rows(cell, rep, regime, δ, msg; n_failed=missing, max_kkt=missing, seconds=missing)
    return [_row(cell=cell.id, rep=rep, regime=regime, delta=δ, effect=cell.effect,
                 het_sd=cell.het_sd, method="spce2", route=r, evaluable=false, failure=msg,
                 n1=cell.n1, reject=false, reject_plain=false, n_failed=n_failed,
                 max_kkt=max_kkt, seconds=seconds) for r in ("M", "D", "robust")]
end

function _rows(cell, rep, regime, δ, prep, prep_msg, tshare, panel, Y, Z, truth, aseed)
    prep === nothing && return _fail_rows(cell, rep, regime, δ, prep_msg)
    prep.n_failed > 0 && return _fail_rows(cell, rep, regime, δ, "solver_certificate";
                                           n_failed=prep.n_failed, max_kkt=prep.max_kkt,
                                           seconds=tshare)
    t1 = time()
    try
        res = spce_test(prep, spce_scores(prep, Y), Z; seed=aseed)
        sec = tshare + (time() - t1)
        rb = res.combined
        both = res.M.evaluable && res.D.evaluable
        tU = both ? realised_effect(panel, Y, findall((res.M.inU .| res.D.inU) .& Z), 7:10) : NaN
        return [
            _route_row(cell, rep, regime, δ, res.M, truth, panel, Y, Z, res, res.fals_M, sec),
            _route_row(cell, rep, regime, δ, res.D, truth, panel, Y, Z, res, res.fals_D, sec),
            _row(cell=cell.id, rep=rep, regime=regime, delta=δ,
                effect=cell.effect, het_sd=cell.het_sd, method="spce2", route="robust",
                evaluable=both, failure=both ? "" : "route_not_evaluable", n1=cell.n1,
                truth=truth, truth_U=tU, p=rb.p, reject=both && rb.p <= 0.05,
                p_plain=rb.p_plain, reject_plain=both && rb.p_plain <= 0.05,
                ci_lo=rb.ci_lo, ci_hi=rb.ci_hi, ci_bounded=rb.ci_bounded,
                covered=_covered(rb.ci_lo, rb.ci_hi, tU), ci_width=rb.ci_hi - rb.ci_lo,
                p_fals=max(res.fals_M.p, res.fals_D.p),
                p_fals_plain=max(res.fals_M.p_plain, res.fals_D.p_plain),
                gamma_star=rb.gamma_star, n_failed=res.n_failed, max_kkt=res.max_kkt,
                seconds=sec, curve=rb.p_tau)]
    catch e
        e isa InterruptException && rethrow()
        return _fail_rows(cell, rep, regime, δ, "test_error:" * string(typeof(e)))
    end
end

"""
    run_rep(cell, rep; cfg) -> Vector{Vector{Any}}

All rows of one replication: the matched comparison, the differenced comparison and the
combined rule (`route` M, D, robust) for every assignment regime and effect of the cell.
"""
function run_rep(cell::Cell, rep::Int; cfg::SPCEConfig)
    ps = @sprintf("%s|cell=%s|rep=%05d", rep_prefix(), cell.id, rep)
    rows = Vector{Vector{Any}}()
    panel = generate_panel(Xoshiro(SPT.seed64(ps)), cell.alpha, cell.n1 + cell.n0;
                           mu_dist=cell.mu_dist, trend_sd=cell.trend_sd)
    prep = nothing; prep_msg = ""
    t0 = time()
    try
        prep = spce_prepare(panel.Y0; cfg=cfg)
    catch e
        e isa InterruptException && rethrow()
        prep_msg = "prepare_error:" * string(typeof(e))
    end
    tprep = time() - t0
    tshare = tprep / (length(cell.regimes) * length(cell.deltas))
    for regime in cell.regimes
        aseed = ps * "|assign=" * regime
        Z = assign(Xoshiro(SPT.seed64(aseed)), panel, cell.n1, regime; beta=beta_for(cell, regime))
        for δ in cell.deltas
            Y, truth = apply_effect(panel, Z, δ; kind=cell.effect, het_sd=cell.het_sd)
            append!(rows, _rows(cell, rep, regime, δ, prep, prep_msg, tshare, panel, Y, Z, truth, aseed))
        end
    end
    return rows
end

function _atomic_write(path::AbstractString, text::AbstractString)
    tmp = path * ".tmp"
    open(tmp, "w") do io
        write(io, text); flush(io)
    end
    mv(tmp, path; force=true)
end

function chunk_text(rows)
    io = IOBuffer()
    println(io, join(String.(COLUMNS), ","))
    for r in rows
        println(io, join(_fmt.(r), ","))
    end
    return String(take!(io))
end

function write_provenance(dir, cell::Cell, cfg::SPCEConfig; reps, part, chunk)
    io = IOBuffer()
    println(io, "date = \"", Dates.format(now(), "yyyy-mm-ddTHH:MM:SS"), "\"")
    println(io, "julia = \"", VERSION, "\"")
    println(io, "threads = ", Threads.nthreads())
    println(io, "package = \"SyntheticPermutationTests ", Base.pkgversion(SyntheticPermutationTests), "\"")
    println(io, "seed_prefix = \"", rep_prefix(), "\"")
    println(io, "reps = \"", first(reps), ":", last(reps), "\"")
    println(io, "part = \"", part[1], "/", part[2], "\"")
    println(io, "chunk = ", chunk)
    println(io, "auc = ", cell.auc)
    println(io, "betas = \"", join([r * ":" * string(beta_for(cell, r)) for r in cell.regimes], " "), "\"")
    println(io, "delta_grid = \"", join(DELTA_GRID, " "), "\"")
    println(io, "cell = \"", replace(repr(cell), "\"" => "'"), "\"")
    println(io, "config = \"", replace(repr(cfg), "\"" => "'"), "\"")
    name = @sprintf("provenance_%s_part%dof%d_pid%d.toml", Dates.format(now(), "yyyymmddTHHMMSS"),
                    part[1], part[2], getpid())
    _atomic_write(joinpath(dir, name), String(take!(io)))
end

"""
    run_cell!(cell, outdir; reps=1:cell.K, chunk=10, part=(1, 1), cfg=study_config())

Run the replications of one cell on all Julia threads and write the rows in files of `chunk`
replications under `outdir/<cell id>/`. Completed files are skipped, so an interrupted run
resumes. `part = (i, P)` runs chunks `i, i+P, ...`, so `P` processes can share a cell. Rows do
not depend on the number of threads, processes or chunks.
"""
function run_cell!(cell::Cell, outdir::AbstractString; reps=1:cell.K, chunk::Int=10,
                   part::Tuple{Int,Int}=(1, 1), cfg::SPCEConfig=study_config())
    dir = joinpath(outdir, cell.id)
    mkpath(dir)
    write_provenance(dir, cell, cfg; reps=reps, part=part, chunk=chunk)
    foreach(r -> beta_for(cell, r), cell.regimes)
    ranges = [r:min(r + chunk - 1, last(reps)) for r in first(reps):chunk:last(reps)]
    i, P = part
    (1 <= i <= P) || throw(ArgumentError("part $i/$P"))
    ranges = ranges[i:P:end]
    pending = [rg for rg in ranges if !isfile(joinpath(dir, @sprintf("reps_%05d_%05d.csv", first(rg), last(rg))))]
    @info "cell $(cell.id) part $i/$P: $(length(pending)) of $(length(ranges)) chunks to run"
    jobs = Channel{UnitRange{Int}}(length(pending))
    foreach(rg -> put!(jobs, rg), pending); close(jobs)
    tasks = map(1:Threads.nthreads()) do _
        Threads.@spawn for rg in jobs
            rows = Vector{Vector{Any}}()
            t0 = time()
            for rep in rg
                append!(rows, run_rep(cell, rep; cfg=cfg))
            end
            _atomic_write(joinpath(dir, @sprintf("reps_%05d_%05d.csv", first(rg), last(rg))),
                          chunk_text(rows))
            @info @sprintf("cell %s reps %d-%d done in %.1f s", cell.id, first(rg), last(rg), time() - t0)
        end
    end
    foreach(wait, tasks)
    return dir
end
