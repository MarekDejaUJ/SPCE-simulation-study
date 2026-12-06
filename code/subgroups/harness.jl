using SyntheticPermutationTests, Random, Statistics, Printf, Dates
const SPT = SyntheticPermutationTests
include(joinpath(@__DIR__, "..", "dgp.jl"))

const SEED_PREFIX = "SPCEv5.0"
const SEED_TOKEN = "7250fb1e43b8673c"
const DELTA_GRID = [round(d; digits=1) for d in -1.0:0.1:1.0]
const CURVE_COLS = [Symbol(@sprintf("pe_%+.1f", d)) for d in DELTA_GRID]
const BLOCKS = ("cate_main", "cate_unequal", "cate_three")

"""
    study_config(; B=9999)

Settings of protocol 5.0: those of protocol 4.0 without the pre-intervention check.
"""
study_config(; B::Int=9999) = SPCEConfig(T_pre=6, B=B, leads=3, nbins=1, q_support=1.0, maxit=200,
                                         falsification=false,
                                         tau_grid=[d == 0 ? 0.0 : -d for d in DELTA_GRID])

rep_prefix() = SEED_PREFIX * "|stream=" * SEED_TOKEN

const BETA_LEVEL = 0.97595214844
const BETA_SHOCK = 0.4713244444542397
beta_for(regime::AbstractString) = regime == "R0" ? NaN :
    regime in ("R1", "R1low") ? BETA_LEVEL : BETA_SHOCK

Base.@kwdef struct Cell
    id::String
    n1s::Vector{Int}
    n0s::Vector{Int}
    m_stars::Vector{Float64}
    alpha::Float64 = 2.0
    regimes::Vector{String}
    patterns::Vector{Vector{Float64}}
    K::Int
end

const PAT2 = [[0.0, 0.0], [0.0, 0.5], [0.0, 1.0], [0.5, 0.5]]
const PAT3 = [[0.0, 0.0, 0.0], [0.0, 0.5, 1.0]]
const ALLREG = collect(REGIMES)

"""
    grid(name)

Cells of block `name` (`cate_main`, `cate_unequal`, `cate_three`) of protocol 5.0, or
`smoke` (two small cells of 4 replications for a first run).
"""
function grid(name::AbstractString)
    if name == "cate_main"
        return [Cell(id=@sprintf("g2_n%d_main", n), n1s=[n, n], n0s=[3n, 3n], m_stars=[1.5, 3.0],
                     regimes=ALLREG, patterns=PAT2, K=5000) for n in (10, 20, 30, 50)]
    elseif name == "cate_unequal"
        return [Cell(id="g2_n10n30_unequal", n1s=[10, 30], n0s=[30, 90], m_stars=[1.5, 3.0],
                     regimes=["R0", "R1", "S1up"], patterns=PAT2, K=2000)]
    elseif name == "cate_three"
        return [Cell(id="g3_n20_three", n1s=[20, 20, 20], n0s=[60, 60, 60], m_stars=[1.5, 3.0, 6.0],
                     regimes=["R0", "R1", "S1up"], patterns=PAT3, K=2000)]
    elseif name == "smoke"
        return [Cell(id="g2_n10_smoke", n1s=[10, 10], n0s=[30, 30], m_stars=[1.5, 3.0],
                     regimes=ALLREG, patterns=PAT2, K=4),
                Cell(id="g3_n10_smoke", n1s=[10, 10, 10], n0s=[30, 30, 30], m_stars=[1.5, 3.0, 6.0],
                     regimes=["R0", "S1up"], patterns=PAT3, K=4)]
    end
    throw(ArgumentError("unknown block $name"))
end

"""
    separate_donors(Y, Z, groups; cfg, seed, preps, gamma_het=0.001)

Subgroup effects with the donors of each unit taken from its own subgroup only (the variant
compared with pooled donors in protocol 5.0). `preps[g]` is the preparation of the panel of
subgroup `g`. Returns the same fields as `spce_subgroups`.
"""
function separate_donors(Y::AbstractMatrix{<:Real}, Z::AbstractVector{Bool},
                         groups::AbstractVector{<:Integer}; cfg::SPCEConfig,
                         seed::AbstractString, preps::AbstractVector{SPCEPrep},
                         gamma_het::Real=0.001)
    N = size(Y, 1)
    G = maximum(groups)
    RM = zeros(N); RD = zeros(N); cM = zeros(N); cD = zeros(N)
    phM = zeros(N); phD = zeros(N); level = zeros(N)
    tolM = 0.0; tolD = 0.0; nfail = 0; maxkkt = 0.0
    for g in 1:G
        idx = findall(==(g), groups)
        Yg = Y[idx, :]; Zg = Z[idx]
        p = preps[g]
        p.N == length(idx) || throw(DimensionMismatch("preparation of subgroup $g"))
        sc = spce_scores(p, Yg)
        RM[idx] = sc.M[:, 1]; RD[idx] = sc.D[:, 1]
        cM[idx] = SPT._exposure_total(p.fit_M, Zg); cD[idx] = SPT._exposure_total(p.fit_D, Zg)
        phM[idx] = SPT.loo_phi(p.fit_M); phD[idx] = SPT.loo_phi(p.fit_D); level[idx] = p.level
        tolM = max(tolM, SPT._phi_tol(p.fit_M, cfg)); tolD = max(tolD, SPT._phi_tol(p.fit_D, cfg))
        nfail += p.n_failed; maxkkt = max(maxkkt, p.max_kkt)
    end
    nfail == 0 || throw(ArgumentError("weights without accuracy certificate"))
    rM = SPT._cate_comparison(phM, level, RM, cM, Z, groups, cfg, tolM,
                              Xoshiro(SPT.seed64(seed * "|an=cate-M")), gamma_het, nothing,
                              Xoshiro(SPT.seed64(seed * "|an=cate-M-het")))
    rD = SPT._cate_comparison(phD, level, RD, cD, Z, groups, cfg, tolD,
                              Xoshiro(SPT.seed64(seed * "|an=cate-D")), gamma_het, nothing,
                              Xoshiro(SPT.seed64(seed * "|an=cate-D-het")))
    combined = (p=max.(rM.p, rD.p), p_tau=max.(rM.p_tau, rD.p_tau),
                ci_lo=min.(rM.ci_lo, rD.ci_lo), ci_hi=max.(rM.ci_hi, rD.ci_hi),
                p_fwer=max.(rM.p_fwer, rD.p_fwer), p_het=max.(rM.p_het, rD.p_het))
    return (G=G, certified=true, M=rM, D=rD, combined=combined, pairs=rM.pairs,
            n_failed=nfail, max_kkt=maxkkt)
end

const COLUMNS = [:cell, :rep, :regime, :pattern, :variant, :rule, :subgroup, :delta_own,
    :evaluable, :failure, :n1, :n0, :truth, :estimate, :p, :reject, :p_fwer, :ci_lo, :ci_hi,
    :covered, :ci_width, :p_het12, :n_failed, :max_kkt, :seconds, CURVE_COLS...]

function _row(; curve=nothing, kw...)
    d = Dict{Symbol,Any}(kw)
    if curve !== nothing
        for (c, v) in zip(CURVE_COLS, curve)
            d[c] = v
        end
    end
    return [get(d, c, missing) for c in COLUMNS]
end

_fmt(x::Missing) = "NA"
_fmt(x::AbstractFloat) = isnan(x) ? "NA" : isinf(x) ? (x > 0 ? "Inf" : "-Inf") : repr(x)
_fmt(x::Bool) = x ? "true" : "false"
_fmt(x) = replace(string(x), "," => ";")
_covered(lo, hi, t) = (isfinite(t) && !isnan(lo) && !isnan(hi)) ? (lo <= t <= hi) : missing
_patname(p) = join([@sprintf("%.1f", x) for x in p], "/")

function _fail_rows(cell, rep, regime, pat, variant, msg; n_failed=missing, max_kkt=missing)
    G = length(cell.n1s)
    return [_row(cell=cell.id, rep=rep, regime=regime, pattern=_patname(pat), variant=variant,
                 rule=r, subgroup=g, delta_own=pat[g], evaluable=false, failure=msg,
                 n1=cell.n1s[g], reject=false, n_failed=n_failed, max_kkt=max_kkt)
            for r in ("M", "D", "combined") for g in 1:G]
end

function _variant_rows(cell, rep, regime, pat, variant, res, truth, sec)
    G = length(cell.n1s)
    rows = Vector{Vector{Any}}()
    for (rn, x) in (("M", res.M), ("D", res.D), ("combined", res.combined))
        for g in 1:G
            est = rn == "combined" ? NaN : x.estimate[g]
            push!(rows, _row(cell=cell.id, rep=rep, regime=regime, pattern=_patname(pat),
                variant=variant, rule=rn, subgroup=g, delta_own=pat[g], evaluable=true,
                failure="", n1=res.M.n1[g], n0=res.M.n0[g], truth=truth[g], estimate=est,
                p=x.p[g], reject=x.p[g] <= 0.05, p_fwer=x.p_fwer[g], ci_lo=x.ci_lo[g],
                ci_hi=x.ci_hi[g], covered=_covered(x.ci_lo[g], x.ci_hi[g], truth[g]),
                ci_width=x.ci_hi[g] - x.ci_lo[g], p_het12=g == 1 ? x.p_het[1] : NaN,
                n_failed=res.n_failed, max_kkt=res.max_kkt, seconds=sec, curve=x.p_tau[g, :]))
        end
    end
    return rows
end

function _try_prepare(Y, cfg)
    try
        return spce_prepare(Y; cfg=cfg), ""
    catch e
        e isa InterruptException && rethrow()
        return nothing, "prepare_error:" * string(typeof(e))
    end
end

"""
    run_rep(cell, rep; cfg) -> Vector{Vector{Any}}

All rows of one replication: both variants (pooled donors; donors from the unit's own
subgroup), the matched comparison, the differenced comparison and the combined rule, for
every subgroup, assignment regime and effect pattern.
"""
function run_rep(cell::Cell, rep::Int; cfg::SPCEConfig)
    ps = @sprintf("%s|cell=%s|rep=%05d", rep_prefix(), cell.id, rep)
    sizes = cell.n1s .+ cell.n0s
    panel, groups = generate_groups(Xoshiro(SPT.seed64(ps)), cell.alpha, sizes; m_stars=cell.m_stars)
    G = length(sizes)
    t0 = time()
    pp, msgp = _try_prepare(panel.Y0, cfg)
    sub = [_try_prepare(panel.Y0[groups .== g, :], cfg) for g in 1:G]
    tprep = time() - t0
    msgs = join(filter(!isempty, last.(sub)), ";")
    pw = any(isnothing, first.(sub)) ? nothing : SPCEPrep[first(s) for s in sub]
    npairs = length(cell.regimes) * length(cell.patterns)
    rows = Vector{Vector{Any}}()
    for regime in cell.regimes
        aseed = ps * "|assign=" * regime
        Z = assign_groups(Xoshiro(SPT.seed64(aseed)), panel, groups, cell.n1s, regime;
                          beta=beta_for(regime))
        for (k, pat) in enumerate(cell.patterns)
            Y, truth = apply_effect_groups(panel, Z, groups, pat)
            for (variant, prepv) in (("pooled", pp), ("separate", pw))
                if prepv === nothing
                    append!(rows, _fail_rows(cell, rep, regime, pat, variant,
                                             variant == "pooled" ? msgp : msgs))
                    continue
                end
                nf = prepv isa SPCEPrep ? prepv.n_failed : sum(x -> x.n_failed, prepv)
                if nf > 0
                    mk = prepv isa SPCEPrep ? prepv.max_kkt : maximum(x -> x.max_kkt, prepv)
                    append!(rows, _fail_rows(cell, rep, regime, pat, variant, "solver_certificate";
                                             n_failed=nf, max_kkt=mk))
                    continue
                end
                t1 = time()
                try
                    res = variant == "pooled" ?
                        spce_subgroups(Y, Z, groups; cfg=cfg, seed=aseed * "|pat=$k|var=pool", prep=prepv) :
                        separate_donors(Y, Z, groups; cfg=cfg, seed=aseed * "|pat=$k|var=sep", preps=prepv)
                    sec = tprep / (2 * npairs) + (time() - t1)
                    append!(rows, _variant_rows(cell, rep, regime, pat, variant, res, truth, sec))
                catch e
                    e isa InterruptException && rethrow()
                    append!(rows, _fail_rows(cell, rep, regime, pat, variant,
                                             "test_error:" * string(typeof(e))))
                end
            end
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
    println(io, "betas = \"", join([r * ":" * string(beta_for(r)) for r in cell.regimes], " "), "\"")
    println(io, "cell = \"", replace(repr(cell), "\"" => "'"), "\"")
    println(io, "config = \"", replace(repr(cfg), "\"" => "'"), "\"")
    name = @sprintf("provenance_%s_part%dof%d_pid%d.toml", Dates.format(now(), "yyyymmddTHHMMSS"),
                    part[1], part[2], getpid())
    _atomic_write(joinpath(dir, name), String(take!(io)))
end

"""
    run_cell!(cell, outdir; reps=1:cell.K, chunk=10, part=(1, 1), cfg=study_config())

Run the replications of one cell as in protocol 4.0: files of `chunk` replications under
`outdir/<cell id>/`, completed files skipped, `part = (i, P)` for `P` processes sharing a cell.
"""
function run_cell!(cell::Cell, outdir::AbstractString; reps=1:cell.K, chunk::Int=10,
                   part::Tuple{Int,Int}=(1, 1), cfg::SPCEConfig=study_config())
    dir = joinpath(outdir, cell.id)
    mkpath(dir)
    write_provenance(dir, cell, cfg; reps=reps, part=part, chunk=chunk)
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
