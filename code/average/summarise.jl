using Statistics, Printf, Random, SHA, Distributions

const PRIMARY_REGIMES = ("R0", "R1", "R1low")
const THREAT_REGIMES = ("S1up", "S1down")
const DELTAS = [round(d; digits=1) for d in -1.0:0.1:1.0]
const CURVE = [@sprintf("pe_%+.1f", d) for d in DELTAS]
const PW = [@sprintf("pw_%+.1f", d) for d in DELTAS]
const ROUTES = ("M", "D", "robust")

function read_rows(dir)
    files = String[]
    for (root, _, fs) in walkdir(dir), f in fs
        (startswith(f, "reps_") && endswith(f, ".csv")) && push!(files, joinpath(root, f))
    end
    sort!(files)
    header = String[]; rows = Vector{Vector{String}}()
    for f in files
        lines = readlines(f)
        isempty(lines) && continue
        h = split(lines[1], ",")
        isempty(header) ? (header = String.(h)) : (header == h || error("header mismatch in $f"))
        for l in lines[2:end]
            isempty(l) || push!(rows, String.(split(l, ",")))
        end
    end
    return header, rows, length(files)
end

num(s) = (s == "NA" || s == "") ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)
boolv(s) = s == "true"
tri(s) = s == "true" ? 1.0 : s == "false" ? 0.0 : NaN

mcse_p(p, n) = n > 0 ? sqrt(p * (1 - p) / n) : NaN
function mean_se(x)
    v = filter(isfinite, x)
    n = length(v)
    n == 0 && return (NaN, NaN, 0)
    return (mean(v), n > 1 ? std(v) / sqrt(n) : NaN, n)
end

function median_ci(x)
    v = sort!(filter(!isnan, x))
    n = length(v)
    n == 0 && return (NaN, NaN, NaN, 0)
    h = 0.98 * sqrt(n)
    lo = clamp(floor(Int, n / 2 - h), 1, n)
    hi = clamp(ceil(Int, n / 2 + h) + 1, 1, n)
    med = isodd(n) ? v[(n+1)÷2] : (v[n÷2] == v[n÷2+1] ? v[n÷2] : (v[n÷2] + v[n÷2+1]) / 2)
    return (med, v[lo], v[hi], n)
end

seed_of(s) = reinterpret(UInt64, sha256(s)[1:8])[1]

function rmse_se(err, key; draws=2000)
    v = filter(isfinite, err)
    n = length(v)
    n == 0 && return (NaN, NaN)
    sq = v .^ 2
    r = sqrt(mean(sq))
    n == 1 && return (r, NaN)
    rng = Xoshiro(seed_of("SPCEv3.0|analysis|rmse|" * key))
    bs = Vector{Float64}(undef, draws)
    for d in 1:draws
        s = 0.0
        @inbounds for _ in 1:n
            s += sq[rand(rng, 1:n)]
        end
        bs[d] = sqrt(s / n)
    end
    return (r, std(bs))
end

function verdict(p, se)
    lo, hi = p - 1.96se, p + 1.96se
    lo >= 0.025 && hi <= 0.075 && return "calibrated"
    lo > 0.075 && return "anti-conservative"
    hi < 0.025 && return "conservative"
    return "indeterminate"
end

exact_tail(x::Integer, K::Integer, a) = x <= 0 ? 1.0 : ccdf(Binomial(K, a), x - 1)

mutable struct Acc
    rep::Vector{Int}
    ev::Vector{Bool}; rej::Vector{Bool}; rejp::Vector{Bool}
    p::Vector{Float64}; err::Vector{Float64}
    cov::Vector{Float64}; covp::Vector{Float64}
    width::Vector{Float64}; bounded::Vector{Float64}
    ret::Vector{Float64}; pf::Vector{Float64}; gs::Vector{Float64}; sec::Vector{Float64}
    curve::Vector{Float32}
end
Acc() = Acc(Int[], Bool[], Bool[], Bool[], Float64[], Float64[], Float64[], Float64[],
            Float64[], Float64[], Float64[], Float64[], Float64[], Float64[], Float32[])

const KEYS = ["cell", "regime", "delta", "effect", "het_sd", "method", "route"]
const MEASURES = ["K", "evaluable_rate", "evaluable_mcse", "reject", "reject_mcse", "verdict",
    "reject_upper", "exact_p", "exact_check", "reject01", "reject01_mcse", "reject10", "reject10_mcse",
    "reject_plain", "reject_plain_mcse", "bias", "bias_mcse", "rmse", "rmse_mcse", "K_bias",
    "coverage", "coverage_mcse", "K_coverage", "coverage_plain", "coverage_plain_mcse",
    "bounded_rate", "bounded_mcse", "width_median", "width_median_lo", "width_median_hi",
    "retention", "retention_mcse", "fals_reject", "fals_reject_mcse", "gamma15_rate",
    "gamma15_mcse", "gamma_star_median", "gamma_star_lo", "gamma_star_hi", "K_gamma",
    "seconds_mean", "seconds_mcse", "mde_pos", "mde_pos_se", "mde_neg", "mde_neg_se", PW...]

function cell_dirs(dir)
    out = String[]
    for (root, _, fs) in walkdir(dir)
        any(f -> startswith(f, "reps_") && endswith(f, ".csv"), fs) && push!(out, root)
    end
    return sort!(out)
end

function read_cell(cdir)
    files = sort!(filter(f -> startswith(f, "reps_") && endswith(f, ".csv"), readdir(cdir)))
    groups = Dict{Vector{String},Acc}()
    header = String[]; col = Dict{String,Int}(); nrows = 0; cidx = Int[]
    for f in files
        first_line = true
        for l in eachline(joinpath(cdir, f))
            isempty(l) && continue
            x = split(l, ',')
            if first_line
                first_line = false
                h = String.(x)
                if isempty(header)
                    header = h; col = Dict(k => i for (i, k) in enumerate(h))
                    cidx = [get(col, c, 0) for c in CURVE]
                else
                    header == h || error("header mismatch in $(joinpath(cdir, f))")
                end
                continue
            end
            length(x) == length(header) || error("bad row in $(joinpath(cdir, f)): $l")
            g(k) = x[col[k]]
            a = get!(Acc, groups, [String(g(k)) for k in KEYS])
            ev = boolv(g("evaluable"))
            push!(a.rep, parse(Int, g("rep"))); push!(a.ev, ev)
            push!(a.rej, boolv(g("reject"))); push!(a.rejp, boolv(g("reject_plain")))
            push!(a.p, ev ? num(g("p")) : NaN)
            push!(a.err, ev ? num(g("estimate")) - num(g("truth_U")) : NaN)
            push!(a.cov, tri(g("covered"))); push!(a.covp, tri(g("covered_plain")))
            push!(a.width, ev ? num(g("ci_width")) : NaN); push!(a.bounded, ev ? tri(g("ci_bounded")) : NaN)
            push!(a.ret, num(g("retention"))); push!(a.pf, num(g("p_fals")))
            push!(a.gs, ev ? num(g("gamma_star")) : NaN); push!(a.sec, num(g("seconds")))
            for c in cidx
                push!(a.curve, (c == 0 || !ev) ? NaN32 : Float32(num(x[c])))
            end
            nrows += 1
        end
    end
    for (k, a) in groups
        allunique(a.rep) || error("replication listed twice in $cdir for $(join(k, " "))")
    end
    return groups, nrows, length(files)
end

fmt(x::AbstractFloat) = isnan(x) ? "NA" : @sprintf("%.6g", x)

curve_matrix(a::Acc) = reshape(a.curve, length(DELTAS), :)

function mde80(pw::Vector{Float64}, sgn::Int, K::Int)
    i0 = findfirst(==(0.0), DELTAS)
    idx = sgn > 0 ? (i0:length(DELTAS)) : (i0:-1:1)
    prev = first(idx)
    for i in idx
        if pw[i] >= 0.8
            i == prev && return (0.0, NaN)
            slope = (pw[i] - pw[prev]) / abs(DELTAS[i] - DELTAS[prev])
            m = abs(DELTAS[prev]) + (0.8 - pw[prev]) / slope
            return (m, sqrt(0.8 * 0.2 / K) / slope)
        end
        prev = i
    end
    return (Inf, NaN)
end
fmt(x) = string(x)

function measures(k, a::Acc)
    K = length(a.rep)
    δ = num(k[3]); het = num(k[5])
    null = δ == 0 && het == 0
    rate(v) = (p = mean(v); (p, mcse_p(p, K)))
    ev, evse = rate(a.ev)
    r05, r05se = rate(a.rej)
    r01, r01se = rate(a.ev .& (a.p .<= 0.01))
    r10, r10se = rate(a.ev .& (a.p .<= 0.10))
    rp, rpse = rate(a.rejp)
    fr, frse = rate(isfinite.(a.pf) .& (a.pf .<= 0.05))
    g15, g15se = rate(isfinite.(a.gs) .& (a.gs .>= 1.5))
    b, bse, nb = mean_se(a.err)
    rm, rmse = rmse_se(a.err, join(k, "|"))
    c, _, nc = mean_se(a.cov)
    cp, _, ncp = mean_se(a.covp)
    bd, _, nbd = mean_se(a.bounded)
    wm, wlo, whi, _ = median_ci(a.width)
    ret, retse, _ = mean_se(a.ret)
    gm, glo, ghi, ng = median_ci(filter(isfinite, a.gs))
    sec, secse, _ = mean_se(a.sec)
    pw = fill(NaN, length(DELTAS)); mp = msp = mn = msn = NaN
    if null && k[4] == "log_additive" && length(a.curve) == K * length(DELTAS) && K > 0
        C = curve_matrix(a)
        for d in eachindex(DELTAS)
            pw[d] = count(i -> a.ev[i] && C[d, i] <= 0.05f0, 1:K) / K
        end
        i0 = findfirst(==(0.0), DELTAS)
        abs(pw[i0] - r05) < 1e-12 || error("power curve at 0 differs from the rejection rate in $(join(k, " "))")
        (mp, msp) = mde80(pw, 1, K); (mn, msn) = mde80(pw, -1, K)
    end
    tails = Pair{String,Float64}[]
    if null && k[2] == "R0" && k[6] == "spce2"
        cnt(r) = round(Int, r * K)
        tails = ["reject" => exact_tail(cnt(r05), K, 0.05), "reject01" => exact_tail(cnt(r01), K, 0.01),
                 "reject10" => exact_tail(cnt(r10), K, 0.10), "reject_plain" => exact_tail(cnt(rp), K, 0.05),
                 "fals_reject" => exact_tail(cnt(fr), K, 0.05)]
    end
    vals = Any[K, ev, evse, r05, r05se, null ? verdict(r05, r05se) : "", r05 + 1.96r05se,
               isempty(tails) ? NaN : minimum(last, tails), "", r01, r01se, r10, r10se, rp, rpse, b, bse, rm, rmse, nb,
               c, nc > 0 ? mcse_p(c, nc) : NaN, nc, cp, ncp > 0 ? mcse_p(cp, ncp) : NaN,
               bd, nbd > 0 ? mcse_p(bd, nbd) : NaN, wm, wlo, whi, ret, retse, fr, frse,
               g15, g15se, gm, glo, ghi, ng, sec, secse, mp, msp, mn, msn, pw...]
    m = Dict{String,Any}(zip(MEASURES, vals))
    m["_tails"] = tails
    return m
end

function power_scores(groups)
    out = Dict{String,Dict{Int,Float64}}()
    dp = findfirst(==(0.3), DELTAS); dn = findfirst(==(-0.3), DELTAS)
    for route in ROUTES
        acc = Dict{Int,Float64}(); n = 0
        for (k, a) in groups
            (k[6] == "spce2" && k[7] == route && k[2] in PRIMARY_REGIMES && num(k[3]) == 0 &&
             k[4] == "log_additive" && num(k[5]) == 0) || continue
            length(a.curve) == length(a.rep) * length(DELTAS) || continue
            C = curve_matrix(a)
            n += 2
            for (i, r) in enumerate(a.rep)
                x = (a.ev[i] && C[dp, i] <= 0.05f0) + (a.ev[i] && C[dn, i] <= 0.05f0)
                acc[r] = get(acc, r, 0.0) + x
            end
        end
        n == 0 && continue
        out[route] = Dict(r => v / n for (r, v) in acc)
    end
    return out
end

function summarise(dir, out)
    cdirs = cell_dirs(dir)
    isempty(cdirs) && error("no rows under $dir")
    recs = Vector{Tuple{Vector{String},Dict{String,Any}}}()
    scores = Dict{String,Dict{String,Dict{Int,Float64}}}()
    nrows = 0; nfiles = 0
    for cdir in cdirs
        groups, nr, nf = read_cell(cdir)
        nrows += nr; nfiles += nf
        for k in sort!(collect(keys(groups)))
            push!(recs, (k, measures(k, groups[k])))
        end
        cells = unique(k[1] for k in keys(groups))
        if length(cells) == 1 && endswith(cells[1], "_main")
            scores[cells[1]] = power_scores(groups)
        end
    end
    nchecks = sum(length(m["_tails"]) for (_, m) in recs)
    limit = nchecks > 0 ? 0.01 / nchecks : NaN
    for (_, m) in recs
        isempty(m["_tails"]) && continue
        bad = [name for (name, t) in m["_tails"] if t < limit]
        m["exact_check"] = isempty(bad) ? "ok" : "FLAG:" * join(bad, "+")
    end
    io = IOBuffer()
    println(io, join([KEYS; MEASURES], ","))
    for (k, m) in recs
        println(io, join([k; [fmt(m[c]) for c in MEASURES]], ","))
    end
    write(out, String(take!(io)))
    println("summarised $nrows rows from $nfiles files into $out")
    flags = [(k, m) for (k, m) in recs if startswith(string(m["exact_check"]), "FLAG")]
    nchecks > 0 && @printf("exactness: %d checks, limit %.2e per check, smallest tail probability %.2e, flags %d
",
                           nchecks, limit, minimum(m["exact_p"] for (_, m) in recs if !isempty(m["_tails"])), length(flags))
    for (k, m) in flags
        println("EXACTNESS CHECK FAILED: ", join(k, " "), "  ", m["exact_check"])
    end
    isempty(scores) || write(joinpath(dirname(out), "DECISION.txt"), decision(recs, scores, flags))
    return recs
end

function decision(recs, scores, flags)
    io = IOBuffer()
    A = [(k, m) for (k, m) in recs if endswith(k[1], "_main") && k[6] == "spce2" && num(k[3]) == 0]
    cells = sort!(unique(k[1] for (k, _) in A))
    n1_of(c) = parse(Int, match(r"_n(\d+)_", c).captures[1])
    println(io, "Headline rule of block main (SPCE_SIM_PLAN_v4.0 §8.3)")
    println(io, "cells: ", length(cells))
    complete = length(cells) == 18
    qualA = Dict{String,Bool}(); qualB = Dict{String,Bool}(); score = Dict{String,Float64}()
    for route in ROUTES
        nP = [(k, m) for (k, m) in A if k[7] == route && k[2] in PRIMARY_REGIMES]
        nT = [(k, m) for (k, m) in A if k[7] == route && k[2] in THREAT_REGIMES]
        ok = length(nP) == 54 && length(nT) == 36 && all(m["K"] == 5000 for (_, m) in vcat(nP, nT))
        complete &= ok
        wP = isempty(nP) ? NaN : maximum(m["reject_upper"] for (_, m) in nP)
        wT = isempty(nT) ? NaN : maximum(m["reject_upper"] for (_, m) in nT)
        nver = Dict{String,Int}()
        for (_, m) in vcat(nP, nT)
            nver[m["verdict"]] = get(nver, m["verdict"], 0) + 1
        end
        qualB[route] = ok && wP <= 0.075
        qualA[route] = ok && wP <= 0.075 && wT <= 0.075
        ms = Float64[]; ses = Float64[]
        for c in cells
            haskey(scores, c) && haskey(scores[c], route) || continue
            v = collect(values(scores[c][route]))
            push!(ms, mean(v)); push!(ses, std(v) / sqrt(length(v)))
        end
        score[route] = isempty(ms) ? NaN : mean(ms)
        se = isempty(ms) ? NaN : sqrt(sum(abs2, ses)) / length(ses)
        @printf(io, "rule %-6s  primary null conditions %2d  largest upper limit %.4f  threat null conditions %2d  largest upper limit %.4f  criterion A %-5s  criterion B %-5s  power score %.4f (MCSE %.4f)  verdicts %s\n",
                route, length(nP), wP, length(nT), wT, qualA[route], qualB[route], score[route], se,
                join(["$v $n" for (v, n) in sort!(collect(nver))], ", "))
    end
    for (r1, r2) in (("M", "D"), ("M", "robust"), ("D", "robust"))
        ds = Float64[]; ses = Float64[]
        for c in cells
            (haskey(scores, c) && haskey(scores[c], r1) && haskey(scores[c], r2)) || continue
            d = [scores[c][r1][r] - scores[c][r2][r] for r in keys(scores[c][r1]) if haskey(scores[c][r2], r)]
            push!(ds, mean(d)); push!(ses, std(d) / sqrt(length(d)))
        end
        isempty(ds) || @printf(io, "power score %s minus %s: %+.4f (MCSE %.4f)\n", r1, r2,
                               mean(ds), sqrt(sum(abs2, ses)) / length(ses))
    end
    println(io, "smallest effect with power 0.80 under random assignment (mean over tail levels and both signs), by treated units:")
    for route in ROUTES
        parts = String[]
        for n1 in sort!(unique(n1_of(c) for c in cells))
            v = Float64[]
            for (k, m) in A
                (k[7] == route && k[2] == "R0" && n1_of(k[1]) == n1) || continue
                push!(v, m["mde_pos"]); push!(v, m["mde_neg"])
            end
            isempty(v) || push!(parts, @sprintf("n1 %d: %s", n1, all(isfinite, v) ? @sprintf("%.3f", mean(v)) : "above 1"))
        end
        println(io, "  rule ", route, "  ", join(parts, "  "))
    end
    if !complete
        println(io, "RESULT: block main is incomplete (18 cells, 54 primary and 36 threat null conditions per rule, K = 5000 required); no headline rule.")
    elseif !isempty(flags)
        println(io, "RESULT: exactness check failed in $(length(flags)) condition(s); no headline rule until the cause is found (protocol §8.2).")
    else
        pick(q) = (best = q[1]; for r in q; score[r] > score[best] && (best = r); end; best)
        name(r) = r == "robust" ? "robust (both routes reject)" : "route " * r
        qa = [r for r in ROUTES if qualA[r]]; qb = [r for r in ROUTES if qualB[r]]
        if !isempty(qa)
            println(io, "RESULT: headline rule = ", name(pick(qa)), "  (criterion A: all 90 null conditions)")
        elseif !isempty(qb)
            println(io, "RESULT: headline rule = ", name(pick(qb)), "  (criterion B: the 54 primary null conditions; no rule meets criterion A)")
        else
            println(io, "RESULT: no rule keeps the upper limit at or below 0.075 in every primary null condition; no headline rule.")
        end
    end
    return String(take!(io))
end

if abspath(PROGRAM_FILE) == @__FILE__
    dir = ARGS[1]
    out = length(ARGS) >= 2 ? ARGS[2] : joinpath(dir, "summary.csv")
    summarise(dir, out)
end
