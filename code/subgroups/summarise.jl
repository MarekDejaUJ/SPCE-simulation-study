using Statistics, Printf, Random, Distributions

const DELTAS = [round(d; digits=1) for d in -1.0:0.1:1.0]
const CURVE = [@sprintf("pe_%+.1f", d) for d in DELTAS]
const PW = [@sprintf("pw_%+.1f", d) for d in DELTAS]

num(s) = (s == "NA" || s == "") ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)
mcse_p(p, n) = n > 0 ? sqrt(p * (1 - p) / n) : NaN

function verdict(p, se)
    lo, hi = p - 1.96se, p + 1.96se
    hi <= 0.075 && lo >= 0.025 && return "calibrated"
    lo > 0.075 && return "anti-conservative"
    hi < 0.025 && return "conservative"
    return "indeterminate"
end

function mde(pw, K, sign)
    idx = sign > 0 ? findall(>(0), DELTAS) : reverse(findall(<(0), DELTAS))
    prev_d = 0.0; prev_p = pw[findfirst(==(0.0), DELTAS)]
    for i in idx
        d = DELTAS[i]; p = pw[i]
        if p >= 0.8
            p == prev_p && return (abs(d), NaN)
            x = prev_d + (0.8 - prev_p) * (d - prev_d) / (p - prev_p)
            slope = abs((p - prev_p) / (d - prev_d))
            return (abs(x), sqrt(0.16 / K) / slope)
        end
        prev_d, prev_p = d, p
    end
    return (Inf, NaN)
end

function cell_files(dir)
    out = Dict{String,Vector{String}}()
    for (root, _, fs) in walkdir(dir), f in fs
        (startswith(f, "reps_") && endswith(f, ".csv")) || continue
        push!(get!(out, basename(root), String[]), joinpath(root, f))
    end
    return out
end

const KEYS = ("cell", "regime", "pattern", "variant", "rule", "subgroup")

function summarise_cell(files)
    groups = Dict{NTuple{6,String},Vector{Vector{String}}}()
    header = String[]
    for f in sort(files)
        lines = readlines(f)
        h = String.(split(lines[1], ","))
        isempty(header) ? (header = h) : (header == h || error("header mismatch in $f"))
        ix = Dict(c => i for (i, c) in enumerate(header))
        for l in lines[2:end]
            isempty(l) && continue
            r = String.(split(l, ","))
            push!(get!(groups, Tuple(r[ix[k]] for k in KEYS), Vector{Vector{String}}()), r)
        end
    end
    ix = Dict(c => i for (i, c) in enumerate(header))
    out = Vector{Dict{String,Any}}()
    for (key, R) in groups
        K = length(R)
        g(r, c) = num(r[ix[c]])
        ev = [r[ix["evaluable"]] == "true" for r in R]
        Kev = count(ev)
        rej(level) = count(i -> ev[i] && g(R[i], "p") <= level, 1:K) / K
        d = Dict{String,Any}(zip(KEYS, key))
        d["delta_own"] = g(R[1], "delta_own"); d["pattern"] = key[3]
        d["K"] = K; d["evaluable_rate"] = Kev / K
        for (lv, nm) in ((0.01, "reject01"), (0.05, "reject"), (0.10, "reject10"))
            p = rej(lv); d[nm] = p; d[nm * "_mcse"] = mcse_p(p, K)
        end
        d["reject_upper"] = d["reject"] + 1.96d["reject_mcse"]
        d["verdict"] = d["delta_own"] == 0 ? verdict(d["reject"], d["reject_mcse"]) : ""
        pf = count(i -> ev[i] && g(R[i], "p_fwer") <= 0.05, 1:K) / K
        d["reject_fwer"] = pf
        het = [g(R[i], "p_het12") for i in 1:K if ev[i]]
        if key[6] == "1" && !isempty(het) && all(isfinite, het)
            p = count(<=(0.05), het) / K; d["het_reject"] = p; d["het_mcse"] = mcse_p(p, K)
        else
            d["het_reject"] = NaN; d["het_mcse"] = NaN
        end
        err = [g(R[i], "estimate") - g(R[i], "truth") for i in 1:K if ev[i]]
        err = filter(isfinite, err)
        d["bias"] = isempty(err) ? NaN : mean(err)
        d["bias_mcse"] = length(err) > 1 ? std(err) / sqrt(length(err)) : NaN
        d["rmse"] = isempty(err) ? NaN : sqrt(mean(err .^ 2))
        cov = [R[i][ix["covered"]] == "true" for i in 1:K if ev[i] && R[i][ix["covered"]] != "NA"]
        d["coverage"] = isempty(cov) ? NaN : mean(cov)
        d["coverage_mcse"] = mcse_p(d["coverage"], length(cov))
        w = filter(isfinite, [g(R[i], "ci_width") for i in 1:K if ev[i]])
        d["width_median"] = isempty(w) ? NaN : median(w)
        d["seconds_mean"] = mean(filter(isfinite, [g(R[i], "seconds") for i in 1:K]))
        if d["delta_own"] == 0
            pw = [count(i -> ev[i] && g(R[i], c) <= 0.05, 1:K) / K for c in CURVE]
            for (c, v) in zip(PW, pw); d[c] = v; end
            d["mde_pos"], d["mde_pos_se"] = mde(pw, K, 1)
            d["mde_neg"], d["mde_neg_se"] = mde(pw, K, -1)
        end
        push!(out, d)
    end
    return out
end

const COLS = ["cell", "regime", "pattern", "variant", "rule", "subgroup", "delta_own", "K",
    "evaluable_rate", "reject", "reject_mcse", "reject_upper", "verdict", "reject01",
    "reject01_mcse", "reject10", "reject10_mcse", "reject_fwer", "het_reject", "het_mcse",
    "bias", "bias_mcse", "rmse", "coverage", "coverage_mcse", "width_median", "mde_pos",
    "mde_pos_se", "mde_neg", "mde_neg_se", "seconds_mean", PW...]

fmtv(x) = x isa AbstractString ? x : x isa Integer ? string(x) :
    (x isa AbstractFloat && isnan(x)) ? "NA" : (x isa AbstractFloat && isinf(x)) ? (x > 0 ? "Inf" : "-Inf") :
    @sprintf("%.6g", x)

function exactness(rows)
    checks = []
    for d in rows
        (d["regime"] == "R0" && d["delta_own"] == 0 && d["rule"] in ("M", "D")) || continue
        for (lv, nm) in ((0.01, "reject01"), (0.05, "reject"), (0.10, "reject10"))
            k = round(Int, d[nm] * d["K"])
            push!(checks, (d, lv, k, ccdf(Binomial(d["K"], lv), k - 1)))
        end
    end
    return checks
end

function decision(rows, io)
    main = filter(d -> endswith(d["cell"], "_main"), rows)
    isempty(main) && return
    rules = unique((d["variant"], d["rule"]) for d in main)
    println(io, "Protocol v5.0 §8.3: recommended variant and rule (block cate_main)")
    ok = Tuple{String,String}[]
    for (v, r) in rules
        lv = filter(d -> d["variant"] == v && d["rule"] == r && d["delta_own"] == 0, main)
        worst = maximum(d -> d["reject_upper"], lv)
        valid = worst <= 0.075
        valid && push!(ok, (v, r))
        pwr = mean(d[@sprintf("pw_%+.1f", s)] for d in lv if d["subgroup"] == "1" &&
                   d["regime"] in ("R0", "R1", "R1low") for s in (-0.5, 0.5))
        @printf(io, "  %-8s %-8s level conditions %3d  largest upper limit %.4f  valid %-5s  power score %.4f\n",
                v, r, length(lv), worst, valid, pwr)
    end
    order = Dict(("pooled", "M") => 1, ("pooled", "D") => 2, ("pooled", "combined") => 3,
                 ("separate", "M") => 4, ("separate", "D") => 5, ("separate", "combined") => 6)
    if isempty(ok)
        println(io, "No rule is valid: the subgroup method is not recommended.")
    else
        score(vr) = mean(d[@sprintf("pw_%+.1f", s)] for d in main if (d["variant"], d["rule"]) == vr &&
                         d["delta_own"] == 0 && d["subgroup"] == "1" && d["regime"] in ("R0", "R1", "R1low")
                         for s in (-0.5, 0.5))
        best = sort(ok; by=vr -> (-round(score(vr); digits=10), order[vr]))[1]
        println(io, "Recommended: ", best[1], " ", best[2])
    end
    println(io, "\nProtocol v5.0 §8.4: heterogeneity test (upper limit under (0,0) and (0.5,0.5))")
    for (v, r) in rules
        h = filter(d -> d["variant"] == v && d["rule"] == r && d["subgroup"] == "1" &&
                   d["pattern"] in ("0.0/0.0", "0.5/0.5") && isfinite(d["het_reject"]), main)
        isempty(h) && continue
        worst = maximum(d -> d["het_reject"] + 1.96d["het_mcse"], h)
        @printf(io, "  %-8s %-8s largest upper limit %.4f  recommended %s\n", v, r, worst, worst <= 0.075)
    end
end

function main(args)
    dir = args[1]
    out = length(args) >= 2 ? args[2] : joinpath(dir, "summary.csv")
    rows = Dict{String,Any}[]
    for (cell, files) in sort(collect(cell_files(dir)))
        append!(rows, summarise_cell(files))
        @info "summarised $cell ($(length(files)) chunk files)"
    end
    sort!(rows; by=d -> (d["cell"], d["regime"], d["pattern"], d["variant"], d["rule"], d["subgroup"]))
    open(out, "w") do io
        println(io, join(COLS, ","))
        for d in rows
            println(io, join([fmtv(get(d, c, NaN)) for c in COLS], ","))
        end
    end
    ch = exactness(rows)
    limit = 0.01 / max(1, length(ch))
    flags = filter(c -> c[4] < limit, ch)
    open(joinpath(dirname(out), "DECISION.txt"), "w") do io
        @printf(io, "Exactness check (§8.2): %d checks, limit %.3g, smallest tail %.4g, flags %d\n",
                length(ch), limit, isempty(ch) ? NaN : minimum(c -> c[4], ch), length(flags))
        for (d, lv, k, t) in flags
            @printf(io, "  FLAG %s %s %s %s %s subgroup %s level %.2f count %d tail %.3g\n",
                    d["cell"], d["regime"], d["pattern"], d["variant"], d["rule"], d["subgroup"], lv, k, t)
        end
        println(io)
        decision(rows, io)
    end
    print(read(joinpath(dirname(out), "DECISION.txt"), String))
end

main(ARGS)
