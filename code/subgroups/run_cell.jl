using Printf, LinearAlgebra
BLAS.set_num_threads(1)
include(joinpath(@__DIR__, "harness.jl"))

function parse_args(args)
    o = Dict{String,String}()
    i = 1
    while i <= length(args)
        a = args[i]
        startswith(a, "--") || error("unexpected argument $a")
        if a == "--list"
            o["list"] = "true"; i += 1
        else
            i < length(args) || error("missing value for $a")
            o[a[3:end]] = args[i+1]; i += 2
        end
    end
    return o
end

o = parse_args(ARGS)
gname = get(o, "block", "smoke")
g = grid(gname)
if haskey(o, "list")
    for (k, c) in enumerate(g)
        println(@sprintf("%3d  %-24s K=%d n1=%s regimes=%s patterns=%d", k, c.id, c.K, join(c.n1s, "/"),
                         join(c.regimes, "/"), length(c.patterns)))
    end
    exit(0)
end
haskey(o, "cell") || error("--cell is required")
haskey(o, "out") || error("--out is required")
cs = o["cell"]
cell = all(isdigit, cs) ? g[parse(Int, cs)] : only(filter(c -> c.id == cs, g))
reps = haskey(o, "reps") ? (let p = split(o["reps"], ":"); parse(Int, p[1]):parse(Int, p[2]) end) : (1:cell.K)
cfg = study_config(B=parse(Int, get(o, "B", "9999")))
part = let s = split(get(o, "part", "1/1"), "/"); (parse(Int, s[1]), parse(Int, s[2])) end
@info "block $gname cell $(cell.id) reps $(reps) threads $(Threads.nthreads()) B $(cfg.B)"
t = @elapsed run_cell!(cell, o["out"]; reps=reps, chunk=parse(Int, get(o, "chunk", "10")),
                       part=part, cfg=cfg)
@info @sprintf("finished in %.1f s", t)
