# KIM-268 item 4: k_chg's expected joint-move acceptance at each scale w, from a
# probe's Δ table (diag_chg.jl's output).
#
#   julia dev/scripts/m13_exact_mix/scale_from_probe.jl <diag_ref*_c*.md>...
#
# Δ(δ) is the table's "Δ target" column, with Δ(0) = 0, interpolated linearly in δ.
# For each w the acceptance E[min(1, exp Δ(δ))], δ ~ N(0, w²), is a mean over 400,000
# draws (seed 268), with δ clipped to the table's range. The share of draws clipped is
# printed: at that share the estimate leans on the table's end values, not on
# measurements.

using Random
using Printf

function probe_table(file)
    rows = Tuple{Float64, Float64}[]
    for l in eachline(file)
        m = match(r"^\| ([-+]\d+\.\d+) \| ([-+]?\d+\.\d+) \|", l)
        m === nothing || push!(rows, (parse(Float64, m[1]), parse(Float64, m[2])))
    end
    push!(rows, (0.0, 0.0))
    sort!(unique!(rows))
    return first.(rows), last.(rows)
end

function interp(d, D, x)
    x <= d[1] && return D[1]
    x >= d[end] && return D[end]
    k = searchsortedlast(d, x)
    return D[k] + (D[k + 1] - D[k]) * (x - d[k]) / (d[k + 1] - d[k])
end

function scale_report(files)
    z = randn(Xoshiro(268), 400_000)
    for f in files
        d, D = probe_table(f)
        println(basename(f), ": ", length(d) - 1, " δ in [", d[1], ", ", d[end], "]")
        for w in (0.01, 0.02, 0.03, 0.05, 0.1, 0.15)
            acc = sum(min(1.0, exp(interp(d, D, w * zi))) for zi in z) / length(z)
            out = count(zi -> !(d[1] <= w * zi <= d[end]), z) / length(z)
            @printf("  w = %.2f: acceptance %.3f, clipped %.4f\n", w, acc, out)
        end
    end
end

scale_report(ARGS)
