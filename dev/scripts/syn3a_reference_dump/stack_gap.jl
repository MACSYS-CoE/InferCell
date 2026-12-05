# KIM-233 item 1: the gap between KIM-195's one-minute solve on InferCell's stack (the
# gated fixture) and on the script's own pinned stack (reported, not gated).
#
#   julia dev/scripts/syn3a_reference_dump/stack_gap.jl <one_minute_root.txt> <one_minute_pinned.txt>
#
# Reads two outputs of one_minute_kim195.jl and prints, for the state at 60 s: how many
# of the 2,661 entries differ, the largest |Δ|/max(|pinned|, 1) (the gate's measure),
# and the largest |Δ|/|pinned| over the non-zero entries. Base Julia only.

function state(path)
    lines = readlines(path)
    return [l for l in lines if startswith(l, "#")], [parse(Float64, l) for l in lines if !startswith(l, "#")]
end

function main()
    length(ARGS) == 2 || error("usage: stack_gap.jl <root.txt> <pinned.txt>")
    hr, r = state(ARGS[1])
    hp, p = state(ARGS[2])
    length(r) == length(p) || error("$(length(r)) states against $(length(p))")
    for (lab, h) in (("root", hr), ("pinned", hp))
        println(lab, ": ", strip(h[findfirst(l -> startswith(l, "# Job"), h)], ['#', ' ']), "; ",
                strip(h[findfirst(l -> startswith(l, "# Stack"), h)], ['#', ' ']))
    end
    d = abs.(r .- p)
    nz = findall(!=(0), p)
    println("differing entries: ", count(>(0), d), " of ", length(d))
    println("max |Δ|/max(|pinned|, 1): ", maximum(d ./ max.(abs.(p), 1.0)))
    println("max |Δ|/|pinned| over the ", length(nz), " non-zero entries: ", maximum(d[nz] ./ abs.(p[nz])))
end

main()
