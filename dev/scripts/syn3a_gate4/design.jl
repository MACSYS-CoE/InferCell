# KIM-239 (gate 4): which cells each task runs, at which θ, and what is kept of a cell.
# cells.jl includes it under either engine. The design is frozen in
# spec/prereg/kim-239.md; README.md says how to run it.
#
# Arms. A task is one Slurm array task: one process, one thread, its cells in order.
#   draws     task d = 0 … 49: KIM-58's prior draw d at the default width (gSD 1.3), its
#             100 cells, θ = exp.(u) with u from the archived u.csv. 181 recorded minutes,
#             stopped at the cell's own t_SA2. InferCell only: SpeedyCell's digests are
#             KIM-58's.
#   defaults  task t = 0 … 19: the published constants, 20 cells each, procids 1 … 200 at
#             seed 1 (t < 10) and seed 2. 121 recorded minutes, no stop. Both engines.
#   controls  task 0: draw 0's first cell with its seed + 1, and again with PGI.kcatF × 2.
#             Each must differ from KIM-58's digest of that cell. InferCell only.
#   fb_A, fb_B (SpeedyCell) and fb_C (InferCell): the fallback's ensembles, run only if a
#             paired digest differs. Task q = 0 … 49 is prior draw q and q = 50 the
#             defaults: 100 cells, 181 minutes, stopped at t_SA2, each ensemble on its own
#             procids and seeds.
#   smoke     task 0: procids 1 … 6, seed 1, 181 minutes, no stop: KIM-56's cells, whose
#             SpeedyCell digests KIM-261 has already matched. Both engines.
#   smoke_draw  task 0: the first 5 cells of draw 0 of DRAWS, by the draws path.

using Random

const HERE = @__DIR__
const N_PRIOR_DRAWS = 50
const N_CELLS = 100
const N_PROCIDS = 1000
const CONTROL_CONSTANT = "PGI.kcatF"

"One task's cells: θ (log multipliers u, or nothing for the published constants) per cell."
struct Job
    j::Int
    procid::Int
    seed::Int
    u::Union{Nothing, Vector{Float64}}
end

function read_u(path, d, names)
    open(path) do io
        header = split(readline(io), ',')
        header[2:end] == names || error("$path's header is not the 838 names in order")
        for l in eachline(io)
            f = split(l, ',')
            parse(Int, f[1]) == d || continue
            length(f) == length(names) + 1 || error("draw $d has $(length(f) - 1) values")
            return parse.(Float64, f[2:end])
        end
        error("no draw $d in $path")
    end
end

function read_cells(path, d)
    rows = [parse.(Int, split(l, ',')) for l in Iterators.drop(eachline(path), 1)]
    rows = [(r[2], r[3], r[4]) for r in rows if r[1] == d]
    isempty(rows) && error("no cells for draw $d in $path")
    return rows
end

# The fallback's procids and seeds. Seeds: 239,000,000 + 1,000,000·e + 1,000·q + j, with
# e = 1, 2, 3 for A, B, C; disjoint from KIM-58's 58,810,001 … 61,100,000 and seeds 1 and 2.
const FB = Dict("fb_A" => 1, "fb_B" => 2, "fb_C" => 3)
function fallback_cells(arm, q)
    e = FB[arm]
    procids = randperm(Xoshiro(239_000 + 100 * e + q), N_PROCIDS)[1:N_CELLS]
    return [(j, procids[j], 239_000_000 + 1_000_000 * e + 1_000 * q + j) for j in 1:N_CELLS]
end

"The cells of one task, with the recorded minutes and whether a cell stops at its t_SA2."
function jobs_of(arm, task, draws, names)
    u(d) = read_u(joinpath(draws, "u.csv"), d, names)
    cells(d) = read_cells(joinpath(draws, "cells.csv"), d)
    if arm == "draws"
        0 <= task < N_PRIOR_DRAWS || error("draws has tasks 0 … $(N_PRIOR_DRAWS - 1)")
        ud, c = u(task), cells(task)
        length(c) == N_CELLS || error("draw $task has $(length(c)) cells")
        return [Job(j, p, s, ud) for (j, p, s) in c], 181, true
    elseif arm == "defaults"
        0 <= task < 20 || error("defaults has tasks 0 … 19")
        seed, k = task < 10 ? 1 : 2, task % 10
        return [Job(j, 20k + j, seed, nothing) for j in 1:20], 121, false
    elseif arm == "controls"
        (j, p, s) = first(cells(0))
        u0 = u(0)
        u2 = copy(u0)
        u2[only(findall(==(CONTROL_CONSTANT), names))] += log(2.0)
        return [Job(1, p, s + 1, u0), Job(2, p, s, u2)], 181, true
    elseif haskey(FB, arm)
        0 <= task <= N_PRIOR_DRAWS || error("$arm has tasks 0 … $N_PRIOR_DRAWS")
        uq = task == N_PRIOR_DRAWS ? nothing : u(task)
        return [Job(j, p, s, uq) for (j, p, s) in fallback_cells(arm, task)], 181, true
    elseif arm == "smoke"
        return [Job(p, p, 1, nothing) for p in 1:6], 181, false
    elseif arm == "smoke_draw"
        u0 = u(0)
        return [Job(j, p, s, u0) for (j, p, s) in first(cells(0), 5)], 181, true
    end
    error("unknown arm $arm")
end

# What is kept of each recorded minute: F2A's and the fallback's summaries, and a panel of
# core metabolites. The aggregates are syn3a-ensemble's (scripts/reference/
# extract_observables.py, `aggregates` and genes_total).
const AMINO_ACIDS = ["ala", "arg", "asn", "asp", "cys", "gln", "glu", "gly", "his", "ile",
                     "leu", "lys", "met", "phe", "pro", "ser", "thr", "trp", "tyr", "val"]
const SINGLES = ["CellV", "CellSA", "M_atp_c", "M_adp_c", "M_gtp_c", "M_ctp_c", "M_utp_c", "M_pep_c", "M_pyr_c",
                 "M_g6p_c", "M_f6p_c", "M_fdp_c", "M_dhap_c", "M_g3p_c", "M_13dpg_c", "M_3pg_c", "M_2pg_c",
                 "M_nad_c", "M_nadh_c", "M_lac__L_c", "M_pi_c", "M_ppi_c"]

function summary_species(names)
    at(s) = only(findall(==(s), names))
    prefix(p) = findall(startswith(p), names)
    out = Pair{String, Vector{Int}}[s => [at(s)] for s in SINGLES]
    push!(out, "agg_NTP" => at.(["M_atp_c", "M_utp_c", "M_ctp_c", "M_gtp_c"]))
    push!(out, "agg_dNTP" => at.(["M_datp_c", "M_dttp_c", "M_dctp_c", "M_dgtp_c"]))
    push!(out, "agg_aa_free" => [at(a == "gly" ? "M_gly_c" : "M_$(a)__L_c") for a in AMINO_ACIDS])
    push!(out, "agg_mRNA" => prefix("M_RNA_JCVISYN3A_"))
    push!(out, "agg_protein" => prefix("M_PTN_JCVISYN3A_"))
    push!(out, "genes_total" => findall(endswith("_gene"), names))
    all(!isempty ∘ last, out) || error("a summary has no species")
    return out
end
