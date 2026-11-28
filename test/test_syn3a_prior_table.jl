using Test
using InferCell

# KIM-57: the prior table for the full syn3A model
# (src/organisms/syn3a/data/prior_table.tsv, written by
# dev/scripts/fullcell_priors_kim57/extract_prior_table.jl). The upstream checkouts are
# not on CI, so this checks what the committed file must hold, not its regeneration.

const SYN3A_PRIOR_TABLE = joinpath(pkgdir(InferCell), "src", "organisms", "syn3a", "data",
                                   "prior_table.tsv")
const KIM56_PARAM_NAMES = joinpath(pkgdir(InferCell), "dev", "scripts",
                                   "fullcell_params_kim56", "results", "param_names.csv")

function read_syn3a_prior_table(path = SYN3A_PRIOR_TABLE)
    lines = filter(l -> !isempty(l) && !startswith(l, "!!") && !startswith(l, "%"),
                   readlines(path))
    header = [lstrip(c, '!') for c in split(lines[1], '\t')]
    rows = [Dict(zip(header, split(l, '\t'; keepempty = true))) for l in lines[2:end]]
    return header, rows
end

@testset "syn3A full-cell prior table (KIM-57)" begin
    header, rows = read_syn3a_prior_table()

    @testset "One row per named constant, in KIM-56's order" begin
        names = [split(l, ',') for l in readlines(KIM56_PARAM_NAMES)[2:end] if !isempty(l)]
        @test length(rows) == 838 == length(names)
        @test all(length(r) == length(header) for r in rows)
        @test [r["ID"] for r in rows] == [n[2] for n in names]
        @test [r["Index"] for r in rows] == [n[1] for n in names]
        @test [r["Module"] for r in rows] == [n[3] for n in names]
        @test [r["Default"] for r in rows] == [n[6] for n in names]
        @test count(r -> r["Module"] == "ODE", rows) == 805
        @test count(r -> r["Module"] == "CME", rows) == 33
        @test allunique(r["ID"] for r in rows)
    end
end
