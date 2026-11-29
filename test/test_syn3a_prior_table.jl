using Test
using InferCell

# KIM-57: the prior table for the full syn3A model
# (src/organisms/syn3a/data/prior_table.tsv, written by
# dev/scripts/fullcell_priors_kim57/extract_prior_table.jl). The upstream checkouts are
# not on CI, so this checks what the committed file must hold, not its regeneration.

const SYN3A_PRIOR_TABLE = joinpath(pkgdir(InferCell), "src", "organisms", "syn3a", "data",
                                   "prior_table.tsv")
const COREA_GLYCOLYSIS_TSV = joinpath(pkgdir(InferCell), "src", "organisms", "coreA", "data",
                                      "central_glycolysis.tsv")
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

    @testset "Glycolysis matches the reduced model's extract" begin
        # coreA's central_glycolysis.tsv was cut from the same balanced Parameter table.
        # Its 52 kinetic rows must be the full-cell rows with the same upstream triple,
        # with the Mode and the width copied as the same strings.
        _, corea = read_syn3a_prior_table(COREA_GLYCOLYSIS_TSV)
        kinetic = filter(r -> !startswith(r["ID"], "conc_"), corea)
        @test length(kinetic) == 52
        departs = String[]
        for c in kinetic
            hits = filter(r -> r["SBtabRow"] == c["UpstreamRow"], rows)
            @test length(hits) == 1
            r = only(hits)
            @test r["SBtabFile"] == "Central_AA_Zane_Balanced_direction_fixed_nounqATP.tsv"
            @test r["SBtabMode"] == c["Mode"]
            @test r["SBtabUnconstrainedGeometricStd"] == c["UnconstrainedGeometricStd"]
            # The published value is the table's default; InferCell's value is recorded
            # beside it exactly where the two differ.
            if parse(Float64, r["Default"]) == parse(Float64, c["Mode"])
                @test r["CorrectedValue"] == ""
            else
                @test r["CorrectedValue"] == c["Mode"]
                push!(departs, r["ID"])
            end
        end
        # The published model departs from the balanced Mode on 21: 5 Kms from the
        # Quantity layer, and 16 constants (10 Km, 6 kcat) that PPP_patch.py sets after
        # the file is read, overwriting 3 of the 8 Quantity-layer Kms in coreA's README.
        @test length(departs) == 21
        @test count(id -> occursin(".Km", id), departs) == 15
        by_source = [r["ValueSource"] for r in rows if r["ID"] in departs]
        @test count(s -> occursin("PPP_patch.py", s), by_source) == 16
        @test count(s -> occursin(" Quantity kmc_", s), by_source) == 5
        # coreA README: the 10 kcats whose only width belongs to the unconstrained mean.
        flagged = Set(r["ID"] for r in rows
                      if occursin("unconstrained mean", r["Note"]) &&
                         any(c -> c["UpstreamRow"] == r["SBtabRow"], kinetic))
        @test flagged == Set(["TPI.kcatR", "PGK.kcatR", "PGK.kcatF", "PYK.kcatF", "PGM.kcatF",
                              "PGM.kcatR", "FBA.kcatF", "FBA.kcatR", "PGI.kcatR", "PFK.kcatF"])
    end

    @testset "Every row has a centre, a width and a source for each" begin
        # Decision log 2026-11-29: the centre is the published value, and the width is a
        # geometric SD of 2 on every constant, as prereg/kim-180 §2 froze it.
        @test all(r["Centre"] == r["Default"] for r in rows)
        @test all(r["GeometricStdUsed"] == "2" for r in rows)
        @test all(occursin("prereg/kim-180", r["WidthSource"]) for r in rows)
        @test count(r -> isempty(strip(r["ValueSource"])), rows) == 0
        @test count(r -> isempty(strip(r["WidthSource"])), rows) == 0
        # A value read from an SBtab table cites the row's own governing file: each module
        # reads its Kms from its own file's Quantity table.
        @test all(occursin(r["SBtabFile"], r["ValueSource"]) for r in rows
                  if startswith(r["ValueSource"], "SBtab ") && !isempty(r["SBtabFile"]))
        # The table is SBtab-shaped, so the framework's own loader reads it, taking the
        # declared informedness column as it stands.
        t = read_source_table(SYN3A_PRIOR_TABLE; value_column = "Centre")
        @test length(t.values) == 838
        @test all(t.values[r["ID"]] == parse(Float64, r["Default"]) for r in rows)
        @test Set(values(t.informedness)) ⊆ Set([:balanced, :prior_default, :asserted])
    end

    @testset "The shares of balanced, prior_default and asserted rows" begin
        # The counts the README and KIM-57 state. A change here is a change to the table
        # that the README must follow.
        n = Dict(c => count(r -> r["Informedness"] == c, rows)
                 for c in ("balanced", "prior_default", "asserted"))
        @test n["balanced"] + n["prior_default"] + n["asserted"] == length(rows) == 838
        @test n["balanced"] == 392
        @test n["prior_default"] == 89
        @test n["asserted"] == 357
        # Every CME constant is asserted, and an informed row always has its SBtab row.
        @test all(r["Informedness"] == "asserted" for r in rows if r["Module"] == "CME")
        @test all(!isempty(r["SBtabRow"]) && r["SBtabMode"] != ""
                  for r in rows if r["Informedness"] != "asserted")
        @test all(parse(Float64, r["SBtabMode"]) == parse(Float64, r["Default"])
                  for r in rows if r["Informedness"] != "asserted")
        # The script copies the loader's cut; an informed row's class must follow
        # InferCell's own PRIOR_DEFAULT_GSTD, so the two cannot drift apart.
        gstd(r) = parse(Float64, r["SBtabUnconstrainedGeometricStd"])
        @test all((gstd(r) >= InferCell.PRIOR_DEFAULT_GSTD) == (r["Informedness"] == "prior_default")
                  for r in rows if r["Informedness"] != "asserted")
    end
end

