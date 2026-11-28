# KIM-57: the prior table for the full syn3A model, one row per named constant.
#
#   julia dev/scripts/fullcell_priors_kim57/extract_prior_table.jl \
#         <syn3a-ensemble checkout> <Minimal_Cell checkout> [output path]
#
# Base Julia and the SHA stdlib only, so it runs on the login node with an empty depot.
# It writes src/organisms/syn3a/data/prior_table.tsv by default and prints the file's
# SHA-256. Run twice over unchanged checkouts, it writes the same bytes.
#
# The rows are the 838 constants that KIM-56's hook can multiply, in `param_names()`
# order (dev/scripts/fullcell_params_kim56/results/param_names.csv). Each row's centre is
# its published value (Decision log 2026-11-29). Its width is a geometric SD of 2, the
# same for every row (prereg/kim-180 §2). What this script adds is where each value
# comes from and how well its source knows it.
#
# Both checkouts are refused at the wrong commit or with local changes in the files read:
# syn3a-ensemble at SYN3A_PIN (KIM-56's), Minimal_Cell at db048ac. A silent regeneration
# against a different upstream would round-trip cleanly against the wrong source.

using SHA: sha256

const HERE = @__DIR__
const REPO = normpath(joinpath(HERE, "..", "..", ".."))
const KIM56 = joinpath(REPO, "dev", "scripts", "fullcell_params_kim56")
const SYN3A_PIN = strip(read(joinpath(KIM56, "SYN3A_PIN"), String))
const MINIMAL_CELL_COMMIT = "db048aca5fe85438e0129819bbf0314b037dd931"
const DEFAULT_OUT = joinpath(REPO, "src", "organisms", "syn3a", "data", "prior_table.tsv")
const N_ODE, N_CME = 805, 33

# --- checkouts ----------------------------------------------------------------------

function check_checkout(root, pin, paths, what)
    head = try
        strip(read(`git -C $root rev-parse HEAD`, String))
    catch
        error("$what at $root is not a git checkout; the commit cannot be verified")
    end
    head == pin || error("$what is at $head, not $pin. Refusing to regenerate against it")
    dirty = strip(read(`git -C $root status --porcelain -- $paths`, String))
    isempty(dirty) || error("$what has local changes in $(join(paths, ", ")):\n$dirty")
    return head
end

# --- small readers ------------------------------------------------------------------

# A CSV whose cells hold no commas inside quotes, except the last column, which may be
# quoted (classification.csv's `note`). Returns the header and the rows as string vectors.
function read_csv(path)
    lines = filter(!isempty, readlines(path))
    header = split(lines[1], ',')
    rows = Vector{Vector{String}}()
    for l in lines[2:end]
        cells = String[]
        rest = l
        for _ in 1:(length(header) - 1)
            if startswith(rest, '"')
                j = findnext("\",", rest, 2)
                push!(cells, rest[2:(first(j) - 1)])
                rest = rest[(last(j) + 1):end]
            else
                j = findfirst(',', rest)
                j === nothing && error("Short row in $path: $l")
                push!(cells, rest[1:(j - 1)])
                rest = rest[(j + 1):end]
            end
        end
        push!(cells, startswith(rest, '"') ? rest[2:(end - 1)] : rest)
        push!(rows, cells)
    end
    return header, rows
end

# --- the inventory ------------------------------------------------------------------

mutable struct Row
    index::Int
    name::String
    module_::String      # ODE or CME
    reaction::String     # ODE reaction id, or the CME source file
    key::String          # odecell key, or the CME variable / site
    compound::String     # KmSub/KmProd rows: the species the Km divides, or `fixed:<value>`
    default::String      # the published value, as KIM-56's table prints it
    # Filled by `import_sbtab!`:
    informedness::String # balanced, prior_default or asserted
    sbtab_file::String   # the governing SBtab file, where its Parameter table has the row
    sbtab_row::String    # QuantityType|reaction|compound, as coreA's !UpstreamRow
    sbtab_mode::String   # the balanced Mode, copied as the file holds it
    sbtab_gsd::String    # the UnconstrainedGeometricStd, copied likewise
    corrected::String    # InferCell's value, where it departs from the published one
    corrected_source::String
    note::String
end

Row(i, name, mod, rxn, key, compound, default) =
    Row(i, name, mod, rxn, key, compound, default, "", "", "", "", "", "", "", "")

# The species (or folded literal) each Km token divides in its reaction's rate string.
function km_compounds(params)
    _, rx = read_csv(joinpath(params, "ode_reactions.csv"))
    out = Dict{String, String}()
    for r in rx
        rate = r[4]
        for m in eachmatch(r"\(\s*([A-Za-z_][A-Za-z0-9_]*|[0-9.eE+-]+)\s*/\s*(K__[0-9]+)\s*\)", rate)
            term, tok = m.captures
            c = occursin(r"^[0-9.eE+-]+$", term) ? "fixed:" * term : term
            # A token appears in both the numerator and the denominator; both must agree.
            haskey(out, tok) && out[tok] != c && error("Token $tok divides both $(out[tok]) and $c")
            out[tok] = c
        end
    end
    return out
end

function inventory(syn3a)
    params = joinpath(syn3a, "data", "model", "params")
    h, names = read_csv(joinpath(KIM56, "results", "param_names.csv"))
    length(names) == N_ODE + N_CME || error("param_names.csv has $(length(names)) rows, not $(N_ODE + N_CME)")
    hc, ode = read_csv(joinpath(params, "ode_constants.csv"))
    length(ode) == N_ODE || error("ode_constants.csv has $(length(ode)) rows")
    _, cme = read_csv(joinpath(params, "cme_constants.csv"))
    length(cme) == N_CME || error("cme_constants.csv has $(length(cme)) rows")
    kmc = km_compounds(params)

    rows = Row[]
    for (i, r) in enumerate(names)
        idx, name, mod, rxn, key, default = r
        parse(Int, idx) == i || error("param_names.csv row $i has index $idx")
        compound = ""
        if mod == "ODE"
            tok, orxn, okey, text, _ = ode[i]
            tok == "K__$i" && orxn == rxn && okey == key ||
                error("Row $i: param_names.csv ($rxn.$key) and ode_constants.csv ($tok $orxn.$okey) disagree")
            parse(Float64, text) == parse(Float64, default) ||
                error("Row $i: the published value $text and KIM-56's default $default differ")
            # KmSub*/KmProd* sit in odecell's Enzymatic form, one term per species. The
            # one other Km key (COAabc.Km1) is a Michaelis term with no species named.
            if startswith(key, "KmSub") || startswith(key, "KmProd")
                compound = get(kmc, tok, "")
                isempty(compound) && error("Row $i ($name): no term divides $tok in $rxn's rate")
            end
        else
            cname, value, _ = cme[i - N_ODE]
            cname == name || error("Row $i: param_names.csv has $name, cme_constants.csv has $cname")
            parse(Float64, value) == parse(Float64, default) ||
                error("Row $i: the published value $value and KIM-56's default $default differ")
        end
        push!(rows, Row(i, name, mod, rxn, key, compound, default))
    end
    return rows
end


# --- SBtab import (metabolic balancing first) --------------------------------------------

# Every table of an SBtab document: name => (header, rows). Cells are kept as the file
# holds them (stripped), so a Mode of `650` stays `650`, as coreA's extract does.
function sbtab_tables(path)
    out = Dict{String, Tuple{Vector{String}, Vector{Vector{String}}}}()
    cur = ""
    for l in readlines(path)
        if startswith(l, "!!")
            m = match(r"TableName='([^']*)'", l)
            cur = m === nothing ? "" : m.captures[1]
            out[cur] = (String[], Vector{String}[])
            continue
        end
        (isempty(cur) || isempty(strip(l)) || startswith(l, "%")) && continue
        cells = [String(strip(c)) for c in split(l, '\t')]
        hdr, rows = out[cur]
        if isempty(hdr) && startswith(cells[1], "!")
            append!(hdr, lstrip.(cells, '!'))
        elseif !isempty(hdr)
            push!(rows, cells)
        end
    end
    return out
end

cell(hdr, r, name) = (j = findfirst(==(name), hdr); j === nothing || j > length(r) ? "" : r[j])

const SBTAB_FILES = (
    central = "Central_AA_Zane_Balanced_direction_fixed_nounqATP.tsv",
    nucleo = "Nucleotide_Kinetic_Parameters.tsv",
    lipid = "lipid_NoH2O_balanced_model.tsv",
)

# (QuantityType, reaction, compound) => (Mode, UnconstrainedGeometricStd,
# UnconstrainedGeometricMean), from the file's balanced `Parameter` table.
function parameter_rows(path)
    hdr, rows = sbtab_tables(path)["Parameter"]
    out = Dict{NTuple{3, String}, NTuple{3, String}}()
    for r in rows
        k = (cell(hdr, r, "QuantityType"), cell(hdr, r, "Reaction:SBML:reaction:id"),
             cell(hdr, r, "Compound:SBML:species:id"))
        isempty(k[1]) && continue
        haskey(out, k) && error("$(basename(path)) has two Parameter rows for $(join(k, '|'))")
        out[k] = (cell(hdr, r, "Mode"), cell(hdr, r, "UnconstrainedGeometricStd"),
                  cell(hdr, r, "UnconstrainedGeometricMean"))
    end
    return out
end

# The module lists the reference build uses to pick each reaction's SBtab file
# (CME_ODE/program/defMetRxns.py, and model_data/nucleo_rxns_list.txt).
function python_list(src, name)
    m = match(Regex(name * raw"\s*=\s*\[([^\]]*)\]"), src)
    m === nothing && error("defMetRxns.py has no list $name")
    body = join((first(split(l, '#')) for l in split(m.captures[1], '\n')), ' ')
    return [x.captures[1] for x in eachmatch(r"[\"']([A-Za-z0-9_]+)[\"']", body)]
end

#
# PGK and PYK are on both the central and the nucleotide lists. The build concatenates
# its kcat and Km tables central first and reads `.values[0]` (defMetRxns.py lines 973
# and 1071, read at 1579-1611), so the central file governs them: the first list wins.
function module_files(mc)
    src = read(joinpath(mc, "CME_ODE", "program", "defMetRxns.py"), String)
    nucleo = filter(!isempty, strip.(readlines(joinpath(mc, "CME_ODE", "model_data", "nucleo_rxns_list.txt"))))
    file = Dict{String, Symbol}()
    for (f, list) in ((:central, python_list(src, "cntrMetRxn")), (:nucleo, nucleo),
                      (:central, python_list(src, "aaMetRxn")), (:lipid, python_list(src, "lipMetRxn")),
                      (:central, python_list(src, "cofactMetRxn")))
        for r in list
            get!(file, String(r), f)
        end
    end
    return file
end

const QUANTITY_TYPE = Dict("kcatF" => "substrate catalytic rate constant",
                           "kcatR" => "product catalytic rate constant")
quantity_type(key) = startswith(key, "KmSub") || startswith(key, "KmProd") ? "Michaelis constant" :
                     get(QUANTITY_TYPE, key, "")

same(a::AbstractString, b::AbstractString) =
    (x = tryparse(Float64, a); y = tryparse(Float64, b);
     x !== nothing && y !== nothing && isfinite(x) && abs(x - y) <= 1e-12 * max(1.0, abs(y)))

# The informedness of the value the published simulator runs. A row is `balanced` or
# `prior_default` only when that value is the governing file's balanced Mode; then
# src/loader.jl's rule applies to its width (PRIOR_DEFAULT_GSTD = 10). Anything else,
# a hand-patched or hand-coded value, or a constant with no Parameter row, is `asserted`.
const PRIOR_DEFAULT_GSTD = 10.0

function import_sbtab!(rows, mc)
    md = joinpath(mc, "CME_ODE", "model_data")
    par = Dict(k => parameter_rows(joinpath(md, f)) for (k, f) in pairs(SBTAB_FILES))
    governing = module_files(mc)
    for r in rows
        r.informedness = "asserted"
        r.module_ == "ODE" || continue
        qt = quantity_type(r.key)
        isempty(qt) && continue
        startswith(r.compound, "fixed:") && continue
        rid = startswith(r.reaction, "R_") ? r.reaction : "R_" * r.reaction
        triple = (qt, rid, r.compound)
        # A reaction in a module list reads its own file. One built by hand in
        # defMetRxns.py has no file; its comments cite the central one, and a value equal
        # to a balanced Mode is matched against the central file first, then the others.
        files = haskey(governing, r.reaction) ? [governing[r.reaction]] :
                [:central, :nucleo, :lipid]
        hit = nothing
        for f in files
            v = get(par[f], triple, nothing)
            v === nothing && continue
            if hit === nothing || (!same(hit[2][1], r.default) && same(v[1], r.default))
                hit = (f, v)
            end
        end
        hit === nothing && continue
        f, (mode, gsd, gmean) = hit
        r.sbtab_file, r.sbtab_row, r.sbtab_mode, r.sbtab_gsd =
            SBTAB_FILES[f], join(triple, '|'), mode, gsd
        notes = String[]
        haskey(governing, r.reaction) || push!(notes, "reaction built by hand in defMetRxns.py; file matched by value")
        if same(mode, r.default)
            g = tryparse(Float64, gsd)
            r.informedness = g === nothing || !isfinite(g) || g >= PRIOR_DEFAULT_GSTD ? "prior_default" : "balanced"
            (g === nothing || !isfinite(g)) && push!(notes, "the balanced row has no finite width")
        else
            push!(notes, "the published value is not the balanced Mode")
        end
        # coreA's README: where balancing moved the Mode, the only width in the file
        # belongs to the unconstrained distribution, not to the Mode.
        same(gmean, mode) || push!(notes, "the SBtab width belongs to the unconstrained mean $gmean, not to the Mode")
        r.note = join(notes, "; ")
    end
    return rows
end

# InferCell's own value, where it departs from the published one: the reduced model's
# glycolysis (src/organisms/coreA/data/central_glycolysis.tsv) takes the balanced Mode
# on every kcat and Km, where the published simulator runs the Quantity layer.
const COREA_GLYCOLYSIS = joinpath(REPO, "src", "organisms", "coreA", "data", "central_glycolysis.tsv")

function corrected!(rows)
    lines = filter(l -> !isempty(l) && !startswith(l, "!!") && !startswith(l, "%"),
                   readlines(COREA_GLYCOLYSIS))
    hdr = lstrip.(split(lines[1], '\t'), '!')
    byrow = Dict{String, Vector{Row}}()
    for r in rows
        isempty(r.sbtab_row) || push!(get!(byrow, r.sbtab_row, Row[]), r)
    end
    for l in lines[2:end]
        c = split(l, '\t')
        id, mode, up = c[findfirst(==("ID"), hdr)], c[findfirst(==("Mode"), hdr)], c[findfirst(==("UpstreamRow"), hdr)]
        startswith(id, "conc_") && continue
        hits = get(byrow, up, Row[])
        length(hits) == 1 || error("coreA row $id ($up) matches $(length(hits)) full-cell rows")
        r = only(hits)
        r.sbtab_mode == mode || error("coreA row $id has Mode $mode, the full-cell import $(r.sbtab_mode)")
        if !same(mode, r.default)
            r.corrected = mode
            r.corrected_source = "coreA central_glycolysis.tsv $id (balanced Mode)"
        end
    end
    return rows
end

# --- output ---------------------------------------------------------------------------

const COLUMNS = ["ID", "Index", "Module", "Reaction", "Key", "Compound", "Default",
                 "Informedness", "SBtabFile", "SBtabRow", "SBtabMode",
                 "SBtabUnconstrainedGeometricStd", "CorrectedValue", "CorrectedSource", "Note"]

cells(r::Row) = [r.name, string(r.index), r.module_, r.reaction, r.key, r.compound, r.default,
                 r.informedness, r.sbtab_file, r.sbtab_row, r.sbtab_mode, r.sbtab_gsd,
                 r.corrected, r.corrected_source, r.note]

function write_table(out, rows)
    mkpath(dirname(out))
    open(out, "w") do io
        println(io, "!!SBtab TableType='Quantity' TableName='syn3A full-cell prior table (KIM-57)'")
        println(io, "% Generated by dev/scripts/fullcell_priors_kim57/extract_prior_table.jl. Do not edit by hand.")
        println(io, join("!" .* COLUMNS, '\t'))
        for r in rows
            c = cells(r)
            any(x -> occursin('\t', x) || occursin('\n', x), c) && error("A cell of $(r.name) holds a tab or newline")
            println(io, join(c, '\t'))
        end
    end
end

function main()
    length(ARGS) in (2, 3) ||
        error("usage: julia extract_prior_table.jl <syn3a-ensemble> <Minimal_Cell> [out]")
    syn3a, mc = ARGS[1], ARGS[2]
    out = length(ARGS) == 3 ? ARGS[3] : DEFAULT_OUT
    check_checkout(syn3a, SYN3A_PIN, ["data/model"], "syn3a-ensemble")
    check_checkout(mc, MINIMAL_CELL_COMMIT, ["CME_ODE"], "Minimal_Cell")
    rows = inventory(syn3a)
    import_sbtab!(rows, mc)
    corrected!(rows)
    write_table(out, rows)
    nkm = count(r -> startswith(r.key, "KmSub") || startswith(r.key, "KmProd"), rows)
    nfixed = count(r -> startswith(r.compound, "fixed:"), rows)
    println("rows: ", length(rows), " (ODE ", count(r -> r.module_ == "ODE", rows),
            ", CME ", count(r -> r.module_ == "CME", rows), "); KmSub/KmProd rows ", nkm,
            ", of which ", nfixed, " divide a folded literal")
    for c in ("balanced", "prior_default", "asserted")
        println("  ", rpad(c, 14), count(r -> r.informedness == c, rows))
    end
    println("  with a balanced Parameter row: ", count(r -> !isempty(r.sbtab_row), rows),
            "; corrected by InferCell: ", count(r -> !isempty(r.corrected), rows))
    println("wrote ", out)
    println("sha256: ", bytes2hex(sha256(read(out))))
end

main()
