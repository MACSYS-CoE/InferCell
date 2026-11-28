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

struct Row
    index::Int
    name::String
    module_::String      # ODE or CME
    reaction::String     # ODE reaction id, or the CME source file
    key::String          # odecell key, or the CME variable / site
    compound::String     # Km rows: the species the Km divides, or `fixed:<value>`
    default::String      # the published value, as KIM-56's table prints it
end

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

# --- output ---------------------------------------------------------------------------

const COLUMNS = ["ID", "Index", "Module", "Reaction", "Key", "Compound", "Default"]

cells(r::Row) = [r.name, string(r.index), r.module_, r.reaction, r.key, r.compound, r.default]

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
    write_table(out, rows)
    nkm = count(r -> startswith(r.key, "KmSub") || startswith(r.key, "KmProd"), rows)
    nfixed = count(r -> startswith(r.compound, "fixed:"), rows)
    println("rows: ", length(rows), " (ODE ", count(r -> r.module_ == "ODE", rows),
            ", CME ", count(r -> r.module_ == "CME", rows), "); KmSub/KmProd rows ", nkm,
            ", of which ", nfixed, " divide a folded literal")
    println("wrote ", out)
    println("sha256: ", bytes2hex(sha256(read(out))))
end

main()
