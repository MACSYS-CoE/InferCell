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
    # Filled by `trace_values!`:
    value_source::String # where the published value is set
end

Row(i, name, mod, rxn, key, compound, default) =
    Row(i, name, mod, rxn, key, compound, default, "", "", "", "", "", "", "", "", "")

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
# on every kcat and Km, where the published simulator runs the Quantity layer or a
# PPP_patch.py value (5 and 16 of the 21 departures).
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

# --- where each published value is set ------------------------------------------------

# A small evaluator for the numeric expressions the reference scripts assign, such as
# `217/3`, `1.9/10**3` or a name assigned earlier in the same file. Anything else is
# `nothing`: such a value is not traced by evaluation.
function evaluate(expr::AbstractString, env::Dict{String, Float64})
    toks = [m.match for m in eachmatch(r"\*\*|[0-9]+\.?[0-9]*(?:[eE][-+]?[0-9]+)?|\.[0-9]+|[A-Za-z_][A-Za-z0-9_]*|[-+*/()]|\S", expr)]
    pos = Ref(1)
    peek() = pos[] <= length(toks) ? toks[pos[]] : ""
    next!() = (t = peek(); pos[] += 1; t)
    function atom()
        t = next!()
        t == "(" && (v = sum_(); next!() == ")" || throw(ArgumentError(expr)); return v)
        t == "-" && return -power()
        x = tryparse(Float64, t)
        x !== nothing && return x
        haskey(env, t) && return env[t]
        throw(ArgumentError(expr))
    end
    power() = (b = atom(); peek() == "**" ? (next!(); b^power()) : b)
    function prod_()
        v = power()
        while peek() in ("*", "/")
            op = next!()
            w = power()
            v = op == "*" ? v * w : v / w
        end
        return v
    end
    function sum_()
        v = prod_()
        while peek() in ("+", "-")
            op = next!()
            w = prod_()
            v = op == "+" ? v + w : v - w
        end
        return v
    end
    try
        v = sum_()
        pos[] == length(toks) + 1 ? v : nothing
    catch e
        e isa ArgumentError || e isa BoundsError ? nothing : rethrow()
    end
end

strip_comment(l) = first(split(l, '#'))

# Every `addParameter(<reaction>, <key>, <value>)` call with a literal key, in the order
# Rxns.defineRxns runs the files: defMetRxns.py, then lipid_patch.py, then PPP_patch.py.
# A later call overrides an earlier one. `rxnIndx` resolves to the reaction most
# recently added by a literal `addReaction`.
const PROGRAM_FILES = ("defMetRxns.py", "lipid_patch.py", "PPP_patch.py")

struct Call
    file::String
    line::Int
    value::Union{Float64, Nothing}
    raw::String          # the line as written, comment included
end

function program_calls(mc)
    calls = Dict{Tuple{String, String}, Vector{Call}}()
    lines = Tuple{String, Int, String, Dict{String, Float64}}[]   # for the by-value search
    for f in PROGRAM_FILES
        env = Dict{String, Float64}()
        cur = nothing
        for (n, raw) in enumerate(readlines(joinpath(mc, "CME_ODE", "program", f)))
            l = strip(strip_comment(raw))
            isempty(l) && continue
            m = match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)$", l)
            if m !== nothing
                v = evaluate(m.captures[2], env)
                v === nothing ? delete!(env, m.captures[1]) : (env[m.captures[1]] = v)
            end
            m = match(r"addReaction\(\s*(?:['\"]([A-Za-z0-9_]+)['\"])?", l)
            m === nothing || (cur = m.captures[1])
            push!(lines, (f, n, l, copy(env)))
            m = match(r"addParameter\(\s*(?:['\"]([A-Za-z0-9_]+)['\"]|([A-Za-z_][A-Za-z0-9_]*))\s*,\s*(?:rxnFormKey\s*=\s*)?['\"]([A-Za-z0-9_]+)['\"]\s*,(.*)\)\s*$", l)
            m === nothing && continue
            rxn = m.captures[1] !== nothing ? m.captures[1] : (m.captures[2] == "rxnIndx" ? cur : nothing)
            rxn === nothing && continue
            rest = m.captures[4]
            vm = match(r"value\s*=\s*([^,]+?)\s*(?:,|$)", rest)
            expr = vm !== nothing ? vm.captures[1] : strip(first(split(rest, ',')))
            push!(get!(calls, (rxn, m.captures[3]), Call[]), Call(f, n, evaluate(expr, env), raw))
        end
    end
    return calls, lines
end

# Every Quantity-table value of the four SBtab files, by id.
function quantity_values(mc)
    md = joinpath(mc, "CME_ODE", "model_data")
    out = Tuple{String, String, String}[]   # file, id, value
    for f in (values(SBTAB_FILES)..., "transport_NoH2O_Zane-TB-DB.tsv")
        hdr, rows = sbtab_tables(joinpath(md, f))["Quantity"]
        for r in rows
            push!(out, (f, cell(hdr, r, "Quantity"), cell(hdr, r, "Value")))
        end
    end
    return out
end

# defMetRxns.py overwrites the nucleotide file's kcatF for PYK2–9 and PGK2–4 with
# `pykRate` or `pgkRate` times a scaling factor (`editRxnsDict`, "scaling values from
# Pollack et al. OMICS 2002") after the file is read. So these values are the program's,
# not balancing's, even though the file's Mode holds the same scaled number. PGK.kcatF and
# PYK.kcatF are read from the central file and not overwritten, so they keep their class.
# Returns reaction => (line, value) for the reactions in `tmpRxns`.
function edited_kcats(mc)
    path = joinpath(mc, "CME_ODE", "program", "defMetRxns.py")
    src = readlines(path)
    env = Dict{String, Float64}()
    out = Dict{String, Tuple{Int, Float64}}()
    edited = python_list(read(path, String), "tmpRxns")
    indict = false
    for (n, raw) in enumerate(src)
        l = strip(strip_comment(raw))
        m = match(r"^(pykRate|pgkRate)\s*=\s*(.+)$", l)
        m === nothing || (env[m.captures[1]] = something(evaluate(m.captures[2], env)))
        occursin("editRxnsDict = {", l) && (indict = true)
        if indict
            for m in eachmatch(r"'R_([A-Za-z0-9_]+)'\s*:\s*([A-Za-z]+Rate\s*\*\s*[0-9.]+)", l)
                m.captures[1] in [replace(e, "R_" => "") for e in edited] &&
                    (out[m.captures[1]] = (n, something(evaluate(m.captures[2], env))))
            end
            occursin('}', l) && (indict = false)
        end
    end
    length(out) == length(edited) || error("editRxnsDict: found $(length(out)) of $(length(edited)) edited kcats")
    return out
end

const MC_PROGRAM = "Minimal_Cell CME_ODE/program/"

function trace_values!(rows, syn3a, mc)
    calls, lines = program_calls(mc)
    qnt = quantity_values(mc)
    _, cme = read_csv(joinpath(syn3a, "data", "model", "params", "cme_constants.csv"))
    _, cls = read_csv(joinpath(syn3a, "data", "model", "params", "classification.csv"))
    note_of = Dict(c[5] => c[6] for c in cls if c[4] == "yes")
    edits = edited_kcats(mc)
    governing = module_files(mc)
    mismatched = String[]
    for r in rows
        if r.module_ == "ODE" && r.key == "kcatF" && haskey(edits, r.reaction)
            n, v = edits[r.reaction]
            same(string(v), r.default) || error("$(r.name): editRxnsDict gives $v, published $(r.default)")
            r.value_source = MC_PROGRAM * "defMetRxns.py:$n (editRxnsDict, scaled from pykRate or pgkRate)"
            r.informedness = "asserted"
            r.note *= "; set by defMetRxns.py's editRxnsDict, after the file is read"
            continue
        end
        if r.module_ == "CME"
            src = cme[r.index - N_ODE][3]
            r.value_source = MC_PROGRAM * src * " (syn3a-ensemble data/model/params/cme_constants.csv)"
            n = get(note_of, r.name, "")
            isempty(n) || (r.note = isempty(r.note) ? n : r.note * "; " * n)
            continue
        end
        base = startswith(r.reaction, "R_") ? r.reaction[3:end] : r.reaction
        rid = "R_" * base
        # 1. The last call that sets this key, if its value is the published one.
        cs = vcat(get(calls, (r.reaction, r.key), Call[]), r.reaction == base ? Call[] : get(calls, (base, r.key), Call[]))
        if !isempty(cs)
            c = last(cs)
            if c.value !== nothing && same(string(c.value), r.default)
                r.value_source = MC_PROGRAM * "$(c.file):$(c.line)"
                # A reaction built by hand reads no SBtab file. Its value counts as the
                # balanced Mode only where the line says it was taken from the parameter
                # file (NADHK's do); a literal that merely equals a Mode, such as a Km of
                # 0.1, the balancing prior's median, stays asserted.
                if !haskey(governing, r.reaction) && r.informedness != "asserted" &&
                   !occursin("Parameter File", c.raw)
                    r.informedness = "asserted"
                    r.note *= "; a hand-coded literal that equals the balanced Mode, not taken from it"
                end
                continue
            end
            c.value === nothing || push!(mismatched, "$(r.name): $(c.file):$(c.line) gives $(c.value), published $(r.default)")
        end
        # 2. A kcat read from the governing Parameter table's Mode.
        if !isempty(r.sbtab_row) && !startswith(r.key, "Km") && same(r.sbtab_mode, r.default)
            r.value_source = "SBtab $(r.sbtab_file) Parameter $(r.sbtab_row) (Mode)"
            continue
        end
        # 3. A Km read from a Quantity table's kmc_ entry; 4. any Quantity entry that names
        # the reaction and holds the value (the transport constants). Each module reads
        # its Kms from its own file's Quantity table (defMetRxns.py: CentQntDF, QntDF_nuc),
        # so rule 3 searches only the governing file; a reaction built by hand has none,
        # and any file may then hold its entry. Rule 4 searches every file; the test
        # catches a value cited from a file other than the row's SBtabFile.
        kmid = "kmc_$(rid)_$(r.compound)_$(rid)"
        gf = haskey(governing, r.reaction) ? SBTAB_FILES[governing[r.reaction]] : ""
        hit = findfirst(q -> q[1] == gf && q[2] == kmid && same(q[3], r.default), qnt)
        hit === nothing && isempty(gf) && (hit = findfirst(q -> q[2] == kmid && same(q[3], r.default), qnt))
        if hit === nothing
            hit = findfirst(q -> occursin(Regex("(^|_)$(rid)(_|\$)"), q[2]) && same(q[3], r.default), qnt)
        end
        if hit !== nothing
            f, id, _ = qnt[hit]
            r.value_source = "SBtab $f Quantity $id"
            continue
        end
        # 5. A line of the reference scripts that names the reaction and holds the value.
        named = Regex("['\"](R_)?$(base)['\"]")
        hit = findfirst(lines) do (f, n, l, env)
            occursin(named, l) || return false
            any(eachmatch(r"[0-9]+\.?[0-9]*(?:[eE][-+]?[0-9]+)?|[A-Za-z_][A-Za-z0-9_]*(?:\s*/\s*[0-9.]+(?:\s*\*\*\s*[0-9]+)?)?", l)) do m
                v = evaluate(m.match, env)
                v !== nothing && same(string(v), r.default)
            end
        end
        if hit !== nothing
            f, n, _, _ = lines[hit]
            r.value_source = MC_PROGRAM * "$f:$n (a line naming the reaction, matched by value)"
            continue
        end
        error("$(r.name): the published value $(r.default) traces to no program line or SBtab entry")
    end
    return mismatched
end

# --- output ---------------------------------------------------------------------------

const GSD_USED = "2"
const WIDTH_SOURCE = "Tom 2026-11-27, frozen in prereg/kim-180 §2 (log m ~ N(0, (ln 2)^2) on every constant); Decision log 2026-11-29 (KIM-57)"

const COLUMNS = ["ID", "Index", "Module", "Reaction", "Key", "Compound", "Default",
                 "Centre", "GeometricStdUsed", "WidthSource", "ValueSource", "Informedness", "SBtabFile", "SBtabRow", "SBtabMode",
                 "SBtabUnconstrainedGeometricStd", "CorrectedValue", "CorrectedSource", "Note"]

cells(r::Row) = [r.name, string(r.index), r.module_, r.reaction, r.key, r.compound, r.default,
                 r.default, GSD_USED, WIDTH_SOURCE, r.value_source, r.informedness, r.sbtab_file, r.sbtab_row, r.sbtab_mode, r.sbtab_gsd,
                 r.corrected, r.corrected_source, r.note]

function write_table(out, rows)
    mkpath(dirname(out))
    open(out, "w") do io
        println(io, "!!SBtab TableType='Quantity' TableName='syn3A full-cell prior table (KIM-57)'")
        println(io, "% Generated by dev/scripts/fullcell_priors_kim57/extract_prior_table.jl from syn3a-ensemble $(SYN3A_PIN) and Minimal_Cell $(MINIMAL_CELL_COMMIT). Do not edit by hand.")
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
    mismatched = trace_values!(rows, syn3a, mc)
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
    kinds = ["Minimal_Cell CME_ODE/program/" => "program line", "SBtab " => "SBtab table"]
    for (pre, label) in kinds
        println("  value source, ", rpad(label, 13), count(r -> startswith(r.value_source, pre), rows))
    end
    println("  of the program lines, matched by value only: ", count(r -> occursin("matched by value", r.value_source), rows))
    isempty(mismatched) || println("  a last call that does not give the published value (", length(mismatched), "):\n    ", join(mismatched, "\n    "))
    println("wrote ", out)
    println("sha256: ", bytes2hex(sha256(read(out))))
end

main()
