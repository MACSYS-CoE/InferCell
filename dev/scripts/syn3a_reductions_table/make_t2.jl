# T2 (KIM-240): the full syn3A cell's declared reductions, as a LaTeX table generated
# from the code and the cited notes.
#
# Rows come from three places, each row with a citation the script checks:
#   - the live `route_declarations` of the whole-cell mean field (KIM-233) and of the
#     native engine (KIM-261), each cited at the file:line of its `ReductionLabel`;
#   - `note_rows.tsv` beside this script: KIM-177's inventory and the route comparison's
#     §2.1, each cited at a note section whose text must hold the row's anchor;
#   - the prior table (KIM-57, `src/organisms/syn3a/data/prior_table.tsv`) for the
#     glycolytic constants, counted from its columns and checked against its README.
# The script stops on a row without a citation, a citation it cannot find, a note row
# that names no code label, or a count that disagrees between the sources.
#
# Run from the repository root, with test/julia_env.sh sourced:
#   julia --project=. dev/scripts/syn3a_reductions_table/make_t2.jl \
#         paper/tables/t2_fullcell_reductions.tex
# The output holds no date, host or commit, so a rerun at the same tree is byte-identical.

using InferCell

const REPO = rstrip(normpath(joinpath(@__DIR__, "..", "..", "..")), '/')
const NOTES = joinpath(@__DIR__, "note_rows.tsv")
const PRIOR = "src/organisms/syn3a/data/prior_table.tsv"
const PRIOR_README = "src/organisms/syn3a/data/README.md"
const GLYCOLYSIS = "src/organisms/coreA/data/central_glycolysis.tsv"

rstrip(normpath(pkgdir(InferCell)), '/') == REPO ||
    error("InferCell is loaded from $(pkgdir(InferCell)), not from $REPO; run with --project=.")

readrel(path) = readlines(joinpath(REPO, path))

# ---------------------------------------------------------------------------------------
# Citations

struct Cite
    path::String
    where::String      # "§2.1" or ":263"
end

# The lines of section `sec` of a markdown file: from its numbered heading to the next
# heading of the same or a higher level.
function section_lines(path, sec)
    lines = readrel(path)
    re = Regex("^(#+) \\Q" * sec * "\\E[. ]")
    hits = [(i, length(m.captures[1])) for (i, l) in enumerate(lines)
            for m in (match(re, l),) if m !== nothing]
    length(hits) == 1 || error("$path: $(length(hits)) headings for section $sec")
    i0, level = only(hits)
    stop = findnext(l -> occursin(Regex("^#{1,$level} "), l), lines, i0 + 1)
    return lines[i0:(stop === nothing ? end : stop - 1)]
end

# One citation, `path§section@anchor` or `path:line@anchor`, checked: the file exists and
# the anchor is in that section or on that line.
function parse_cite(s)
    s = strip(s)
    m = match(r"^([^§:@]+)§([\d.]+)@(.+)$", s)
    if m !== nothing
        path, sec, anchor = m.captures
        any(l -> occursin(anchor, l), section_lines(path, sec)) ||
            error("$path §$sec does not hold \"$anchor\"")
        return Cite(path, "§" * sec)
    end
    m = match(r"^([^§:@]+):(\d+)@(.+)$", s)
    m === nothing && error("not a citation: \"$s\"")
    path, line, anchor = m.captures
    lines = readrel(path)
    n = parse(Int, line)
    n <= length(lines) && occursin(anchor, lines[n]) ||
        error("$path:$n does not hold \"$anchor\"")
    return Cite(path, ":" * line)
end

# ---------------------------------------------------------------------------------------
# Rows

struct Row
    route::Symbol            # :meanfield, :engine, :prior
    category::String         # "" for a row that is not a departure
    subject::String
    text::String
    cites::Vector{Cite}
end

# The code's labels, each cited at the line of its `ReductionLabel(:category, :subject`.
function code_rows(route, obj)
    meth = which(route_declarations, (typeof(obj),))
    m = match(r"/(src/.*)$", String(meth.file))
    m === nothing && error("route_declarations for $(typeof(obj)) is not under src/")
    path = String(m.captures[1])
    lines = readrel(path)
    rows = Row[]
    for l in route_declarations(obj)
        key = "ReductionLabel(:$(l.category), :$(l.subject),"
        at = findall(x -> occursin(key, x), lines)
        length(at) == 1 || error("$path: $(length(at)) lines hold $key")
        push!(rows, Row(route, String(l.category), String(l.subject),
                        replace(l.description, r"\s+" => " "), [Cite(path, ":$(only(at))")]))
    end
    return rows
end

function read_notes()
    lines = filter(l -> !startswith(l, "#") && !isempty(strip(l)), readlines(NOTES))
    header = split(lines[1], '\t')
    header == ["id", "kind", "route", "category", "subject", "reactions", "text", "cites"] ||
        error("note_rows.tsv: unexpected header $header")
    out = NamedTuple[]
    for l in lines[2:end]
        f = split(l, '\t')
        length(f) == 8 || error("note_rows.tsv: $(length(f)) fields in \"$l\"")
        d = (; zip(Symbol.(header), String.(f))...)
        isempty(strip(d.cites)) && error("note row $(d.id) has no citation")
        d.kind in ("row", "xref", "closed") || error("note row $(d.id): kind $(d.kind)")
        d.route in ("meanfield", "engine") || error("note row $(d.id): route $(d.route)")
        if d.kind == "row"
            Symbol(d.category) in InferCell.REDUCTION_CATEGORIES ||
                error("note row $(d.id): category $(d.category) is not a reduction category")
        end
        push!(out, (; d..., parsed = [parse_cite(c) for c in split(d.cites, " ; ")]))
    end
    allunique(r.id for r in out) || error("note_rows.tsv: a repeated id")
    return out
end

# ---------------------------------------------------------------------------------------
# The glycolytic constants, from the prior table

function read_sbtab(path)
    lines = filter(l -> !startswith(l, "!!") && !startswith(l, "%"), readrel(path))
    header = [lstrip(h, '!') for h in split(lines[1], '\t')]
    return [Dict(zip(header, split(l, '\t'))) for l in lines[2:end] if !isempty(l)]
end

function glycolysis()
    rows = read_sbtab(PRIOR)
    length(rows) == 838 || error("$PRIOR: $(length(rows)) rows, not 838")
    dep = filter(r -> startswith(r["CorrectedSource"], "coreA central_glycolysis.tsv"), rows)
    all(r -> isempty(r["CorrectedValue"]) == isempty(r["CorrectedSource"]), rows) ||
        error("$PRIOR: a CorrectedValue without a CorrectedSource, or the reverse")
    count(r -> !isempty(r["CorrectedValue"]), rows) == length(dep) ||
        error("$PRIOR: a CorrectedValue that is not glycolysis's")
    # The full cell runs the published value: the prior is centred on it.
    all(r -> parse(Float64, r["Centre"]) == parse(Float64, r["Default"]), dep) ||
        error("$PRIOR: a glycolytic row whose prior centre is not its published value")
    ppp = filter(r -> occursin(r"^Minimal_Cell CME_ODE/program/PPP_patch\.py:\d+$", r["ValueSource"]), dep)
    qty = filter(r -> occursin(r"^SBtab \S+ Quantity ", r["ValueSource"]), dep)
    length(ppp) + length(qty) == length(dep) || error("$PRIOR: a glycolytic ValueSource of another kind")
    nkm = count(r -> startswith(r["Key"], "Km"), dep)
    nkcat = count(r -> startswith(r["Key"], "kcat"), dep)
    nkm + nkcat == length(dep) || error("$PRIOR: a glycolytic row that is neither Km nor kcat")
    nppp_km = count(r -> startswith(r["Key"], "Km"), ppp)

    # The reduced model's extract: its kinetic rows are kcat* and km_*.
    ids = [first(split(l, '\t')) for l in readrel(GLYCOLYSIS)
           if !startswith(l, "!") && !startswith(l, "%") && !isempty(l)]
    nkin = count(id -> startswith(id, "kcat") || startswith(id, "km_"), ids)

    # The prior table's README states these counts; they must agree.
    text = replace(join(readrel(PRIOR_README), " "), r"\s+" => " ")
    m1 = match(r"departs from the balanced Mode on (\d+) of those (\d+)\*\*: (\d+) Km and (\d+) kcat", text)
    m2 = match(r"Of the (\d+) published values, (\d+) come from the `Quantity` layer and (\d+) from `PPP_patch\.py`", text)
    m3 = match(r"hand-sets (\d+) glycolytic constants, (\d+) Km and (\d+) kcat", text)
    (m1 === nothing || m2 === nothing || m3 === nothing) && error("$PRIOR_README: a count sentence has changed")
    readme = parse.(Int, vcat(m1.captures, m2.captures, m3.captures))
    ours = [length(dep), nkin, nkm, nkcat, length(dep), length(qty), length(ppp),
            length(ppp), nppp_km, length(ppp) - nppp_km]
    readme == ours || error("$PRIOR_README states $readme; the tables give $ours")

    head = findall(l -> l == "## Glycolysis, against the reduced model", readrel(PRIOR_README))
    length(head) == 1 || error("$PRIOR_README: no single glycolysis section")

    text = "the full cell runs the published glycolytic constants (the prior is centred on " *
           "them), so it does not depart here. The published values depart from the " *
           "balanced Mode of their own source on $(length(dep)) of its $nkin kinetic " *
           "constants ($nkm Km, $nkcat kcat): $(length(qty)) from its Quantity layer and " *
           "$(length(ppp)) set by PPP_patch.py after the file is read. The reduced model " *
           "runs the Mode. Each is listed in the table below"
    row = Row(:prior, "", "glycolytic_constants", text,
              [Cite(PRIOR, " (ValueSource, CorrectedValue)"), Cite(PRIOR_README, ":$(only(head))")])
    return row, dep
end

# ---------------------------------------------------------------------------------------
# LaTeX

const UNICODE = Dict(
    '×' => "\\ensuremath{\\times}", '·' => "\\ensuremath{\\cdot}", '≫' => "\\ensuremath{\\gg}",
    '−' => "\\ensuremath{-}", 'κ' => "\\ensuremath{\\kappa}", 'θ' => "\\ensuremath{\\theta}",
    '≤' => "\\ensuremath{\\le}", '≥' => "\\ensuremath{\\ge}", '→' => "\\ensuremath{\\to}",
    '–' => "--", '—' => "---", '’' => "'", '§' => "\\S{}")
const SUPER = Dict(zip("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", ["0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "\\ensuremath{-}"]))

function tex(s::AbstractString)
    out = IOBuffer()
    chars = collect(s)
    i = 1
    while i <= length(chars)
        c = chars[i]
        if haskey(SUPER, c)
            j = i
            while j <= length(chars) && haskey(SUPER, chars[j])
                j += 1
            end
            print(out, "\\textsuperscript{", join(SUPER[x] for x in chars[i:(j - 1)]), "}")
            i = j
            continue
        elseif c in "&%\$#_{}"
            print(out, '\\', c)
        elseif c == '\\'
            print(out, "\\textbackslash{}")
        elseif c == '^'
            print(out, "\\textasciicircum{}")
        elseif c == '~'
            print(out, "\\textasciitilde{}")
        elseif haskey(UNICODE, c)
            print(out, UNICODE[c])
        elseif isascii(c)
            print(out, c)
        else
            error("no LaTeX for '$c' (U+$(uppercase(string(UInt32(c), base = 16)))) in \"$s\"")
        end
        i += 1
    end
    return String(take!(out))
end

# Each cited file is named in the table by a short key, spelled out in the caption.
const KEYS = (
    ("MF", "src/organisms/syn3a/mean_field/whole_cell.jl"),
    ("EN", "src/organisms/syn3a/engine/declarations.jl"),
    ("NC", "dev/notes/2026-11-26-kim177-nonclosure/README.md"),
    ("RC", "dev/notes/2026-11-27-route-comparison/README.md"),
    ("PT", PRIOR),
    ("PR", PRIOR_README))

function key(path)
    at = findfirst(k -> k[2] == path, KEYS)
    at === nothing && error("no short key for $path; add one to KEYS")
    return KEYS[at][1]
end

texpath(s) = "\\texttt{" * replace(tex(s), "/" => "/\\allowbreak{}", "-" => "-\\allowbreak{}") * "}"
# A name that may break after each underscore.
texname(s) = "\\texttt{" * replace(tex(s), "\\_" => "\\_\\allowbreak{}") * "}"
texcite(c::Cite) = key(c.path) * (startswith(c.where, ":") ? "" : "~") * tex(strip(c.where))

function texrow(io, r::Row)
    cat = isempty(r.category) ? "---" : tex(replace(r.category, "_" => " "))
    println(io, texname(r.subject), " & ", cat, " & ", tex(r.text), ". & ",
            join(texcite.(r.cites), "; "), " \\\\")
end

const GROUPS = (
    (:meanfield, "The inference description: the whole-cell mean field (KIM-233)"),
    (:engine, "The forward engine (KIM-261); each is SpeedyCell's, and the engine departs from SpeedyCell in nothing"),
    (:prior, "The glycolytic constants (KIM-57's prior table)"),
    (:closed, "Checked, and not departures of the inference description"))

# The main table is split in two floats, the mean field and the rest, so each fits a page.
const PARTS = ((:a, (:meanfield,)), (:b, (:engine, :prior, :closed)))

function write_table(io, groups, dep)
    println(io, "%% Generated by dev/scripts/syn3a_reductions_table/make_t2.jl (KIM-240). Do not edit.")
    for (part, keys) in PARTS
        println(io, "\\begin{table*}")
        println(io, "\\centering\\scriptsize")
        if part == :a
            println(io, "\\caption{Declared reductions of the full syn3A cell: every departure from the ",
                    "published model (Minimal\\_Cell at db048ac) in the inference description and in ",
                    "the forward engine (continued in Table~\\ref{tab:t2-reductions-b}). Rows come from ",
                    "each route's \\texttt{route\\_declarations} and from the notes cited; each cites ",
                    "the line or section it comes from: ",
                    join(("$k, " * texpath(p) for (k, p) in KEYS), "; "), ".}")
        else
            println(io, "\\caption{Declared reductions of the full syn3A cell, continued from ",
                    "Table~\\ref{tab:t2-reductions-a}, with its keys to the sources.}")
        end
        println(io, "\\label{tab:t2-reductions-$part}")
        println(io, "\\begin{tabular}{@{}>{\\raggedright\\arraybackslash}p{0.15\\textwidth}",
                ">{\\raggedright\\arraybackslash}p{0.08\\textwidth}",
                ">{\\raggedright\\arraybackslash}p{0.57\\textwidth}",
                ">{\\raggedright\\arraybackslash}p{0.12\\textwidth}@{}}")
        println(io, "\\toprule")
        println(io, "Subject & Category & Departure & Source \\\\")
        for (key, title) in GROUPS
            key in keys || continue
            println(io, "\\midrule")
            println(io, "\\multicolumn{4}{@{}l}{\\textit{", tex(title), "}} \\\\")
            for r in groups[key]
                texrow(io, r)
            end
        end
        println(io, "\\bottomrule")
        println(io, "\\end{tabular}")
        println(io, "\\end{table*}")
        println(io)
    end
    println(io, "\\begin{table}")
    println(io, "\\centering\\scriptsize")
    println(io, "\\caption{The $(length(dep)) glycolytic constants whose published value departs ",
            "from the balanced Mode of their source. The full cell runs the published value; the ",
            "reduced model runs the Mode. From \\texttt{", tex(PRIOR), "}.}")
    println(io, "\\label{tab:t2-glycolysis}")
    println(io, "\\setlength{\\tabcolsep}{3pt}")
    println(io, "\\begin{tabular}{@{}llll@{}}")
    println(io, "\\toprule")
    println(io, "Constant & Published & Set by & Mode \\\\")
    println(io, "\\midrule")
    for r in dep
        src = startswith(r["ValueSource"], "Minimal_Cell") ?
              "PPP_patch.py:" * last(split(r["ValueSource"], ':')) : "Quantity layer"
        println(io, "\\texttt{", tex(r["ID"]), "} & ", r["Default"], " & ", tex(src), " & ",
                r["CorrectedValue"], " \\\\")
    end
    println(io, "\\bottomrule")
    println(io, "\\end{tabular}")
    println(io, "\\end{table}")
end

function main(out)
    M = syn3a_model()
    mf = InferCell.build_syn3a_mean_field(M)
    eng = InferCell.syn3a_engine(M)

    groups = Dict(k => Row[] for (k, _) in GROUPS)
    append!(groups[:meanfield], code_rows(:meanfield, mf))
    append!(groups[:engine], code_rows(:engine, eng))

    notes = read_notes()
    for n in notes
        route = Symbol(n.route)
        if n.kind == "xref"
            at = findall(r -> r.subject == n.subject, groups[route])
            length(at) == 1 || error("note row $(n.id): no single $(n.route) label :$(n.subject)")
            append!(groups[route][only(at)].cites, n.parsed)
        end
    end
    for n in notes
        n.kind == "row" && push!(groups[Symbol(n.route)], Row(Symbol(n.route), n.category, n.subject, n.text, n.parsed))
        n.kind == "closed" && push!(groups[:closed], Row(:closed, "", n.subject, n.text, n.parsed))
    end

    # Every second-order reaction is in exactly one row.
    ntype2 = count(==(2), M.lm_type)
    nsum = sum(parse(Int, n.reactions) for n in notes if !isempty(n.reactions))
    nsum == ntype2 || error("the note rows cover $nsum second-order reactions; the model has $ntype2")

    grow, dep = glycolysis()
    push!(groups[:prior], grow)

    for (k, rs) in groups, r in rs
        isempty(r.cites) && error("row $(r.subject) has no citation")
    end

    open(out, "w") do io
        write_table(io, groups, dep)
    end
    nrows = sum(length, values(groups))
    println(stderr, "wrote $out: $nrows rows ($(length(groups[:meanfield])) mean field, ",
            "$(length(groups[:engine])) engine, $(length(groups[:prior])) prior table, ",
            "$(length(groups[:closed])) checked and not departures); $ntype2 second-order ",
            "reactions covered; $(length(dep)) glycolytic constants")
end

length(ARGS) == 1 || error("usage: make_t2.jl <output .tex>")
main(ARGS[1])
