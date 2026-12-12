# The full syn3A model's process blocks (KIM-261): the model definition (`model.jl`)
# cut into the processes the published model is built from, each with its reactions,
# its share of the 838 named constants, its typed edges and its declared reductions.
# The mean field (`../mean_field/`) and the native engine (`../engine/`) both run on
# the definition the blocks partition.
#
# Every assignment follows a rule over the tables; nothing is listed reaction by reaction:
#   - a CME reaction's block is the cost counter it produces (`inventory.md`'s rate
#     families), or else a name rule on the species it moves (DnaA and ssDNA sites at the
#     origin, the synthetases' complexes, the amino-acid cost payments). A reaction that
#     matches no rule, or more than one, is an error, and the test pins each block's size,
#     so a reworded export that moves a reaction shows up there;
#   - every ODE reaction is metabolism;
#   - a named constant belongs to the block whose rates read it: a CME constant through
#     the rate DAG's `param` leaves, an ODE constant through its `K__i` token in the
#     fluxes. A constant read by two blocks would belong to both, which the test
#     `test/syn3a/engine/test_syn3a_blocks.jl` refuses;
#   - the edges are generated, and they declare: the counts a block's rate constants
#     read (RateConstantEdge), the cost counters it accrues and what paying them moves
#     (DeferredCounterEdge), the species it moves that another block or the ODE also
#     moves (MassEdge), the protein counts metabolism's enzyme levels read
#     (CatalyticEdge), and the membrane proteins whose counts set the area, on the block
#     that owns them: translocation, or metabolism for the two ODE species (ptsg,
#     ptsg_P) (VolumeEdge). They do not declare a propensity's mass-action read of
#     another block's species (a gene in transcription, an mRNA in translation), nor the
#     lipids' share of the area, which the writeback computes from metabolism's counts.
#
# Growth has no reaction and no named constant: the surface area and the volume follow
# from the lipid and membrane-protein counts at each hook. The published model has no
# division: the volume stops at 6.70e-17 L (`SYN3A_V_CAP`).

"""
    Syn3ABlock

One process block of the full syn3A model.

- `name`, `description`.
- `cme_reactions`, `ode_reactions`: its reactions, as indices into the CME reaction
  table and the ODE flux table.
- `params`: its named constants, as indices into `syn3a_param_names`.
- `edges`: its declared couplings, as `CouplingEdge`s (what is declared and what is
  not: this file's header).
- `reductions`: what it departs from the published model in (none of the blocks
  does: the engine's own departures are `route_declarations(::Syn3AEngine)`'s).
"""
struct Syn3ABlock
    name::Symbol
    description::String
    cme_reactions::Vector{Int}
    ode_reactions::Vector{Int}
    params::Vector{Int}
    edges::Vector{CouplingEdge}
    reductions::Vector{ReductionLabel}
end

# The blocks, in order, and what each is. A CME reaction's class decides its block.
const SYN3A_BLOCKS = (
    (:transcription, "RNA polymerase making each gene's mRNA, tRNA and rRNA; produces ATP_trsc"),
    (:translation, "ribosomes making each protein from its mRNA; produces ATP_translat and the amino-acid costs"),
    (:mrna_degradation, "the degradosome breaking each mRNA down; produces ATP_mRNAdeg and the NMP counters"),
    (:translocation, "membrane proteins inserted from the cytoplasm; produces ATP_transloc"),
    (:replication, "chromosome replication: DnaA binding at the origin, then each gene copied; produces ATP_DNArep"),
    (:trna_charging, "the aminoacyl-tRNA synthetases' cycles, each charging its tRNA from ATP and its amino acid"),
    (:aa_cost_payment, "translation's amino-acid costs paid from the charged-tRNA pools, returning uncharged tRNA"),
    (:metabolism, "the 175 ODE fluxes, every 1 s at the hook, with the 805 named ODE constants"),
    (:growth, "the surface area and the volume, from the lipids and the membrane proteins at each hook"),
)

# The cost counter a reaction class produces (inventory.md's rate families).
const _SYN3A_BLOCK_COUNTERS = ("ATP_trsc" => :transcription, "ATP_translat" => :translation,
                               "ATP_mRNAdeg" => :mrna_degradation, "ATP_transloc" => :translocation,
                               "ATP_DNArep" => :replication)

_syn3a_dnaa_species(s) = occursin("ssDNA", s) || occursin("Affinity_", s)
_syn3a_synthetase_species(s) = occursin(r"^JCVISYN3A_\d+_ATP", s) || startswith(s, "glutrnagln_enz")

"""
    syn3a_reaction_block(m, j) -> Symbol

The block of CME reaction `j`, read off what it reads and changes. Throws if no rule
matches, or more than one does.
"""
function syn3a_reaction_block(m::Syn3AModel, j::Integer)
    changed = Dict(m.names[m.row[e]] => m.coef[e] for e in m.ptr[j]:(m.ptr[j + 1] - 1))
    species = union(keys(changed), (m.names[m.ra[j]],), m.rb[j] > 0 ? (m.names[m.rb[j]],) : ())
    hits = Symbol[]
    for (c, b) in _SYN3A_BLOCK_COUNTERS
        get(changed, c, 0.0) > 0 && push!(hits, b)
    end
    any(_syn3a_dnaa_species, species) && push!(hits, :replication)
    any(_syn3a_synthetase_species, species) && push!(hits, :trna_charging)
    get(changed, "FMET_cost_paid", 0.0) > 0 && push!(hits, :aa_cost_payment)
    hits = unique(hits)
    length(hits) == 1 || error("CME reaction $j matches $(isempty(hits) ? "no block" : join(hits, ", ")): " *
                               "reads $(m.names[m.ra[j]])$(m.rb[j] > 0 ? ", " * m.names[m.rb[j]] : ""), " *
                               "changes $(join(keys(changed), ", "))")
    return only(hits)
end

"The count species a DAG's nodes below `root` read, and the named CME constants (indices)."
function _syn3a_dag_leaves(d::Syn3ADAG, roots)
    counts, params = Set{Int}(), Set{Int}()
    seen = falses(length(d.op))
    stack = collect(Int, roots)
    while !isempty(stack)
        i = pop!(stack)
        seen[i] && continue
        seen[i] = true
        d.op[i] === :count && push!(counts, d.cnt[i])
        d.op[i] === :param && push!(params, d.par[i])
        append!(stack, d.args[i])
    end
    return counts, params
end

"The `k[i]` each flux expression reads."
function _syn3a_flux_constants(ex, acc = Set{Int}())
    if ex isa Expr
        if ex.head == :ref && ex.args[1] === :k
            push!(acc, ex.args[2])
        else
            foreach(a -> _syn3a_flux_constants(a, acc), ex.args)
        end
    end
    return acc
end

"""
    syn3a_blocks(m = syn3a_model()) -> Vector{Syn3ABlock}

The process blocks of the full syn3A model, in `SYN3A_BLOCKS` order.
"""
function syn3a_blocks(m::Syn3AModel = syn3a_model())
    names = [b for (b, _) in SYN3A_BLOCKS]
    cls = [syn3a_reaction_block(m, j) for j in 1:m.nr]
    nk = length(m.k_names)
    ode_set = Set(m.ode_cme)
    surface = Set((m.i_cellsa, m.i_cellsa_lip, m.i_cellsa_prot, m.i_cellv))

    # Which blocks change each CME species (the ODE species are metabolism's: the hook
    # writes them back each second).
    changers = [Set{Symbol}() for _ in 1:m.n]
    for j in 1:m.nr, e in m.ptr[j]:(m.ptr[j + 1] - 1)
        push!(changers[m.row[e]], cls[j])
    end
    owner(i) = i in ode_set ? :metabolism : i in surface ? :growth :
               length(changers[i]) == 1 ? only(changers[i]) : nothing
    sym(i) = Symbol(m.names[i])
    counters = Dict(c => (pool, ch) for (c, pool, ch) in m.pay)

    blocks = Syn3ABlock[]
    for (b, desc) in SYN3A_BLOCKS
        rx = findall(==(b), cls)
        edges = CouplingEdge[]
        params = Set{Int}()
        reads = Set{Int}()
        for j in rx
            c, p = _syn3a_dag_leaves(m.rate_dag, (m.rate_nodes[j],))
            union!(reads, c)
            union!(params, nk .+ collect(p))
        end
        for i in sort!(collect(reads))
            push!(edges, RateConstantEdge(species = sym(i), direction = :in, peer = owner(i)))
        end
        # What its reactions change: the counters it accrues (paid at the hook), and the
        # species it moves that another block, or the ODE, also moves.
        net = Dict{Int, Set{Int}}()
        for j in rx, e in m.ptr[j]:(m.ptr[j + 1] - 1)
            push!(get!(net, m.row[e], Set{Int}()), Int(sign(m.coef[e])))
        end
        for i in sort!(collect(keys(net)))
            if haskey(counters, i) && 1 in net[i]
                pool, ch = counters[i]
                for (r, d) in ch
                    r == i && continue
                    push!(edges, DeferredCounterEdge(species = sym(r), direction = d < 0 ? :in : :out,
                                                     peer = owner(r), counter = sym(i),
                                                     clip = pool == 0 ? :unclamped : :clamped_deficit_carried,
                                                     stoichiometry = abs(d)))
                end
            elseif i in ode_set || length(changers[i]) > 1
                for s in sort!(collect(net[i]))
                    push!(edges, MassEdge(species = sym(i), direction = s < 0 ? :in : :out,
                                          peer = i in ode_set ? :metabolism : nothing))
                end
            end
        end
        ode_rx = Int[]
        if b === :metabolism
            ode_rx = collect(1:size(m.S, 2))
            for e in _SYN3A_FLUX[1]
                union!(params, _syn3a_flux_constants(e))
            end
            # The enzyme levels the fluxes read, from the protein counts at each hook.
            for (k, node) in enumerate(m.enzyme_nodes)
                c, _ = _syn3a_dag_leaves(m.hook_dag, (node,))
                for i in sort!(collect(setdiff(c, surface)))
                    push!(edges, CatalyticEdge(species = sym(i), direction = :in, peer = owner(i),
                                               param_slot = Symbol("N__", node)))
                end
            end
        end
        push!(blocks, Syn3ABlock(b, desc, rx, ode_rx, sort!(collect(params)), edges, ReductionLabel[]))
    end
    # The membrane proteins set the area: each is declared by the block that owns it
    # (`VolumeEdge`'s contract): translocation, or metabolism for an ODE species. One
    # with no single owner is an error.
    at = Dict(b.name => b for b in blocks)
    for i in m.memprot
        b = owner(i)
        b === nothing && error("membrane protein $(m.names[i]) has no single owning block")
        push!(at[b].edges, VolumeEdge(species = sym(i), direction = :out))
    end
    return blocks
end
