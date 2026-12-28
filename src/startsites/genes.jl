# ---- Which genes: those whose start site is hard to see, and ordinary genes to compare them with ----

# target: to estimate, and to test the model on; visible: to estimate only, its start site can be seen as it is;
# ordinary: defines level 1; fit: ordinary, but only used to fit the model
const GENE_KINDS = ("target", "visible", "ordinary", "fit")
const SELECTIONS = ("recent", "hidden", "all")
const GENE_COLUMNS = [:gene, :kind, :chrom, :start0, :end0, :strand, :dS, :closest]

parse_ds(x) = (v = x === missing ? nothing : tryparse(Float64, x); v === nothing || isnan(v) ? nothing : v)

"""
    read_paralogs(path, annotation=nothing; ds_columns=["tree_dS"]) -> DataFrame

Read pairs of paralogs from a CSV with `gene_a`, `gene_b` and dS columns. The dS of a pair is the first of
`ds_columns` that holds a number. With an [`Annotation`](@ref), the table may name proteins or transcripts instead of
genes. Returns `gene_a`, `gene_b` (as locus IDs, so without NCBI's `gene-`) and `dS`. Leaves out pairs without a dS,
and pairs with an ID that the annotation doesn't have or that belongs to several genes.
"""
function read_paralogs(path::AbstractString, ann::Union{Nothing,U.Annotation}=nothing; ds_columns=["tree_dS"])
    t = CSV.read(path, DataFrame; types=String)
    absent = setdiff([["gene_a", "gene_b"]; ds_columns], names(t))
    isempty(absent) || throw(ArgumentError("$path has no column $(join(absent, ", "))"))
    name(x) = begin
        x === missing && return nothing
        (ann === nothing || haskey(ann.genes, x)) && return U.locus_id_from_gene(x)
        genes = get(ann.aliases, x, ())
        return length(genes) == 1 ? U.locus_id_from_gene(only(genes)) : nothing
    end
    pairs = NamedTuple{(:gene_a, :gene_b, :dS),Tuple{String,String,Float64}}[]
    for r in eachrow(t)
        a, b = name(r.gene_a), name(r.gene_b)
        (a === nothing || b === nothing || a == b) && continue
        ds = nothing
        for c in ds_columns
            ds = parse_ds(r[c])
            ds === nothing || break
        end
        ds === nothing || push!(pairs, (gene_a=a, gene_b=b, dS=ds))
    end
    isempty(pairs) && throw(ArgumentError("$path has no usable pairs" * (ann === nothing ? "" : "; do its IDs match the annotation?")))
    return DataFrame(pairs)
end

"""Each gene's closest paralog: `gene => (dS, paralog)`."""
function closest_paralogs(pairs::DataFrame)
    closest = Dict{String,Tuple{Float64,String}}()
    for r in eachrow(pairs), (x, y) in ((r.gene_a, r.gene_b), (r.gene_b, r.gene_a))
        (!haskey(closest, x) || r.dS < closest[x][1]) && (closest[x] = (r.dS, y))
    end
    return closest
end

"""
    pick_genes(annotation::Annotation, pairs; start_unique=nothing, all=false, max_ds=0.005, max_unique=0.9,
               ordinary_min_ds=0.05, n_ordinary=1500, seed=1, exclude_chroms=String[])

Choose the genes of a study from [`read_paralogs`](@ref) pairs:
- `target`: the closest paralog has dS below `max_ds`. Or, given `start_unique`, the share of every protein-coding gene's
  start site that is unique ([`start_uniqueness`](@ref)): that share is below `max_unique`, whatever the dS.
- `ordinary`: `n_ordinary` random protein-coding genes without a paralog under dS `ordinary_min_ds`, and not a target. They
  define what level 1 means, so they should have nothing in common with the targets.
- `visible`, with `all=true`: all other protein-coding genes.
"""
function pick_genes(ann::U.Annotation, pairs::DataFrame; start_unique::Union{Nothing,AbstractDict}=nothing, all::Bool=false, max_ds::Real=0.005,
                    max_unique::Real=0.9, ordinary_min_ds::Real=0.05, n_ordinary::Integer=1500, seed::Integer=1, exclude_chroms=String[])
    max_ds <= ordinary_min_ds || throw(ArgumentError("ordinary_min_ds must not be below max_ds"))
    all && start_unique === nothing && throw(ArgumentError("picking all genes needs start_unique, to tell which are targets"))
    closest = closest_paralogs(pairs)
    id_of = annotation_ids(ann)
    coding = protein_coding(ann, id_of)
    kept(g) = !(ann.genes[id_of[g]].chrom in exclude_chroms)
    known = [g for g in keys(closest) if haskey(id_of, g)]
    length(known) < length(closest) / 2 &&
        throw(ArgumentError("only $(length(known)) of $(length(closest)) genes with paralogs are in the annotation; do the IDs match?"))
    if start_unique === nothing
        targets = sort!([g for g in known if closest[g][1] < max_ds && kept(g)])
        isempty(targets) && throw(ArgumentError("no gene has a paralog with dS below $max_ds"))
    else
        targets = [g for g in coding if kept(g) && start_unique[g] < max_unique]
        isempty(targets) && throw(ArgumentError("every start site is at least $(round(Int, 100max_unique))% unique"))
    end
    pool = [g for g in coding if kept(g) && (!haskey(closest, g) || closest[g][1] >= ordinary_min_ds)]
    ordinary = setdiff(shuffle!(Xoshiro(seed), pool), targets)[1:min(n_ordinary, end)]
    visible = all ? setdiff(filter(kept, coding), targets, ordinary) : String[]
    row(g, kind) = begin
        r = ann.genes[id_of[g]]
        ds, other = get(closest, g, (missing, missing))
        (; gene=g, kind, chrom=r.chrom, start0=r.start0, end0=r.end0, strand=string(r.strand == '-' ? '-' : '+'), dS=ds, closest=other)
    end
    return DataFrame([row.(targets, "target"); row.(visible, "visible"); row.(ordinary, "ordinary")])
end

"""Locus ID => annotation ID, for all genes."""
function annotation_ids(ann::U.Annotation)
    ids = Dict{String,String}()
    for g in sort!(collect(keys(ann.genes)))
        get!(ids, U.locus_id_from_gene(g), g)
    end
    return ids
end

"""Locus IDs of the protein-coding genes, sorted."""
function protein_coding(ann::U.Annotation, id_of=annotation_ids(ann))
    isempty(ann.biotypes) && throw(ArgumentError("the annotation doesn't say which genes are protein-coding " *
        "(no gene_biotype, biotype or gene_type); give a gene table instead"))
    return sort!([g for (g, id) in id_of if get(ann.biotypes, id, "") == "protein_coding"])
end

"""
    start_uniqueness(annotation, fasta; read_length, window=1000, exclude_chroms=String[]) -> Dict

The share of possible reads within `window` bp of each protein-coding gene's start site that fit nowhere else in the genome.
"""
function start_uniqueness(ann::U.Annotation, fa::U.IndexedFasta; read_length::Integer, window::Integer=1000, exclude_chroms=String[])
    id_of = annotation_ids(ann)
    loci = U.Locus[]
    for g in protein_coding(ann, id_of)
        r = ann.genes[id_of[g]]
        r.chrom in exclude_chroms && continue
        haskey(fa, r.chrom) || throw(ArgumentError("gene $g is on $(r.chrom), which is not in the genome"))
        site = r.strand == '-' ? r.end0 : r.start0
        a, b = max(0, site - window), min(U.chrom_length(fa, r.chrom), site + window)
        push!(loci, U.Locus(g, r.chrom, a, b, '+', a, b, g, "", ""))
    end
    isempty(loci) && throw(ArgumentError("no protein-coding genes"))
    summary = mktempdir(dir -> U.find_matches(fa, loci, dir; read_lengths=[read_length], flank=0, checksum=false).summary)
    return Dict(summary.locus_id .=> summary.n_unique ./ summary.n_starts)
end

"""
    read_gene_table(path) -> DataFrame

Read a gene table (TSV) with at least `gene`, `kind`, `chrom`, `start0`, `end0` and `strand`. `kind` is `target`,
`visible`, `ordinary` or `fit` (see `GENE_KINDS`).
"""
function read_gene_table(path::AbstractString)
    t = CSV.read(path, DataFrame; delim='\t', types=Dict(:gene => String, :kind => String, :chrom => String, :strand => String, :closest => String),
                 validate=false)
    absent = setdiff(GENE_COLUMNS[1:6], propertynames(t))
    isempty(absent) || throw(ArgumentError("$path has no column $(join(absent, ", "))"))
    for c in (:dS, :closest)
        hasproperty(t, c) || (t[!, c] .= missing)
    end
    odd = setdiff(t.kind, GENE_KINDS)
    isempty(odd) || throw(ArgumentError("$path: unknown kind $(join(odd, ", ")); use $(join(GENE_KINDS, ", "))"))
    allunique(t.gene) || throw(ArgumentError("$path repeats a gene"))
    return t[:, GENE_COLUMNS]
end

"""
The genes as loci for [`find_matches`](@ref), without flanks. Only the first `len` bp of each gene count as locus, because
shared reads further in are not used, and listing where they also fit is most of the work.
"""
function gene_loci(genes::DataFrame, len::Integer)
    return map(eachrow(genes)) do g
        a, b = g.strand == "-" ? (max(g.start0, g.end0 - len), g.end0) : (g.start0, min(g.end0, g.start0 + len))
        U.Locus(g.gene, g.chrom, a, b, only(g.strand), g.start0, g.end0, g.gene, "", "")
    end
end
