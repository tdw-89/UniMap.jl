# ---- Which genes: recent duplicates, and ordinary genes to compare them with ----

const GENE_KINDS = ("duplicate", "ordinary", "fit")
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
    pick_genes(annotation::Annotation, pairs; max_ds=0.005, ordinary_min_ds=0.05, n_ordinary=1500, seed=1, exclude_chroms=String[])

Choose the genes of a study from [`read_paralogs`](@ref) pairs:
- `duplicate`: the closest paralog has dS below `max_ds`.
- `ordinary`: `n_ordinary` random protein-coding genes without a paralog under dS `ordinary_min_ds`. They define what
  level 1 means, so they should have nothing in common with the duplicates.
"""
function pick_genes(ann::U.Annotation, pairs::DataFrame; max_ds::Real=0.005, ordinary_min_ds::Real=0.05,
                    n_ordinary::Integer=1500, seed::Integer=1, exclude_chroms=String[])
    max_ds <= ordinary_min_ds || throw(ArgumentError("ordinary_min_ds must not be below max_ds"))
    isempty(ann.biotypes) && throw(ArgumentError("the annotation doesn't say which genes are protein-coding " *
        "(no gene_biotype, biotype or gene_type); give a gene table instead"))
    closest = closest_paralogs(pairs)
    id_of = Dict{String,String}()                                   # locus ID => annotation ID
    for g in sort!(collect(keys(ann.genes)))
        get!(id_of, U.locus_id_from_gene(g), g)
    end
    kept(g) = !(ann.genes[id_of[g]].chrom in exclude_chroms)
    known = [g for g in keys(closest) if haskey(id_of, g)]
    length(known) < length(closest) / 2 &&
        throw(ArgumentError("only $(length(known)) of $(length(closest)) genes with paralogs are in the annotation; do the IDs match?"))
    duplicates = sort!([g for g in known if closest[g][1] < max_ds && kept(g)])
    isempty(duplicates) && throw(ArgumentError("no gene has a paralog with dS below $max_ds"))
    pool = sort!([g for (g, id) in id_of if get(ann.biotypes, id, "") == "protein_coding" && kept(g) &&
                  (!haskey(closest, g) || closest[g][1] >= ordinary_min_ds)])
    ordinary = shuffle!(Xoshiro(seed), pool)[1:min(n_ordinary, end)]
    row(g, kind) = begin
        r = ann.genes[id_of[g]]
        ds, other = get(closest, g, (missing, missing))
        (; gene=g, kind, chrom=r.chrom, start0=r.start0, end0=r.end0, strand=string(r.strand == '-' ? '-' : '+'), dS=ds, closest=other)
    end
    return DataFrame([row.(duplicates, "duplicate"); row.(ordinary, "ordinary")])
end

"""
    read_gene_table(path) -> DataFrame

Read a gene table (TSV) with at least `gene`, `kind`, `chrom`, `start0`, `end0` and `strand`. `kind` is `duplicate`,
`ordinary`, or `fit` for ordinary genes that are only used to fit the model.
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

"""The genes as loci without flanks, for [`find_matches`](@ref)."""
gene_loci(genes::DataFrame) =
    [U.Locus(g.gene, g.chrom, g.start0, g.end0, only(g.strand), g.start0, g.end0, g.gene, "", "") for g in eachrow(genes)]
