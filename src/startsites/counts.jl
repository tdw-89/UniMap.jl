# ---- Counts of `unimap count`, as one matrix per column ----

const COUNT_COLUMNS = (:unique_positions, :unique_reads, :shared_positions, :shared_places, :shared_reads)

"""
One library's counts around the start sites of `gene_ids`. Each matrix has one column per gene and one row per
block of `blocks`; block 0 is the first `block_size` bp of the gene and block -1 ends at its start site.

A *position* is one read start on one strand, so a block has `2 * block_size`. `shared_reads` were counted at all
`shared_places` of the `shared_positions` together, so they belong to all copies jointly.
"""
struct BlockCounts
    gene_ids::Vector{String}
    block_size::Int
    blocks::UnitRange{Int}
    unique_positions::Matrix{Int32}
    unique_reads::Matrix{Int32}
    shared_positions::Matrix{Int32}
    shared_places::Matrix{Int32}
    shared_reads::Matrix{Int32}
end

Base.length(c::BlockCounts) = length(c.gene_ids)

function output_file(dir::AbstractString, name::AbstractString)
    path = joinpath(dir, name)
    isfile(path) || throw(ArgumentError("no $name in \"$dir\""))
    return path
end

"""
    load_block_counts(dir; reach=50_000, genes=nothing) -> BlockCounts

Load the output of `unimap count` within `reach` bp of each start site, for `genes` in the order given, or for all.
A block the scan did not cover reads as zero positions.
"""
function load_block_counts(dir::AbstractString; reach::Integer=50_000, genes::Union{Nothing,AbstractVector}=nothing)
    block_size = Int(TOML.parsefile(output_file(dir, "count.toml"))["count"]["block"])
    n_blocks = fld(Int(reach), block_size)
    n_blocks > 0 || throw(ArgumentError("`reach` is under one block ($block_size bp)"))
    blocks = -n_blocks:n_blocks-1
    t = U.read_table(output_file(dir, "block_counts.parquet"))
    gene_ids = genes === nothing ? unique(t.locus_id) : String.(genes)
    column_of = Dict(g => j for (j, g) in enumerate(gene_ids))
    rows = findall(i -> t.block[i] in blocks && haskey(column_of, t.locus_id[i]), eachindex(t.block))
    cells = [CartesianIndex(t.block[i] - first(blocks) + 1, column_of[t.locus_id[i]]) for i in rows]
    allunique(cells) || throw(ArgumentError("\"$dir\" repeats a gene's block"))
    absent = setdiff(gene_ids, t.locus_id)
    isempty(absent) || throw(ArgumentError("not in \"$dir\": $(join(first(absent, 5), ", "))"))
    matrices = map(COUNT_COLUMNS) do name
        m = zeros(Int32, length(blocks), length(gene_ids))
        m[cells] .= t[name][rows]
        m
    end
    return BlockCounts(gene_ids, block_size, blocks, matrices...)
end

"""Throw unless two libraries were counted over the same matches with the same settings, so that they can be divided."""
function check_comparable(a::BlockCounts, b::BlockCounts)
    all(f -> getfield(a, f) == getfield(b, f), (:gene_ids, :block_size, :blocks, :unique_positions, :shared_positions)) ||
        throw(ArgumentError("the libraries were not counted over the same matches with the same settings"))
    return nothing
end

"""Rows of `counts` that hold the given block numbers."""
block_rows(c::BlockCounts, blocks) = findall(in(blocks), c.blocks)

"""
    start_site_families(matches_dir, gene_ids; window=2000, exclude=String[]) -> Dict

Group genes that have a read in common in the first `window` bp of the gene. Returns `gene ID => family number`.
Genes of one family share (part of) their family average, so count it once. Reads with a match on a chromosome in
`exclude` are ignored.
"""
function start_site_families(dir::AbstractString, gene_ids::AbstractVector{<:AbstractString};
                             window::Integer=2000, exclude=String[])
    locus = Dict(l.id => l for l in U.read_loci(output_file(dir, "loci.tsv")))
    absent = filter(!in(keys(locus)), gene_ids)
    isempty(absent) || throw(ArgumentError("not in the matches: $(join(first(absent, 5), ", "))"))
    window_start(l) = l.strand == '-' ? l.gene_end0 - window : l.gene_start0
    starts = [window_start(locus[g]) for g in gene_ids]
    index = Dict(g => i for (i, g) in enumerate(gene_ids))
    # All windows are equally long, so sorting them by start is enough to find overlaps
    windows = Dict{String,Vector{Tuple{Int,Int}}}()
    for (i, g) in enumerate(gene_ids)
        push!(get!(() -> Tuple{Int,Int}[], windows, locus[g].chrom), (starts[i], i))
    end
    foreach(sort!, values(windows))

    parent = collect(eachindex(gene_ids))
    root(i) = (while parent[i] != i; i = parent[i] = parent[parent[i]]; end; i)
    s = U.read_table(joinpath(dir, "shared_places.parquet"))
    if s !== nothing
        excluded = Set(exclude)
        segment(k) = (s.locus_id[k], s.L[k], s.segment_start0[k])
        dropped = Set(segment(k) for k in eachindex(s.chrom) if s.chrom[k] in excluded)
        for k in eachindex(s.chrom)
            i = get(index, s.locus_id[k], 0)
            (i == 0 || segment(k) in dropped) && continue
            # The part of the segment inside the gene's window, then where that part also occurs
            from = max(0, starts[i] - s.segment_start0[k])
            stop = min(s.n_starts[k], starts[i] + window - s.segment_start0[k])
            stop > from || continue
            a, b = s.strand[k] == "+" ? (s.start0[k] + from, s.start0[k] + stop) : (s.start0[k] - stop + 1, s.start0[k] - from + 1)
            v = get(windows, s.chrom[k], Tuple{Int,Int}[])
            for q in searchsortedfirst(v, a - window + 1; by=first):searchsortedlast(v, b - 1; by=first)
                parent[root(v[q][2])] = root(i)
            end
        end
    end
    number = Dict{Int,Int}()
    return Dict(String(g) => get!(number, root(i), length(number) + 1) for (i, g) in enumerate(gene_ids))
end
