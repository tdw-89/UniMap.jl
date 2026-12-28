# ---- Counting one library's reads in the unique and shared sequence that `matches` found ----
#
# A read is identified by the L-base window that starts at its 5' end, and by its strand. Reads that were
# trimmed by a few bases therefore still line up with the tables of `matches`. A read pair counts as one read,
# its read 1; the other end is not used.

"""What `find_matches` wrote for one read length. `lengths` holds the chromosome lengths of its reference."""
struct MatchTables{S<:NamedTuple}
    dir::String
    L::Int
    flank::Int
    loci::Vector{Locus}
    runs::Dict{String,Vector{Tuple{Int,Int}}}       # unique runs per chromosome, sorted
    shared::S
    shared_rows::Dict{String,UnitRange{Int}}        # rows of `shared` per locus
    lengths::Dict{String,Int}
    sha256::String
end

"""Columns of a Parquet table as plain vectors, or `nothing` if the file is missing (tables without rows are not written)."""
function read_table(path::AbstractString)
    isfile(path) || return nothing
    cols = Tables.columns(read_parquet(path))
    plain(v) = convert(Vector{nonmissingtype(eltype(v))}, collect(v))
    return (; (n => plain(Tables.getcolumn(cols, n)) for n in Tables.columnnames(cols))...)
end

"""Read the output directory of `find_matches`. `L` can be left out if it holds one read length."""
function load_matches(dir::AbstractString; L::Union{Nothing,Integer}=nothing)
    toml = joinpath(dir, "matches.toml")
    isfile(toml) || error("$dir is not an output directory of `unimap matches` (no matches.toml)")
    meta = TOML.parsefile(toml)
    haskey(meta["reference"], "chromosomes") || error("$dir was written by an older version; run `unimap matches` again")
    Ls = Int.(meta["matches"]["read_lengths"])
    L === nothing && length(Ls) > 1 && error("$dir holds read lengths $(join(Ls, ", ")); choose one with --read-length")
    m = L === nothing ? only(Ls) : Int(L)
    m in Ls || error("$dir holds read lengths $(join(Ls, ", ")), not $m")

    runs = Dict{String,Vector{Tuple{Int,Int}}}()
    u = something(read_table(joinpath(dir, "unique_runs.parquet")), new_unique_runs())
    for i in eachindex(u.L)
        u.L[i] == m && push!(get!(() -> Tuple{Int,Int}[], runs, u.chrom[i]), (u.start0[i], u.end0[i]))
    end
    foreach(sort!, values(runs))

    s = something(read_table(joinpath(dir, "shared_places.parquet")), new_shared_places())
    keep = findall(==(m), s.L)
    shared = map(v -> v[keep], s)
    rows = Dict{String,UnitRange{Int}}()
    from = 1
    for i in eachindex(shared.L)
        (i < length(shared.L) && shared.locus_id[i+1] == shared.locus_id[i]) && continue
        haskey(rows, shared.locus_id[i]) && error("$dir: rows of locus $(shared.locus_id[i]) are not together")
        rows[shared.locus_id[i]] = from:i
        from = i + 1
    end
    return MatchTables(abspath(dir), m, Int(meta["matches"]["flank"]), read_loci(joinpath(dir, "loci.tsv")), runs, shared, rows,
                       Dict{String,Int}(meta["reference"]["chromosomes"]), String(meta["reference"]["sha256"]))
end

"""Read starts `[lo, hi)` covered by one row of the shared places."""
place_starts(s, i) = s.strand[i] == "+" ? (s.start0[i], s.start0[i] + s.n_starts[i]) : (s.start0[i] - s.n_starts[i] + 1, s.start0[i] + 1)

"""
Read starts worth keeping, per chromosome, as sorted bounds `[lo1, hi1, lo2, hi2, ...]` of separate
intervals: a start `p` is inside one if an odd number of bounds is `<= p`.
"""
function wanted_starts(t::MatchTables, min_run::Int)
    chrom_of = Dict(l.id => l.chrom for l in t.loci)
    found = Dict{String,Vector{Tuple{Int,Int}}}()
    add(c, x) = push!(get!(() -> Tuple{Int,Int}[], found, c), x)
    for (c, v) in t.runs, (a, b) in v
        b - a > min_run && add(c, (a, b))
    end
    s = t.shared
    for i in eachindex(s.L)
        add(s.chrom[i], place_starts(s, i))
        add(chrom_of[s.locus_id[i]], (s.segment_start0[i], s.segment_start0[i] + s.n_starts[i]))
    end
    return Dict(c => merged_bounds(v) for (c, v) in found)
end

function merged_bounds(v::Vector{Tuple{Int,Int}})
    out = Int[]
    for (a, b) in sort!(v)
        if !isempty(out) && a <= out[end]
            out[end] = max(out[end], b)
        else
            push!(out, a, b)
        end
    end
    return out
end

"""
Reads of one library as sorted keys `2 * start0 + strand` (strand 1 = reverse) per chromosome: those the
aligner placed with enough mapping quality, and the uncertain rest.
"""
struct LibraryReads
    confident::Dict{String,Vector{Int}}
    uncertain::Dict{String,Vector{Int}}
end

"""Soft-clipped bases before and after the aligned part of a read."""
function clipped(rec::BAM.Record)
    BAM.alignlength(rec) == BAM.seqlength(rec) && return 0, 0
    ops, lens = BAM.cigar_rle(rec)
    n(i) = string(ops[i]) == "S" ? Int(lens[i]) : 0
    return length(ops) < 2 ? (0, 0) : (n(1), n(length(ops)))
end

"""
    library_reads(bam, wanted, lengths, L, min_mapq, max_fragment) -> (LibraryReads, stats)

Read a whole BAM once, in any order and without an index, and keep the reads whose L-base window starts in
`wanted`. Skips unmapped, secondary, supplementary, failed and duplicate-flagged records.

Of read pairs, it keeps read 1 of proper pairs with a fragment of `L` to `max_fragment` bp. Pairs with the same
fragment count once, whether or not PCR duplicates were marked.
"""
function library_reads(bam::AbstractString, wanted::Dict{String,Vector{Int}}, lengths::Dict{String,Int}, L::Int, min_mapq::Int, max_fragment::Int)
    reader = BAM.Reader(open(bam))
    names, lens = reader.refseqnames, reader.refseqlens
    for (c, n) in lengths
        i = findfirst(==(c), names)
        i === nothing && error("$bam: chromosome '$c' is not in the header; was it aligned to the reference used for `matches`?")
        lens[i] == n || error("$bam: '$c' is $(lens[i]) bp long, but $n bp in the reference used for `matches`")
    end
    bounds = [get(wanted, c, Int[]) for c in names]
    confident, uncertain = [Int[] for _ in names], [Int[] for _ in names]
    fragments = [Tuple{Int,Int,Bool,Int}[] for _ in names]          # of pairs: start, width, uncertain, key of read 1
    by_length = zeros(Int, 1000)
    n_records = n_duplicates = n_used = n_confident = n_single = n_paired = n_unsuitable = 0
    rec = BAM.Record()
    try
        while !eof(reader)
            read!(reader, rec)
            n_records += 1
            fl = BAM.flags(rec)
            paired = fl & 0x1 != 0
            paired ? (n_paired += 1) : (n_single += 1)
            n_single > 0 && n_paired > 0 && error("$bam mixes single reads and read pairs")
            paired && fl & 0x40 == 0 && continue
            n_duplicates += fl & 0xf04 == 0x400
            fl & 0xf04 == 0 || continue
            width = paired ? abs(Int(BAM.templength(rec))) : 0
            if paired && (fl & 0x2 == 0 || !(L <= width <= max_fragment))
                n_unsuitable += 1
                continue
            end
            n_used += 1
            n_confident += BAM.mappingquality(rec) >= min_mapq
            by_length[clamp(BAM.seqlength(rec), 1, 1000)] += 1
            r = BAM.refid(rec)
            isempty(bounds[r]) && continue
            before, after = clipped(rec)
            reverse = fl & 0x10 != 0
            start0 = BAM.position(rec) - 1
            stop0 = start0 + BAM.alignlength(rec)
            p = reverse ? stop0 + after - L : start0 - before
            is_wanted(p) = isodd(searchsortedlast(bounds[r], p))
            sure = BAM.mappingquality(rec) >= min_mapq
            if paired
                # Another copy of the fragment may have its read 1 at the other end, so either end being wanted will do;
                # then which copy is kept doesn't depend on the loci
                fragment = reverse ? stop0 - width : start0
                (is_wanted(p) || is_wanted(reverse ? fragment : fragment + width - L)) || continue
                push!(fragments[r], (fragment, width, !sure, 2p + reverse))
            else
                is_wanted(p) || continue
                push!(sure ? confident[r] : uncertain[r], 2p + reverse)
            end
        end
    finally
        close(reader)
    end
    n_used == 0 && error("$bam has no usable reads" * (n_paired > 0 ? ": no proper pairs of $L to $max_fragment bp" : ""))
    n_repeated = 0
    for r in eachindex(names)
        # Sorted, so that of equal fragments a confidently placed one comes first
        n = length(sort!(fragments[r]))
        unique!(x -> (x[1], x[2]), fragments[r])
        n_repeated += n - length(fragments[r])
        for (_, _, unsure, key) in fragments[r]
            push!(unsure ? uncertain[r] : confident[r], key)
        end
    end
    median_length = findfirst(>=(n_used / 2), cumsum(by_length))
    abs(median_length - L) > 0.1L &&
        @warn "Most reads are not close to the read length of the matches; the counts may be off" bam median_length L
    per_chrom(v) = Dict(names[i] => sort!(v[i]) for i in eachindex(names) if !isempty(v[i]))
    stats = (; n_records, n_duplicates, n_used, n_confident, median_length)
    n_paired > 0 && (stats = (; stats..., n_unsuitable_pairs=n_unsuitable, n_repeated_fragments=n_repeated))
    return LibraryReads(per_chrom(confident), per_chrom(uncertain)), stats
end

"""Keys in `reads[chrom]` with a read start in `[a, b)`."""
function reads_between(reads::Dict{String,Vector{Int}}, chrom::AbstractString, a::Int, b::Int)
    v = get(reads, chrom, nothing)
    v === nothing && return view(Int[], 1:0)
    return @view v[searchsortedfirst(v, 2a):searchsortedlast(v, 2b - 1)]
end

"""
Blocks of `width` bp along a locus, numbered in the direction of the gene: block 0 starts at the gene's start
site and block -1 ends there. A read belongs to the block that holds the point `shift` bp in from its 5' end.
"""
struct Blocks
    site::Int
    forward::Bool
    width::Int
    shift::Int
    L::Int
    numbers::UnitRange{Int}
end

function Blocks(l::Locus, flank::Int, chromlen::Int, L::Int, width::Int, shift::Int)
    forward = l.strand != '-'
    site = forward ? l.gene_start0 : l.gene_end0 - 1
    ends = (max(0, l.start0 - flank), min(chromlen, l.end0 + flank) - 1)
    lo, hi = minmax((fld(forward ? m - site : site - m, width) for m in ends)...)
    return Blocks(site, forward, width, shift, L, lo:hi)
end

middle(b::Blocks, p::Int, strand::Int) = strand == 0 ? p + b.shift : p + b.L - 1 - b.shift
block_at(b::Blocks, m::Int) = fld(b.forward ? m - b.site : b.site - m, b.width)
block_of(b::Blocks, p::Int, strand::Int) = block_at(b, middle(b, p, strand))

"""Last base of block `k` going right along the chromosome."""
last_base(b::Blocks, k::Int) = b.forward ? b.site + (k + 1) * b.width - 1 : b.site - k * b.width

new_block_counts() = (locus_id=String[], L=Int32[], F=Int32[], block=Int32[], unique_positions=Int32[], unique_reads=Int32[],
                      shared_positions=Int32[], shared_places=Int32[], shared_reads=Int32[])

"""Unique positions and confidently placed reads per block, from unique runs of more than `min_run` starts."""
function count_unique!(rows::NamedTuple, b::Blocks, l::Locus, t::MatchTables, reads::LibraryReads, min_run::Int)
    runs = get(t.runs, l.chrom, Tuple{Int,Int}[])
    add(v, k, n) = k in b.numbers && (v[k-first(b.numbers)+1] += n)
    left, right = minmax(last_base(b, first(b.numbers)), last_base(b, last(b.numbers)))
    margin = b.width + b.shift + b.L
    for i in searchsortedfirst(runs, left - margin; by=last):length(runs)
        p0, p1 = runs[i]
        p0 > right + margin && break
        p1 - p0 > min_run || continue
        for strand in 0:1
            m, stop = middle(b, p0, strand), middle(b, p1 - 1, strand)
            while m <= stop
                k = block_at(b, m)
                next = min(stop, last_base(b, k)) + 1
                add(rows.unique_positions, k, next - m)
                m = next
            end
        end
        for key in reads_between(reads.confident, l.chrom, p0, p1)
            add(rows.unique_reads, block_of(b, key >> 1, key & 1), 1)
        end
    end
    return rows
end

"""Add the reads found at one place to `seen[strand + 1, k]`, for the starts `k` of a segment."""
function add_place!(seen::Matrix{Int32}, reads::LibraryReads, chrom, start0::Int, forward::Bool, n::Int)
    a = forward ? start0 : start0 - n + 1
    for v in (reads.confident, reads.uncertain), key in reads_between(v, chrom, a, a + n)
        k = forward ? (key >> 1) - start0 : start0 - (key >> 1)
        strand = forward ? key & 1 : 1 - key & 1
        seen[strand+1, k+1] += 1
    end
end

"""
Shared positions per block, the places they have in the genome, and the reads at all those places together,
wherever the aligner put them. A read that occurs several times in the locus is counted in one of them:
the first one going from the start site into the gene, else the first one going upstream.
"""
function count_shared!(rows::NamedTuple, b::Blocks, l::Locus, t::MatchTables, reads::LibraryReads, exclude::Set{String})
    s, mine = t.shared, get(t.shared_rows, l.id, 1:0)
    l.chrom in exclude && return rows
    starts = overlapping_starts(l.start0, l.end0, t.L, t.lengths[l.chrom])
    rank(p, strand) = (k = block_of(b, p, strand); (k >= 0 ? k : last(b.numbers) - k, p, strand))
    i = first(mine)
    while i <= last(mine)
        j = i
        while j < last(mine) && s.segment_start0[j+1] == s.segment_start0[i]
            j += 1
        end
        p0, n, places = Int(s.segment_start0[i]), Int(s.n_starts[i]), i:j
        i = j + 1
        any(x -> s.chrom[x] in exclude, places) && continue
        seen = zeros(Int32, 2, n)
        add_place!(seen, reads, l.chrom, p0, true, n)
        for x in places
            add_place!(seen, reads, s.chrom[x], Int(s.start0[x]), s.strand[x] == "+", n)
        end
        near = [x for x in places if s.chrom[x] == l.chrom]
        for k in 0:n-1, strand in 0:1
            block = block_of(b, p0 + k, strand)
            block in b.numbers || continue
            elsewhere = any(near) do x                              # counted at another place in this locus?
                same = s.strand[x] == "+"
                q, other = s.start0[x] + (same ? k : -k), same ? strand : 1 - strand
                q in starts && block_of(b, q, other) in b.numbers && rank(q, other) < rank(p0 + k, strand)
            end
            elsewhere && continue
            r = block - first(b.numbers) + 1
            rows.shared_positions[r] += 1
            rows.shared_places[r] += length(places) + 1
            rows.shared_reads[r] += seen[strand+1, k+1]
        end
    end
    return rows
end

"""
    count_reads(matches_dir, bam, outdir; L, block=1000, shift=75, min_run=L, min_mapq=2, max_fragment=500,
                exclude_chroms, provenance)

Count one library's reads around the start site of every locus, in blocks of `block` bp, separately
for sequence that occurs once in the genome and for sequence shared between a few places. `matches_dir` is the
output of [`find_matches`](@ref); `bam` holds real reads aligned to the same reference, in any order.

A read pair counts as one read of `L` bases, starting where its read 1 starts, if its fragment is `L` to
`max_fragment` bp long. Pairs with the same fragment count once.

- Unique reads need a mapping quality of at least `min_mapq`, and a unique run of more than `min_run` starts. A
  single-letter difference between two copies makes a run of `L` starts, which the default skips.
- Shared reads are counted at all their places together, whatever their mapping quality. Reads with a place on
  one of `exclude_chroms` are left out.

Writes `block_counts.parquet` and `count.toml` to `outdir`, and returns the table.
"""
function count_reads(matches_dir::AbstractString, bam::AbstractString, outdir::AbstractString;
                     L::Union{Nothing,Integer}=nothing, block::Integer=1000, shift::Integer=75,
                     min_run::Union{Nothing,Integer}=nothing, min_mapq::Integer=2, max_fragment::Integer=500,
                     exclude_chroms::AbstractVector{<:AbstractString}=String[],
                     provenance::AbstractDict=Dict{String,Any}())
    t = load_matches(matches_dir; L)
    run_limit = Int(something(min_run, t.L))
    @info "Reading $bam"
    seconds = @elapsed ((reads, stats) = library_reads(bam, wanted_starts(t, run_limit), t.lengths, t.L, Int(min_mapq), Int(max_fragment)))
    @info "Read library" seconds = round(seconds; digits=1) stats...
    return count_reads(t, reads, outdir; block, shift, min_run=run_limit, min_mapq, max_fragment, exclude_chroms, provenance,
                       library=Dict("bam" => abspath(bam), (string(k) => v for (k, v) in pairs(stats))...))
end

"""
    count_reads(t::MatchTables, reads::LibraryReads, outdir; library, block, shift, min_run, min_mapq, max_fragment, exclude_chroms, provenance)

The same for `reads` from another source than a BAM. `t` comes from `load_matches`. `library` says where the reads are
from; it is only recorded, like `min_mapq` and `max_fragment`, which must already have been applied.
"""
function count_reads(t::MatchTables, reads::LibraryReads, outdir::AbstractString; library::AbstractDict,
                     block::Integer=1000, shift::Integer=75, min_run::Integer=t.L, min_mapq::Integer=2, max_fragment::Integer=500,
                     exclude_chroms::AbstractVector{<:AbstractString}=String[], provenance::AbstractDict=Dict{String,Any}())
    block > 0 || throw(ArgumentError("block must be positive"))
    shift >= 0 || throw(ArgumentError("shift must be >= 0"))
    exclude = Set{String}(exclude_chroms)
    unknown = setdiff(exclude, keys(t.lengths))
    isempty(unknown) || @warn "No locus or match is on these excluded chromosomes" chromosomes = join(sort!(collect(unknown)), ", ")

    parts = Vector{typeof(new_block_counts())}(undef, length(t.loci))
    Threads.@threads :dynamic for i in eachindex(t.loci)
        l = t.loci[i]
        b = Blocks(l, t.flank, t.lengths[l.chrom], t.L, Int(block), Int(shift))
        n = length(b.numbers)
        rows = (locus_id=fill(l.id, n), L=fill(Int32(t.L), n), F=fill(Int32(t.L), n), block=collect(Int32, b.numbers),
                (c => zeros(Int32, n) for c in (:unique_positions, :unique_reads, :shared_positions, :shared_places, :shared_reads))...)
        count_unique!(rows, b, l, t, reads, Int(min_run))
        parts[i] = count_shared!(rows, b, l, t, reads, exclude)
    end
    counts = new_block_counts()
    foreach(p -> appendcols!(counts, p), parts)

    mkpath(outdir)
    write_table(joinpath(outdir, "block_counts.parquet"), counts)
    meta = Dict{String,Any}(
        "unimap" => Dict("version" => string(pkgversion(@__MODULE__)), "git_commit" => git_commit(),
                         "created" => string(now()), "julia" => string(VERSION)),
        "matches" => Dict("dir" => t.dir, "reference_sha256" => t.sha256),
        "library" => library,
        "count" => Dict("read_length" => t.L, "block" => block, "shift" => shift, "min_run" => min_run,
                        "min_mapq" => min_mapq, "max_fragment" => max_fragment, "exclude_chroms" => sort!(collect(exclude))),
        "provenance" => provenance,
    )
    open(io -> TOML.print(io, meta), joinpath(outdir, "count.toml"), "w")
    @info "Wrote counts" outdir loci = length(t.loci) rows = length(counts.block) unique_reads = sum(counts.unique_reads) shared_reads = sum(counts.shared_reads)
    return counts
end
