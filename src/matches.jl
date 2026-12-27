# ---- Where else each read could have come from: exact matches of every read-length window ----
#
# A single-end read of length m covers one window of m bases, on either strand. If that window occurs
# once in the genome the read is unique; if it occurs several times, the aligner cannot tell the
# places apart. No aligner is needed to find this out: scan the genome once for all windows.

const MAX_LISTED_PLACES = 100       # upper limit for max_places, so counts fit in a byte

"""
    each_window(f, seq, m)

Call `f(i, h)` for every window `seq[i:i+m-1]` without non-ACGT bases. `h` is a rolling ntHash that is
the same for a window and its reverse complement.
"""
@inline function each_window(f::Fn, seq::AbstractVector{UInt8}, m::Int) where {Fn}
    run = 0
    hf = hr = 0x0000_0000_0000_0000
    @inbounds for idx in eachindex(seq)
        b = seq[idx]
        if NT_FWD[b+1] == 0
            run = 0
            continue
        end
        run += 1
        run < m && continue
        i = idx - m + 1
        if run == m
            hf = hr = 0x0000_0000_0000_0000
            for t in 0:m-1
                hf ⊻= bitrotate(NT_FWD[seq[i+t]+1], m - 1 - t)
                hr ⊻= bitrotate(NT_RC[seq[i+t]+1], t)
            end
        else
            old = seq[i-1]
            hf = bitrotate(hf, 1) ⊻ bitrotate(NT_FWD[old+1], m) ⊻ NT_FWD[b+1]
            hr = bitrotate(hr, -1) ⊻ bitrotate(NT_RC[old+1], -1) ⊻ bitrotate(NT_RC[b+1], m - 1)
        end
        f(i, nzhash(min(hf, hr)))
    end
    return nothing
end

"""
Hash set of distinct windows, counting a window and its reverse complement as one. Slot `s` holds the
window that starts at `seq[rep[s]]`. `tags` is one byte of its hash (0 = empty slot): small enough that
most windows of the genome are ruled out quickly. Every hit is confirmed base by base.
"""
struct WindowTable
    m::Int
    seq::Vector{UInt8}
    tags::Vector{UInt8}
    rep::Vector{UInt32}
    counts::AtomicMemory{UInt8}
    shift::Int
end

function WindowTable(seq::Vector{UInt8}, m::Int, n_windows::Int)
    length(seq) < typemax(UInt32) || throw(ArgumentError("too much sequence in one batch; lower batch_bp"))
    bits = max(10, ceil(Int, log2(1.4 * max(1, n_windows))))
    counts = AtomicMemory{UInt8}(undef, 1 << bits)
    for s in eachindex(counts)
        @atomic :monotonic counts[s] = 0x00
    end
    return WindowTable(m, seq, zeros(UInt8, 1 << bits), zeros(UInt32, 1 << bits), counts, 64 - bits)
end

@inline spread(h::UInt64) = h * 0x9e3779b97f4a7c15
@inline home_slot(t::WindowTable, x::UInt64) = Int(x >> t.shift) + 1
@inline tag_of(x::UInt64) = max(0x01, (x >> 8) % UInt8)
@inline next_slot(t::WindowTable, s::Int) = s == length(t.tags) ? 1 : s + 1

"""Slot of the window at `seq[i]`, and whether it reads the same way round as the slot's own; `(0, true)` if absent."""
@inline function find_window(t::WindowTable, h::UInt64, seq::Vector{UInt8}, i::Int)
    x = spread(h)
    s, tag = home_slot(t, x), tag_of(x)
    @inbounds while true
        k = t.tags[s]
        k == 0x00 && return 0, true
        if k == tag
            r = Int(t.rep[s])
            match_fwd(seq, i, t.seq, r, t.m) && return s, true
            match_rc(seq, i, t.seq, r, t.m) && return s, false
        end
        s = next_slot(t, s)
    end
end

"""Add the window at `t.seq[i]` unless it is there already."""
@inline function add_window!(t::WindowTable, h::UInt64, i::Int)
    first(find_window(t, h, t.seq, i)) == 0 || return nothing
    x = spread(h)
    s = home_slot(t, x)
    @inbounds while t.tags[s] != 0x00
        s = next_slot(t, s)
    end
    @inbounds t.tags[s] = tag_of(x)
    @inbounds t.rep[s] = UInt32(i)
    return nothing
end

"""Run `f(chrom_id, seq, start0)` on overlapping pieces of the genome, so that each window of `m` bases is in exactly one."""
function scan_genome(f, fa::IndexedFasta, m::Int)
    chunks = ref_scan_chunks(fa, m - 1)
    Threads.@threads :dynamic for c in eachindex(chunks)
        cid, chrom, _, c_end0, fetch_start0 = chunks[c]
        c_end0 - fetch_start0 >= m && f(cid, fetch_seq(fa, chrom, fetch_start0, c_end0), fetch_start0)
    end
end

"""Count, up to `cap`, how often each window of `t` occurs in the genome on either strand."""
function count_windows!(t::WindowTable, fa::IndexedFasta, cap::Integer)
    scan_genome(fa, t.m) do _, seq, _
        each_window(seq, t.m) do i, h
            s = first(find_window(t, h, seq, i))
            # Racing threads can overshoot the cap by a few, never wrap: cap <= MAX_LISTED_PLACES + 1
            s != 0 && (@atomic :monotonic t.counts[s]) < cap && (@atomic :monotonic t.counts[s] += 0x01)
        end
    end
    return t
end

window_count(t::WindowTable, s::Int, cap::Integer) = min(Int(@atomic :monotonic t.counts[s]), Int(cap))

struct WindowHit
    slot::UInt32
    chrom::Int32
    start0::Int32
    forward::Bool
end

"""Every genome occurrence of the windows in `t`, sorted by slot, chromosome and position."""
function locate_windows(t::WindowTable, fa::IndexedFasta)
    hits, guard = WindowHit[], ReentrantLock()
    scan_genome(fa, t.m) do cid, seq, offset0
        found = WindowHit[]
        each_window(seq, t.m) do i, h
            s, forward = find_window(t, h, seq, i)
            s != 0 && push!(found, WindowHit(s, cid, offset0 + i - 1, forward))
        end
        @lock guard append!(hits, found)
    end
    return sort!(hits; by=x -> (x.slot, x.chrom, x.start0))
end

new_unique_runs() = (chrom=String[], L=Int32[], F=Int32[], start0=Int64[], end0=Int64[])
new_shared_places() = (locus_id=String[], L=Int32[], F=Int32[], segment_start0=Int64[], n_starts=Int32[],
                       n_places=Int32[], chrom=String[], start0=Int64[], strand=String[])
new_match_summary() = (locus_id=String[], chrom=String[], L=Int32[], F=Int32[], n_starts=Int64[],
                       n_unique=Int64[], n_shared=Int64[], n_many=Int64[], n_skipped_N=Int64[])

"""How a start and one of its matches line up: chromosome, same strand or not, and a constant offset."""
const Diagonal = Tuple{Int,Bool,Int}

"""Add one row per other place for the starts `from0:stop0-1` of `locus`, which all share `diagonals`."""
function add_segment!(rows::NamedTuple, locus::Locus, L::Int, from0::Int, stop0::Int,
                      diagonals::Vector{Diagonal}, names::Vector{String})
    for (c, same, d) in diagonals
        same && d == 0 && names[c] == locus.chrom && continue           # the read's own place
        pushrow!(rows, (locus_id=locus.id, L=Int32(L), F=Int32(L), segment_start0=from0,
                        n_starts=Int32(stop0 - from0), n_places=Int32(length(diagonals)),
                        chrom=names[c], start0=same ? from0 + d : d - from0, strand=same ? "+" : "-"))
    end
    return rows
end

"""
    shared_segments!(rows, locus, L, first0, slots, hits, names)

List where the starts `first0, first0 + 1, ...` of `locus` also match. `slots[k]` is the `(slot, forward)`
of the k-th start in the table behind `hits`, with slot 0 for starts that are not listed. Neighbouring starts whose matches move along together become one
segment, which keeps the table small.
"""
function shared_segments!(rows::NamedTuple, locus::Locus, L::Int, first0::Int, slots::Vector{Tuple{Int,Bool}},
                          hits::Vector{WindowHit}, names::Vector{String})
    current, previous = Diagonal[], Diagonal[]
    from0 = first0
    for (k, (s, forward)) in enumerate(slots)
        p0 = first0 + k - 1
        empty!(current)
        if s != 0
            i = searchsortedfirst(hits, s; lt=(x, y) -> x.slot < y)
            while i <= length(hits) && hits[i].slot == s
                h = hits[i]
                same = h.forward == forward
                push!(current, (Int(h.chrom), same, same ? h.start0 - p0 : h.start0 + p0))
                i += 1
            end
            sort!(current)
        end
        current == previous && continue
        add_segment!(rows, locus, L, from0, p0, previous, names)
        from0 = p0
        current, previous = previous, current
    end
    return add_segment!(rows, locus, L, from0, first0 + length(slots), previous, names)
end

"""Merge loci padded by `flank` into the stretches to scan, each with the loci inside it."""
function match_regions(fa::IndexedFasta, loci::AbstractVector{Locus}, flank::Integer)
    out = Tuple{String,Int,Int,Vector{Int}}[]
    for i in sortperm(loci; by=l -> (l.chrom, l.start0, l.end0))
        l = loci[i]
        a, b = max(0, l.start0 - flank), min(chrom_length(fa, l.chrom), l.end0 + flank)
        if !isempty(out) && out[end][1] == l.chrom && a <= out[end][3]
            c, s, e, members = out[end]
            out[end] = (c, s, max(e, b), push!(members, i))
        else
            push!(out, (l.chrom, a, b, [i]))
        end
    end
    return out
end

"""Group consecutive regions so that each group has at most `batch_bp` bases (or a single region)."""
function match_batches(regions, batch_bp::Integer)
    batches, room = UnitRange{Int}[], 0
    for (r, (_, s, e, _)) in enumerate(regions)
        if isempty(batches) || e - s > room
            push!(batches, r:r)
            room = batch_bp - (e - s)
        else
            batches[end] = first(batches[end]):r
            room -= e - s
        end
    end
    return batches
end

"""Starts of all reads of length `m` that overlap `[start0, end0)`."""
overlapping_starts(start0::Integer, end0::Integer, m::Integer, chromlen::Integer) =
    max(0, start0 - m + 1):min(end0 - 1, chromlen - m)

"""Scan one batch of regions for one read length and append its rows to the three tables."""
function match_batch!(unique_runs, shared, summary, fa::IndexedFasta, loci, regions, m::Int, max_places::Int)
    starts = [overlapping_starts(s, e, m, chrom_length(fa, c)) for (c, s, e, _) in regions]
    pieces = Vector{Vector{UInt8}}(undef, length(regions))
    Threads.@threads :dynamic for r in eachindex(regions)
        pieces[r] = isempty(starts[r]) ? UInt8[] : fetch_seq(fa, regions[r][1], first(starts[r]), last(starts[r]) + m)
    end
    offsets = cumsum([0; length.(pieces)])
    seq = reduce(vcat, pieces)

    # Pass 1: how often does each window occur? (0 = has a non-ACGT base, max_places + 1 = that many or more)
    counts = count_pieces(fa, seq, pieces, offsets, m, max_places + 1)
    for r in eachindex(regions)
        first0 = first(starts[r])
        for run in unique_stretches(counts[r])
            pushrow!(unique_runs, (chrom=regions[r][1], L=Int32(m), F=Int32(m),
                                   start0=first0 + first(run) - 1, end0=first0 + last(run)))
        end
    end

    # Pass 2: where are the ones inside loci that occur a few times?
    jobs = [(; k, r, at=overlapping_starts(loci[k].start0, loci[k].end0, m, chrom_length(fa, loci[k].chrom)) .- first(starts[r]) .+ 1)
            for r in eachindex(regions) for k in regions[r][4]]
    listed(j) = [2 <= c <= max_places for c in @view counts[j.r][j.at]]
    t = WindowTable(seq, m, sum(count(listed(j)) for j in jobs))
    windows(j) = @view pieces[j.r][first(j.at):min(last(j.at) + m - 1, end)]
    for j in jobs
        keep = listed(j)
        each_window((i, h) -> keep[i] && add_window!(t, h, offsets[j.r] + first(j.at) + i - 1), windows(j), m)
    end
    hits = any(!=(0x00), t.tags) ? locate_windows(t, fa) : WindowHit[]

    parts = Vector{typeof(shared)}(undef, length(jobs))
    Threads.@threads :dynamic for q in eachindex(jobs)
        j = jobs[q]
        keep, slots = listed(j), fill((0, true), length(j.at))
        each_window((i, h) -> keep[i] && (slots[i] = find_window(t, h, pieces[j.r], first(j.at) + i - 1)), windows(j), m)
        parts[q] = shared_segments!(new_shared_places(), loci[j.k], m, first(starts[j.r]) + first(j.at) - 1, slots, hits, fa.names)
    end
    for (j, rows) in zip(jobs, parts)
        appendcols!(shared, rows)
        c = @view counts[j.r][j.at]
        pushrow!(summary, (locus_id=loci[j.k].id, chrom=loci[j.k].chrom, L=Int32(m), F=Int32(m), n_starts=length(c),
                           n_unique=count(==(1), c), n_shared=count(x -> 2 <= x <= max_places, c),
                           n_many=count(>(max_places), c), n_skipped_N=count(==(0), c)))
    end
    return nothing
end

"""Genome-wide count, up to `cap`, of the window at every start of every piece; `seq` is the pieces end to end."""
function count_pieces(fa::IndexedFasta, seq::Vector{UInt8}, pieces, offsets, m::Int, cap::Int)
    t = WindowTable(seq, m, length(seq))
    for r in eachindex(pieces)
        each_window((i, h) -> add_window!(t, h, offsets[r] + i), pieces[r], m)
    end
    count_windows!(t, fa, cap)
    counts = [zeros(UInt8, max(0, length(p) - m + 1)) for p in pieces]
    Threads.@threads :dynamic for r in eachindex(pieces)
        each_window((i, h) -> (counts[r][i] = window_count(t, first(find_window(t, h, pieces[r], i)), cap)), pieces[r], m)
    end
    return counts
end

"""Index ranges of the runs of 1 in `counts`."""
function unique_stretches(counts::AbstractVector{UInt8})
    out, from = UnitRange{Int}[], 0
    for i in 1:length(counts)+1
        is_unique = i <= length(counts) && counts[i] == 0x01
        is_unique && from == 0 && (from = i)
        !is_unique && from != 0 && (push!(out, from:i-1); from = 0)
    end
    return out
end

"""
    find_matches(fa, loci, outdir; read_lengths, flank=50_000, max_places=10, batch_bp=180_000_000,
                 checksum=true, provenance)

For single-end reads of each length, find where else in the genome the reads of `loci` could have come
from: every place with exactly the same sequence, on either strand. Unlike the bowtie2-based scores, this
lists the places, and it also covers `flank` bp on each side of every locus.

Writes to `outdir`:
- `unique_runs.parquet`: runs of consecutive read starts that occur once in the genome, in loci and flanks.
- `shared_places.parquet`: for starts inside loci with 2 to `max_places` matches, the other places.
- `match_summary.parquet`: per locus, how many starts are unique, shared or in more than `max_places` places.
- `scanned.bed` (what was scanned), `loci.tsv` and `matches.toml` (provenance).

`batch_bp`, the sequence looked up per pass over the genome, sets the memory use: about 4 GB at the
default. Tables have an `L` and an `F` column; for single-end reads `F` equals `L`.
"""
function find_matches(fa::IndexedFasta, loci::AbstractVector{Locus}, outdir::AbstractString;
                      read_lengths::AbstractVector{<:Integer}, flank::Integer=50_000, max_places::Integer=10,
                      batch_bp::Integer=180_000_000, checksum::Bool=true, provenance::AbstractDict=Dict{String,Any}())
    isempty(loci) && error("no loci to search")
    Ls = check_lengths("read lengths", read_lengths)
    flank >= 0 || throw(ArgumentError("flank must be >= 0"))
    batch_bp > 0 || throw(ArgumentError("batch size must be positive"))
    2 <= max_places <= MAX_LISTED_PLACES ||
        throw(ArgumentError("max places must be between 2 and $MAX_LISTED_PLACES"))
    validate_loci(fa, loci, maximum(Ls))

    regions = match_regions(fa, loci, flank)
    batches = match_batches(regions, batch_bp)
    unique_runs, shared, summary = new_unique_runs(), new_shared_places(), new_match_summary()
    @info "Finding exact matches" loci = length(loci) scanned_Mb = round(sum(r -> r[3] - r[2], regions) / 1e6; digits=1) read_lengths = join(Ls, ",") passes = length(batches) * length(Ls) threads = Threads.nthreads()
    for L in Ls, (b, batch) in enumerate(batches)
        t = @elapsed match_batch!(unique_runs, shared, summary, fa, loci, regions[batch], L, Int(max_places))
        @info "Scanned L=$L, batch $b of $(length(batches))" seconds = round(t; digits=1)
    end

    mkpath(outdir)
    write_table(joinpath(outdir, "unique_runs.parquet"), unique_runs)
    write_table(joinpath(outdir, "shared_places.parquet"), shared)
    write_table(joinpath(outdir, "match_summary.parquet"), summary)
    write_loci(joinpath(outdir, "loci.tsv"), loci)
    open(joinpath(outdir, "scanned.bed"), "w") do io
        for (c, s, e, _) in regions
            println(io, join((c, s, e), '\t'))
        end
    end
    sha = checksum ? (@info("Computing SHA-256 of $(fa.path)"); file_sha256(fa.path)) : "not computed"
    meta = Dict{String,Any}(
        "unimap" => Dict("version" => string(pkgversion(@__MODULE__)), "git_commit" => git_commit(),
                         "created" => string(now()), "julia" => string(VERSION)),
        "reference" => Dict("fasta" => abspath(fa.path), "sha256" => sha,
                            "chromosomes" => Dict(c => chrom_length(fa, c) for c in unique!([[l.chrom for l in loci]; shared.chrom]))),
        "matches" => Dict("layout" => "single-end", "read_lengths" => Ls, "flank" => flank, "max_places" => max_places),
        "output" => Dict("n_loci" => length(loci), "n_scanned_bp" => sum(r -> r[3] - r[2], regions)),
        "provenance" => provenance,
    )
    open(io -> TOML.print(io, meta), joinpath(outdir, "matches.toml"), "w")
    @info "Wrote matches" outdir unique_runs = length(unique_runs.chrom) shared_rows = length(shared.chrom)
    return (; unique_runs, shared, summary)
end
