const ST_MISSING = 0x00     # simulated but absent from the BAM / shard
const ST_CORRECT = 0x01
const ST_WRONG = 0x02       # proper pair placed away from its origin
const ST_NOT_PROPER = 0x03  # unaligned, discordant, mixed-mode or incomplete pair
const ST_SKIPPED = 0x04     # N in sequenced bases; never simulated
const ST_TIE_BELOW2 = 0x05  # exact multi-copy concordant tie (MAPQ <= 1), resolved by pre-filter

const SITE_BIN = 1000
const DEFAULT_CUTOFFS = "2,10"
const FRAG_MAPQ_RULES = Dict("min" => min, "max" => max)

"""
    LocusFrags

Fate of every simulated fragment of one locus at one read length. Fragments are laid out
by F index, then start, then orientation (in `orients` order), matching `fragment_starts`.
"""
struct LocusFrags
    starts::Vector{StepRange{Int,Int}}
    offsets::Vector{Int}
    status::Vector{UInt8}
    mapq::Vector{UInt8}
    orients::Vector{Char}
end

function LocusFrags(locus::Locus, seq::AbstractVector{UInt8}, region_start0::Integer, chromlen::Integer,
                    L::Integer, Fs::AbstractVector{<:Integer}, step::Integer, orients::AbstractVector{Char};
                    bad_prefix::Union{Nothing,AbstractVector{<:Integer}}=nothing)
    no = length(orients)
    bad = bad_prefix === nothing ? non_acgt_prefix(seq) : bad_prefix
    starts = [fragment_starts(locus, F, step, chromlen) for F in Fs]
    offsets = [0; cumsum(no .* length.(starts))]
    status = zeros(UInt8, offsets[end])
    for (j, F) in enumerate(Fs)
        m = min(L, F)
        st_j = starts[j]
        off_j = offsets[j]
        @inbounds for (i, f0) in enumerate(st_j)
            if fragment_has_n(bad, f0 - region_start0 + 1, F, m)
                base = off_j + no * (i - 1)
                for o in 1:no
                    status[base + o] = ST_SKIPPED
                end
            end
        end
    end
    return LocusFrags(starts, offsets, status, zeros(UInt8, offsets[end]), collect(orients))
end

function frag_slot(lf::LocusFrags, j::Integer, f0::Integer, orient::Char)
    r = lf.starts[j]
    o = findfirst(==(orient), lf.orients)
    (o === nothing || !(f0 in r)) && return 0
    return lf.offsets[j] + length(lf.orients) * div(f0 - first(r), step(r)) + o
end

struct Mate
    flag::UInt16
    refid::Int   # 1-based index into the BAM/SAM header; 0 if none
    pos0::Int
    mapq::UInt8
    tlen::Int
end

Mate(rec::BAM.Record) = Mate(BAM.flags(rec), BAM.refid(rec), BAM.position(rec) - 1,
                             BAM.mappingquality(rec), BAM.templength(rec))

"""
    classify_pair(m1, m2, origin, refnames; tolerance=0) -> status

`ST_CORRECT` if the pair is properly paired on the origin chromosome with leftmost
position and fragment length within `tolerance` of the origin and R1 on the expected
strand; `ST_WRONG` for other proper pairs; otherwise `ST_NOT_PROPER`.
"""
function classify_pair(m1::Union{Nothing,Mate}, m2::Union{Nothing,Mate}, origin, refnames; tolerance::Integer=0)
    (m1 === nothing || m2 === nothing) && return ST_NOT_PROPER
    proper = m1.flag & 0x2 != 0 && m1.flag & 0x4 == 0 && m2.flag & 0x4 == 0 && m1.refid == m2.refid > 0
    proper || return ST_NOT_PROPER
    left0 = min(m1.pos0, m2.pos0)
    r1_reverse = m1.flag & 0x10 != 0
    if refnames[m1.refid] == origin.chrom && abs(left0 - origin.frag_start0) <= tolerance &&
       abs(abs(m1.tlen) - origin.F) <= tolerance && r1_reverse == (origin.orient == '-')
        return ST_CORRECT
    end
    return ST_WRONG
end

const Intervals = Dict{String,Vector{Tuple{Int,Int,Int}}}
const NO_INTERVALS = Tuple{Int,Int,Int}[]

function interval_index(ls::AbstractVector{Locus})
    d = Intervals()
    for (k, l) in enumerate(ls)
        push!(get!(Vector{Tuple{Int,Int,Int}}, d, l.chrom), (l.start0, l.end0, k))
    end
    return d
end

"""Target locus with the largest overlap with `[s0, e0)` on `chrom`, or 0."""
function dest_locus(bychrom::Intervals, chrom::AbstractString, s0::Int, e0::Int)
    best, best_ov = 0, 0
    for (ls, le, k) in get(bychrom, chrom, NO_INTERVALS)
        ov = min(le, e0) - max(ls, s0)
        ov > best_ov && ((best, best_ov) = (k, ov))
    end
    return best
end

"""A misplaced proper pair landing on a simulation region: covers region-relative bases `a:b-1`."""
struct Landing
    a::Int32
    b::Int32
    j::Int32   # global fragment-length index (1..length(Fs))
    q::UInt8   # fragment MAPQ
end

mutable struct ScanStats
    records::Int
    pairs::Int
    incomplete::Int
    duplicate::Int
end

struct ScoreContext
    loci::Vector{Locus}
    regions::Vector{Locus}
    region_index::Dict{String,Int}
    Fidx::Dict{Int,Int}           # F -> local index in `frags`
    global_Fidx::Dict{Int,Int}    # F -> global index in `Fs` (for Landing.j)
    locus_bychrom::Intervals
    region_bychrom::Intervals
    tolerance::Int
    mapq_rule::Function
end

function ScoreContext(loci::Vector{Locus}, regions::Vector{Locus},
                      region_index::Dict{String,Int}, Fidx::Dict{Int,Int},
                      locus_bychrom::Intervals, region_bychrom::Intervals,
                      tolerance::Int, mapq_rule::Function)
    return ScoreContext(loci, regions, region_index, Fidx, Fidx, locus_bychrom, region_bychrom, tolerance, mapq_rule)
end

function record_pair!(frags, ctx::ScoreContext, refnames, name::AbstractString, m1, m2,
                      bleed, sites, landings, stats)
    o = parse_read_name(name)
    k = get(ctx.region_index, o.region_id, 0)
    k == 0 && error("read '$name' names region '$(o.region_id)', which is not in regions.tsv")
    j_local = get(ctx.Fidx, o.F, 0)
    s = j_local == 0 ? 0 : frag_slot(frags[k], j_local, o.frag_start0, o.orient)
    s == 0 && error("read '$name' does not match the simulation tiling (different simulate run?)")
    lf = frags[k]
    lf.status[s] == ST_SKIPPED && error("read '$name' should have been skipped (contains N)")
    if lf.status[s] != ST_MISSING
        stats.duplicate += 1
        return
    end
    stats.pairs += 1
    (m1 === nothing || m2 === nothing) && (stats.incomplete += 1)
    st = classify_pair(m1, m2, o, refnames; tolerance=ctx.tolerance)
    lf.status[s] = st
    st == ST_NOT_PROPER && return
    q = ctx.mapq_rule(m1.mapq, m2.mapq)
    lf.mapq[s] = q
    if st == ST_WRONG
        left0 = min(m1.pos0, m2.pos0)
        e0 = left0 + abs(m1.tlen)
        chrom = refnames[m1.refid]
        jg = ctx.global_Fidx[o.F]
        for (rs, re, r) in get(ctx.region_bychrom, chrom, NO_INTERVALS)
            (rs < e0 && left0 < re) || continue
            push!(landings[r], Landing(max(left0, rs) - rs + 1, min(e0, re) - rs + 1, jg, q))
        end
        org = dest_locus(ctx.locus_bychrom, o.chrom, o.frag_start0, o.frag_start0 + o.F)
        org == 0 && return
        d = dest_locus(ctx.locus_bychrom, chrom, left0, e0)
        key = (org, d, o.F, Int(q))
        bleed[key] = get(bleed, key, 0) + 1
        skey = (org, m1.refid, div(left0, SITE_BIN), d, Int(q), o.F)
        sites[skey] = get(sites, skey, 0) + 1
    end
    return
end

"""
    scan_bam!(frags, ctx, bam) -> (; stats, bleed, sites, landings, refnames)

Single pass over an unsorted (name-grouped) BAM. Secondary/supplementary records are ignored.
`landings[r]` lists misplaced pairs that landed on region `r`. Records each pair's fate in
`frags`; several shards of one read length may be scanned into the same `frags` at once,
since they hold disjoint pairs (see `merge_scans`).
"""
function scan_bam!(frags::Vector{LocusFrags}, ctx::ScoreContext, bam::AbstractString)
    reader = BAM.Reader(open(bam))
    refnames = copy(reader.refseqnames)
    rec = BAM.Record()
    stats = ScanStats(0, 0, 0, 0)
    bleed = Dict{NTuple{4,Int},Int}()
    sites = Dict{NTuple{6,Int},Int}()
    landings = [Landing[] for _ in ctx.regions]
    cur = ""
    m1::Union{Nothing,Mate} = nothing
    m2::Union{Nothing,Mate} = nothing
    try
        while !eof(reader)
            read!(reader, rec)
            stats.records += 1
            fl = BAM.flags(rec)
            fl & 0x900 == 0 || continue
            name = BAM.tempname(rec)
            if name != cur
                isempty(cur) || record_pair!(frags, ctx, refnames, cur, m1, m2, bleed, sites, landings, stats)
                cur, m1, m2 = name, nothing, nothing
            end
            if fl & 0x40 != 0
                m1 = Mate(rec)
            else
                m2 = Mate(rec)
            end
        end
        isempty(cur) || record_pair!(frags, ctx, refnames, cur, m1, m2, bleed, sites, landings, stats)
    finally
        close(reader)
    end
    stats.duplicate > 0 && error("$bam: $(stats.duplicate) read pairs appear more than once or are not " *
                                 "adjacent; use the unsorted bowtie2 output (do not coordinate-sort it)")
    return (; stats, bleed, sites, landings, refnames)
end

"""
    bam_paths(bam_dir, L) -> Vector{String}

The BAM(s) for read length `L`: `sim_L{L}.bam`, or shards `sim_L{L}_*.bam` (e.g. one per
alignment batch). Shards may split the pairs any way as long as each pair's two mates are
in the same shard, adjacent, as bowtie2 writes them.
"""
function bam_paths(bam_dir::AbstractString, L::Integer)
    single = joinpath(bam_dir, "sim_L$L.bam")
    prefix = "sim_L$(L)_"
    shards = isdir(bam_dir) ? sort!([joinpath(bam_dir, f) for f in readdir(bam_dir)
                                     if startswith(f, prefix) && endswith(f, ".bam")]) : String[]
    if isfile(single)
        isempty(shards) || error("$bam_dir holds both sim_L$L.bam and shards $(prefix)*.bam; keep one or the other")
        return [single]
    end
    isempty(shards) && error("BAM for L=$L not found: $single (or shards $(joinpath(bam_dir, prefix))*.bam)")
    return shards
end

function scan_shard_paths(bam_dir::AbstractString, L::Integer)
    single = joinpath(bam_dir, "sim_L$L.scan.gz")
    prefix = "sim_L$(L)_"
    shards = isdir(bam_dir) ? sort!([joinpath(bam_dir, f) for f in readdir(bam_dir)
                                     if startswith(f, prefix) && endswith(f, ".scan.gz")]) : String[]
    if isfile(single)
        isempty(shards) || error("$bam_dir holds both sim_L$L.scan.gz and shards $(prefix)*.scan.gz; keep one or the other")
        return [single]
    end
    isempty(shards) && error("Scan shard for L=$L not found: $single (or shards $(joinpath(bam_dir, prefix))*.scan.gz)")
    return shards
end

function has_scan_shards(bam_dir::AbstractString)
    isdir(bam_dir) || return false
    files = readdir(bam_dir)
    has_scan = any(f -> startswith(f, "sim_L") && endswith(f, ".scan.gz"), files)
    has_bam = any(f -> startswith(f, "sim_L") && endswith(f, ".bam"), files)
    has_scan && has_bam && error("$bam_dir contains both .scan.gz shards and .bam files; keep one or the other")
    return has_scan
end

"""
    merge_scans(parts, frags, bams) -> (; stats, bleed, sites, landings, refnames)

Combine the `scan_bam!` results of one read length's shards (in shard order, so the result
does not depend on which finished first). A pair present in two shards is a duplicate even if
both scans recorded it at once: the number of fragments with a recorded fate must equal the
number of pairs counted.
"""
function merge_scans(parts, frags::Vector{LocusFrags}, bams)
    p1 = first(parts)
    stats = ScanStats(0, 0, 0, 0)
    bleed, sites = copy(p1.bleed), copy(p1.sites)
    landings = [copy(v) for v in p1.landings]
    for (p, b) in zip(parts, bams)
        p.refnames == p1.refnames || error("$b has a different reference sequence dictionary from $(first(bams))")
        stats.records += p.stats.records
        stats.pairs += p.stats.pairs
        stats.incomplete += p.stats.incomplete
        p === p1 && continue
        mergewith!(+, bleed, p.bleed)
        mergewith!(+, sites, p.sites)
        foreach(append!, landings, p.landings)
    end
    seen = sum(lf -> count(s -> s != ST_MISSING && s != ST_SKIPPED, lf.status), frags; init=0)
    seen == stats.pairs || error("$(stats.pairs - seen) read pair(s) appear in more than one of " *
                                 "$(length(bams)) BAM shards")
    return (; stats, bleed, sites, landings, refnames=p1.refnames)
end

pushrow!(t::NamedTuple, row::NamedTuple) = (foreach(k -> push!(t[k], row[k]), keys(t)); t)
appendcols!(t::NamedTuple, u::NamedTuple) = (foreach(k -> append!(t[k], u[k]), keys(t)); t)

new_summary() = (locus_id=String[], chrom=String[], L=Int32[], F=Int32[], mapq_cutoff=Int32[],
                 n_fragments=Int64[], n_skipped_N=Int64[], n_missing=Int64[], n_not_proper=Int64[],
                 n_kept=Int64[], n_correct_kept=Int64[], n_wrong_kept=Int64[],
                 frac_wrong_kept=Float64[], frac_correct=Float64[], n_ectopic_landed=Int64[],
                 min_denominator=Int32[])
new_bleed() = (origin_locus=String[], dest_locus=String[], L=Int32[], F=Int32[], mapq_cutoff=Int32[],
               n_fragments=Int64[])
new_sites() = (origin_locus=String[], L=Int32[], dest_chrom=String[], dest_bin_start0=Int64[],
               dest_bin_end0=Int64[], dest_locus=String[], fragment_mapq=Int32[], n_fragments=Int64[])

@inline clamp_u16(x::Int32) =
    UInt16(ifelse(x > Int32(typemax(UInt16)), Int32(typemax(UInt16)), ifelse(x < Int32(0), Int32(0), x)))

"""
    region_tracks!(ns, nc, ne, region, lf, landings, Fs, cutoffs)

Per-base fragment-span counts for one simulation region (difference arrays):

- `ns[x, F]`: simulated fragments covering x
- `nc[x, F, c]`: of those, placed back correctly with fragment MAPQ ≥ c
- `ne[x, F, c]`: misplaced fragments from any simulated region that landed on x with MAPQ ≥ c
  (saturating at `typemax(UInt16) = 65_535`)
"""
function region_tracks!(ns::AbstractMatrix{UInt16}, nc::AbstractArray{UInt16,3}, ne::AbstractArray{UInt16,3},
                        region::Locus, lf::LocusFrags, landings::AbstractVector{Landing},
                        Fs::AbstractVector{<:Integer}, cutoffs::AbstractVector{<:Integer})
    n, ncut, no = length(region), length(cutoffs), length(lf.orients)
    den = zeros(Int32, n + 1)
    num = zeros(Int32, n + 1, ncut)
    foreign = zeros(Int32, n + 1, ncut)
    for (j, F) in enumerate(Fs)
        fill!(den, 0)
        fill!(num, 0)
        fill!(foreign, 0)
        st_j = lf.starts[j]
        off_j = lf.offsets[j]
        @inbounds for (i, f0) in enumerate(st_j), o in 1:no
            s = off_j + no * (i - 1) + o
            st = lf.status[s]
            st == ST_SKIPPED && continue
            a = max(f0, region.start0) - region.start0 + 1
            b = min(f0 + F, region.end0) - region.start0 + 1
            den[a] += 1
            den[b] -= 1
            st == ST_CORRECT || continue
            q = lf.mapq[s]
            for c in 1:ncut
                q >= cutoffs[c] || continue
                num[a, c] += 1
                num[b, c] -= 1
            end
        end
        @inbounds for ev in landings
            ev.j == j || continue
            for c in 1:ncut
                ev.q >= cutoffs[c] || continue
                foreign[ev.a, c] += 1
                foreign[ev.b, c] -= 1
            end
        end
        cumsum!(den, den)
        @inbounds for x in 1:n
            ns[x, j] = UInt16(den[x])
        end
        for c in 1:ncut
            cumsum!(view(num, :, c), view(num, :, c))
            cumsum!(view(foreign, :, c), view(foreign, :, c))
            @inbounds for x in 1:n
                nc[x, j, c] = UInt16(num[x, c])
                ne[x, j, c] = clamp_u16(foreign[x, c])
            end
        end
    end
    return ns, nc, ne
end

"""
    map_back(n_correct, n_simulated)

Pr(map-back) = correct / simulated: the fraction of fragments from a base that come back
to it with MAPQ ≥ c. NaN where nothing was simulated.
"""
map_back(nc, ns) = ns == 0 ? NaN32 : Float32(nc / ns)

"""
    ectopic_rate(n_ectopic, n_simulated)

Ex-map rate | other loci: misplaced fragments from the simulated panel landing on a base
per fragment simulated there. A rate, not a probability; can exceed 1.
"""
ectopic_rate(ne, ns) = ns == 0 ? NaN32 : Float32(ne / ns)

const LOG_RATIO_PSEUDOCOUNT = 0.5

"""
    log2_ratio(n_correct, n_ectopic; pseudocount=0.5)

`log2((correct + p) / (ectopic + p))`, which tends to `log2(map_back / ectopic_rate)` as p -> 0:
the log2 odds that a kept fragment at the base is native. 0 means as many ectopic as native
fragments; NaN when neither count has anything. With no ectopic fragments the value is a
lower bound that grows with the correct count.
"""
log2_ratio(nc, ne; pseudocount=LOG_RATIO_PSEUDOCOUNT) =
    nc == 0 && ne == 0 ? NaN32 : Float32(log2((nc + pseudocount) / (ne + pseudocount)))

"""Fate counts of fragments in `lf` with length index `j` that overlap `[s0, e0)`, per cutoff."""
function count_fragments(lf::LocusFrags, j::Integer, F::Integer, s0::Integer, e0::Integer,
                         cutoffs::AbstractVector{<:Integer})
    nc, no = length(cutoffs), length(lf.orients)
    nfrag = nskip = nmiss = nnp = 0
    ok, wrong = zeros(Int, nc), zeros(Int, nc)
    @inbounds for (i, f0) in enumerate(lf.starts[j])
        (f0 < e0 && f0 + F > s0) || continue
        for o in 1:no
            s = lf.offsets[j] + no * (i - 1) + o
            st = lf.status[s]
            if st == ST_SKIPPED
                nskip += 1
                continue
            end
            nfrag += 1
            if st == ST_MISSING
                nmiss += 1
            elseif st == ST_NOT_PROPER
                nnp += 1
            elseif st == ST_TIE_BELOW2
                # proper concordant tie with fragment MAPQ <= 1: never kept at cutoffs >= 2
            else
                q = lf.mapq[s]
                for c in 1:nc
                    q >= cutoffs[c] || continue
                    st == ST_CORRECT ? (ok[c] += 1) : (wrong[c] += 1)
                end
            end
        end
    end
    return (; nfrag, nskip, nmiss, nnp, ok, wrong)
end

function push_summary!(summary, id, chrom, L, F, cutoffs, n, ectopic, mind)
    for (c, cut) in enumerate(cutoffs)
        kept = n.ok[c] + n.wrong[c]
        pushrow!(summary, (locus_id=id, chrom=chrom, L=Int32(L), F=Int32(F), mapq_cutoff=Int32(cut),
                           n_fragments=n.nfrag, n_skipped_N=n.nskip, n_missing=n.nmiss, n_not_proper=n.nnp,
                           n_kept=kept, n_correct_kept=n.ok[c], n_wrong_kept=n.wrong[c],
                           frac_wrong_kept=kept == 0 ? NaN : n.wrong[c] / kept,
                           frac_correct=n.nfrag == 0 ? NaN : n.ok[c] / n.nfrag,
                           n_ectopic_landed=ectopic[c], min_denominator=Int32(mind)))
    end
end

"""Misplaced fragments of length index `j` landing on region rows `rows`, per cutoff."""
function count_landings(landings::AbstractVector{Landing}, j::Integer, rows::AbstractUnitRange, cutoffs)
    out = zeros(Int, length(cutoffs))
    @inbounds for ev in landings
        (ev.j == j && ev.a <= last(rows) && ev.b > first(rows)) || continue
        for (c, cut) in enumerate(cutoffs)
            ev.q >= cut && (out[c] += 1)
        end
    end
    return out
end

"""Rows of `region`'s tracks that belong to `locus`."""
locus_rows(locus::Locus, region::Locus) = locus.start0-region.start0+1:locus.end0-region.start0

"""
    region_summaries!(summary, region, members, lf, landings, ns, L, Fs, cutoffs) -> totals

Per-locus summary rows (fragments overlapping each member locus) and per-(F, cutoff)
totals over the whole region for the genome-wide rows (each fragment counted once).
"""
function region_summaries!(summary, region::Locus, members::AbstractVector{Locus}, lf::LocusFrags,
                           landings::AbstractVector{Landing}, ns::AbstractMatrix{UInt16}, L, Fs, cutoffs)
    totals = Dict{Tuple{Int,Int},NTuple{8,Int}}()
    for (j, F) in enumerate(Fs)
        minds = Int[]
        for l in members
            rows = locus_rows(l, region)
            mind = Int(minimum(view(ns, rows, j)))
            push!(minds, mind)
            push_summary!(summary, l.id, l.chrom, L, F, cutoffs,
                          count_fragments(lf, j, F, l.start0, l.end0, cutoffs),
                          count_landings(landings, j, rows, cutoffs), mind)
        end
        n = count_fragments(lf, j, F, region.start0, region.end0, cutoffs)
        ect = count_landings(landings, j, 1:length(region), cutoffs)
        for (c, cut) in enumerate(cutoffs)
            totals[(F, cut)] = (n.nfrag, n.nskip, n.nmiss, n.nnp, n.ok[c], n.wrong[c], ect[c], minimum(minds))
        end
    end
    return totals
end

function genome_wide_rows!(summary, L, all_totals)
    for key in sort!(collect(keys(first(all_totals))))
        t = [tot[key] for tot in all_totals]
        nfrag, nskip, nmiss, nnp, ok, wrong, ect = (sum(x[i] for x in t) for i in 1:7)
        kept = ok + wrong
        pushrow!(summary, (locus_id="ALL", chrom="", L=Int32(L), F=Int32(key[1]), mapq_cutoff=Int32(key[2]),
                           n_fragments=nfrag, n_skipped_N=nskip, n_missing=nmiss, n_not_proper=nnp,
                           n_kept=kept, n_correct_kept=ok, n_wrong_kept=wrong,
                           frac_wrong_kept=kept == 0 ? NaN : wrong / kept,
                           frac_correct=nfrag == 0 ? NaN : ok / nfrag, n_ectopic_landed=ect,
                           min_denominator=Int32(minimum(x[8] for x in t))))
    end
end

function bleed_rows!(bleed_tbl, sites_tbl, loci, L, cutoffs, bleed, sites, refnames; min_site_mapq::Integer=0)
    lid(d) = d == 0 ? "elsewhere" : loci[d].id
    agg = Dict{NTuple{4,Int},Int}()
    for ((k, d, F, q), n) in bleed, c in cutoffs
        q >= c && (agg[(k, d, F, c)] = get(agg, (k, d, F, c), 0) + n)
    end
    for key in sort!(collect(keys(agg)))
        k, d, F, c = key
        pushrow!(bleed_tbl, (origin_locus=loci[k].id, dest_locus=lid(d), L=Int32(L), F=Int32(F),
                             mapq_cutoff=Int32(c), n_fragments=agg[key]))
    end
    agg_sites = Dict{NTuple{5,Int},Int}()
    for ((k, r, bin, d, q, _), n) in sites
        q >= min_site_mapq || continue
        skey = (k, r, bin, d, q)
        agg_sites[skey] = get(agg_sites, skey, 0) + n
    end
    for key in sort!(collect(keys(agg_sites)))
        k, r, bin, d, q = key
        pushrow!(sites_tbl, (origin_locus=loci[k].id, L=Int32(L), dest_chrom=refnames[r],
                             dest_bin_start0=bin * SITE_BIN, dest_bin_end0=(bin + 1) * SITE_BIN,
                             dest_locus=lid(d), fragment_mapq=Int32(q), n_fragments=agg_sites[key]))
    end
end

function read_tiling(path::AbstractString)
    d = Dict{Tuple{String,Int,Int},Tuple{Int,Int}}()
    for (i, line) in enumerate(eachline(path))
        i == 1 && continue
        f = split(line, '\t')
        d[(String(f[1]), parse(Int, f[2]), parse(Int, f[3]))] = (parse(Int, f[7]), parse(Int, f[8]))
    end
    return d
end

function write_table(path::AbstractString, tbl::NamedTuple)
    isfile(path) && rm(path)
    # Parquet.jl cannot write zero-row tables
    if isempty(first(tbl))
        @info "No rows for $(basename(path)); file not written"
        return
    end
    write_parquet(path, tbl)
end

# ---- Streaming POSIX USTAR store for Zarr (avoids 450k chunk files on disk) ----

mutable struct TarZarrStore <: Zarr.ZarrCore.AbstractStore
    tar_path::String
    prefix::String
    io::IOStream
    lock::ReentrantLock
    meta::Dict{String,Vector{UInt8}}   # tiny .z* metadata entries, written at close after consolidation
    closed::Bool
end

function TarZarrStore(tar_path::AbstractString; prefix::AbstractString="mappability.zarr")
    isfile(tar_path) && rm(tar_path)
    mkpath(dirname(abspath(tar_path)))
    return TarZarrStore(String(tar_path), rstrip(String(prefix), '/'), open(tar_path, "w"),
                        ReentrantLock(), Dict{String,Vector{UInt8}}(), false)
end

is_zarr_meta(key::AbstractString) = startswith(basename(key), ".z")

function write_ustar_entry!(io::IO, name::AbstractString, data::AbstractVector{UInt8})
    hdr = zeros(UInt8, 512)
    nb = codeunits(String(name))
    if length(nb) <= 100
        copyto!(hdr, 1, nb, 1, length(nb))
    else
        sep = findlast(==(UInt8('/')), nb)
        (sep === nothing || sep - 1 > 155 || length(nb) - sep > 100) &&
            error("tar entry path too long for USTAR: $name")
        copyto!(hdr, 346, nb, 1, sep - 1)                 # prefix (155 B at 345)
        copyto!(hdr, 1, nb, sep + 1, length(nb) - sep)    # name (100 B at 0)
    end
    put_oct!(off, width, val) = begin
        s = lpad(string(val; base=8), width - 1, '0') * "\0"
        copyto!(hdr, off, codeunits(s), 1, width)
    end
    put_oct!(101, 8, 0o644)                               # mode
    put_oct!(109, 8, 0)                                   # uid
    put_oct!(117, 8, 0)                                   # gid
    put_oct!(125, 12, length(data))                       # size (11 octal + NUL)
    put_oct!(137, 12, round(Int, time()))                 # mtime
    fill!(view(hdr, 149:156), UInt8(' '))                 # chksum placeholder
    hdr[157] = UInt8('0')                                 # typeflag: regular file
    copyto!(hdr, 258, codeunits("ustar\0"), 1, 6)
    copyto!(hdr, 264, codeunits("00"), 1, 2)
    chk = sum(Int, hdr)
    cs = lpad(string(chk; base=8), 6, '0') * "\0 "
    copyto!(hdr, 149, codeunits(cs), 1, 8)

    write(io, hdr)
    write(io, data)
    rem512 = mod(length(data), 512)
    rem512 == 0 || write(io, zeros(UInt8, 512 - rem512))
    return nothing
end

function Base.getindex(s::TarZarrStore, k::String)
    return lock(() -> get(s.meta, k, nothing), s.lock)
end

function Base.setindex!(s::TarZarrStore, v, k::String)
    bytes = v isa Vector{UInt8} ? v : Vector{UInt8}(v)
    lock(s.lock) do
        s.closed && error("TarZarrStore is already closed")
        if is_zarr_meta(k)
            s.meta[k] = copy(bytes)
        else
            write_ustar_entry!(s.io, "$(s.prefix)/$k", bytes)
        end
    end
    return v
end

function Base.delete!(s::TarZarrStore, k::String)
    lock(() -> delete!(s.meta, k), s.lock)
    return s
end

function Zarr.ZarrCore.subdirs(s::TarZarrStore, p)
    pre = isempty(p) ? "" : rstrip(p, '/') * "/"
    out = Set{String}()
    lock(s.lock) do
        for k in keys(s.meta)
            startswith(k, pre) || continue
            rest = SubString(k, ncodeunits(pre) + 1)
            idx = findfirst('/', rest)
            idx === nothing || push!(out, String(SubString(rest, 1, idx - 1)))
        end
    end
    return sort!(collect(out))
end

function Zarr.ZarrCore.subkeys(s::TarZarrStore, p)
    pre = isempty(p) ? "" : rstrip(p, '/') * "/"
    out = String[]
    lock(s.lock) do
        for k in keys(s.meta)
            startswith(k, pre) || continue
            rest = SubString(k, ncodeunits(pre) + 1)
            occursin('/', rest) || push!(out, String(rest))
        end
    end
    return sort!(out)
end

Zarr.ZarrCore.storagesize(s::TarZarrStore, p) = 0

function close_tar_store!(s::TarZarrStore)
    lock(s.lock) do
        s.closed && return
        for k in sort!(collect(keys(s.meta)))
            write_ustar_entry!(s.io, "$(s.prefix)/$k", s.meta[k])
        end
        write(s.io, zeros(UInt8, 1024))
        close(s.io)
        s.closed = true
    end
    return s.tar_path
end

# ---- Chunk-aligned slab writer ----

const CHUNK_POSITIONS = 16_384
const SLAB_CHUNKS = 64

"""
    write_read_length_tracks!(store, t, L, regions, loci, members, locus_index, lf_vec, landings_vec, Fs, cutoffs)
        -> (; summary, all_totals)

Compute per-base tracks and per-locus summaries for one read length `L` (channel index `t`),
writing Zarr chunks strictly in chunk-aligned `16_384`-position slabs in parallel across
threads. Each Zarr chunk is compressed and written once, avoiding partial-chunk
read-modify-writes and global Blosc locks.
"""
function write_read_length_tracks!(store, t::Integer, L::Integer, regions::Vector{Locus}, loci::Vector{Locus},
                                   members::Vector{Vector{Locus}}, locus_index::Dict{String,Int},
                                   lf_vec::Vector{LocusFrags}, landings_vec::Vector{Vector{Landing}},
                                   Fs::Vector{Int}, cutoffs::Vector{Int})
    nR, nLoci, nF, ncut = length(regions), length(loci), length(Fs), length(cutoffs)
    npos = store.offsets[end]
    chunk = store.chunk
    slab_len = SLAB_CHUNKS * chunk
    n_slabs = cld(npos, slab_len)

    region_of_locus = zeros(Int, nLoci)
    locus_rows_in_reg = Vector{UnitRange{Int}}(undef, nLoci)
    for k in 1:nR, l in members[k]
        i = locus_index[l.id]
        region_of_locus[i] = k
        locus_rows_in_reg[i] = locus_rows(l, regions[k])
    end

    last_slab_of_region = zeros(Int, nR)
    loci_in_slab = [Int[] for _ in 1:n_slabs]
    for i in 1:nLoci
        a, b = store.offsets[i] + 1, store.offsets[i + 1]
        a > b && continue
        sa, sb = cld(a, slab_len), cld(b, slab_len)
        for s in sa:sb
            push!(loci_in_slab[s], i)
        end
        k = region_of_locus[i]
        last_slab_of_region[k] = max(last_slab_of_region[k], sb)
    end

    region_out = Vector{Any}(undef, nR)
    computed = falses(nR)
    active_tracks = Dict{Int,Tuple{Matrix{UInt16},Array{UInt16,3},Array{UInt16,3}}}()

    buf_ns = Matrix{UInt16}(undef, min(slab_len, max(1, npos)), nF)
    buf_nc = Array{UInt16}(undef, min(slab_len, max(1, npos)), nF, ncut)
    buf_ne = Array{UInt16}(undef, min(slab_len, max(1, npos)), nF, ncut)

    for s in 1:n_slabs
        s_start = (s - 1) * slab_len + 1
        s_end = min(s * slab_len, npos)
        s_len = s_end - s_start + 1

        needed = Int[]
        seen_k = Set{Int}()
        for i in loci_in_slab[s]
            k = region_of_locus[i]
            if !computed[k] && !(k in seen_k)
                push!(needed, k)
                push!(seen_k, k)
            end
        end
        if !isempty(needed)
            built = Vector{Tuple{Int,Matrix{UInt16},Array{UInt16,3},Array{UInt16,3},Any,Any}}(undef, length(needed))
            Threads.@threads :dynamic for idx in eachindex(needed)
                k = needed[idx]
                r = regions[k]
                ns = Matrix{UInt16}(undef, length(r), nF)
                ncor = Array{UInt16}(undef, length(r), nF, ncut)
                nect = Array{UInt16}(undef, length(r), nF, ncut)
                region_tracks!(ns, ncor, nect, r, lf_vec[k], landings_vec[k], Fs, cutoffs)
                summ = new_summary()
                tot = region_summaries!(summ, r, members[k], lf_vec[k], landings_vec[k], ns, L, Fs, cutoffs)
                built[idx] = (k, ns, ncor, nect, summ, tot)
            end
            for (k, ns, ncor, nect, summ, tot) in built
                active_tracks[k] = (ns, ncor, nect)
                region_out[k] = (; summary=summ, tot)
                computed[k] = true
            end
        end

        ov_loci = loci_in_slab[s]
        Threads.@threads :dynamic for idx in eachindex(ov_loci)
            i = ov_loci[idx]
            la, lb = store.offsets[i] + 1, store.offsets[i + 1]
            ga, gb = max(la, s_start), min(lb, s_end)
            ga <= gb || continue
            k = region_of_locus[i]
            ns, ncor, nect = active_tracks[k]
            rr_full = locus_rows_in_reg[i]
            r_off = ga - la
            rr = (first(rr_full) + r_off):(first(rr_full) + r_off + (gb - ga))
            ba, bb = ga - s_start + 1, gb - s_start + 1
            buf_ns[ba:bb, :] = view(ns, rr, :)
            buf_nc[ba:bb, :, :] = view(ncor, rr, :, :)
            buf_ne[ba:bb, :, :] = view(nect, rr, :, :)
        end

        n_c = cld(s_len, chunk)
        Threads.@threads :dynamic for ci in 1:n_c
            ca = (ci - 1) * chunk + 1
            cb = min(ci * chunk, s_len)
            ga = s_start + ca - 1
            gb = s_start + cb - 1
            store.n_simulated[ga:gb, :, t] = view(buf_ns, ca:cb, :)
            store.n_correct[ga:gb, :, :, t] = view(buf_nc, ca:cb, :, :)
            store.n_ectopic[ga:gb, :, :, t] = view(buf_ne, ca:cb, :, :)
        end

        for k in collect(keys(active_tracks))
            last_slab_of_region[k] <= s && delete!(active_tracks, k)
        end
    end

    # Ensure any 0-length locus region (impossible via validate_loci, guarded defensively) is summarised
    for k in 1:nR
        if !computed[k]
            r = regions[k]
            ns = Matrix{UInt16}(undef, length(r), nF)
            ncor = Array{UInt16}(undef, length(r), nF, ncut)
            nect = Array{UInt16}(undef, length(r), nF, ncut)
            region_tracks!(ns, ncor, nect, r, lf_vec[k], landings_vec[k], Fs, cutoffs)
            summ = new_summary()
            tot = region_summaries!(summ, r, members[k], lf_vec[k], landings_vec[k], ns, L, Fs, cutoffs)
            region_out[k] = (; summary=summ, tot)
        end
    end

    summary = new_summary()
    foreach(ro -> appendcols!(summary, ro.summary), region_out)
    genome_wide_rows!(summary, L, [ro.tot for ro in region_out])
    return summary
end

# ---- Channel deduplication helpers for scoring ----

struct BorrowedChannel
    F::Int
    j_global::Int
    status_by_reg::Vector{Vector{UInt8}}
    mapq_by_reg::Vector{Vector{UInt8}}
    landings_by_reg::Vector{Vector{Landing}}
    bleed::Dict{NTuple{4,Int},Int}
    sites::Dict{NTuple{6,Int},Int}
    pairs::Int
    records::Int
    prefiltered::Bool
end

function extract_channel_slice(F::Int, j_global::Int, frags::Vector{LocusFrags},
                               landings::Vector{Vector{Landing}},
                               bleed::Dict{NTuple{4,Int},Int},
                               sites::Dict{NTuple{6,Int},Int},
                               prefiltered::Bool)
    nR = length(frags)
    st_reg = Vector{Vector{UInt8}}(undef, nR)
    mq_reg = Vector{Vector{UInt8}}(undef, nR)
    ld_reg = [Landing[] for _ in 1:nR]
    pairs = 0
    for k in 1:nR
        lf = frags[k]
        rng = lf.offsets[j_global]+1:lf.offsets[j_global+1]
        st_reg[k] = lf.status[rng]
        mq_reg[k] = lf.mapq[rng]
        pairs += count(s -> s != ST_MISSING && s != ST_SKIPPED, st_reg[k])
        for ev in landings[k]
            ev.j == j_global && push!(ld_reg[k], ev)
        end
    end
    b_sub = Dict(k => v for (k, v) in bleed if k[3] == F)
    s_sub = Dict(k => v for (k, v) in sites if k[6] == F)
    return BorrowedChannel(F, j_global, st_reg, mq_reg, ld_reg, b_sub, s_sub, pairs, 2 * pairs, prefiltered)
end

"""
    score_simulation(simdir; bam_dir, out, cutoffs, tolerance=0, frag_mapq="min", fasta=nothing,
                     read_lengths=nothing, tar_zarr=false)

Phase 2 scoring. Reads pre-scanned `.scan.gz` shards (`sim_L{L}_*.scan.gz` or `sim_L{L}.scan.gz`)
or legacy BAMs (`sim_L{L}.bam` or `sim_L{L}_*.bam`), reconstructs any deduplicated `F <= L`
channels across read lengths, and writes `mappability.zarr` (or `mappability.zarr.tar` directly
in memory when `tar_zarr=true`), `misplacement_summary.parquet`, `bleed_matrix.parquet`,
`misplaced_sites.parquet` and `score.toml` to `out`.
"""
function score_simulation(simdir::AbstractString; bam_dir::AbstractString=joinpath(simdir, "aln"),
               out::AbstractString=joinpath(simdir, "scores"),
               cutoffs::AbstractVector{<:Integer}=parse_int_list(DEFAULT_CUTOFFS),
               tolerance::Integer=0, frag_mapq::AbstractString="min",
               fasta::Union{Nothing,AbstractString}=nothing,
               read_lengths::Union{Nothing,AbstractVector{<:Integer}}=nothing,
               tar_zarr::Bool=false)
    meta = read_simulate_toml(simdir)
    grid = meta["grid"]
    Fs = Vector{Int}(grid["fragment_lengths"])
    all_Ls = Vector{Int}(grid["read_lengths"])
    tile_step = Int(grid["step"])
    orients = parse_orientation(grid["orientation"])
    Ls = read_lengths === nothing ? copy(all_Ls) : sort!(collect(Int, read_lengths))
    issubset(Ls, all_Ls) || error("read lengths $Ls were not all simulated ($all_Ls)")
    isempty(cutoffs) && throw(ArgumentError("no MAPQ cutoffs given"))
    any(<(0), cutoffs) && throw(ArgumentError("MAPQ cutoffs must be >= 0"))
    cuts = sort!(unique!(collect(Int, cutoffs)))
    rule = get(FRAG_MAPQ_RULES, frag_mapq, nothing)
    rule === nothing && error("--frag-mapq must be one of: " * join(sort!(collect(keys(FRAG_MAPQ_RULES))), ", "))
    tolerance >= 0 || error("tolerance must be >= 0")

    use_scans = has_scan_shards(bam_dir)
    dedup = use_scans && Bool(get(grid, "dedup_channels", false))
    # If scoring a subset of read lengths under dedup, ensure any canonical owner read lengths are loaded too
    needed_Ls = if dedup
        sort!(unique!([Ls; [canonical_read_length(all_Ls, L, F) for L in Ls for F in Fs]]))
    else
        copy(Ls)
    end

    shard_files = Dict{Int,Vector{String}}()
    for L in needed_Ls
        owned = dedup ? owned_fragment_lengths(all_Ls, L, Fs) : Fs
        if use_scans
            isempty(owned) || (shard_files[L] = scan_shard_paths(bam_dir, L))
        else
            shard_files[L] = bam_paths(bam_dir, L)
        end
    end

    fa = IndexedFasta(something(fasta, meta["reference"]["fasta"]))
    loci = read_loci(joinpath(simdir, "loci.tsv"))
    regions_tsv = joinpath(simdir, "regions.tsv")
    isfile(regions_tsv) || error("$regions_tsv not found; re-run `unimap simulate` or `unimap plan` with this version")
    regions = read_loci(regions_tsv)
    locus_index = Dict(l.id => k for (k, l) in enumerate(loci))
    members = [[loci[locus_index[id]] for id in region_members(r)] for r in regions]
    tiling = read_tiling(joinpath(simdir, "tiling.tsv"))
    checksum = meta["reference"]["sha256"]
    global_Fidx = Dict(F => j for (j, F) in enumerate(Fs))
    locus_bychrom = interval_index(loci)
    region_bychrom = interval_index(regions)
    reg_index = Dict(r.id => k for (k, r) in enumerate(regions))

    fmax = maximum(Fs)
    2fmax <= typemax(UInt16) || error("fragment length $fmax is too large for UInt16 denominators")
    padded = [sim_region(r, fmax, chrom_length(fa, r.chrom)) for r in regions]
    seqs = [fetch_seq(fa, r.chrom, p...) for (r, p) in zip(regions, padded)]
    bads = [non_acgt_prefix(s) for s in seqs]

    mkpath(out)
    zpath = joinpath(out, "mappability.zarr")
    store = create_track_store(zpath, loci, Ls, Fs, cuts;
                               tar_zarr,
                               attrs=Dict("genome_checksum" => checksum, "fragment_mapq_rule" => frag_mapq,
                                          "tolerance" => tolerance, "step" => tile_step,
                                          "orientation" => grid["orientation"],
                                          "precision_sources" => [r.id for r in regions]))
    nR = length(regions)
    @info "Scoring $(length(loci)) loci in $(nR) regions" read_lengths = join(Ls, ",") cutoffs = join(cuts, ",") mode = (use_scans ? "scan-shards" : "bam") shards = sum(length, values(shard_files); init=0) tar_zarr threads = Threads.nthreads()

    # Cache of borrowed channels (owner_L, F) -> BorrowedChannel, kept only while needed by a larger L
    borrowed_cache = Dict{Tuple{Int,Int},BorrowedChannel}()
    last_consumer = Dict{Tuple{Int,Int},Int}()
    if dedup
        for L in Ls, F in Fs
            ow = canonical_read_length(all_Ls, L, F)
            if ow != L
                last_consumer[(ow, F)] = max(get(last_consumer, (ow, F), ow), L)
            end
        end
    end

    all_summary, all_bleed, all_sites = new_summary(), new_bleed(), new_sites()
    stats_by_L = Dict{Int,ScanStats}()
    bt2_ver_from_shards = "unknown"
    any_prefiltered = false
    out_t = 0

    for L in needed_Ls
        produce_output = L in Ls
        produce_output && (out_t += 1)

        # 1. Build full-Fs LocusFrags for this L and validate denominators against tiling.tsv
        frags_L = Vector{LocusFrags}(undef, nR)
        Threads.@threads :dynamic for k in 1:nR
            r = regions[k]
            lf = frags_L[k] = LocusFrags(r, seqs[k], padded[k][1], chrom_length(fa, r.chrom), L, Fs, tile_step, orients;
                                         bad_prefix=bads[k])
            for (j, F) in enumerate(Fs)
                exp = get(tiling, (r.id, L, F), nothing)
                exp === nothing && error("tiling.tsv has no row for ($(r.id), L=$L, F=$F)")
                got = (length(lf.starts[j]),
                       count(==(ST_SKIPPED), view(lf.status, lf.offsets[j]+1:lf.offsets[j+1])) ÷ length(orients))
                exp == got || error("tiling mismatch for ($(r.id), L=$L, F=$F): simulate wrote (starts, N-skipped) = " *
                                    "$exp, rescoring expects $got; was the reference changed?")
            end
        end

        # 2. Populate fates either from .scan.gz shards (+ borrowed channels) or from BAM shards
        sc = if use_scans
            load_and_merge_scan_shards!(frags_L, L, all_Ls, Fs, global_Fidx, get(shard_files, L, String[]),
                                        borrowed_cache, cuts, dedup, fa.names)
        else
            ctx = ScoreContext(loci, regions, reg_index, global_Fidx, global_Fidx, locus_bychrom, region_bychrom,
                               tolerance, rule)
            paths = shard_files[L]
            order = sortperm(paths; by=p -> -filesize(p))
            parts = Vector{Any}(undef, length(paths))
            Threads.@threads :dynamic for idx in eachindex(order)
                i = order[idx]
                parts[i] = scan_bam!(frags_L, ctx, paths[i])
            end
            res = merge_scans(parts, frags_L, paths)
            (; res..., bt2_version="unknown", prefiltered=false)
        end

        sc.bt2_version == "unknown" || (bt2_ver_from_shards = sc.bt2_version)
        any_prefiltered |= sc.prefiltered

        # Cache any channels owned by L that a larger L in needed_Ls will borrow
        if dedup
            for (j, F) in enumerate(Fs)
                if haskey(last_consumer, (L, F)) && last_consumer[(L, F)] > L
                    borrowed_cache[(L, F)] = extract_channel_slice(F, j, frags_L, sc.landings, sc.bleed, sc.sites, sc.prefiltered)
                end
            end
            for key in collect(keys(borrowed_cache))
                last_consumer[key] <= L && delete!(borrowed_cache, key)
            end
        end

        if produce_output
            summ = write_read_length_tracks!(store, out_t, L, regions, loci, members, locus_index,
                                             frags_L, sc.landings, Fs, cuts)
            bleed_tbl, sites_tbl = new_bleed(), new_sites()
            min_q = sc.prefiltered ? minimum(cuts) : 0
            isempty(sc.refnames) || bleed_rows!(bleed_tbl, sites_tbl, loci, L, cuts, sc.bleed, sc.sites, sc.refnames;
                                                min_site_mapq=min_q)
            appendcols!(all_summary, summ)
            appendcols!(all_bleed, bleed_tbl)
            appendcols!(all_sites, sites_tbl)
            stats_by_L[L] = sc.stats
            @info "Scored L=$L" shards = length(get(shard_files, L, String[])) pairs = sc.stats.pairs incomplete = sc.stats.incomplete
        end
    end

    Zarr.consolidate_metadata(store.group)
    final_track_path = store.tar_store === nothing ? zpath : close_tar_store!(store.tar_store)

    write_table(joinpath(out, "misplacement_summary.parquet"), all_summary)
    write_table(joinpath(out, "bleed_matrix.parquet"), all_bleed)
    write_table(joinpath(out, "misplaced_sites.parquet"), all_sites)

    align_toml = joinpath(simdir, "align.toml")
    version_txt = joinpath(bam_dir, "bowtie2_version.txt")
    bt2_ver = isfile(version_txt) ? read(version_txt, String) : bt2_ver_from_shards
    bams_meta = Dict{String,Any}()
    for L in Ls
        ps = get(shard_files, L, String[])
        bams_meta[string(L)] = isempty(ps) ? "deduplicated" : (length(ps) == 1 ? abspath(only(ps)) : abspath.(ps))
    end
    smeta = Dict{String,Any}(
        "unimap" => Dict("version" => string(pkgversion(@__MODULE__)), "git_commit" => git_commit(),
                         "created" => string(now()), "julia" => string(VERSION)),
        "reference" => Dict("fasta" => abspath(fa.path), "sha256" => checksum),
        "simulation" => Dict("dir" => abspath(simdir), "grid" => grid),
        "alignment" => Dict("settings" => isfile(align_toml) ? TOML.parsefile(align_toml) : "unknown",
                            "bowtie2_version" => bt2_ver,
                            "prefiltered" => any_prefiltered,
                            "bams" => bams_meta),
        "scoring" => Dict("mapq_cutoffs" => cuts, "tolerance" => tolerance,
                          "fragment_mapq_rule" => frag_mapq, "coverage" => "fragment span",
                          "site_bin" => SITE_BIN, "tar_zarr" => tar_zarr),
        "bam_stats" => Dict(string(L) => Dict("records" => stats_by_L[L].records,
                                              "pairs" => stats_by_L[L].pairs,
                                              "incomplete_pairs" => stats_by_L[L].incomplete)
                            for L in Ls),
    )
    open(io -> TOML.print(io, smeta), joinpath(out, "score.toml"), "w")
    @info "Wrote scores" out tracks = final_track_path
    return (; tracks=final_track_path, summary=all_summary, bleed=all_bleed, sites=all_sites)
end

"""
    create_track_store(path, loci, Ls, Fs, cutoffs; attrs, tar_zarr=false)
        -> (; group, n_simulated, n_correct, n_ectopic, offsets, chunk, tar_store)

Zarr (v2) group holding per-base fragment counts for all loci concatenated end to end:

- `n_simulated[position, F, L]` (UInt16): simulated fragments covering the base
- `n_correct[position, F, mapq_cutoff, L]` (UInt16): of those, placed back correctly with MAPQ ≥ cutoff
- `n_ectopic[position, F, mapq_cutoff, L]` (UInt16, saturating): misplaced fragments from the
  simulated panel that landed on the base with MAPQ ≥ cutoff
- 1-D coordinate arrays `L`, `F`, `mapq_cutoff`

Uses thread-safe `Zarr.ZstdCompressor(level=3)` so chunk compression runs lock-free across all
threads. When `tar_zarr=true`, streams chunks directly into `path * ".tar"` without creating
individual chunk files on disk.
"""
function create_track_store(path::AbstractString, loci::AbstractVector{Locus}, Ls, Fs, cutoffs;
                            attrs::AbstractDict=Dict{String,Any}(), tar_zarr::Bool=false)
    isdir(path) && rm(path; recursive=true)
    offsets = [0; cumsum(length.(loci))]
    npos, nF, nc, nL = offsets[end], length(Fs), length(cutoffs), length(Ls)
    chunk = min(CHUNK_POSITIONS, max(1, npos))
    comp = Zarr.ZstdCompressor(level=3)
    loci_attr = [Dict("locus_id" => l.id, "chrom" => l.chrom, "start0" => l.start0, "end0" => l.end0,
                      "strand" => string(l.strand), "offset" => offsets[k]) for (k, l) in enumerate(loci)]
    gattrs = merge(Dict{String,Any}(attrs), Dict("loci" => loci_attr, "read_lengths" => collect(Int, Ls),
                   "fragment_lengths" => collect(Int, Fs), "mapq_cutoffs" => collect(Int, cutoffs),
                   "n_positions" => npos, "log_ratio_pseudocount" => LOG_RATIO_PSEUDOCOUNT))
    tar_store = tar_zarr ? TarZarrStore(path * ".tar"; prefix=basename(rstrip(path, '/'))) : nothing
    g = tar_store === nothing ? zgroup(path; attrs=gattrs) : zgroup(tar_store, ""; attrs=gattrs)
    dims4 = Dict("_ARRAY_DIMENSIONS" => ["L", "mapq_cutoff", "F", "position"])
    n_simulated = zcreate(UInt16, g, "n_simulated", npos, nF, nL; chunks=(chunk, nF, 1), fill_value=UInt16(0),
                          compressor=comp, attrs=Dict("_ARRAY_DIMENSIONS" => ["L", "F", "position"]))
    n_correct = zcreate(UInt16, g, "n_correct", npos, nF, nc, nL; chunks=(chunk, nF, nc, 1),
                        fill_value=UInt16(0), compressor=comp, attrs=dims4)
    n_ectopic = zcreate(UInt16, g, "n_ectopic", npos, nF, nc, nL; chunks=(chunk, nF, nc, 1),
                        fill_value=UInt16(0), compressor=comp, attrs=dims4)
    for (name, vals) in (("L", Ls), ("F", Fs), ("mapq_cutoff", cutoffs))
        z = zcreate(Int32, g, name, length(vals); attrs=Dict("_ARRAY_DIMENSIONS" => [name]))
        z[:] = Int32.(vals)
    end
    return (; group=g, n_simulated, n_correct, n_ectopic, offsets, chunk, tar_store)
end

"""
    locus_track(zarr, locus_id; L, F, mapq_cutoff)
        -> (; chrom, start0, n_simulated, n_correct, n_ectopic, map_back, ectopic_rate, log2_ratio)

Per-base counts and derived quantities for one locus and channel from a `mappability.zarr`
(path or opened group). Position `i` of the vectors is genomic `start0 + i - 1` (0-based).
"""
function locus_track(g::Zarr.ZGroup, locus_id::AbstractString; L::Integer, F::Integer, mapq_cutoff::Integer)
    haskey(g.arrays, "n_correct") || error("store has no count arrays; re-run `unimap score` with this version")
    loci = g.attrs["loci"]
    k = findfirst(l -> l["locus_id"] == locus_id, loci)
    k === nothing && error("locus '$locus_id' is not in this store")
    idx(key, v) = something(findfirst(==(v), g.attrs[key]), 0)
    iL, iF, ic = idx("read_lengths", L), idx("fragment_lengths", F), idx("mapq_cutoffs", mapq_cutoff)
    (iL == 0 || iF == 0 || ic == 0) && error("(L=$L, F=$F, mapq_cutoff=$mapq_cutoff) is not on the stored grid")
    l = loci[k]
    rows = l["offset"]+1:l["offset"]+l["end0"]-l["start0"]
    ns = g["n_simulated"][rows, iF, iL]
    nc = g["n_correct"][rows, iF, ic, iL]
    ne = g["n_ectopic"][rows, iF, ic, iL]
    pc = get(g.attrs, "log_ratio_pseudocount", LOG_RATIO_PSEUDOCOUNT)
    return (; chrom=l["chrom"], start0=l["start0"], n_simulated=ns, n_correct=nc, n_ectopic=ne,
            map_back=map_back.(nc, ns), ectopic_rate=ectopic_rate.(ne, ns),
            log2_ratio=log2_ratio.(nc, ne; pseudocount=pc))
end

locus_track(path::AbstractString, locus_id::AbstractString; kw...) = locus_track(zopen(path), locus_id; kw...)
