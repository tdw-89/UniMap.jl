# ---- Fused 3-stage pre-filtering, streaming Bowtie2 alignment, and compact .scan.gz shards ----

const SCAN_MAGIC = UInt8.(codeunits("UMAPSCN1"))
const REF_CHUNK_BP = 8_000_000

const NT_FWD = let t = zeros(UInt64, 256)
    hA = 0x3c8bfbb395c60475
    hC = 0x3193c18562a02b4d
    hG = 0x20323ed082572325
    hT = 0x295549f54be24457
    for (c, h) in (('A', hA), ('a', hA), ('C', hC), ('c', hC),
                   ('G', hG), ('g', hG), ('T', hT), ('t', hT))
        t[UInt8(c) + 1] = h
    end
    t
end

const NT_RC = let t = zeros(UInt64, 256)
    for c in ('A', 'a', 'C', 'c', 'G', 'g', 'T', 't')
        rc = COMPLEMENT[UInt8(uppercase(c)) + 1]
        t[UInt8(c) + 1] = NT_FWD[rc + 1]
    end
    t
end

@inline nzhash(h::UInt64) = ifelse(h == 0x0000_0000_0000_0000, 0x0000_0000_0000_0001, h)

@inline function mix64(a::UInt64, b::UInt64)
    x = a ⊻ (b * 0x9e3779b97f4a7c15)
    x = (x ⊻ (x >> 30)) * 0xbf58476d1ce4e5b9
    x = (x ⊻ (x >> 27)) * 0x94d049bb133111eb
    return nzhash(x ⊻ (x >> 31))
end

@inline function nthash_fwd(seq::Vector{UInt8}, start1::Int, m::Int)
    h = 0x0000_0000_0000_0000
    @inbounds for t in 0:m-1
        h ⊻= bitrotate(NT_FWD[seq[start1 + t] + 1], m - 1 - t)
    end
    return nzhash(h)
end

@inline function match_fwd(ref::Vector{UInt8}, ri::Int, seq::Vector{UInt8}, si::Int, m::Int)
    @inbounds for t in 0:m-1
        ref[ri + t] == seq[si + t] || return false
    end
    return true
end

@inline function match_rc(ref::Vector{UInt8}, ri::Int, seq::Vector{UInt8}, si::Int, m::Int)
    @inbounds for t in 0:m-1
        COMPLEMENT[ref[ri + m - 1 - t] + 1] == seq[si + t] || return false
    end
    return true
end

# ---- Open-addressed flat hash structures for Stage A ----

struct EndFilter
    keys::Vector{UInt64}
    flags::Vector{UInt8}
    mask::Int
end

function EndFilter(cap_hint::Int)
    sz = 1
    while sz < max(16, 2 * cap_hint)
        sz <<= 1
    end
    return EndFilter(zeros(UInt64, sz), zeros(UInt8, sz), sz - 1)
end

@inline function end_insert!(ef::EndFilter, h::UInt64, flag::UInt8)
    idx = Int(h & UInt64(ef.mask)) + 1
    @inbounds while true
        k = ef.keys[idx]
        if k == 0x0000_0000_0000_0000
            ef.keys[idx] = h
            ef.flags[idx] = flag
            return true
        elseif k == h
            ef.flags[idx] |= flag
            return false
        end
        idx = (idx & ef.mask) + 1
    end
end

@inline function end_lookup(ef::EndFilter, h::UInt64)
    idx = Int(h & UInt64(ef.mask)) + 1
    @inbounds while true
        k = ef.keys[idx]
        k == h && return ef.flags[idx]
        k == 0x0000_0000_0000_0000 && return 0x00
        idx = (idx & ef.mask) + 1
    end
end

struct CSRKeyTable
    keys::Vector{UInt64}
    bucket_id::Vector{Int32}
    mask::Int
    offsets::Vector{Int32}      # length n_buckets + 1
    done::Vector{UInt8}         # length n_buckets (monotonic 0x00 -> 0x01)
end

function build_csr_table(raw_keys::Vector{UInt64})
    n = length(raw_keys)
    perm = sortperm(raw_keys)
    n_unique = 0
    prev = 0x0000_0000_0000_0000
    @inbounds for idx in perm
        k = raw_keys[idx]
        if k != prev
            n_unique += 1
            prev = k
        end
    end
    sz = 1
    while sz < max(16, 2 * n_unique)
        sz <<= 1
    end
    mask = sz - 1
    ht_keys = zeros(UInt64, sz)
    ht_bid = zeros(Int32, sz)
    offsets = Vector{Int32}(undef, n_unique + 1)
    b = 0
    prev = 0x0000_0000_0000_0000
    @inbounds for (pos, idx) in enumerate(perm)
        k = raw_keys[idx]
        if k != prev
            b += 1
            offsets[b] = Int32(pos)
            prev = k
            slot = Int(k & UInt64(mask)) + 1
            while ht_keys[slot] != 0x0000_0000_0000_0000
                slot = (slot & mask) + 1
            end
            ht_keys[slot] = k
            ht_bid[slot] = Int32(b)
        end
    end
    offsets[n_unique + 1] = Int32(n + 1)
    return CSRKeyTable(ht_keys, ht_bid, mask, offsets, zeros(UInt8, n_unique)), perm
end

@inline function csr_bucket(t::CSRKeyTable, h::UInt64)
    idx = Int(h & UInt64(t.mask)) + 1
    @inbounds while true
        k = t.keys[idx]
        k == h && return Int(t.bucket_id[idx])
        k == 0x0000_0000_0000_0000 && return 0
        idx = (idx & t.mask) + 1
    end
end

function ref_scan_chunks(fa::IndexedFasta, overlap::Int)
    chunks = Tuple{Int,String,Int,Int,Int}[]   # (chrom_id, chrom, c_start0, c_end0, fetch_start0)
    for (cid, cname) in enumerate(fa.names)
        clen = chrom_length(fa, cname)
        clen == 0 && continue
        for cs in 0:REF_CHUNK_BP:(clen - 1)
            ce = min(clen, cs + REF_CHUNK_BP)
            fs = cs == 0 ? 0 : max(0, cs - overlap)
            push!(chunks, (cid, cname, cs, ce, fs))
        end
    end
    return chunks
end

# Stage A1: single-span fragments (F <= L, so m == F and R1/R2 span the identical [f0, f0+F) interval).
function filter_exact_single_span_ties!(fa::IndexedFasta, chrom_id_of::Dict{String,Int},
                                        batch_regions::Vector{Locus}, seqs::Vector{Vector{UInt8}},
                                        padded::Vector{Tuple{Int,Int}}, frags::Vector{LocusFrags},
                                        j_local::Int, m::Int)
    no = length(frags[1].orients)
    raw_keys = UInt64[]
    raw_bk = Int32[]
    raw_i = Int32[]
    raw_f0 = Int32[]
    raw_rel = Int32[]
    for bk in eachindex(batch_regions)
        lf = frags[bk]
        rs = padded[bk][1]
        off = lf.offsets[j_local]
        st_j = lf.starts[j_local]
        seq = seqs[bk]
        @inbounds for (i, f0) in enumerate(st_j)
            slot1 = off + no * (i - 1) + 1
            lf.status[slot1] == ST_SKIPPED && continue
            rel = f0 - rs + 1
            push!(raw_keys, nthash_fwd(seq, rel, m))
            push!(raw_bk, Int32(bk))
            push!(raw_i, Int32(i))
            push!(raw_f0, Int32(f0))
            push!(raw_rel, Int32(rel))
        end
    end
    isempty(raw_keys) && return 0

    tbl, perm = build_csr_table(raw_keys)
    n_items = length(perm)
    it_bk = [raw_bk[p] for p in perm]
    it_i = [raw_i[p] for p in perm]
    it_f0 = [raw_f0[p] for p in perm]
    it_rel = [raw_rel[p] for p in perm]
    it_cid = [Int32(chrom_id_of[batch_regions[it_bk[idx]].chrom]) for idx in 1:n_items]
    is_tie = zeros(UInt8, n_items)

    chunks = ref_scan_chunks(fa, max(0, m - 1))
    Threads.@threads :dynamic for cidx in eachindex(chunks)
        cid, cname, _, ce, fs = chunks[cidx]
        ce - fs < m && continue
        ref = fetch_seq(fa, cname, fs, ce)
        n = length(ref)
        run_acgt = 0
        raw_hf = 0x0000_0000_0000_0000
        raw_hr = 0x0000_0000_0000_0000
        @inbounds for idx in 1:n
            b = ref[idx]
            vf = NT_FWD[b + 1]
            if vf == 0x0000_0000_0000_0000
                run_acgt = 0
                continue
            end
            run_acgt += 1
            run_acgt < m && continue
            w1 = idx - m + 1
            if run_acgt == m
                raw_hf = 0x0000_0000_0000_0000
                raw_hr = 0x0000_0000_0000_0000
                for t in 0:m-1
                    bt = ref[w1 + t]
                    raw_hf ⊻= bitrotate(NT_FWD[bt + 1], m - 1 - t)
                    raw_hr ⊻= bitrotate(NT_RC[bt + 1], t)
                end
            else
                b_old = ref[idx - m]
                raw_hf = bitrotate(raw_hf, 1) ⊻ bitrotate(NT_FWD[b_old + 1], m) ⊻ vf
                raw_hr = bitrotate(raw_hr, -1) ⊻ bitrotate(NT_RC[b_old + 1], -1) ⊻ bitrotate(NT_RC[b + 1], m - 1)
            end
            pos0 = fs + w1 - 1
            hf = nzhash(raw_hf)
            hr = nzhash(raw_hr)

            bid = csr_bucket(tbl, hf)
            if bid != 0 && tbl.done[bid] == 0x00
                all_done = true
                for p in tbl.offsets[bid]:(tbl.offsets[bid + 1] - 1)
                    if is_tie[p] == 0x00
                        if (cid != Int(it_cid[p]) || pos0 != Int(it_f0[p])) &&
                           match_fwd(ref, w1, seqs[it_bk[p]], Int(it_rel[p]), m)
                            is_tie[p] = 0x01
                        else
                            all_done = false
                        end
                    end
                end
                all_done && (tbl.done[bid] = 0x01)
            end

            bid_r = csr_bucket(tbl, hr)
            if bid_r != 0 && tbl.done[bid_r] == 0x00
                all_done = true
                for p in tbl.offsets[bid_r]:(tbl.offsets[bid_r + 1] - 1)
                    if is_tie[p] == 0x00
                        if (cid != Int(it_cid[p]) || pos0 != Int(it_f0[p])) &&
                           match_rc(ref, w1, seqs[it_bk[p]], Int(it_rel[p]), m)
                            is_tie[p] = 0x01
                        else
                            all_done = false
                        end
                    end
                end
                all_done && (tbl.done[bid_r] = 0x01)
            end
        end
    end

    marked = 0
    @inbounds for p in 1:n_items
        is_tie[p] == 0x01 || continue
        bk, i = Int(it_bk[p]), Int(it_i[p])
        lf = frags[bk]
        base = lf.offsets[j_local] + no * (i - 1)
        for o in 1:no
            lf.status[base + o] = ST_TIE_BELOW2
            lf.mapq[base + o] = 0x01
            marked += 1
        end
    end
    return marked
end

@inline function ring_prune!(ring::Vector{Tuple{Int,UInt64}}, min_pos0::Int)
    k = 0
    @inbounds for idx in eachindex(ring)
        ring[idx][1] < min_pos0 ? (k = idx) : break
    end
    k > 0 && deleteat!(ring, 1:k)
    return nothing
end

@inline function ring_push!(ring::Vector{Tuple{Int,UInt64}}, pos0::Int, h::UInt64)
    first_idx = 0
    cnt = 0
    @inbounds for idx in eachindex(ring)
        if ring[idx][2] == h
            cnt += 1
            first_idx == 0 && (first_idx = idx)
        end
    end
    cnt >= 2 && deleteat!(ring, first_idx)
    push!(ring, (pos0, h))
    return nothing
end

# Stage A2: paired-span fragments (all F > L share the single mate length m = L).
function filter_exact_paired_ties!(fa::IndexedFasta, chrom_id_of::Dict{String,Int},
                                   batch_regions::Vector{Locus}, seqs::Vector{Vector{UInt8}},
                                   padded::Vector{Tuple{Int,Int}}, frags::Vector{LocusFrags},
                                   L::Int, Fs_owned::Vector{Int}, fmax::Int)
    j_gt = [j for (j, F) in enumerate(Fs_owned) if F > L]
    isempty(j_gt) && return 0
    no = length(frags[1].orients)

    # Estimate distinct L-mer ends to size EndFilter cleanly
    est_ends = sum(bk -> max(1, cld(length(seqs[bk]), max(1, isempty(frags[bk].starts[first(j_gt)]) ? L : step(frags[bk].starts[first(j_gt)])))),
                   eachindex(batch_regions); init=0) * 2
    ef = EndFilter(est_ends)

    raw_keys = UInt64[]
    raw_bk = Int32[]
    raw_j = UInt8[]
    raw_i = Int32[]
    raw_a0 = Int32[]
    raw_b0 = Int32[]
    raw_ra = Int32[]

    for bk in eachindex(batch_regions)
        lf = frags[bk]
        seq = seqs[bk]
        rs = padded[bk][1]
        nseq = length(seq)
        nseq < L && continue
        # Cache L-mer hashes only at positions actually referenced by F > L starts/ends
        h_cache = Dict{Int,UInt64}()
        get_h(rel::Int) = get!(() -> nthash_fwd(seq, rel, L), h_cache, rel)

        for j in j_gt
            F = Fs_owned[j]
            off = lf.offsets[j]
            st_j = lf.starts[j]
            @inbounds for (i, f0) in enumerate(st_j)
                slot1 = off + no * (i - 1) + 1
                lf.status[slot1] == ST_SKIPPED && continue
                ra = f0 - rs + 1
                rb = ra + F - L
                hA = get_h(ra)
                hB = get_h(rb)
                end_insert!(ef, hA, 0x01)
                end_insert!(ef, hB, 0x02)
                push!(raw_keys, mix64(hA, hB))
                push!(raw_bk, Int32(bk))
                push!(raw_j, UInt8(j))
                push!(raw_i, Int32(i))
                push!(raw_a0, Int32(f0))
                push!(raw_b0, Int32(f0 + F - L))
                push!(raw_ra, Int32(ra))
            end
        end
    end
    isempty(raw_keys) && return 0

    tbl, perm = build_csr_table(raw_keys)
    n_items = length(perm)
    it_bk = [raw_bk[p] for p in perm]
    it_j = [raw_j[p] for p in perm]
    it_i = [raw_i[p] for p in perm]
    it_a0 = [raw_a0[p] for p in perm]
    it_b0 = [raw_b0[p] for p in perm]
    it_ra = [raw_ra[p] for p in perm]
    it_cid = [Int32(chrom_id_of[batch_regions[it_bk[idx]].chrom]) for idx in 1:n_items]
    is_tie = zeros(UInt8, n_items)

    max_gap = fmax - L
    chunks = ref_scan_chunks(fa, max(0, fmax - 1))
    Threads.@threads :dynamic for cidx in eachindex(chunks)
        cid, cname, cs, ce, fs = chunks[cidx]
        ce - fs < L && continue
        ref = fetch_seq(fa, cname, fs, ce)
        n = length(ref)
        ring_plus = Tuple{Int,UInt64}[]
        ring_minus = Tuple{Int,UInt64}[]
        sizehint!(ring_plus, 64)
        sizehint!(ring_minus, 64)
        run_acgt = 0
        raw_hf = 0x0000_0000_0000_0000
        raw_hr = 0x0000_0000_0000_0000

        @inbounds for idx in 1:n
            b = ref[idx]
            vf = NT_FWD[b + 1]
            if vf == 0x0000_0000_0000_0000
                run_acgt = 0
                continue
            end
            run_acgt += 1
            run_acgt < L && continue
            w1 = idx - L + 1
            if run_acgt == L
                raw_hf = 0x0000_0000_0000_0000
                raw_hr = 0x0000_0000_0000_0000
                for t in 0:L-1
                    bt = ref[w1 + t]
                    raw_hf ⊻= bitrotate(NT_FWD[bt + 1], L - 1 - t)
                    raw_hr ⊻= bitrotate(NT_RC[bt + 1], t)
                end
            else
                b_old = ref[idx - L]
                raw_hf = bitrotate(raw_hf, 1) ⊻ bitrotate(NT_FWD[b_old + 1], L) ⊻ vf
                raw_hr = bitrotate(raw_hr, -1) ⊻ bitrotate(NT_RC[b_old + 1], -1) ⊻ bitrotate(NT_RC[b + 1], L - 1)
            end

            b0 = fs + w1 - 1
            hf = nzhash(raw_hf)
            hr = nzhash(raw_hr)
            fl_f = end_lookup(ef, hf)
            fl_r = end_lookup(ef, hr)
            (fl_f == 0x00 && fl_r == 0x00) && continue

            min_a0 = b0 - max_gap
            isempty(ring_plus) || ring_prune!(ring_plus, min_a0)
            isempty(ring_minus) || ring_prune!(ring_minus, min_a0)

            (fl_f & 0x01 != 0x00) && ring_push!(ring_plus, b0, hf)
            (fl_r & 0x02 != 0x00) && ring_push!(ring_minus, b0, hr)

            # Only evaluate completions strictly owned by this chunk (warmup prefix populates rings only)
            (cs > 0 && b0 + L <= cs) && continue

            if fl_f & 0x02 != 0x00
                for (a0, hA) in ring_plus
                    bid = csr_bucket(tbl, mix64(hA, hf))
                    (bid == 0 || tbl.done[bid] == 0x01) && continue
                    wa = a0 - fs + 1
                    all_done = true
                    for p in tbl.offsets[bid]:(tbl.offsets[bid + 1] - 1)
                        if is_tie[p] == 0x00
                            ra = Int(it_ra[p])
                            rb = ra + Int(it_b0[p] - it_a0[p])
                            s_orig = seqs[it_bk[p]]
                            if (cid != Int(it_cid[p]) || a0 != Int(it_a0[p]) || b0 != Int(it_b0[p])) &&
                               match_fwd(ref, wa, s_orig, ra, L) && match_fwd(ref, w1, s_orig, rb, L)
                                is_tie[p] = 0x01
                            else
                                all_done = false
                            end
                        end
                    end
                    all_done && (tbl.done[bid] = 0x01)
                end
            end

            if fl_r & 0x01 != 0x00
                for (a0, hB) in ring_minus
                    bid = csr_bucket(tbl, mix64(hr, hB))
                    (bid == 0 || tbl.done[bid] == 0x01) && continue
                    wa = a0 - fs + 1
                    all_done = true
                    for p in tbl.offsets[bid]:(tbl.offsets[bid + 1] - 1)
                        if is_tie[p] == 0x00
                            ra = Int(it_ra[p])
                            rb = ra + Int(it_b0[p] - it_a0[p])
                            s_orig = seqs[it_bk[p]]
                            if (cid != Int(it_cid[p]) || a0 != Int(it_a0[p]) || b0 != Int(it_b0[p])) &&
                               match_rc(ref, wa, s_orig, rb, L) && match_rc(ref, w1, s_orig, ra, L)
                                is_tie[p] = 0x01
                            else
                                all_done = false
                            end
                        end
                    end
                    all_done && (tbl.done[bid] = 0x01)
                end
            end
        end
    end

    marked = 0
    @inbounds for p in 1:n_items
        is_tie[p] == 0x01 || continue
        bk, j, i = Int(it_bk[p]), Int(it_j[p]), Int(it_i[p])
        lf = frags[bk]
        base = lf.offsets[j] + no * (i - 1)
        for o in 1:no
            lf.status[base + o] = ST_TIE_BELOW2
            lf.mapq[base + o] = 0x01
            marked += 1
        end
    end
    return marked
end

function mark_exact_concordant_ties!(fa::IndexedFasta, batch_regions::Vector{Locus},
                                     seqs::Vector{Vector{UInt8}}, padded::Vector{Tuple{Int,Int}},
                                     frags::Vector{LocusFrags}, L::Int, Fs_owned::Vector{Int}, fmax::Int)
    chrom_id_of = Dict(name => idx for (idx, name) in enumerate(fa.names))
    n_ties = 0
    for (j, F) in enumerate(Fs_owned)
        if F <= L
            n_ties += filter_exact_single_span_ties!(fa, chrom_id_of, batch_regions, seqs, padded, frags, j, F)
        end
    end
    n_ties += filter_exact_paired_ties!(fa, chrom_id_of, batch_regions, seqs, padded, frags, L, Fs_owned, fmax)
    return n_ties
end

# ---- Bowtie2 capabilities, Stage B single-end pre-screen, and Stage C paired-end stream ----

function bowtie2_supports_sam_opt(bowtie2::AbstractString)
    try
        return occursin("--sam-opt-config", read(`$bowtie2 --help`, String))
    catch
        return false
    end
end

const PREFILTER_SAFE_FLAGS_NOARG = Set([
    "--very-fast", "--fast", "--sensitive", "--very-sensitive", "--end-to-end",
    "--mm", "--reorder", "--no-mixed", "--no-discordant", "--fr", "--phred33",
])
const PREFILTER_SAFE_FLAGS_ARG = Set(["-D", "-R", "-L", "-i", "--seed", "-X", "--maxins"])

function can_use_prefilter(prefilter::Bool, qual::Char, user_args::AbstractVector{<:AbstractString}, fmax::Integer)
    prefilter || return false
    qual == 'I' || (@info "Disabling pre-filtering because --qual is '$qual' (not 'I' / Q40)"; return false)
    k = 1
    while k <= length(user_args)
        a = user_args[k]
        if a in PREFILTER_SAFE_FLAGS_NOARG
            k += 1
        elseif a in PREFILTER_SAFE_FLAGS_ARG
            k < length(user_args) || return false
            if (a == "-X" || a == "--maxins") && parse(Int, user_args[k + 1]) != fmax
                @info "Disabling pre-filtering because aligner -X differs from maximum F ($fmax)"
                return false
            end
            k += 2
        elseif startswith(a, "--maxins=")
            parse(Int, a[10:end]) == fmax || return false
            k += 1
        else
            @info "Disabling pre-filtering due to custom bowtie2 flag '$a'"
            return false
        end
    end
    return true
end

function strip_paired_only_args(user_args::AbstractVector{<:AbstractString})
    out = String[]
    k = 1
    while k <= length(user_args)
        a = user_args[k]
        if a in ("--no-mixed", "--no-discordant", "--fr")
            k += 1
        elseif a in ("-X", "--maxins")
            k += 2
        elseif startswith(a, "--maxins=")
            k += 1
        else
            push!(out, String(a))
            k += 1
        end
    end
    return out
end

function parse_bowtie2_input_count(log_text::AbstractString)
    for line in eachsplit(log_text, '\n')
        s = strip(line)
        if endswith(s, "reads; of these:")
            return parse(Int, first(split(s)))
        end
    end
    return -1
end

function write_fasta_mate!(io::IO, header_prefix::AbstractString, seq::Vector{UInt8},
                           rel1::Int, m::Int, strand::Char, rev_buf::Vector{UInt8})
    write(io, UInt8('>'), header_prefix, UInt8('\n'))
    if strand == '+'
        write(io, view(seq, rel1:(rel1 + m - 1)))
    else
        @inbounds for k in 1:m
            rev_buf[k] = COMPLEMENT[seq[rel1 + m - k] + 1]
        end
        write(io, view(rev_buf, 1:m))
    end
    write(io, UInt8('\n'))
    return nothing
end

function write_fastq_mate!(io::IO, header_prefix::AbstractString, seq::Vector{UInt8},
                           rel1::Int, m::Int, strand::Char, rev_buf::Vector{UInt8}, qual_buf::Vector{UInt8})
    write(io, UInt8('@'), header_prefix, UInt8('\n'))
    if strand == '+'
        write(io, view(seq, rel1:(rel1 + m - 1)))
    else
        @inbounds for k in 1:m
            rev_buf[k] = COMPLEMENT[seq[rel1 + m - k] + 1]
        end
        write(io, view(rev_buf, 1:m))
    end
    write(io, "\n+\n")
    write(io, view(qual_buf, 1:m))
    write(io, UInt8('\n'))
    return nothing
end

# Stage B: single-end pre-screen of distinct mates across remaining undecided pairs.
function prescreen_single_end!(batch_regions::Vector{Locus}, seqs::Vector{Vector{UInt8}},
                               padded::Vector{Tuple{Int,Int}}, frags::Vector{LocusFrags},
                               L::Int, Fs_owned::Vector{Int};
                               bowtie2::AbstractString, index::AbstractString, threads::Int,
                               se_user_args::Vector{String}, has_sam_opt::Bool)
    no = length(frags[1].orients)
    # Key: (bk::Int32, rel::Int32, m::Int32, is_minus::Bool) -> 1..M_se
    mate_id = Dict{Tuple{Int32,Int32,Int32,Bool},Int32}()
    q_bk = Int32[]
    q_rel = Int32[]
    q_m = Int32[]
    q_minus = Bool[]

    get_id(bk::Int, rel::Int, m::Int, is_minus::Bool) = begin
        key = (Int32(bk), Int32(rel), Int32(m), is_minus)
        id = get(mate_id, key, Int32(0))
        if id == 0
            push!(q_bk, key[1]); push!(q_rel, key[2]); push!(q_m, key[3]); push!(q_minus, is_minus)
            id = Int32(length(q_bk))
            mate_id[key] = id
        end
        id
    end

    for bk in eachindex(batch_regions)
        lf = frags[bk]
        rs = padded[bk][1]
        orients = lf.orients
        for (j, F) in enumerate(Fs_owned)
            m = min(L, F)
            off = lf.offsets[j]
            st_j = lf.starts[j]
            @inbounds for (i, f0) in enumerate(st_j), o_idx in 1:no
                slot = off + no * (i - 1) + o_idx
                lf.status[slot] == ST_MISSING || continue
                ra = f0 - rs + 1
                rb = ra + F - m
                if orients[o_idx] == '+'
                    get_id(bk, ra, m, false)
                    get_id(bk, rb, m, true)
                else
                    get_id(bk, rb, m, true)
                    get_id(bk, ra, m, false)
                end
            end
        end
    end

    M_se = length(q_bk)
    M_se == 0 && return (n_queries=0, n_unique_pairs=0, n_tie_pairs=0, log="")

    opt_flags = has_sam_opt ? ["--sam-opt-config", "-MD,-XM,-XO,-XG,-NM,-XN"] : String[]
    cmd = `$bowtie2 -x $index --threads $threads --no-head $opt_flags $se_user_args -f -U -`
    err_file = tempname()
    mate_state = zeros(UInt8, M_se)    # 0x01 = unique exact at origin (no XS), 0x02 = exact tie (XS:i:0)
    seen_primary = 0

    proc = open(pipeline(cmd; stderr=err_file), "r+")
    writer = Threads.@spawn begin
        buf = IOBuffer(; maxsize=131_072)
        rev = Vector{UInt8}(undef, max(L, maximum(Fs_owned; init=L)))
        try
            for id in 1:M_se
                bk = Int(q_bk[id])
                write_fasta_mate!(buf, string(id), seqs[bk], Int(q_rel[id]), Int(q_m[id]),
                                  q_minus[id] ? '-' : '+', rev)
                if position(buf) >= 65_536
                    write(proc.in, take!(buf))
                end
            end
            position(buf) > 0 && write(proc.in, take!(buf))
        finally
            close(proc.in)
        end
    end

    try
        for line in eachline(proc.out)
            (isempty(line) || line[1] == '@') && continue
            f = split(line, '\t')
            fl = parse(UInt16, f[2])
            fl & 0x900 == 0 || continue
            seen_primary += 1
            fl & 0x4 == 0 || continue
            id = parse(Int, f[1])
            bk = Int(q_bk[id])
            exp_chrom = batch_regions[bk].chrom
            f[3] == exp_chrom || continue
            pos0 = parse(Int, f[4]) - 1
            exp_pos0 = padded[bk][1] + Int(q_rel[id]) - 1
            pos0 == exp_pos0 || continue
            ((fl & 0x10 != 0) == q_minus[id]) || continue

            has_as0 = false
            has_xs = false
            xs_zero = false
            for idx in 12:length(f)
                tag = f[idx]
                if tag == "AS:i:0"
                    has_as0 = true
                elseif startswith(tag, "XS:i:")
                    has_xs = true
                    tag == "XS:i:0" && (xs_zero = true)
                end
            end
            if has_as0
                mate_state[id] = !has_xs ? 0x01 : (xs_zero ? 0x02 : 0x00)
            end
        end
    finally
        wait(writer)
        close(proc.out)
    end
    wait(proc)
    se_log = isfile(err_file) ? read(err_file, String) : ""
    isfile(err_file) && rm(err_file; force=true)
    success(proc) || error("Stage-B single-end bowtie2 failed:\n$se_log")
    bt2_cnt = parse_bowtie2_input_count(se_log)
    (seen_primary == M_se && (bt2_cnt == -1 || bt2_cnt == M_se)) ||
        error("Stage-B single-end count mismatch: sent $M_se mates, bowtie2 read $bt2_cnt, parsed $seen_primary")

    n_uniq = 0
    n_tie = 0
    for bk in eachindex(batch_regions)
        lf = frags[bk]
        rs = padded[bk][1]
        orients = lf.orients
        for (j, F) in enumerate(Fs_owned)
            m = min(L, F)
            off = lf.offsets[j]
            st_j = lf.starts[j]
            @inbounds for (i, f0) in enumerate(st_j), o_idx in 1:no
                slot = off + no * (i - 1) + o_idx
                lf.status[slot] == ST_MISSING || continue
                ra = f0 - rs + 1
                rb = ra + F - m
                id_a = mate_id[(Int32(bk), Int32(ra), Int32(m), false)]
                id_b = mate_id[(Int32(bk), Int32(rb), Int32(m), true)]
                sa, sb = mate_state[id_a], mate_state[id_b]
                if sa == 0x01 && sb == 0x01
                    lf.status[slot] = ST_CORRECT
                    lf.mapq[slot] = 0x2a
                    n_uniq += 1
                elseif m == F && (sa == 0x02 || sb == 0x02)
                    lf.status[slot] = ST_TIE_BELOW2
                    lf.mapq[slot] = 0x01
                    n_tie += 1
                end
            end
        end
    end
    return (n_queries=M_se, n_unique_pairs=n_uniq, n_tie_pairs=n_tie, log=se_log)
end

# Stage C: stream remaining undecided pairs through paired-end bowtie2 and parse SAM live.
function align_paired_end_remaining!(batch_regions::Vector{Locus}, seqs::Vector{Vector{UInt8}},
                                     padded::Vector{Tuple{Int,Int}}, frags::Vector{LocusFrags},
                                     ctx::ScoreContext, refnames::Vector{String}, refid_of::Dict{String,Int},
                                     L::Int, Fs_owned::Vector{Int}, fmax::Int;
                                     qual::Char, bowtie2::AbstractString, index::AbstractString,
                                     threads::Int, pe_user_args::Vector{String}, has_sam_opt::Bool)
    no = length(frags[1].orients)
    n_pe = sum(lf -> count(==(ST_MISSING), lf.status), frags; init=0)
    bleed = Dict{NTuple{4,Int},Int}()
    sites = Dict{NTuple{6,Int},Int}()
    landings = [Landing[] for _ in ctx.regions]
    stats = ScanStats(0, 0, 0, 0)
    n_pe == 0 && return (; stats, bleed, sites, landings, log="0 pairs needed paired-end bowtie2\n")

    use_fasta = (qual == 'I')
    fmt_args = use_fasta ? ["-f", "--interleaved", "-"] : ["-q", "--interleaved", "-"]
    opt_flags = has_sam_opt ? ["--sam-opt-config", "-MD,-XM,-XO,-XG,-NM,-XN,-YS,-YT,-AS,-XS"] : String[]
    base_pe = String["-x", index, "--threads", string(threads), "--no-head", "--no-mixed", "--no-discordant"]
    maxins_from_args(pe_user_args) === nothing && append!(base_pe, ["-X", string(fmax)])
    cmd = `$bowtie2 $base_pe $opt_flags $pe_user_args $fmt_args`

    err_file = tempname()
    proc = open(pipeline(cmd; stderr=err_file), "r+")
    writer = Threads.@spawn begin
        buf = IOBuffer(; maxsize=131_072)
        max_m = max(L, maximum(Fs_owned; init=L))
        rev = Vector{UInt8}(undef, max_m)
        qbuf = fill(UInt8(qual), max_m)
        sent = 0
        try
            for bk in eachindex(batch_regions)
                reg = batch_regions[bk]
                lf = frags[bk]
                seq = seqs[bk]
                rs = padded[bk][1]
                orients = lf.orients
                for (j, F) in enumerate(Fs_owned)
                    m = min(L, F)
                    off = lf.offsets[j]
                    st_j = lf.starts[j]
                    for (i, f0) in enumerate(st_j), o_idx in 1:no
                        slot = off + no * (i - 1) + o_idx
                        lf.status[slot] == ST_MISSING || continue
                        o = orients[o_idx]
                        nm = read_name(reg.id, reg.chrom, f0, F, o)
                        ra = f0 - rs + 1
                        rb = ra + F - m
                        if use_fasta
                            if o == '+'
                                write_fasta_mate!(buf, nm, seq, ra, m, '+', rev)
                                write_fasta_mate!(buf, nm, seq, rb, m, '-', rev)
                            else
                                write_fasta_mate!(buf, nm, seq, rb, m, '-', rev)
                                write_fasta_mate!(buf, nm, seq, ra, m, '+', rev)
                            end
                        else
                            if o == '+'
                                write_fastq_mate!(buf, nm, seq, ra, m, '+', rev, qbuf)
                                write_fastq_mate!(buf, nm, seq, rb, m, '-', rev, qbuf)
                            else
                                write_fastq_mate!(buf, nm, seq, rb, m, '-', rev, qbuf)
                                write_fastq_mate!(buf, nm, seq, ra, m, '+', rev, qbuf)
                            end
                        end
                        sent += 1
                        if position(buf) >= 65_536
                            write(proc.in, take!(buf))
                        end
                    end
                end
            end
            position(buf) > 0 && write(proc.in, take!(buf))
            sent == n_pe || error("internal error: expected to stream $n_pe pairs, streamed $sent")
        finally
            close(proc.in)
        end
    end

    cur = ""
    m1::Union{Nothing,Mate} = nothing
    m2::Union{Nothing,Mate} = nothing
    try
        for line in eachline(proc.out)
            (isempty(line) || line[1] == '@') && continue
            stats.records += 1
            f = split(line, '\t')
            fl = parse(UInt16, f[2])
            fl & 0x900 == 0 || continue
            name = String(f[1])
            if name != cur
                isempty(cur) || record_pair!(frags, ctx, refnames, cur, m1, m2, bleed, sites, landings, stats)
                cur, m1, m2 = name, nothing, nothing
            end
            rname = f[3]
            rid = (fl & 0x4 != 0 || rname == "*") ? 0 : get(refid_of, rname, 0)
            (fl & 0x4 == 0 && rname != "*" && rid == 0) &&
                error("bowtie2 aligned to '$rname', which is not in the reference FASTA")
            mate = Mate(fl, rid, parse(Int, f[4]) - 1, parse(UInt8, f[5]), parse(Int, f[9]))
            if fl & 0x40 != 0
                m1 = mate
            else
                m2 = mate
            end
        end
        isempty(cur) || record_pair!(frags, ctx, refnames, cur, m1, m2, bleed, sites, landings, stats)
    finally
        wait(writer)
        close(proc.out)
    end
    wait(proc)
    pe_log = isfile(err_file) ? read(err_file, String) : ""
    isfile(err_file) && rm(err_file; force=true)
    success(proc) || error("Stage-C paired-end bowtie2 failed:\n$pe_log")

    stats.duplicate > 0 && error("Stage-C paired-end bowtie2 produced $(stats.duplicate) duplicate/non-adjacent pairs")
    stats.incomplete > 0 && error("Stage-C paired-end bowtie2 produced $(stats.incomplete) incomplete pairs")
    bt2_cnt = parse_bowtie2_input_count(pe_log)
    (stats.pairs == n_pe && (bt2_cnt == -1 || bt2_cnt == n_pe)) ||
        error("Stage-C paired-end count mismatch: sent $n_pe pairs, bowtie2 read $bt2_cnt, scored $(stats.pairs)")
    return (; stats, bleed, sites, landings, log=pe_log)
end

# ---- Binary .scan.gz shard persistence ----

function write_str(io::IO, s::AbstractString)
    b = codeunits(String(s))
    write(io, Int32(length(b)))
    write(io, b)
end

function read_str(io::IO)
    n = read(io, Int32)
    b = Vector{UInt8}(undef, n)
    read!(io, b)
    return String(b)
end

function write_scan_shard(path::AbstractString; L::Int, prefilter::Bool, bt2_version::AbstractString,
                          Fs_owned::Vector{Int}, Fs_all::Vector{Int}, orients::Vector{Char},
                          refnames::Vector{String}, stats::ScanStats,
                          n_exact_ties::Int, n_se_unique::Int, n_pe_aligned::Int,
                          region_indices::Vector{Int}, batch_regions::Vector{Locus},
                          frags::Vector{LocusFrags}, landings::Vector{Vector{Landing}},
                          bleed::Dict{NTuple{4,Int},Int}, sites::Dict{NTuple{6,Int},Int})
    mkpath(dirname(abspath(path)))
    with_gzip(path; level=3) do io
        write(io, SCAN_MAGIC)
        write(io, Int32(L))
        write(io, UInt8(prefilter ? 1 : 0))
        write(io, Int32(prefilter ? 2 : 0))
        write(io, Int32(prefilter ? 30 : typemax(Int32)))
        write_str(io, bt2_version)

        write(io, Int32(length(Fs_owned)))
        for F in Fs_owned; write(io, Int32(F)); end

        write(io, Int32(length(orients)))
        for o in orients; write(io, UInt8(o)); end

        write(io, Int32(length(refnames)))
        for r in refnames; write_str(io, r); end

        write(io, Int64(stats.records), Int64(stats.pairs), Int64(stats.incomplete), Int64(stats.duplicate))
        write(io, Int64(n_exact_ties), Int64(n_se_unique), Int64(n_pe_aligned))

        write(io, Int32(length(batch_regions)))
        for bk in eachindex(batch_regions)
            lf = frags[bk]
            write(io, Int32(region_indices[bk]))
            write_str(io, batch_regions[bk].id)
            n_slots = length(lf.status)
            write(io, Int64(n_slots))
            write(io, lf.status)
            write(io, lf.mapq)
        end

        write(io, Int32(length(landings)))
        nonempty = [r for r in eachindex(landings) if !isempty(landings[r])]
        write(io, Int32(length(nonempty)))
        for r in nonempty
            evs = landings[r]
            write(io, Int32(r), Int32(length(evs)))
            for ev in evs
                write(io, ev.a, ev.b, Int32(Fs_all[ev.j]), ev.q)
            end
        end

        write(io, Int32(length(bleed)))
        for ((org, d, F, q), cnt) in bleed
            write(io, Int32(org), Int32(d), Int32(F), Int32(q), Int64(cnt))
        end

        write(io, Int32(length(sites)))
        for ((org, rid, bin, d, q, F), cnt) in sites
            write(io, Int32(org), Int32(rid), Int64(bin), Int32(d), Int32(q), Int32(F), Int64(cnt))
        end
    end
    return path
end

function read_scan_shard(path::AbstractString, global_Fidx::Dict{Int,Int})
    io = GzipDecompressorStream(open(path))
    try
        magic = Vector{UInt8}(undef, length(SCAN_MAGIC))
        read!(io, magic)
        magic == SCAN_MAGIC || error("$path: not a UniMap .scan.gz shard")
        L = Int(read(io, Int32))
        prefilter = read(io, UInt8) != 0x00
        min_cut = Int(read(io, Int32))
        max_cut = Int(read(io, Int32))
        bt2_version = read_str(io)

        nF = Int(read(io, Int32))
        Fs_owned = [Int(read(io, Int32)) for _ in 1:nF]
        no = Int(read(io, Int32))
        orients = [Char(read(io, UInt8)) for _ in 1:no]
        nref = Int(read(io, Int32))
        refnames = [read_str(io) for _ in 1:nref]

        records = Int(read(io, Int64))
        pairs = Int(read(io, Int64))
        incomplete = Int(read(io, Int64))
        duplicate = Int(read(io, Int64))
        n_exact_ties = Int(read(io, Int64))
        n_se_unique = Int(read(io, Int64))
        n_pe_aligned = Int(read(io, Int64))

        nb = Int(read(io, Int32))
        reg_data = Vector{Tuple{Int,String,Vector{UInt8},Vector{UInt8}}}(undef, nb)
        for bk in 1:nb
            g_idx = Int(read(io, Int32))
            rid = read_str(io)
            ns = Int(read(io, Int64))
            st = Vector{UInt8}(undef, ns)
            mq = Vector{UInt8}(undef, ns)
            read!(io, st)
            read!(io, mq)
            reg_data[bk] = (g_idx, rid, st, mq)
        end

        n_all_reg = Int(read(io, Int32))
        landings = [Landing[] for _ in 1:n_all_reg]
        n_ne = Int(read(io, Int32))
        for _ in 1:n_ne
            r = Int(read(io, Int32))
            nev = Int(read(io, Int32))
            evs = Vector{Landing}(undef, nev)
            for idx in 1:nev
                a = read(io, Int32)
                b = read(io, Int32)
                F_val = Int(read(io, Int32))
                q = read(io, UInt8)
                evs[idx] = Landing(a, b, Int32(global_Fidx[F_val]), q)
            end
            landings[r] = evs
        end

        n_bl = Int(read(io, Int32))
        bleed = Dict{NTuple{4,Int},Int}()
        sizehint!(bleed, n_bl)
        for _ in 1:n_bl
            org = Int(read(io, Int32)); d = Int(read(io, Int32))
            F = Int(read(io, Int32)); q = Int(read(io, Int32))
            bleed[(org, d, F, q)] = Int(read(io, Int64))
        end

        n_st = Int(read(io, Int32))
        sites = Dict{NTuple{6,Int},Int}()
        sizehint!(sites, n_st)
        for _ in 1:n_st
            org = Int(read(io, Int32)); rid = Int(read(io, Int32))
            bin = Int(read(io, Int64)); d = Int(read(io, Int32))
            q = Int(read(io, Int32)); F = Int(read(io, Int32))
            sites[(org, rid, bin, d, q, F)] = Int(read(io, Int64))
        end

        return (; L, prefilter, min_cut, max_cut, bt2_version, Fs_owned, orients, refnames,
                stats=ScanStats(records, pairs, incomplete, duplicate),
                n_exact_ties, n_se_unique, n_pe_aligned, reg_data, landings, bleed, sites)
    finally
        close(io)
    end
end

function load_and_merge_scan_shards!(frags_L::Vector{LocusFrags}, L::Int, all_Ls::Vector{Int},
                                     Fs::Vector{Int}, global_Fidx::Dict{Int,Int},
                                     paths::Vector{String}, borrowed_cache::Dict{Tuple{Int,Int},BorrowedChannel},
                                     cuts::Vector{Int}, dedup::Bool, default_refnames::Vector{String})
    nR = length(frags_L)
    expected_owned = dedup ? owned_fragment_lengths(all_Ls, L, Fs) : Fs
    bleed = Dict{NTuple{4,Int},Int}()
    sites = Dict{NTuple{6,Int},Int}()
    landings = [Landing[] for _ in 1:nR]
    stats = ScanStats(0, 0, 0, 0)
    refnames = String[]
    bt2_version = "unknown"
    any_pref = false

    if !isempty(expected_owned)
        isempty(paths) && error("no .scan.gz shards found for L=$L")
        shards = Vector{Any}(undef, length(paths))
        Threads.@threads :dynamic for idx in eachindex(paths)
            shards[idx] = read_scan_shard(paths[idx], global_Fidx)
        end
        region_seen = falses(nR)
        for (sh, p) in zip(shards, paths)
            sh.L == L || error("$p holds L=$(sh.L), expected L=$L")
            sh.Fs_owned == expected_owned ||
                error("$p holds fragment lengths $(sh.Fs_owned), expected $expected_owned")
            if sh.prefilter
                any_pref = true
                minimum(cuts) >= sh.min_cut ||
                    error("$p was aligned with MAPQ>=$(sh.min_cut) pre-filtering; " *
                          "requested cutoffs $cuts include < $(sh.min_cut) (re-align with --no-prefilter or use cutoffs >= $(sh.min_cut))")
                maximum(cuts) <= sh.max_cut ||
                    error("$p was aligned with pre-filtering valid up to MAPQ $(sh.max_cut); " *
                          "requested cutoffs $cuts exceed $(sh.max_cut) (re-align with --no-prefilter or use cutoffs <= $(sh.max_cut))")
            end
            if isempty(refnames)
                refnames = sh.refnames
            else
                sh.refnames == refnames || error("$p has a different reference sequence dictionary from $(first(paths))")
            end
            bt2_version == "unknown" && !isempty(sh.bt2_version) && (bt2_version = sh.bt2_version)
            stats.records += sh.stats.records
            stats.pairs += sh.stats.pairs
            stats.incomplete += sh.stats.incomplete
            stats.duplicate += sh.stats.duplicate
            mergewith!(+, bleed, sh.bleed)
            mergewith!(+, sites, sh.sites)
            foreach(append!, landings, sh.landings)

            # Copy each owned F slice into frags_L[g_idx]
            for (g_idx, _, st_vec, mq_vec) in sh.reg_data
                (1 <= g_idx <= nR) || error("$p: invalid region index $g_idx")
                region_seen[g_idx] && error("region index $g_idx appears in more than one shard for L=$L")
                region_seen[g_idx] = true
                lf = frags_L[g_idx]
                no = length(lf.orients)
                pos = 0
                for F in sh.Fs_owned
                    jg = global_Fidx[F]
                    len_j = no * length(lf.starts[jg])
                    dst = (lf.offsets[jg] + 1):lf.offsets[jg + 1]
                    length(dst) == len_j || error("$p: slot length mismatch for region $g_idx F=$F")
                    copyto!(lf.status, first(dst), st_vec, pos + 1, len_j)
                    copyto!(lf.mapq, first(dst), mq_vec, pos + 1, len_j)
                    pos += len_j
                end
                pos == length(st_vec) || error("$p: trailing bytes in region $g_idx fragment table")
            end
        end
        all(region_seen) || error("L=$L: $(count(!, region_seen)) region(s) missing from $(length(paths)) shard(s)")
    end

    # Fill borrowed F <= L channels from canonical shorter owner read lengths
    if dedup
        for (jg, F) in enumerate(Fs)
            ow = canonical_read_length(all_Ls, L, F)
            ow == L && continue
            bc = get(borrowed_cache, (ow, F), nothing)
            bc === nothing && error("missing deduplicated channel (owner L=$ow, F=$F) needed by L=$L")
            if bc.prefiltered
                any_pref = true
                (minimum(cuts) >= 2 && maximum(cuts) <= 30) ||
                    error("borrowed channel (owner L=$ow, F=$F) was aligned with MAPQ>=2 pre-filtering; " *
                          "requested cutoffs $cuts must lie in [2, 30]")
            end
            for k in 1:nR
                lf = frags_L[k]
                dst = (lf.offsets[jg] + 1):lf.offsets[jg + 1]
                copyto!(lf.status, first(dst), bc.status_by_reg[k], 1, length(dst))
                copyto!(lf.mapq, first(dst), bc.mapq_by_reg[k], 1, length(dst))
                append!(landings[k], bc.landings_by_reg[k])
            end
            mergewith!(+, bleed, bc.bleed)
            mergewith!(+, sites, bc.sites)
            stats.pairs += bc.pairs
            stats.records += bc.records
        end
    end
    isempty(refnames) && (refnames = copy(default_refnames))

    missing_slots = sum(lf -> count(==(ST_MISSING), lf.status), frags_L; init=0)
    missing_slots == 0 || error("L=$L: $missing_slots simulated fragment(s) were not scored")
    seen = sum(lf -> count(s -> s != ST_MISSING && s != ST_SKIPPED, lf.status), frags_L; init=0)
    seen == stats.pairs || error("L=$L: expected $(stats.pairs) scored pairs, found $seen in fragment tables")
    return (; stats, bleed, sites, landings, refnames, bt2_version, prefiltered=any_pref)
end

function read_batch_regions(simdir::AbstractString, all_regions::Vector{Locus}, batch::Union{Nothing,AbstractString})
    batch === nothing && return collect(eachindex(all_regions))
    plan_path = joinpath(simdir, "batch_plan.tsv")
    isfile(plan_path) || error("$plan_path not found; run `unimap plan` first")
    reg_idx = Dict(r.id => k for (k, r) in enumerate(all_regions))
    ks = Int[]
    for (ln, line) in enumerate(eachline(plan_path))
        ln == 1 && continue
        isempty(strip(line)) && continue
        f = split(line, '\t')
        if f[2] == batch
            k = get(reg_idx, f[1], 0)
            k == 0 && error("$plan_path names region '$(f[1])', which is not in regions.tsv")
            push!(ks, k)
        end
    end
    isempty(ks) && error("batch '$batch' has no regions in $plan_path")
    return sort!(ks)
end

"""
    align_and_scan_batch(simdir; L, index, fasta=nothing, batch=nothing, out=nothing,
                         threads=4, aligner_args="", bowtie2="bowtie2",
                         prefilter=true, tolerance=0, frag_mapq="min", expected_pairs=nothing)

Fused simulation, 3-stage pre-filtering, streaming Bowtie2 alignment, and live SAM scanning
for one read length `L` (and optional `batch` from `batch_plan.tsv`). Writes a compact
`.scan.gz` shard directly without creating FASTQ or BAM files on disk.
"""
function align_and_scan_batch(simdir::AbstractString; L::Integer, index::AbstractString,
                              fasta::Union{Nothing,AbstractString}=nothing,
                              batch::Union{Nothing,AbstractString}=nothing,
                              out::Union{Nothing,AbstractString}=nothing,
                              log_out::Union{Nothing,AbstractString}=nothing,
                              threads::Integer=4, aligner_args::AbstractString="",
                              bowtie2::AbstractString="bowtie2", prefilter::Bool=true,
                              tolerance::Integer=0, frag_mapq::AbstractString="min",
                              expected_pairs::Union{Nothing,Integer}=nothing)
    meta = read_simulate_toml(simdir)
    grid = meta["grid"]
    all_Ls = Vector{Int}(grid["read_lengths"])
    L_int = Int(L)
    L_int in all_Ls || error("L=$L_int is not in simulate.toml read_lengths ($all_Ls)")
    Fs = Vector{Int}(grid["fragment_lengths"])
    fmax = maximum(Fs)
    tile_step = Int(grid["step"])
    orients = parse_orientation(grid["orientation"])
    qual = only(String(get(grid, "quality_char", "I")))
    dedup = Bool(get(grid, "dedup_channels", false))
    Fs_owned = dedup ? owned_fragment_lengths(all_Ls, L_int, Fs) : copy(Fs)

    rule = get(FRAG_MAPQ_RULES, frag_mapq, nothing)
    rule === nothing && error("--frag-mapq must be one of: " * join(sort!(collect(keys(FRAG_MAPQ_RULES))), ", "))
    tolerance >= 0 || error("tolerance must be >= 0")

    user_args = Base.shell_split(aligner_args)
    any(a -> a in ("--no-unal", "-p", "--threads", "-x", "-1", "-2", "-U", "-S", "--interleaved"), user_args) &&
        error("aligner args must not set --no-unal, threads, index, inputs or output")

    isfile(index * ".1.bt2") || isfile(index * ".1.bt2l") ||
        error("no bowtie2 index found at prefix '$index'")
    bt2_ver = read(`$bowtie2 --version`, String)
    has_sam_opt = bowtie2_supports_sam_opt(bowtie2)
    eff_prefilter = can_use_prefilter(prefilter, qual, user_args, fmax)

    fa = IndexedFasta(something(fasta, meta["reference"]["fasta"]))
    loci = read_loci(joinpath(simdir, "loci.tsv"))
    all_regions = read_loci(joinpath(simdir, "regions.tsv"))
    reg_indices = read_batch_regions(simdir, all_regions, batch)
    batch_regions = all_regions[reg_indices]

    out_path = something(out, joinpath(simdir, "aln",
                         batch === nothing ? "sim_L$(L_int).scan.gz" : "sim_L$(L_int)_$(batch).scan.gz"))
    mkpath(dirname(abspath(out_path)))

    padded = [sim_region(r, fmax, chrom_length(fa, r.chrom)) for r in batch_regions]
    seqs = [fetch_seq(fa, r.chrom, p...) for (r, p) in zip(batch_regions, padded)]
    frags = Vector{LocusFrags}(undef, length(batch_regions))
    Threads.@threads :dynamic for bk in eachindex(batch_regions)
        r = batch_regions[bk]
        frags[bk] = LocusFrags(r, seqs[bk], padded[bk][1], chrom_length(fa, r.chrom),
                               L_int, Fs_owned, tile_step, orients)
    end

    total_pairs = sum(lf -> count(!=(ST_SKIPPED), lf.status), frags; init=0)
    if expected_pairs !== nothing && total_pairs != Int(expected_pairs)
        error("batch $(something(batch, "all")) L=$L_int: expected $expected_pairs simulated pairs, enumerated $total_pairs")
    end

    @info "Aligning & scanning L=$L_int" batch = something(batch, "all") regions = length(batch_regions) pairs = total_pairs owned_F = join(Fs_owned, ",") prefilter = eff_prefilter threads

    n_ties = 0
    n_se_uniq = 0
    se_queries = 0
    se_log = ""
    if eff_prefilter && total_pairs > 0
        t0 = time()
        n_ties = mark_exact_concordant_ties!(fa, batch_regions, seqs, padded, frags, L_int, Fs_owned, fmax)
        t_a = round(time() - t0; digits=2)
        @info "Stage A (exact genome-wide concordant tie filter)" exact_ties = n_ties remaining = (total_pairs - n_ties) seconds = t_a

        if total_pairs - n_ties > 0
            t1 = time()
            se_res = prescreen_single_end!(batch_regions, seqs, padded, frags, L_int, Fs_owned;
                                           bowtie2, index, threads=Int(threads),
                                           se_user_args=strip_paired_only_args(user_args),
                                           has_sam_opt)
            se_queries = se_res.n_queries
            n_se_uniq = se_res.n_unique_pairs
            n_ties += se_res.n_tie_pairs
            se_log = se_res.log
            t_b = round(time() - t1; digits=2)
            @info "Stage B (single-end L-mer pre-screen)" se_queries unique_pairs = n_se_uniq extra_ties = se_res.n_tie_pairs remaining = (total_pairs - n_ties - n_se_uniq) seconds = t_b
        end
    end

    global_Fidx = Dict(F => j for (j, F) in enumerate(Fs))
    local_Fidx = Dict(F => j for (j, F) in enumerate(Fs_owned))
    batch_reg_idx = Dict(r.id => bk for (bk, r) in enumerate(batch_regions))
    ctx = ScoreContext(loci, all_regions, batch_reg_idx, local_Fidx, global_Fidx,
                       interval_index(loci), interval_index(all_regions), Int(tolerance), rule)
    refnames = copy(fa.names)
    refid_of = Dict(name => idx for (idx, name) in enumerate(refnames))

    t2 = time()
    pe_res = align_paired_end_remaining!(batch_regions, seqs, padded, frags, ctx, refnames, refid_of,
                                         L_int, Fs_owned, fmax;
                                         qual, bowtie2, index, threads=Int(threads),
                                         pe_user_args=String.(user_args), has_sam_opt)
    t_c = round(time() - t2; digits=2)
    n_pe = pe_res.stats.pairs
    @info "Stage C (paired-end bowtie2)" pe_pairs = n_pe frac_pe = round(total_pairs == 0 ? 0.0 : n_pe / total_pairs; digits=4) seconds = t_c

    (n_ties + n_se_uniq + n_pe == total_pairs) ||
        error("pair accounting mismatch: ties ($n_ties) + se_unique ($n_se_uniq) + pe ($n_pe) != total ($total_pairs)")
    missing_after = sum(lf -> count(==(ST_MISSING), lf.status), frags; init=0)
    missing_after == 0 || error("$missing_after simulated pairs remain unscored after Stage C")

    full_stats = ScanStats(2 * total_pairs, total_pairs, 0, 0)
    write_scan_shard(out_path; L=L_int, prefilter=eff_prefilter, bt2_version=bt2_ver,
                     Fs_owned, Fs_all=Fs, orients, refnames, stats=full_stats,
                     n_exact_ties=n_ties, n_se_unique=n_se_uniq, n_pe_aligned=n_pe,
                     region_indices=reg_indices, batch_regions, frags,
                     landings=pe_res.landings, bleed=pe_res.bleed, sites=pe_res.sites)

    if log_out !== nothing
        mkpath(dirname(abspath(log_out)))
        open(log_out, "w") do io
            println(io, "# UniMap align-batch L=$L_int batch=$(something(batch, "all"))")
            println(io, "total_pairs\t$total_pairs")
            println(io, "stage_a_or_b_exact_ties\t$n_ties")
            println(io, "stage_b_se_queries\t$se_queries")
            println(io, "stage_b_se_unique_pairs\t$n_se_uniq")
            println(io, "stage_c_pe_pairs\t$n_pe")
            isempty(se_log) || println(io, "\n--- Stage B (single-end bowtie2) ---\n", strip(se_log))
            println(io, "\n--- Stage C (paired-end bowtie2) ---\n", strip(pe_res.log))
        end
    end
    return (; shard=out_path, total_pairs, n_exact_ties=n_ties, n_se_unique=n_se_uniq, n_pe_aligned=n_pe,
            prefilter=eff_prefilter)
end

"""
    run_unimap(fa, loci, outdir; index, read_lengths, fragment_lengths, step=10, orientation="plus",
               threads=Threads.nthreads(), aligner_args="", bowtie2="bowtie2", prefilter=true,
               cutoffs=parse_int_list(DEFAULT_CUTOFFS), tolerance=0, frag_mapq="min",
               tar_zarr=false, checksum=true, provenance=Dict())

End-to-end single-node pipeline: `plan_simulation` -> `align_and_scan_batch` (for each owning
read length) -> `score_simulation`, streaming everything in memory without intermediate FASTQ
or BAM files.
"""
function run_unimap(fa::IndexedFasta, loci::AbstractVector{Locus}, outdir::AbstractString;
                    index::AbstractString, read_lengths::AbstractVector{<:Integer},
                    fragment_lengths::AbstractVector{<:Integer}, step::Integer=10,
                    orientation::AbstractString="plus", qual::Char='I',
                    threads::Integer=Threads.nthreads(), aligner_args::AbstractString="",
                    bowtie2::AbstractString="bowtie2", prefilter::Bool=true,
                    cutoffs::AbstractVector{<:Integer}=parse_int_list(DEFAULT_CUTOFFS),
                    tolerance::Integer=0, frag_mapq::AbstractString="min",
                    tar_zarr::Bool=false, checksum::Bool=true,
                    provenance::AbstractDict=Dict{String,Any}())
    cuts = sort!(unique!(collect(Int, cutoffs)))
    eff_pref = prefilter && minimum(cuts) >= 2 && maximum(cuts) <= 30
    if prefilter && !eff_pref
        @info "Requested cutoffs $cuts outside [2, 30]; running with prefilter=false"
    end
    plan_simulation(fa, loci, outdir; read_lengths, fragment_lengths, step, orientation, qual,
                    checksum, n_batches=1, dedup_channels=true, provenance)
    Ls = check_lengths("read lengths", read_lengths)
    Fs = check_lengths("fragment lengths", fragment_lengths)
    aln_dir = joinpath(outdir, "aln")
    mkpath(aln_dir)
    write(joinpath(aln_dir, "bowtie2_version.txt"), read(`$bowtie2 --version`, String))
    open(joinpath(outdir, "align.toml"), "w") do io
        TOML.print(io, Dict("aligner" => "bowtie2", "index" => abspath(index), "threads" => Int(threads),
                            "aligner_args" => Base.shell_split(aligner_args), "bowtie2" => bowtie2,
                            "prefilter" => eff_pref, "created" => string(now())))
    end
    for L in Ls
        isempty(owned_fragment_lengths(Ls, L, Fs)) && continue
        align_and_scan_batch(outdir; L, index, fasta=fa.path, batch="001",
                             out=joinpath(aln_dir, "sim_L$(L)_001.scan.gz"),
                             log_out=joinpath(aln_dir, "sim_L$(L)_001.bowtie2.log"),
                             threads, aligner_args, bowtie2, prefilter=eff_pref,
                             tolerance, frag_mapq)
    end
    return score_simulation(outdir; bam_dir=aln_dir, cutoffs=cuts, tolerance, frag_mapq,
                            fasta=fa.path, tar_zarr)
end
