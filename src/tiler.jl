const COMPLEMENT = let t = fill(UInt8('N'), 256)
    for (a, b) in zip("ACGTN", "TGCAN")
        t[UInt8(a)+1] = UInt8(b)
    end
    t
end

isacgt(b::UInt8) = b == UInt8('A') || b == UInt8('C') || b == UInt8('G') || b == UInt8('T')

"""
    fragment_starts(locus, F, step, chromlen) -> StepRange

0-based starts of every simulated fragment of length `F` that overlaps the scored
region of `locus`, every `step` bp. Equivalent to tiling the locus padded by `F - 1` on each side.
"""
fragment_starts(locus::Locus, F::Integer, step::Integer, chromlen::Integer) =
    max(0, locus.start0 - F + 1):step:min(locus.end0 - 1, chromlen - F)

"""0-based half-open interval of reference sequence needed to tile `locus` with fragments up to `fmax`."""
sim_region(locus::Locus, fmax::Integer, chromlen::Integer) =
    (max(0, locus.start0 - fmax + 1), min(chromlen, locus.end0 + fmax - 1))

"""
    non_acgt_prefix(seq) -> Vector{Int32}

Prefix counts of non-ACGT bases (`p[k+1]` = count in `seq[1:k]`), allowing `O(1)`
`fragment_has_n(p, i, F, m)` queries across all fragment lengths and read lengths.
"""
function non_acgt_prefix(seq::AbstractVector{UInt8})
    p = Vector{Int32}(undef, length(seq) + 1)
    p[1] = 0
    @inbounds for i in eachindex(seq)
        p[i + 1] = p[i] + Int32(!isacgt(seq[i]))
    end
    return p
end

"""
    fragment_has_n(seq_or_prefix, i, F, m)

True if either sequenced end (first `m` or last `m` bases) of the fragment starting at
1-based index `i` of `seq` contains a non-ACGT base. Such fragments are not simulated
and are excluded from the denominator.
"""
function fragment_has_n(seq::AbstractVector{UInt8}, i::Integer, F::Integer, m::Integer)
    @inbounds for k in i:i+m-1
        isacgt(seq[k]) || return true
    end
    @inbounds for k in i+F-m:i+F-1
        isacgt(seq[k]) || return true
    end
    return false
end

@inline fragment_has_n(bad_prefix::AbstractVector{<:Integer}, i::Integer, F::Integer, m::Integer) =
    @inbounds (bad_prefix[i + m] != bad_prefix[i]) || (bad_prefix[i + F] != bad_prefix[i + F - m])

"""
    read_name(region_id, chrom, frag_start0, F, orient)

`regionID|chrom|fragStart0|F|orient`. `orient` is `+` (R1 from the forward strand at the
fragment start) or `-` (R1 = reverse complement of the fragment end).
"""
read_name(region_id, chrom, frag_start0, F, orient::Char) = "$region_id|$chrom|$frag_start0|$F|$orient"

function parse_read_name(name::AbstractString)
    f = split(name, '|')
    length(f) == 5 || throw(ArgumentError("not a UniMap read name: $name"))
    return (region_id=String(f[1]), chrom=String(f[2]), frag_start0=parse(Int, f[3]),
            F=parse(Int, f[4]), orient=f[5][1])
end

const MAX_QNAME = 254

function write_fastq_record(io::IO, name::AbstractString, seq::AbstractVector{UInt8}, qual::AbstractVector{UInt8})
    write(io, UInt8('@'), name, UInt8('\n'))
    write(io, seq)
    write(io, "\n+\n")
    write(io, qual)
    write(io, UInt8('\n'))
end

"""
    TileSummary

One row of `tiling.tsv`: what was simulated for one (region, L, F). Scoring re-enumerates
fragments with `fragment_starts`/`fragment_has_n` to rebuild denominators.
"""
struct TileSummary
    region_id::String
    L::Int
    F::Int
    step::Int
    first_start0::Int
    last_start0::Int
    n_starts::Int
    n_skipped_N::Int
    n_pairs::Int
end

"""
    tile_locus!(io1, io2, locus, seq, region_start0, chromlen, L, Fs, step; qual='I', orientations=['+', '-'])

Write the requested orientations of every fragment (all `Fs`, starts every `step` bp) for
one locus and read length `L`. Mates are the first/last `min(L, F)` bases of the fragment
(F < L mimics adapter trimming). `seq` holds the reference from `region_start0` (see `sim_region`).
"""
function tile_locus!(io1::IO, io2::IO, locus::Locus, seq::AbstractVector{UInt8}, region_start0::Integer,
                     chromlen::Integer, L::Integer, Fs::AbstractVector{<:Integer}, step::Integer;
                     qual::Char='I', orientations::AbstractVector{Char}=['+', '-'])
    fwd = Vector{UInt8}(undef, L)
    rev = Vector{UInt8}(undef, L)
    q = fill(UInt8(qual), L)
    bad = non_acgt_prefix(seq)
    rows = TileSummary[]
    for F in Fs
        m = min(L, F)
        starts = fragment_starts(locus, F, step, chromlen)
        fv, rv, qv = view(fwd, 1:m), view(rev, 1:m), view(q, 1:m)
        nskip = 0
        for f0 in starts
            i = f0 - region_start0 + 1
            if fragment_has_n(bad, i, F, m)
                nskip += 1
                continue
            end
            copyto!(fwd, 1, seq, i, m)
            @inbounds for k in 1:m
                rev[k] = COMPLEMENT[seq[i+F-k]+1]
            end
            for o in orientations
                name = read_name(locus.id, locus.chrom, f0, F, o)
                write_fastq_record(io1, name, o == '+' ? fv : rv, qv)
                write_fastq_record(io2, name, o == '+' ? rv : fv, qv)
            end
        end
        n = length(starts)
        push!(rows, TileSummary(locus.id, L, F, step, n > 0 ? first(starts) : -1, n > 0 ? last(starts) : -1,
                                n, nskip, length(orientations) * (n - nskip)))
    end
    return rows
end

"""
    count_region_tiles(locus, bad_prefix, region_start0, chromlen, L, Fs, step, n_orient) -> Vector{TileSummary}

Enumerate `TileSummary` rows for `(locus, L, Fs)` using `O(1)` prefix-sum N checks,
without materialising simulated FASTQ files on disk.
"""
function count_region_tiles(locus::Locus, bad_prefix::AbstractVector{<:Integer}, region_start0::Integer,
                            chromlen::Integer, L::Integer, Fs::AbstractVector{<:Integer}, step::Integer,
                            n_orient::Integer)
    rows = Vector{TileSummary}(undef, length(Fs))
    for (j, F) in enumerate(Fs)
        m = min(L, F)
        starts = fragment_starts(locus, F, step, chromlen)
        nskip = 0
        @inbounds for f0 in starts
            fragment_has_n(bad_prefix, f0 - region_start0 + 1, F, m) && (nskip += 1)
        end
        n = length(starts)
        rows[j] = TileSummary(locus.id, L, F, step, n > 0 ? first(starts) : -1, n > 0 ? last(starts) : -1,
                              n, nskip, n_orient * (n - nskip))
    end
    return rows
end

fastq_paths(outdir::AbstractString, locus_id::AbstractString, L::Integer) =
    (joinpath(outdir, "fastq", "L$L", "$(locus_id)_R1.fq.gz"),
     joinpath(outdir, "fastq", "L$L", "$(locus_id)_R2.fq.gz"))

function with_gzip(f, path::AbstractString; level::Integer=1)
    io = GzipCompressorStream(open(path, "w"); level=level)
    try
        f(io)
    finally
        close(io)
    end
end

function validate_loci(fa::IndexedFasta, loci::AbstractVector{Locus}, fmax::Integer)
    ids = [l.id for l in loci]
    allunique(ids) || error("duplicate locus IDs: " * join(unique(filter(i -> count(==(i), ids) > 1, ids)), ", "))
    for l in loci
        occursin(r"[\s|/,]", l.id) && error("locus ID '$(l.id)' contains whitespace, '|', '/' or ','")
        haskey(fa, l.chrom) || error("locus $(l.id): '$(l.chrom)' not in reference")
        0 <= l.start0 < l.end0 <= chrom_length(fa, l.chrom) || error("locus $(l.id): bad interval [$(l.start0), $(l.end0))")
        n = length(read_name(l.id, l.chrom, chrom_length(fa, l.chrom), fmax, '+'))
        n <= MAX_QNAME || error("locus $(l.id): read names would be $n characters (max $MAX_QNAME)")
    end
end

function git_commit()
    dir = pkgdir(@__MODULE__)
    try
        rev = readchomp(pipeline(`git -C $dir rev-parse HEAD`; stderr=devnull))
        dirty = !isempty(readchomp(pipeline(`git -C $dir status --porcelain --untracked-files=no`; stderr=devnull)))
        return dirty ? rev * "-dirty" : rev
    catch
        return "unknown"
    end
end

function write_tiling(path::AbstractString, rows::AbstractVector{TileSummary})
    open(path, "w") do io
        println(io, join(fieldnames(TileSummary), '\t'))
        for r in rows
            println(io, join((getfield(r, f) for f in fieldnames(TileSummary)), '\t'))
        end
    end
end

"""
    simulate(fa, loci, outdir; read_lengths, fragment_lengths, step=1, orientation="both", qual='I', checksum=true, provenance=Dict())

Phase 1 tiler. Loci that could share fragments are merged into simulation regions
(`merge_regions`), so each genomic fragment is simulated once. For each (region, L) writes
`fastq/L{L}/{region}_R1.fq.gz` and `_R2.fq.gz` containing every F in `fragment_lengths`,
with fragment starts every `step` bp, plus `loci.tsv`, `loci.bed`, `regions.tsv`,
`tiling.tsv` and `simulate.toml` (provenance) in `outdir`. `orientation` is `both`,
`plus` or `minus`. Threads over regions.
"""
function simulate(fa::IndexedFasta, loci::AbstractVector{Locus}, outdir::AbstractString;
                  read_lengths::AbstractVector{<:Integer}, fragment_lengths::AbstractVector{<:Integer},
                  step::Integer=1, orientation::AbstractString="both",
                  qual::Char='I', checksum::Bool=true, provenance::AbstractDict=Dict{String,Any}())
    isempty(loci) && error("no loci to simulate")
    Ls = check_lengths("read lengths", read_lengths)
    Fs = check_lengths("fragment lengths", fragment_lengths)
    step >= 1 || throw(ArgumentError("step must be >= 1"))
    orients = parse_orientation(orientation)
    fmax = maximum(Fs)
    validate_loci(fa, loci, fmax)
    regions = merge_regions(loci, fmax)
    validate_loci(fa, regions, fmax)
    length(regions) < length(loci) &&
        @info "Merged $(length(loci)) loci into $(length(regions)) simulation regions" merged = [r.id for r in regions if occursin(',', r.query)]

    for L in Ls
        mkpath(joinpath(outdir, "fastq", "L$L"))
    end
    sha = checksum ? (@info("Computing SHA-256 of $(fa.path)"); file_sha256(fa.path)) : "not computed"

    @info "Tiling $(length(regions)) regions" read_lengths = join(Ls, ",") fragment_lengths = join(Fs, ",") step orientation threads = Threads.nthreads()
    results = Vector{Vector{TileSummary}}(undef, length(regions))
    Threads.@threads :dynamic for k in eachindex(regions)
        region = regions[k]
        chromlen = chrom_length(fa, region.chrom)
        rs, re = sim_region(region, fmax, chromlen)
        seq = fetch_seq(fa, region.chrom, rs, re)
        rows = TileSummary[]
        for L in Ls
            p1, p2 = fastq_paths(outdir, region.id, L)
            with_gzip(p1) do io1
                with_gzip(p2) do io2
                    append!(rows, tile_locus!(io1, io2, region, seq, rs, chromlen, L, Fs, step;
                                              qual, orientations=orients))
                end
            end
        end
        results[k] = rows
        @info "Tiled $(region.id)" pairs = sum(r -> r.n_pairs, rows) skipped_N = sum(r -> r.n_skipped_N, rows)
    end
    # not named `rows`: that would make the threaded closure's `rows` a shared variable
    all_rows = reduce(vcat, results)

    write_loci(joinpath(outdir, "loci.tsv"), loci)
    write_loci_bed(joinpath(outdir, "loci.bed"), loci)
    write_loci(joinpath(outdir, "regions.tsv"), regions)
    write_tiling(joinpath(outdir, "tiling.tsv"), all_rows)
    meta = Dict{String,Any}(
        "unimap" => Dict("version" => string(pkgversion(@__MODULE__)), "git_commit" => git_commit(),
                         "created" => string(now()), "julia" => string(VERSION)),
        "reference" => Dict("fasta" => abspath(fa.path), "sha256" => sha),
        "grid" => Dict("read_lengths" => Ls, "fragment_lengths" => Fs, "step" => step,
                       "orientation" => orientation, "quality_char" => string(qual)),
        "output" => Dict("n_loci" => length(loci), "n_regions" => length(regions),
                         "n_pairs_per_L" => Dict(string(L) => sum(r.n_pairs for r in all_rows if r.L == L) for L in Ls),
                         "read_name_format" => "regionID|chrom|fragStart0|F|orient"),
        "provenance" => provenance,
    )
    open(io -> TOML.print(io, meta), joinpath(outdir, "simulate.toml"), "w")
    @info "Done" outdir total_pairs = sum(r -> r.n_pairs, all_rows)
    return all_rows
end

"""
    plan_batches(regions, rows, Ls, Fs; n_batches=0, pairs_per_batch=35_000_000, dedup_channels=true)
        -> (; batch_of_region, manifest)

Greedy longest-first packing of simulation regions into balanced batches (ties broken by
`regions` order). When `dedup_channels=true`, each `(L, F)` with `F <= L` is aligned only by
its canonical read length `canonical_read_length(Ls, L, F)`.
"""
function plan_batches(regions::AbstractVector{Locus}, rows::AbstractVector{TileSummary},
                      Ls::AbstractVector{<:Integer}, Fs::AbstractVector{<:Integer};
                      n_batches::Integer=0, pairs_per_batch::Integer=35_000_000,
                      dedup_channels::Bool=true)
    isempty(regions) && error("no regions to batch")
    owned = Dict(L => Set(dedup_channels ? owned_fragment_lengths(Ls, L, Fs) : collect(Int, Fs)) for L in Ls)
    r_index = Dict(r.id => k for (k, r) in enumerate(regions))
    reg_L_pairs = zeros(Int, length(regions), length(Ls))
    L_index = Dict(Int(L) => t for (t, L) in enumerate(Ls))
    for row in rows
        t = L_index[row.L]
        row.F in owned[row.L] || continue
        reg_L_pairs[r_index[row.region_id], t] += row.n_pairs
    end
    reg_total = vec(sum(reg_L_pairs; dims=2))
    per_L = vec(sum(reg_L_pairs; dims=1))

    B = if n_batches > 0
        Int(n_batches)
    else
        pairs_per_batch > 0 || throw(ArgumentError("pairs_per_batch must be > 0 when n_batches <= 0"))
        m = isempty(per_L) ? 0 : maximum(per_L)
        max(1, cld(m, Int(pairs_per_batch)))
    end
    B = min(B, 999, length(regions))

    order = sortperm(1:length(regions); by=k -> (-reg_total[k], k))
    loads = zeros(Int, B)
    assign = zeros(Int, length(regions))
    for k in order
        b = argmin(loads)
        loads[b] += reg_total[k]
        assign[k] = b
    end

    batch_ids = [lpad(b, 3, '0') for b in 1:B]
    batch_of_region = [batch_ids[assign[k]] for k in eachindex(regions)]
    manifest = NamedTuple{(:L, :batch, :n_regions, :n_pairs),Tuple{Int,String,Int,Int}}[]
    for (t, L) in enumerate(Ls)
        isempty(owned[L]) && continue
        for b in 1:B
            ks = [k for k in eachindex(regions) if assign[k] == b]
            isempty(ks) && continue
            push!(manifest, (L=Int(L), batch=batch_ids[b], n_regions=length(ks),
                             n_pairs=sum(reg_L_pairs[k, t] for k in ks)))
        end
    end
    return (; batch_of_region, manifest)
end

function write_batch_plan(plan_path::AbstractString, manifest_path::AbstractString,
                          regions::AbstractVector{Locus}, batch_of_region::AbstractVector{<:AbstractString},
                          manifest)
    order = sortperm(1:length(regions); by=k -> (batch_of_region[k], k))
    open(plan_path, "w") do io
        println(io, "region_id\tbatch")
        for k in order
            println(io, regions[k].id, '\t', batch_of_region[k])
        end
    end
    open(manifest_path, "w") do io
        println(io, "L\tbatch\tn_regions\tn_pairs")
        for m in manifest
            println(io, m.L, '\t', m.batch, '\t', m.n_regions, '\t', m.n_pairs)
        end
    end
end

"""
    plan_simulation(fa, loci, outdir; read_lengths, fragment_lengths, step=1, orientation="both",
                    qual='I', checksum=true, n_batches=0, pairs_per_batch=35_000_000,
                    dedup_channels=true, provenance=Dict())

Plan a simulation and pack regions into balanced alignment batches without writing intermediate
FASTQ files. Writes `loci.tsv`, `loci.bed`, `regions.tsv`, `tiling.tsv`, `batch_plan.tsv`,
`batches.tsv` and `simulate.toml` to `outdir`. Each `(L, batch)` in `batches.tsv` is then
aligned and scanned directly in memory by `align_and_scan_batch`.
"""
function plan_simulation(fa::IndexedFasta, loci::AbstractVector{Locus}, outdir::AbstractString;
                         read_lengths::AbstractVector{<:Integer}, fragment_lengths::AbstractVector{<:Integer},
                         step::Integer=1, orientation::AbstractString="both",
                         qual::Char='I', checksum::Bool=true,
                         n_batches::Integer=0, pairs_per_batch::Integer=35_000_000,
                         dedup_channels::Bool=true, provenance::AbstractDict=Dict{String,Any}())
    isempty(loci) && error("no loci to simulate")
    Ls = check_lengths("read lengths", read_lengths)
    Fs = check_lengths("fragment lengths", fragment_lengths)
    step >= 1 || throw(ArgumentError("step must be >= 1"))
    orients = parse_orientation(orientation)
    fmax = maximum(Fs)
    validate_loci(fa, loci, fmax)
    regions = merge_regions(loci, fmax)
    validate_loci(fa, regions, fmax)
    length(regions) < length(loci) &&
        @info "Merged $(length(loci)) loci into $(length(regions)) simulation regions" merged = [r.id for r in regions if occursin(',', r.query)]

    mkpath(outdir)
    sha = checksum ? (@info("Computing SHA-256 of $(fa.path)"); file_sha256(fa.path)) : "not computed"

    @info "Planning $(length(regions)) regions" read_lengths = join(Ls, ",") fragment_lengths = join(Fs, ",") step orientation dedup_channels threads = Threads.nthreads()
    n_orient = length(orients)
    results = Vector{Vector{TileSummary}}(undef, length(regions))
    Threads.@threads :dynamic for k in eachindex(regions)
        region = regions[k]
        chromlen = chrom_length(fa, region.chrom)
        rs, re = sim_region(region, fmax, chromlen)
        bad = non_acgt_prefix(fetch_seq(fa, region.chrom, rs, re))
        rows = TileSummary[]
        sizehint!(rows, length(Ls) * length(Fs))
        for L in Ls
            append!(rows, count_region_tiles(region, bad, rs, chromlen, L, Fs, step, n_orient))
        end
        results[k] = rows
    end
    all_rows = reduce(vcat, results)

    bp = plan_batches(regions, all_rows, Ls, Fs; n_batches, pairs_per_batch, dedup_channels)
    write_loci(joinpath(outdir, "loci.tsv"), loci)
    write_loci_bed(joinpath(outdir, "loci.bed"), loci)
    write_loci(joinpath(outdir, "regions.tsv"), regions)
    write_tiling(joinpath(outdir, "tiling.tsv"), all_rows)
    write_batch_plan(joinpath(outdir, "batch_plan.tsv"), joinpath(outdir, "batches.tsv"),
                     regions, bp.batch_of_region, bp.manifest)

    owned_map = Dict(string(L) => (dedup_channels ? owned_fragment_lengths(Ls, L, Fs) : Fs) for L in Ls)
    aligned_per_L = Dict(string(L) => sum((m.n_pairs for m in bp.manifest if m.L == L); init=0) for L in Ls)
    meta = Dict{String,Any}(
        "unimap" => Dict("version" => string(pkgversion(@__MODULE__)), "git_commit" => git_commit(),
                         "created" => string(now()), "julia" => string(VERSION)),
        "reference" => Dict("fasta" => abspath(fa.path), "sha256" => sha),
        "grid" => Dict("read_lengths" => Ls, "fragment_lengths" => Fs, "step" => step,
                       "orientation" => orientation, "quality_char" => string(qual),
                       "dedup_channels" => dedup_channels,
                       "owned_fragment_lengths" => owned_map),
        "output" => Dict("n_loci" => length(loci), "n_regions" => length(regions),
                         "n_batches" => length(unique(bp.batch_of_region)),
                         "n_pairs_per_L" => Dict(string(L) => sum(r.n_pairs for r in all_rows if r.L == L) for L in Ls),
                         "n_aligned_pairs_per_L" => aligned_per_L,
                         "read_name_format" => "regionID|chrom|fragStart0|F|orient"),
        "provenance" => provenance,
    )
    open(io -> TOML.print(io, meta), joinpath(outdir, "simulate.toml"), "w")
    @info "Planned simulation" outdir total_pairs = sum(r -> r.n_pairs, all_rows) aligned_pairs = sum(values(aligned_per_L)) batches = length(unique(bp.batch_of_region))
    return (; rows=all_rows, bp...)
end
