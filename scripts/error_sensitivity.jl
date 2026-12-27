# How much do sequencing errors change mappability? UniMap simulates perfect reads; this aligns the
# same fragments with and without errors and compares. Results: docs/simulation_findings.md, section 11.
#
#   julia -t 6 --project scripts/error_sensitivity.jl genome.fna bowtie2_index loci.tsv outdir \
#       [special_loci.txt] [skipped,chromosomes]
#
# loci.tsv comes from `unimap loci`. special_loci.txt holds locus IDs, one per line, to report on
# separately (recent duplicates, say). For a primate this takes about 5 minutes on 8 cores and needs
# 1 GB in outdir. Errors are substitutions, spread evenly, with the same high base quality as the
# other bases. Only reads from the loci are simulated.
using UniMap, Random, Statistics, Printf
using UniMap: IndexedFasta, Locus, COMPLEMENT, fetch_seq, isacgt, read_loci

const READ_LENGTHS = (60, 150)
const FRAGMENTS = 150:350
const CUTOFFS = (2, 10, 30)
const RANDOM_LOCI = 1000
const PER_RANDOM_LOCUS, PER_SPECIAL_LOCUS = 60, 120
# "variants" changes the locus itself, so every read over a changed base carries it
const SETTINGS = ["perfect" => 0.0, "0.25% errors" => 0.0025, "0.5% errors" => 0.005,
                  "1% errors" => 0.01, "0.2% variants" => 0.002]
const VARIANTS = length(SETTINGS)
const TOLERANCE = 5      # bp; a gap opened near a read's end moves its start a little

struct Fragment
    set::Int             # 1 = random loci, 2 = special loci
    locus::Int           # number within the set
    chrom::String
    start0::Int
    len::Int
end

swap(base::UInt8, k::Integer) = filter(!=(base), b"ACGT")[k]

function with_variants(rng, seq::Vector{UInt8}, rate::Real)
    out = copy(seq)
    for i in eachindex(out)
        rand(rng) < rate && isacgt(out[i]) && (out[i] = swap(out[i], rand(rng, 1:3)))
    end
    return out
end

"""Write one fragment's pair under every setting. A setting's errors include those of all lower rates."""
function write_pairs(rng, io::IO, id::Int, seq, variant_seq, L::Int)
    luck = [rand(rng, L) for _ in 1:2]
    letter = [rand(rng, 1:3, L) for _ in 1:2]
    for (c, (_, rate)) in enumerate(SETTINGS)
        source = c == VARIANTS ? variant_seq : seq
        mates = (source[1:L], COMPLEMENT[reverse(source[end-L+1:end]).+1])
        for (m, mate) in enumerate(mates)
            if c != VARIANTS
                for i in 1:L
                    luck[m][i] < rate && (mate[i] = swap(mate[i], letter[m][i]))
                end
            end
            print(io, '>', id, '_', c, '/', m, '\n')
            write(io, mate, '\n')
        end
    end
end

function simulate_pairs(rng, fa::IndexedFasta, sets, outdir::AbstractString)
    fragments = Fragment[]
    files = [open(joinpath(outdir, "L$L.fa"), "w") for L in READ_LENGTHS]
    for (s, (loci, per_locus)) in enumerate(sets), (n, locus) in enumerate(loci)
        seq = fetch_seq(fa, locus.chrom, locus.start0, locus.end0)
        variant_seq = with_variants(rng, seq, last(SETTINGS[VARIANTS]))
        made = 0
        while made < per_locus
            F = rand(rng, FRAGMENTS)
            F > length(seq) && continue
            at = rand(rng, 0:length(seq)-F)
            if !all(isacgt, @view seq[at+1:at+F])
                rand(rng) < 0.001 && break      # give up on loci that are nearly all N
                continue
            end
            made += 1
            push!(fragments, Fragment(s, n, locus.chrom, locus.start0 + at, F))
            for (io, L) in zip(files, READ_LENGTHS)
                write_pairs(rng, io, length(fragments), seq[at+1:at+F], variant_seq[at+1:at+F], L)
            end
        end
    end
    foreach(close, files)
    return fragments
end

"""Align one read length. Returns each fragment's lower mate MAPQ and whether both mates are in place."""
function align(fragments::Vector{Fragment}, index, outdir, L::Int, threads::Int)
    n = (length(fragments), length(SETTINGS))
    mapq, right, mates = fill(typemax(Int), n), trues(n), zeros(Int, n)
    cmd = `bowtie2 --mm -p $threads -x $index -f --interleaved $(joinpath(outdir, "L$L.fa"))
           -X 500 --no-mixed --no-discordant --no-unal --no-head`
    open(pipeline(cmd; stderr = joinpath(outdir, "L$L.log"))) do io
        for line in eachline(io)
            f = split(line, '\t'; limit = 6)
            id, c = parse.(Int, split(f[1], '_'))
            fragment = fragments[id]
            first_mate = parse(Int, f[2]) & 64 != 0
            origin = fragment.start0 + 1 + (first_mate ? 0 : fragment.len - L)
            mates[id, c] += 1
            mapq[id, c] = min(mapq[id, c], parse(Int, f[5]))
            right[id, c] &= f[3] == fragment.chrom && abs(parse(Int, f[4]) - origin) <= TOLERANCE
        end
    end
    mapq[mates .!= 2] .= -1
    return mapq, right
end

function report(io::IO, fragments, set::Int, name, L::Int, mapq, right)
    rows = findall(f -> f.set == set, fragments)
    isempty(rows) && return
    locus = [fragments[r].locus for r in rows]
    for cutoff in CUTOFFS
        kept = mapq[rows, :] .>= cutoff
        good = kept .& right[rows, :]
        share = [mean(good[locus.==n, c]) for n in unique(locus), c in eachindex(SETTINGS)]
        for (c, (setting, _)) in enumerate(SETTINGS)
            change = abs.(share[:, c] .- share[:, 1])
            @printf(io, "%s\t%d\t%d\t%s\t%.2f\t%.3f\t%d\t%d\t%d\t%.3f\n", name, L, cutoff, setting,
                    100mean(good[:, c]), 100 * (1 - sum(good[:, c]) / sum(kept[:, c])), size(share, 1),
                    count(>(0.05), change), count(>(0.1), change), maximum(change))
        end
    end
end

function main(fasta, index, loci_path, outdir, special = "", skipped = "")
    mkpath(outdir)
    rng = Xoshiro(1)
    skip = split(skipped, ','; keepempty = false)
    ids = isempty(special) ? Set{String}() : Set(strip.(readlines(special)))
    loci = filter(l -> !(l.chrom in skip) && l.end0 - l.start0 >= first(FRAGMENTS), read_loci(loci_path))
    chosen = filter(l -> l.id in ids, loci)
    random = shuffle(rng, loci)[1:min(RANDOM_LOCI, end)]
    sets = [(random, PER_RANDOM_LOCUS), (chosen, PER_SPECIAL_LOCUS)]
    fragments = simulate_pairs(rng, IndexedFasta(fasta), sets, outdir)
    println(stderr, length(random), " random and ", length(chosen), " special loci, ", length(fragments), " fragments")
    threads = max(1, Threads.nthreads() ÷ length(READ_LENGTHS))
    results = asyncmap(L -> align(fragments, index, outdir, L, threads), READ_LENGTHS)
    table = joinpath(outdir, "error_sensitivity.tsv")
    open(table, "w") do io
        println(io, "loci\tread_length\tmapq_cutoff\treads\trecovered_pct\tmisplaced_pct_of_kept\tn_loci\t",
                "loci_changed_over_0.05\tloci_changed_over_0.1\tlargest_change")
        for (L, (mapq, right)) in zip(READ_LENGTHS, results), (set, name) in enumerate(("random", "special"))
            report(io, fragments, set, name, L, mapq, right)
        end
    end
    foreach(L -> rm(joinpath(outdir, "L$L.fa")), READ_LENGTHS)
    print(read(table, String))
end

4 <= length(ARGS) <= 6 || error("usage: error_sensitivity.jl genome.fna bowtie2_index loci.tsv outdir [special_loci.txt] [skipped,chromosomes]")
main(ARGS...)
