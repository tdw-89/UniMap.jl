using Test
using UniMap
using Random

const GzipDecompressorStream = UniMap.CodecZlib.GzipDecompressorStream

revcomp(s::AbstractString) = String(reverse(map(c -> Dict('A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'N' => 'N')[c], s)))

function write_fasta_with_fai(path, seqs::Vector{Pair{String,String}}; width=60)
    open(path, "w") do io
        for (name, s) in seqs
            println(io, ">", name, " synthetic")
            for i in 1:width:length(s)
                println(io, s[i:min(i + width - 1, end)])
            end
        end
    end
    open(path * ".fai", "w") do fai
        offset = 0
        for (name, s) in seqs
            offset += length(">$name synthetic\n")
            println(fai, join((name, length(s), offset, width, width + 1), '\t'))
            offset += length(s) + cld(length(s), width)
        end
    end
end

function read_fastq_gz(path)
    lines = readlines(GzipDecompressorStream(open(path)))
    return [(name=lines[i][2:end], seq=lines[i+1], qual=lines[i+3]) for i in 1:4:length(lines)]
end

const DIR = mktempdir()
const RNG = MersenneTwister(1)
const CHR1 = String(rand(RNG, collect("ACGT"), 200_000))
const CHR2 = let s = collect(String(rand(RNG, collect("ACGT"), 20_000)))
    s[10_001:10_010] .= 'N'
    String(s)
end
const FASTA = joinpath(DIR, "genome.fa")
# soft-masked stretch to check uppercasing
write_fasta_with_fai(FASTA, ["chr1" => CHR1[1:999] * lowercase(CHR1[1000:1100]) * CHR1[1101:end], "chr2" => CHR2])

@testset "UniMap" begin

@testset "length lists and orientation" begin
    @test parse_int_list("150, 50,100,50") == [50, 100, 150]
    @test UniMap.check_lengths("x", [3, 1, 2]) == [1, 2, 3]
    @test_throws ArgumentError UniMap.check_lengths("x", Int[])
    @test_throws ArgumentError UniMap.check_lengths("x", [0, 5])
    @test parse_orientation("both") == ['+', '-']
    @test parse_orientation("plus") == ['+'] && parse_orientation("minus") == ['-']
    @test_throws ArgumentError parse_orientation("+")
end

@testset "indexed FASTA" begin
    fa = IndexedFasta(FASTA)
    @test chrom_length(fa, "chr1") == 200_000
    @test String(fetch_seq(fa, "chr1", 0, 200_000)) == CHR1
    @test String(fetch_seq(fa, "chr1", 59, 121)) == CHR1[60:121]
    @test String(fetch_seq(fa, "chr2", 10_000, 10_010)) == "N"^10
    @test isempty(fetch_seq(fa, "chr1", 5, 5))
    @test_throws ArgumentError fetch_seq(fa, "chr1", 199_990, 200_001)
end

@testset "annotation -> loci" begin
    gff = joinpath(DIR, "ann.gff3")
    write(gff, """
    ##gff-version 3
    chr1\tsrc\tregion\t1\t200000\t.\t+\t.\tID=chr1:1..200000;Name=chr1
    chr1\tsrc\tgene\t50001\t56000\t.\t+\t.\tID=gene-geneA;Name=geneA;gene=geneA
    chr1\tsrc\tmRNA\t50001\t55000\t.\t+\t.\tID=rna-TX1;Parent=gene-geneA;transcript_id=TX1
    chr1\tsrc\texon\t50001\t51000\t.\t+\t.\tID=exon-TX1-1;Parent=rna-TX1
    chr1\tsrc\texon\t53001\t55000\t.\t+\t.\tID=exon-TX1-2;Parent=rna-TX1
    chr1\tsrc\tCDS\t50101\t51000\t.\t+\t0\tID=cds-P1;Parent=rna-TX1;protein_id=P1
    chr1\tsrc\tmRNA\t50501\t56000\t.\t+\t.\tID=rna-TX2;Parent=gene-geneA;transcript_id=TX2
    chr1\tsrc\texon\t50501\t56000\t.\t+\t.\tID=exon-TX2-1;Parent=rna-TX2
    chr1\tsrc\tgene\t56501\t60000\t.\t-\t.\tID=gene-geneB;Name=geneB
    chr1\tsrc\tmRNA\t56501\t60000\t.\t-\t.\tID=rna-TX3;Parent=gene-geneB
    chr1\tsrc\texon\t56501\t60000\t.\t-\t.\tID=exon-TX3-1;Parent=rna-TX3
    chr1\tsrc\tgene\t150001\t151000\t.\t+\t.\tID=gene-dup;Name=dupname
    chr1\tsrc\tgene\t160001\t161000\t.\t+\t.\tID=gene-dup2;Name=dupname
    """)
    ann = read_annotation(gff)
    fa = IndexedFasta(FASTA)
    @test ann.genes["gene-geneA"].start0 == 50_000
    @test ann.genes["gene-geneA"].end0 == 56_000
    @test !haskey(ann.genes, "chr1:1..200000")
    loci = @test_logs (:warn,) (:warn,) build_loci(ann, ["P1", "TX2", "geneB", "nope", "dupname"], fa;
                                                    upstream=1000, downstream=2000)
    @test length(loci) == 2
    a, b = loci
    @test (a.id, a.query, a.strand) == ("geneA", "P1,TX2", '+')
    @test (a.start0, a.end0, a.gene_start0, a.gene_end0) == (49_000, 58_000, 50_000, 56_000)
    @test a.upstream_overlaps == "" && a.downstream_overlaps == "geneB"
    @test (b.id, b.strand) == ("geneB", '-')
    @test (b.start0, b.end0) == (56_500 - 2000, 60_000 + 1000)
    @test b.upstream_overlaps == "" && b.downstream_overlaps == "geneA"

    tsv = joinpath(DIR, "loci.tsv")
    write_loci(tsv, loci)
    @test read_loci(tsv) == loci

    gtf = joinpath(DIR, "ann.gtf")
    write(gtf, """
    chr1\tsrc\texon\t1001\t2000\t.\t-\t.\tgene_id "G1"; transcript_id "T1"; gene_name "g1";
    chr1\tsrc\texon\t3001\t4000\t.\t-\t.\tgene_id "G1"; transcript_id "T2"; gene_name "g1";
    chr1\tsrc\tCDS\t3001\t3500\t.\t-\t0\tgene_id "G1"; transcript_id "T2"; protein_id "PR2";
    """)
    l = only(build_loci(read_annotation(gtf), ["PR2"], fa))
    @test (l.id, l.start0, l.end0, l.strand) == ("G1", 0, 5500, '-')
end

@testset "BED loci" begin
    bed = joinpath(DIR, "loci.bed")
    write(bed, "track name=x\nchr1\t100\t200\tmy|locus\t0\t-\nchr2\t5\t50\n")
    l = read_loci(bed)
    @test l[1].id == "my_locus" && l[1].strand == '-' && (l[1].start0, l[1].end0) == (100, 200)
    @test l[2].id == "chr2:5-50"
end

@testset "tiling" begin
    fa = IndexedFasta(FASTA)
    locus = Locus("loc1", "chr1", 100_000, 100_400, '+', 100_000, 100_400, "loc1", "", "")
    out = joinpath(DIR, "sim1")
    Ls = [40, 100]
    Fs = [30, 40, 60, 100, 150]
    rows = simulate(fa, [locus], out; read_lengths=Ls, fragment_lengths=Fs, checksum=false)
    @test length(rows) == length(Ls) * length(Fs)
    @test all(r -> r.n_skipped_N == 0, rows)
    @test isfile(joinpath(out, "simulate.toml")) && isfile(joinpath(out, "tiling.tsv"))

    for L in Ls
        r1 = read_fastq_gz(joinpath(out, "fastq", "L$L", "loc1_R1.fq.gz"))
        r2 = read_fastq_gz(joinpath(out, "fastq", "L$L", "loc1_R2.fq.gz"))
        @test length(r1) == length(r2) == sum(r.n_pairs for r in rows if r.L == L)
        @test all(i -> r1[i].name == r2[i].name, eachindex(r1))
        @test all(r -> !occursin(r"\s", r.name) && length(r.name) <= 254, r1)
        @test all(r -> r.qual == "I"^length(r.seq), r1)

        cov = Dict(F => zeros(Int, length(locus)) for F in Fs)
        ok = true
        for (a, b) in zip(r1, r2)
            n = parse_read_name(a.name)
            m = min(L, n.F)
            frag = CHR1[n.frag_start0+1:n.frag_start0+n.F]
            left, right = frag[1:m], revcomp(frag[end-m+1:end])
            # F < L trimming: mates are the whole fragment
            ok &= length(a.seq) == length(b.seq) == m
            ok &= n.orient == '+' ? (a.seq, b.seq) == (left, right) : (a.seq, b.seq) == (right, left)
            for x in max(n.frag_start0, locus.start0):min(n.frag_start0 + n.F, locus.end0)-1
                cov[n.F][x-locus.start0+1] += 1
            end
        end
        @test ok
        # every scored position is covered by F starts x 2 orientations
        @test all(F -> all(==(2F), cov[F]), Fs)
    end
    @test_throws ArgumentError simulate(fa, [locus], out; read_lengths=Int[], fragment_lengths=Fs, checksum=false)
    @test_throws ArgumentError simulate(fa, [locus], out; read_lengths=Ls, fragment_lengths=Fs, step=0, checksum=false)
end

@testset "single orientation and thinned tiling" begin
    fa = IndexedFasta(FASTA)
    locus = Locus("loc2", "chr1", 120_000, 120_300, '+', 120_000, 120_300, "loc2", "", "")
    both = simulate(fa, [locus], joinpath(DIR, "o_both"); read_lengths=[50], fragment_lengths=[100], checksum=false)
    for (o, c) in (("plus", '+'), ("minus", '-'))
        out = joinpath(DIR, "o_$o")
        r = only(simulate(fa, [locus], out; read_lengths=[50], fragment_lengths=[100], orientation=o, checksum=false))
        @test r.n_pairs == div(only(both).n_pairs, 2)
        reads = read_fastq_gz(joinpath(out, "fastq", "L50", "loc2_R1.fq.gz"))
        @test length(reads) == r.n_pairs && all(x -> parse_read_name(x.name).orient == c, reads)
        @test occursin("orientation = \"$o\"", read(joinpath(out, "simulate.toml"), String))
    end
    @test_throws ArgumentError simulate(fa, [locus], joinpath(DIR, "o_bad"); read_lengths=[50],
                                       fragment_lengths=[100], orientation="sideways", checksum=false)

    r = only(simulate(fa, [locus], joinpath(DIR, "thin"); read_lengths=[50], fragment_lengths=[100], step=10, checksum=false))
    @test r.step == 10 && r.n_starts == length(fragment_starts(locus, 100, 10, 200_000)) == cld(300 + 99, 10)
    @test r.n_pairs == 2r.n_starts
end

@testset "N fragments are skipped" begin
    fa = IndexedFasta(FASTA)
    locus = Locus("nloc", "chr2", 9_900, 10_100, '+', 9_900, 10_100, "nloc", "", "")
    rows = simulate(fa, [locus], joinpath(DIR, "sim2"); read_lengths=[50], fragment_lengths=[60], checksum=false)
    r = only(rows)
    # starts whose first or last 50 bp touch [10000, 10010)
    expected = count(f0 -> (f0 < 10_010 && f0 + 50 > 10_000) || (f0 + 10 < 10_010 && f0 + 60 > 10_000),
                     fragment_starts(locus, 60, 1, 20_000))
    @test r.n_skipped_N == expected > 0
    reads = read_fastq_gz(joinpath(DIR, "sim2", "fastq", "L50", "nloc_R1.fq.gz"))
    @test length(reads) == r.n_pairs && all(x -> !occursin('N', x.seq), reads)
end

@testset "chromosome edge clipping" begin
    locus = Locus("edge", "chr2", 0, 100, '+', 0, 100, "edge", "", "")
    starts = fragment_starts(locus, 80, 1, 20_000)
    @test first(starts) == 0 && last(starts) == 99
end

@testset "merging loci into simulation regions" begin
    mk(id, chrom, s, e) = Locus(id, chrom, s, e, '+', s, e, id, "", "")
    # fmax = 100: loci share a fragment iff the gap is <= 98 bp
    loci = [mk("A", "c1", 100, 1000), mk("D", "c2", 0, 50), mk("B", "c1", 900, 2000),
            mk("C", "c1", 2098, 2200), mk("E", "c1", 2299, 2400)]
    r = UniMap.merge_regions(loci, 100)
    @test [x.id for x in r] == ["A+B+C", "D", "E"]
    @test (r[1].start0, r[1].end0) == (100, 2200)
    @test UniMap.region_members(r[1]) == ["A", "B", "C"]
    @test only(UniMap.merge_regions(loci[1:1], 100)).id == "A"
end

@testset "threaded tiling summaries" begin
    fa = IndexedFasta(FASTA)
    loci = [Locus("t$k", "chr1", 10_000k, 10_000k + 300 + 100k, '+', 0, 0, "", "", "") for k in 1:6]
    Fs = [50, 75, 150, 200]
    rows = simulate(fa, loci, joinpath(DIR, "sim3"); read_lengths=[40, 100], fragment_lengths=Fs, step=3, checksum=false)
    for l in loci, F in Fs
        n = [r.n_starts for r in rows if r.region_id == l.id && r.F == F]
        @test length(n) == 2 && n[1] == n[2] == length(fragment_starts(l, F, 3, 200_000))
    end
end

@testset "CLI" begin
    gff = joinpath(DIR, "ann.gff3")
    out = joinpath(DIR, "cli")
    @test UniMap.main(["simulate", "-f", FASTA, "-a", gff, "-g", "geneA,geneB", "-o", out,
                       "-L", "50", "-F", "100,120"]) == 0
    # geneA's downstream flank overlaps geneB, so they are simulated as one region
    @test isfile(joinpath(out, "fastq", "L50", "geneA+geneB_R1.fq.gz"))
    @test isfile(joinpath(out, "fastq", "L50", "geneA+geneB_R2.fq.gz"))
    @test length(read_loci(joinpath(out, "loci.tsv"))) == 2
    @test only(read_loci(joinpath(out, "regions.tsv"))).query == "geneA,geneB"
    @test occursin("sha256", read(joinpath(out, "simulate.toml"), String))

    @test UniMap.main(["align-script", "-s", out, "-x", joinpath(DIR, "noindex"), "-t", "2",
                       "--aligner-args=--very-sensitive --no-mixed"]) == 0
    sh = read(joinpath(out, "align.sh"), String)
    @test occursin("ALIGNER_ARGS=(--very-sensitive --no-mixed -X 120)", sh)
    @test occursin("READ_LENGTHS=(50)", sh)
    @test_throws ErrorException write_align_script(out; index="x", aligner_args="--no-unal")
end

@testset "channel deduplication, O(1) N-prefix, and batch planning" begin
    Ls = [50, 100, 150]
    Fs = [50, 75, 100, 125, 150, 250, 500]
    @test owned_fragment_lengths(Ls, 50, Fs) == [50, 75, 100, 125, 150, 250, 500]
    @test owned_fragment_lengths(Ls, 100, Fs) == [75, 100, 125, 150, 250, 500]
    @test owned_fragment_lengths(Ls, 150, Fs) == [125, 150, 250, 500]
    @test isempty(owned_fragment_lengths([100, 150], 150, [50, 80]))

    fa = IndexedFasta(FASTA)
    seq = fetch_seq(fa, "chr2", 9_850, 10_200)
    bad = non_acgt_prefix(seq)
    for F in (40, 60, 100), L in (30, 50, 100)
        m = min(L, F)
        for i in 1:(length(seq) - F + 1)
            @test fragment_has_n(bad, i, F, m) == fragment_has_n(seq, i, F, m)
        end
    end

    loci = [Locus("p$k", "chr1", 10_000k, 10_000k + 400 + 200k, '+', 0, 0, "", "", "") for k in 1:5]
    pdir = joinpath(DIR, "planned")
    pl = plan_simulation(fa, loci, pdir; read_lengths=[50, 100], fragment_lengths=[40, 50, 80, 120],
                         step=5, orientation="plus", n_batches=2, dedup_channels=true, checksum=false)
    @test isfile(joinpath(pdir, "batch_plan.tsv")) && isfile(joinpath(pdir, "batches.tsv"))
    @test !isdir(joinpath(pdir, "fastq"))
    meta = UniMap.TOML.parsefile(joinpath(pdir, "simulate.toml"))
    @test meta["output"]["n_aligned_pairs_per_L"]["100"] < meta["output"]["n_pairs_per_L"]["100"]
    @test UniMap.clamp_u16(Int32(70_000)) == typemax(UInt16)
    @test UniMap.clamp_u16(Int32(42)) == UInt16(42)
end

@testset "pair classification" begin
    M = UniMap.Mate
    refs = ["chrA", "chrB"]
    plus = (chrom="chrA", frag_start0=100, F=200, orient='+')
    minus = (; plus..., orient='-')
    C, W, N = UniMap.ST_CORRECT, UniMap.ST_WRONG, UniMap.ST_NOT_PROPER
    @test UniMap.classify_pair(M(99, 1, 100, 42, 200), M(147, 1, 250, 42, -200), plus, refs) == C
    @test UniMap.classify_pair(M(83, 1, 250, 42, -200), M(163, 1, 100, 42, 200), minus, refs) == C
    @test UniMap.classify_pair(M(83, 1, 250, 42, -200), M(163, 1, 100, 42, 200), plus, refs) == W
    @test UniMap.classify_pair(M(99, 1, 101, 42, 200), M(147, 1, 251, 42, -200), plus, refs) == W
    @test UniMap.classify_pair(M(99, 1, 101, 42, 200), M(147, 1, 251, 42, -200), plus, refs; tolerance=1) == C
    @test UniMap.classify_pair(M(99, 2, 100, 42, 200), M(147, 2, 250, 42, -200), plus, refs) == W
    @test UniMap.classify_pair(M(97, 1, 100, 42, 200), M(145, 1, 250, 42, -200), plus, refs) == N
    @test UniMap.classify_pair(M(99, 1, 100, 42, 200), nothing, plus, refs) == N
end

@testset "derived quantities" begin
    @test map_back(3, 4) == 0.75f0 && isnan(map_back(0, 0))
    @test ectopic_rate(6, 4) == 1.5f0 && isnan(ectopic_rate(1, 0))
    @test log2_ratio(7.5, 1.5) == 2 && isnan(log2_ratio(0, 0)) && log2_ratio(0, 1) < 0
    @test log2_ratio(3, 0; pseudocount=1) == 2
end

have_aligner = all(x -> Sys.which(x) !== nothing, ("bowtie2", "bowtie2-build", "samtools"))
have_aligner || @warn "bowtie2/bowtie2-build/samtools not on PATH; skipping alignment tests"

if have_aligner
@testset "exact matches" begin
    rng = MersenneTwister(11)
    dna(n) = String(rand(rng, collect("ACGT"), n))
    dir = mktempdir()
    a, b = collect(dna(6000)), collect(dna(5000))
    b[1001:1600] = a[2001:2600]                                     # exact copy
    b[3001:3400] = collect(revcomp(String(a[2201:2600])))           # inverted copy of part of it
    near = a[4001:4400]; near[200] = near[200] == 'A' ? 'C' : 'A'
    b[2001:2400] = near                                             # copy with one different letter
    a[5001:5300] = a[5301:5600]                                     # tandem copy
    unit = dna(90)
    for i in 0:7; b[4001+90i:4090+90i] = collect(unit); end         # more places than are listed
    a[4301:4305] .= 'N'
    # Two 80-base windows that differ but have the same ntHash: bases 64 apart are swapped
    twin = collect(dna(80)); twin[5], twin[69] = 'A', 'C'
    a[1:80] = twin
    twin[5], twin[69] = 'C', 'A'
    b[4901:4980] = twin
    genome = Dict("c1" => String(a), "c2" => String(b))
    fasta = joinpath(dir, "m.fa")
    write_fasta_with_fai(fasta, ["c1" => genome["c1"][1:2100] * lowercase(genome["c1"][2101:2300]) * genome["c1"][2301:end],
                                 "c2" => genome["c2"]])
    fa = IndexedFasta(fasta)
    hash_of(s) = (h = UInt64[]; UniMap.each_window((i, x) -> push!(h, x), Vector{UInt8}(s), 80); only(h))
    @test hash_of(genome["c1"][1:80]) == hash_of(genome["c2"][4901:4980]) && genome["c1"][1:80] != genome["c2"][4901:4980]
    @test hash_of(genome["c1"][1:80]) == hash_of(revcomp(genome["c1"][1:80]))

    mk(id, chrom, s, e) = Locus(id, chrom, s, e, '+', s, e, id, "", "")
    loci = [mk("left", "c1", 0, 300), mk("dup", "c1", 1900, 2700), mk("rest", "c1", 3900, 5800),
            mk("copies", "c2", 900, 3500), mk("repeat", "c2", 3900, 5000)]
    # Brute force: all places of the window at a start, as (chromosome, start, strand)
    function places(chrom, p, m)
        w = genome[chrom][p+1:p+m]
        occursin('N', w) && return Tuple{String,Int,String}[]
        r = revcomp(w)
        return [(c, q, genome[c][q+1:q+m] == w ? "+" : "-") for c in ("c1", "c2") for q in 0:length(genome[c])-m
                if genome[c][q+1:q+m] == w || genome[c][q+1:q+m] == r]
    end
    flank, most = 400, 4
    out = joinpath(dir, "matches")
    res = find_matches(fa, loci, out; read_lengths=[30, 80], flank, max_places=most, checksum=false)
    for m in (30, 80)
        u, s = res.unique_runs, res.shared
        is_unique(c, p) = any(k -> u.L[k] == m && u.chrom[k] == c && u.start0[k] <= p < u.end0[k], eachindex(u.L))
        ok_unique, ok_places, ok_summary = Bool[], Bool[], Bool[]
        for (k, l) in enumerate(loci)
            n = length(genome[l.chrom])
            truth = Dict(p => places(l.chrom, p, m) for p in max(0, l.start0 - flank - m + 1):min(l.end0 + flank - 1, n - m))
            append!(ok_unique, [is_unique(l.chrom, p) == (length(v) == 1) for (p, v) in truth])
            mine = UniMap.overlapping_starts(l.start0, l.end0, m, n)
            for p in mine
                rows = [j for j in eachindex(s.L) if s.L[j] == m && s.locus_id[j] == l.id &&
                        s.segment_start0[j] <= p < s.segment_start0[j] + s.n_starts[j]]
                found = [(s.chrom[j], s.start0[j] + (s.strand[j] == "+" ? 1 : -1) * (p - s.segment_start0[j]), s.strand[j]) for j in rows]
                v = truth[p]
                expected = 2 <= length(v) <= most ? filter(!=((l.chrom, p, "+")), v) : empty(v)
                push!(ok_places, sort(found) == sort(expected) && all(==(length(v)), s.n_places[rows]))
            end
            row = only(j for j in eachindex(res.summary.L) if res.summary.L[j] == m && res.summary.locus_id[j] == l.id)
            c = [length(truth[p]) for p in mine]
            push!(ok_summary, (res.summary.n_starts[row], res.summary.n_unique[row], res.summary.n_shared[row],
                               res.summary.n_many[row], res.summary.n_skipped_N[row]) ==
                              (length(c), count(==(1), c), count(x -> 2 <= x <= most, c), count(>(most), c), count(==(0), c)))
        end
        @test all(ok_unique)
        @test all(ok_places)
        @test all(ok_summary)
    end
    @test sum(res.summary.n_many) > 0 && sum(res.summary.n_skipped_N) > 0 && "-" in res.shared.strand
    @test length(res.shared.L) < 100                                # neighbouring starts are joined
    # One pass per region gives the same tables as one pass for all
    @test length(UniMap.match_batches(UniMap.match_regions(fa, loci, flank), 1)) > 1
    @test find_matches(fa, loci, joinpath(dir, "m2"); read_lengths=[30, 80], flank, max_places=most,
                       batch_bp=1, checksum=false) == res
    @test all(isfile, joinpath.(out, ["unique_runs.parquet", "shared_places.parquet", "match_summary.parquet",
                                      "scanned.bed", "loci.tsv", "matches.toml"]))
    @test_throws ArgumentError find_matches(fa, loci, out; read_lengths=[30], max_places=1)

    write_loci(joinpath(dir, "l.tsv"), loci)
    @test UniMap.main(["matches", "-f", fasta, "-l", joinpath(dir, "l.tsv"), "-o", joinpath(dir, "cli"), "-L", "30",
                       "--flank", "400", "--max-places", "4", "--no-checksum"]) == 0
    @test occursin("max_places = 4", read(joinpath(dir, "cli", "matches.toml"), String))
end

if Sys.which("samtools") !== nothing
@testset "count reads" begin
    rng = MersenneTwister(12)
    dna(n) = String(rand(rng, collect("ACGT"), n))
    dir = mktempdir()
    a, b, x = collect(dna(5000)), collect(dna(4000)), collect(dna(1500))
    b[1001:1500] = a[2001:2500]                                     # exact copy
    b[2501:2800] = collect(revcomp(String(a[2101:2400])))           # inverted copy
    b[3701:3900] = collect(revcomp(String(a[2501:2700])))           # inverted copy outside all loci
    x[201:400] = a[2301:2500]                                       # copy on a chromosome that can be excluded
    a[2701:2900] = a[2001:2200]                                     # copies within one locus, one of them inverted
    a[3001:3100] = collect(revcomp(String(a[2301:2400])))
    near = b[3001:3200]; near[90] = near[90] == 'A' ? 'C' : 'A'
    a[3601:3800] = near                                             # copy with one different letter
    genome = Dict("c1" => String(a), "c2" => String(b), "x" => String(x))
    chroms = ["c1", "c2", "x"]
    fasta = joinpath(dir, "c.fa")
    write_fasta_with_fai(fasta, [c => genome[c] for c in chroms])
    loci = [Locus("fwd", "c1", 1900, 3900, '+', 2050, 3800, "fwd", "", ""), Locus("rev", "c1", 1950, 3300, '-', 2000, 3150, "rev", "", ""),
            Locus("far", "c2", 900, 3300, '-', 1000, 3200, "far", "", ""), Locus("edge", "c2", 0, 700, '+', 100, 700, "edge", "", "")]
    L, flank, most, block, shift = 30, 350, 6, 130, 20
    find_matches(IndexedFasta(fasta), loci, joinpath(dir, "m"); read_lengths=[L, 45], flank, max_places=most, checksum=false)

    # Reads whose 5' window starts at `p`: trimmed, longer, soft-clipped or with a deletion
    placed = Dict{Tuple{String,Int,Int},Vector{Int}}()              # (chromosome, start, strand) => mapping qualities
    sam = ["@SQ\tSN:$c\tLN:$(length(genome[c]))" for c in chroms]
    for i in 1:30_000
        c = rand(rng, chroms)
        p, strand, q = rand(rng, 10:length(genome[c])-L-10), rand(rng, 0:1), rand(rng, (0, 1, 2, 30))
        # Bases the alignment covers, and CIGAR in 5' to 3' order
        span, cigar = rand(rng, ((L, ["$(L)M"]), (L - 2, ["$(L - 2)M"]), (L + 3, ["$(L + 3)M"]), (L, ["10M", "2D", "$(L - 12)M"]),
                                 (L - 4, ["4S", "$(L - 4)M"]), (L - 5, ["$(L - 5)M", "5S"])))
        first_clip = startswith(cigar[1], "4S") ? 4 : 0
        start0 = strand == 0 ? p + first_clip : p + L - first_clip - span
        n = sum(parse(Int, o[1:end-1]) for o in cigar if !endswith(o, "D"))
        flag = 16strand + rand(rng, (0, 0, 0, 0, 0x100, 0x400, 0x800))
        push!(sam, join(("r$i", flag, c, start0 + 1, q, join(strand == 0 ? cigar : reverse(cigar)), "*", 0, 0, "A"^n, "I"^n), '\t'))
        flag < 0x100 && push!(get!(() -> Int[], placed, (c, p, strand)), q)
    end
    push!(sam, "u\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII")
    bam = joinpath(dir, "r.bam")
    to_bam(lines, path) = (write(path * ".sam", join(lines, '\n') * '\n'); run(pipeline(`samtools view -b -o $path $path.sam`; stderr=devnull)))
    to_bam(sam, bam)

    # Brute force, by the sequence of each read
    read_at(c, p, strand) = (w = genome[c][p+1:p+L]; strand == 0 ? w : revcomp(w))
    n_places = Dict{String,Int}()
    on_x = Set{String}()
    for c in chroms, p in 0:length(genome[c])-L, strand in 0:1
        w = read_at(c, p, strand)
        n_places[w] = get(n_places, w, 0) + 1
        c == "x" && push!(on_x, w)
    end
    function expected(l, min_run, exclude, placed)
        n_reads = Dict{String,Int}()
        for ((c, p, strand), q) in placed
            w = read_at(c, p, strand)
            n_reads[w] = get(n_reads, w, 0) + length(q)
        end
        n = length(genome[l.chrom])
        site = l.strand == '+' ? l.gene_start0 : l.gene_end0 - 1
        block_at(m) = floor(Int, (l.strand == '+' ? m - site : site - m) / block)
        where_is(p, strand) = block_at(strand == 0 ? p + shift : p + L - 1 - shift)
        out = Dict(block_at(m) => zeros(Int, 5) for m in max(0, l.start0 - flank):min(n, l.end0 + flank)-1)
        scanned = Set(p for o in loci if o.chrom == l.chrom for p in max(0, o.start0 - flank - L + 1):min(o.end0 + flank - 1, n - L))
        is_unique(p) = p in scanned && n_places[read_at(l.chrom, p, 0)] == 1
        for p in scanned
            is_unique(p) || continue
            lo = hi = p
            while is_unique(lo - 1); lo -= 1; end
            while is_unique(hi + 1); hi += 1; end
            hi - lo + 1 > min_run || continue
            for strand in 0:1
                v = get(out, where_is(p, strand), nothing)
                v === nothing || (v[1] += 1; v[2] += count(>=(2), get(placed, (l.chrom, p, strand), Int[])))
            end
        end
        home = Dict{String,Int}()                                   # read => block, preferring 0, 1, 2, ... then -1, -2, ...
        for p in max(0, l.start0 - L + 1):min(l.end0 - 1, n - L), strand in 0:1
            w, k = read_at(l.chrom, p, strand), where_is(p, strand)
            (haskey(out, k) && 2 <= n_places[w] <= most && !(exclude && w in on_x)) || continue
            home[w] = argmin(j -> j >= 0 ? j : 1000 - j, (k, get(home, w, k)))
        end
        for (w, k) in home
            out[k][3:5] .+= (1, n_places[w], get(n_reads, w, 0))
        end
        return out
    end
    function check_counts(bam, placed, min_run, exclude; kw...)
        t = count_reads(joinpath(dir, "m"), bam, joinpath(dir, "n"); L, block, shift, min_run, exclude_chroms=exclude ? ["x"] : String[], kw...)
        for l in loci
            rows = findall(==(l.id), t.locus_id)
            found = Dict(Int(t.block[r]) => Int[t.unique_positions[r], t.unique_reads[r], t.shared_positions[r], t.shared_places[r], t.shared_reads[r]] for r in rows)
            @test length(found) == length(rows) && found == expected(l, something(min_run, L), exclude, placed)
        end
        @test sum(t.shared_reads) > 1000 && sum(t.unique_reads) > 1000
    end
    for (min_run, exclude) in ((nothing, false), (0, true), (200, false))
        check_counts(bam, placed, min_run, exclude)
    end

    # Read pairs: read 1 of proper pairs of a usable size, each fragment once however often and from whichever end it was read
    fragments = Dict{Tuple{String,Int,Int},Vector{NTuple{3,Int}}}() # (chromosome, start, width) => (unsure, window start, strand)
    paired = sam[1:3]
    for i in 1:40_000
        c, strand, q = rand(rng, chroms), rand(rng, 0:1), rand(rng, (0, 1, 2, 30))
        width = rand(rng, (25, 29, 30, 45, 80, 81))
        start0 = rand(rng, 0:length(genome[c])-width)
        n = min(width, rand(rng, (L, L - 3)))                       # read 1 may be trimmed at its 3' end
        first_base, mate = strand == 0 ? (start0, start0 + width - 25) : (start0 + width - n, start0)
        proper, extra = rand(rng, (2, 2, 2, 2, 0)), rand(rng, (0, 0, 0, 0, 0x100, 0x400, 0x800))
        size = strand == 0 ? width : -width
        push!(paired, join(("p$i", 1 + proper + (strand == 0 ? 32 : 16) + 64 + extra, c, first_base + 1, q, "$(n)M", "=", mate + 1, size, "A"^n, "I"^n), '\t'))
        push!(paired, join(("p$i", 1 + proper + (strand == 0 ? 16 : 32) + 128 + extra, c, mate + 1, q, "25M", "=", first_base + 1, -size, "A"^25, "I"^25), '\t'))
        proper == 2 && extra == 0 && L <= width <= 80 || continue
        push!(get!(() -> NTuple{3,Int}[], fragments, (c, start0, width)), (q < 2, strand == 0 ? start0 : start0 + width - L, strand))
    end
    placed_pairs = Dict{Tuple{String,Int,Int},Vector{Int}}()
    for ((c, _, _), copies) in fragments
        unsure, p, strand = minimum(copies)
        push!(get!(() -> Int[], placed_pairs, (c, p, strand)), unsure == 1 ? 0 : 30)
    end
    @test maximum(length, values(fragments)) > 1
    pair_bam = joinpath(dir, "pairs.bam")
    to_bam(paired, pair_bam)
    check_counts(pair_bam, placed_pairs, nothing, false; max_fragment=80)
    check_counts(pair_bam, placed_pairs, 0, true; max_fragment=80)
    # Tables can be read back, and mistakes are caught
    @test UniMap.main(["count", "-m", joinpath(dir, "m"), "-b", bam, "-o", joinpath(dir, "cli"), "-L", "30", "--block", "130",
                       "--shift", "20", "--exclude-chroms", "x"]) == 0
    again = count_reads(joinpath(dir, "m"), bam, joinpath(dir, "n"); L, block, shift, exclude_chroms=["x"])
    @test UniMap.read_table(joinpath(dir, "cli", "block_counts.parquet")) == again
    @test_throws "choose one" count_reads(joinpath(dir, "m"), bam, joinpath(dir, "n"))
    bad = joinpath(dir, "bad.bam")
    to_bam(replace.(sam, "SN:c2\tLN:4000" => "SN:c2\tLN:4001"), bad)
    @test_throws "4001 bp long" count_reads(joinpath(dir, "m"), bad, joinpath(dir, "n"); L)
    to_bam([sam[1:4]; paired[4:5]], bad)
    @test_throws "mixes" count_reads(joinpath(dir, "m"), bad, joinpath(dir, "n"); L)
    @test_throws "no proper pairs" count_reads(joinpath(dir, "m"), pair_bam, joinpath(dir, "n"); L, max_fragment=L - 1)
end
end

@testset "align + score (synthetic genome)" begin
    rng = MersenneTwister(7)
    dir = mktempdir()
    chrA = collect(String(rand(rng, collect("ACGT"), 300_000)))
    chrB = collect(String(rand(rng, collect("ACGT"), 60_000)))
    chrA[150_001:151_000] = chrA[50_001:51_000]             # exact 1 kb duplicate
    near = chrA[80_001:82_000]
    for i in 100:200:2000                                    # SNP every 200 bp
        near[i] = near[i] == 'A' ? 'C' : 'A'
    end
    chrB[30_001:32_000] = near
    fasta = joinpath(dir, "g.fa")
    write_fasta_with_fai(fasta, ["chrA" => String(chrA), "chrB" => String(chrB)])
    run(pipeline(`bowtie2-build -q $fasta $(joinpath(dir, "g"))`; stdout=devnull))

    mk(id, chrom, s, e) = Locus(id, chrom, s, e, '+', s, e, id, "", "")
    loci = [mk("uniq", "chrA", 20_000, 22_000), mk("dupA", "chrA", 49_500, 51_500),
            mk("dupB", "chrA", 149_500, 151_500), mk("nearA", "chrA", 79_500, 82_500),
            mk("nearB", "chrB", 29_500, 32_500)]
    sim = joinpath(dir, "sim")
    Fs = [100, 150, 200, 300, 400]
    simulate(IndexedFasta(fasta), loci, sim; read_lengths=[50], fragment_lengths=Fs, checksum=false)
    script = write_align_script(sim; index=joinpath(dir, "g"), threads=4)
    run(pipeline(`bash $script`; stdout=devnull))
    @test isfile(joinpath(sim, "aln", "sim_L50.bam"))

    cuts = [0, 2, 5, 10, 20, 30]
    res = score_simulation(sim; cutoffs=cuts)
    for f in ("misplacement_summary", "bleed_matrix", "misplaced_sites")
        @test isfile(joinpath(sim, "scores", "$f.parquet"))
    end
    zpath = joinpath(sim, "scores", "mappability.zarr")
    @test res.tracks == zpath && isdir(zpath)
    s, b = res.summary, res.bleed
    rows(tbl, pred) = [i for i in eachindex(first(tbl)) if pred(i)]
    function track_at(z, id, F, c, x)
        tr = locus_track(z, id; L=50, F, mapq_cutoff=c)
        i = x - tr.start0 + 1
        return (; n_correct=tr.n_correct[i], n_ectopic=tr.n_ectopic[i], map_back=tr.map_back[i],
                ectopic_rate=tr.ectopic_rate[i], log2_ratio=tr.log2_ratio[i])
    end
    at(id, F, c, x) = track_at(zpath, id, F, c, x).map_back

    z = UniMap.Zarr.zopen(zpath; consolidated=true)
    @test size(z["n_correct"]) == size(z["n_ectopic"]) == (sum(length, loci), length(Fs), length(cuts), 1)
    @test size(z["n_simulated"]) == (sum(length, loci), length(Fs), 1)
    @test z["L"][:] == [50] && z["F"][:] == Fs && z["mapq_cutoff"][:] == cuts
    @test [l["offset"] for l in z.attrs["loci"]] == [0; cumsum(length.(loci))[1:end-1]]

    # unique sequence: everything maps back, nothing lands, n_simulated constant (= 2F)
    for F in Fs, c in cuts
        tr = locus_track(z, "uniq"; L=50, F, mapq_cutoff=c)
        @test length(tr.map_back) == 2000 && all(==(1.0f0), tr.map_back) && all(==(2F), tr.n_simulated)
        @test all(==(0), tr.n_ectopic) && all(==(0f0), tr.ectopic_rate)
        @test all(isapprox.(tr.log2_ratio, log2((2F + 0.5) / 0.5)))
    end
    @test_throws ErrorException locus_track(z, "uniq"; L=50, F=99, mapq_cutoff=0)
    @test all(==(0), s.n_missing) && all(==(0), s.n_not_proper)

    # exact duplicate: ~0 inside at cutoff 2, recovered near the edge by long fragments
    @test at("dupA", 100, 2, 50_500) < 0.05
    @test at("dupA", 400, 2, 50_100) > 0.5
    @test at("dupA", 400, 2, 50_100) > at("dupA", 100, 2, 50_100)
    @test at("dupA", 100, 0, 49_600) == 1.0

    # inside the exact duplicate at cutoff 0, about half of dupA's reads come home and dupB
    # sends about as many: ex-map rate ~0.5, log2 ratio ~0; at cutoff 2 nothing comes or goes
    d0 = track_at(z, "dupA", 100, 0, 50_500)
    @test 0.3 < d0.map_back < 0.7 && 0.3 < d0.ectopic_rate < 0.7 && abs(d0.log2_ratio) < 1
    d2 = track_at(z, "dupA", 100, 2, 50_500)
    @test d2.n_correct == 0 && d2.n_ectopic == 0 && isnan(d2.log2_ratio)
    @test maximum(locus_track(z, "nearA"; L=50, F=100, mapq_cutoff=0).ectopic_rate) > 0

    # near duplicate: intermediate, with bleed into the copy at low cutoffs
    sA = rows(s, i -> s.locus_id[i] == "nearA" && s.F[i] == 100 && s.mapq_cutoff[i] == 0)
    @test 0.2 < s.frac_correct[only(sA)] < 0.99
    @test s.n_wrong_kept[only(sA)] > 0
    @test s.n_ectopic_landed[only(sA)] > 0
    bleed_to(o, d, c) = sum((b.n_fragments[i] for i in rows(b, i -> b.origin_locus[i] == o &&
                             b.dest_locus[i] == d && b.mapq_cutoff[i] == c)); init=0)
    @test bleed_to("nearA", "nearB", 0) > 0
    @test bleed_to("dupA", "dupB", 0) > 0
    @test bleed_to("uniq", "elsewhere", 0) == 0

    g = rows(s, i -> s.locus_id[i] == "ALL")
    @test length(g) == length(Fs) * 6

    # Sharded input: the same pairs split three ways (mates kept together) are scanned in
    # parallel and score identically to the single BAM.
    shard_dir = joinpath(dir, "shards")
    mkpath(shard_dir)
    bam = joinpath(sim, "aln", "sim_L50.bam")
    hdr = read(`samtools view -H $bam`, String)
    recs = readlines(`samtools view $bam`)
    @test iseven(length(recs))
    cut = round.(Int, range(0, length(recs) ÷ 2; length=4))
    for k in 1:3
        sam = joinpath(shard_dir, "part.sam")
        open(io -> (print(io, hdr); foreach(r -> println(io, r), recs[2cut[k]+1:2cut[k+1]])), sam, "w")
        run(`samtools view -b -o $(joinpath(shard_dir, "sim_L50_$k.bam")) $sam`)
        rm(sam)
    end
    rs = score_simulation(sim; bam_dir=shard_dir, out=joinpath(dir, "scores_shards"), cutoffs=cuts)
    zs = UniMap.Zarr.zopen(rs.tracks; consolidated=true)
    for a in ("n_simulated", "n_correct", "n_ectopic")
        @test zs[a][:] == z[a][:]
    end
    @test isequal(rs.summary, res.summary) && isequal(rs.bleed, res.bleed) && isequal(rs.sites, res.sites)
    # a pair in two shards, and a single BAM beside shards, are both refused
    cp(joinpath(shard_dir, "sim_L50_2.bam"), joinpath(shard_dir, "sim_L50_9.bam"))
    @test_throws Exception score_simulation(sim; bam_dir=shard_dir, out=joinpath(dir, "scores_dup"))
    rm(joinpath(shard_dir, "sim_L50_9.bam"))
    cp(bam, joinpath(shard_dir, "sim_L50.bam"))
    @test_throws ErrorException score_simulation(sim; bam_dir=shard_dir, out=joinpath(dir, "scores_both"))

    # single orientation + thinned tiling, without dupB in the panel and with a locus
    # overlapping dupA (merged into one simulation region)
    sim1 = joinpath(dir, "sim_minus")
    loci1 = [loci[1], loci[2], mk("dupA_ov", "chrA", 51_000, 53_000)]
    simulate(IndexedFasta(fasta), loci1, sim1; read_lengths=[50], fragment_lengths=Fs,
             step=2, orientation="minus", checksum=false)
    @test [r.id for r in read_loci(joinpath(sim1, "regions.tsv"))] == ["uniq", "dupA+dupA_ov"]
    run(pipeline(`bash $(write_align_script(sim1; index=joinpath(dir, "g"), threads=4))`; stdout=devnull))
    z1 = score_simulation(sim1; cutoffs=[0, 2]).tracks
    for F in Fs
        tr = locus_track(z1, "uniq"; L=50, F, mapq_cutoff=2)
        @test all(==(1.0f0), tr.map_back) && all(==(div(F, 2)), tr.n_simulated)
    end
    @test track_at(z1, "dupA", 100, 2, 50_500).map_back < 0.05
    # dupB is not in the panel, so nothing lands on dupA
    @test track_at(z1, "dupA", 100, 0, 50_500).n_ectopic == 0
    a = locus_track(z1, "dupA"; L=50, F=200, mapq_cutoff=0)
    b1 = locus_track(z1, "dupA_ov"; L=50, F=200, mapq_cutoff=0)
    @test a.n_correct[end-499:end] == b1.n_correct[1:500] && a.n_simulated[end-499:end] == b1.n_simulated[1:500]

    # Fused streaming, channel deduplication, 3-stage MAPQ>=2 pre-filter, and direct TarZarrStore
    @testset "exact matches agree with bowtie2" begin
        # F = L gives single-end reads. Without the pre-filter, bowtie2 judges every read itself: it should
        # place with MAPQ >= 2 exactly those that `find_matches` calls unique.
        one = joinpath(dir, "single")
        run_unimap(IndexedFasta(fasta), loci, one; index=joinpath(dir, "g"), read_lengths=[50], fragment_lengths=[50],
                   step=1, cutoffs=[2], prefilter=false, checksum=false)
        u = find_matches(IndexedFasta(fasta), loci, joinpath(dir, "matches"); read_lengths=[50], flank=0,
                         checksum=false).unique_runs
        same = map(loci) do l
            t = locus_track(joinpath(one, "scores", "mappability.zarr"), l.id; L=50, F=50, mapq_cutoff=2)
            covering = zeros(Int, length(l))
            for k in eachindex(u.chrom), p in u.start0[k]:u.end0[k]-1
                u.chrom[k] == l.chrom || continue
                covering[max(1, p - l.start0 + 1):min(length(l), p + 50 - l.start0)] .+= 1
            end
            covering == t.n_correct && (l.id == "uniq") == (t.n_correct == t.n_simulated)
        end
        @test all(same)
    end

    @testset "streaming align-batch, 3-stage pre-filter, channel dedup, and TarZarrStore" begin
        dir2 = mktempdir()
        cA = copy(chrA)
        cB = copy(chrB)
        # Inverted exact duplicate on chrB and a palindrome + tandem near-duplicate on chrA
        rc_vec(v) = [Dict('A'=>'T','C'=>'G','G'=>'C','T'=>'A','N'=>'N')[c] for c in reverse(v)]
        cB[45_001:46_500] = rc_vec(cA[210_001:211_500])
        half_pal = cA[230_001:230_100]
        cA[230_001:230_200] = vcat(half_pal, rc_vec(half_pal))
        tandem = copy(cA[250_001:250_080])
        tandem[25] = tandem[25] == 'A' ? 'C' : 'A'
        tandem[60] = tandem[60] == 'G' ? 'T' : 'G'
        cA[250_221:250_300] = tandem
        cB[55_001:55_040] .= 'N'

        fa2_path = joinpath(dir2, "g2.fa")
        write_fasta_with_fai(fa2_path, ["chrA" => String(cA), "chrB" => String(cB)])
        idx2 = joinpath(dir2, "g2")
        run(pipeline(`bowtie2-build -q $fa2_path $idx2`; stdout=devnull))
        fa2 = IndexedFasta(fa2_path)

        # Scrambled locus order + merged region (uniq + uniq_ov) to exercise slab buffering
        loci2 = [
            mk("nearB",   "chrB", 29_500, 32_500),
            mk("uniq",    "chrA", 20_000, 22_000),
            mk("dupA",    "chrA", 49_500, 51_500),
            mk("uniq_ov", "chrA", 22_050, 23_500),
            mk("invA",    "chrA", 209_600, 211_900),
            mk("pal",     "chrA", 229_800, 230_500),
            mk("tandem",  "chrA", 249_800, 250_600),
            mk("nearA",   "chrA", 79_500, 82_500),
            mk("dupB",    "chrA", 149_500, 151_500),
            mk("nblk",    "chrB", 54_800, 55_300),
        ]
        Ls2 = [40, 80]
        Fs2 = [30, 40, 60, 80, 150, 300]

        base2 = joinpath(dir2, "base")
        simulate(fa2, loci2, base2; read_lengths=Ls2, fragment_lengths=Fs2, step=5, orientation="both", checksum=false)
        run(pipeline(`bash $(write_align_script(base2; index=idx2, threads=4))`; stdout=devnull))
        r_base_all = score_simulation(base2; out=joinpath(base2, "scores_all"), cutoffs=[0, 2, 10])
        r_base_210 = score_simulation(base2; out=joinpath(base2, "scores_210"), cutoffs=[2, 10])

        # A) Unfiltered streaming + channel dedup + TarZarrStore matches baseline at [0, 2, 10]
        nopref = joinpath(dir2, "nopref")
        plan_simulation(fa2, loci2, nopref; read_lengths=Ls2, fragment_lengths=Fs2, step=5,
                        orientation="both", n_batches=3, dedup_channels=true, checksum=false)
        for L in Ls2, b in ("001", "002", "003")
            align_and_scan_batch(nopref; L, batch=b, index=idx2, threads=2, prefilter=false)
        end
        r_np = score_simulation(nopref; cutoffs=[0, 2, 10], tar_zarr=true)
        @test endswith(r_np.tracks, "mappability.zarr.tar") && isfile(r_np.tracks)
        unp_np = mktempdir(dir2)
        run(`tar -xf $(r_np.tracks) -C $unp_np`)
        z_ba = UniMap.Zarr.zopen(r_base_all.tracks; consolidated=true)
        z_np = UniMap.Zarr.zopen(joinpath(unp_np, "mappability.zarr"); consolidated=true)
        @test eltype(z_np["n_ectopic"]) == UInt16
        for arr in ("n_simulated", "n_correct", "n_ectopic", "L", "F", "mapq_cutoff")
            @test z_np[arr][:] == z_ba[arr][:]
        end
        @test isequal(r_np.summary, r_base_all.summary)
        @test Set(zip(r_np.bleed...)) == Set(zip(r_base_all.bleed...))
        @test Set(zip(r_np.sites...)) == Set(zip(r_base_all.sites...))

        # B) Full 3-stage pre-filter + channel dedup + TarZarrStore matches baseline at MAPQ>=[2, 10]
        pref = joinpath(dir2, "pref")
        plan_simulation(fa2, loci2, pref; read_lengths=Ls2, fragment_lengths=Fs2, step=5,
                        orientation="both", n_batches=3, dedup_channels=true, checksum=false)
        tot_owned = tot_ties = tot_se = tot_pe = 0
        for L in Ls2, b in ("001", "002", "003")
            st = align_and_scan_batch(pref; L, batch=b, index=idx2, threads=2, prefilter=true)
            tot_owned += st.total_pairs
            tot_ties += st.n_exact_ties
            tot_se += st.n_se_unique
            tot_pe += st.n_pe_aligned
        end
        @test tot_ties > 0 && tot_se > 0 && tot_pe < tot_owned
        @test_throws ErrorException score_simulation(pref; cutoffs=[0, 2])

        r_pf = score_simulation(pref; tar_zarr=true)   # default cutoffs = [2, 10]
        unp_pf = mktempdir(dir2)
        run(`tar -xf $(r_pf.tracks) -C $unp_pf`)
        z_b2 = UniMap.Zarr.zopen(r_base_210.tracks; consolidated=true)
        z_pf = UniMap.Zarr.zopen(joinpath(unp_pf, "mappability.zarr"); consolidated=true)
        for arr in ("n_simulated", "n_correct", "n_ectopic", "L", "F", "mapq_cutoff")
            @test z_pf[arr][:] == z_b2[arr][:]
        end
        @test isequal(r_pf.summary, r_base_210.summary)
        @test Set(zip(r_pf.bleed...)) == Set(zip(r_base_210.bleed...))

        # C) CLI `unimap run` single-command end-to-end
        rundir = joinpath(dir2, "cli_run")
        loci_path = write_loci(joinpath(dir2, "loci2.tsv"), loci2[1:3])
        @test UniMap.main(["run", "-f", fa2_path, "-l", loci_path, "-x", idx2, "-o", rundir,
                           "-L", "40,80", "-F", "40,80,150", "--step", "10", "--orientation", "plus",
                           "-t", "2", "--no-checksum"]) == 0
        @test isdir(joinpath(rundir, "scores", "mappability.zarr"))
    end
end
end


include("start_sites.jl")
end
