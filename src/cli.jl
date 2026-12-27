function cli_settings()
    s = ArgParseSettings(prog="unimap",
        description="Empirical paired-end mappability by simulated read tiling.",
        version=string(pkgversion(@__MODULE__)), add_version=true, commands_are_required=true)

    @add_arg_table! s begin
        "loci"
            help = "build target loci (gene span + strand-aware flanks) from an annotation"
            action = :command
        "plan"
            help = "plan simulation regions and balanced alignment batches without writing FASTQs"
            action = :command
        "align-batch"
            help = "fused pre-filtered streaming bowtie2 alignment and live SAM scanning into a .scan.gz shard"
            action = :command
        "run"
            help = "end-to-end single-node run: plan -> streaming pre-filtered alignment -> score"
            action = :command
        "simulate"
            help = "tile loci with error-free paired-end fragments and write gzipped FASTQ"
            action = :command
        "align-script"
            help = "write a bash script that aligns simulated FASTQ files with bowtie2"
            action = :command
        "score"
            help = "classify aligned simulated pairs (from .scan.gz shards or BAMs); write Zarr tracks and Parquet summaries"
            action = :command
        "matches"
            help = "find where else in the genome single-end reads of the loci match exactly (no aligner needed)"
            action = :command
        "count"
            help = "count one library's reads (BAM) in the unique and shared sequence found by `matches`"
            action = :command
        "start-sites"
            help = "ChIP levels at the start sites of recent duplicates, from one settings file (runs `matches` and `count`)"
            action = :command
        "view"
            help = "interactive 3-D viewer of per-base mappability (GLMakie window)"
            action = :command
    end

    @add_arg_table! s["view"] begin
        "zarr"
            help = "path to scores/mappability.zarr, or a simulation directory containing scores/"
            required = true
        "--locus"
            help = "locus to show first"
        "--read-lengths", "-L"
            help = "read lengths to show (default: all in the store)"
        "--plot", "-p"
            help = "base (metric over fragment length x MAPQ cutoff at one base), track (over position x fragment length at one cutoff) or boxplot (distribution across bases per fragment length at one cutoff)"
            default = "base"
        "--cutoff", "-c"
            help = "MAPQ cutoff shown first by the track and boxplot views"
            arg_type = Int
            default = 2
    end

    @add_arg_table! s["matches"] begin
        "--fasta", "-f"
            help = "reference FASTA (with samtools .fai index)"
            required = true
        "--loci", "-l"
            help = "loci TSV from `unimap loci`, or a BED of loci (used as-is)"
        "--annotation", "-a"
            help = "GFF3 or GTF; alternative to --loci (requires --genes)"
        "--genes", "-g"
            help = "IDs to resolve against --annotation (file or comma-separated)"
        "--upstream"
            help = "flank upstream of the TSS (bp), with --annotation"
            arg_type = Int
            default = 1500
        "--downstream"
            help = "flank downstream of the TES (bp), with --annotation"
            arg_type = Int
            default = 1500
        "--out", "-o"
            help = "output directory"
            required = true
        "--read-lengths", "-L"
            help = "comma-separated single-end read lengths, e.g. 50,75"
            required = true
        "--flank"
            help = "also report unique sequence this far (bp) on each side of every locus"
            arg_type = Int
            default = 50_000
        "--max-places"
            help = "list the matching places of reads with at most this many in the genome (2-$MAX_LISTED_PLACES)"
            arg_type = Int
            default = 10
        "--batch-mb"
            help = "sequence (Mb) looked up per pass over the genome; lower it to save memory (180 needs about 4 GB)"
            arg_type = Int
            default = 180
        "--no-checksum"
            help = "skip SHA-256 of the reference FASTA"
            action = :store_true
    end

    @add_arg_table! s["count"] begin
        "--matches", "-m"
            help = "output directory of `unimap matches`"
            required = true
        "--bam", "-b"
            help = "reads aligned to the same reference, single-end or paired; any order, no index needed"
            required = true
        "--out", "-o"
            help = "output directory"
            required = true
        "--read-length", "-L"
            help = "read length to use, if the matches hold several"
            arg_type = Int
        "--block"
            help = "block size (bp)"
            arg_type = Int
            default = 1000
        "--shift"
            help = "count each read this far (bp) in from its 5' end: half the typical fragment length"
            arg_type = Int
            default = 75
        "--min-run"
            help = "use only unique runs of more than this many read starts (default: the read length)"
            arg_type = Int
        "--mapq"
            help = "minimum mapping quality of unique reads"
            arg_type = Int
            default = 2
        "--max-fragment"
            help = "of read pairs, use fragments up to this long (bp)"
            arg_type = Int
            default = 500
        "--exclude-chroms"
            help = "leave out shared reads with a match on these chromosomes (comma-separated), e.g. chrX,chrY"
            default = ""
    end

    @add_arg_table! s["start-sites"] begin
        "study"
            help = "settings file (TOML); see docs/start_sites.md"
            required = true
        "--steps"
            help = "comma-separated steps to run: genes, matches, count, check, levels (default: all)"
        "--force"
            help = "run steps again even if they were done with the same settings"
            action = :store_true
    end

    @add_arg_table! s["plan"] begin
        "--fasta", "-f"
            help = "reference FASTA (with samtools .fai index); must be the one the aligner index was built from"
            required = true
        "--loci", "-l"
            help = "loci TSV from `unimap loci`, or a BED of loci (used as-is)"
        "--annotation", "-a"
            help = "GFF3 or GTF; alternative to --loci (requires --genes)"
        "--genes", "-g"
            help = "IDs to resolve against --annotation (file or comma-separated)"
        "--upstream"
            help = "flank upstream of the TSS (bp), with --annotation"
            arg_type = Int
            default = 1500
        "--downstream"
            help = "flank downstream of the TES (bp), with --annotation"
            arg_type = Int
            default = 1500
        "--out", "-o"
            help = "output simulation directory"
            required = true
        "--read-lengths", "-L"
            help = "comma-separated read lengths, e.g. 60,150"
            required = true
        "--fragment-lengths", "-F"
            help = "comma-separated fragment lengths, e.g. 50,75,100,150,200,300,500; the largest sets bowtie2 -X"
            required = true
        "--step"
            help = "bp between consecutive fragment starts"
            arg_type = Int
            default = 10
        "--orientation"
            help = "which read orientations to simulate per fragment: both, plus or minus"
            default = "plus"
        "--qual"
            help = "uniform base quality character"
            default = "I"
        "--n-batches"
            help = "fixed number of alignment batches per read length (0 = derive from --pairs-per-batch)"
            arg_type = Int
            default = 0
        "--pairs-per-batch"
            help = "target read pairs per alignment batch when --n-batches is 0"
            arg_type = Int
            default = 35_000_000
        "--no-dedup"
            help = "do not deduplicate identical F <= L channels across read lengths"
            action = :store_true
        "--no-checksum"
            help = "skip SHA-256 of the reference FASTA"
            action = :store_true
    end

    @add_arg_table! s["align-batch"] begin
        "--sim", "-s"
            help = "`unimap plan` simulation directory"
            required = true
        "--read-length", "-L"
            help = "read length to align"
            arg_type = Int
            required = true
        "--batch", "-b"
            help = "batch ID from batch_plan.tsv (omit to align all regions together)"
        "--index", "-x"
            help = "bowtie2 index prefix (built from the same FASTA)"
            required = true
        "--fasta", "-f"
            help = "reference FASTA, if it has moved since `plan`"
        "--out", "-o"
            help = "output .scan.gz shard path (default: SIM/aln/sim_L{L}[_{batch}].scan.gz)"
        "--log"
            help = "optional alignment log file path"
        "--threads", "-t"
            help = "bowtie2 threads"
            arg_type = Int
            default = 4
        "--aligner-args"
            help = "extra bowtie2 arguments; use the = form, e.g. --aligner-args='--very-sensitive'"
            default = ""
        "--bowtie2"
            help = "bowtie2 executable"
            default = "bowtie2"
        "--no-prefilter"
            help = "disable MAPQ>=2 pre-filtering (align every pair with paired-end bowtie2, preserving random MAPQ 0-1 ties)"
            action = :store_true
        "--tolerance"
            help = "allowed bp difference from the origin position and fragment length"
            arg_type = Int
            default = 0
        "--frag-mapq"
            help = "fragment MAPQ rule: min or max"
            default = "min"
        "--expected-pairs"
            help = "assert the batch holds this exact number of owned pairs"
            arg_type = Int
    end

    @add_arg_table! s["run"] begin
        "--fasta", "-f"
            help = "reference FASTA (with samtools .fai index)"
            required = true
        "--loci", "-l"
            help = "loci TSV from `unimap loci`, or a BED of loci"
        "--annotation", "-a"
            help = "GFF3 or GTF; alternative to --loci (requires --genes)"
        "--genes", "-g"
            help = "IDs to resolve against --annotation (file or comma-separated)"
        "--upstream"
            help = "flank upstream of the TSS (bp), with --annotation"
            arg_type = Int
            default = 1500
        "--downstream"
            help = "flank downstream of the TES (bp), with --annotation"
            arg_type = Int
            default = 1500
        "--index", "-x"
            help = "bowtie2 index prefix"
            required = true
        "--out", "-o"
            help = "output directory"
            required = true
        "--read-lengths", "-L"
            help = "comma-separated read lengths, e.g. 60,150"
            required = true
        "--fragment-lengths", "-F"
            help = "comma-separated fragment lengths, e.g. 50,75,100,150,200,300,500"
            required = true
        "--step"
            help = "bp between consecutive fragment starts"
            arg_type = Int
            default = 10
        "--orientation"
            help = "which read orientations to simulate: both, plus or minus"
            default = "plus"
        "--qual"
            help = "uniform base quality character"
            default = "I"
        "--threads", "-t"
            help = "bowtie2 threads"
            arg_type = Int
            default = Threads.nthreads()
        "--aligner-args"
            help = "extra bowtie2 arguments"
            default = ""
        "--bowtie2"
            help = "bowtie2 executable"
            default = "bowtie2"
        "--no-prefilter"
            help = "disable MAPQ>=2 pre-filtering"
            action = :store_true
        "--cutoffs"
            help = "comma-separated fragment MAPQ cutoffs"
            default = DEFAULT_CUTOFFS
        "--tolerance"
            help = "allowed bp difference from origin"
            arg_type = Int
            default = 0
        "--frag-mapq"
            help = "fragment MAPQ rule: min or max"
            default = "min"
        "--tar-zarr"
            help = "stream mappability.zarr.tar directly without unpacked chunk files"
            action = :store_true
        "--no-checksum"
            help = "skip SHA-256 of the reference FASTA"
            action = :store_true
    end

    @add_arg_table! s["align-script"] begin
        "--sim", "-s"
            help = "`unimap simulate` output directory; the script is written to SIM/align.sh"
            required = true
        "--index", "-x"
            help = "bowtie2 index prefix (built from the same FASTA as the simulation)"
            required = true
        "--threads", "-t"
            help = "bowtie2 threads"
            arg_type = Int
            default = 4
        "--aligner-args"
            help = "production bowtie2 arguments as one string; use the = form, e.g. --aligner-args='--very-sensitive -X 500'. -X defaults to the largest simulated fragment length"
            default = ""
        "--bowtie2"
            help = "bowtie2 executable"
            default = "bowtie2"
        "--samtools"
            help = "samtools executable"
            default = "samtools"
    end

    @add_arg_table! s["score"] begin
        "--sim", "-s"
            help = "`unimap plan` or `unimap simulate` output directory"
            required = true
        "--bam-dir"
            help = "directory containing .scan.gz shards or sim_L{L}[_*].bam (default: SIM/aln)"
        "--out", "-o"
            help = "output directory (default: SIM/scores)"
        "--cutoffs"
            help = "comma-separated fragment MAPQ cutoffs"
            default = DEFAULT_CUTOFFS
        "--tolerance"
            help = "allowed bp difference from the origin position and fragment length"
            arg_type = Int
            default = 0
        "--frag-mapq"
            help = "fragment MAPQ from the two mates: min (conservative) or max; real-data counting must use the same rule"
            default = "min"
        "--read-lengths", "-L"
            help = "score only these read lengths (default: all simulated)"
        "--fasta", "-f"
            help = "reference FASTA, if it has moved since `plan`/`simulate`"
        "--tar-zarr"
            help = "stream mappability.zarr.tar directly without unpacked chunk files on disk"
            action = :store_true
    end

    @add_arg_table! s["loci"] begin
        "--fasta", "-f"
            help = "reference FASTA (with samtools .fai index)"
            required = true
        "--annotation", "-a"
            help = "GFF3 or GTF (optionally .gz)"
            required = true
        "--genes", "-g"
            help = "file with one ID per line, or comma-separated IDs (gene ID/name, transcript ID or protein ID)"
            required = true
        "--upstream"
            help = "flank upstream of the TSS (bp)"
            arg_type = Int
            default = 1500
        "--downstream"
            help = "flank downstream of the TES (bp)"
            arg_type = Int
            default = 1500
        "--out", "-o"
            help = "output loci TSV"
            default = "loci.tsv"
    end

    @add_arg_table! s["simulate"] begin
        "--fasta", "-f"
            help = "reference FASTA (with samtools .fai index); must be the one the aligner index was built from"
            required = true
        "--loci", "-l"
            help = "loci TSV from `unimap loci`, or a BED of loci (used as-is)"
        "--annotation", "-a"
            help = "GFF3 or GTF; alternative to --loci (requires --genes)"
        "--genes", "-g"
            help = "IDs to resolve against --annotation (file or comma-separated)"
        "--upstream"
            help = "flank upstream of the TSS (bp), with --annotation"
            arg_type = Int
            default = 1500
        "--downstream"
            help = "flank downstream of the TES (bp), with --annotation"
            arg_type = Int
            default = 1500
        "--out", "-o"
            help = "output directory"
            required = true
        "--read-lengths", "-L"
            help = "comma-separated read lengths, e.g. 50,100,150"
            required = true
        "--fragment-lengths", "-F"
            help = "comma-separated fragment lengths, e.g. 100,150,200,300,500; the largest should equal the aligner's max fragment length (bowtie2 -X)"
            required = true
        "--step"
            help = "bp between consecutive fragment starts (larger = fewer reads; keep well below the shortest read length)"
            arg_type = Int
            default = 1
        "--orientation"
            help = "which read orientations to simulate per fragment: both, plus (R1 forward at fragment start) or minus (R1 = revcomp of fragment end)"
            default = "both"
        "--qual"
            help = "uniform base quality character"
            default = "I"
        "--no-checksum"
            help = "skip SHA-256 of the reference FASTA"
            action = :store_true
    end
    return s
end

function load_loci(args, fa::IndexedFasta)
    if args["loci"] !== nothing
        args["annotation"] === nothing || error("give either --loci or --annotation/--genes, not both")
        return read_loci(args["loci"])
    end
    (args["annotation"] === nothing || args["genes"] === nothing) &&
        error("give --loci, or both --annotation and --genes")
    @info "Reading annotation $(args["annotation"])"
    ann = read_annotation(args["annotation"])
    return build_loci(ann, read_id_list(args["genes"]), fa; upstream=args["upstream"], downstream=args["downstream"])
end

function cmd_loci(args)
    fa = IndexedFasta(args["fasta"])
    loci = load_loci(merge(args, Dict("loci" => nothing)), fa)
    write_loci(args["out"], loci)
    @info "Wrote $(length(loci)) loci to $(args["out"])"
end

function cmd_plan(args)
    fa = IndexedFasta(args["fasta"])
    loci = load_loci(args, fa)
    length(args["qual"]) == 1 || error("--qual must be a single character")
    provenance = Dict{String,Any}("command" => "plan",
        "loci_source" => something(args["loci"], args["annotation"]),
        "genes" => something(args["genes"], ""),
        "upstream" => args["upstream"], "downstream" => args["downstream"])
    plan_simulation(fa, loci, args["out"];
                    read_lengths=parse_int_list(args["read-lengths"]),
                    fragment_lengths=parse_int_list(args["fragment-lengths"]),
                    step=args["step"], orientation=args["orientation"],
                    qual=only(args["qual"]), checksum=!args["no-checksum"],
                    n_batches=args["n-batches"], pairs_per_batch=args["pairs-per-batch"],
                    dedup_channels=!args["no-dedup"], provenance)
end

function cmd_align_batch(args)
    align_and_scan_batch(args["sim"];
                         L=args["read-length"],
                         index=args["index"],
                         fasta=args["fasta"],
                         batch=args["batch"],
                         out=args["out"],
                         log_out=args["log"],
                         threads=args["threads"],
                         aligner_args=args["aligner-args"],
                         bowtie2=args["bowtie2"],
                         prefilter=!args["no-prefilter"],
                         tolerance=args["tolerance"],
                         frag_mapq=args["frag-mapq"],
                         expected_pairs=args["expected-pairs"])
end

function cmd_run(args)
    fa = IndexedFasta(args["fasta"])
    loci = load_loci(args, fa)
    length(args["qual"]) == 1 || error("--qual must be a single character")
    provenance = Dict{String,Any}("command" => "run",
        "loci_source" => something(args["loci"], args["annotation"]),
        "genes" => something(args["genes"], ""),
        "upstream" => args["upstream"], "downstream" => args["downstream"])
    run_unimap(fa, loci, args["out"];
               index=args["index"],
               read_lengths=parse_int_list(args["read-lengths"]),
               fragment_lengths=parse_int_list(args["fragment-lengths"]),
               step=args["step"], orientation=args["orientation"],
               qual=only(args["qual"]), threads=args["threads"],
               aligner_args=args["aligner-args"], bowtie2=args["bowtie2"],
               prefilter=!args["no-prefilter"],
               cutoffs=parse_int_list(args["cutoffs"]),
               tolerance=args["tolerance"], frag_mapq=args["frag-mapq"],
               tar_zarr=args["tar-zarr"], checksum=!args["no-checksum"], provenance)
end

function cmd_matches(args)
    fa = IndexedFasta(args["fasta"])
    loci = load_loci(args, fa)
    provenance = Dict{String,Any}("command" => "matches",
        "loci_source" => something(args["loci"], args["annotation"]),
        "genes" => something(args["genes"], ""),
        "upstream" => args["upstream"], "downstream" => args["downstream"])
    find_matches(fa, loci, args["out"];
                 read_lengths=parse_int_list(args["read-lengths"]), flank=args["flank"],
                 max_places=args["max-places"], batch_bp=args["batch-mb"] * 1_000_000,
                 checksum=!args["no-checksum"], provenance)
end

cmd_count(args) =
    count_reads(args["matches"], args["bam"], args["out"]; L=args["read-length"], block=args["block"], shift=args["shift"],
                min_run=args["min-run"], min_mapq=args["mapq"], max_fragment=args["max-fragment"], provenance=Dict{String,Any}("command" => "count"),
                exclude_chroms=String.(split(args["exclude-chroms"], ','; keepempty=false)))

function cmd_simulate(args)
    fa = IndexedFasta(args["fasta"])
    loci = load_loci(args, fa)
    length(args["qual"]) == 1 || error("--qual must be a single character")
    provenance = Dict{String,Any}("command" => "simulate",
        "loci_source" => something(args["loci"], args["annotation"]),
        "genes" => something(args["genes"], ""),
        "upstream" => args["upstream"], "downstream" => args["downstream"])
    simulate(fa, loci, args["out"];
             read_lengths=parse_int_list(args["read-lengths"]),
             fragment_lengths=parse_int_list(args["fragment-lengths"]),
             step=args["step"], orientation=args["orientation"],
             qual=only(args["qual"]), checksum=!args["no-checksum"], provenance)
end

function cmd_align_script(args)
    path = write_align_script(args["sim"]; index=args["index"], threads=args["threads"],
                              aligner_args=args["aligner-args"], bowtie2=args["bowtie2"],
                              samtools=args["samtools"])
    @info "Wrote $path; run it with `bash $path`"
end

function cmd_score(args)
    sim = args["sim"]
    score_simulation(sim; bam_dir=something(args["bam-dir"], joinpath(sim, "aln")),
                     out=something(args["out"], joinpath(sim, "scores")),
                     cutoffs=parse_int_list(args["cutoffs"]), tolerance=args["tolerance"],
                     frag_mapq=args["frag-mapq"], fasta=args["fasta"],
                     read_lengths=args["read-lengths"] === nothing ? nothing : parse_int_list(args["read-lengths"]),
                     tar_zarr=args["tar-zarr"])
end

function (@main)(argv)
    args = parse_args(argv, cli_settings())
    cmd = args["%COMMAND%"]
    sub = args[cmd]
    if cmd == "loci"
        cmd_loci(sub)
    elseif cmd == "plan"
        cmd_plan(sub)
    elseif cmd == "align-batch"
        cmd_align_batch(sub)
    elseif cmd == "run"
        cmd_run(sub)
    elseif cmd == "simulate"
        cmd_simulate(sub)
    elseif cmd == "align-script"
        cmd_align_script(sub)
    elseif cmd == "score"
        cmd_score(sub)
    elseif cmd == "matches"
        cmd_matches(sub)
    elseif cmd == "count"
        cmd_count(sub)
    elseif cmd == "start-sites"
        steps = sub["steps"] === nothing ? StartSites.STEPS : strip.(split(sub["steps"], ','; keepempty=false))
        StartSites.run_study(sub["study"]; steps, force=sub["force"])
    elseif cmd == "view"
        path = sub["zarr"]
        endswith(rstrip(path, '/'), ".zarr") || (path = joinpath(path, "scores", "mappability.zarr"))
        Ls = sub["read-lengths"] === nothing ? nothing : parse_int_list(sub["read-lengths"])
        view_mappability(path; locus=sub["locus"], read_lengths=Ls, plot=Symbol(sub["plot"]),
                         mapq_cutoff=sub["cutoff"])
    end
    return 0
end
