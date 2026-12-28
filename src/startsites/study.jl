# ---- A whole study from one settings file ----

const STEPS = ("genes", "matches", "count", "check", "levels")
const MAX_FIT_GENES = 250               # more ordinary genes than this slow the fit down without improving it much
const KNOWN_SETTINGS = Dict(
    "" => ["out", "reference", "genes", "reads", "levels", "sample"],
    "reference" => ["fasta", "annotation", "matches", "exclude_chroms"],
    "genes" => ["table", "select", "max_unique", "paralogs", "ds_columns", "max_ds", "ordinary_min_ds", "n_ordinary", "seed"],
    "reads" => ["length", "shift", "block", "flank", "max_places", "min_run", "min_mapq", "max_fragment"],
    "levels" => ["own", "model", "min_visible", "min_input", "max_own_fold", "max_family_fold", "seed"],
    "sample" => ["mark", "replicate", "group", "chip", "input"])

"""One ChIP-Input pair. `chip` and `input` are BAMs, or output directories of `unimap count`."""
struct Sample
    mark::String
    replicate::String
    group::String
    chip::String
    input::String
end

"""A study as read from its settings file by [`read_study`](@ref). `settings` holds one table per section, with defaults filled in."""
struct Study
    path::String
    out::String
    reference::Dict{String,Any}
    genes::Dict{String,Any}
    reads::Dict{String,Any}
    levels::Dict{String,Any}
    samples::Vector{Sample}
end

complain(msg) = throw(ArgumentError(msg))

"""
    read_study(path) -> Study

Read and check a settings file. Paths in it are relative to the file. See `docs/start_sites.md` for all settings.
"""
function read_study(path::AbstractString)
    isfile(path) || complain("no settings file $path")
    t = TOML.parsefile(path)
    here = dirname(abspath(path))
    resolve(p) = normpath(joinpath(here, expanduser(p)))
    check_names(section, d) = begin
        odd = setdiff(keys(d), KNOWN_SETTINGS[section])
        isempty(odd) || complain("$path: unknown setting $(join(sort!(collect(odd)), ", "))$(isempty(section) ? "" : " in [$section]"); " *
                                 "known are $(join(KNOWN_SETTINGS[section], ", "))")
    end
    check_names("", t)
    haskey(t, "out") || complain("$path: `out`, the output folder, is missing")
    section(name) = (d = Dict{String,Any}(get(t, name, Dict{String,Any}())); check_names(name, d); d)
    reference, genes, reads, levels = section.(("reference", "genes", "reads", "levels"))

    for (d, names) in ((reference, ("fasta", "annotation", "matches")), (genes, ("table", "paralogs"))), name in names
        haskey(d, name) || continue
        d[name] = resolve(d[name])
        ispath(d[name]) || complain("$path: $name not found: $(d[name])")
    end
    get!(reference, "exclude_chroms", String[])
    haskey(reference, "matches") || haskey(reference, "fasta") || complain("$path: [reference] needs `fasta`, or `matches` from an earlier run")
    haskey(genes, "table") || haskey(genes, "paralogs") || complain("$path: [genes] needs `paralogs` to choose the genes from, or a `table` of genes")
    haskey(genes, "table") || haskey(reference, "annotation") || complain("$path: choosing genes needs `annotation` in [reference]")
    haskey(genes, "table") && haskey(genes, "select") && complain("$path: [genes] has both a `table` and `select`; choose one")
    get(genes, "select", "recent") in SELECTIONS || complain("$path: `select` in [genes] is one of $(join(SELECTIONS, ", "))")
    get(genes, "select", "recent") == "recent" || haskey(reference, "fasta") || complain("$path: select = \"$(genes["select"])\" needs `fasta` in [reference]")
    merge!(genes, merge(Dict{String,Any}("select" => "recent", "max_unique" => 0.9, "ds_columns" => ["tree_dS"], "max_ds" => 0.005, "ordinary_min_ds" => 0.05, "n_ordinary" => 1500, "seed" => 1), genes))

    haskey(reads, "length") || complain("$path: [reads] needs `length`, the read length")
    merge!(reads, merge(Dict{String,Any}("shift" => 75, "block" => 1000, "flank" => 50_000, "max_places" => 10, "min_run" => reads["length"],
                                         "min_mapq" => 2, "max_fragment" => 500), reads))

    get(levels, "own", "") in ("nearby", "local") || complain("$path: [levels] needs `own`: \"nearby\" uses unique reads within reach of the start site " *
        "(for marks that spread, like H3K27me3), \"local\" only those right at it. The `check` step shows if nearby reads help")
    merge!(levels, merge(Dict{String,Any}("model" => "fit", "min_visible" => 0.9, "min_input" => levels["own"] == "local" ? 0.5 : 0.0,
                                          "max_own_fold" => MAX_FOLD.own, "max_family_fold" => MAX_FOLD.family, "seed" => 1), levels))
    levels["model"] == "fit" || levels["model"] isa AbstractDict && Set(keys(levels["model"])) == Set(string.(fieldnames(SpreadModel))) ||
        complain("$path: `model` in [levels] is \"fit\", or a table with $(join(fieldnames(SpreadModel), ", "))")

    samples = map(get(t, "sample", Dict{String,Any}[])) do d
        check_names("sample", d)
        absent = setdiff(("mark", "replicate", "chip", "input"), keys(d))
        isempty(absent) || complain("$path: a [[sample]] has no $(join(absent, ", "))")
        files = resolve.((d["chip"], d["input"]))
        for f in files
            ispath(f) || complain("$path: file not found: $f")
        end
        Sample(string(d["mark"]), string(d["replicate"]), string(get(d, "group", "")), files...)
    end
    isempty(samples) && complain("$path has no [[sample]]")
    allunique((s.mark, s.replicate, s.group) for s in samples) || complain("$path repeats a mark, replicate and group")
    for mark in unique(s.mark for s in samples)
        groups = [Set(s.group for s in samples if s.mark == mark && s.replicate == r) for r in unique(s.replicate for s in samples if s.mark == mark)]
        allequal(groups) || complain("$path: the replicates of $mark don't have the same groups, so they can't be compared")
        levels["own"] == "nearby" && length(first(groups)) > 1 &&
            complain("$path: own = \"nearby\" takes one group per replicate, but $mark has $(length(first(groups))). Pooling groups with it has never been " *
                     "tested. Use own = \"local\", or a study per group")
    end
    study = Study(abspath(path), resolve(t["out"]), reference, genes, reads, levels, samples)
    bams = unique(filter(isfile, [f for s in samples for f in (s.chip, s.input)]))
    allunique(library_name.(bams)) || complain("$path: two different BAMs have the same file name")
    return study
end

library_name(path) = replace(basename(path), r"\.bam$"i => "")
matches_dir(s::Study) = get(s.reference, "matches", joinpath(s.out, "matches"))
counts_dir(s::Study, library) = isdir(library) ? library : joinpath(s.out, "counts", library_name(library))
marks(s::Study) = unique(x.mark for x in s.samples)
mark_dir(s::Study, mark) = joinpath(s.out, replace(mark, r"[^\w.+-]" => "_"))

"""What a file was when a step used it, without reading it all."""
file_stamp(path) = Dict{String,Any}("path" => path, "bytes" => filesize(path), "modified" => string(unix2datetime(mtime(path))))
stamp(path) = isdir(path) ? Dict{String,Any}(f => file_stamp(joinpath(path, f)) for f in readdir(path) if endswith(f, r"\.(toml|parquet|tsv)")) : file_stamp(path)

"""
Run `f` unless `outputs` were already made from the same `basis` (settings and input files), which is recorded in
`<out>/steps/<name>.toml`.
"""
function step(f, s::Study, name::AbstractString, basis::AbstractDict, outputs; force::Bool)
    record = joinpath(s.out, "steps", name * ".toml")
    # Through TOML and back, so that types compare alike
    now_basis = TOML.parse(sprint(io -> TOML.print(io, basis; sorted=true)))
    if !force && isfile(record) && all(ispath, outputs)
        old = TOML.parsefile(record)["basis"]
        if old == now_basis
            println("$name: already done with these settings")
            return false
        end
        println("$name: running again, because these changed: ", join(sort!([k for k in union(keys(old), keys(now_basis)) if get(old, k, nothing) != get(now_basis, k, nothing)]), ", "))
    else
        println("$name: running")
    end
    flush(stdout)
    rm(record; force=true)
    seconds = @elapsed f()
    mkpath(dirname(record))
    meta = Dict("basis" => now_basis, "unimap" => Dict("version" => string(pkgversion(U)), "git_commit" => U.git_commit(), "julia" => string(VERSION)),
                "run" => Dict("created" => string(now()), "seconds" => round(seconds; digits=1), "study" => s.path))
    open(io -> TOML.print(io, meta; sorted=true), record, "w")
    return true
end

"""Numbers to 4 digits; `NaN` and empty text as empty cells."""
table_cell(v) = v
table_cell(v::AbstractFloat) = isnan(v) ? missing : round(v; sigdigits=4)
table_cell(v::AbstractString) = isempty(v) ? missing : v
write_tsv(path, t::DataFrame) = CSV.write(path, t; delim='\t', transform=(_, v) -> table_cell(v))

"""
The study's genes. Ordinary genes must be visible nearly throughout, or they would not show what level 1 is; the others are
left out, or kept as `visible` genes if the study is about all genes.
"""
function study_genes(s::Study)
    genes = read_gene_table(joinpath(s.out, "genes.tsv"))
    c = load_block_counts(counts_dir(s, s.samples[1].chip); reach=s.reads["flank"], genes=genes.gene)
    unfit = in.(genes.kind, Ref(("ordinary", "fit"))) .& ([mean(p) for p in eachcol(c.unique_positions)] .<= s.levels["min_visible"] * 2c.block_size)
    genes.kind[unfit] .= "visible"
    s.genes["select"] == "all" || (genes = genes[.!unfit, :])
    n = count(==("ordinary"), genes.kind)
    n < 50 && complain("only $n ordinary genes are at least $(round(Int, 100s.levels["min_visible"]))% unique around the start site; add more")
    return genes
end

"""Gene IDs to fit the model on, and to test it on. Genes of kind `fit` are for fitting; without any, the ordinary genes are split."""
function split_ordinary(s::Study, genes::DataFrame)
    fit, ordinary = genes.gene[genes.kind.=="fit"], genes.gene[genes.kind.=="ordinary"]
    isempty(fit) || return fit, ordinary
    shuffled = shuffle(Xoshiro(s.levels["seed"]), ordinary)
    n = min(MAX_FIT_GENES, length(ordinary) ÷ 2)
    return shuffled[1:n], shuffled[n+1:end]
end

"""One mark's libraries, for the genes given."""
function load_samples(s::Study, mark, gene_ids)::Samples
    cache = Dict{String,BlockCounts}()
    load(library) = get!(() -> load_block_counts(counts_dir(s, library); reach=s.reads["flank"], genes=gene_ids), cache, library)
    mine = filter(x -> x.mark == mark, s.samples)
    groups = unique(x.group for x in mine)
    return [r => [(load(x.chip), load(x.input)) for g in groups for x in mine if x.replicate == r && x.group == g] for r in unique(x.replicate for x in mine)]
end

model_dict(m::SpreadModel) = Dict{String,Any}(string(f) => getfield(m, f) for f in fieldnames(SpreadModel))
model_from(d::AbstractDict) = SpreadModel(; (Symbol(k) => Float64(v) for (k, v) in d)...)
show_model(m) = join(["$f $(round(getfield(m, f); sigdigits=2))" for f in fieldnames(SpreadModel)], ", ")

function genes_step(s::Study)
    excluded = s.reference["exclude_chroms"]
    ann = haskey(s.reference, "annotation") && haskey(s.genes, "paralogs") ? U.read_annotation(s.reference["annotation"]) : nothing
    pairs = haskey(s.genes, "paralogs") ? read_paralogs(s.genes["paralogs"], ann; ds_columns=s.genes["ds_columns"]) : nothing
    if haskey(s.genes, "table")
        genes = read_gene_table(s.genes["table"])
        n = nrow(genes)
        genes = genes[.!in.(genes.chrom, Ref(excluded)), :]
        nrow(genes) < n && println("  left out $(n - nrow(genes)) genes on excluded chromosomes")
    else
        start_unique = s.genes["select"] == "recent" ? nothing :
                       start_uniqueness(ann, U.IndexedFasta(s.reference["fasta"]); read_length=s.reads["length"], window=s.reads["block"], exclude_chroms=excluded)
        genes = pick_genes(ann, pairs; start_unique, all=s.genes["select"] == "all", max_unique=s.genes["max_unique"], max_ds=s.genes["max_ds"], ordinary_min_ds=s.genes["ordinary_min_ds"],
                           n_ordinary=s.genes["n_ordinary"], seed=s.genes["seed"], exclude_chroms=excluded)
    end
    mkpath(s.out)
    CSV.write(joinpath(s.out, "genes.tsv"), genes; delim='\t')
    listed = Set(genes.gene)
    close = pairs === nothing ? DataFrame(gene_a=String[], gene_b=String[], dS=Float64[]) :
            pairs[(pairs.dS.<s.genes["max_ds"]).&in.(pairs.gene_a, Ref(listed)).&in.(pairs.gene_b, Ref(listed)), :]
    CSV.write(joinpath(s.out, "close_pairs.tsv"), close; delim='\t')
    println("  ", join(["$(count(==(k), genes.kind)) $k" for k in GENE_KINDS if k in genes.kind], ", "))
end

"""
Is a prediction from nearby unique reads better than the same guess for every gene? Fits the model if the study asks for
that, then hides reads around start sites and predicts them.
"""
function check_mark(s::Study, mark)
    genes = study_genes(s)
    samples = load_samples(s, mark, genes.gene)
    # With several groups, the first one stands for all: pooled reads would not suit the test
    single = [r => first(pairs) for (r, pairs) in samples]
    several = length(last(first(samples))) > 1
    fit_genes, test_genes = split_ordinary(s, genes)
    targets = genes.gene[genes.kind.=="target"]
    dir = mkpath(mark_dir(s, mark))
    if s.levels["model"] == "fit"
        f = fit_spread_model(Xoshiro(s.levels["seed"]), last.(single), fit_genes, targets)
        model = f.model
        about = Dict("source" => "fitted", "n_genes" => length(fit_genes), "n_cases" => f.n_cases, "score" => f.score, "start_score" => f.start_score)
    else
        model = model_from(s.levels["model"])
        about = Dict("source" => "settings file")
    end
    open(io -> TOML.print(io, Dict("model" => model_dict(model), "about" => about); sorted=true), joinpath(dir, "model.toml"), "w")
    t = summarize_predictions(hide_and_predict(Xoshiro(s.levels["seed"]), single, targets, test_genes; model))
    write_tsv(joinpath(dir, "nearby_check.tsv"), t)
    println("  $mark, model $(about["source"]): ", show_model(model))
    println("  Hiding unique reads around start sites and predicting them from those nearby", several ? " (first group only):" : ":")
    for r in eachrow(t)
        @printf("    %-5s %-9s n=%4d  inside 95%% range %5.1f%%  typical error %.2fx, %.2fx with one guess for all  seen/predicted %.2f\n",
                r.region, r.kind, r.n, 100r.inside, r.typical_error, r.same_guess, r.seen_over_predicted)
    end
    helps = nearby_helps(t)
    s.levels["own"] == "nearby" && !helps && @warn "$mark: nearby reads predict a start site no better than one guess for all genes. Use own = \"local\""
    s.levels["own"] == "local" && helps && println("  Nearby reads do help here, so own = \"nearby\" could give more genes an own level.")
    bad = t[(t.n.>=100).&(t.inside.<0.9), :]
    isempty(bad) || s.levels["own"] == "local" || @warn "$mark: too few hidden counts fall inside the 95% range, so the own levels' ranges are too narrow" lowest = minimum(bad.inside)
end

"""Whether the error in ordinary genes, on a log scale, is at least a fifth smaller than with one guess for all."""
function nearby_helps(t::DataFrame)
    o = t[t.kind.=="ordinary", :]
    return !isempty(o) && mean(log.(o.typical_error)) < 0.8mean(log.(o.same_guess))
end

function levels_mark(s::Study, mark)
    genes = study_genes(s)
    samples = load_samples(s, mark, genes.gene)
    dir = mkpath(mark_dir(s, mark))
    own = Symbol(s.levels["own"])
    model = own == :nearby ? model_from(TOML.parsefile(output_file(dir, "model.toml"))["model"]) : nothing
    block = samples[1][2][1][1].block_size
    families = start_site_families(matches_dir(s), genes.gene[in.(genes.kind, Ref(("target", "visible")))]; window=2block, exclude=s.reference["exclude_chroms"])
    r = estimate_levels(samples, genes; own, model, families, min_input=s.levels["min_input"],
                        max_own_fold=s.levels["max_own_fold"], max_family_fold=s.levels["max_family_fold"])
    write_tsv(joinpath(dir, "levels.tsv"), sort(r.genes, [:chrom, :start0]))
    write_tsv(joinpath(dir, "ordinary_levels.tsv"), sort(select(r.ordinary, Not(:kind)), [:chrom, :start0]))
    write_tsv(joinpath(dir, "replicate_check.tsv"), r.checks)

    d = r.genes
    println("  $mark:")
    for kind in ("target", "visible")
        x = d[d.kind.==kind, :]
        isempty(x) || println("    $(nrow(x)) $kind genes: ", join(["$k $(count(==(k), x.report))" for k in ("own level", "family average", "can't tell")], ", "))
    end
    for c in eachrow(r.checks)
        @printf("    %-9s %-6s %4d genes, %4d separate", c.kind, c.estimate, c.n_genes, c.n_separate)
        isnan(c.correlation) ? println() :
            @printf(";  replicates: correlation %.2f, typically %.2fx apart, inside 95%% range %.1f%%, widened %.1f%%\n", c.correlation, c.typical_difference, 100c.inside, 100c.inside_widened)
    end
    length(samples) == 1 && println("    One replicate only: the ranges cover counting noise, not how much replicates differ.")
    pairs = CSV.read(joinpath(s.out, "close_pairs.tsv"), DataFrame; delim='\t', types=Dict(:gene_a => String, :gene_b => String))
    isempty(pairs) && return
    copies = compare_copies(d, pairs, first.(samples))
    write_tsv(joinpath(dir, "pairs.tsv"), copies)
    println("    Close copies that both have an own level: $(nrow(copies)) pairs", isempty(copies) ? "" : ", clearly different in $(count(!isempty, copies.higher))")
end

"""
    run_study(path; steps=STEPS, force=false)

Run a study from its settings file: choose the `genes`, find where their reads match (`matches`), `count` the reads of
every library, `check` how well nearby reads predict a start site (and fit the model), and estimate the `levels`. A step
that was done before with the same settings and input files is skipped, unless `force`. Results are in one folder per mark.
"""
function run_study(path::AbstractString; steps=STEPS, force::Bool=false)
    odd = setdiff(steps, STEPS)
    isempty(odd) || complain("unknown step $(join(odd, ", ")); known are $(join(STEPS, ", "))")
    s = read_study(path)
    runs(name) = name in steps
    gene_file, pair_file = joinpath(s.out, "genes.tsv"), joinpath(s.out, "close_pairs.tsv")
    need(file, name) = ispath(file) || complain("$file is missing; run the step `$name` first")

    if runs("genes")
        basis = Dict{String,Any}("exclude_chroms" => s.reference["exclude_chroms"])
        if haskey(s.genes, "table")
            basis["table"] = stamp(s.genes["table"])
        else
            merge!(basis, Dict(k => s.genes[k] for k in ("select", "ordinary_min_ds", "n_ordinary", "seed")))
            s.genes["select"] == "recent" || merge!(basis, Dict("max_unique" => s.genes["max_unique"], "length" => s.reads["length"], "block" => s.reads["block"],
                                                                "fasta" => stamp(s.reference["fasta"])))
        end
        if haskey(s.genes, "paralogs")
            merge!(basis, Dict(k => s.genes[k] for k in ("ds_columns", "max_ds")), Dict("paralogs" => stamp(s.genes["paralogs"])))
            haskey(s.reference, "annotation") && (basis["annotation"] = stamp(s.reference["annotation"]))
        end
        step(() -> genes_step(s), s, "genes", basis, [gene_file, pair_file]; force)
    end
    # By content: a gene file written again with the same genes changes nothing downstream
    gene_stamp() = (need(gene_file, "genes"); Dict{String,Any}("sha256" => U.file_sha256(gene_file)))

    if runs("matches") && !haskey(s.reference, "matches")
        basis = merge(Dict{String,Any}(k => s.reads[k] for k in ("length", "flank", "block", "max_places")),
                      Dict{String,Any}("genes" => gene_stamp(), "fasta" => stamp(s.reference["fasta"])))
        step(s, "matches", basis, [joinpath(matches_dir(s), "matches.toml")]; force) do
            U.find_matches(U.IndexedFasta(s.reference["fasta"]), gene_loci(read_gene_table(gene_file), 3s.reads["block"]), matches_dir(s); read_lengths=[s.reads["length"]],
                           # One block more than is used: how long a unique run is can't be seen at the very end
                           flank=s.reads["flank"] + s.reads["block"], max_places=s.reads["max_places"], provenance=Dict{String,Any}("command" => "start-sites", "study" => s.path))
        end
    end

    if runs("count")
        for bam in unique(filter(isfile, [f for x in s.samples for f in (x.chip, x.input)]))
            need(joinpath(matches_dir(s), "matches.toml"), "matches")
            basis = merge(Dict{String,Any}(k => s.reads[k] for k in ("length", "shift", "block", "min_run", "min_mapq", "max_fragment")),
                          Dict{String,Any}("bam" => stamp(bam), "matches" => stamp(matches_dir(s)), "exclude_chroms" => s.reference["exclude_chroms"]))
            step(s, "count_" * library_name(bam), basis, [joinpath(counts_dir(s, bam), "block_counts.parquet")]; force) do
                U.count_reads(matches_dir(s), bam, counts_dir(s, bam); L=s.reads["length"], shift=s.reads["shift"], block=s.reads["block"], min_run=s.reads["min_run"],
                              min_mapq=s.reads["min_mapq"], max_fragment=s.reads["max_fragment"], exclude_chroms=s.reference["exclude_chroms"],
                              provenance=Dict{String,Any}("command" => "start-sites", "study" => s.path))
            end
        end
    end

    (runs("check") || runs("levels")) && check_counts(s)
    blas_threads = BLAS.get_num_threads()
    BLAS.set_num_threads(1)                                                 # many small matrices, one per Julia thread
    try
        for mark in marks(s)
            libraries = Dict{String,Any}("$(x.replicate) $(x.group)" => Dict{String,Any}(k => stamp(counts_dir(s, getfield(x, Symbol(k)))) for k in ("chip", "input"))
                                         for x in s.samples if x.mark == mark)
            shared = Dict{String,Any}("genes" => gene_stamp(), "counts" => libraries, "flank" => s.reads["flank"], "min_visible" => s.levels["min_visible"], "select" => s.genes["select"])
            dir = mark_dir(s, mark)
            if runs("check")
                basis = merge(shared, Dict{String,Any}(k => s.levels[k] for k in ("own", "model", "seed")))
                step(() -> check_mark(s, mark), s, "check_" * basename(dir), basis, [joinpath(dir, "model.toml")]; force)
            end
            if runs("levels")
                s.levels["own"] == "nearby" && need(joinpath(dir, "model.toml"), "check")
                basis = merge(shared, Dict{String,Any}(k => s.levels[k] for k in ("own", "min_input", "max_own_fold", "max_family_fold")),
                              Dict{String,Any}("matches" => stamp(matches_dir(s)), "exclude_chroms" => s.reference["exclude_chroms"],
                                               "close_pairs" => (need(pair_file, "genes"); U.file_sha256(pair_file))))
                s.levels["own"] == "nearby" && (basis["model"] = TOML.parsefile(joinpath(dir, "model.toml"))["model"])
                step(() -> levels_mark(s, mark), s, "levels_" * basename(dir), basis, [joinpath(dir, "levels.tsv")]; force)
            end
        end
    finally
        BLAS.set_num_threads(blas_threads)
    end
    println("Results are in ", s.out)
    return s
end

"""Throw unless every library was counted, on the reference and at the read length of the study's matches."""
function check_counts(s::Study)
    m = TOML.parsefile(output_file(matches_dir(s), "matches.toml"))
    s.reads["length"] in m["matches"]["read_lengths"] || complain("the matches are not for reads of $(s.reads["length"]) bp")
    for library in unique(f for x in s.samples for f in (x.chip, x.input))
        dir = counts_dir(s, library)
        isfile(joinpath(dir, "count.toml")) || complain("$library has no counts yet; run the step `count` first")
        c = TOML.parsefile(joinpath(dir, "count.toml"))
        c["matches"]["reference_sha256"] == m["reference"]["sha256"] || complain("$dir was counted on another reference than the matches")
        c["count"]["read_length"] == s.reads["length"] || complain("$dir was counted for reads of $(c["count"]["read_length"]) bp, not $(s.reads["length"])")
        Set(get(c["count"], "exclude_chroms", String[])) == Set(s.reference["exclude_chroms"]) ||
            complain("$dir was counted with other excluded chromosomes than the study's")
    end
end
