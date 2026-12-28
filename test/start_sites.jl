# Levels at start sites. Included by runtests.jl, which defines `write_fasta_with_fai` and `revcomp`.
using CSV, DataFrames, Statistics, TOML
using UniMap.StartSites
const S = UniMap.StartSites

"""A library whose genes g1, g2, ... are the columns of `unique_reads`, with no shared reads by default."""
function library(positions, unique_reads; shared_positions=zero(positions), shared_reads=zero(positions))
    half = size(positions, 1) ÷ 2
    return BlockCounts(["g$j" for j in axes(positions, 2)], 1000, -half:half-1, positions, unique_reads,
                       shared_positions, 2 .* shared_positions, shared_reads)
end

"""A Poisson count, by adding up waiting times."""
function poisson_draw(rng, average)
    count, elapsed = -1, 0.0
    while elapsed <= average
        elapsed += randexp(rng)
        count += 1
    end
    return count
end

"""
ChIP and Input counts of `n_genes` genes in 24 blocks, with levels drawn from `model` and 12 and 16 reads per block at
the average level. The second half of the genes has no unique sequence in some blocks around the start site.
"""
function simulated_sample(rng, model, n_genes)
    n_blocks = 24
    positions = fill(Int32(2000), n_blocks, n_genes)
    for gene in n_genes÷2+1:n_genes
        positions[12-rand(rng, 0:3):13+rand(rng, 0:3), gene] .= rand(rng, (0, 200))
    end
    chip, input = zero(positions), zero(positions)
    carry = exp(-1 / model.reach_kb)
    for gene in 1:n_genes
        near, whole = randn(rng), sqrt(model.broad) * randn(rng)
        for block in 1:n_blocks
            # A covariance that fades exponentially is a walk along the blocks
            block > 1 && (near = carry * near + sqrt(1 - carry^2) * randn(rng))
            level = exp(model.centre + sqrt(model.near) * near + whole + sqrt(model.patch) * randn(rng))
            share = positions[block, gene] / 2000
            chip[block, gene] = poisson_draw(rng, 12 * share * level)
            input[block, gene] = poisson_draw(rng, 16 * share)
        end
    end
    return library(positions, chip), library(positions, input)
end

@testset "start sites: levels" begin
    @testset "load_block_counts" begin
        directory = mktempdir()
        write(joinpath(directory, "count.toml"), "[count]\nblock = 500\n")
        # g2 lies near a scaffold end, so its first block is missing; block 2 is
        # out of reach.
        table = DataFrame(;
            locus_id = ["g1", "g1", "g1", "g1", "g1", "g2", "g2", "g2"],
            block = Int32[-2, -1, 0, 1, 2, -1, 0, 1],
            unique_positions = Int32[1, 2, 3, 4, 99, 6, 7, 8],
            unique_reads = Int32[10, 20, 30, 40, 99, 60, 70, 80],
            shared_positions = Int32[0, 0, 5, 5, 99, 0, 1, 0],
            shared_places = Int32[0, 0, 10, 15, 99, 0, 4, 0],
            shared_reads = Int32[0, 0, 7, 8, 99, 0, 9, 0],
        )
        UniMap.write_parquet(joinpath(directory, "block_counts.parquet"), table)
        counts = load_block_counts(directory; reach = 1000)
        @test counts.gene_ids == ["g1", "g2"] &&
              counts.blocks == -2:1 &&
              counts.block_size == 500
        @test counts.unique_positions == [1 0; 2 6; 3 7; 4 8]
        @test counts.unique_reads == [10 0; 20 60; 30 70; 40 80]
        @test counts.shared_places == [0 0; 0 0; 10 4; 15 0]
        @test_throws ArgumentError load_block_counts(directory; reach = 100)
        @test_throws ArgumentError load_block_counts(mktempdir())
        @test isnothing(check_comparable(counts, counts))
        @test_throws ArgumentError check_comparable(
            counts,
            load_block_counts(directory; reach = 500),
        )
    end
    @testset "start_site_families" begin
        directory = mktempdir()
        genes = ["fwd", "rev", "third", "late", "sex"]
        locus(id, chrom, strand, start0, end0) = Locus(id, chrom, start0, end0, strand, start0, end0, id, "", "")
        write_loci(joinpath(directory, "loci.tsv"), [locus("fwd", "c1", '+', 10_000, 20_000), locus("rev", "c2", '-', 30_000, 50_000),
            locus("third", "c3", '+', 5_000, 9_000), locus("late", "c3", '+', 60_000, 70_000), locus("sex", "x", '+', 1_000, 9_000)])
        # `fwd` starts 11,900-12,099 match `rev`, reversed: only the first 100
        # are in its window, and they lie at 48,000-48,099, just inside rev's.
        shared = DataFrame(;
            locus_id = ["fwd", "fwd", "late", "sex", "fwd"],
            L = fill(Int32(50), 5),
            segment_start0 = [11_900, 12_500, 60_100, 1_500, 10_100],
            n_starts = Int32[200, 100, 50, 80, 30],
            chrom = ["c2", "c3", "c3", "c3", "x"],
            start0 = [48_099, 5_000, 8_000, 5_500, 1_200],
            strand = ["-", "+", "+", "+", "+"],
        )
        UniMap.write_parquet(joinpath(directory, "shared_places.parquet"), shared)
        families = start_site_families(directory, genes)
        # fwd-rev, fwd-sex and sex-third overlap at the start sites; `late` only
        # matches the end of `third`.
        @test allequal(families[gene] for gene in ("fwd", "rev", "sex", "third"))
        @test families["late"] != families["fwd"]
        apart = start_site_families(directory, genes[1:4]; exclude = ["x"])
        @test apart["fwd"] == apart["rev"] && length(unique(values(apart))) == 3
        # A reversed 100-start stretch slid across rev's window, 48,000-49,999: it
        # must share a base with it, at either end.
        linked = map([48_000, 47_999, 50_098, 50_099]) do place
            one_stretch = shared[1:1, :]
            one_stretch.start0 .= place
            one_stretch.n_starts .= 100
            UniMap.write_parquet(joinpath(directory, "shared_places.parquet"), one_stretch)
            families = start_site_families(directory, genes)
            return families["fwd"] == families["rev"]
        end
        @test linked == [true, false, true, false]
        @test_throws ArgumentError start_site_families(directory, ["absent"])
        rm(joinpath(directory, "shared_places.parquet"))
        @test length(unique(values(start_site_families(directory, genes)))) == 5
    end
    @testset "peak and average agree with direct computation" begin
        # One visible block with a flat-ish prior: the peak solves
        # reads - expected * exp(level) - (level - centre) / variance = 0.
        model = SpreadModel(;
            near = 0.5,
            reach_kb = 10,
            broad = 0.3,
            patch = 0.2,
            centre = -0.5,
        )
        prior = S.prior_covariance(model, [-0.5, 0.5])
        means, _ = S.block_log_levels(model, prior, [40, 0], [10.0, 0.0], [1])
        @test abs(40 - 10 * exp(means[1]) - (means[1] + 0.5) / 1.0) < 1e-3
        # Far too many reads for the prior must still converge.
        steep, _ = S.block_log_levels(model, prior, [5000, 0], [1.0, 0.0], [1])
        @test 8 < steep[1] < log(5000)
        # Average of two correlated log-normal blocks, against a fine grid.
        covariance = [0.10 0.06; 0.06 0.08]
        lower = [sqrt(0.10) 0; 0.06/sqrt(0.10) sqrt(0.08 - 0.036)]
        grid = -5:0.02:5
        points = [
            (
                (
                    exp(0.2 + lower[1, 1] * u) +
                    exp(0.5 + lower[2, 1] * u + lower[2, 2] * v)
                ) / 2,
                exp(-(u^2 + v^2) / 2),
            ) for u in grid for v in grid
        ]
        sort!(points)
        cumulative = cumsum(last.(points)) ./ sum(last, points)
        quantile_at(p) = first(points[searchsortedfirst(cumulative, p)])
        range = S.log_range(S.average_log_level([0.2, 0.5], covariance)...)
        @test range.level ≈ quantile_at(0.5) rtol = 0.01
        @test range.low ≈ quantile_at(0.025) rtol = 0.03
        @test range.high ≈ quantile_at(0.975) rtol = 0.03
    end
    @testset "family average" begin
        two_copies = family_average(600, 400, 15, 20)
        # A third copy, missing from the reference, adds to both counts.
        three_copies = family_average(900, 600, 15, 20)
        @test two_copies.level ≈ three_copies.level rtol = 0.01
        @test two_copies.level ≈ 2 rtol = 0.01
        @test fold_width(three_copies) <
              fold_width(two_copies) <
              fold_width(family_average(6, 4, 15, 20))
        @test fold_width(family_average(0, 0, 15, 20)) > 20
        # The range holds the truth 95% of the time: sum over all Poisson counts.
        poisson(mean, count) = exp(count * log(mean) - mean - sum(log, 1:count; init = 0.0))
        holds = sum(
            poisson(60, chip) * poisson(30, input) for chip = 0:150 for input = 0:100 if
            (range = family_average(chip, input, 1, 1); range.low <= 2 <= range.high)
        )
        @test 0.94 < holds < 0.965
    end
    @testset "hiding reads" begin
        rng = Xoshiro(1)
        reads = S.BlockReads([1.0, 0.5, 1.0], [1000, 40, 7], [10, 20, 30])
        kept = S.through_gaps(rng, reads, [0.25, 0.0, 1.0])
        @test kept.share == [0.25, 0.0, 1.0] &&
              kept.chip[2:3] == [0, 7] &&
              kept.input[2:3] == [0, 30]
        @test 200 < kept.chip[1] < 300
        only_middle = S.only_blocks(reads, [false, true, false])
        @test only_middle.share == [0, 0.5, 0] && only_middle.chip == [0, 40, 0]
        # Every read at the start site is either seen or hidden, never both.
        positions = Int32[2000 1000; 2000 1000; 2000 1000; 2000 1000]
        same = library(positions, Int32[90 0; 90 0; 110 0; 90 0])
        cases = S.start_site_cases(rng, [(same, same)], [1], [2], 20)
        @test length(cases) == 20
        @test all(case.hidden + sum(case.seen.chip[2:3]) == 200 for case in cases)
        @test all(sum(case.hidden_expected) ≈ 95 for case in cases)
        # A stretch's level leans to the blocks where more reads are expected.
        separate = SpreadModel(;
            near = 1e-6,
            reach_kb = 1.0,
            broad = 1e-6,
            patch = 4.0,
            centre = 0.0,
        )
        seen = S.BlockReads([1.0, 1.0], [4000, 1000], [0, 0])
        uneven = S.HiddenReads(seen, [1000.0, 1000.0], 0, [90.0, 10.0])
        prior = S.prior_covariance(separate, [-0.5, 0.5])
        @test exp(first(S.predicted_level(uneven, separate, prior))) ≈ 3.7 rtol =
            0.01
        # A certain level gives plain Poisson counts; an uncertain one, wider ones.
        certain = S.count_probabilities(0:200, 10, log(2), 0.0)
        uncertain = S.count_probabilities(0:2000, 10, log(2), 0.25)
        @test certain[21] ≈ exp(20 * log(20) - 20 - sum(log, 1:20))
        @test [sum(certain), sum(uncertain)] ≈ [1, 1] atol = 1e-3
        @test sum((0:2000) .* uncertain) ≈ 20 * exp(0.125) rtol = 0.01
    end
    @testset "fitting and testing a model" begin
        # Levels that fade much faster than the gorilla defaults the search
        # starts from. Their average is 1, as level 1 is defined.
        truth = SpreadModel(;
            near = 1.0,
            reach_kb = 4.0,
            broad = 0.1,
            patch = 0.1,
            centre = -0.6,
        )
        samples = [simulated_sample(Xoshiro(seed), truth, 600) for seed = 1:2]
        names = first(first(samples)).gene_ids
        fitting, testing, gapped = names[1:150], names[151:300], names[301:600]
        fit = fit_spread_model(Xoshiro(3), samples, fitting, gapped; repeats = 3)
        centres_kb = S.centres_kb(first(first(samples)))
        cases = S.start_site_cases(Xoshiro(4), samples, 151:300, 301:600, 3)
        held_out(model) = S.prediction_score(model, cases, centres_kb)
        @test fit.n_cases > 300 && fit.score > fit.start_score
        # At short distances only the ratio of `near` to `reach_kb` shows, so
        # the two trade off; it is 0.25 here, and 0.05 where the search starts.
        @test 0.12 < fit.model.near / fit.model.reach_kb < 0.5
        @test fit.model.centre == -(fit.model.near + fit.model.broad + fit.model.patch) / 2
        # On genes it never saw, the fit is about as good as the truth.
        @test held_out(GORILLA_H3K27ME3) < held_out(fit.model) - 0.05
        @test held_out(fit.model) ≈ held_out(truth) atol = 0.03

        named = ["one" => samples[1], "two" => samples[2]]
        # The start site is unique in these, so there is something to hide.
        hide(model; seed = 5) = hide_and_predict(
            Xoshiro(seed),
            named,
            fitting,
            testing;
            model,
            hidden = ["1 kb" => -1:0, "2 kb" => -2:1],
            controls = 1,
        )
        predictions = hide(truth)
        summary = summarize_predictions(predictions)
        @test summary.region == ["1 kb", "1 kb", "2 kb", "2 kb"]
        @test summary.kind == repeat(["target", "ordinary"], 2)
        @test all(summary.n .> 250) && 0.93 < mean(predictions.inside) < 0.975
        @test all(0.85 .< summary.seen_over_predicted .< 1.18)
        # Ordinary genes are seen through the duplicate's gaps: about as many of
        # their reads get hidden, though they have unique sequence throughout.
        region = ["5 kb" => -5:4]
        gappy = hide_and_predict(
            Xoshiro(6),
            named,
            gapped,
            testing;
            model = truth,
            hidden = region,
        )
        expected(kind) = mean(gappy.expected[gappy.kind .== kind])
        @test expected("ordinary") ≈ expected("target") rtol = 0.05
        @test expected("target") < 0.8 * 10 * 12
        # A model that is too sure of itself is found out.
        too_sure = SpreadModel(;
            near = 0.05,
            reach_kb = 50.0,
            broad = 0.9,
            patch = 0.01,
            centre = -0.6,
        )
        @test all(summarize_predictions(hide(too_sure)).inside .< 0.8)
        # Same seed, same answer, whatever the threads did.
        @test hide(truth) == predictions
        narrow =
            summarize_predictions(predictions; max_fold = median(predictions.fold))
        @test sum(narrow.n) <= nrow(predictions) / 2 &&
              all(narrow.fold .< maximum(summary.fold))
        @test_throws ArgumentError fit_spread_model(Xoshiro(1), samples, ["absent"], gapped)
    end

    @testset "own level" begin
        # g1 is the ordinary gene, 15 ChIP and 20 Input reads per block; g2 has three times the ChIP; g3 the same with
        # half the copies; g4 and g5 are g2 seen through gaps, near and far from the start site; g6 is hidden
        full, none = fill(Int32(2000), 100), zeros(Int32, 100)
        near, far = copy(none), copy(none)
        near[53:56] .= 2000
        far[93:96] .= 2000
        positions = hcat(full, full, full, near, far, none)
        reads(per_block) = round.(Int32, positions .* permutedims(per_block) ./ 2000)
        chip, input = library(positions, reads([15, 45, 22.4, 45, 45, 0])), library(positions, reads([20, 20, 10, 20, 20, 0]))
        log_levels, variances = S.nearby_estimates(chip, input, [1]; model=GORILLA_H3K27ME3)
        levels, folds = exp.(log_levels), fold_width.(variances)
        @test 0.8 < levels[1] < 1.1 && all(2.5 .< levels[2:3] .< 3.5)
        @test folds[2] < 2 && issorted(folds[[2, 4, 5, 6]])
        @test folds[6] > 30
        @test levels[6] ≈ exp(-0.4) rtol = 0.05            # nothing visible: the prior, unmoved
        @test S.nearest_unique_kb(chip) == [0.5, 0.5, 0.5, 2.5, 42.5, Inf]
        # From the reads at the start site alone, there is no level without unique sequence there
        log_levels, variances = S.site_estimates([(chip, input)], [1], :own)
        @test exp.(log_levels[1:3]) ≈ [1, 3, 3] rtol = 0.05
        @test all(isnan, log_levels[4:6]) && all(isnan, variances[4:6])
        @test S.input_level([(chip, input)], [1], :own)[1:3] ≈ [1, 1, 0.5] rtol = 0.05
        @test_throws ArgumentError S.gene_columns(chip, ["absent"])
    end

    @testset "groups count equally" begin
        positions = fill(Int32(2000), 4, 2)
        deep = library(positions, Int32[1000 1000; 1000 1000; 1000 1000; 1000 1000])
        shallow = library(positions, Int32[100 500; 100 500; 100 500; 100 500])
        input = library(positions, fill(Int32(400), 4, 2))
        # Level 1 in the deep group and 5 in the shallow one: 3 on average, however many reads each has
        log_levels, _ = S.site_estimates([(deep, input), (shallow, input)], [1], :own)
        @test exp(log_levels[2]) ≈ 3 rtol = 0.01
        # One group with shared reads is the family average
        shared = fill(Int32(2000), 4, 2)
        c = library(positions, deep.unique_reads; shared_positions=shared, shared_reads=fill(Int32(300), 4, 2))
        i = library(positions, input.unique_reads; shared_positions=shared, shared_reads=fill(Int32(200), 4, 2))
        log_levels, variances = S.site_estimates([(c, i)], [1], :family)
        range = family_average(600, 400, 1000, 400)
        @test exp(log_levels[1]) ≈ range.level && fold_width(variances[1]) ≈ fold_width(range)
    end

    @testset "replicates" begin
        # Two replicates that differ by more than their variances say
        rng = Xoshiro(5)
        truth, variances = randn(rng, 4000), fill(0.02, 4000, 2)
        log_levels = truth .+ sqrt(0.02 + 0.05) .* randn(rng, 4000, 2)
        extra = S.extra_variance(log_levels, variances)
        @test extra ≈ 0.05 rtol = 0.1
        @test S.inside(log_levels, variances, 0) < 0.75
        @test S.inside(log_levels, variances, extra) ≈ 0.95 atol = 0.015
        check = S.replicate_check("ordinary", "own", log_levels, variances, extra, 4000)
        @test check.inside_widened ≈ 0.95 atol = 0.015
        three = truth .+ 0.1 .* randn(rng, 4000, 3)
        @test S.extra_variance(three, fill(0.01, 4000, 3)) < 0.001
        @test S.agreement(three)[1] > 0.95 && length(S.replicate_gaps(three, fill(0.01, 4000, 3), 0)) == 3 * 4000
        # A level over the median of those most alike in Input, not of all
        @test S.against_alike([log(4.0)], [2.0], [fill(log(2.0), 60); zeros(60)], [fill(2.0, 60); fill(1.0, 60)]) ≈ [2]
    end

    @testset "what is reported" begin
        # g1 and g2 are ordinary; g3 has only shared reads; g4 too few shared positions; g5 a unique start site with little Input
        positions = fill(Int32(2000), 100, 5)
        positions[:, 3:4] .= 0
        shared_positions = zero(positions)
        shared_positions[51:52, 3] .= 1500
        shared_positions[51:52, 4] .= 200
        reads(per_block) = round.(Int32, positions .* permutedims(per_block) ./ 2000)
        make(n; low=n) = library(positions, reads([n, n, 0, 0, low]); shared_positions, shared_reads=round.(Int32, shared_positions .* n ./ 2000))
        genes = DataFrame(gene=["g$i" for i in 1:5], kind=["ordinary", "ordinary", "target", "target", "target"], chrom="c", start0=0, end0=1, strand="+", dS=0.0, closest="x")
        deep, shallow = (make(200), make(150; low=30)), (make(3), make(3))
        run(samples; kw...) = estimate_levels(samples, genes; own=:nearby, model=GORILLA_H3K27ME3, families=Dict("g3" => 1), kw...).genes
        d = run(["one" => [deep], "two" => [deep]])
        @test d.report == ["family average", "can't tell", "own level"]
        @test d.family_level[1] ≈ 1 rtol = 0.05
        @test isnan(d.family_level[2]) && isnan(d.level[2]) && d.shared_positions == [3000, 400, 0]
        @test d.mean_places[1] == 2 && d.family == [1, 0, 0]
        @test d.level[1] == d.family_level[1] && d.level[3] == d.own_level[3] && d.one_family_level[1] ≈ d.two_family_level[1]
        # One shallow replicate is enough to withhold the family average
        @test run(["one" => [deep], "two" => [shallow]]).report[1] == "can't tell"
        # With reads at the start site only, a gene with too little Input there gets no own level
        near(; kw...) = estimate_levels(["one" => [deep], "two" => [deep]], genes; own=:local, kw...).genes
        @test near().report[3] == "can't tell" && near(min_input=0.1).report[3] == "own level"
        @test near(min_input=0.1).own_input[3] ≈ 0.2 rtol = 0.05
        # Visible genes are estimated in the same way, but apart: how much their replicates differ doesn't widen the targets' ranges
        apart = copy(genes)
        apart.kind[2] = "visible"
        r = estimate_levels(["one" => [deep], "two" => [shallow]], apart; own=:nearby, model=GORILLA_H3K27ME3)
        @test r.genes.gene == ["g2", "g3", "g4", "g5"] && r.genes.kind == ["visible", "target", "target", "target"]
        @test r.genes.start_unique == [1, 0, 0, 1] && Set(r.checks.kind) == Set(["ordinary", "target", "visible"])
        # Mistakes
        @test_throws "needs a model" estimate_levels(["one" => [deep]], genes; own=:nearby)
        @test_throws "one group" run(["one" => [deep, deep]])
        @test_throws ArgumentError estimate_levels(["one" => [deep]], genes[1:4, :]; own=:local)
        @test_throws ArgumentError estimate_levels(["one" => [(deep[1], library(shared_positions, shared_positions))]], genes; own=:local)
    end

    @testset "copies" begin
        level(low, high) = (own_level=sqrt(low * high), own_low=low, own_high=high, a_own_low=low, a_own_high=high, b_own_low=low, b_own_high=high)
        levels = DataFrame([(; gene="x", own_usable=true, level(1, 2)...), (; gene="y", own_usable=true, level(3, 4)...),
                            (; gene="z", own_usable=true, level(1.5, 3.5)...), (; gene="w", own_usable=false, level(9, 10)...)])
        pairs = DataFrame(gene_a=["x", "y", "x", "x"], gene_b=["y", "x", "z", "w"], dS=0.001)
        t = compare_copies(levels, pairs, ["a", "b"])
        @test t.gene_a == ["x", "x"] && t.gene_b == ["y", "z"] && t.higher == ["y", ""]
        levels.b_own_low[2] = 1.5                                           # not clear in one replicate
        @test compare_copies(levels, pairs, ["a", "b"]).higher == ["", ""]
    end
end

"""
A genome with 70 ordinary genes on c1, 16 pairs of exact copies on c2, and a pair split between c2 and x; reads of two
animals, with four times the ChIP around both copies of odd pairs; and everything else a study needs. Returns the settings file.
"""
function write_study(dir)
    rng = Xoshiro(8)
    dna(n) = rand(rng, collect("ACGT"), n)
    slot, len = 5000, 2000                                                  # a gene in the middle of every 5 kb
    c1, c2, x = dna(70slot), dna(33slot), dna(3slot)
    gene_range(i) = (i-1)*slot+1501:(i-1)*slot+1500+len
    for i in 1:16
        c2[gene_range(2i)] = c2[gene_range(2i - 1)]
    end
    x[gene_range(1)] = c2[gene_range(33)]
    genome = ["c1" => String(c1), "c2" => String(c2), "x" => String(x)]
    write_fasta_with_fai(joinpath(dir, "g.fa"), genome)
    strand(i) = isodd(cld(i, 2)) ? '+' : '-'
    open(joinpath(dir, "a.gff3"), "w") do io
        gene(c, i, name) = begin
            place(type, attributes) = println(io, join((c, "t", type, first(gene_range(i)), last(gene_range(i)), ".", strand(i), ".", attributes), '\t'))
            place("gene", "ID=gene-$name;Name=$name;gene_biotype=protein_coding")
            place("mRNA", "ID=rna-$name;Parent=gene-$name")
            place("exon", "ID=e-$name;Parent=rna-$name")
            place("CDS", "ID=cds-P$name;Parent=rna-$name;protein_id=P$name.1")
        end
        foreach(i -> gene("c1", i, "o$i"), 1:70)
        foreach(i -> gene("c2", i, "d$i"), 1:33)
        gene("x", 1, "s1")
        println(io, "c1\tt\tgene\t100\t900\t.\t+\t.\tID=gene-nc;gene_biotype=lncRNA")
        println(io, "c1\tt\texon\t100\t900\t.\t+\t.\tParent=gene-nc")
    end
    open(joinpath(dir, "ds.csv"), "w") do io
        println(io, "gene_a,gene_b,pair_dS,tree_dS")
        foreach(i -> println(io, "Pd$(2i-1).1,Pd$(2i).1,", isodd(i) ? "0.001,0.2" : "NA,0.002"), 1:16)
        println(io, "Pd33.1,Ps1.1,0.0,NA\nPo1.1,Po2.1,0.02,NA\nPo3.1,Po4.1,0.3,NA\nPo5.1,unknown,0.0,NA")
    end
    for animal in ("a", "b"), (kind, per_kb) in ("chip" => 75, "input" => 100)
        lengths = [c => length(s) for (c, s) in genome]
        sam = ["@SQ\tSN:$c\tLN:$n" for (c, n) in lengths]
        for (c, n) in lengths, _ in 1:per_kb*n÷1000
            p = rand(rng, 0:n-31)
            high = kind == "chip" && c == "c2" && isodd(cld(p ÷ slot + 1, 2))
            for _ in 1:(high ? 4 : 1)
                shared = c != "c1" && p % slot in 1500:1500+len-30 && !(c == "x" && p >= slot)
                push!(sam, "r\t$(rand(rng, (0, 16)))\t$c\t$(p + 1)\t$(shared ? 0 : 30)\t30M\t*\t0\t0\t$("A"^30)\t$("I"^30)")
            end
        end
        path = joinpath(dir, "$(animal)_$kind")
        write("$path.sam", join(sam, '\n') * '\n')
        run(pipeline(`samtools view -b -o $path.bam $path.sam`; stderr=devnull))
        rm("$path.sam")
    end
    settings = joinpath(dir, "study.toml")
    write(settings, """
        out = "out"
        [reference]
        fasta = "g.fa"
        annotation = "a.gff3"
        exclude_chroms = ["x"]
        [genes]
        paralogs = "ds.csv"
        ds_columns = ["pair_dS", "tree_dS"]
        [reads]
        length = 30
        shift = 10
        block = 200
        flank = 1400
        [levels]
        own = "local"
        model = {near = 0.8, reach_kb = 16.0, broad = 0.3, patch = 0.08, centre = -0.4}
        """ * join("""
        [[sample]]
        mark = "K27"
        replicate = "$a"
        chip = "$(a)_chip.bam"
        input = "$(a)_input.bam"
        """ for a in ("a", "b")))
    return settings
end

if Sys.which("samtools") !== nothing
@testset "start sites: a study" begin
    dir = mktempdir()
    settings = write_study(dir)
    out(names...) = joinpath(dir, "out", names...)
    quietly(f) = redirect_stdout(f, devnull)
    quietly(() -> run_study(settings))

    genes = read_gene_table(out("genes.tsv"))
    # Protein IDs lead to genes; the first dS column with a value counts; pairs with a gene on x still make a target
    @test genes.gene[genes.kind.=="target"] == sort(["d$i" for i in 1:33])
    @test Set(genes.gene[genes.kind.=="ordinary"]) == Set("o$i" for i in 3:70)
    row(t, g) = only(eachrow(t[t.gene.==g, :]))
    @test row(genes, "d1").dS == 0.001 && row(genes, "d3").dS == 0.002 && row(genes, "d33").closest == "s1"
    @test row(genes, "d3").start0 == 11_500 && row(genes, "d3").end0 == 13_500 && row(genes, "d3").strand == "-"
    @test ismissing(row(genes, "o7").dS)

    t = CSV.read(out("K27", "levels.tsv"), DataFrame; delim='\t')
    @test nrow(t) == 33
    # High pairs have four times the ChIP of the rest, and so do both of their copies
    high(g) = isodd(cld(parse(Int, g[2:end]), 2)) && g != "d33"
    pairs = t[t.gene.!="d33", :]
    @test all(r -> high(r.gene) ? 2.8 < r.family_level < 5.5 : 0.65 < r.family_level < 1.5, eachrow(pairs))
    @test median(pairs.family_level[high.(pairs.gene)]) ≈ 4 rtol = 0.15
    @test all(row(t, "d$(2i-1)").family == row(t, "d$(2i)").family for i in 1:16) && length(unique(t.family)) == 17
    @test all(==(2), pairs.mean_places)
    # Reads that also fit x are left out, so this gene has no family average
    @test ismissing(row(t, "d33").family_level) && row(t, "d33").shared_positions == 0
    # The kb before the start site is unique, so there are own levels as well
    @test all(r -> ismissing(r.own_level) || (high(r.gene) ? 2 < r.own_level < 8 : 0.4 < r.own_level < 2.2), eachrow(pairs))
    checks = CSV.read(out("K27", "replicate_check.tsv"), DataFrame; delim='\t')
    @test checks.n_genes[checks.estimate.=="family"] == [32] && checks.n_separate[checks.estimate.=="family"] == [16]
    @test TOML.parsefile(out("K27", "model.toml"))["model"]["reach_kb"] == 16
    @test CSV.read(out("K27", "nearby_check.tsv"), DataFrame; delim='\t').region isa AbstractVector

    # Running it again does nothing; a changed setting reruns what depends on it, and only that
    made(name) = TOML.parsefile(out("steps", name * ".toml"))["run"]["created"]
    names = ("genes", "matches", "count_a_chip", "count_b_input", "check_K27", "levels_K27")
    before = Dict(n => made(n) for n in names)
    rerun() = Set(n for n in names if made(n) != before[n])
    quietly(() -> run_study(settings))
    @test isempty(rerun())
    text = read(settings, String)
    write(settings, replace(text, "own = \"local\"" => "own = \"local\"\nmax_family_fold = 1.01"))
    quietly(() -> run_study(settings))
    @test rerun() == Set(["levels_K27"])
    @test !("family average" in CSV.read(out("K27", "levels.tsv"), DataFrame; delim='\t').report)
    write(settings, replace(text, "shift = 10" => "shift = 12"))
    quietly(() -> run_study(settings))
    @test rerun() == Set(["count_a_chip", "count_b_input", "check_K27", "levels_K27"])

    # With the unique reads nearby and a fitted model, from the command line; then on finished counts with a gene table
    write(settings, replace(text, "\"local\"" => "\"nearby\"", r"model = .*" => "model = \"fit\"", "\"out\"" => "\"out2\""))
    quietly(() -> @test UniMap.main(["start-sites", settings]) == 0)
    n = CSV.read(joinpath(dir, "out2", "K27", "levels.tsv"), DataFrame; delim='\t')
    @test count(==("own level"), n.report) > 16
    model = TOML.parsefile(joinpath(dir, "out2", "K27", "model.toml"))
    @test Set(keys(model["model"])) == Set(string.(fieldnames(SpreadModel))) && model["about"]["source"] == "fitted"
    reused = joinpath(dir, "reused.toml")
    write(reused, replace(text, "fasta = \"g.fa\"" => "matches = \"out2/matches\"", "\"out\"" => "\"out3\"", "[genes]" => "[genes]\ntable = \"out2/genes.tsv\"",
                          r"\"(\w_\w+)\.bam\"" => s"\"out2/counts/\1\""))
    quietly(() -> run_study(reused; steps=["genes", "levels"]))
    # The same settings as the first run, so the same levels
    write(settings, text)
    quietly(() -> run_study(settings))
    @test read(joinpath(dir, "out3", "K27", "levels.tsv")) == read(out("K27", "levels.tsv"))

    # Picking genes by how unique their start sites are finds copies that no table lists, and "all" adds the rest
    lines = readlines(joinpath(dir, "ds.csv"))
    write(joinpath(dir, "few.csv"), join(lines[[1:1; 10:end]], '\n') * '\n')         # without d1 to d16
    kinds(name) = (t = read_gene_table(joinpath(dir, name, "genes.tsv")); Dict(k => Set(t.gene[t.kind.==k]) for k in unique(t.kind)))
    hidden = Set("d$i" for i in 1:33)
    for (select, name) in (("recent", "few"), ("hidden", "out4"), ("all", "out5"))
        write(reused, replace(text, "ds.csv" => "few.csv", "\"out\"" => "\"$name\"", "[genes]" => "[genes]\nselect = \"$select\"\nn_ordinary = 60"))
        quietly(() -> run_study(reused; steps=select == "recent" ? ["genes"] : ["genes", "matches", "count", "levels"]))
    end
    @test kinds("few")["target"] == Set("d$i" for i in 17:33)
    @test kinds("out4")["target"] == hidden == kinds("out5")["target"]
    @test kinds("out4")["ordinary"] == kinds("out5")["ordinary"] && length(kinds("out4")["ordinary"]) == 60
    @test kinds("out5")["visible"] == setdiff(Set("o$i" for i in 1:70), kinds("out5")["ordinary"]) && !haskey(kinds("out4"), "visible")
    everything = CSV.read(joinpath(dir, "out5", "K27", "levels.tsv"), DataFrame; delim='\t')
    @test nrow(everything) == 43 && all(everything.start_unique[everything.kind.=="visible"] .== 1)
    @test all(0.4 .< everything.start_unique[everything.kind.=="target"] .< 0.6)
    # What is counted for a gene doesn't depend on the other genes in the study
    counted(name) = (c = load_block_counts(joinpath(dir, name, "counts", "a_chip"); reach=1400, genes=["d1", "d2", "d33"]); [getfield(c, f) for f in S.COUNT_COLUMNS])
    @test counted("out") == counted("out4") == counted("out5")

    # Mistakes are caught before anything runs
    @test_throws "unknown step" run_study(settings; steps=["count", "level"])
    missteps = joinpath(dir, "fresh.toml")
    write(missteps, replace(text, "\"out\"" => "\"fresh\""))
    @test_throws "step `genes`" quietly(() -> run_study(missteps; steps=["matches"]))
    for (change, message) in ["shift = 10" => "shfit = 10" => "unknown setting shfit in [reads]", "own = \"local\"" => "" => "needs `own`",
                              r"model = .*" => "model = \"gorilla\"" => "`model` in [levels]", "g.fa" => "gone.fa" => "fasta not found",
                              "length = 30\n" => "" => "needs `length`", "a_chip.bam" => "c_chip.bam" => "file not found", "replicate = \"b\"" => "replicate = \"a\"" => "repeats",
                              "paralogs = \"ds.csv\"" => "" => "[genes] needs", "[genes]" => "[genes]\nselect = \"some\"" => "`select` in [genes]",
                              "[genes]" => "[genes]\nselect = \"all\"\ntable = \"ds.csv\"" => "both a `table` and `select`", "replicate = \"b\"" => "replicate = \"b\"\ngroup = \"liver\"" => "same groups",
                              r"model = .*" => "model = {near = 1.0}" => "`model` in [levels]"] .|> (p -> (p.first => p.second.first, p.second.second))
        write(missteps, replace(text, change))
        @test_throws message read_study(missteps)
    end
    grouped = replace(text, "mark = \"K27\"\n" => "mark = \"K27\"\ngroup = \"liver\"\n") * split(text, "centre = -0.4}\n")[2]
    write(missteps, grouped)
    @test length(read_study(missteps).samples) == 4
    write(missteps, replace(grouped, "\"local\"" => "\"nearby\""))
    @test_throws "takes one group" read_study(missteps)
end
end
