# ---- Hiding unique reads and predicting them, to fit a `SpreadModel` and to test it ----

const MIN_HIDDEN_READS = 5              # fewest reads expected at level 1 for a hidden stretch to be worth predicting
const NORMAL_GRID = -5:0.1:5            # for averaging over a level's uncertainty
const NORMAL_WEIGHTS = exp.(-abs2.(NORMAL_GRID) ./ 2) ./ sum(exp.(-abs2.(NORMAL_GRID) ./ 2))

"""
A prediction to make: from the reads `seen`, how many ChIP reads were `hidden`, given that `hidden_expected` of them
were expected in each block at level 1.
"""
struct HiddenReads
    seen::BlockReads
    seen_expected::Vector{Float64}
    hidden::Int
    hidden_expected::Vector{Float64}
end

HiddenReads(seen::BlockReads, hidden::BlockReads, hidden_expected, depths) =
    HiddenReads(seen, expected_reads(seen, depths), sum(hidden.chip), hidden_expected)

"""Keep each of `n` reads with probability `share`."""
thin(rng, n::Integer, share::Real) = sum(_ -> rand(rng) < share, 1:n; init=0)

"""One gene's reads as they would look through the gaps of another gene, whose visible `share` is given."""
through_gaps(rng, r::BlockReads, share::AbstractVector{<:Real}) =
    BlockReads(r.share .* share, thin.(Ref(rng), r.chip, share), thin.(Ref(rng), r.input, share))

only_blocks(r::BlockReads, keep::AbstractVector{Bool}) = BlockReads(r.share .* keep, r.chip .* keep, r.input .* keep)

"""Log of the hidden stretch's level, and its variance."""
function predicted_level(case::HiddenReads, model::SpreadModel, prior::AbstractMatrix)
    rows = findall(>(0), case.hidden_expected)
    means, covariance = block_log_levels(model, prior, case.seen.chip, case.seen_expected, rows)
    return average_log_level(means, covariance, case.hidden_expected[rows])
end

"""Probability of each read count in `counts`, given the reads `expected` at level 1: Poisson, averaged over the level."""
function count_probabilities(counts, expected::Real, log_level::Real, variance::Real)
    log_rates = log(expected) .+ log_level .+ sqrt(variance) .* NORMAL_GRID
    return map(counts) do n
        log_factorial = sum(log, 1:n; init=0.0)
        sum(w * exp(n * r - exp(r) - log_factorial) for (w, r) in zip(NORMAL_WEIGHTS, log_rates))
    end
end

"""Mean log probability of what was hidden."""
function prediction_score(model::SpreadModel, cases, centres)
    prior = prior_covariance(model, centres)
    scores = zeros(length(cases))
    Threads.@threads for i in eachindex(cases)
        c = cases[i]
        scores[i] = log(only(count_probabilities(c.hidden, sum(c.hidden_expected), predicted_level(c, model, prior)...)) + 1e-300)
    end
    return mean(scores)
end

"""
Look at every ordinary gene whose start site is visible through the gaps of `repeats` random genes in `gapped`.
Returns the start-site reads hidden each time, leaving out those too few to predict.
"""
function start_site_cases(rng, samples, ordinary, gapped, repeats::Integer)
    cases = HiddenReads[]
    for (chip, input) in samples
        depths = sample_depths(chip, input, ordinary)
        site = in.(chip.blocks, Ref(SITE.own))
        for gene in ordinary, _ in 1:repeats
            whole = BlockReads(chip, input, gene)
            minimum(whole.share[site]) > 0.8 || continue
            seen = through_gaps(rng, whole, BlockReads(chip, input, rand(rng, gapped)).share)
            hidden_share = (whole.share .- seen.share) .* site
            hidden_expected = expected_reads(whole, depths) ./ max.(whole.share, eps()) .* hidden_share
            sum(hidden_expected) > MIN_HIDDEN_READS || continue
            hidden = BlockReads(hidden_share, (whole.chip .- seen.chip) .* site, (whole.input .- seen.input) .* site)
            push!(cases, HiddenReads(seen, hidden, hidden_expected, depths))
        end
    end
    return cases
end

"""
The model with these variances and reach whose average level is 1. Level 1 is defined as the average over ordinary
genes, which fixes `centre`; left free, it drifts, since the hidden reads hardly depend on it.
"""
centred_model(near, reach_kb, broad, patch) = SpreadModel(; near, reach_kb, broad, patch, centre=-(near + broad + patch) / 2)

"""Change one parameter at a time, by ever smaller steps, for as long as the `score` improves."""
function search_model(score, start::SpreadModel)
    to_model(point) = centred_model(exp.(point)...)
    point = log.([start.near, start.reach_kb, start.broad, start.patch])
    best, step = score(to_model(point)), log(1.6)
    while step > log(1.05)
        improved = false
        for parameter in eachindex(point), change in (step, -step)
            trial = copy(point)
            trial[parameter] += change
            trial_score = score(to_model(trial))
            trial_score > best + 1e-4 || continue
            point, best, improved = trial, trial_score, true
        end
        improved || (step /= 2)
    end
    return to_model(point), best
end

"""
    fit_spread_model(rng, samples, ordinary_genes, gapped_genes; start=GORILLA_H3K27ME3, repeats=6)

Given `samples`, each a `(chip, input)` pair, find the [`SpreadModel`](@ref) that best predicts hidden start-site
reads: each ordinary gene is looked at through the gaps of random genes in `gapped_genes`. Returns
`(model, score, start_score, n_cases)`; scores are mean log probabilities. Keep some ordinary genes out, to test with
[`hide_and_predict`](@ref).
"""
function fit_spread_model(rng, samples, ordinary_genes, gapped_genes; start::SpreadModel=GORILLA_H3K27ME3, repeats::Integer=6)
    foreach(s -> check_comparable(s...), samples)
    chip = first(first(samples))
    ordinary = gene_columns(chip, ordinary_genes)
    # A gene with hardly any unique sequence nearby hides everything: no lesson
    gapped = filter(g -> sum(@view chip.unique_positions[:, g]) > 2chip.block_size, gene_columns(chip, gapped_genes))
    isempty(gapped) && throw(ArgumentError("no gapped gene has any unique sequence"))
    cases = start_site_cases(rng, samples, ordinary, gapped, repeats)
    isempty(cases) && throw(ArgumentError("too few reads to predict any start site"))
    length(cases) < 200 && @warn "Only $(length(cases)) start sites to fit on; the model will be rough"
    centres = centres_kb(chip)
    score(model) = prediction_score(model, cases, centres)
    model, best = search_model(score, start)
    return (; model, score=best, start_score=score(start), n_cases=length(cases))
end

"""Hide the blocks where `hide` is true. Returns `nothing` when too few reads are expected there."""
function hide_blocks(r::BlockReads, hide::AbstractVector{Bool}, depths)
    hidden = only_blocks(r, hide)
    hidden_expected = expected_reads(hidden, depths)
    sum(hidden_expected) >= MIN_HIDDEN_READS || return nothing
    return HiddenReads(only_blocks(r, .!hide), hidden, hidden_expected, depths)
end

"""
    hide_and_predict(rng, samples, duplicates, ordinary_genes; model, hidden=["2 kb" => -2:1, "5 kb" => -5:4], controls=3)

Given `sample name => (chip, input)` pairs, hide the unique reads of each duplicate in the `hidden` blocks and predict
them from the rest. Each test is repeated on `controls` random ordinary genes seen through the same gaps. Returns one
row per prediction, for [`summarize_predictions`](@ref). Use ordinary genes the model was not fitted on.
"""
function hide_and_predict(rng, samples, duplicates, ordinary_genes; model::SpreadModel,
                          hidden=["2 kb" => -2:1, "5 kb" => -5:4], controls::Integer=3)
    keys, cases = NamedTuple[], HiddenReads[]
    for (name, (chip, input)) in samples
        check_comparable(chip, input)
        ordinary = gene_columns(chip, ordinary_genes)
        depths = sample_depths(chip, input, ordinary)
        for (region, blocks) in hidden, gene in gene_columns(chip, duplicates)
            hide = in.(chip.blocks, Ref(blocks))
            r = BlockReads(chip, input, gene)
            case = hide_blocks(r, hide, depths)
            case === nothing && continue
            key = (sample=String(name), gene=chip.gene_ids[gene], region=String(region))
            push!(keys, (; key..., kind="duplicate"))
            push!(cases, case)
            for _ in 1:controls
                case = hide_blocks(through_gaps(rng, BlockReads(chip, input, rand(rng, ordinary)), r.share), hide, depths)
                case === nothing && continue
                push!(keys, (; key..., kind="ordinary"))
                push!(cases, case)
            end
        end
    end
    isempty(cases) && throw(ArgumentError("too few reads to hide any start site"))
    return hcat(DataFrame(keys), predict_cases(cases, model, centres_kb(first(last(first(samples))))))
end

"""Compare each prediction with what was hidden."""
function predict_cases(cases::Vector{HiddenReads}, model::SpreadModel, centres)
    prior = prior_covariance(model, centres)
    rows = Vector{@NamedTuple{expected::Float64, seen::Int, level::Float64, fold::Float64, inside::Bool}}(undef, length(cases))
    Threads.@threads for i in eachindex(cases)
        c = cases[i]
        expected = sum(c.hidden_expected)
        log_level, variance = predicted_level(c, model, prior)
        p = count_probabilities(0:c.hidden, expected, log_level, variance)
        rows[i] = (; expected, seen=c.hidden, level=exp(log_level), fold=fold_width(variance),
                   inside=sum(p) > 0.025 && 1 - (sum(p) - last(p)) > 0.025)
    end
    return DataFrame(rows)
end

"""
    summarize_predictions(predictions; max_fold=Inf) -> DataFrame

Summarize the predictions whose range is under `max_fold` wide, per region and kind of gene. `inside` should be near
0.95, and `duplicate` rows should look like `ordinary` ones. `typical_error` is a fold difference, and `same_guess` what
it would be if every gene got the same prediction: nearby sequence only helps if the first is clearly smaller.
`seen_over_predicted` shows a lean.
"""
function summarize_predictions(predictions::DataFrame; max_fold::Real=Inf)
    kept = predictions[predictions.fold.<max_fold, :]
    return combine(groupby(kept, [:region, :kind]; sort=false)) do g
        seen = log2.((g.seen .+ 0.25) ./ (g.expected .+ 0.25))
        errors = seen .- log2.(g.level)
        (n=nrow(g), inside=mean(g.inside), typical_error=2^median(abs.(errors)), same_guess=2^median(abs.(seen .- median(seen))),
         seen_over_predicted=2^median(errors), fold=median(g.fold))
    end
end
