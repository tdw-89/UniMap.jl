# ---- One sample's levels ----
#
# Everything is relative to Input and to the ordinary genes: level 1 is their average, start sites and surroundings.
# Estimates are a log level and its variance; ranges are 95%.

"""
How alike the log level of two spots near a start site is: a variance of `near` that fades as
`exp(-distance / reach_kb)`, plus `broad` shared by the whole surroundings, plus `patch` private to each block.
`centre` is the typical log level, relative to an ordinary spot in the genome.
"""
Base.@kwdef struct SpreadModel
    near::Float64
    reach_kb::Float64
    broad::Float64
    patch::Float64
    centre::Float64
end

"""
Fitted to H3K27me3 around ordinary gorilla genes, 1 kb blocks. Only a starting point for other data: another mark, or
a species with other domain sizes, needs its own fit.
"""
const GORILLA_H3K27ME3 = SpreadModel(; near=0.8, reach_kb=16.0, broad=0.3, patch=0.08, centre=-0.4)

"""A level relative to an ordinary spot in the genome, with its 95% range."""
const LevelRange = @NamedTuple{level::Float64, low::Float64, high::Float64}

const RANGE_WIDTH = 1.96                # half-width of a 95% range, in standard deviations
const INPUT_PRIOR_READS = 20            # Input reads the copy-number estimate starts from, at the ordinary level
const MIN_EXPECTED_READS = 0.02         # fewer reads expected than this: the block is treated as not visible
const MIN_SITE_SHARE = 0.15             # share of a start site's positions needed for an estimate from those alone
const SITE = (own=(-1, 0), family=(0, 1))      # blocks: one either side of the start site; first two of the gene

function log_range(log_level::Real, variance::Real)::LevelRange
    margin = RANGE_WIDTH * sqrt(variance)
    return (level=exp(log_level), low=exp(log_level - margin), high=exp(log_level + margin))
end

"""How many times higher the top of a range is than its bottom."""
fold_width(r::LevelRange) = r.high / r.low
fold_width(variance::Real) = exp(2RANGE_WIDTH * sqrt(variance))

"""Columns of the given genes; throws when there are none."""
function gene_columns(c::BlockCounts, gene_ids)
    columns = findall(in(Set{String}(gene_ids)), c.gene_ids)
    isempty(columns) && throw(ArgumentError("none of the given genes is in the counts"))
    return columns
end

"""Mean number of unique reads per fully visible block over the `ordinary` columns. That is what level 1 looks like."""
function block_depth(c::BlockCounts, ordinary::AbstractVector{<:Integer})
    n_positions = sum(Int, @view c.unique_positions[:, ordinary])
    n_reads = sum(Int, @view c.unique_reads[:, ordinary])
    n_reads > 0 || throw(ArgumentError("the ordinary genes have no unique reads"))
    return n_reads / (n_positions / 2c.block_size)
end

sample_depths(chip::BlockCounts, input::BlockCounts, ordinary) = (chip=block_depth(chip, ordinary), input=block_depth(input, ordinary))

# ---- From the reads at the start site alone ----

"""
    family_average(chip_reads, input_reads, chip_depth, input_depth) -> LevelRange

Average level of all copies, from reads shared between them in a ChIP and an Input library, and the reads each has in
a fully visible block at level 1. How many copies there are cancels out. The range covers counting noise only.
"""
function family_average(chip_reads::Real, input_reads::Real, chip_depth::Real, input_depth::Real)::LevelRange
    ratio = (chip_reads + 0.5) / (input_reads + 0.5) * input_depth / chip_depth
    return log_range(log(ratio), 1 / (chip_reads + 0.5) + 1 / (input_reads + 0.5))
end

"""
Reads at every gene's start site, summed over libraries that each count equally however deep they are: the sum in
blocks at level 1, and its counting variance relative to the sum squared. Half a read is added in all, so no gene has zero.
"""
function scaled_reads(libraries::AbstractVector{BlockCounts}, ordinary, kind::Symbol)
    rows = block_rows(first(libraries), SITE[kind])
    reads(c) = kind == :own ? c.unique_reads : c.shared_reads
    counts = [vec(sum(reads(c)[rows, :]; dims=1)) .+ 0.5 / length(libraries) for c in libraries]
    depths = [block_depth(c, ordinary) for c in libraries]
    total = sum(counts ./ depths)
    return total ./ length(libraries), sum(counts ./ depths .^ 2) ./ total .^ 2
end

"""
    site_estimates(pairs, ordinary, kind) -> (log_levels, variances)

Every gene's log level from the reads at its start site alone, over one or more (ChIP, Input) pairs that count equally:
unique reads for `kind = :own`, shared reads for `:family`. `NaN` where too little of the start site can be used.
With one pair and shared reads this is [`family_average`](@ref).
"""
function site_estimates(pairs, ordinary, kind::Symbol)
    (chip, chip_variance), (input, input_variance) = (scaled_reads(c, ordinary, kind) for c in (first.(pairs), last.(pairs)))
    c = pairs[1][1]
    positions = kind == :own ? c.unique_positions : c.shared_positions
    seen = vec(sum(positions[block_rows(c, SITE[kind]), :]; dims=1)) .>= MIN_SITE_SHARE * 4c.block_size
    return ifelse.(seen, log.(chip ./ input), NaN), ifelse.(seen, chip_variance .+ input_variance, NaN)
end

"""Input per place at every gene's start site, 1 = the usual depth. Low means reads go missing there, or never were there."""
function input_level(pairs, ordinary, kind::Symbol)
    c = pairs[1][2]
    places = kind == :own ? c.unique_positions : c.shared_places
    reads, _ = scaled_reads(last.(pairs), ordinary, kind)
    return reads .* 2c.block_size ./ max.(1, vec(sum(places[block_rows(c, SITE[kind]), :]; dims=1)))
end

# ---- From unique reads nearby, with a `SpreadModel` ----

"""The covariance of the log levels of blocks centred at `centres_kb`."""
prior_covariance(m::SpreadModel, centres_kb::AbstractVector{<:Real}) =
    [m.near * exp(-abs(a - b) / m.reach_kb) + m.broad + (i == j) * m.patch
     for (i, a) in enumerate(centres_kb), (j, b) in enumerate(centres_kb)]

add_diagonal(m::AbstractMatrix, v::AbstractVector) = (r = copy(m); foreach(i -> r[i, i] += v[i], eachindex(v)); r)

"""
Given the `reads` seen and the number `expected` at level 1 in some blocks, their most likely log levels under Poisson
counting and a Gaussian prior with mean `centre` and inverse covariance `precision`. Newton's method, halving a step
that overshoots.
"""
function peak_log_levels(reads, expected, precision, centre::Real)
    objective(f) = sum(reads .* f .- expected .* exp.(f)) - sum((f .- centre) .* (precision * (f .- centre))) / 2
    levels = fill(Float64(centre), length(reads))
    score = objective(levels)
    for _ in 1:100
        rates = expected .* exp.(levels)
        step = add_diagonal(precision, rates) \ (reads .- rates .- precision * (levels .- centre))
        while !(objective(levels .+ step) >= score) && maximum(abs, step) > 1e-9
            step ./= 2
        end
        gain = objective(levels .+ step) - score
        gain >= 0 || break
        levels .+= step
        score += gain
        gain < 1e-8 && break
    end
    return levels
end

"""
Mean and covariance of the log level of the blocks `wanted`, given the `reads` seen and the number `expected` at level
1 in every block (a Gaussian approximation around the peak).
"""
function block_log_levels(model::SpreadModel, prior::AbstractMatrix, reads, expected, wanted)
    visible = findall(>(MIN_EXPECTED_READS), expected)
    isempty(visible) && return fill(model.centre, length(wanted)), prior[wanted, wanted]
    precision = inv(prior[visible, visible])
    levels = peak_log_levels(reads[visible], expected[visible], precision, model.centre)
    spread = inv(add_diagonal(precision, expected[visible] .* exp.(levels)))
    weights = prior[wanted, visible] * precision
    covariance = prior[wanted, wanted] .- weights * prior[visible, wanted] .+ weights * spread * permutedims(weights)
    return model.centre .+ weights * (levels .- model.centre), covariance
end

"""
Log of the average level of some blocks, weighted by `weights`, and its variance. An average of correlated log-normal
values is treated as log-normal with the same mean and variance.
"""
function average_log_level(means, covariance, weights=ones(length(means)))
    block_means = [weights[i] * exp(means[i] + covariance[i, i] / 2) for i in eachindex(means)]
    second_moment = sum(block_means .* permutedims(block_means) .* exp.(covariance))
    variance = log(second_moment / sum(block_means)^2)
    return log(sum(block_means) / sum(weights)) - variance / 2, variance
end

"""One gene's visible share of every block, and its unique reads there."""
struct BlockReads
    share::Vector{Float64}
    chip::Vector{Int}
    input::Vector{Int}
end

BlockReads(chip::BlockCounts, input::BlockCounts, gene::Integer) =
    BlockReads(view(chip.unique_positions, :, gene) ./ 2chip.block_size, view(chip.unique_reads, :, gene), view(input.unique_reads, :, gene))

"""ChIP reads expected in every block at level 1. Input over the same sequence corrects for copy number."""
function expected_reads(r::BlockReads, depths)
    input_ratio = (sum(r.input) + INPUT_PRIOR_READS) / (depths.input * sum(r.share) + INPUT_PRIOR_READS)
    return r.share .* depths.chip .* input_ratio
end

centres_kb(c::BlockCounts) = (c.blocks .+ 0.5) .* c.block_size ./ 1000

"""
    nearby_estimates(chip, input, ordinary; model) -> (log_levels, variances)

Every gene's log level over the two blocks that meet at its start site, from all its unique reads nearby. Every gene
gets one, however uncertain: with nothing visible it is the prior, with a very wide range.
"""
function nearby_estimates(chip::BlockCounts, input::BlockCounts, ordinary; model::SpreadModel)
    depths = sample_depths(chip, input, ordinary)
    prior = prior_covariance(model, centres_kb(chip))
    site = block_rows(chip, SITE.own)
    log_levels, variances = zeros(length(chip)), zeros(length(chip))
    Threads.@threads for g in eachindex(log_levels)
        r = BlockReads(chip, input, g)
        log_levels[g], variances[g] = average_log_level(block_log_levels(model, prior, r.chip, expected_reads(r, depths), site)...)
    end
    return log_levels, variances
end

"""Distance in kb from each start site to the centre of the nearest block that is at least a quarter unique; `Inf` if none."""
nearest_unique_kb(c::BlockCounts) =
    [minimum((abs(x) for (x, n) in zip(centres_kb(c), positions) if n >= c.block_size / 2); init=Inf) for positions in eachcol(c.unique_positions)]
