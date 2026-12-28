# ---- Several replicates: what can be reported, and how far to trust it ----

const MAX_FOLD = (own=5.0, family=3.0)          # a range must be narrower than this in every replicate to be reported
const N_ALIKE = 50                              # ordinary genes with the most similar Input that a gene is compared with

"""One mark's libraries: `replicate => (ChIP, Input) pairs`, one pair per group (such as a tissue)."""
const Samples = Vector{Pair{String,Vector{Tuple{BlockCounts,BlockCounts}}}}

"""
How much replicates differ beyond their variances, as a variance of one replicate's log level. `log_levels` and
`variances` have one row per gene and one column per replicate.
"""
extra_variance(log_levels::AbstractMatrix, variances::AbstractMatrix) =
    size(log_levels, 1) == 0 ? 0.0 : max(0.0, mean(vec(var(log_levels; dims=2)) .- vec(mean(variances; dims=2))))

"""Differences between all pairs of replicates, over what their variances and `extra` lead us to expect."""
function replicate_gaps(log_levels, variances, extra::Real)
    n = size(log_levels, 2)
    return [(log_levels[g, i] - log_levels[g, j]) / sqrt(variances[g, i] + variances[g, j] + 2extra)
            for g in axes(log_levels, 1) for i in 1:n for j in i+1:n]
end
inside(log_levels, variances, extra) = mean(abs.(replicate_gaps(log_levels, variances, extra)) .<= RANGE_WIDTH)

"""How well replicates agree: `(correlation, typical fold difference)`, averaged over all pairs of replicates."""
function agreement(log_levels::AbstractMatrix)
    n = size(log_levels, 2)
    pairs = [(log_levels[:, i], log_levels[:, j]) for i in 1:n for j in i+1:n]
    return mean(cor(a, b) for (a, b) in pairs), exp(mean(median(abs.(a .- b)) for (a, b) in pairs))
end

"""Each level over the median level of the ordinary genes most like it in Input."""
function against_alike(log_levels, input, ordinary_log_levels, ordinary_input)
    n = min(N_ALIKE, length(ordinary_input))
    return map(log_levels, input) do level, x
        alike = partialsortperm(abs.(log.(ordinary_input) .- log(x)), 1:n)
        exp(level - median(@view ordinary_log_levels[alike]))
    end
end

"""Log level and Input of the ordinary genes in the blocks that `kind` uses, from their unique reads."""
function ordinary_site_levels(pairs, ordinary, kind::Symbol)
    c = pairs[1][1]
    rows = block_rows(c, SITE[kind])
    scaled(l) = vec(sum(l.unique_reads[rows, ordinary]; dims=1)) ./ block_depth(l, ordinary)
    visible = vec(sum(c.unique_positions[rows, ordinary]; dims=1)) ./ 2c.block_size
    chip, input = (sum(scaled.(side)) ./ length(side) ./ visible for side in (first.(pairs), last.(pairs)))
    keep = (visible .> 1.5) .& (input .> 0) .& (chip .> 0)
    return log.(chip[keep] ./ input[keep]), input[keep]
end

"""
    estimate_levels(samples, genes; own, model=nothing, families=Dict(), min_input=0.5, max_own_fold=5, max_family_fold=3)
        -> (; genes, ordinary, checks)

Estimate every gene's level at its start site from one mark's `samples`: `replicate => [(chip, input), ...]`, with one
pair per group. `genes` has the columns `gene` and `kind`, in the order of the counts.

- `own = :nearby` uses unique reads within reach of the start site, with a [`SpreadModel`](@ref). It takes one group.
- `own = :local` uses unique reads in the two blocks around the start site only. Groups count equally. Where Input is
  under `min_input` of the usual, own levels are dropped, because they run high there.

Level 1 comes from the genes of kind `ordinary`. The others are returned as `genes`, the kinds `target` and `visible` with
their own widening. A gene's own level is reported if its range is under `max_own_fold` wide in every replicate; else its family's average
if that is under `max_family_fold`; else "can't tell". The reported level is the mean of the replicates. Its range is
widened by how much replicates differ beyond their own ranges.
"""
function estimate_levels(samples::Samples, genes::DataFrame; own::Symbol, model::Union{Nothing,SpreadModel}=nothing,
                         families::AbstractDict=Dict{String,Int}(), min_input::Real=own == :local ? 0.5 : 0.0,
                         max_own_fold::Real=MAX_FOLD.own, max_family_fold::Real=MAX_FOLD.family)
    own in (:nearby, :local) || throw(ArgumentError("own must be nearby or local"))
    all_pairs = reduce(vcat, last.(samples))
    c = all_pairs[1][1]
    foreach(p -> foreach(l -> check_comparable(c, l), p), all_pairs)
    c.gene_ids == genes.gene || throw(ArgumentError("the genes are not those of the counts"))
    if own == :nearby
        model === nothing && throw(ArgumentError("own = nearby needs a model"))
        check_single_group(samples)
    end
    ordinary = findall(==("ordinary"), genes.kind)
    isempty(ordinary) && throw(ArgumentError("no ordinary genes"))
    rest = .!in.(genes.kind, Ref(("ordinary", "fit")))

    limits = (own=max_own_fold, family=max_family_fold)
    results = map((own=:own, family=:family)) do kind
        nearby = kind == :own && own == :nearby
        per_replicate = [nearby ? nearby_estimates(only(pairs)..., ordinary; model) : site_estimates(pairs, ordinary, kind) for (_, pairs) in samples]
        log_levels, variances = reduce(hcat, first.(per_replicate)), reduce(hcat, last.(per_replicate))
        input = input_level(all_pairs, ordinary, kind)
        fold = vec(maximum(fold_width.(variances); dims=2))
        # NaN compares false, so genes without an estimate are not usable
        usable = (fold .< limits[kind]) .& (kind == :family .|| input .>= min_input)
        (; log_levels, variances, input, fold, usable)
    end

    family = [get(families, g, 0) for g in genes.gene]
    checks = NamedTuple[]
    levels = map((own=:own, family=:family)) do kind
        r = results[kind]
        log_level, sd = fill(NaN, nrow(genes)), fill(NaN, nrow(genes))
        for name in ("ordinary", "target", "visible")
            (kind == :family && name == "ordinary" || !(name in genes.kind)) && continue        # ordinary genes have no family
            rows = findall((genes.kind .== name) .& r.usable)
            # Genes of one family share their family average, so it counts once
            once = kind == :family ? rows[unique(i -> family[rows[i]] == 0 ? -i : family[rows[i]], eachindex(rows))] : rows
            extra = length(samples) > 1 ? extra_variance(r.log_levels[once, :], r.variances[once, :]) : 0.0
            push!(checks, replicate_check(name, String(kind), r.log_levels[once, :], r.variances[once, :], extra, length(rows)))
            n = length(samples)
            log_level[rows] = mean(r.log_levels[rows, :]; dims=2)
            sd[rows] = sqrt.(vec(sum(r.variances[rows, :]; dims=2)) ./ n^2 .+ extra / n)
        end
        (; log_level, level=exp.(log_level), low=exp.(log_level .- RANGE_WIDTH .* sd), high=exp.(log_level .+ RANGE_WIDTH .* sd))
    end

    t = copy(genes)
    t.start_unique = vec(sum(c.unique_positions[block_rows(c, SITE.own), :]; dims=1)) ./ 4c.block_size
    t.family = family
    t.report = ifelse.(results.own.usable, "own level", ifelse.(results.family.usable, "family average", "can't tell"))
    for q in (:level, :low, :high)                                          # the estimate to use: own, else the family's
        t[!, q] = ifelse.(results.own.usable, levels.own[q], levels.family[q])
    end
    t.times_ordinary = fill(NaN, nrow(t))
    for kind in (:family, :own)
        kind == :own && own == :nearby && continue                          # not measured in the same way as ordinary genes' sites
        rows = findall(results[kind].usable .& rest .& (kind == :own .|| .!results.own.usable))
        reference = ordinary_site_levels(all_pairs, ordinary, kind)
        (isempty(rows) || isempty(reference[1])) && continue
        t.times_ordinary[rows] = against_alike(levels[kind].log_level[rows], results[kind].input[rows], reference...)
    end
    for kind in (:own, :family), q in (:level, :low, :high)
        t[!, "$(kind)_$q"] = levels[kind][q]
    end
    t.own_usable, t.family_usable = results.own.usable, results.family.usable
    t.own_fold, t.family_fold = results.own.fold, results.family.fold
    t.own_input = ifelse.(isnan.(results.own.log_levels[:, 1]) .| (t.start_unique .== 0), NaN, results.own.input)
    rows = block_rows(c, SITE.family)
    t.shared_positions = vec(sum(c.shared_positions[rows, :]; dims=1))
    t.mean_places = vec(sum(c.shared_places[rows, :]; dims=1)) ./ t.shared_positions
    t.nearest_unique_kb = nearest_unique_kb(c)
    for (j, (name, _)) in enumerate(samples), kind in (:own, :family)
        r = log_range.(results[kind].log_levels[:, j], results[kind].variances[:, j])
        for q in (:level, :low, :high)
            t[!, "$(name)_$(kind)_$q"] = getfield.(r, q)
        end
    end
    return (; genes=t[rest, :], ordinary=t[t.kind.=="ordinary", Not([:dS, :closest, :family, :times_ordinary])], checks=DataFrame(checks))
end

check_single_group(samples) = all(p -> length(last(p)) == 1, samples) ||
    throw(ArgumentError("own = nearby takes one group per replicate: pooling groups with it has never been tested. " *
                        "Use own = local, or a study per group"))

"""
One row on how replicates agree. `inside` is the share of replicates inside each other's 95% range, going by their own
variances; `inside_widened` the same after widening, with the widening from one half of the genes and tested on the other.
"""
function replicate_check(kind, estimate, log_levels, variances, extra, n_genes)
    n = size(log_levels, 1)
    row = (; kind, estimate, n_genes, n_separate=n, correlation=NaN, typical_difference=NaN, inside=NaN, inside_widened=NaN, extra_sd=sqrt(extra))
    (size(log_levels, 2) < 2 || n < 4) && return row
    halves = (1:2:n, 2:2:n)
    widened = mean(inside(log_levels[test, :], variances[test, :], extra_variance(log_levels[fit, :], variances[fit, :]))
                   for (fit, test) in (halves, reverse(halves)))
    correlation, typical_difference = agreement(log_levels)
    return (; row..., correlation, typical_difference, inside=inside(log_levels, variances, 0), inside_widened=widened)
end

"""
    compare_copies(levels, pairs, replicates) -> DataFrame

Those of the `pairs` (`gene_a`, `gene_b`, `dS`) that both have an own level. `higher` names the copy with the higher level if the ranges don't
touch in any replicate, always in the same direction; it is empty otherwise. An own level describes the visible
sequence around a start site, which can differ between copies, so a difference is a lead, not proof.
"""
function compare_copies(levels::DataFrame, pairs::DataFrame, replicates)
    row = Dict(r.gene => r for r in eachrow(levels) if r.own_usable)
    out = DataFrame([c => T[] for (c, T) in ((:gene_a, String), (:gene_b, String), (:dS, Float64), (:level_a, Float64), (:low_a, Float64), (:high_a, Float64),
                                             (:level_b, Float64), (:low_b, Float64), (:high_b, Float64), (:higher, String))])
    seen = Set{Tuple{String,String}}()
    for p in eachrow(pairs)
        (haskey(row, p.gene_a) && haskey(row, p.gene_b) && !(minmax(p.gene_a, p.gene_b) in seen)) || continue
        push!(seen, minmax(p.gene_a, p.gene_b))
        a, b = row[p.gene_a], row[p.gene_b]
        side(r) = a["$(r)_own_low"] > b["$(r)_own_high"] ? 1 : b["$(r)_own_low"] > a["$(r)_own_high"] ? -1 : 0
        sides = side.(replicates)
        higher = all(==(1), sides) ? p.gene_a : all(==(-1), sides) ? p.gene_b : ""
        push!(out, (; p.gene_a, p.gene_b, p.dS, level_a=a.own_level, low_a=a.own_low, high_a=a.own_high,
                    level_b=b.own_level, low_b=b.own_low, high_b=b.own_high, higher))
    end
    return out
end
