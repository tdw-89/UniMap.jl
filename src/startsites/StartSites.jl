"""
Levels of a ChIP mark at the start sites of genes with near-identical copies, for any species and mark.

Most reads from a recent duplicate fit several copies. This module reports, per gene, its own level (from reads
that fit nowhere else), the average level of its family (from the shared reads), or "can't tell".
[`run_study`](@ref) runs everything from one settings file; see `docs/start_sites.md`.
"""
module StartSites

using CSV, DataFrames, Dates, LinearAlgebra, Printf, Random, Statistics, TOML

const U = parentmodule(@__MODULE__)

export BlockCounts, load_block_counts, check_comparable, start_site_families,
       pick_genes, read_gene_table,
       SpreadModel, GORILLA_H3K27ME3, LevelRange, fold_width, family_average,
       fit_spread_model, hide_and_predict, summarize_predictions,
       estimate_levels, compare_copies, read_study, run_study

include("counts.jl")
include("genes.jl")
include("levels.jl")
include("predict.jl")
include("replicates.jl")
include("study.jl")

end
