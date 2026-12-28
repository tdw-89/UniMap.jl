# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

UniMap.jl measures empirical paired-end mappability of target loci by simulation: it tiles loci
with error-free read pairs, aligns them genome-wide with bowtie2, and scores how often fragments
covering each base map back to their origin. `README.md` is the user-facing reference (CLI
options, output schemas, scoring definitions). `docs/probability_model.md` gives the formalism
behind the counts. `docs/simulation_findings.md` records measured parameter choices and costs.
`docs/start_sites.md` is the reference for `unimap start-sites`: settings, method and limits. Keep it in step.

## Commands

```sh
julia --project -e 'using Pkg; Pkg.instantiate()'                 # setup (Julia >= 1.12)
julia --project -e 'using Pkg; Pkg.test(julia_args=["-t", "4"])'  # full test suite
julia -t 4 --project test/runtests.jl                             # faster: run tests without Pkg.test
julia -t 8 --project -m UniMap <command> --help                   # CLI (loci|plan|align-batch|run|simulate|align-script|score|matches|count|start-sites|view)
```

- Tests are in `test/runtests.jl`, which includes `test/start_sites.jl`: one top-level `@testset "UniMap"` with nested testsets, and
  there is no filter mechanism. To iterate on a single testset, run the file's setup lines (the
  helpers and `const` genome at the top) plus that block in a REPL with `using UniMap, Test, Random`.
- The `"align + score (synthetic genome)"` end-to-end testset only runs when `bowtie2`,
  `bowtie2-build` and `samtools` are on `PATH`. Otherwise it is skipped with a warning.
- Use `-t N` with N > 1 so the threaded paths get exercised: `plan`/`simulate` thread over regions,
  `align-batch` threads Stage A genome scanning and pipes directly to `bowtie2`, and `score` threads
  over shards, region slabs and Zstd chunk compression.

## Architecture

The pipeline supports both a zero-FASTQ/zero-BAM streaming batch path (`plan → align-batch → score`,
or `run` on a single machine) and the legacy file-based path (`simulate → align-script → score`):

1. **`loci.jl`**: GFF3/GTF/BED → `Locus` records (gene span + strand-aware flanks).
   `merge_regions` merges loci that could share a fragment (gap ≤ max F − 2) into *simulation
   regions*. Downstream code tiles and counts regions, then cuts per-locus outputs back out
   (`locus_rows`).
2. **`tiler.jl`** (`plan` / `simulate`): `plan_simulation` enumerates `tiling.tsv` via `O(1)`
   `non_acgt_prefix` checks, deduplicates `F <= L` channels via `owned_fragment_lengths`, and packs
   balanced batches (`batch_plan.tsv`, `batches.tsv`) without writing FASTQ files. `simulate`
   remains available when gzipped FASTQs are wanted on disk.
3. **`batch.jl`** (`align-batch` / `run`): `align_and_scan_batch` runs 3-stage `MAPQ >= 2`
   pre-filtering (Stage A rolling `ntHash` exact genome-wide concordant tie filter, Stage B
   deduplicated single-end `L`-mer `bowtie2` pre-screen, Stage C streaming interleaved FASTA
   `bowtie2 -f --interleaved - --no-mixed --no-discordant`) and parses SAM stdout live into compact
   `.scan.gz` shards (`UMAPSCN1` binary format). `--no-prefilter` disables Stages A/B to preserve
   random `MAPQ 0-1` tie placements.
4. **`align.jl`** (`align-script`): writes `align.sh` for legacy FASTQ/BAM workflows.
5. **`score.jl`** (`score_simulation`): merges `.scan.gz` shards (broadcasting deduplicated `F <= L`
   channels from `canonical_read_length(Ls, L, F)`) or legacy BAMs/shards (`scan_bam!`), builds
   chunk-aligned `16_384`-position slabs (`write_read_length_tracks!`), and writes Zstd-compressed
   Zarr v2 arrays (`Zarr.ZstdCompressor(level=3)`, lock-free across threads) either to
   `mappability.zarr` or directly into `mappability.zarr.tar` (`TarZarrStore`, `--tar-zarr`).

Separate from that pipeline, **`matches.jl`** (`matches` / `find_matches`) lists where else in the genome
single-end reads of the loci match exactly, and which starts are unique in loci and flanks. It scans the FASTA
with the same `ntHash` tables as Stage A but confirms every hit base by base (ntHash repeats itself every 64
bases, so longer windows do collide), and records places instead of yes/no. Neighbouring starts whose matches
move together are stored as one segment. Its loci starts follow the same rule as `fragment_starts` at step 1.
**`count.jl`** (`count` / `count_reads`) reads those tables back and counts one real library in blocks around each
start site. It is the only code that sees a sample. It identifies a read by the L-base window at its 5' end, and counts
shared reads at all their places together. A read pair is reduced to its read 1. The method for `MatchTables` and `LibraryReads`
counts reads that don't come from a BAM.

**`startsites/`** (`start-sites`, the submodule `UniMap.StartSites`) turns those counts into levels at the start sites of recent
duplicates, of all genes with hard-to-see start sites, or of all genes (`select`), driven by one TOML file. Nothing in it may depend on a species or mark: such choices are settings.
- `study.jl` reads and checks the settings and runs the steps. `step` skips one if `<out>/steps/<name>.toml` holds the same
  basis (settings and input files), so **every setting that affects a step's output must be in its basis**.
- `genes.jl` picks the genes to estimate (`target`, `visible`) and ordinary genes, by dS or by start-site uniqueness. `counts.jl` loads block counts and groups genes that share reads (families).
- `levels.jl` has the estimates for one sample; `predict.jl` fits a `SpreadModel` and tests it by hiding reads and predicting them, through the
  same code as the estimates. `centre` follows from the variances (`centred_model`); don't fit it, it is barely identified.
- `replicates.jl` pools groups, widens ranges by how much replicates differ, and decides what is reported.
- Random draws happen on one thread before any threaded part, so results depend on the seed only.

Invariants that span files:

- `plan`/`simulate`, `align-batch` and `score` must enumerate fragments identically (`fragment_starts`,
  `sim_region`, `non_acgt_prefix`/`fragment_has_n`, orientation order and step).
- Coordinates are 0-based half-open everywhere (`start0`/`end0`) except Julia array indexing.
  Zarr locus `k` occupies positions `offset+1 : offset+(end0-start0)`.
- Tracks store raw **counts** (`n_simulated`, `n_correct`, saturating `UInt16` `n_ectopic`), never
  ratios. Default cutoffs are `"2,10"` (`DEFAULT_CUTOFFS`).
- Pre-filtered `.scan.gz` shards are exact for cutoffs in `2..30` and refuse cutoffs `< 2` or `> 30`.
- `n_simulated`/`n_correct`/`n_ectopic` are `UInt16`, so `2×max F` must fit in `UInt16`.

**Viewer** (`viewer.jl`, a submodule `UniMap.Viewer`): GLMakie is deliberately **not** loaded at
module load. `load_viewer()` in `src/UniMap.jl` `include`s `viewer.jl` on first use and calls it
through `invokelatest`, so the CLI and HPC runs need no display or GLMakie precompile. Keep
viewer-only dependencies out of the top-level `using` list. The viewer reaches the parent module
through `const U = parentmodule(@__MODULE__)`.

**Provenance**: `simulate.toml` and `score.toml` record the UniMap version, git commit, reference
checksum and aligner settings. Keep these updated when adding settings that affect results.
