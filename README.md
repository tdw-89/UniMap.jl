# UniMap.jl

Empirical **paired-end mappability** for target loci, measured by simulation.

UniMap tiles each locus with error-free paired-end fragments over a grid of read
lengths (L) and fragment lengths (F). It aligns them to the **whole genome** with your
production aligner settings, then scores each position by how often the fragments
covering it map back to where they came from. It was built for comparing paralogs and
CNVs, where you need to know which segments of each copy can be measured on their own.

Unlike k-mer tools such as Umap and GenMap, UniMap models your actual aligner, MAPQ
filtering, read length and fragment-length distribution.

## Requirements

- Julia ≥ 1.12
- `bowtie2` and `samtools` on `PATH` (only needed by the alignment step)
- A reference FASTA with a samtools index (`samtools faidx ref.fa`), and a bowtie2
  index built **from that same FASTA**
- An annotation (GFF3 or GTF, optionally gzipped) or a BED file of loci

## Installation

```sh
git clone <repo> UniMap.jl && cd UniMap.jl
julia --project -e 'using Pkg; Pkg.instantiate()'
```

Run commands with:

```sh
julia -t 8 --project=/path/to/UniMap.jl -m UniMap <command> [options]
```

Or install a `unimap` executable to `~/.julia/bin` with `pkg> app develop .` from the
repo root (Julia ≥ 1.12). Then set `JULIA_NUM_THREADS` to control threading. The
examples below use `unimap` as shorthand.

## Quick start

```sh
# 1. Target loci: gene span + 1500 bp flanks (IDs can be gene IDs/names, transcript or protein IDs)
unimap loci -f ref.fa -a annotation.gff -g genes.txt -o loci.tsv

# 2. One-shot streaming run (3-stage MAPQ>=2 pre-filter + channel dedup + in-memory bowtie2 -> Zarr/Parquet)
unimap run -f ref.fa -l loci.tsv -x ref_bt2_index -o sim/ \
    -L 60,150 -F 50,70,100,120,150,170,200,250,300,350,400,450,500 \
    --step 10 --orientation plus -t 8

# Or in sharded batch steps (used by the Nextflow pipeline, zero intermediate FASTQs or BAMs):
unimap plan -f ref.fa -l loci.tsv -o sim/ -L 60,150 -F 50,70,100,150,200,300,500 --step 10 --n-batches 4
for L in 60 150; do
    for b in 001 002 003 004; do
        unimap align-batch -s sim/ -L $L -b $b -x ref_bt2_index -t 8
    done
done
unimap score -s sim/

# Explore interactively (opens a GLMakie window)
unimap view sim/
```

*(The standalone FASTQ/BAM commands `unimap simulate` and `unimap align-script` also remain available when raw simulated FASTQ or BAM files are desired.)*

Results are written to `sim/scores/`: per-base tracks in a Zarr store and summary tables
in Parquet. Every command takes `--help`.

## How it works

### Fragments and reads

A fragment of length F starting at position `s` gives two mates of length `m = min(L, F)`:

| orientation | R1 | R2 |
|---|---|---|
| `+` | first `m` bases (forward strand) | reverse complement of the last `m` bases |
| `-` | reverse complement of the last `m` bases | first `m` bases |

- **Orientation**: `--orientation both` simulates both `+` and `-` at every start
  position. `plus` or `minus` simulates only one, which halves the read count. The two
  orientations are the same two sequences with the mates swapped. On the zebrafish test
  loci, one-orientation tracks matched each other to a mean per-base difference of
  ≤ 0.0005 at MAPQ ≥ 2.
- When F < L, both mates are trimmed to F, which mirrors adapter trimming.
- All bases get a uniform quality (`I` by default, i.e. Q40).
- Fragments with a non-ACGT base in either mate are skipped and excluded from the
  denominator.
- Each read name records where the fragment came from:
  `regionID|chrom|fragStart0|F|orient`, with 0-based coordinates.

### Grid

Read lengths (`-L`) and fragment lengths (`-F`) are both explicit lists with no defaults.

- **Read lengths**: the lengths your runs round down to, usually their 10th–25th
  percentile read length after quality trimming. Take them from lengths *before* adapter
  trimming: the simulation already shortens the reads of fragments shorter than L to F,
  so adapter-trimmed lengths would count that trimming twice. Each read length is a
  separate bowtie2 run, so list only the ones you need.
- **Fragment lengths**: points spanning your runs' fragment-length histograms. They are
  later used to interpolate each run's histogram. The largest should equal the aligner's
  maximum fragment length (bowtie2 `-X`), because longer fragments can never align as
  proper pairs. All fragment lengths go into the same FASTQ files and bowtie2 run, so
  each one adds reads but not alignment runs.
- **Tiling step** (`--step`, default 1): bp between consecutive fragment starts.
  - Pairs simulated per base per read length = (number of fragment lengths) ×
    (orientations) / step.
  - The fragments covering a base = F × (orientations) / step on average. It is exact
    when step divides F; otherwise it alternates between the two nearest whole numbers
    along the locus.
  - A larger step is a systematic subsample at one phase: unbiased on average over
    phases, but each base's value carries a phase-dependent error. Keep it well below
    the shortest read length (≤ L/5 is a safe rule), so every mate-length stretch of
    sequence is still sampled several times.

### Loci

- `unimap loci` builds each gene's span from its outermost exons across all transcripts.
- It adds **strand-aware** flanks: `--upstream` before the TSS and `--downstream` after
  the TES. For minus-strand genes, upstream is at higher coordinates.
- Flanks are clipped at chromosome ends.
- Flanks overlapping other genes are **flagged**, not trimmed. See the
  `upstream_flank_overlaps` and `downstream_flank_overlaps` columns.
- IDs that aren't found, or that match more than one gene, are reported and skipped.
- A BED file (`-l loci.bed`) is used as-is, with no flanks added.
- Only positions inside the locus are scored. UniMap simulates every fragment that
  overlaps the locus, so edge positions get full coverage.
- **Simulation regions.** Loci that overlap, or sit close enough to share a fragment
  (gap ≤ largest F − 2), are merged into one simulation region, e.g.
  `klhl10b.1+klhl10b.2`. This way each genomic fragment is simulated and counted once.
  Outputs are still reported per locus, cut out of the region's tracks, so overlapping
  loci show identical values where they overlap.

### Scoring

Each simulated pair is classified as:

- **correct**: a primary proper pair on the origin chromosome. Its leftmost position and
  fragment length must be within `--tolerance` of the origin (default 0), and R1 must
  be on the expected strand.
- **misplaced**: a proper pair placed anywhere else, whether on another locus, elsewhere
  in the same locus, or off the panel. These also feed the bleed matrix and the
  misplaced-sites table.
- **not proper**: unaligned, discordant, or only one mate aligned.

**Fragment MAPQ** is the lower MAPQ of the two mates (`--frag-mapq min`, the default; `max`
is also available). Use the same rule when counting real reads.

A fragment covers every base from its leftmost to its rightmost position, which is the
same span MACS3 `BAMPE` piles up. For each base y, read length L, fragment length F and
MAPQ cutoff c, UniMap stores three **counts**:

| count | meaning |
|---|---|
| `n_simulated` | simulated fragments covering y |
| `n_correct` | of those, placed back correctly with MAPQ at or above c |
| `n_ectopic` | misplaced fragments from any simulated locus that landed on y with MAPQ at or above c |

Three quantities are derived from the counts (`map_back`, `ectopic_rate`, `log2_ratio`):

1. **Pr(map-back)** = `n_correct / n_simulated`. The probability that a fragment from y
   comes back to y and passes the cutoff. Everything else (misplaced, not proper,
   below the cutoff) counts as lost. It can only fall as c rises.
2. **Ex-map rate | o.l.** = `n_ectopic / n_simulated`. Ectopic fragments landing on y per
   fragment simulated at y, given the other loci (o.l.) in the simulation. This is a
   rate, not a probability, and can exceed 1 when several copies feed one locus.
3. **log2(map-back / ex-map rate)** = `log2((n_correct + p) / (n_ectopic + p))`, with
   pseudocount p = 0.5. This is the log2 odds that a kept fragment at y is native.
   - 0 means as many ectopic as native fragments. It is undefined (NaN) when neither
     count has anything.
   - With no ectopic fragments it is only a lower bound, log2(2 n_correct + 1), so it
     tracks how many fragments were simulated (more for longer F, smaller `--step`, or
     both orientations) rather than the true, unbounded odds.
   - +3 means 8 native fragments per ectopic one; negative values mean ectopic
     fragments dominate.
   - If every source of ectopic fragments at y carries k times y's signal, the value
     shifts by −log2 k. With several sources it shifts by −log2 of their mean signal
     ratio, weighted by how many ectopic fragments each contributes.

Caveats for the ex-map rate and the log ratio:

- **They depend on the panel.** Only simulated loci can contribute ectopic fragments, so
  the rate rises as more paralogs are included. Sources off the panel, such as
  unannotated copies or transposable elements, are not counted. `misplaced_sites` shows
  where a locus's own fragments go, which hints at such sources.
- **They assume equal signal at every locus**, because every locus is tiled at the same
  density.
- Pr(map-back) at y comes from y's own fragments only, so it does not depend on the panel.

Storing counts rather than ratios keeps later steps exact. To weight by a run's
fragment-length distribution, sum the counts across fragment lengths with the run's
fragment shares (normalised to sum to 1) and then divide; never average log ratios.
[docs/probability_model.md](docs/probability_model.md) lists the notation and measured,
observed, and latent variables for downstream modelling of real coverage.

**Choosing a cutoff**: in `misplacement_summary`, find the lowest cutoff where
`frac_wrong_kept` is below about 1%, then check that Pr(map-back) is still acceptable
there. In bowtie2, MAPQ 0–1 means the pair has multiple equally good hits.

## Commands

### `unimap loci`
| option | default | |
|---|---|---|
| `-f/--fasta` | required | reference FASTA (`.fai` needed) |
| `-a/--annotation` | required | GFF3 or GTF (`.gz` ok) |
| `-g/--genes` | required | file with one ID per line, or comma-separated IDs |
| `--upstream`, `--downstream` | 1500, 1500 | flank sizes (bp) |
| `-o/--out` | `loci.tsv` | |

### `unimap simulate`
| option | default | |
|---|---|---|
| `-f/--fasta` | required | must be the FASTA the aligner index was built from |
| `-l/--loci` | | `loci.tsv` or `.bed`; or use `-a` and `-g` (plus flank options) instead |
| `-o/--out` | required | output directory |
| `-L/--read-lengths` | required | comma-separated, e.g. `50,100,150` |
| `-F/--fragment-lengths` | required | comma-separated, e.g. `100,150,200,300,500` |
| `--step` | 1 | bp between fragment starts |
| `--orientation` | `both` | `both`, `plus` or `minus` |
| `--qual` | `I` | |
| `--no-checksum` | | skip the SHA-256 of the FASTA |

Threads over loci (`julia -t N`).

### `unimap align-script`
| option | default | |
|---|---|---|
| `-s/--sim` | required | `simulate` output directory |
| `-x/--index` | required | bowtie2 index prefix |
| `-t/--threads` | 4 | |
| `--aligner-args` | `''` | production bowtie2 arguments. Use the `=` form: `--aligner-args='--very-sensitive -X 500'`. `-X` is set to the largest fragment length if missing. |
| `--bowtie2`, `--samtools` | on `PATH` | executable paths |

Writes `SIM/align.sh`, which runs one bowtie2 job per read length to produce
`SIM/aln/sim_L{L}.bam`. The script is plain bash, so it can also run inside an `sbatch`
job. Re-running it skips read lengths that have already finished. **Don't sort or filter
the BAMs**: scoring needs the two mates of each pair next to each other.

### `unimap plan`, `unimap align-batch`, and `unimap run`

The streaming batch path eliminates intermediate FASTQ and BAM files and cuts `bowtie2` work via channel deduplication and 3-stage `MAPQ >= 2` pre-filtering:

- **Channel deduplication**: because mate length is `m = min(L, F)` and bowtie2 `-X` is fixed to `max(F)`, any `(L, F)` with `F <= L` is simulated and aligned once at the smallest read length `>= F` and broadcast across larger read lengths during `score`.
- **Stage A (exact genome-wide concordant tie filter)**: rolling `ntHash` scan across the reference FASTA identifies fragments `(R1, R2)` with `>= 2` exact 0-mismatch concordant occurrences in the genome (guaranteed `AS = 0, XS = 0 -> MAPQ <= 1`), short-circuiting them before `bowtie2`.
- **Stage B (single-end `L`-mer pre-screen)**: aligns distinct `L`-mers once in single-end mode; pairs where both mates align to their origin with `AS:i:0` and no `XS:i` tag are immediately scored `ST_CORRECT, MAPQ = 42`. (Tip: choosing `F` values divisible by `--step`, e.g. `70,120,170` with `--step 10`, puts all R1 and R2 `L`-mers on the same grid and removes denominator alternation.)
- **Stage C (paired-end `bowtie2`)**: streams only the remaining ambiguous / diverged-paralog pairs as interleaved FASTA (`-f --interleaved - --no-mixed --no-discordant`) into `bowtie2` and scans SAM output live into compact `.scan.gz` shards. Pass `--no-prefilter` to align every pair and retain random `MAPQ 0-1` tie placements.

### `unimap score`
| option | default | |
|---|---|---|
| `-s/--sim` | required | `plan` or `simulate` output directory |
| `--bam-dir` | `SIM/aln` | holds `.scan.gz` shards (`sim_L{L}[_*].scan.gz`) or BAMs (`sim_L{L}[_*].bam`) |
| `-o/--out` | `SIM/scores` | |
| `--cutoffs` | `2,10` | fragment MAPQ cutoffs; for perfect reads, 10 and 30 give the same counts. Real reads filtered at 30 lose more than these scores say ([details](docs/simulation_findings.md)) |
| `--tolerance` | 0 | bp |
| `--frag-mapq` | `min` | `min` or `max` |
| `-L/--read-lengths` | all | score a subset |
| `-f/--fasta` | from `simulate.toml` | use if the FASTA has moved |
| `--tar-zarr` | false | stream `mappability.zarr.tar` directly in memory without unpacked chunk files |

Denominators are rebuilt from the reference using `O(1)` non-ACGT prefix sums and checked against `tiling.tsv`. Per-base tracks are assembled in chunk-aligned `16,384`-position slabs and compressed lock-free across threads with `Zarr.ZstdCompressor(level=3)`.

### `unimap matches`

Lists where else in the genome single-end reads could have come from. The scores above say how often a
read from a position maps back. This says which other places have exactly the same sequence, and also covers the
sequence around each locus. It needs no aligner or index, and doesn't use a `plan` or `simulate` directory.

```sh
unimap matches -f ref.fa -l loci.tsv -o matches/ -L 50
```

| option | default | |
|---|---|---|
| `-f/--fasta` | required | reference FASTA (`.fai` needed) |
| `-l/--loci` | | `loci.tsv` or `.bed`; or use `-a` and `-g` (plus flank options) instead |
| `-o/--out` | required | output directory |
| `-L/--read-lengths` | required | single-end read lengths, comma-separated |
| `--flank` | 50000 | also report unique sequence this far on each side of every locus |
| `--max-places` | 10 | list the places only for reads with at most this many in the genome (2-100) |
| `--batch-mb` | 180 | sequence looked up per pass over the genome; lower it to save memory (180 needs about 4 GB) |
| `--no-checksum` | | skip the SHA-256 of the FASTA |

- **Exact matches only.** A read with a near-identical copy elsewhere, one base different, counts as unique.
  bowtie2 also places such error-free reads with MAPQ ≥ 2, so "unique" here means the same as in the scores at that cutoff
  (tested on a synthetic genome). Sequencing errors and real variants can still mislead it.
- **Single reads only.** A read pair can be unique when each of its reads isn't.
- **Cost:** one pass over the genome per 180 Mb of loci and flanks. For 1,501 gorilla genes with 50 kb flanks
  (124 Mb) it took about a minute on 6 threads.

### `unimap count`

Counts the reads of one real library around each gene's start site, using the tables from `unimap matches`.
Reads that occur once in the genome and reads shared between a few places are counted separately. This is the only
command that looks at a sample.

```sh
unimap count -m matches/ -b sample.bam -o counts/sample
```

| option | default | |
|---|---|---|
| `-m/--matches` | required | output directory of `unimap matches` |
| `-b/--bam` | required | reads aligned to the same reference, single-end or paired; any order, no index needed |
| `-o/--out` | required | output directory |
| `-L/--read-length` | | needed only if the matches hold several read lengths |
| `--block` | 1000 | block size (bp) |
| `--shift` | 75 | count each read this far in from its 5' end: half the typical fragment length |
| `--min-run` | read length | use only unique stretches of more than this many read starts |
| `--mapq` | 2 | minimum mapping quality of unique reads (2 suits bowtie2) |
| `--max-fragment` | 500 | of read pairs, use fragments up to this long |
| `--exclude-chroms` | | leave out shared reads with a match on these chromosomes, e.g. `chrX,chrY` |

- **Shared reads are counted at all their places together.** The aligner picks one of several equal places at random,
  so its choice says nothing, but the total is still informative. It belongs to all copies jointly, not to this gene.
- **Short unique stretches are skipped.** A single different letter makes a stretch of exactly one read
  length. If the sample doesn't have that letter, its reads go to the wrong copy.
- **A read pair counts as one read**: the read-length window at the end where read 1 starts. Only proper pairs with a fragment
  between the read length and `--max-fragment` are used, and pairs with the same fragment count once, marked as duplicates or not. This is
  tested against brute force on a synthetic genome, and a separate recount of two real 101 bp libraries agreed in every block compared.
- **Remove PCR duplicates first**, or mark them, if the reads are single-end. Marked duplicates are skipped, as are secondary and failed alignments.
- **Include some ordinary genes.** What one block should hold at an average level is best measured in genes
  that are unique throughout, so put some in the loci given to `matches`.
- **Cost:** 24 seconds and 1.7 GB of memory for 50 million reads and 1,501 gorilla genes.

### `unimap start-sites`

Estimates a ChIP mark's level at the start sites of recently duplicated genes, or of all genes, relative to Input. Each gene gets its own
level, the average of its family, or "can't tell". One settings file describes a study, for any species and mark. The command runs
`matches` and `count` itself, and skips steps that were already done with the same settings.

```sh
unimap start-sites study.toml
```

[docs/start_sites.md](docs/start_sites.md) has the settings, the method, how to check it on new data, and its limits.

### `unimap view`
| option | default | |
|---|---|---|
| `zarr` (positional) | required | `scores/mappability.zarr`, or a `simulate` directory |
| `--locus` | first locus | locus to open on |
| `-L/--read-lengths` | all | read lengths to show |
| `-p/--plot` | `base` | `base`, `track` or `boxplot` (below) |
| `-c/--cutoff` | 2 | MAPQ cutoff shown first by `track` and `boxplot` |

Opens an interactive GLMakie window with one panel per read length. Every view has a
locus dropdown with previous/next buttons and a metric dropdown: Pr(map-back), the ex-map
rate, or the log2 ratio. The log2 ratio uses a diverging colour scale centred at 0.

- **`base`**: a 3-D surface over fragment length (x) and MAPQ cutoff (y) at one base `s`,
  linearly interpolated between grid points. A slider moves `s` along the locus.
- **`track`**: a 3-D surface over position along the locus (x) and fragment length (y) at
  one MAPQ cutoff, which can be changed in the window. Undefined values are left as holes.
  Loci longer than 8,192 bp are drawn in equal-width bins (noted in the panel title) that
  keep the worst value in each bin, because the GPU cannot draw a surface that long.
- **`boxplot`**: for each fragment length, a box plot of the metric across all bases of
  the locus at one MAPQ cutoff. Undefined values (e.g. a log2 ratio with no reads either
  way) are left out, and their share is shown in the panel title.

In the `base` view:

- The slider moves `s` along the locus.
- ←/→ step ±1 bp and ↑/↓ step ±100 bp (click the figure first so it has keyboard focus).
- The dropdown, or the ◀/▶ buttons, switch locus without rebuilding the window.
- Plots can be rotated with the mouse.

From the REPL, `view_mappability("sim/scores/mappability.zarr"; wait=false)` opens the
same window without blocking. GLMakie is only loaded when the viewer is used, so the
other commands, including runs on the cluster, don't need it or a display.

## Outputs

**`simulate` output directory**
| file | contents |
|---|---|
| `fastq/L{L}/{region}_R{1,2}.fq.gz` | simulated pairs, all F values |
| `loci.tsv`, `loci.bed` | loci used (0-based, half-open) |
| `regions.tsv` | simulation regions; the `query` column lists member loci |
| `tiling.tsv` | per (region, L, F): step, start range, starts, N-skipped starts, pairs written |
| `simulate.toml` | reference path and SHA-256, grid, UniMap version and git commit |
| `align.sh`, `align.toml`, `aln/` | written by `align-script` and by running the script |

**`scores/`**
| file | contents |
|---|---|
| `mappability.zarr` | per-base fragment counts for every locus, concatenated end to end (described below) |
| `misplacement_summary.parquet` | one row per locus × L × F × cutoff, plus genome-wide `ALL` rows: `n_fragments, n_kept, n_correct_kept, n_wrong_kept, frac_wrong_kept, frac_correct, n_ectopic_landed, n_not_proper, n_missing, n_skipped_N, min_denominator` |
| `bleed_matrix.parquet` | one row per origin × destination × L × F × cutoff: `origin_locus`, `dest_locus` (another target locus, or `elsewhere`), `n_fragments`. Not written if nothing was misplaced. |
| `misplaced_sites.parquet` | one row per origin × 1 kb destination bin × fragment MAPQ: where wrong-locus pairs landed. Not written if nothing was misplaced. |
| `score.toml` | reference checksum, bowtie2 version and arguments, scoring settings |

**`matches` output directory**
| file | contents |
|---|---|
| `unique_runs.parquet` | `chrom, L, F, start0, end0`: every read start in `start0:end0-1` occurs once in the genome. Covers loci and flanks. |
| `shared_places.parquet` | where the reads of a locus also match, for reads with 2 to `max_places` places (described below) |
| `match_summary.parquet` | per locus × L: `n_starts, n_unique, n_shared, n_many, n_skipped_N` |
| `scanned.bed` | what was scanned. A read overlapping these intervals that is not in `unique_runs` is not unique (or has an N). |
| `loci.tsv`, `matches.toml` | loci used; settings and reference checksum |

**`count` output directory**
| file | contents |
|---|---|
| `block_counts.parquet` | per locus × block: `unique_positions, unique_reads, shared_positions, shared_places, shared_reads` (described below) |
| `count.toml` | library, read totals and settings |

Block 0 is the first `--block` bp of the gene and block -1 the stretch just before its start site, so blocks follow
the direction of the gene. They cover the locus and the flanks scanned by `matches`. A read whose middle falls outside them is left out. A position is one read start on one
strand, so a 1 kb block has 2,000. `unique_positions` of these occur once in the genome (in long enough stretches)
and received `unique_reads`. `shared_positions` have 2 to `max_places` places, `shared_places` in total, which together
received `shared_reads`. Only positions inside the locus itself can be shared, because `matches` doesn't list places for the flanks.
If a read occurs several times in one locus, it is counted once, in the first block it occurs in going from the start site into
the gene, or else going upstream. Shared counts can therefore be added up over blocks.

In the tables of `matches`, a read start is the leftmost base of the read, whichever strand it is on, and a locus's starts are those of
all reads overlapping it. In `shared_places`, `n_starts` neighbouring starts from `segment_start0` share one
row per other place, given by `chrom`, `start0` and `strand`. Start `segment_start0 + k` matches `start0 + k`
if `strand` is `+`, and `start0 - k`, reverse complemented, if it is `-`. `n_places` counts the read's own place too.
For single-end reads `F` equals `L`; the column is there for read pairs. Tables with no rows are not written.

### `mappability.zarr`

A Zarr v2 group. All loci are concatenated along one `position` axis, and each
(L, F, cutoff) combination is a channel.

| array | Julia dims | Python/xarray dims | type |
|---|---|---|---|
| `n_simulated` | `[position, F, L]` | `(L, F, position)` | UInt16 |
| `n_correct` | `[position, F, mapq_cutoff, L]` | `(L, mapq_cutoff, F, position)` | UInt16 |
| `n_ectopic` | `[position, F, mapq_cutoff, L]` | `(L, mapq_cutoff, F, position)` | UInt16 (saturating) |
| `L`, `F`, `mapq_cutoff` | 1-D | 1-D | grid values |

- The group attributes hold `loci`: one entry per locus with `locus_id, chrom, start0,
  end0, strand, offset`. Locus k covers positions `offset+1 : offset+(end0-start0)` in
  Julia (`offset : offset+(end0-start0)` in Python). Position `i` within a locus is
  genomic `start0 + i - 1`.
- The attributes also hold `genome_checksum`, the grid, the scoring settings and
  `log_ratio_pseudocount`.
- Chunks are 16,384 positions × all F × all cutoffs for one L, compressed with Zstd
  (`ZstdCompressor(level=3)`). Reading one locus for one read length therefore touches only
  a few chunks.

Reading the tracks:

```julia
using UniMap
t = locus_track("sim/scores/mappability.zarr", "pimr158"; L=100, F=200, mapq_cutoff=2)
t.n_simulated, t.n_correct, t.n_ectopic         # per-base counts
t.map_back, t.ectopic_rate, t.log2_ratio        # derived per-base quantities

using Zarr                                       # or the whole arrays
z = zopen("sim/scores/mappability.zarr"; consolidated=true)
z["n_correct"]                                   # [position, F, mapq_cutoff, L]
```
```python
import xarray as xr
ds = xr.open_zarr("sim/scores/mappability.zarr")
map_back = ds.n_correct / ds.n_simulated
```

The summary tables are Parquet:

```julia
using Parquet, DataFrames
summary = DataFrame(read_parquet("sim/scores/misplacement_summary.parquet"))
```

## Parameter choices and scale

Alignment dominates the runtime and scales with the number of simulated pairs. Measured
choices of MAPQ cutoff, fragment-length grid, `--step` and orientation, with runtime and
full-panel cost estimates, are in
[docs/simulation_findings.md](docs/simulation_findings.md).

## Tests

```sh
julia --project -e 'using Pkg; Pkg.test(julia_args=["-t", "4"])'
```

The unit tests use a synthetic genome. The tests of `count` and `start-sites` need `samtools`.
If `bowtie2` and `bowtie2-build` are on `PATH` too, an end-to-end test also simulates, aligns and scores unique, exactly
duplicated and near-duplicated loci.

## Roadmap

- Aggregated plots across loci
- Per-run weighting by observed fragment-length histograms and read-length quantiles
- Calling of unique segments with RepeatMasker filtering, and
  ATAC and bisulfite modes
