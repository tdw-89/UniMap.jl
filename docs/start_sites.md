# ChIP levels at start sites that are hard to see

Most reads from a recently duplicated gene fit several copies equally well. A standard analysis drops them or places them at random, so
these genes seem to have little signal. `unimap start-sites` asks a smaller question that can often be answered: how high is a
mark at the gene's start site, relative to Input? Each gene gets one of three answers:

- **its own level**, from reads that fit nowhere else in the genome,
- **its family's average**, from the reads the copies share, or
- **"can't tell"**.

Level 1 is the average over ordinary genes and their surroundings.

## Running a study

```sh
unimap start-sites study.toml                      # everything
unimap start-sites study.toml --steps check,levels # only some steps
```

A step is skipped if its output was made with the same settings and input files. `--force` runs it again anyway.

| step | does |
|---|---|
| `genes` | picks the genes to estimate and the ordinary genes |
| `matches` | finds where else their reads fit (`unimap matches`) |
| `count` | counts every library around the start sites (`unimap count`) |
| `check` | fits the model of how the mark spreads, then tests if nearby reads predict a start site |
| `levels` | estimates the levels |

A primate with 1,000-2,100 genes and four libraries of 50-65 million reads took 3 to 8 minutes in all. With `select = "all"` (about 21,000 genes) it took 14 to 18
minutes with 4 threads.

## The settings file

Paths are relative to the file.

```toml
out = "results/chimp"

[reference]
fasta = "chimp.fna"                       # needs an index (samtools faidx)
annotation = "chimp.gff"
exclude_chroms = ["NC_072421.2", "NC_072422.2"]   # X and Y, if samples differ in sex

[genes]
paralogs = "ds_chimp.csv"                 # columns gene_a, gene_b and dS; proteins or transcripts are fine too
ds_columns = ["tree_dS"]

[reads]
length = 50
shift = 75

[levels]
own = "nearby"

[[sample]]                                # one ChIP-Input pair; repeat for each
mark = "H3K27me3"
replicate = "CH114"
chip = "CH114_H3K27me3.bam"
input = "CH114_input.bam"
```

| setting | default | |
|---|---|---|
| `out` | required | output folder |
| **`[reference]`** | | |
| `fasta` | | genome; not needed with `matches` |
| `annotation` | | GFF3 or GTF. Needed to pick genes, or if `paralogs` names proteins or transcripts |
| `matches` | | use this finished `unimap matches` folder |
| `exclude_chroms` | none | leave out genes here, and shared reads that also fit here |
| **`[genes]`** | | |
| `select` | `"recent"` | which genes to estimate: `"recent"`, `"hidden"` or `"all"` ([below](#which-genes)) |
| `max_unique` | 0.9 | with `hidden` and `all`: a target's start site is less unique than this |
| `paralogs` | | CSV with pairs of paralogs. Needed to pick genes, and to compare close copies |
| `ds_columns` | `["tree_dS"]` | dS of a pair: the first of these columns with a number |
| `max_ds` | 0.005 | with `recent`: a target's closest paralog has dS below this. Always: what counts as a pair of close copies |
| `ordinary_min_ds` | 0.05 | an ordinary gene has no paralog below this |
| `n_ordinary`, `seed` | 1500, 1 | how many ordinary genes to draw at random, among protein-coding genes |
| `table` | | use these genes instead: TSV with `gene, kind, chrom, start0, end0, strand`. `kind` is `target`, `visible`, `ordinary`, or `fit` (ordinary, but only used to fit the model) |
| **`[reads]`** | | |
| `length` | required | read length |
| `shift` | 75 | half the typical fragment length |
| `flank` | 50000 | how far around the start site to look |
| `block`, `max_places`, `min_run`, `min_mapq`, `max_fragment` | 1000, 10, `length`, 2, 500 | as in `unimap matches` and `unimap count` |
| **`[levels]`** | | |
| `own` | required | `"nearby"`: own levels use unique reads within `flank`. `"local"`: only those within one block of the start site |
| `model` | `"fit"` | how the mark spreads: fit it, or give `{near, reach_kb, broad, patch, centre}` |
| `min_input` | 0.5 for `local`, 0 for `nearby` | no own level where Input is below this share of the usual |
| `max_own_fold`, `max_family_fold` | 5, 3 | widest range to report, in every replicate |
| `min_visible` | 0.9 | ordinary genes must be this unique within `flank` |
| `seed` | 1 | for splitting ordinary genes into a fitting and a testing set, and for hiding reads |
| **`[[sample]]`** | | |
| `mark`, `replicate` | required | several marks can share a study |
| `group` | none | such as a tissue. A replicate's groups are pooled, each counting equally however deep it is |
| `chip`, `input` | required | BAMs, or finished `unimap count` folders |

### Which genes?

| `select` | targets | also estimated |
|---|---|---|
| `"recent"` | genes with a paralog closer than `max_ds` | |
| `"hidden"` | protein-coding genes whose start site is less than `max_unique` unique, whatever the reason | |
| `"all"` | the same as `hidden` | every other protein-coding gene, as kind `visible` |

A start site is the 1 kb (`block`) on either side of the annotated start, and its uniqueness is the share of possible reads there that fit nowhere
else. `hidden` also finds genes whose copies are older, not annotated, or missing from the dS table, and leaves out recent
duplicates that can be seen anyway. With `all`, ordinary genes that turn out not to be unique enough within `flank` are estimated as `visible` genes.

Ordinary genes define level 1 whatever you select, and the model is always tested on targets.

**`nearby` or `local`?** It depends on how far the mark's level carries along the chromosome. Try `nearby` and look at `check`. For H3K27me3 in
gorilla, nearby reads predicted a hidden start site to within 1.3x, against 2.1x with one guess for all genes. For
H3K9me3 in zebrafish they were no better than one guess (1.4x both), so there `local` is right. `check` warns if `nearby` doesn't
help, but never changes the setting. `nearby` refuses several groups per replicate, because that was never tested.

## Results

One folder per mark:

| file | contents |
|---|---|
| `levels.tsv` | one row per target and `visible` gene (below) |
| `pairs.tsv` | close copies that both have an own level. `higher` names one if the ranges don't touch in any replicate, always in the same direction |
| `ordinary_levels.tsv` | the same estimates for the ordinary genes, to compare with |
| `replicate_check.tsv` | how well replicates agree |
| `nearby_check.tsv`, `model.toml` | from `check`: the test and the model |

`genes.tsv` and `close_pairs.tsv` in the output folder list the genes and pairs used; `steps/` holds the settings of every step.

Columns of `levels.tsv` to use:

- `kind` is `target` or `visible`, and `start_unique` the share of the start site that is unique.
- `report` says which answer the gene got; `level`, `low`, `high` give it, with a 95% range. Empty means "can't tell".
- `family`: genes with the same number share reads at their start sites. **Their family averages are not independent, so count each family once.**
- `times_ordinary`: the level over that of the 50 ordinary genes most like it in Input, measured in the same blocks. Use this to ask if
  targets differ from ordinary genes, because levels go down as Input goes up. Not given for `nearby` own levels.
- `own_*`, `family_*` and `<replicate>_*` hold every estimate, also those too uncertain to report. `own_usable` and `family_usable` say which are.

## Check before you trust it

`check` hides the unique reads within 2 and 5 kb of a start site and predicts them from the rest. It does the same for ordinary genes seen
through the same gaps, which were not used in the fit. What it prints, and saves in `nearby_check.tsv`:

| column | good | if not |
|---|---|---|
| `inside` | about 0.95 | well below: the ranges are too narrow. Don't trust `nearby` own levels |
| `target` against `ordinary` | alike | targets worse: the model doesn't suit them |
| `typical_error` against `same_guess` | clearly smaller | about the same: nearby reads don't help; use `local` |
| `seen_over_predicted` | about 1 | further off: predictions lean high (below 1) or low (above 1) |
| `n` | a hundred or more | few: too little unique sequence, or too few reads, to tell |

`replicate_check.tsv` compares replicates. `inside` is the share within each other's range from counting noise alone; `inside_widened` is after
widening, and should be near 0.95.

| recent duplicates | targets | own | family | can't tell | hidden counts inside range (2 kb; target, ordinary) | error, and with one guess |
|---|---|---|---|---|---|---|
| gorilla H3K27me3, 2 animals | 593 | 69 | 225 | 299 | 97.6%, 97.9% | 1.31x, 2.07x |
| chimp H3K27me3, 2 animals | 597 | 98 | 207 | 292 | 97.1%, 94.8% | 1.39x, 2.08x |
| macaque H3K27me3, 2 animals | 228 | 85 | 75 | 68 | 95.4%, 95.1% | 1.29x, 1.81x |
| orangutan H3K27me3, 2 animals | 302 | 25 | 173 | 104 | 97.5%, 96.4% | 1.39x, 2.26x |
| human H3K27me3, 1 person | 412 | 76 | 161 | 175 | 95.6%, 94.8% | 1.28x, 2.29x |
| zebrafish H3K9me3, 10 tissues x 2 | 1,124 | 366 | 473 | 285 | `local`, so not used | 1.49x, 1.58x |

| all genes, same samples | targets | own | family | can't tell | hidden counts inside range | error, and with one guess |
|---|---|---|---|---|---|---|
| gorilla | 3,631 | 2,387 | 652 | 592 | 96.0%, 94.1% | 1.30x, 2.08x |
| chimp | 3,471 | 2,479 | 558 | 434 | 95.1%, 91.9% | 1.31x, 2.20x |
| human | 2,127 | 1,428 | 450 | 249 | 96.2%, 93.2% | 1.35x, 2.11x |
| orangutan | 2,993 | 2,088 | 585 | 320 | 97.1%, 96.1% | 1.36x, 2.26x |
| macaque | 2,597 | 2,179 | 251 | 167 | 96.5%, 94.2% | 1.34x, 1.98x |

(Errors are for targets with 2 kb hidden.) The settings files are in
[UniMapSandbox.jl](https://github.com/tdw-89/UniMapSandbox.jl), in `studies/`, and what we found in its `docs/`.

## How it works

**Level 1.** The mean number of unique reads per fully unique block, over the ordinary genes and their flanks.

**Own level, `nearby`.** Unique reads in 1 kb blocks within 50 kb. The log level varies smoothly along the chromosome, so nearby blocks count for more.
A `SpreadModel` says how alike two blocks are: a variance `near` that fades as `exp(-distance / reach_kb)`, `broad` for the whole
surroundings, and `patch` for each block alone. Counts are Poisson. The result covers the two blocks that meet at the start site, divided
by Input over the same unique sequence, which allows for a different copy number in the sample. With nothing visible nearby the
range is as wide as the prior, and the gene isn't reported.

**Own level, `local`.** Unique ChIP over unique Input reads in those two blocks. At least 15% of the read starts there must be unique.

**Family average.** Shared ChIP over shared Input reads in the first two blocks of the gene. How many copies there are cancels out, even
copies missing from the reference. It can't say which copy carries the mark, and a high average doesn't mean that every copy is high.

**The fit** looks at ordinary genes through the gaps of random targets, and searches for the model that best predicts the start-site reads this
hides. `centre` is not searched for: level 1 is the average over ordinary genes, so it is minus half the sum of the variances. `near` and
`reach_kb` partly trade off, so don't read much into either alone.

**Replicates.** The level is the mean of the replicates' log levels. How much they differ beyond counting noise is measured over all
genes, separately for each kind of gene, and for own levels and family averages (one per family), and widens the ranges.

**How good are the ranges?** For the family average, true levels of 0.3 to 3 and 15 to 200 Input reads, the range held the truth in 94.9-96.3% of
4,000 simulations each. For own levels simulated from the model itself it did in 95.0% of 1,200 genes. That checks the arithmetic, not whether the
model suits real genes; `check` does that.

## Limits

- **It covers start sites, not whole genes**, and takes the annotated end of the gene as the start site.
- **An own level describes the visible sequence**, which can differ between copies. A difference between two copies is a lead, not proof.
- **Reads with more than `max_places` places are not used**, so members of large families mostly get "can't tell".
- **Repeatable is not the same as right.** A bias that all ChIP or all Input libraries share also repeats between replicates, and the ranges don't include it.
- With one replicate, ranges cover counting noise only.
- **`nearby` can give an own level where the start site itself is hardly visible.** Filter on `start_unique` if you want only levels that were seen there.
- **Paired-end BAMs** are counted from read 1 only. On two real libraries (GM12878, 101 bp), a separate recount gave the same number in all 1,020 blocks compared.
- **Check what your samples are.** Replicates of one mark whose levels correlate negatively are a sign of a mislabelled library; that is how we found one.

## From Julia

`UniMap.StartSites` exports the parts: `run_study`, `pick_genes`, `load_block_counts`, `start_site_families`, `estimate_levels`,
`fit_spread_model`, `hide_and_predict`, `summarize_predictions` and `compare_copies`. See their docstrings.
