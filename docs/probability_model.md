# Model variables and notation

Reference inventory (*mise en place*) of the coordinates, design parameters, simulation
outputs, observed BAM quantities, and latent biological/technical variables involved in
connecting UniMap counts to short-read pileup measurements (e.g. ChIP-seq or ATAC-seq).
No specific statistical model or estimator is fixed here.

---

## 1. Coordinates and genomic domains

| Symbol | Domain / type | Description |
|---|---|---|
| $\mathcal{G}$ | reference assembly | Set of chromosomes and 0-based coordinates in the reference FASTA |
| $\mathcal{L}$ | finite set of intervals | Simulated panel of target loci $\ell \in \mathcal{L}$ (e.g. protein-coding gene spans plus flanks in `loci.tsv`; overlapping or adjacent loci are tiled once via merged regions in `regions.tsv`) |
| $\ell, \ell' \in \mathcal{L}$ | locus index | Target locus ($\ell'$ denotes a distinct origin locus when indexing cross-locus bleed into $\ell$) |
| $i \in \ell$ | 0-based integer index | Discrete 1-D genomic base position within a target locus ($i'$ when referencing a second base position) |
| $\mathcal{I}_\ell \subseteq \ell$ | base index set | Candidate measurable subset of base positions within locus $\ell$ |

---

## 2. Simulation design and channel parameters (fixed a priori)

| Symbol | CLI / metadata | Description |
|---|---|---|
| $L$ | `-L` / `read_lengths` | Pre-adapter-trimmed single-mate read length (bp) |
| $F$ | `-F` / `fragment_lengths` | Simulated physical fragment (insert) length (bp), on grid $F_1 < \dots < F_K$ indexed by $k \in \{1, \dots, K\}$ |
| $X = F_K$ | bowtie2 `-X` | Maximum concordant fragment length accepted by the aligner |
| $m = \min(L, F)$ | derived | Sequenced mate length (bp); channels with $F \le L$ produce identical reads across all $L \ge F$ |
| $Q$ | `--cutoffs` | Fragment MAPQ threshold (`mapq_cutoff` axis) |
| $(L, F, Q)$ | Zarr channel | One simulation **channel** (implicit on per-channel quantities below, or superscripted as $C_i^{(L,F,Q)}$ when disambiguating channels) |
| $\Delta, \delta$ | `--step` | Tiling spacing $\Delta$ (bp) between candidate fragment starts and grid phase offset $\delta \in \{0, \dots, \Delta-1\}$ |
| $o, n_o$ | `--orientation` | Simulated pair orientation $o \in \{+, -\}$ and number of orientations tiled per start ($n_o \in \{1, 2\}$) |
| $\tau$ | `--tolerance` | Allowed coordinate/length deviation (bp) for a placement to count as returned to its origin |
| $q(\varphi)$ | `--frag-mapq` | Observed fragment MAPQ combining mate MAPQs $(q_1, q_2)$, e.g. $\min(q_1, q_2)$ or $\max(q_1, q_2)$ |
| $\varphi = (s, F, o)$ | simulated pair | Candidate simulated fragment spanning $[s, s+F)$ with midpoint $s + F/2$ |

---

## 3. Simulation measurements — per-base tracks (`mappability.zarr`)

Indexed by 1-D base position $i$ and channel $(L, F, Q)$ ($N_i$ and $S_i$ do not depend on $Q$).

| Symbol | Stored / derived as | Description |
|---|---|---|
| $N_i$ | `n_simulated` (`UInt16`) | Simulated fragments (with ACGT-only reference mates) whose true span covers base $i$ |
| $S_i$ | not stored ($= 0$ away from `N`s) | Candidate geometric grid fragments covering base $i$ skipped before alignment because a mate overlapped a non-ACGT base (total geometric grid slots covering $i$ is $N_i + S_i$) |
| $C_i$ | `n_correct` (`UInt16`) | Of the $N_i$ simulated fragments covering $i$, the count aligned back to their origin within $\tau$ as a proper pair with $q \ge Q$ |
| $E_i$ | `n_ectopic` (`UInt16`, saturating) | Simulated fragments from anywhere in $\mathcal{L}$ placed elsewhere (outside $\tau$) as a proper pair with $q \ge Q$ whose placed span covers base $i$ |
| $R_i = \frac{C_i}{N_i}$ | `map_back` (derived) | Empirical map-back fraction at base $i$ |
| $e_i = \frac{E_i}{N_i}$ | `ectopic_rate` (derived) | Empirical within-panel ectopic landing rate at base $i$ relative to local tiling density |
| $\eta_i = \log_2\frac{C_i + p_0}{E_i + p_0}$ | `log2_ratio` (derived, $p_0 = 1/2$) | Pseudocounted log2 ratio of native to panel-ectopic counts at base $i$ |

---

## 4. Simulation measurements — locus and cross-locus summaries (Parquet)

Fragment-level counts (rather than base-coverage sums) per channel $(L, F, Q)$.

| Symbol | Table : column | Description |
|---|---|---|
| $N_\ell$ | `misplacement_summary` : `n_fragments` | Simulated (ACGT-mate) fragments originating in locus $\ell$ ($N_\ell = C_\ell + W_\ell + B_\ell + U_\ell$) |
| $S_\ell$ | `misplacement_summary` : `n_skipped_N` | Candidate grid starts in $\ell$ skipped due to a non-ACGT base in either mate (total geometric candidates $= N_\ell + S_\ell$) |
| $C_\ell$ | `misplacement_summary` : `n_correct_kept` | Fragments from $\ell$ placed correctly within $\tau$ with $q \ge Q$ |
| $W_\ell$ | `misplacement_summary` : `n_wrong_kept` | Fragments from $\ell$ placed as a proper pair outside $\tau$ with $q \ge Q$ |
| $B_\ell$ | implicit ($N_\ell - C_\ell - W_\ell - U_\ell$) | Proper-pair fragments from $\ell$ falling below the MAPQ cutoff ($q < Q$) |
| $U_\ell$ | `misplacement_summary` : `n_not_proper` | Fragments from $\ell$ not aligned as a proper pair (unmapped, single-mate, or discordant) |
| $E_\ell$ | `misplacement_summary` : `n_ectopic_landed` | Misplaced kept fragments from any locus in $\mathcal{L}$ whose placed span lands on $\ell$ |
| $W_{\ell' \to \ell}$ | `bleed_matrix` : `n_fragments` | Misplaced kept fragments from origin locus $\ell'$ assigned to destination locus $\ell$ or `elsewhere` ($\sum_\ell W_{\ell' \to \ell} = W_{\ell'}$) |
| $W_{\ell', b, q}$ | `misplaced_sites` : `n_fragments` | Misplaced proper-pair fragments from origin locus $\ell'$ landing in 1 kb genomic bin $b$ at exact fragment MAPQ $q$ |

---

## 5. Observed quantities in a real sequencing dataset

Quantities measurable directly from an experimental BAM file for library / replicate $r$ (e.g. $r \in \{\mathrm{ChIP}, \mathrm{Input}\}$).

| Symbol | Unit / scale | Description |
|---|---|---|
| $r$ | index | Experimental library, condition, or replicate (e.g. ChIP vs. Input) |
| $O_{r,i}$ | fragments covering base $i$ | Observed kept fragment pileup at base $i$ (deduplicated proper pairs with $q \ge Q$) |
| $M_r(\mathcal{I}_\ell)$ | fragments | Count of distinct deduplicated kept fragments in library $r$ overlapping base set $\mathcal{I}_\ell$ |
| $\hat p_r(f)$ | empirical mass on $f \le X$ | Observed proper-pair insert-size histogram from the BAM of library $r$ (censored above $X$ and filtered by mappability) |
| $\hat\pi_r(L)$ | empirical mass on $L$ | Observed pre-adapter-trimmed read-length distribution in library $r$ |
| $d_r$ | scalar | Global sequencing-depth / library-size normalization factor for library $r$ |

---

## 6. Latent biological and technical quantities

Unobserved quantities that govern real read generation, cross-mapping, and measurement uncertainty.

**Core model quantities**

| Symbol | Role | Description |
|---|---|---|
| $\theta_i, \theta_\ell$ | target estimand | True biological signal or fold enrichment (e.g. ChIP / Input) at base $i$ or locus $\ell$ |
| $\alpha_{r,i}$ | latent intensity | Physical rate of fragments generated around base $i$ in library $r$ |
| $p_r(f)$ | library property | True pre-alignment physical fragment-length distribution in library $r$ (including $f > X$) |
| $X_{r,i}$ | off-panel background | Kept coverage at base $i$ in library $r$ originating outside $\mathcal{L}$ (unsimulated repeats/TEs, pseudogenes, or reference-collapsed copies) |
| $\phi_r$ | overdispersion | Extra-Poisson variance across bases or replicates (residual PCR amplification, chromatin/prep variability) |

**Optional quantities (cross-locus bleed extension)**

| Symbol | Role | Description |
|---|---|---|
| $\kappa_\ell$ | sample vs. reference | True copy number of locus / paralog $\ell$ in the biological sample relative to $\mathcal{G}$ |
| $E_{\ell', i}$ | disaggregated bleed | Per-base simulated ectopic coverage at base $i$ contributed specifically by origin locus $\ell'$ ($\sum_{\ell' \in \mathcal{L}} E_{\ell', i} = E_i$) |

*(Other real-world departures from error-free reference simulation — such as sample-vs-reference SNPs/indels/SVs and per-read sequencing errors — are treated as unmodeled misspecification unless explicitly simulated.)*

---

## 7. Concise model: recall and precision per locus

Sections 1–6 reduce to three counts per locus, $N_\ell, C_\ell, E_\ell$ (all in
`misplacement_summary`), plus the library's insert-size distribution.

**1. Collapse channels.** Fix $Q$ and the library's $L$, and average over the $F$ grid, with
$w_{r,k}$ the share of $\hat p_r(f)$ binned to $F_k$:

$$\tilde N_\ell = \sum_k w_{r,k}\, N_\ell^{(F_k)}, \qquad
\tilde C_\ell = \sum_k w_{r,k}\, C_\ell^{(F_k)}, \qquad
\tilde E_\ell = \sum_k w_{r,k}\, E_\ell^{(F_k)}$$

**2. Score the locus.** True positives are $\tilde C_\ell$, false negatives
$\tilde N_\ell - \tilde C_\ell$, and false positives $\tilde E_\ell$:

$$\mathrm{Recall}_\ell = \frac{\tilde C_\ell}{\tilde N_\ell}, \qquad
\mathrm{Precision}_\ell = \frac{\tilde C_\ell}{\tilde C_\ell + \tilde E_\ell}$$

**3. Apply to real data.** If fragments arise at a uniform rate $\alpha_{r,\ell}$ (per simulated
fragment) at $\ell$ and at the loci bleeding into it, the kept count over the whole locus satisfies

$$\mathbb{E}[M_r(\ell)] = \alpha_{r,\ell}\,(\tilde C_{r,\ell} + \tilde E_{r,\ell})
= \alpha_{r,\ell}\,\tilde N_{r,\ell}\,\frac{\mathrm{Recall}_{r,\ell}}{\mathrm{Precision}_{r,\ell}}$$

Solving for $\alpha_{r,\ell}$ in each library gives the enrichment estimate:

$$\hat\theta_\ell = \frac{M_{\mathrm{ChIP}}(\ell)\,/\,[d_{\mathrm{ChIP}}\,(\tilde C + \tilde E)_{\mathrm{ChIP},\ell}]}
{M_{\mathrm{Input}}(\ell)\,/\,[d_{\mathrm{Input}}\,(\tilde C + \tilde E)_{\mathrm{Input},\ell}]}$$

**What was trimmed**

| Variables | Treatment |
|---|---|
| $W_\ell, B_\ell, U_\ell$ | Combined as false negatives, $N_\ell - C_\ell$; useful only to diagnose *why* recall is low |
| $W_{\ell' \to \ell}$, $W_{\ell',b,q}$, $E_{\ell',i}$, $\kappa_\ell$ | Dropped by assuming equal signal and copy number across loci; needed only to reweight bleed by origin |
| $R_i, e_i, \eta_i$ | Per-base analogues: $R_i$ is recall, and precision is $C_i/(C_i+E_i) = R_i/(R_i+e_i)$ |
| $S_\ell$ | Ignored; near assembly gaps, use $N_\ell + S_\ell$ as the recall denominator |
| $X_{r,i}$ | Assumed 0, so precision covers **within-panel** bleed only and is optimistic if off-panel repeats map in |
| $\phi_r$ | Affects the uncertainty of $\hat\theta_\ell$, not recall or precision |

Recall is conditional on $F \le X$ (the aligner limit). Precision is undefined when
$\tilde C_\ell + \tilde E_\ell = 0$; exclude such loci, and treat low-recall loci with caution.
