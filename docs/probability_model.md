# From simulation counts to probabilities

How UniMap's simulated counts relate to the recall, precision and estimation uncertainty of real
ChIP/ATAC coverage at paralog and CNV loci: what we fix, what the simulation measures, and what
stays latent. Measured parameter choices are in [simulation_findings.md](simulation_findings.md);
usage is in the README.

## 1. Notation

Throughout, one read length $L$, one fragment length $F$ and one fragment MAPQ cutoff $c$ are
fixed (a **channel**); every symbol carries an implicit $(L, F, c)$ index unless stated
otherwise. $x$ and $y$ are bases inside the panel.

**Simulated fragments.** A simulated fragment is $\varphi = (s, F, o)$: 0-based start $s$,
length $F$, orientation $o$, and midpoint $m_\varphi = s + F/2$. For each simulation region and
$F$, starts lie on an arithmetic grid with spacing `step` and a fixed phase (`fragment_starts` in
`src/tiler.jl`), so there is one candidate fragment per `step` bp of start positions per
orientation. Its **true span** is $[s, s+F)$, with sequenced mates of length $m = \min(L, F)$ at
each end; its **placed span** runs from the leftmost aligned position over $|\mathrm{TLEN}|$
bases. A fragment **covers** a base if the base lies in the span (as in MACS3 `BAMPE`).

Candidate starts with a non-ACGT reference base in either sequenced mate are skipped before
alignment. Every remaining simulated fragment ends in exactly one outcome:

| outcome | meaning |
|---|---|
| correct, kept | primary proper pair on the origin chromosome; leftmost position and $\lvert\mathrm{TLEN}\rvert$ within `--tolerance` of the origin; R1 on the expected strand; fragment MAPQ (min of the two mates) $\ge c$ |
| misplaced, kept | any other proper pair with fragment MAPQ $\ge c$, including placements shifted within its own locus beyond `--tolerance` |
| below cutoff | proper pair, correct or not, with fragment MAPQ $< c$ (under default `MAPQ >= 2` pre-filtering, exact genome-wide multi-copy concordant ties are placed directly here without running `bowtie2`) |
| not proper | unaligned, discordant, or only one mate aligned |
| missing | absent from the shard/BAM ($M = 0$ is enforced at runtime) |

| symbol | definition | stored as |
|---|---|---|
| $N(x)$ | simulated (ACGT-mate) fragments whose true span covers $x$ | `n_simulated` (`UInt16`) |
| $N_{\mathrm{geom}}(x)$ | all geometric grid fragments (including `N`-skipped starts) whose true span covers $x$ | not stored ($= N(x)$ away from `N`s) |
| $C(x)$ | of the $N(x)$ simulated fragments, correct and kept | `n_correct` (`UInt16`) |
| $W(x), B(x), U(x), M(x)$ | of the $N(x)$ simulated fragments, misplaced and kept / below cutoff / not proper / missing | per locus only, from `misplacement_summary` |
| $E(y)$ | simulated fragments from any panel origin that are misplaced and kept and whose placed span covers $y$ | `n_ectopic` (saturating `UInt16` at $65{,}535$) |
| $R(x) = C(x)/N(x)$ | Pr(map-back \| ACGT reference mates) | `map_back` |
| $e(y) = E(y)/N(y)$ | ex-map rate | `ectopic_rate` |
| $\ell(y) = \log_2\frac{C(y) + 1/2}{E(y) + 1/2}$ | log2 ratio | `log2_ratio` |

$N = C + W + B + U + M$ (with $M = 0$). $C$, $W$ and $B$ depend on $c$; $U$ does not. $W(x)$ and
$E(y)$ count the same misplaced fragments from opposite ends: at the origin and at the
destination.

**Origin units.** To split $E$ by origin, partition the simulated fragments (not bases) into
origin units $u$: single fragments, or windows of fragment midpoints. Then
$E(y) = \sum_u E_u(y)$, where $E_u(y)$ counts the fragments in $u$ that are misplaced, kept and
whose placed span covers $y$; each fragment belongs to exactly one $u$. `bleed_matrix` stores
fragment counts (not coverage) with $u$ = origin locus and destination = the locus with the
largest overlap of the placed span. Per-base $E_u(y)$ is not stored.

## 2. What is fixed, measured and latent

**Fixed a priori (explicit parameters and design choices)**

- Reference genome, used as a stand-in for the sample's genome.
- The panel: which loci are simulated. Only panel origins contribute to $E$.
- Read length(s) $L$ (both mates equal), fragment-length grid $\{F\}$, `--step` and its phase,
  orientation.
- Error-free reads with uniform base quality (`I` = Q40).
- Aligner and settings (`bowtie2` end-to-end), fragment MAPQ rule, cutoff $c$, tolerance.
- **Uniform tiling**: the same number of candidate fragments per bp of starts at every locus. This
  is a design choice that gives every origin the same exposure and makes $\lambda$ (below) well
  defined. It is not an assumption about the sample; equal *real* signal is a separate,
  optional assumption (section 3).

$N_{\mathrm{geom}}(x)$ and $N(x)$ are therefore set by us. Away from chromosome ends,
$N_{\mathrm{geom}}(x)$ has mean $F \cdot o / \text{step}$ ($o$ = number of simulated
orientations). It is exact at every base when `step` divides $F$ (e.g. $70, 120, 170$ at step 10);
otherwise it alternates between $\lfloor F/\text{step} \rfloor\,o$ and
$\lceil F/\text{step} \rceil\,o$ along the locus (e.g. 17 and 18 for $F = 175$, step 10). Where the
reference has no non-ACGT bases within $F - 1$ bp of $x$ (everywhere on gapless T2T chromosomes),
$N(x) = N_{\mathrm{geom}}(x)$; near reference `N` gaps, $N(x) < N_{\mathrm{geom}}(x)$.

**Measured by the simulation**

The outcome of every simulated fragment, hence $C$, $E$, $E_u$ (at locus resolution), $W$, $B$,
$U$: a placement kernel from origins to destinations under the fixed parameters.

- At $c \in [2, 30]$ this is an exact census of the aligner's kept placements on the simulated
  fragments: `bowtie2` is deterministic per read, and its random tie-breaking only affects pairs
  with MAPQ 0–1. Default 3-stage pre-filtering exploits two invariants in this regime:
  1. Any pair with $\ge 2$ exact 0-mismatch concordant occurrences in the reference genome is
     guaranteed to receive $\mathrm{MAPQ} \le 1$ and is placed directly into $B$ without running
     `bowtie2`. (On ultra-dense simple repeats, ~0.001% of pairs where `bowtie2` `-D 15` fails
     concordant pairing shift from $U$ to $B$; $C, W, E, N$ are unaffected.)
  2. Any pair whose single-end mates both align to their origin with `AS:i:0` and no `XS:i`
     secondary-hit tag receives $\mathrm{MAPQ} \ge 30$ (almost always 42) at its origin and is
     placed directly into $C$.
- At $c \in \{0, 1\}$ (requires `--no-prefilter`), each tied fragment's placement is one
  pseudo-random draw, so $C$ and $E$ carry binomial tie-breaking noise. Cutoffs $c > 30$ also
  require `--no-prefilter`.
- Whenever $F \le L$, mate length is $m = \min(L, F) = F$, so the simulated reads and every count
  ($N, C, E, W, B, U$) are identical across all $L \ge F$ (aligned once and shared across $L$).
- At step > 1 the simulated fragments are a systematic subsample of all starts at one phase. The
  counts are exact for those fragments but estimate the all-starts values with a phase-dependent
  error; they are unbiased only on average over phases.
- Between grid values of $F$, values are interpolated.

**Latent (never observed in real data)**

- $\mu_F(m)$: expected number of real fragments of length $F$ centred at midpoint $m = s + F/2$,
  per orientation. Define $\lambda_F(m) = \text{step} \cdot \mu_F(m)$, the expected number of real
  fragments per simulated fragment at that midpoint. It combines enrichment, copy number,
  sequencing depth and local biases.
- The true origin of each real read.
- Differences between the sample and the reference: SNPs, indels, sample copy-number changes,
  copies absent from the reference, collapsed duplications.
- Sequencing errors.
- The run's true fragment-length distribution $p_F$. It is observed only through proper pairs,
  which are truncated at `-X` and filtered by mappability.

**Modelling assumptions** (not measured; each is named where it is used):

- **A1, separability (midpoint-indexed).** $\mu_F(m) = a(m)\,p_F$: one fragment-length
  distribution across origins, with spatial intensity $a(m)$ indexed by fragment midpoint (how
  ChIP/ATAC fragments centre around binding sites or nucleosomes; indexing by 5' start $s$ instead
  would shift long-$F$ profiles by $-F/2$). Nucleosome phasing near peaks or local PCR length bias
  can break separability locally.
- **A2, local constancy.** $a(m)$ is constant over the midpoints of fragments covering a base (an
  $F$-bp window, under which midpoint and 5'-start indexing coincide), and over each origin unit
  $u$ used to split $E$. With the locus-level `bleed_matrix`, the latter means constant across a
  whole source locus.
- **A3, transfer.** A real fragment with $(s, F, o)$ is placed exactly as its simulated
  counterpart. This needs: no sequencing errors; sample = reference; real mates of length $L$
  before adapter trimming; placement independent of base qualities; orientation symmetry (the
  simulation uses `plus` only; findings section 2 supports this at $c \ge 2$); end-to-end
  alignment (soft clipping in `--local` mode would make correct placements fail at tolerance 0).

## 3. Recall and precision for one channel

Under A2 and A3, write $\lambda(y)$ for $\lambda_F$ across the fragments covering $y$. On
ACGT-complete reference sequence ($N(y) = N_{\mathrm{geom}}(y)$), the expected real coverage at
$y$ in this channel, in expectation over the tiling phase, is:

- truly from $y$ (any outcome): $\lambda(y)\,N(y)$
- truly from $y$, correct and kept: $\lambda(y)\,C(y)$
- placed at $y$ and kept but not native: $\sum_u \lambda_u\,E_u(y) + X(y)$

where $X(y)$ is kept coverage from origins that were not simulated (off the panel, or absent
from the reference). So the expected observed (kept) coverage is

$$\mathbb{E}[O(y)] = \lambda(y)\,C(y) + \sum_u \lambda_u\,E_u(y) + X(y).$$

**Recall** (of the fragments truly covering $y$, the share recovered correctly):

$$\mathrm{Rec}(y) = \frac{\lambda(y)\,C(y)}{\lambda(y)\,N(y)} = R(y).$$

$\lambda(y)$ cancels, so recall is a property of the locus. Without A2,
$\mathrm{Rec}(y) = \sum_\varphi \lambda(\varphi)\,\mathbb{1}[\varphi\ \text{correct, kept}] / \sum_\varphi \lambda(\varphi)$
over the fragments covering $y$, and $R(y)$ is its $\lambda$-uniform case.

**Near reference `N` gaps ($N(y) < N_{\mathrm{geom}}(y)$).** A real sample has physical A/C/G/T
DNA across an assembly gap, so real fragments spanning from $y$ into the gap are still generated
($\lambda(y)\,N_{\mathrm{geom}}(y)$ total) and fail to align concordantly against reference `N`s.
Because `N`-overlapping starts are excluded from $N(y)$, $R(y) = C(y)/N(y)$ is conditional on ACGT
reference mates and overstates physical recovery within $F - 1$ bp of an `N` block (for example,
$R(y) = 1$ when only one-sided ACGT fragments were simulated, even though real coverage drops by
$N(y)/N_{\mathrm{geom}}(y)$). Unconditional physical recall is
$R_{\mathrm{phys}}(y) = C(y)/N_{\mathrm{geom}}(y) = R(y)\,N(y)/N_{\mathrm{geom}}(y)$; bases with
$N(y) < N_{\mathrm{geom}}(y)$ should use $R_{\mathrm{phys}}(y)$ or be masked. On gapless T2T
assemblies $N(y) = N_{\mathrm{geom}}(y)$ everywhere.

**Precision** (of the kept coverage at $y$, the share that is native):

$$\mathrm{Prec}(y) = \frac{\lambda(y)\,C(y)}{\lambda(y)\,C(y) + \sum_u \lambda_u\,E_u(y) + X(y)}.$$

"Native" means: from a fragment that truly covers $y$ and was placed correctly. A fragment
shifted within its own locus beyond `--tolerance` whose placed span still covers $y$ is counted in
$E$, not $C$, so at tolerance 0 such shifts count against both recall and precision. For broad
marks, a looser definition of "correct" (a positive tolerance, or span overlap) may suit better.
With tolerance > 0 the scorer adds correct fragments over the *simulated* span rather than the
placed one, which differs by at most the tolerance.

**Equal signal, complete panel** ($\lambda_u = \lambda(y)$ for all $u$, and $X = 0$):

$$\mathrm{Prec}_{\mathrm{eq}}(y) = \frac{C(y)}{C(y) + E(y)} = \frac{R(y)}{R(y) + e(y)}.$$

Because $\lambda$ is defined per simulated fragment, this does not require origins to have the
same $N$: $N(y)$ cancels between $R$ and $e$. With the $1/2$ pseudocount,
$1/(1 + 2^{-\ell}) = (C + 1/2)/(C + E + 1)$, which tends to $\mathrm{Prec}_{\mathrm{eq}}$ as the
pseudocount $\to 0$. Where $E = 0$, $\ell = \log_2(2C + 1)$ is a floor that reflects how much was
simulated (more for longer $F$ or smaller step), not the true odds.

**Unequal signal or copy number.** Let $\bar\rho(y) = \sum_u \lambda_u E_u(y) / (\lambda(y)\,E(y))$,
the $E$-weighted mean ratio of source intensity to the intensity at $y$ (reflecting both ChIP mark
enrichment and sample copy number). With $X = 0$:

$$\mathrm{Prec}(y) = \frac{R(y)}{R(y) + \bar\rho(y)\,e(y)}, \qquad
\log_2\text{-odds} = \log_2\frac{C(y)}{E(y)} - \log_2\bar\rho(y).$$

A single source, or several sharing one ratio $\rho$, gives $\bar\rho = \rho$.

## 4. Which way departures from the simulation push

| departure | effect on real recall vs $R$ | effect on real precision vs $\mathrm{Prec}_{\mathrm{eq}}$ |
|---|---|---|
| sequencing errors (random per read) | lower, in expectation | lower, in expectation |
| sample variants vs reference (fixed per locus) | usually lower at the mutated locus (can rise at higher $c$ if a variant diverges a paralog) | lower at destinations the variant makes more similar |
| reference `N` gaps within $F - 1$ bp ($N < N_{\mathrm{geom}}$) | lower by $N(y)/N_{\mathrm{geom}}(y)$ (none on gapless T2T references) | none |
| real reads longer than the simulated $L$ (e.g. $L$ rounded down) | higher | usually higher |
| $L$ derived from adapter-trimmed lengths (trimming counted twice) | higher | usually higher |
| fragments longer than `-X` (never proper pairs) | lower (recall 0 for them; similar at every locus) | none |
| origins outside the panel, $X > 0$ | none | lower |
| copies in the sample but collapsed in the reference | none | lower; invisible to any reference simulation |
| copy in the reference but absent from the sample ($\lambda_u = 0$) | none | higher |
| sources more strongly marked or higher-copy than $y$ ($\bar\rho > 1$) | none | lower |
| sources less strongly marked than $y$ ($\bar\rho < 1$) | none | higher |
| $\lambda$ not constant within a fragment span (sharp peaks) | either | either |
| aligner seed heuristics, MAPQ thresholds | either, small | either, small |

Consequences:

- **$R$ is not a bound on real recall under recommended practice.** Errors, variants, reference
  `N` gaps and long fragments push real recall below $R$; rounding $L$ down pushes it above. $R$
  is an estimate whose biases have opposite signs.
- **$\mathrm{Prec}_{\mathrm{eq}}$ is a reference point, not a bound.** It is an upper bound only
  with respect to omitted sources ($X \ge 0$) and, in expectation, sequencing errors.
- **Errors and variants differ.** Errors are random per read and average out over reads.
  Variants act on every read from a locus, so their effect at one locus does not average out and
  can be large. Neither can break a tie between reference copies that are identical over the
  read: alignment is against the reference, so a mismatch in the read hits both copies equally. A
  mismatch against identical copies can only move a read towards another copy's allele or leave
  the tie intact; precision can rise only through aligner heuristics, MAPQ thresholds, a variant
  that diverges an already non-identical paralog, or a copy missing from the sample.

## 5. Combining fragment and read lengths for a run

Two different estimands:

- **Base level** (per-base tracks): the probability that a real fragment covering $y$ maps back.
  Fragments of length $f$ cover $f$ bases, so they weigh in proportion to $p(f)\,f$.
- **Fragment level** (per-locus summaries and section 7): the share of a locus's real fragments
  that map back. Fragments weigh in proportion to $p(f)$.

**Consistent projection onto an unevenly spaced grid.** Suppose $R(f)$ and $e(f)$ are interpolated
linearly between grid points $F_1 < \dots < F_K$ with hat basis functions $h_k(f)$
($\sum_k h_k(f) = 1$ on $[F_1, F_K]$). Integrating against a run's fragment-length density $p(f)$
gives two normalized weight vectors:

$$w_k = \frac{\int p(f)\, h_k(f)\, df}{\int p(f)\, df}, \qquad
v_k = \frac{\int p(f)\, f\, h_k(f)\, df}{\int p(f)\, f\, df},$$

where $w_k$ are **fragment weights** and $v_k$ are **coverage weights** (on an unevenly spaced
grid, $v_k$ differs from $\propto w_k F_k$ by a few per cent because the hat at 200 with
neighbours 175 and 250 has centroid 208).

To aggregate per-base counts before dividing while matching the hat-interpolated coverage weights
$v_k$ exactly, define **grid count weights**

$$u_k = \frac{v_k / F_k}{\sum_{j=1}^K v_j / F_j} \qquad \left(\sum_{k=1}^K u_k = 1\right),$$

and form weighted counts:

$$\tilde C(y) = \sum_{k=1}^K u_k C_{F_k}(y), \quad \tilde N(y) = \sum_{k=1}^K u_k N_{F_k}(y), \quad \tilde E(y) = \sum_{k=1}^K u_k E_{F_k}(y),$$

$$R_p(y) = \frac{\tilde C(y)}{\tilde N(y)}, \qquad e_p(y) = \frac{\tilde E(y)}{\tilde N(y)}, \qquad
\ell_p(y) = \log_2\frac{\tilde C(y) + 1/2}{\tilde E(y) + 1/2}.$$

Away from gaps and chromosome ends where $N_{F_k}(y) = c_0 F_k$ (exact when `step` divides every
$F_k$), $u_k N_{F_k}(y) \propto v_k$, so $R_p(y) = \sum_k v_k R_{F_k}(y)$ holds **identically**,
while near edges or `N`s each channel is automatically weighted by its realized denominator
$N_{F_k}(y)$. Normalising $\sum_k u_k = 1$ keeps $\tilde C$ and $\tilde E$ on the count scale of a
single channel, so the $1/2$ pseudocount keeps its meaning. Never average $\ell$ across channels.

**Fragments longer than the largest $F$** (= `-X`) never align as proper pairs. Either keep their
coverage share in the denominator, with zero kept, or state that recall is conditional on
$F \le X$. The loss is nearly the same at every locus within a single run, so it affects absolute
recall within that run; between runs with different insert distributions (e.g. ChIP vs. Input),
truncation shares can differ and are absorbed by run-wide depth normalization. Fragment-length
quantiles measured from proper pairs are themselves truncated at `-X`, so the real tail is larger
than they show.

**Read lengths.** Whenever $F_k \le L$, mate length is $\min(L, F_k) = F_k$, so all counts are
identical across $L \ge F_k$. Across all $F_k$, $N_{F_k,L}$ does not depend on $L$ (except near
non-ACGT bases), so summing $\tilde C_L, \tilde N_L, \tilde E_L$ with read-length shares $q_L$
($\sum_L q_L = 1$) is equivalent to weighting $R_{p,L}$ by $q_L$. If $L$ and $F$ are dependent,
project their joint density $p(L, f)$. Derive $L$ from read lengths **before adapter trimming**
(after quality trimming only): the simulation already shortens mates of fragments with $F < L$ to
$F$, so deriving $L$ from adapter-trimmed lengths counts that trimming twice and biases $L$
downward. Unequal R1 and R2 lengths are not modelled.

## 6. Estimating signal and enrichment from BAM pileups

From the random sub-panels ([simulation_findings.md](simulation_findings.md), section 7), with
error-free reads at $c \ge 2$:

- **Within-panel precision is close to 1 by construction.** Only 0.03–0.09% of (base, $F$) cells
  have $E > 0$; the largest per-base $e$ is 0.12 at $L = 50$ and 0.02 at $L = 150$. At $c \ge 2$,
  mappability on reference-matched sequence is primarily a **recall (loss)** problem rather than
  an intra-panel confusion problem.
- **Most misplaced fragments land off the panel.** Of the misplaced kept fragments from the
  sub-panel loci, 85–87% (at $c = 0$) and 94–97% (at $c = 2$) land outside the panel. Those sites
  resemble the panel loci, so reverse flow $X(y)$ from unsimulated repeats/TEs or collapsed copies
  can be of comparable size and is not measured unless those origins are included. Real precision
  is therefore governed mainly by $X$, sequencing errors and sample variants.

When precision is high ($E_p(y) + X(y) \approx 0$), under A1–A3 the expected kept pileup of run $r$
(with library weights $u_{r,k}$ and read-length distribution $q_r$) satisfies
$\mathbb{E}[O_r(y)] \approx \alpha_r(y)\,\tilde C_r(y) = \alpha_r(y)\,\tilde N_r(y)\,R_r(y)$,
where $\alpha_r(y) = \text{step}\cdot a_r(y)$ is proportional to local fragment density.

**Two-sample enrichment (ChIP vs. Input).** ChIP and Input libraries frequently have different
read lengths and fragment-length distributions — for instance, short-insert Input ($L = 60$,
median $F \approx 90\text{ bp}$) paired with longer-insert ChIP ($L = 150$, median
$F \approx 260\text{ bp}$). Near the edge of a paralog or repeat, longer ChIP fragments rescue
more often than shorter Input fragments ($R_{\mathrm{ChIP}}(y) \gg R_{\mathrm{In}}(y)$). Under
**no true biological enrichment** ($\alpha_{\mathrm{ChIP}}(y) / \alpha_{\mathrm{In}}(y) = d$, the
genome-wide depth ratio), the uncorrected pileup ratio has expectation

$$\frac{\mathbb{E}[O_{\mathrm{ChIP}}(y)]}{\mathbb{E}[O_{\mathrm{In}}(y)]}
\approx d \cdot \frac{\tilde N_{\mathrm{ChIP}}(y)\,R_{\mathrm{ChIP}}(y)}{\tilde N_{\mathrm{In}}(y)\,R_{\mathrm{In}}(y)},$$

producing false-positive enrichment peaks wherever $R_{\mathrm{ChIP}}(y) > R_{\mathrm{In}}(y)$
(and false depletions in the reverse case). Unbiased enrichment estimation at base $y$ therefore
requires normalizing **each** run by its own library-specific recall (and mean fragment length
$\bar F_r \propto \tilde N_r$):

$$\hat\theta(y) = \frac{1}{d}\,\frac{O_{\mathrm{ChIP}}(y) / \tilde C_{\mathrm{ChIP}}(y)}{O_{\mathrm{In}}(y) / \tilde C_{\mathrm{In}}(y)}
\propto \frac{O_{\mathrm{ChIP}}(y) / R_{\mathrm{ChIP}}(y)}{O_{\mathrm{In}}(y) / R_{\mathrm{In}}(y)},$$

and restricting calls to bases where **both** runs have adequate recall:
$\min\!\big(R_{\mathrm{ChIP}}(y),\, R_{\mathrm{In}}(y)\big) \ge r_{\min}$.

**Patching measurable segments and pileup uncertainty.** Suppose a paralog or CNV locus is
quantified by patching together its measurable subset
$S = \{y \in \text{locus} : \min(R_{\mathrm{ChIP}}(y), R_{\mathrm{In}}(y)) \ge r_{\min}\}$.

- **Pooled vs. base-average estimation.** Dividing $O_r(y)$ by small $R_r(y)$ inflates variance by
  $1/R_r(y)^2$. When true intensity $\alpha_r(y) \equiv \alpha_r(S)$ is approximately constant
  across $S$ (e.g. a broad histone mark over a domain or gene body), pooling exposure across $S$,

  $$\hat\alpha_{r,\mathrm{pool}}(S) = \frac{\sum_{y \in S} O_r(y)}{\sum_{y \in S} \tilde C_r(y)}
  = \frac{\sum_{y \in S} \tilde C_r(y)\,[O_r(y)/\tilde C_r(y)]}{\sum_{y \in S} \tilde C_r(y)},$$

  weights each base by its recoverable exposure $\tilde C_r(y)$ and avoids variance blow-up near
  $r_{\min}$ (whereas $\frac{1}{|S|}\sum_{y \in S} O_r(y)/\tilde C_r(y)$ estimates the spatial mean
  when $\alpha_r(y)$ varies across $S$, at higher variance).
- **Effective sample size (autocorrelation).** Do not treat $\sum_{y \in S} O_r(y)$ as a Poisson
  count: a single kept fragment overlapping $S$ by $b_\varphi \le \min(F, |S|)$ bases adds
  $b_\varphi$ to the base-coverage sum, creating variance inflation of order $\bar b_S$. If $M_{r,S}$
  is the number of deduplicated kept fragments overlapping $S$ (either counted directly from the
  BAM or approximated from the pileup by
  $M_{\mathrm{eff},r}(S) \approx \big(\sum_{y \in S} O_r(y)\big) / \bar b_{r,S}$, with
  $\bar b_{r,S}$ the mean overlap of kept fragments with $S$, $\approx \bar F_r$ on segments much
  longer than $\bar F_r$), then under Poisson fragment arrivals the relative standard error of
  $\hat\alpha_{r,\mathrm{pool}}(S)$ is approximately $1/\sqrt{M_{\mathrm{eff},r}(S)}$ (and
  $\sqrt{1/M_{\mathrm{eff},\mathrm{ChIP}}(S) + 1/M_{\mathrm{eff},\mathrm{In}}(S)}$ on the
  log-enrichment ratio, plus biological overdispersion $\phi$ across replicates). Rescued segments
  with low recall or short span $|S|$ therefore carry wider confidence intervals automatically
  through smaller $M_{\mathrm{eff},r}(S)$.

## 7. Towards deconvolving $\lambda$ (kernel inversion)

A research direction for partially confused windows, not a validated estimator.

- **Units: fragment counts.** Assign each simulated fragment to an origin window by its true
  midpoint $m_\varphi = s + F/2$ and, if kept, to a destination window by its placed midpoint.
  Define $K_{ww'}$ = (simulated fragments from $w'$ kept with placed midpoint in $w$) / (simulated
  fragments from $w'$), counting correct and misplaced fragments alike. Correct fragments and
  same-window misplacements fall on the diagonal; the midpoint convention avoids spill-over of
  correct fragments into neighbouring windows.
- **Observation model.** $O_w$ = real kept (deduplicated) fragments with placed midpoint in $w$,
  and $\mathbb{E}[O_w] = \sum_{w'} K_{ww'} \Lambda_{w'} + X_w$, with $\Lambda_{w'}$ the expected
  number of real fragments originating with midpoint in $w'$. Use a Poisson likelihood on these
  counts, or a negative binomial for biological variation and residual PCR duplicates (not summed
  per-base coverage).
- **Fragment and read lengths.** Because A1 is indexed by fragment midpoint, $\Lambda_{F,w'} = p_F \Lambda_{w'}$
  holds directly without extra boundary-flatness assumptions, giving $K = \sum_k w_k K_{F_k}$ with
  **fragment weights** $w_k$ (not coverage weights), and likewise over $L$ with $q_L$.
- **Identifiability** depends on the column structure of $K$, not on $R$ alone. At $c \ge 2$
  (error-free) $K$ is essentially diagonal and the inversion reduces to
  $\hat\Lambda_w = O_w / K_{ww}$; windows with $K_{ww} \approx 0$ are not identified. At $c = 0$
  (with `--no-prefilter`), identical copies split their fragments evenly through random
  tie-breaking, their columns are nearly collinear, and only $\Lambda_w + \Lambda_{w'}$ is
  identified. A window with low $R$ can still be informative if its fragments land somewhere
  distinguishable. Where columns are collinear, report the identifiable combinations (e.g. sums
  over copies), not per-window values.
- **Omitted sources.** $X_w$ is an unmodelled column; leaving it out biases $\hat\Lambda$ upward
  at the destinations it feeds.
- **Needs a new output**: a per-window kernel. `bleed_matrix` (locus pairs, fragment counts)
  supports only locus resolution and needs A2 across each whole source locus.

## 8. Open points

1. Error and variant models, so that $R$ and precision become calibrated under sample-vs-reference
   divergence and sequencing error rather than reference-exact baselines.
2. Off-panel sources: simulate destination sites in `misplaced_sites` (or repetitive/TE families
   and pseudogenes) as extra origins to estimate $X(y)$.
3. Per-window midpoint kernel output for section 7.
4. Phase sensitivity of coarse steps (only one phase per step has been tested).
5. Whether "correct" should allow shifts within a locus (or fractional span overlap) for broad
   marks.
6. Sensitivity of two-sample recall normalization and kernel inversion to local violations of A1
   (e.g. different nucleosome/fragment-size distributions at peaks vs. background).
