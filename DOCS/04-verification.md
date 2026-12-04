# simphy-x — verification

All numbers below were measured on the development machine (16 cores, glibc 2.39,
GSL 2.7.1, MPFR 4.2.1) on 2026-09-11. Scripts live in `tests/`.

## 1. Oracle

`upstream/SimPhy/bin/simphy_ref` is SimPhy v1.0.2 built from the upstream tag with the
system libraries. Its output is byte-identical to the official SimPhy 1.0.2 Linux release `simphy_lnx64` on both
command styles we use (multispecies coalescent and duplication/loss pipelines).
Build it with `make oracle` (after `git submodule update --init`).

## 2. Byte-exact compat mode — `tests/verify_compat.sh`

Runs 28 command lines through the oracle and through `simphy-x` (`-XM compat`, default) with
the requested thread counts, and compares:

* every file under the output directory except `*.command`, `*.params`, `*.db`: `diff -r`
  (species/locus/gene trees, `.mapsl`/`.maplg` mappings, `bounded_locus_subtrees.out`,
  `stats.txt`);
* `*.params`: identical except the "Output files prefix" line (it contains the directory name);
* `*.db`: identical table contents (SQLite files themselves embed the library version);
* exit codes (error paths included);
* with `SX_CHECK_STDOUT=1`, the program text after the banner separator (verbosity 0–4;
  the output-directory name is normalised).

Cases: MSC pipelines (fixed and sampled parameters, 500 taxa × 50 loci), outgroup + several
individuals per species + time units + node labels + stats, SSA species trees (with/without
outgroup), sampled tree origin, all rate-heterogeneity layers, GDL pipelines (mappings, labels,
two individuals), HGT with both receptor-choice modes, gene conversion, genome-wide priors with
dependent sampling units, minimum-leaves settings (error path), generation-time units, fixed
Newick species trees (plain, with per-node Ne and individual counts, with GDL+HGT), Nexus
species-tree files (`-SR`, plain and with `[&pop_size, n_ind, u_mult]` comments, verbosity 4),
fixed locus trees (`-L`, duplication and loss nodes, per-leaf individual counts, gene-tree
rate heterogeneity, labels), Nexus locus-tree files (`-LR`, two replicates over three trees,
generation time 2). The inputs live in `tests/inputs/`.

Result: **28/28 identical (files and stdout) with 1, 4 and 16 threads**, also with the
dynamically linked build `bin/simphy-x-dynamic`. Larger checks: GDL 200 taxa × 20 and
× 100 loci identical to the oracle (1 and 16 threads), MSC 10 000 taxa × 100 loci identical.

## 3. Fast-mode numerics — `tests/unif_test.c`

* 279 (i, o, t/Ne) combinations with Ne = 2.9e8, i ≤ 120, o ≤ 60, t/Ne from 1e-6 to 5:
  uniformisation vs 2048-bit MPFR Tavaré series, worst relative error 2.6e-10.
* forward transport of lineage-count distributions (fmax = 40): worst relative error 1e-14.
* endpoint-conditioned bridge sampler: 200 000 paths for (i=30, o=12, T/Ne=1e-3); the
  empirical quantiles of the first waiting time agree with the exact conditional CDF within
  Monte-Carlo tolerance.

`tests/bridge_vs_inversion.c` compares the bridge sampler with SimPhy's own sequential CDF
inversion (double attempt + 512-bit MPFR redo, the exact compat logic) on fixed parameters
using Kolmogorov–Smirnov statistics on every waiting time and on the total (5000 paths each):
4 of 5 configurations agree (max KS ≤ 0.038, critical 0.039); (i=40, o=20, T/Ne=1e-3) does
not (KS 0.073). `tests/bridge_exact_test.c` then tests each sampler separately against the
**exact** marginal CDF of the j-th coalescence time P(τ_j ≤ x) = Σ_{k≤i−j} P_{i,k}(x)P_{k,o}(T−x)
/ P_{i,o}(T) at 2048 bits: the bridge sampler passes for every j (KS ≤ 0.016, n = 5000–20000),
SimPhy's sampler fails for every j; splitting SimPhy's paths by the code path that produced
them shows the MPFR redo is correct (KS 0.040) and the accepted double-precision attempts are
wrong (KS 0.98, ~8 % of paths). `tests/simphy_cdf_check.c` shows SimPhy's MPFR CDF formula is
exact and its double CDF is ±inf in that regime. See 01-reference-analysis.md §7.

## 4. Fast mode vs SimPhy statistically — `tests/verify_fast.py`

Same command line in both modes, many loci; per-locus (leaves, duplications, losses) and
per-gene-tree (extra lineages, height in coalescent units, total length, cherries, Newick
height/length in substitution units) statistics compared with two-sample KS and chi-square
tests, Bonferroni-corrected at 1 %.

Important design point: statistics that depend on replicate-level random effects (species
tree height and topology, lineage-specific rate multipliers drawn once per replicate from a
gamma with a lognormally sampled shape) make the pooled loci non-independent, so the test must
either sample many species trees or fix the species tree (`--stree`) and the replicate-level
rates (`--simple-rates`).

Results (GDL, dup 2.05e-10, loss 0.1×, Ne 2.9e8, 1000 loci per side):
* 200 species trees × 5 loci: 11/11 pass.
* fixed 20-taxon tree, no replicate-level rate heterogeneity, 20 × 50 loci: 11/11 pass;
  means agree to < 1 % (e.g. gene total length 14.61 vs 14.62, extra lineages 104.6 vs 102.9).
* MSC only (no duplications), fixed 20-taxon tree, 20 × 50 loci: 8/8 pass (extra lineages 57.33 vs 57.34).
* paired diagnostic with identical species *and* locus trees (fast mode with exact vs with
  SimPhy's own count probabilities): all statistics identical (p = 1.0), i.e. the
  lineage-count sampling is equivalent to SimPhy's.
* SimPhy's double-precision count probabilities were logged on a run (24 308 evaluations) and
  compared with exact values: the ones used for sampling are exact; in the bottom-up pass
  1 433 evaluations return 0 and 1 866 have > 1e-6 relative error, all at probabilities below
  1e-11, i.e. without practical effect.

## 5. Performance (wall time / peak RSS)

| case | SimPhy 1.0.2 | simphy-x compat, 16 thr | simphy-x fast, 1 thr | simphy-x fast, 16 thr |
|---|---|---|---|---|
| GDL 200 taxa × 20 loci | 14.6 s / 24 MB | 3.5 s / 12 MB | 0.96 s / 29 MB | — |
| GDL 200 taxa × 100 loci | 78 s | 8.6 s / 20 MB | 1.97 s / 19 MB | 0.42 s / 222 MB |
| GDL 500 taxa × 20 loci, dup ≈ 3 copies (≈ 1000-leaf gene trees) | ≈ 140 s (extrapolated) | 13.5 s / 46 MB | 1.88 s / 34 MB | 0.76 s / 158 MB |
| MSC 10 000 taxa × 100 loci | 2.2 s / **1.58 GB** | 0.78 s / 23 MB | — | 0.25 s / 117 MB |
| GDL 2000 taxa × 3 loci (dup 6e-11) | aborts after 5.2 s / 495 MB ("MPFR out of precision") | aborts identically, 33 MB; with `-XR 1`: completes in 9.9 s / 44 MB (2 inversions needed > 512 bits) | — | completes, 7 MB |

Compat mode's remaining sequential part (species/locus trees, count sampling, the
double-precision attempts, pair choices) is 2.5–3 s of the 200×100 run; everything else is the
MPFR chains, which are distributed per chain over the workers. Fast mode has no sequential
part beyond the species trees; its 16-thread numbers on 20–100 loci are limited by the
per-locus granularity (few loci per thread).

## 6. Exactness of later versions against release 1.0.0

Release 1.0.0 fixed the output of both modes: data sets were made with it. Every later change
has to leave each output byte as it was. Four things check that.

**Identity harness, `tests/verify_identity.py`.** A matrix of commands is run by a reference
binary (the release) and by the candidate at 1, 4 and 8 threads; every output file, the program
text and the exit code are compared byte for byte (`.db` by table content). The matrix has the
28 command lines of `verify_compat.sh` in both modes, the duplication and loss recipe of the
large data sets from 20 to 100,000 species with several seeds and option variants (`-rg`,
`-si`, `-rs`, population sizes from 2e5 to 1e9, high duplication rates, transfers and gene
conversion), runs without duplications up to 500,000 species, the two diagnostic switches, and
range cases for `-XL`: several tilings of the loci, at varying thread counts, must reproduce
the files of the one-command run. Tiers `quick`, `full` (to 20,000 species with duplications)
and `big` (50,000 and 100,000). Result for this version: all 134 cases identical (384 candidate
runs, 11,854 files, 26 tilings).

**What the harness cannot see.** A lineage-count probability reaches the output only through
a comparison with a random number, so a change in its last bits almost never changes a file.
Two deliberately wrong builds pass all 127 cases of the `full` tier: one with the truncation
threshold of the transport at 1e-20 instead of 1e-60, one whose lean series drops terms up to
2^-40 of a sum. Identical files therefore do not show that the numbers are the same. The next
two checks do.

**Self-checking build, `make selfcheck`.** `bin/simphy-x-selfcheck` computes every
lineage-count vector again with the function of release 1.0.0 and every result of a lean
series with the release loop, compares all entries bit for bit (the entries that are no longer
stored included) and aborts on the first difference. It can run any fast-mode command, also
as the candidate of the harness. Result: no difference over the `full` tier (3,185 locus
trees, 153 million vector entries, 14.6 million series, none of which the lean code declined)
and at 50,000 and 100,000 species (24 locus trees, 44 million vector entries, 4 million
series).

**Unit comparisons with the release code** (all run by `make check`):

* `tests/lean_test.c`: the lean series against the release loops on random parameters, bit
  for bit, whenever the lean code accepts. It finds the second wrong build above in 1,108 of
  2,000 cases.
* `tests/f8_test.c`: the integer formatting of branch lengths against `printf("%.8f")`: random
  bit patterns over all exponents, ties of the eighth decimal, carries, subnormals, powers of
  two and ten and their neighbours. 5.05 billion values, no difference.
* `tests/compat_mpfr_test.c`: the compat-mode MPFR sampler against its release form (kept in
  the test), bit for bit, the out-of-precision path included. 3,000 cases, no difference.

A numeric change is accepted only if the self-checking build and these tests pass; the harness
alone is not enough.

**The oracle is not fully deterministic.** SimPhy 1.0.2 itself occasionally crashes or exits
with an error on three of the 28 cases of `verify_compat.sh` (fixed locus trees and annotated
species trees): in 60 runs each, `nexus_ltree_gt` failed 3 times, `nexus_ltree` 3 times and
`fixed_msc_annot` once. `make check` then reports these cases as different although SimPhy-X
is not involved; run it again.

## 7. Performance at large sizes

Duplication and loss recipe of the large data sets (`-sb f:0.000000005 -st ln:21.25,0.2
-sp f:45500000 -lb f:2.0466e-10 -ld f:2.0466e-11`, fast mode), on a 24-thread desktop that
other jobs shared (2026-12-04). CPU seconds / wall seconds / peak memory; the output of the
two versions is identical in every row.

| case | release 1.0.0 | this version |
|---|---|---|
| 50,000 species × 100 loci, 8 threads | 748 / 138 / 1.82 GB | 97 / 13.0 / 0.82 GB |
| 100,000 species × 100 loci | 1,991 / 464 / 2.80 GB (6 threads) | 213 / 28.3 / 1.71 GB (8 threads) |
| 200,000 species × 40 loci, 3 threads | 3,097 / 1,415 / 3.49 GB | 139 / 56 / 1.55 GB |
| 200,000 species × 100 loci, 8 threads | — | 418 / 57 / 3.47 GB |
| 500,000 species × 1,000 loci, 10 threads | about 14 thread-minutes per locus (stopped after 240 loci) | 11.7 CPU seconds per locus, 26 min for 950 loci, peak 12 GB (in ranges of 50 loci, before the memory changes) |

Without duplications (8 threads, a 16-thread laptop): 100,000 species × 100 loci 18.3 / 2.6 /
0.55 GB against 8.2 / 1.6 / 0.29 GB; 500,000 species × 16 loci 19.9 / 3.6 / 2.71 GB against
6.5 / 1.6 / 1.45 GB.

Three things changed in fast mode. The lineage-count vectors of a bounded subtree are
convolved, stored and transported over the states that can be occupied (a few tens) instead of
one state per gene leaf below the node, which removes a cost quadratic in the family size.
The two uniformisation series no longer take a logarithm of every entry at every step to find
where to stop. And one slow locus no longer stalls the others: loci are still written in
order, but all threads stay busy. The cost of a locus is now linear in its size, about 11
microseconds per node of a bounded subtree. Without duplications two thirds of the time was
the conversion of branch lengths to text; it is now done in integers. In compat mode the MPFR
sampler keeps the terms that do not depend on the evaluation time (200 taxa x 20 loci with
duplications: 16.6 to 9.0 CPU seconds).

Peak memory is the tree arrays of the loci in flight, about 0.4 KB per gene leaf of each.

## 8. Fast mode against compat mode at 1,000 to 10,000 species — `tests/verify_fast_large.py`

§4 compared the modes at 20 taxa. This section does it at the sizes of the large data sets,
with their duplication and loss recipe (`-sb f:0.000000005 -sd f:0 -st ln:21.25,0.2 -so f:1
-si f:1 -sp f:POP -su ln:-21.9,0.1 -hh f:1 -hs ln:1.5,1 -hl ln:1.551533,0.6931472 -hg ln:1.5,1
-lb f:2.0466e-10 -ld f:2.0466e-11 -lt f:0`, POP for 25 % ILS: 47,300,000 at 1,000 species,
45,600,000 at 5,000, 45,500,000 at 10,000, 46,100,000 at 20,000), 1,000 loci per mode and size.
Binary: the static build of a3da9d2 (same output as release 1.0.0), on a 24-thread desktop,
2026-12-04.

**Design.** The loci of one replicate share the species tree and the rates drawn once per
replicate (`-su`, the `-hs` multipliers of the species branches, the `-hl` gamma shape). Loci
pooled from one replicate are therefore not independent draws of the recipe, and the two modes
draw different species trees. We fix these effects and give the same ones to both modes. For each
size, one locus of the recipe was simulated in fast mode (`-cs 9644 -od 1`). Its species tree was
written to a Nexus file with a `[&u_mult=]` multiplier on every node, drawn from
Gamma(α_s, 1/α_s) with the α_s of that replicate (3.584269); `-su` and `-hl` were fixed at the
values of that replicate (3.197305e-10 and 4.309223). Both modes then read the file with `-SR`
and simulate 1,000 loci with `-cs 4242`. The gene-family multiplier (from the fixed `-hl`
shape), the `-hg` shape of each gene tree and everything below are still drawn per locus.
Given the fixed tree and rates, the loci of a run are independent and identically distributed,
so the tests below are valid. This is also the situation of a data set: one species tree, 1,000
gene families. `SIMPHY_MAXIT=2000000000` is needed to read trees of this size and
`SIMPHY_MAXLEAVES=20000000` as in the recipe. Both modes wrote back the species tree byte for
byte as the recipe had simulated it.

**Statistics,** one value per locus (`-rg 1`): locus-tree leaves, duplications and losses; the
gene tree's extra lineages, height in coalescent units and total length (from the database,
which includes the root branch); from the Newick gene tree: height, length and cherries; the
fractions of species with 0, 1 and ≥ 2 gene copies and the largest number of copies of one
species; the fraction of species-tree clades found whole in the gene tree (a clade, restricted
to the species present in the family, counts if it has at least two species and not all the
copies; it is found whole if all gene copies of its species form one clade of the gene tree);
and the distribution of copies per species, pooled over species and loci. KS tests for
continuous values, chi-square for counts (on the values when there are at most 30 of them, else
on 20 bins at the pooled quantiles). Copies of different species in one family are not
independent, so the pooled distribution is tested with the chi-square statistic against its
distribution under 2,000 random reassignments of whole loci to the two modes. 15 tests per size,
Bonferroni-corrected at 1 % (threshold 6.7e-4).

**Results.** Each cell gives the p-value, then the mean in compat and in fast mode. Counts and
lengths are per locus; "subst." means substitutions per site.

| statistic | test | 1,000: p | 1,000: compat / fast | 5,000: p | 5,000: compat / fast | 10,000: p | 10,000: compat / fast |
|---|---|---|---|---|---|---|---|
| locus-tree leaves | chi2 | 0.719 | 1,931 / 1,988 | 0.704 | 9,722 / 9,902 | 0.457 | 19,594 / 19,893 |
| duplications | chi2 | 0.188 | 77.2 / 79.3 | 0.169 | 374 / 382 | 0.27 | 767 / 780 |
| losses | chi2 | 0.119 | 7.68 / 7.83 | 0.532 | 37.2 / 38.1 | 0.478 | 77.1 / 77.8 |
| extra lineages | chi2 | 0.736 | 813 / 837 | 0.176 | 3,860 / 3,933 | 0.678 | 7,698 / 7,817 |
| gene height (cu) | KS | 0.723 | 71.8 / 72.3 | 0.401 | 75.2 / 74.7 | 0.86 | 74.7 / 74.8 |
| gene total length (subst.) | KS | 0.685 | 144 / 147 | 0.0546 | 688 / 723 | 0.0378 | 1,408 / 1,475 |
| Newick height (subst.) | KS | 0.648 | 1.56 / 1.59 | 0.0428 | 2.05 / 2.19 | 0.00619 | 2.26 / 2.39 |
| Newick length (subst.) | KS | 0.648 | 144 / 147 | 0.0546 | 688 / 723 | 0.0378 | 1,408 / 1,474 |
| cherries | chi2 | 0.509 | 653 / 672 | 0.488 | 3,254 / 3,314 | 0.695 | 6,573 / 6,674 |
| species with 0 copies (fraction) | KS | 0.341 | 0.031 / 0.027 | 0.936 | 0.028 / 0.027 | 0.795 | 0.030 / 0.025 |
| species with 1 copy (fraction) | KS | 0.2 | 0.486 / 0.465 | 0.37 | 0.495 / 0.478 | 0.795 | 0.474 / 0.475 |
| species with >=2 copies (fraction) | KS | 0.0692 | 0.483 / 0.508 | 0.341 | 0.477 / 0.496 | 0.914 | 0.496 / 0.500 |
| largest copies per species | chi2 | 0.51 | 5.50 / 5.60 | 0.0698 | 6.86 / 6.94 | 0.91 | 7.54 / 7.61 |
| species clades found whole (fraction) | KS | 0.0633 | 0.396 / 0.379 | 0.398 | 0.407 / 0.394 | 0.935 | 0.393 / 0.392 |
| copies per species per family (pooled, capped at 10) | perm | 0.591 | 1.92 / 1.98 | 0.0925 | 1.93 / 1.97 | 0.795 | 1.95 / 1.98 |

No test fails at any size. The smallest of the 45 p-values is 0.0062 (Newick height at 10,000
species), ten times the threshold. Most means differ by 1–3 %. The substitution lengths and
heights differ by 5–7 % at 5,000 and 10,000 species (fast mode longer), and the small fraction
of species without a copy (about 3 %) by up to 15 % of its value. Fast mode has 2–3 % more
locus-tree leaves and duplications at all three sizes. None of this is significant.

**Follow-up runs** looked at these small trends with more power. At 1,000 species, 20,000 loci
per mode (seed 777). At 5,000 species, 2,000 loci per mode without the per-locus and
per-gene-tree rate draws (`--simple-rates`: no `-hl`, `-hh`, `-hg`), so that a
substitution length is a coalescent time times fixed rates. At 10,000 species, the full recipe
again with seed 5151.

| statistic | test | 1,000 species, 20,000 loci: p | 1,000 species, 20,000 loci: compat / fast | 5,000, simple rates, 2,000 loci: p | 5,000, simple rates, 2,000 loci: compat / fast | 10,000, seed 5151: p | 10,000, seed 5151: compat / fast |
|---|---|---|---|---|---|---|---|
| locus-tree leaves | chi2 | 0.156 | 1,925 / 1,924 | 0.379 | 9,597 / 9,629 | 0.0937 | 19,001 / 19,089 |
| duplications | chi2 | 0.246 | 76.4 / 76.4 | 0.469 | 369 / 371 | 0.0762 | 744 / 746 |
| losses | chi2 | 0.367 | 7.62 / 7.59 | 0.74 | 36.7 / 37.1 | 0.42 | 74.8 / 74.7 |
| extra lineages | chi2 | 0.672 | 811 / 810 | 0.318 | 3,813 / 3,824 | 0.424 | 7,467 / 7,503 |
| gene height (cu) | KS | 0.0576 | 71.7 / 71.7 | 0.484 | 74.4 / 74.4 | 0.828 | 74.5 / 74.5 |
| gene total length (subst.) | KS | 0.805 | 140 / 140 | 0.46 | 695 / 698 | 0.86 | 1,417 / 1,378 |
| Newick height (subst.) | KS | 0.486 | 1.53 / 1.52 | 0.612 | 1.51 / 1.51 | 0.401 | 2.29 / 2.27 |
| Newick length (subst.) | KS | 0.797 | 140 / 140 | 0.46 | 695 / 698 | 0.86 | 1,417 / 1,378 |
| cherries | chi2 | 0.326 | 651 / 650 | 0.209 | 3,212 / 3,223 | 0.0502 | 6,375 / 6,403 |
| species with 0 copies (fraction) | KS | 0.29 | 0.036 / 0.033 | 0.993 | 0.036 / 0.034 | 0.37 | 0.032 / 0.037 |
| species with 1 copy (fraction) | KS | 0.948 | 0.487 / 0.486 | 0.948 | 0.488 / 0.487 | 0.2 | 0.505 / 0.489 |
| species with >=2 copies (fraction) | KS | 0.517 | 0.478 / 0.481 | 0.612 | 0.476 / 0.479 | 0.2 | 0.463 / 0.474 |
| largest copies per species | chi2 | 0.665 | 5.50 / 5.49 | 0.88 | 6.83 / 6.83 | 0.0738 | 7.40 / 7.43 |
| species clades found whole (fraction) | KS | 0.913 | 0.399 / 0.397 | 0.481 | 0.406 / 0.404 | 0.168 | 0.420 / 0.408 |
| copies per species per family (pooled, capped at 10) | perm | 0.214 | 1.91 / 1.91 | 0.975 | 1.91 / 1.92 | 0.449 | 1.89 / 1.90 |

No test fails here either. With 20,000 loci the means agree to 0.1 % (duplications 76.45
against 76.38, locus-tree leaves 1,924.9 against 1,924.1, gene total length 140.18 against
140.14). The longer substitution lengths of fast mode at 5,000 and 10,000 species did not come
back: without rate draws the lengths agree to 0.3 % (Newick height 1.513 against 1.515), and in
the second 10,000-species run fast mode is the shorter one (1,378 against 1,417, p = 0.86).
We read them as sampling noise of the gamma rate multipliers, which make these lengths vary
by a factor of several between loci. The excess of fast-mode duplications becomes −0.1 % to
+0.4 % in the follow-up runs, inside one standard error. The fraction of species without a
copy is lower in fast mode in five of the six comparisons, by 0.001 to 0.004, with KS p-values
from 0.29 to 0.99; with 20,000 loci the difference is 0.0025 (p = 0.29).

**The ±inf defect of compat mode (§3) does not show** in any of these statistics. It concerns
the waiting times of single coalescences inside duplicated subtrees, and §3 detects it there.
Its effect on whole-tree heights, lengths and topologies is below what 1,000 to 20,000 loci can
resolve.

**-XR 1.** Compat mode did not stop with "MPFR out of precision" at any size tried. At 1,000
and 5,000 species, compat runs with and without `-XR 1` (1,000 loci each) wrote identical gene, locus
and species tree files, identical database tables and identical parameter files. The
10,000-species runs used `-XR 1`; the rescue never acted (no note on stderr), so their output
is that of plain compat mode.

**Cost** of 1,000 loci (wall time / CPU time / peak memory; fast mode with 12–16 threads):

| species | compat | fast |
|---|---|---|
| 1,000 | 59 s / 59 s / 102 MB | 2.5 s / 32 s / 102 MB |
| 5,000 | 19.5 min / 19.5 min / 1.05 GB | 11 s / 165 s / 180 MB |
| 10,000 | 1 h 48 min / 1 h 48 min / 2.9 GB (second seed: 1 h 42 min, 2.3 GB) | 25 s / 290 s / 298 MB |
| 20,000 | about 7.1 h (25.7 s per locus over the first 201 loci) / 3.3 GB (4-locus probe) | 53 s / 609 s / 503 MB |

In compat mode CPU time equals wall time at every size: it ran on one core in effect, so the
MPFR work it spreads over threads is a negligible part of the cost here and its sequential
pass is the rest. The 20,000-species compat run was started but stopped by a
reboot of the machine after 201 loci; with 7 hours for a new run it was left out, and only the
fast-mode cost is reported. Fast mode is 24× (1,000 species) to 260× (10,000 species) faster in
wall time.

**Conclusion.** On fixed species trees of 1,000, 5,000 and 10,000 species with the duplication
and loss recipe of the large data sets, fast mode and compat mode give the same distributions
of every statistic tested: 90 tests over six comparisons, none significant after Bonferroni
correction, and means within 1 % where 2,000 or more loci per mode were simulated.

**A note on `tests/verify_fast.py`.** Its Newick tokenizer drops the lengths of internal
branches, so its "newick height" is the longest pendant branch below the last opened node and
its cherry count is at most 1 per tree. These functionals are still the same in both modes, so
the comparisons in §4 are not wrong, but they are not the height and the cherries.
`verify_fast_large.py` parses the trees fully; its Newick length equals the database total
minus the root branch.

## 9. Pipeline integration

Our duplication/loss pipeline script (`duploss-sim.sh --upto true --simphy-bin bin/simphy-x`) produces a
`true-genetrees/` and `species-tree/` layout identical to the run with the shipped binary
(checked with `diff -r` on a 10-taxa × 5-loci × 2-replicate run).
