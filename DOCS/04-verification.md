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

## 8. Pipeline integration

Our duplication/loss pipeline script (`duploss-sim.sh --upto true --simphy-bin bin/simphy-x`) produces a
`true-genetrees/` and `species-tree/` layout identical to the run with the shipped binary
(checked with `diff -r` on a 10-taxa × 5-loci × 2-replicate run).
