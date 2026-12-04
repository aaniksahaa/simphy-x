#!/usr/bin/env python3
"""Byte-identity harness: a candidate simphy-x binary against a reference simphy-x binary.

Every case is one command line.  The reference binary runs it once (the result is cached
in the work directory); the candidate runs it once per thread count.  Both write to an
output folder of the same name with the same argv[0], so that every file they produce,
the program text on stdout and the exit code must be identical byte for byte:

  * every file under the output folder is compared with a byte comparison;
  * `*.command` is compared after removing the value of -XT (it records the command line),
    and stdout after removing the thread count from the banner line;
  * `*.db` (SQLite) is compared by table content, because the file embeds the version of
    the SQLite library the binary was linked with.

A case in which the reference exits with an error is an error-path case: the exit code
must be the same; in compat mode stdout and the files written before the error must be
the same too (not the half-written database); in fast mode what is on disk at the moment
of the error depends on thread timing in the reference as well, so it is not compared.

Range cases check the option -XL first-last (fast mode: only these loci of every replicate).
The reference runs the command without -XL; the candidate runs it once per range of a
tiling of the loci, at varying thread counts, all into one output folder.  Every file of
the full run must then be there with the same bytes (gene trees, species tree, mappings,
.params); the files that hold one line per locus (l_trees.trees, bounded_locus_subtrees.out,
stats.txt) must be the concatenation, in locus order, of the per-range files.  -XL must be
refused in compat mode and with -OD 1.

The script exits with a non-zero status and prints IDENTITY FAILURE if anything differs.

Usage:
  tests/verify_identity.py --ref REF --new NEW --work DIR [--tier quick|full|big]
                           [-k REGEX] [--threads 1,4,8] [--ref-threads 8] [--list]

Tiers: quick (a few minutes), full (adds 5,000 and 20,000 species with duplications and
100,000 species without), big (adds 50,000 and 100,000 species with duplications and
500,000 without; meant for a machine with spare memory).
"""
import argparse, filecmp, hashlib, os, re, shutil, sqlite3, subprocess, sys, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INP = os.path.join(ROOT, "tests", "inputs")

# ---------------------------------------------------------------- cases
CASES = []   # (tier, name, env, args, threads or None)
TIERS = {"quick": 0, "full": 1, "big": 2}


def case(tier, name, args, env=None, threads=None):
    CASES.append((tier, name, dict(env or {}), args.split(), threads))


# The option matrix of tests/verify_compat.sh (outgroup, individuals, every sampling
# distribution, rate heterogeneity, duplications, losses, transfers with both receptor
# rules, gene conversion, genome-wide priors, fixed and Nexus species and locus trees,
# labels, time units, mappings, stats, database, verbosity 0-4), in both modes.
MATRIX = [
    ("msc_small", "-sb f:0.000001 -ld f:0 -lb f:0 -lt f:0 -rs 2 -rl f:10 -rg 1 -sp f:10000 -su f:0.00001 -sg f:1 -sl f:20 -st f:1000000 -om 1 -v 2 -od 1 -op 1 -oc 1 -on 1 -cs 22 -ll 20 -ls 20"),
    ("msc_500x50", "-sb f:0.000001 -ld f:0 -lb f:0 -lt f:0 -rs 1 -rl f:50 -rg 1 -sp f:10000 -su f:0.00001 -sg f:1 -sl f:500 -st f:1000000 -om 1 -v 1 -od 1 -op 1 -oc 1 -on 1 -cs 22 -ll 500 -ls 500"),
    ("msc_distr", "-sb f:0.000001 -ld f:0 -lb f:0 -lt f:0 -rs 3 -rl u:5,12 -rg 2 -sp u:500000,1500000 -su ln:-17.27461,0.6931472 -sg f:1 -sl f:30 -st ln:16.2,1 -om 1 -v 1 -od 1 -op 1 -oc 1 -on 1 -cs 42"),
    ("msc_outgroup_ind", "-sb f:0.000001 -rs 2 -rl f:6 -rg 1 -sp f:20000 -su f:0.00001 -sl f:12 -st f:500000 -so f:0.5 -si f:3 -ol 1 -ot 1 -os 1 -om 1 -od 1 -op 1 -v 1 -cs 7"),
    ("msc_ssa", "-sb f:0.00001 -sd f:0.000002 -rs 2 -rl f:4 -rg 1 -sp f:20000 -su f:0.00001 -st f:600000 -so f:1 -v 1 -om 1 -os 1 -od 1 -cs 11"),
    ("msc_ssa_noog", "-sb f:0.00001 -sd f:0.000002 -rs 2 -rl f:4 -rg 1 -sp f:20000 -su f:0.00001 -st f:600000 -v 1 -om 1 -od 1 -cs 13"),
    ("msc_origin", "-sb f:0.000001 -sd f:0.0000002 -rs 2 -rl f:5 -rg 1 -sp f:20000 -su f:0.00001 -sl f:15 -v 1 -om 1 -od 1 -cs 5"),
    ("msc_hetero", "-sb f:0.000001 -rs 2 -rl f:6 -rg 2 -sp f:20000 -su f:0.00001 -sl f:12 -st f:500000 -hs f:2 -hl f:1.5 -hg f:1 -gp f:2 -hh ln:0.5,0.3 -v 1 -od 1 -os 1 -cs 3"),
    ("gdl_small", "-sl f:10 -rs 2 -rl f:5 -rg 1 -sb f:0.000001 -sd f:0 -st ln:21.25,0.2 -so f:1 -si f:1 -sp f:50000000 -su ln:-21.9,0.1 -hh f:1 -hs ln:1.5,1 -hl ln:1.551533,0.6931472 -hg ln:1.5,1 -lb f:2.046e-10 -ld f:2.046e-11 -lt f:0 -cs 9644 -v 3 -ot 0 -op 1"),
    ("gdl_maps", "-sl f:12 -rs 2 -rl f:6 -rg 2 -sb f:0.000001 -st ln:21.25,0.2 -so f:1 -sp f:50000000 -su ln:-21.9,0.1 -lb f:4e-10 -ld f:4e-10 -om 1 -ol 1 -on 1 -os 1 -od 1 -op 1 -cs 17 -v 1"),
    ("gdl_ind2", "-sl f:8 -rs 2 -rl f:6 -rg 1 -sb f:0.000001 -st f:1000000 -sp f:200000 -su f:0.00001 -si f:2 -lb f:0.0000005 -ld f:0.0000003 -om 1 -on 1 -cs 23 -v 1"),
    ("gdl_hgt_k1", "-sl f:10 -rs 2 -rl f:8 -rg 1 -sb f:0.000001 -st f:1000000 -sp f:100000 -su f:0.00001 -lb f:0.0000005 -ld f:0.0000003 -lt f:0.0000005 -lk 1 -om 1 -on 1 -ol 1 -od 1 -os 1 -cs 29 -v 1"),
    ("gdl_hgt_k0", "-sl f:10 -rs 2 -rl f:8 -rg 1 -sb f:0.000001 -st f:1000000 -sp f:100000 -su f:0.00001 -lb f:0.0000005 -ld f:0.0000003 -lt f:0.0000005 -lk 0 -om 1 -on 1 -cs 31 -v 1"),
    ("gdl_gc", "-sl f:10 -rs 2 -rl f:8 -rg 1 -sb f:0.000001 -st f:1000000 -sp f:100000 -su f:0.00001 -lb f:0.0000005 -ld f:0.0000003 -lg f:0.0000005 -lt f:0.0000002 -om 1 -on 1 -od 1 -cs 37 -v 1"),
    ("gdl_genomewide", "-sl f:10 -rs 2 -rl f:6 -rg 1 -sb f:0.000001 -st f:1000000 -sp f:100000 -su f:0.00001 -gb ln:-14.5,0.5 -gd f:0.0000002 -lb sl:0,0.2,gb -ld f:gd -om 1 -on 1 -od 1 -cs 41 -v 1"),
    ("gdl_minleaves", "-sl f:10 -rs 2 -rl f:6 -rg 1 -sb f:0.000001 -st f:1000000 -sp f:100000 -su f:0.00001 -lb f:0.0000005 -ld f:0.0000009 -ll 5 -ls 3 -om 1 -on 1 -od 1 -cs 43 -v 1"),
    ("fixed_msc", "-s (((A:1000000,B:1000000):500000,(C:800000,D:800000):700000):300000,E:1800000); -rs 2 -rl f:8 -rg 1 -sp f:20000 -su f:0.00001 -om 1 -od 1 -op 1 -on 1 -v 1 -cs 61"),
    ("fixed_msc_annot", "-s (((A:1000000#30000/2,B:1000000):500000#40000,(C:800000,D:800000/3):700000):300000,E:1800000); -rs 1 -rl f:6 -rg 1 -sp f:20000 -su f:0.00001 -si f:2 -om 1 -od 1 -op 1 -ol 1 -v 1 -cs 67"),
    ("fixed_gdl", "-s (((A:1000000,B:1000000):500000,(C:800000,D:800000):700000):300000,E:1800000); -rs 2 -rl f:10 -rg 1 -sp f:100000 -su f:0.00001 -lb f:0.0000008 -ld f:0.0000004 -lt f:0.0000003 -om 1 -on 1 -od 1 -os 1 -op 1 -v 1 -cs 71"),
    ("gdl_v4", "-sl f:8 -rs 2 -rl f:4 -rg 2 -sb f:0.000001 -st f:1000000 -sp f:100000 -su f:0.00001 -lb f:0.0000006 -ld f:0.0000003 -hs f:2 -hl f:1.5 -hg f:1 -om 1 -on 1 -cs 53 -v 4"),
    ("msc_v0", "-sb f:0.000001 -rs 2 -rl f:5 -rg 1 -sp f:20000 -su f:0.00001 -sl f:12 -st f:500000 -v 0 -cs 59"),
    ("gdl_ot1", "-sl f:8 -rs 1 -rl f:5 -rg 1 -sb f:0.000002 -st f:800000 -sg f:2.5 -sp f:100000 -su f:0.00001 -lb f:0.0000005 -ld f:0.0000003 -ot 1 -ol 1 -cs 47 -v 1"),
    ("nexus_stree", f"-SR {INP}/species.nex -rl f:3 -rg 1 -sp f:10000 -su f:0.00001 -si f:2 -lb f:0.00002 -ld f:0.00002 -lt f:0.00001 -cs 5 -om 1 -od 1 -op 1 -oc 1 -v 1"),
    ("nexus_stree_annot", f"-SR {INP}/species_annot.nex -rl f:3 -rg 1 -sp f:10000 -su f:0.00001 -si f:2 -lb f:0.0001 -ld f:0.0001 -cs 5 -om 1 -od 1 -ol 1 -v 4"),
    ("fixed_ltree", "-L ((A_0:10000,(B_0:5000,B_1:5000)%1:5000):5000,(C_0:12000,D_0%2:9000):3000); -rl f:3 -rg 1 -sp f:10000 -su f:0.00001 -si f:2 -cs 5 -od 1 -op 1 -oc 1 -v 1"),
    ("fixed_ltree_ind", "-L (((A_0/3:4000,B_0:4000):6000,(C_0:8000,C_1:8000)%1:2000):5000,(D_0:9000,D_1:9000)%1:6000); -rl f:2 -rs 2 -sp f:10000 -su f:0.00001 -si f:2 -cs 7 -od 1 -ol 1 -hg f:2 -v 4"),
    ("nexus_ltree", f"-LR {INP}/locus.nex -rs 2 -sp f:10000 -su f:0.00001 -si f:2 -cs 9 -od 1 -op 1 -oc 1 -v 1"),
    ("nexus_ltree_gt", f"-LR {INP}/locus.nex -rs 1 -sp f:10000 -su f:0.00001 -si f:2 -sg f:2 -cs 9 -od 1 -ol 1 -v 4"),
]
for nm, a in MATRIX:
    case("quick", "compat." + nm, a, threads=[1, 4])
    case("quick", "fast." + nm, "-XM fast " + a)

BIG = {"SIMPHY_MAXLEAVES": "20000000"}


def gdl(n, loci, seed, extra="", ne="45500000", lb="2.0466e-10", ld="2.0466e-11"):
    """The duplication and loss recipe of the large data sets."""
    return (f"-XM fast -sl f:{n} -rs 1 -rl f:{loci} -rg 1 -sb f:0.000000005 -sd f:0 -st ln:21.25,0.2 -so f:1 -si f:1 "
            f"-sp f:{ne} -su ln:-21.9,0.1 -hh f:1 -hs ln:1.5,1 -hl ln:1.551533,0.6931472 -hg ln:1.5,1 "
            f"-lb f:{lb} -ld f:{ld} -lt f:0 -cs {seed} -v 0 -ot 0 -op 1 {extra}")


def msc(n, loci, seed, extra=""):
    """Multispecies coalescent only, cookbook parameterisation."""
    return (f"-XM fast -sb f:0.000001 -ld f:0 -lb f:0 -lt f:0 -rs 1 -rl f:{loci} -rg 1 -sp f:10000 -su f:0.00001 -sg f:1 "
            f"-sl f:{n} -st f:1000000 -v 0 -op 1 -cs {seed} {extra}")


# duplication and loss, fast mode: sizes and seeds
for n, loci, seeds in [(20, 40, (9644, 1, 77)), (100, 40, (9644, 1, 77)), (500, 24, (9644, 1, 77)), (2000, 16, (9644, 1, 77))]:
    for sd in seeds:
        case("quick", f"fast.gdl.n{n}.s{sd}", gdl(n, loci, sd), BIG)
for n, loci, seeds in [(5000, 16, (9644, 1)), (20000, 16, (9644,)), (20000, 8, (5,))]:
    for sd in seeds:
        case("full", f"fast.gdl.n{n}.s{sd}", gdl(n, loci, sd), BIG)
case("big", "fast.gdl.n50000.s9644", gdl(50000, 16, 9644), BIG, threads=[1, 8])
case("big", "fast.gdl.n100000.s9644", gdl(100000, 8, 9644), BIG, threads=[8])

# duplication and loss, fast mode: the options the code branches on
case("quick", "fast.gdl.opts_all", gdl(300, 12, 3, "-ol 1 -om 1 -on 1 -os 1 -od 1 -oc 1"), BIG)
case("quick", "fast.gdl.opts_time", gdl(300, 12, 4, "-ot 1 -on 1 -od 1").replace("-ot 0 ", ""), BIG)
case("quick", "fast.gdl.opts_noparams", gdl(300, 12, 6).replace("-op 1", "-op 0 -oc 0"), BIG)
case("quick", "fast.gdl.rg3", gdl(300, 12, 8, "-os 1").replace("-rg 1", "-rg 3"), BIG)
case("quick", "fast.gdl.ind3", gdl(200, 12, 9, "-on 1").replace("-si f:1", "-si f:3"), BIG)
case("quick", "fast.gdl.rs3", gdl(150, 10, 10, "-od 1").replace("-rs 1", "-rs 3"), BIG)
case("quick", "fast.gdl.v1", gdl(100, 10, 11).replace("-v 0", "-v 1"), BIG)
case("quick", "fast.gdl.v3", gdl(40, 6, 12).replace("-v 0", "-v 3"), BIG)
case("quick", "fast.gdl.nooutgroup", gdl(300, 12, 13).replace("-so f:1 ", ""), BIG)
# other population sizes and rates: long branches in coalescent units, large families
case("quick", "fast.gdl.ne2e5", gdl(300, 12, 21, ne="200000"), BIG)
case("quick", "fast.gdl.ne5e6", gdl(600, 12, 22, ne="5000000"), BIG)
case("quick", "fast.gdl.ne1e9", gdl(600, 12, 23, ne="1000000000"), BIG)
case("quick", "fast.gdl.dup3_loss1", gdl(500, 12, 24, lb="4.093e-10", ld="4.093e-10"), BIG)
case("quick", "fast.gdl.dup_high", gdl(200, 12, 25, lb="8e-10", ld="1e-10"), BIG)
case("full", "fast.gdl.dup3_n3000", gdl(3000, 8, 26, lb="4.093e-10", ld="4.093e-11"), BIG)
case("full", "fast.gdl.ne5e6_n5000", gdl(5000, 8, 27, ne="5000000"), BIG)
case("full", "fast.gdl.ne1e9_n5000", gdl(5000, 8, 28, ne="1000000000"), BIG)
case("full", "fast.gdl.ind2_n3000", gdl(3000, 8, 29).replace("-si f:1", "-si f:2"), BIG)
# transfers and gene conversion at larger sizes (cookbook recipe)
HGT = "-rs 2 -rl f:{l} -rg 1 -sb f:0.000001 -st f:1000000 -sp f:100000 -su f:0.00001 -lb f:0.0000005 -ld f:0.0000003 -lt f:0.0000005 -lg f:0.0000002 -lk {k} -om 1 -on 1 -ol 1 -od 1 -os 1 -cs {s} -v 1 -sl f:{n}"
case("quick", "fast.hgt_gc.n50.k1", "-XM fast " + HGT.format(l=40, k=1, s=29, n=50), BIG)
case("quick", "fast.hgt_gc.n50.k0", "-XM fast " + HGT.format(l=40, k=0, s=30, n=50), BIG)
case("quick", "fast.hgt_gc.n400.k1", "-XM fast " + HGT.format(l=16, k=1, s=31, n=400), BIG)
case("full", "fast.hgt_gc.n2000.k0", "-XM fast " + HGT.format(l=8, k=0, s=32, n=2000), BIG)
case("quick", "compat.hgt_gc.n50.k1", HGT.format(l=10, k=1, s=29, n=50), BIG, threads=[1, 4])
case("quick", "fast.hgt_recipe.n1000", gdl(1000, 12, 33).replace("-lt f:0", "-lt f:1e-10 -lg f:5e-11 -lk 1"), BIG)
case("full", "fast.hgt_recipe.n5000", gdl(5000, 8, 34).replace("-lt f:0", "-lt f:1e-10 -lg f:5e-11 -lk 0"), BIG)
# diagnostic switches that route one mode through the other mode's probability code
case("quick", "fast.compatprobs.gdl", gdl(40, 8, 41), {"SIMPHY_X_FAST_COMPATPROBS": "1", **BIG})
case("quick", "compat.exactprobs.gdl", gdl(40, 8, 42).replace("-XM fast ", ""), {"SIMPHY_X_COMPAT_EXACTPROBS": "1", **BIG}, threads=[1, 4])
# compat mode at somewhat larger sizes
case("quick", "compat.gdl.n100", gdl(100, 6, 9644).replace("-XM fast ", ""), BIG, threads=[1, 8])
case("full", "compat.gdl.n200", gdl(200, 10, 9644, ne="290000000").replace("-XM fast ", ""), BIG, threads=[1, 8])
case("full", "compat.msc.n10000", msc(10000, 20, 22, "-om 1 -od 1").replace("-XM fast ", ""), threads=[1, 8])
case("big", "compat.msc.n100000", msc(100000, 4, 22).replace("-XM fast ", ""), BIG, threads=[8])

# no duplications, fast mode
for n, loci, seeds in [(20, 40, (22, 1)), (500, 30, (22, 1)), (10000, 20, (22, 1))]:
    for sd in seeds:
        case("quick", f"fast.msc.n{n}.s{sd}", msc(n, loci, sd, "-om 1 -od 1 -os 1" if sd == 1 else ""))
case("quick", "fast.msc.recipe.n2000", gdl(2000, 16, 9644, lb="0", ld="0"), BIG)
case("quick", "fast.msc.ind2", msc(1000, 12, 5, "-si f:2 -ol 1 -ot 1"))
case("full", "fast.msc.n100000.s22", msc(100000, 8, 22), BIG)
case("full", "fast.msc.recipe.n100000", gdl(100000, 8, 9644, lb="0", ld="0"), BIG)
case("big", "fast.msc.n500000.s22", msc(500000, 4, 22), BIG, threads=[1, 8])
case("big", "fast.msc.recipe.n500000", gdl(500000, 4, 9644, lb="0", ld="0"), BIG, threads=[8])


# ---------------------------------------------------------------- locus ranges (-XL)
RANGE_CASES = []   # (tier, name, env, args, tilings)


def range_case(tier, name, args, tilings, env=None):
    RANGE_CASES.append((tier, name, dict(env or {}), args.split(), tilings))


def singles(n):
    return [(k, k) for k in range(1, n + 1)]


range_case("quick", "range.gdl.n300", gdl(300, 12, 3, "-on 1 -os 1 -om 1").replace("-rs 1", "-rs 2").replace("-v 0", "-v 1"),
           [[(1, 12)], [(1, 5), (6, 6), (7, 40)], singles(12), [(7, 12), (1, 6)]], BIG)
range_case("quick", "range.gdl.n2000", gdl(2000, 16, 9644), [[(1, 8), (9, 16)], [(1, 3), (4, 11), (12, 16)], [(16, 16), (1, 15)]], BIG)
range_case("quick", "range.gdl.rg2_ind2", gdl(200, 9, 51, "-ol 1").replace("-rg 1", "-rg 2").replace("-si f:1", "-si f:2"), [[(1, 4), (5, 9)], [(1, 1), (2, 2), (3, 9)]], BIG)
range_case("quick", "range.msc.n10000", msc(10000, 20, 22, "-om 1 -os 1"), [[(1, 10), (11, 20)], [(1, 1), (2, 19), (20, 20)]])
range_case("quick", "range.hgt_gc.n50", "-XM fast " + HGT.format(l=20, k=1, s=29, n=50).replace("-od 1 ", ""), [[(1, 7), (8, 14), (15, 20)], [(1, 19), (20, 20)]], BIG)
range_case("quick", "range.loci_sampled", "-XM fast -sb f:0.000001 -ld f:0 -lb f:0 -lt f:0 -rs 3 -rl u:5,12 -rg 2 -sp u:500000,1500000 -su ln:-17.27461,0.6931472 -sg f:1 -sl f:30 -st ln:16.2,1 -om 1 -v 1 -op 1 -on 1 -cs 42",
           [[(1, 4), (5, 8), (9, 12)], [(1, 12)], [(1, 2), (3, 30)]])
range_case("quick", "range.nexus_ltree", f"-XM fast -LR {INP}/locus.nex -rs 2 -sp f:10000 -su f:0.00001 -si f:2 -cs 9 -op 1 -v 1", [[(1, 1), (2, 3)], singles(3)])
range_case("quick", "range.nexus_stree", f"-XM fast -SR {INP}/species.nex -rl f:6 -rg 1 -sp f:10000 -su f:0.00001 -si f:2 -lb f:0.00002 -ld f:0.00002 -lt f:0.00001 -cs 5 -om 1 -op 1 -v 1", [[(1, 2), (3, 6)], [(4, 6), (1, 3)]])
range_case("full", "range.gdl.n20000", gdl(20000, 16, 9644), [[(1, 4), (5, 16)], [(1, 9), (10, 12), (13, 16)]], BIG)
range_case("full", "range.msc.n100000", msc(100000, 8, 22), [[(1, 3), (4, 8)]], BIG)
range_case("big", "range.gdl.n50000", gdl(50000, 16, 9644), [[(1, 8), (9, 16)], [(1, 2), (3, 13), (14, 16)]], BIG)
range_case("big", "range.gdl.n100000", gdl(100000, 8, 9644), [[(1, 4), (5, 8)]], BIG)

# -XL must be refused: (name, env, args)
REFUSED = [
    ("range.refused.compat", {}, msc(50, 4, 1).replace("-XM fast ", "") + " -XL 1-2"),
    ("range.refused.db", {}, msc(50, 4, 1) + " -od 1 -XL 1-2"),
    ("range.refused.empty", {}, msc(50, 4, 1) + " -XL 3-2"),
    ("range.refused.zero", {}, msc(50, 4, 1) + " -XL 0-2"),
    ("range.refused.text", {}, msc(50, 4, 1) + " -XL 1-2x"),
]

PER_LOCUS_LINES = ("l_trees.trees", "bounded_locus_subtrees.out", "stats.txt")


def compare_ranges(ref_dir, new_dir, tiling):
    """The pieces written for a tiling against the full run of the reference."""
    diffs = []
    ra, rb = os.path.join(ref_dir, "out"), os.path.join(new_dir, "out")
    la, lb = listing(ra), listing(rb)
    order = sorted(tiling)
    sfx = [f".{a}-{b}" for a, b in order]
    expected = set()
    for f in la:
        base = os.path.basename(f)
        if base.endswith(".command"):
            expected.update(f + x for x in sfx)
        elif base in PER_LOCUS_LINES:
            expected.update(f + x for x in sfx)
            parts = []
            for i, x in enumerate(sfx):
                if not os.path.exists(os.path.join(rb, f + x)):
                    diffs.append("missing " + f + x)
                    break
                d = open(os.path.join(rb, f + x), "rb").read()
                if base == "stats.txt" and i > 0:
                    d = d.split(b"\n", 1)[1]      # every piece repeats the header line
                parts.append(d)
            else:
                if b"".join(parts) != open(os.path.join(ra, f), "rb").read():
                    diffs.append(f + " (concatenated pieces)")
        else:
            expected.add(f)
            if not os.path.exists(os.path.join(rb, f)):
                diffs.append("missing " + f)
            elif not filecmp.cmp(os.path.join(ra, f), os.path.join(rb, f), shallow=False):
                diffs.append(f)
    extra = sorted(set(lb) - expected)
    if extra:
        diffs.append("unexpected files: %s" % extra[:5])
    return diffs, len(la)


# ---------------------------------------------------------------- running and comparing
def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def run(binary, args, env, cwd, threads, log="stdout.txt"):
    """Run `binary` with argv[0] = simphy-x in cwd, output folder `out`.  Returns (rc, seconds, peak KB)."""
    e = dict(os.environ)
    for k in ("SIMPHY_X_FAST_COMPATPROBS", "SIMPHY_X_COMPAT_EXACTPROBS", "SIMPHY_X_DEBUG", "SIMPHY_X_PROBLOG", "SIMPHY_MAXLEAVES"):
        e.pop(k, None)
    e.update(env)
    argv = ["simphy-x"] + args + ["-XT", str(threads), "-o", "out"]
    t0 = time.time()
    with open(os.path.join(cwd, log), "wb") as so, open(os.path.join(cwd, "stderr.txt"), "ab") as se:
        p = subprocess.Popen(argv, executable=binary, cwd=cwd, env=e, stdout=so, stderr=se)
        _, status, ru = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(status)
    return p.returncode, time.time() - t0, ru.ru_maxrss


def db_dump(path):
    c = sqlite3.connect(path)
    tables = [r[0] for r in c.execute("select name from sqlite_master where type='table' order by name")]
    out = []
    for t in tables:
        out.append((t, c.execute(f"select sql from sqlite_master where name='{t}'").fetchone()[0],
                    [tuple(r) for r in c.execute(f"select * from {t} order by rowid")]))
    c.close()
    return out


def strip_xt(b):
    return re.sub(rb"-XT \d+ ", b"", b)


def strip_banner_threads(b):
    return re.sub(rb"(simphy-x [^\n]*\|  )\d+ threads?\n", rb"\1N threads\n", b, count=1)


def listing(d):
    res = []
    for base, _, files in os.walk(d):
        for f in files:
            res.append(os.path.relpath(os.path.join(base, f), d))
    return sorted(res)


def compare(ref_dir, new_dir, fast):
    """Returns a list of differences (empty when identical) and the number of files compared."""
    diffs = []
    error_path = open(os.path.join(ref_dir, "rc.txt")).read().strip() != "0"
    if error_path and fast:
        same = open(os.path.join(ref_dir, "rc.txt")).read() == open(os.path.join(new_dir, "rc.txt")).read()
        return ([] if same else ["rc.txt"]), 0
    for name in ("rc.txt", "stdout.txt"):
        x, y = (open(os.path.join(d, name), "rb").read() for d in (ref_dir, new_dir))
        if name == "stdout.txt":
            x, y = strip_banner_threads(x), strip_banner_threads(y)
        if x != y:
            diffs.append(name)
    ra, rb = os.path.join(ref_dir, "out"), os.path.join(new_dir, "out")
    la = listing(ra) if os.path.isdir(ra) else []
    lb = listing(rb) if os.path.isdir(rb) else []
    if error_path:
        la = [f for f in la if not f.endswith((".db", ".db-journal"))]
        lb = [f for f in lb if not f.endswith((".db", ".db-journal"))]
    if la != lb:
        diffs.append("file lists differ: only ref %s, only new %s" % (sorted(set(la) - set(lb))[:5], sorted(set(lb) - set(la))[:5]))
    for f in sorted(set(la) & set(lb)):
        a, b = os.path.join(ra, f), os.path.join(rb, f)
        if f.endswith(".db"):
            same = db_dump(a) == db_dump(b)
        elif f.endswith(".command"):
            same = strip_xt(open(a, "rb").read()) == strip_xt(open(b, "rb").read())
        else:
            same = filecmp.cmp(a, b, shallow=False)
        if not same:
            diffs.append(f)
    return diffs, len(la)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--tier", default="quick", choices=list(TIERS))
    ap.add_argument("-k", default=None, help="only cases whose name matches this regular expression")
    ap.add_argument("--threads", default="1,4,8")
    ap.add_argument("--ref-threads", type=int, default=8)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--keep", action="store_true", help="keep the candidate's output folders")
    a = ap.parse_args()
    ref, new, work = os.path.abspath(a.ref), os.path.abspath(a.new), os.path.abspath(a.work)
    default_threads = [int(x) for x in a.threads.split(",")]
    sel = [c for c in CASES if TIERS[c[0]] <= TIERS[a.tier] and (a.k is None or re.search(a.k, c[1]))]
    rsel = [c for c in RANGE_CASES if TIERS[c[0]] <= TIERS[a.tier] and (a.k is None or re.search(a.k, c[1]))]
    refused = [c for c in REFUSED if a.k is None or re.search(a.k, c[0])]
    if a.list:
        for tier, name, env, args, thr in sel:
            print(tier, name, " ".join(f"{k}={v}" for k, v in env.items()), " ".join(args), thr or default_threads)
        for tier, name, env, args, tilings in rsel:
            print(tier, name, " ".join(f"{k}={v}" for k, v in env.items()), " ".join(args), tilings)
        for name, env, args in refused:
            print("quick", name, args)
        return 0
    ref_md5 = md5(ref)
    print(f"reference {ref} md5 {ref_md5}\ncandidate {new} md5 {md5(new)}\n{len(sel)} cases, {len(rsel)} range cases, tier {a.tier}", flush=True)
    os.makedirs(os.path.join(work, "ref"), exist_ok=True)
    n_ok = n_fail = n_runs = n_files = 0
    failed = []
    for tier, name, env, args, thr in sel:
        key = hashlib.sha1(repr((ref_md5, sorted(env.items()), args)).encode()).hexdigest()[:12]
        rdir = os.path.join(work, "ref", key)     # one reference run per command, whatever the case is called
        ref_note = "cached"
        if not os.path.exists(os.path.join(rdir, "rc.txt")):
            shutil.rmtree(rdir, ignore_errors=True)
            os.makedirs(rdir)
            rc, secs, kb = run(ref, args, env, rdir, a.ref_threads)
            open(os.path.join(rdir, "rc.txt"), "w").write(f"{rc}\n")
            open(os.path.join(rdir, "time.txt"), "w").write(f"{secs:.2f} s {kb} KB {a.ref_threads} threads\n")
            ref_note = f"{secs:.1f}s {kb // 1024}MB"
        ok = True
        notes = []
        for t in (thr or default_threads):
            ndir = os.path.join(work, "new", f"{name}.t{t}")
            shutil.rmtree(ndir, ignore_errors=True)
            os.makedirs(ndir)
            rc, secs, kb = run(new, args, env, ndir, t)
            open(os.path.join(ndir, "rc.txt"), "w").write(f"{rc}\n")
            diffs, nf = compare(rdir, ndir, "-XM" in args)
            n_runs += 1
            n_files += nf
            notes.append(f"t{t} {secs:.1f}s {kb // 1024}MB")
            if diffs:
                ok = False
                print(f"  DIFFERENT [{name} threads={t}]: {diffs[:8]}{' ...' if len(diffs) > 8 else ''}  (kept: {ndir})", flush=True)
            elif not a.keep:
                shutil.rmtree(ndir, ignore_errors=True)
        rc_ref = open(os.path.join(rdir, "rc.txt")).read().strip()
        print(f"[{'ok' if ok else 'FAIL'}] {name}  rc={rc_ref}  ref {ref_note}; new {', '.join(notes)}", flush=True)
        if ok:
            n_ok += 1
        else:
            n_fail += 1
            failed.append(name)
    # ---- locus ranges
    n_tilings = 0
    for tier, name, env, args, tilings in rsel:
        key = hashlib.sha1(repr((ref_md5, sorted(env.items()), args)).encode()).hexdigest()[:12]
        rdir = os.path.join(work, "ref", key)     # one reference run per command, whatever the case is called
        if not os.path.exists(os.path.join(rdir, "rc.txt")):
            shutil.rmtree(rdir, ignore_errors=True)
            os.makedirs(rdir)
            rc, secs, kb = run(ref, args, env, rdir, a.ref_threads)
            open(os.path.join(rdir, "rc.txt"), "w").write(f"{rc}\n")
        ok = open(os.path.join(rdir, "rc.txt")).read().strip() == "0"
        if not ok:
            print(f"  DIFFERENT [{name}]: the reference run failed", flush=True)
        notes = []
        for ti, tiling in enumerate(tilings):
            ndir = os.path.join(work, "new", f"{name}.tiling{ti}")
            shutil.rmtree(ndir, ignore_errors=True)
            os.makedirs(ndir)
            t0 = time.time()
            rcs = []
            for pi, (first, last) in enumerate(tiling):
                t = default_threads[(ti + pi) % len(default_threads)]
                rc, secs, kb = run(new, args + ["-XL", f"{first}-{last}"], env, ndir, t, log=f"stdout.{first}-{last}.txt")
                rcs.append(rc)
                n_runs += 1
            diffs, nf = compare_ranges(rdir, ndir, tiling) if not any(rcs) else (["exit codes %s" % rcs], 0)
            n_files += nf
            n_tilings += 1
            notes.append(f"{len(tiling)} ranges {time.time() - t0:.1f}s")
            if diffs:
                ok = False
                print(f"  DIFFERENT [{name} tiling {tiling}]: {diffs[:8]}  (kept: {ndir})", flush=True)
            elif not a.keep:
                shutil.rmtree(ndir, ignore_errors=True)
        print(f"[{'ok' if ok else 'FAIL'}] {name}  {'; '.join(notes)}", flush=True)
        if ok:
            n_ok += 1
        else:
            n_fail += 1
            failed.append(name)
    for name, env, args in refused:
        ndir = os.path.join(work, "new", name)
        shutil.rmtree(ndir, ignore_errors=True)
        os.makedirs(ndir)
        rc, secs, kb = run(new, args.split(), env, ndir, 2)
        n_runs += 1
        ok = rc != 0 and not os.path.isdir(os.path.join(ndir, "out"))
        print(f"[{'ok' if ok else 'FAIL'}] {name}  rc={rc}", flush=True)
        if ok:
            n_ok += 1
            shutil.rmtree(ndir, ignore_errors=True)
        else:
            n_fail += 1
            failed.append(name)
    print(f"\ncases identical: {n_ok}, different: {n_fail}; candidate runs: {n_runs}; files compared: {n_files}; tilings: {n_tilings}")
    if n_fail:
        print("IDENTITY FAILURE: " + " ".join(failed))
        return 1
    print("ALL IDENTICAL")
    return 0


if __name__ == "__main__":
    sys.exit(main())
