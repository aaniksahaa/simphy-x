#!/usr/bin/env python3
"""Fast mode against compat mode at large sizes, on one fixed species tree.

The loci of one replicate share the species tree and the replicate-level rates (-SU, the -HS
multipliers of the species branches, the -HL gamma shape), so loci pooled from one replicate
are not independent draws of the recipe.  Here these replicate-level effects are fixed once and
given to both modes: the species tree with its -HS multipliers is read from a Nexus file (-SR,
[&u_mult=] per node) and -SU and -HL are fixed at the values the recipe drew for that tree.
Given them, the loci of a run are independent and identically distributed in both modes.

  prep     DIR NEXUS [--seed S]   from a one-locus run of the recipe with -OD 1 in DIR, write the
                                  species tree with u_mult drawn from Gamma(alpha_s, 1/alpha_s)
                                  (alpha_s from the run's database); prints the -su/-hl values
  run      ...                    run one mode on the fixed tree, extract the per-locus statistics
                                  to a TSV, record the cost, delete the simulator output
  extract  DIR OUT.tsv            per-locus statistics of an existing output directory
  compare  A.tsv B.tsv            two-sample tests, Bonferroni at --alpha, means side by side

Per locus (-RG 1: one gene tree per locus): locus-tree leaves, duplications, losses, and the gene
tree's extra lineages, height in coalescent units and total length (database); from the Newick
gene tree: leaves, height, length, cherries; copies per species: fractions of species with 0, 1
and >= 2 copies, the largest count, and the histogram (pooled over loci, tested with a chi-square
statistic whose null distribution comes from permuting whole loci between the modes); and a
concordance measure: the fraction of species-tree clades whose gene copies form one clade of the
gene tree.  Clades are restricted to the species present in the family; a restricted clade counts
if it holds at least two species and not all the copies; identical restricted clades count once.
"""
import argparse, json, os, re, shutil, sqlite3, subprocess, sys, time
import numpy as np
from scipy import stats, sparse

TOK = re.compile(r"[(),;]|[^(),;]+")
HCAP = 10          # copies-per-species histogram: 0..HCAP-1 and >= HCAP


# --------------------------------------------------------------------------- trees
def parse_tree(s):
    """Rooted Newick -> (parent, is_leaf, names) with nodes in order of appearance, root 0."""
    parent, leaf, names = [], [], []
    stack, prev, closed = [], None, -1
    for t in TOK.findall(s):
        if t == '(':
            parent.append(stack[-1] if stack else -1); leaf.append(False); names.append('')
            stack.append(len(parent) - 1)
        elif t == ')':
            closed = stack.pop()
        elif t in ',;':
            pass
        else:
            t = t.strip()
            if t and prev in ('(', ','):
                parent.append(stack[-1]); leaf.append(True); names.append(t.split(':')[0].split('[')[0])
        prev = t
    return np.array(parent), np.array(leaf), names


def gene_tree_stats(s, sp_index, weight):
    """One pass over a gene tree.  Returns leaves, height, length, cherries, the per-species copy
    counts, and the set of (weight sum, leaf count) of its internal nodes."""
    total = 0.0; cherries = 0
    counts = np.zeros(len(weight), dtype=np.int64)
    nodes = set()
    # frame: [n_children, n_leaf_children, max child height, weight sum, leaf count]
    stack = []; pending = None; prev = None; leaves = 0; height = 0.0
    def finish(f, ln):
        nonlocal total, cherries
        total += ln
        if f[0] == 2 and f[1] == 2: cherries += 1
        nodes.add((f[3], f[4]))
        if stack:
            p = stack[-1]; p[0] += 1; h = ln + f[2]
            if h > p[2]: p[2] = h
            p[3] += f[3]; p[4] += f[4]
        return f[2]
    for t in TOK.findall(s):
        if pending is not None and not (t not in '(),;' and prev == ')'):
            height = finish(pending, 0.0); pending = None
        if t == '(':
            stack.append([0, 0, 0.0, 0, 0])
        elif t == ')':
            pending = stack.pop()
        elif t == ',':
            pass
        elif t == ';':
            break
        else:
            name, _, ln = t.strip().partition(':')
            ln = float(ln) if ln else 0.0
            if prev == ')':
                height = finish(pending, ln); pending = None
            else:
                sp = sp_index[name.split('_')[0]]
                counts[sp] += 1; leaves += 1; total += ln
                p = stack[-1]; p[0] += 1; p[1] += 1
                if ln > p[2]: p[2] = ln
                p[3] += int(weight[sp]); p[4] += 1
        prev = t
    if pending is not None: height = finish(pending, 0.0)
    return leaves, height, total, cherries, counts, nodes


class SpeciesClades:
    def __init__(self, newick, seed=12345):
        parent, leaf, names = parse_tree(newick)
        n = len(parent)
        leaves = np.flatnonzero(leaf)
        self.sp_names = [names[i] for i in leaves]
        self.sp_index = {nm: k for k, nm in enumerate(self.sp_names)}
        internal = np.flatnonzero(~leaf)
        row_of = -np.ones(n, dtype=np.int64); row_of[internal] = np.arange(len(internal))
        rows, cols = [], []
        for k, v in enumerate(leaves):          # every leaf belongs to the clades of its ancestors
            a = parent[v]
            while a != -1:
                rows.append(row_of[a]); cols.append(k); a = parent[a]
        self.M = sparse.csr_matrix((np.ones(len(rows), dtype=np.int64), (rows, cols)), shape=(len(internal), len(leaves)))
        rng = np.random.default_rng(seed)
        self.weight = rng.integers(1, 2 ** 40, size=len(leaves), dtype=np.int64)  # sums of < 2^23 copies stay below 2^63

    def concordance(self, counts, nodes):
        total = int(counts.sum())
        present = (counts > 0).astype(np.int64)
        P = self.M @ present; C = self.M @ counts; W = self.M @ (counts * self.weight)
        ok = (P >= 2) & (C < total)
        targets = set(zip(W[ok].tolist(), C[ok].tolist()))
        if not targets: return float('nan'), 0
        found = sum(1 for x in targets if x in nodes)
        return found / len(targets), len(targets)


# --------------------------------------------------------------------------- extraction
COLS = ["locus", "lt_leaves", "n_dup", "n_loss", "extra_lineages", "height_cu", "length_bl_db",
        "gt_leaves", "nw_height", "nw_length", "cherries", "frac_absent", "frac_single", "frac_multi",
        "max_copies", "concordance", "n_clades", "copies_hist"]


def extract(outdir, out_tsv):
    reps = sorted(d for d in os.listdir(outdir) if os.path.isdir(os.path.join(outdir, d)))
    if len(reps) != 1: raise SystemExit(f"expected one replicate in {outdir}, found {reps}")
    rdir = os.path.join(outdir, reps[0])
    sc = SpeciesClades(open(os.path.join(rdir, "s_tree.trees")).read())
    db = [f for f in os.listdir(outdir) if f.endswith('.db')][0]
    c = sqlite3.connect(os.path.join(outdir, db))
    lt = {r[0]: r[1:] for r in c.execute("select n_ltree, n_leaves, n_dup, n_loss from Locus_Trees")}
    gt = {r[0]: r[1:] for r in c.execute("select n_ltree, n_leaves, Extra_l, Tree_h_cu, Tree_l_bl from Gene_Trees")}
    files = sorted((f for f in os.listdir(rdir) if f.startswith('g_trees')), key=lambda f: int(re.sub(r'\D', '', f)))
    nsp = len(sc.sp_names)
    with open(out_tsv, 'w') as o:
        o.write('\t'.join(COLS) + '\n')
        for f in files:
            locus = int(re.sub(r'\D', '', f))
            s = open(os.path.join(rdir, f)).read()
            leaves, height, length, cherries, counts, nodes = gene_tree_stats(s, sc.sp_index, sc.weight)
            conc, ncl = sc.concordance(counts, nodes)
            g = gt[locus]
            if g[0] != leaves: raise SystemExit(f"locus {locus}: {leaves} leaves in the Newick tree, {g[0]} in the database")
            h = np.bincount(np.minimum(counts, HCAP), minlength=HCAP + 1)
            row = [locus, *lt[locus], g[1], g[2], g[3], leaves, f"{height:.8g}", f"{length:.8g}", cherries,
                   f"{h[0] / nsp:.6g}", f"{h[1] / nsp:.6g}", f"{h[2:].sum() / nsp:.6g}", int(counts.max()),
                   f"{conc:.6g}", ncl, ','.join(map(str, h))]
            o.write('\t'.join(map(str, row)) + '\n')
    return len(files)


# --------------------------------------------------------------------------- prep / run
def prep(a):
    db = [f for f in os.listdir(a.dir) if f.endswith('.db')][0]
    c = sqlite3.connect(os.path.join(a.dir, db))
    alpha_s, alpha_l, mu, leaves = c.execute("select Alpha_s, Alpha_l, Mu, Leaves from Species_Trees").fetchone()
    nw = open(os.path.join(a.dir, "1", "s_tree.trees")).read().strip()
    rng = np.random.default_rng(a.seed)
    out = []; prev = None; n = 0
    def mult():
        nonlocal n; n += 1
        return f"[&u_mult={rng.gamma(alpha_s, 1 / alpha_s):.15f}]"
    for t in TOK.findall(nw):
        if t in '(),;':
            if t == ';' and prev == ')': out.append(mult())      # the root
            out.append(t)
        else:
            name, _, ln = t.partition(':')
            out.append(f"{name}{mult()}:{ln}")
        prev = t
    with open(a.nexus, 'w') as f:
        f.write("#NEXUS\nBEGIN TREES;\ntree t1 = " + ''.join(out) + "\nEnd;\n")
    info = dict(leaves=leaves, alpha_s=alpha_s, alpha_l=alpha_l, mu=mu, nodes=n, seed=a.seed)
    json.dump(info, open(a.nexus + ".json", 'w'))
    print(json.dumps(info))


RECIPE_FIXED = ["-rs", "1", "-rg", "1", "-si", "f:1", "-hh", "f:1", "-hg", "ln:1.5,1",
                "-lb", "f:2.0466e-10", "-ld", "f:2.0466e-11", "-lt", "f:0", "-v", "0", "-ot", "0", "-op", "1", "-od", "1"]


def run(a):
    info = json.load(open(a.nexus + ".json"))
    out = os.path.join(a.work, f"raw-{a.label}")
    if os.path.isdir(out): shutil.rmtree(out)
    cmd = [a.bin, "-SR", a.nexus, "-rl", f"f:{a.loci}", "-sp", f"f:{a.pop}", "-su", f"f:{info['mu']}",
           "-hl", f"f:{info['alpha_l']}", "-cs", str(a.seed)] + RECIPE_FIXED + ["-o", out, "-XT", str(a.threads)]
    if a.simple_rates:  # no per-locus or per-gene-tree rate draws: substitution lengths are times x mu x u_mult
        drop = {"-hl", "-hh", "-hg"}
        cmd = [x for i, x in enumerate(cmd) if x not in drop and (i == 0 or cmd[i - 1] not in drop)]
    if a.mode == 'fast': cmd += ["-XM", "fast"]
    if a.xr: cmd += ["-XR", "1"]
    env = dict(os.environ, SIMPHY_MAXLEAVES="20000000", SIMPHY_MAXIT="2000000000")
    log = os.path.join(a.work, f"{a.label}.log")
    t0 = time.monotonic()
    with open(log, 'w') as lf:
        lf.write(' '.join(cmd) + '\n'); lf.flush()
        p = subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
        _, status, ru = os.wait4(p.pid, 0)
    wall = time.monotonic() - t0
    code = os.waitstatus_to_exitcode(status)
    cost = dict(label=a.label, mode=a.mode, threads=a.threads, loci=a.loci, exit=code, wall_s=round(wall, 1),
                cpu_s=round(ru.ru_utime + ru.ru_stime, 1), maxrss_mb=round(ru.ru_maxrss / 1024, 1))
    if code == 0 and not a.no_extract:
        t1 = time.monotonic()
        cost['loci_extracted'] = extract(out, os.path.join(a.work, f"{a.label}.tsv"))
        cost['extract_s'] = round(time.monotonic() - t1, 1)
        for f in ("s_tree.trees",):
            shutil.copy(os.path.join(out, "1", f), os.path.join(a.work, f"{a.label}.{f}"))
    with open(os.path.join(a.work, f"{a.label}.cost.json"), 'w') as f: json.dump(cost, f)
    print(json.dumps(cost))
    if not a.keep: shutil.rmtree(out, ignore_errors=True)
    return code


# --------------------------------------------------------------------------- comparison
def load(tsv):
    with open(tsv) as f:
        head = f.readline().rstrip('\n').split('\t')
        rows = [l.rstrip('\n').split('\t') for l in f if l.strip()]
    d = {k: [r[i] for r in rows] for i, k in enumerate(head)}
    out = {k: np.array(v, dtype=float) for k, v in d.items() if k != 'copies_hist'}
    out['copies_hist'] = np.array([[int(x) for x in v.split(',')] for v in d['copies_hist']], dtype=np.int64)
    return out


def chi_counts(x, y, nbins=20):
    """Chi-square on a count statistic: its values when there are few, else pooled-quantile bins."""
    vals = np.union1d(x, y)
    if len(vals) <= 30:
        cx = np.array([np.sum(x == v) for v in vals]); cy = np.array([np.sum(y == v) for v in vals])
        keep = (cx + cy) >= 10
        cx = np.append(cx[keep], cx[~keep].sum()); cy = np.append(cy[keep], cy[~keep].sum())
    else:
        edges = np.unique(np.quantile(np.concatenate([x, y]), np.linspace(0, 1, nbins + 1))[1:-1])
        cx = np.bincount(np.searchsorted(edges, x, side='right'), minlength=len(edges) + 1)
        cy = np.bincount(np.searchsorted(edges, y, side='right'), minlength=len(edges) + 1)
    tab = np.array([cx, cy]); tab = tab[:, tab.sum(0) > 0]
    return stats.chi2_contingency(tab)[1] if tab.shape[1] > 1 else 1.0


def chi_stat(tab):
    tab = tab[:, tab.sum(0) > 0]
    return stats.chi2_contingency(tab, correction=False)[0]


def perm_hist(hx, hy, B=2000, seed=1):
    """Chi-square of the pooled copies-per-species histograms; null by permuting loci."""
    H = np.vstack([hx, hy]); n = len(hx)
    obs = chi_stat(np.array([hx.sum(0), hy.sum(0)]))
    rng = np.random.default_rng(seed); tot = H.sum(0); ge = 0
    for _ in range(B):
        idx = rng.permutation(len(H))[:n]
        a_ = H[idx].sum(0)
        if chi_stat(np.array([a_, tot - a_])) >= obs: ge += 1
    return (ge + 1) / (B + 1)


TESTS = [  # column, label, kind
    ("lt_leaves", "locus-tree leaves", "chi2"), ("n_dup", "duplications", "chi2"), ("n_loss", "losses", "chi2"),
    ("extra_lineages", "extra lineages", "chi2"), ("height_cu", "gene height (cu)", "KS"),
    ("length_bl_db", "gene total length (subst.)", "KS"), ("nw_height", "Newick height (subst.)", "KS"),
    ("nw_length", "Newick length (subst.)", "KS"), ("cherries", "cherries", "chi2"),
    ("frac_absent", "species with 0 copies (fraction)", "KS"), ("frac_single", "species with 1 copy (fraction)", "KS"),
    ("frac_multi", "species with >=2 copies (fraction)", "KS"), ("max_copies", "largest copies per species", "chi2"),
    ("concordance", "species clades found whole (fraction)", "KS"),
]


def compare(a):
    A = load(a.a); B = load(a.b)
    rows = []
    for col, lab, kind in TESTS:
        x = A[col][~np.isnan(A[col])]; y = B[col][~np.isnan(B[col])]
        p = stats.ks_2samp(x, y).pvalue if kind == 'KS' else chi_counts(x, y)
        rows.append((lab, kind, p, len(x), len(y), x.mean(), y.mean()))
    hx, hy = A['copies_hist'], B['copies_hist']
    mx = (hx * np.arange(HCAP + 1)).sum() / hx.sum(); my = (hy * np.arange(HCAP + 1)).sum() / hy.sum()
    rows.append(("copies per species per family (pooled, capped at 10)", "perm", perm_hist(hx, hy), int(hx.sum()), int(hy.sum()), mx, my))
    bonf = a.alpha / len(rows); fails = 0
    na, nb = a.names.split(',')
    lines = [f"| statistic | test | p | n {na} | n {nb} | mean {na} | mean {nb} |", "|---|---|---|---|---|---|---|"]
    for lab, kind, p, n1, n2, m1, m2 in rows:
        flag = " **fail**" if p < bonf else ""
        fails += p < bonf
        lines.append(f"| {lab} | {kind} | {p:.3g}{flag} | {n1} | {n2} | {m1:.6g} | {m2:.6g} |")
    lines.append(f"\n{a.label}{len(rows)} tests, Bonferroni threshold {bonf:.2g}, failures: {fails}")
    txt = '\n'.join(lines)
    print(txt)
    if a.out: open(a.out, 'w').write(txt + '\n')
    return 1 if fails else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest='cmd', required=True)
    p = sp.add_parser('prep'); p.add_argument('dir'); p.add_argument('nexus'); p.add_argument('--seed', type=int, default=7)
    p = sp.add_parser('run')
    p.add_argument('--bin', required=True); p.add_argument('--nexus', required=True); p.add_argument('--mode', choices=['compat', 'fast'], required=True)
    p.add_argument('--pop', type=int, required=True); p.add_argument('--loci', type=int, default=1000); p.add_argument('--threads', type=int, default=24)
    p.add_argument('--seed', type=int, default=4242); p.add_argument('--xr', action='store_true'); p.add_argument('--work', required=True)
    p.add_argument('--label', required=True); p.add_argument('--simple-rates', action='store_true'); p.add_argument('--keep', action='store_true'); p.add_argument('--no-extract', action='store_true')
    p = sp.add_parser('extract'); p.add_argument('dir'); p.add_argument('out')
    p = sp.add_parser('compare'); p.add_argument('a'); p.add_argument('b'); p.add_argument('--alpha', type=float, default=0.01)
    p.add_argument('--names', default='compat,fast'); p.add_argument('--label', default=''); p.add_argument('--out', default='')
    a = ap.parse_args()
    if a.cmd == 'prep': prep(a)
    elif a.cmd == 'run': sys.exit(run(a))
    elif a.cmd == 'extract': print(extract(a.dir, a.out))
    else: sys.exit(compare(a))


if __name__ == '__main__':
    main()
