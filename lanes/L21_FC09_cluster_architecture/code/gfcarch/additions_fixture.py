"""Synthetic loci with a known answer for the gfcarch 0.2.0 additions, and the per-cell controls built on them.
Fixture evidence = TESTED, never validation on real data. (Kept beside fixture.py, which is unchanged: the 0.1.0 self-test
reads fixture.py byte for byte.)"""
import random

import numpy as np

from . import additions as A
from .controls import make_locus
from .paths import reverse_units


# ------------------------------------------------------------------------------------------------ A1
def h2b_like():
    """6 H2B copies; steps 1, 2, 4 hold one gene of another catalogue family each (H2A, H4, H3), step 3 holds 2 unrelated genes,
    step 5 holds nothing. Known answer: 3 other families; 3 of 5 intervening genes other-family (0.6); 3 of 5 steps (0.6)."""
    units, labels, sim = make_locus(["A+", "A-", "A+", "A-", "A+", "A-"], name="h2b", others={0: 1, 1: 1, 2: 2, 3: 1})
    fam = {"h2b_x1_1": "H2A", "h2b_x2_1": "H4", "h2b_x4_1": "H3"}
    for u in units:
        u["other_family_id"] = fam.get(u["gene_id"], "")
    return units, labels, sim


def unrelated_like():
    """the same layout, every intervening gene without a catalogue family: 0 families, share 0.0, steps 0.0"""
    units, labels, sim = h2b_like()
    for u in units:
        u["other_family_id"] = ""
    return units, labels, sim


# ------------------------------------------------------------------------------------------------ A2 / A3 spacing layouts
def _jit(rng, x, f=0.3):
    return x * math_exp(rng.uniform(-f, f))


def math_exp(x):
    import math
    return math.exp(x)


def two_subarrays(k, rng, gap=300000, within=5000):
    sp = [_jit(rng, within) for _ in range(k - 1)] + [gap] + [_jit(rng, within) for _ in range(k - 1)]
    return make_locus(["A+"] * (2 * k), name="sub2", spacing=sp)


def regular_array(n, rng, within=5000):
    return make_locus(["A+"] * n, name="reg", spacing=[_jit(rng, within, 0.1) for _ in range(n - 1)])


def gradient_array(n, rng, first=1000, ratio=1.5, noise=0.1):
    return make_locus(["A+"] * n, name="grad", spacing=[_jit(rng, first * ratio ** i, noise) for i in range(n - 1)])


def random_positions(n, rng, mean_gap=10000):
    return make_locus(["A+"] * n, name="rnd", spacing=[max(1, g) for g in A.random_gaps(mean_gap * (n - 1), n - 1, rng)])


def class_blocks(k, rng, shuffle=False):
    t = ["A+"] * k + ["B+"] * k
    if shuffle:
        rng.shuffle(t)
    return make_locus(t, name="cls")


# ------------------------------------------------------------------------------------------------ A4 sequences
def dna(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def spacer_fixture(seed=5):
    """5 spacers of 3 kb: 0, 1, 2 identical copies of one sequence; 3 = that sequence with a 1-kb insertion in the middle;
    4 = the same bases shuffled (NEG-). Known answer at k = 20: identical pairs 1.0; insertion pair 1.0 (containment of the
    smaller: only the 20-mers across the insertion point are lost, at most 19, fewer when an inserted base equals the base it
    displaced; the smaller set is the copy without insertion: between (2981 - 19) / 2981 = 0.9936 and 1); shuffled pairs 0.0."""
    rng = random.Random(seed)
    base = dna(3000, rng)
    ins = base[:1500] + dna(1000, rng) + base[1500:]
    sh = list(base)
    rng.shuffle(sh)
    seqs = [base, base, A.revcomp_seq(base), ins, "".join(sh)]
    return [dict(idx=i, name=f"s{i}", seq=s) for i, s in enumerate(seqs)]


# ------------------------------------------------------------------------------------------------ A5 / A9
def te_fixture():
    """4 members (1.5 kb genes, 3 kb steps). TE 1: 1,000 bp inside step 1; TE 2: 600 bp overlapping member 3 (not an interruption);
    TE 3: 50 bp (below the 100-bp limit, ignored). Known answer: te bp in spacers 1,000 of 9,000 = 0.1111; steps with TE 1 of 3;
    member bodies 600 of 6,000 = 0.1."""
    units, labels, sim = make_locus(["A+"] * 4, name="te")
    mem = [u for u in units if u["is_core"]]
    hits = [(mem[0]["end"] + 500, mem[0]["end"] + 1500, "TE_one", 5.0),
            (mem[2]["start0"] + 100, mem[2]["start0"] + 700, "TE_two", 12.0),
            (mem[1]["end"] + 10, mem[1]["end"] + 60, "TE_short", 1.0)]
    return units, hits


def sd_fixture():
    """8 members; a 2-gene block (members 1-2) duplicated twice inside the cluster (copies over members 4-5 and 7-8), and one pair
    whose partner lies outside the span (not counted). Known answer: 2 intra-cluster pairs, 3 blocks, 3 blocks with >= 2 members,
    6 members in blocks (share 0.75)."""
    units, labels, sim = make_locus(["A+"] * 8, name="sd")
    m = [u for u in units if u["is_core"]]

    def blk(i, j):
        return m[i]["start0"], m[j]["end"]
    a, b, c = blk(0, 1), blk(3, 4), blk(6, 7)
    pairs = [(a[0], a[1], b[0], b[1], "SDx1"), (a[0], a[1], c[0], c[1], "SDx2"),
             (m[2]["start0"], m[2]["end"], m[7]["end"] + 500000, m[7]["end"] + 501500, "SDout")]
    return units, pairs


# ------------------------------------------------------------------------------------------------ A6
def family_fixture(rng, planted=True, n_fam=3, per_fam=4, n_feat=6, spread=0.3):
    """n_fam families x per_fam clusters on different chromosomes; planted: each family has its own centre in feature space"""
    X, fam, chrom = [], [], []
    for f in range(n_fam):
        centre = rng.normal(0, 2.0, n_feat) if planted else np.zeros(n_feat)
        for k in range(per_fam):
            X.append(centre + rng.normal(0, spread if planted else 2.0, n_feat))
            fam.append(f"F{f}")
            chrom.append(f"chr{f}_{k}")
    return np.array(X), fam, chrom


# ------------------------------------------------------------------------------------------------ controls (per cell)
def plan(reps=30):
    return (f"additions controls: {reps} synthetic loci per cell, each cell judged alone; POS- cell passes at >= {int(0.8 * reps)}/{reps}, "
            f"NEG- cell at <= {max(1, int(0.05 * reps))}/{reps}; resolution 1/{reps}; cells: A2 spacing 4 cases x 3 sizes, A2 class 2 x 3, A3 3 x 3, A6 2 x 1 (29 cells)")


def run(reps=30, seed=20261201, progress=None):
    rows = []
    cfg = A.ADD

    def cell(group, add, case, size_label, n_called, n, note=""):
        crit = f">= {int(0.8 * n)}/{n}" if group == "POS-" else f"<= {max(1, int(0.05 * n))}/{n}"
        ok = n_called >= int(0.8 * n) if group == "POS-" else n_called <= max(1, int(0.05 * n))
        rows.append(dict(control_group=group, addition=add, case=case, cell=size_label, n_tested=n, n_called=n_called,
                         rate=n_called / n, criterion=crit, passed=bool(ok), note=note))
        if progress:
            progress(f"{group} {add} {case} {size_label}: {n_called}/{n}")
    # A2 spacing
    for k in (3, 5, 10):
        rng = random.Random(f"{seed}|sub|{k}")
        c = sum(A.spacing_segments(two_subarrays(k, rng)[0], rng, cfg)["n_subarrays"] == 2 for _ in range(reps))
        cell("POS-", "A2 spacing change point", "two planted subarrays, 300-kb gap", f"{k} + {k} genes", c, reps, "called = exactly 2 subarrays")
    for name, gen, sizes in (("regular array", regular_array, (6, 10, 20)), ("random positions (spatial null)", random_positions, (6, 10, 20)),
                             ("monotone density gradient (must not be cut)", gradient_array, (8, 12, 20))):
        for n in sizes:
            rng = random.Random(f"{seed}|{name}|{n}")
            c = sum(A.spacing_segments(gen(n, rng)[0], rng, cfg)["n_subarrays"] >= 2 for _ in range(reps))
            cell("NEG-", "A2 spacing change point", name, f"{n} genes", c, reps)
    # A2 class path
    for k in (5, 8, 12):
        rng = random.Random(f"{seed}|cls|{k}")
        c = 0
        for _ in range(reps):
            u, lab, _s = class_blocks(k, rng)
            c += len(A.class_segments([lab[x["gene_id"]] for x in u], rng, cfg)["segments"]) >= 2
        note = "OUTSIDE the design range: 2 of 252 orders of 5 + 5 are as split, P cannot reliably reach 0.01" if k == 5 else ""
        cell("POS-", "A2 class change point", "two class blocks A..A B..B", f"{k} + {k} genes", c, reps, note)
        rng = random.Random(f"{seed}|clsneg|{k}")
        c = 0
        for _ in range(reps):
            u, lab, _s = class_blocks(k, rng, shuffle=True)
            c += len(A.class_segments([lab[x["gene_id"]] for x in u], rng, cfg)["segments"]) >= 2
        cell("NEG-", "A2 class change point", "order shuffled given composition", f"{k} + {k} genes", c, reps)
    # A3
    for name, grp, gen in (("planted monotone spacing", "POS-", lambda n, r: gradient_array(n, r, ratio=1.3, noise=0.1)),
                           ("random positions (spatial null)", "NEG-", random_positions), ("regular array", "NEG-", regular_array)):
        for n in (8, 12, 20):
            rng = random.Random(f"{seed}|trend|{name}|{n}")
            c = sum(bool(A.spacing_trend(gen(n, rng)[0], rng, cfg)["spacing_trend_supported"]) for _ in range(reps))
            cell(grp, "A3 density gradient", name, f"{n} genes", c, reps)
    # A6
    for planted in (True, False):
        nrng = np.random.default_rng(seed + int(planted))
        c = 0
        for _ in range(reps):
            X, fam, chrom = family_fixture(nrng, planted=planted)
            res, _r = A.family_similarity_test(X, fam, chrom, nrng, n_perm=199)
            c += res["p_more_alike_than_permuted_labels"] <= 0.01
        cell("POS-" if planted else "NEG-", "A6 same-family similarity", "3 families x 4 clusters, planted shared shape" if planted else "no family structure (labels arbitrary)",
             "12 clusters", c, reps, "alpha 0.01, 199 permutations")
    return rows


def reversal_pairs(n=20, seed=3):
    """random loci and their whole-locus reversal (for the invariance tests)"""
    rng = random.Random(seed)
    out = []
    for i in range(n):
        m = rng.randint(6, 14)
        toks = [rng.choice("ABC") + rng.choice("+-") for _ in range(m)]
        sp = [rng.randint(500, 60000) for _ in range(m - 1)]
        oth = {j: rng.randint(1, 2) for j in range(m - 1) if rng.random() < 0.3}
        units, labels, sim = make_locus(toks, name=f"rv{i}", spacing=sp, others=oth)
        for u in units:
            if u["unit_kind"] == "other_gene" and rng.random() < 0.5:
                u["other_family_id"] = rng.choice(["F1", "F2"])
        out.append((units, reverse_units(units), labels, sim))
    return out
