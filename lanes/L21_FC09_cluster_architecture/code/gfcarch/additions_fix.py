"""gfcarch 0.2.1: the fix round after the independent verifier (REPORT_L21_additions_verifier_2026-12-01.txt, U01-U13).
Pure functions; `additions_run.py` calls them. What each replaces is named with the verifier point.

U01  spacing_structure   one boundary step per cluster, TWO nulls (random positions; the cluster's own steps reshuffled), 999 draws,
                         no early stop; the call is made later over all clusters (Benjamini-Hochberg). "One long step" is its own
                         state: it is a property of the joining rule, not a subarray. No median of two steps.
U01d strand_runs         orientation runs as their own descriptor (the spacing test cannot see orientation)
U02  gradient_power      power of the gradient test on planted gradients at the OBSERVED spacing variability, by cluster size
U03  classify_intervening four classes of labelled intervening genes (own label / same family unit / broad domain label / other unit)
U04  canon_kmers_lc, jaccard   low-complexity 20-mers removed (rule below); Jaccard beside containment
U05  sd_blocks_v2        intra-cluster SD pairs split into 'self-offset' (the array aligned against itself) and 'separate copies'
U06  stratified_agreement  re-pairing within size classes
U09  single_threshold    how well ONE threshold on one feature reproduces a two-group cut"""
import math
import random
from collections import Counter

import numpy as np

from . import additions as A
from . import modules as M
from .paths import members

FIX = {
    "structure": {"min_side_members": 3, "min_members": 6, "n_draws": 999, "min_gap_ratio": 5.0, "bh_q": 0.05},
    "lowcomplexity_max_period": 6,       # a 20-mer that equals itself shifted by 1-6 bases (homopolymer ... hexamer repeat) is removed
    "power": {"sizes": [8, 10, 15, 25, 40, 60, 100], "folds": [3.0, 10.0], "reps": 60, "target": 0.8},
    "agreement": {"n_perm": 1999, "size_classes": 4},
}


def bh(pvals):
    """Benjamini-Hochberg q values (nan stays nan)"""
    p = np.asarray(pvals, float)
    q = np.full(len(p), np.nan)
    ok = np.where(~np.isnan(p))[0]
    if not len(ok):
        return q
    o = ok[np.argsort(p[ok])]
    m = len(o)
    v = p[o] * m / np.arange(1, m + 1)
    v = np.minimum.accumulate(v[::-1])[::-1]
    q[o] = np.minimum(v, 1.0)
    return q


# ------------------------------------------------------------------------------------------------ U01
def _side(v):
    """summary of the steps of one side: median of >= 3 steps; the LARGER step when the side has only 1 or 2 (never a median of
    two values: verifier U01e)"""
    if len(v) >= 3:
        s = sorted(v)
        m = len(s)
        return s[m // 2] if m % 2 else 0.5 * (s[m // 2 - 1] + s[m // 2])
    return max(v)


def _boundary(x, ms):
    """best boundary step of the log steps x (members 0..len(x)); each side keeps >= ms members"""
    m = len(x)
    best = None
    for j in range(ms - 1, m - ms + 1):
        c = x[j] - max(_side(x[:j]), _side(x[j + 1:]))
        if best is None or c > best[0] + 1e-12:
            best = (c, j)
    return best


def spacing_structure(units, rng, cfg=None):
    """-> dict. P values only; the call (subarrays / one long step / none) is made by `structure_calls` over all clusters."""
    c = (cfg or FIX)["structure"]
    mem = members(units)
    n = len(mem)
    out = dict(structure_tested=False, structure_reason="", boundary_step=float("nan"), boundary_step_bp=float("nan"), boundary_contrast=float("nan"),
               boundary_is_largest_step=None, boundary_over_second_largest=float("nan"), boundary_members_left=float("nan"), boundary_members_right=float("nan"),
               p_position_null=float("nan"), p_step_shuffle_null=float("nan"), structure_draws=0, boundary_other_genes=float("nan"),
               boundary_pseudogene_records=float("nan"), boundary_other_gene_labels="")
    if n < c["min_members"]:
        out["structure_reason"] = f"{n} members < {c['min_members']}: not tested"
        return out
    d = A.step_distances(mem)
    tot = float(sum(d))
    if tot <= 0:
        out["structure_reason"] = "all step distances are 0: not tested"
        return out
    x = [math.log10(v + 1.0) for v in d]
    ms = c["min_side_members"]
    bb = _boundary(x, ms)
    m = len(d)
    nd = c["n_draws"]
    h1 = h2 = 0
    xs = list(x)
    for _ in range(nd):
        g = [math.log10(v + 1.0) for v in A.random_gaps(tot, m, rng)]
        if _boundary(g, ms)[0] >= bb[0] - 1e-12:
            h1 += 1
        rng.shuffle(xs)
        if _boundary(xs, ms)[0] >= bb[0] - 1e-12:
            h2 += 1
    j = bb[1]
    srt = sorted(d, reverse=True)
    idx = [i for i, u in enumerate(units) if u["is_core"]]
    seg = units[idx[j] + 1:idx[j + 1]]
    labs = Counter()
    for u in seg:
        if u["unit_kind"] == "other_gene":
            for l in str(u.get("other_family_id") or "").split(";"):
                if l and l != "nan":
                    labs[l] += 1
    out.update(structure_tested=True, boundary_step=j + 1, boundary_step_bp=int(d[j]), boundary_contrast=bb[0],
               boundary_is_largest_step=bool(d[j] == srt[0] and (len(srt) < 2 or srt[1] < srt[0])),
               boundary_over_second_largest=(d[j] / srt[1]) if len(srt) > 1 and srt[1] > 0 and d[j] == srt[0] else float("nan"),
               boundary_members_left=j + 1, boundary_members_right=n - j - 1,
               p_position_null=(1 + h1) / (1 + nd), p_step_shuffle_null=(1 + h2) / (1 + nd), structure_draws=nd,
               boundary_other_genes=sum(u["unit_kind"] == "other_gene" for u in seg),
               boundary_pseudogene_records=sum(u["unit_kind"] == "pseudogene_record" for u in seg),
               boundary_other_gene_labels=";".join(f"{k}:{v}" for k, v in sorted(labs.items(), key=lambda t: (-t[1], t[0]))))
    return out


def structure_calls(rows, cfg=None):
    """rows: per-cluster dicts with the fields of spacing_structure. Adds q values (BH over the tested clusters) and the state.
    states (descriptive):
      subarrays       q <= 0.05 under BOTH nulls, contrast >= log10(ratio), >= 3 members each side, and the boundary step holds no other gene
      one long step   q <= 0.05 under the position null and contrast >= log10(ratio), but not 'subarrays': one intergenic step much longer
                      than its neighbours (its length and the genes inside are reported); a property of the joining rule
      no boundary     tested, neither
      not tested      fewer than 6 members"""
    c = (cfg or FIX)["structure"]
    q1 = bh([r.get("p_position_null", float("nan")) for r in rows])
    q2 = bh([r.get("p_step_shuffle_null", float("nan")) for r in rows])
    thr = math.log10(c["min_gap_ratio"])
    for r, a, b in zip(rows, q1, q2):
        r["q_position_null"], r["q_step_shuffle_null"] = float(a), float(b)
        if not r.get("structure_tested"):
            r["spacing_structure"] = "not tested"
            r["subarrays_called"] = r["one_long_step"] = ""
            continue
        big = r["boundary_contrast"] >= thr
        sub = bool(big and a <= c["bh_q"] and b <= c["bh_q"] and r["boundary_other_genes"] == 0)
        lng = bool(big and a <= c["bh_q"] and not sub)
        r["spacing_structure"] = "subarrays" if sub else "one long step" if lng else "no boundary"
        r["subarrays_called"], r["one_long_step"] = sub, lng
    return rows


def strand_runs(units):
    """orientation runs of the members in coordinate order -> descriptor fields (reversal: the run list is read backwards with the
    signs flipped; the counts are unchanged)"""
    mem = members(units)
    st = [u["strand_chrom"] for u in mem if u["strand_chrom"] in ("+", "-")]
    runs = []
    for s in st:
        if runs and runs[-1][0] == s:
            runs[-1][1] += 1
        else:
            runs.append([s, 1])
    bounds, k = [], 0
    for s, n in runs[:-1]:
        k += n
        bounds.append(k)
    return dict(n_strand_runs=len(runs), strand_runs=" ".join(f"{n}{s}" for s, n in runs), strand_run_boundaries_after_member=";".join(map(str, bounds)),
                longest_strand_run=max((n for _, n in runs), default=0), strand_runs_ge3=sum(1 for _, n in runs if n >= 3))


# ------------------------------------------------------------------------------------------------ U02
def gradient_power(noise_sd, cfg_fix=None, cfg_add=None, seed=20261201, progress=None):
    """planted monotone gradient: the step distance grows by `fold` from the first to the last step (log-linear), with log10-normal
    noise of SD `noise_sd` (= the observed dispersion of log10 step distance in the run). -> rows (size, fold, power)"""
    from .controls import make_locus
    c = (cfg_fix or FIX)["power"]
    rows = []
    for n in c["sizes"]:
        for fold in c["folds"]:
            rng = random.Random(f"{seed}|power|{n}|{fold}|{noise_sd:.3f}")
            hit = 0
            for _ in range(c["reps"]):
                sp = [3000.0 * fold ** (i / max(1, n - 2)) * 10 ** rng.gauss(0, noise_sd) for i in range(n - 1)]
                u, _, _ = make_locus(["A+"] * n, name="pw", spacing=sp)
                hit += bool(A.spacing_trend(u, rng, cfg_add or A.ADD)["spacing_trend_supported"])
            rows.append(dict(control_group="POS-", n_members=n, gradient_fold_first_to_last_step=fold, log10_noise_sd=noise_sd, n_loci=c["reps"],
                             n_supported=hit, power=hit / c["reps"]))
            if progress:
                progress(f"power n {n} fold {fold}: {hit}/{c['reps']}")
    return rows


def min_testable_size(power_rows, fold=10.0, target=0.8):
    ok = sorted(r["n_members"] for r in power_rows if r["gradient_fold_first_to_last_step"] == fold and r["power"] >= target)
    return ok[0] if ok else None


# ------------------------------------------------------------------------------------------------ U03
CLASSES = ("own_label_elsewhere", "same_family_unit", "broad_label_only", "other_family_unit")


class Catalogue:
    """label -> family unit (R1) and the broad domain labels, from the W34 copy table (01_copies.tsv; columns hap, gene_id, gfc_id,
    membership_rule, R1_family_unit). `source` is written into the output rows: the copy table rests on catalogue membership M046
    (name + orthogroup rule), so it changes when the catalogue is rebuilt after a new OrthoFinder run."""

    def __init__(self, unit_of_label, broad, labels_of_gene, source=""):
        self.unit_of_label, self.broad, self.labels_of_gene, self.source = unit_of_label, set(broad), labels_of_gene, source

    @classmethod
    def read(cls, path):
        import pandas as pd
        cp = pd.read_csv(path, sep="\t", low_memory=False, usecols=["hap", "gene_id", "gfc_id", "membership_rule", "R1_family_unit"])
        broad = set(cp[cp.membership_rule.astype(str).str.contains("broad")].gfc_id)
        uol = {k: set(v.dropna()) for k, v in cp.groupby("gfc_id")["R1_family_unit"]}
        log = {}
        for h, g, l in zip(cp.hap, cp.gene_id, cp.gfc_id):
            log.setdefault((h, g), set()).add(l)
        return cls(uol, broad, log, source=path)

    def klass(self, family, hap, gene_id, labels):
        fu = self.unit_of_label.get(family) or {family}
        lu = set()
        for l in labels:
            lu |= self.unit_of_label.get(l) or {l}
        if family in self.labels_of_gene.get((hap, gene_id), ()):
            return "own_label_elsewhere"
        if lu & fu:
            return "same_family_unit"
        if set(labels) <= self.broad:
            return "broad_label_only"
        return "other_family_unit"


def classify_intervening(units, family, hap, cat):
    """-> (features, gene rows). Headline features use the class 'other_family_unit' only."""
    mem = members(units)
    n = len(mem)
    idx = [i for i, u in enumerate(units) if u["is_core"]]
    cnt = Counter()
    rows = []
    n_oth = steps = 0
    units_seen = Counter()
    for k, (a, b) in enumerate(zip(idx, idx[1:]), 1):
        hit = False
        for u in units[a + 1:b]:
            if u["unit_kind"] != "other_gene":
                continue
            n_oth += 1
            labs = [x for x in str(u.get("other_family_id") or "").split(";") if x and x != "nan"]
            kl = cat.klass(family, hap, u["gene_id"], labs) if labs else "no_catalogue_label"
            cnt[kl] += 1
            if kl == "other_family_unit":
                hit = True
                for l in labs:
                    if l not in cat.broad:
                        units_seen.update(cat.unit_of_label.get(l) or {l})
            rows.append(dict(step=k, gene_id=u["gene_id"], labels=";".join(labs), intervening_class=kl))
        steps += hit
    f = dict(n_intervening_own_label_elsewhere=cnt["own_label_elsewhere"], n_intervening_same_family_unit=cnt["same_family_unit"],
             n_intervening_broad_label_only=cnt["broad_label_only"], n_intervening_other_family_unit=cnt["other_family_unit"],
             n_intervening_no_catalogue_label=cnt["no_catalogue_label"],
             n_other_family_units=len(units_seen),
             other_family_unit_gene_share=(cnt["other_family_unit"] / n_oth) if n_oth else float("nan"),
             steps_with_other_family_unit_fraction=(steps / (n - 1)) if n >= 2 else float("nan"),
             other_family_units=";".join(f"{k}:{v}" for k, v in sorted(units_seen.items(), key=lambda t: (-t[1], str(t[0])))),
             family_is_broad_label=bool(family in cat.broad))
    return f, rows


# ------------------------------------------------------------------------------------------------ U04
def canon_kmers_lc(codes, k, max_period=None):
    """as additions.canon_kmers, plus the same set with low-complexity k-mers removed. Rule: a k-mer is low-complexity when it
    equals itself shifted by p bases for some p in 1..max_period (homopolymers, di- to hexanucleotide repeats); the property is the
    same on both strands. -> (all, without low-complexity)"""
    mp = max_period or FIX["lowcomplexity_max_period"]
    n = len(codes) - k + 1
    if n <= 0:
        z = np.zeros(0, dtype=np.uint64)
        return z, z
    bad = codes > 3
    c = np.where(bad, 0, codes).astype(np.uint64)
    f = np.zeros(n, dtype=np.uint64)
    r = np.zeros(n, dtype=np.uint64)
    three = np.uint64(3)
    for j in range(k):
        w = c[j:j + n]
        f = (f << np.uint64(2)) | w
        r = r | ((three - w) << np.uint64(2 * j))
    lc = np.zeros(n, dtype=bool)
    for p in range(1, mp + 1):
        mask = np.uint64((1 << (2 * (k - p))) - 1)
        lc |= (f >> np.uint64(2 * p)) == (f & mask)
    km = np.minimum(f, r)
    if bad.any():
        cs = np.concatenate(([0], np.cumsum(bad)))
        ok = (cs[k:k + n] - cs[:n]) == 0
        km, lc = km[ok], lc[ok]
    return np.unique(km), np.unique(km[~lc])


def jaccard(a, b):
    if not len(a) or not len(b):
        return float("nan")
    i = len(np.intersect1d(a, b, assume_unique=True))
    return float(i) / (len(a) + len(b) - i)


def spacer_matrix_v2(elements, cfg=None):
    """pair rows with: c20 (shared exact 20-mers / 20-mers of the smaller element), j20 (Jaccard), shared_over_larger,
    c20_lowcomplexity_removed, c13, c20_te_excluded, lengths. Nothing here is called homology: it is sharing of exact k-mers."""
    c = (cfg or A.ADD)["spacer"]
    ks = []
    for el in elements:
        cd = A.encode(el["seq"])
        k20, k20lc = canon_kmers_lc(cd, c["k_primary"])
        k13 = A.canon_kmers(cd, c["k_second"])
        km = A.canon_kmers(A.encode(el["masked_seq"]), c["k_primary"]) if el.get("masked_seq") is not None else None
        ks.append((k20, k13, km, k20lc))
    rows = []
    for a in range(len(elements)):
        for b in range(a + 1, len(elements)):
            X, Y = ks[a], ks[b]
            ok = len(X[0]) >= c["min_kmers"] and len(Y[0]) >= c["min_kmers"]
            r = dict(i=elements[a]["idx"], j=elements[b]["idx"], name_i=elements[a]["name"], name_j=elements[b]["name"],
                     len_i=len(elements[a]["seq"]), len_j=len(elements[b]["seq"]), adjacent=bool(elements[b]["idx"] - elements[a]["idx"] == 1),
                     c20=float("nan"), j20=float("nan"), shared_over_larger=float("nan"), c20_lowcomplexity_removed=float("nan"), c13=float("nan"),
                     c20_te_excluded=float("nan"))
            if ok:
                sh = len(np.intersect1d(X[0], Y[0], assume_unique=True))
                r["c20"] = sh / min(len(X[0]), len(Y[0]))
                r["shared_over_larger"] = sh / max(len(X[0]), len(Y[0]))
                r["j20"] = sh / (len(X[0]) + len(Y[0]) - sh)
                r["c13"] = A.containment(X[1], Y[1])
                if len(X[3]) >= c["min_kmers"] and len(Y[3]) >= c["min_kmers"]:
                    r["c20_lowcomplexity_removed"] = A.containment(X[3], Y[3])
            if X[2] is not None and Y[2] is not None and len(X[2]) >= c["min_kmers"] and len(Y[2]) >= c["min_kmers"]:
                r["c20_te_excluded"] = A.containment(X[2], Y[2])
            rows.append(r)
    return rows


def spacer_features_v2(sp_rows, gb_rows):
    """the added per-cluster summaries (Jaccard, low-complexity removed, spacer length range)"""
    ok = [r for r in sp_rows if not A.nan(r["c20"])]
    f = dict(spacer_jaccard_median=float("nan"), spacer_sim_lowcomplexity_removed_median=float("nan"), gene_body_jaccard_median=float("nan"),
             spacer_length_ratio_max_over_min=float("nan"))
    if ok:
        f["spacer_jaccard_median"] = float(np.median([r["j20"] for r in ok]))
        lc = [r["c20_lowcomplexity_removed"] for r in ok if not A.nan(r["c20_lowcomplexity_removed"])]
        if lc:
            f["spacer_sim_lowcomplexity_removed_median"] = float(np.median(lc))
        ln = [r["len_i"] for r in ok] + [r["len_j"] for r in ok]
        f["spacer_length_ratio_max_over_min"] = max(ln) / max(1, min(ln))
    gb = [r["j20"] for r in gb_rows if not A.nan(r["j20"])]
    if gb:
        f["gene_body_jaccard_median"] = float(np.median(gb))
    return f


# ------------------------------------------------------------------------------------------------ U05
def sd_blocks_v2(units, pairs, cfg=None):
    """pairs: [(s1, e1, s2, e2, pair_id)] on the cluster's chromosome. A pair whose two copies OVERLAP each other is 'self-offset':
    the array aligned against itself shifted by |s2 - s1| bp (a candidate tandem unit length), not a duplicated block that holds the
    genes. 'Nested' (flag S6) is counted from pairs with separate copies only. -> (features, block rows, pair rows)"""
    c = (cfg or A.ADD)["sd"]
    mem = members(units)
    if not units:
        return {}, [], []
    lo, hi = min(u["start0"] for u in units), max(u["end"] for u in units)
    inside = [p for p in pairs if lo <= p[0] and p[1] <= hi and lo <= p[2] and p[3] <= hi]
    prow, sep, off = [], [], []
    for p in inside:
        self_ = min(p[1], p[3]) > max(p[0], p[2])
        prow.append(dict(pair_id=p[4], copy1_start0=p[0], copy1_end=p[1], copy2_start0=p[2], copy2_end=p[3],
                         pair_class="self-offset" if self_ else "separate copies", offset_bp=abs(p[2] - p[0]) if self_ else ""))
        (off if self_ else sep).append(p)

    def cov(ps):
        mg = A._Merged([(p[0], p[1]) for p in ps] + [(p[2], p[3]) for p in ps])
        return mg, [u for u in mem if (u["end"] - u["start0"]) > 0 and A.covered_bp(mg, u["start0"], u["end"]) / (u["end"] - u["start0"]) >= c["min_member_overlap"]]
    mg_all, in_all = cov(inside)
    mg_sep, in_sep = cov(sep)
    mg_off, in_off = cov(off)
    rows = []
    n2sep = n2off = 0
    for k, (s, e) in enumerate(mg_all.iv, 1):
        ps = [p for p in inside if (p[0] < e and s < p[1]) or (p[2] < e and s < p[3])]
        only_off = all(min(p[1], p[3]) > max(p[0], p[2]) for p in ps)
        g = [u["gene_id"] for u in in_all if u["start0"] < e and s < u["end"]]
        offs = sorted(abs(p[2] - p[0]) for p in ps if min(p[1], p[3]) > max(p[0], p[2]))
        if len(g) >= 2:
            n2off += only_off
            n2sep += not only_off
        rows.append(dict(block=k, start0=int(s), end=int(e), length_bp=int(e - s), n_members=len(g), members=";".join(g),
                         pairs=";".join(str(p[4]) for p in ps),
                         block_reading=(f"tandem unit of {offs[len(offs) // 2]} bp (offset)" if only_off else "holds a pair with separate copies"),
                         n_self_offset_pairs=len(offs)))
    f = dict(n_intra_cluster_sd_pairs=len(inside), n_self_offset_pairs=len(off), n_separate_copy_pairs=len(sep),
             n_intra_cluster_blocks=len(mg_all.iv), n_blocks_ge2_members_separate_copies=n2sep, n_blocks_ge2_members_self_offset_only=n2off,
             members_in_intra_cluster_sd_blocks=len(in_all), members_in_separate_copy_sd_blocks=len(in_sep),
             members_in_separate_copy_sd_blocks_share=(len(in_sep) / len(mem)) if mem else float("nan"),
             members_in_self_offset_alignment=len(in_off),
             tandem_unit_offset_bp_median=float(np.median([abs(p[2] - p[0]) for p in off])) if off else float("nan"))
    return f, rows, prow


# ------------------------------------------------------------------------------------------------ U06
def size_classes(n_a, n_b, q=4):
    def bins(x):
        e = np.unique(np.quantile(x, np.linspace(0, 1, q + 1)))
        return np.clip(np.searchsorted(e, x, side="right") - 1, 0, max(0, len(e) - 2))
    return bins(np.log10(np.asarray(n_a, float))) * 10 + bins(np.log10(np.asarray(n_b, float)))


def stratified_agreement(x, y, strata, rng, n_perm=1999):
    """concordance of two boolean vectors (pairs) against re-pairing of y (a) freely and (b) within the strata.
    -> dict(concordance, free median / q95 / P, stratified median / q95 / P)"""
    x, y, strata = np.asarray(x, bool), np.asarray(y, bool), np.asarray(strata)
    conc = float((x == y).mean())
    groups = [np.where(strata == s)[0] for s in np.unique(strata)]
    free, strat = [], []
    for _ in range(n_perm):
        free.append(float((x == y[rng.permutation(len(y))]).mean()))
        yy = y.copy()
        for ix in groups:
            yy[ix] = y[rng.permutation(ix)]
        strat.append(float((x == yy).mean()))
    free, strat = np.array(free), np.array(strat)
    return dict(concordance=conc, NEG_free_repairing_median=float(np.median(free)), NEG_free_repairing_q95=float(np.percentile(free, 95)),
                p_free_repairing=(1 + int((free >= conc - 1e-12).sum())) / (1 + n_perm),
                NEG_size_stratified_median=float(np.median(strat)), NEG_size_stratified_q95=float(np.percentile(strat, 95)),
                p_size_stratified=(1 + int((strat >= conc - 1e-12).sum())) / (1 + n_perm), n_perm=n_perm, n_size_strata=len(groups))


# ------------------------------------------------------------------------------------------------ U09
def single_threshold(values, group):
    """best single threshold on one feature for reproducing a two-group labelling: -> (threshold, share of loci on the same side,
    Jaccard of the smaller group). values with nan are left out."""
    v = np.asarray(values, float)
    g = np.asarray(group)
    ok = ~np.isnan(v)
    v, g = v[ok], g[ok]
    if len(v) < 4 or len(set(g)) != 2:
        return float("nan"), float("nan"), float("nan"), int(len(v))
    small = min(set(g), key=lambda k: (g == k).sum())
    t = g == small
    best = (0.0, float("nan"), 0.0)
    for thr in np.unique(v):
        for pred in (v >= thr, v < thr):
            acc = float((pred == t).mean())
            if acc > best[0]:
                u = (pred | t).sum()
                best = (acc, float(thr), float((pred & t).sum() / u) if u else 0.0)
    return best[1], best[0], best[2], int(len(v))
