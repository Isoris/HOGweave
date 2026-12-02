"""L1 sequence classes: pairwise protein similarity inside a homologous family (copies of both haplotypes pooled), then
classes at several identity / coverage cut-offs, independent of physical order.

Similarity evidence = local protein alignment (Smith-Waterman). Per pair, kept raw:
  identity  = identical columns / alignment columns
  coverage  = alignment columns / length of the LONGER protein (capped at 1)
  sim       = identical columns / length of the longer protein  (one number that falls with both divergence and truncation)
Linkage = COMPLETE: two copies are in one class only if EVERY pair of the class passes the cut-off. Single linkage would join
a and c through b when a-c fails (chaining of incompatible copies); the number of classes that single linkage would have
merged is reported per family and cut-off (`chaining_audit`). A copy without a protein is its own flagged class.
Any other pair evidence (for example the multi-k matcher after its validation) can be supplied as a `Similarity` object
built with `from_pairs`; nothing downstream depends on the aligner."""
import hashlib
import os

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

AA_OK = set("ARNDCQEGHILKMFPSTWYVBZX*")


def _clean(s):
    return "".join(c if c in AA_OK else "X" for c in s.upper())


class Similarity:
    """symmetric pair evidence of one family: ids + identity / coverage / sim matrices (nan = no evidence)"""

    def __init__(self, ids, ident, cov, sim, source="", no_protein=()):
        self.ids = list(ids)
        self.idx = {g: i for i, g in enumerate(self.ids)}
        self.ident, self.cov, self.sim = ident, cov, sim
        self.source = source
        self.no_protein = set(no_protein)

    def get(self, a, b, what="sim"):
        i, j = self.idx.get(a), self.idx.get(b)
        if i is None or j is None:
            return float("nan")
        return float(getattr(self, what)[i, j])

    @classmethod
    def from_pairs(cls, ids, rows, source="pairs table"):
        """rows: (a, b, identity, coverage[, sim])"""
        n = len(ids)
        idx = {g: i for i, g in enumerate(ids)}
        I, C, S = (np.full((n, n), np.nan) for _ in range(3))
        for r in rows:
            i, j = idx[r[0]], idx[r[1]]
            s = r[4] if len(r) > 4 else r[2] * r[3]
            for M, v in ((I, r[2]), (C, r[3]), (S, s)):
                M[i, j] = M[j, i] = v
        for M in (I, C, S):
            np.fill_diagonal(M, 1.0)
        return cls(ids, I, C, S, source)


def align_family(seqs, align_cfg, progress=None, known=None):
    """seqs: {gene_id: protein or ''}. -> Similarity (all pairs aligned; copies without protein keep nan rows).
    known: a Similarity whose pairs are reused when both copies are in it (the caller checks that the sequences are the same)."""
    import parasail
    ids = sorted(seqs)
    n = len(ids)
    I, C, S = (np.full((n, n), np.nan) for _ in range(3))
    mat = getattr(parasail, align_cfg.get("matrix", "blosum62"))
    go, ge = int(align_cfg.get("gap_open", 11)), int(align_cfg.get("gap_extend", 1))
    clean = [_clean(seqs[g]) if seqs[g] else "" for g in ids]
    kidx = [known.idx.get(g) if known is not None else None for g in ids]
    n_new = 0
    for i in range(n):
        if not clean[i]:
            continue
        I[i, i] = C[i, i] = S[i, i] = 1.0
        prof = None
        for j in range(i + 1, n):
            if not clean[j]:
                continue
            if kidx[i] is not None and kidx[j] is not None and not np.isnan(known.ident[kidx[i], kidx[j]]):
                a, b = kidx[i], kidx[j]
                I[i, j] = I[j, i] = known.ident[a, b]
                C[i, j] = C[j, i] = known.cov[a, b]
                S[i, j] = S[j, i] = known.sim[a, b]
                continue
            if prof is None:
                prof = parasail.profile_create_stats_16(clean[i], mat)
            r = parasail.sw_stats_striped_profile_16(prof, clean[j], go, ge)
            if r.saturated:
                r = parasail.sw_stats_striped_32(clean[i], clean[j], go, ge, mat)
            n_new += 1
            L = max(len(clean[i]), len(clean[j]))
            if r.length > 0:
                I[i, j] = I[j, i] = r.matches / r.length
                C[i, j] = C[j, i] = min(1.0, r.length / L)
                S[i, j] = S[j, i] = r.matches / L
            else:
                I[i, j] = I[j, i] = C[i, j] = C[j, i] = S[i, j] = S[j, i] = 0.0
        if progress and i % 50 == 0:
            progress(i, n)
    out = Similarity(ids, I, C, S, f"parasail sw_stats {align_cfg.get('matrix', 'blosum62')} open {go} extend {ge}",
                     [g for g, s in zip(ids, clean) if not s])
    out.n_new_pairs = n_new
    return out


def _h(seq):
    return hashlib.sha1(seq.encode()).hexdigest()[:12]


def cached_family(seqs, align_cfg, cache_dir, family_id):
    """one store per family, shared by every run that uses the same alignment settings: pairs already aligned (same copy id,
    same sequence) are reused, only the missing pairs are aligned, and the store is saved as the union (resume after a stop;
    another cluster rule aligns only its new copies). -> (Similarity of exactly `seqs`, True when nothing had to be aligned)"""
    if not cache_dir:
        return align_family(seqs, align_cfg), False
    os.makedirs(cache_dir, exist_ok=True)
    safe = "".join(c if c.isalnum() else "_" for c in str(family_id))
    akey = hashlib.sha1(repr(sorted(align_cfg.items())).encode()).hexdigest()[:8]
    f = os.path.join(cache_dir, f"simstore_{safe}_{akey}.npz")
    known = None
    kseq = {}
    if os.path.exists(f):
        with np.load(f, allow_pickle=False) as zf:
            z = {k: zf[k] for k in ("ids", "hashes", "ident", "cov", "sim")}
        kid = [str(x) for x in z["ids"]]
        kh = [str(x) for x in z["hashes"]]
        ok = [i for i, (g, h) in enumerate(zip(kid, kh)) if g not in seqs or _h(seqs[g]) == h]     # a copy whose sequence changed is dropped
        known = Similarity([kid[i] for i in ok], z["ident"][np.ix_(ok, ok)], z["cov"][np.ix_(ok, ok)], z["sim"][np.ix_(ok, ok)])
        kseq = {kid[i]: kh[i] for i in ok}
    s = align_family(seqs, align_cfg, known=known)
    if s.n_new_pairs or known is None:
        # union store: the copies of this call + the copies only the store knows
        only = [g for g in (known.ids if known is not None else []) if g not in seqs]
        ids = s.ids + only
        n = len(ids)
        U = {k: np.full((n, n), np.nan) for k in ("ident", "cov", "sim")}
        m = len(s.ids)
        for k in U:
            U[k][:m, :m] = getattr(s, k)
        if only:
            oi = [known.idx[g] for g in only]
            for k in U:
                U[k][m:, m:] = getattr(known, k)[np.ix_(oi, oi)]
            for a, g in enumerate(s.ids):
                if g in known.idx:
                    for k in U:
                        v = getattr(known, k)[known.idx[g], oi]
                        U[k][a, m:] = v
                        U[k][m:, a] = v
        hs = [_h(seqs[g]) if g in seqs else kseq[g] for g in ids]
        np.savez_compressed(f + ".part.npz", ids=np.array(ids), hashes=np.array(hs), ident=U["ident"], cov=U["cov"], sim=U["sim"])
        os.replace(f + ".part.npz", f)
    return s, s.n_new_pairs == 0


def letters(k):
    """0 -> A, 25 -> Z, 26 -> AA ..."""
    s = ""
    k += 1
    while k:
        k, r = divmod(k - 1, 26)
        s = chr(65 + r) + s
    return s


def classes(sim, identity_min, coverage_min, linkage_method="complete"):
    """-> (labels {gene: class label}, rows [per-gene dict], audit dict). Class letters by decreasing class size."""
    ids = sim.ids
    ok = [i for i, g in enumerate(ids) if g not in sim.no_protein and not np.isnan(sim.ident[i, i])]
    lab_of = {}
    n_single = n_merge_fail = 0
    if len(ok) == 1:
        lab_of[ok[0]] = 0
        n_single = 1
    elif len(ok) > 1:
        I = sim.ident[np.ix_(ok, ok)]
        Cv = sim.cov[np.ix_(ok, ok)]
        passing = (I >= identity_min) & (Cv >= coverage_min)
        D = np.where(passing, 1.0 - I, 1.0)
        D = np.where(np.isnan(I), 1.0, D)
        np.fill_diagonal(D, 0.0)
        D = (D + D.T) / 2
        cond = squareform(D, checks=False)
        t = 1.0 - identity_min + 1e-9
        fc = fcluster(linkage(cond, method=linkage_method), t, criterion="distance")
        fs = fcluster(linkage(cond, method="single"), t, criterion="distance")
        n_single = len(set(fs))
        # single-linkage classes that hold at least one failing pair = chains of incompatible copies
        for c in set(fs):
            m = np.where(fs == c)[0]
            if len(m) > 1 and not passing[np.ix_(m, m)][np.triu_indices(len(m), 1)].all():
                n_merge_fail += 1
        size = {}
        for c in fc:
            size[c] = size.get(c, 0) + 1
        first = {}
        for k, c in enumerate(fc):
            first.setdefault(c, ids[ok[k]])
        order = sorted(size, key=lambda c: (-size[c], first[c]))
        rank = {c: r for r, c in enumerate(order)}
        for k, c in enumerate(fc):
            lab_of[ok[k]] = rank[c]
    labels, rows = {}, []
    by_class = {}
    for i, r in lab_of.items():
        by_class.setdefault(r, []).append(i)
    nlet = len(by_class)
    extra = 0
    for i, g in enumerate(ids):
        if i in lab_of:
            labels[g] = letters(lab_of[i])
        else:
            labels[g] = "u" + letters(extra)          # no protein: own flagged class
            extra += 1
    for i, g in enumerate(ids):
        row = dict(gene_id=g, class_label=labels[g], identity_cutoff=identity_min, coverage_cutoff=coverage_min,
                   linkage=linkage_method, class_size=1, mean_identity_within=float("nan"), best_other_class="",
                   mean_identity_best_other=float("nan"), margin=float("nan"), n_outside_pairs_passing=0, flags="")
        if i not in lab_of:
            row["flags"] = "no_protein:own_class"
            rows.append(row)
            continue
        mine = by_class[lab_of[i]]
        row["class_size"] = len(mine)
        oth = [j for j in mine if j != i]
        if oth:
            row["mean_identity_within"] = float(np.nanmean(sim.ident[i, oth]))
        best, bl = float("nan"), ""
        for r2, m2 in by_class.items():
            if r2 == lab_of[i]:
                continue
            v = float(np.nanmean(sim.ident[i, m2]))
            if np.isnan(best) or v > best:
                best, bl = v, letters(r2)
        row["best_other_class"], row["mean_identity_best_other"] = bl, best
        if oth and not np.isnan(best):
            row["margin"] = row["mean_identity_within"] - best
        out = [j for j in ok if j not in mine]
        if out:
            row["n_outside_pairs_passing"] = int(((sim.ident[i, out] >= identity_min) & (sim.cov[i, out] >= coverage_min)).sum())
        fl = []
        if not oth:
            fl.append("singleton_class")
        if row["n_outside_pairs_passing"]:
            fl.append("passes_cutoff_with_copies_of_another_class")
        row["flags"] = ";".join(fl)
        rows.append(row)
    audit = dict(identity_cutoff=identity_min, coverage_cutoff=coverage_min, n_copies=len(ids), n_with_protein=len(ok),
                 n_classes_complete=nlet, n_classes_single_linkage=n_single,
                 single_linkage_classes_with_failing_pair=n_merge_fail,
                 n_copies_ambiguous=sum(1 for r in rows if "another_class" in r["flags"]))
    return labels, rows, audit
