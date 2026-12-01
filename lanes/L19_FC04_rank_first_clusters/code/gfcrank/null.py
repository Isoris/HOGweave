"""Vectorised counting for the sweep and the random-label null (file 13, section 3, third bullet).

Null (NEG- control): the ranked loci of each chromosome are shuffled among the rank positions of that chromosome; group
labels stay attached to their loci. This places every group's members without replacement on the eligible positions and
keeps, for every group at once, the number of members per chromosome (family abundance enters the background) and the
multi-group loci. Discovery is rerun in every replicate. It is a DESCRIPTIVE background (how many runs a rule calls when
position carries no information); no enrichment P value is derived from it here.
Members without a rank (between-ranks copies) are not shuffled: the null is run on ranked members only.
"""
import numpy as np


def encode(member_rows):
    """member_rows: dicts with group, chrom, left (ranked loci before the copy), ranked (bool) [, gene (index of the ranked
    locus, for the shuffle)]. -> dict of numpy arrays"""
    gi, ci = {}, {}
    g = np.array([gi.setdefault(r["group"], len(gi)) for r in member_rows], dtype=np.int64)
    c = np.array([ci.setdefault(r["chrom"], len(ci)) for r in member_rows], dtype=np.int64)
    left = np.array([r["left"] for r in member_rows], dtype=np.int64)
    ranked = np.array([bool(r["ranked"]) for r in member_rows], dtype=np.int64)
    return dict(g=g, c=c, left=left, ranked=ranked, groups=list(gi), chroms=list(ci))


def gaps(E, left=None):
    """consecutive same-group same-chromosome delta_r values in sorted order -> (order, same, delta_r)"""
    left = E["left"] if left is None else left
    o = np.lexsort((E["ranked"], left, E["c"], E["g"]))
    g, c, l, r = E["g"][o], E["c"][o], left[o], E["ranked"][o]
    same = (g[1:] == g[:-1]) & (c[1:] == c[:-1])
    dr = l[1:] - l[:-1] - r[:-1] + 1
    return o, same, dr


def run_sizes(same, dr, d):
    """sizes of the single-linkage runs at delta_r <= d (one entry per run, singles included), in sorted member order"""
    brk = ~(same & (dr <= d))
    rid = np.concatenate(([0], np.cumsum(brk)))
    return np.bincount(rid), rid


def sweep_counts(E, d_grid, min_grid, left=None):
    """-> {(d, min_size): (n_runs_of_at_least_min_size, n_members_in_them)}, and the delta_r histogram of consecutive members"""
    o, same, dr = gaps(E, left)
    out = {}
    for d in d_grid:
        sizes, _ = run_sizes(same, dr, d)
        for m in min_grid:
            k = sizes[sizes >= m]
            out[(d, m)] = (int(k.size), int(k.sum()))
    return out, dr[same]


def shuffle_left(E, gene, chrom_of_gene, rng):
    """one null replicate: new `left` for every member row. gene[i] = index of the ranked locus of member row i;
    chrom_of_gene = chromosome index of every ranked locus (its within-chromosome rank is permuted)."""
    new = np.empty(chrom_of_gene.size, dtype=np.int64)
    for c in np.unique(chrom_of_gene):
        idx = np.flatnonzero(chrom_of_gene == c)
        new[idx] = rng.permutation(idx.size)
    return new[gene]


def null_sweep(E, gene, chrom_of_gene, d_grid, min_grid, replicates, seed, dr_max_hist=None):
    """-> dict[(d, min)] = array of n_runs per replicate; dict[(d, min)] = array of members; histogram matrix of delta_r
    (replicates x (dr_max_hist + 1); last column = delta_r > dr_max_hist) when dr_max_hist is given."""
    if not E["ranked"].all():
        raise ValueError("null_sweep takes ranked members only")
    rng = np.random.default_rng(seed)
    n = {k: np.zeros(replicates, dtype=np.int64) for k in ((d, m) for d in d_grid for m in min_grid)}
    mem = {k: np.zeros(replicates, dtype=np.int64) for k in n}
    H = np.zeros((replicates, (dr_max_hist or 0) + 1), dtype=np.int64)
    for b in range(replicates):
        res, dr = sweep_counts(E, d_grid, min_grid, shuffle_left(E, gene, chrom_of_gene, rng))
        for k, (a, m) in res.items():
            n[k][b] = a
            mem[k][b] = m
        if dr_max_hist:
            H[b] = delta_r_hist(dr, dr_max_hist)
    return n, mem, H


def delta_r_hist(dr, dr_max):
    """counts of delta_r = 1 .. dr_max, last cell = delta_r > dr_max"""
    h = np.bincount(np.minimum(dr, dr_max + 1), minlength=dr_max + 2)[1:]
    return h
