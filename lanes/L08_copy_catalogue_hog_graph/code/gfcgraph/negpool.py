"""NEG- pool of the orthogroup network (b5) and the NEG- floor over many draws (gfcgraph 0.7.5, lane L64 fix round;
coordinator decision H39 of 2026-12-01 after the verifier of lane L64).

Before 0.7.5 the pool was every C. gariepinus panel protein of 100-1,500 residues that is not a network node, and the floor was
the floor of ONE seeded draw of 300 proteins. Two defects (verifier report, section 5):
  - the pool holds proteins that are not negatives for the network: C2H2 zinc-finger proteins share repeat k-mers with the
    zinc-finger orthogroup among the nodes of the NLR network; one such protein in the draw raised the k = 4 floor from 0.0198
    to 0.0847, and the orthogroup splits and the tree subsets followed the floor;
  - the pool is sorted and indexed by the draw: one protein leaving it (a new node) shifts the draw (70 of 300 shared).
Rules (setting neg_pool_rule of gfcgraph.families.PIPELINE_DEFAULTS):
  all_non_nodes                      the pool of before (the setting of the TRIM / CTL record: it reproduces the record)
  pfam_annotated_no_shared_domain    only proteins WITH a Pfam hit in the annotation table that share NO Pfam accession with any
                                     network node. A protein without any Pfam hit is left out: nothing says it is unrelated.
Floor (setting neg_floor): seed_draw = the floor of the one seeded draw (before); median_over_seeds = the median, per k, of the
floors of neg_floor_seeds draws (seeds 1..n) of the same size from the pool; the distribution is written into the manifest.
Nothing here reads a family status.
"""
import random, statistics

RULES = ("all_non_nodes", "pfam_annotated_no_shared_domain")


def neg_pool(candidates, nodes, rule="all_non_nodes", pfam=None, node_pfam=None, min_len=100, max_len=1500):
    """candidates: {protein id: sequence} (the panel proteins of the NEG- species); nodes: ids that are network nodes;
    pfam: {protein id: set of Pfam accessions} (proteins without a hit absent or empty); node_pfam: accessions on any node.
    -> (sorted pool ids, counts dict). The length window and 'not a node' apply under every rule."""
    if rule not in RULES:
        raise ValueError(f"unknown neg_pool_rule {rule!r}; known: {', '.join(RULES)}")
    base = sorted(x for x in candidates if x not in nodes and min_len <= len(candidates[x]) <= max_len)
    info = dict(rule=rule, candidates=len(candidates), length_window=[min_len, max_len], non_node_proteins_in_the_length_window=len(base))
    if rule == "all_non_nodes":
        info["pool_proteins"] = len(base)
        return base, info
    if pfam is None or node_pfam is None:
        raise ValueError("neg_pool_rule pfam_annotated_no_shared_domain needs the Pfam accessions of the pool proteins and of the network nodes")
    node_pfam = set(node_pfam); no_hit = [x for x in base if not pfam.get(x)]; shared = [x for x in base if pfam.get(x) and set(pfam[x]) & node_pfam]
    pool = [x for x in base if pfam.get(x) and not set(pfam[x]) & node_pfam]
    info.update(pool_proteins=len(pool), left_out_no_pfam_hit=len(no_hit), left_out_shares_a_pfam_accession_with_a_node=len(shared), pfam_accessions_on_nodes=len(node_pfam))
    return pool, info


def draw(pool, n_neg, seed):
    """the seeded draw of b5 (random.Random(seed).sample of the SORTED pool); the whole pool when it holds fewer than n_neg"""
    pool = sorted(pool)
    return list(pool) if len(pool) <= n_neg else random.Random(seed).sample(pool, n_neg)


def _codes(aamultik, seq, k):
    fn = getattr(aamultik, "kmer_profile", None)
    if fn is None:
        from aamultik.profiles import kmer_profile as fn
    return fn(aamultik.encode(aamultik.clean_sequence(seq)), k).codes


def floors_over_seeds(real, pool, seeds, n_neg=300, quantile=0.99, ks=None, aamultik=None, chunk=1500):
    """real: {id: sequence} network sequences with a protein; pool: {id: sequence} NEG- pool; seeds: iterable of seeds.
    -> {k: [floor of the draw of each seed]} with the definition of gfcgraph.ognet.null_floors: per draw, the `quantile` over the
    real sequences of the HIGHEST set Jaccard (shared distinct k-mers / union, L07 k-mer definitions) to any NEG- of the draw.
    One sparse product real x pool per k (uint16 counts), then one column selection per seed."""
    import numpy as np, scipy.sparse as sp
    if aamultik is None:
        import aamultik
    ks = tuple(ks or aamultik.SETTINGS["ks"]); rid = sorted(x for x in real if real[x]); pid = sorted(pool); seeds = list(seeds); out = {k: [] for k in ks}
    if not rid or not pid:
        return {k: [0.0 for _ in seeds] for k in ks}
    pi = {x: i for i, x in enumerate(pid)}; cols = [np.array([pi[x] for x in draw(pid, n_neg, s)], int) for s in seeds]
    for k in ks:
        cr = [_codes(aamultik, real[x], k) for x in rid]; cp = [_codes(aamultik, pool[x], k) for x in pid]
        dr = np.array([len(c) for c in cr], np.float32); dp = np.array([len(c) for c in cp], np.float32)
        allc = np.concatenate(cr + cp) if (dr.sum() + dp.sum()) else np.zeros(0, np.int64); u, inv = np.unique(allc, return_inverse=True); nr = int(dr.sum())
        Xr = sp.csr_matrix((np.ones(nr, np.int32), (np.repeat(np.arange(len(rid)), dr.astype(int)), inv[:nr])), shape=(len(rid), max(1, len(u))))
        Xp = sp.csr_matrix((np.ones(len(inv) - nr, np.int32), (np.repeat(np.arange(len(pid)), dp.astype(int)), inv[nr:])), shape=(len(pid), max(1, len(u))))
        del cr, cp, allc, inv
        S = np.zeros((len(rid), len(pid)), np.uint16); XpT = Xp.T.tocsc()
        for a in range(0, len(pid), chunk):
            S[:, a:a + chunk] = (Xr @ XpT[:, a:a + chunk]).toarray().astype(np.uint16)
        del Xp, XpT, Xr
        for c in cols:
            s = S[:, c].astype(np.float32); un = dr[:, None] + dp[c][None, :] - s
            J = np.divide(s, un, out=np.zeros_like(s), where=un > 0)
            out[k].append(float(np.quantile(J.max(axis=1), quantile)))
        del S
    return out


def summarize(values):
    """floors of the draws -> dict(n, median, p05, p95, min, max)"""
    import numpy as np
    v = [float(x) for x in values]
    if not v:
        return dict(n=0)
    return dict(n=len(v), median=round(statistics.median(v), 5), p05=round(float(np.quantile(v, 0.05)), 5), p95=round(float(np.quantile(v, 0.95)), 5), min=round(min(v), 5), max=round(max(v), 5))
