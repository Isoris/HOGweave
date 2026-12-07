"""Sequence-network levels of HOGweave (0.2.0, 2026-12-07): connected components and communities of the amino-acid k-mer
similarity network of a family, WITHOUT orthogroup boundaries (the orthogroup is an annotation of a node, never a constraint).

Nothing new is measured: the similarity is the one of the existing network step (gfcgraph.ognet.kmer_similarity through the
KWeave / L07 API aamultik: set Jaccard of exact amino-acid k-mers, k = 2..8), on the same sequence rows (b5 load_family), and
the edge threshold per k is the NEG- floor stored in the network manifest of the family. The stored network tables keep only
the top neighbours per sequence (a nearest-neighbour list); components and communities need EVERY pair above the floor, so the
all-pairs matrix is recomputed here and checked against the stored pairs (check 'stored pairs reproduced').

  component   connected component of the graph 'J_set_k >= NEG- floor of k' (rule of ognet._components, here over all nodes)
  community   Louvain community (igraph community_multilevel when igraph is installed, else networkx louvain_communities; weight = J_set at the primary k, resolution 1.0) of
              the same graph at the primary k (PROPOSAL parameters, written into every header). The reported partition is the
              one of highest modularity over the seeds; a node is 'seed-stable' when at least STABLE_SHARE of the seeds put it
              with the same majority of its reported community. A community is a similarity grouping: not an orthogroup, not a
              HOG, not a tree group, and never evidence of orthology.
"""
import os, sys

PRIMARY_K = 4
SEEDS = tuple(range(1, 21))
RESOLUTIONS = (0.5, 1.0, 2.0, 4.0)
STABLE_SHARE = 0.9
ISOLATED = "isolated node (no pair above the floor)"
NO_SEQ = "not assessed: copy without a protein sequence (not a node with a sequence)"
NOT_NODE = "not assessed: copy is not a node of the sequence network"


def family_sequences(D, fam, scratch, l08_code):
    """sequence rows of the network step for one family (b5 load_family; b2 scratch tables go to `scratch`) -> (rows, info)"""
    import b5_og_network_subsets as B5
    fix = os.path.join(l08_code, "fixtures", D.B2.FAMILIES[fam]["fix"])
    os.makedirs(scratch, exist_ok=True)
    out = B5.load_family(fam, fix, os.path.join(scratch, "b2_scratch_" + fam))
    seqs, info = out[1], out[-1]; info.pop("_pool_sequences", None)
    return seqs, info


def similarity(D, seqs):
    """all-pairs shared k-mers through the existing API (no NEG- sequences: the floors are read from the manifest)"""
    if D.B2.L07 not in sys.path:
        sys.path.insert(0, D.B2.L07)
    import aamultik
    from gfcgraph import ognet as O
    return O.kmer_similarity({s["seq_id"]: s["sequence"] for s in seqs if s["sequence"]}, None, aamultik=aamultik)


def components(n, edges):
    """union-find -> list of sorted index lists (size >= 1), largest first"""
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for i, j in edges:
        a, b = find(i), find(j)
        if a != b:
            par[max(a, b)] = min(a, b)
    by = {}
    for i in range(n):
        by.setdefault(find(i), []).append(i)
    return sorted(by.values(), key=lambda x: (-len(x), x[0]))


def edges_at(J, floor, factor=1.0):
    import numpy as np
    if not floor or floor <= 0:
        return []
    iu = np.triu_indices(J.shape[0], 1); m = J[iu] >= floor * factor
    return list(zip(iu[0][m].tolist(), iu[1][m].tolist()))


_G = {}


def louvain_engine():
    """name + version of the Louvain implementation in use (igraph when installed: C code, seconds on 10^6 edges; else networkx)"""
    try:
        import igraph
        return "igraph " + igraph.__version__ + " community_multilevel"
    except ImportError:
        import networkx
        return "networkx " + networkx.__version__ + " louvain_communities"


def louvain(n, edges, weights, seed, resolution=1.0):
    """-> (list of sorted index lists over the nodes with an edge, modularity). Louvain; the seed sets the node order
    (igraph: the Python random generator that igraph uses; networkx: its seed argument)."""
    if not edges:
        return [], 0.0
    try:
        import igraph, random
    except ImportError:
        igraph = None
    if igraph is None:
        import networkx as nx
        G = nx.Graph(); G.add_weighted_edges_from((i, j, w) for (i, j), w in zip(edges, weights))
        cs = nx.community.louvain_communities(G, weight="weight", resolution=resolution, seed=seed)
        cs = sorted((sorted(c) for c in cs), key=lambda x: (-len(x), x[0]))
        return cs, nx.community.modularity(G, cs, weight="weight", resolution=resolution)
    key = (id(edges), id(weights), len(edges))
    if _G.get("key") != key:                                             # one graph per edge list (the seeds and resolutions reuse it)
        used = sorted({i for e in edges for i in e}); loc = {i: x for x, i in enumerate(used)}
        _G.clear(); _G.update(key=key, used=used, w=list(weights), G=igraph.Graph(n=len(used), edges=[(loc[i], loc[j]) for i, j in edges], directed=False))
    G, used, weights = _G["G"], _G["used"], _G["w"]
    random.seed(seed); igraph.set_random_number_generator(random)
    vc = G.community_multilevel(weights=weights, resolution=resolution)
    by = {}
    for x, m in enumerate(vc.membership):
        by.setdefault(m, []).append(used[x])
    cs = sorted((sorted(c) for c in by.values()), key=lambda x: (-len(x), x[0]))
    return cs, G.modularity(vc.membership, weights=weights, resolution=resolution)


def adjusted_rand(a, b):
    """adjusted Rand index of two label lists over the same items"""
    from collections import Counter
    n = len(a)
    if n < 2:
        return 1.0
    c2 = lambda x: x * (x - 1) / 2.0
    nij = Counter(zip(a, b)); ai = Counter(a); bj = Counter(b)
    s = sum(c2(v) for v in nij.values()); sa = sum(c2(v) for v in ai.values()); sb = sum(c2(v) for v in bj.values())
    exp = sa * sb / c2(n); mx = (sa + sb) / 2.0
    return 1.0 if mx == exp else (s - exp) / (mx - exp)


def community_levels(n, edges, weights, seeds=SEEDS, resolution=1.0, stable_share=STABLE_SHARE):
    """reported partition (highest modularity over the seeds; ties: the lowest seed) + per-node seed stability.
    -> dict(label {node: community index 1..}, stable {node: bool}, share {node: float}, seed, modularity, n_communities,
            ari_vs_reported [per seed], modularity_by_seed)"""
    runs = []
    for s in seeds:
        cs, q = louvain(n, edges, weights, s, resolution); runs.append((s, cs, q))
    if not runs or not runs[0][1]:
        return dict(label={}, stable={}, share={}, seed=None, modularity=0.0, n_communities=0, ari_vs_reported=[], modularity_by_seed=[])
    best = max(runs, key=lambda x: (round(x[2], 12), -x[0])); rep = best[1]
    lab = {i: ci + 1 for ci, c in enumerate(rep) for i in c}; nodes = sorted(lab)
    labs = []
    for s, cs, q in runs:
        labs.append({i: ci for ci, c in enumerate(cs) for i in c})
    ok = {i: 0 for i in nodes}
    for l2 in labs:
        for c in rep:
            # the community of this seed that holds most of the reported community
            cnt = {}
            for i in c:
                cnt[l2[i]] = cnt.get(l2[i], 0) + 1
            top = max(cnt.items(), key=lambda x: (x[1], -x[0]))[0]
            for i in c:
                if l2[i] == top:
                    ok[i] += 1
    share = {i: ok[i] / len(runs) for i in nodes}
    ari = [adjusted_rand([lab[i] for i in nodes], [l2[i] for i in nodes]) for l2 in labs]
    return dict(label=lab, stable={i: share[i] >= stable_share for i in nodes}, share=share, seed=best[0], modularity=best[2], n_communities=len(rep),
                ari_vs_reported=ari, modularity_by_seed=[(s, len(cs), q) for s, cs, q in runs])


def check_stored_pairs(sim, stored_rows, ks=(3, 4, 5), tol=6e-5):
    """the stored retained pairs (J_set_k, 4 decimals) against the recomputed matrix -> (n pairs compared, n values, n differing, examples)"""
    n = v = bad = 0; ex = []
    for r in stored_rows:
        a, b = r["seq_a"], r["seq_b"]
        if a not in sim.ix or b not in sim.ix:
            continue
        n += 1
        for k in ks:
            key = "J_set_k%d" % k
            if r.get(key, "") == "":
                continue
            v += 1; x = sim.j(a, b, k)
            if abs(x - float(r[key])) > tol:
                bad += 1
                if len(ex) < 5:
                    ex.append("%s %s k%d stored %s recomputed %.4f" % (a, b, k, r[key], x))
    return n, v, bad, ex
