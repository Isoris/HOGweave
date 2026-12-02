"""ognet: orthogroup-relationship network of one family (addendum 5, 2026-11-29; items HOG.FC03.I01-I11).

Orthogroups are STARTING EVIDENCE, not fixed boundaries (author, 2026-11-29 evening, PART 3). This module characterises the
relationships between orthogroups, and between candidate sequences and orthogroups, with one TYPED edge table per evidence kind:

  multik     exact amino-acid k-mer profiles through the L07 API (aamultik): set Jaccard and directional set containment for
             ALL pairs at every k that L07 exposes; multiset Jaccard and count containment (L07 pair_measures_k) for the
             retained pairs. A similarity, never orthology.
  coverage   reciprocal k-mer POSITION coverage of the retained pairs (share of residues of a under a k-mer shared with b, and
             the span from the first to the last shared k-mer). A containment-based PROXY: no aligner was run.
  domain     Pfam composition and ORDER (architecture strings from a domain table with positions; accession sets where no
             positions exist).
  evolution  existing evidence only: leaf relations in the old trees, imported group tables (7-species N2 HOGs, DendroBLAST
             groups, GENESPACE orthogroups, build-1 ML groups).
  position   physical loci and imported microsynteny pairs.

No composite score exists anywhere: every proposal names the evidence KINDS that support it, and every constant below is a
PROPOSAL (none approved by the author). Proposals (missing members, merges, splits) are never applied to the orthogroups: they
are written as a NEW versioned layer (`revised_layer`) beside the original assignment, which is kept in every row.
numpy / scipy are needed only by `kmer_similarity` (they are dependencies of the L07 package already).

WHAT THIS LAYER IS NOT (spec 27 section 1.3; spec 16 section 1; review 2026-11-29):
  - It is a PROPOSAL layer. It is never a HOG scheme: HOGs come from reconciled trees, not from sequence-similarity groups. When it
    is attached to a graph (`attach_to_graph`) its kind is PROPOSAL_KIND and `reconcile.set_scheme_of_record` refuses it.
  - The NUMBER of evidence kinds (or of computational routes) behind a proposal is not a validation and is never used as one: the
    kinds are listed so that a reader can see WHICH independent evidence exists; several kinds can derive from the same sequence.
"""
import hashlib, statistics
from collections import Counter, defaultdict
from .trees import parse_newick

OGNET_SETTINGS = {          # every value: PROPOSAL (addendum 5), written into each manifest
    "topn": 10,                         # neighbours kept per sequence and per k of topn_ks (retained pairs)
    "topn_ks": (3, 4, 5),
    "eval_ks": (3, 4, 5, 6),            # k values at which nearest-neighbour statements are made
    "primary_k": 4,                     # k of the floor / range / component statements (the manuscript's J4 precedent)
    "cov_k": 4,                         # k of the position-coverage proxy
    "null_quantile": 0.99,              # floor at k = this quantile, over sequences, of the highest similarity to any NEG- (unrelated) sequence
    "within_range_quantile": 0.05,      # a candidate is 'within the range' of an orthogroup at or above this quantile of the members' own best within-group similarity
    "nn_min_ks": 2,                     # sequence kind needs the nearest neighbour inside the orthogroup at >= this many k of eval_ks
    "cov_min": 0.5,                     # position-coverage proxy (span) needed in BOTH directions for a full-length attachment
    "fragment_length_fraction": 0.5,    # same constant as eligibility.ELIGIBILITY_RULES (fragment)
    "merge_min_frac_closer": 0.5,       # share of the members of A that are at least as close to B as to their own orthogroup
    "joint_min_frac_closer": 0.2,       # same share, as mixing evidence for a JOINT tree of two groups
    "joint_min_frac_related": 0.5,      # share of members of each group with a best similarity to the other group above the floor
    "fragment_og_max_members": 3,       # an orthogroup with at most this many members is called 'small' in a merge proposal
    "split_min_class_members": 2, "split_min_class_share": 0.10,
    "split_evidence_schemes": ("og_genespace",),   # an INDEPENDENT clustering that separates the members; several HOGs inside one orthogroup are expected and are no split evidence
    "domain_overlap_same_slot": 0.5,    # two Pfam hits overlapping by more than this share of the shorter one occupy one slot
    # accession classes used for architecture CLASS strings. Source: the lists written in the header of L14
    # CANDIDATE_FAMILY_INPUTS_2026-11-29.tsv (table only, no author approval). Accessions not listed keep their own name.
    "domain_classes": {"RING": ["PF00097", "PF13445", "PF13639", "PF13920", "PF13923", "PF14634", "PF15227"], "Bbox": ["PF00643"],
                       "PRY": ["PF13765"], "SPRY": ["PF00622"], "CTLD": ["PF00059"]},
}
KINDS = ("multik", "coverage", "domain", "evolution", "position")
PROPOSAL_KIND = "PROPOSAL layer of the orthogroup-relationship network (revised groupings; not a HOG scheme, not a validation)"


def settings(overrides=None):
    s = dict(OGNET_SETTINGS)
    for k, v in (overrides or {}).items():
        if k not in s:
            raise KeyError(f"unknown ognet setting: {k}")
        s[k] = v
    return s


# ------------------------------------------------------------------------------------------------ domain architecture
def architecture(hits, S=None):
    """hits: [(start, end, accession)] of ONE protein (positions in residues). -> dict(arch_ordered, arch_class, classes (set),
    slots [(start, end, class label)]). Overlapping hits (more than domain_overlap_same_slot of the shorter) share one slot,
    written a/b. arch_class collapses consecutive repeats of one slot to '<slot>(n)' so that repeat NUMBER does not make a class."""
    S = S or OGNET_SETTINGS; cls = {a: c for c, accs in S["domain_classes"].items() for a in accs}; slots = []
    for s, e, a in sorted((int(s), int(e), a) for s, e, a in hits):
        c = cls.get(a, a)
        if slots:
            ps, pe, pc, pa = slots[-1]; ov = min(e, pe) - max(s, ps) + 1
            if ov > S["domain_overlap_same_slot"] * min(e - s + 1, pe - ps + 1):
                slots[-1] = (min(s, ps), max(e, pe), pc | {c}, pa | {a}); continue
        slots.append((s, e, {c}, {a}))
    lab = ["/".join(sorted(c)) for _, _, c, _ in slots]; col = []
    for x in lab:
        if col and col[-1][0] == x:
            col[-1][1] += 1
        else:
            col.append([x, 1])
    return dict(arch_ordered="-".join("/".join(sorted(a)) for _, _, _, a in slots), arch_class="-".join(x if n == 1 else f"{x}(n)" for x, n in col),
                arch_units=tuple(x for x, n in col), classes={c for _, _, cs, _ in slots for c in cs}, slots=[(s, e, "/".join(sorted(c))) for s, e, c, _ in slots])


def arch_relation(u, v):
    """relation of two architecture unit tuples: same / repeat_number_only is 'same' here (units are collapsed) / partial (one is a
    contiguous part of the other) / different_order (same classes, another order) / different_domain_set"""
    if u == v:
        return "same"
    a, b = (u, v) if len(u) <= len(v) else (v, u)
    if any(tuple(b[i:i + len(a)]) == tuple(a) for i in range(len(b) - len(a) + 1)):
        return "partial"
    return "different_order" if set(u) == set(v) else "different_domain_set"


def _lcs(a, b):
    m = [[0] * (len(b) + 1) for _ in range(len(a) + 1)]
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            m[i + 1][j + 1] = m[i][j] + 1 if x == y else max(m[i][j + 1], m[i + 1][j])
    return m[-1][-1]


# ------------------------------------------------------------------------------------------------ k-mer similarity (L07)
class Similarity:
    """all-pairs shared distinct k-mers (uint16) and distinct counts per k; ids in sorted order; NEG- ids flagged."""
    def __init__(self, ids, neg, shared, distinct, ks, aamultik, cache, enc):
        self.ids = ids; self.ix = {s: i for i, s in enumerate(ids)}; self.neg = neg; self.S = shared; self.D = distinct; self.ks = ks
        self._aa = aamultik; self._cache = cache; self._enc = enc; self._win = {}

    def jaccard(self, k):
        import numpy as np
        s = self.S[k].astype(np.float32); d = self.D[k].astype(np.float32); u = d[:, None] + d[None, :] - s
        return np.divide(s, u, out=np.zeros_like(s), where=u > 0)

    def j(self, a, b, k):
        i, j = self.ix[a], self.ix[b]; s = float(self.S[k][i, j]); u = float(self.D[k][i]) + float(self.D[k][j]) - s
        return s / u if u else 0.0

    def set_containment(self, a, b, k):
        """share of the distinct k-mers of a that occur in b (directional)"""
        d = float(self.D[k][self.ix[a]]); return float(self.S[k][self.ix[a], self.ix[b]]) / d if d else 0.0

    def pair_l07(self, a, b):
        """multiset measures of one pair from the L07 API (aamultik.ProfileCache.pair -> pair_measures_k)"""
        return self._cache.pair(a, b)

    def _windows(self, a, k):
        import numpy as np
        key = (a, k)
        if key not in self._win:
            e = self._enc[a]; n = len(e) - k + 1
            if n <= 0:
                self._win[key] = (np.zeros(0, np.int64), np.zeros(0, bool))
            else:
                w = np.zeros(n, np.int64); bad = np.zeros(n, bool)
                for j in range(k):
                    c = e[j:j + n]; bad |= c >= 20; w = w * 20 + np.minimum(c, 19)
                self._win[key] = (w, bad)
        return self._win[key]

    def coverage(self, a, b, k):
        """-> (share of residues of a under a k-mer that also occurs in b, span of a from the first to the last such k-mer / length).
        A containment-based proxy of alignment coverage; not an alignment."""
        import numpy as np
        w, bad = self._windows(a, k); L = len(self._enc[a])
        if not len(w) or not L:
            return 0.0, 0.0
        cb = self._cache[b].by_k[k].codes
        if not len(cb):
            return 0.0, 0.0
        p = np.searchsorted(cb, w); p[p >= len(cb)] = len(cb) - 1
        hit = (cb[p] == w) & ~bad; idx = np.nonzero(hit)[0]
        if not len(idx):
            return 0.0, 0.0
        d = np.zeros(L + 1, np.int32); np.add.at(d, idx, 1); np.add.at(d, idx + k, -1)
        return float((d.cumsum()[:L] > 0).mean()), float((idx[-1] + k - idx[0]) / L)


def kmer_similarity(seqs, neg=None, S=None, aamultik=None):
    """seqs, neg: {id: protein sequence}. Uses the L07 definitions (aamultik.clean_sequence / encode / kmer_profile: a window with a
    non-standard residue is not a k-mer). Cost: one sparse product per k, about sum over k-mers of (sequences holding it)^2."""
    import numpy as np, scipy.sparse as sp
    if aamultik is None:
        import aamultik
    S = S or OGNET_SETTINGS; ks = tuple(aamultik.SETTINGS["ks"]); neg = neg or {}
    allseq = dict(seqs); allseq.update(neg); ids = sorted(allseq); n = len(ids)
    cache = aamultik.ProfileCache(allseq); enc = {i: aamultik.encode(aamultik.clean_sequence(allseq[i])) for i in ids}
    shared, distinct = {}, {}
    for k in ks:
        codes = [cache[i].by_k[k].codes for i in ids]; distinct[k] = np.array([len(c) for c in codes], np.int32)
        allc = np.concatenate(codes) if n else np.zeros(0, np.int64); u, inv = np.unique(allc, return_inverse=True)
        rows = np.repeat(np.arange(n), distinct[k]); out = np.zeros((n, n), np.uint16)
        if len(u) <= 400:
            X = np.zeros((n, max(1, len(u))), np.float32); X[rows, inv] = 1.0; out[:] = np.rint(X @ X.T).astype(np.uint16)
        else:
            X = sp.csr_matrix((np.ones(len(inv), np.int32), (rows, inv)), shape=(n, len(u))); XT = X.T.tocsr()
            for a in range(0, n, 512):
                out[a:a + 512] = (X[a:a + 512] @ XT).toarray().astype(np.uint16)
        shared[k] = out
    return Similarity(ids, set(neg), shared, distinct, ks, aamultik, cache, enc)


def null_floors(sim, S=None):
    """per k: the null_quantile, over the real sequences, of the HIGHEST set Jaccard of a sequence to any NEG- (unrelated) sequence.
    The maximum is used because every statement of this module is about the BEST similarity of a sequence to a group.
    Without NEG- sequences there is no floor (0) and nothing is called 'above the floor'."""
    import numpy as np
    S = S or OGNET_SETTINGS; real = [i for i, s in enumerate(sim.ids) if s not in sim.neg]; ng = [i for i, s in enumerate(sim.ids) if s in sim.neg]; out = {}
    for k in sim.ks:
        if not ng or not real:
            out[k] = 0.0; continue
        out[k] = float(np.quantile(sim.jaccard(k)[np.ix_(real, ng)].max(axis=1), S["null_quantile"]))
    return out


# ------------------------------------------------------------------------------------------------ old trees
def old_tree_relations(newick, seq_of_leaf, og_of):
    """leaf relations in one existing tree, read as UNROOTED. -> (per orthogroup dict, pair relations dict, cherries).
    For an orthogroup: n leaves, one_branch_side (its leaves are exactly one side of a branch), and the orthogroups whose leaves lie
    inside its smallest enclosing branch side. Pair relation: separate_clades / nested / interleaved."""
    ns = parse_newick(newick); bit = {}; leaves = [n for n in ns if not n.children]
    for i, n in enumerate(leaves):
        bit[n.idx] = 1 << i
    mask = {}
    for n in reversed(ns):
        mask[n.idx] = bit[n.idx] if not n.children else 0
        for c in n.children:
            mask[n.idx] |= mask[c.idx]
    full = mask[ns[0].idx]; sid = {n.idx: seq_of_leaf(n.label) for n in leaves}; ogm = defaultdict(int)
    for n in leaves:
        o = og_of.get(sid[n.idx], "")
        if o:
            ogm[o] |= bit[n.idx]
    sides = [m for n in ns if n.parent is not None for m in (mask[n.idx], full ^ mask[n.idx])]
    per = {}
    for o, m in ogm.items():
        enc = min((s for s in sides if s & m == m), key=lambda s: bin(s).count("1"), default=full)
        per[o] = dict(n_leaves=bin(m).count("1"), one_branch_side=enc == m, enclosing=enc,
                      inside={p: bin(enc & pm).count("1") for p, pm in ogm.items() if p != o and enc & pm})
    rel = {}
    for a in sorted(per):
        for b in sorted(per):
            if a < b:
                ab, ba = per[b]["inside"].get(a, 0), per[a]["inside"].get(b, 0)          # leaves of a inside b's side; of b inside a's side
                rel[(a, b)] = dict(relation="interleaved" if ab and ba else "nested" if ab or ba else "separate_clades", a_inside_b=ab, b_inside_a=ba,
                                   n_a=per[a]["n_leaves"], n_b=per[b]["n_leaves"])
    cher = [(sid[n.children[0].idx], sid[n.children[1].idx], n.label) for n in ns if len(n.children) == 2 and not n.children[0].children and not n.children[1].children]
    return per, rel, cher


# ------------------------------------------------------------------------------------------------ the network
class Network:
    pass


def build_network(seqs, sim, domains=None, domain_sets=None, old_trees=None, positions=None, synteny=None, group_schemes=(), S=None, floor=None):
    """seqs: list of dict(seq_id, species, catalogue (bool), hap, copy_id, sequence ('' for a candidate without a protein),
       orthogroup ('' = unassigned), membership_state, excluded, groups {scheme: group id}).
    sim: Similarity over the sequences that have a protein (+ NEG-). domains: {seq_id: [(start, end, accession)]};
    domain_sets: {seq_id: set of accessions} where no positions exist; old_trees: {tree id: (newick, leaf label -> seq_id)};
    positions: {seq_id: dict(locus, rank, chrom)}; synteny: [(seq_a, seq_b, kind, detail)]; group_schemes: names in r['groups'].
    Returns a Network with node and typed edge tables (lists of dict). Nothing is decided here."""
    import numpy as np
    S = S or OGNET_SETTINGS; N = Network(); N.S = S; N.sim = sim; N.seqs = {r["seq_id"]: r for r in seqs}; N.group_schemes = tuple(group_schemes)
    # 0.7.5 (L64 fix round, decision H39): `floor` = {k: value} given by the caller (b5: the median of the floors of many NEG- draws) replaces
    # the floor of the one NEG- draw held by `sim`; that floor is kept beside it (N.floor_of_the_draw). None = as before.
    N.floor_of_the_draw = null_floors(sim, S); N.floor = {k: float(floor[k]) for k in sim.ks} if floor else dict(N.floor_of_the_draw)
    pk = S["primary_k"]; domains = domains or {}; domain_sets = domain_sets or {}; positions = positions or {}
    real = [s for s in sim.ids if s not in sim.neg and s in N.seqs]; ri = np.array([sim.ix[s] for s in real], int); N.real = real; pos = {s: i for i, s in enumerate(real)}
    og_of = {s: N.seqs[s]["orthogroup"] for s in N.seqs}; N.og_of = og_of
    members = defaultdict(list)
    for s in real:
        if og_of[s]:
            members[og_of[s]].append(s)
    N.members = members; ogs = sorted(members); N.ogs = ogs; ogi = {o: i for i, o in enumerate(ogs)}
    # ---- domain layer
    N.arch = {}
    for s, r in N.seqs.items():
        if s in domains and domains[s]:
            a = architecture(domains[s], S); a["source"] = "positions"; N.arch[s] = a
        elif s in domain_sets:
            cls = {a: c for c, accs in S["domain_classes"].items() for a in accs}
            N.arch[s] = dict(arch_ordered="", arch_class="", arch_units=(), classes={cls.get(a, a) for a in domain_sets[s]}, slots=[], source="set_only")
    # ---- multik: best similarity of every sequence to every orthogroup, per k (and to its own orthogroup without itself)
    order = sorted(range(len(real)), key=lambda i: (og_of[real[i]] == "", og_of[real[i]], real[i])); starts = []; cur = None
    for p, i in enumerate(order):
        o = og_of[real[i]]
        if o and o != cur:
            starts.append(p); cur = o
    n_un = sum(1 for s in real if not og_of[s]); n_as = len(real) - n_un; N.best = {}; N.nn = {}; N.bestc = {}
    cols = ri[np.array(order[:n_as], int)] if n_as else np.zeros(0, int)
    for k in sim.ks:
        J = sim.jaccard(k)[np.ix_(ri, ri)]; np.fill_diagonal(J, -1.0)
        if n_as:
            B = np.maximum.reduceat(J[:, np.array(order[:n_as], int)], np.array(starts), axis=1); B[B < 0] = 0.0
        else:
            B = np.zeros((len(real), 0), np.float32)
        N.best[k] = B                                                                    # rows = real, columns = ogs
        nn = J.argmax(axis=1); N.nn[k] = [(real[j], float(J[i, j])) for i, j in enumerate(nn)]
        if k == pk:
            N.Jp = J
            Sx = sim.S[k][np.ix_(ri, ri)].astype(np.float32); d = sim.D[k][ri].astype(np.float32); d[d == 0] = 1.0
            C = Sx / d[:, None]; np.fill_diagonal(C, 0.0)                               # containment of row in column
            N.bestc[k] = (np.maximum.reduceat(C[:, np.array(order[:n_as], int)], np.array(starts), axis=1) if n_as else B,
                          np.maximum.reduceat((Sx / d[None, :])[:, np.array(order[:n_as], int)], np.array(starts), axis=1) if n_as else B)
    N.pos = pos; N.ogi = ogi
    # ---- retained pairs (top-N per sequence and k) with the L07 multiset measures and the coverage proxy
    keep = set()
    for k in S["topn_ks"]:
        J = N.Jp if k == pk else None
        if J is None:
            J = sim.jaccard(k)[np.ix_(ri, ri)]; np.fill_diagonal(J, -1.0)
        n = min(S["topn"], max(0, len(real) - 1))
        if n:
            top = np.argpartition(-J, n - 1, axis=1)[:, :n]
            for i in range(len(real)):
                for j in top[i]:
                    if J[i, j] > 0:
                        keep.add((real[i], real[int(j)]) if real[i] < real[int(j)] else (real[int(j)], real[i]))
    N.pair = {}; rows = []
    for a, b in sorted(keep):
        pr = sim.pair_l07(a, b); ck = S["cov_k"]; ca, sa = sim.coverage(a, b, ck); cb, sb = sim.coverage(b, a, ck)
        r = dict(seq_a=a, seq_b=b, og_a=og_of[a], og_b=og_of[b], len_a=pr.len_a, len_b=pr.len_b, l07_flags=";".join(pr.flags) or "none",
                 kmer_cov_a=round(ca, 4), kmer_cov_b=round(cb, 4), kmer_span_a=round(sa, 4), kmer_span_b=round(sb, 4), cov_k=ck)
        for x in pr.rows:
            k = x["k"]
            for m, name in (("jaccard_set", "J_set"), ("jaccard_multiset", "J_multiset"), ("containment_a_in_b", "C_count_a_in_b"), ("containment_b_in_a", "C_count_b_in_a"),
                            ("containment_set_a_in_b", "C_set_a_in_b"), ("containment_set_b_in_a", "C_set_b_in_a")):
                v = x[m]; r[f"{name}_k{k}"] = "NA" if v != v else round(float(v), 4)
        r["above_floor_k"] = ";".join(str(k) for k in sim.ks if sim.j(a, b, k) >= N.floor[k] > 0) if any(N.floor.values()) else "no NEG- floor"
        N.pair[(a, b)] = r; rows.append(r)
    N.edges_multik = rows; N.partners = defaultdict(set)
    for a, b in N.pair:
        N.partners[a].add(b); N.partners[b].add(a)
    # ---- domain edges between sequences of different orthogroups (or unassigned), where both have domain information
    ds = sorted(s for s in N.arch if s in N.seqs); N.edges_domain = []
    for x, a in enumerate(ds):
        for b in ds[x + 1:]:
            if og_of.get(a) and og_of.get(a) == og_of.get(b):
                continue
            A, Bq = N.arch[a], N.arch[b]; sh = A["classes"] & Bq["classes"]
            if not sh:
                continue
            both = A["source"] == "positions" and Bq["source"] == "positions"
            N.edges_domain.append(dict(seq_a=a, seq_b=b, og_a=og_of.get(a, ""), og_b=og_of.get(b, ""), shared_classes=";".join(sorted(sh)), n_shared=len(sh),
                                       composition_jaccard=round(len(sh) / len(A["classes"] | Bq["classes"]), 4), arch_a=A["arch_class"], arch_b=Bq["arch_class"],
                                       order_relation=arch_relation(A["arch_units"], Bq["arch_units"]) if both else "no positions on one side",
                                       order_lcs_fraction=round(_lcs(A["arch_units"], Bq["arch_units"]) / max(len(A["arch_units"]), len(Bq["arch_units"])), 4) if both else "NA"))
    # ---- evolution: old trees and imported group tables
    N.tree_per = {}; N.tree_rel = {}; N.cherries = defaultdict(list)
    for tid, (nwk, leaf_seq) in sorted((old_trees or {}).items()):
        per, rel, cher = old_tree_relations(nwk, leaf_seq, og_of); N.tree_per[tid] = per; N.tree_rel[tid] = rel
        for a, b, sup in cher:
            N.cherries[a].append((b, tid, sup)); N.cherries[b].append((a, tid, sup))
    N.groups = {sch: defaultdict(list) for sch in N.group_schemes}
    for s, r in N.seqs.items():
        for sch in N.group_schemes:
            for gid in [x for x in str((r.get("groups") or {}).get(sch, "")).split(";") if x]:
                N.groups[sch][gid].append(s)
    N.edges_evolution = []
    for sch in N.group_schemes:
        for gid, ms in sorted(N.groups[sch].items()):
            for x, a in enumerate(sorted(ms)):
                for b in sorted(ms)[x + 1:]:
                    if not og_of[a] or og_of[a] != og_of[b]:
                        N.edges_evolution.append(dict(seq_a=a, seq_b=b, og_a=og_of[a], og_b=og_of[b], kind=sch, detail=gid))
    for a in sorted(N.cherries):
        for b, tid, sup in N.cherries[a]:
            if a < b:
                N.edges_evolution.append(dict(seq_a=a, seq_b=b, og_a=og_of.get(a, ""), og_b=og_of.get(b, ""), kind="old_tree_sister_leaves", detail=f"{tid} support {sup or 'none'}"))
    # ---- position
    N.positions = positions; N.locus = defaultdict(list)
    for s, p in positions.items():
        if p.get("locus"):
            N.locus[p["locus"]].append(s)
    N.edges_position = []
    for loc, ms in sorted(N.locus.items()):
        ms = sorted(ms)
        for x, a in enumerate(ms):
            for b in ms[x + 1:]:
                ra, rb = positions[a].get("rank"), positions[b].get("rank")
                N.edges_position.append(dict(seq_a=a, seq_b=b, og_a=og_of.get(a, ""), og_b=og_of.get(b, ""), kind="same_locus", detail=loc,
                                             rank_distance=abs(ra - rb) if isinstance(ra, int) and isinstance(rb, int) else "NA"))
    N.synteny = defaultdict(list)
    for a, b, kind, det in (synteny or []):
        if a in N.seqs and b in N.seqs:
            N.synteny[a].append((b, kind, det)); N.synteny[b].append((a, kind, det))
            N.edges_position.append(dict(seq_a=min(a, b), seq_b=max(a, b), og_a=og_of.get(min(a, b), ""), og_b=og_of.get(max(a, b), ""), kind=kind, detail=det, rank_distance="NA"))
    _og_tables(N)
    return N


def _dominant(N, ms):
    c = Counter(N.arch[s]["arch_class"] for s in ms if s in N.arch and N.arch[s]["source"] == "positions")
    return c


def _og_tables(N):
    """orthogroup node table and orthogroup-pair typed edges (long format)"""
    import numpy as np
    S = N.S; pk = S["primary_k"]; N.og_node = {}; E = []; og_of = N.og_of
    for o in N.ogs:
        ms = N.members[o]; c = _dominant(N, ms); idx = [N.pos[s] for s in ms]
        within = [float(N.best[pk][i, N.ogi[o]]) for i in idx] if len(ms) > 1 else []
        comps = _components(N, ms)
        gs = {sch: Counter(g for s in ms for g in str((N.seqs[s].get("groups") or {}).get(sch, "")).split(";") if g) for sch in N.group_schemes}
        N.og_node[o] = dict(orthogroup=o, n_sequences=len(ms), n_catalogue=sum(1 for s in ms if N.seqs[s].get("catalogue")),
                            n_supported=sum(1 for s in ms if N.seqs[s].get("membership_state") == "supported"),
                            og_class="associated (holds a supported candidate)" if any(N.seqs[s].get("membership_state") == "supported" for s in ms) else "candidate only",
                            median_length=statistics.median(len(N.seqs[s]["sequence"]) for s in ms), n_with_domain_positions=sum(c.values()),
                            architecture_classes="; ".join(f"{a or 'no Pfam hit'} x{n}" for a, n in c.most_common()), dominant_architecture=c.most_common(1)[0][0] if c else "",
                            within_best_q=float(np.quantile(within, S["within_range_quantile"])) if within else None, within_best_median=statistics.median(within) if within else None,
                            n_sequence_components=len(comps), component_sizes=";".join(str(len(x)) for x in comps),
                            old_trees="; ".join(f"{t}: {p[o]['n_leaves']} leaves, {'one branch side' if p[o]['one_branch_side'] else 'not one branch side'}" for t, p in sorted(N.tree_per.items()) if o in p),
                            **{f"n_groups_{sch}": len(gs[sch]) for sch in N.group_schemes})
        N.og_node[o]["_groups"] = gs; N.og_node[o]["_arch"] = c; N.og_node[o]["_components"] = comps
    pairs = set()
    def add(a, b, kind, metric, value, detail=""):
        a2, b2 = (a, b) if a < b else (b, a); pairs.add((a2, b2)); E.append(dict(og_a=a2, og_b=b2, kind=kind, metric=metric, value=value, detail=detail))
    # multik (directional values name the direction in the metric)
    M = {}
    for k in N.sim.ks:
        B = N.best[k]
        for a in N.ogs:
            ia = [N.pos[s] for s in N.members[a]]; own = B[ia, N.ogi[a]]; sub = B[ia, :]
            mean_best = sub.mean(axis=0); mx = sub.max(axis=0); closer = (sub >= own[:, None]).mean(axis=0) if len(ia) > 1 else None
            rel = (sub >= N.floor[k]).mean(axis=0) if N.floor[k] > 0 else None
            for b in N.ogs:
                if a != b:
                    M[(k, a, b)] = (float(mean_best[N.ogi[b]]), float(mx[N.ogi[b]]), None if closer is None else float(closer[N.ogi[b]]), None if rel is None else float(rel[N.ogi[b]]))
    N.M = M
    N.edges_og_multik = []; N.multik_pairs = set(); ca, cb = N.bestc[pk]
    for a in N.ogs:
        for b in N.ogs:
            if a < b and (N.floor[pk] <= 0 or max(M[(pk, a, b)][1], M[(pk, b, a)][1]) >= N.floor[pk]):
                pairs.add((a, b)); N.multik_pairs.add((a, b))
                for x, y in ((a, b), (b, a)):
                    ix = [N.pos[s] for s in N.members[x]]
                    for k in N.sim.ks:
                        mb, mx, cl, rl = M[(k, x, y)]
                        N.edges_og_multik.append(dict(og_from=x, og_to=y, k=k, n_from=len(N.members[x]), n_to=len(N.members[y]), mean_best_J_set=round(mb, 4), max_J_set=round(mx, 4),
                                                      share_at_least_as_close_as_own_group="NA" if cl is None else round(cl, 4), share_best_above_NEG_floor="NA" if rl is None else round(rl, 4),
                                                      NEG_floor=round(N.floor[k], 4),
                                                      mean_best_set_containment_of_member_in_other=round(float(ca[ix, N.ogi[y]].mean()), 4) if k == pk else "",
                                                      mean_best_set_containment_of_other_in_member=round(float(cb[ix, N.ogi[y]].mean()), 4) if k == pk else ""))
    # coverage, from the retained pairs
    cov = defaultdict(list)
    for (x, y), r in N.pair.items():
        if og_of[x] and og_of[y] and og_of[x] != og_of[y]:
            (a, b), (sa, sb) = ((og_of[x], og_of[y]), (r["kmer_span_a"], r["kmer_span_b"])) if og_of[x] < og_of[y] else ((og_of[y], og_of[x]), (r["kmer_span_b"], r["kmer_span_a"]))
            cov[(a, b)].append((sa, sb))
    for (a, b), v in sorted(cov.items()):
        add(a, b, "coverage", "retained_pairs", len(v)); add(a, b, "coverage", "median_kmer_span", round(statistics.median(x for x, _ in v), 4), f"{a} covered by {b}")
        add(a, b, "coverage", "median_kmer_span", round(statistics.median(y for _, y in v), 4), f"{b} covered by {a}")
        add(a, b, "coverage", "pairs_reciprocal_span_at_least_cov_min", sum(1 for x, y in v if min(x, y) >= S["cov_min"]))
    # domain
    for x, a in enumerate(N.ogs):
        ca = N.og_node[a]["_arch"]; cla = {c for s in N.members[a] if s in N.arch for c in N.arch[s]["classes"]}
        for b in N.ogs[x + 1:]:
            cb = N.og_node[b]["_arch"]; clb = {c for s in N.members[b] if s in N.arch for c in N.arch[s]["classes"]}
            if cla & clb:
                add(a, b, "domain", "shared_domain_classes", len(cla & clb), ";".join(sorted(cla & clb)))
                if ca and cb:
                    da, db = ca.most_common(1)[0][0], cb.most_common(1)[0][0]
                    ua = next(N.arch[s]["arch_units"] for s in N.members[a] if s in N.arch and N.arch[s]["arch_class"] == da and N.arch[s]["source"] == "positions")
                    ub = next(N.arch[s]["arch_units"] for s in N.members[b] if s in N.arch and N.arch[s]["arch_class"] == db and N.arch[s]["source"] == "positions")
                    add(a, b, "domain", "dominant_architecture_relation", arch_relation(ua, ub), f"{a}: {da or 'no Pfam hit'} | {b}: {db or 'no Pfam hit'}")
    # evolution
    for tid, rel in sorted(N.tree_rel.items()):
        for (a, b), r in sorted(rel.items()):
            add(a, b, "evolution", "old_tree_relation", r["relation"], f"{tid}: {r['n_a']} and {r['n_b']} leaves; {r['a_inside_b']} of {a} inside the smallest branch side of {b}, {r['b_inside_a']} of {b} inside that of {a}")
    for sch in N.group_schemes:
        sh = Counter()
        for gid, ms in N.groups[sch].items():
            os_ = Counter(og_of[s] for s in ms if og_of.get(s))
            for a in os_:
                for b in os_:
                    if a < b:
                        sh[(a, b)] += 1
        for (a, b), n in sorted(sh.items()):
            add(a, b, "evolution", f"groups_shared_{sch}", n, "groups of this scheme holding members of both orthogroups")
    # position
    co = Counter(); sy = Counter()
    for loc, ms in N.locus.items():
        os_ = sorted({og_of[s] for s in ms if og_of.get(s)})
        for x, a in enumerate(os_):
            for b in os_[x + 1:]:
                co[(a, b)] += 1
    for a, v in N.synteny.items():
        for b, kind, det in v:
            if a < b and og_of.get(a) and og_of.get(b) and og_of[a] != og_of[b]:
                sy[(min(og_of[a], og_of[b]), max(og_of[a], og_of[b]), kind)] += 1
    for (a, b), n in sorted(co.items()):
        add(a, b, "position", "loci_with_members_of_both", n)
    for (a, b, kind), n in sorted(sy.items()):
        add(a, b, "position", f"cross_orthogroup_pairs_{kind}", n)
    N.edges_og = E; N.og_pairs = sorted(pairs)


def _components(N, ms):
    """connected components of the members at the NEG- floor of the primary k (all members = one component without a floor)"""
    pk = N.S["primary_k"]; f = N.floor[pk]
    if f <= 0 or len(ms) < 2:
        return [sorted(ms)]
    idx = [N.pos[s] for s in ms]; par = list(range(len(ms)))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    J = N.Jp[idx][:, idx]
    for i in range(len(ms)):
        for j in range(i + 1, len(ms)):
            if J[i, j] >= f:
                par[find(i)] = find(j)
    out = defaultdict(list)
    for i, s in enumerate(ms):
        out[find(i)].append(s)
    return sorted((sorted(v) for v in out.values()), key=lambda v: (-len(v), v))


def og_pair_kinds(N, a, b):
    """evidence KINDS present between two orthogroups (a list; never a score) and the flag domain_level_only"""
    a, b = (a, b) if a < b else (b, a); k = {}
    for e in N.edges_og:
        if e["og_a"] == a and e["og_b"] == b:
            k.setdefault(e["kind"], []).append(e)
    pk = N.S["primary_k"]; kinds = []
    if N.floor[pk] > 0:
        rel = max(N.M[(pk, a, b)][3] or 0, N.M[(pk, b, a)][3] or 0)
        if rel > 0:
            kinds.append("multik")
    elif (a, b) in N.multik_pairs:
        kinds.append("multik")
    if any(e["metric"] == "pairs_reciprocal_span_at_least_cov_min" and e["value"] > 0 for e in k.get("coverage", [])):
        kinds.append("coverage")
    if "domain" in k:
        kinds.append("domain")
    if any(e["metric"].startswith("groups_shared_") or (e["metric"] == "old_tree_relation" and e["value"] != "separate_clades") for e in k.get("evolution", [])):
        kinds.append("evolution")
    if "position" in k:
        kinds.append("position")
    return kinds, kinds == ["domain"]


# ------------------------------------------------------------------------------------------------ missing members
def _range_ok(N, s, o):
    pk = N.S["primary_k"]; b = float(N.best[pk][N.pos[s], N.ogi[o]]); q = N.og_node[o]["within_best_q"]
    return b >= N.floor[pk] and b > 0 and (q is None or b >= q), b


def evaluate_candidates(N):
    """One row per (catalogue sequence, orthogroup other than its own) for which at least one evidence kind supports an attachment,
    and one row (state rejected) for a family candidate with no support anywhere. States: proposed_member / candidate / rejected.
    The original orthogroup is kept in every row. A candidate without a protein is evaluated on position only and is never proposed."""
    S = N.S; pk = S["primary_k"]; rows = []; og_of = N.og_of
    assoc = {o for o in N.ogs if N.og_node[o]["og_class"].startswith("associated")}
    for s, r in sorted(N.seqs.items()):
        if not r.get("catalogue"):
            continue
        own = og_of.get(s, ""); base = dict(seq_id=s, copy_id=r.get("copy_id", ""), species=r.get("species", ""), original_orthogroup=own, membership_state_in=r.get("membership_state", ""),
                                            length=len(r.get("sequence") or ""))
        if not r.get("sequence"):
            loc = N.positions.get(s, {}).get("locus", ""); os_ = Counter(og_of[x] for x in N.locus.get(loc, []) if x != s and og_of.get(x)) if loc else Counter()
            rows.append(dict(base, orthogroup=";".join(f"{o} ({n} members in the locus)" for o, n in os_.most_common()), state="rejected" if r.get("membership_state") == "rejected" or not os_ else "candidate",
                             kinds_supporting="position" if os_ else "", probable_cause="no protein model (unannotated candidate or pseudogene record)", primary=True, tree_note="no protein: never a tree input; stays in the network",
                             evidence=f"locus {loc}" if loc else "no locus shared with an orthogroup member"))
            continue
        if s not in N.pos:
            continue
        targets = set()
        for k in S["eval_ks"]:
            nb, _ = N.nn[k][N.pos[s]]
            if og_of.get(nb):
                targets.add(og_of[nb])
        targets |= {og_of[x] for x in N.partners.get(s, ()) if og_of.get(x)}
        for sch in N.group_schemes:
            for gid in [x for x in str((r.get("groups") or {}).get(sch, "")).split(";") if x]:
                targets |= {og_of[x] for x in N.groups[sch][gid] if og_of.get(x)}
        targets |= {og_of[x] for x, _, _ in N.cherries.get(s, []) if og_of.get(x)} | {og_of[x] for x, _, _ in N.synteny.get(s, []) if og_of.get(x)}
        loc = N.positions.get(s, {}).get("locus", "")
        if loc:
            targets |= {og_of[x] for x in N.locus[loc] if og_of.get(x)}
        targets.discard(own); mine = []
        for o in sorted(targets):
            kinds = []; ev = []; conflict = False
            nk = [k for k in S["eval_ks"] if og_of.get(N.nn[k][N.pos[s]][0]) == o]
            inr, b = _range_ok(N, s, o); own_best = float(N.best[pk][N.pos[s], N.ogi[own]]) if own else None
            closer = own_best is None or b >= own_best
            if len(nk) >= S["nn_min_ks"] and inr and closer:
                kinds.append("multik"); ev.append(f"nearest neighbour in {o} at k = {','.join(map(str, nk))}; best J_set_k{pk} {b:.3f} (range floor of {o}: {N.og_node[o]['within_best_q']}; NEG- floor {N.floor[pk]:.3f})" + (f"; best in own orthogroup {own_best:.3f}" if own else ""))
            best_m = max(N.members[o], key=lambda m: (N.sim.j(s, m, pk), m)); pr = N.pair.get((s, best_m) if s < best_m else (best_m, s)); frag = False
            if pr:
                me, ot = (pr["kmer_span_a"], pr["kmer_span_b"]) if pr["seq_a"] == s else (pr["kmer_span_b"], pr["kmer_span_a"])
                if min(me, ot) >= S["cov_min"]:
                    kinds.append("coverage"); ev.append(f"k-mer span proxy with {best_m}: candidate {me:.2f}, member {ot:.2f}")
                elif me >= S["cov_min"] > ot:
                    frag = True; ev.append(f"k-mer span proxy with {best_m}: candidate {me:.2f} but member only {ot:.2f} (the candidate covers a part of the member)")
            if base["length"] < S["fragment_length_fraction"] * N.og_node[o]["median_length"]:
                frag = True; ev.append(f"length {base['length']} < {S['fragment_length_fraction']:g} x median {N.og_node[o]['median_length']:g} of {o}")
            if s in N.arch:
                dom = N.og_node[o]["dominant_architecture"]; ocl = {c for m in N.members[o] if m in N.arch for c in N.arch[m]["classes"]}
                if N.arch[s]["source"] == "positions" and N.og_node[o]["_arch"] and N.arch[s]["arch_class"] == dom:
                    kinds.append("domain"); ev.append(f"same architecture class as the dominant one of {o} ({dom or 'no Pfam hit'})")
                elif N.arch[s]["classes"] & ocl:
                    ev.append(f"shares domain class(es) {';'.join(sorted(N.arch[s]['classes'] & ocl))} with {o}, architecture differs or is not known"); kinds.append("domain_composition_only")
                elif ocl and N.arch[s]["classes"]:
                    conflict = True; ev.append(f"no domain class shared with {o}")
            evo = [f"{sch} {gid}" for sch in N.group_schemes for gid in [x for x in str((r.get('groups') or {}).get(sch, '')).split(';') if x] if any(og_of.get(x) == o for x in N.groups[sch][gid])]
            evo += [f"sister leaf of {x} in {t}" for x, t, _ in N.cherries.get(s, []) if og_of.get(x) == o]
            if evo:
                kinds.append("evolution"); ev.append("shared with members of " + o + ": " + "; ".join(evo[:4]))
            pz = []
            if loc and any(og_of.get(x) == o for x in N.locus[loc] if x != s):
                pz.append(f"same locus {loc} as {sum(1 for x in N.locus[loc] if og_of.get(x) == o)} member(s)")
            pz += [f"{kind} partner {x}" for x, kind, _ in N.synteny.get(s, []) if og_of.get(x) == o]
            if pz:
                kinds.append("position"); ev.append("; ".join(pz[:3]))
            if not kinds:
                continue
            indep = [k for k in kinds if k in ("domain", "evolution", "position")]
            if "multik" in kinds and "coverage" in kinds and indep and not conflict and not frag:
                state = "proposed_member"
            else:
                state = "candidate"
            cause = ("fragment (partial model)" if frag else "not assigned by the orthogroup run (no orthogroup)" if not own else
                     "assigned to another orthogroup by the orthogroup run" if "multik" in kinds else "divergent sequence (support from other kinds only)")
            mine.append(dict(base, orthogroup=o, state=state, kinds_supporting=";".join(kinds), probable_cause=cause, evidence=" | ".join(ev),
                             tree_note="fragment: stays in the network, not forced into a tree" if frag else "", _b=b))
        prop = [m for m in mine if m["state"] == "proposed_member"]
        if len(prop) > 1:
            for m in prop:
                m["state"] = "candidate"; m["tree_note"] = (m["tree_note"] + "; " if m["tree_note"] else "") + "proposed for more than one orthogroup: ambiguous, kept as candidate"
        mine.sort(key=lambda m: (m["state"] != "proposed_member", -len(m["kinds_supporting"].split(";")), -m["_b"], m["orthogroup"]))
        for i, m in enumerate(mine):
            m["primary"] = i == 0; del m["_b"]; rows.append(m)
        if not mine and own not in assoc:
            rows.append(dict(base, orthogroup="", state="rejected", kinds_supporting="", probable_cause="", primary=True, tree_note="stays in the network",
                             evidence="no evidence kind supports an attachment to an orthogroup of the family"))
    return rows


# ------------------------------------------------------------------------------------------------ merge / split proposals
def propose_boundaries(N):
    """-> (merge rows, split rows). A proposal lists its evidence by kind; proposal values: merge / candidate_merge /
    related_distinct / domain_level_only for pairs; split_by_architecture / split_by_lineage / architecture_variation for one group."""
    S = N.S; pk = S["primary_k"]; merges = []; splits = []
    by = defaultdict(list)
    for e in N.edges_og:
        by[(e["og_a"], e["og_b"])].append(e)
    for a, b in N.og_pairs:
        kinds, dom_only = og_pair_kinds(N, a, b); es = by[(a, b)]; ev = {}
        cl = {(x, y): [N.M[(k, x, y)][2] for k in (pk, pk + 1) if (k, x, y) in N.M] for x, y in ((a, b), (b, a))}
        seq = False; note = []
        for (x, y), v in cl.items():
            v = [c for c in v if c is not None]
            if v and min(v) >= S["merge_min_frac_closer"]:
                seq = True; note.append(f"{min(v):.2f} of the members of {x} are at least as close to {y} as to {x} (k = {pk}, {pk + 1})")
            elif not v and len(N.members[x]) == 1:
                ok, bb = _range_ok(N, N.members[x][0], y)
                if ok:
                    seq = True; note.append(f"the single member of {x} lies within the similarity range of {y} (best J_set_k{pk} {bb:.3f})")
        if seq:
            ev["multik"] = "; ".join(note)
        dr = next((e for e in es if e["metric"] == "dominant_architecture_relation"), None)
        dom_ok = dr is None or dr["value"] in ("same", "partial")
        if dr is not None:
            ev["domain"] = f"dominant architectures: {dr['value']} ({dr['detail']})"
        elif any(e["kind"] == "domain" for e in es):
            ev["domain"] = "shared domain classes: " + next(e["detail"] for e in es if e["metric"] == "shared_domain_classes")
        evo = [f"{e['metric'].replace('groups_shared_', '')}: {e['value']}" + (f" ({e['detail'].split(':')[0]})" if e["metric"] == "old_tree_relation" else "") for e in es
               if e["kind"] == "evolution" and not (e["metric"] == "old_tree_relation" and e["value"] == "separate_clades")]
        sep = [e["detail"].split(":")[0] for e in es if e["metric"] == "old_tree_relation" and e["value"] == "separate_clades"]
        if evo:
            ev["evolution"] = "; ".join(evo)
        if any(e["kind"] == "position" for e in es):
            ev["position"] = "; ".join(f"{e['metric']}: {e['value']}" for e in es if e["kind"] == "position")
        if any(e["metric"] == "pairs_reciprocal_span_at_least_cov_min" and e["value"] > 0 for e in es):
            ev["coverage"] = "; ".join(f"{e['metric']} {e['value']}" for e in es if e["metric"] == "pairs_reciprocal_span_at_least_cov_min")
        if seq and dom_ok and evo:
            prop = "merge"
        elif seq and dom_ok:
            prop = "candidate_merge"
        elif dom_only:
            prop = "domain_level_only"
        elif kinds:
            prop = "related_distinct"
        else:
            continue
        small = [x for x in (a, b) if len(N.members[x]) <= S["fragment_og_max_members"]]
        merges.append(dict(og_a=a, og_b=b, proposal=prop, kinds_present=";".join(kinds), domain_level_only=dom_only, n_a=len(N.members[a]), n_b=len(N.members[b]),
                           small_orthogroup=";".join(small), separate_clades_in=";".join(sep),
                           **{f"evidence_{k}": ev.get(k, "") for k in KINDS}, applied_in_revised_layer=prop == "merge"))
    for o in N.ogs:
        nd = N.og_node[o]; c = nd["_arch"]; tot = sum(c.values()); ev = {}; parts = None; prop = None
        big = [(a, n) for a, n in c.most_common() if n >= S["split_min_class_members"] and n / tot >= S["split_min_class_share"]] if tot else []
        if len(big) >= 2:
            units = {a: next(N.arch[s]["arch_units"] for s in N.members[o] if s in N.arch and N.arch[s]["source"] == "positions" and N.arch[s]["arch_class"] == a) for a, _ in big}
            rels = {(a, b): arch_relation(units[a], units[b]) for x, (a, _) in enumerate(big) for b, _ in big[x + 1:]}
            ev["domain"] = "; ".join(f"{a or 'no Pfam hit'} x{n}" for a, n in big) + " | relations: " + "; ".join(f"{a or 'no Pfam hit'} vs {b or 'no Pfam hit'}: {r}" for (a, b), r in rels.items())
            if any(r in ("different_domain_set", "different_order") for r in rels.values()):
                prop = "split_by_architecture"; parts = _arch_parts(N, o, [a for a, _ in big], units)
            else:
                prop = "architecture_variation"
        comps = [x for x in nd["_components"] if len(x) >= 2]
        if len(comps) >= 2:
            ev["multik"] = f"{len(comps)} sequence components of 2 or more members at the NEG- floor (sizes {';'.join(str(len(x)) for x in comps)})"
        evo = []
        for sch in N.group_schemes:
            g2 = [g for g, n in nd["_groups"][sch].items() if n >= 2]
            if len(g2) >= 2 and sch in S["split_evidence_schemes"]:
                evo.append(f"{len(g2)} groups of {sch} with 2 or more members")
        for t, p in sorted(N.tree_per.items()):
            if o in p and not p[o]["one_branch_side"]:
                evo.append(f"not one branch side in {t} ({sum(p[o]['inside'].values())} leaves of other orthogroups inside its span)")
        if evo:
            ev["evolution"] = "; ".join(evo)
        if prop != "split_by_architecture" and len(comps) >= 2 and evo:
            prop = "split_by_lineage"; parts = {f"c{i + 1}": x for i, x in enumerate(nd["_components"])}
        if prop:
            splits.append(dict(orthogroup=o, proposal=prop, n_sequences=nd["n_sequences"], parts="; ".join(f"{k}: {len(v)}" for k, v in (parts or {}).items()),
                               **{f"evidence_{k}": ev.get(k, "") for k in KINDS}, applied_in_revised_layer=prop.startswith("split"), _parts=parts))
    return merges, splits


def _arch_parts(N, o, classes, units):
    """members of an orthogroup by architecture class; a member without positions goes to the class of its most similar member
    with positions (said in the layer); a member with another (rare) architecture goes to the class it is 'partial' of, else unplaced."""
    pk = N.S["primary_k"]; parts = {f"a{i + 1}": [] for i in range(len(classes))}; name = {a: f"a{i + 1}" for i, a in enumerate(classes)}; N.split_basis = getattr(N, "split_basis", {})
    known = [s for s in N.members[o] if s in N.arch and N.arch[s]["source"] == "positions" and N.arch[s]["arch_class"] in name]
    for s in N.members[o]:
        if s in known:
            parts[name[N.arch[s]["arch_class"]]].append(s); N.split_basis[s] = "architecture class " + (N.arch[s]["arch_class"] or "no Pfam hit")
        elif s in N.arch and N.arch[s]["source"] == "positions":
            c = [a for a in classes if arch_relation(N.arch[s]["arch_units"], units[a]) in ("same", "partial")]
            if len(c) == 1:
                parts[name[c[0]]].append(s); N.split_basis[s] = f"architecture {N.arch[s]['arch_class'] or 'no Pfam hit'} is a part of class {c[0]}"
            else:
                parts.setdefault("unplaced", []).append(s); N.split_basis[s] = "architecture fits no single class: unplaced"
        else:
            m = max(known, key=lambda x: (N.sim.j(s, x, pk), x)); parts[name[N.arch[m]["arch_class"]]].append(s)
            N.split_basis[s] = f"no domain positions: placed with its most similar member with positions ({m}, J_set_k{pk} {N.sim.j(s, m, pk):.3f})"
    return {k: sorted(v) for k, v in parts.items() if v}


def revised_layer(N, cand_rows, merges, splits, family=""):
    """The proposals as a NEW versioned grouping layer. -> (version id, rows: seq_id, original_orthogroup, revised_group, change, basis).
    Original orthogroups are untouched; an orthogroup with a split proposal takes no part in a merge (said in the basis)."""
    og_of = N.og_of; split_of = {}; basis = {}
    for sp in splits:
        if sp["applied_in_revised_layer"]:
            for part, ms in sp["_parts"].items():
                for s in ms:
                    split_of[s] = f"{sp['orthogroup']}/{part}"; basis[s] = f"{sp['proposal']}: " + getattr(N, "split_basis", {}).get(s, "sequence component")
    splitted = {sp["orthogroup"] for sp in splits if sp["applied_in_revised_layer"]}
    par = {o: o for o in N.ogs}
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for m in merges:
        if m["applied_in_revised_layer"] and m["og_a"] not in splitted and m["og_b"] not in splitted:
            par[find(m["og_a"])] = find(m["og_b"])
    comp = defaultdict(list)
    for o in N.ogs:
        comp[find(o)].append(o)
    gname = {o: "+".join(sorted(v)) for v in comp.values() for o in v}
    prop = {r["seq_id"]: r["orthogroup"] for r in cand_rows if r["state"] == "proposed_member" and r.get("primary")}
    rows = []
    for s in sorted(N.seqs):
        o = og_of.get(s, ""); r = N.seqs[s]
        if s in prop:
            t = prop[s]; g = gname[t] if t not in splitted else t + "/unplaced"; ch = "recovered_member" if not o else "moved_member"
            if t in splitted and s in N.arch and N.arch[s]["source"] == "positions":
                same = [p for sp in splits if sp["orthogroup"] == t for p, ms in sp["_parts"].items() if any(N.arch.get(m, {}).get("arch_class") == N.arch[s]["arch_class"] for m in ms)]
                g = f"{t}/{same[0]}" if same else g
            rows.append(dict(seq_id=s, original_orthogroup=o, revised_group=g, change=ch, basis=f"proposed member of {t} (missing-member table)"))
        elif s in split_of:
            rows.append(dict(seq_id=s, original_orthogroup=o, revised_group=split_of[s], change="split", basis=basis[s]))
        elif o:
            g = gname[o]; rows.append(dict(seq_id=s, original_orthogroup=o, revised_group=g, change="merged" if g != o else "unchanged",
                                           basis="merge proposal between " + g.replace("+", ", ") if g != o else ("orthogroup with a split proposal takes no part in a merge" if o in splitted else "")))
        else:
            rows.append(dict(seq_id=s, original_orthogroup="", revised_group="", change="unassigned", basis="no orthogroup and not a proposed member (stays in the network)"))
    h = hashlib.md5("\n".join(f"{r['seq_id']}\t{r['revised_group']}" for r in rows).encode()).hexdigest()[:8]
    return f"REV|{family}|v1|{h}", rows


def seq_node_rows(N):
    out = []
    for s, r in sorted(N.seqs.items()):
        a = N.arch.get(s); d = dict(seq_id=s, copy_id=r.get("copy_id", ""), species=r.get("species", ""), catalogue=bool(r.get("catalogue")), orthogroup=N.og_of.get(s, ""),
                                    membership_state=r.get("membership_state", ""), copy_class=r.get("copy_class", ""), excluded=bool(r.get("excluded")), length=len(r.get("sequence") or ""),
                                    arch_ordered=a["arch_ordered"] if a else "", arch_class=a["arch_class"] if a else "", domain_source=a["source"] if a else "no domain table",
                                    locus=N.positions.get(s, {}).get("locus", ""), rank=N.positions.get(s, {}).get("rank", ""))
        for sch in N.group_schemes:
            d[sch] = (r.get("groups") or {}).get(sch, "")
        if s in N.pos:
            for k in N.S["eval_ks"]:
                nb, j = N.nn[k][N.pos[s]]; d[f"nearest_k{k}"] = nb; d[f"nearest_og_k{k}"] = N.og_of.get(nb, ""); d[f"nearest_J_set_k{k}"] = round(j, 4)
        out.append(d)
    return out


def og_node_rows(N):
    return [{k: v for k, v in N.og_node[o].items() if not k.startswith("_")} for o in N.ogs]


def domain_only_pairs(N):
    """sequence pairs whose ONLY relationship is a shared domain: kept and flagged domain_level_only"""
    pk = N.S["primary_k"]; ev = {(e["seq_a"], e["seq_b"]) for e in N.edges_evolution} | {(e["seq_a"], e["seq_b"]) for e in N.edges_position}; out = []
    for e in N.edges_domain:
        a, b = e["seq_a"], e["seq_b"]
        if a in N.pos and b in N.pos:
            above = any(N.sim.j(a, b, k) >= N.floor[k] > 0 for k in (pk, pk + 1)) if N.floor[pk] > 0 else (a, b) in N.pair
        else:
            above = False
        e["domain_level_only"] = not above and (a, b) not in ev
        if e["domain_level_only"]:
            out.append(e)
    return out


def attach_to_graph(graph, version, rows, source="ognet revised layer"):
    """store the revised grouping layer in a Graph as a separately versioned layer of kind PROPOSAL_KIND.
    rows: dict(hap, id (gene or copy id), revised_group [, change]). It can be compared with any scheme on shared copies; it can
    NEVER be set as the R3 scheme of record (reconcile.set_scheme_of_record accepts only a computed ML-reconciliation scheme)."""
    from .layers import add_hogs
    add_hogs(graph, version, [dict(hap=r["hap"], id=r["id"], hog=r["revised_group"]) for r in rows if r.get("revised_group")], meta={"method": PROPOSAL_KIND}, source=source)
    graph.meta.setdefault("hog_schemes", {}).setdefault(version, {}).update(kind_of_scheme=PROPOSAL_KIND, status="PROPOSAL", source=source,
                                                                           changes={c: sum(1 for r in rows if r.get("change") == c) for c in sorted({r.get("change", "") for r in rows})})
    return version
