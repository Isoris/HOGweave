"""complexlocus: segment-aware grouping for complex multigene loci (generic; the IgH module is its first profile).

Why a module of its own: in an immunoglobulin or T-cell receptor locus the unit is a GENE SEGMENT (V, D, J, C), not a gene
model. Annotation transfer and orthogroups split or merge such segments, so the groups of the other families (orthogroup,
HOG, tree group) are 'not assessed' here by rule, and the grouping is built from what can be read on the assembly:

  level              what it is                                                      contract level
  class              receptor class of the segment (IGH, TRB, ...)                    family      family:<class>
  locus              segments of one class on one contig, single linkage <= max_gap   cluster     cluster:<Hap>_<class>_<NN>
  locus pair         matched loci of the haplotypes                                   component   component:<class>|<locus>+<locus>
  segment            one V / D / J / C segment on one haplotype                       segment     segment:<Hap>:<locus>|<type>|<contig>:<start0>-<end>
  segment type       V, D, J, C                                                       (column)
  functional class   F, ORF, P for V segments (sequence-based; not expression)        (column)
  order              rank along the contig and rank in the 5'->3' direction of the locus  (columns)
  arrangement        the order of the blocks (runs of V, single C regions with their J) along the contig, per haplotype
  one-to-one pair    reciprocal best hit of two V proteins of a locus pair            link seg -> seg, relation one_to_one_partner_of

Every level value of a segment is an id or a STATE TEXT ('not assessed: ...', 'unresolved: ...'); a state is never a group.
A one-to-one pair is a sequence relationship of two segments: it is not called orthology, and no gain or loss is inferred
from an unpaired segment. Coordinates: 0-based half-open.

Nothing here is specific to IgH: a profile gives the readers of its tables, the class, the roles of the constant regions and
its expected numbers (TCR, NLR and TRIM16-like loci can be given the same way)."""
import bisect
import collections
import random

from . import contract as K

SEGMENT_TYPES = ("V", "D", "J", "C")
MAX_GAP = 500_000          # single linkage of the anchor segments of one class on one contig (rule of the source analysis)
MIN_ANCHORS = 3            # a locus is reported from this number of anchor segments
ATTACH_REACH = 150_000     # PROPOSAL: a C or J segment within this distance of a locus span is listed with that locus
MIN_PAIR_AA = 60           # V proteins shorter than this are not paired
SEG_COLS = ["segment_id", "label", "haplotype", "contig", "start0", "end", "strand", "class", "segment_type", "functional_class", "role", "locus", "locus_state",
            "locus_pair", "rank_on_contig", "rank_5to3", "reference_label", "pair_state", "partner", "partner_identity", "orthogroup", "hog", "tree_group",
            "protein_length", "source_table", "source_row"]
LOCUS_COLS = ["locus", "haplotype", "class", "contig", "start0", "end", "span_bp", "n_anchor", "reported", "majority_strand", "n_by_type", "n_by_functional_class",
              "extended_start0", "extended_end", "locus_pair"]
BLOCK_COLS = ["locus", "haplotype", "block", "segment_type", "role", "strand", "n_segments", "start0", "end", "token"]
NOT_FOR_SEGMENTS = "not assessed: gene segments are not units of the orthogroup run (segment-level grouping is used instead)"


def cls_token(cls):
    return str(cls).replace("/", "")


NO_LOCUS = "no_locus"


def segment_id(hap, locus, seg_type, contig, start0, end):
    """segment:<Hap>:<locus>|<V, D, J or C>|<contig>:<start0>-<end> (contract section 4.3). The last part is the segment id of
    the module: a coordinate key, because the source analysis gives segments no id of their own. No tool reads a coordinate
    out of the id: the coordinates are columns."""
    if seg_type not in SEGMENT_TYPES:
        raise ValueError("segment type must be one of %s" % (SEGMENT_TYPES,))
    K.check_interval(start0, end, "%s %s" % (contig, seg_type))
    return K.fid("segment", "%s:%s|%s|%s:%d-%d" % (hap, locus or NO_LOCUS, seg_type, contig, int(start0), int(end)))


def assign_ids(segments):
    """give every segment its id, once its locus is known (after call_loci and attach)"""
    for s in segments:
        s["segment_id"] = segment_id(s["haplotype"], s["locus"], s["segment_type"], s["contig"], s["start0"], s["end"])


def make_segment(hap, cls, seg_type, contig, start0, end, strand, functional_class="", role="", reference_label="", protein="", source_table="", source_row="", **extra):
    if seg_type not in SEGMENT_TYPES:
        raise ValueError("segment type must be one of %s" % (SEGMENT_TYPES,))
    K.check_interval(start0, end, "%s %s" % (contig, seg_type))
    d = dict(segment_id="", haplotype=hap, contig=contig, start0=int(start0), end=int(end), strand=strand,
             segment_type=seg_type, functional_class=functional_class, role=role, reference_label=reference_label, protein=protein,
             protein_length=len(protein.replace("*", "")) if protein else "", source_table=source_table, source_row=source_row, locus="", locus_state="", locus_pair="")
    d["class"] = cls
    d.update(extra)
    return d


# --------------------------------------------------------------------------------------------- loci
def call_loci(segments, hap, anchor_type="V", max_gap=MAX_GAP, min_anchors=MIN_ANCHORS):
    """single linkage of the anchor segments of ONE haplotype (all classes together, so that the locus numbers follow the
    source analysis): sorted by (class, contig, start); a segment joins the open locus of its class and contig when the gap
    between its start and the end of the locus is <= max_gap. Sets seg['locus'] / seg['locus_state']; -> list of loci."""
    anchors = sorted([s for s in segments if s["haplotype"] == hap and s["segment_type"] == anchor_type], key=lambda s: (s["class"], s["contig"], s["start0"]))
    loci = []
    for s in anchors:
        L = loci[-1] if loci else None
        if L and L["class"] == s["class"] and L["contig"] == s["contig"] and (s["start0"] + 1) - L["end"] <= max_gap:      # 1-based start minus 1-based closed end
            L["end"] = max(L["end"], s["end"])
            L["members"].append(s)
        else:
            loci.append({"locus": "%s_%s_%02d" % (hap, cls_token(s["class"]), len(loci) + 1), "haplotype": hap, "class": s["class"], "contig": s["contig"],
                         "start0": s["start0"], "end": s["end"], "members": [s]})
        s["locus"] = loci[-1]["locus"]
    for L in loci:
        L["n_anchor"] = len(L["members"])
        L["reported"] = "yes" if L["n_anchor"] >= min_anchors else "no: fewer than %d %s segments" % (min_anchors, anchor_type)
        L["span_bp"] = L["end"] - L["start0"]
        st = collections.Counter(m["strand"] for m in L["members"]).most_common()
        L["majority_strand"] = st[0][0] if len(st) == 1 or st[0][1] > st[1][1] else "tie"
        for m in L["members"]:
            m["locus_state"] = "in a locus" if L["n_anchor"] >= min_anchors else "in a group of fewer than %d %s segments (not a reported locus)" % (min_anchors, anchor_type)
        L["extended_start0"], L["extended_end"] = L["start0"], L["end"]
    return loci


def attach(segments, loci, reach=ATTACH_REACH):
    """list a non-anchor segment (C, J, D) with the reported locus of its class and contig whose span is nearest, within `reach`;
    the locus span itself stays the span of its anchor segments (extended_start0 / extended_end hold the span with the attached segments)"""
    for s in segments:
        if s["locus"]:
            continue
        best = None
        for L in loci:
            if L["haplotype"] != s["haplotype"] or L["class"] != s["class"] or L["contig"] != s["contig"] or not L["reported"].startswith("yes"):
                continue
            d = max(0, L["start0"] - s["end"], s["start0"] - L["end"])
            if d <= reach and (best is None or d < best[0]):
                best = (d, L)
        if best:
            L = best[1]
            s["locus"] = L["locus"]
            s["locus_state"] = "inside the locus span" if best[0] == 0 else "attached: %d bp outside the span of the %s segments" % (best[0], "anchor")
            L["members"].append(s)
            L["extended_start0"], L["extended_end"] = min(L["extended_start0"], s["start0"]), max(L["extended_end"], s["end"])
        else:
            s["locus_state"] = "not in a locus: no reported locus of its class within %d bp on the contig" % reach
    return loci


def rank(loci):
    """rank_on_contig: 1..n of all segments of the locus by start; rank_5to3: the same order read in the direction of the majority strand of the anchors"""
    for L in loci:
        ms = sorted(L["members"], key=lambda s: (s["start0"], s["end"]))
        n = len(ms)
        for i, s in enumerate(ms):
            s["rank_on_contig"] = i + 1
            s["rank_5to3"] = (n - i) if L["majority_strand"] == "-" else (i + 1) if L["majority_strand"] == "+" else "not assessed: no majority strand"
        by_t = collections.Counter(s["segment_type"] for s in ms)
        L["n_by_type"] = "; ".join("%s %d" % (t, by_t[t]) for t in SEGMENT_TYPES if by_t[t])
        fc = collections.Counter(s["functional_class"] for s in ms if s["segment_type"] == "V")
        L["n_by_functional_class"] = "; ".join("%s %d" % kv for kv in sorted(fc.items()))
        k = collections.Counter()
        for s in ms:
            k[s["segment_type"]] += 1
            s["label"] = "%s%s-%d" % (cls_token(s["class"]), s["segment_type"], k[s["segment_type"]])       # ordinal label along the contig; the id stays the coordinate id


# --------------------------------------------------------------------------------------------- arrangement
def arrangement(locus):
    """-> blocks along the contig: consecutive segments of one type (and, for C, one role and strand) form a block.
    V blocks carry no strand in their token (V segments of both strands alternate inside a locus)."""
    blocks = []
    for s in sorted(locus["members"], key=lambda s: (s["start0"], s["end"])):
        t = s["segment_type"]
        key = (t, s["role"], s["strand"]) if t != "V" else ("V", "", "")
        if blocks and blocks[-1]["key"] == key and t != "C":
            b = blocks[-1]
            b["n_segments"] += 1
            b["end"] = max(b["end"], s["end"])
        else:
            blocks.append(dict(key=key, locus=locus["locus"], haplotype=locus["haplotype"], segment_type=t, role=key[1], strand=key[2], n_segments=1,
                               start0=s["start0"], end=s["end"]))
    for i, b in enumerate(blocks):
        b["block"] = i + 1
        b["token"] = "V" if b["segment_type"] == "V" else "%s[%s]%s" % (b["segment_type"], b["role"] or "-", b["strand"])
    return blocks


def signature(blocks, counts=False):
    return " | ".join((b["token"] + ("x%d" % b["n_segments"] if counts else "")) for b in blocks)


_FLIP = {"+": "-", "-": "+"}


def mirror(tokens):
    """the same arrangement read on the other strand: reverse order, opposite strands"""
    return [t[:-1] + _FLIP[t[-1]] if t[-1] in _FLIP else t for t in reversed(tokens)]


def compare_arrangements(blocks_a, blocks_b):
    """-> 'same order and strands' | 'mirror image (reverse order, opposite strands)' | 'different' (block tokens, counts not compared)"""
    a, b = [x["token"] for x in blocks_a], [x["token"] for x in blocks_b]
    if a == b:
        return "same order and strands"
    if a == mirror(b):
        return "mirror image (reverse order, opposite strands)"
    return "different"


# --------------------------------------------------------------------------------------------- one-to-one pairs
def identity_function():
    """global protein identity: identical aligned residues / length of the longer protein (parasail NW, BLOSUM62, open 10, extend 1).
    -> (function, name) or (None, reason) when parasail is not installed"""
    try:
        import parasail
    except ImportError:
        return None, "not assessed: parasail is not installed (the stored pair table is read instead)"

    def ident(a, b):
        r = parasail.nw_trace_striped_16(a, b, 10, 1, parasail.blosum62)
        q, t = r.traceback.query, r.traceback.ref
        return sum(1 for x, y in zip(q, t) if x == y and x != "-") / max(len(a), len(b))
    return ident, "parasail Needleman-Wunsch, BLOSUM62, gap open 10, extend 1; identical residues / longer protein"


def pairable(locus, seg_type="V", min_aa=MIN_PAIR_AA):
    """the segments of one locus that enter the pairing, in 5'->3' order of the locus (rule of the source analysis: the anchor
    segments counted IN the locus, protein of at least min_aa residues; order by start, reversed on a minus-strand locus)"""
    v = [s for s in locus["members"] if s["segment_type"] == seg_type and s.get("counted_in_locus", True) and s["protein"] and len(s["protein"].replace("*", "")) >= min_aa]
    st = collections.Counter(s["strand"] for s in v).most_common(1)[0][0] if v else "+"
    v.sort(key=lambda s: s["start0"], reverse=(st == "-"))
    return v


def reciprocal_best(M):
    """M[i][j] = score of row item i and column item j -> list of (i, j) that are each other's best (first maximum on ties)"""
    if not M or not M[0]:
        return []
    bg = [max(range(len(M[0])), key=lambda j: M[i][j]) for i in range(len(M))]
    bm = [max(range(len(M)), key=lambda i: M[i][j]) for j in range(len(M[0]))]
    return [(i, bg[i]) for i in range(len(M)) if bm[bg[i]] == i]


def lis(seq):
    """length of the longest increasing subsequence"""
    tails = []
    for x in seq:
        i = bisect.bisect_left(tails, x)
        if i == len(tails):
            tails.append(x)
        else:
            tails[i] = x
    return len(tails)


def spearman(x, y):
    """Spearman rho of two rank lists without ties; '' under 3 pairs"""
    n = len(x)
    if n < 3:
        return ""
    rx = {v: i for i, v in enumerate(sorted(x))}
    ry = {v: i for i, v in enumerate(sorted(y))}
    d = sum((rx[a] - ry[b]) ** 2 for a, b in zip(x, y))
    return 1 - 6 * d / (n * (n * n - 1))


def order_statistics(rank_pairs):
    """rank_pairs: (rank in locus A, rank in locus B) of the one-to-one pairs -> dict(n, spearman_rho, collinear_chain, collinear_share)"""
    xs, ys = [a for a, _ in rank_pairs], [b for _, b in rank_pairs]
    chain = lis([b for _, b in sorted(rank_pairs)]) if rank_pairs else 0
    return dict(n=len(rank_pairs), spearman_rho=spearman(xs, ys), collinear_chain=chain, collinear_share=(chain / len(rank_pairs)) if rank_pairs else "")


def pair_loci(locus_a, locus_b, ident, seg_type="V", min_aa=MIN_PAIR_AA):
    """one-to-one pairs of two loci -> (pairs, summary). pairs: dict(a, b, a_rank, b_rank, identity) with a / b the segment dicts."""
    A, B = pairable(locus_a, seg_type, min_aa), pairable(locus_b, seg_type, min_aa)
    M = [[ident(a["protein"].replace("*", "X"), b["protein"].replace("*", "X")) for b in B] for a in A]
    rbh = reciprocal_best(M)
    pairs = [dict(a=A[i], b=B[j], a_rank=i, b_rank=j, identity=M[i][j]) for i, j in rbh]
    ids = sorted(p["identity"] for p in pairs)
    summ = dict(order_statistics([(i, j) for i, j in rbh]), n_a=len(A), n_b=len(B),
                identity_mid=ids[len(ids) // 2] if ids else "",          # element n // 2 of the sorted identities (the 'median' of the source analysis)
                share_a=len(rbh) / len(A) if A else "", share_b=len(rbh) / len(B) if B else "")
    return pairs, summ


def set_pair_states(loci, pairs_by_locus_pair, seg_type="V", min_aa=MIN_PAIR_AA, pairing_done=True, why_not=""):
    """write pair_state / partner / partner_identity on every segment (a state text for every segment that has no partner)"""
    partner = {}
    for pairs in pairs_by_locus_pair.values():
        for p in pairs:
            partner[p["a"]["segment_id"]] = (p["b"]["segment_id"], p["identity"])
            partner[p["b"]["segment_id"]] = (p["a"]["segment_id"], p["identity"])
    for L in loci:
        for s in L["members"]:
            s["partner"], s["partner_identity"] = "", ""
            if s["segment_type"] != seg_type:
                s["pair_state"] = "not assessed: no pairing step for %s segments" % s["segment_type"]
            elif not L.get("locus_pair"):
                s["pair_state"] = "not assessed: locus without a counterpart locus in the configuration"
            elif not pairing_done:
                s["pair_state"] = why_not
            elif s["segment_id"] in partner:
                s["pair_state"] = "one-to-one pair"
                s["partner"], s["partner_identity"] = partner[s["segment_id"]][0], round(partner[s["segment_id"]][1], 3)
            elif not s.get("counted_in_locus", True):
                s["pair_state"] = "not assessed: segment outside the locus of the source analysis"
            elif not s["protein"] or len(s["protein"].replace("*", "")) < min_aa:
                s["pair_state"] = "not assessed: protein shorter than %d residues" % min_aa
            else:
                s["pair_state"] = "unresolved: no reciprocal best partner in the counterpart locus"


# --------------------------------------------------------------------------------------------- counts and controls
def counts(segments, loci_by_id):
    """-> rows (haplotype, class, locus, segment_type, functional_class, n). One row per combination that exists; a segment type
    that was not searched is given by the profile as a state row (never as 0)."""
    c = collections.Counter((s["haplotype"], s["class"], s["locus"] if s["locus"] in loci_by_id and loci_by_id[s["locus"]]["reported"].startswith("yes") else "outside reported loci",
                             s["segment_type"], s["functional_class"]) for s in segments)
    return [dict(haplotype=h, **{"class": cl}, locus=lo, segment_type=t, functional_class=f, n=n, state="counted") for (h, cl, lo, t, f), n in sorted(c.items())]


def neg_label_permutation(segments, hap, cls, n_perm=200, seed=20261208, max_gap=MAX_GAP):
    """NEG- control of the locus rule. Unit: the counted anchor (V) segments of one haplotype, all classes. Procedure: the class
    labels are permuted over the segments (positions kept), n_perm times, random.Random(seed); statistic: the largest number of
    segments of class `cls` in one locus. Expected: every permuted value below the observed one when the class is clustered."""
    anchors = [dict(s) for s in segments if s["haplotype"] == hap and s["segment_type"] == "V"]
    obs = max([L["n_anchor"] for L in call_loci(anchors, hap, max_gap=max_gap) if L["class"] == cls] or [0])
    rng = random.Random(seed)
    labels = [s["class"] for s in anchors]
    vals = []
    for _ in range(n_perm):
        rng.shuffle(labels)
        perm = [dict(s, **{"class": l, "locus": ""}) for s, l in zip(anchors, labels)]
        vals.append(max([L["n_anchor"] for L in call_loci(perm, hap, max_gap=max_gap) if L["class"] == cls] or [0]))
    vals.sort()
    return dict(control="NEG- class-label permutation", unit="counted V segments of %s, all classes (n = %d)" % (hap, len(anchors)), n_permutations=n_perm, seed=seed,
                statistic="largest number of %s V segments in one locus" % cls, observed=obs, permuted_min=vals[0], permuted_median=vals[len(vals) // 2], permuted_max=vals[-1],
                n_permuted_ge_observed=sum(v >= obs for v in vals), expected="no permuted value reaches the observed value")


def neg_order_permutation(rank_pairs, n_perm=1000, seed=20261208):
    """NEG- control of the order statistics. Unit: the one-to-one pairs of one locus pair. Procedure: the ranks of locus B are
    permuted over the pairs, n_perm times, random.Random(seed); statistics: Spearman rho and the collinear chain."""
    obs = order_statistics(rank_pairs)
    rng = random.Random(seed)
    ys = [b for _, b in rank_pairs]
    rho, chain = [], []
    for _ in range(n_perm):
        rng.shuffle(ys)
        o = order_statistics([(a, y) for (a, _), y in zip(rank_pairs, ys)])
        rho.append(o["spearman_rho"])
        chain.append(o["collinear_chain"])
    rho.sort()
    chain.sort()
    return dict(control="NEG- order permutation", unit="one-to-one pairs of the locus pair (n = %d)" % len(rank_pairs), n_permutations=n_perm, seed=seed,
                statistic="Spearman rho; collinear chain", observed="%.3f; %d" % (obs["spearman_rho"], obs["collinear_chain"]),
                permuted_min="%.3f; %d" % (rho[0], chain[0]), permuted_median="%.3f; %d" % (rho[len(rho) // 2], chain[len(chain) // 2]),
                permuted_max="%.3f; %d" % (rho[-1], chain[-1]),
                n_permuted_ge_observed="%d; %d" % (sum(r >= obs["spearman_rho"] for r in rho), sum(c >= obs["collinear_chain"] for c in chain)),
                expected="no permuted value reaches the observed value")


CONTROL_COLS = ["control", "unit", "n_permutations", "seed", "statistic", "observed", "permuted_min", "permuted_median", "permuted_max", "n_permuted_ge_observed", "expected", "result"]
