"""rankclusters: rank-first discovery of clusters and tandem arrays of declared units (port of lane WL12 / L19 F-C04, package gfcrank 0.1.0;
lane WL142 MS25).

    python -B hogweave_cli.py family rank-clusters --catalogue RUN/catalogue.tsv --genes Gar=gar.gff3 --genes Mac=mac.gff3 \
        --delta-r 1,2,3,6,11,21 --min-size 2,3,5 --null-replicates 20 --out RANK

Method (gfcrank, unchanged):
  rank      the genes of each genome (the rank universe: every gene-level record of --genes, one row per physical locus) are ranked per
            (haplotype, contig) in the order (start0, end, gene id). A copy whose record id is a ranked locus takes that rank; any other copy
            (non-model, recovered, a locus not in the universe, an excluded locus) sits BETWEEN ranks and never shifts a rank.
  delta_r   between two consecutive members of one unit on one contig = ranked loci strictly between them + 1.
  runs      single linkage in rank space at delta_r <= D; the partition depends on D only; the minimum size labels the runs
            (cluster / below_minimum / single), so the >= 2, >= 3, >= 5 summaries are views of one partition.
  arrays    strict (delta_r = 1) and one-spacer (delta_r <= 2) runs of >= 2 members: descriptors nested in the runs.
  null      NEG control: the ranked loci of each contig are shuffled among the rank positions of that contig (unit labels stay on their
            loci); discovery is rerun in every replicate; ranked members only. DESCRIPTIVE background, no P value.
  POS       recovery of declared known arrays (a table positive_id, copy_id): recovered_exact | recovered_whole_with_extra_members |
            split_over_k | partly_recovered | not_recovered, at every setting.
  crosswalk membership comparison with another cluster table (e.g. `family clusters`): identical | inside_larger_other | other_is_subset |
            split_over_k | partial_overlap | no_cluster_in_other; matched by shared copy ids, never by cluster id.
No setting is chosen: every D x minimum size of the grid is written side by side (lane decisions AD042 / AD043 were open).
Units are whatever the catalogue's unit_ids hold: nothing here assumes that a unit is a family.
Reviewer-proof defaults (PORT_RULES 11): scope line, sampling statement of the null (unit, n, rule, seed), between-ranks members counted
beside ranked ones, the grid side by side, locus confounders of the members with raw and stratified counts and their association.
Coordinates 0-based half-open (bp gap = bases between two members; negative = overlap)."""
import bisect
import collections
import random
import statistics

from . import contract as K
from . import portcommon as PC

__version__ = "0.1.0 (gfcrank 0.1.0, L19 F-C04)"
STRICT_DR, ONESPACER_DR = 1, 2


# --------------------------------------------------------------------------------------------- rank universe
def read_universe(path, hap, id_prefixes=("gene-",), types=("gene",)):
    """GFF3 (1-based closed, converted) records of the given types, or BED (name = gene id, column 6 = strand) -> rows hap, contig,
    start0, end, strand, gene_id"""
    out = []
    gff = path.lower().endswith((".gff", ".gff3"))
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\r\n").split("\t")
            if gff:
                if len(f) < 9 or f[2] not in types:
                    continue
                attrs = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
                gid = attrs.get("ID", "")
                gid = next((gid[len(p):] for p in id_prefixes if p and gid.startswith(p)), gid)
                s0, e = K.from_1based_closed(f[3], f[4])
                out.append(dict(hap=hap, contig=f[0], start0=s0, end=e, strand=f[6], gene_id=gid))
            else:
                if len(f) < 4:
                    raise PC.PortError("%s: BED of the rank universe needs a name column (gene id)" % path)
                out.append(dict(hap=hap, contig=f[0], start0=int(f[1]), end=int(f[2]), strand=f[5] if len(f) > 5 else ".", gene_id=f[3]))
    return out


def _ov(ivs, contig, s, e):
    return [n for c, a, b, n in ivs or () if c == contig and a < e and b > s]


def build_rank_table(genes, lane="universe", excluded=None):
    """one row per locus (a locus listed twice is refused): rank ('' when not ranked), n_ranked_left, ties, overlap / nesting with an earlier
    ranked locus, exclusion. excluded: [(contig, start0, end, name)] 0-based half-open; a locus sharing >= 1 bp is not ranked."""
    by, seen = collections.defaultdict(list), set()
    for g in genes:
        k = (g["hap"], g["gene_id"])
        if k in seen:
            raise PC.PortError("locus listed twice in the rank universe: %s:%s (one row per physical locus, not per transcript)" % k)
        seen.add(k)
        by[(g["hap"], g["contig"])].append(g)
    out = []
    for hc in sorted(by):
        rows = sorted(by[hc], key=lambda g: (int(g["start0"]), int(g["end"]), str(g["gene_id"])))
        starts, prep = collections.Counter(), []
        for g in rows:
            ex = _ov(excluded, g["contig"], int(g["start0"]), int(g["end"]))
            prep.append((g, ex))
            if not ex:
                starts[int(g["start0"])] += 1
        rank, cover_end, cover_id = 0, None, ""
        for g, ex in prep:
            s, e = int(g["start0"]), int(g["end"])
            row = dict(lane=lane, hap=g["hap"], contig=g["contig"], start0=s, end=e, strand=g.get("strand", "."), gene_id=g["gene_id"], rank="",
                       ranked=not ex, not_ranked_reason=("excluded interval: " + ";".join(ex)) if ex else "", n_ranked_left=rank, rank_tie=False,
                       tie_size=0, overlaps_previous_ranked=False, nested_in="")
            if not ex:
                rank += 1
                row.update(rank=rank, tie_size=starts[s], rank_tie=starts[s] > 1)
                if cover_end is not None and s < cover_end:
                    row["overlaps_previous_ranked"] = True
                if cover_end is not None and e <= cover_end and cover_id != g["gene_id"]:
                    row["nested_in"] = cover_id
                if cover_end is None or e > cover_end:
                    cover_end, cover_id = e, g["gene_id"]
            out.append(row)
    return out


class RankIndex:
    def __init__(self, rank_rows):
        self.row, self.keys = {}, collections.defaultdict(list)
        for r in rank_rows:
            self.row[(r["hap"], r["gene_id"])] = r
            if r["ranked"]:
                self.keys[(r["hap"], r["contig"])].append((r["start0"], r["end"], str(r["gene_id"])))
        for v in self.keys.values():
            v.sort()

    def n_ranked(self, hap, contig):
        return len(self.keys.get((hap, contig), ()))

    def position(self, hap, contig, start0, end, gid):
        r = self.row.get((hap, gid))
        if r is not None and r["ranked"] and r["contig"] == contig:
            return dict(rank=r["rank"], left=r["rank"] - 1, basis="ranked", rank_tie=r["rank_tie"], overlaps=bool(r["overlaps_previous_ranked"] or r["nested_in"]))
        why = r["not_ranked_reason"] if r is not None else "not a locus of the rank universe (non-model or recovered copy, or record id not in --genes)"
        if r is not None and r["ranked"]:
            why = "record id is ranked on another contig"
        left = bisect.bisect_left(self.keys.get((hap, contig), []), (int(start0), int(end), str(gid)))
        return dict(rank=None, left=left, basis="between_ranks: " + why, rank_tie=False, overlaps=False)


# --------------------------------------------------------------------------------------------- caller (gfcrank.caller, 0-based)
def position_members(members, index):
    """members of ONE unit on ONE haplotype: copy_id, haplotype, contig, start0, end, strand, record_id"""
    if len({m["haplotype"] for m in members}) > 1:
        raise PC.PortError("members of several haplotypes in one call")
    out = []
    for m in sorted(members, key=lambda m: (m["contig"], int(m["start0"]), int(m["end"]), str(m.get("record_id") or m["copy_id"]))):
        p = index.position(m["haplotype"], m["contig"], int(m["start0"]), int(m["end"]), m.get("record_id") or m["copy_id"])
        d = dict(m, start0=int(m["start0"]), end=int(m["end"]), rank=p["rank"], left=p["left"], rank_basis=p["basis"], rank_tie=p["rank_tie"],
                 overlaps=p["overlaps"])
        d["pos"] = p["rank"] if p["rank"] is not None else p["left"] + 0.5
        out.append(d)
    return out


def consecutive_gaps(pm):
    rows = []
    for i in range(len(pm) - 1):
        a, b = pm[i], pm[i + 1]
        if a["contig"] != b["contig"]:
            continue
        inter = b["left"] - a["left"] - (1 if a["rank"] is not None else 0)
        if inter < 0:
            raise AssertionError("negative number of intervening loci: member order and rank order disagree")
        rows.append(dict(i=i, copy_a=a["copy_id"], copy_b=b["copy_id"], contig=a["contig"], delta_r=inter + 1, intervening_ranked=inter,
                         bp_gap=b["start0"] - a["end"], same_strand=a.get("strand", ".") == b.get("strand", "."),
                         both_ranked=a["rank"] is not None and b["rank"] is not None))
    return rows


def runs(n, link, d):
    out, cur = [], []
    for i in range(n):
        if cur and not (i - 1 in link and link[i - 1]["delta_r"] <= d):
            out.append(cur)
            cur = []
        cur.append(i)
    if cur:
        out.append(cur)
    return out


def _fmt(x):
    return int(x) if float(x).is_integer() else x


def describe_run(pm, link, run, d, min_size, unit, index, excluded):
    ms = [pm[i] for i in run]
    inner = [link[i] for i in run[:-1]]
    n = len(ms)
    hap, contig = ms[0]["haplotype"], ms[0]["contig"]
    s, e = min(m["start0"] for m in ms), max(m["end"] for m in ms)
    inter = sum(g["intervening_ranked"] for g in inner)
    strands = "".join(m.get("strand", ".") or "." for m in ms)
    known = [x for x in strands if x in "+-"]
    sub = {}
    for name, dd in (("strict", STRICT_DR), ("onespacer", ONESPACER_DR)):
        parts, cur = [], [run[0]]
        for i in run[1:]:
            if link[i - 1]["delta_r"] <= dd:
                cur.append(i)
            else:
                parts.append(cur)
                cur = [i]
        parts.append(cur)
        sub[name] = [p for p in parts if len(p) >= 2]
    left, right = link.get(run[0] - 1), link.get(run[-1])
    bflags, rflags = [], []
    for side, m, nxt in (("left", ms[0], left), ("right", ms[-1], right)):
        if m["rank"] is None:
            bflags.append(side + "_edge_member_between_ranks")
        if m["rank_tie"]:
            bflags.append(side + "_edge_member_rank_tie")
        if m["overlaps"]:
            bflags.append(side + "_edge_member_overlaps_another_model")
        if nxt is not None and nxt["delta_r"] == d + 1:
            bflags.append(side + "_next_member_one_rank_beyond_the_rule")
        if nxt is not None and excluded and _ov(excluded, contig, pm[nxt["i"]]["end"], max(pm[nxt["i"] + 1]["start0"], pm[nxt["i"]]["end"] + 1)):
            bflags.append(side + "_excluded_interval_before_next_member")
    if ms[0]["left"] == 0:
        bflags.append("left_edge_at_first_ranked_locus_of_contig")
    if ms[-1]["left"] + (1 if ms[-1]["rank"] is not None else 0) >= index.n_ranked(hap, contig):
        bflags.append("right_edge_at_last_ranked_locus_of_contig")
    if excluded and _ov(excluded, contig, s, e):
        rflags.append("excluded_interval_inside_span")
    if len(sub["onespacer"]) >= 2:
        rflags.append("joins_separate_onespacer_arrays")
    if any(m["rank"] is None for m in ms):
        rflags.append("has_between_ranks_member")
    bp = [g["bp_gap"] for g in inner]
    return dict(cluster_id="RK|%s|%s|%s:%d-%d|dr%d" % (unit, hap, contig, s, e, d), unit_id=unit, haplotype=hap, contig=contig, start0=s, end=e,
                delta_r_max=d, min_size=min_size, kind="cluster" if n >= min_size else "single" if n == 1 else "below_minimum", n_members=n,
                n_ranked_members=sum(1 for m in ms if m["rank"] is not None), n_between_ranks_members=sum(1 for m in ms if m["rank"] is None),
                members=";".join(m["copy_id"] for m in ms), pos_first=_fmt(ms[0]["pos"]), pos_last=_fmt(ms[-1]["pos"]), n_intervening_ranked=inter,
                concentration=round(n / (n + inter), 4), max_internal_delta_r=max((g["delta_r"] for g in inner), default=""),
                bp_gap_median=statistics.median(bp) if bp else "", bp_gap_max=max(bp) if bp else "", n_overlapping_pairs=sum(1 for x in bp if x < 0),
                strand_pattern=strands, strand_major_fraction=round(max(known.count("+"), known.count("-")) / len(known), 4) if known else "",
                n_strand_switches=sum(1 for x, y in zip(known, known[1:]) if x != y), n_strict_arrays=len(sub["strict"]),
                largest_strict_array=max((len(p) for p in sub["strict"]), default=0), n_onespacer_arrays=len(sub["onespacer"]),
                largest_onespacer_array=max((len(p) for p in sub["onespacer"]), default=0), left_next_delta_r=left["delta_r"] if left else "",
                right_next_delta_r=right["delta_r"] if right else "", boundary_flags=";".join(bflags), review_flags=";".join(rflags),
                eligible_recurrence=n >= 3)


CLUSTER_COLS = ["cluster_id", "unit_id", "haplotype", "contig", "start0", "end", "delta_r_max", "min_size", "kind", "n_members", "n_ranked_members",
                "n_between_ranks_members", "members", "pos_first", "pos_last", "n_intervening_ranked", "concentration", "max_internal_delta_r",
                "bp_gap_median", "bp_gap_max", "n_overlapping_pairs", "strand_pattern", "strand_major_fraction", "n_strand_switches", "n_strict_arrays",
                "largest_strict_array", "n_onespacer_arrays", "largest_onespacer_array", "left_next_delta_r", "right_next_delta_r", "boundary_flags",
                "review_flags", "eligible_recurrence"]
MEMBER_COLS = ["unit_id", "copy_id", "haplotype", "contig", "start0", "end", "strand", "rank", "pos", "rank_basis", "delta_r_max", "cluster_id",
               "n_in_run", "order_in_run", "delta_r_previous", "delta_r_next", "strict_array_id", "strict_array_size", "onespacer_array_id",
               "onespacer_array_size"]
GAP_COLS = ["unit_id", "haplotype", "contig", "copy_a", "copy_b", "delta_r", "intervening_ranked", "bp_gap", "same_strand", "both_ranked"]


def call_unit(members, index, d_grid, min_size, unit, excluded=None):
    """-> (runs of every D (labelled with the smallest minimum size), member rows, gap rows); every member exactly once per D"""
    pm = position_members(members, index)
    gaps = consecutive_gaps(pm)
    link = {g["i"]: g for g in gaps}
    arr = {}
    for name, dd in (("strict", STRICT_DR), ("onespacer", ONESPACER_DR)):
        for r in runs(len(pm), link, dd):
            if len(r) >= 2:
                a = [pm[i] for i in r]
                aid = "AR|%s|%s|%s|%s:%d-%d" % (name, unit, a[0]["haplotype"], a[0]["contig"], min(x["start0"] for x in a), max(x["end"] for x in a))
                for i in r:
                    arr[(name, i)] = (aid, len(r))
    cl, mrows = [], []
    for d in d_grid:
        for r in runs(len(pm), link, d):
            c = describe_run(pm, link, r, d, min_size, unit, index, excluded)
            cl.append(c)
            for k, i in enumerate(r):
                m = pm[i]
                mrows.append(dict(unit_id=unit, copy_id=m["copy_id"], haplotype=m["haplotype"], contig=m["contig"], start0=m["start0"], end=m["end"],
                                  strand=m.get("strand", "."), rank="" if m["rank"] is None else m["rank"], pos=_fmt(m["pos"]), rank_basis=m["rank_basis"],
                                  delta_r_max=d, cluster_id=c["cluster_id"], n_in_run=c["n_members"], order_in_run=k + 1,
                                  delta_r_previous=link[i - 1]["delta_r"] if i - 1 in link else "", delta_r_next=link[i]["delta_r"] if i in link else "",
                                  strict_array_id=arr.get(("strict", i), ("", 0))[0], strict_array_size=arr.get(("strict", i), ("", 0))[1],
                                  onespacer_array_id=arr.get(("onespacer", i), ("", 0))[0], onespacer_array_size=arr.get(("onespacer", i), ("", 0))[1]))
    grows = [dict(g, unit_id=unit, haplotype=pm[0]["haplotype"]) for g in gaps]
    return cl, mrows, grows


# --------------------------------------------------------------------------------------------- null (gfcrank.null without numpy)
def sweep_counts(members, d_grid, min_grid, left_of):
    """members: (unit, haplotype, contig, key of the ranked locus); left_of(key) -> ranked loci before it. -> {(d, m): (runs, members)}"""
    by = collections.defaultdict(list)
    for u, h, c, k in members:
        by[(u, h, c)].append(left_of(k))
    out = {(d, m): [0, 0] for d in d_grid for m in min_grid}
    for v in by.values():
        v.sort()
        drs = [b - a for a, b in zip(v, v[1:])]
        for d in d_grid:
            size = 1
            sizes = []
            for x in drs:
                if x <= d:
                    size += 1
                else:
                    sizes.append(size)
                    size = 1
            sizes.append(size)
            for m in min_grid:
                k = [s for s in sizes if s >= m]
                out[(d, m)][0] += len(k)
                out[(d, m)][1] += sum(k)
    return out


def null_sweep(members, rank_rows, d_grid, min_grid, replicates, seed):
    """shuffle the ranked loci of every (haplotype, contig) among its rank positions; labels stay on the loci"""
    rng = random.Random(seed)
    loci = collections.defaultdict(list)
    for r in rank_rows:
        if r["ranked"]:
            loci[(r["hap"], r["contig"])].append((r["hap"], r["gene_id"]))
    res = {k: [] for k in ((d, m) for d in d_grid for m in min_grid)}
    for _ in range(replicates):
        newleft = {}
        for hc, ks in loci.items():
            perm = list(range(len(ks)))
            rng.shuffle(perm)
            for k, p in zip(ks, perm):
                newleft[k] = p
        got = sweep_counts(members, d_grid, min_grid, newleft.__getitem__)
        for k, v in got.items():
            res[k].append(v)
    return res


# --------------------------------------------------------------------------------------------- crosswalk and POS (gfcrank.compare)
def _cls(own, hits, other):
    if not hits:
        return "no_cluster_in_other"
    if len(hits) >= 2:
        return "split_over_%d" % len(hits)
    o = other[hits[0]]
    return "identical" if o == own else "inside_larger_other" if own < o else "other_is_subset" if o < own else "partial_overlap"


def crosswalk(a, b):
    """a, b: lists of (id, set of copy ids). -> rows: one per overlapping pair and per unmatched cluster of either side"""
    where = collections.defaultdict(list)
    for j, (_, s) in enumerate(b):
        for c in s:
            where[c].append(j)
    ha = [sorted({j for c in s for j in where.get(c, [])}) for _, s in a]
    hb = [[] for _ in b]
    for i, hs in enumerate(ha):
        for j in hs:
            hb[j].append(i)
    A, B = [s for _, s in a], [s for _, s in b]
    ca = [_cls(A[i], ha[i], B) for i in range(len(A))]
    cb = [_cls(B[j], hb[j], A) for j in range(len(B))]
    rows = []
    for i, (ida, sa) in enumerate(a):
        for j in ha[i]:
            sh = len(sa & B[j])
            rows.append(dict(id_rank=ida, id_other=b[j][0], n_rank=len(sa), n_other=len(B[j]), n_shared=sh, jaccard=round(sh / len(sa | B[j]), 4),
                             class_rank=ca[i], class_other=cb[j]))
        if not ha[i]:
            rows.append(dict(id_rank=ida, id_other="", n_rank=len(sa), n_other=0, n_shared=0, jaccard=0.0, class_rank=ca[i], class_other=""))
    for j, (idb, sb) in enumerate(b):
        if not hb[j]:
            rows.append(dict(id_rank="", id_other=idb, n_rank=0, n_other=len(sb), n_shared=0, jaccard=0.0, class_rank="", class_other=cb[j]))
    return rows


def pos_recovery(positive, clusters, called=None):
    """positive: set of copy ids of ONE known array; clusters: [(id, set)] of kind cluster; called: copy ids that entered the call (a known copy
    outside them cannot be recovered or missed: not assessed)"""
    miss = sorted(positive - called) if called is not None else []
    if miss:
        return dict(n_positive=len(positive), state="not assessed: %d known copies are not among the called copies" % len(miss), n_clusters_hit="",
                    positives_in_clusters="", best_cluster="", best_cluster_size="", extra_members_in_best="", copies_not_called=";".join(miss))
    hit = sorted(((len(positive & s), cid, s) for cid, s in clusters if positive & s), key=lambda t: (-t[0], t[1]))
    inside = len(positive & set().union(*[s for _, _, s in hit])) if hit else 0
    if not hit:
        state = "not_recovered"
    elif hit[0][0] == len(positive):
        state = "recovered_exact" if len(hit[0][2]) == len(positive) else "recovered_whole_with_extra_members"
    elif inside == len(positive):
        state = "split_over_%d" % len(hit)
    else:
        state = "partly_recovered"
    return dict(n_positive=len(positive), state=state, n_clusters_hit=len(hit), positives_in_clusters=inside, best_cluster=hit[0][1] if hit else "",
                best_cluster_size=len(hit[0][2]) if hit else 0, extra_members_in_best=len(hit[0][2] - positive) if hit else 0, copies_not_called="")


# --------------------------------------------------------------------------------------------- command
def _ints(text, what):
    try:
        v = sorted({int(x) for x in str(text).split(",") if x.strip()})
    except ValueError:
        raise PC.PortError("%s must be a comma list of integers: %r" % (what, text))
    if not v or v[0] < 1:
        raise PC.PortError("%s must hold integers >= 1: %r" % (what, text))
    return v


def _q(xs, q):
    xs = sorted(xs)
    return xs[min(len(xs) - 1, int(q * (len(xs) - 1) + 0.5))] if xs else ""


def cmd_rank_clusters(a):
    from . import family as F
    try:
        cat, _ = F.read_catalogue(a.catalogue)
        d_grid, m_grid = _ints(a.delta_r, "--delta-r"), _ints(a.min_size, "--min-size")
        PC.need_rows(cat, a.catalogue, "catalogue")
        PC.option_range(a, ["null_replicates"], 0)
        uni = PC.parse_hap_paths(a.genes, "--genes")
        if not uni:
            raise PC.PortError("--genes HAP=GFF3|BED is required: it is the rank universe (every gene of the genome)")
        PC.known(uni, {c["haplotype"] for c in cat}, "haplotype of --genes", "the catalogue")
        genes = []
        for h, p in sorted(uni.items()):
            genes += PC.need_rows(read_universe(p, h, tuple(a.id_prefix or ["gene-"]), tuple(a.rank_type or ["gene"])), p, "rank universe (types %s)" % ",".join(a.rank_type or ["gene"]))
        excluded = []
        if a.exclude_intervals:
            for c, v in PC.read_bed_intervals(a.exclude_intervals).items():
                excluded += [(c, s, e, "%s:%d-%d" % (c, s, e)) for s, e in v]
        rank_rows = build_rank_table(genes, "universe", excluded)
        index = RankIndex(rank_rows)
        declared, dcols = PC.declared_confounders(a.confounders)
        known = collections.defaultdict(set)
        if a.known_arrays:
            kr, kc, _, _ = K.read_tsv(a.known_arrays, with_meta=True)
            if "positive_id" not in kc or "copy_id" not in kc:
                raise PC.PortError("%s: known-array table needs positive_id, copy_id" % a.known_arrays)
            PC.need_rows(kr, a.known_arrays, "known-array table")
            PC.unique([(r["positive_id"], r["copy_id"]) for r in kr], a.known_arrays, "known array / copy")
            for r in kr:
                if PC.no_group(r["positive_id"]):
                    raise PC.PortError("%s: known array %r of copy %s is a state text, not an array id" % (a.known_arrays, r["positive_id"], r["copy_id"]))
                known[r["positive_id"]].add(r["copy_id"])
        other = []
        if a.compare:
            orows, ocols, _, _ = K.read_tsv(a.compare, with_meta=True)
            if a.compare_members_col not in ocols or a.compare_id_col not in ocols:
                raise PC.PortError("%s: comparison table needs %s and %s" % (a.compare, a.compare_id_col, a.compare_members_col))
            PC.need_rows(orows, a.compare, "comparison table")
            PC.unique([r[a.compare_id_col] for r in orows], a.compare, "cluster id")
            other = [(r[a.compare_id_col], set(x for x in r[a.compare_members_col].split(a.member_sep) if x)) for r in orows]
        haps_in_universe = set(uni)
        by = collections.defaultdict(list)
        no_universe = 0
        drop = PC.Dropped()
        contigs_ranked = {(r["hap"], r["contig"]) for r in rank_rows}
        no_genes = []
        called = []
        for c in cat:
            if a.eligible_only and c.get("count_eligible", "yes") != "yes":
                drop.add("catalogue", c["copy_id"], "not count-eligible (--eligible-only)")
                continue
            if c["haplotype"] not in haps_in_universe:
                no_universe += 1
                drop.add("catalogue", c["copy_id"], "haplotype %s has no rank universe" % c["haplotype"])
                continue
            us = PC.units_of(c, drop)
            if not us:
                continue
            if (c["haplotype"], c["contig"]) not in contigs_ranked:
                no_genes.append("%s:%s (%s)" % (c["haplotype"], c["contig"], c["copy_id"]))
                drop.add("catalogue", c["copy_id"], "not assessed: no gene of the rank universe on contig %s:%s, ranks unknown there" % (c["haplotype"], c["contig"]))
                continue
            called.append(c)
            for u in us:
                by[(u, c["haplotype"])].append(dict(copy_id=c["copy_id"], haplotype=c["haplotype"], contig=c["contig"], start0=int(c["start0"]),
                                                    end=int(c["end"]), strand=c.get("strand", "."), record_id=c.get(a.rank_id_col, "") or c["copy_id"],
                                                    source=c.get("model_source") or c.get("source", "")))
        if no_genes and not a.skip_contigs_without_genes:
            raise PC.PortError("unknown contig: %d copies lie on a contig without any gene of the rank universe: %s; check the contig names, or give --skip-contigs-without-genes "
                               "(those copies are then listed as not assessed)" % (len(no_genes), PC.short_list(no_genes)))
        PC.unique([(c["haplotype"], c.get(a.rank_id_col, "") or c["copy_id"]) for c in called], a.catalogue, "two copies on one locus: %s" % a.rank_id_col)
        if not by:
            raise PC.PortError("no catalogue copy of a haplotype of the rank universe (%s)" % ", ".join(sorted(uni)))
    except (PC.PortError, F.FamilyError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    called_ids = {c["copy_id"] for c in called}
    for oid, s in other:
        for x in sorted(s - called_ids):
            drop.add("comparison table", "%s / %s" % (oid, x), "member not among the called copies (it still counts in n_other)")
    mn = min(m_grid)
    clusters, members, gaps = [], [], []
    for (u, h) in sorted(by):
        cl, mr, gr = call_unit(by[(u, h)], index, d_grid, mn, u, excluded)
        clusters += cl
        members += mr
        gaps += gr
    # sweep: every D x minimum size, observed beside the null
    ranked_members = []
    for (u, h) in sorted(by):
        for ms in by[(u, h)]:
            r = index.row.get((h, ms["record_id"]))
            if r is not None and r["ranked"] and r["contig"] == ms["contig"]:
                ranked_members.append((u, h, ms["contig"], (h, r["gene_id"])))
    rk = {(r["hap"], r["gene_id"]): r["rank"] - 1 for r in rank_rows if r["ranked"]}
    obs = sweep_counts(ranked_members, d_grid, m_grid, rk.__getitem__)
    nul = null_sweep(ranked_members, rank_rows, d_grid, m_grid, a.null_replicates, a.seed) if a.null_replicates else {}
    n_between = sum(1 for (u, h) in by for ms in by[(u, h)]) - len(ranked_members)
    sweep = []
    for d in d_grid:
        for m in m_grid:
            all_runs = [c for c in clusters if c["delta_r_max"] == d and c["n_members"] >= m]
            row = dict(delta_r_max=d, min_size=m, runs_all_members=len(all_runs), members_in_runs_all=sum(c["n_members"] for c in all_runs),
                       runs_with_between_ranks_member=sum(1 for c in all_runs if c["n_between_ranks_members"]), runs_ranked_only=obs[(d, m)][0],
                       members_in_runs_ranked_only=obs[(d, m)][1])
            if nul:
                xs = [x[0] for x in nul[(d, m)]]
                row.update(null_runs_median=statistics.median(xs), null_runs_95range="%s - %s" % (_q(xs, 0.025), _q(xs, 0.975)),
                           null_replicates_at_or_above_observed=sum(1 for x in xs if x >= obs[(d, m)][0]))
            else:
                row.update(null_runs_median="not assessed: --null-replicates 0", null_runs_95range="", null_replicates_at_or_above_observed="")
            sweep.append(row)
    pos = []
    for pid in sorted(known):
        for d in d_grid:
            for m in m_grid:
                cs = [(c["cluster_id"], set(c["members"].split(";"))) for c in clusters if c["delta_r_max"] == d and c["n_members"] >= m]
                pos.append(dict(positive_id=pid, delta_r_max=d, min_size=m, **pos_recovery(known[pid], cs, called_ids)))
    xw = []
    if other:
        for d in d_grid:
            for m in m_grid:
                cs = [(c["cluster_id"], set(c["members"].split(";"))) for c in clusters if c["delta_r_max"] == d and c["n_members"] >= m]
                for r in crosswalk(cs, other):
                    xw.append(dict(delta_r_max=d, min_size=m, **r))
    # confounders of the members (one row per copy and unit, at the smallest D: clustered or not at every D as columns)
    per_copy = {}
    for m in members:
        k = (m["unit_id"], m["copy_id"])
        r = per_copy.setdefault(k, dict(unit_id=m["unit_id"], copy_id=m["copy_id"], haplotype=m["haplotype"], contig=m["contig"], start0=m["start0"],
                                        end=m["end"], rank_basis="ranked" if m["rank_basis"] == "ranked" else "between ranks"))
        r["in_run_of_%d+_at_dr%d" % (mn, m["delta_r_max"])] = "in run" if int(m["n_in_run"]) >= mn else "not in run"
    crow = list(per_copy.values())
    src = {(c["copy_id"]): c.get("model_source") or c.get("source", "") for c in cat}
    for r in crow:
        r["source"] = src.get(r["copy_id"], "")
    conf = PC.attach_confounders(crow, PC.context_from_args(a, crow), declared, dcols)
    strat, assoc = [], []
    for d in d_grid:
        col = "in_run_of_%d+_at_dr%d" % (mn, d)
        for r in PC.raw_and_stratified(crow, "haplotype", col, conf + ["rank_basis"], a.confounder_bins):
            strat.append(dict(r, setting="delta_r <= %d, >= %d members" % (d, mn)))
        for r in PC.association(crow, col, conf + ["rank_basis"]):
            assoc.append(dict(r, setting="delta_r <= %d, >= %d members" % (d, mn)))
    params = dict(delta_r=d_grid, min_size=m_grid, null_replicates=a.null_replicates, seed=a.seed, rank_type=a.rank_type or ["gene"],
                  id_prefix=a.id_prefix or ["gene-"], rank_id_col=a.rank_id_col, eligible_only=a.eligible_only, skip_contigs_without_genes=a.skip_contigs_without_genes, version=__version__)
    inputs = [a.catalogue] + list(uni.values()) + [x for x in (a.exclude_intervals, a.known_arrays, a.compare, a.confounders, a.sampling) if x]
    S = F.Step(a.out, "rank-clusters", a.guard_config, False, inputs, params)
    S.ask(sorted({m["copy_id"] for m in members}))
    haps = sorted({h for _, h in by})
    head = PC.standard_header(set(haps), a, dcols, [
        "no setting chosen: every delta_r <= D (%s) x minimum size (%s) is written side by side; runs of one D are one partition, the minimum size labels them" % (
            ",".join(map(str, d_grid)), ",".join(map(str, m_grid))),
        "rank universe: %d loci of %s (%s; types %s), %d ranked, %d not ranked (excluded intervals)" % (
            len(rank_rows), ", ".join(sorted(uni)), "record id of a copy = column %s" % a.rank_id_col, ",".join(a.rank_type or ["gene"]),
            sum(1 for r in rank_rows if r["ranked"]), sum(1 for r in rank_rows if not r["ranked"])),
        "members: %d ranked, %d between ranks (not resolved to a ranked locus; counted as members, never as intervening genes); %d catalogue copies of a haplotype without a rank universe (not called)" % (
            len(ranked_members), n_between, no_universe),
        ("null (NEG control) sampling: unit = ranked locus; per (haplotype, contig) the loci are shuffled among the rank positions of that contig, unit labels stay on "
         "their loci; n = %d replicates; seed %d (Python random.Random, Fisher-Yates); ranked members only; descriptive background, no P value" % (a.null_replicates, a.seed))
        if a.null_replicates else "null: not run (--null-replicates 0)",
        "orientation is described (strand pattern, switches), never used for membership; bp gaps are descriptors (bases between members; negative = overlap)",
        "copies on a contig without any gene of the rank universe: %s" % ("--skip-contigs-without-genes was given: %d copies left out as not assessed (%s)" % (len(no_genes), PC.short_list(no_genes) or "none")
                                                                         if a.skip_contigs_without_genes else "none (they stop the run; --skip-contigs-without-genes not given)"), drop.line()])
    S.write("rank_table.tsv", rank_rows, ["lane", "hap", "contig", "start0", "end", "strand", "gene_id", "rank", "ranked", "not_ranked_reason", "n_ranked_left",
                                          "rank_tie", "tie_size", "overlaps_previous_ranked", "nested_in"], head)
    S.write("rank_clusters.tsv", clusters, CLUSTER_COLS, head)
    S.write("rank_members.tsv", members, MEMBER_COLS, head)
    S.write("rank_gaps.tsv", gaps, GAP_COLS, head)
    S.write("rank_sweep.tsv", sweep, ["delta_r_max", "min_size", "runs_all_members", "members_in_runs_all", "runs_with_between_ranks_member", "runs_ranked_only",
                                      "members_in_runs_ranked_only", "null_runs_median", "null_runs_95range", "null_replicates_at_or_above_observed"], head)
    if known:
        S.write("rank_pos_recovery.tsv", pos, ["positive_id", "delta_r_max", "min_size", "n_positive", "state", "n_clusters_hit", "positives_in_clusters",
                                               "best_cluster", "best_cluster_size", "extra_members_in_best", "copies_not_called"], head + ["POS control: declared known arrays (%s)" % a.known_arrays])
    if other:
        S.write("rank_crosswalk.tsv", xw, ["delta_r_max", "min_size", "id_rank", "id_other", "n_rank", "n_other", "n_shared", "jaccard", "class_rank", "class_other"],
                head + ["other call: %s; matched by shared copy ids, never by cluster id" % a.compare])
    S.write("rank_stratified.tsv", strat, ["setting"] + PC.RS_COLS, head + ["raw row = confounder '(raw)'; the same counts within every stratum of every confounder beside it"])
    drop.write(S, "rank", head)
    S.write("rank_confounder_association.tsv", assoc, ["setting"] + PC.ASSOC_COLS, head + ["descriptive association of 'in run' with each confounder; no test"])
    S.finish()
    print("rank-clusters: %d units x haplotypes; %d settings; %d run rows" % (len(by), len(d_grid) * len(m_grid), len(clusters)))
    return 0


def add_commands(sub, common):
    s = common(sub.add_parser("rank-clusters", help="rank-first clusters and tandem arrays per unit over a grid of delta_r and minimum sizes, null, POS, crosswalk (port of L19)"))
    s.add_argument("--catalogue", required=True, help="catalogue.tsv of `family catalogue` (copy_id, haplotype, unit_ids, contig, start0, end, strand)")
    s.add_argument("--rank-id-col", default="record_id", help="catalogue column holding the id of the copy's locus in the rank universe (default record_id)")
    s.add_argument("--rank-type", action="append", help="GFF3 feature type(s) ranked (default gene)")
    s.add_argument("--id-prefix", action="append", help="prefix of the GFF3 ID that is not part of the record id (default gene-)")
    s.add_argument("--delta-r", default="1,2,3,6,11,21", help="grid of delta_r <= D (comma list); every value written")
    s.add_argument("--min-size", default="2,3,5", help="grid of minimum run sizes (comma list); every value written")
    s.add_argument("--exclude-intervals", default="", help="BED of excluded assembly intervals: loci there are not ranked")
    s.add_argument("--eligible-only", action="store_true", help="only catalogue rows with count_eligible = yes")
    s.add_argument("--skip-contigs-without-genes", action="store_true", help="copies on a contig without any gene of the rank universe are listed as not assessed (default: refused by name)")
    s.add_argument("--null-replicates", type=int, default=20, help="NEG control replicates (0 = none; the lane used 200)")
    s.add_argument("--seed", type=int, default=20261130)
    s.add_argument("--known-arrays", default="", help="POS control: table positive_id, copy_id of declared known arrays")
    s.add_argument("--compare", default="", help="another cluster table to crosswalk with (e.g. clusters.tsv of `family clusters`)")
    s.add_argument("--compare-id-col", default="cluster_id")
    s.add_argument("--compare-members-col", default="members")
    s.add_argument("--member-sep", default=";")
    PC.add_context_args(s)
    s.set_defaults(func=cmd_rank_clusters, guarded_by_step=True)
    return [s]
