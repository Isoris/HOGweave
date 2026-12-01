"""Rank-first cluster and tandem-array caller (file 13, sections 3 and 4).

Vocabulary
  group     one declared membership set (a family label, an orthogroup, ...). Universes are never mixed: one call per group.
  delta_r   between two consecutive members of a group on one chromosome = (ranked loci strictly between them) + 1.
            For two ranked members this is r_next - r_current. A member without a rank (non-model copy, locus outside the
            rank lane) sits between ranks: it is counted as a member, never as an intervening gene, and shifts no rank.
  cluster   single linkage in rank space: consecutive members with delta_r <= delta_r_max. The partition depends only on
            delta_r_max; the minimum size is a label on the runs (kind = cluster / below_minimum / single), so the broad 2+
            catalogue and the >= 3 / >= 5 summaries are views of ONE partition.
  arrays    strict (delta_r = 1) and one-spacer (delta_r <= 2) runs of >= 2 members: positional descriptors nested in clusters.
Orientation is described (strand pattern, switches), never used as a membership criterion. bp gaps are descriptors.
"""
import statistics
from .ranks import overlapping_intervals
from .settings import DEFAULTS


def _mkey(m):
    return (m["chrom"], int(m["start"]), int(m["end"]), str(m.get("rank_gene_id") or m.get("gene_id") or m["copy_id"]))


def position_members(members, index):
    """members: dicts with copy_id, hap, chrom, start, end, strand [, rank_gene_id = id of the locus in the rank universe,
    default copy_id]. All of ONE group and ONE haplotype. Returns them sorted along the chromosomes with their position."""
    haps = {m["hap"] for m in members}
    if len(haps) > 1:
        raise ValueError(f"members of several haplotypes in one call: {sorted(haps)}")
    ids = [m["copy_id"] for m in members]
    if len(set(ids)) != len(ids):
        raise ValueError("a copy is listed twice in one group")
    out = []
    for m in sorted(members, key=_mkey):
        p = index.position(dict(m, gene_id=m.get("rank_gene_id") or m.get("gene_id") or m["copy_id"]))
        d = dict(m)
        d.update(start=int(m["start"]), end=int(m["end"]), rank=p["rank"], left=p["left"], rank_basis=p["basis"],
                 rank_tie=p["rank_tie"], overlaps_previous_ranked=p["overlaps_previous_ranked"], nested_in=p["nested_in"],
                 pos=p["rank"] if p["rank"] is not None else p["left"] + 0.5)
        out.append(d)
    return out


def consecutive_gaps(pm):
    """one row per pair of consecutive members on the same chromosome (pm = output of position_members).
    delta_r, intervening_ranked = delta_r - 1, signed bp gap (start_b - end_a - 1; negative = the two loci overlap)."""
    rows = []
    for i in range(len(pm) - 1):
        a, b = pm[i], pm[i + 1]
        if a["chrom"] != b["chrom"]:
            continue
        inter = b["left"] - a["left"] - (1 if a["rank"] is not None else 0)
        if inter < 0:
            raise AssertionError("negative number of intervening loci: member order and rank order disagree")
        rows.append(dict(i=i, hap=a["hap"], chrom=a["chrom"], copy_a=a["copy_id"], copy_b=b["copy_id"], pos_a=a["pos"], pos_b=b["pos"],
                         delta_r=inter + 1, intervening_ranked=inter, bp_gap=b["start"] - a["end"] - 1,
                         span_bp=max(a["end"], b["end"]) - a["start"] + 1, strand_a=a.get("strand", "."), strand_b=b.get("strand", "."),
                         same_strand=a.get("strand", ".") == b.get("strand", "."),
                         both_ranked=a["rank"] is not None and b["rank"] is not None,
                         rank_tie=bool(a["rank_tie"] or b["rank_tie"])))
    return rows


def runs(pm, gaps, delta_r_max):
    """partition of the positioned members into runs: lists of indices into pm (every member exactly once)"""
    link = {g["i"]: g["delta_r"] for g in gaps}
    out, cur = [], []
    for i in range(len(pm)):
        if cur and not (i - 1 in link and link[i - 1] <= delta_r_max):
            out.append(cur)
            cur = []
        cur.append(i)
    if cur:
        out.append(cur)
    return out


def _fmt(x):
    return int(x) if float(x).is_integer() else x


def cluster_id(universe, group, hap, chrom, start, end, delta_r_max):
    """ids are built from coordinates and the rule, never from a running number (lanes can only be joined by membership / overlap)"""
    return f"RK|{universe}|{group}|{hap}|{chrom}:{start}-{end}|dr{delta_r_max}"


def describe_run(pm, gaps, run, delta_r_max, min_size, universe="", group="", index=None, excluded_intervals=None,
                 bp_outlier=None, settings=None):
    """descriptors, boundary fields and review flags of one run (cluster, below-minimum run or single copy)"""
    S = settings or DEFAULTS
    link = {g["i"]: g for g in gaps}
    ms = [pm[i] for i in run]
    inner = [link[i] for i in run[:-1]]
    n = len(ms)
    start, end = min(m["start"] for m in ms), max(m["end"] for m in ms)
    hap, chrom = ms[0]["hap"], ms[0]["chrom"]
    inter = sum(g["intervening_ranked"] for g in inner)
    strands = "".join(m.get("strand", ".") or "." for m in ms)
    known = [s for s in strands if s in "+-"]
    sub = {}
    for name, d in (("strict", S["strict_delta_r"]), ("onespacer", S["onespacer_delta_r"])):
        parts, cur = [], [run[0]]
        for i in run[1:]:
            if link[i - 1]["delta_r"] <= d:
                cur.append(i)
            else:
                parts.append(cur)
                cur = [i]
        parts.append(cur)
        sub[name] = [p for p in parts if len(p) >= 2]
    left = link.get(run[0] - 1)
    right = link.get(run[-1])
    bflags, rflags = [], []
    for side, m, nxt in (("left", ms[0], left), ("right", ms[-1], right)):
        if m["rank"] is None:
            bflags.append(f"{side}_edge_member_between_ranks")
        if m["rank_tie"]:
            bflags.append(f"{side}_edge_member_rank_tie")
        if m["overlaps_previous_ranked"] or m["nested_in"]:
            bflags.append(f"{side}_edge_member_overlaps_another_model")
        if nxt is not None and nxt["delta_r"] == delta_r_max + 1:
            bflags.append(f"{side}_next_member_one_rank_beyond_the_rule")
        if nxt is not None and excluded_intervals:
            a, b = (pm[nxt["i"]], pm[nxt["i"] + 1])
            if overlapping_intervals(excluded_intervals, chrom, a["end"], b["start"]):
                bflags.append(f"{side}_excluded_interval_before_next_member")
    if index is not None:
        if ms[0]["left"] == 0:
            bflags.append("left_edge_at_first_ranked_locus_of_chromosome")
        if ms[-1]["left"] + (1 if ms[-1]["rank"] is not None else 0) >= index.n_ranked(hap, chrom):
            bflags.append("right_edge_at_last_ranked_locus_of_chromosome")
    if excluded_intervals and overlapping_intervals(excluded_intervals, chrom, start, end):
        rflags.append("excluded_interval_inside_span")
    if len(sub["onespacer"]) >= 2:
        rflags.append("joins_separate_onespacer_arrays")
    if bp_outlier is not None:
        if any(bp_outlier(hap, g["delta_r"], g["bp_gap"]) for g in inner):
            rflags.append("bp_gap_outlier")
    if any(m["rank"] is None for m in ms):
        rflags.append("has_between_ranks_member")
    bp = [g["bp_gap"] for g in inner]
    return dict(
        cluster_id=cluster_id(universe, group, hap, chrom, start, end, delta_r_max), universe=universe, group=group, hap=hap, chrom=chrom,
        start=start, end=end, span_bp=end - start + 1, delta_r_max=delta_r_max, min_size=min_size,
        kind="cluster" if n >= min_size else "single" if n == 1 else "below_minimum", n_members=n,
        copy_ids=[m["copy_id"] for m in ms], pos_first=_fmt(ms[0]["pos"]), pos_last=_fmt(ms[-1]["pos"]),
        n_intervening_ranked=inter, rank_span=sum(1 for m in ms if m["rank"] is not None) + inter,
        concentration=round(n / (n + inter), 4), max_internal_delta_r=max((g["delta_r"] for g in inner), default=""),
        internal_delta_r=[g["delta_r"] for g in inner],
        bp_gap_median=statistics.median(bp) if bp else "", bp_gap_max=max(bp) if bp else "", n_overlapping_pairs=sum(1 for x in bp if x < 0),
        strand_pattern=strands, strand_major_fraction=round(max(known.count("+"), known.count("-")) / len(known), 4) if known else "",
        n_strand_switches=sum(1 for a, b in zip(known, known[1:]) if a != b),
        n_strict_arrays=len(sub["strict"]), largest_strict_array=max((len(p) for p in sub["strict"]), default=0),
        members_in_strict_arrays=sum(len(p) for p in sub["strict"]),
        n_onespacer_arrays=len(sub["onespacer"]), largest_onespacer_array=max((len(p) for p in sub["onespacer"]), default=0),
        members_in_onespacer_arrays=sum(len(p) for p in sub["onespacer"]),
        n_between_ranks_members=sum(1 for m in ms if m["rank"] is None), n_rank_tie_members=sum(1 for m in ms if m["rank_tie"]),
        left_next_delta_r=left["delta_r"] if left else "", right_next_delta_r=right["delta_r"] if right else "",
        left_next_bp_gap=left["bp_gap"] if left else "", right_next_bp_gap=right["bp_gap"] if right else "",
        boundary_flags=bflags, review_flags=rflags,
        eligible_recurrence=n >= 3,     # file 13, section 3: a pair can be tandem but cannot establish higher-order recurrence
    )


def call_clusters(members, index, delta_r_max, min_size=2, universe="", group="", excluded_intervals=None, bp_outlier=None,
                  settings=None, prepared=None):
    """Rank-first call of ONE group on ONE haplotype. Every member is placed exactly once.
    -> dict(clusters = [describe_run rows, all kinds], members = one row per member, gaps = consecutive_gaps rows)
    prepared = (pm, gaps) from an earlier call, to sweep delta_r_max without repositioning."""
    S = settings or DEFAULTS
    pm, gaps = prepared if prepared else (lambda p: (p, consecutive_gaps(p)))(position_members(members, index))
    link = {g["i"]: g for g in gaps}
    clusters, mrows = [], []
    arr = {}
    for name, d in (("strict", S["strict_delta_r"]), ("onespacer", S["onespacer_delta_r"])):
        for r in runs(pm, gaps, d):
            if len(r) >= 2:
                a = [pm[i] for i in r]
                aid = f"AR|{name}|{universe}|{group}|{a[0]['hap']}|{a[0]['chrom']}:{min(x['start'] for x in a)}-{max(x['end'] for x in a)}"
                for i in r:
                    arr[(name, i)] = (aid, len(r))
    for r in runs(pm, gaps, delta_r_max):
        c = describe_run(pm, gaps, r, delta_r_max, min_size, universe, group, index, excluded_intervals, bp_outlier, S)
        clusters.append(c)
        for k, i in enumerate(r):
            m = pm[i]
            mrows.append(dict(universe=universe, group=group, copy_id=m["copy_id"], hap=m["hap"], chrom=m["chrom"], start=m["start"], end=m["end"],
                              strand=m.get("strand", "."), rank="" if m["rank"] is None else m["rank"], pos=_fmt(m["pos"]), rank_basis=m["rank_basis"],
                              rank_tie=m["rank_tie"], overlaps_another_model=bool(m["overlaps_previous_ranked"] or m["nested_in"]),
                              delta_r_max=delta_r_max, cluster_id=c["cluster_id"], cluster_kind=c["kind"], n_in_cluster=c["n_members"],
                              order_in_cluster=k + 1, delta_r_previous=link[i - 1]["delta_r"] if i - 1 in link else "",
                              delta_r_next=link[i]["delta_r"] if i in link else "",
                              strict_array_id=arr.get(("strict", i), ("", 0))[0], strict_array_size=arr.get(("strict", i), ("", 0))[1],
                              onespacer_array_id=arr.get(("onespacer", i), ("", 0))[0], onespacer_array_size=arr.get(("onespacer", i), ("", 0))[1],
                              dispersed=c["n_members"] == 1))
    return dict(clusters=clusters, members=mrows, gaps=gaps, positioned=pm)


def legacy_gap_clusters(members, max_gap_bp, min_members, max_intervening=None, index=None):
    """Legacy bp-gap rule (comparison lanes only): M047 = (500 kb, no rank condition, >= 3); M048 = (250 kb, 0 intervening
    ranked genes, >= 4). Same linkage as gfcgraph.views.gap_rule_caller (gap from the running maximum end).
    -> list of runs (lists of copy ids), every member once; the caller filters by size."""
    pm = position_members(members, index) if index is not None else sorted((dict(m, start=int(m["start"]), end=int(m["end"])) for m in members), key=_mkey)
    gaps = {g["i"]: g for g in consecutive_gaps(pm)} if index is not None else {}
    if max_intervening is not None and index is None:
        raise ValueError("max_intervening needs a rank index")
    out, cur, cur_end, chrom = [], [], None, None
    for i, m in enumerate(pm):
        brk = bool(cur) and (m["chrom"] != chrom or m["start"] - cur_end - 1 > max_gap_bp
                             or (max_intervening is not None and gaps[i - 1]["intervening_ranked"] > max_intervening))
        if brk:
            out.append(cur)
            cur = []
        cur.append(m)
        chrom = m["chrom"]
        cur_end = max(cur_end, m["end"]) if len(cur) > 1 else m["end"]
    if cur:
        out.append(cur)
    return [dict(copy_ids=[m["copy_id"] for m in g], hap=g[0]["hap"], chrom=g[0]["chrom"], start=min(m["start"] for m in g),
                 end=max(m["end"] for m in g), n_members=len(g),
                 kind="cluster" if len(g) >= min_members else "single" if len(g) == 1 else "below_minimum") for g in out]


def rank_locus_caller(index, delta_r_max, min_members, universe="view"):
    """Plug for gfcgraph.views.build_view(graph, View(..., locus_source='caller'), locus_caller=<this>).
    index: RankIndex whose gene ids are the graph copy ids (see plug.rank_index_from_graph).
    Returns a function (members, group, hap) -> [{copy_ids, kind, attrs}] that places each member exactly once."""
    def call(members, group, hap):
        res = call_clusters(members, index, delta_r_max, min_members, universe=universe, group=str(group))
        keep = ("delta_r_max", "pos_first", "pos_last", "n_intervening_ranked", "concentration", "max_internal_delta_r", "strand_pattern",
                "n_strict_arrays", "largest_strict_array", "n_onespacer_arrays", "largest_onespacer_array", "left_next_delta_r",
                "right_next_delta_r", "boundary_flags", "review_flags")
        return [dict(copy_ids=c["copy_ids"], kind=c["kind"], attrs=dict({k: c[k] for k in keep}, rule="rank_first", rank_lane=index.lane))
                for c in res["clusters"]]
    return call
