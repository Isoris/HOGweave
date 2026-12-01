"""Chromosome-wide gene rank (file 13, section 3, first bullet).

The rank universe is a set of physical loci (one row per locus, never per transcript), ranked per (hap, chrom) in the order
(start, end, gene_id). A "rank lane" names which loci are ranked (original = all, or a QC-filtered subset); a locus outside
the lane, an excluded locus and a non-model copy keep their coordinates but get NO rank: they are positioned between ranks
(see RankIndex.position), so adding them never shifts the rank of another gene.
"""
import bisect


def sort_key(r):
    return (int(r["start"]), int(r["end"]), str(r["gene_id"]))


def overlapping_intervals(intervals, chrom, start, end):
    """names of the excluded intervals (chrom, start, end, name; 1-based closed) sharing >= 1 bp with start-end"""
    return [n for c, s, e, n in intervals or [] if c == chrom and min(int(e), int(end)) >= max(int(s), int(start))]


def build_rank_table(genes, lane="original", keep=None, excluded_intervals=None, annotation_version=""):
    """genes: iterable of dicts with hap, chrom, start, end, strand, gene_id [, flags]. One row per physical locus.
    keep: None (rank every locus) or function(gene) -> "" (ranked) | reason text (not ranked in this lane).
    excluded_intervals: [(chrom, start, end, name)], 1-based closed; a locus sharing >= 1 bp is excluded and not ranked.
    Returns one row per input locus, sorted by hap, chrom, start, end, gene_id:
      lane, hap, chrom, start, end, strand, gene_id, rank ('' when not ranked), ranked, not_ranked_reason, n_ranked_left,
      rank_tie (another ranked locus has the same start), tie_size, overlaps_previous_ranked, nested_in, excluded,
      exclusion_names, annotation_version, flags."""
    by = {}
    seen = set()
    for g in genes:
        k = (g["hap"], g["gene_id"])
        if k in seen:
            raise ValueError(f"locus listed twice in the rank universe: {k} (one row per physical locus, not per transcript)")
        seen.add(k)
        by.setdefault((g["hap"], g["chrom"]), []).append(g)
    out = []
    for hc in sorted(by):
        rows = sorted(by[hc], key=sort_key)
        starts = {}
        prep = []
        for g in rows:
            ex = overlapping_intervals(excluded_intervals, g["chrom"], g["start"], g["end"])
            why = "excluded assembly interval: " + ";".join(ex) if ex else (keep(g) if keep else "")
            prep.append((g, ex, why))
            if not why:
                starts[int(g["start"])] = starts.get(int(g["start"]), 0) + 1
        rank = 0
        cover_end = None
        cover_id = ""
        for g, ex, why in prep:
            s, e = int(g["start"]), int(g["end"])
            row = dict(lane=lane, hap=g["hap"], chrom=g["chrom"], start=s, end=e, strand=g.get("strand", "."), gene_id=g["gene_id"],
                       rank="", ranked=not why, not_ranked_reason=why, n_ranked_left=rank, rank_tie=False, tie_size=0,
                       overlaps_previous_ranked=False, nested_in="", excluded=bool(ex), exclusion_names=ex,
                       annotation_version=annotation_version, flags=list(g.get("flags", [])))
            if not why:
                rank += 1
                row["rank"] = rank
                row["tie_size"] = starts[s]
                row["rank_tie"] = starts[s] > 1
                if cover_end is not None and s <= cover_end:        # shares >= 1 bp with an earlier ranked locus (not only the one before)
                    row["overlaps_previous_ranked"] = True
                if cover_end is not None and e <= cover_end and cover_id != g["gene_id"]:
                    row["nested_in"] = cover_id
                if cover_end is None or e > cover_end:
                    cover_end, cover_id = e, g["gene_id"]
            out.append(row)
    return out


class RankIndex:
    """Lookup over a rank table: rank of a ranked locus, and the between-ranks position of any interval."""

    def __init__(self, rank_rows):
        self.lane = rank_rows[0]["lane"] if rank_rows else ""
        self.row = {}
        self.keys = {}
        self.n = {}
        for r in rank_rows:
            self.row[(r["hap"], r["gene_id"])] = r
            if r["ranked"]:
                self.keys.setdefault((r["hap"], r["chrom"]), []).append(sort_key(r))
        for k, v in self.keys.items():
            v.sort()
            self.n[k] = len(v)

    def n_ranked(self, hap, chrom):
        return self.n.get((hap, chrom), 0)

    def position(self, m):
        """m: dict with hap, chrom, start, end and gene_id or copy_id [, rank_gene_id].
        -> dict(rank, left, basis, rank_tie, overlaps_previous_ranked, nested_in)
        rank: the chromosome-wide rank when the copy IS a ranked locus of the lane, else None.
        left: number of ranked loci of the chromosome that sort before the copy (rank - 1 for a ranked locus).
        basis: 'ranked' or 'between_ranks: <why the copy has no rank>'."""
        gid = m.get("rank_gene_id") or m.get("gene_id") or m.get("copy_id")
        r = self.row.get((m["hap"], gid))
        if r is not None and r["ranked"] and r["chrom"] == m["chrom"]:
            return dict(rank=r["rank"], left=r["rank"] - 1, basis="ranked", rank_tie=r["rank_tie"],
                        overlaps_previous_ranked=r["overlaps_previous_ranked"], nested_in=r["nested_in"])
        why = r["not_ranked_reason"] if r is not None else "not a locus of the rank universe (non-model or recovered copy)"
        ks = self.keys.get((m["hap"], m["chrom"]), [])
        left = bisect.bisect_left(ks, (int(m["start"]), int(m["end"]), str(gid)))
        return dict(rank=None, left=left, basis="between_ranks: " + why, rank_tie=False, overlaps_previous_ranked=False, nested_in="")
