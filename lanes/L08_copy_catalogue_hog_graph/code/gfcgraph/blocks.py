"""blocks: per-sequence block occupancy of a tree alignment and the flag column 'fragment_flag_PROPOSAL' (named 'fragment model' in 0.7.2) (0.7.2, lane L58, after the
L56 length-bias audit: gene models that cover only the N-terminal or only the C-terminal part of the alignment drive some
group separations). A DESCRIPTION of every tree input; nothing is filtered on it and no tree input changes.

Rule (PROPOSAL; two thresholds reported, none chosen):
  residue share      = residues of the sequence in the alignment / residues of the longest sequence of the SAME alignment
  fragment at t      = residue share < t, for t = 0.50 and t = 0.60 (the two thresholds of L56 add-on A3)
  blocks             = the alignment columns cut into equal parts: 2 halves (N, C) and 4 quarters (Q1..Q4)
  block occupancy    = residues of the sequence in the block / columns of the block
  part               = 'N-terminal only' when the LAST quarter is empty (occupancy < empty_below, default 0.10) and the first
                       quarter is not; 'C-terminal only' the other way round; 'both ends' otherwise; 'no residues' for an
                       empty row. The two terminal quarters are used, not the halves: with halves a sequence that ends a
                       little after the middle column is called 'both' (checked on TRIM_S06 against the L56 audit, where
                       the hand-set N-block ends at column 280 of 496: halves agree for 18 of 23 sequences, terminal
                       quarters for 23 of 23)
  fragment model     = 'no' | 'N-terminal only' | 'C-terminal only' | 'short, both ends', followed by the thresholds at
                       which the sequence is a fragment, e.g. 'C-terminal only (t 0.50; t 0.60)'. A sequence that is a
                       fragment at neither threshold is 'no' whatever its part (the part stays in its own column).
Equal-width blocks are position classes of THIS alignment, not domains: a domain boundary is not looked for.
"""
import csv, os

THRESHOLDS = (0.50, 0.60); EMPTY_BELOW = 0.10
COLUMNS = ["family", "subset_id", "job", "leaf_id", "seq_id", "copy_id", "species", "tier", "alignment_columns", "residues_in_alignment", "gap_share", "first_col", "last_col",
           "longest_residues_in_alignment", "residue_share_of_longest", "N_half_occupancy", "C_half_occupancy", "Q1_occupancy", "Q2_occupancy", "Q3_occupancy", "Q4_occupancy", "part",
           "fragment_at_t0.50", "fragment_at_t0.60", "fragment_flag_PROPOSAL"]


def read_fasta(path):
    out, k = {}, None
    with open(path, encoding="utf-8") as f:
        for l in f:
            if l.startswith(">"):
                k = l[1:].split()[0]; out[k] = []
            elif k:
                out[k].append(l.strip())
    return {k: "".join(v) for k, v in out.items()}


def block_occupancy(aln, thresholds=THRESHOLDS, empty_below=EMPTY_BELOW):
    """aln: {leaf id: aligned sequence} (equal lengths; '-' or '.' = gap). -> list of dict, one per sequence (input order)."""
    if not aln:
        return []
    L = {len(s) for s in aln.values()}
    if len(L) != 1:
        raise ValueError(f"not an alignment: sequence lengths {sorted(L)[:5]}")
    n = L.pop(); res = {k: [i for i, c in enumerate(s) if c not in "-."] for k, s in aln.items()}; longest = max((len(v) for v in res.values()), default=0)
    def occ(ix, lo, hi):
        return round(sum(1 for i in ix if lo <= i < hi) / (hi - lo), 3) if hi > lo else 0.0
    h = n // 2; q = [round(n * k / 4) for k in range(5)]; rows = []
    for k, ix in res.items():
        share = len(ix) / longest if longest else 0.0; nh, ch = occ(ix, 0, h), occ(ix, h, n)
        q1, q4 = occ(ix, q[0], q[1]), occ(ix, q[3], q[4])
        part = "no residues" if not ix else "N-terminal only" if q4 < empty_below <= q1 else "C-terminal only" if q1 < empty_below <= q4 else "both ends"
        fr = [t for t in thresholds if share < t]
        r = dict(leaf_id=k, alignment_columns=n, residues_in_alignment=len(ix), gap_share=round(1 - len(ix) / n, 3) if n else "", first_col=ix[0] + 1 if ix else "", last_col=ix[-1] + 1 if ix else "",
                 longest_residues_in_alignment=longest, residue_share_of_longest=round(share, 3), N_half_occupancy=nh, C_half_occupancy=ch, part=part)
        for i in range(4):
            r[f"Q{i + 1}_occupancy"] = occ(ix, q[i], q[i + 1])
        for t in thresholds:
            r[f"fragment_at_t{t:.2f}"] = share < t
        r["fragment_flag_PROPOSAL"] = "no" if not fr else ("short, both ends" if part == "both ends" else part) + " (" + "; ".join(f"t {t:.2f}" for t in fr) + ")"
        rows.append(r)
    return rows


def write_table(path, rows, comment=""):
    cols = COLUMNS + sorted({k for r in rows for k in r} - set(COLUMNS))
    with open(path, "w", encoding="utf-8", newline="") as f:
        f.write("# Per-sequence block occupancy of the trimmed tree alignment and the flag column 'fragment_flag_PROPOSAL' (named 'fragment model' in 0.7.2) (gfcgraph.blocks; PROPOSAL rule, thresholds 0.50 and 0.60 both reported, none chosen). "
                "Residue share = residues / residues of the longest sequence of the same alignment; halves and quarters = equal-width column blocks of this alignment (not domains). "
                "NOT a filter: every row is a tree input as it was aligned. The column fragment_flag_PROPOSAL is a PROPOSAL flag, not a classification of gene models: its part rule (terminal quarters) was FITTED ON ONE SUBSET (TRIM_S06, L56 audit: 23 of 23) and is NOT VALIDATED. "
                "Verifier comparison on three other subsets (L58 verifier Y06): fragment calls agree with 'unaligned protein length < t x median length of the subset' for TRIM_S02 153 of 153 and TRIM_S07 31 of 31 at both thresholds, CTL_S02 75 of 76 (t 0.50) and 71 of 76 (t 0.60; residues lost to trimming); "
                "the part call disagrees with the domain content in 2 of 3 checkable TRIM_S02 rows ('N-terminal only' rows that carry PRY / SPRY). " + comment + "\n")
        w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "") for c in cols])
    return path


def family_table(family, jobs, leaf_map_rows, out_path):
    """jobs: [(job name, subset id, path of the trimmed alignment FASTA)]; leaf_map_rows: rows of <FAM>_subset_leaf_map.tsv.
    -> (path, n rows, jobs without an alignment). One row per sequence and job."""
    lm = {(r["subset_id"], r["leaf_id"]): r for r in leaf_map_rows}; rows = []; missing = []
    for jb in jobs:
        job, sid, p = jb[:3]; reuse = jb[3] if len(jb) > 3 else ""      # 0.7.5 (F5): optional 4th element = the job whose alignment this label reuses
        if not os.path.exists(p):
            missing.append(job); continue
        for r in block_occupancy(read_fasta(p)):
            m = lm.get((sid, r["leaf_id"]), {})
            r.update(family=family, subset_id=sid, job=job, seq_id=m.get("seq_id", ""), copy_id=m.get("copy_id", ""), species=m.get("species", ""), tier=m.get("tier", ""))
            if reuse:                               # the column reuse_of exists only in a table that holds such a row (write_table appends extra keys)
                r["reuse_of"] = reuse
            rows.append(r)
    write_table(out_path, rows, f"Family {family}; {len(jobs) - len(missing)} alignments; jobs without an alignment file: {', '.join(missing) or 'none'}.")
    return out_path, len(rows), missing
