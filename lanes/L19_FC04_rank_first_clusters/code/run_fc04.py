#!/usr/bin/env python
"""run_fc04: rank-first sweep, controls, legacy crosswalk and the 8 output tables of file 13 (order F-C04, lane L19).

  python -B run_fc04.py                 no argument: inputs auto-resolved (defaults below, overridden by config/paths.json), all steps
  python -B run_fc04.py --measure       time the slowest step on a sample and print the projected wall time; writes nothing
  python -B run_fc04.py --replicates N  null replicates (default: settings null_replicates)

Universe: PRE-FREEZE. LiftOn protein-coding loci of annotation v1.0 as tabulated by W33 (genes_all.tsv), coordinates of
fClaHyb v1.0.2; loci inside the two masked LG15 intervals are excluded. The frozen member universe is a separate gate (G1).
No primary rule is chosen here (AD042 / AD043 open): every setting of the grid is reported.
"""
import argparse, collections, json, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np, pandas as pd
import gfcrank as R
from gfcrank import null as NU

DATE = "2026-11-30"
LANE = os.path.dirname(HERE)
RES = os.path.join(LANE, "RESULTS")
BIG = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L19_FC04_rank"
W33 = r"F:\data\manuscript_ready\_worklines_2026-11-26\W33_family_graph_resolutions\work"
PATHS = {
    "genes": W33 + r"\genes_all.tsv",
    "membership": W33 + r"\membership_genome.tsv",
    "units": W33 + r"\units_per_row.tsv",
    "m047_w33": W33 + r"\clusters_all.tsv",
    "te_domains": W33 + r"\te_domain_accessions.tsv",
    "w32_clusters": r"F:\data\manuscript_ready\_worklines_2026-11-26\W32_GENESPACE_all_clusters\RESULTS\W32_clusters_all_2026-11-27.tsv",
    "w38_members": r"F:\data\manuscript_ready\_worklines_2026-11-26\W38_cluster_member_funnel\RESULTS\W38_members_final_2026-11-28.tsv",
    "genespace_combbed": r"D:\worklines_2026-11-27\W32\genespace_run\results\combBed.txt",
    "mask_bed": r"D:\fClaHyb_v1.0.2_2026-11-29\MASK_INTERVALS_v1.0.2.bed",
}
ANNOT = "LiftOn protein-coding, annotation v1.0 (W33 genes_all.tsv); coordinates fClaHyb v1.0.2"
LABEL = "PRE-FREEZE copy universe (LiftOn protein-coding loci, annotation v1.0, fClaHyb v1.0.2 masks applied); not the frozen member universe (gate G1); no primary rule chosen (AD042 / AD043 open)"
DISPLAY_D = [1, 2, 3, 6, 11, 21, 50]
# C001 cells: (cell name, in the AD026 wording?, label, hap, chrom, start, end of the recorded M047 cluster used as the positive set)
C001 = [
    ("POS-hatching_enzyme_Mac", "AD026", "GFC089", "Mac", "C_mac_LG14", 22009801, 22113169),
    ("POS-aerolysin_Mac", "AD026", "GFC139", "Mac", "C_mac_LG02", 35448176, 35613690),
    ("POS-heat_shock_Gar", "AD026", "GFC071", "Gar", "C_gar_LG16", 9418043, 9508173),
    ("POS-histone_H2B_Mac_LG12", "AD026", "GFC072", "Mac", "C_mac_LG12", 88524, 1538430),
    ("POS-histone_H2A_Mac_LG12", "AD026", "GFC129", "Mac", "C_mac_LG12", 96818, 1528343),
    ("POS-histone_H1_Mac_LG12", "AD026", "GFC107", "Mac", "C_mac_LG12", 95501, 1529640),
    ("POS-histone_label_Mac_LG12", "AD026", "GFC052", "Mac", "C_mac_LG12", 98267, 1526887),
    ("POS-histone_H2B_Gar_LG28", "AD026", "GFC072", "Gar", "C_gar_LG28", 16787185, 16909124),
    ("POS-histone_H2A_Gar_LG28", "AD026", "GFC129", "Gar", "C_gar_LG28", 16819154, 16907254),
    ("POS-histone_H1_Gar_LG28", "AD026", "GFC107", "Gar", "C_gar_LG28", 16777244, 16905975),
    ("POS-histone_label_Gar_LG28", "AD026", "GFC052", "Gar", "C_gar_LG28", 16781553, 16908103),
    ("POS-aerolysin_Gar", "extra (other haplotype)", "GFC139", "Gar", "C_gar_LG01", 11672526, 11752085),
    ("POS-hatching_enzyme_Gar", "extra (other haplotype)", "GFC089", "Gar", "C_gar_LG03", 1492404, 1738660),
    ("POS-heat_shock_Mac", "extra (other haplotype)", "GFC071", "Mac", "C_mac_LG10", 22364845, 22421298),
]
HISTONE_LABELS = ("GFC052", "GFC072", "GFC107", "GFC129")


def cell(v):
    if isinstance(v, (list, tuple, set)):
        return ";".join(str(x) for x in v)
    if isinstance(v, (bool, np.bool_)):
        return "True" if v else "False"
    if isinstance(v, float):
        return f"{v:.6g}"
    return "" if v is None else str(v)


def write_tsv(path, rows, cols, comments):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8", newline="\n") as f:
        for c in comments:
            f.write("# " + c + "\n")
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(cell(r.get(c, "")) for c in cols) + "\n")
    os.replace(tmp, path)
    print(f"  wrote {path}  ({len(rows)} rows)")


def load(paths):
    g = pd.read_csv(paths["genes"], sep="\t", comment="#", dtype={"gid": str})
    te = pd.read_csv(paths["te_domains"], sep="\t")
    te_pf = set(te[te["type"] == "PFAM"]["accession"])
    mask = [(l.split("\t")[0], int(l.split("\t")[1]) + 1, int(l.split("\t")[2]), l.rstrip("\n").split("\t")[3]) for l in open(paths["mask_bed"]) if l.strip()]
    genes = []
    for r in g.itertuples():
        pf = set(str(r.pfam).split(";")) if isinstance(r.pfam, str) else set()
        fl = []
        if r.ncopy:
            fl.append("lifton_extra_copy")
        if str(r.lifton_mutation) == "no_protein":
            fl.append("no_protein")
        if pf & te_pf:
            fl.append("te_like_pfam")
        genes.append(dict(hap=r.hap, chrom=r.chrom, start=int(r.start), end=int(r.end), strand=r.strand, gene_id=r.gid, flags=fl,
                          og=r.og if isinstance(r.og, str) else "", pfam=";".join(sorted(pf)), lifton_mutation=str(r.lifton_mutation)))
    return genes, mask, te_pf


def qc_keep(g):
    if "te_like_pfam" in g["flags"]:
        return "QC lane: TE-like Pfam domain (W33 te_domain_accessions list)"
    if "no_protein" in g["flags"]:
        return "QC lane: LiftOn model without protein (no_protein)"
    return ""


def universes(genes, paths, mask):
    """-> {universe: {(group, hap): [member dicts]}}, rejections"""
    by = {(g["hap"], g["gene_id"]): g for g in genes}
    U = collections.defaultdict(lambda: collections.defaultdict(list))
    rej = []

    def add(u, grp, hap, gid, why_src=""):
        g = by[(hap, gid)]
        ex = R.overlapping_intervals(mask, g["chrom"], g["start"], g["end"])
        if ex:
            rej.append(dict(universe=u, group=grp, hap=hap, copy_id=gid, chrom=g["chrom"], start=g["start"], end=g["end"], reason="excluded assembly interval: " + ";".join(ex)))
            return
        U[u][(grp, hap)].append(dict(copy_id=gid, hap=hap, chrom=g["chrom"], start=g["start"], end=g["end"], strand=g["strand"]))

    m = pd.read_csv(paths["membership"], sep="\t", comment="#", dtype={"gid": str})
    for r in m.itertuples():
        add("label", r.gfc_id, r.hap, r.gid)
    for g in genes:
        if g["og"]:
            add("og17", g["og"], g["hap"], g["gene_id"])
    cb = pd.read_csv(paths["genespace_combbed"], sep="\t", dtype=str)
    gs_arrays = collections.defaultdict(list)
    n_missing = n_by_coord = 0
    at = {(g["hap"], g["chrom"], g["start"], g["end"]): g["gene_id"] for g in genes}
    for r in cb[cb.genome.isin(["fClaHybGar", "fClaHybMac"])].itertuples():
        hap = "Gar" if r.genome == "fClaHybGar" else "Mac"
        gid = r.id.split("_", 1)[1]
        if (hap, gid) not in by:
            # GENESPACE ids carry '_' where the annotation id has ':' (zgc:101810 -> zgc_101810): resolved by coordinates (bed start is 0-based)
            gid = at.get((hap, r.chr, int(r.start) + 1, int(r.end)))
            n_by_coord += gid is not None
        if gid is None:
            n_missing += 1
            continue
        add("gs_og", r.globOG, hap, gid)
        gs_arrays[(r.globOG, hap, r.arrayID)].append(gid)
    # label universe + non-model copies of W38 v1 that W38 counted (pseudogene records, unannotated candidates): between-ranks lane
    w = pd.read_csv(paths["w38_members"], sep="\t", comment="#", dtype=str)
    w = w[(w.copy_class != "annotated protein-coding") & (w.counted == "True")]
    for k, v in U["label"].items():
        U["label_plus_W38_nonmodel"][k] = list(v)
    nm = 0
    for r in w.itertuples():
        s, e = int(r.start), int(r.end)
        ex = R.overlapping_intervals(mask, r.chrom, s, e)
        cid = f"{r.hap}:nonmodel:{r.chrom}:{s}-{e}"
        if ex:
            rej.append(dict(universe="label_plus_W38_nonmodel", group=r.gfc_id, hap=r.hap, copy_id=cid, chrom=r.chrom, start=s, end=e, reason="excluded assembly interval: " + ";".join(ex)))
            continue
        if any(x["copy_id"] == cid for x in U["label_plus_W38_nonmodel"][(r.gfc_id, r.hap)]):
            continue
        U["label_plus_W38_nonmodel"][(r.gfc_id, r.hap)].append(dict(copy_id=cid, hap=r.hap, chrom=r.chrom, start=s, end=e, strand=".", copy_class=r.copy_class))
        nm += 1
    info = dict(genespace_ids_not_in_genes_all=n_missing, genespace_ids_resolved_by_coordinates=int(n_by_coord), w38_nonmodel_counted_added=nm, n_membership_rows=len(m))
    return U, rej, gs_arrays, info


def bp_background(rank_rows, kmax=50, q=(0.5, 0.9, 0.99)):
    """bp gap between ranked loci at rank difference k, per haplotype (all chromosomes pooled) -> {(hap, k): {q: bp}}, rows"""
    by = collections.defaultdict(list)
    for r in rank_rows:
        if r["ranked"]:
            by[(r["hap"], r["chrom"])].append((r["start"], r["end"]))
    out, rows = {}, []
    for hap in sorted({h for h, _ in by}):
        for k in range(1, kmax + 1):
            v = []
            for (h, c), xs in by.items():
                if h == hap and len(xs) > k:
                    a = np.array(xs)
                    v.append(a[k:, 0] - a[:-k, 1] - 1)
            v = np.concatenate(v)
            qs = np.quantile(v, q)
            out[(hap, k)] = dict(zip(q, qs))
            rows.append(dict(hap=hap, rank_difference=k, n_pairs=v.size, **{f"bp_gap_q{int(x * 100)}": int(y) for x, y in zip(q, qs)}))
    return out, rows


def call_universe(U, index, grid, mins, mask, outlier, universe, want_members_at=()):
    """reference caller over every group with >= 2 eligible members on a haplotype.
    -> clusters {(hap, d): [cluster rows n >= 2]}, member rows (display settings), gap rows, n_members {(hap)}, group sizes"""
    clusters = collections.defaultdict(list)
    mrows, grows = [], []
    nmem = collections.Counter()
    ngroups = collections.Counter()
    enc = collections.defaultdict(list)
    for (grp, hap) in sorted(U):
        ms = U[(grp, hap)]
        nmem[hap] += len(ms)
        ngroups[hap] += 1
        pm = R.position_members(ms, index)
        for p in pm:
            enc[hap].append(dict(group=grp, chrom=p["chrom"], left=p["left"], ranked=p["rank"] is not None, copy_id=p["copy_id"]))
        if len(ms) < 2:
            continue
        gaps = R.consecutive_gaps(pm)
        for x in gaps:
            grows.append(dict(universe=universe, rank_lane=index.lane, group=grp, **{k: v for k, v in x.items() if k != "i"}))
        if not gaps:
            continue
        for d in grid:
            res = R.call_clusters(ms, index, d, 2, universe=universe, group=grp, excluded_intervals=mask, bp_outlier=outlier, prepared=(pm, gaps))
            clusters[(hap, d)].extend(c for c in res["clusters"] if c["n_members"] >= 2)
            if d in want_members_at:
                for r in res["members"]:
                    r["rank_lane"] = index.lane
                mrows.extend(res["members"])
    return clusters, mrows, grows, nmem, ngroups, enc


def qstats(v):
    if not len(v):
        return "", "", ""
    a = np.quantile(np.array(v, dtype=float), [0.25, 0.5, 0.75])
    return a[1], a[0], a[2]


def sweep_rows(universe, lane, clusters, nmem, grid, mins, persist):
    rows = []
    for hap in sorted(nmem):
        prev = {}
        for d in grid:
            cl = clusters[(hap, d)]
            for k in mins:
                c = [x for x in cl if x["n_members"] >= k]
                cur = collections.defaultdict(list)          # per group: a copy may sit in two groups, clusters are compared within their group
                for x in c:
                    cur[x["group"]].append(dict(id=x["cluster_id"], copy_ids=x["copy_ids"]))
                sz = [x["n_members"] for x in c]
                med, q1, q3 = qstats(sz)
                smed, sq1, sq3 = qstats([x["span_bp"] for x in c])
                cmed, cq1, cq3 = qstats([x["concentration"] for x in c])
                row = dict(universe=universe, rank_lane=lane, hap=hap, delta_r_max=d, max_intervening_ranked=d - 1, min_size=k, n_clusters=len(c),
                           members_in_clusters=sum(sz), eligible_members=nmem[hap], member_recovery=round(sum(sz) / nmem[hap], 4) if nmem[hap] else "",
                           n_groups_with_cluster=len({x["group"] for x in c}), size_median=med, size_q1=q1, size_q3=q3, size_max=max(sz) if sz else "",
                           span_bp_median=smed, span_bp_q1=sq1, span_bp_q3=sq3, concentration_median=cmed, concentration_q1=cq1, concentration_q3=cq3,
                           n_all_strict=sum(1 for x in c if x["max_internal_delta_r"] == 1),
                           n_flag_joins_separate_onespacer_arrays=sum(1 for x in c if "joins_separate_onespacer_arrays" in x["review_flags"]),
                           n_flag_bp_gap_outlier=sum(1 for x in c if "bp_gap_outlier" in x["review_flags"]),
                           n_flag_excluded_interval_inside=sum(1 for x in c if "excluded_interval_inside_span" in x["review_flags"]),
                           n_boundary_next_member_one_rank_beyond=sum(1 for x in c if any("one_rank_beyond" in f for f in x["boundary_flags"])),
                           n_persistent_to_grid_end=sum(1 for x in c if persist[(hap, x["group"], frozenset(x["copy_ids"]))][-1] == grid[-1]))
                if k in prev:
                    t, tp, bj, n_prev = collections.Counter(), collections.Counter(), [], 0
                    for grp in set(prev[k]) | set(cur):
                        _, s = R.crosswalk(prev[k].get(grp, []), cur.get(grp, []), "prev", "cur")
                        t.update(s["classes_cur"])
                        tp.update(s["classes_prev"])
                        n_prev += s["n_prev"]
                        if s["n_cur"]:
                            bj.append((s["mean_best_jaccard_cur"], s["n_cur"]))
                    row.update(previous_delta_r=grid[grid.index(d) - 1], vs_previous_identical=t.get("identical", 0), vs_previous_grown=t.get("other_is_subset", 0),
                               vs_previous_merge_of_2plus=t.get("split", 0), vs_previous_new=t.get("no_cluster_in_other", 0),
                               vs_previous_mean_best_jaccard=round(sum(a * b for a, b in bj) / sum(b for _, b in bj), 4) if bj else "",
                               previous_clusters_absorbed=n_prev - tp.get("identical", 0),
                               share_identical_to_previous=round(t.get("identical", 0) / len(c), 4) if c else "")
                prev[k] = cur
                rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--measure", action="store_true")
    ap.add_argument("--replicates", type=int, default=None)
    a = ap.parse_args()
    S = R.make_settings()
    paths = dict(PATHS)
    cfg = os.path.join(HERE, "config", "paths.json")
    if os.path.exists(cfg):
        paths.update(json.load(open(cfg, encoding="utf-8")))
    miss = [k for k, v in paths.items() if not os.path.exists(v)]
    if miss:
        sys.exit("missing inputs: " + ", ".join(f"{k} = {paths[k]}" for k in miss) + "  (write them into config/paths.json)")
    grid, mins = S["delta_r_grid"], S["min_size_grid"]
    B = a.replicates or S["null_replicates"]
    t0 = time.time()
    genes, mask, te_pf = load(paths)
    lanes = {"original": R.build_rank_table(genes, lane="original", excluded_intervals=mask, annotation_version=ANNOT),
             "qc_no_te_no_protein": R.build_rank_table(genes, lane="qc_no_te_no_protein", keep=qc_keep, excluded_intervals=mask, annotation_version=ANNOT)}
    index = {k: R.RankIndex(v) for k, v in lanes.items()}
    U, rej, gs_arrays, info = universes(genes, paths, mask)
    bg, bg_rows = bp_background(lanes["original"])
    qv = S["bp_gap_outlier_quantile"]
    outlier = lambda hap, dr, bp: bp >= bg[(hap, min(dr, 50))][qv]
    print(f"loaded {len(genes)} loci, {sum(r['ranked'] for r in lanes['original'])} ranked (original), {sum(r['ranked'] for r in lanes['qc_no_te_no_protein'])} ranked (QC lane); "
          f"rejected member rows {len(rej)}; {time.time() - t0:.1f} s")
    runs = [("label", "original"), ("label", "qc_no_te_no_protein"), ("label_plus_W38_nonmodel", "original"), ("og17", "original"), ("gs_og", "original")]
    if a.measure:
        t = time.time()
        keys = sorted(U["og17"])[:1500]
        call_universe({k: U["og17"][k] for k in keys}, index["original"], grid, mins, mask, outlier, "og17")
        dt = time.time() - t
        n_all = sum(len(U[u]) for u, _ in runs)
        print(f"measure: 1500 (group, hap) of og17 in {dt:.1f} s = {dt / 1500 * 1000:.2f} ms each; all runs hold {n_all} (group, hap) -> projected {dt / 1500 * n_all / 60:.1f} min for the caller")
        return
    comments = [f"F-C04 rank-first discovery, lane WL12 / L19, {DATE}. {LABEL}.",
                f"rank lanes: original = every LiftOn protein-coding locus outside the masked intervals; qc_no_te_no_protein = PROPOSAL, original minus loci with a TE-like Pfam domain (W33 list) or without protein.",
                "universes (never mixed): label = M046 catalogue labels (W33 membership_genome); og17 = 17-species OrthoFinder orthogroups; gs_og = GENESPACE global orthogroups (W32 run); label_plus_W38_nonmodel = label + W38 v1 counted non-model copies (between ranks; W38 v1 is not genome-wide).",
                "delta_r = (ranked loci strictly between two consecutive members of one group) + 1; intervening ranked loci = delta_r - 1."]
    # ---- table 1: rank table ------------------------------------------------------------------------------------------------
    qc = {(r["hap"], r["gene_id"]): r for r in lanes["qc_no_te_no_protein"]}
    gi = {(g["hap"], g["gene_id"]): g for g in genes}
    rt = []
    for r in lanes["original"]:
        q = qc[(r["hap"], r["gene_id"])]
        g = gi[(r["hap"], r["gene_id"])]
        rt.append(dict(hap=r["hap"], chrom=r["chrom"], start=r["start"], end=r["end"], strand=r["strand"], gene_id=r["gene_id"], rank_original=r["rank"],
                       rank_tie=r["rank_tie"], tie_size=r["tie_size"], overlaps_earlier_ranked_locus=r["overlaps_previous_ranked"], nested_in=r["nested_in"],
                       excluded=r["excluded"], exclusion_names=r["exclusion_names"], rank_qc_no_te_no_protein=q["rank"], qc_not_ranked_reason=q["not_ranked_reason"] if not r["excluded"] else "",
                       flags=r["flags"], og17=g["og"], lifton_mutation=g["lifton_mutation"], annotation_version=r["annotation_version"]))
    rt_cols = list(rt[0])
    write_tsv(os.path.join(BIG, f"FC04_rank_table_{DATE}.tsv"), rt, rt_cols, comments + ["one row per physical locus (never per transcript); rank per chromosome in the order (start, end, gene_id); '' = not ranked in that lane."])
    # ---- caller over every universe / lane --------------------------------------------------------------------------------------
    all_clusters, sens, gap_all, mem_rows, cl_store, enc_store, nmem_store = [], [], [], [], {}, {}, {}
    for u, lane in runs:
        t = time.time()
        clusters, mrows, grows, nmem, ngroups, enc = call_universe(U[u], index[lane], grid, mins, mask, outlier, u, want_members_at=DISPLAY_D if u == "label" and lane == "original" else ())
        persist = collections.defaultdict(list)
        for (hap, d) in sorted(clusters):
            for c in clusters[(hap, d)]:
                persist[(hap, c["group"], frozenset(c["copy_ids"]))].append(d)
        for (hap, d), cl in clusters.items():
            for c in cl:
                p = persist[(hap, c["group"], frozenset(c["copy_ids"]))]
                c["rank_lane"] = lane
                c["same_members_from_delta_r"] = p[0]
                c["same_members_to_delta_r"] = p[-1]
                c["n_grid_settings_with_same_members"] = len(p)
        sens += sweep_rows(u, lane, clusters, nmem, grid, mins, persist)
        cl_store[(u, lane)] = clusters
        enc_store[(u, lane)] = enc
        nmem_store[(u, lane)] = nmem
        all_clusters += [c for k in sorted(clusters) for c in clusters[k]]
        gap_all += grows
        mem_rows += mrows
        print(f"  called {u} / {lane}: {sum(ngroups.values())} (group, hap), {sum(nmem.values())} members, {time.time() - t:.1f} s")
    # ---- vectorised counts must equal the reference caller; random-label null (NEG-) ----------------------------------------------
    gene_index = {}
    chrom_of_gene = {}
    for hap in ("Gar", "Mac"):
        rr = [r for r in lanes["original"] if r["ranked"] and r["hap"] == hap]
        ci = {}
        gene_index[hap] = {r["gene_id"]: i for i, r in enumerate(rr)}
        chrom_of_gene[hap] = np.array([ci.setdefault(r["chrom"], len(ci)) for r in rr], dtype=np.int64)
    null_rows, hist_rows = [], []
    null_of = {}
    t = time.time()
    for u in ("label", "og17", "gs_og"):
        for hap in ("Gar", "Mac"):
            rows = enc_store[(u, "original")][hap]
            E = NU.encode(rows)
            obs, dr = NU.sweep_counts(E, grid, mins)
            for d in grid:
                for k in mins:
                    ref = [c["n_members"] for c in cl_store[(u, "original")][(hap, d)] if c["n_members"] >= k]
                    if obs[(d, k)] != (len(ref), sum(ref)):
                        raise AssertionError(f"vectorised count differs from the reference caller: {u} {hap} d={d} min={k}: {obs[(d, k)]} vs {(len(ref), sum(ref))}")
            gene = np.array([gene_index[hap][r["copy_id"]] for r in rows], dtype=np.int64)
            n, mm, H = NU.null_sweep(E, gene, chrom_of_gene[hap], grid, mins, B, S["null_seed"], dr_max_hist=21)
            ho = NU.delta_r_hist(dr, 21)
            for j in range(22):
                hist_rows.append(dict(universe=u, rank_lane="original", hap=hap, delta_r=str(j + 1) if j < 21 else ">21", observed_pairs=int(ho[j]),
                                      null_mean=round(float(H[:, j].mean()), 2), null_sd=round(float(H[:, j].std(ddof=1)), 2),
                                      null_q025=float(np.quantile(H[:, j], 0.025)), null_q975=float(np.quantile(H[:, j], 0.975)),
                                      observed_over_null_mean=round(float(ho[j] / H[:, j].mean()), 2) if H[:, j].mean() > 0 else "", replicates=B))
            for d in grid:
                for k in mins:
                    v = n[(d, k)]
                    null_of[(u, hap, d, k)] = v
                    null_rows.append(dict(control="NEG-rank_shuffle_within_chromosome", cell=f"NEG-{u}|{hap}|dr{d}|min{k}", universe=u, rank_lane="original", hap=hap, rule="rank_first",
                                          delta_r_max=d, min_size=k, observed_n_clusters=obs[(d, k)][0], null_mean=round(float(v.mean()), 2), null_sd=round(float(v.std(ddof=1)), 2),
                                          null_min=int(v.min()), null_q025=float(np.quantile(v, 0.025)), null_q975=float(np.quantile(v, 0.975)), null_max=int(v.max()),
                                          null_members_mean=round(float(mm[(d, k)].mean()), 1), observed_members_in_clusters=obs[(d, k)][1],
                                          null_over_observed=round(float(v.mean()) / obs[(d, k)][0], 4) if obs[(d, k)][0] else "", replicates=B, seed=S["null_seed"],
                                          state="descriptive background, no enrichment test"))
    print(f"  null: {B} replicates x 3 universes x 2 haplotypes, {time.time() - t:.1f} s (vectorised counts equal the reference caller in every cell)")
    for r in sens:
        v = null_of.get((r["universe"], r["hap"], r["delta_r_max"], r["min_size"])) if r["rank_lane"] == "original" else None
        if v is not None:
            r.update(NEG_null_mean_clusters=round(float(v.mean()), 2), NEG_null_sd=round(float(v.std(ddof=1)), 2), NEG_null_max=int(v.max()),
                     NEG_null_over_observed=round(float(v.mean()) / r["n_clusters"], 4) if r["n_clusters"] else "", NEG_replicates=B)
    # ---- table 2: consecutive gaps ----------------------------------------------------------------------------------------------------
    gcols = ["universe", "rank_lane", "group", "hap", "chrom", "copy_a", "copy_b", "pos_a", "pos_b", "delta_r", "intervening_ranked", "bp_gap", "span_bp", "strand_a", "strand_b", "same_strand", "both_ranked", "rank_tie"]
    write_tsv(os.path.join(BIG, f"FC04_consecutive_gap_table_{DATE}.tsv"), gap_all, gcols, comments + ["one row per pair of consecutive members of one group on one chromosome; bp_gap signed (start_b - end_a - 1; negative = overlap); pos = rank, or left rank + 0.5 for a copy between ranks."])
    write_tsv(os.path.join(RES, f"FC04_consecutive_gap_table_LABEL_{DATE}.tsv"), [g for g in gap_all if g["universe"] == "label" and g["rank_lane"] == "original"], gcols,
              comments + [f"label universe, original rank lane only; the full table (all universes and lanes) is {BIG}\\FC04_consecutive_gap_table_{DATE}.tsv"])
    write_tsv(os.path.join(RES, f"FC04_consecutive_gap_distribution_vs_null_{DATE}.tsv"), hist_rows, list(hist_rows[0]),
              comments + ["rank-gap distribution of consecutive same-group members, observed vs random-label null (ranked loci shuffled within chromosome, labels kept on the loci; discovery rerun per replicate). Descriptive background, not an enrichment test."])
    write_tsv(os.path.join(RES, f"FC04_bp_gap_background_{DATE}.tsv"), bg_rows, list(bg_rows[0]),
              comments + [f"bp gap between ranked loci at a given rank difference, original lane, chromosomes pooled per haplotype. A within-cluster pair at or above q{int(qv * 100)} (PROPOSAL) carries the review flag bp_gap_outlier."])
    # ---- table 3: sensitivity ---------------------------------------------------------------------------------------------------------
    scols = []
    for r in sens:
        for k in r:
            if k not in scols:
                scols.append(k)
    write_tsv(os.path.join(RES, f"FC04_rank_rule_sensitivity_table_{DATE}.tsv"), sens, scols,
              comments + ["one row per universe x rank lane x haplotype x delta_r_max x minimum size. The partition depends on delta_r_max only; min_size filters it. vs_previous_* compare with the next smaller delta_r of the grid at the same min_size "
                          "(identical / grown = one earlier cluster plus copies / merge_of_2plus = chaining of earlier clusters / new = run that reaches the minimum size). NEG_* = random-label null, original lane only."])
    # ---- table 4: membership and boundary ---------------------------------------------------------------------------------------------
    ccols = ["cluster_id", "universe", "rank_lane", "group", "hap", "chrom", "start", "end", "span_bp", "delta_r_max", "n_members", "size_class", "eligible_recurrence", "pos_first", "pos_last", "rank_span",
             "n_intervening_ranked", "concentration", "max_internal_delta_r", "internal_delta_r", "bp_gap_median", "bp_gap_max", "n_overlapping_pairs", "strand_pattern", "strand_major_fraction",
             "n_strand_switches", "n_strict_arrays", "largest_strict_array", "members_in_strict_arrays", "n_onespacer_arrays", "largest_onespacer_array", "members_in_onespacer_arrays",
             "n_between_ranks_members", "n_rank_tie_members", "left_next_delta_r", "right_next_delta_r", "left_next_bp_gap", "right_next_bp_gap", "boundary_flags", "review_flags",
             "same_members_from_delta_r", "same_members_to_delta_r", "n_grid_settings_with_same_members", "copy_ids"]
    for c in all_clusters:
        c["size_class"] = "5+" if c["n_members"] >= 5 else "3-4" if c["n_members"] >= 3 else "2"
    note4 = ["candidate clusters of the broad 2+ catalogue, one row per cluster per delta_r_max (kind by minimum size is NOT stored: filter n_members). same_members_from / to = range of the grid over which exactly this member set is one run. Boundary fields: next same-group member outside the cluster on each side."]
    write_tsv(os.path.join(BIG, f"FC04_candidate_membership_and_boundary_table_ALL_{DATE}.tsv"), all_clusters, ccols, comments + note4)
    write_tsv(os.path.join(RES, f"FC04_candidate_membership_and_boundary_table_{DATE}.tsv"),
              [c for c in all_clusters if c["universe"] == "label" and c["rank_lane"] == "original" and c["delta_r_max"] in DISPLAY_D], ccols,
              comments + note4 + [f"label universe, original lane, delta_r_max in {DISPLAY_D}; every universe / lane / setting: {BIG}\\FC04_candidate_membership_and_boundary_table_ALL_{DATE}.tsv"])
    mcols = ["universe", "rank_lane", "group", "copy_id", "hap", "chrom", "start", "end", "strand", "rank", "pos", "rank_basis", "rank_tie", "overlaps_another_model", "delta_r_max", "cluster_id", "n_in_cluster",
             "order_in_cluster", "dispersed", "delta_r_previous", "delta_r_next", "strict_array_id", "strict_array_size", "onespacer_array_id", "onespacer_array_size"]
    write_tsv(os.path.join(BIG, f"FC04_candidate_membership_per_copy_LABEL_{DATE}.tsv"), mem_rows, mcols,
              comments + [f"one row per (group, copy) per delta_r_max in {DISPLAY_D}, label universe, original lane; EVERY eligible member, dispersed copies included (n_in_cluster = 1). Strict / one-spacer array ids do not depend on delta_r_max."])
    write_tsv(os.path.join(RES, f"FC04_members_excluded_by_mask_{DATE}.tsv"), rej, ["universe", "group", "hap", "copy_id", "chrom", "start", "end", "reason"], comments + ["member rows not eligible (kept here, never deleted)."])
    # ---- legacy catalogues --------------------------------------------------------------------------------------------------------------
    pos_of = {}
    for hap in ("Gar", "Mac"):
        for r in lanes["original"]:
            if r["hap"] == hap:
                pos_of[(hap, r["gene_id"])] = r["rank"] if r["ranked"] else None
    m = pd.read_csv(paths["membership"], sep="\t", comment="#", dtype={"gid": str})
    w33 = pd.read_csv(paths["m047_w33"], sep="\t", comment="#")
    masked_ids = {(r["hap"], r["copy_id"]) for r in rej}

    def legacy_row(cid, grp, hap, chrom, ids, src):
        ps = [pos_of.get((hap, x)) for x in ids]
        ps = [p for p in ps if p]
        gg = [gi[(hap, x)] for x in ids if (hap, x) in gi]
        return dict(id=cid, group=grp, hap=hap, chrom=chrom, copy_ids=list(ids), start=min(g["start"] for g in gg) if gg else "", end=max(g["end"] for g in gg) if gg else "",
                    pos_first=min(ps) if ps else "", pos_last=max(ps) if ps else "", source=src, n_members_in_masked_interval=sum(1 for x in ids if (hap, x) in masked_ids))
    legacy = collections.defaultdict(list)
    mem_by_cluster = m[m.in_cluster].groupby("cluster_id").gid.apply(list).to_dict()
    for r in w33.itertuples():
        legacy["M047_recorded_W33"].append(legacy_row(r.cluster_id, r.gfc_id, r.hap, r.chrom, mem_by_cluster.get(r.cluster_id, []), "W33 clusters_all.tsv + membership_genome.tsv"))
    for (grp, hap), ms in sorted(U["label"].items()):
        for name, p in (("M047_recomputed", S["legacy_M047"]), ("M048_recomputed", S["legacy_M048"])):
            for c in R.legacy_gap_clusters(ms, p["max_gap_bp"], p["min_members"], p["max_intervening"], index["original"]):
                if c["kind"] == "cluster":
                    legacy[name].append(legacy_row(f"{name}|{grp}|{hap}|{c['chrom']}:{c['start']}-{c['end']}", grp, hap, c["chrom"], c["copy_ids"], "gfcrank.legacy_gap_clusters on the label universe (mask applied)"))
    w32 = pd.read_csv(paths["w32_clusters"], sep="\t", comment="#", dtype=str)
    for r in w32[w32.member_set != "W33 candidate"].itertuples():
        legacy["M047_recorded_W32"].append(legacy_row(r.cluster_id, r.gfc_id, r.hap, r.chrom, r.gids.split(";"), "W32_clusters_all (M002 member table; another membership table than the label universe used here)"))
    for (og, hap, arr), ids in sorted(gs_arrays.items()):
        if len(ids) >= 2:
            ids2 = [x for x in ids if (hap, x) not in masked_ids]
            if len(ids2) >= 2:
                legacy["GENESPACE_arrays"].append(legacy_row(f"GS|{arr}|{hap}", og, hap, gi[(hap, ids2[0])]["chrom"], ids2, "GENESPACE 1.3.1 combBed arrayID (W32 run), arrays of >= 2 members"))
    xrows, xsum = [], []
    plan = [("M047_recorded_W33", "label", 3), ("M047_recomputed", "label", 3), ("M047_recorded_W32", "label", 3), ("M048_recomputed", "label", 4), ("GENESPACE_arrays", "gs_og", 2)]
    for name, u, k in plan:
        for hap in ("Gar", "Mac"):
            L = [x for x in legacy[name] if x["hap"] == hap]
            for d in grid:
                N = [dict(id=c["cluster_id"], group=c["group"], hap=hap, chrom=c["chrom"], copy_ids=c["copy_ids"], start=c["start"], end=c["end"],
                          pos_first=c["pos_first"], pos_last=c["pos_last"]) for c in cl_store[(u, "original")][(hap, d)] if c["n_members"] >= k]
                # clusters are compared within their group: the same copy may sit in two labels
                rows_d, agg = [], collections.Counter()
                bestL, bestN = [], []
                Lg, Ng = collections.defaultdict(list), collections.defaultdict(list)
                for x in L:
                    Lg[x["group"]].append(x)
                for x in N:
                    Ng[x["group"]].append(x)
                for grp in sorted(set(Lg) | set(Ng)):
                    rr, s = R.crosswalk(Lg.get(grp, []), Ng.get(grp, []), "legacy", "new")
                    rows_d += rr
                    for kk, vv in s["classes_legacy"].items():
                        agg["legacy_" + kk] += vv
                    for kk, vv in s["classes_new"].items():
                        agg["new_" + kk] += vv
                    agg["legacy_recovered_J05"] += s["legacy_recovered_J05"]
                    agg["new_recovered_J05"] += s["new_recovered_J05"]
                    agg["members_legacy"] += s["members_legacy"]
                    agg["members_new"] += s["members_new"]
                    agg["members_in_both"] += s["members_in_both"]
                    if s["n_legacy"]:
                        bestL.append((s["mean_best_jaccard_legacy"], s["n_legacy"]))
                    if s["n_new"]:
                        bestN.append((s["mean_best_jaccard_new"], s["n_new"]))
                wm = lambda v: round(sum(a * b for a, b in v) / sum(b for _, b in v), 4) if v else ""
                mvb = [abs(r["start_move_bp"]) + abs(r["end_move_bp"]) for r in rows_d if r["start_move_bp"] != "" and r["jaccard"] > 0]
                xsum.append(dict(legacy_catalogue=name, legacy_min_size=k, universe=u, hap=hap, delta_r_max=d, new_min_size=k, n_legacy=len(L), n_new=len(N),
                                 legacy_identical=agg["legacy_identical"], legacy_inside_larger_new=agg["legacy_inside_larger_other"], legacy_new_is_subset=agg["legacy_other_is_subset"],
                                 legacy_split=agg["legacy_split"], legacy_partial_overlap=agg["legacy_partial_overlap"], legacy_no_new_cluster=agg["legacy_no_cluster_in_other"],
                                 legacy_recovered_J05=agg["legacy_recovered_J05"], mean_best_jaccard_legacy=wm(bestL),
                                 new_identical=agg["new_identical"], new_inside_larger_legacy=agg["new_inside_larger_other"], new_merges_legacy=agg["new_split"],
                                 new_without_legacy=agg["new_no_cluster_in_other"], new_recovered_J05=agg["new_recovered_J05"], mean_best_jaccard_new=wm(bestN),
                                 members_legacy=agg["members_legacy"], members_new=agg["members_new"], members_in_both=agg["members_in_both"],
                                 pairs_with_boundary_moved=sum(1 for x in mvb if x > 0), boundary_move_bp_median=float(np.median(mvb)) if mvb else ""))
                if d in DISPLAY_D:
                    for r in rows_d:
                        r.update(legacy_catalogue=name, universe=u, delta_r_max=d, new_min_size=k)
                    xrows += rows_d
    xc = ["legacy_catalogue", "universe", "delta_r_max", "new_min_size", "group", "hap", "chrom", "id_legacy", "id_new", "n_legacy", "n_new", "n_shared", "jaccard", "frac_legacy", "frac_new", "n_hits_legacy", "n_hits_new",
          "class_legacy", "class_new", "start_move_bp", "end_move_bp", "first_pos_move_ranks", "last_pos_move_ranks", "copy_count_change"]
    note5 = ["legacy and new clusters matched by shared member ids within the same group, never by cluster id; no cluster id is replaced. class_*: identical | inside_larger_other | other_is_subset | split_over_k | partial_overlap | no_cluster_in_other. "
             "Boundary movement = new minus legacy (bp; ranks of the original lane). M047_recorded_W32 uses another member table (M002): unmatched members there are a membership difference, not a rule difference."]
    write_tsv(os.path.join(BIG, f"FC04_legacy_to_new_cluster_crosswalk_ALL_{DATE}.tsv"), xrows, xc, comments + note5 + [f"delta_r_max in {DISPLAY_D}"])
    write_tsv(os.path.join(RES, f"FC04_legacy_to_new_cluster_crosswalk_{DATE}.tsv"), [r for r in xrows if r["legacy_catalogue"] == "M047_recorded_W33" and r["delta_r_max"] in (1, 2, 6, 21)], xc,
              comments + note5 + [f"M047_recorded_W33 vs rank rule at delta_r_max 1, 2, 6, 21, clusters of >= 3; all catalogues and display settings: {BIG}\\FC04_legacy_to_new_cluster_crosswalk_ALL_{DATE}.tsv"])
    write_tsv(os.path.join(RES, f"FC04_legacy_to_new_cluster_crosswalk_SUMMARY_{DATE}.tsv"), xsum, list(xsum[0]), comments + note5 + ["one row per legacy catalogue x haplotype x delta_r_max (whole grid)."])
    # ---- table 6: controls ------------------------------------------------------------------------------------------------------------
    by_label = {k: v for k, v in U["label"].items()}
    ctrl, cells = [], []
    hist_union = {}
    for name, origin, grp, hap, chrom, s, e in C001:
        hit = w33[(w33.gfc_id == grp) & (w33.hap == hap) & (w33.chrom == chrom) & (w33.end >= s) & (w33.start <= e)]
        if len(hit) != 1:
            raise SystemExit(f"C001 cell {name}: {len(hit)} recorded M047 clusters at the given position (expected 1)")
        ids = [x for x in mem_by_cluster[hit.iloc[0].cluster_id] if (hap, x) not in masked_ids]
        ogs = collections.Counter(gi[(hap, x)]["og"] or "no orthogroup" for x in ids)
        pf = collections.Counter(gi[(hap, x)]["pfam"] or "no Pfam" for x in ids)
        cells.append(dict(cell=name, origin=origin, universe="label", group=grp, hap=hap, chrom=chrom, start=int(hit.iloc[0].start), end=int(hit.iloc[0].end), n_positive=len(ids),
                          positive_set_source=f"recorded M047 cluster {hit.iloc[0].cluster_id} (W33), i.e. defined by the legacy bp rule on the label members: independent of the rank rule, NOT independent of M047",
                          n_orthogroups_og17=len(ogs), top_orthogroup=ogs.most_common(1)[0][0], top_orthogroup_share=round(ogs.most_common(1)[0][1] / len(ids), 3),
                          n_pfam_sets=len(pf), top_pfam_set=pf.most_common(1)[0][0], top_pfam_share=round(pf.most_common(1)[0][1] / len(ids), 3), ids=ids, members=by_label[(grp, hap)]))
        if grp in HISTONE_LABELS and origin == "AD026":
            hist_union.setdefault((hap, chrom), set()).update(ids)
    # A composite cell (union of the four histone labels) is NOT added: on these data the label GFC052 'histone' already holds every
    # member of GFC072 / GFC107 / GFC129 at both loci (first run: identical member sets), so the composite repeated the GFC052 cell.
    for (hap, chrom), ids in []:
        ms = {}
        for grp in HISTONE_LABELS:
            for x in by_label[(grp, hap)]:
                ms[x["copy_id"]] = x
        ids = sorted(ids)
        ogs = collections.Counter(gi[(hap, x)]["og"] or "no orthogroup" for x in ids)
        pf = collections.Counter(gi[(hap, x)]["pfam"] or "no Pfam" for x in ids)
        gg = [gi[(hap, x)] for x in ids]
        cells.append(dict(cell=f"POS-histone_4_labels_combined_{hap}_{chrom.split('_')[-1]}", origin="AD026 (composite built for the control: union of GFC052 / 072 / 107 / 129)", universe="control_composite",
                          group="HISTONE_4_LABELS", hap=hap, chrom=chrom, start=min(g["start"] for g in gg), end=max(g["end"] for g in gg), n_positive=len(ids),
                          positive_set_source="union of the four per-label recorded M047 clusters at this locus", n_orthogroups_og17=len(ogs), top_orthogroup=ogs.most_common(1)[0][0],
                          top_orthogroup_share=round(ogs.most_common(1)[0][1] / len(ids), 3), n_pfam_sets=len(pf), top_pfam_set=pf.most_common(1)[0][0],
                          top_pfam_share=round(pf.most_common(1)[0][1] / len(ids), 3), ids=ids, members=list(ms.values())))
    for c in cells:
        pm = R.position_members(c["members"], index["original"])
        gaps = R.consecutive_gaps(pm)
        inner = [g["delta_r"] for g in gaps if g["copy_a"] in set(c["ids"]) and g["copy_b"] in set(c["ids"])]
        c["max_delta_r_inside_positive_set"] = max(inner) if inner else ""
        c["internal_delta_r"] = inner
        base = dict(control="POS-C001_known_array", cell=c["cell"], origin=c["origin"], universe=c["universe"], rank_lane="original", group=c["group"], hap=c["hap"])
        for d in grid:
            res = R.call_clusters(c["members"], index["original"], d, 2, universe=c["universe"], group=c["group"], prepared=(pm, gaps))
            for k in mins:
                rec = R.pos_recovery(c["ids"], [dict(id=x["cluster_id"], copy_ids=x["copy_ids"]) for x in res["clusters"] if x["n_members"] >= k])
                ctrl.append(dict(base, rule="rank_first", delta_r_max=d, min_size=k, **rec))
        for lname, p in (("legacy_M047_500kb", S["legacy_M047"]), ("legacy_M048_250kb_0_intervening", S["legacy_M048"])):
            lc = [dict(id=f"{lname}|{x['chrom']}:{x['start']}-{x['end']}", copy_ids=x["copy_ids"]) for x in R.legacy_gap_clusters(c["members"], p["max_gap_bp"], p["min_members"], p["max_intervening"], index["original"]) if x["kind"] == "cluster"]
            ctrl.append(dict(base, rule=lname, delta_r_max="", min_size=p["min_members"], **R.pos_recovery(c["ids"], lc)))
    ccol = ["control", "cell", "origin", "universe", "rank_lane", "group", "hap", "rule", "delta_r_max", "min_size", "n_positive", "state", "recovered_whole", "n_clusters_hit", "positives_in_clusters",
            "best_cluster", "best_cluster_size", "positives_in_best", "extra_members_in_best", "observed_n_clusters", "null_mean", "null_sd", "null_min", "null_q025", "null_q975", "null_max",
            "null_members_mean", "observed_members_in_clusters", "null_over_observed", "replicates", "seed"]
    note6 = ["POS- cells: one known array x one setting, each judged alone (state). NEG- cells: random-label null per universe x haplotype x setting (descriptive background; no P value is derived). "
             "The positive sets are the recorded M047 clusters of the arrays named in AD026: they do not depend on the rank rule but were delimited with the legacy bp rule; sequence-class support per cell is in FC04_control_C001_cells."]
    write_tsv(os.path.join(RES, f"FC04_control_results_{DATE}.tsv"), ctrl + null_rows, ccol, comments + note6)
    write_tsv(os.path.join(RES, f"FC04_control_C001_cells_{DATE}.tsv"), cells,
              ["cell", "origin", "universe", "group", "hap", "chrom", "start", "end", "n_positive", "max_delta_r_inside_positive_set", "internal_delta_r", "positive_set_source", "n_orthogroups_og17",
               "top_orthogroup", "top_orthogroup_share", "n_pfam_sets", "top_pfam_set", "top_pfam_share", "ids"],
              comments + ["C001 positive cells. max_delta_r_inside_positive_set = the smallest delta_r_max that keeps the positive set in one run. Sequence-class support = 17-species orthogroup and Pfam composition of the positive members (position-free)."])
    # ---- table 8: downstream delta ---------------------------------------------------------------------------------------------------------
    units = pd.read_csv(paths["units"], sep="\t", comment="#")
    in132 = dict(zip(units.gfc_id, units.in_132))
    fam = dict(zip(m.gfc_id, m.fam))
    drows = []
    legL = collections.defaultdict(list)
    for x in legacy["M047_recorded_W33"]:
        legL[(x["group"], x["hap"])].append(len(x["copy_ids"]))
    for grp in sorted({g for g, _ in U["label"]}):
        for hap in ("Gar", "Mac"):
            ms = U["label"].get((grp, hap), [])
            lz = legL.get((grp, hap), [])
            row = dict(group=grp, family=fam.get(grp, ""), in_132=in132.get(grp, ""), hap=hap, eligible_members=len(ms), M047_n_clusters_ge3=len(lz), M047_n_clusters_ge5=sum(1 for v in lz if v >= 5),
                       M047_largest=max(lz) if lz else 0, M047_members_in_clusters=sum(lz))
            for d in DISPLAY_D:
                sz = [c["n_members"] for c in cl_store[("label", "original")][(hap, d)] if c["group"] == grp]
                row.update({f"dr{d}_n_ge2": len(sz), f"dr{d}_n_ge3": sum(1 for v in sz if v >= 3), f"dr{d}_n_ge5": sum(1 for v in sz if v >= 5), f"dr{d}_largest": max(sz) if sz else 0,
                            f"dr{d}_members_ge3": sum(v for v in sz if v >= 3)})
            drows.append(row)
    write_tsv(os.path.join(RES, f"FC04_downstream_delta_report_PER_LABEL_{DATE}.tsv"), drows, list(drows[0]),
              comments + ["per catalogue label x haplotype: recorded M047 clusters (W33) beside the rank rule at the display settings. Nothing downstream (X003 / X012, T = M + U + D + R, Fig. 3A) was recomputed: that waits for the frozen catalogue."])
    hd = []
    for scope, test in (("140 labels", lambda g: True), ("132 labels", lambda g: bool(in132.get(g)))):
        for rule in ["M047_recorded_W33"] + [f"dr{d}" for d in DISPLAY_D]:
            for k in (3, 5):
                col = (f"M047_n_clusters_ge{k}" if rule.startswith("M047") else f"{rule}_n_ge{k}")
                per = collections.defaultdict(dict)
                for r in drows:
                    if test(r["group"]):
                        per[r["group"]][r["hap"]] = r[col]
                big = (f"M047_largest" if rule.startswith("M047") else f"{rule}_largest")
                hd.append(dict(scope=scope, rule=rule, min_size=k, clusters_Gar=sum(v.get("Gar", 0) for v in per.values()), clusters_Mac=sum(v.get("Mac", 0) for v in per.values()),
                               labels_with_cluster_Gar=sum(1 for v in per.values() if v.get("Gar", 0) > 0), labels_with_cluster_Mac=sum(1 for v in per.values() if v.get("Mac", 0) > 0),
                               labels_with_cluster_both=sum(1 for v in per.values() if v.get("Gar", 0) > 0 and v.get("Mac", 0) > 0),
                               labels_with_cluster_either=sum(1 for v in per.values() if v.get("Gar", 0) > 0 or v.get("Mac", 0) > 0), n_labels=len(per),
                               largest_cluster_median_Gar=float(np.median([r[big] for r in drows if test(r["group"]) and r["hap"] == "Gar"])),
                               largest_cluster_median_Mac=float(np.median([r[big] for r in drows if test(r["group"]) and r["hap"] == "Mac"]))))
    write_tsv(os.path.join(RES, f"FC04_downstream_delta_report_{DATE}.tsv"), hd, list(hd[0]),
              comments + ["headline counts that would move with the rule: clusters per haplotype and labels with at least one cluster, at >= 3 and >= 5 copies. Rows are options, not a choice."])
    # ---- checks written into the run summary ----------------------------------------------------------------------------------------------
    rec = {frozenset(v) for v in mem_by_cluster.values()}
    got = set()
    for (grp, hap), t in m.groupby(["gfc_id", "hap"]):
        ms = [dict(copy_id=r.gid, hap=hap, chrom=r.chrom, start=int(r.start), end=int(r.end), strand=r.strand) for r in t.itertuples()]
        got.update(frozenset(c["copy_ids"]) for c in R.legacy_gap_clusters(ms, S["legacy_M047"]["max_gap_bp"], S["legacy_M047"]["min_members"]) if c["kind"] == "cluster")
    info["M047_regression_without_mask"] = dict(recorded_member_sets=len(rec), recomputed=len(got), identical=len(rec & got), only_recorded=len(rec - got), only_recomputed=len(got - rec))
    arr = {}
    for hap in ("Gar", "Mac"):
        size = collections.Counter({grp: len(v) for (grp, h), v in U["og17"].items() if h == hap})
        ok = {grp for grp, n in size.items() if n >= 4}
        tot = sum(size[grp] for grp in ok)
        arr[hap] = dict(genes_in_orthogroups_of_4plus_on_this_haplotype=tot,
                        **{f"share_in_runs_of_2plus_dr{d}": round(sum(c["n_members"] for c in cl_store[("og17", "original")][(hap, d)] if c["group"] in ok) / tot, 4) for d in (1, 2, 6, 11)})
    info["og17_genes_in_tandem_runs"] = arr
    summary = dict(date=DATE, label=LABEL, inputs=paths, settings=S, info=info, replicates=B,
                   n_loci={h: sum(1 for g in genes if g["hap"] == h) for h in ("Gar", "Mac")},
                   n_ranked_original={h: sum(1 for r in lanes["original"] if r["ranked"] and r["hap"] == h) for h in ("Gar", "Mac")},
                   n_ranked_qc={h: sum(1 for r in lanes["qc_no_te_no_protein"] if r["ranked"] and r["hap"] == h) for h in ("Gar", "Mac")},
                   n_excluded_loci={h: sum(1 for r in lanes["original"] if r["excluded"] and r["hap"] == h) for h in ("Gar", "Mac")},
                   n_rank_ties={h: sum(1 for r in lanes["original"] if r["rank_tie"] and r["hap"] == h) for h in ("Gar", "Mac")},
                   n_overlapping={h: sum(1 for r in lanes["original"] if r["overlaps_previous_ranked"] and r["hap"] == h) for h in ("Gar", "Mac")},
                   n_nested={h: sum(1 for r in lanes["original"] if r["nested_in"] and r["hap"] == h) for h in ("Gar", "Mac")},
                   members={f"{u}|{l}": dict(v) for (u, l), v in nmem_store.items()}, rejected_member_rows=len(rej),
                   legacy_counts={k: collections.Counter(x["hap"] for x in v) for k, v in legacy.items()}, wall_seconds=round(time.time() - t0, 1))
    with open(os.path.join(RES, f"FC04_run_summary_{DATE}.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1, default=str)
    print(f"done in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
