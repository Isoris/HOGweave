"""GFC-09 spatial decomposition, catalogue-wide on what exists today + the pilot rows of a named HOGweave run. Tables only.

    python -B run_gfc09.py [--pilot-run CHECK_L14_CHECK_T1_17taxa_2026-12-01]

UNIVERSES (a column of every table; rows of different universes are never summed):
  legacy  = "legacy catalogue": W34 copy table (work\\01_copies.tsv: 126 family units of the 132-label catalogue on LiftOn),
            clusters = 500 kb, >= 3 members per catalogue label (ALL clusters, not only the largest), correspondence = W32 pair
            classes (GENESPACE on LiftOn, run on orthogroups) mapped by rule B (table of record 02_clusters.tsv, class_V2):
            concordant / internal rearrangement / one-to-many -> M; everything else in a cluster -> R. W34 class U (projected
            position without an annotated family gene) is NOT callable-absence evidence (decision 38b): U = 0, those clusters are R.
            T counts annotated protein-coding copies (states intact / disrupted / orf_not_checked); pseudogene records and
            unannotated candidates were searched only inside the largest cluster and are kept in their own columns, outside T.
  pilot   = the network catalogue of TRIM and C-type lectin of the named HOGweave run (label CHECK until the run of record).
Sub-levels of the legacy universe: R2 = orthogroup proxy of the W34 table; R3 = build-1 ML tree cut at N12 (kind of group not
recorded: 'unknown'). One gene carried by two labels of a unit counts once, in its highest category (M > U > R > D; W34 rule).
"""
import argparse, collections, datetime, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
from hogweave import core as C, gfc09 as G9, graphlayer as GL
from hogweave.tables import read_tsv, write_tsv, md5
import regressions as R

LANE = os.path.dirname(HERE)
BULK = "D:/_WL_GFC_SD_closure_2026-11-29_data/L35_2026-12-01/GFC09_2026-12-01"
STATES = ("intact", "disrupted", "orf_not_checked", "pseudogene_record", "unannot_candidate")          # column `state` of the W34 copy table
LEGACY = "legacy catalogue (W34 copy table, 126 family units; clusters 500 kb >= 3 per label, all clusters; W32 pair classes by rule B; annotated copies in T; U = 0 by decision 38b)"
counted = lambda s: s in R.ANNOT_STATES


def w32_components(D):
    """W32 cluster id -> (component id, 'Gar n : Mac m') from the W32 pair table (all supported positional lines), as regression R1"""
    from gfcgraph import settings, model
    g = model.Graph(settings.make()); vid = "L35_gfc09_W32"; lid = {}
    for r in read_tsv(GL.W32_CLUSTERS)[1]:
        n = f"LC|{vid}|{r['gfc_id']}|{r['hap']}|{r['chrom']}:{r['start']}-{r['end']}|{r['cluster_id']}"
        g.add_node(n, "locus", view=vid, group="LB|" + r["gfc_id"], group_kind="label", hap=r["hap"], chrom=r["chrom"], start=int(r["start"]), end=int(r["end"]), kind="cluster", n_members=int(r["copies"]), attrs={})
        lid[r["cluster_id"]] = n
    g.meta.setdefault("views", {})[vid] = dict(name=vid)
    rows = [dict(evidence_type=t, locus_a=lid[r["Gar_cluster"]], locus_b=lid[r["Mac_cluster"]]) for r in read_tsv(GL.W32_PAIRS)[1] for col, t in GL.W32_TYPES.items() if r.get(col) == "True"]
    D.G.add_locus_matches(g, vid, rows, source="L35 gfc09"); D.G.build_components(g, vid, "all"); out = {}
    for cid, n in lid.items():
        st, cm = D.G.r5_state(g, n)
        if cm:
            out[cid] = (cm, g.nodes[cm]["multiplicity"])
    return out


def legacy_members(comp):
    """one row per (family unit, haplotype, gene) in its highest category; every state of the W34 table kept"""
    cl = {r["R4_cluster_id"]: r for r in read_tsv(R.W34_CLUSTERS)[1]}; best = {}
    for r in read_tsv(R.W34_COPIES)[1]:
        cid = r["R4_cluster_id"]; b = cl[cid]["class_V2"] if cid else "D"
        k = (r["R1_family_unit"], r["hap"], r["gene_id"])
        if k not in best or R.PRIORITY[b] < R.PRIORITY[best[k][0]]:
            best[k] = (b, r, cid)
    ms = []
    for (unit, hap, gene), (b, r, cid) in sorted(best.items()):
        c = cl.get(cid, {}); w32 = c.get("W32_cluster_id", ""); cm = comp.get(w32, ("", ""))[0] if b == "M" else ""
        ms.append(dict(copy_id=f"{unit}|{hap}|{gene}", gene=gene, hap=hap, chrom=r["chrom"], start=int(r["start"]), end=int(r["end"]), strand=r["strand"], unit=unit, unit_label=r["R1_family_unit_label"],
                       locus=f"{unit}|{cid}" if b != "D" else f"D|{unit}|{hap}|{gene}", locus_kind="cluster" if b != "D" else "single",
                       component=(cm or f"W34 matched cluster without a W32 component|{cid}") if b == "M" else "", r5_state="matched" if b == "M" else "unresolved",
                       legacy_class_U=b == "U", cluster_relation_to_below_minimum_locus=bool(cid) and b != "M" and c.get("class_V2a") == "M",
                       og_true=r["R2_orthogroup_proxy"], og=r["R2_orthogroup_proxy"], hog=r["R3_ML_group_N12"], hog_kind="unknown" if r["R3_ML_group_N12"] else "", residual_class="" if r["R3_ML_group_N12"] else "OG_only_HOG_unresolved",
                       state=r["state"], annotated=r["state"] in R.ANNOT_STATES, copy_class=r["copy_class"]))
    return ms


SEARCHED_IN_LARGEST_CLUSTER_ONLY = ("pseudogene_record", "unannot_candidate")       # states of the W34 table that were searched only inside the largest cluster of a family unit


def overlap_and_records(ms):
    """(second verifier, W12a / W12b) from the legacy member rows (one per family unit x haplotype x gene):
    ov   = per haplotype: gene x unit rows of T, distinct genes of T, genes of T in more than one family unit; per_unit[(unit, hap)]
           = genes of the unit's T that also sit in another unit. Family units OVERLAP: unit totals must never be summed as genes.
    rows = table rows (quantity, Gar, Mac, note) with row totals and distinct-gene totals side by side, per category.
    rec  = per haplotype and state searched in the largest cluster only: copies by category M / U / D / R (D is 0 by construction)."""
    units_of = {h: collections.defaultdict(set) for h in C.HAPS}; cat_of = {h: collections.defaultdict(set) for h in C.HAPS}
    rec = {h: {s: collections.Counter() for s in SEARCHED_IN_LARGEST_CLUSTER_ONLY} for h in C.HAPS}; nrow = {h: collections.Counter() for h in C.HAPS}
    for m in ms:
        b = C.bucket(m)
        if m["annotated"]:
            units_of[m["hap"]][m["gene"]].add(m["unit"]); cat_of[m["hap"]][m["gene"]].add(b); nrow[m["hap"]][b] += 1; nrow[m["hap"]]["T"] += 1
        elif m["state"] in SEARCHED_IN_LARGEST_CLUSTER_ONLY:
            rec[m["hap"]][m["state"]][b] += 1
    per_unit = collections.Counter()
    for h in C.HAPS:
        for gene, us in units_of[h].items():
            if len(us) > 1:
                for u in us:
                    per_unit[(u, h)] += 1
    ov = {h: dict(rows=nrow[h]["T"], distinct=len(units_of[h]), multi=sum(1 for us in units_of[h].values() if len(us) > 1)) for h in C.HAPS}; ov["per_unit"] = per_unit
    q = lambda name, f, note="": dict(quantity=name, Gar=f("Gar"), Mac=f("Mac"), note=note)
    rows = [q("T: gene x family-unit rows (sum of the unit rows of the R1 table)", lambda h: ov[h]["rows"], "a gene in two units is counted twice here: NEVER quote as a number of genes"),
            q("T: distinct annotated genes", lambda h: ov[h]["distinct"], "each gene once, whatever the number of units that hold it"),
            q("T: annotated genes in more than one family unit", lambda h: ov[h]["multi"], "the overlap of the family units"),
            q("T: rows minus distinct genes", lambda h: ov[h]["rows"] - ov[h]["distinct"], "extra rows that come from the overlap")]
    for b in ("M", "U", "D", "R"):
        rows.append(q(f"{b}: gene x family-unit rows", lambda h, b=b: nrow[h][b]))
        rows.append(q(f"{b}: distinct annotated genes with category {b} in at least one unit", lambda h, b=b: sum(1 for v in cat_of[h].values() if b in v), "a gene can have different categories in different units: these four rows do not add up to the distinct-gene T"))
    rows.append(q("distinct annotated genes with more than one category across units", lambda h: sum(1 for v in cat_of[h].values() if len(v) > 1), "reason why category totals of distinct genes are not a partition"))
    for s in SEARCHED_IN_LARGEST_CLUSTER_ONLY:
        for b in ("M", "U", "D", "R"):
            rows.append(q(f"records outside T, state {s}: category {b}", lambda h, s=s, b=b: rec[h][s][b],
                          "searched ONLY inside the largest cluster of a family unit: such a record can fall only in M or R; D = 0 is a consequence of where the search was made, not a result"))
    return ov, rows, rec


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pilot-run", default="CHECK_L14_CHECK_T1_17taxa_2026-12-01", help="folder name under RESULTS with the GFC09 tables of the pilot families")
    ap.add_argument("--date", default=datetime.date.today().isoformat()); a = ap.parse_args()
    D = GL.deps(); res = os.path.join(LANE, "RESULTS", f"GFC09_{a.date}"); os.makedirs(res, exist_ok=True); os.makedirs(BULK, exist_ok=True)
    comp = w32_components(D); ms = legacy_members(comp); by = collections.defaultdict(list)
    for m in ms:
        by[m["unit"]].append(m)
    lab = {u: v[0]["unit_label"] for u, v in by.items()}; ex = lambda u: dict(unit_label=lab.get(str(u).split("|")[0], ""))
    fam_rows, sub_rows, res_c, res_s, ct = [], [], [], [], []
    for u in sorted(by):
        sub = by[u]; annot = [m for m in sub if m["annotated"]]
        fam_rows += G9.decompose(sub, lambda m: [(m["unit"], "family")], lambda m: m["state"], counted, STATES, LEGACY, "R1 family unit", u, ex)
        sub_rows += G9.decompose(sub, lambda m: [(f"{m['unit']}|{m['og_true'] or 'no orthogroup'}", "orthogroup" if m["og_true"] else "residual_class")], lambda m: m["state"], counted, STATES, LEGACY, "R2 orthogroup (proxy of the W34 table)", u, ex)
        sub_rows += G9.decompose(sub, lambda m: [(f"{m['unit']}|{m['hog'] or 'no group'}", "group of unknown kind (build-1 ML N12 cut)" if m["hog"] else "residual_class")], lambda m: m["state"], counted, STATES, LEGACY, "R3 group (HISTORICAL build-1 ML tree cut at N12)", u, ex)
        c_, s_ = G9.resolution_tables(annot, LEGACY, u, og_key="og_true"); res_c += [dict(unit_label=lab[u], **r) for r in c_]; res_s += [dict(unit_label=lab[u], **r) for r in s_]
        ct += [dict(unit_label=lab[u], **r) for r in G9.component_types(annot, LEGACY, u)]
    G9.add_flags(fam_rows); G9.add_flags(sub_rows)
    bad = [r for r in fam_rows + sub_rows if r["check_sums"] != "ok"]
    ov, tot_rows, rec = overlap_and_records(ms)                  # fix round 2 (second verifier, W12a / W12b)
    for r in fam_rows:
        for h in C.HAPS:
            r[f"{h}_T_genes_also_in_another_family_unit"] = ov["per_unit"].get((r["unit"], h), 0)
    # ---- pilot rows of the named run (family level, view inclusive gap 500 kb >= 3)
    pilot, p_res, p_sc, p_ct = [], [], [], []; pdir = os.path.join(LANE, "RESULTS", a.pilot_run); pilot_heads = []
    for f in sorted(os.listdir(pdir)) if os.path.isdir(pdir) else []:
        com, rows = read_tsv(os.path.join(pdir, f)) if f.endswith(".tsv") and f.startswith("GFC09_") else ([], [])
        if f.startswith("GFC09_spatial_decomposition_"):
            pilot_heads.append(com[0].split(":")[0].strip() if com else "no header")      # the label the HOGweave run wrote itself (RECORD only through its gate)
            for r in rows:
                if r["view"] == "inclusive_gap500kb_min3" and r["level"].startswith("R1"):
                    for k in list(r):
                        if k.startswith(("Gar_", "Mac_", "d")) and r[k].lstrip("-").isdigit():
                            r[k] = int(r[k])
                        elif k.endswith(("f_matched", "f_clustered")) or k in ("d_f_matched", "share_of_difference_within_matched"):
                            r[k] = float(r[k]) if r[k] not in ("NA", "") else "NA"
                    r["unit_label"] = {"TRIM": "TRIM family (broad network repertoire)", "CTL": "C-type lectin family (broad network repertoire)"}.get(r["family"], r["family"]); pilot.append(r)
        elif f.startswith("GFC09_resolution_counts_"):
            p_res += rows
        elif f.startswith("GFC09_scatter_by_resolution_"):
            p_sc += rows
        elif f.startswith("GFC09_component_types_"):
            p_ct += [r for r in rows if r["view"] == "inclusive_gap500kb_min3"]
    G9.add_flags(pilot)
    # W12d: the label is the one the HOGweave run wrote in its own table headers, never static text
    pilot_label = ("RECORD = groups of the B4 run of record" if pilot_heads and set(pilot_heads) == {"RECORD"} else "CHECK = not the run of record" if pilot_heads and set(pilot_heads) == {"CHECK"}
                   else "label not readable from the pilot tables: " + ", ".join(sorted(set(pilot_heads)) or ["no pilot table found"]))
    rec_txt = lambda h, s: f"{rec[h][s]['M']} M / {rec[h][s]['R']} R / {rec[h][s]['D']} D"
    H = ["GFC-09 spatial decomposition of gene-family copy numbers (author input 2026-12-01, section O). TABLES ONLY; pre-freeze catalogue: PROVISIONAL. No gain or loss is inferred (no outgroup evidence).",
         "T = M + U + D + R; O = T - M; f_clustered = (M + U + R) / T; f_matched = M / T; delta = " + G9.DELTA,
         "universe 'legacy': " + LEGACY,
         f"universe 'pilot': network catalogue of TRIM and C-type lectin, HOGweave run {a.pilot_run} ({pilot_label}), view inclusive gap 500 kb >= 3",
         f"FAMILY UNITS OVERLAP (legacy universe): {ov['Gar']['multi']:,} Gar / {ov['Mac']['multi']:,} Mac annotated genes sit in more than one family unit. Row totals over the {len(fam_rows)} units = "
         f"{ov['Gar']['rows']:,} Gar / {ov['Mac']['rows']:,} Mac gene x unit rows; distinct annotated genes = {ov['Gar']['distinct']:,} Gar / {ov['Mac']['distinct']:,} Mac. NEVER sum units as genes; "
         f"column <hap>_T_genes_also_in_another_family_unit of the R1 table gives the overlap per unit; table GFC09_legacy_totals_rows_and_distinct_genes_{a.date}.tsv gives both totals side by side.",
         "RECORDS SEARCHED ONLY INSIDE THE LARGEST CLUSTER (legacy universe): pseudogene records and unannotated candidates were searched only inside the largest cluster of a family unit, so they can fall only in M or R, never in D "
         f"(this table: Gar pseudogene record {rec_txt('Gar', 'pseudogene_record')}, unannotated candidate {rec_txt('Gar', 'unannot_candidate')}; Mac {rec_txt('Mac', 'pseudogene_record')} and {rec_txt('Mac', 'unannot_candidate')}). "
         "They are outside T. A 'recovered' total built from the columns <hap>_<category>_pseudogene_record, <hap>_<category>_unannot_candidate or <hap>_T_<state> cannot hold a D copy by construction: D = 0 there is not a result.",
         "U = 0: " + C.NO_ABSENCE + ". In the legacy universe 34 Gar copies sit in clusters of W34 class U (projected position without an annotated family gene): they are counted in R here.",
         "pattern flags: DESCRIPTIVE, PROPOSAL; rules: " + "; ".join(f"{k}: {v}" for k, v in G9.FLAG_RULES.items()) + "; parameters " + "; ".join(f"{k}={round(v, 4)}" for k, v in G9.FLAG_PARAMS.items()),
         f"inputs: {R.W34_COPIES} (md5 {md5(R.W34_COPIES, 8)}); {R.W34_CLUSTERS} (md5 {md5(R.W34_CLUSTERS, 8)}); {GL.W32_PAIRS} (md5 {md5(GL.W32_PAIRS, 8)})"]
    lead = ["universe", "family", "unit_label", "level", "unit", "unit_kind", "Gar_T", "Gar_M", "Gar_U", "Gar_D", "Gar_R", "Gar_O", "Gar_f_clustered", "Gar_f_matched", "Mac_T", "Mac_M", "Mac_U", "Mac_D", "Mac_R", "Mac_O",
            "Mac_f_clustered", "Mac_f_matched", "dT", "dM", "dU", "dD", "dR", "dO", "delta_direction", "d_f_matched", "share_of_difference_within_matched", "pattern_flags_PROPOSAL", "flag_numbers"]
    cols = lambda rows: lead + [k for k in rows[0] if k not in lead]
    out = {}
    out["family"] = write_tsv(os.path.join(res, f"GFC09_legacy_decomposition_R1_family_{a.date}.tsv"), fam_rows, cols(fam_rows), H + ["one row per family unit (126); states of the W34 table kept apart in every category (<hap>_<category>_<state>); records outside T in <hap>_records_not_in_T"])
    out["sub"] = write_tsv(os.path.join(BULK, f"GFC09_legacy_decomposition_R2_R3_subfamily_{a.date}.tsv"), sub_rows, cols(sub_rows), H + ["one row per family unit x orthogroup (R2) and per family unit x historical group (R3); never sum R2 and R3 rows"])
    long_rows = G9.long_states(fam_rows, STATES, "state (W34 copy table)", counted)
    for r in long_rows:
        r["search_scope"] = "largest cluster of the family unit only (cannot fall in D)" if r["state"] in SEARCHED_IN_LARGEST_CLUSTER_ONLY else "whole genome"
    out["long"] = write_tsv(os.path.join(BULK, f"GFC09_legacy_category_by_state_long_{a.date}.tsv"), long_rows,
                            ["universe", "family", "level", "unit", "unit_kind", "haplotype", "category", "state_column", "state", "n_copies", "counted_in_T", "search_scope"], H)
    out["totals"] = write_tsv(os.path.join(res, f"GFC09_legacy_totals_rows_and_distinct_genes_{a.date}.tsv"), [dict(universe=LEGACY, **r) for r in tot_rows], ["universe", "quantity", "Gar", "Mac", "note"],
                              H + ["row totals of the R1 family table beside distinct-gene totals (second verifier, W12a), and the records searched only inside the largest cluster by category (W12b)"])
    dist = []
    for name, rows in (("R1 family unit", fam_rows), ("R2 orthogroup (proxy of the W34 table)", [r for r in sub_rows if r["level"].startswith("R2")]), ("R3 group (HISTORICAL build-1 ML tree cut at N12)", [r for r in sub_rows if r["level"].startswith("R3")])):
        dist += G9.distribution(rows, LEGACY, name)
    out["dist"] = write_tsv(os.path.join(res, f"GFC09_distribution_of_quantities_{a.date}.tsv"), dist, ["universe", "level", "quantity", "n_units", "median", "q1", "q3", "min", "max", "mean", "sd", "n_zero", "n_positive", "n_negative", "note"],
                            H + ["distribution of the continuous quantities over units, written before any class is read from them; the pilot universe has two families and is not a distribution (its rows are in the stacked-bar table)"])
    fc = []
    for name, rows in (("R1 family unit", fam_rows), ("R2 orthogroup (proxy of the W34 table)", [r for r in sub_rows if r["level"].startswith("R2")]), ("R3 group (HISTORICAL build-1 ML tree cut at N12)", [r for r in sub_rows if r["level"].startswith("R3")])):
        fc += [dict(universe=LEGACY, level=name, **r) for r in G9.flag_sweep(rows)]
    out["flags"] = write_tsv(os.path.join(res, f"GFC09_pattern_flag_counts_and_sweep_{a.date}.tsv"), fc, ["universe", "level", "default_setting", "min_abs", "frac", "df_min", "similar_frac", "min_T", "n_units"] + list(G9.FLAG_NAMES) + ["none", "more_than_one_flag"],
                             H + ["number of units under each flag over a grid of the PROPOSAL parameters (27 settings per level; default_setting = True marks the reported one); flags are not exclusive"])
    bars = G9.stacked_bars(fam_rows + pilot)
    # fix round 2 (second verifier, W13): the pilot rows carry M, R and the flags WITHOUT the neighbour window beside the reported ones
    w32 = {(r["universe"], r["unit"]): r for r in pilot if "Gar_M_W32_evidence_only" in r}
    for b in bars:
        x = w32.get((b["universe"], b["unit"])); na = "not applicable (legacy universe: W32 pair classes only, no neighbour window)" if not b["universe"].startswith("pilot") else "not in the pilot table (run made before hogweave 0.1.1)"
        b["M_W32_evidence_only"] = x[f"{b['haplotype']}_M_W32_evidence_only"] if x else na; b["R_W32_evidence_only"] = x[f"{b['haplotype']}_R_W32_evidence_only"] if x else na
        b["pattern_flags_W32_evidence_only_PROPOSAL"] = x["pattern_flags_W32_evidence_only_PROPOSAL"] if x else na
        b["T_genes_also_in_another_family_unit"] = ov["per_unit"].get((b["unit"], b["haplotype"]), 0) if not b["universe"].startswith("pilot") else "not applicable (one family = one unit)"
    out["bars"] = write_tsv(os.path.join(res, f"GFC09_plot_ready_paired_stacked_bars_{a.date}.tsv"), bars, list(bars[0].keys()),
                            H + ["plot-ready: one row per family x haplotype (matched M vs outside matched O; D / U / R as columns). Legacy and pilot rows are DIFFERENT universes (column universe): never drawn on one axis as if comparable"])
    sl = G9.shortlist(fam_rows)
    out["shortlist"] = write_tsv(os.path.join(res, f"GFC09_shortlist_families_per_flag_{a.date}.tsv"), sl, list(sl[0].keys()) if sl else ["flag"], H + ["suggested families per flag (legacy universe, family units): the six with the largest |dT| (similar-totals flag: largest |d f_matched|); a suggestion with its numbers, not a selection"])
    rc = res_c + [dict(unit_label="", **r) for r in p_res]
    out["res"] = write_tsv(os.path.join(res, f"GFC09_resolution_counts_all_families_{a.date}.tsv"), rc, ["universe", "family", "unit_label", "view", "stage", "resolution", "quantity", "Gar", "Mac", "difference_Gar_minus_Mac", "note"],
                           H + ["Gar and Mac counts at each resolution R1-R6 per family (author input section P), so that equal totals with different finer levels can be read; legacy rows = annotated copies; R3 of the legacy universe = historical groups of unknown kind; R7 not built"])
    sc = res_s + [dict(unit_label="", **r) for r in p_sc]
    out["scatter"] = write_tsv(os.path.join(BULK, f"GFC09_plot_ready_scatter_by_resolution_{a.date}.tsv"), sc, ["universe", "family", "unit_label", "view", "stage", "resolution", "unit", "unit_kind", "n_Gar", "n_Mac", "state"],
                               H + ["plot-ready: one point per unit at each resolution (copies in Gar, copies in Mac); NA = not counted, never zero"])
    r1 = [r for r in sc if r["resolution"].startswith("R1")]
    out["scatter_R1"] = write_tsv(os.path.join(res, f"GFC09_plot_ready_scatter_R1_family_{a.date}.tsv"), r1, ["universe", "family", "unit_label", "view", "stage", "resolution", "unit", "unit_kind", "n_Gar", "n_Mac", "state"], H + ["the R1 points of the scatter table (the full table with R2-R5 is on D:)"])
    cta = ct + [dict(unit_label="", **r) for r in p_ct]
    out["ct"] = write_tsv(os.path.join(res, f"GFC09_component_types_all_families_{a.date}.tsv"), cta, ["universe", "family", "unit_label", "view", "stage", "component_type", "cluster_loci_Gar_to_Mac", "n_components", "copies_Gar", "copies_Mac"],
                          H + ["matched components by type; one-to-many and many-to-many are kept (counted once). Legacy: components of the W32 pair table among the clusters that rule B classes as matched"])
    c = G9.flag_counts(fam_rows); tot = {f"{h}_{b}": sum(r[f"{h}_{b}"] for r in fam_rows) for h in C.HAPS for b in ("T", "M", "U", "D", "R")}
    print("legacy family units:", len(fam_rows), "| sum-check failures:", len(bad), "| ROW totals (gene x unit rows; units overlap, not genes):", tot)
    print("distinct annotated genes:", {h: ov[h]["distinct"] for h in C.HAPS}, "| genes in more than one family unit:", {h: ov[h]["multi"] for h in C.HAPS}, "| gene x unit rows:", {h: ov[h]["rows"] for h in C.HAPS})
    print("records searched only inside the largest cluster, by category:", {h: {s: dict(rec[h][s]) for s in rec[h]} for h in C.HAPS})
    print("pilot label read from the pilot tables:", pilot_label)
    print("flags (default PROPOSAL parameters):", c)
    for r in dist:
        if r["level"].startswith("R1") and r["quantity"] in ("dT", "dM", "dO", "abs_dT", "d_f_matched", "share_of_difference_within_matched", "Gar_f_matched", "Mac_f_matched") or (r["level"].startswith("R1") and r["quantity"].startswith("units")):
            print("  ", r["quantity"], "n", r["n_units"], "median", r["median"], "IQR", r.get("q1"), r.get("q3"), "range", r.get("min"), r.get("max"), "+/0/-", r.get("n_positive"), r.get("n_zero"), r.get("n_negative"))
    for r in pilot:
        print("pilot", r["family"], r["stage"], {k: r[k] for k in ("Gar_T", "Gar_M", "Gar_D", "Gar_R", "Mac_T", "Mac_M", "Mac_D", "Mac_R", "dT", "dM", "dO", "pattern_flags_PROPOSAL")})
    for k, p in out.items():
        print(k, p)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
