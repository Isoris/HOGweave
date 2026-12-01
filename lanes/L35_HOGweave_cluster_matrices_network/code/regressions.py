"""Two historical regressions of lane L35 (POS-, known answer; reference tables are read-only):

 R1 components : universe = the W32 cluster table (loci taken by their W32 id); the W32 pair table is converted by the rule of
                 the pilot (one row per supported positional line: B, C1, C2) and goes through gfcgraph add_locus_matches /
                 build_components; the component multiplicities must equal L20
                 real_components_default_2026-11-30.tsv (edges = all: 285 1:1, 6 1:2, 13 2:1, 5 2:2, 1 4:3, 1 5:3).
 R2 T/M/U/D/R  : the W34 inputs (work\\01_copies.tsv, work_ruleB\\02_clusters.tsv with the rule-B class of each cluster)
                 go through hogweave.core.tmudr; T, M, U, D, R per family unit x haplotype must equal
                 W34_TMUDR_per_family_ruleB_2026-11-29.tsv, variant V2. The adapter tests the AGGREGATOR (bucket of a copy from
                 the state of its cluster, one copy once per unit, sums); the class of each cluster is taken from the W34 table.
                 In W34 a cluster of class U is 'projected position without an annotated family gene' (no callable check): it is
                 passed here as the legacy U state so that the historical table can be reproduced; under decision 38b the same
                 clusters are 'counterpart not tested' (R): both readings are written side by side.

    python -B regressions.py            # writes RESULTS\\REGRESSION_*_<date>.tsv, exit code 1 on a difference
"""
import collections, datetime, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
from hogweave import core as C, graphlayer as GL
from hogweave.tables import read_tsv, write_tsv, md5

LANE = os.path.dirname(HERE)
L20_COMPONENTS = os.path.join(GL.WL, "L20_FC05_correspondence_controls", "RESULTS", "real_components_default_2026-11-30.tsv")
W34_COPIES = r"F:\data\manuscript_ready\_worklines_2026-11-26\W34_copy_decomposition_TMUDR\work\01_copies.tsv"
W34_CLUSTERS = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L01_W34_idmap_fix\work_ruleB\02_clusters.tsv"
W34_TABLE = os.path.join(GL.WL, "L01_W34_idmap_fix", "RESULTS", "final_ruleB", "W34_TMUDR_per_family_ruleB_2026-11-29.tsv")
ANNOT_STATES = ("intact", "disrupted", "orf_not_checked")              # W34 w34_common.ANNOT_STATES: the copies counted in T
PRIORITY = {"M": 0, "U": 1, "R": 2, "D": 3}                           # W34 collapse rule: one gene carried by two labels counts once, in its highest bucket
STATE_OF_CLASS = {"M": "matched", "U": "counterpart_absent_callable", "R": "unresolved"}


def components_regression(D=None):
    """-> (rows of the comparison, ok)"""
    D = D or GL.deps(); G = D.G
    from gfcgraph import settings, model
    g = model.Graph(settings.make()); vid = "L35_regression_W32"; loci = []
    for r in read_tsv(GL.W32_CLUSTERS)[1]:
        n = f"LC|{vid}|{r['gfc_id']}|{r['hap']}|{r['chrom']}:{r['start']}-{r['end']}"; k = 1
        while n in g.nodes:
            k += 1; n = n.split("#")[0] + f"#{k}"
        g.add_node(n, "locus", view=vid, group="LB|" + r["gfc_id"], group_kind="label", hap=r["hap"], chrom=r["chrom"], start=int(r["start"]), end=int(r["end"]), kind="cluster",
                   n_members=int(r["copies"]), attrs={"source_cluster_id": r["cluster_id"]})
        loci.append(dict(locus=n, hap=r["hap"], chrom=r["chrom"], start=int(r["start"]), end=int(r["end"]), kind="cluster", n_members=int(r["copies"]), label=r["gfc_id"], cluster_id=r["cluster_id"]))
    g.meta.setdefault("views", {})[vid] = dict(name=vid, locus_source="imported W32 cluster calls", n_loci=len(loci))
    by_id = {a["cluster_id"]: a for a in loci}; rows = []
    for r in read_tsv(GL.W32_PAIRS)[1]:                               # the same conversion as the pilot (one row per supported positional line), loci taken by their W32 id
        a, b = by_id[r["Gar_cluster"]], by_id[r["Mac_cluster"]]
        for col, t in GL.W32_TYPES.items():
            if r.get(col) == "True":
                rows.append(dict(evidence_type=t, locus_a=a["locus"], locus_b=b["locus"], method_version="W32 pair table"))
    n = G.add_locus_matches(g, vid, rows, source="L35 regression"); comps = G.build_components(g, vid, "all")
    got = GL.shapes(D, g, comps)
    ev = collections.Counter(e["evidence_type"] for e in g.edges_of("locus_match"))
    want, want_ev = {}, {}
    for r in read_tsv(L20_COMPONENTS)[1]:
        if r["edges"] == "all" and r["what"] == "components by multiplicity":
            want[r["key"]] = int(r["n"])
        if r["edges"] == "all" and r["what"] == "edges by evidence type" and r["key"] in GL.W32_TYPES.values():
            want_ev[r["key"]] = int(r["n"])
    out = [dict(regression="R1 components on the W32 universe", key=k, expected_L20=want.get(k, 0), observed_L35=got.get(k, 0), verdict="PASS" if want.get(k, 0) == got.get(k, 0) else "FAIL")
           for k in sorted(set(want) | set(got))]
    out += [dict(regression="R1 locus_match edges by evidence type", key=k, expected_L20=want_ev.get(k, 0), observed_L35=ev.get(k, 0), verdict="PASS" if want_ev.get(k, 0) == ev.get(k, 0) else "FAIL")
            for k in sorted(set(want_ev) | set(ev))]
    # the same pairs resolved by COORDINATES, as the pilot does on its own loci (label of the pair = label of the locus)
    r2, rel, log = GL.w32_evidence([dict(a) for a in loci], {a["label"] for a in loci})
    out.append(dict(regression="R1 note: pairs resolved by coordinates without the label (pilot route)", key="pairs hitting several W32 loci", expected_L20="",
                    observed_L35=log["pairs_hitting_several_loci"], verdict="INFO"))
    return out, all(r["verdict"] != "FAIL" for r in out)


def w34_members(variant="V2", legacy_u=True):
    """member rows from the W34 copy table: one per (family unit, haplotype, gene), in its highest bucket (W34 collapse rule),
    annotated copies only. legacy_u = False: a cluster of W34 class U is 'unresolved' (decision 38b)."""
    cls = {r["R4_cluster_id"]: r[f"class_{variant}"] for r in read_tsv(W34_CLUSTERS)[1]}
    best = {}
    for r in read_tsv(W34_COPIES)[1]:
        if r["state"] not in ANNOT_STATES:
            continue
        cid = r["R4_cluster_id"]; b = cls[cid] if cid else "D"
        k = (r["R1_family_unit"], r["hap"], r["gene_id"])
        if k not in best or PRIORITY[b] < PRIORITY[best[k][0]]:
            best[k] = (b, r, cid)
    ms = []
    for (unit, hap, gene), (b, r, cid) in sorted(best.items()):
        state = STATE_OF_CLASS.get(b, "unresolved")
        if b == "U" and not legacy_u:
            state = "unresolved"
        ms.append(dict(copy_id=f"{unit}|{hap}|{gene}", hap=hap, chrom=r["chrom"], start=int(r["start"]), end=int(r["end"]), strand=r["strand"], locus=f"{unit}|{cid}" if b != "D" else f"D|{unit}|{hap}|{gene}",
                       locus_kind="cluster" if b != "D" else "single", component=f"CM|{cid}" if b == "M" else "", r5_state=state, og=unit, og_revised="", hog=r["R3_ML_group_N12"],
                       hog_kind="unknown" if r["R3_ML_group_N12"] else "", residual_class="" if r["R3_ML_group_N12"] else "OG_only_HOG_unresolved", annotated=True, copy_class=r["copy_class"], integrity=r["state"],
                       og_true=r["R2_orthogroup_proxy"], unit_label=r["R1_family_unit_label"]))
    return ms


def tmudr_regression(variant="V2"):
    ms = w34_members(variant, True); got = {r["group"]: r for r in C.tmudr(ms, "OG")}
    alt = {r["group"]: r for r in C.tmudr(w34_members(variant, False), "OG")}
    want = {}
    for r in read_tsv(W34_TABLE)[1]:
        if r["variant"] == variant:
            want[(r["R1_family_unit"], r["hap"])] = r
    out = []; nbad = 0
    for unit in sorted({u for u, _ in want} | {g for g in got if not g.startswith("ALL")}):
        for hap in C.HAPS:
            w = want.get((unit, hap)); o = got.get(unit); a = alt.get(unit)
            row = dict(regression=f"R2 T/M/U/D/R per family unit, variant {variant}", family_unit=unit, family_label=w["R1_family_unit_label"] if w else "", hap=hap)
            diff = []
            for b in ("T", "M", "U", "D", "R"):
                e = int(w[b]) if w else "missing"; x = o[f"{hap}_{b}"] if o else "missing"
                row[f"W34_{b}"] = e; row[f"L35_{b}"] = x
                if e != x:
                    diff.append(b)
            row["L35_U_decision38b"] = a[f"{hap}_U"] if a else ""; row["L35_R_decision38b"] = a[f"{hap}_R"] if a else ""
            row["verdict"] = "PASS" if not diff else "FAIL"; row["differs_in"] = ";".join(diff); nbad += bool(diff)
            row["cause"] = "" if not diff else "{definition} or {data version}: to be traced"
            out.append(row)
    tot = got.get("ALL (family universe of the view)", {}); ta = alt.get("ALL (family universe of the view)", {})
    summary = dict(units=len({u for u, _ in want}), rows_compared=len(out), rows_differing=nbad,
                   totals_L35={f"{h}_{b}": tot.get(f"{h}_{b}") for h in C.HAPS for b in ("T", "M", "U", "D", "R")},
                   totals_L35_decision38b={f"{h}_{b}": ta.get(f"{h}_{b}") for h in C.HAPS for b in ("T", "M", "U", "D", "R")},
                   totals_W34={f"{h}_{b}": sum(int(w[b]) for (u, hh), w in want.items() if hh == h) for h in C.HAPS for b in ("T", "M", "U", "D", "R")})
    return out, nbad == 0, summary


def catalogue_wide(out_dir, date):
    """Step 2 of the brief, HISTORICAL layers only (132-label catalogue on LiftOn, W32 / W34 clusters, rule B classes, original OG proxy and the
    build-1 ML N12 cut): the same aggregators per family unit. Written only when called with --catalogue-wide."""
    ms = w34_members("V2", False); by = collections.defaultdict(list)
    for m in ms:
        by[m["og"]].append(dict(m, og=m["og_true"]))
    tall, rep, occ = [], [], []
    for unit in sorted(by):
        sub = by[unit]; lab = sub[0]["unit_label"]
        for lv in ("OG", "HOG"):
            rp = C.repertoire(sub, lv)
            tall += [dict(family_unit=unit, family_label=lab, **r) for r in C.group_tally(rp, sub, lv)]
            rep += [dict(family_unit=unit, family_label=lab, **r) for r in rp]
            occ += [dict(family_unit=unit, family_label=lab, level=lv, **r) for r in C.occupancy_summary(C.occupancy(sub, lv))]
    H = ["HISTORICAL layers, NOT the B4 groups: catalogue of 126 family units on LiftOn (W34 copy table, annotated copies), W32 / W34 clusters (500 kb, >= 3), rule B classes; "
         "OG = W34 R2 orthogroup proxy; HOG = build-1 ML tree cut at N12 (Fig. 3B / 3D source; residual kind not recorded in that scheme)",
         "U follows decision 38b here (W34 class U = counterpart not tested -> unresolved). PROVISIONAL (pre-freeze catalogue). No P value."]
    cols = lambda rows, lead: lead + [k for k in rows[0] if k not in lead]
    p1 = write_tsv(os.path.join(out_dir, f"catalogue_wide_HISTORICAL_group_tally_{date}.tsv"), tall, cols(tall, ["family_unit", "family_label", "level", "group_class", "category"]), H)
    p2 = write_tsv(os.path.join(out_dir, f"catalogue_wide_HISTORICAL_group_repertoire_{date}.tsv"), rep, cols(rep, ["family_unit", "family_label", "level", "group"]), H)
    p3 = write_tsv(os.path.join(out_dir, f"catalogue_wide_HISTORICAL_occupancy_summary_{date}.tsv"), occ, cols(occ, ["family_unit", "family_label", "level", "hap"]), H)
    return [p1, p2, p3], dict(units=len(by), members=len(ms))


def main():
    date = datetime.date.today().isoformat(); res = os.path.join(LANE, "RESULTS"); ok = True
    r1, ok1 = components_regression()
    write_tsv(os.path.join(res, f"REGRESSION_components_vs_L20_{date}.tsv"), r1, ["regression", "key", "expected_L20", "observed_L35", "verdict"],
              ["POS- regression (known answer): W32 cluster table as the universe, W32 pair table through the L35 conversion and gfcgraph; reference " + L20_COMPONENTS,
               f"inputs: {GL.W32_CLUSTERS} (md5 {md5(GL.W32_CLUSTERS, 8)}); {GL.W32_PAIRS} (md5 {md5(GL.W32_PAIRS, 8)}); pre-freeze catalogue, assembly coordinates unchanged since v1.0"])
    for r in r1:
        print(r["verdict"], r["regression"], r["key"], r["expected_L20"], r["observed_L35"])
    r2, ok2, s2 = tmudr_regression()
    cols = ["regression", "family_unit", "family_label", "hap"] + [f"{p}_{b}" for b in ("T", "M", "U", "D", "R") for p in ("W34", "L35")] + ["L35_U_decision38b", "L35_R_decision38b", "verdict", "differs_in", "cause"]
    write_tsv(os.path.join(res, f"REGRESSION_TMUDR_vs_W34_ruleB_{date}.tsv"), r2, cols,
              ["POS- regression (known answer): W34 copy table + rule-B cluster classes through hogweave.core.tmudr; reference " + W34_TABLE + " (variant V2, annotated copies)",
               "L35_U / L35_R = legacy reading (W34 class U kept as U, needed to reproduce the table); L35_U_decision38b / L35_R_decision38b = the same clusters as 'counterpart not tested' (U = 0, counted in R)",
               f"summary: {s2}"])
    print("R2 T/M/U/D/R vs W34 rule B:", s2)
    if "--catalogue-wide" in sys.argv:
        paths, info = catalogue_wide(res, date); print("catalogue-wide (historical layers):", info, paths)
    return 0 if (ok1 and ok2) else 1


if __name__ == "__main__":
    sys.exit(main())
