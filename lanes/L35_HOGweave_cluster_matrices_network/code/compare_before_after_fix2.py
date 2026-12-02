"""Before / after of fix round 2 (lane L35): reads the record outputs kept under ..._before_fix2 and the rerun, prints the numbers
of record side by side and writes RESULTS\\BEFORE_AFTER_fix_round2_<date>.tsv. Read-only on both folders; csv only (no pandas).

    python -X utf8 -B compare_before_after_fix2.py
"""
import collections, csv, glob, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
from hogweave.tables import read_tsv, write_tsv

RUN = "RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01"; BULK = "D:/_WL_GFC_SD_closure_2026-11-29_data/L35_2026-12-01"; DATE = "2026-12-01"
A, B = os.path.join(BULK, RUN + "_before_fix2"), os.path.join(BULK, RUN); V = "inclusive_gap500kb_min3"
G_A, G_B = os.path.join(BULK, "GFC09_2026-12-01_before_fix2", "RESULTS_copy"), os.path.join(HERE, "..", "RESULTS", "GFC09_2026-12-01")      # the before copy of the small legacy tables sits on D: (F: is nearly full)
out = []


def one(root, fam, prod, ext="tsv"):
    f = sorted(glob.glob(os.path.join(root, fam, f"{prod}_{fam}_*.{ext}")))
    return f[0] if f else None


def rows(root, fam, prod):
    p = one(root, fam, prod)
    return read_tsv(p) if p else ([], [])


def add(block, fam, quantity, before, after, cause=""):
    same = str(before) == str(after)
    out.append(dict(block=block, family=fam, quantity=quantity, before=before, after=after, changed="no" if same else "YES", cause=cause if not same else ""))


for fam in ("TRIM", "CTL"):
    for stage in ("recovered", "annotated"):
        t = {}
        for tag, root in (("a", A), ("b", B)):
            r = [x for x in rows(root, fam, "spatial_decomposition")[1] if x["view"] == V and x["stage"] == stage and x["level"] == "HOG" and x["group"].startswith("ALL")][0]
            t[tag] = "; ".join(f"{h} {r[h + '_T']} = {r[h + '_M']} + {r[h + '_U']} + {r[h + '_D']} + {r[h + '_R']}" for h in ("Gar", "Mac"))
        add("T = M + U + D + R", fam, f"{stage}, view inclusive >= 3", t["a"], t["b"])
    for tag_q, sel in (("group columns (HOG, recovered)", lambda x: x["view"] == V and x["stage"] == "recovered" and x["level"] == "HOG"), ("orthogroup columns (OG, recovered)", lambda x: x["view"] == V and x["stage"] == "recovered" and x["level"] == "OG")):
        v = []
        for root in (A, B):
            r = [x for x in rows(root, fam, "matrix_sizes")[1] if sel(x)][0]
            v.append(f"{r['group_columns']} group columns ({r.get('residual_group_columns', '')} residual), {r['residual_class_columns']} residual-class columns, {r['cluster_rows']} cluster rows")
        add("matrices", fam, tag_q, v[0], v[1])
    v = []
    for root in (A, B):
        r = [x for x in rows(root, fam, "cluster_components_summary")[1] if x["view"] == V and x["component_set"] == "all" and x["what"] == "components by multiplicity"]
        v.append(f"{sum(int(x['n']) for x in r)} matched components (" + "; ".join(f"{x['key']} x {x['n']}" for x in r) + ")")
    add("correspondence", fam, "matched components, component set all", v[0], v[1])
    v = []
    for root in (A, B):
        r = [x for x in rows(root, fam, "species_only_groups")[1] if x["view"] == V and x["stage"] == "recovered" and x["level"] == "HOG"]
        c = collections.Counter((x["repertoire_class"].replace("observed_only_", ""), "residual" if x["group_kind"] == "residual" else "not residual", x["species_only_class_counterpart_loci"].replace("observed_only_", "")) for x in r)
        v.append("; ".join(f"{k[0]} {k[1]} {k[2]} = {n}" for k, n in sorted(c.items())))
    add("species-only groups", fam, "lane rule (all candidate types), counterpart-loci scope", v[0], v[1])
    r = [x for x in rows(B, fam, "species_only_groups")[1] if x["view"] == V and x["stage"] == "recovered" and x["level"] == "HOG"]
    c = collections.Counter((x["repertoire_class"].replace("observed_only_", ""), "residual" if x["group_kind"] == "residual" else "not residual", x["species_only_class_same_OG_candidates_only_counterpart_loci"].replace("observed_only_", "")) for x in r)
    add("species-only groups", fam, "NEW: narrower definition (same-orthogroup candidates only), counterpart-loci scope", "not written", "; ".join(f"{k[0]} {k[1]} {k[2]} = {n}" for k, n in sorted(c.items())), "{definition}: second tally added beside the lane rule (W05)")
    for sfx, name in (("_counterpart_loci", "counterpart-loci scope"), ("", "whole-haplotype scope")):
        n = collections.Counter(x["repertoire_class"].replace("observed_only_", "") for x in r if x["only_candidates_lack_an_orthogroup" + sfx] == "True")
        nw = sum(1 for x in r if x["species_only_class" + sfx] == "observed_only_with_unresolved_candidate")
        add("species-only groups", fam, f"NEW: groups whose ONLY candidates are copies without an orthogroup, {name}", "not written", f"{sum(n.values())} of {nw} groups with an unresolved candidate ({dict(n)})", "{definition}: column added (W05)")
    # network
    ea, eb = rows(A, fam, "cluster_network_edges")[1], rows(B, fam, "cluster_network_edges")[1]
    ca = collections.Counter(x["edge_type"] for x in ea if x["view"] == V); cb = collections.Counter(x["edge_type"] for x in eb if x["view"] == V)
    add("network", fam, "edges by type, view inclusive >= 3", dict(sorted(ca.items())), dict(sorted(cb.items())))
    add("network", fam, "composition_HOG edges: shared_groups filled", f"{sum(1 for x in ea if x['view'] == V and x['edge_type'] == 'composition_HOG' and x['shared_groups'])} of {ca['composition_HOG']}",
        f"{sum(1 for x in eb if x['view'] == V and x['edge_type'] == 'composition_HOG' and x['shared_groups'])} of {cb['composition_HOG']}", "{definition}: shared groups named with their kind (W06)")
    cc = collections.Counter(x["edge_class"] for x in eb if x["view"] == V and x["edge_type"] == "composition_HOG")
    add("network", fam, "composition_HOG edges by class", "no class (all read as 'shared tree group')", "; ".join(f"{k} = {n}" for k, n in sorted(cc.items())), "{definition}: edges resting on residual groups marked (W06)")
    # occupancy
    for tag, root in (("a", A), ("b", B)):
        t[tag] = [x for x in rows(root, fam, "NEG_occupancy_label_shuffle")[1] if x["view"] == V and x["stage"] == "recovered"][0]
    f = lambda x: f"called {x['observed_called']} of {x['observed_tested']}; shuffle median {x['null_median_called']} ({x['null_q025']}-{x['null_q975']}); P_low {x['P_low']}"
    add("occupancy", fam, "NEG- label shuffle, numbers", f(t["a"]), f(t["b"]))
    add("occupancy", fam, "reading written in the table", "none", t["b"].get("reading_PROPOSAL", ""), "{definition}: statement printed per family with the shuffle of the same run (W14)")
    # M by evidence, GFC-09
    for tag, root in (("a", A), ("b", B)):
        r = [x for x in rows(root, fam, "M_by_positional_evidence")[1] if x["view"] == V and x["stage"] == "recovered"]
        t[tag] = "; ".join(f"{x['hap']} M either {x['M_either_reported']} / W32 only {x['M_W32_only']}; R reported {x['R_reported']} / W32 only {x['R_under_W32_only']}" for x in r)
    add("M by positional evidence", fam, "recovered", t["a"], t["b"])
    for stage in ("recovered", "annotated"):
        for tag, root in (("a", A), ("b", B)):
            t[tag] = [x for x in rows(root, fam, "GFC09_spatial_decomposition")[1] if x["view"] == V and x["stage"] == stage and x["level"].startswith("R1")][0]
        f = lambda x: f"dT {x['dT']} = dM {x['dM']} + dU {x['dU']} + dD {x['dD']} + dR {x['dR']}; flags {x['pattern_flags_PROPOSAL']}"
        add("GFC-09 family row (Gar minus Mac)", fam, f"{stage}: reported (W32 or window)", f(t["a"]), f(t["b"]))
        x = t["b"]
        add("GFC-09 family row (Gar minus Mac)", fam, f"NEW {stage}: W32 evidence only", "not written (flags not recomputed)",
            f"M Gar {x['Gar_M_W32_evidence_only']} / Mac {x['Mac_M_W32_evidence_only']}; R {x['Gar_R_W32_evidence_only']} / {x['Mac_R_W32_evidence_only']}; dM {x['dM_W32_evidence_only']}; dO {x['dO_W32_evidence_only']}; flags {x['pattern_flags_W32_evidence_only_PROPOSAL']}",
            "{definition}: same row without the neighbour window (PROPOSAL evidence type), side by side (W13)")
    # acceptance
    aa, ab = rows(A, fam, "ACCEPTANCE")[1], rows(B, fam, "ACCEPTANCE")[1]
    add("acceptance", fam, "rows by verdict", dict(collections.Counter(x["verdict"] for x in aa)), dict(collections.Counter(x["verdict"] for x in ab)), "{definition}: checks added (O7 per view, external known answers, planted fixtures)")
    kb = collections.Counter((x["check_kind"], x["verdict"]) for x in ab)
    add("acceptance", fam, "by check kind", "no check_kind column (one PASS count)", "; ".join(f"{k[0]}: {n} {k[1]}" for k, n in sorted(kb.items())), "{definition}: each check states what it is (W10)")
    for x in ab:
        if x["check_kind"] == "external known answer":
            add("acceptance", fam, "external known answer: " + x["check"][:90], "PASS" if any(y["check"] == x["check"] and y["verdict"] == "PASS" for y in aa) else ("INFO" if any(y["check"] == x["check"] for y in aa) else "not checked"), x["verdict"],
                "{definition}: new check" if not any(y["check"] == x["check"] for y in aa) else "")
    # headers
    for prod in ("spatial_decomposition", "GFC09_spatial_decomposition", "ACCEPTANCE"):
        for tag, root in (("a", A), ("b", B)):
            com = rows(root, fam, prod)[0]
            t[tag] = "; ".join(sorted({("Mac minus Gar" if c.startswith("delta = Mac minus Gar") else "Gar minus Mac" if ("delta = Gar minus Mac" in c or c.startswith("sign convention of this lane: Gar minus Mac")) else "") for c in com} - {""}))
        add("headers", fam, f"{prod}: sign conventions stated as the convention of the table", t["a"], t["b"], "{execution version}: one convention in every header; both column sets named (W12c)")
    com = rows(B, fam, "ACCEPTANCE")[0]
    add("headers", fam, "RECORD provenance line with {missing provenance field}", "absent", "present" if any("{missing provenance field}" in c for c in com) else "absent", "{missing provenance field}: stated in every RECORD header (W08)")
    add("headers", fam, "version", [c for c in rows(A, fam, "ACCEPTANCE")[0] if c.startswith("hogweave")][0].split(";")[0], [c for c in com if c.startswith("hogweave")][0].split(";")[0], "{execution version}")

# legacy GFC-09
for prod in ("GFC09_legacy_decomposition_R1_family", "GFC09_plot_ready_paired_stacked_bars"):
    pa, pb = os.path.join(G_A, f"{prod}_{DATE}.tsv"), os.path.join(G_B, f"{prod}_{DATE}.tsv")
    if not (os.path.exists(pa) and os.path.exists(pb)):
        add("GFC-09 legacy", "all", prod, "file " + ("found" if os.path.exists(pa) else "not found"), "file " + ("found" if os.path.exists(pb) else "not found")); continue
    (ca, ra), (cb, rb) = read_tsv(pa), read_tsv(pb)
    if prod.endswith("R1_family"):
        tot = lambda r: "; ".join(f"{h} T {sum(int(x[h + '_T']) for x in r)} M {sum(int(x[h + '_M']) for x in r)} D {sum(int(x[h + '_D']) for x in r)} R {sum(int(x[h + '_R']) for x in r)}" for h in ("Gar", "Mac"))
        add("GFC-09 legacy", "all", "row totals over the 126 family units (gene x unit rows)", tot(ra), tot(rb))
        fl = lambda r: dict(sorted(collections.Counter(f for x in r for f in x["pattern_flags_PROPOSAL"].split(";")).items()))
        add("GFC-09 legacy", "all", "units per pattern flag", fl(ra), fl(rb))
        add("GFC-09 legacy", "all", "header: overlap of family units and distinct-gene totals", "absent" if not any("overlap" in c.lower() for c in ca) else "present", next((c[:330] for c in cb if c.startswith("FAMILY UNITS OVERLAP")), "absent"), "{definition}: header line added (W12a)")
        add("GFC-09 legacy", "all", "header: records searched only inside the largest cluster", "absent" if not any("only inside the largest cluster" in c and "never in D" in c for c in ca) else "present",
            next((c[:330] for c in cb if c.startswith("RECORDS SEARCHED ONLY")), "absent"), "{definition}: header line added (W12b)")
        g = lambda com: next((c.split("HOGweave run")[1].split(", view")[0].strip() for c in com if c.startswith("universe 'pilot'")), "")
        add("GFC-09 legacy", "all", "header: label of the pilot run", g(ca), g(cb), "{execution version}: label read from the pilot tables, no static text (W12d)")
        add("GFC-09 legacy", "all", "header: sign conventions stated", "; ".join(sorted({"Gar minus Mac" for c in ca if "delta = Gar minus Mac" in c} | {"Mac minus Gar" for c in ca if "delta = Mac minus Gar" in c})),
            "; ".join(sorted({"Gar minus Mac" for c in cb if "delta = Gar minus Mac" in c} | {"Mac minus Gar" for c in cb if "delta = Mac minus Gar" in c})))
    else:
        pil = lambda r: "; ".join(f"{x['family']} {x['haplotype']} {x['universe'].split('stage ')[-1].rstrip(')')} T {x['T']} M {x['matched_M']} R {x['R']} flags {x['pattern_flags_PROPOSAL']}" for x in r if x["universe"].startswith("pilot"))
        add("GFC-09 legacy", "pilot rows", "stacked bars, pilot rows", pil(ra), pil(rb))
p = os.path.join(HERE, "..", "RESULTS", f"BEFORE_AFTER_fix_round2_{DATE}.tsv")
write_tsv(p, out, ["block", "family", "quantity", "before", "after", "changed", "cause"],
          [f"lane L35, fix round 2: before = hogweave 0.1.0 outputs kept in {A}; after = hogweave 0.1.1 rerun in {B}; run of record {RUN}; view inclusive gap 500 kb >= 3 unless said",
           "changed = YES marks a number or wording that differs; the cause is named in braces. Rows marked NEW are quantities that the before outputs did not hold."])
for r in out:
    print(f"[{r['changed']:3}] {r['block']} | {r['family']} | {r['quantity']}\n        before: {r['before']}\n        after : {r['after']}" + (f"\n        cause : {r['cause']}" if r["cause"] else ""))
print("written", p, "| rows", len(out), "| changed", sum(r["changed"] == "YES" for r in out))
