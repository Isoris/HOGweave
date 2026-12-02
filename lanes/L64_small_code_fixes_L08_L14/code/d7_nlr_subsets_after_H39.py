"""L64 fix round (read-only on every input): the NLR tree-input subsets after coordinator decision H39 (gfcgraph 0.7.5: NEG- pool =
Pfam-annotated proteins sharing no Pfam accession with a network node; floor = median over 200 draws; kept copies with the span of
their gene model; reference median without models under 100 residues), beside the L59 run (0.7.3) and the 0.7.4 rerun.
Writes RESULTS\\NLR_subsets_after_H39_2026-12-01.tsv, NLR_kept_copies_after_fix_2026-12-01.tsv and NLR_after_H39_summary_2026-12-01.json.
"""
import csv, json, os
WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"; L = os.path.join(WL, "L64_small_code_fixes_L08_L14", "RESULTS"); R = os.path.join(WL, "L08_copy_catalogue_hog_graph", "RESULTS")
RUNS = {"L59_gfc073_rule_off": os.path.join(L, "NLR_before_L64"), "L64_gfc074_as_coded_floor_of_one_draw": os.path.join(L, "NLR_before_L64_fix"), "after_H39_gfc075": R}


def rows(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def wtsv(name, rs, cols, head):
    with open(os.path.join(L, name), "w", encoding="utf-8", newline="\n") as f:
        f.write("# " + head + "\n" + "\t".join(cols) + "\n")
        for r in rs:
            f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


out = []; summ = {}; leafsets = {}
for lab, root in RUNS.items():
    sub = os.path.join(root, "tree_inputs_NLR_2026-12-01", "subsets"); net = os.path.join(root, "og_network_NLR_2026-12-01")
    t = [r for r in rows(os.path.join(sub, "NLR_subsets.tsv")) if r["tree_state"] == "tree_input"]; lm = rows(os.path.join(sub, "NLR_subset_leaf_map.tsv"))
    with open(os.path.join(net, "NLR_network_manifest.json"), encoding="utf-8") as f:
        man = json.load(f)
    with open(os.path.join(root, "tree_inputs_NLR_2026-12-01", "NLR_manifest.json"), encoding="utf-8") as f:
        b2 = json.load(f)
    by = {}
    for r in lm:
        by.setdefault(r["subset_id"], set()).add(r["seq_id"])
    leafsets[lab] = by
    for r in t:
        out.append(dict(run=lab, subset_id=r["subset_id"], priority=r["priority"][:1], revised_groups=r["revised_groups"], original_orthogroups=r["original_orthogroups"], T1_17taxa=r["T1_17taxa"], T1_13taxa=r["T1_13taxa"],
                        T1_Gar=r["T1_Gar"], T1_Mac=r["T1_Mac"], n_sequences_network=r["n_sequences_network"], median_length_reference=r["median_length_reference"], file_13taxa=r["file_13taxa"], architecture_classes=r["architecture_classes"][:120]))
    summ[lab] = dict(tree_input_subsets=len(t), priority_1=sum(1 for r in t if r["priority"].startswith("1")), NEG_floors=man["NEG_floors"], nodes=man["nodes"], revised_changes=man["revised_changes"],
                     split_proposals=man["split_proposals"], pair_proposals=man["pair_proposals"], groups_in_no_tree=man["groups_in_no_tree"], NEG_pool=man.get("inputs", {}).get("NEG_pool", "all_non_nodes, one seeded draw (not written by this version)"),
                     seconds=man.get("seconds"), b2_copies=b2["catalogue_copies"], b2_by_state=b2["catalogue_copies_by_state"], b2_eligible=b2["catalogue_copies_eligible"], b2_median=b2["median_length_of_supported_models"],
                     b2_length_reference=b2.get("length_reference", ""), b2_17taxa=b2["scopes"]["17taxa"]["sequences"], b2_13taxa=b2["scopes"]["13taxa"]["sequences"], b2_pipeline_settings=b2.get("pipeline_settings", {}).get("values", ""),
                     b2_long_model_rows=b2.get("long_model_rows", ""))
# priority-1 subsets of the new run against the L59 run: same sequence set?
a, b = leafsets["L59_gfc073_rule_off"], leafsets["after_H39_gfc075"]; cmp_ = []
p1 = lambda lab: [r for r in out if r["run"] == lab and r["priority"] == "1"]
for r in p1("after_H39_gfc075"):
    s = b.get(r["subset_id"], set()); best = max(a, key=lambda k: len(a[k] & s)) if a else ""
    r["vs_L59"] = (f"same sequence set as L59 {best}" if a.get(best, set()) == s else f"closest L59 subset {best}: {len(a.get(best, set()) & s)} shared, {len(s - a.get(best, set()))} only now ({';'.join(sorted(s - a.get(best, set()))[:6])}), {len(a.get(best, set()) - s)} only in L59 ({';'.join(sorted(a.get(best, set()) - s)[:6])})")
    cmp_.append(dict(subset_id=r["subset_id"], vs_L59=r["vs_L59"]))
summ["priority_1_of_after_H39_against_L59"] = cmp_
wtsv("NLR_subsets_after_H39_2026-12-01.tsv", out, ["run", "subset_id", "priority", "revised_groups", "original_orthogroups", "T1_17taxa", "T1_13taxa", "T1_Gar", "T1_Mac", "n_sequences_network", "median_length_reference", "file_13taxa", "vs_L59", "architecture_classes"],
     "L64 fix round 2026-12-01. NLR tree-input subsets in three runs: L59 (gfcgraph 0.7.3; copy-builder rule g off; NEG- floor of one draw of the pool of all non-node proteins); the 0.7.4 rerun (rule g on; the same pool rule, another draw: floor 0.0847, NOT to be used); "
     "after coordinator decision H39 (gfcgraph 0.7.5: NEG- pool = Pfam-annotated proteins sharing no Pfam accession with a node, floor = median over 200 draws; kept copies with the span of their gene model; reference median without models under 100 residues). "
     "vs_L59 (priority-1 rows of the last run): leaf sets compared by sequence id. PROVISIONAL (NLR definition is a PROPOSAL; catalogue not frozen).")
# kept copies: span of the row against the span of the gene model (LiftOn GFF of the frozen cut)
gene = {}
for hap in ("Gar", "Mac"):
    with open(os.path.join(WL, "L08_copy_catalogue_hog_graph", "code", "fixtures", "family_nlr", f"{hap}.lifton.cut.gff3"), encoding="utf-8") as f:
        for l in f:
            c = l.rstrip("\n").split("\t")
            if len(c) > 8 and c[2] == "gene":
                gid = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x).get("ID", "").replace("gene-", "", 1); gene.setdefault((hap, gid), []).append((c[0], int(c[3]), int(c[4])))
kept = []
for lab in ("L64_gfc074_as_coded_floor_of_one_draw", "after_H39_gfc075"):
    for r in rows(os.path.join(RUNS[lab], "tree_inputs_NLR_2026-12-01", "NLR_candidates.tsv")):
        if "canonical_model_kept" in r["flags"]:
            gs = [x for x in gene.get((r["hap"], r["gene_id"]), []) if x[0] == r["chrom"] and x[1] <= int(r["end"]) and x[2] >= int(r["start"])]; g0 = gs[0] if gs else ("", 0, 0)
            kept.append(dict(run=lab, copy_id=r["copy_id"], chrom=r["chrom"], row_start=r["start"], row_end=r["end"], row_span_bp=int(r["end"]) - int(r["start"]) + 1, gene_model_start=g0[1], gene_model_end=g0[2], gene_model_span_bp=g0[2] - g0[1] + 1 if gs else "",
                             row_equals_gene_model="yes" if gs and (g0[1], g0[2]) == (int(r["start"]), int(r["end"])) else "NO", sources=r["sources_of_copy"], linked_sources=r["linked_sources"], agreement_class=r["agreement_class"], flags=r["flags"],
                             membership_state=r["membership_state"], tree_input=r["eligible"], protein_length=r["length"], reasons=r["reasons"][:140]))
wtsv("NLR_kept_copies_after_fix_2026-12-01.tsv", kept, list(kept[0]) if kept else ["run"], "L64 fix round 2026-12-01. NLR copies flagged canonical_model_kept: span of the copy row against the span of the LiftOn gene line of the frozen cut, under 0.7.4 and under 0.7.5 (fix F1). PROVISIONAL.")
summ["kept_copies"] = {lab: dict(n=sum(1 for k in kept if k["run"] == lab), row_equals_gene_model=sum(1 for k in kept if k["run"] == lab and k["row_equals_gene_model"] == "yes"),
                                 not_equal=[f"{k['copy_id']} row {k['row_span_bp']} bp, gene {k['gene_model_span_bp']} bp" for k in kept if k["run"] == lab and k["row_equals_gene_model"] != "yes"]) for lab in ("L64_gfc074_as_coded_floor_of_one_draw", "after_H39_gfc075")}
with open(os.path.join(L, "NLR_after_H39_summary_2026-12-01.json"), "w", encoding="utf-8") as f:
    json.dump(summ, f, indent=1, default=str)
for lab, s in summ.items():
    if lab in RUNS:
        print(lab, "| subsets", s["tree_input_subsets"], "priority 1", s["priority_1"], "| floors k3/k4/k5", s["NEG_floors"].get("3"), s["NEG_floors"].get("4"), s["NEG_floors"].get("5"), "| revised", s["revised_changes"], "| no tree", list(s["groups_in_no_tree"].values()),
              "| b2 copies", s["b2_copies"], s["b2_by_state"], "eligible", s["b2_eligible"], "median", s["b2_median"], "| FASTA", s["b2_17taxa"], s["b2_13taxa"])
print("NEG_pool:", json.dumps(summ["after_H39_gfc075"]["NEG_pool"], default=str)[:1500]); print("length_reference:", summ["after_H39_gfc075"]["b2_length_reference"]); print("long rows:", summ["after_H39_gfc075"]["b2_long_model_rows"])
print("kept:", json.dumps(summ["kept_copies"], indent=1))
for r in p1("after_H39_gfc075"):
    print("  ", r["subset_id"], r["T1_17taxa"], r["T1_13taxa"], "Gar", r["T1_Gar"], "Mac", r["T1_Mac"], "|", r["revised_groups"], "|", r["vs_L59"][:150])
