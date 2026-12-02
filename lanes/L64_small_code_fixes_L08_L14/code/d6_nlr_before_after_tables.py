"""L64 (read-only on every input): NLR steps 2-3 before (lane L59, gfcgraph 0.7.3 = copy-builder rule g off; copy kept in
RESULTS\\NLR_before_L64) and after (L08 NLR folders as rerun by L64 under 0.7.4, rule g on, b5 as coded), plus the control run of
step 3 with rule g on and the NEG- sample of the L59 run (scratch on D:).
Writes into RESULTS:
  NLR_copies_before_after_2026-12-01.tsv      every catalogue copy row of NLR_candidates.tsv that was gained, lost or changed
  NLR_14_genes_placed_2026-12-01.tsv          the annotated candidate genes that had no copy row of their own in L59 (L64 diagnostic d1): row, state, tree input, subset
  NLR_subsets_before_after_2026-12-01.tsv     tree-input subsets of the three step-3 results side by side
  NLR_before_after_summary_2026-12-01.json    counts
"""
import csv, json, os, sys
WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"; L = os.path.join(WL, "L64_small_code_fixes_L08_L14", "RESULTS")
BEFORE = os.path.join(L, "NLR_before_L64"); AFTER = os.path.join(WL, "L08_copy_catalogue_hog_graph", "RESULTS"); CTRL = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L64_NLR_b5_control_rule_on_fixedneg"
GENES14 = [("Gar", "LOC128534131"), ("Gar", "LOC128534524"), ("Gar", "LOC128534118"), ("Gar", "LOC128515925"), ("Gar", "LOC128534543"), ("Gar", "LOC128526363"), ("Gar", "LOC128518392"),
           ("Mac", "LOC128516060"), ("Mac", "LOC128534553"), ("Mac", "LOC128533817"), ("Mac", "LOC128515599"), ("Mac", "LOC128515925")]      # 12 distinct genes = the 14 records of d1 (two genes had two candidate records each)
A18 = {"LOC128534131", "LOC128534524", "LOC128534118"}


def rows(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def wtsv(name, rs, cols, head):
    with open(os.path.join(L, name), "w", encoding="utf-8", newline="\n") as f:
        f.write("# " + head + "\n" + "\t".join(cols) + "\n")
        for r in rs:
            f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


cb = {r["copy_id"]: r for r in rows(os.path.join(BEFORE, "tree_inputs_NLR_2026-12-01", "NLR_candidates.tsv"))}
ca = {r["copy_id"]: r for r in rows(os.path.join(AFTER, "tree_inputs_NLR_2026-12-01", "NLR_candidates.tsv"))}
keys = ("start", "end", "copy_class", "sources_of_copy", "linked_sources", "flags", "excluded", "membership_state", "eligible", "tree_state", "length")
out = []; n = {}
for c in sorted(set(cb) | set(ca), key=lambda c: ((cb.get(c) or ca[c])["hap"], (cb.get(c) or ca[c])["chrom"], int((cb.get(c) or ca[c])["start"]), c)):
    x, y = cb.get(c), ca.get(c); z = y or x
    d = [k for k in keys if x and y and x[k] != y[k]]; rd = bool(x and y and x["reasons"] != y["reasons"])
    if x and y and not d and not rd:
        continue
    if not x:
        kind = "row gained"
    elif not y:
        kind = "row lost"
    elif "eligible" in d:
        kind = "tree input gained" if y["eligible"] == "True" else "tree input lost"
    elif d:
        kind = "row changed: " + ("coordinates, class or sources" if set(d) & {"start", "end", "copy_class", "sources_of_copy"} else "flags or linked evidence" if set(d) <= {"flags", "linked_sources"} else "state")
    else:
        kind = "reason text only: " + ("exclusion now names the rule (FIX 3)" if "excluded by rule" in y["reasons"] else "reference median or other wording")
    n[(z["hap"], kind)] = n.get((z["hap"], kind), 0) + 1
    out.append(dict(hap=z["hap"], copy_id=c, chrom=z["chrom"], start=z["start"], end=z["end"], gene_id=z["gene_id"], copy_class=z["copy_class"], change=kind, differs_in=", ".join(d + (["reasons"] if rd else [])),
                    membership_state_before=x["membership_state"] if x else "", membership_state_after=y["membership_state"] if y else "", eligible_before=x["eligible"] if x else "", eligible_after=y["eligible"] if y else "",
                    flags_before=x["flags"] if x else "", flags_after=y["flags"] if y else "", sources_before=x["sources_of_copy"] if x else "", sources_after=y["sources_of_copy"] if y else "",
                    linked_sources_after=y["linked_sources"] if y else "", length_after=y["length"] if y else "", reasons_before=x["reasons"] if x else "", reasons_after=y["reasons"] if y else "", orthogroup=z["orthogroup"], description=z["description"][:80]))
wtsv("NLR_copies_before_after_2026-12-01.tsv", out, list(out[0]), "L64 2026-12-01. NLR catalogue copy rows (NLR_candidates.tsv of step 2) gained, lost or changed between the L59 run (gfcgraph 0.7.3, copy-builder rule g off) and the L64 rerun (0.7.4, rule g on = default of a family not of record). PROVISIONAL (NLR definition is a PROPOSAL; catalogue not frozen).")

# subsets of the three step-3 results
def subsets(folder):
    t = rows(os.path.join(folder, "NLR_subsets.tsv")); lm = rows(os.path.join(folder, "NLR_subset_leaf_map.tsv")); nt = rows(os.path.join(folder, "NLR_not_in_any_tree.tsv"))
    return t, {(r["copy_id"]): r for r in lm if r["copy_id"]}, {r["copy_id"]: r for r in nt if r["copy_id"]}


S = {"before_L59_rule_off": subsets(os.path.join(BEFORE, "tree_inputs_NLR_2026-12-01", "subsets")), "after_L64_rule_on_as_coded": subsets(os.path.join(AFTER, "tree_inputs_NLR_2026-12-01", "subsets")),
     "control_rule_on_NEG_sample_of_L59": subsets(os.path.join(CTRL, "subsets"))}
sub_rows = []
for lab, (t, lm, nt) in S.items():
    for r in t:
        if r["tree_state"] == "tree_input":
            sub_rows.append(dict(run=lab, subset_id=r["subset_id"], priority=r["priority"][:1], revised_groups=r["revised_groups"], original_orthogroups=r["original_orthogroups"], T1_17taxa=r["T1_17taxa"], T1_13taxa=r["T1_13taxa"],
                                 T1_Gar=r["T1_Gar"], T1_Mac=r["T1_Mac"], n_sequences_network=r["n_sequences_network"], median_length_reference=r["median_length_reference"], file_13taxa=r["file_13taxa"], architecture_classes=r["architecture_classes"][:120]))
wtsv("NLR_subsets_before_after_2026-12-01.tsv", sub_rows, list(sub_rows[0]), "L64 2026-12-01. Tree-input subsets of NLR step 3 in three results: before (L59, rule g off); after (L64 rerun in the L08 NLR folders, rule g on, b5 as coded: the NEG- sample is drawn again because the network has 4 more nodes: 70 of 300 NEG- proteins shared, NEG- floor at k = 4 0.0198 -> 0.0847); control (rule g on with the NEG- sample of L59; scratch on D:). PROVISIONAL.")

# the genes that had no row of their own
g_rows = []
for hap, gene in GENES14:
    cid = f"{hap}:{gene}"; y = ca.get(cid); r = dict(hap=hap, gene_id=gene, A18_intact_gene_of_the_brief="yes" if gene in A18 and hap == "Gar" else "", copy_row_before="yes" if cid in cb else "no", copy_row_after="yes" if y else "no")
    if y:
        r.update(chrom=y["chrom"], start=y["start"], end=y["end"], flags_after=y["flags"], membership_state_after=y["membership_state"], broad_tree_input_after=y["eligible"], protein_length=y["length"], reasons_after=y["reasons"][:160], orthogroup=y["orthogroup"], linked_sources_after=y["linked_sources"])
    for lab, (t, lm, nt) in S.items():
        if lab.startswith("before"):
            continue
        m = lm.get(cid); x = nt.get(cid)
        r["subset_" + lab] = (m["subset_id"] + " (T1 leaf " + m["leaf_id"] + ", " + m["revised_group"] + ")") if m else ("not a tree input: " + x["subset_id"] + " | " + x["reasons"][:120]) if x else "in no subset table"
    g_rows.append(r)
cols = ["hap", "gene_id", "A18_intact_gene_of_the_brief", "copy_row_before", "copy_row_after", "chrom", "start", "end", "flags_after", "membership_state_after", "broad_tree_input_after", "protein_length", "orthogroup", "linked_sources_after", "reasons_after",
        "subset_after_L64_rule_on_as_coded", "subset_control_rule_on_NEG_sample_of_L59"]
wtsv("NLR_14_genes_placed_2026-12-01.tsv", g_rows, cols, "L64 2026-12-01. The annotated NLR candidate genes without a copy row of their own in the L59 run (14 candidate records = 12 genes; L64 diagnostic d1, rule g off) and their rows after the rerun with rule g on. broad_tree_input_after = column eligible of NLR_candidates.tsv (step 2); the subset columns say whether the copy is a T1 leaf of a subset (step 3). PROVISIONAL.")
summ = dict(copies_before=len(cb), copies_after=len(ca), by_hap_before={h: sum(1 for r in cb.values() if r["hap"] == h) for h in ("Gar", "Mac")}, by_hap_after={h: sum(1 for r in ca.values() if r["hap"] == h) for h in ("Gar", "Mac")},
            state_before={h: {s: sum(1 for r in cb.values() if r["hap"] == h and r["membership_state"] == s) for s in ("supported", "candidate", "rejected")} for h in ("Gar", "Mac")},
            state_after={h: {s: sum(1 for r in ca.values() if r["hap"] == h and r["membership_state"] == s) for s in ("supported", "candidate", "rejected")} for h in ("Gar", "Mac")},
            eligible_before={h: sum(1 for r in cb.values() if r["hap"] == h and r["eligible"] == "True") for h in ("Gar", "Mac")}, eligible_after={h: sum(1 for r in ca.values() if r["hap"] == h and r["eligible"] == "True") for h in ("Gar", "Mac")},
            rows_changed={f"{h} | {k}": v for (h, k), v in sorted(n.items())},
            tree_input_subsets={lab: dict(all=sum(1 for r in t if r["tree_state"] == "tree_input"), priority_1=sum(1 for r in t if r["tree_state"] == "tree_input" and r["priority"].startswith("1"))) for lab, (t, lm, nt) in S.items()},
            genes_placed=[{k: r.get(k, "") for k in ("hap", "gene_id", "copy_row_after", "membership_state_after", "broad_tree_input_after", "subset_after_L64_rule_on_as_coded", "subset_control_rule_on_NEG_sample_of_L59")} for r in g_rows])
with open(os.path.join(L, "NLR_before_after_summary_2026-12-01.json"), "w", encoding="utf-8") as f:
    json.dump(summ, f, indent=1)
print(json.dumps({k: v for k, v in summ.items() if k != "genes_placed"}, indent=1))
for r in g_rows:
    print(r["hap"], r["gene_id"], "| row", r["copy_row_after"], "|", r.get("membership_state_after"), "| broad input", r.get("broad_tree_input_after"), "| len", r.get("protein_length"), "| as coded:", r["subset_after_L64_rule_on_as_coded"][:70], "| control:", r["subset_control_rule_on_NEG_sample_of_L59"][:70], "|", (r.get("reasons_after") or "")[:90])
for r in out:
    if r["change"].startswith("tree input"):
        print("TI", r["hap"], r["copy_id"], r["change"], "|", r["reasons_before"][:90], "->", r["reasons_after"][:90])
