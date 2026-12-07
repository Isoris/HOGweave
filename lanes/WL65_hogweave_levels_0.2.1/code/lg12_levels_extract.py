"""LG12 NLR locus: the 81 copies of the compact row (39 Gar + 42 Mac) joined to every level of the hogweave 0.2.0 levels table.
    python -B -X utf8 lg12_levels_extract.py <levels_per_copy_NLR table> <out folder>
Writes <out>/NLR_LG12_row_copies_by_level_2026-12-07.tsv (one row per copy: lookup table of the locus) and
       <out>/NLR_LG12_row_copies_level_counts_2026-12-07.tsv (one row per level x value x haplotype), and prints the counts.
Nothing is assigned here: every value is read from the levels table; the row file gives the 81 copy ids and the drawn coordinates."""
import collections, csv, os, sys
ROW = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L127_MS2_Fig3_gene_family_promotion\RESULTS\ROW_D2_NLR_LG12_ED_notitle_2026-12-07_VALUES_SHOWN.tsv"
lev, out = sys.argv[1], sys.argv[2]
rd = lambda p: list(csv.DictReader((l for l in open(p, encoding="utf-8") if not l.startswith("#")), delimiter="\t"))
row = rd(ROW); L = {r["copy_id"]: r for r in rd(lev)}
miss = [r["copy_id"] for r in row if r["copy_id"] not in L]
if miss:
    sys.exit("row copies without a row in the levels table: " + ", ".join(miss))
KEEP = ["copy_id", "hap", "chrom", "start", "end", "strand", "gene_id", "description", "copy_class", "membership_state", "count_eligible", "panel_protein_id", "protein_length",
        "OG", "OG_revised_PROPOSAL", "HOG17r", "HOG17r_kind", "HOG17r_support_sensitive", "HOG7", "HOG7_N0", "HOG7_orthogroup_of_the_7_species_run", "component", "community",
        "community_seed_stable", "subset", "tree_state", "tree_group", "tree_group_kind", "tree_group_parent_N0", "tree_group_stability", "assignment_state", "locus"]
os.makedirs(out, exist_ok=True)
rows = []
for r in sorted(row, key=lambda x: (x["haplotype"], int(x["start"]))):
    l = L[r["copy_id"]]; d = {k: l.get(k, "") for k in KEEP}
    d["row_start"] = r["start"]; d["row_end"] = r["end"]; d["row_orthogroup"] = r["orthogroup"]
    d["coordinates_row_vs_catalogue"] = "same" if (r["start"], r["end"]) == (l["start"], l["end"]) else "different {the row draws the gene record span, the catalogue the copy span}"
    rows.append(d)
hd = ["source row file: " + ROW, "levels table: " + lev,
      "one row per copy of the compact LG12 row (39 Gar + 42 Mac). HOG17r = HOG reconstructed from the duplication table of the 17-species run (explicit layer; "
      "not a tree group, not a community). tree_group = group read from the rebuilt tree of the phylogenetic subset at the Gar-Mac ancestor (N12).",
      "a value that starts with 'not assessed', 'unresolved', 'not in', 'isolated' or 'no ' is a state, not a group. No gain or loss is inferred from any column."]
p1 = os.path.join(out, "NLR_LG12_row_copies_by_level_2026-12-07.tsv")
with open(p1, "w", encoding="utf-8", newline="") as f:
    for h in hd:
        f.write("## " + h.replace("#", "no.") + "\n")
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
cnt = []
for lv in ("OG", "OG_revised_PROPOSAL", "HOG17r", "HOG17r_support_sensitive", "HOG7", "HOG7_N0", "component", "community", "subset", "tree_state", "tree_group", "tree_group_kind", "tree_group_parent_N0", "assignment_state", "copy_class"):
    c = collections.Counter((r[lv], r["hap"]) for r in rows)
    for v in sorted({k[0] for k in c}, key=lambda v: (-(c[(v, "Gar")] + c[(v, "Mac")]), v)):
        cnt.append(dict(level=lv, value=v, n_Gar=c[(v, "Gar")], n_Mac=c[(v, "Mac")], n=c[(v, "Gar")] + c[(v, "Mac")], both_haplotypes="yes" if c[(v, "Gar")] and c[(v, "Mac")] else "no"))
p2 = os.path.join(out, "NLR_LG12_row_copies_level_counts_2026-12-07.tsv")
with open(p2, "w", encoding="utf-8", newline="") as f:
    for h in hd:
        f.write("## " + h.replace("#", "no.") + "\n")
    w = csv.DictWriter(f, fieldnames=list(cnt[0]), delimiter="\t"); w.writeheader(); w.writerows(cnt)
print("copies", len(rows), dict(collections.Counter(r["hap"] for r in rows)), "| coordinates different:", sum(1 for r in rows if r["coordinates_row_vs_catalogue"] != "same"))
for r in cnt:
    print(f"{r['level']}\t{r['value'][:110]}\tGar {r['n_Gar']}\tMac {r['n_Mac']}")
print(p1); print(p2)
