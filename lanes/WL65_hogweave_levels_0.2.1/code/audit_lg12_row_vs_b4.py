"""audit: the 81 copies of the compact LG12 row against the copy catalogue of a B4 run (read only; prints)
   python -B -X utf8 audit_lg12_row_vs_b4.py <B4 run folder>"""
import collections, csv, sys
ROW = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L127_MS2_Fig3_gene_family_promotion\RESULTS\ROW_D2_NLR_LG12_ED_notitle_2026-12-07_VALUES_SHOWN.tsv"
b4 = sys.argv[1] + r"\B4_end_to_end_NLR.tsv"
rd = lambda p: list(csv.DictReader((l for l in open(p, encoding="utf-8") if not l.startswith("#")), delimiter="\t"))
row = rd(ROW); B = {r["copy_id"]: r for r in rd(b4)}
print("row copies", len(row), collections.Counter(r["haplotype"] for r in row))
miss = [r["copy_id"] for r in row if r["copy_id"] not in B]; print("row copies without a B4 row:", len(miss), miss)
for k in ("membership_state", "copy_class", "tree_state", "subset_id", "excluded_interval", "group_kind", "assignment_state"):
    print(k, dict(collections.Counter((r["haplotype"], B[r["copy_id"]][k]) for r in row if r["copy_id"] in B)))
d = [(r["copy_id"], r["orthogroup"], B[r["copy_id"]]["original_orthogroup"]) for r in row if r["copy_id"] in B and r["orthogroup"] != B[r["copy_id"]]["original_orthogroup"]]
print("orthogroup of the row != B4 original_orthogroup:", len(d), d[:10])
d = [(r["copy_id"], r["start"], r["end"], B[r["copy_id"]]["start"], B[r["copy_id"]]["end"]) for r in row if r["copy_id"] in B and (r["start"], r["end"]) != (B[r["copy_id"]]["start"], B[r["copy_id"]]["end"])]
print("coordinates of the row != B4:", len(d), d[:6])
# B4 copies on LG12 inside the row spans that are not in the row
sp = {"Gar": ("C_gar_LG12", min(int(r["start"]) for r in row if r["haplotype"] == "Gar"), max(int(r["end"]) for r in row if r["haplotype"] == "Gar")),
      "Mac": ("C_mac_LG12", min(int(r["start"]) for r in row if r["haplotype"] == "Mac"), max(int(r["end"]) for r in row if r["haplotype"] == "Mac"))}
ids = {r["copy_id"] for r in row}
for h, (ch, lo, hi) in sp.items():
    ex = [r for r in B.values() if r["hap"] == h and r["chrom"] == ch and int(r["end"]) >= lo and int(r["start"]) <= hi and r["copy_id"] not in ids]
    print(h, ch, lo, hi, "B4 copies inside the span not in the row:", len(ex), dict(collections.Counter((r["membership_state"], r["copy_class"]) for r in ex)))
    for r in ex:
        if r["membership_state"] != "rejected":
            print("   ", r["copy_id"], r["start"], r["end"], r["membership_state"], r["copy_class"], r["original_orthogroup"], r["tree_state"], r["subset_id"])
