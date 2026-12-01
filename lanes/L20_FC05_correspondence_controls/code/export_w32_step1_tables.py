"""One-off, read-only: write the member lists and the orthogroup lookup held in the W32 step-1 cache (a pickle of pandas
tables in a D: work folder, which a clean-up could remove) as plain TSV, so the controls do not depend on the pickle.
Usage: python export_w32_step1_tables.py   (needs pandas only to open the pickle)"""
import pickle, os, csv, sys
SRC = r"D:\worklines_2026-11-27\W32\work\step1_base.pkl"
OUT = r"D:\_WL12_L20_FC05_controls_2026-11-30\inputs_real"
os.makedirs(OUT, exist_ok=True)
genes, members, clusters, og_of, hog_of = pickle.load(open(SRC, "rb"))
with open(os.path.join(OUT, "W32_step1_members.tsv"), "w", encoding="utf-8", newline="") as f:
    f.write("# members of every family label used by W32 step 03 (catalogue 132 + 5 extra rows + W33 candidates), from step1_base.pkl 2026-11-27; flank exclusion of the C1 line\n")
    w = csv.writer(f, delimiter="\t"); w.writerow(["group", "hap", "gid", "chrom", "start", "end", "set"])
    for r in members.itertuples():
        w.writerow([r.gfc_id, r.hap, r.gid, r.chrom, r.start, r.end, r.set])
with open(os.path.join(OUT, "W32_step1_orthogroups.tsv"), "w", encoding="utf-8", newline="") as f:
    f.write("# 17-species orthogroup (M023) per LiftOn gene as used by W32 step 03 (og_lookup of M002), from step1_base.pkl 2026-11-27\n")
    w = csv.writer(f, delimiter="\t"); w.writerow(["hap", "gid", "og"])
    for h in ("Gar", "Mac"):
        for g, o in sorted(og_of[h].items()):
            if isinstance(o, str) and o:
                w.writerow([h, g, o])
print("members", len(members), "og", {h: len(v) for h, v in og_of.items()}, "->", OUT)
