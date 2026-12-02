"""L58 check: the block-occupancy table of gfcgraph.blocks on TRIM_S06 against the per-sequence table of the L56 length-bias
audit (A1_per_sequence_S06.tsv; its blocks were set by hand: N-block columns 1-280, C-block 289-496; ours are the two halves).
Reads two tables, writes RESULTS/BLOCKS_check_TRIM_S06_vs_L56_2026-12-01.tsv. Nothing else."""
import csv, os, sys
L58 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OURS = sys.argv[1] if len(sys.argv) > 1 else r"D:\_WL_GFC_SD_closure_2026-11-29_data\L58_regression\block_occupancy_check\TRIM_block_occupancy_17taxa_T1.tsv"
L56 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L56_backward_reassessment_discordance\RESULTS\addon_length_bias\A1_per_sequence_S06.tsv"
rd = lambda p: list(csv.DictReader((l for l in open(p, encoding="utf-8") if not l.startswith("#")), delimiter="\t"))
ours = {r["leaf_id"]: r for r in rd(OURS) if r["subset_id"] == "TRIM_S06"}; ref = {r["leaf"]: r for r in rd(L56)}
MAP = {"both blocks": "both ends", "N-terminal fragment": "N-terminal only", "C-terminal fragment": "C-terminal only"}
rows = []; same_res = same_part = 0
for k in sorted(ref):
    a, b = ref[k], ours.get(k)
    if not b:
        rows.append(dict(leaf=k, label=a["label"], verdict="leaf not in our table")); continue
    exp = next((v for kk, v in MAP.items() if a["length_class_PROPOSAL"].startswith(kk)), a["length_class_PROPOSAL"])
    r_ok = a["residues_in_alignment"] == b["residues_in_alignment"] and a["alignment_columns"] == b["alignment_columns"]; p_ok = exp == b["part"]
    same_res += r_ok; same_part += p_ok
    rows.append(dict(leaf=k, label=a["label"], L56_class=a["length_class_PROPOSAL"], L56_N_block_occupancy=a["N_block_occupancy"], L56_C_block_occupancy=a["C_block_occupancy"], L56_residues=a["residues_in_alignment"],
                     ours_residues=b["residues_in_alignment"], ours_N_half=b["N_half_occupancy"], ours_C_half=b["C_half_occupancy"], ours_part=b["part"], ours_share_of_longest=b["residue_share_of_longest"],
                     ours_fragment_model=b["fragment model"], residues_equal=r_ok, part_agrees=p_ok))
out = os.path.join(L58, "RESULTS", "BLOCKS_check_TRIM_S06_vs_L56_2026-12-01.tsv"); cols = list(rows[0])
with open(out, "w", encoding="utf-8", newline="") as f:
    f.write("# L58 check of gfcgraph.blocks on TRIM_S06 against L56 A1_per_sequence_S06.tsv. L56 blocks = hand-set N-block (columns 1-280) and C-block (289-496); ours = equal-width halves and quarters; 'part' from the two terminal quarters {definition}. Classes compared after mapping 'both blocks' -> 'both ends', 'N- / C-terminal fragment' -> 'N- / C-terminal only'.\n")
    w = csv.DictWriter(f, fieldnames=sorted({k for r in rows for k in r}, key=lambda c: cols.index(c) if c in cols else 99), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
from collections import Counter
print("L56 leaves", len(ref), "| ours TRIM_S06", len(ours), "| residues and columns equal", same_res, "| part agrees", same_part)
print("L56 classes:", dict(Counter(r["length_class_PROPOSAL"] for r in ref.values()))); print("our fragment model:", dict(Counter(r["fragment model"] for r in ours.values())))
for r in rows:
    if r.get("part_agrees") is False:
        print("  differs:", r["leaf"], r["label"], "| L56", r["L56_class"], r["L56_N_block_occupancy"], r["L56_C_block_occupancy"], "| ours", r["ours_part"], r["ours_N_half"], r["ours_C_half"])
print("written", out)
