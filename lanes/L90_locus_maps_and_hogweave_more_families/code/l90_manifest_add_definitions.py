"""Lane L90: add the two family definition proposals (files that exist ONLY in the mirror) to the manifest of the mirror, and point the
CYS proposal note at the headline table."""
import hashlib, os
M = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\MIRROR_gfc073\L08_copy_catalogue_hog_graph\code\families"
RES = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L90_locus_maps_and_hogweave_more_families\RESULTS"
mf = os.path.join(RES, "MANIFEST_mirror_gfc073_2026-12-02.tsv"); t = open(mf, encoding="utf-8").read()
with open(mf, "a", encoding="utf-8", newline="") as fh:
    for f in ("MYG.family.json", "CYS.family.json"):
        if f in t:
            continue
        m = hashlib.md5(open(os.path.join(M, f), "rb").read()).hexdigest()
        fh.write("\t".join(["L08", "families" + os.sep + f, "NEW in the mirror only: family definition PROPOSAL of lane L90 (no such file in L08 code, folder families)", "", m, "0"]) + "\n")
p = os.path.join(RES, "FAMILY_DEFINITION_PROPOSAL_CYS_2026-12-02.md"); t = open(p, encoding="utf-8").read()
t = t.replace("State of the run: see the lane report (REPORT_L90_2026-12-02.txt).", "State of the run: PART2_headline_CYS_2026-12-02.tsv and the hand-back of the lane.")
open(p, "w", encoding="utf-8").write(t); print("ok")
