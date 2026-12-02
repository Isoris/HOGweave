"""Lane L90 Part 2: definition PROPOSAL of the second check family, cystatin-like (id CYS; catalogue label GFC086; declared reason R3 of
lane L75, OG0000255), written ONLY into the lane-local 0.7.3 copy. Made from the MYG proposal by replacing the family-specific values;
every value is listed in RESULTS\\FAMILY_DEFINITION_PROPOSAL_CYS_2026-12-02.md."""
import json, os, sys, shutil
M = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\MIRROR_gfc073"
FAM = os.path.join(M, "L08_copy_catalogue_hog_graph", "code", "families")
RES = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L90_locus_maps_and_hogweave_more_families\RESULTS"
d = json.load(open(os.path.join(FAM, "MYG.family.json"), encoding="utf-8"))
d["id"] = "CYS"; d["name"] = "cystatin-like family (W33 label GFC086)"; d["fixture"] = "family_cys"
d["note"] = ("PROPOSAL of lane L90 (2026-12-02), written only in the lane-local 0.7.3 copy of the code; not decided by the author. Second family named by the coordinator (declared reason R3 of lane L75: representative tandem duplication, OG0000255). "
             "Choices and sources: L90 RESULTS\\FAMILY_DEFINITION_PROPOSAL_CYS_2026-12-02.md. Check run, gfcgraph 0.7.3 lane copy (configuration of record), new family, definition proposed, not of record.")
d["catalogue"]["unit_labels"] = ["GFC086"]
d["l13"].update(unit_name="cystatin-like (W33 label GFC086)", trees=["cystatin_like"], pfam_rule={"text": "Cystatin PF00031", "all_of": ["PF00031"], "any_of": []}, table="CYS_GROUPS_{date}.tsv", origin_label="L13 CYS_GROUPS")
d["cut"].update(unit_prefix="cystatin-like (W33 label GFC086)", h1_names=["cystatin-like"], trees={"b2_GFC086": "{B2}\\cystatin_like\\cystatin_like.treefile", "b1_GFC086": "{B1}\\families\\cystatin_like\\cystatin_like.treefile"}, slugs=["cystatin_like"])
d["orthogroups"]["ids"] = []
for k in ("table_md5", "derived_on", "member_genes", "member_genes_without_orthogroup", "single_haplotype_ids"):
    d["orthogroups"].pop(k, None)
d["domain_classes"] = {"default": "cystatin", "options": {"cystatin": ["Cystatin"]}, "pfam": {"Cystatin": ["PF00031"]}, "note": "PROPOSAL: one family-defining class, Pfam PF00031 (Cystatin)."}
d["outputs"] = {"tag": "CYS_L90check_2026-12-02", "work_root": M + r"\data\_WL_tree_rebuild_CYS_2026-12-02", "state_tag": "CYS_2026-12-02"}
d["names"] = {"fc10_long": "cystatin-like family", "fc10_short": "cystatin-like family", "legacy_keywords": ["cystatin"], "candidate_legacy": "cystatin-like", "l28": "cystatin-like",
              "hogweave_historical": "cystatin-like", "hogweave_unit": "cystatin-like family (broad network repertoire)"}
p = os.path.join(FAM, "CYS.family.json"); json.dump(d, open(p, "w", encoding="utf-8"), indent=1)
sys.path.insert(0, os.path.join(M, "L08_copy_catalogue_hog_graph", "code"))
from gfcgraph import families as F
r = F.rebuild_orthogroups(p); print(str(r)[:500])
shutil.copy2(p, os.path.join(RES, "CYS.family.json_PROPOSAL_copy_2026-12-02"))
