"""Lane L90: the key of every map page says 'labels numbered along this page (crosswalk file beside the figure)'. This writes that file
for every locus-map page from its _VALUES_SHOWN table (nothing recomputed): label on the page -> tree group id of the run, kind,
copies per haplotype. One file per page: <page>_LABEL_CROSSWALK.tsv."""
import glob, os
import pandas as pd
ROOT = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02"
n = 0
for f in glob.glob(os.path.join(ROOT, "locus_maps_record", "*", "L90_locus_map_*_VALUES_SHOWN.tsv")) + glob.glob(os.path.join(ROOT, "locus_maps_checkrun", "*", "L90_locus_map_*_VALUES_SHOWN.tsv")):
    d = pd.read_csv(f, sep="\t", comment="#", dtype=str).fillna(""); d = d[(d.record == "family copy") & (d.label_on_page != "") & (d.tree_group_id != "")]
    rows = []
    for (lab, gid), g in d.groupby(["label_on_page", "tree_group_id"]):
        rows.append(dict(label_on_page=lab, tree_group_id=gid, tree_group_kind=";".join(sorted(set(g.tree_group_kind))), residual_group=";".join(sorted(set(g.residual_group))),
                         copies_Gar_on_page=int((g.haplotype == "Gar").sum()), copies_Mac_on_page=int((g.haplotype == "Mac").sum())))
    out = f.replace("_VALUES_SHOWN.tsv", "_LABEL_CROSSWALK.tsv")
    with open(out, "w", encoding="utf-8", newline="") as fh:
        fh.write("# Lane L90, 2 Dec 2026. Labels of this page (numbered along the page, valid on this page only) -> tree group id of the run; from the _VALUES_SHOWN table of the page.\n")
        pd.DataFrame(rows, columns=["label_on_page", "tree_group_id", "tree_group_kind", "residual_group", "copies_Gar_on_page", "copies_Mac_on_page"]).to_csv(fh, sep="\t", index=False)
    n += 1
print("crosswalk files written:", n)
