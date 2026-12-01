"""Writes ..\\INPUTS.md of lane L22 from the paths that the code resolves (every input is only read)."""
import os, sys, glob, datetime
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fc10 import config as C, data as D

USE = dict(catalogue="physical-copy catalogue of the broad repertoire (L08): coordinates, strand, copy class, membership state, tree eligibility",
           nodes="network node table (L08): physical locus id per copy", position_edges="network position layer (L08): gene-based synteny pairs between family copies (GENESPACE pan-gene rows)",
           leaf_map="subset tree inputs (L08): copy -> subset tree", oto_pairs="one-to-one orthologue pairs with neighbourhood support (L07; 17,614 pairs)", oto_position="position support classes of the same pairs (L07)",
           sd_copies="segmental-duplication copies of the pair-group table (L04, table of record 1,583 / 907)", genes_Gar="LiftOn protein-coding genes, Cgar (neighbours, names)", genes_Mac="LiftOn protein-coding genes, Cmac",
           legacy_clusters="supplementary cluster table behind main-figure panels A / D (count check, grey line)", legacy_flanks="legacy flank measure (transferred identifier within 2 Mb); comparison table only, own label",
           cluster_pairs="cluster-pair classes of the earlier correspondence analysis (grey line)")
rows = ["# INPUTS of lane L22 (order F-C10); every file is only read | written " + C.DATE, "", "| input | path | bytes | modified | version (name~md5) | used for |", "|---|---|---|---|---|---|"]
for fam in ("TRIM", "CTL"):
    p = C.paths(fam)
    for k, use in USE.items():
        f = p[k]
        if os.path.exists(f):
            st = os.stat(f); rows.append(f"| {fam} {k} | `{f}` | {st.st_size} | {datetime.datetime.fromtimestamp(st.st_mtime):%Y-%m-%d %H:%M} | {C.version_of(f)} | {use} |")
        else:
            rows.append(f"| {fam} {k} | `{f}` | MISSING | | | {use} |")
    for run, kind, f in D.assignment_runs(p):
        st = os.stat(f); rows.append(f"| {fam} assignment | `{f}` | {st.st_size} | {datetime.datetime.fromtimestamp(st.st_mtime):%Y-%m-%d %H:%M} | {C.version_of(f)} | group of every catalogue copy that is a leaf ({kind}); with B4_stability_groups and B4_level_assessability of the same folder |")
rows += ["", "Read for the design, not by the code: specification `D:\\_APPENDUM_v2_full_unpack_2026-11-30\\satdna_manuscript_package_v1.2\\19_MICROSYNTENY_HOG_CLADE_OVERLAY_FIGURE_SPEC_v1.0.md` and its three images in `figure_refs\\` (kept where they are);",
         "original drawing code `F:\\data\\manuscript_ready\\_figure_upgrades_2026-11-26\\U2_gene_family_clusters\\code\\build_companion_figure.py`, `u2_common.py`, `build_main_figure_v4.py` (physical map ported; files not changed);",
         "manuscripts read only for numbering and comments: `Manuscript_draft_v202_30_NOV_2026_MAIN.docx`, `Manuscript_v163x_SHORT_SatDNA_30_NOV_2026.docx`, `Supplementary_Information_v150_30_NOV_2026.docx` in `F:\\data\\manuscript_ready\\_v150_lane_2026-11-24\\`.",
         "Cache written by the code: `D:\\_WL_GFC_SD_closure_2026-11-29_data\\L22_cache\\genes_<hap>_*.tsv` (gene table parsed from the GFF3; can be deleted)."]
open(os.path.join(C.LANE, "INPUTS.md"), "w", encoding="utf-8").write("\n".join(rows) + "\n"); print(len(rows), "lines")
