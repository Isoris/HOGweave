# -*- coding: utf-8 -*-
"""L88 fix round b: RESULTS\\FIX_ROUND_L88_2026-12-02.tsv (one row per page of the _b PDFs + rows for the tables), from the _b INDEX tables."""
import csv, os
OUT = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L88_family_trees_for_SI\RESULTS"
ALL = ("page 7.2 in wide (183 mm): tips 6.0 pt, every other label 5.6 pt or more (group and cluster labels, collapsed clades, 'no group: ...', 'not in a cluster', key 5.6-5.8 pt); "
       "'edge eA-B of the tree as serialised by gfcgraph (B4_figure_nodes)'; species names italic in the key; key names the source of the cluster column; "
       "key explains the support of one-copy groups and that a value below 80 / 95 is the group's own branch; 'whole tree' written 'whole' on the group line (keyed)")
FAM = {"TRIM": "LG15 column dropped (no LG15 tip in the family; header says so)", "CTL": "T16 column and key line dropped",
       "NLR": "red line 'Not covered: NLR_S01 ..., NLR_S02, NLR_S09; 23 priority-2 subsets not planned'; cluster key 'L21 clusters of labels GFC012 / GFC015; not in a cluster = outside these label clusters'; "
              "totals at the Gar-Mac level; source folder name moved into the key (it ran into the stamp)"}
rows = []
for stem, fam in (("SuppFig_tree_TRIM", "TRIM"), ("SuppFig_tree_CTL", "CTL"), ("SuppFig_tree_NLR_checkrun", "NLR")):
    R = [r for r in csv.DictReader((l for l in open(os.path.join(OUT, f"{stem}_INDEX_2026-12-02_b.tsv"), encoding="utf8") if not l.startswith("#")), delimiter="\t")]
    first = True
    for r in R:
        ch = [ALL, FAM[fam]]
        if first: ch.append("family-total line added (first page of the family)"); first = False
        if int(r["parts"]) > 1:
            ch.append(f"tree cut into {r['parts']} parts ({r['cut_rule']}): this page = rows {r['rows_from']}-{r['rows_to']} of {r['rows_of_the_tree']}; "
                      + ("header and key on this part" if r["part"] == "1" else "short header, column heads, clipped backbone, 'continued from part'") + f"; row height {r['row_height_in']} in")
        elif float(r["row_height_in"]) < 0.104: ch.append(f"row height {r['row_height_in']} in (0.104 in elsewhere) so that the tree stays on one page of at most 9.7 in")
        if fam == "TRIM": ch.append("T16 column and its definition in the key (locus of record, 44 Gar / 40 Mac copies, 59 tips: 34 Gar, 25 Mac; all 59 are members of GFC007 / GFC008 / GFC009 in the W33 membership table)" if r["mark_column_drawn"] == "yes" else "T16 column not drawn (no tip of this tree in the locus)")
        if fam == "CTL": ch.append("LG15 column KEPT on this page: 3 tips of this tree lie on LG15 (not masked); the verifier's 'no LG15 tip' does not hold for CTL_S13 {definition}" if r["LG15_column_drawn"] == "yes" else "LG15 column dropped (no LG15 tip in this tree; header says so)")
        if fam == "NLR":
            ch.append(("A18 column drawn (1 Gar copy inside A18)" if r["mark_column_drawn"] == "yes" else "A18 column not drawn (no such tip in this tree)") + "; " + ("LG15 column drawn (1 tip, not masked)" if r["LG15_column_drawn"] == "yes" else "LG15 column not drawn"))
            if r["subset_tree"] == "NLR_S07": ch.append("'no clade collapsed' instead of '0 clades'")
        rows.append({"file": f"{stem}_2026-12-02_b.pdf", "pdf_page": r["pdf_page"], "subset_tree": r["subset_tree"], "part": f"{r['part']} of {r['parts']}", "page_inches": r["page_inches"], "png": r["png"], "what_changed": " | ".join(ch)})
T = [("SuppFig_tree_*_INDEX_2026-12-02_b.tsv", "one row per PDF page; new columns pdf_page, part, parts, rows_from, rows_to, rows_of_the_tree, cut_rule, key_on_this_page, row_height_in, mark_column_drawn, LG15_column_drawn; "
      "copies_unresolved_by_root renamed copies_without_a_group (of_them_level_not_assessable kept); head lines: family totals, copies with tree input but no tree; NLR head: stored totals count the group of the older level of NLR_S10, Gar-Mac level 21 / 71 / 5 / 18 / 3, 'Not covered' line"),
     ("SuppFig_tree_*_VALUES_SHOWN_tips_2026-12-02_b.tsv", "same rows and values as the first round; columns pdf_page, part, parts added (page of the first round dropped); NLR head carries the 'Not covered' line"),
     ("CLUSTERS_pending_2026-12-02_b.tsv", "text match redone (plural s, British spelling, symbols and synonyms; family-level words apart); new column vi_matched_by; vi_in_text = yes / family-level word only / not found by name; "
      "'interferon ligand tree' note no longer put on the label interferon-induced 44-like"),
     ("PNG folders", "pages of record: <stem>_pages_2026-12-02_b_final\\ . The folders <stem>_pages_2026-12-02_b\\ hold TEST renders of this round with other cuts and page numbers (a removal was refused by the tool's safety check): to be deleted by hand")]
for f, w in T: rows.append({"file": f, "pdf_page": "", "subset_tree": "", "part": "", "page_inches": "", "png": "", "what_changed": w})
with open(os.path.join(OUT, "FIX_ROUND_L88_2026-12-02.tsv"), "w", encoding="utf8", newline="") as fh:
    fh.write("# L88 fix round b (2026-12-02), figures only: no tree rerun, no group or value changed (drawn totals equal the first round). One row per page of the _b PDFs, then the tables. The checked files of the first round are not overwritten.\n")
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
print(len(rows), "rows")
