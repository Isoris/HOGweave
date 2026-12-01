"""Writes RESULTS\\COMMENT_REPLIES_L22_2026-11-30.tsv (drafts; no document is edited)."""
import os, csv
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); EV = os.path.join(LANE, "RECEIPT_F-C10_2026-11-30.md")
reply = ("Partly addressed on 30 Nov 2026 for the gene-family figure only. In the new comparative microsynteny pages every family copy is drawn with its annotation state (annotated, disrupted pseudogene record, "
         "unannotated candidate), and links between the haplotypes are no longer drawn from transferred gene identifiers: they come from one-to-one orthologue pairs with neighbourhood and position support, "
         "or are marked as gene-based and ambiguous. In the two candidate neighbourhoods 12 of 109 (TRIM) and 59 of 212 (C-type lectin) copies drawn are unannotated candidates. "
         "No text was changed: the pages are provisional until the copy catalogue is frozen, and no trait association or functional validation is claimed.")
rows = [
 ("Manuscript (main)", "v202 (Manuscript_draft_v202_30_NOV_2026_MAIN.docx)", "108", "Worapong SINGCHAT", "Twenty-three Pfam families were enriched among the most divergent fifth of one-to-one orthologues", "comment read; the figure work bears on its first sentence (copy differences against reference-transfer artefacts) for the gene-family figure only", reply, "none (no sentence changed)", EV),
 ("Short manuscript", "v163x (Manuscript_v163x_SHORT_SatDNA_30_NOV_2026.docx)", "148", "Worapong SINGCHAT", "Twenty-three Pfam families were enriched among the most divergent fifth, including immune-recognition domains", "same comment as main #108 (best-guess anchor in the short manuscript)", reply, "none (no sentence changed)", EV),
 ("Supplementary Information", "v150 (Supplementary_Information_v150_30_NOV_2026.docx)", "351", "Worapong SINGCHAT", "The number of flesh-quality panel loci lying inside the inversions was compared with the inverted share of the genome", "same comment text as main #108, anchored on an inversion paragraph of the SI: the figure work does not bear on that paragraph", "QUESTION FOR THE AUTHOR: this copy of the comment sits on the flesh-quality / inversion paragraph; should the reply of main #108 be repeated here, or is the comment meant for the inversion gene counts (not touched by this work)?", "none", EV),
 ("Manuscript (main), short manuscript, Supplementary Information", "v202, v163x, SI v150", "none found", "", "Figure 3 caption (main), Figure 2 caption (short), Extended Data Fig. R-GFC2 caption, aerolysin text", "searched word/comments.xml and the comment anchors of the three documents for comments on Fig. 3C / Fig. 2C, the microsynteny gallery (Extended Data Fig. R-GFC2), aerolysin, TRIM16, C-type lectin, flanking / neighbouring genes: no reviewer or co-author comment is anchored on these captions or sentences (the hits for '3C' are 'Reviewer 3C', a reviewer label, about miR-430 and 5S copy number)", "no reply to draft", "none", EV),
]
f = os.path.join(LANE, "RESULTS", "COMMENT_REPLIES_L22_2026-11-30.tsv")
with open(f, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["document", "version", "comment_id", "comment_author", "commented_text_first_120", "what_was_done", "reply_text_ready_to_paste", "replacement_text", "evidence_file"]); w.writerows(rows)
print("written", f)
