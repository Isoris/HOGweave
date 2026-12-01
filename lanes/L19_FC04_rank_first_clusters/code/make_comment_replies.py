#!/usr/bin/env python
"""make_comment_replies: COMMENT_REPLIES_L19_<date>.tsv, drafts only (no document is edited; documents are opened read-only).
Numbers in the replies are read from the RESULTS tables.   python -B make_comment_replies.py"""
import json, os, re, sys, zipfile
sys.dont_write_bytecode = True
import pandas as pd
DATE = "2026-11-30"
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(os.path.dirname(HERE), "RESULTS")
D = r"F:\data\manuscript_ready\_v150_lane_2026-11-24"
DOCS = {"MS": ("Manuscript_draft_v202_30_NOV_2026_MAIN.docx", "manuscript main v202"), "SHORT": ("Manuscript_v163x_SHORT_SatDNA_30_NOV_2026.docx", "short manuscript v163x"),
        "SI": ("Supplementary_Information_v149_30_NOV_2026.docx", "Supplementary Information v149")}
rd = lambda n: pd.read_csv(os.path.join(RES, f"{n}_{DATE}.tsv"), sep="\t", comment="#", low_memory=False)


def comment(doc, cid):
    z = zipfile.ZipFile(os.path.join(D, DOCS[doc][0]))
    x = z.read("word/comments.xml").decode("utf8")
    body = z.read("word/document.xml").decode("utf8")
    m = [c for c in re.finditer(r"<w:comment\b([^>]*)>(.*?)</w:comment>", x, flags=re.S) if re.search(rf'w:id="{cid}"', c.group(1))][0]
    author = re.search(r'w:author="([^"]*)"', m.group(1)).group(1)
    text = "".join(re.findall(r"<w:t[^>]*>([^<]*)</w:t>", m.group(2)))
    a = body.find(f'<w:commentRangeStart w:id="{cid}"/>')
    p0 = body.rfind("<w:p ", 0, a)
    p0 = max(p0, body.rfind("<w:p>", 0, a))
    p1 = body.find("</w:p>", a)
    para = "".join(re.findall(r"<w:t[^>]*>([^<]*)</w:t>", body[p0:p1]))
    return author, text, para[:120]


def main():
    S = json.load(open(os.path.join(RES, f"FC04_run_summary_{DATE}.json"), encoding="utf-8"))
    sens = rd("FC04_rank_rule_sensitivity_table")
    xs = rd("FC04_legacy_to_new_cluster_crosswalk_SUMMARY")
    dd = rd("FC04_downstream_delta_report")
    s = lambda hap, d, k, col: sens[(sens.universe == "label") & (sens.rank_lane == "original") & (sens.hap == hap) & (sens.delta_r_max == d) & (sens.min_size == k)].iloc[0][col]
    z5 = dd[(dd.scope == "140 labels") & (dd.rule == "M047_recorded_W33") & (dd.min_size == 5)].iloc[0]
    z3 = dd[(dd.scope == "140 labels") & (dd.rule == "M047_recorded_W33") & (dd.min_size == 3)].iloc[0]
    m48 = {h: xs[(xs.legacy_catalogue == "M048_recomputed") & (xs.hap == h) & (xs.delta_r_max == 1)].iloc[0] for h in ("Gar", "Mac")}
    definition = (f"The cluster definition was re-examined with a rank-based caller (order F-C04, 30 Nov 2026; pre-freeze gene set). Counting intervening genes instead of base pairs, clusters of three or more copies number "
                  f"{int(s('Gar', 1, 3, 'n_clusters'))} / {int(s('Mac', 1, 3, 'n_clusters'))} (C. gariepinus / C. macrocephalus) with no intervening gene, {int(s('Gar', 2, 3, 'n_clusters'))} / {int(s('Mac', 2, 3, 'n_clusters'))} with at most one, "
                  f"against {int(z3.clusters_Gar)} / {int(z3.clusters_Mac)} under the current 500-kb rule; a random-placement background gives {s('Gar', 1, 3, 'NEG_null_mean_clusters'):.0f} / {s('Mac', 1, 3, 'NEG_null_mean_clusters'):.0f} and "
                  f"{s('Gar', 2, 3, 'NEG_null_mean_clusters'):.0f} / {s('Mac', 2, 3, 'NEG_null_mean_clusters'):.0f} such clusters. The text is unchanged for now: the rule and the minimum size (three or five copies) are open author decisions (AD042, AD043), "
                  f"and the numbers are in REPORT_FC04_rank_2026-11-30.txt.")
    question = ("QUESTION FOR THE AUTHOR before any text change: the Results say 'at least five copies' and '132 of them present in both', the Methods say 'three or more genes ... at most 500 kb apart'. On the W33 member table the recorded "
                f"clusters give {int(z5.labels_with_cluster_either)} labels with a cluster of five or more copies in at least one haplotype, {int(z5.labels_with_cluster_both)} with one in both, and {int(z3.labels_with_cluster_both)} with a cluster of three or more in both. "
                "Which rule produced 132, and which size is the headline (AD043)?")
    enrich = ("Looked at, not answered by this work: F-C04 makes no enrichment test. Its random-label background (gene positions shuffled within chromosome, 200 replicates) describes how many clusters a rule calls by chance; "
              "it is not matched for length, gene density or distance to centromere / telomere, so it does not replace the permutation the reviewer asks for.")
    rows = []
    for doc, cid, what, reply, repl in (
            ("MS", 114, "rank-first caller, delta_r x minimum-size sweep, known-array and shuffle controls, legacy crosswalk (no text change)", definition, question),
            ("SHORT", 152, "same work as MS comment 114 (twin comment)", definition,
             "No replacement proposed yet. Short manuscript sentence concerned: 'Part A, clusters of protein-coding genes (three or more genes of one family whose neighbours lie at most 500 kb apart)'; it changes together with the main text once AD042 / AD043 are answered."),
            ("SI", 355, "same work as MS comment 114 (twin comment)", definition,
             "No replacement proposed yet. SI sentence concerned: 'Arrays of protein-coding gene families were defined on the LiftOn protein-coding annotation as runs of at least three genes of one family on one chromosome, each within 500 kb of the next; a family was reported when its largest array held at least five copies.' " + question),
            ("SI", 139, "immune-cluster rule M048 (at least four loci, at most 250 kb, no intervening gene) recomputed and compared with strict rank adjacency",
             f"The immune-cluster definition was checked against the rank-based caller (30 Nov 2026; pre-freeze gene set). Recomputed on the catalogue families it gives {int(m48['Gar'].n_legacy)} / {int(m48['Mac'].n_legacy)} clusters, "
             f"of which {int(m48['Gar'].legacy_identical)} / {int(m48['Mac'].legacy_identical)} are identical to the runs of four or more copies with no intervening gene: the rule is strict gene adjacency with a 250-kb cap. "
             "It stays a rule for the immune analysis only and is not the catalogue definition; no text change.", "none"),
            ("MS", 118, "looked at; no enrichment test in this lane", enrich, "none; question for the author: is the 1.4-fold statement still in any current text (SI comment 354 says it was removed on 19 Nov)?"),
            ("SHORT", 156, "looked at; no enrichment test in this lane (twin of MS 118)", enrich, "none"),
            ("SI", 361, "looked at; no enrichment test in this lane (twin of MS 118)", enrich, "none")):
        author, text, para = comment(doc, cid)
        rows.append(dict(document=DOCS[doc][1], file=DOCS[doc][0], comment_id=cid, comment_author=author, comment_text=text[:300], commented_text_first_120=para, what_was_done=what, reply_ready_to_paste=reply,
                         replacement_text_or_question=repl, evidence_file=os.path.join(RES, f"REPORT_FC04_rank_{DATE}.txt")))
    out = os.path.join(RES, f"COMMENT_REPLIES_L19_{DATE}.tsv")
    cols = list(rows[0])
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write("# drafts for the text chat; no document was edited. Documents and versions from CURRENT_VERSIONS.md (2026-11-30).\n")
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]).replace("\t", " ").replace("\n", " ") for c in cols) + "\n")
    print("wrote", out, len(rows))
    for r in rows:
        print(r["document"], r["comment_id"], r["comment_author"], "|", r["commented_text_first_120"][:80], "|", len(r["reply_ready_to_paste"]))
    print(rows[0]["reply_ready_to_paste"])


if __name__ == "__main__":
    main()
