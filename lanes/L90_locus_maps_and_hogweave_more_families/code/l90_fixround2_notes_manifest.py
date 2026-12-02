"""Lane L90, fix round 2: (a) append a dated section to the two definition proposals (nothing above it is rewritten);
(b) add the fixture files written by the lane's own step 1 to the manifest of the mirror."""
import os, hashlib
RES = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L90_locus_maps_and_hogweave_more_families\RESULTS"
M = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\MIRROR_gfc073\L08_copy_catalogue_hog_graph\code"
MARK = "## Added 2 Dec 2026, after the independent verifier of Part 2 (VERIFIER2)"
NOTE = {
 "MYG": f"""

{MARK}
What the check run showed about the UNIVERSE this proposal makes (numbers: RESULTS\\PART2_headline_MYG_2026-12-02_b.tsv; verifier claims C10-C20):
- The Pfam-class route (row 5: Globin PF00042) brings the haemoglobin genes into the candidate table. Of the 117 catalogue copies, 43 carry the label (22 Gar / 21 Mac; OG0000091 + OG0021963); 46 haemoglobin copies (OG0000127, OG0000145, OG0000379, OG0000356) are in trees and hold every non-residual tree group; one of the 4 + 4 cluster loci is the haemoglobin cluster (Gar LG03 / Mac LG06).
- The GENESPACE-orthogroup route of the candidate table admitted 5 TRIM16-like copies (verifier C11); one of them, Mac:LOC128532950 (annotated 'tripartite motif-containing protein 16-like', flag spanned_by_long_alignment), is counted in the Mac M of the T = M + U + D + R row.
- Read alone, the family totals (12 groups, 87 copies, 4 + 4 clusters, M = 43 / 55) are therefore NOT myoglobin-like numbers. The myoglobin-like result is: 41 label copies in one tree, 3 tree groups, all residual.
Options for the author (none chosen here):
  (a) Pfam class, as run: the family is 'globins'; every table then needs the split label / other members (as in the _b table).
  (b) Label orthogroups only (OG0000091 + OG0021963): the universe is the 43 label copies + their missed-copy candidates; needs a definition without the Pfam route and a rerun of steps 0-6 (about 25 min), after a decision on how the GENESPACE-orthogroup route is limited.
  (c) Both side by side: (a) for the family context, (b) for the numbers quoted as myoglobin-like.
""",
 "CYS": f"""

{MARK}
What the check run showed about the UNIVERSE this proposal makes (numbers: RESULTS\\PART2_headline_CYS_2026-12-02_b.tsv; verifier claims C14-C20):
- The Pfam-class route (row 4: Cystatin PF00031) brings cystatin-B-like genes (OG0000136; one cluster locus per haplotype, Gar LG26 / Mac LG18; 12 copies in 3 tree groups, 2 residual) and fetuin B / alpha-2-HS-glycoprotein-like genes (OG0000614 / OG0007498 / OG0017173; one cluster locus per haplotype, Gar LG15 / Mac LG20) into the candidate table. Of the 80 catalogue copies, 24 carry the label with an orthogroup (11 Gar / 13 Mac; OG0000275 + OG0000255); 15 rows are rejected as members.
- Read alone, the family totals (11 groups, 34 copies, 4 + 4 clusters) are NOT cystatin-like numbers. The label result is: 22 copies in 8 tree groups (5 not residual with 12 copies, 3 residual with 10), 2 + 2 cluster loci.
Options for the author (none chosen here): (a) Pfam class, as run, with the split in every table; (b) label orthogroups only (rerun of steps 0-6 with a definition without the Pfam route); (c) both side by side.
"""}
for fam, txt in NOTE.items():
    p = os.path.join(RES, f"FAMILY_DEFINITION_PROPOSAL_{fam}_2026-12-02.md"); t = open(p, encoding="utf-8").read()
    if MARK not in t:
        open(p, "a", encoding="utf-8").write(txt); print("section appended:", os.path.basename(p))
mf = os.path.join(RES, "MANIFEST_mirror_gfc073_2026-12-02.tsv"); t = open(mf, encoding="utf-8").read(); n = 0
with open(mf, "a", encoding="utf-8", newline="") as fh:
    for fx in ("family_myg", "family_cys"):
        for root, _, files in os.walk(os.path.join(M, "fixtures", fx)):
            for f in sorted(files):
                rel = os.path.relpath(os.path.join(root, f), M)
                if rel in t:
                    continue
                fh.write("\t".join(["L08", rel, "NEW in the mirror only: frozen cut written by the lane's own step 1 (cut_family_fixtures / cut_domains / cut_pangenes / cut_7sp_trees) for the check family", "", hashlib.md5(open(os.path.join(root, f), "rb").read()).hexdigest(), "0"]) + "\n"); n += 1
print("fixture rows added to the manifest:", n)
