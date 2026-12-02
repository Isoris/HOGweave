"""L14 step 05 (2026-11-29): taxon panels of the two tree scopes (17 species = build-1 / build-2 panel; 13 species = WL05 D2 MAIN13 = the 17 minus the
four projected proteomes). One row per species: proteome file used by build 1 / 2 (orthofinder_inputs_v5_noX), md5, protein count, annotation source and
projected flag (SPECIES.tsv), isoform rule, membership in each scope (MAIN13 from d2_common.py TREES['MAIN13'] / PROJECTED), and the family homologue counts of
the build-1 unit FASTAs (TRIM: trim16-like + TRIM16-like + ISG15 ligase; CTL: c-type lectin domain + CD209) per species.
Output: ../RESULTS/TAXON_PANELS_2026-11-29.tsv
usage: python l14_05_taxon_panels.py"""
import os, sys, csv, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from l14_lib import md5
sys.path.insert(0, r"F:\data\manuscript_ready\_worklanes_2026-11-10_night\D2_dup_dating\code")
import d2_common as D2
PA = "F:/data/Siluriformes_comparative_v1.0/_panel_annotations_2026-10/orthofinder_inputs_v5_noX"
B1 = "F:/data/gene_trees_loci_2026-10-30/families"
FAM = {"TRIM": ["ubiquitin_protein_ligase_trim16_like", "tripartite_motif_containing_16_like", "ubiquitin_isg15_ligase"],
       "CTL": ["c_type_lectin_domain", "cd209_antigen_like"]}
main13 = set(re.findall(r"[A-Z][a-z]+_[a-z]+", D2.TREES["MAIN13"]))
spinfo = {r["file"][:-4]: r for r in csv.DictReader(open(f"{PA}/SPECIES.tsv", encoding="utf-8"), delimiter="\t")}
cnt = {k: {} for k in FAM}; cnt_tree = {k: {} for k in FAM}
for k, slugs in FAM.items():
    seen = set(); seent = set()
    for s in slugs:
        for l in open(f"{B1}/{s}/{s}.faa", encoding="utf-8"):
            if l.startswith(">"):
                sp, p, og = l[1:].strip().split("|")
                if p not in seen:
                    seen.add(p); cnt[k][sp] = cnt[k].get(sp, 0) + 1
        for l in open(f"{B1}/{s}/{s}.trim.faa", encoding="utf-8"):
            if l.startswith(">"):
                sp, p, og = l[1:].strip().split("|")
                if p not in seent:
                    seent.add(p); cnt_tree[k][sp] = cnt_tree[k].get(sp, 0) + 1
rows = []
for sp in sorted(spinfo):
    f = f"{PA}/{sp}.faa"; n = sum(1 for l in open(f, encoding="utf-8") if l.startswith(">")); i = spinfo[sp]
    rows.append(dict(species=sp, proteome_label=i["proteome"], file=f.replace("/", "\\"), md5=md5(f), n_proteins=n, annotation_source=i["annotation_source"],
                     projected=i["projected"], in_scope_17=True, in_scope_13_MAIN13=sp in main13,
                     d2_PROJECTED=sp in D2.PROJECTED,
                     isoform_rule="one protein per gene: splice-QC qualified representative (longest CDS among models passing every check), else rescue model (panel README step 4); X-containing proteins removed in v5_noX (REMOVED_X_sequences.tsv)",
                     TRIM_unit_build1_faa_proteins=cnt["TRIM"].get(sp, 0), TRIM_unit_build1_trimmed_proteins=cnt_tree["TRIM"].get(sp, 0),
                     CTL_unit_build1_faa_proteins=cnt["CTL"].get(sp, 0), CTL_unit_build1_trimmed_proteins=cnt_tree["CTL"].get(sp, 0)))
assert len(main13) == 13 and all(r["in_scope_13_MAIN13"] == (r["projected"] == "no") for r in rows), "MAIN13 != 17 minus projected"
cols = list(rows[0].keys())
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "RESULTS", "TAXON_PANELS_2026-11-29.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("# L14 taxon panels 2026-11-29. 17 = orthofinder_inputs_v5_noX panel (build 1 / build 2); 13 = WL05 D2 MAIN13 (d2_common.py) = 17 minus projected "
             "(C. apus, C. dussumieri, P. lineatus, T. rosablanca); assert checked by code/l14_05_taxon_panels.py. Unit counts = distinct proteins in the build-1 "
             ".faa / .trim.faa of the unit label FASTAs (TRIM: GFC007 + GFC008 + GFC009 slugs; CTL: GFC003 + GFC005 slugs).\n")
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
for r in rows:
    print(r["species"], r["n_proteins"], r["projected"], r["in_scope_13_MAIN13"], r["TRIM_unit_build1_faa_proteins"], r["TRIM_unit_build1_trimmed_proteins"], r["CTL_unit_build1_faa_proteins"], r["CTL_unit_build1_trimmed_proteins"])
