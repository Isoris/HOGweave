"""L14 step 07 (2026-11-29, coordinator request): the C-type lectin (and TRIM) sequences that the coding worker's length-outlier rule removes
(eligibility.tsv reasons 'length outlier': length > 1.8 x or < 0.5 x the median of supported models), with their domain architecture from existing tables.
Domain sources (read only):
  Gar / Mac : raw InterProScan 5.78-109.0 TSVs (ordered Pfam domains with positions, COILS, TMHMM / Phobius TM rows, SignalP rows if present) joined through
              orthofinder_inputs_v5_noX/ID_MAP.tsv (id_v4 -> default_id = rna-<transcript>) to the protein ids Gar_<gene>_<transcript>.
  C. fuscus : _domain_comparison_2026-10-28/tables/Cfus_ipr559_part*_per_protein.tsv (InterProScan 5.59, accession sets only, no order / counts per accession).
  others    : no per-protein domain table found (searched: _domain_comparison_2026-10-28/tables, tables_17sp; analysis_immune_cluster_definition/out); listed as such.
Also: whether the sequence was a leaf of a build-2 tree of the unit (CTL: c_type_lectin_domain, cd209_antigen_like; TRIM: trim16-like, TRIM16-like, ISG15 ligase build-1/2 .trim.faa).
Output: ../RESULTS/LENGTH_OUTLIERS_domain_architecture_2026-11-29.tsv
usage: python l14_07_length_outliers.py"""
import os, re, csv, glob
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "RESULTS")
TI = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\tree_inputs_TRIM_CTL_2026-11-29"
PA = r"F:\data\Siluriformes_comparative_v1.0\_panel_annotations_2026-10\orthofinder_inputs_v5_noX"
DC = r"F:\data\Siluriformes_comparative_v1.0\_domain_comparison_2026-10-28\tables"
IPR_RAW = {"Clarias_gariepinus": r"F:\data\fClaHyb_func_annotation_v1.0\fClaHyb_Gar\fClaHyb_Gar_interpro\fClaHyb_Gar.genomewide.proteins.interproscan.tsv",
           "Clarias_macrocephalus": r"F:\data\fClaHyb_func_annotation_v1.0\fClaHyb_Mac\fClaHyb_Mac_interpro\fClaHyb_Mac.genomewide.proteins.interproscan.tsv"}
B1 = "F:/data/gene_trees_loci_2026-10-30/families"
UNIT = {"CTL": ["c_type_lectin_domain", "cd209_antigen_like"], "TRIM": ["ubiquitin_protein_ligase_trim16_like", "tripartite_motif_containing_16_like", "ubiquitin_isg15_ligase"]}
names = {}
for r in csv.reader(open(r"F:\data\manuscript_ready\_repetitive\analysis_immune_cluster_definition\out\domain_accession_names.tsv", encoding="utf-8"), delimiter="\t"):
    if len(r) >= 3:
        names[r[1]] = r[2]
rows = []
for fam in ("CTL", "TRIM"):
    e = pd.read_csv(f"{TI}/{fam}_eligibility.tsv", sep="\t", dtype=str, keep_default_na=False)
    lo = e[e.reasons.str.contains("length outlier")].copy(); lo["family"] = fam
    leaves = set()
    for s in UNIT[fam]:
        for l in open(f"{B1}/{s}/{s}.trim.faa", encoding="utf-8"):
            if l.startswith(">"):
                leaves.add(l[1:].strip().split("|")[1])
    lo["leaf_of_build1_2_unit_tree"] = lo.seq_id.isin(leaves)
    rows.append(lo)
L = pd.concat(rows, ignore_index=True)
im = pd.read_csv(f"{PA}/ID_MAP.tsv", sep="\t", dtype=str, keep_default_na=False)
tx = dict(zip(im.id_v4, im.default_id.str.replace("^rna-", "", regex=True)))
L["transcript"] = L.seq_id.map(tx).fillna("")
want = {sp: set(L[(L.species == sp)].transcript) - {""} for sp in IPR_RAW}
arch = {}; other = {}
for sp, p in IPR_RAW.items():
    with open(p, encoding="utf-8", errors="replace") as f:
        for l in f:
            parts = l.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            m = re.match(r"^(?:Gar|Mac)_.+?_((?:XM|NM|XR|NR)_\d+\.\d+)", parts[0])
            if not m or m.group(1) not in want[sp]:
                continue
            t = m.group(1)
            if parts[3] == "Pfam":
                arch.setdefault((sp, t), set()).add((int(parts[6]), int(parts[7]), parts[4], parts[5]))
            elif parts[3] in ("Coils", "TMHMM", "Phobius", "SignalP_EUK", "SignalP_GRAM_POSITIVE", "SignalP_GRAM_NEGATIVE"):
                if parts[3] == "Phobius" and parts[4] not in ("TRANSMEMBRANE", "SIGNAL_PEPTIDE"):
                    continue
                other.setdefault((sp, t), set()).add(f"{parts[3]}:{parts[4]}:{parts[6]}-{parts[7]}")
cf = pd.concat([pd.read_csv(x, sep="\t", dtype=str, keep_default_na=False) for x in glob.glob(f"{DC}/Cfus_ipr559_part*_per_protein.tsv")])
cfk = dict(zip(cf.protein, cf.pfam_accessions))

def describe(r):
    if r.species in IPR_RAW:
        a = sorted(arch.get((r.species, r.transcript), set()))
        if not a and (r.species, r.transcript) not in other:
            return "", "", "", "no rows for this transcript in the raw InterProScan 5.78 TSV", ""
        order = " - ".join(f"{acc}({names.get(acc, d)})" for s, e, acc, d in a)
        n_ctld = sum(1 for x in a if x[2] == "PF00059")
        doms = sorted(set(x[2] for x in a))
        return order, str(n_ctld), ";".join(doms), "InterProScan 5.78-109.0 raw TSV (Pfam, ordered by start)", ";".join(sorted(other.get((r.species, r.transcript), set())))
    if r.species == "Clarias_fuscus":
        k = "rna-" + r.transcript if r.transcript else ""
        acc = cfk.get(k, cfk.get(r.transcript, None))
        if acc is None:
            return "", "", "", "C. fuscus per-protein table: protein not found", ""
        return "", "", acc, "C. fuscus InterProScan 5.59 per-protein accession set (no order or copy number)", ""
    return "", "", "", "no per-protein domain table found for this species", ""

D = pd.DataFrame([describe(r) for r in L.itertuples()], columns=["pfam_architecture_ordered", "n_CTLD_PF00059", "pfam_accessions", "domain_source", "coils_TM_signal"])
L = pd.concat([L.reset_index(drop=True), D], axis=1)
cols = ["family", "seq_id", "copy_id", "species", "membership_state", "copy_class", "source", "location", "orthogroup", "length", "leaf_of_build1_2_unit_tree",
        "transcript", "pfam_architecture_ordered", "n_CTLD_PF00059", "pfam_accessions", "coils_TM_signal", "domain_source", "reasons"]
with open(os.path.join(RES, "LENGTH_OUTLIERS_domain_architecture_2026-11-29.tsv"), "w", encoding="utf-8", newline="\n") as f:
    f.write("# L14 2026-11-29: sequences removed by the length-outlier rule of the L08 tree inputs (eligibility.tsv), with domain architecture from existing tables (code/l14_07_length_outliers.py). Table only, no decision.\n")
    L[cols].to_csv(f, sep="\t", index=False, lineterminator="\n")
for fam in ("CTL", "TRIM"):
    x = L[L.family == fam]; gm = x[x.species.isin(IPR_RAW)]
    print(fam, "outliers", len(x), "GarMac", len(gm), "by state", gm.membership_state.value_counts().to_dict(), "build-tree leaves", int(x.leaf_of_build1_2_unit_tree.sum()),
          "GarMac leaves", int(gm.leaf_of_build1_2_unit_tree.sum()))
    if fam == "CTL":
        print(" n_CTLD distribution (Gar/Mac):", gm.n_CTLD_PF00059.value_counts().to_dict())
        print(" length range", x.length.astype(int).min(), x.length.astype(int).max())
        top = gm.pfam_accessions.value_counts().head(15); print(top.to_string())
