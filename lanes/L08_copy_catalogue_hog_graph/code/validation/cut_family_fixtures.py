"""Cuts the frozen fixtures of the two pilot families from the REAL files named by the L12 / L13 inventories (read-only).
Run once: python -B validation/cut_family_fixtures.py     Writes code/fixtures/family_trim/ and code/fixtures/family_ctl/ and a
SOURCES.tsv (source path, md5, what was cut) in each. Nothing is computed here: rows and lines are selected, GFF attribute
columns are reduced to ID / Parent / description / biotype to keep the cut small (said in SOURCES.tsv).
"""
import csv, hashlib, os, re, shutil, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); FIX = os.path.join(os.path.dirname(HERE), "fixtures")
WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
L13 = WL + r"\L13_orthogroup_HOG_inputs_inventory\RESULTS\TRIM16_CTL_GROUPS_2026-11-29.tsv"
L12L = WL + r"\L12_tree_inputs_inventory\RESULTS\LEAF_RESOLUTION_2026-11-29.tsv"
L12R = WL + r"\L12_tree_inputs_inventory\RESULTS\LEAF_RESOLUTION_repertoire_by_source_2026-11-29.tsv"
ANN = r"F:\data\fClaHyb_func_annotation_v1.0"
GFF = {h: ANN + rf"\fClaHyb_{h}\fClaHyb_{h}_genes_lifton\biotype_subsets\fClaHyb_{h}.lifton.protein_coding.gff3" for h in ("Gar", "Mac")}
BRK = {"Gar": r"D:\fClaHyb_Gar_braker3_symmetric_2026-11-19\fClaHyb_Gar_LG.braker3.output_gff", "Mac": ANN + r"\fClaHyb_Mac\fClaHyb_Mac_genes_braker3\fClaHyb_Mac_LG.braker3.gff3"}
W33 = r"F:\data\manuscript_ready\_worklines_2026-11-26\W33_family_graph_resolutions\work"
PANEL = r"F:\data\Siluriformes_comparative_v1.0\_panel_annotations_2026-10\orthofinder_inputs_v5_noX"
OFG = r"F:\data\Siluriformes_comparative_v1.0\_hemizygous_arrays_2026-10-30\cache\of_genes_all.tsv"
BED = r"F:\data\manuscript_ready\_assembly\known_assembly_duplicates_2026-10-31.bed"
B1 = r"F:\data\gene_trees_loci_2026-10-30"; B2 = r"F:\data\manuscript_ready\_gene_functional\_status_2026-10-31\family_trees_rerun\families"
D2T = r"F:\data\manuscript_ready\_worklanes_2026-11-10_night\D2_dup_dating\tables"
H1 = r"F:\data\manuscript_ready\_gene_functional\_status_2026-10-31\evol_registry_v02_2026-11-10\lanes\H1_recovery\tables\merge_missed_copies.tsv"
INV = r"F:\data\manuscript_ready\_inv_functional_NLR\figures\family_trees_v1"
HOGML = r"F:\data\manuscript_ready\_repetitive\analysis_array_catalogue_lifton\out\hog_n8_ml_sh80_c0.5_genes.tsv"
# 0.7.2 (L58): the cut of a family is described in its definition file (code/families/<ID>.family.json, section "cut"); FAM below is
# built from the registry (the literal FAM_BEFORE_L58 is kept for the unit test that compares the two for TRIM / CTL).
#   python -B validation/cut_family_fixtures.py --family NLR [--l13-table FILE]      a new family (its fixture folder must not exist)
#   python -B validation/cut_family_fixtures.py --overwrite                            the default families again (rewrites their frozen cuts)
sys.path.insert(0, os.path.dirname(HERE))
from gfcgraph import families as FAMREG


def fam_from_registry():
    out = {}
    for fid in FAMREG.ids():
        d = FAMREG.get(fid); c = d["cut"]
        out[d["fixture"]] = dict(unit_prefix=c["unit_prefix"], extra_labels=list(c["extra_labels"]), unit_labels=list(d["unit_labels"]), inv=list(c["inv"]), h1_names=list(c["h1_names"]),
                                 trees={k: v.replace("{B1}", B1).replace("{B2}", B2) for k, v in c["trees"].items()}, slugs=list(c["slugs"]), inv_root=c["inv_root"], family_id=fid,
                                 l13_table=d["l13"]["table"])
    return out


FAM_BEFORE_L58 = {
    "family_trim": dict(unit_prefix="TRIM family", extra_labels=["GFC036", "GFC056", "GFC094"], unit_labels=["GFC007", "GFC008", "GFC009"], inv=["A9_TRIM", "A17_TRIM"],
                        h1_names=["ubiquitin-protein ligase trim16-like", "tripartite motif-containing 16-like", "ubiquitin isg15 ligase", "ubiquitin-protein ligase trim39-like",
                                  "ubiquitin-protein ligase trim35-like", "tripartite motif-containing 75-like"],
                        trees={"b2_GFC007": B2 + r"\ubiquitin_protein_ligase_trim16_like\ubiquitin_protein_ligase_trim16_like.treefile",
                               "b1_GFC007": B1 + r"\families\ubiquitin_protein_ligase_trim16_like\ubiquitin_protein_ligase_trim16_like.treefile",
                               "b1_GFC008": B1 + r"\families\tripartite_motif_containing_16_like\tripartite_motif_containing_16_like.treefile",
                               "b2_GFC009": B2 + r"\ubiquitin_isg15_ligase\ubiquitin_isg15_ligase.treefile"},
                        slugs=["ubiquitin_protein_ligase_trim16_like", "tripartite_motif_containing_16_like", "ubiquitin_isg15_ligase"]),
    "family_ctl": dict(unit_prefix="C-type lectin", extra_labels=["GFC029", "GFC048"], unit_labels=["GFC003", "GFC005"], inv=[],
                       h1_names=["c-type lectin domain", "cd209 antigen-like", "macrophage mannose receptor", "lactose-binding lectin l-2-like"],
                       trees={"b2_GFC003": B2 + r"\c_type_lectin_domain\c_type_lectin_domain.treefile", "b1_GFC003": B1 + r"\families\c_type_lectin_domain\c_type_lectin_domain.treefile",
                              "b2_GFC005": B2 + r"\cd209_antigen_like\cd209_antigen_like.treefile"},
                       slugs=["c_type_lectin_domain", "cd209_antigen_like"]),
}


FAM = fam_from_registry()


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def rows(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def wtsv(p, rs, cols=None):
    cols = cols or (list(rs[0]) if rs else [])
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(cols)
        for r in rs:
            w.writerow([r.get(c, "") for c in cols])


def cut_gff(path, gene_ids, out, braker=False):
    """gene / mRNA / CDS lines of the genes; attributes reduced"""
    keep_tx = set(); n = 0
    with open(path, encoding="utf-8") as f, open(out, "w", encoding="utf-8", newline="\n") as o:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] not in ("gene", "mRNA", "transcript", "CDS"):
                continue
            a = dict(x.split("=", 1) for x in c[8].strip(";").split(";") if "=" in x)
            if c[2] == "gene":
                gid = a.get("ID", "").replace("gene-", "", 1)
                if gid in gene_ids:
                    c[8] = f"ID={a['ID']}" + (f";description={a['description']}" if "description" in a else "") + (f";gene_biotype={a['gene_biotype']}" if "gene_biotype" in a else "")
                    o.write("\t".join(c) + "\n"); n += 1
            elif c[2] in ("mRNA", "transcript"):
                if a.get("Parent", "").replace("gene-", "", 1) in gene_ids:
                    keep_tx.add(a["ID"]); c[8] = f"ID={a['ID']};Parent={a['Parent']}" + (f";mutation={a['mutation']}" if "mutation" in a else ""); o.write("\t".join(c) + "\n")
            elif a.get("Parent", "") in keep_tx:
                c[8] = f"Parent={a['Parent']}"; o.write("\t".join(c) + "\n")
    return n


def fasta(path):
    out, k = {}, None
    with open(path, encoding="utf-8") as f:
        for l in f:
            if l[0] == ">":
                k = l[1:].split()[0]; out[k] = []
            elif k:
                out[k].append(l.strip())
    return {k: "".join(v) for k, v in out.items()}


def main():
    import argparse, glob
    ap = argparse.ArgumentParser(allow_abbrev=False); ap.add_argument("--family", help="family id(s), comma-separated; default: " + ", ".join(FAMREG.default_ids())); ap.add_argument("--l13-table", help="candidate table of the family (default: the table named in its definition; newest date when it has {date})")
    ap.add_argument("--overwrite", action="store_true", help="rewrite an existing frozen cut (a frozen cut is an input of the run of record: without this flag an existing fixture stops the run)"); a = ap.parse_args()
    fids = FAMREG.parse_ids(a.family); FAMREG.preflight(fids, "cut_family_fixtures", memory=False); todo = {FAMREG.get(f)["fixture"]: FAM[FAMREG.get(f)["fixture"]] for f in fids}
    for name, F in todo.items():
        if os.path.exists(os.path.join(FIX, name, "L13_candidates.cut.tsv")) and not a.overwrite:
            sys.exit(f"STOPPED: fixtures/{name} exists (frozen cut of family {F['family_id']}); nothing was written. Use --overwrite to cut it again, or --family <ID> for another family.")
        t = a.l13_table or os.path.join(os.path.dirname(L13), F["l13_table"])
        if "{date}" in t:
            found = sorted(glob.glob(t.replace("{date}", "*"))); t = found[-1] if found else t
        if not os.path.exists(t):
            sys.exit(f"STOPPED: candidate table of family {F['family_id']} not found ({t}): run L13 l13_extend.py --family {F['family_id']} first. Nothing was written.")
        F["l13_path"] = t
    l13_rows = {}
    og = rows(OFG); mem = rows(os.path.join(W33, "membership_genome.tsv")); genes_all = rows(os.path.join(W33, "genes_all.tsv"))
    ga = {(r["hap"], r["gid"]): r for r in genes_all}
    of = {(r["hap"], r["gid"].replace("gene-", "", 1)): r for r in og}
    prot = {"Gar": fasta(os.path.join(PANEL, "Clarias_gariepinus.faa")), "Mac": fasta(os.path.join(PANEL, "Clarias_macrocephalus.faa"))}
    leaves = rows(L12L); rep = rows(L12R); h1 = rows(H1); hogml = rows(HOGML)
    for name, F in todo.items():
        out = os.path.join(FIX, name); os.makedirs(os.path.join(out, "trees"), exist_ok=True); src = []; INV = F["inv_root"]; L13p = F["l13_path"]
        if L13p not in l13_rows:
            l13_rows[L13p] = rows(L13p)
        all13 = l13_rows[L13p]
        cand = [r for r in all13 if r["unit"].startswith(F["unit_prefix"])]
        wtsv(os.path.join(out, "L13_candidates.cut.tsv"), cand); src.append((L13p, f"{len(cand)} rows of the unit (all columns)"))
        genes = {(r["hap"], r["copy_id"]) for r in cand if r["copy_kind"] == "annotated LiftOn gene"}
        # additional catalogue families named by L12 as candidates (W33 genome members), and inversion-chapter tips
        extra = [dict(hap=r["hap"], gene_id=r["gid"], source=f"W33 genome member {r['gfc_id']} ({r['rule']})", label=r["gfc_id"]) for r in mem if r["gfc_id"] in F["extra_labels"]]
        for loc in F["inv"]:
            tp = os.path.join(INV, loc, "work", "tree.treefile")
            with open(tp, encoding="utf-8") as f:
                tips = sorted(set(re.findall(r"\b(Gar|Mac)_([A-Za-z0-9_.\-]+?)(?=[:,)])", f.read())))
            extra += [dict(hap=h, gene_id=g, source=f"inversion-chapter local tree {loc} tip", label=loc) for h, g in tips]; src.append((tp, f"{len(tips)} Gar / Mac tip names"))
        wtsv(os.path.join(out, "additional_candidates.cut.tsv"), extra, ["hap", "gene_id", "source", "label"]); src.append((os.path.join(W33, "membership_genome.tsv"), "rows of labels " + ", ".join(F["extra_labels"] + F["unit_labels"])))
        genes |= {(r["hap"], r["gene_id"]) for r in extra if (r["hap"], r["gene_id"]) in ga}
        wtsv(os.path.join(out, "membership_genome.cut.tsv"), [r for r in mem if r["gfc_id"] in F["unit_labels"] + F["extra_labels"]])
        wtsv(os.path.join(out, "genes_all.cut.tsv"), [ga[k] for k in sorted(genes) if k in ga]); src.append((os.path.join(W33, "genes_all.tsv"), "rows of the candidate genes (pfam, og, ncopy, description)"))
        for h in ("Gar", "Mac"):
            n = cut_gff(GFF[h], {g for hh, g in genes if hh == h}, os.path.join(out, f"{h}.lifton.cut.gff3")); src.append((GFF[h], f"{n} genes: gene / mRNA / CDS lines, attributes reduced to ID, Parent, description, gene_biotype, mutation"))
            bk = {g for r in cand if r["hap"] == h for g in r["BRAKER3_genes_overlapping"].split(";") if g}
            n = cut_gff(BRK[h], bk, os.path.join(out, f"{h}.braker3.cut.gff3")); src.append((BRK[h], f"{n} BRAKER3 genes listed by L13 as overlapping a candidate: gene / mRNA / CDS lines"))
        pid = [dict(hap=h, gene_id=g, panel_protein_id=of[(h, g)]["id_v4"], default_id=of[(h, g)]["default_id"], set=of[(h, g)]["set"]) for h, g in sorted(genes) if (h, g) in of]
        wtsv(os.path.join(out, "protein_ids.cut.tsv"), pid); src.append((OFG, f"{len(pid)} gene -> panel protein id rows"))
        with open(os.path.join(out, "proteins.cut.faa"), "w", encoding="utf-8", newline="\n") as f:
            for r in pid:
                s = prot[r["hap"]].get(r["panel_protein_id"])
                if s:
                    f.write(f">{r['panel_protein_id']}\n{s}\n")
        src += [(os.path.join(PANEL, "Clarias_gariepinus.faa"), "panel proteins of the candidate genes"), (os.path.join(PANEL, "Clarias_macrocephalus.faa"), "panel proteins of the candidate genes")]
        hh = [r for r in h1 if r["family"] in F["h1_names"]]
        wtsv(os.path.join(out, "WL06_H1_missed_copies.cut.tsv"), hh, ["family", "genome", "chrom", "start", "end", "strand", "best_query", "identity", "qcov", "ORF_STATUS", "N_METHODS", "CLASS"])
        src.append((H1, f"{len(hh)} rows of the family names, 12 columns"))
        wtsv(os.path.join(out, "L12_leaf_resolution.cut.tsv"), [r for r in leaves if r["row_type"] == "leaf" and any(s in r["tree_id"] for s in F["slugs"])],
             ["tree_id", "tree_md5", "hap", "leaf_id", "panel_protein_id", "gene_id", "status", "in_excluded_interval", "ML_group_build1_hog_n8_ml"])
        src.append((L12L, "leaf rows of the family trees, 9 columns"))
        wtsv(os.path.join(out, "hog_ml_build1.cut.tsv"), [r for r in hogml if r["slug"] in F["slugs"]]); src.append((HOGML, "rows of the family slugs"))
        for tid, p in F["trees"].items():
            shutil.copyfile(p, os.path.join(out, "trees", tid + ".treefile")); src.append((p, f"whole file -> trees/{tid}.treefile"))
        for t, col in (("D2b_duplication_events_primary_root.tsv", "tree"), ("D2b_family_tree_reconciliation.tsv", "tree")):
            rs = [r for r in rows(os.path.join(D2T, t)) if r[col] in F["slugs"]]; wtsv(os.path.join(out, "WL05_" + t.replace(".tsv", ".cut.tsv")), rs); src.append((os.path.join(D2T, t), f"{len(rs)} rows of the family trees"))
        rs = [r for r in rows(os.path.join(B1, "reconcile_summary.tsv")) if r["fam"] in F["slugs"]]; wtsv(os.path.join(out, "script21_reconcile_summary.cut.tsv"), rs); src.append((os.path.join(B1, "reconcile_summary.tsv"), "rows of the family trees"))
        for n in ("species_tree_17sp_ASTRAL.nwk", "species_tree_17sp_ASTRAL_collapsed.nwk"):
            shutil.copyfile(os.path.join(B1, "species_tree", n), os.path.join(out, "trees", n)); src.append((os.path.join(B1, "species_tree", n), "whole file"))
        shutil.copyfile(BED, os.path.join(out, "exclusion.bed")); src.append((BED, "whole file"))
        wtsv(os.path.join(out, "SOURCES.tsv"), [dict(source=p, md5=md5(p), cut=what) for p, what in src], ["source", "md5", "cut"])
        size = sum(os.path.getsize(os.path.join(dp, f)) for dp, _, fs in os.walk(out) for f in fs)
        print(name, "candidates", len(cand), "annotated genes", len(genes), "proteins", len(pid), "fixture bytes", size)


if __name__ == "__main__":
    main()
