"""Optional layers that follow their inputs: internal organisation of clusters (gfcarch tables), SD overlay (provisional),
OrthoFinder tables, the general HOGweave feature files (GFF3 / BED), positional pairs, summary, README, MANIFEST."""
import os, re, glob, json, gzip, datetime
from collections import defaultdict, OrderedDict
from . import util as U, VERSION
from .dataseq import annotation_and_sequences, tree_excerpts_and_group_fasta          # noqa: F401 (called from cli)

CLASS_PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]


def _hdr(E, *more):
    return E.header + list(more)


from .orgsd import organisation, organisation_overview, SD_LABEL          # noqa: F401,E402 (optional layers read from other output sets)


# ====================================================================== OrthoFinder tables
def orthofinder_tables(E):
    M = E.M; of = M.P.get("orthofinder", {}); f = of.get("orthogroups", "")
    E.of_counts = {}
    if not f or not os.path.exists(f):
        M.not_produced.append(dict(output="tables/orthogroups.tsv, orthogroup_membership.tsv", unit="whole run", missing_input="OrthoFinder Orthogroups.tsv"))
        return
    M.src("OrthoFinder Orthogroups.tsv (17 species)", f)
    want = {c["orthogroup"] for c in M.copies.values() if c["orthogroup"].startswith("OG")}
    g = M.P.get("genomes", {}); hapcol = {g[h]["orthofinder_column"]: h for h in ("Gar", "Mac") if h in g and g[h].get("orthofinder_column")}
    idm = {}
    if of.get("id_map") and os.path.exists(of["id_map"]):
        a, b = of.get("id_map_columns", ["id_v4", "default_id"])
        sp_need = set(hapcol)
        with open(of["id_map"], encoding="utf-8") as fh:
            head = fh.readline().rstrip("\n").split("\t"); ia, ib, isp = head.index(a), head.index(b), head.index("species")
            for l in fh:
                p = l.rstrip("\n").split("\t")
                if p[isp] in sp_need:
                    idm[p[ia]] = p[ib]
        M.src("OrthoFinder id map", of["id_map"])
    E.of_idmap = idm
    rows = []; E.of_members = []          # (og, species, hap, of_id, transcript)
    with open(f, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for l in fh:
            p = l.rstrip("\n").split("\t")
            if p[0] not in want:
                continue
            r = dict(orthogroup=p[0]); tot = 0
            for i, sp in enumerate(head[1:], 1):
                ids = [x.strip() for x in (p[i] if i < len(p) else "").split(",") if x.strip()]
                r["n_" + sp] = len(ids); r[sp] = ", ".join(ids) if ids else "none"; tot += len(ids)
                if sp in hapcol:
                    E.of_counts.setdefault(p[0], {})[hapcol[sp]] = len(ids)
                for x in ids:
                    E.of_members.append((p[0], sp, hapcol.get(sp, ""), x, idm.get(x, "")))
            r["n_genes_total"] = tot; r["families_of_the_run"] = ""
            rows.append(r)
    E.of_rows = rows; E.of_head = head[1:]
    # species counts: CAFE input when given
    cf = M.P.get("cafe_family_table", "")
    if cf and os.path.exists(cf):
        M.src("CAFE family table (annotated counts per species)", cf)
        crow = [{k_: (v_ if v_ != "" else "none" if k_ in ("catalogue_labels", "family_unit") else "not recorded") for k_, v_ in r.items()} for r in U.read_tsv(cf) if r["orthogroup"] in want]
        ccols = ["orthogroup"] + [k for k in (crow[0].keys() if crow else []) if k.startswith("count_")] + ["catalogue_labels", "family_unit", "counts_note"]
        sp = M.P.get("species_table", "")
        note = []
        if sp and os.path.exists(sp):
            srows = U.read_tsv(sp); M.src("species / annotation source table", sp)
            U.write_tsv(os.path.join(E.out, "tables", "species_annotation_sources.tsv"), srows, list(srows[0].keys()), _hdr(E, "annotation source of each proteome of the 17-species OrthoFinder run (projected = gene models transferred with miniprot from a relative)"))
            note = ["annotation source per species: tables/species_annotation_sources.tsv (projected proteomes are flagged there); counts are annotated genes, not counted copies"]
        U.write_tsv(os.path.join(E.out, "tables", "orthogroup_x_species_counts.tsv"), crow, ccols, _hdr(E, "annotated genes per species per orthogroup (input table of the CAFE5 analysis, lane L78), restricted to the orthogroups that hold a copy of this run", *note))
    else:
        M.not_produced.append(dict(output="tables/orthogroup_x_species_counts.tsv", unit="whole run", missing_input="species count table (CAFE input)"))


def orthofinder_tables_finish(E, tx2gene):
    """written after the GFF3 pass: orthogroups.tsv and the long membership table with gene and copy ids"""
    M = E.M
    if not getattr(E, "of_rows", None):
        return
    for r in E.of_rows:
        r["families_of_the_run"] = "; ".join(sorted(E.og_fams.get(r["orthogroup"], []))) or "none"
    cols = ["orthogroup", "families_of_the_run", "n_genes_total"] + ["n_" + s for s in E.of_head] + E.of_head
    U.write_tsv(os.path.join(E.out, "tables", "orthogroups.tsv"), E.of_rows, cols,
                _hdr(E, "one row per orthogroup of the 17-species OrthoFinder run that holds a copy of this run: number of genes and gene ids per species, as in OrthoFinder's Orthogroups.tsv (ids of the OrthoFinder input)",
                     "full file: " + M.P["orthofinder"]["orthogroups"], "GENESPACE ran on these orthogroups (not on hierarchical orthogroups); the tree group of record is read from reconciled gene trees (tables/tree_groups.tsv)"))
    rows = []
    for og, sp, hap, x, tx in E.of_members:
        gene = tx2gene.get(hap, {}).get(tx, "") if hap else ""
        cid = f"{hap}:{gene}" if gene else ""
        rows.append(dict(orthogroup=og, species=sp, haplotype=hap or "not a haplotype of the F1 assembly", orthofinder_id=x, transcript_id=tx or ("not mapped (no id map for this species)" if not hap else "not in the id map"),
                         gene_id=gene or ("not applicable" if not hap else "not resolved: annotation GFF3 not read or transcript not in it"), copy_id=cid if cid in M.copies else ("none: gene is not a copy of this run" if gene else "not applicable")))
    U.write_tsv(os.path.join(E.out, "tables", "orthogroup_membership.tsv"), rows, ["orthogroup", "species", "haplotype", "orthofinder_id", "transcript_id", "gene_id", "copy_id"],
                _hdr(E, "long form of tables/orthogroups.tsv: one row per gene of an orthogroup; gene and copy ids for the two haplotypes of the F1 assembly"))
    hl = [dict(layer="orthogroup (OG)", source="OrthoFinder, 17 species", role="container of the families; GENESPACE ran on orthogroups (not HOGs); catalogue labels are built from names + orthogroups", stored_in="copies.tsv: orthogroup; orthogroups.tsv"),
          dict(layer="revised orthogroup", source="gfcgraph (subset step)", role="orthogroup after the split / merge revision used to cut subset trees", stored_in="copies of the family units (B4_end_to_end: revised_group; not a column of copies.tsv)"),
          dict(layer="N12 = ancestor of the two haplotypes", source="gfcgraph reconciliation of the subset trees (run of record 0.7.1)", role="THE TREE GROUP OF RECORD", stored_in="copies.tsv: tree_group; tree_groups.tsv"),
          dict(layer="N0 = root level of the copy set", source="gfcgraph", role="stored beside N12, not used for the counts", stored_in="tree_groups.tsv: group_N0"),
          dict(layer="HOG of the 7-species OrthoFinder run (N2) and group of the 17-species database run (N8)", source="OrthoFinder N-level tables read by gfcgraph", role="comparison columns of the record only", stored_in="B4_end_to_end columns hog_7sp_N2, group_DB17_N8 (not exported as columns)")]
    U.write_tsv(os.path.join(E.out, "tables", "hog_levels.tsv"), hl, ["layer", "source", "role", "stored_in"], _hdr(E, "which grouping layers the run stores, and which one is the tree group of record"))


# ====================================================================== general feature files (GFF3 + BED)
def chrom_lengths(E):
    g = E.M.P.get("genomes", {}); out = {}
    for h in ("Gar", "Mac"):
        out.update(U.fai_lengths(g.get(h, {}).get("fasta", "")))
    if not out:          # no genome index: the largest coordinate seen
        for c in list(E.M.copies.values()) + list(E.M.clusters.values()):
            out[c["chromosome"]] = max(out.get(c["chromosome"], 0), int(c["end"]))
    return out


def hap_chroms(E):
    """{haplotype: set of sequence names}: from the index of each haplotype's FASTA, or from the copies and clusters of the run when no FASTA is given"""
    g = E.M.P.get("genomes", {}); out = {}
    for h in ("Gar", "Mac"):
        out[h] = set(U.fai_lengths(g.get(h, {}).get("fasta", ""))) or {c["chromosome"] for c in list(E.M.copies.values()) + list(E.M.clusters.values()) if c["haplotype"] == h}
    return out


def _rgb(i):
    pal = ["37,125,224", "244,114,48", "0,184,148", "242,166,0", "238,127,172", "0,138,23", "106,76,226", "236,70,71"]
    return pal[i % 8]


SD_GFF = ("sd_pairs_with_an_end_in_cluster", "sd_pairs_both_ends_overlap_span", "sd_pairs_contained_in_span", "sd_pairs_both_ends_hold_a_member_copy", "sd_organisation_class_PROPOSAL", "sd_state")


def features_gff(E):
    M = E.M; L = chrom_lengths(E); E.chrom_len = L
    rec = "run of record" if M.kind == "run of record" else "check run, not of record"
    feats = []          # (chrom, start, end, order, line)
    pages = E.pages_of
    for cid, c in M.clusters.items():
        d = E.cl[cid]
        at = [("ID", cid), ("Name", cid), ("family_id", c["family_id"]), ("family", c["family_name"]), ("cluster_set", c["cluster_set"]), ("n_copies", d["n_copies"]), ("n_copies_counted", d["n_copies_counted"]),
              ("n_copies_annotated", d["n_copies_annotated"]), ("n_orthogroups", d["n_orthogroups"]), ("n_tree_groups", d["n_tree_groups"]), ("n_residual_groups", d["n_residual_groups"]), ("component_id", c["component_id"]),
              ("partner_clusters", " ".join(c["partner_clusters"]) or "none"), ("counterpart_class", d["counterpart_class"]), ("counterpart_state", d["counterpart_state"]), ("counted_once", c["counted_once"]), ("organisation", d["organisation"]), ("run_id", M.run_id), ("run_kind", rec)] + [(k_, d[k_]) for k_ in SD_GFF if k_ in d]
        fs, fe = c["start"], c["end"]
        feats.append((c["chromosome"], fs, fe, 0, "\t".join([c["chromosome"], "HOGweave", "gene_cluster", str(fs), str(fe), ".", ".", ".", U.gff_fmt(at)])))
        for k in M.members.get(cid, []):
            p = M.copies[k]
            at = [("ID", f"{cid}.{k}"), ("Parent", cid), ("Name", k), ("copy_id", k), ("gene_id", p["gene_id"]), ("orthogroup", p["orthogroup"]), ("tree_group", p["tree_group"]), ("group_kind", p["group_kind"]), ("counted", p["counted"]),
                  ("annotated", p["annotated"]), ("discovery_route", p["discovery_route"]), ("state", p["assignment_state"]), ("clustered", "yes")]
            ms0, me0 = M.mc(cid, k); ms0, me0 = max(ms0, c["start"]), min(me0, c["end"])
            if (ms0, me0) != (p["start"], p["end"]):
                at.append(("copy_record_interval", f"{p['start']}-{p['end']}")); at.append(("note", "interval of the member in the source of this cluster call; the copy record of copies.tsv (a merged record of the family unit) has another interval"))
            feats.append((p["chromosome"], ms0, me0, 1, "\t".join([p["chromosome"], "HOGweave", "cluster_member", str(ms0), str(me0), ".", p["strand"] if p["strand"] in "+-" else ".", ".", U.gff_fmt(at)])))
        # counterpart window / note for a cluster without a matched partner
        if not c["partner_clusters"]:
            done = False
            for pg in pages.get(cid, []):
                if pg["lead"] != cid or c["counterpart_class"] != "counterpart_region_placed_no_cluster_of_the_family" or done:
                    continue
                m = re.search(r"from (\d+) one-to-one pairs", pg["flags"])
                oh = "Mac" if c["haplotype"] == "Gar" else "Gar"; mw = re.match(r"(\S+):(\d+)-(\d+)$", pg.get("windows", {}).get(oh, "")); w = (mw.group(1), max(1, int(mw.group(2))), min(int(mw.group(3)), L.get(mw.group(1), int(mw.group(3))))) if mw else None
                if w and m:
                    feats.append((w[0], w[1], w[2], 0, "\t".join([w[0], "HOGweave", "counterpart_window", str(w[1]), str(w[2]), ".", ".", ".", U.gff_fmt([("ID", f"{cid}.counterpart_window"), ("of_cluster", cid), ("n_one_to_one_pairs", m.group(1)), ("note", "placed counterpart region; no cluster of the family in it (not evidence of absence)")])])))
                    done = True
            if not done:
                feats.append((c["chromosome"], c["start"], c["end"], 2, "\t".join([c["chromosome"], "HOGweave", "counterpart_note", str(c["start"]), str(c["end"]), ".", ".", ".", U.gff_fmt([("ID", f"{cid}.counterpart_note"), ("of_cluster", cid), ("note", d["counterpart_state"])])])))
    for k, p in M.copies.items():
        if not M.copy_clusters.get(k):
            at = [("ID", k), ("Name", k), ("copy_id", k), ("gene_id", p["gene_id"]), ("family_unit", p["family_unit"]), ("family_labels", " ".join(p["family_labels"]) or "none"), ("orthogroup", p["orthogroup"]), ("tree_group", p["tree_group"]),
                  ("group_kind", p["group_kind"]), ("counted", p["counted"]), ("annotated", p["annotated"]), ("discovery_route", p["discovery_route"]), ("state", p["assignment_state"]), ("clustered", "no")]
            feats.append((p["chromosome"], p["start"], p["end"], 1, "\t".join([p["chromosome"], "HOGweave", "cluster_member", str(p["start"]), str(p["end"]), ".", p["strand"] if p["strand"] in "+-" else ".", ".", U.gff_fmt(at)])))
    for ch, a, b, name in M.masks:
        feats.append((ch, a, b, 0, "\t".join([ch, "HOGweave", "masked_region", str(a), str(b), ".", ".", ".", U.gff_fmt([("ID", "mask." + name), ("Name", name), ("note", "interval masked in the assembly; its records are outside every count")])])))
    sdseen = set()
    for (ch, a, b, pid, end, orient, ident, selfov) in getattr(E, "sd", []):
        if ch in L and (ch, a, b, pid, end) not in sdseen:
            sdseen.add((ch, a, b, pid, end))
            feats.append((ch, max(1, a), min(b, L[ch]), 3, "\t".join([ch, "HOGweave", "segmental_duplication", str(max(1, a)), str(min(b, L[ch])), ".", ".", ".",
                                                                       U.gff_fmt([("ID", f"sd.{pid}.{end}"), ("Name", pid), ("pair_id", pid), ("pair_end", end), ("orientation", orient), ("identity_pct", ident), ("ends_overlap_each_other", selfov), ("source", "SD output set of lane L95"), ("note", SD_LABEL)])])))
    order = {ch: i for i, ch in enumerate(sorted(L, key=U.natkey))}
    feats.sort(key=lambda f: (order.get(f[0], 1e9), f[1], f[3], -f[2]))
    # parents before children: a member can start with its cluster (same start): order key 0 < 1 handles it
    td = os.path.join(E.out, "tables"); E.feature_counts = defaultdict(int)

    def write(path, keep):
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("##gff-version 3.2.1\n")
            for ch in sorted(L, key=U.natkey):
                if keep(ch):
                    fh.write(f"##sequence-region {ch} 1 {L[ch]}\n")
            fh.write(f"# HOGweave features of run {M.run_id} ({rec}); {VERSION}; features of HOGweave's own making (not a copy of the gene annotation); coordinates 1-based closed\n")
            for f in feats:
                if keep(f[0]):
                    fh.write(f[4] + "\n")
    hp = hap_chroms(E)
    write(os.path.join(td, "hogweave_features.all.gff3"), lambda ch: True)
    for h, pre in hp.items():
        if any(ch in pre for ch in L):
            write(os.path.join(td, f"hogweave_features.{h}.gff3"), lambda ch, pre=pre: ch in pre)
    for f in feats:
        E.feature_counts[f[4].split("\t")[2]] += 1
    # BED tracks (0-based, half-open)
    fams = {f: i for i, f in enumerate(M.families)}
    with open(os.path.join(td, "hogweave_clusters.bed"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f'track name="HOGweave clusters {M.run_id}" description="gene clusters; blocks = member copies, overlapping or nested copies merged into one block ({rec})" itemRgb="On"\n')
        for cid, c in sorted(M.clusters.items(), key=lambda kv: (order.get(kv[1]["chromosome"], 1e9), kv[1]["start"])):
            ms = [M.copies[k] for k in M.members.get(cid, [])]
            blocks = []; last = -1
            for (s_, e_) in sorted(M.mc(cid, k_) for k_ in M.members.get(cid, [])):          # BED12 blocks must not overlap: merge
                a, b = max(s_, c["start"]) - 1, min(e_, c["end"])
                if blocks and a <= blocks[-1][1]:
                    blocks[-1][1] = max(blocks[-1][1], b)
                else:
                    blocks.append([a, b])
            if not blocks or blocks[0][0] != c["start"] - 1:
                blocks.insert(0, [c["start"] - 1, c["start"]]) if (not blocks or blocks[0][0] > c["start"]) else blocks.__setitem__(0, [c["start"] - 1, blocks[0][1]])
            if blocks[-1][1] != c["end"]:
                if blocks[-1][1] < c["end"] - 1:
                    blocks.append([c["end"] - 1, c["end"]])
                else:
                    blocks[-1][1] = c["end"]
            fh.write("\t".join(map(str, [c["chromosome"], c["start"] - 1, c["end"], cid, min(1000, len(ms) * 10), ".", c["start"] - 1, c["end"], _rgb(fams[c["family_id"]]), len(blocks), ",".join(str(b - a) for a, b in blocks), ",".join(str(a - (c["start"] - 1)) for a, b in blocks)])) + "\n")
    with open(os.path.join(td, "clusters.bed"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("#chrom\tstart0\tend\tcluster_id\tn_copies\tstrand\tfamily_id\tcomponent_id\tcounted_once\tcounterpart_state\n")
        for cid, c in sorted(M.clusters.items(), key=lambda kv: (order.get(kv[1]["chromosome"], 1e9), kv[1]["start"])):
            fh.write("\t".join(map(U.clean, [c["chromosome"], c["start"] - 1, c["end"], cid, E.cl[cid]["n_copies"], ".", c["family_id"], c["component_id"], c["counted_once"], E.cl[cid]["counterpart_state"]])) + "\n")
    with open(os.path.join(td, "copies.bed"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("#chrom\tstart0\tend\tcopy_id\tscore\tstrand\torthogroup\ttree_group\tgroup_kind\tcounted\tcluster_id\tstate\n")
        for k, p in sorted(M.copies.items(), key=lambda kv: (order.get(kv[1]["chromosome"], 1e9), kv[1]["start"])):
            fh.write("\t".join(map(U.clean, [p["chromosome"], p["start"] - 1, p["end"], k, 0, p["strand"] if p["strand"] in "+-" else ".", p["orthogroup"], p["tree_group"], p["group_kind"], p["counted"], p["cluster_id"] or "not in a cluster", p["assignment_state"]])) + "\n")


def pairs_table(E):
    M = E.M; f = M.P.get("positional_pairs", "")
    if not f or not os.path.exists(f):
        M.not_produced.append(dict(output="tables/genespace_positional_pairs.tsv", unit="whole run", missing_input="one-to-one neighbour pairs table"))
        return
    M.src("one-to-one pairs between the haplotypes (positional layer)", f)
    keep = ["Orthogroup", "gar_id", "mac_id", "gar_default", "mac_default", "id_global", "gar_chrom", "gar_start", "gar_end", "gar_strand", "mac_chrom", "mac_start", "mac_end", "mac_strand", "pair_strand_relation", "noncorresponding_chrom", "rbh", "gs_hit", "gs_anchor", "gs_block", "gs_same_og"]
    rows = U.read_tsv(f)
    U.write_tsv(os.path.join(E.out, "tables", "genespace_positional_pairs.tsv"), rows, [k for k in keep if rows and k in rows[0]],
                _hdr(E, "one-to-one gene pairs between the two haplotypes used for the counterpart windows of the locus maps (lane L07 table; GENESPACE columns gs_*: GENESPACE ran on orthogroups, not on hierarchical orthogroups)",
                     "selected columns of " + f))


# ====================================================================== promised outputs (rule: outputs follow inputs)
CLUSTER_FILES = ("cluster_card.png", "cluster_card.tsv", "copies.tsv", "tree_tips.tsv", "tree_excerpt.nwk", "organisation.tsv", "members.protein.faa", "members.cds.fna", "members.genomic_loci.fna",
                 "members.NO_SEQUENCE.tsv", "cluster_region.fna", "cluster.gff3", "members.bed", "cluster.bed", "cluster_annotation.tsv")
DATA_FILES = ("organisation.tsv", "members.protein.faa", "members.cds.fna", "members.genomic_loci.fna", "members.NO_SEQUENCE.tsv", "cluster_region.fna", "cluster.gff3", "members.bed", "cluster.bed", "cluster_annotation.tsv")


def promises(E):
    """every file or folder the layout promises for the units of this export: [(path inside the output, unit id, reason to write when it is absent)]"""
    M = E.M; out = []; nodata = getattr(E.args, "no_data", False)
    from .model import NO_TG_CLASS
    for cid, c in M.clusters.items():
        if not E.want(c["family_id"]):
            continue
        cd = E.rel(E.cl_dir(cid)); unit = E.cl[cid]["unit"]; ids = M.members.get(cid, [])
        for f in CLUSTER_FILES:
            if f == "cluster_card.png":
                why = "cluster cards switched off (--no-cards)"
            elif f in DATA_FILES and nodata:
                why = "data layer switched off for this export (--no-data): annotation GFF3 / genome FASTA not read"
            elif f == "tree_excerpt.nwk":
                why = ("gene trees and tree-group tables of this class: " + NO_TG_CLASS) if not unit else "no copy of this cluster is a leaf of a stored subset tree of the unit (nothing to prune)" if not nodata else "data layer switched off (--no-data)"
            elif f == "members.genomic_loci.fna":
                nm = [k for k in ids if M.copies[k]["has_gene_model"] != "yes"]
                why = "no copy without a gene model in this cluster (nothing to write)" if not nm else "the copies without a gene model lie inside a masked interval of the assembly (no sequence written), or the genome FASTA was not given"
            elif f == "cluster_region.fna":
                why = "genome FASTA not given, or size limit of the region export (coordinates and a samtools faidx line are written instead)"
            elif f == "organisation.tsv":
                why = "organisation tables not given for this run"
            else:
                why = "annotation GFF3 or genome FASTA of this haplotype not given"
            out.append((cd + "/" + f, cid, why))
    for kid, k in M.components.items():
        if E.want(k["family_id"]):
            out.append((E.rel(E.comp_dir(kid)) + "/locus_map", kid, "locus-map page (fc10 renderer) that shows a cluster of this component"))
    for fid, F in M.families.items():
        if not E.want(fid):
            continue
        fd = E.rel(E.fam_dir(fid)); isunit = fid in M.unit_tables; cov = F["unit_of_record"]
        tw = ("tree figures / tree files of this run not given" if isunit else (f"this label is covered by the family unit {cov}: trees, groups, matrices and network figures are in the folder of {cov}" if cov != "none" else "gene trees and tree-group tables of this class: " + NO_TG_CLASS))
        out.append((fd + "/trees", fid, tw)); out.append((fd + "/groups", fid, tw if not nodata or not isunit else "data layer switched off (--no-data)"))
        out.append((fd + "/matrices", fid, "cluster x group matrix figures of this run not given" if isunit else (tw if cov != "none" else "no hogweave run for this class: no cluster x group matrix figure")))
        out.append((fd + "/network/network_figure", fid, "network figure of this run not given" if isunit else "a network figure per label family is not required and is not drawn; the edge table is network/cluster_edges.tsv where the family has edges"))
        out.append((fd + "/network", fid, "no edge of the cluster network in this family (one cluster, or clusters without a pair): no edge table" if not isunit else "edges of the unit network not given"))
        out.append((fd + "/population", fid, "per-fish layers: optional input, not read by this version (only the TRIM16-like locus has one today)"))
        if isunit:
            out.append((fd + "/trees/alignments", fid, "stored alignments of the subset tree jobs not given (tree_work_dir)"))
    return out


def promise_met(E, path):
    p = os.path.join(E.out, path.replace("/", os.sep))
    if path.endswith("/locus_map"):
        return bool(glob.glob(p + "_*.png"))
    if path.endswith("/network/network_figure"):
        return bool(glob.glob(os.path.join(os.path.dirname(p), "FIGURE_cluster_network_*.png")))
    if os.path.isdir(p):
        return bool(os.listdir(p))
    return os.path.exists(p)


def settle_promises(E):
    M = E.M; have = {r["output"] for r in M.not_produced}
    n = 0
    for path, unit, why in promises(E):
        if not promise_met(E, path) and path not in have:
            M.not_produced.append(dict(output=path, unit=unit, missing_input=why)); have.add(path); n += 1
    M.not_produced = [r for r in M.not_produced if r["output"] != "families/<family>/population/"]
    E.log(f"outputs follow inputs: {n} absent outputs listed in outputs_not_produced.tsv")


# ====================================================================== summary, README, MANIFEST
def tool_versions(E):
    M = E.M; v = OrderedDict(exporter=VERSION)
    for uid, T in M.unit_tables.items():
        gv = sorted({t.get("gfcgraph_version", "") for t in T["trees"] if t.get("gfcgraph_version")})
        v[f"gfcgraph ({uid})"] = ", ".join(gv) or "not stored in B4_trees"
        hw = M.families[uid]["unit"].get("hogweave_dir", "")
        f = sorted(glob.glob(os.path.join(hw, "locus_membership_*.tsv"))) if hw else []
        if f:
            c = U.comments(f[0], 3); m = re.search(r"hogweave [\d.]+ \([\d-]+\)", " ".join(c)); v[f"hogweave ({uid})"] = m.group(0) if m else "not stored"
    cat = M.run.get("catalogue") or {}
    if cat.get("cluster_flags") and os.path.exists(cat["cluster_flags"]):
        c = " ".join(U.comments(cat["cluster_flags"], 2)); m = re.findall(r"gfcarch [\d.]+", c); v["gfcarch (organisation)"] = ", ".join(dict.fromkeys(m)) or "not stored"
    v["assembly"] = M.P.get("genomes", {}).get("assembly", "not given")
    return v


def summary_and_readme(E, checks):
    M = E.M
    cl = list(M.clusters.values()); cp = list(M.copies.values())
    cat = [c for c in cl if c["cluster_set"].startswith("cluster table")]
    L = [f"HOGweave summary statistics · run {M.run_id} ({M.kind})", f"{VERSION} · written {datetime.date.today().isoformat()}", "",
         "Whole run", "---------",
         f"Families\t{len(M.families)}\t({sum(f in M.unit_tables for f in M.families)} family units with tree groups; {sum(f not in M.unit_tables for f in M.families)} catalogue labels, of them {sum(bool(F['clusters']) for f, F in M.families.items() if f not in M.unit_tables)} with at least one cluster)",
         f"Components\t{len(M.components)}", f"Clusters, all rows\t{len(cl)}",
         f"Clusters of the catalogue labels counted once, C. gariepinus haplotype\t{sum(c['haplotype'] == 'Gar' and c['counted_once'] == 'yes' for c in cat)}",
         f"Clusters of the catalogue labels counted once, C. macrocephalus haplotype\t{sum(c['haplotype'] == 'Mac' and c['counted_once'] == 'yes' for c in cat)}",
         f"Clusters of the catalogue labels listed, not counted (second label of a locus)\t{sum(c['counted_once'] != 'yes' for c in cat)}",
         f"Family labels with a cluster counted once\t{len({c['family_id'] for c in cat if c['counted_once'] == 'yes'})}",
         f"Copies\t{len(cp)}", f"Copies counted\t{sum(c['counted'] == 'yes' for c in cp)}", f"Copies in a cluster\t{sum(bool(c['cluster_id']) for c in cp)}",
         f"Copies with an annotated gene model\t{sum(c['annotated'] == 'yes' for c in cp)}", f"Copies inside a masked interval\t{sum(c['mask_state'] != 'no' for c in cp)}",
         f"Tree groups\t{len(M.groups)}", f"Edges of the cluster network\t{len(M.edges)}", f"Figure files\t{len(E.figs)}", ""]
    for uid, T in M.unit_tables.items():
        g = [x for x in M.groups.values() if x["family_id"] == uid]; cc = [M.clusters[c] for c in M.families[uid]["clusters"]]
        L += [f"Family unit {uid}: {M.families[uid]['family_name']}", "-" * 30,
              f"Copies in the candidate table\t{len(T['e2e'])}", f"Copies counted (view)\t{len(T['lm'])}",
              f"Clusters\t{len(cc)}\t(Gar {sum(c['haplotype'] == 'Gar' for c in cc)} / Mac {sum(c['haplotype'] == 'Mac' for c in cc)})",
              f"Components of clusters\t{sum(k['family_id'] == uid for k in M.components.values())}",
              f"Subset trees\t{len(T['trees'])}", f"Tree groups\t{len(g)}", f"Copies in tree groups\t{sum(len(x['copies']) for x in g)}",
              f"Residual groups (may hold more than one ancestral gene)\t{sum(x['kind_code'] == 'residual' for x in g)}", f"Copies in residual groups\t{sum(len(x['copies']) for x in g if x['kind_code'] == 'residual')}",
              f"Single copies at this level\t{sum(x['kind_code'] == 'singleton' for x in g)}"]
        for r in E.component_rows:
            pass
        tot = defaultdict(int)
        for r in E.component_rows:
            if r["family_id"] == uid and r["T_equals_M_U_D_R"] != "not assessed":
                for h in ("Gar", "Mac"):
                    for k in "TMUDR":
                        tot[(h, k)] += int(r[f"{h}_{k}"]); tot[(h, k, "a")] += int(r[f"{h}_{k}_annotated"])
        if tot:
            for h in ("Gar", "Mac"):
                L.append(f"T = M + U + D + R, {h}, all counted copies\t{tot[(h, 'T')]} = {tot[(h, 'M')]} + {tot[(h, 'U')]} + {tot[(h, 'D')]} + {tot[(h, 'R')]}")
                L.append(f"T = M + U + D + R, {h}, annotated gene models\t{tot[(h, 'T', 'a')]} = {tot[(h, 'M', 'a')]} + {tot[(h, 'U', 'a')]} + {tot[(h, 'D', 'a')]} + {tot[(h, 'R', 'a')]}")
        L.append("")
    catc = {cid: c for cid, c in M.clusters.items() if c["cluster_set"].startswith("cluster table")}
    if catc:
        fam_rows = getattr(E, "family_rows", [])
        two = sum(1 for k in M.copies if sum(1 for x in set(M.copy_clusters.get(k, [])) if x in catc and catc[x]["counted_once"] == "yes") >= 2)
        sets = {}; same = 0
        for cid in sorted(catc, key=U.natkey):
            key = (catc[cid]["haplotype"], frozenset(M.members.get(cid, [])))
            same += key in sets; sets.setdefault(key, cid)
        loci = defaultdict(int); byc = defaultdict(list)
        for cid, c in catc.items():
            byc[(c["haplotype"], c["chromosome"])].append((c["start"], c["end"]))
        for (h, ch), iv in byc.items():
            iv.sort(); end = None
            for a_, b_ in iv:
                if end is None or a_ > end:
                    loci[h] += 1; end = b_
                else:
                    end = max(end, b_)
        notes = ["", "How to read the counts (they are not all additive)", "-" * 50,
                 f"tables/families.tsv counts a copy in EVERY family row that lists it (a gene with two family labels; a unit and its labels): the column sums are {sum(int(r['copies']) for r in fam_rows)} copies and {sum(int(r['copies_in_clusters']) for r in fam_rows)} copies in clusters, against {len(M.copies)} and {sum(bool(c['cluster_id']) for c in M.copies.values())} in the run. Run totals: this file and tables/copies.tsv (one row per copy).",
                 f"'Counted once' is the definition of the cluster table of the catalogue labels (lane L24 / gfcarch: one physical-locus representative per set of label clusters that the source table declares the same locus): {sum(c['counted_once'] == 'yes' and c['haplotype'] == 'Gar' for c in catc.values())} Gar / {sum(c['counted_once'] == 'yes' and c['haplotype'] == 'Mac' for c in catc.values())} Mac clusters, {sum(c['counted_once'] != 'yes' for c in catc.values())} second labels. It counts CLUSTERS once, not copies: {two} copies sit in counted-once clusters of two labels.",
                 f"Other rules give other numbers {{definition}}: clusters with the same member-gene set as another label cluster: {same} (instead of {sum(c['counted_once'] != 'yes' for c in catc.values())} second labels); loci after merging every overlapping label-cluster span: {loci['Gar']} Gar / {loci['Mac']} Mac (instead of {sum(c['counted_once'] == 'yes' and c['haplotype'] == 'Gar' for c in catc.values())} / {sum(c['counted_once'] == 'yes' and c['haplotype'] == 'Mac' for c in catc.values())}).",
                 f"Primary cluster of a copy: unit cluster, else a counted-once label cluster, else the second-label cluster that is the only one listing it ({sum(1 for c in M.copies.values() if c['cluster_id'] and M.clusters[c['cluster_id']]['counted_once'] != 'yes')} copies; copies.tsv column primary_cluster_counted_once)."]
        L += notes; E.count_notes = notes[3:]
    for s in getattr(E, "extra_summary", []):
        L.append(s)
    L += ["", "Per family (catalogue labels and units): tables/families.tsv", "", "CHECKS", "------"] + [f"{r['result']}\t{r['check']}\t{r['observed']}" for r in checks]
    U.write_text(os.path.join(E.out, "summary_statistics.txt"), "\n".join(L) + "\n")
    R = [f"HOGweave output · run {M.run_id} ({M.kind})", "=" * 60, "",
         ("THIS IS A CHECK RUN, NOT OF RECORD. Nothing here is a result of record.\n" if M.kind != "run of record" else "") +
         "Open first:", "  summary_statistics.txt        counts per layer, for the run and per family unit, and the CHECKS",
         "  tables/clusters.tsv           one row per cluster (ids, position, copies, groups, partner, organisation, figures)",
         "  tables/copies.tsv             one row per copy (every copy of the run, counted or not, with its state in words)",
         "  tables/group_presence_absence.tsv   the Roary-style table: tree groups / orthogroups x clusters, copy ids in the cells",
         "  tables/families.tsv           one row per family: what exists for it",
         "  tables/hogweave_features.all.gff3 + hogweave_clusters.bed   load into a genome browser (IGV / JBrowse)", "",
         "Layout (run / family / component / cluster):",
         "  run_info.json, MANIFEST.tsv, CHECKS.tsv, summary_statistics.txt",
         "  tables/        whole-run tables, tab-separated, one row = one thing, each with a .README.txt (columns defined)",
         "  sequences/     all_copies.protein.faa, all_copies.cds.fna, clusters.regions.fna",
         "  annotation_release/   the gene-cluster annotation layer as a self-standing folder (run of record only): GFF3 / BED / TSV, data dictionary, manifest; README_annotation_release.md",
         "  annotation/    <haplotype>.hogweave.gff3 = the annotation of record with HOGweave attributes on member genes",
         "  figures/       whole-run figures (organisation overview)",
         "  docs/          definitions",
         "  families/<family>/   family_card.md, cluster_cards_<family>.pdf, trees/, matrices/, network/, groups/ (family units), all_members.*",
         "      components/<component>/   component_card.tsv + .md, locus_map_<page>.png / .pdf + _VALUES_SHOWN.tsv",
         "          clusters/<cluster>/   cluster_card.png, cluster_card.tsv, copies.tsv, tree_tips.tsv, tree_excerpt.nwk, organisation.tsv,",
         "                                members.protein.faa, members.cds.fna, members.genomic_loci.fna, members.NO_SEQUENCE.tsv, cluster_region.fna,",
         "                                cluster.gff3, members.bed, cluster.bed, cluster_annotation.tsv",
         "  check_runs_not_of_record/<run>/   the same layout for runs that are not of record (never mixed into the tables above)",
         "  orthogroup_clusters_all/   'OrthoFinder in, clusters out': clusters of every orthogroup by the distance rule (check-run level)", "",
         "Words: tree group = group at the ancestor of the two haplotypes read from a reconciled gene tree; residual group = a group that may hold more than one ancestral gene;",
         "haplotypes = the C. gariepinus (Gar) and C. macrocephalus (Mac) haplotypes of the F1 assembly; column counterpart_class has three values: counterpart_cluster / counterpart_region_placed_no_cluster_of_the_family / counterpart_not_placed (counts below); none of them says that a cluster is missing.",
         "A component = a matched set of clusters across the two haplotypes (what one locus-map page shows). The network of clusters is a table (tables/cluster_edges.tsv), not a folder level.",
         "Two cluster sets are kept apart (column cluster_set): the clusters of the catalogue labels (the 500-kb rule on annotated member genes; counted once per physical locus) and the clusters of a family unit with tree groups (same rule on the unit's counted copies, recovered copies included).",
         "Rule of the output: OUTPUTS FOLLOW INPUTS. Every output that could not be made is a row of tables/outputs_not_produced.tsv with the missing input.",
         "Coordinates: 1-based closed in tables and GFF3; 0-based half-open in BED. All figures: DRAFT, not placed.", ""]
    cc_ = defaultdict(int)
    for c in cl:
        cc_[(c["counterpart_class"], bool(c["partner_clusters"]))] += 1
    rem = sum(str(r["state"]).startswith("not a component") for r in E.component_rows)
    R += [f"tables/components.tsv: {len(E.component_rows)} rows = {len(E.component_rows) - rem} components + {rem} remainder rows (state 'not a component: remainder row ...', one per family unit: its counted copies outside every cluster).", ""]
    R += [f"Counterpart state of the {len(cl)} clusters: counterpart_cluster {cc_[('counterpart_cluster', True)] + cc_[('counterpart_cluster', False)]} (same component {cc_[('counterpart_cluster', True)]}; shown in the placed region of the locus map, no pair in the cluster pair table, components not joined {cc_[('counterpart_cluster', False)]}); "
          f"counterpart_region_placed_no_cluster_of_the_family {cc_[('counterpart_region_placed_no_cluster_of_the_family', False)]}; counterpart_not_placed {cc_[('counterpart_not_placed', False)]}.", ""]
    from .orgsd import SD_DEF
    R += ["SD columns (provisional, SD pairs not frozen): " + SD_DEF + ".", ""]
    R += ["Counts are not all additive:"] + ["  " + x for x in getattr(E, "count_notes", [])] + [""]
    R += ["Genome browser: tables/hogweave_features.*.gff3 are coordinate-sorted (bgzip -k <file> ; tabix -p gff <file>.gz). annotation/<haplotype>.hogweave.gff3 keeps the gene-grouped order of the annotation release; annotation/<haplotype>.hogweave.sorted.gff3 is its coordinate-sorted copy for bgzip + tabix.",
          "Sequences: copies inside a masked interval of the assembly have no sequence record (reason in NO_SEQUENCE.tsv). Optional layers read from other output sets: organisation (gfcarch, lanes L21 and L104) and segmental duplications (SD output set of lane L95; provisional, SD pairs not frozen).", ""]
    for s in getattr(E, "readme_notes", []):
        R.append(s)
    U.write_text(os.path.join(E.out, "README_FIRST.txt"), "\n".join(R) + "\n")


def manifest(E):
    M = E.M; rows = []; total = 0
    srcmd5 = {}
    skip_hash_over = 400 * 2 ** 20
    for d, _, fs in os.walk(E.out):
        if os.path.join(E.out, "check_runs_not_of_record") in d:
            continue
        for f in sorted(fs):
            if (f == "MANIFEST.tsv" and os.path.abspath(d) == os.path.abspath(E.out)) or f.endswith(".part"):          # only the root manifest is left out of itself
                continue
            p = os.path.join(d, f); rel = E.rel(p); parts = rel.split("/")
            ut, uid = "run", M.run_id
            if parts[0] == "families" and len(parts) > 2:
                ut, uid = "family", parts[1].split("_")[0]
                if "components" in parts and len(parts) > parts.index("components") + 1:
                    ut, uid = "component", parts[parts.index("components") + 1]
                if "clusters" in parts and len(parts) > parts.index("clusters") + 2:
                    ut, uid = "cluster", parts[parts.index("clusters") + 1]
            src = E.manifest_src.get(rel, "")
            sm = ""
            if src and os.path.exists(src):
                sm = srcmd5.get(src) or U.md5_cached(src); srcmd5[src] = sm
            sz = os.path.getsize(p); total += sz
            rows.append(dict(path=rel, bytes=sz, sha256=U.filehash(p, "sha256") if sz <= skip_hash_over else "not hashed here: file over 400 MB (hash it with certutil -hashfile)", unit_type=ut, unit_id=uid, source_file=src or "written by the exporter", source_md5=sm or "not applicable"))
    U.write_tsv(os.path.join(E.out, "MANIFEST.tsv"), rows, ["path", "bytes", "sha256", "unit_type", "unit_id", "source_file", "source_md5"], _hdr(E, f"every file of the output: {len(rows)} files, {total / 2 ** 20:.1f} MB (orthogroup_clusters_all/ included; every run under check_runs_not_of_record/ carries its own MANIFEST.tsv)"))
    E.log(f"MANIFEST: {len(rows)} files, {total / 2 ** 20:.1f} MB")
