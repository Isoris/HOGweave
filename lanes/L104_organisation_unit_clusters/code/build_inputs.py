"""Lane L104 step 1: the gfcarch input for the 81 unit clusters, from the HOGweave export tables (read-only).

    python -B build_inputs.py        (no argument: every path comes from l104_paths.py)

Writes RESULTS\\inputs_derived\\:
  unit_clusters_for_gfcarch_L104_2026-12-02.tsv     one row per unit cluster, members in coordinate order (';' between ids)
  unit_cluster_members_L104_2026-12-02.tsv          one row per member: copy id, id used in gfcarch, how it entered, strand, groups
  candidate_loci_without_gene_model.<hap>.gff3      gene records for the members that have no record in the two GFF3 of the run
  pairs_unit_clusters_from_components_L104.tsv      Gar unit cluster x Mac unit cluster of one component (component table)
  sd_copies_L95_0based_L104.tsv                     SD copies of lane L95 turned to 0-based half-open for the overlay of pipeline.external
and code\\config\\run_L104_unit_clusters.json (the record config with the input blocks replaced; no setting changed).

RULE for copies WITHOUT a gene model: they enter the path as members with their locus interval and strand (a gene record is
written for them); they have no protein, so gfcarch gives each its own flagged class ('no_protein:own_class', label u..):
shown as 'no sequence class'; they count in every spacing / orientation / interruption feature. No member is dropped."""
import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l104_paths as L                      # noqa: E402
from gfcarch import inputs as I             # noqa: E402


def main():
    os.makedirs(L.DER, exist_ok=True)
    cl = [r for r in L.read_tsv(os.path.join(L.EXP_T, "clusters.tsv")) if r["cluster_set"].startswith("clusters of the family unit") and r["family_id"] in L.UNITS]
    cp = L.read_tsv(os.path.join(L.EXP_T, "copies.tsv"))
    comp = [r for r in L.read_tsv(os.path.join(L.EXP_T, "components.tsv")) if r["family_id"] in L.UNITS]
    ids = {r["cluster_id"] for r in cl}
    print("unit clusters:", len(cl), collections.Counter(r["family_id"] for r in cl))
    assert len(cl) == 81 and all(r["organisation"].startswith("not_computed") for r in cl)
    with open(L.L21_CFG, encoding="utf-8") as fh:
        rec = json.load(fh)
    mem = collections.defaultdict(list)
    for r in cp:
        listed = [x for x in r["all_cluster_ids"].split("; ") if x in ids]
        if r["cluster_id"] in ids and r["cluster_id"] not in listed:
            listed.append(r["cluster_id"])
        for c in listed:
            mem[c].append(r)
    # ---- gene records of the organisation run (the two GFF3 per haplotype of the record config)
    gidx, by_iv = {}, {}
    for hap, g in rec["genes"].items():
        df = I.read_genes(list(g["gff"]) + list(g["pseudogene_gff"]))
        gidx[hap] = {r["gene_id"]: (r["chrom"], r["start0"] + 1, r["end"], r["strand"], r["biotype"], r["description"], r["annotation_source"], r["extra_copy"]) for r in df.to_dict("records")}
        by_iv[hap] = collections.defaultdict(list)
        for gid, v in gidx[hap].items():
            by_iv[hap][v[:3]].append(gid)
        print(hap, "gene records in the GFF3 of the run:", len(gidx[hap]))
        del df
    rows, mrows, gff = [], [], collections.defaultdict(dict)
    how_n = collections.Counter()
    labels_of_unit = collections.defaultdict(set)
    for c in cl:
        cid, hap = c["cluster_id"], c["haplotype"]
        ms = sorted(mem[cid], key=lambda r: (int(r["start"]), int(r["end"]), r["copy_id"]))
        assert len(ms) == int(c["n_copies"]), (cid, len(ms), c["n_copies"])
        used = []
        for k, r in enumerate(ms, 1):
            s, e = int(r["start"]), int(r["end"])
            g = r["gene_id"]
            note = ""
            if r["has_gene_model"] == "yes" and g in gidx[hap] and gidx[hap][g][0] == r["chromosome"]:
                gid, how = g, "gene record of the annotation of record"
                v = gidx[hap][g]
                if (v[1], v[2]) != (s, e):
                    note = f"interval of the gene record {v[1]}-{v[2]} differs from copies.tsv {s}-{e}: run 2 uses the copies.tsv interval (run 1 used the gene record)"
                if v[3] != r["strand"]:
                    note += ("; " if note else "") + f"strand of the gene record {v[3]} differs from copies.tsv {r['strand']}"
            else:
                hit = [x for x in by_iv[hap].get((r["chromosome"], s, e), []) if x not in used]
                if hit:
                    gid, how = hit[0], "gene record with the identical interval (" + gidx[hap][hit[0]][4] + " record of the annotation; copies.tsv names no gene model)"
                    if gidx[hap][gid][3] != r["strand"]:
                        note = f"strand of the gene record {gidx[hap][gid][3]} differs from copies.tsv {r['strand']}"
                else:
                    gid = r["copy_id"]
                    how = "locus interval only: record written for gfcarch (no gene model: %s)" % r["annotated"] if r["has_gene_model"] != "yes" else \
                          "locus interval only: record written for gfcarch (gene id of copies.tsv not in the two GFF3 of the organisation run)"
            assert ";" not in gid and "|" not in gid and gid not in used, gid
            used.append(gid)
            # RUN 2 (coordinator decision, 2 Dec): EVERY member enters gfcarch by its copies.tsv interval and, where copies.tsv records
            # + or -, by its copies.tsv strand; where copies.tsv has '.', the strand of the annotation record is kept and marked.
            v = gidx[hap].get(gid)
            if r["strand"] in "+-" and r["strand"]:
                st_used, st_src = r["strand"], "copies.tsv"
            elif v and v[3] in ("+", "-"):
                st_used, st_src = v[3], "strand from the annotation record (copies.tsv records none)"
            else:
                st_used, st_src = ".", "strand not recorded"
            if v:
                rec_ = (r["chromosome"], s, e, st_used, gid, v[4], str(v[5]).replace(";", "%3B"), str(v[6]).replace(";", ","), str(v[7]).replace(";", ","))
            else:
                rec_ = (r["chromosome"], s, e, st_used, gid, "candidate_locus_no_gene_model", (r["annotated"] + " | " + r["discovery_route"]).replace(";", ",").replace("=", ":"), "", "")
            old = gff[hap].setdefault(gid, rec_)
            assert old[:4] == rec_[:4], (gid, old, rec_)
            note += ("; " if note else "") + ("" if st_src == "copies.tsv" else st_src)
            strand_used, strand_source = st_used, st_src
            how_n[how.split(" (")[0].split(":")[0]] += 1
            for lab in r["family_labels"].split("; "):
                if lab.startswith("GFC"):
                    labels_of_unit[c["family_id"]].add(lab)
            mrows.append(dict(cluster_id=cid, source_cluster_id=c["source_cluster_id"], family_id=c["family_id"], haplotype=hap, chromosome=r["chromosome"], member_order=k, copy_id=r["copy_id"],
                              gfcarch_gene_id=gid, how_entered=how, note=note.strip("; "), start=s, end=e, strand=r["strand"], strand_used=strand_used, strand_source=strand_source, gene_id=g, has_gene_model=r["has_gene_model"], annotated=r["annotated"],
                              family_labels=r["family_labels"], orthogroup=r["orthogroup"], tree_group=r["tree_group"], group_kind=r["group_kind"], counted=r["counted"],
                              assignment_state=r["assignment_state"], discovery_route=r["discovery_route"], position_class=r["position_class"]))
        rows.append(dict(cluster_id=cid, source_cluster_id=c["source_cluster_id"], family_id=c["family_id"], family_name=c["family_name"], hap=hap, chrom=c["chromosome"], start=c["start"], end=c["end"],
                         n_members=len(used), members=";".join(used), component_id=c["component_id"], partner_clusters=c["partner_clusters"], counterpart_state=c["counterpart_state"]))
    print("members:", len(mrows), dict(how_n))
    ct = os.path.join(L.DER, f"unit_clusters_for_gfcarch_L104_{L.DATE}.tsv")
    L.write_tsv(ct, rows, list(rows[0].keys()), L.HEAD + ["gfcarch cluster table: one row per unit cluster; members = ids used in gfcarch, in coordinate order; start / end as in clusters.tsv of the export (1-based closed)"])
    L.write_tsv(os.path.join(L.DER, f"unit_cluster_members_L104_{L.DATE}.tsv"), mrows, list(mrows[0].keys()),
                L.HEAD + ["one row per member of each unit cluster (copies.tsv of the export), with the id under which it enters gfcarch and how; no member is dropped"])
    gffs = {}
    for hap in rec["genes"]:
        p = os.path.join(L.DER, f"unit_members_by_copies_tsv_interval.{hap}.gff3")
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("##gff-version 3\n# lane L104 run 2: one gene record per member copy of the unit clusters, interval and strand from copies.tsv of the HOGweave export (strand of the annotation record where copies.tsv has '.');\n"
                     "# read AFTER the GFF3 of the annotation, so a member with a gene id replaces its annotation record (same id: transcripts and protein stay attached)\n")
            for ch, s, e, st, gid, bt, desc, src, xc in sorted(gff[hap].values()):
                fh.write(f"{ch}\tL104_copies_tsv\tgene\t{s}\t{e}\t.\t{st}\t.\tID=gene-{gid};gene_biotype={bt};description={desc}" + (f";source={src}" if src else "") + (f";extra_copy_number={xc}" if xc else "") + "\n")
        gffs[hap] = p
        print(hap, "member records written:", len(gff[hap]), "| without a record in the annotation:", sum(1 for x in gff[hap].values() if x[5] == "candidate_locus_no_gene_model"))
    # ---- pairs: Gar x Mac unit clusters of one component
    prow = []
    for r in comp:
        cs = [x.strip() for x in r["clusters"].split(",") if x.strip() in ids]
        ga = [x for x in cs if "-G" in x]
        ma = [x for x in cs if "-M" in x]
        for a in ga:
            for b in ma:
                prow.append(dict(pair_id=f"{r['component_id']}:{a}x{b}", cluster_a=a, cluster_b=b,
                                 klass="one Gar cluster : one Mac cluster" if (len(ga), len(ma)) == (1, 1) else f"component with {len(ga)} Gar : {len(ma)} Mac clusters (every Gar x Mac pair listed)",
                                 support=r["state"], component_id=r["component_id"]))
    pt = os.path.join(L.DER, "pairs_unit_clusters_from_components_L104.tsv")
    L.write_tsv(pt, prow, ["pair_id", "cluster_a", "cluster_b", "klass", "support", "component_id"],
                L.HEAD + ["Gar unit cluster against its Mac counterpart(s): clusters of one component of components.tsv of the export (HOGweave component table); a cluster of a one-haplotype component has no row (counterpart not placed)"])
    print("pairs:", len(prow), "clusters with a pair:", len({x for r in prow for x in (r["cluster_a"], r["cluster_b"])}))
    # ---- SD copies, 0-based half-open for pipeline.external
    sd = L.read_tsv(os.path.join(L.L95_T, "sd_copies.tsv"))
    sp = os.path.join(L.DER, "sd_copies_L95_0based_L104.tsv")
    L.write_tsv(sp, [dict(chrom=r["chromosome"], start=int(r["start"]) - 1, end=r["end"], copy_id=r["copy_id"]) for r in sd], ["chrom", "start", "end", "copy_id"],
                ["lane L104: SD copies of lane L95 (sd_copies.tsv, 1-based closed) rewritten 0-based half-open (start - 1) for the overlay step of gfcarch; provisional, SD pairs not frozen"])
    # ---- config: the record config with the input blocks replaced
    cfg = dict(rec)
    cfg["cluster_table"] = dict(path=ct.replace("\\", "/"), version_label="unit clusters of the HOGweave run of record RECORD_L14_T1_17taxa_gfc071_2026-12-01 (export of lane L93, 2026-12-02): TRIM 38, C-type lectin 43; members = the units' own counted copies, candidate copies without a gene model included",
                                rule_label="cluster rule: gap 500 kb, >= 3 members (hogweave view inclusive_gap500kb_min3)", layout="wide", coordinate_base=1, member_separator=";", min_members=3,
                                column_map=dict(cluster_id="cluster_id", family_id="family_id", family_name="family_name", hap="hap", chrom="chrom", start="start", end="end", members="members"))
    cfg["genes"] = {h: dict(g, pseudogene_gff=list(g["pseudogene_gff"]) + [gffs[h].replace("\\", "/")]) for h, g in rec["genes"].items()}
    cfg["correspondence_table"] = dict(path=pt.replace("\\", "/"), label="component table of the HOGweave run of record (components.tsv of the export): Gar x Mac unit clusters of one component",
                                       column_map=dict(pair_id="pair_id", cluster_a="cluster_a", cluster_b="cluster_b", **{"class": "klass"}, support="support"))
    cfg["external"] = dict(sd_intervals=dict(path=sp.replace("\\", "/"), chrom_col="chrom", start_col="start", end_col="end", id_col="copy_id",
                                             label="SD copies of the SD output set of lane L95 (2 Dec 2026): provisional, SD pairs not frozen"),
                           family_names={c["family_id"]: c["family_name"] for c in cl})
    cfg["cache_dir"] = os.path.join(L.CACHE, "run").replace("\\", "/")
    cfg["similarity_cache_dir"] = os.path.join(L.CACHE, "similarity_store").replace("\\", "/")
    os.makedirs(os.path.dirname(L.CONFIG), exist_ok=True)
    with open(L.CONFIG, "w", encoding="utf-8") as fh:
        json.dump(cfg, fh, indent=1)
    with open(os.path.join(L.DER, "family_unit_map.json"), "w", encoding="utf-8") as fh:
        # the two generic domain labels (GFC014 receptor-like, GFC016 zinc finger) are carried by some unit members but do not
        # name the unit: a gene that carries only such a label stays 'broad_label_only' {definition}
        json.dump({k: sorted(x for x in v if x not in ("GFC014", "GFC016")) for k, v in labels_of_unit.items()}, fh, indent=1)
    print("catalogue labels carried by the unit members:", {k: sorted(v) for k, v in labels_of_unit.items()})
    print("config:", L.CONFIG)


if __name__ == "__main__":
    main()
