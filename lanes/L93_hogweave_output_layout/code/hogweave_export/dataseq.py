"""The data behind every unit: annotation (GFF3, BED), sequences (protein, CDS, loci, regions), functional annotation,
tree excerpts and group FASTA. Each part follows its input; what cannot be made is listed in outputs_not_produced."""
import os, re, glob, json
from collections import defaultdict, OrderedDict
from . import util as U, VERSION

NOSEQ_COLS = ["copy_id", "gene_id", "haplotype", "chromosome", "start", "end", "sequence_kind", "reason"]


def _gid(s):
    return s[5:] if s.startswith("gene-") else s


def _hdr_copy(M, k, extra=""):
    p = M.copies[k]
    return f">{k} gene={p['gene_id']} | {p['haplotype']} | {p['chromosome']}:{p['start']}-{p['end']}({p['strand']}) | {p['orthogroup']} | tree_group={p['tree_group']} | counted={p['counted']} | state={p['assignment_state']}" + (" | " + extra if extra else "")


def annotation_and_sequences(E):
    M = E.M; g = M.P.get("genomes", {}); a = E.args
    flank = getattr(a, "flank", 10000)
    from . import layers
    L = layers.chrom_lengths(E); hapch = layers.hap_chroms(E)
    asm = g.get("assembly", "the assembly")
    tx2gene = {}
    prot = {}; cds = {}; ann = {}          # copy_id -> sequence / annotation dict
    noseq = defaultdict(list)             # copy_id -> [(kind, reason)]
    # ---- size projection of the cluster regions
    proj = sum(min(L.get(c["chromosome"], c["end"]), c["end"] + flank) - max(1, c["start"] - flank) + 1 for c in M.clusters.values()) * 1.02
    limit = getattr(a, "max_region_gb", 5.0) * 2 ** 30
    region_all = proj * 2 <= limit          # per-cluster file + the whole-run concatenation
    E.readme_notes = getattr(E, "readme_notes", [])
    E.readme_notes.append(f"Size note: cluster regions (flank {flank} bp each side, clipped at the chromosome ends) project to {proj / 2 ** 20:.0f} MB per copy of the set (per-cluster files + sequences/clusters.regions.fna = {2 * proj / 2 ** 20:.0f} MB); limit {limit / 2 ** 30:.1f} GB: "
                          + ("cluster_region.fna is written for every cluster." if region_all else "cluster_region.fna is written for the family units only; every other cluster folder holds cluster_region.COORDINATES.txt with a ready samtools faidx command line."))
    run_regions = os.path.join(E.out, "sequences", "clusters.regions.fna")
    os.makedirs(os.path.dirname(run_regions), exist_ok=True)
    reg_fh = open(run_regions + ".part", "w", encoding="utf-8", newline="\n")
    n_reg = 0
    gff_md5 = {}
    for h in ("Gar", "Mac"):
        if h not in g:
            continue
        gf = g[h].get("gff3", ""); fa_p = g[h].get("fasta", "")
        fa = U.Fasta(fa_p) if fa_p and os.path.exists(fa_p) else None
        hap_copies = {k: p for k, p in M.copies.items() if p["haplotype"] == h}
        bygene = {_gid(p["gene_id"]): k for k, p in hap_copies.items() if p["has_gene_model"] == "yes"}
        cl_h = [(cid, c) for cid, c in M.clusters.items() if c["haplotype"] == h]
        if not gf or not os.path.exists(gf):
            M.not_produced.append(dict(output=f"cluster.gff3, annotation/{h}.hogweave.gff3, members.protein.faa, members.cds.fna, copy_annotation (haplotype {h})", unit="whole run", missing_input=f"annotation GFF3 of haplotype {h}"))
            continue
        M.src(f"annotation of record, haplotype {h} (LiftOn gene models, GFF3)", gf)
        if fa:
            M.src(f"genome FASTA, haplotype {h}", fa_p)
        rel = {}          # transcript accession -> (release protein id, sequence)
        rp = g[h].get("release_proteins", "")
        if rp and os.path.exists(rp):
            M.src(f"release proteins, haplotype {h} (gene_records_v01)", rp)
            name = None
            for l in U.lines(rp):
                if l.startswith(">"):
                    mt = re.search(r"transcript=(\S+)", l); mp = re.search(r"protein_id=(\S+)", l)
                    name = mt.group(1) if mt else None
                    if name:
                        rel[name] = [mp.group(1) if mp and mp.group(1).lower() not in ("na", "none", "") else "no protein id in the release protein file for this transcript (transcript_id identifies the protein)", []]
                elif name:
                    rel[name][1].append(l.strip())
        win = defaultdict(list)
        for cid, c in cl_h:
            win[c["chromosome"]].append((max(1, c["start"] - flank), c["end"] + flank, cid))
        buf = defaultdict(list); seen_in = defaultdict(set)
        genes = {}          # gene -> dict(tx -> dict(cds=[(s,e,phase)], exons=n, attrs))
        tx2gene[h] = {}
        od = os.path.join(E.out, "annotation"); os.makedirs(od, exist_ok=True)
        outp = os.path.join(od, f"{h}.hogweave.gff3")
        cur_gene = None; cur_copy = None; cur_cl = (); cur_add = ""; parent_of = {}
        with open(gf, encoding="utf-8", errors="replace") as fh, open(outp + ".part", "w", encoding="utf-8", newline="\n") as out:
            for line in fh:
                if line.startswith("#"):
                    if line.startswith("##gff-version"):
                        out.write(line)
                        for ch in sorted(L, key=U.natkey):
                            if ch in hapch[h]:
                                out.write(f"##sequence-region {ch} 1 {L[ch]}\n")
                        out.write(f"# annotation of record ({os.path.basename(gf)}) with HOGweave attributes on the genes and transcripts that are copies of run {M.run_id}: hogweave_member, hogweave_copy_id, orthogroup, tree_group, hogweave_cluster; {VERSION}\n")
                    elif not line.startswith("##sequence-region"):
                        out.write(line)
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 9:
                    continue
                at = p[8]
                m = re.search(r"(?:^|;)Parent=([^;]+)", at); mi = re.search(r"(?:^|;)ID=([^;]+)", at)
                fid = mi.group(1) if mi else ""
                if not m:          # top-level feature
                    cur_gene = _gid(fid); cur_copy = bygene.get(cur_gene)
                    s, e = int(p[3]), int(p[4])
                    cur_cl = tuple(cid for (ws, we, cid) in win.get(p[0], ()) if s <= we and e >= ws)
                    if cur_copy:
                        c_ = M.copies[cur_copy]
                        cur_add = ";" + U.gff_fmt([("hogweave_member", "yes"), ("hogweave_copy_id", cur_copy), ("orthogroup", c_["orthogroup"]), ("tree_group", c_["tree_group"]), ("hogweave_cluster", c_["cluster_id"] or "not in a cluster")])
                        genes.setdefault(cur_gene, dict(tx=OrderedDict(), type=p[2], attrs=at))
                    else:
                        cur_add = ""
                    line_out = line.rstrip("\n") + cur_add + "\n" if cur_add else line
                else:
                    par = m.group(1)
                    if p[2] in ("mRNA", "transcript") or par.startswith("gene-"):
                        tx2gene[h][fid] = cur_gene
                        if cur_copy and p[2] in ("mRNA", "transcript", "V_gene_segment", "C_gene_segment"):
                            genes[cur_gene]["tx"][fid] = dict(cds=[], exons=0, attrs=at, strand=p[6], chrom=p[0])
                        line_out = line.rstrip("\n") + cur_add + "\n" if cur_add else line
                    else:
                        if cur_copy and par in genes[cur_gene]["tx"]:
                            t = genes[cur_gene]["tx"][par]
                            if p[2] == "CDS":
                                t["cds"].append((int(p[3]), int(p[4]), p[7]))
                            elif p[2] == "exon":
                                t["exons"] += 1
                        line_out = line
                out.write(line_out)
                for cid in cur_cl:
                    if cur_copy:
                        mem = cur_copy in M.members.get(cid, ())
                        add = ";" + U.gff_fmt([("hogweave_member", "yes" if mem else "no (copy of the run, not a member of this cluster)"), ("hogweave_copy_id", cur_copy)] + ([("orthogroup", M.copies[cur_copy]["orthogroup"]), ("tree_group", M.copies[cur_copy]["tree_group"])] if (not m or p[2] in ("mRNA", "transcript")) else []))
                    else:
                        add = ";hogweave_member=no"
                    buf[cid].append(("\t".join(p[:8]) + "\t" + at + add) if (not m or p[2] in ("mRNA", "transcript")) else line.rstrip("\n"))
        U.replace(outp + ".part", outp)
        E.manifest_src[E.rel(outp)] = gf
        sort_gff(outp, outp[:-5] + ".sorted.gff3", L)
        E.manifest_src[E.rel(outp[:-5] + ".sorted.gff3")] = gf
        # ---- sequences of the member genes
        for gene, G in genes.items():
            k = bygene[gene]; c_ = M.copies[k]
            best = None
            for tid, t in G["tx"].items():
                ln = sum(e - s + 1 for s, e, _ in t["cds"])
                if best is None or ln > best[0]:
                    best = (ln, tid, t)
            a_ = U.gff_attrs(G["attrs"])
            A = dict(copy_id=k, gene_id=c_["gene_id"], haplotype=h, product=None, gene_biotype=a_.get("gene_biotype", "") or "not in the GFF3", gene_description=a_.get("description", "") or "none", dbxref=a_.get("Dbxref", "") or "none",
                     gene_model_source=a_.get("source", "") or "not in the GFF3", n_transcripts=len(G["tx"]), feature_type=G["type"])
            if best and best[0] > 0:
                ln, tid, t = best; ta = U.gff_attrs(t["attrs"])
                A.update(transcript_id=tid, product=ta.get("product", ""), n_exons=t["exons"], cds_length_bp=ln, protein_identity_to_reference=ta.get("protein_identity", "") or "not recorded", dna_identity_to_reference=ta.get("dna_identity", "") or "not recorded",
                         model_label=ta.get("mutation", "") or "not recorded", liftover_status=ta.get("status", "") or "not recorded", partial=U.yn(ta.get("partial", "")) or "no")
                acc = tid[4:] if tid.startswith("rna-") else tid
                A["release_protein_id"] = rel[acc][0] if acc in rel else ("no release protein for this transcript" if rel else "release protein file not given")
                if c_["mask_state"] != "no":
                    noseq[k].append(("protein and CDS", f"inside a masked interval of {asm} (the interval is a run of N in the assembly of record: no sequence is written)"))
                    A["identical_to_release_protein"] = "not compared: no sequence written (copy inside a masked interval)"
                elif fa:
                    iv = sorted(t["cds"])
                    seq = "".join(fa.fetch(t["chrom"], s, e) for s, e, _ in iv)
                    if t["strand"] == "-":
                        seq = U.revcomp(seq); ph = iv[-1][2]
                    else:
                        ph = iv[0][2]
                    ph = int(ph) if ph in ("1", "2") else 0
                    aa = U.translate(seq[ph:])
                    stops = aa[:-1].count("*")
                    cds[k] = (tid, seq); prot[k] = (tid, aa.rstrip("*"))
                    A.update(protein_length_aa=len(aa.rstrip("*")), internal_stop_codons=stops, cds_length_multiple_of_3="yes" if (len(seq) - ph) % 3 == 0 else "no")
                    if acc in rel:
                        A["identical_to_release_protein"] = "yes" if "".join(rel[acc][1]).rstrip("*").upper() == aa.rstrip("*").upper() else "no"
                    else:
                        A["identical_to_release_protein"] = "not compared: no release protein for this transcript" if rel else "not compared: release protein file not given"
                else:
                    noseq[k].append(("protein and CDS", "genome FASTA not given: the CDS cannot be cut from the genome"))
            else:
                A.update(transcript_id="none: no transcript with CDS", product=a_.get("description", ""), n_exons=max([t["exons"] for t in G["tx"].values()] or [0]))
                noseq[k].append(("protein and CDS", f"no CDS feature for this gene in the annotation of record (feature type {G['type']}, biotype {a_.get('gene_biotype', 'not given')})"))
            ann[k] = A
        for k, p in hap_copies.items():
            if p["has_gene_model"] == "yes" and k not in ann:
                noseq[k].append(("protein and CDS", "gene id not found in the annotation GFF3 of record"))
                ann[k] = dict(copy_id=k, gene_id=p["gene_id"], haplotype=h, product="not found in the annotation GFF3 of record")
            if p["has_gene_model"] != "yes":
                noseq[k].append(("protein and CDS", f"copy without a gene model in the annotation of record ({p['copy_class']}; found by: {p['discovery_route']}): its locus sequence is in members.genomic_loci.fna"))
                ann[k] = dict(copy_id=k, gene_id=p["gene_id"], haplotype=h, product=p["description"] if p["description"] not in ("none", "see copy_annotation.tsv") else "no product: copy without a gene model", feature_type="locus without a gene model")
        # functional annotation table
        fn = g[h].get("functional", "")
        if fn and os.path.exists(fn):
            M.src(f"functional annotation (InterProScan gene level), haplotype {h}", fn)
            for r in U.read_tsv(fn):
                k = bygene.get(r.get("gene", ""))
                if k and k in ann:
                    for col, v in r.items():
                        if col not in ("species", "gene", "chrom", "start", "end", "strand"):
                            ann[k]["ipr__" + col] = v or "none"
        # ---- per-cluster files
        for cid, c in cl_h:
            if not E.want(c["family_id"]):
                continue
            cd = E.cl_dir(cid); os.makedirs(cd, exist_ok=True); ids = M.members.get(cid, [])
            lines = buf.get(cid, [])
            with open(os.path.join(cd, "cluster.gff3"), "w", encoding="utf-8", newline="\n") as fh:
                fh.write(f"##gff-version 3.2.1\n##sequence-region {c['chromosome']} 1 {L.get(c['chromosome'], c['end'] + flank)}\n")
                fh.write(f"# cluster {cid} ({c['family_name']}): every feature of the annotation of record whose gene overlaps {c['chromosome']}:{max(1, c['start'] - flank)}-{c['end'] + flank} (cluster interval + {flank} bp flank); source {os.path.basename(gf)}; attribute hogweave_member on genes and transcripts\n")
                fh.write("\n".join(lines) + ("\n" if lines else ""))
            E.manifest_src[E.rel(os.path.join(cd, "cluster.gff3"))] = gf
            with open(os.path.join(cd, "members.bed"), "w", encoding="utf-8", newline="\n") as fh:
                fh.write("#chrom\tstart0\tend\tcopy_id\tscore\tstrand\torthogroup\ttree_group\tgroup_kind\tcounted\tstate\n")
                for k in ids:
                    p = M.copies[k]; ms0, me0 = M.mc(cid, k); ms0, me0 = max(ms0, c["start"]), min(me0, c["end"])          # the interval of the member in the source of this cluster call, inside the cluster (cluster_members.tsv)
                    fh.write("\t".join(map(U.clean, [p["chromosome"], ms0 - 1, me0, k, 0, p["strand"] if p["strand"] in "+-" else ".", p["orthogroup"], p["tree_group"], p["group_kind"], p["counted"], p["assignment_state"]])) + "\n")
            ws, we = max(1, c["start"] - flank), min(L.get(c["chromosome"], c["end"] + flank), c["end"] + flank)
            with open(os.path.join(cd, "cluster.bed"), "w", encoding="utf-8", newline="\n") as fh:
                fh.write("#chrom\tstart0\tend\tname\n")
                fh.write(f"{c['chromosome']}\t{c['start'] - 1}\t{c['end']}\t{cid}\n{c['chromosome']}\t{ws - 1}\t{we}\t{cid}_with_flank_{flank}bp\n")
            np_, nc_, ng_ = [], [], []
            for k in ids:
                if k in prot:
                    np_.append(_hdr_copy(M, k, "transcript=" + prot[k][0]) + "\n" + U.fasta_wrap(prot[k][1])); nc_.append(_hdr_copy(M, k, "transcript=" + cds[k][0]) + "\n" + U.fasta_wrap(cds[k][1]))
                elif M.copies[k]["has_gene_model"] != "yes" and fa and M.copies[k]["mask_state"] != "no":
                    if not any("masked interval" in w for _, w in noseq.get(k, [])):
                        noseq[k].append(("genomic locus", f"inside a masked interval of {asm} (the interval is a run of N in the assembly of record: no sequence is written)"))
                elif M.copies[k]["has_gene_model"] != "yes" and fa:
                    p = M.copies[k]; s = fa.fetch(p["chromosome"], p["start"], p["end"])
                    if p["strand"] == "-":
                        s = U.revcomp(s)
                    ng_.append(_hdr_copy(M, k, f"genomic locus of a copy without a gene model ({p['copy_class']}); strand as recorded") + "\n" + U.fasta_wrap(s))
            for name, recs in (("members.protein.faa", np_), ("members.cds.fna", nc_), ("members.genomic_loci.fna", ng_)):
                if recs or name != "members.genomic_loci.fna":
                    U.write_text(os.path.join(cd, name), "\n".join(recs) + ("\n" if recs else ""))
                elif os.path.exists(os.path.join(cd, name)):
                    os.remove(os.path.join(cd, name))          # an empty file of an earlier export: the absence is a row of outputs_not_produced
            U.write_tsv(os.path.join(cd, "members.NO_SEQUENCE.tsv"), [dict(M.copies[k], sequence_kind=kind, reason=why) for k in ids for kind, why in noseq.get(k, [])], NOSEQ_COLS,
                        E.header + ["members of the cluster without a protein / CDS record, with the reason (a copy without a gene model has its locus in members.genomic_loci.fna when the genome FASTA is given)"])
            E.cl[cid]["_n_prot"] = len(np_); E.cl[cid]["_n_loci"] = len(ng_)
            acols = _ann_cols(ann)
            U.write_tsv(os.path.join(cd, "cluster_annotation.tsv"), [_ann_row(ann.get(k, dict(copy_id=k)), acols) for k in ids], acols, E.header + [f"functional annotation of the copies of cluster {cid} (subset of tables/copy_annotation.tsv)"])
            if getattr(E, "org_gene_path", None) is not None:
                rows = E.org_gene_path.get(cid, [])
                U.write_tsv(os.path.join(cd, "organisation.tsv"), rows, E.org_gcols, E.header + [f"organisation path of cluster {cid} (subset of tables/organisation_gene_path.tsv)"] + ([] if rows else ["NO ROW: " + E.cl[cid]["organisation"]]))
            hdr = f">{cid} {c['chromosome']}:{ws}-{we} cluster={c['chromosome']}:{c['start']}-{c['end']} flank={flank}bp haplotype={h} family={c['family_id']} assembly={g.get('assembly', '')}".replace("  ", " ")
            if fa and (region_all or c["family_id"] in M.unit_tables):
                s = fa.fetch(c["chromosome"], ws, we)
                rec = hdr + "\n" + U.fasta_wrap(s, 80) + "\n"
                U.write_text(os.path.join(cd, "cluster_region.fna"), rec); reg_fh.write(rec); n_reg += 1
            else:
                U.write_text(os.path.join(cd, "cluster_region.COORDINATES.txt"), f"{cid}\t{c['chromosome']}:{ws}-{we}\n# region not exported ({'genome FASTA not given' if not fa else 'projected size above the limit'}); command:\nsamtools faidx {os.path.basename(fa_p) if fa_p else '<genome.fa>'} {c['chromosome']}:{ws}-{we} > {cid}.cluster_region.fna\n")
                M.not_produced.append(dict(output=E.rel(cd) + "/cluster_region.fna", unit=cid, missing_input="genome FASTA" if not fa else "size limit of the region export (--max-region-gb); coordinates and a samtools faidx command are written instead"))
        if fa:
            fa.close()
        del buf, genes
    reg_fh.close(); U.replace(run_regions + ".part", run_regions)
    # ---- whole-run and per-family sequence files, copy_annotation
    sd = os.path.join(E.out, "sequences")
    keys = list(M.copies)
    U.write_text(os.path.join(sd, "all_copies.protein.faa"), "".join(_hdr_copy(M, k, "transcript=" + prot[k][0]) + "\n" + U.fasta_wrap(prot[k][1]) + "\n" for k in keys if k in prot))
    U.write_text(os.path.join(sd, "all_copies.cds.fna"), "".join(_hdr_copy(M, k, "transcript=" + cds[k][0]) + "\n" + U.fasta_wrap(cds[k][1]) + "\n" for k in keys if k in cds))
    U.write_tsv(os.path.join(sd, "all_copies.NO_SEQUENCE.tsv"), [dict(M.copies[k], sequence_kind=kind, reason=why) for k in keys for kind, why in noseq.get(k, [])], NOSEQ_COLS, E.header + ["every copy of the run without a protein / CDS record, with the reason"])
    U.write_text(os.path.join(sd, "README.txt"), "Sequences of run %s.\nall_copies.protein.faa / .cds.fna: one record per copy with a gene model that has CDS features; the CDS is cut from the genome of record by the GFF3 of record (transcript with the longest CDS), the protein is its translation by the exporter (standard code, phase of the first CDS applied, terminal stop removed). They are NOT the protein files of the annotation release; internal stops are counted in tables/copy_annotation.tsv.\nclusters.regions.fna: %d cluster regions (cluster interval + flank).\nHeader: >copy_id gene=... | haplotype | chrom:start-end(strand) | orthogroup | tree_group=... | counted=... | state=...\nUnpublished assemblies: local output, not for the repository.\n" % (M.run_id, n_reg))
    fam_members = defaultdict(list)
    for k, p in M.copies.items():
        for f in set(([p["family_unit"]] if p["family_unit"] in M.families else []) + p["family_labels"]):
            fam_members[f].append(k)
    for f, ks in fam_members.items():
        if E.want(f):
            fd = E.fam_dir(f); os.makedirs(fd, exist_ok=True)
            U.write_text(os.path.join(fd, "all_members.protein.faa"), "".join(_hdr_copy(M, k, "transcript=" + prot[k][0]) + "\n" + U.fasta_wrap(prot[k][1]) + "\n" for k in ks if k in prot))
            U.write_text(os.path.join(fd, "all_members.cds.fna"), "".join(_hdr_copy(M, k, "transcript=" + cds[k][0]) + "\n" + U.fasta_wrap(cds[k][1]) + "\n" for k in ks if k in cds))
    acols = _ann_cols(ann)
    U.write_tsv(os.path.join(E.out, "tables", "copy_annotation.tsv"), [_ann_row(ann.get(k, dict(copy_id=k, gene_id=M.copies[k]["gene_id"], haplotype=M.copies[k]["haplotype"])), acols) for k in keys], acols,
                E.header + ["one row per copy: product, ids, gene-model labels of the annotation of record (LiftOn), lengths, exon number; columns ipr__* = gene-level InterProScan table of the project (domains, GO where that table has them)",
                            "a value that does not exist is written in words (e.g. 'no gene model'), never left empty"])
    E.prot, E.cds, E.noseq, E.ann = prot, cds, noseq, ann
    E.tx2gene = tx2gene
    from . import layers as LY
    LY.orthofinder_tables_finish(E, tx2gene)
    E.log(f"data layer: {len(prot)} proteins / CDS, {sum(1 for k in M.copies if M.copies[k]['has_gene_model'] != 'yes')} copies without a gene model, {n_reg} cluster regions")


def sort_gff(src, dst, L):
    """coordinate-sorted copy (sequence in natural order, then start; ties keep the file order, so a gene line stays before its children that start with it). bgzip-ready:
    bgzip -k <file>.sorted.gff3 ; tabix -p gff <file>.sorted.gff3.gz"""
    head = []; by = defaultdict(list)
    with open(src, encoding="utf-8", errors="replace") as fh:
        for n, l in enumerate(fh):
            if l.startswith("#"):
                if l.startswith("##"):
                    head.append(l)
                continue
            p = l.split("\t", 5)
            if len(p) >= 5:
                by[p[0]].append((int(p[3]), n, l))
    with open(dst + ".part", "w", encoding="utf-8", newline="\n") as out:
        out.writelines(head)
        out.write("# coordinate-sorted copy of " + os.path.basename(src) + " (by sequence, then start); index: bgzip -k <this file> ; tabix -p gff <this file>.gz\n")
        for ch in sorted(by, key=U.natkey):
            by[ch].sort()
            out.writelines(x[2] for x in by[ch])
            by[ch] = None
    U.replace(dst + ".part", dst)


def _ann_cols(ann):
    base = ["copy_id", "gene_id", "haplotype", "feature_type", "product", "gene_description", "gene_biotype", "dbxref", "gene_model_source", "transcript_id", "release_protein_id", "identical_to_release_protein", "n_transcripts", "n_exons", "cds_length_bp", "protein_length_aa",
            "internal_stop_codons", "cds_length_multiple_of_3", "protein_identity_to_reference", "dna_identity_to_reference", "model_label", "liftover_status", "partial"]
    ipr = []
    for a in ann.values():
        for k in a:
            if k.startswith("ipr__") and k not in ipr:
                ipr.append(k)
    return base + ipr


def _ann_row(a, cols):
    nomodel = a.get("feature_type") == "locus without a gene model"
    return {c: (a.get(c) if a.get(c) not in (None, "") else ("not applicable: no gene model" if nomodel else ("no row in the functional annotation table" if c.startswith("ipr__") else "not available"))) for c in cols}


# ====================================================================== trees: excerpts per cluster, FASTA per group
def parse_newick(s):
    """minimal parser: returns root node dict(children, name, length, label); leaf names may hold any character but ( ) , : ;"""
    s = s.strip().rstrip(";"); i = 0; n = len(s)

    def node():
        nonlocal i
        nd = dict(children=[], name="", length="", parent=None)
        if s[i] == "(":
            i += 1
            while True:
                ch = node(); ch["parent"] = nd; nd["children"].append(ch)
                if s[i] == ",":
                    i += 1; continue
                if s[i] == ")":
                    i += 1; break
        j = i
        while i < n and s[i] not in ",():;":
            i += 1
        nd["name"] = s[j:i]
        if i < n and s[i] == ":":
            i += 1; j = i
            while i < n and s[i] not in ",()":
                i += 1
            nd["length"] = s[j:i]
        return nd
    return node()


def leaves(nd):
    st = [nd]; out = []
    while st:
        x = st.pop()
        if x["children"]:
            st.extend(reversed(x["children"]))
        else:
            out.append(x)
    return out


def induced(nd, keep):
    """newick of the subtree induced by the leaf names in keep (unary nodes removed, branch lengths summed)"""
    def rec(x):
        if not x["children"]:
            return (x["name"], float(x["length"] or 0)) if x["name"] in keep else None
        ch = [r for r in (rec(c) for c in x["children"]) if r]
        if not ch:
            return None
        ln = float(x["length"] or 0)
        if len(ch) == 1:
            return (ch[0][0], ch[0][1] + ln)
        return ("(" + ",".join(f"{t}:{l:.6g}" for t, l in ch) + ")" + (x["name"] if x["name"] else ""), ln)
    import sys
    sys.setrecursionlimit(max(10000, sys.getrecursionlimit()))
    r = rec(nd)
    return (r[0] + ";") if r else ""


def tree_excerpts_and_group_fasta(E):
    M = E.M; n_ex = n_g = 0
    g_ = M.P.get("genomes", {}); hapsp = tuple(g_[h]["orthofinder_column"] + "|" for h in ("Gar", "Mac") if g_.get(h, {}).get("orthofinder_column"))
    for uid, T in M.unit_tables.items():
        u = M.families[uid]["unit"]; tfd = u.get("tree_files_dir", ""); ind = u.get("tree_inputs_dir", "")
        if not E.want(uid) and not any(E.want(l) for l in u.get("labels", [])):
            continue
        b4c = T["b4c"]
        if not tfd or not os.path.isdir(tfd) or not b4c:
            M.not_produced.append(dict(output="tree_excerpt.nwk per cluster; groups/<group>.faa", unit=uid, missing_input="gene trees (tree files of the subset trees) of this run"))
            continue
        trees = {}; leafseq = {}
        for t in T["trees"]:
            f = os.path.join(tfd, t.get("tree_file", ""))
            if t.get("tree_file") and os.path.exists(f):
                root = parse_newick(U.read_text(f))
                lv = leaves(root)
                trees[t["subset_id"]] = (root, {x["name"]: x for x in lv}, f)
            fa = os.path.join(ind, "subsets", f"{t['subset_id']}_T1_17taxa.faa") if ind else ""
            if fa and os.path.exists(fa):
                name = None
                for l in U.lines(fa):
                    if l.startswith(">"):
                        name = (t["subset_id"], l[1:].strip().split()[0]); leafseq[name] = []
                    elif name:
                        leafseq[name].append(l.strip())
        leaf_of = {k: (r["leaf"].split("|")[1] if "|" in r["leaf"] else r["leaf"]) for k, r in b4c.items()}          # copy -> leaf id of the tree file (label 'Species|Lxxxx|SUBSET')
        label_of = {}          # (subset, leaf id) -> 'Species|leaf|subset' ; other = set of leaves that are not sequences of the two haplotypes
        hap_leaf = set()
        for t_ in T["tips"]:
            lab = t_.get("leaf_label", ""); lid = lab.split("|")[1] if "|" in lab else lab
            label_of[(t_.get("subset_tree", ""), lid)] = lab
            if t_.get("haplotype", "") or lab.startswith(hapsp):
                hap_leaf.add((t_.get("subset_tree", ""), lid))
        for k, r in b4c.items():
            hap_leaf.add((r["subset_id"], leaf_of[k])); label_of.setdefault((r["subset_id"], leaf_of[k]), r["leaf"])

        def with_outgroups(root, names, targets, sub_, per=3, levels=4):
            keep = set(targets)
            for t in targets:
                x = names[t]; got = 0; lvl = 0
                while x["parent"] is not None and got < per and lvl < levels:
                    par = x["parent"]
                    for sib in par["children"]:
                        if sib is x:
                            continue
                        for lf in leaves(sib):
                            if (sub_, lf["name"]) not in hap_leaf and got < per:
                                keep.add(lf["name"]); got += 1
                    x = par; lvl += 1
            return keep
        # per group FASTA (family units only)
        if E.want(uid):
            gd = os.path.join(E.fam_dir(uid), "groups"); os.makedirs(gd, exist_ok=True)
            for gid, g in M.groups.items():
                if g["family_id"] != uid or g["subset_tree"] not in trees:
                    continue
                root, names, tf = trees[g["subset_tree"]]
                tg = [leaf_of[k] for k in g["copies"] if leaf_of.get(k) in names]
                if not tg:
                    continue
                keep = with_outgroups(root, names, tg, g["subset_tree"])
                copy_of = {leaf_of[k]: k for k in g["copies"] if k in leaf_of}
                recs = []
                for nm in sorted(keep, key=lambda x: (x not in copy_of, x)):
                    lid = nm
                    sq = "".join(leafseq.get((g["subset_tree"], lid), []))
                    nm = label_of.get((g["subset_tree"], lid), lid)
                    if not sq:
                        continue
                    recs.append((f">{copy_of[lid]} leaf={nm} | member of {gid} ({g['kind']})" if lid in copy_of else f">{nm} | OUTGROUP sequence of the subset tree {g['subset_tree']} nearest to the group (not a member)") + "\n" + U.fasta_wrap(sq))
                U.write_text(os.path.join(gd, U.slug(gid, 60) + ".faa"), "\n".join(recs) + "\n"); n_g += 1
            U.write_text(os.path.join(gd, "README.txt"), f"One FASTA per tree group of {uid}: its member copies (both haplotypes; protein sequences of the tree input of the subset tree) and up to 3 sequences of other species nearest to each member in the stored subset tree, marked OUTGROUP. Orthogroup FASTA: cut tables/orthogroup_membership.tsv against sequences/all_copies.protein.faa (the copies of the two haplotypes); sequences of the other 15 species are in the OrthoFinder input set named in run_info.json.\n")
        # per cluster excerpt
        for cid, c in M.clusters.items():
            if not E.want(c["family_id"]):
                continue
            pass          # every cluster whose members are leaves of a subset tree of the unit gets an excerpt (also clusters of labels outside the unit's labels)
            by_sub = defaultdict(list)
            for k in M.members.get(cid, []):
                if k in b4c and b4c[k]["subset_id"] in trees and leaf_of[k] in trees[b4c[k]["subset_id"]][1]:
                    by_sub[b4c[k]["subset_id"]].append(k)
            cd = E.cl_dir(cid)
            if not by_sub:
                continue
            out = [f"# tree_excerpt of cluster {cid}: for each subset tree that holds copies of the cluster, the stored tree PRUNED to those copies plus up to 3 sequences of other species nearest to each copy; pruning only, no re-inference; unary nodes removed and their branch lengths summed; support labels of removed nodes are dropped"]
            for sub, ks in sorted(by_sub.items()):
                root, names, tf = trees[sub]
                keep = with_outgroups(root, names, [leaf_of[k] for k in ks], sub)
                out.append(f"# pruned from {sub} ({os.path.basename(tf)}): {len(ks)} copies of the cluster + {len(keep) - len(ks)} other sequences (other species, nearest in the stored tree); leaf names = leaf ids of the tree file")
                out.append("# leaves: " + "; ".join(f"{leaf_of[k]}={k}" for k in ks) + " | others: " + "; ".join(f"{x}={label_of.get((sub, x), 'label not in the tip table')}" for x in sorted(keep - {leaf_of[k] for k in ks})))
                out.append(induced(root, keep))
            U.write_text(os.path.join(cd, "tree_excerpt.nwk"), "\n".join(out) + "\n"); n_ex += 1
    E.log(f"tree layer: {n_ex} cluster excerpts, {n_g} group FASTA files")
