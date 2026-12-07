"""EXPORTS: contract tables, the feature annotation table and set files, so that per-fish GWAS / QTL signals map to
cross-species groups (copy -> HOG at the focus node -> copy slot).

All coordinates are 0-based half-open, except where a target format defines its own (PLINK --make-set ranges and VCF-style
variant positions are 1-based; said in each file). The column lists below are those of weave-contract 0.1.0
(F:\\data\\WeaveSuite\\weavesuite\\contract.py); tests compare them with the contract when it can be imported.

A missing group is never written as 0 and never as a set: a copy without a slot has no slot link, and its state and reason
stay in the feature annotation table."""
import bisect
import os

from . import NAME, VERSION, EVIDENCE_KIND, COORDINATES, CONTRACT
from . import util as U
from .query import Correspondence, _is_id

FEATURE_COLS = ["feature_id", "level", "label", "genome", "haplotype", "contig", "start0", "end", "strand", "coordinate_note",
                "source_tool", "source_table", "attributes"]
LINK_COLS = ["child_id", "relation", "parent_id", "evidence", "source_tool", "source_table"]
XWALK_COLS = ["feature_id", "tool", "native_id", "native_table", "note"]
ANNOT_COLS = ["feature_id", "level", "genome", "haplotype", "contig", "start0", "end", "strand", "gene", "orthogroup", "hog", "hog_node",
              "copy_slot", "slot_state", "slot_reason", "hog_path", "family", "cluster", "syn_ref_chr", "syn_ref_ord", "source_tool"]
PREFIX = {"copy": "copy", "gene": "gene", "hog": "hog", "copy_slot": "copy_slot", "orthogroup": "orthogroup", "variant": "variant"}   # the id prefix is the level name (contract decision D1)
IFACE_COLS = ["copy_id", "contig", "start0", "end", "strand", "hog_id", "copy_slot_id", "species_id", "assembly_id", "haplotype_id", "phase_status",
              "slot_state", "slot_reason", "gene_id", "hog_node", "family", "cluster"]
TOOL = "HOGweave"
TABLE = "multispecies/copy_correspondence.tsv"
SET_LEVELS = ["copy", "hog", "copy_slot"]


def fid(level, body):
    body = str(body)
    if not body or any(ch in body for ch in "\t\r\n "):
        raise ValueError("feature id body is empty or holds white space: %r" % body)
    return PREFIX[level] + ":" + body


def _prov(q, step, extra=None):
    d = dict(contract=CONTRACT, written_by=NAME, tool="HOGweave multispecies module", tool_version=VERSION, step=step, coordinates=COORDINATES,
             focus_node=q.meta.get("focus_node", ""), evidence_kind=EVIDENCE_KIND)
    d.update(extra or {})
    return d


def _rows(q, genomes):
    w = "genome IN (%s)" % ",".join("?" * len(genomes))
    return q._q(w, tuple(genomes), "genome, contig, start0")


def groups_of(row, node):
    """{level: feature id} of one copy row; only ids, never words"""
    out = {"copy": fid("copy", row["copy_id"])}
    if _is_id(row["hog_focus"]) and ";" not in row["hog_focus"]:
        out["hog"] = fid("hog", row["hog_focus"])
    if _is_id(row["slot_id"]):
        out["copy_slot"] = fid("copy_slot", row["slot_id"])
    return out


def export(db_path, out_dir, genomes, families=None, log=print):
    """contract tables + feature annotation + interval set files for the copies of `genomes` (genomes with coordinates)"""
    q = Correspondence(db_path)
    node = q.meta.get("focus_node", "")
    rows = [r for r in _rows(q, genomes) if r["start0"] is not None]
    if families:
        fam = set(families)
        rows = [r for r in rows if fam & {x.strip() for x in (r["family_labels"] or "").split(";")}]
    feats, links, xw, annot = {}, [], [], []
    sets = {lv: {} for lv in SET_LEVELS}

    def feat(fidv, level, **kw):
        if fidv not in feats:
            d = dict(feature_id=fidv, level=level, source_tool=TOOL, source_table=TABLE)
            d.update(kw)
            feats[fidv] = d

    for r in rows:
        g = groups_of(r, node)
        cid = g["copy"]
        feat(cid, "copy", genome=r["genome"], haplotype=r["haplotype"], contig=r["contig"], start0=r["start0"], end=r["end"], strand=r["strand"],
             coordinate_note=r["coordinate_source"], attributes=dict(slot_state=r["state"], slot_reason=r["reason"]))
        if r["n_proteins"]:
            gid = fid("gene", r["gene_id"])
            feat(gid, "gene")
            links.append(dict(child_id=cid, relation="copy_of_gene", parent_id=gid, evidence="annotation", source_tool=TOOL, source_table=TABLE))
        if "hog" in g:
            feat(g["hog"], "hog", label="HOG at %s" % node, attributes=dict(node=node, orthogroup_run_hogs=r["orthogroup_run_hogs"],
                                                                           n_species=r["hog_focus_n_species"], n_copies=r["hog_focus_n_copies"]))
            links.append(dict(child_id=cid, relation="copy_in_hog", parent_id=g["hog"], evidence="OrthoFinder N-level HOG table, node %s" % node,
                              source_tool=TOOL, source_table=TABLE))
        if "copy_slot" in g:
            feat(g["copy_slot"], "copy_slot", label="copy slot at %s" % node,
                 coordinate_note="position in the reference frame: %s, gene order %s" % (r["syn_ref_chr"], r["syn_ref_ord"]),
                 attributes=dict(evidence_kind=EVIDENCE_KIND, occupancy=r["slot_occupancy"], pg_ref_id=r["pg_ref_id"]))
            links.append(dict(child_id=cid, relation="copy_in_slot", parent_id=g["copy_slot"],
                              evidence="%s; state %s" % (EVIDENCE_KIND, r["state"]), source_tool=TOOL, source_table=TABLE))
            links.append(dict(child_id=g["copy_slot"], relation="slot_of_hog", parent_id=g["hog"], evidence="definition of a slot",
                              source_tool=TOOL, source_table=TABLE))
        if _is_id(r["genespace_id"]):
            xw.append(dict(feature_id=cid, tool="GENESPACE", native_id=r["genespace_id"], native_table="pangenes", note=r["genespace_crosswalk"]))
        if r["n_proteins"]:
            for p in r["protein_id"].split("; "):
                xw.append(dict(feature_id=cid, tool="OrthoFinder", native_id=p, native_table="N-level HOG tables", note="protein id of the HOG run"))
        annot.append(dict(feature_id=cid, level="copy", genome=r["genome"], haplotype=r["haplotype"], contig=r["contig"], start0=r["start0"], end=r["end"],
                          strand=r["strand"], gene=r["gene_id"], orthogroup=r["orthogroup_run_hogs"], hog=r["hog_focus"], hog_node=node,
                          copy_slot=r["slot_id"], slot_state=r["state"], slot_reason=r["reason"], hog_path=r["hog_path"], family=r["family_labels"],
                          cluster=r["cluster_ids"], syn_ref_chr=r["syn_ref_chr"], syn_ref_ord=r["syn_ref_ord"], source_tool=TOOL))
        for lv, fidv in g.items():
            sets[lv].setdefault(fidv, []).append((r["contig"], r["start0"], r["end"], cid))
    seen, ulinks = set(), []
    for l in links:
        k = (l["child_id"], l["relation"], l["parent_id"])
        if k not in seen:
            seen.add(k); ulinks.append(l)
    os.makedirs(out_dir, exist_ok=True)
    head = ["%s %s; focus node %s; coordinates %s" % (NAME, VERSION, node, COORDINATES)]
    n = {}
    n["features"] = U.write_tsv(os.path.join(out_dir, "features.tsv"), feats.values(), FEATURE_COLS, head, _prov(q, "export features"), maturity="features.tsv")
    n["links"] = U.write_tsv(os.path.join(out_dir, "links.tsv"), ulinks, LINK_COLS, head, _prov(q, "export links"), maturity="links.tsv")
    n["crosswalk"] = U.write_tsv(os.path.join(out_dir, "crosswalk.tsv"), xw, XWALK_COLS, head, _prov(q, "export crosswalk"), maturity="crosswalk.tsv")
    n["feature_annotation"] = U.write_tsv(
        os.path.join(out_dir, "feature_annotation.tsv"), annot, ANNOT_COLS,
        head + ["one row per copy: copy -> gene -> orthogroup -> HOG at the focus node -> copy slot; a cell that starts with none / not is words, not an id"],
        _prov(q, "export feature annotation"), maturity="feature_annotation.tsv")
    n["copy_slots_interface"] = U.write_tsv(
        os.path.join(out_dir, "copy_slots_interface.tsv"),
        (dict(copy_id=r["copy_id"], contig=r["contig"], start0=r["start0"], end=r["end"], strand=r["strand"],
              hog_id=r["hog_focus"] if "hog" in groups_of(r, node) else "none", copy_slot_id=r["slot_id"] if _is_id(r["slot_id"]) else "none",
              species_id=r["species"], assembly_id=r["assembly"], haplotype_id=r["haplotype"], phase_status=r["phase_status"], slot_state=r["state"],
              slot_reason=r["reason"], gene_id=r["gene_id"], hog_node=node, family=r["family_labels"], cluster=r["cluster_ids"]) for r in rows),
        IFACE_COLS, head + ["short table for declared-table adapters: one row per copy; base 0-based half-open; "
                            "hog_id and copy_slot_id hold an id or the word none"], _prov(q, "export interface table"), maturity="copy_slots_interface.tsv")
    sd = os.path.join(out_dir, "sets")
    os.makedirs(sd, exist_ok=True)
    for lv in SET_LEVELS:
        mem, bed, rng = [], [], []
        for sid in sorted(sets[lv]):
            for contig, s, e, cid in sorted(sets[lv][sid]):
                mem.append(dict(set_id=sid, level=lv, copy=cid, contig=contig, start0=s, end=e))
                bed.append("%s\t%d\t%d\t%s\t%s" % (contig, s, e, sid, cid))
                rng.append("%s\t%d\t%d\t%s" % (contig, s + 1, e, sid))
        U.write_tsv(os.path.join(sd, "%s.members.tsv" % lv), mem, ["set_id", "level", "copy", "contig", "start0", "end"],
                    head + ["set = one %s feature; members = its copies in the exported genomes" % lv], _prov(q, "export sets"), maturity="sets/<level>.members.tsv")
        with open(os.path.join(sd, "%s.intervals.bed" % lv), "w", encoding="utf-8", newline="\n") as fh:      # BED: 0-based half-open, no header
            fh.write("\n".join(bed) + ("\n" if bed else ""))
        with open(os.path.join(sd, "%s.plink_make_set.txt" % lv), "w", encoding="utf-8", newline="\n") as fh:  # plink --make-set: chr, start, end (1-based, closed), set id
            fh.write("\n".join(rng) + ("\n" if rng else ""))
        n["sets_" + lv] = len(sets[lv])
    with open(os.path.join(sd, "README_sets.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("Set files of %s %s, focus node %s.\n"
                 "<level>.members.tsv        set -> member copies with intervals (0-based half-open)\n"
                 "<level>.intervals.bed      BED, 0-based half-open: contig, start, end, set id, copy id\n"
                 "<level>.plink_make_set.txt ranges for `plink --make-set` (chromosome, start, end 1-based closed, set id); contig names as in the assembly\n"
                 "Variant-level set files (REGENIE --anno-file / --set-list / --mask-def, SAIGE-GENE group file, GCTA / PLINK .set) are written by\n"
                 "`multispecies annotate-variants` from a variant list (.bim, VCF or a CHROM POS ID REF ALT table).\n"
                 "Levels: copy (one gene copy), hog (HOG at the focus node), copy_slot (HOG x syntenic position; correspondence candidate).\n"
                 "A copy without a HOG or without a slot is in no hog / copy_slot set; its state and reason are in feature_annotation.tsv.\n"
                 % (NAME, VERSION, node))
    q.close()
    U.write_manifest(out_dir, "%s %s; focus node %s" % (NAME, VERSION, node))
    log("export: " + ", ".join("%s %d" % kv for kv in n.items()))
    return n


# ---------------------------------------------------------------------------------------------------- variants -> sets
def read_variants(path):
    """.bim (chr id cM pos a1 a2), VCF (CHROM POS ID REF ALT), or a table with a CHROM POS ID REF ALT header -> (contig, pos1, id, ref, alt)"""
    low = path.lower()
    with U.opn(path) as fh:
        if low.endswith(".bim"):
            for line in fh:
                f = line.split()
                if len(f) >= 6:
                    yield f[0], int(f[3]), f[1], f[5], f[4]
            return
        cols = None
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if cols is None and f[0].lstrip("#").upper() in ("CHROM", "CONTIG"):
                cols = [x.lstrip("#").upper() for x in f]
                continue
            if cols is None:
                cols = ["CHROM", "POS", "ID", "REF", "ALT"]
            d = dict(zip(cols, f))
            for alt in d.get("ALT", ".").split(","):
                vid = d.get("ID", ".")
                if vid in (".", ""):
                    vid = "%s:%s:%s:%s" % (d["CHROM"], d["POS"], d.get("REF", "N"), alt.strip("<>"))
                yield d["CHROM"], int(d["POS"]), vid, d.get("REF", "N"), alt


class IntervalIndex:
    def __init__(self):
        self.by = {}
        self.maxlen = {}

    def add(self, contig, s, e, payload):
        self.by.setdefault(contig, []).append((s, e, payload))
        self.maxlen[contig] = max(self.maxlen.get(contig, 0), e - s)

    def freeze(self):
        for c in self.by:
            self.by[c].sort(key=lambda x: (x[0], x[1]))
        self.starts = {c: [x[0] for x in v] for c, v in self.by.items()}

    def at(self, contig, pos0):
        """payloads of the intervals that hold the 0-based position"""
        v = self.by.get(contig)
        if not v:
            return []
        i = bisect.bisect_right(self.starts[contig], pos0)
        lo = bisect.bisect_left(self.starts[contig], pos0 - self.maxlen[contig])
        return [p for s, e, p in v[lo:i] if s <= pos0 < e]


def annotate_variants(db_path, variants_path, out_dir, genomes, levels=("copy", "hog", "copy_slot"), flank=0, log=print):
    """variant -> copy / HOG / slot; writes the long table and the set files of REGENIE, SAIGE-GENE and GCTA / PLINK.

    A variant is given to a copy when its position lies inside the copy interval (+- flank bp). Variants outside every copy
    are counted and not written. POS is 1-based as in the variant file; the copy intervals are 0-based half-open."""
    q = Correspondence(db_path)
    node = q.meta.get("focus_node", "")
    ix = IntervalIndex()
    for r in _rows(q, genomes):
        if r["start0"] is None:
            continue
        ix.add(r["contig"], max(0, r["start0"] - flank), r["end"] + flank, groups_of(r, node))
    ix.freeze()
    os.makedirs(out_dir, exist_ok=True)
    sets = {lv: {} for lv in levels}                      # level -> set id -> [(contig, pos1, variant id)]
    n_in = n_hit = 0
    long_path = os.path.join(out_dir, "variant_to_feature.tsv")
    with open(long_path + ".part", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# %s %s; variant -> feature; POS 1-based as in the variant file; copy intervals 0-based half-open, flank %d bp\n" % (NAME, VERSION, flank))
        from . import maturity as MT
        fh.write("# " + MT.header("variant_to_feature.tsv") + "\n")
        fh.write("variant_id\tvariant_native_id\tcontig\tpos1\tfeature_id\tfeature_level\n")
        for contig, pos1, vid, ref, alt in read_variants(variants_path):
            n_in += 1
            hits = ix.at(contig, pos1 - 1)
            if not hits:
                continue
            n_hit += 1
            cv = "variant:%s:%d:%s:%s" % (contig, pos1, ref, alt.strip("<>"))
            done = set()
            for g in hits:
                for lv in levels:
                    f = g.get(lv)
                    if f and (lv, f) not in done:
                        done.add((lv, f))
                        fh.write("%s\t%s\t%s\t%d\t%s\t%s\n" % (cv, vid, contig, pos1, f, lv))
                        sets[lv].setdefault(f, []).append((contig, pos1, vid))
    os.replace(long_path + ".part", long_path)
    for lv in levels:
        ss = sets[lv]
        with open(os.path.join(out_dir, "%s.regenie.anno-file.txt" % lv), "w", encoding="utf-8", newline="\n") as fa, \
             open(os.path.join(out_dir, "%s.regenie.set-list.txt" % lv), "w", encoding="utf-8", newline="\n") as fs, \
             open(os.path.join(out_dir, "%s.saige.group.txt" % lv), "w", encoding="utf-8", newline="\n") as fg, \
             open(os.path.join(out_dir, "%s.gcta_plink.set" % lv), "w", encoding="utf-8", newline="\n") as fp:
            for sid in sorted(ss):
                vs = sorted(set(ss[sid]), key=lambda x: (x[0], x[1], x[2]))
                contigs = sorted({v[0] for v in vs})
                for ci, contig in enumerate(contigs):       # REGENIE and SAIGE sets are per chromosome: a group on two contigs is written once per contig
                    name = sid if len(contigs) == 1 else "%s@%s" % (sid, contig)
                    vv = [v for v in vs if v[0] == contig]
                    for v in vv:
                        fa.write("%s\t%s\t%s\n" % (v[2], name, "in_" + lv))
                    fs.write("%s\t%s\t%d\t%s\n" % (name, contig, vv[0][1], ",".join(v[2] for v in vv)))
                    fg.write("%s var %s\n%s anno %s\n" % (name, " ".join(v[2] for v in vv), name, " ".join(["in_" + lv] * len(vv))))
                fp.write(sid + "\n" + "\n".join(v[2] for v in vs) + "\nEND\n\n")
        with open(os.path.join(out_dir, "%s.regenie.mask-def.txt" % lv), "w", encoding="utf-8", newline="\n") as fm:
            fm.write("all_in_%s\tin_%s\n" % (lv, lv))
    q.close()
    U.write_manifest(out_dir, "%s %s; variant set files" % (NAME, VERSION))
    res = dict(variants_read=n_in, variants_in_a_copy=n_hit, sets={lv: len(sets[lv]) for lv in levels})
    log("annotate-variants: %s" % res)
    return res
