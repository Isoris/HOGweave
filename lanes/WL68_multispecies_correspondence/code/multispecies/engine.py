"""The correspondence engine: copy -> HOG at the focus node and at the other nodes -> syntenic position -> copy slot.

Definitions
  copy        one gene of one genome (for the F1 assembly: one physical gene copy on one haplotype, id <Hap>:<gene id>).
  focus node  the MRCA of the configured focus species in the species tree that is read (verified against the expected label).
  slot        one HOG at the focus node x one GENESPACE pangene entry of the reference frame: the copies that share the
              orthology group at that ancestor AND one syntenic position. A slot is a correspondence candidate
              (evidence kind lineage_proposal). It is not a HOG scheme and says nothing on gain or loss.
States (per copy, for the slot)
  ASSIGNED      one HOG at the focus node, one pangene entry, and this copy is the only copy of its genome in the slot
  AMBIGUOUS     several copies of the genome share the slot, or the copy has several entries, or the two frames disagree
  NOT_FOUND     the copy was tested and one of the two layers has no entry for it
  NOT_TESTABLE  a layer cannot be read for this copy (no protein, genome not in the GENESPACE run, id not crosswalked)
Coordinates: 0-based half-open."""
import datetime
import os
import sqlite3

from . import NAME, VERSION, DATE, EVIDENCE_KIND, COORDINATES, CONTRACT
from . import util as U
from .tree import SpeciesTree
from .hogs import HogSet
from . import genespace as GS

ASSIGNED, AMBIGUOUS, NOT_FOUND, NOT_TESTABLE = "ASSIGNED", "AMBIGUOUS", "NOT_FOUND", "NOT_TESTABLE"
STATES = [ASSIGNED, AMBIGUOUS, NOT_FOUND, NOT_TESTABLE]

COPY_COLS = ["copy_id", "genome", "species", "assembly", "haplotype", "phase_status", "gene_id", "protein_id", "transcript_id", "protein_set", "n_proteins",
             "annotation_source", "annotation_is_projection", "gene_biotype", "contig", "start0", "end", "strand", "coordinate_source",
             "orthogroup_run_hogs", "hog_focus", "hog_path", "hog_focus_n_species", "hog_focus_n_copies", "hog_focus_n_copies_this_genome",
             "genespace_genome", "genespace_id", "genespace_crosswalk",
             "pg_ref_id", "pg_ref_flag", "syn_ref_chr", "syn_ref_ord", "pg_alt_id", "pg_alt_flag", "syn_alt_chr", "syn_alt_ord",
             "slot_id", "slot_n_copies_this_genome", "slot_occupancy", "slot_alt_frame_agrees", "state", "reason",
             "family_labels", "cluster_ids", "orthogroup_catalogue", "evidence_kind"]
SLOT_COLS = ["slot_id", "hog_focus", "orthogroup_run_hogs", "pg_ref_id", "syn_ref_chr", "syn_ref_ord", "n_copies", "occupancy",
             "n_genomes_with_one_copy", "pangene_members_by_genome", "pangene_n_focus_hogs", "members", "evidence_kind"]
HOG_COLS = ["hog_focus", "orthogroup_run_hogs", "n_copies", "n_species", "species_counts", "parent_hogs", "outgroup_counts_by_node",
            "n_focus_hogs_in_parent", "n_slots"]
REJECT_COLS = ["genespace_genome", "genespace_id", "reason"]
INT_COLS = {"start0", "end", "n_proteins", "hog_focus_n_species", "hog_focus_n_copies", "hog_focus_n_copies_this_genome",
            "slot_n_copies_this_genome"}

W_NO_HOG = "none: not found in a HOG at %s"
W_OUTSIDE = "not applicable: species outside the clade of %s"
W_NO_PROTEIN = "none: no protein in the HOG run"
W_NO_GS = "not assessed: genome not in the GENESPACE run"
W_NO_SLOT = "none"


def _is_id(cellv):
    return bool(cellv) and not cellv.startswith(("none", "not ", "no "))


class Build:
    def __init__(self, cfg, log=print):
        self.cfg, self.log = cfg, log
        self.inputs = []                 # (role, path)
        self.counts = {}

    def _in(self, role, path):
        if not os.path.exists(path):
            raise FileNotFoundError("%s: %s {missing runtime dependency}" % (role, path))
        self.inputs.append((role, path))
        return path

    # ------------------------------------------------------------------------------------------------ layers
    def read_tree_and_hogs(self):
        c = self.cfg
        self.tree = SpeciesTree.from_file(self._in("species tree (labelled)", c["species_tree"]))
        focus = self.tree.mrca(c["focus_species"])
        exp = c.get("expected_focus_node")
        if exp and focus != exp:
            raise ValueError("focus node: the MRCA of %s is %s in this tree, the configuration expects %s {definition}: stopped"
                             % (c["focus_species"], focus, exp))
        self.focus = focus
        self.log("focus node = %s = MRCA of %s; species: %s" % (focus, ", ".join(c["focus_species"]), ", ".join(sorted(self.tree.species[focus]))))
        self.hogs = HogSet(self.tree)
        idc = c.get("id_map_columns", {})
        c_sp, c_pid = idc.get("species", "species"), idc.get("protein", "id_v4")
        self.hogs.preassign((r[c_pid], r[c_sp]) for r in U.read_tsv(self._in("ID map of the HOG run", c["id_map"])))
        self.n_preassigned = len(self.hogs.genes)
        nodes = c.get("nodes") or self.tree.depth_order()
        for n in nodes:
            for name in (n, n + ".tsv"):
                p = os.path.join(c["hog_dir"], name)
                if os.path.exists(p):
                    self.inputs.append(("HOG table " + n, p))
        self.hogs.read_dir(c["hog_dir"], nodes, self.log)
        if self.hogs.problems:
            self.log("  HOG table problems: %d (written to hog_table_problems.tsv)" % len(self.hogs.problems))

    def read_species_table(self):
        """species file -> annotation source and projection flag (optional)"""
        self.sp_info = {}
        p = self.cfg.get("species_table")
        if p:
            for r in U.read_tsv(self._in("species table", p)):
                sp = os.path.splitext(r["file"])[0]
                self.sp_info[sp] = (r.get("annotation_source", ""), r.get("projected", ""))

    def read_genome(self, key):
        """GFF3 of one configured genome -> genes (0-based half-open) and transcript -> gene"""
        g = self.cfg["genomes"][key]
        genes, tx = {}, {}
        strip = g.get("gene_id_strip_prefix", "gene-")
        with U.opn(self._in("GFF3 " + key, g["gff3"])) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\r\n").split("\t")
                if len(f) < 9:
                    continue
                if f[2] in ("gene", "pseudogene", "ncRNA_gene"):
                    a = U.gff_attrs(f[8])
                    gid = a.get("ID", "")
                    gid = gid[len(strip):] if strip and gid.startswith(strip) else gid
                    if gid in genes:
                        self.gene_twice.append((key, gid))
                        continue
                    genes[gid] = (f[0], int(f[3]) - 1, int(f[4]), f[6], a.get("gene_biotype", f[2]))
                elif "Parent" in f[8] and f[2] not in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR", "intron", "start_codon", "stop_codon"):
                    a = U.gff_attrs(f[8])
                    par = a.get("Parent", "")
                    par = par[len(strip):] if strip and par.startswith(strip) else par
                    if a.get("ID"):
                        tx[a["ID"]] = par
        return genes, tx

    def read_catalogue(self):
        """HOGweave copies.tsv (optional): family labels, clusters, catalogue orthogroup; coordinates 1-based closed there"""
        self.cat = {}
        p = self.cfg.get("catalogue_copies")
        if not p:
            return
        for r in U.read_tsv(self._in("HOGweave copies table", p)):
            labs = [x.strip() for x in r.get("family_labels", "").split(";") if x.strip() and not x.strip().lower().startswith("no ")]
            unit = r.get("family_unit", "").strip()
            if unit and unit.lower() != "none" and unit not in labs:
                labs.append(unit)
            cl = [x.strip() for x in r.get("all_cluster_ids", "").split(";") if x.strip() and not x.strip().lower().startswith("not ")]
            self.cat[r["copy_id"]] = dict(family_labels="; ".join(labs) or "none", cluster_ids="; ".join(cl) or "not in a cluster",
                                          orthogroup_catalogue=r.get("orthogroup", ""), has_gene_model=r.get("has_gene_model", ""),
                                          contig=r["chromosome"], start0=int(r["start"]) - 1, end=int(r["end"]), strand=r["strand"],
                                          haplotype=r["haplotype"])

    # ------------------------------------------------------------------------------------------------ build
    def run(self, spool_dir=None):
        c = self.cfg
        self.gene_twice = []
        self.read_tree_and_hogs()
        self.read_species_table()
        self.read_catalogue()
        self._spool(spool_dir)
        H, focus = self.hogs, self.focus
        focus_species = self.tree.species[focus]
        species_genome = {g["species"]: k for k, g in c["genomes"].items()}     # species with a configured genome
        gen = {}                                                                # genome key -> (genes, transcripts)
        for k in c["genomes"]:
            gen[k] = self.read_genome(k)
            self.gen = gen
            self.log("  genome %s: %d genes, %d transcripts" % (k, len(gen[k][0]), len(gen[k][1])))

        # ---- proteins of the HOG run (ID map = the list of every protein of every species)
        idc = c.get("id_map_columns", {})
        c_sp, c_pid, c_tid, c_set = idc.get("species", "species"), idc.get("protein", "id_v4"), idc.get("transcript", "default_id"), idc.get("set", "set")
        idmap = c["id_map"]
        prot = {k: {} for k in c["genomes"]}                # genome -> gene -> [(protein id, transcript id, set)]
        unresolved = []
        for r in U.read_tsv(idmap):
            k = species_genome.get(r[c_sp])
            if k is None:
                continue
            gene = gen[k][1].get(r[c_tid])
            if gene is None and r[c_tid] in gen[k][0]:
                gene = r[c_tid]
            if gene is None:
                unresolved.append((k, r[c_pid], r[c_tid]))
                continue
            prot[k].setdefault(gene, []).append((r[c_pid], r[c_tid], r.get(c_set, "")))
        self.unresolved = unresolved
        for k in gen:                                        # the transcript maps are not needed any more
            gen[k] = (gen[k][0], None)

        # ---- copies of the configured genomes
        copies = {}                                          # copy id -> row
        for k, g in c["genomes"].items():
            genes = gen[k][0]
            src, proj = self.sp_info.get(g["species"], (g.get("annotation_source", ""), "no"))
            for gid, (contig, s, e, strand, biotype) in genes.items():
                cid = "%s:%s" % (k, gid)
                row = dict(copy_id=cid, genome=k, species=g["species"], haplotype=g.get("haplotype", k), assembly=g.get("assembly", "not stated"),
                           phase_status=g.get("phase_status", "not stated"), gene_id=gid, annotation_source=src,
                           annotation_is_projection=proj or "no", gene_biotype=biotype, contig=contig, start0=s, end=e, strand=strand,
                           coordinate_source="GFF3 of the genome", evidence_kind=EVIDENCE_KIND, n_proteins=0, _hogs=set(), _pg={}, _gs=None)
                ps = prot[k].get(gid, [])
                row["n_proteins"] = len(ps)
                if ps:
                    row["protein_id"] = "; ".join(p[0] for p in ps)
                    row["transcript_id"] = "; ".join(p[1] for p in ps)
                    row["protein_set"] = "; ".join(sorted({p[2] for p in ps}))
                    self._hog_columns(row, [p[0] for p in ps], g["species"])
                else:
                    row.update(protein_id=W_NO_PROTEIN, transcript_id=W_NO_PROTEIN, protein_set=W_NO_PROTEIN, orthogroup_run_hogs=W_NO_PROTEIN,
                               hog_focus=W_NO_PROTEIN, hog_path=W_NO_PROTEIN)
                copies[cid] = row
        # candidate loci of the catalogue that have no gene model
        for cid, cat in self.cat.items():
            if cid not in copies and cat["haplotype"] in c["genomes"]:
                k = cat["haplotype"]
                copies[cid] = dict(copy_id=cid, genome=k, species=c["genomes"][k]["species"], haplotype=k, assembly=c["genomes"][k].get("assembly", "not stated"),
                                   phase_status=c["genomes"][k].get("phase_status", "not stated"), gene_id="no gene model (candidate locus of the catalogue)",
                                   annotation_source="HOGweave catalogue", annotation_is_projection="no", gene_biotype="not assessed", contig=cat["contig"],
                                   start0=cat["start0"], end=cat["end"], strand=cat["strand"], coordinate_source="HOGweave copies table",
                                   evidence_kind=EVIDENCE_KIND, n_proteins=0, protein_id=W_NO_PROTEIN, transcript_id=W_NO_PROTEIN, protein_set=W_NO_PROTEIN,
                                   orthogroup_run_hogs=W_NO_PROTEIN, hog_focus=W_NO_PROTEIN, hog_path=W_NO_PROTEIN, _hogs=set(), _pg={}, _gs=None, _candidate=True)
        self.copies = copies

        # ---- GENESPACE
        gs_cfg = c.get("genespace") or {}
        self.rejects, self.gs_only, self.pg_members = [], {}, {}
        gs_genome_key = {g["genespace_genome"]: k for k, g in c["genomes"].items() if g.get("genespace_genome")}
        frames = [("ref", gs_cfg.get("reference")), ("alt", gs_cfg.get("alt_reference"))] if gs_cfg else []
        self.frames = [(w, f) for w, f in frames if f]
        gs_seen = {k: set() for k in c["genomes"]}
        for which, frame in self.frames:
            pg_path = self._in("GENESPACE pangenes, frame " + frame, GS.pangenes_path(gs_cfg["pangenes_dir"], frame))
            xw = {}
            for gsg, k in gs_genome_key.items():
                acc, rej = GS.crosswalk(((r["id"], r["chr"], GS.num(r["start"]), GS.num(r["end"])) for r in GS.read_pangenes(pg_path) if r["genome"] == gsg),
                                        c["genomes"][k].get("genespace_prefix", gsg + "_"), gen[k][0],
                                        float(gs_cfg.get("min_reciprocal_overlap", 0.9)))
                xw[gsg] = acc
                if which == "ref":
                    self.rejects += [dict(genespace_genome=gsg, genespace_id=i, reason=why) for i, why in rej]
                    self._rej = getattr(self, "_rej", {})
                    pre = c["genomes"][k].get("genespace_prefix", gsg + "_")
                    for i, why in rej:                       # reason by gene id, also for an annotation id that normalises to the refused id
                        self._rej[(k, i[len(pre):])] = why
                    for gid in gen[k][0]:
                        n = GS.normalise(gid)
                        if n != gid and (k, n) in self._rej:
                            self._rej[(k, gid)] = self._rej[(k, n)]
                self.log("  frame %s, genome %s: %d GENESPACE ids accepted, %d rejected" % (frame, gsg, len(acc), len(rej)))
            members = {}                                     # pg id -> {genome: n}
            for r in GS.read_pangenes(pg_path):
                pg = r["pgID"]
                m = members.setdefault(pg, {})
                m[r["genome"]] = m.get(r["genome"], 0) + 1
                k = gs_genome_key.get(r["genome"])
                if k is not None:
                    a = xw[r["genome"]].get(r["id"])
                    if a is None:
                        continue
                    row = copies["%s:%s" % (k, a[0])]
                    row["_gs"] = (r["genome"], r["id"], a[1])
                    row["_pg"].setdefault(which, []).append((pg, r["flag"], r["interpChr"], r["interpOrd"]))
                    gs_seen[k].add(a[0])
                elif which == "ref":
                    o = self.gs_only.setdefault((r["genome"], r["id"]), dict(chr=r["chr"], start=GS.num(r["start"]), end=GS.num(r["end"]), pg=[]))
                    o["pg"].append((pg, r["flag"], r["interpChr"], r["interpOrd"]))
                elif (r["genome"], r["id"]) in self.gs_only:
                    self.gs_only[(r["genome"], r["id"])].setdefault("pg_alt", []).append((pg, r["flag"], r["interpChr"], r["interpOrd"]))
            if which == "ref":
                self.pg_members = members
        self.ref_key = gs_genome_key.get(gs_cfg.get("reference", ""), "ref")
        self._slots()
        self._states(gs_genome_key)
        return self

    def _hog_columns(self, row, protein_ids, species):
        H, focus = self.hogs, self.focus
        paths, focus_h, ogs = [], set(), set()
        inside = species in self.tree.species[focus]
        for p in protein_ids:
            gi = p if isinstance(p, int) else H.gene_index.get(p)
            pth = H.path_of(gi) if gi is not None else []
            paths.append("|".join(h or ("%s.none" % n) for n, h in pth) if pth else "none: protein not in a HOG table")
            if gi is not None:
                for n, h in pth:
                    if h:
                        ogs.add(H.hog_og[n][H.node_hog[n][gi]])
                if inside and H.node_hog[focus][gi] >= 0:
                    focus_h.add(H.node_hog[focus][gi])
        row["hog_path"] = "; ".join(paths)
        row["orthogroup_run_hogs"] = "; ".join(sorted(ogs)) or "none: not found in a HOG at any node"
        row["_hogs"] = focus_h
        if not inside:
            row["hog_focus"] = W_OUTSIDE % focus
        elif not focus_h:
            row["hog_focus"] = W_NO_HOG % focus
        else:
            if len(focus_h) > 1:                             # words, never a list of ids in an id cell
                row["hog_focus"] = "none: the proteins of the gene are in %d HOGs at %s (%s)" % (len(focus_h), focus, ", ".join(H.hog_ids[focus][h] for h in sorted(focus_h)))
            else:
                row["hog_focus"] = H.hog_ids[focus][next(iter(focus_h))]
            if len(focus_h) == 1:
                h = next(iter(focus_h))
                sc = H.species_counts(focus, h)
                row["hog_focus_n_species"], row["hog_focus_n_copies"] = len(sc), sum(sc.values())
                row["hog_focus_n_copies_this_genome"] = sc.get(species, 0)

    def _slot_key(self, row, which):
        pgs = row["_pg"].get(which, [])
        if len(row["_hogs"]) == 1 and len({p[0] for p in pgs}) == 1:
            return (next(iter(row["_hogs"])), pgs[0][0])
        return None

    def _slots(self):
        self.slots, self.slots_alt = {}, {}
        for cid, row in self.copies.items():
            for which, store in (("ref", self.slots), ("alt", self.slots_alt)):
                k = self._slot_key(row, which)
                if k is not None:
                    store.setdefault(k, []).append(cid)

    def slot_id(self, key):
        return "%s|%s.pg%s" % (self.hogs.hog_ids[self.focus][key[0]], self.ref_key, key[1])

    def _states(self, gs_genome_key):
        focus = self.focus
        in_gs = set(gs_genome_key.values())
        rej = getattr(self, "_rej", {})
        for cid, row in self.copies.items():
            k = row["genome"]
            for which, pre in (("ref", "ref"), ("alt", "alt")):
                pgs = row["_pg"].get(which, [])
                if pgs:
                    row["pg_%s_id" % pre] = "; ".join(p[0] for p in pgs)
                    row["pg_%s_flag" % pre] = "; ".join(p[1] for p in pgs)
                    row["syn_%s_chr" % pre] = "; ".join(p[2] for p in pgs)
                    row["syn_%s_ord" % pre] = "; ".join(p[3] for p in pgs)
                else:
                    w = "none: no pangene entry in this frame" if k in in_gs else W_NO_GS
                    row["pg_%s_id" % pre] = row["pg_%s_flag" % pre] = row["syn_%s_chr" % pre] = row["syn_%s_ord" % pre] = w
            if row["_gs"]:
                row["genespace_genome"], row["genespace_id"], row["genespace_crosswalk"] = row["_gs"][0], row["_gs"][1], "accepted: " + row["_gs"][2]
            elif k in in_gs:
                why = rej.get((k, row["gene_id"]))
                row["genespace_genome"] = [g for g, kk in gs_genome_key.items() if kk == k][0]
                row["genespace_id"] = "none"
                row["genespace_crosswalk"] = ("rejected: " + why) if why else "none: gene not in the GENESPACE tables"
            else:
                row["genespace_genome"] = row["genespace_id"] = row["genespace_crosswalk"] = W_NO_GS
            row["slot_id"], row["slot_occupancy"], row["slot_alt_frame_agrees"] = W_NO_SLOT, "not assessed", "not assessed"
            # ---- state
            if row["n_proteins"] == 0:
                what = "candidate locus without a gene model" if row.get("_candidate") else "gene has no protein in the HOG run (biotype %s)" % row["gene_biotype"]
                row["state"], row["reason"] = NOT_TESTABLE, what + ": no HOG can be read"
                continue
            if k not in in_gs:
                row["state"], row["reason"] = NOT_TESTABLE, "genome not in the GENESPACE run: HOG columns only"
                continue
            if len(row["_hogs"]) > 1:
                row["state"], row["reason"] = AMBIGUOUS, "%d proteins of the gene are in %d HOGs at %s" % (row["n_proteins"], len(row["_hogs"]), focus)
                continue
            if not row["_gs"]:
                row["state"], row["reason"] = NOT_TESTABLE, "no accepted GENESPACE id for this gene (%s): no syntenic position can be read" % row["genespace_crosswalk"]
                continue
            if not row["_hogs"]:
                row["state"], row["reason"] = NOT_FOUND, "no HOG at %s holds this copy (pangene entry %s)" % (focus, row["pg_ref_id"])
                continue
            pgs = {p[0] for p in row["_pg"].get("ref", [])}
            if not pgs:
                row["state"], row["reason"] = NOT_FOUND, "no pangene entry in the reference frame for this copy"
                continue
            if len(pgs) > 1:
                row["state"], row["reason"] = AMBIGUOUS, "copy in %d pangene entries of the reference frame" % len(pgs)
                continue
            key = self._slot_key(row, "ref")
            mem = self.slots[key]
            occ = {}
            for m in mem:
                occ[self.copies[m]["genome"]] = occ.get(self.copies[m]["genome"], 0) + 1
            row["slot_id"] = self.slot_id(key)
            row["slot_n_copies_this_genome"] = occ[k]
            row["slot_occupancy"] = "; ".join("%s %d" % (g, occ.get(g, 0)) for g in sorted(in_gs))
            ka = self._slot_key(row, "alt")
            if ka is not None:
                row["slot_alt_frame_agrees"] = "yes" if set(self.slots_alt[ka]) == set(mem) else "no"
            missing = [g for g in sorted(in_gs) if not occ.get(g)]
            tail = ("; no copy of %s found in the slot" % ", ".join(missing)) if missing else ""
            if occ[k] > 1:
                row["state"], row["reason"] = AMBIGUOUS, "%d copies of %s share the slot (one HOG at %s, one syntenic position)%s" % (occ[k], k, focus, tail)
            elif row["slot_alt_frame_agrees"] == "no":
                row["state"], row["reason"] = AMBIGUOUS, "the slot members differ between the two reference frames"
            else:
                row["state"], row["reason"] = ASSIGNED, "one copy of %s in the slot%s" % (k, tail)

    # ------------------------------------------------------------------------------------------------ rows
    def _finish(self, row):
        cat = self.cat.get(row["copy_id"])
        if cat:
            row["family_labels"], row["cluster_ids"], row["orthogroup_catalogue"] = cat["family_labels"], cat["cluster_ids"], cat["orthogroup_catalogue"]
        else:
            row.setdefault("family_labels", "not in the catalogue"); row.setdefault("cluster_ids", "not in the catalogue")
            row.setdefault("orthogroup_catalogue", "not in the catalogue")
        return row

    def _spool(self, spool_dir=None):
        """rows of the species without a configured genome go to a spool file BEFORE the copies of the configured genomes are
        built: this pass needs the HOG tables only, so it runs while the process is small"""
        import atexit, tempfile
        if spool_dir:
            os.makedirs(spool_dir, exist_ok=True)
        fd, self.spool = tempfile.mkstemp(prefix="multispecies_spool_", suffix=".tsv", dir=spool_dir or None)
        os.close(fd)
        atexit.register(lambda p=self.spool: os.path.exists(p) and os.remove(p))
        n = 0
        with open(self.spool, "w", encoding="utf-8", newline="\n") as fh:
            for row in self._other_species_rows():
                fh.write("\t".join(U.cell(row.get(col, "")) for col in COPY_COLS) + "\n")
                n += 1
                if n % 100000 == 0:
                    self.log("  %d rows of the other species of the HOG run" % n)
        self.log("  %d rows of the other species of the HOG run (HOG columns only)" % n)

    def iter_rows(self, which="all"):
        """copy rows. which = 'configured' (the genomes of the configuration), 'other' (the other species of the HOG run, then the
        gene models known to GENESPACE only) or 'all'"""
        if which in ("all", "configured"):
            for row in self.copies.values():
                yield self._finish(row)
        if which == "configured":
            return
        with open(self.spool, encoding="utf-8", newline="") as fh:
            for line in fh:
                row = dict(zip(COPY_COLS, line.rstrip("\n").split("\t")))
                for col in INT_COLS:
                    if row[col] != "":
                        row[col] = int(row[col])
                yield row
        yield from self._genespace_only_rows()

    def _other_species_rows(self):
        c, H, focus = self.cfg, self.hogs, self.focus
        configured = {g["species"] for g in c["genomes"].values()}
        idc = c.get("id_map_columns", {})
        c_sp, c_pid, c_tid, c_set = idc.get("species", "species"), idc.get("protein", "id_v4"), idc.get("transcript", "default_id"), idc.get("set", "set")
        gi = -1
        for r in U.read_tsv(c["id_map"]):
            sp = r[c_sp]
            if sp not in self.tree.leaves:
                continue
            gi += 1                                          # the gene integers follow the ID map (HogSet.preassign)
            if sp in configured:
                continue
            if H.genes[gi] != r[c_pid]:
                raise ValueError("the ID map changed while the build ran, or it lists a protein twice: %s {data version}" % r[c_pid])
            code = "".join(ch for ch in r[c_pid].split("_")[0] if ch.isalnum()) or "".join(ch for ch in sp if ch.isalnum())
            src, proj = self.sp_info.get(sp, ("", "not stated"))
            row = dict(copy_id="%s:%s" % (code, r[c_pid]), genome=code, species=sp, haplotype="not stated (one assembly per species in the HOG run)",
                       assembly="not stated (assembly behind the proteome of the HOG run)", phase_status="not audited",
                       gene_id=r[c_pid], protein_id=r[c_pid], transcript_id=r[c_tid], protein_set=r.get(c_set, ""), n_proteins=1, annotation_source=src,
                       annotation_is_projection=proj, gene_biotype="protein_coding", contig="not assessed", strand="not assessed",
                       coordinate_source="not assessed: no coordinate table given for this genome", evidence_kind=EVIDENCE_KIND, _hogs=set())
            self._hog_columns(row, [gi], sp)
            for col in ("genespace_genome", "genespace_id", "genespace_crosswalk", "pg_ref_id", "pg_ref_flag", "syn_ref_chr", "syn_ref_ord",
                        "pg_alt_id", "pg_alt_flag", "syn_alt_chr", "syn_alt_ord"):
                row[col] = W_NO_GS
            row.update(slot_id=W_NO_SLOT, slot_occupancy="not assessed", slot_alt_frame_agrees="not assessed", state=NOT_TESTABLE,
                       reason="genome not in the GENESPACE run: HOG columns only" + ("; annotation is a projection of another species' proteome" if proj == "yes" else ""))
            yield self._finish(row)

    def _genespace_only_rows(self):
        for (gsg, gid), o in self.gs_only.items():
            code = "gs" + "".join(ch for ch in gsg if ch.isalnum())
            w = "not assessed: gene-model set of the GENESPACE run, no id crosswalk to the HOG run"
            pa = o.get("pg_alt", [])
            row = dict(copy_id="%s:%s" % (code, gid), genome=code, species=gsg, haplotype="not stated", assembly="not stated (genome of the GENESPACE run)",
                       phase_status="not audited", gene_id=gid, protein_id=w, transcript_id=w, protein_set=w,
                       n_proteins=0, annotation_source="gene models of the GENESPACE run", annotation_is_projection="not stated", gene_biotype="protein_coding",
                       contig=o["chr"], start0=o["start"], end=o["end"], strand="not assessed", coordinate_source="GENESPACE pangenes table",
                       orthogroup_run_hogs=w, hog_focus=w, hog_path=w, genespace_genome=gsg, genespace_id=gid, genespace_crosswalk="none: not crosswalked",
                       pg_ref_id="; ".join(p[0] for p in o["pg"]), pg_ref_flag="; ".join(p[1] for p in o["pg"]), syn_ref_chr="; ".join(p[2] for p in o["pg"]),
                       syn_ref_ord="; ".join(p[3] for p in o["pg"]),
                       pg_alt_id="; ".join(p[0] for p in pa) or "none: no pangene entry in this frame", pg_alt_flag="; ".join(p[1] for p in pa) or "none",
                       syn_alt_chr="; ".join(p[2] for p in pa) or "none", syn_alt_ord="; ".join(p[3] for p in pa) or "none",
                       slot_id=W_NO_SLOT, slot_occupancy="not assessed", slot_alt_frame_agrees="not assessed", state=NOT_TESTABLE,
                       reason="gene-model set of the GENESPACE run has no id crosswalk to the HOG run: pangene columns only", evidence_kind=EVIDENCE_KIND)
            yield self._finish(row)

    def slot_rows(self):
        H, focus = self.hogs, self.focus
        pg_hogs = {}
        for (h, pg) in self.slots:
            pg_hogs.setdefault(pg, set()).add(h)
        genomes = sorted(self.cfg["genomes"])
        for key in sorted(self.slots, key=lambda k: (H.hog_ids[focus][k[0]], k[1])):
            mem = sorted(self.slots[key])
            occ = {}
            for m in mem:
                occ[self.copies[m]["genome"]] = occ.get(self.copies[m]["genome"], 0) + 1
            first = self.copies[mem[0]]["_pg"]["ref"][0]
            pm = self.pg_members.get(key[1], {})
            yield dict(slot_id=self.slot_id(key), hog_focus=H.hog_ids[focus][key[0]], orthogroup_run_hogs=H.hog_og[focus][key[0]], pg_ref_id=key[1],
                       syn_ref_chr=first[2], syn_ref_ord=first[3], n_copies=len(mem), occupancy="; ".join("%s %d" % (g, occ.get(g, 0)) for g in genomes),
                       n_genomes_with_one_copy=sum(1 for g in genomes if occ.get(g) == 1),
                       pangene_members_by_genome="; ".join("%s %d" % (g, n) for g, n in sorted(pm.items())), pangene_n_focus_hogs=len(pg_hogs[key[1]]),
                       members="; ".join(mem), evidence_kind=EVIDENCE_KIND)

    def hog_rows(self):
        H, focus = self.hogs, self.focus
        # nodes above the focus node, root first
        uppers = [n for n in self.tree.path(self.cfg["focus_species"][0]) if n in H.node_hog and self.tree.species[n] > self.tree.species[focus]]
        nslots = {}
        for (h, _pg) in self.slots:
            nslots[h] = nslots.get(h, 0) + 1
        in_parent = {}                                       # (upper node, parent hog id) -> n focus HOGs
        parents = []
        for h in range(len(H.hog_ids[focus])):
            ps = {u: H.parents_of(focus, h, u) for u in uppers}
            parents.append(ps)
            for u, ids in ps.items():
                for i in ids:
                    in_parent[(u, i)] = in_parent.get((u, i), 0) + 1
        idx = {u: {hid: i for i, hid in enumerate(H.hog_ids[u])} for u in uppers}
        inside = self.tree.species[focus]
        for h, hid in enumerate(H.hog_ids[focus]):
            sc = H.species_counts(focus, h)
            ps = parents[h]
            outc, npar = [], []
            for u in uppers[::-1]:
                for pid in ps[u]:
                    oc = {sp: n for sp, n in H.species_counts(u, idx[u][pid]).items() if sp not in inside}
                    outc.append("%s: %s" % (pid, ", ".join("%s %d" % kv for kv in sorted(oc.items())) or "no copy of a species outside the clade found"))
                    npar.append("%s: %d" % (pid, in_parent[(u, pid)]))
            yield dict(hog_focus=hid, orthogroup_run_hogs=H.hog_og[focus][h], n_copies=sum(sc.values()), n_species=len(sc),
                       species_counts="; ".join("%s %d" % kv for kv in sorted(sc.items())),
                       parent_hogs="; ".join(",".join(ps[u]) or ("%s.none" % u) for u in uppers[::-1]),
                       outgroup_counts_by_node=" | ".join(outc) or "none: no HOG above %s holds this group" % focus,
                       n_focus_hogs_in_parent="; ".join(npar) or "not assessed", n_slots=nslots.get(h, 0))

    # ------------------------------------------------------------------------------------------------ write
    def provenance(self, step):
        return dict(contract=CONTRACT, written_by=NAME, tool="HOGweave multispecies module", tool_version=VERSION, step=step, coordinates=COORDINATES,
                    created=datetime.datetime.now().isoformat(timespec="seconds"), focus_node=self.focus,
                    focus_node_species=sorted(self.tree.species[self.focus]), evidence_kind=EVIDENCE_KIND,
                    inputs=[dict(role=r, path=p.replace("\\", "/")) for r, p in self.inputs])

    def write(self, out_dir):
        os.makedirs(out_dir, exist_ok=True)
        head = ["%s %s (%s); focus node %s = MRCA of %s" % (NAME, VERSION, DATE, self.focus, ", ".join(self.cfg["focus_species"])),
                "coordinates %s; a slot is a correspondence candidate (evidence kind %s), not a HOG scheme; 'not found' is never 'absent'; no gain or loss is stated"
                % (COORDINATES, EVIDENCE_KIND)]
        db_path = os.path.join(out_dir, "correspondence.sqlite")
        if os.path.exists(db_path + ".part"):
            os.remove(db_path + ".part")
        db = sqlite3.connect(db_path + ".part")
        # the database is written to a .part file and renamed at the end: no journal and no sync are needed while it is built
        db.execute("PRAGMA journal_mode = OFF"); db.execute("PRAGMA synchronous = OFF"); db.execute("PRAGMA cache_size = -65536")
        db.execute("CREATE TABLE copies (%s)" % ", ".join('"%s" %s' % (col, "INTEGER" if col in INT_COLS else "TEXT") for col in COPY_COLS))
        states, by_genome, done = {}, {}, [0]

        def rows(which):
            batch = []
            for r in self.iter_rows(which):
                states[r["state"]] = states.get(r["state"], 0) + 1
                g = by_genome.setdefault(r["genome"], {})
                g[r["state"]] = g.get(r["state"], 0) + 1
                batch.append([r.get(col) if (col in INT_COLS and r.get(col, "") != "") else (None if col in INT_COLS else U.cell(r.get(col, ""))) for col in COPY_COLS])
                if len(batch) >= 20000:
                    db.executemany("INSERT INTO copies VALUES (%s)" % ",".join("?" * len(COPY_COLS)), batch); batch.clear()
                    done[0] += 20000
                    if done[0] % 100000 == 0:
                        self.log("  %d copy rows written" % done[0])
                yield r
            if batch:
                db.executemany("INSERT INTO copies VALUES (%s)" % ",".join("?" * len(COPY_COLS)), batch)

        what = "copy -> HOG at the focus node and along the species-tree path -> pangene entry and syntenic position -> slot, with state and reason"
        n = U.write_tsv(os.path.join(out_dir, "copy_correspondence.tsv"), rows("configured"), COPY_COLS,
                        head + ["one row per copy of the configured genomes (%s): %s" % (", ".join(sorted(self.cfg["genomes"])), what),
                                "the copies of the other genomes are in copy_correspondence_other_genomes.tsv; correspondence.sqlite holds both"],
                        self.provenance("copy_correspondence"), maturity="copy_correspondence.tsv")
        n_other = U.write_tsv(os.path.join(out_dir, "copy_correspondence_other_genomes.tsv"), rows("other"), COPY_COLS,
                              head + ["one row per copy of the other species of the HOG run (HOG columns only) and per gene model known to GENESPACE only (pangene columns only): " + what],
                              self.provenance("copy_correspondence_other_genomes"), maturity="copy_correspondence_other_genomes.tsv")
        for col in ("copy_id", "gene_id", "slot_id", "hog_focus", "pg_ref_id", "genespace_id", "state"):
            db.execute('CREATE INDEX ix_%s ON copies ("%s")' % (col, col))
        db.execute('CREATE INDEX ix_pos ON copies (contig, start0, "end")')
        db.execute("CREATE TABLE meta (key TEXT, value TEXT)")
        from . import maturity as MT
        db.executemany("INSERT INTO meta VALUES (?, ?)", [("maturity", MT.label("correspondence.sqlite")), ("module", NAME), ("version", VERSION), ("focus_node", self.focus), ("coordinates", COORDINATES),
                                                          ("reference_frame", self.ref_key), ("evidence_kind", EVIDENCE_KIND)])
        db.commit(); db.close()
        os.replace(db_path + ".part", db_path)
        ns = U.write_tsv(os.path.join(out_dir, "slots.tsv"), self.slot_rows(), SLOT_COLS,
                         head + ["one row per slot = HOG at the focus node x pangene entry of the reference frame"], self.provenance("slots"), maturity="slots.tsv")
        nh = U.write_tsv(os.path.join(out_dir, "hog_focus.tsv"), self.hog_rows(), HOG_COLS,
                         head + ["one row per HOG at the focus node; parent HOGs and the copies of species outside the clade are read from the HOG tables of the nodes above"],
                         self.provenance("hog_focus"), maturity="hog_focus.tsv")
        U.write_tsv(os.path.join(out_dir, "genespace_crosswalk_rejected.tsv"), self.rejects, REJECT_COLS,
                    head + ["GENESPACE ids of the reference frame that the crosswalk refused, with the reason"], self.provenance("crosswalk"), maturity="genespace_crosswalk_rejected.tsv")
        U.write_tsv(os.path.join(out_dir, "hog_table_problems.tsv"), [dict(node=a, hog=b, gene=cc, problem=d) for a, b, cc, d in self.hogs.problems],
                    ["node", "hog", "gene", "problem"], head)
        U.write_tsv(os.path.join(out_dir, "proteins_without_gene.tsv"), [dict(genome=a, protein_id=b, transcript_id=cc) for a, b, cc in self.unresolved],
                    ["genome", "protein_id", "transcript_id"], head + ["proteins of the HOG run whose transcript id names no gene of the GFF3 {definition}"])
        self.counts = dict(copies=n, copies_other_genomes=n_other, slots=ns, hogs_at_focus=nh, states=states, states_by_genome=by_genome, genespace_ids_rejected=len(self.rejects),
                           proteins_without_gene=len(self.unresolved), gene_ids_twice_in_gff=len(self.gene_twice), hog_table_problems=len(self.hogs.problems))
        info = self.provenance("run_info")
        info["counts"] = self.counts
        info["config"] = self.cfg
        info["outputs"] = {f: U.md5_file(os.path.join(out_dir, f)) for f in sorted(os.listdir(out_dir)) if f.endswith((".tsv", ".sqlite"))}
        import json
        with open(os.path.join(out_dir, "run_info.json"), "w", encoding="utf-8", newline="\n") as fh:
            json.dump(info, fh, indent=1, ensure_ascii=False, sort_keys=True)
        return self.counts
