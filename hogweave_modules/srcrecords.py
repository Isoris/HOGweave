"""Source records of every copy: `hogweave export source-records`.

Why {definition}: gfcgraph builds a copy from all evidence records that describe one physical gene (LiftOn gene model, BRAKER3
model, pseudogene record, alignment window, candidate row) and gives the copy the OUTER ENVELOPE of them (gfcgraph.copies._Prov).
The engine keeps every record with its own coordinates (gfcgraph.build.evidence_table), but the B4 tables and tables/copies.tsv
carry the envelope and the names of the sources only. A reader of copies.tsv can therefore not see that a copy is wider than its
gene model, nor which record made it wider.

This command is ADDITIVE. copies.tsv is read and never written (other tools pin its md5). It writes beside it:
  copy_source_records.tsv      one row per copy and source record, with the original coordinates of the record
  copy_intervals.tsv           one row per row of copies.tsv: stored interval, interval of the gene model, basis, who set each end
  models_joining_copies.tsv    records whose coding blocks fall in the gene models of two or more loci (for review; nothing is split).
                               Loci = the gene models of the rebuilt catalogues, also those the copy table does not hold, and, with
                               --annotation, every other gene of the annotation, with or without a row in copies.tsv
  rebuilt_not_in_copies.tsv    copies of the rebuild that the copy table does not hold (listed with their records, never added)
  CHECKS.tsv, EXPORT_MANIFEST.tsv

How: the family catalogue is rebuilt in memory by the gfcgraph code of this repository from the family input folder. A record is
attached to a copy ONLY when the rebuilt copy has the same id, contig, interval and strand as the row of copies.tsv; any other row
gets a state in words and the command fails its check. A unit without any row in the copy table, and a run that attaches nothing, fail too.
Nothing is overwritten: a folder that already holds one of the files above is refused. Ids are matched within one haplotype, never by gene name or symbol.

Coordinates: copies.tsv and the GFF files are 1-based closed; every table written here is 0-based half-open."""
import bisect
import collections
import hashlib
import importlib
import os
import re
import sys

from . import contract as K
from . import maturity as MT
from .plugin import check_row, CHECK_COLS

STEP = "source-records"
MODEL_SOURCE = "lifton"                       # source of the gene models of record (first of settings.id_anchor_order)
NOT_KEPT = "not assessed: source records are kept for the copies of a family unit only; this row comes from the catalogue membership table"
REBUILD_DIFFERS = "not assessed: the rebuilt catalogue does not hold this copy with the same contig, interval and strand"
NO_INPUTS = "not assessed: no family input folder was given for this unit"
NO_CORE = "not assessed: the rebuilt catalogue gives this copy no core record"
NO_MODEL = "none: no gene model"
NO_CANDIDATE = "no candidate record of the family input maps to it, and the copy table holds only copies with one {definition}"
BASIS_EQUAL = "equal to the gene model"
BASIS_WIDER = "envelope of several records, wider than the gene model"
BASIS_OTHER = "differs from the gene model, not an envelope of it"
BASIS_ONE = "one record, no gene model"
BASIS_MANY = "envelope of several records, no gene model"
WHOLE_GENE = "all transcripts of the gene are in this copy"
PART_GENE = "part of the gene: other transcripts of the same gene id are placed elsewhere, in %s"
REVIEW = "for review: a merged annotation or a transcript that joins the genes; not resolved here"

RECORD_COLS = ["copy_id", "haplotype", "source", "kind", "source_record_id", "source_gene_id", "role", "contig", "start0", "end", "strand", "coding_bp",
               "sets_copy_start", "sets_copy_end", "source_file", "source_file_md5"]
INTERVAL_COLS = ["copy_id", "haplotype", "contig", "start0", "end", "strand", "family_unit", "gene_model_id", "gene_model_start0", "gene_model_end", "gene_model_strand",
                 "gene_model_from", "gene_model_scope", "interval_basis", "extension_low_bp", "extension_high_bp", "low_end_set_by", "high_end_set_by", "n_core_records", "n_linked_records",
                 "overlaps_only_through_extension", "n_overlaps_only_through_extension", "models_joining_this_copy", "source_records_state", "source_table"]
JOIN_COLS = ["source", "source_record_id", "source_gene_id", "haplotype", "contig", "start0", "end", "strand", "assigned_to_copy", "role", "n_copies", "n_in_copy_table", "copies", "coding_overlap_bp",
             "share_of_copy_coding", "state"]
EXTRA_COLS = ["copy_id", "haplotype", "contig", "start0", "end", "strand", "unit", "copy_class", "excluded", "n_core_records", "core_records", "gene_ids", "coding_bp", "n_candidate_records", "reason"]
OUTPUTS = ["copy_source_records.tsv", "copy_intervals.tsv", "models_joining_copies.tsv", "rebuilt_not_in_copies.tsv", "CHECKS.tsv", "EXPORT_MANIFEST.tsv"]
COPY_COLS = ["copy_id", "gene_id", "haplotype", "chromosome", "start", "end", "strand", "family_unit", "has_gene_model", "source_table"]      # columns of the copy table this command reads
NOT_IN_TABLE = " (not in the copy table)"


# ------------------------------------------------------------------ intervals
def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def overlap_bp(a, b):
    """bp shared by two lists of disjoint sorted half-open intervals"""
    i = j = t = 0
    while i < len(a) and j < len(b):
        t += max(0, min(a[i][1], b[j][1]) - max(a[i][0], b[j][0]))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return t


def strands_ok(a, b):
    """'.' (not recorded) is compatible with both strands, as in gfcgraph"""
    return a not in "+-" or b not in "+-" or a == b


# ------------------------------------------------------------------ records of a built graph
def records_of_graph(graph, evidence_rows, blocks=None):
    """graph + gfcgraph.build.evidence_table(graph) -> {copy id: [record]} in 0-based half-open coordinates.
    blocks: {(haplotype, source, record id): [(start0, end)]} = coding blocks; a record that is not in it has none on file."""
    blocks = blocks or {}
    out = collections.defaultdict(list)
    for e in evidence_rows:
        s, en = K.check_interval(*K.from_1based_closed(e["start"], e["end"]), what=e["evidence_id"])
        rec = dict(haplotype=e["hap"], source=e["source"], kind=e["kind"], source_record_id=e["source_id"], source_gene_id=e["parent"] or "none", contig=e["chrom"], start0=s, end=en,
                   strand=e["strand"], coding_bp=int(e["cds_bp"]) if e["cds_bp"] else "none: no coding blocks in the record", blocks=merge(blocks.get((e["hap"], e["source"], e["source_id"]), [])))
        for c in e["copy_ids"]:
            out[c].append(dict(rec, copy_id=c, role=role_for(graph, e["evidence_id"], c)))
    for v in out.values():
        v.sort(key=lambda r: (r["role"] != "core", r["start0"], r["end"], r["source"], r["source_record_id"]))
    return dict(out)


def role_for(graph, evidence_id, copy_id):
    """role of THIS record for THIS copy (a record can be core of one copy and linked to another)"""
    if copy_id in graph.targets(evidence_id, "evidence_of"):
        return "core"
    roles = sorted({e["role"] for e in graph.edges_of("alt_model_of", src=evidence_id) if e["dst"] == copy_id})
    return "; ".join(roles) or "linked"


def label(r):
    return "%s %s" % (r["source"], r["source_gene_id"] if r["source_gene_id"] != "none" else r["source_record_id"])


# ------------------------------------------------------------------ one row per copy
def describe(copy, records, annotation=None):
    """interval row of one copy. copy: a row of copies.tsv; records: the records attached to it, or a state text;
    annotation: {(haplotype, gene id): [(contig, start0, end, strand)]} of the annotation GFF3, used only for copies without attached records"""
    s, e = K.check_interval(*K.from_1based_closed(copy["start"], copy["end"]), what=copy["copy_id"])
    row = dict(copy_id=copy["copy_id"], haplotype=copy["haplotype"], contig=copy["chromosome"], start0=s, end=e, strand=copy["strand"], family_unit=copy.get("family_unit", ""),
               source_table=copy.get("source_table", ""), overlaps_only_through_extension="none", n_overlaps_only_through_extension=0, models_joining_this_copy="none")
    attached = not isinstance(records, str)
    core = [r for r in records if r["role"] == "core"] if attached else []
    model = None
    if attached:
        row.update(source_records_state="attached", n_core_records=len(core), n_linked_records=len(records) - len(core))
        ms = [r for r in core if r["kind"] == "gene_model" and r["source"] == MODEL_SOURCE]
        genes = sorted({r["source_gene_id"] for r in ms})
        if len(genes) > 1:
            model = "not assessed: the copy holds %d gene models (%s)" % (len(genes), ", ".join(genes))
        elif ms:
            st = {r["strand"] for r in ms}
            model = (genes[0], min(r["start0"] for r in ms), max(r["end"] for r in ms), st.pop() if len(st) == 1 else ".")
            row["gene_model_from"] = "source records"
    else:
        row.update(source_records_state=records, n_core_records="not assessed", n_linked_records="not assessed")
        if copy.get("has_gene_model") == "yes":
            hit = (annotation or {}).get((copy["haplotype"], copy["gene_id"]), [])
            if annotation is None:
                model = "not assessed: no annotation GFF3 given"
            elif len(hit) != 1:
                model = "not assessed: the gene id has %d gene lines in the annotation GFF3" % len(hit)
            elif hit[0][0] != copy["chromosome"]:
                model = "not assessed: the gene line is on another contig"
            else:
                model = (copy["gene_id"],) + tuple(hit[0][1:])
                row["gene_model_from"] = "annotation GFF3"
    if isinstance(model, tuple):
        g, ms_, me, mst = model
        row["gene_model_scope"] = WHOLE_GENE if attached else "gene line of the annotation"
        row.update(gene_model_id=g, gene_model_start0=ms_, gene_model_end=me, gene_model_strand=mst, extension_low_bp=ms_ - s, extension_high_bp=e - me)
        row["interval_basis"] = BASIS_EQUAL if (ms_, me) == (s, e) else BASIS_WIDER if s <= ms_ and e >= me else BASIS_OTHER
    else:
        word = model or NO_MODEL
        row.update({k: word for k in ("gene_model_id", "gene_model_start0", "gene_model_end", "gene_model_strand", "gene_model_from", "gene_model_scope", "extension_low_bp", "extension_high_bp")})
        row["interval_basis"] = word if model else (BASIS_ONE if len(core) == 1 else BASIS_MANY) if attached else records
    for k, coord, at in (("low_end_set_by", "start0", s), ("high_end_set_by", "end", e)):
        row[k] = ("; ".join(sorted({label(r) for r in core if r[coord] == at})) or "no core record ends here") if attached else "not assessed"
    return row


def mark_extension_overlaps(rows):
    """pairs of copies whose stored intervals overlap while the intervals of their gene models do not -> list of pairs; fills the two columns"""
    by = collections.defaultdict(list)
    for r in rows:
        if isinstance(r["gene_model_start0"], int):
            by[(r["haplotype"], r["contig"])].append(r)
    pairs, seen = [], collections.defaultdict(list)
    for v in by.values():
        v.sort(key=lambda r: (r["start0"], r["end"], r["copy_id"]))
        active = []
        for r in v:
            active = [a for a in active if a["end"] > r["start0"]]
            for a in active:
                if min(a["gene_model_end"], r["gene_model_end"]) <= max(a["gene_model_start0"], r["gene_model_start0"]):
                    pairs.append((a["copy_id"], r["copy_id"])); seen[a["copy_id"]].append(r["copy_id"]); seen[r["copy_id"]].append(a["copy_id"])
            active.append(r)
    for r in rows:
        if not isinstance(r["gene_model_start0"], int):
            r["overlaps_only_through_extension"] = r["n_overlaps_only_through_extension"] = "not assessed: no interval of a gene model"
        elif seen.get(r["copy_id"]):
            r["overlaps_only_through_extension"] = "; ".join(sorted(seen[r["copy_id"]])); r["n_overlaps_only_through_extension"] = len(seen[r["copy_id"]])
    return pairs


def coding_loci(records, coding=None, in_table=()):
    """gene-model loci the records are compared with: {(haplotype, contig): [(start0, end, name, blocks, strand)]}.
    records: {copy id: [record]} of the rebuilt catalogues; coding: {(haplotype, gene id): [(contig, strand, blocks)]} of the annotation
    (annotation_coding), used for the genes that no rebuilt copy holds. A name outside the copy table says so."""
    out, held, table = collections.defaultdict(list), set(), set(in_table)
    for cid, recs in records.items():
        ms = [r for r in recs if r["role"] == "core" and r["kind"] == "gene_model" and r["source"] == MODEL_SOURCE and r["blocks"]]
        held |= {(r["haplotype"], r["source_gene_id"]) for r in ms}
        if ms:
            b = merge([x for r in ms for x in r["blocks"]]); st = {r["strand"] for r in ms}
            out[(ms[0]["haplotype"], ms[0]["contig"])].append((b[0][0], b[-1][1], cid if cid in table else cid + NOT_IN_TABLE, b, st.pop() if len(st) == 1 else "."))
    for (hap, gene), places in (coding or {}).items():
        if (hap, gene) in held:
            continue
        name = hap + ":" + gene
        for contig, strand, b in places:
            out[(hap, contig)].append((b[0][0], b[-1][1], name if name in table else name + NOT_IN_TABLE, b, strand))
    for v in out.values():
        v.sort(key=lambda t: t[:3])
    return dict(out)


def joining_models(records, loci):
    """records (not gene models of record) whose coding blocks overlap the coding blocks of >= 2 loci (coding_loci).
    Every overlap of 1 bp or more counts; the bp and the share are written so that a reader can judge. No threshold, no decision."""
    longest = {k: max(t[1] - t[0] for t in v) for k, v in loci.items()}
    assigned = collections.defaultdict(set)
    for c, recs in records.items():
        for x in recs:
            assigned[(x["haplotype"], x["source"], x["source_record_id"])].add((c, x["role"]))
    out, done = [], set()
    for cid in sorted(records):
        for r in records[cid]:
            key = (r["haplotype"], r["source"], r["source_record_id"])
            if not r["blocks"] or (r["kind"] == "gene_model" and r["source"] == MODEL_SOURCE) or key in done:
                continue
            done.add(key)
            at = (r["haplotype"], r["contig"])
            v = loci.get(at, [])
            lo, hi = r["blocks"][0][0], r["blocks"][-1][1]
            hits = []
            for t in v[bisect.bisect_left(v, (lo - longest.get(at, 0),)):]:
                if t[0] >= hi:
                    break
                bp = overlap_bp(r["blocks"], t[3]) if strands_ok(r["strand"], t[4]) else 0
                if bp:
                    hits.append((t[2], bp, bp / sum(e - s for s, e in t[3])))
            if len(hits) > 1:
                asg = sorted(assigned[key])
                out.append(dict(r, assigned_to_copy="; ".join(a for a, _ in asg), role="; ".join(b for _, b in asg), n_copies=len(hits),
                                n_in_copy_table=sum(not h[0].endswith(NOT_IN_TABLE) for h in hits), copies="; ".join(h[0] for h in hits),
                                coding_overlap_bp="; ".join(str(h[1]) for h in hits), share_of_copy_coding="; ".join("%.3f" % h[2] for h in hits), state=REVIEW))
    return out


# ------------------------------------------------------------------ inputs
def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def file_of(source, hap):
    """the file of the family input folder that holds the coordinates of a record (validation/b2_family_repertoire.build_family)"""
    return {"lifton": hap + ".lifton.cut.gff3", "braker3": hap + ".braker3.cut.gff3", "wl06_h1": "WL06_H1_missed_copies.cut.tsv"}.get(source, "L13_candidates.cut.tsv")


def engine_dir():
    return os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "lanes", "L08_copy_catalogue_hog_graph", "code")


def candidate_copies(graph, crec):
    """{copy id: candidate records of the family input that map to it}, by the rule of b2_family_repertoire.run_family (candidate
    record -> physical copy). The B4 tables, and so copies.tsv, hold the copies with at least one."""
    n = collections.Counter()
    for c in crec:
        if c["gene_id"]:
            cid = graph.resolve(c["hap"], c["gene_id"])
        else:
            src = "lifton_pseudogene" if c["row"].get("copy_kind") == "pseudogene record" else "wl06_h1" if c["record"].startswith("H1|") else "candidate"
            ev = "EV|%s|%s|%s" % (c["hap"], src, c["record"])
            core = graph.targets(ev, "evidence_of") if ev in graph.nodes else []
            cid = core[0] if core else ""
        if cid:
            n[cid] += 1
    return n


def rebuild(family, folder, engine=""):
    """the catalogue of one family unit, built by gfcgraph in memory -> (copies {id: row}, records {id: [record]}, version, digest)"""
    code = os.path.abspath(engine or engine_dir())
    for p in (os.path.join(code, "validation"), code):
        if p not in sys.path:
            sys.path.insert(0, p)
    B2 = importlib.import_module("b2_family_repertoire")
    G = importlib.import_module("gfcgraph")
    GB = importlib.import_module("gfcgraph.build")            # `gfcgraph.build` as an attribute is a function of the same name
    if os.path.normcase(os.path.abspath(os.path.dirname(os.path.dirname(G.__file__)))) != os.path.normcase(code):
        raise SystemExit("gfcgraph was already loaded from another folder: %s" % os.path.dirname(G.__file__))
    if family not in B2.FAMILIES:
        raise SystemExit("family %s has no definition file in %s" % (family, os.path.join(code, "families")))
    graph, crec, _ = B2.build_family(family, folder)
    blocks = {}
    for hap in ("Gar", "Mac"):
        for src, kind in (("lifton", "gene_model"), ("braker3", "de_novo_model")):
            for r in G.load_gff_models(os.path.join(folder, file_of(src, hap)), hap, src, kind):
                blocks[(hap, src, r.source_id)] = [K.from_1based_closed(*b) for b in r.blocks]
    copies = {r["copy_id"]: dict(r) for r in GB.copies_table(graph)}
    mapped = candidate_copies(graph, crec)
    for cid, r in copies.items():
        r["n_candidate_records"] = mapped.get(cid, 0)
    recs = records_of_graph(graph, GB.evidence_table(graph), blocks)
    ver = importlib.import_module("gfcgraph.version").__version__
    return copies, recs, ver, graph.digest()[:16]


_ID = re.compile(r"(?:^|;)\s*ID=([^;]+)")


def annotation_genes(paths):
    """{haplotype: GFF3} -> {(haplotype, gene id): [(contig, start0, end, strand)]}; gene lines only, 'gene-' prefix of the ID removed"""
    out = collections.defaultdict(list)
    for hap, p in paths.items():
        with open(p, encoding="utf-8-sig") as fh:
            for line in fh:
                f = line.rstrip("\r\n").split("\t")
                if len(f) < 9 or f[2] not in ("gene", "pseudogene"):
                    continue
                m = _ID.search(f[8])
                if m:
                    g = m.group(1).strip()
                    out[(hap, g[5:] if g.startswith("gene-") else g)].append((f[0],) + K.from_1based_closed(f[3], f[4]) + (f[6],))
    return dict(out)


_PARENT = re.compile(r"(?:^|;)\s*Parent=([^;]+)")


def annotation_coding(paths):
    """{haplotype: GFF3} -> {(haplotype, gene id): [(contig, strand, merged CDS blocks)]}: CDS lines joined to their gene over the
    Parent ids of the file; one entry per contig and strand. A CDS line whose gene is not in the file is left out."""
    out = {}
    for hap, p in paths.items():
        parent, gene, cds = {}, {}, collections.defaultdict(list)
        with open(p, encoding="utf-8-sig") as fh:
            for line in fh:
                f = line.rstrip("\r\n").split("\t")
                if len(f) < 9:
                    continue
                i, q = _ID.search(f[8]), _PARENT.search(f[8])
                if f[2] in ("gene", "pseudogene") and i:
                    g = i.group(1).strip()
                    gene[g] = g[5:] if g.startswith("gene-") else g
                elif f[2] == "CDS" and q:
                    for x in q.group(1).split(","):
                        cds[(x.strip(), f[0], f[6])].append(K.from_1based_closed(f[3], f[4]))
                elif i and q:
                    parent[i.group(1).strip()] = q.group(1).split(",")[0].strip()
        place = collections.defaultdict(list)
        for (t, contig, strand), b in cds.items():
            g = t if t in gene else parent.get(t)
            if g in gene:
                place[(gene[g], contig, strand)].extend(b)
        for (g, contig, strand), b in sorted(place.items()):
            out.setdefault((hap, g), []).append((contig, strand, merge(b)))
    return out


# ------------------------------------------------------------------ assembly of the tables
def same_interval(stored, built):
    return (stored["chromosome"], int(stored["start"]), int(stored["end"]), stored["strand"]) == (built["chrom"], int(built["start"]), int(built["end"]), built["strand"])


def build_tables(copies, rebuilt, annotation=None, coding=None):
    """copies: rows of copies.tsv; rebuilt: {unit: (copies, records)}; annotation: annotation_genes(); coding: annotation_coding(). -> dict(records, intervals, joins, extra, checks, counts)"""
    miss = [c for c in COPY_COLS if copies and c not in copies[0]]
    if not copies or miss:
        raise SystemExit("the copy table has no rows" if not copies else "the copy table has no column %s" % ", ".join(miss))
    ids = collections.Counter(r["copy_id"] for r in copies)
    if any(n > 1 for n in ids.values()):
        raise SystemExit("the copy table lists a copy id more than once: %s" % ", ".join(sorted(c for c, n in ids.items() if n > 1)[:5]))
    attached, rows, rec_rows, failed, n_unit = {}, [], [], [], collections.Counter()
    for c in copies:
        m = re.match(r"^B4_end_to_end_(.+)$", c.get("source_table", ""))
        if not m:
            rows.append(describe(c, NOT_KEPT, annotation))
            continue
        if m.group(1) not in rebuilt:
            rows.append(describe(c, NO_INPUTS, annotation))
            continue
        n_unit[m.group(1)] += 1
        built, recs = rebuilt[m.group(1)]
        b = built.get(c["copy_id"])
        if b is None or not same_interval(c, b) or not recs.get(c["copy_id"]):
            failed.append(c["copy_id"])
            rows.append(describe(c, REBUILD_DIFFERS, annotation))
            continue
        if not any(r["role"] == "core" for r in recs[c["copy_id"]]):
            failed.append(c["copy_id"])
            rows.append(describe(c, NO_CORE, annotation))
            continue
        attached[c["copy_id"]] = recs[c["copy_id"]]
        rows.append(describe(c, recs[c["copy_id"]], annotation))
    by = {r["copy_id"]: r for r in rows}
    for cid, recs in attached.items():
        for r in recs:
            core = r["role"] == "core"
            rec_rows.append(dict(r, sets_copy_start="yes" if core and r["start0"] == by[cid]["start0"] else "no", sets_copy_end="yes" if core and r["end"] == by[cid]["end"] else "no"))
    # a gene whose transcripts the annotation places apart: gfcgraph makes one copy per place, also when the copy table holds only one of them
    places = collections.defaultdict(dict)
    for unit in rebuilt:
        for cid, recs in rebuilt[unit][1].items():
            for r in recs:
                if r["role"] == "core" and r["kind"] == "gene_model" and r["source"] == MODEL_SOURCE:
                    places[(unit, r["haplotype"], r["source_gene_id"])].setdefault(cid, []).append((r["contig"], r["start0"], r["end"]))
    whole = {}
    for c in copies:
        r = by[c["copy_id"]]
        if c["copy_id"] in attached and r["gene_model_from"] == "source records":
            pl = places[(re.match(r"^B4_end_to_end_(.+)$", c["source_table"]).group(1), r["haplotype"], r["gene_model_id"])]
            others = sorted(x for x in pl if x != c["copy_id"])
            if others:
                r["gene_model_scope"] = PART_GENE % ", ".join(o + ("" if o in ids else " (not in the copy table)") for o in others)
            iv = [x for v in pl.values() for x in v]
            whole[c["copy_id"]] = (iv[0][0], min(x[1] for x in iv), max(x[2] for x in iv)) if len({x[0] for x in iv}) == 1 else None
    pairs = mark_extension_overlaps(rows)
    everything = {}
    for unit in rebuilt:                                                    # the same gene in two units: the copy of the table first
        for cid, recs in rebuilt[unit][1].items():
            if recs and (cid not in everything or cid in attached):
                everything[cid] = attached.get(cid, recs)
    joins = joining_models(everything, coding_loci(everything, coding, ids))
    touching = collections.defaultdict(list)
    for j in joins:
        for c in j["copies"].split("; "):
            touching[c].append(label(j))
    for r in rows:
        if r["copy_id"] not in attached:
            r["models_joining_this_copy"] = "not assessed"
        elif touching.get(r["copy_id"]):
            r["models_joining_this_copy"] = "; ".join(sorted(set(touching[r["copy_id"]])))
    extra = []
    for unit in sorted(rebuilt):
        for cid, b in sorted(rebuilt[unit][0].items()):
            if cid not in ids:
                s, e = K.from_1based_closed(b["start"], b["end"])
                core = [r for r in rebuilt[unit][1].get(cid, []) if r["role"] == "core"]
                bp = sum(y - x for x, y in merge([z for r in core for z in r["blocks"]]))
                nc = b.get("n_candidate_records", "not assessed")
                why = NO_CANDIDATE if nc == 0 else "the cause is not assessed here"
                extra.append(dict(copy_id=cid, haplotype=b["hap"], contig=b["chrom"], start0=s, end=e, strand=b["strand"], unit=unit, copy_class=b["copy_class"], excluded=b["excluded"],
                                  n_core_records=len(core), core_records="; ".join("%s %s" % (r["source"], r["source_record_id"]) for r in core) or "none",
                                  gene_ids="; ".join(sorted({r["source_gene_id"] for r in core if r["kind"] == "gene_model"})) or NO_MODEL, coding_bp=bp or "none: no coding blocks in the records",
                                  n_candidate_records=nc, reason="in the rebuilt catalogue of unit %s, not in the copy table; %s" % (unit, why)))
    env = [cid for cid, recs in attached.items() if (min(r["start0"] for r in recs if r["role"] == "core"), max(r["end"] for r in recs if r["role"] == "core")) != (by[cid]["start0"], by[cid]["end"])]
    total = sum(n_unit.values())
    counts = dict(copies=len(copies), unit_copies=total, attached=len(attached), records=len(rec_rows), joins=len(joins), extension_pairs=len(pairs), rebuilt_not_in_table=len(extra),
                  by_basis=dict(collections.Counter((r["family_unit"] if r["copy_id"] in attached else "other rows") + " | " + r["interval_basis"] for r in rows)))
    checks = [check_row("one interval row per row of the copy table", "partition invariant", len(copies), len(rows)),
              check_row("copies of the units given that the rebuild returns with the same contig, interval and strand", "external known answer", total, len(attached), ", ".join(failed[:5])),
              check_row("stored interval = outer envelope of the core records", "by construction", 0, len(env), ", ".join(env[:5]))]
    if rebuilt:
        none = sorted(u for u in rebuilt if not n_unit[u])
        checks.append(check_row("units given that have rows in the copy table (source_table = B4_end_to_end_<unit>)", "partition invariant", len(rebuilt), len(rebuilt) - len(none), ", ".join(none)))
    off = sorted({"%s %s" % (r["source"], r["source_record_id"]) for v in attached.values() for r in v if r["blocks"] and r["coding_bp"] != sum(y - x for x, y in r["blocks"])})
    checks.append(check_row("records whose coding bp differ from the sum of their coding blocks", "partition invariant", 0, len(off), ", ".join(off[:5])))
    turned = sorted(r["copy_id"] for r in rows if isinstance(r["gene_model_start0"], int) and not strands_ok(r["strand"], r["gene_model_strand"]))
    checks.append(check_row("copies whose gene model lies on the other strand", "external known answer", 0, len(turned), ", ".join(turned[:5])))
    if annotation is not None:
        bad = [c for c, iv in whole.items() if [iv] != [h[:3] for h in annotation.get((by[c]["haplotype"], by[c]["gene_model_id"]), [])]]
        part = sorted(c for c in whole if by[c]["gene_model_scope"] != WHOLE_GENE)
        checks.append(check_row("gene models of the family input folder (all transcripts of the gene id) that equal the gene line of the annotation GFF3", "external known answer", len(whole), len(whole) - len(bad),
                                "; ".join(x for x in (", ".join(bad[:5]), "copies that hold a part of the gene only: %d (%s)" % (len(part), ", ".join(part[:5])) if part else "") if x) or "none"))
    return dict(records=rec_rows, intervals=rows, joins=joins, extra=extra, checks=checks, counts=counts)


def _pairs(values, what):
    out = {}
    for v in values or []:
        k, sep, p = v.partition("=")
        if not sep or not k or not p:
            raise SystemExit("%s wants <name>=<path>, not %r" % (what, v))
        if k in out:
            raise SystemExit("%s: %s is given twice" % (what, k))
        if not os.path.exists(p):
            raise SystemExit("%s: path not found: %s" % (what, p))
        out[k] = p
    return out


def cmd_source_records(a):
    row = MT.lookup("export", STEP)
    fams, gffs = _pairs(a.family_inputs, "--family-inputs"), _pairs(a.annotation, "--annotation")
    if not fams:
        raise SystemExit("--family-inputs is needed at least once: without it no source record can be attached")
    if os.path.normcase(os.path.realpath(a.out)) == os.path.dirname(os.path.normcase(os.path.realpath(a.copies))) and not a.beside_copies:
        raise SystemExit("--out is the folder of the copy table: add --beside-copies to write the new tables there (copies.tsv itself is never written)")
    real = lambda p: os.path.normcase(os.path.realpath(p))
    twice = [f for f, n in collections.Counter(real(p) for p in fams.values()).items() if n > 1]
    if twice:
        raise SystemExit("--family-inputs: one folder is given for two units: %s" % twice[0])
    there = [n for n in OUTPUTS if os.path.lexists(os.path.join(a.out, n))]
    if there:
        raise SystemExit("--out already holds %s: nothing is overwritten, choose a new folder" % ", ".join(there))
    bad = set(gffs) - {"Gar", "Mac"}
    if bad:
        raise SystemExit("--annotation: unknown haplotype %s" % ", ".join(sorted(bad)))
    MT.announce("export", STEP)
    before = md5(a.copies)
    copies = K.read_tsv(a.copies)
    if a.dry_run:
        n = collections.Counter(r["source_table"] for r in copies)
        print("plan: %d copies; units with inputs: %s" % (len(copies), ", ".join("%s (%d copies, %s)" % (f, n.get("B4_end_to_end_" + f, 0), p) for f, p in fams.items())))
        print("plan: new files in %s: copy_source_records.tsv, copy_intervals.tsv, models_joining_copies.tsv, rebuilt_not_in_copies.tsv, CHECKS.tsv, EXPORT_MANIFEST.tsv" % a.out)
        return 0
    K.memory_gate(a.min_free_mb)
    rebuilt, vers, digests, hashes = {}, {}, {}, {}
    for f, p in fams.items():
        cs, rs, vers[f], digests[f] = rebuild(f, p, a.engine)
        rebuilt[f] = (cs, rs)
        for recs in rs.values():
            for r in recs:
                fn = file_of(r["source"], r["haplotype"])
                if (f, fn) not in hashes:
                    hashes[(f, fn)] = md5(os.path.join(p, fn))
                r["source_file"], r["source_file_md5"] = f + ":" + fn, hashes[(f, fn)]
    T = build_tables(copies, rebuilt, annotation_genes(gffs) if gffs else None, annotation_coding(gffs) if gffs else None)
    prov = K.provenance("source records of the copies", module="export", inputs=[a.copies] + list(fams.values()) + list(gffs.values()),
                        parameters=dict(copies_md5=before, engine=os.path.abspath(a.engine or engine_dir()).replace("\\", "/"), join_scope="gene models of the rebuilt catalogues" + (" and every other gene of the annotation" if gffs else "; no annotation given: other genes are not assessed"), gfcgraph_version=vers, catalogue_digest=digests, family_input_md5={"%s:%s" % k: v for k, v in sorted(hashes.items())}))
    W = MT.Writer(a.out, row)
    note = ["additive: the copy table is read and not changed; `start` / `end` there are 1-based closed, here 0-based half-open"]
    out = lambda n: os.path.join(a.out, n)
    W(out("copy_source_records.tsv"), T["records"], RECORD_COLS, prov, note + ["one row per copy and source record with the ORIGINAL interval of the record; role core = the record is part of the copy, other roles = linked, not part of its interval"])
    W(out("copy_intervals.tsv"), T["intervals"], INTERVAL_COLS, prov, note + ["one row per row of the copy table; low / high = smaller / larger coordinate, not 5' / 3'; text in a number column = not assessed or no gene model, never zero"])
    W(out("models_joining_copies.tsv"), T["joins"], JOIN_COLS, prov, note + ["records whose coding blocks overlap the gene models of two or more loci by 1 bp or more; a list for review, nothing is split or merged; loci: see join_scope in the provenance line"])
    W(out("rebuilt_not_in_copies.tsv"), T["extra"], EXTRA_COLS, prov, note + ["copies of the rebuild that the copy table does not hold; listed, never added; n_candidate_records = candidate records of the family input that map to the copy"])
    checks = T["checks"] + [check_row("the copy table is unchanged (md5)", "by construction", before, md5(a.copies))]
    W(out("CHECKS.tsv"), checks, CHECK_COLS, prov)
    W.finish(prov)
    c = T["counts"]
    print("copies %(copies)d; of units with inputs %(unit_copies)d, records attached for %(attached)d (%(records)d records); pairs that overlap only through an extension %(extension_pairs)d; "
          "records joining copies %(joins)d; rebuilt copies not in the table %(rebuilt_not_in_table)d" % c)
    for k, n in sorted(c["by_basis"].items()):
        print("  %6d  %s" % (n, k))
    for x in checks:
        print("  [%s] (%s) %s: expected %s, observed %s" % (x["result"], x["check_kind"], x["check"], x["expected"], x["observed"]))
    return 1 if any(x["result"] != "pass" for x in checks) else 0


def add_commands(sub):
    r = sub.add_parser(STEP, help="original source records and gene-model interval of every copy, beside copies.tsv (additive; copies.tsv is not changed)")
    r.add_argument("--copies", required=True, help="tables/copies.tsv of a finished export (1-based closed)")
    r.add_argument("--family-inputs", action="append", metavar="UNIT=DIR", help="family input folder of a unit, e.g. TRIM=<dir>; repeat per unit")
    r.add_argument("--annotation", action="append", metavar="HAP=GFF3", help="annotation GFF3 of a haplotype (Gar=, Mac=): gene-model interval of the rows without source records, and a check of the others")
    r.add_argument("--engine", default="", help="folder with gfcgraph and validation/ (default: lane L08 of this repository)")
    r.add_argument("--out", required=True)
    r.add_argument("--beside-copies", action="store_true", help="allow --out to be the folder of the copy table")
    r.add_argument("--dry-run", action="store_true", help="print the plan and stop")
    r.add_argument("--min-free-mb", type=float, default=1200)
    r.set_defaults(func=cmd_source_records)
