"""GENESPACE pangene tables (existing run; this module never starts GENESPACE) and the identifier crosswalk.

pangenes file of one reference genome: ofID pgID interpChr interpOrd pgRepID genome og flag id chr start end ord
(start is 0-based, end is the closed end = half-open end, as in the GENESPACE bed files).

Crosswalk rule (author decision AD015): a GENESPACE id is accepted only if, after removing the genome prefix, it names one
gene of the catalogue AND the coordinates agree; every other id is rejected and listed with the reason.
GENESPACE replaces some characters of a gene id (':' and '/' become '_'). Such an id is accepted only through the same
replacement applied to the annotation ids, when exactly one gene gives that normalised id and the coordinates agree."""
import os
import re
from . import util as U

PG_COLS = ["ofID", "pgID", "interpChr", "interpOrd", "pgRepID", "genome", "og", "flag", "id", "chr", "start", "end", "ord"]


def num(text):
    """integer cell; R writes round numbers in scientific notation (3e+05)"""
    try:
        return int(text)
    except ValueError:
        v = float(text)
        if v != int(v):
            raise ValueError("not an integer coordinate: %r" % text)
        return int(v)


def read_pangenes(path):
    """yields the rows as dicts (cells as text); the table is streamed, never held"""
    first = True
    for r in U.read_tsv(path):
        if first and any(c not in r for c in PG_COLS):
            raise ValueError("%s: not a GENESPACE pangenes table (columns %s expected)" % (path, PG_COLS))
        first = False
        yield r


def pangenes_path(pangenes_dir, genome):
    for name in (genome + "_pangenes.txt.gz", genome + "_pangenes.txt"):
        p = os.path.join(pangenes_dir, name)
        if os.path.exists(p):
            return p
    raise FileNotFoundError("no pangenes table of reference %s in %s {missing runtime dependency}" % (genome, pangenes_dir))


_NOT_KEPT = re.compile(r"[^A-Za-z0-9._-]")


def normalise(gene_id):
    """the character replacement seen in GENESPACE ids: every character outside A-Z a-z 0-9 . _ - becomes '_'"""
    return _NOT_KEPT.sub("_", gene_id)


def crosswalk(gs_rows, prefix, genes, min_reciprocal_overlap=0.9):
    """GENESPACE ids of one genome -> gene ids of the catalogue.

    gs_rows: iterable of (gs_id, chr, start0, end); genes: gene id -> (contig, start0, end, strand)
    -> (accepted: gs_id -> (gene id, 'exact' | 'overlap' | 'normalised id, exact' | 'normalised id, overlap'), rejected: [(gs_id, reason)])"""
    seen, accepted, rejected = {}, {}, []
    norm = {}                                               # normalised id -> gene ids whose id changes under the replacement
    for gid in genes:
        n = normalise(gid)
        if n != gid:
            norm.setdefault(n, []).append(gid)
    for gs_id, chrom, s, e in gs_rows:
        if gs_id in seen:
            if seen[gs_id] != (chrom, s, e):
                rejected.append((gs_id, "one GENESPACE id with two coordinate records {definition}"))
                accepted.pop(gs_id, None)
            continue
        seen[gs_id] = (chrom, s, e)
        if not gs_id.startswith(prefix):
            rejected.append((gs_id, "id does not start with the genome prefix %s" % prefix)); continue
        gene = gs_id[len(prefix):]
        g = genes.get(gene)
        how = ""
        if g is None:
            cand = norm.get(gene, [])
            if len(cand) > 1:
                rejected.append((gs_id, "ambiguous: %d annotation ids give the normalised id %s (%s)" % (len(cand), gene, ", ".join(sorted(cand))))); continue
            if not cand:
                rejected.append((gs_id, "no gene %s in the annotation of this genome, also after character normalisation (another gene-model set)" % gene)); continue
            gene, how = cand[0], "normalised id, "
            g = genes[gene]
        elif gene in norm:
            rejected.append((gs_id, "ambiguous: the id %s is an annotation id and also the normalised form of %s" % (gene, ", ".join(sorted(norm[gene]))))); continue
        if g[0] != chrom:
            rejected.append((gs_id, "contig differs: GENESPACE %s, annotation %s" % (chrom, g[0]))); continue
        if (g[1], g[2]) == (s, e):
            accepted[gs_id] = (gene, how + "exact")
            continue
        ov = U.overlap(g[1], g[2], s, e)
        if ov and ov / (g[2] - g[1]) >= min_reciprocal_overlap and ov / (e - s) >= min_reciprocal_overlap:
            accepted[gs_id] = (gene, how + "overlap")
        else:
            rejected.append((gs_id, "coordinates differ: GENESPACE [%d, %d), annotation [%d, %d)" % (s, e, g[1], g[2])))
    # two GENESPACE ids for one gene = ambiguous: both rejected
    by_gene = {}
    for k, (gene, _how) in accepted.items():
        by_gene.setdefault(gene, []).append(k)
    for gene, ks in by_gene.items():
        if len(ks) > 1:
            for k in ks:
                del accepted[k]
                rejected.append((k, "ambiguous: %d GENESPACE ids map to gene %s" % (len(ks), gene)))
    return accepted, rejected
