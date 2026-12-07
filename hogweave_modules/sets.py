"""Variant-to-feature set files (requirement point 7): a later GWAS / QTL signal can be aggregated or decomposed by
copy, gene, protein domain, segment, cluster, tree group, HOG, orthogroup and family without new work.

  map_domains   protein domain (amino-acid positions on the protein of the model transcript) -> genomic blocks, 0-based half-open
  variant sets  variant -> every interval feature it overlaps -> every group above that feature (links.tsv)

Files written by `hogweave export sets` (one set = one feature; one annotation = one feature level):
  variant_feature.tsv            variant_id, contig, pos1, ref, alt, feature_id, feature_level, via
  set_names.tsv                  set name used in the tool files <-> contract feature id
  regenie/<level>.setlist        REGENIE --set-list   : set  chromosome  position  variant,variant,...
  regenie/annotations.tsv        REGENIE --anno-file  : variant  set  annotation (= feature level)
  regenie/masks.txt              REGENIE --mask-def   : mask  annotation
  saige/<level>.group            SAIGE-GENE+ group file: "<set> var v1 v2 ..." and "<set> anno a1 a2 ..."
  plink/<level>.set              PLINK --set / GCTA   : set name, one variant per line, END

Variant names in the tool files are <contig>:<pos>:<ref>:<alt> (the contract variant id without 'variant:'); a genotype file that
names its variants in another way needs --variant-name-column. Positions in these files are 1-based (the tools' own form).
A variant inside no feature is in no set; a group gets its variants only through its member intervals."""
import bisect
import collections
import gzip
import json
import os
import re

from . import contract as K
from . import maturity as MT
from . import transcripts as TX
from .exports import parents_map, ancestors

VF_COLS = ["variant_id", "contig", "pos1", "ref", "alt", "feature_id", "feature_level", "via"]
NAME_COLS = ["set_name", "feature_id", "feature_level", "n_variants"]


# --------------------------------------------------------------------------------------------- domains -> genome
def aa_to_blocks(cds, strand, aa_start, aa_end):
    """cds: merged CDS intervals of one transcript (0-based half-open); amino acids aa_start..aa_end (1-based closed) ->
    genomic blocks (0-based half-open, ascending), or None when the range ends beyond the CDS"""
    n0, n1 = (aa_start - 1) * 3, aa_end * 3
    if aa_start < 1 or aa_end < aa_start or n1 > TX.bp(cds):
        return None
    out, done = [], 0
    for s, e in (sorted(cds) if strand != "-" else sorted(cds, reverse=True)):
        ln = e - s
        a, b = max(n0, done), min(n1, done + ln)
        if a < b:
            out.append((s + (a - done), s + (b - done)) if strand != "-" else (e - (b - done), e - (a - done)))
        done += ln
    return sorted(out)


def map_domains(features, genes_by_hap):
    """domain feature rows (attributes with aa_start / aa_end; id domain:<Hap>:<gene>|...) get the genomic blocks of the model
    transcript of their gene. genes_by_hap: {haplotype: genes of transcripts.read_gff3}. -> (n mapped, n not mapped); rows changed in place"""
    ok = bad = 0
    for f in features:
        if f["level"] != "domain":
            continue
        at = f["attributes"] if isinstance(f["attributes"], dict) else json.loads(f["attributes"] or "{}")
        body = K.parse_fid(f["feature_id"])[1].split("|")[0]
        hap, _, gid = body.partition(":")
        g = genes_by_hap.get(hap, {}).get(gid)
        why = ""
        if g is None:
            why = "gene not in the GFF3 of the haplotype"
        else:
            m = TX.model_of_gene(gid, g)
            cds = TX.merge(g["tx"][m["model_transcript"]]["cds"]) if m["model_source"] == "transcript" else []
            blocks = aa_to_blocks(cds, g["strand"], int(at["aa_start"]), int(at["aa_end"])) if cds else None
            if not blocks:
                why = "domain range ends beyond the CDS of the model transcript (%s; CDS %d bp)" % (m["model_transcript"], TX.bp(cds))
        if why:
            bad += 1
            f["coordinate_note"] = "not mapped to the genome: " + why
        else:
            ok += 1
            f["contig"], f["strand"], f["start0"], f["end"] = g["contig"], g["strand"], blocks[0][0], blocks[-1][1]
            at.update(blocks=[list(b) for b in blocks], model_transcript=m["model_transcript"])
            f["coordinate_note"] = "outer span of %d CDS block(s) of the model transcript; the blocks are in attributes" % len(blocks)
        f["attributes"] = at
    return ok, bad


# --------------------------------------------------------------------------------------------- variants
def read_variants(path, name_column=""):
    """VCF (.vcf / .vcf.gz) or TSV with the columns contig, pos, ref, alt (pos 1-based) -> list of dict(variant_id, name, contig, pos1, ref, alt, start0, end)"""
    op = gzip.open if path.endswith(".gz") else open
    out, cols = [], None
    with op(path, "rt", encoding="utf-8") as fh:
        vcf = ".vcf" in os.path.basename(path)
        for line in fh:
            if line.startswith("##") or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if vcf:
                if line.startswith("#"):
                    continue
                contig, pos, name, ref, alts = f[0], int(f[1]), f[2], f[3], f[4].split(",")
                m = re.search(r"(?:^|;)END=(\d+)", f[7]) if len(f) > 7 else None
                end = int(m.group(1)) if m else pos - 1 + len(ref)
                for alt in alts:
                    out.append(dict(variant_id=K.variant_id(contig, pos, ref, alt), name=name if name_column and name != "." else "", contig=contig, pos1=pos, ref=ref, alt=alt.strip("<>"), start0=pos - 1, end=max(end, pos)))
            else:
                if cols is None:
                    cols = [c.lstrip("#") for c in f]
                    continue
                r = dict(zip(cols, f))
                pos = int(r["pos"])
                out.append(dict(variant_id=K.variant_id(r["contig"], pos, r["ref"], r["alt"]), name=r.get(name_column, "") if name_column else "", contig=r["contig"], pos1=pos,
                                ref=r["ref"], alt=r["alt"].strip("<>"), start0=pos - 1, end=int(r["end"]) if r.get("end") else pos - 1 + max(1, len(r["ref"]))))
    for v in out:
        v["name"] = v["name"] or "%s:%d:%s:%s" % (v["contig"], v["pos1"], v["ref"], v["alt"])
    return out


def feature_intervals(features):
    """-> {contig: sorted list of (start0, end, feature_id)}; a domain with blocks gives one interval per block"""
    by = collections.defaultdict(list)
    for f in features:
        if f["level"] not in K.INTERVAL_LEVELS or f.get("start0") in ("", None) or f.get("end") in ("", None):
            continue
        at = f["attributes"] if isinstance(f["attributes"], dict) else json.loads(f["attributes"] or "{}")
        for s, e in (at.get("blocks") or [(f["start0"], f["end"])]):
            by[f["contig"]].append((int(s), int(e), f["feature_id"]))
    for c in by:
        by[c].sort()
    return by


def assign(variants, features, links):
    """-> rows of variant_feature.tsv: each variant with every interval feature it overlaps and every group above those features"""
    iv = feature_intervals(features)
    starts = {c: [x[0] for x in v] for c, v in iv.items()}
    longest = {c: max(e - s for s, e, _ in v) for c, v in iv.items()}
    up = parents_map(links)
    rows = []
    for v in variants:
        c = v["contig"]
        if c not in iv:
            continue
        lo = bisect.bisect_left(starts[c], v["start0"] - longest[c])
        hi = bisect.bisect_left(starts[c], v["end"])
        direct = sorted({fid for s, e, fid in iv[c][lo:hi] if s < v["end"] and e > v["start0"]})
        seen = {}
        for fid in direct:
            seen.setdefault(fid, "interval overlap")
        for fid in direct:
            for p in ancestors(fid, up):
                seen.setdefault(p, "member " + fid)
        for fid, via in sorted(seen.items()):
            rows.append(dict(variant_id=v["variant_id"], contig=c, pos1=v["pos1"], ref=v["ref"], alt=v["alt"], feature_id=fid, feature_level=K.level_of(fid), via=via, name=v["name"]))
    return rows


def _set_names(feature_ids):
    used, out = set(), {}
    for fid in sorted(feature_ids):
        base = re.sub(r"[^A-Za-z0-9_.\-]", "_", fid)
        name, k = base, 1
        while name in used:
            k += 1
            name = "%s_%d" % (base, k)
        used.add(name)
        out[fid] = name
    return out


def write_sets(rows, out_dir, prov=None):
    row = MT.lookup("export", "sets")
    W = MT.Writer(out_dir, row)
    n = {"variant_feature": W(os.path.join(out_dir, "variant_feature.tsv"), rows, VF_COLS, prov, ["positions 1-based (VCF POS); one row per variant x feature"])}
    by = collections.defaultdict(list)
    for r in rows:
        by[r["feature_id"]].append(r)
    names = _set_names(by)
    n["set_names"] = W(os.path.join(out_dir, "set_names.tsv"), [dict(set_name=names[f], feature_id=f, feature_level=K.level_of(f), n_variants=len(rs)) for f, rs in sorted(by.items())], NAME_COLS, prov)
    levels = sorted({K.level_of(f) for f in by})
    note = "# maturity: %s %s\n" % (row["maturity"], row["reason"])

    def plain(rel, lines):
        p = os.path.join(out_dir, rel)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.writelines(lines)
        W.manifest.add(p, len(lines), row, out_dir)
        n[rel] = len(lines)
    anno = []
    for lev in levels:
        sl, sg, ps = [], [], []
        for f, rs in sorted(by.items()):
            if K.level_of(f) != lev:
                continue
            rs = sorted(rs, key=lambda r: (r["contig"], r["pos1"], r["name"]))
            vs = [r["name"] for r in rs]
            sl.append("%s\t%s\t%d\t%s\n" % (names[f], rs[0]["contig"], rs[0]["pos1"], ",".join(vs)))
            sg.append("%s var %s\n%s anno %s\n" % (names[f], " ".join(vs), names[f], " ".join([lev] * len(vs))))
            ps.append("%s\n%s\nEND\n\n" % (names[f], "\n".join(vs)))
            anno += ["%s\t%s\t%s\n" % (v, names[f], lev) for v in vs]
        plain("regenie/%s.setlist" % lev, sl)
        plain("saige/%s.group" % lev, sg)
        plain("plink/%s.set" % lev, ps)
    plain("regenie/annotations.tsv", anno)
    plain("regenie/masks.txt", ["M_%s\t%s\n" % (lev, lev) for lev in levels])
    with open(os.path.join(out_dir, "README_sets.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(note + __doc__)
    n["manifest"] = W.finish(prov)
    return n


# --------------------------------------------------------------------------------------------- commands
def cmd_sets(a):
    MT.announce("export", "sets")
    K.memory_gate(a.min_free_mb)
    rows = assign(read_variants(a.variants, a.variant_name_column), K.read_tsv(a.features), K.read_tsv(a.links))
    for r in rows:
        if a.levels and r["feature_level"] not in a.levels.split(","):
            r["_drop"] = True
    rows = [r for r in rows if not r.get("_drop")]
    n = write_sets(rows, a.out, K.provenance("variant-to-feature set files", module="export", inputs=[a.variants, a.features, a.links], parameters=dict(levels=a.levels)))
    print("written: " + "; ".join("%s %d" % kv for kv in n.items()))
    return 0


def cmd_map_domains(a):
    lab, why = MT.announce("export", "map-domains")
    K.memory_gate(a.min_free_mb)
    feats, cols, prov, _com = K.read_tsv(a.features, with_meta=True)
    genes = {}
    for spec in a.gff:
        hap, _, path = spec.partition("=")
        genes[hap] = TX.read_gff3(path)
    ok, bad = map_domains(feats, genes)
    p = dict(prov or {}, step="map-domains", domain_maturity=lab, domain_maturity_reason=why)
    K.write_tsv(a.out, feats, cols, p, ["domain rows: maturity %s %s" % (lab, why), "coordinates 0-based half-open; a domain that could not be mapped keeps its reason in coordinate_note"])
    print("domains mapped to the genome: %d; not mapped: %d" % (ok, bad))
    return 0


def add_commands(sub):
    s = sub.add_parser("sets", help="variant -> feature set files for burden / SKAT tools (REGENIE, SAIGE-GENE, PLINK / GCTA)")
    s.add_argument("--variants", required=True, help="VCF (.vcf, .vcf.gz) or TSV with contig, pos (1-based), ref, alt")
    s.add_argument("--features", required=True)
    s.add_argument("--links", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--levels", default="", help="feature levels to write, comma separated (default: all)")
    s.add_argument("--variant-name-column", default="", help="TSV column (or any value for a VCF: its ID column) that holds the variant names of the genotype file")
    s.add_argument("--min-free-mb", type=float, default=1200)
    s.set_defaults(func=cmd_sets)
    d = sub.add_parser("map-domains", help="give the domain rows of a features.tsv their genomic blocks (CDS of the model transcript)")
    d.add_argument("--features", required=True)
    d.add_argument("--gff", action="append", required=True, help="<haplotype>=<GFF3 of that haplotype> (repeat per haplotype)")
    d.add_argument("--out", required=True, help="features table with the mapped domain rows")
    d.add_argument("--min-free-mb", type=float, default=1200)
    d.set_defaults(func=cmd_map_domains)
