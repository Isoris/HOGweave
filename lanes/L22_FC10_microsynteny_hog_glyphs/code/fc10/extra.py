"""Order F-C10, additions of 2026-12-01 to the data layer: per-copy size table, assembly gaps, orientation runs.
Numbers only: nothing here interprets a size difference, and nothing is derived from the look of a sequence."""
import os, re
import pandas as pd
from .data import read_tsv


def cds_table(p, hap):
    """gene id -> number of transcripts with a CDS, CDS length of the longest one (bp), its transcript id. Read once from the
    annotation GFF (features mRNA / CDS) and cached beside the gene cache. A .tsv path is read as it is (fixtures)."""
    path = p.get(f"cds_{hap}") or p[f"genes_{hap}"]; key = ("cds", hap)
    if key in p.setdefault("_cache", {}):
        return p["_cache"][key]
    cols = ["gid", "n_transcripts_with_cds", "cds_bp_longest", "transcript_longest"]
    if path.endswith(".tsv"):
        d = read_tsv(path); d = d[cols] if set(cols) <= set(d.columns) else pd.DataFrame(columns=cols)
    else:
        os.makedirs(p["gene_cache"], exist_ok=True); st = os.stat(path); cache = os.path.join(p["gene_cache"], f"cds_{hap}_{st.st_size}_{int(st.st_mtime)}.tsv")
        if os.path.exists(cache):
            d = read_tsv(cache)
        else:
            par = {}; cds = {}
            with open(path, encoding="utf-8") as f:
                for l in f:
                    if l.startswith("#"):
                        continue
                    c = l.split("\t", 9)
                    if len(c) < 9 or c[2] not in ("mRNA", "CDS", "transcript"):
                        continue
                    if c[2] == "CDS":
                        m = re.search(r"Parent=([^;\n]+)", c[8])
                        if m:
                            cds[m.group(1)] = cds.get(m.group(1), 0) + int(c[4]) - int(c[3]) + 1
                    else:
                        i = re.search(r"ID=([^;\n]+)", c[8]); m = re.search(r"Parent=gene-([^;\n]+)", c[8])
                        if i and m:
                            par[i.group(1)] = m.group(1)
            best = {}
            for t, n in cds.items():
                g = par.get(t)
                if g is None:
                    continue
                b = best.setdefault(g, [0, 0, ""]); b[0] += 1
                if n > b[1]:
                    b[1] = n; b[2] = t
            d = pd.DataFrame([(g, b[0], b[1], b[2]) for g, b in best.items()], columns=cols); d.to_csv(cache, sep="\t", index=False)
    p["_cache"][key] = d
    return d


SIZE_COLUMNS = ["haplotype", "chromosome", "start", "end", "strand", "copy_id", "gene_id", "figure_label", "copy_status", "genomic_span_bp", "cds_length_bp", "cds_source",
                "protein_length_aa", "protein_source", "domain_architecture", "domain_source", "orthogroup", "assignment_state", "assignment_status", "group_id", "group_residual",
                "reason_code", "reason_text", "discovery_source", "fallbacks"]


def size_table(p, tabs, cat, labels=None):
    """one row per copy drawn: genomic span, CDS length, protein length, domain architecture as the catalogue holds them.
    Numbers only; a missing value is written with its cause (no gene model; no protein sequence in the catalogue)."""
    cp = tabs["copies"]; inw = cp[cp.role == "in the plotted neighbourhood"]; ci = cat.drop_duplicates("copy_id").set_index("copy_id"); rows = []; labels = labels or {}
    cds = {h: cds_table(p, h).drop_duplicates("gid").set_index("gid") for h in ("Gar", "Mac")}
    for r in inw.itertuples():
        c = ci.loc[r.copy_id] if r.copy_id in ci.index else None; t = cds[r.haplotype]
        gid = str(r.gene_id); hit = gid if gid in t.index else None
        plen = int(c["length"]) if c is not None and "length" in ci.columns and not pd.isna(c["length"]) else 0
        dom = str(c["domains"]) if c is not None and "domains" in ci.columns and not pd.isna(c["domains"]) else ""
        rows.append(dict(haplotype=r.haplotype, chromosome=r.chromosome, start=r.start, end=r.end, strand=r.strand, copy_id=r.copy_id, gene_id=r.gene_id, figure_label=labels.get(r.copy_id, ""),
                         copy_status=r.copy_status, genomic_span_bp=int(r.end) - int(r.start) + 1,
                         cds_length_bp=int(t.cds_bp_longest[hit]) if hit else "",
                         cds_source=(f"longest of {int(t.n_transcripts_with_cds[hit])} transcript(s) with a CDS, annotation of record" if hit else "no gene model with a CDS under this gene id"),
                         protein_length_aa=plen if plen else "", protein_source=("catalogue column length (sequence " + str(c["seq_id"]) + ")") if plen else "no protein sequence in the catalogue",
                         domain_architecture=dom, domain_source="catalogue column domains (Pfam accessions joined by ';', sorted, not in sequence order)" if dom else "no domain record in the catalogue",
                         orthogroup=r.orthogroup, assignment_state=r.assignment_state, assignment_status=r.assignment_status, group_id=r.group_id, group_residual=r.group_residual,
                         reason_code=r.reason_code, reason_text=r.reason_text, discovery_source=r.discovery_source, fallbacks=r.fallbacks))
    return pd.DataFrame(rows, columns=SIZE_COLUMNS)


def write_size_table(d, path, head=""):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as f:
        f.write("# Per-copy sizes of the copies drawn (order F-C10, 2026-12-01). Numbers as recorded; no interpretation. genomic_span_bp = end - start + 1 of the catalogue copy; "
                "cds_length_bp = summed CDS of the longest transcript of the gene model; protein_length_aa = length of the protein sequence the catalogue holds; "
                "domain_architecture = Pfam accessions of the catalogue. Same group does not imply the same gene size or a one-to-one correspondence. " + head + "\n")
        d.to_csv(f, sep="\t", index=False)
    return path


def assembly_gaps(p, hap, chrom, lo, hi, min_run=1):
    """runs of N in [lo, hi] of the assembly FASTA (through its .fai), 1-based closed. Returns (DataFrame, state text)."""
    fa = p.get(f"fasta_{hap}", ""); cols = ["haplotype", "chromosome", "start", "end"]
    if not fa or not os.path.exists(fa) or not os.path.exists(fa + ".fai"):
        return pd.DataFrame(columns=cols), "assembly FASTA or its index not found: gaps NOT drawn"
    rec = None
    with open(fa + ".fai") as f:
        for l in f:
            c = l.split("\t")
            if c[0] == chrom:
                rec = (int(c[1]), int(c[2]), int(c[3]), int(c[4])); break
    if rec is None:
        return pd.DataFrame(columns=cols), f"{chrom} not in the FASTA index: gaps NOT drawn"
    L, off, lb, lw = rec; lo = max(1, int(lo)); hi = min(L, int(hi))
    b0 = off + ((lo - 1) // lb) * lw + (lo - 1) % lb; b1 = off + ((hi - 1) // lb) * lw + (hi - 1) % lb + 1
    with open(fa, "rb") as f:
        f.seek(b0); seq = f.read(b1 - b0).replace(b"\n", b"").replace(b"\r", b"").upper()
    out = [dict(haplotype=hap, chromosome=chrom, start=lo + m.start(), end=lo + m.end() - 1) for m in re.finditer(rb"N+", seq) if m.end() - m.start() >= min_run]
    return pd.DataFrame(out, columns=cols), f"{len(out)} run(s) of N in {chrom}:{lo}-{hi} ({os.path.basename(fa)})"


def orientation_runs(copies):
    """maximal runs of consecutive copies (by start) on the same strand: rows start, end, strand, n. One haplotype and chromosome per call."""
    d = copies.sort_values("start"); out = []
    for r in d.itertuples():
        if out and out[-1]["strand"] == r.strand:
            out[-1]["end"] = max(out[-1]["end"], int(r.end)); out[-1]["n"] += 1
        else:
            out.append(dict(start=int(r.start), end=int(r.end), strand=r.strand, n=1))
    return pd.DataFrame(out, columns=["start", "end", "strand", "n"])
