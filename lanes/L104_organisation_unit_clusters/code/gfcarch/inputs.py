"""Readers (all inputs read-only) and the input manifest. The cluster table is read through ONE function, `read_clusters`,
driven by the config block `cluster_table`; cluster membership is taken as given and never changed here."""
import gzip
import hashlib
import os
import re
import time

import pandas as pd

STD_COLS = ["cluster_id", "family_id", "family_name", "hap", "chrom", "start0", "end", "members"]


def md5(path, limit=None):
    h = hashlib.md5()
    n = 0
    with open(path, "rb") as fh:
        while True:
            b = fh.read(1 << 20)
            if not b:
                break
            h.update(b)
            n += len(b)
            if limit and n >= limit:
                break
    return h.hexdigest()


def file_row(role, path, note=""):
    if not path or not os.path.exists(path):
        return dict(role=role, path=path or "", state="MISSING", bytes="", modified="", md5="", note=note)
    st = os.stat(path)
    return dict(role=role, path=path, state="FOUND", bytes=st.st_size,
                modified=time.strftime("%Y-%m-%d %H:%M", time.localtime(st.st_mtime)), md5=md5(path), note=note)


def _open(path):
    return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else open(path, encoding="utf-8")


def read_clusters(ct):
    """-> DataFrame with STD_COLS (+ n_members, + every other column of the file prefixed 'src_').
    start0 is 0-based, end exclusive-compatible (end = 1-based inclusive end)."""
    df = pd.read_csv(ct["path"], sep="\t", comment="#", dtype=str, keep_default_na=False)
    cm = ct["column_map"]
    for col, val in (ct.get("row_filters") or {}).items():          # one file may hold several rules: keep the rows of one
        if col not in df.columns:
            raise ValueError(f"cluster table: filter column '{col}' not found")
        df = df[df[col] == str(val)]
    df = df.reset_index(drop=True)
    miss = [f"{k} <- {v}" for k, v in cm.items() if v not in df.columns and k != "family_name"]
    if miss:
        raise ValueError(f"cluster table {ct['path']}: column(s) not found: {miss}; present: {list(df.columns)}")
    if ct.get("layout", "wide") == "long":
        key = cm["cluster_id"]
        first = df.groupby(key, sort=False).first()
        mem = df.groupby(key, sort=False)[cm["members"]].agg(lambda s: ct["member_separator"].join(s))
        first[cm["members"]] = mem
        df = first.reset_index()
    out = pd.DataFrame({k: df[cm[k]] if cm.get(k) in df.columns else "" for k in
                        ("cluster_id", "family_id", "family_name", "hap", "chrom")})
    s = df[cm["start"]].astype(float).astype(int)
    out["start0"] = s - (1 if int(ct.get("coordinate_base", 1)) == 1 else 0)
    out["end"] = df[cm["end"]].astype(float).astype(int)
    sep = ct["member_separator"]
    out["members"] = [[m.strip() for m in x.split(sep) if m.strip()] for x in df[cm["members"]]]
    out["n_members"] = out["members"].map(len)
    used = set(cm.values())
    for c in df.columns:
        if c not in used:
            out["src_" + c] = df[c].values
    mm = int(ct.get("min_members") or 0)
    out.attrs["n_below_min_members"] = int((out["n_members"] < mm).sum())
    out = out[out["n_members"] >= mm].reset_index(drop=True)
    if out["cluster_id"].duplicated().any():
        raise ValueError("cluster table: duplicated cluster_id")
    return out


_ATTR = re.compile(r"([^=;]+)=([^;]*)")


def read_genes(gff_paths, biotype_default="protein_coding"):
    """One row per gene locus (gene / pseudogene records; never per transcript). Columns: gene_id, chrom, start0, end, strand,
    description, biotype, annotation_source, extra_copy, mrna_ids (list), mutation (set of LiftOn mutation words of its mRNAs)."""
    genes, tx, mut = {}, {}, {}
    for p in gff_paths:
        with _open(p) as fh:
            for line in fh:
                if line[0] == "#":
                    continue
                c = line.rstrip("\n").split("\t")
                if len(c) < 9:
                    continue
                if c[2] in ("gene", "pseudogene"):
                    a = dict(_ATTR.findall(c[8]))
                    gid = a.get("ID", "").replace("gene-", "", 1)
                    genes[gid] = dict(gene_id=gid, chrom=c[0], start0=int(c[3]) - 1, end=int(c[4]), strand=c[6],
                                      description=a.get("description", "").replace("%2C", ",").replace("%3B", ";"),
                                      biotype=a.get("gene_biotype", "pseudogene" if c[2] == "pseudogene" else biotype_default),
                                      annotation_source=a.get("source", a.get("status", "")), extra_copy=a.get("extra_copy_number", ""))
                    if c[2] == "pseudogene" and a.get("mutation"):
                        mut.setdefault(gid, set()).add(a["mutation"])
                elif c[2] == "mRNA":
                    a = dict(_ATTR.findall(c[8]))
                    g = a.get("Parent", "").replace("gene-", "", 1)
                    tx.setdefault(g, []).append(a.get("ID", ""))
                    if a.get("mutation"):
                        mut.setdefault(g, set()).add(a["mutation"])
    df = pd.DataFrame(list(genes.values()))
    if df.empty:
        return pd.DataFrame(columns=["gene_id", "chrom", "start0", "end", "strand", "description", "biotype", "annotation_source",
                                     "extra_copy", "mrna_ids", "mutation"])
    df["mrna_ids"] = [tx.get(g, []) for g in df["gene_id"]]
    df["mutation"] = [";".join(sorted(mut.get(g, ()))) for g in df["gene_id"]]
    return df.sort_values(["chrom", "start0", "end", "gene_id"]).reset_index(drop=True)


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with _open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def gene_proteins(genes, prot):
    """longest protein among the mRNAs of each gene (W32 convention); terminal '*' / '.' removed, internal -> 'X'.
    -> {gene_id: sequence}, {gene_id: flag} ('' | 'internal_stop')"""
    out, flag = {}, {}
    for g, ms in zip(genes["gene_id"], genes["mrna_ids"]):
        c = [prot[m] for m in ms if m in prot]
        if not c and g in prot:
            c = [prot[g]]
        if not c:
            continue
        s = max(c, key=len).rstrip("*").rstrip(".")
        if "*" in s or "." in s:
            flag[g] = "internal_stop"
            s = s.replace("*", "X").replace(".", "X")
        if s:
            out[g] = s.upper()
    return out, flag


def read_bed(path):
    """-> {chrom: sorted [(start0, end, name)]}"""
    out = {}
    if not path:
        return out
    with _open(path) as fh:
        for line in fh:
            if not line.strip() or line[0] == "#" or line.startswith("track"):
                continue
            c = line.rstrip("\n").split("\t")
            out.setdefault(c[0], []).append((int(c[1]), int(c[2]), c[3] if len(c) > 3 else ""))
    for v in out.values():
        v.sort()
    return out


def overlaps(ivs, start0, end):
    """intervals of one chromosome ([(s, e, name)]) overlapping [start0, end)"""
    return [(max(s, start0), min(e, end), n) for s, e, n in ivs if s < end and e > start0]
