"""Deterministic synthetic fixture: two haplotypes (HA, HB), 24 gene families with PLANTED cluster architectures, written in
the formats the run reads (GFF3, protein FASTA, cluster table wide + long, gap BED, excluded BED, correspondence table,
overlay tables). Reads no project data. Results on it are TEST outputs, never a result.

Planted cases (family -> architecture of its HA cluster; HB = the same locus with the stated change):
  F01-F04  one class in tandem, all co-oriented                      HB: one copy fewer
  F05-F08  A B C units repeated 5 times                              HB: identical order, the WHOLE locus reverse-complemented
  F09-F12  A B alternation, 6 repeats                                HB: one unit fewer
  F13-F16  three classes in random order, random strands             HB: order shuffled again (reordering, same composition)
  F17-F20  A B C units with other genes between copies               HB: identical
  F21-F24  two strand blocks of one class (head-on junction)         HB: identical
Special rows: F01 HA holds a member without protein; F02 HA lies in an excluded interval; F03 HA spans an assembly gap;
F04 HA lists one member id that is not in the annotation; F17 HA holds a pseudogene record; label F25 repeats the F05 HA
cluster under a second family label (one physical locus, two labels)."""
import os
import random

AA = "ACDEFGHIKLMNPQRSTVWY"
GENE = 1500
STEP = 5000


def _mut(seq, rate, rng):
    return "".join(rng.choice(AA) if rng.random() < rate else c for c in seq)


def build(seed=11):
    rng = random.Random(seed)
    genes = {"HA": [], "HB": []}          # (chrom, start1, end1, strand, id, biotype)
    prot = {"HA": {}, "HB": {}}
    clusters, pairs = [], []
    gaps = {"HA": [], "HB": []}
    excluded = []
    plan = {}
    fam_no = 0
    for block, kind in enumerate(["tandem", "abc", "ab", "random", "interrupted", "strand_blocks"]):
        for k in range(4):
            fam_no += 1
            fam = f"F{fam_no:02d}"
            anc = "".join(rng.choice(AA) for _ in range(220))
            proto = {c: _mut(anc, 0.22, rng) for c in "ABC"}     # classes about 60 % identical: one class at cut-off 0.5, three at 0.7
            if kind == "tandem":
                toks = ["A+"] * (8 + k)
            elif kind == "abc":
                toks = ["A+", "B+", "C+"] * 5
            elif kind == "ab":
                toks = ["A+", "B+"] * 6
            elif kind == "random":
                toks = [rng.choice("ABC") + rng.choice("+-") for _ in range(12 + k)]
            elif kind == "interrupted":
                toks = ["A+", "B+", "C+"] * 4
            else:
                toks = ["A+"] * 5 + ["A-"] * 5
            plan[fam] = dict(kind=kind, HA=list(toks))
            for hap in ("HA", "HB"):
                t = list(toks)
                rev = False
                if hap == "HB":
                    if kind == "tandem":
                        t = t[:-1]
                    elif kind == "abc":
                        rev = True
                    elif kind == "ab":
                        t = t[:-2]
                    elif kind == "random":
                        rng.shuffle(t)
                chrom = f"{hap}_chr{1 + (fam_no - 1) % 4}"
                pos = 200000 + (fam_no - 1) // 4 * 600000 + (1000 if hap == "HB" else 0)
                start_c = pos + 1
                ids = []
                recs = []
                for i, tok in enumerate(t):
                    gid = f"{fam}{hap}g{i + 1:02d}"
                    recs.append([chrom, pos + 1, pos + GENE, tok[1], gid, "protein_coding", tok[0]])
                    ids.append(gid)
                    pos += STEP
                    if kind == "interrupted" and i % 3 == 2 and i < len(t) - 1:
                        oid = f"{fam}{hap}x{i + 1:02d}"
                        recs.append([chrom, pos + 1, pos + GENE, "+", oid, "protein_coding", None])
                        pos += STEP
                    if fam == "F17" and hap == "HA" and i == 1:
                        recs.append([chrom, pos - 2600, pos - 1600, "+", f"{fam}{hap}ps1", "pseudogene", None])
                    if fam == "F03" and hap == "HA" and i == 3:
                        gaps[hap].append((chrom, pos - 2000, pos - 1500))
                end_c = recs[-1][2] if recs[-1][5] != "pseudogene" else max(r[2] for r in recs)
                if rev:                                      # whole-locus reverse complement
                    lo, hi = start_c, max(r[2] for r in recs)
                    for r in recs:
                        r[1], r[2] = lo + (hi - r[2]), lo + (hi - r[1])
                        r[3] = "-" if r[3] == "+" else "+"
                    recs.sort(key=lambda r: r[1])
                for r in recs:
                    genes[hap].append(tuple(r[:6]))
                    if r[6] is not None and not (fam == "F01" and hap == "HA" and r[4].endswith("g03")):
                        prot[hap][r[4]] = _mut(proto[r[6]], 0.03, rng)
                    elif r[5] == "protein_coding" and r[6] is None:
                        prot[hap][r[4]] = "".join(rng.choice(AA) for _ in range(200))
                if fam == "F04" and hap == "HA":
                    ids.append("F04HA_not_annotated")
                if fam == "F02" and hap == "HA":
                    excluded.append((chrom, start_c - 500, end_c + 500, "planted_excluded_interval"))
                cid = f"{fam}_{hap}_C01"
                clusters.append(dict(cluster_id=cid, family_id=fam, family_name=f"synthetic family {fam} ({kind})", hap=hap, chrom=chrom,
                                     start=min(r[1] for r in recs if r[5] != "pseudogene"), end=max(r[2] for r in recs if r[5] != "pseudogene"),
                                     members=";".join(ids), planted=kind))
                plan[fam][hap] = cid
            pairs.append(dict(pair_id=f"P{fam_no:02d}", cluster_a=f"{fam}_HA_C01", cluster_b=f"{fam}_HB_C01", klass="planted counterpart", support="True"))
    # one physical locus under a second label
    c5 = next(c for c in clusters if c["cluster_id"] == "F05_HA_C01")
    clusters.append(dict(c5, cluster_id="F25_HA_C01", family_id="F25", family_name="synthetic second label of the F05 locus"))
    # background genes so that ranks and spans are not trivial
    for hap in ("HA", "HB"):
        for ch in range(1, 5):
            for j in range(30):
                gid = f"bg{hap}{ch}_{j:02d}"
                genes[hap].append((f"{hap}_chr{ch}", 10000 + j * 5000 + 1, 10000 + j * 5000 + 1200, "+", gid, "protein_coding"))
                prot[hap][gid] = "".join(rng.choice(AA) for _ in range(150))
    return dict(genes=genes, prot=prot, clusters=clusters, pairs=pairs, gaps=gaps, excluded=excluded, plan=plan)


def write(folder, seed=11):
    """-> config overrides (dict) pointing at the written files"""
    os.makedirs(folder, exist_ok=True)
    b = build(seed)
    cfg = {"genes": {}, "gaps_bed": {}}
    for hap in ("HA", "HB"):
        gff = os.path.join(folder, f"{hap}.gff3")
        with open(gff, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("##gff-version 3\n")
            for chrom, s, e, st, gid, bt in sorted(b["genes"][hap]):
                if bt == "pseudogene":
                    fh.write(f"{chrom}\tfixture\tpseudogene\t{s}\t{e}\t.\t{st}\t.\tID=gene-{gid};description=synthetic pseudogene;gene_biotype=pseudogene;mutation=no_protein\n")
                else:
                    fh.write(f"{chrom}\tfixture\tgene\t{s}\t{e}\t.\t{st}\t.\tID=gene-{gid};description=synthetic gene;gene_biotype=protein_coding;source=fixture\n")
                    fh.write(f"{chrom}\tfixture\tmRNA\t{s}\t{e}\t.\t{st}\t.\tID=rna-{gid};Parent=gene-{gid}\n")
        fa = os.path.join(folder, f"{hap}.faa")
        with open(fa, "w", encoding="utf-8", newline="\n") as fh:
            for gid, s in sorted(b["prot"][hap].items()):
                fh.write(f">rna-{gid}\n{s}\n")
        gp = os.path.join(folder, f"{hap}.gaps.bed")
        with open(gp, "w", encoding="utf-8", newline="\n") as fh:
            for c, s, e in b["gaps"][hap]:
                fh.write(f"{c}\t{s}\t{e}\n")
        cfg["genes"][hap] = {"gff": [gff], "pseudogene_gff": [], "protein_fasta": fa}
        cfg["gaps_bed"][hap] = gp
    ex = os.path.join(folder, "excluded.bed")
    with open(ex, "w", encoding="utf-8", newline="\n") as fh:
        for c, s, e, n in b["excluded"]:
            fh.write(f"{c}\t{s}\t{e}\t{n}\n")
    cols = ["cluster_id", "family_id", "family_name", "hap", "chrom", "start", "end", "members", "planted"]
    wide = os.path.join(folder, "clusters_wide.tsv")
    with open(wide, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# synthetic fixture cluster table (wide)\n" + "\t".join(cols) + "\n")
        for c in b["clusters"]:
            fh.write("\t".join(str(c[k]) for k in cols) + "\n")
    long_ = os.path.join(folder, "clusters_long.tsv")
    with open(long_, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("locus\tfam\tfam_name\thaplotype\tseqid\tfirst\tlast\tgene\n")
        for c in b["clusters"]:
            for g in c["members"].split(";"):
                fh.write("\t".join(str(x) for x in (c["cluster_id"], c["family_id"], c["family_name"], c["hap"], c["chrom"], c["start"], c["end"], g)) + "\n")
    pr = os.path.join(folder, "pairs.tsv")
    with open(pr, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("pair_id\tcluster_a\tcluster_b\tklass\tsupport\n")
        for p in b["pairs"]:
            fh.write("\t".join(p[k] for k in ("pair_id", "cluster_a", "cluster_b", "klass", "support")) + "\n")
    sd = os.path.join(folder, "sd.tsv")
    with open(sd, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("copy_id\tchrom\tstart\tend\n")
        c = b["clusters"][0]
        fh.write(f"SD1\t{c['chrom']}\t{c['start'] + 100}\t{c['start'] + 4000}\n")
    fc = os.path.join(folder, "family_counts.tsv")
    with open(fc, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("fam\thap\tT\n")
        for c in b["clusters"]:
            fh.write(f"{c['family_id']}\t{c['hap']}\t{len(c['members'].split(';'))}\n")
    cfg.update(excluded_bed=ex, cache_dir=None,
               cluster_table={"path": wide, "version_label": "synthetic fixture (wide)", "rule_label": "cluster rule: planted (fixture)",
                              "layout": "wide", "coordinate_base": 1, "member_separator": ";",
                              "column_map": {"cluster_id": "cluster_id", "family_id": "family_id", "family_name": "family_name", "hap": "hap",
                                             "chrom": "chrom", "start": "start", "end": "end", "members": "members"}},
               correspondence_table={"path": pr, "label": "planted counterparts (fixture)",
                                     "column_map": {"pair_id": "pair_id", "cluster_a": "cluster_a", "cluster_b": "cluster_b", "class": "klass", "support": "support"}},
               external={"cluster_columns": {"src_planted": "benchmark_planted_kind"},
                         "sd_intervals": {"path": sd, "chrom_col": "chrom", "start_col": "start", "end_col": "end", "id_col": "copy_id", "label": "fixture SD"},
                         "family_counts": {"path": fc, "filters": {}, "family_col": "fam", "hap_col": "hap", "value_col": "T", "label": "fixture counts"}})
    long_table = {"path": long_, "version_label": "synthetic fixture (long)", "rule_label": "cluster rule: planted (fixture)", "layout": "long",
                  "coordinate_base": 1, "member_separator": ";",
                  "column_map": {"cluster_id": "locus", "family_id": "fam", "family_name": "fam_name", "hap": "haplotype", "chrom": "seqid",
                                 "start": "first", "end": "last", "members": "gene"}}
    return cfg, long_table, b
