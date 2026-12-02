"""L78 B1: one query FASTA for miniprot: all members (17 proteomes) of the focus orthogroups + POS- / NEG- controls.
Header: >OG|species|protein_id|role   role = member | posctl | negctl
POS- = 20 orthogroups with exactly 1 gene in each of the 17 proteomes (first 20 by orthogroup id among those whose
T. fulvidraco protein is 200-800 aa); query = the T. fulvidraco member (RefSeq). NEG- = the same 20 proteins reversed.
usage: python b01_make_queries.py [extra OG ids ...]   (light)
"""
import os, sys
import pandas as pd
LANE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L78_cafe5_miniprot_declared_reasons"
OG = r"D:\_WL_orthofinder_17sp_rerun_2026-12-01\galaxy_of17_v255\orthogroups2.tsv"
FAA = r"F:\data\Siluriformes_comparative_v1.0\_panel_annotations_2026-10\orthofinder_inputs_v5_noX"
OUTD = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L78_2026-12-02\miniprot"
os.makedirs(OUTD, exist_ok=True)
CONTRACTION = ["OG0000528", "OG0000581", "OG0000992", "OG0001216", "OG0001220", "OG0001221", "OG0001259", "OG0001334",
               "OG0002268", "OG0000103"]
EXPANSION = ["OG0000091"]
focus = CONTRACTION + EXPANSION + [a for a in sys.argv[1:] if a not in CONTRACTION + EXPANSION]
og = pd.read_csv(OG, sep="\t", dtype=str).fillna("")
sp = [c for c in og.columns if c != "Orthogroup"]
og = og.set_index("Orthogroup")

def read_faa(p):
    d = {}; k = None; buf = []
    for line in open(p):
        line = line.rstrip()
        if line.startswith(">"):
            if k: d[k] = "".join(buf)
            k = line[1:].split()[0]; buf = []
        else:
            buf.append(line)
    if k: d[k] = "".join(buf)
    return d
seqs = {s: read_faa(os.path.join(FAA, s + ".faa")) for s in sp}
rows = []; out = []
for o in focus:
    for s in sp:
        for g in [x.strip() for x in og.loc[o, s].split(",") if x.strip()]:
            q = seqs[s][g].rstrip("*")
            out.append((f"{o}|{s}|{g}|member", q))
            rows.append(dict(orthogroup=o, species=s, protein=g, role="member", aa=len(q)))
# POS- / NEG-
cnt = pd.DataFrame({s: og[s].map(lambda x: len([g for g in x.split(",") if g.strip()])) for s in sp})
sc = cnt[(cnt == 1).all(axis=1)].index.tolist()
pos = []
for o in sorted(sc):
    g = og.loc[o, "Tachysurus_fulvidraco"].strip()
    q = seqs["Tachysurus_fulvidraco"][g].rstrip("*")
    if 200 <= len(q) <= 800:
        pos.append((o, g, q))
    if len(pos) == 20: break
for o, g, q in pos:
    out.append((f"{o}|Tachysurus_fulvidraco|{g}|posctl", q))
    out.append((f"{o}|Tachysurus_fulvidraco|{g}_rev|negctl", q[::-1]))
    rows.append(dict(orthogroup=o, species="Tachysurus_fulvidraco", protein=g, role="posctl", aa=len(q)))
    rows.append(dict(orthogroup=o, species="Tachysurus_fulvidraco", protein=g + "_rev", role="negctl", aa=len(q)))
with open(os.path.join(OUTD, "queries_L78.faa"), "w", newline="\n") as f:
    for h, q in out:
        f.write(">" + h + "\n" + q + "\n")
df = pd.DataFrame(rows)
df.to_csv(os.path.join(LANE, "RESULTS", "B1_queries_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
print("single-copy OGs (1 in all 17):", len(sc), "; POS- picked:", len(pos))
print(df.groupby(["orthogroup", "role"]).size().to_string())
print("queries:", len(out))
