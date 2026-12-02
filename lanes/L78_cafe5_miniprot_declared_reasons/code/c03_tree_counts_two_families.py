"""L78 plot-ready: species tree with observed counts at tips and CAFE5-inferred counts at internal nodes (+ change on the branch
above each node and its branch P) for the two declared-reason families and any extra orthogroups given, in every finished run.
usage: python c03_tree_counts_two_families.py [OG ...]   (default OG0000091 OG0000003 OG0000528)   (light)
"""
import os, re, sys, glob
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from a04_helpers import asr_nodes
CAFE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L78_2026-12-02\cafe"
OUT = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L78_cafe5_miniprot_declared_reasons\RESULTS\C_plot_ready"
os.makedirs(OUT, exist_ok=True)
ogs = sys.argv[1:] or ["OG0000091", "OG0000003", "OG0000528"]
rows = []
for d in sorted(glob.glob(os.path.join(CAFE, "*"))):
    rid = os.path.basename(d)
    if rid.startswith("test") or not os.path.exists(os.path.join(d, ".done")) or os.path.exists(os.path.join(d, ".estimation_only")):
        continue
    M = "Gamma" if os.path.exists(os.path.join(d, "Gamma_count.tab")) else "Base"
    nodes = asr_nodes(os.path.join(d, f"{M}_asr.tre")).set_index("node")
    ct = pd.read_csv(os.path.join(d, f"{M}_count.tab"), sep="\t"); ct = ct.rename(columns={ct.columns[0]: "FamilyID"}).set_index("FamilyID")
    ch = pd.read_csv(os.path.join(d, f"{M}_change.tab"), sep="\t"); ch = ch.rename(columns={ch.columns[0]: "FamilyID"}).set_index("FamilyID")
    bp = pd.read_csv(os.path.join(d, f"{M}_branch_probabilities.tab"), sep="\t"); bp = bp.rename(columns={bp.columns[0]: "FamilyID"}).set_index("FamilyID")
    fam = pd.read_csv(os.path.join(d, f"{M}_family_results.txt"), sep="\t"); fam.columns = ["FamilyID", "family_P"] + list(fam.columns[2:])
    fam = fam.set_index("FamilyID")
    for og in ogs:
        if og not in ct.index:
            rows.append(dict(run=rid, orthogroup=og, node="", note="not in this run's input (CAFE5 root filter or taxon set)"))
            continue
        for c in ct.columns:
            nid = re.search(r"<\d+>", c).group(0)
            nd = nodes.loc[nid]
            rows.append(dict(run=rid, orthogroup=og, node=nid, parent=nd.parent, branch_length=round(nd.branch_length, 4),
                             name=nd["name"], tips=nd.tips, is_tip=nd.is_tip,
                             count=ct.at[og, c], count_kind=("observed (annotated genes)" if nd.is_tip else "inferred by CAFE5"),
                             change_on_branch_above=ch.at[og, c] if c in ch.columns else "",
                             branch_P=(bp.at[og, c] if (og in bp.index and c in bp.columns) else "n/a (family P >= 0.05)"),
                             family_P=fam.at[og, "family_P"], note=""))
pd.DataFrame(rows).to_csv(os.path.join(OUT, "PLOT_tree_counts_declared_families_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
print(pd.DataFrame(rows).groupby(["run", "orthogroup"]).size().to_string())
