"""FP09 of the L45 figure plan: HOGweave workflow with the real counts of one run in every box. Drawn by the coordinator (Fable).
Usage: python -B -X utf8 fig_workflow_real_counts_coordinator.py [run_folder_name] [dpi]
Every number is read from the L35 tables of the named run (pilot_summary json, matrix_sizes, cluster_components_summary,
cluster_network nodes / edges); nothing is typed in. A table of the numbers shown is written beside the figure."""
import sys, os, glob, json
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

BASE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01"
RUN = sys.argv[1] if len(sys.argv) > 1 else "CHECK_L14_CHECK_T1_17taxa_2026-12-01"
DPI = int(sys.argv[2]) if len(sys.argv) > 2 else 200
VIEW, STAGE = "inclusive_gap500kb_min3", "recovered"
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "RESULTS", "FIGURE_by_coordinator", f"matrices_network_{RUN}"); os.makedirs(OUT, exist_ok=True)
OF_RECORD = RUN.upper().startswith("RECORD")
STAMP = ("counts from the run of record " if OF_RECORD else "DRAFT: counts from a check run, not of record; catalogue before the freeze; ") + f"run {RUN}; clusters by the 500-kb rule, at least 3 copies"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42})
INK, MID = "#222222", "#6f6f6f"; FAMC = {"TRIM": "#7b3fa0", "CTL": "#1f8a70"}; FAMN = {"TRIM": "TRIM16-like and related", "CTL": "C-type lectin"}
rd = lambda p: pd.read_csv(p, sep="\t", comment="#", low_memory=False)
def one(p):
    f = sorted(glob.glob(p)); assert f, p; return f[0]

N = {}
for fam in ("TRIM", "CTL"):
    d = os.path.join(BASE, RUN, fam)
    if not os.path.isdir(d): continue
    j = json.load(open(one(os.path.join(d, f"pilot_summary_{fam}*.json")), encoding="utf8")); v = j["views"][VIEW]; u = j["universe"]
    ms = rd(one(os.path.join(d, f"matrix_sizes_{fam}*"))); ms = ms[(ms["view"] == VIEW) & (ms.stage == STAGE)].set_index("level")
    cs = rd(one(os.path.join(d, f"cluster_components_summary_{fam}*"))); cs = cs[(cs["view"] == VIEW) & (cs.component_set == "all")]
    nd = rd(one(os.path.join(d, f"cluster_network_nodes_{fam}*"))); nd = nd[nd["view"] == VIEW]
    ed = rd(one(os.path.join(d, f"cluster_network_edges_{fam}*"))); ed = ed[ed["view"] == VIEW]
    t = j["headline_inclusive_min3_recovered"]["tmudr_ALL"]; ev = cs[cs.what.str.startswith("locus_match")].set_index("key").n.to_dict(); et = ed.edge_type.value_counts().to_dict()
    N[fam] = dict(records=u["rows"], masked=u["excluded_interval"], rejected=u["rejected_not_excluded"], Gar=u["eligible"]["Gar"], Mac=u["eligible"]["Mac"],
                  Gar_ann=u["eligible_annotated"]["Gar"], Mac_ann=u["eligible_annotated"]["Mac"], og=int(ms.loc["OG", "group_columns"]), grp=int(ms.loc["HOG", "group_columns"]),
                  res=int(ms.loc["HOG", "residual_group_columns"]), cl_Gar=v["loci"].get("Gar cluster", 0), cl_Mac=v["loci"].get("Mac cluster", 0),
                  comp=int(cs[cs.what == "components by multiplicity"].n.sum()), comp11=int(cs[(cs.what == "components by multiplicity") & (cs.key == "Gar 1 : Mac 1")].n.sum()),
                  st=v["cluster_loci_by_state"], ev_gs=ev.get("genespace_collinearity", 0), ev_wga=ev.get("whole_genome_alignment", 0), ev_win=ev.get("oto_neighbour_window", 0), ev_km=ev.get("flank_kmer_anchor", 0),
                  nodes_cl=int((nd.node_kind == "cluster_locus").sum()), nodes_dis=int((nd.node_kind != "cluster_locus").sum()), e_pos=et.get("positional", 0), e_og=et.get("composition_OG", 0),
                  e_grp=et.get("composition_HOG", 0), e_res=(int((ed[ed.edge_type == "composition_HOG"].edge_class == "shared residual group only").sum()) if "edge_class" in ed.columns else -1), e_unc=et.get("uncertain_dispersed", 0), t=t, disc=j.get("discordance", {}))
fams = list(N)
_aud = glob.glob(os.path.join(HERE, '..', 'RESULTS', 'FIGURE_by_coordinator', 'matrices_network_' + RUN, 'AUDIT_FP08_layers_*.tsv'))
_cop = pd.read_csv(_aud[0], sep='\t').set_index('family').copies.to_dict() if _aud else {}
for _f in fams: N[_f]['in_og'] = _cop.get(_f)
def line(fmt): return [(f, fmt(N[f])) for f in fams]
BOX = [
    ("1  Copy catalogue", "every candidate copy of the family\nin the two haplotypes", line(lambda n: f"{n['records']} records: {n['Gar']} Gar + {n['Mac']} Mac counted;\n{n['rejected']} rejected, {n['masked']} in masked LG15 intervals")),
    ("2  Orthogroups", "sequence-similarity groups\n(OrthoFinder, 17 species)", line(lambda n: (f"{n['in_og']} of the {n['Gar'] + n['Mac']} counted copies\nlie in {n['og']} orthogroups" if n.get('in_og') else f"{n['og']} orthogroups"))),
    ("3  Position between haplotypes", "GENESPACE run on orthogroups, 5 genomes;\nplus alignment, neighbour window, flank k-mers", line(lambda n: f"cluster matches supported by: GENESPACE {n['ev_gs']},\nalignment {n['ev_wga']}, window {n['ev_win']}, k-mers {n['ev_km']}")),
    ("4  Tree groups", "groups at the common ancestor of the two species\n(the node also holds the C. apus and\nC. dussumieri copies)", line(lambda n: f"{n['grp']} groups, of which {n['res']} residual\n(may hold more than one ancestral gene)")),
    ("5  Clusters and their matches", "cluster = copies within 500 kb, at least 3;\nmatched = same position in the other haplotype", line(lambda n: f"{n['cl_Gar']} Gar + {n['cl_Mac']} Mac clusters;\n{n['comp']} matched sets ({n['comp11']} one-to-one);\ncounterpart unresolved: {n['st'].get('Gar unresolved', 0)} Gar, {n['st'].get('Mac unresolved', 0)} Mac")),
    ("6  Matrices and network of clusters", "cluster x orthogroup, cluster x tree group;\nnodes = loci, links = position or shared groups", line(lambda n: f"{n['nodes_cl']} cluster + {n['nodes_dis']} dispersed loci;\nlinks: position {n['e_pos']}, shared orthogroup {n['e_og']},\nshared tree group {n['e_grp']}" + (f" ({n['e_res']} residual only)" if n['e_res'] >= 0 else "") + f", uncertain {n['e_unc']}")),
    ("7  Where the copies are", "T = in matched clusters (M) + dispersed (D)\n+ in a cluster whose counterpart\nis unresolved (R)", line(lambda n: f"Gar {n['t']['Gar_T']} = {n['t']['Gar_M']} + {n['t']['Gar_D']} + {n['t']['Gar_R']}\nMac {n['t']['Mac_T']} = {n['t']['Mac_M']} + {n['t']['Mac_D']} + {n['t']['Mac_R']}\nno cluster is called absent (U = 0 by rule)")),
    ("8  Recovered copies", "pseudogene records, new gene models,\nunannotated candidates added to\nannotated copies", line(lambda n: f"annotated {n['Gar_ann']} Gar / {n['Mac_ann']} Mac\n-> with recovered {n['Gar']} Gar / {n['Mac']} Mac")),
]
W, H = 10, 7.4; fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
ax.text(0.15, H - 0.2, "HOGweave: from copies to clusters, with the counts of one run", fontsize=12.5, fontweight="bold", va="top")
for i, f in enumerate(fams): ax.text(0.15 + i * 2.4, H - 0.62, "\u25a0 " + FAMN[f], fontsize=9, color=FAMC[f], va="top", fontweight="bold")
bw, bh = 2.3, 2.55; xs = [0.15 + k * (bw + 0.15) for k in range(4)]; ys = [H - 1.05 - bh, H - 1.05 - 2 * bh - 0.45]
pos = [(xs[k], ys[0]) for k in range(4)] + [(xs[3 - k], ys[1]) for k in range(4)]
rows = []
for (title, what, cnt), (x, y) in zip(BOX, pos):
    ax.add_patch(FancyBboxPatch((x, y), bw, bh, boxstyle="round,pad=0,rounding_size=0.08", fc="#fafafa", ec=INK, lw=0.8))
    ax.add_patch(FancyBboxPatch((x, y + bh - 0.36), bw, 0.36, boxstyle="round,pad=0,rounding_size=0.08", fc="#e9e9e9", ec=INK, lw=0.8))
    ax.text(x + 0.08, y + bh - 0.18, title, fontsize=8.6, fontweight="bold", va="center")
    ax.text(x + 0.08, y + bh - 0.46, what, fontsize=6.9, color=MID, va="top", linespacing=1.25)
    yy = y + bh - 1.14
    for f, s in cnt:
        ax.text(x + 0.08, yy, s, fontsize=6.7, color=FAMC[f], va="top", linespacing=1.25); yy -= 0.19 * (s.count("\n") + 1) + 0.16
        rows.append(dict(box=title, family=f, text_shown=s.replace("\n", " ")))
arr = dict(arrowstyle="-|>", mutation_scale=11, lw=1.1, color=INK)
for k in range(3): ax.add_patch(FancyArrowPatch((xs[k] + bw, ys[0] + bh / 2), (xs[k + 1], ys[0] + bh / 2), **arr))
ax.add_patch(FancyArrowPatch((xs[3] + bw / 2, ys[0]), (xs[3] + bw / 2, ys[1] + bh), **arr))
for k in range(3, 0, -1): ax.add_patch(FancyArrowPatch((xs[k], ys[1] + bh / 2), (xs[k - 1] + bw, ys[1] + bh / 2), **arr))
ax.text(0.15, ys[1] - 0.22, "Planned, not in these counts: per-fish copy number and presence from reads, read against candidate inversions and pedigree components; "
        "tree groups for all families once the hierarchical orthogroups of the 17-species run exist.", fontsize=7, color=MID, va="top", wrap=True)
ax.text(0.15, 0.12, STAMP, fontsize=6.6, color=INK if OF_RECORD else "#b03a2e", va="bottom")
base = os.path.join(OUT, f"FIGURE_workflow_real_counts_{RUN}"); fig.savefig(base + ".pdf"); fig.savefig(base + ".png", dpi=DPI); plt.close(fig)
pd.DataFrame(rows).to_csv(base + "_NUMBERS_SHOWN.tsv", sep="\t", index=False); print(pd.DataFrame(rows).to_string())
