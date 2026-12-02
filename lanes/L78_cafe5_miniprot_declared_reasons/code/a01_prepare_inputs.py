"""L78 A1/A2: CAFE5 inputs.
Trees: tree1 = LSD2 dated tree of record (WL41 primary calibration, Ma), Cranoglanis pruned, C. dussumieri grafted;
       tree2 = OrthoFinder STAG species tree rerooted on T. rosablanca, mean-path-length ultrametric, root = 143.98 (relative,
       scaled to tree1's root age).
Counts: OrthoFinder 2.5.5 rerun (galaxy_of17_v255) orthogroups2.tsv; root-presence + spread filters per taxon set.
Run: python code\\a01_prepare_inputs.py   (light: < 200 MB, < 1 min)
"""
import os, re, sys, hashlib, json
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import l78tree as T

LANE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L78_cafe5_miniprot_declared_reasons"
OUT = os.path.join(LANE, "RESULTS", "A1_inputs")
DOUT = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L78_2026-12-02\cafe_inputs"
os.makedirs(OUT, exist_ok=True); os.makedirs(DOUT, exist_ok=True)
OG = r"D:\_WL_orthofinder_17sp_rerun_2026-12-01\galaxy_of17_v255\orthogroups2.tsv"
STAG = r"D:\_WL_orthofinder_17sp_rerun_2026-12-01\galaxy_of17_v255\species_tree_label.newick"
NEX = r"D:\_WL41_species_tree_2026-12-01\dating\LGR3_current\primary.timetree.nex"
L75COUNTS = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L75_find_deep_dive_families_by_declared_reason\RESULTS\TAB_p02_counts_17species_2026-12-02.tsv"
log = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); log.append(s)
def md5(p):
    h = hashlib.md5(); h.update(open(p, "rb").read()); return h.hexdigest()

# ---------------- counts
og = pd.read_csv(OG, sep="\t", dtype=str).fillna("")
sp = [c for c in og.columns if c != "Orthogroup"]
cnt = pd.DataFrame({"Orthogroup": og["Orthogroup"]})
for s in sp:
    cnt[s] = og[s].map(lambda x: 0 if x.strip() == "" else len([g for g in x.split(",") if g.strip()]))
say("orthogroups2.tsv md5", md5(OG), "OGs", len(cnt), "species", len(sp))
l75 = pd.read_csv(L75COUNTS, sep="\t").rename(columns={"orthogroup": "Orthogroup"})
m = cnt.merge(l75, on="Orthogroup", suffixes=("", "_l75"))
diff = sum((m[s] != m[s + "_l75"]).sum() for s in sp)
say("check vs L75 TAB_p02 counts: OGs matched", len(m), "cells differing", diff)
cnt.to_csv(os.path.join(DOUT, "counts_17_all.tsv"), sep="\t", index=False)

# ---------------- tree 1 (dated, LSD2)
nex = open(NEX).read()
t1s = re.search(r"tree 1 = (.*;)", nex).group(1)
t1 = T.parse(t1s)
for t in t1.tips():
    t.name = re.sub(r"^GC[AF]_[^_]+_(.+)\.chromosomes\.sorted$", r"\1", t.name)
say("tree1 tips (record):", sorted(t.name for t in t1.tips()))
age, dist, H = T.heights(t1)
rt = [dist[id(t)] for t in t1.tips()]
say("tree1 root-to-tip range (Ma)", round(min(rt), 4), round(max(rt), 4))
dropped_record = [n for n in [t.name for t in t1.tips()] if n not in sp]
added = [s for s in sp if s not in [t.name for t in t1.tips()]]
say("in record tree, not in OrthoFinder:", dropped_record, "| in OrthoFinder, not in record tree:", added)
t1 = T.prune(t1, dropped_record)
age, dist, H = T.heights(t1)
# graft C. dussumieri on the branch Clariidae crown -> (C. gariepinus + Ch. apus), at the midpoint (STAG: dussumieri sister to gari+apus)
ga = T.mrca(t1, ["Clarias_gariepinus", "Channallabes_apus"])
par = ga.parent
a_new = (age[id(par)] + age[id(ga)]) / 2
nn = T.Node(); dn = T.Node("Clarias_dussumieri")
i = par.children.index(ga); par.children[i] = nn; nn.parent = par
nn.children = [ga, dn]; ga.parent = nn; dn.parent = nn
age[id(nn)] = a_new; age[id(dn)] = 0.0
say("graft C. dussumieri: new node age (Ma)", round(a_new, 4), "between", round(age[id(par)], 4), "and", round(age[id(ga)], 4))
# zero-length internal branches -> 0.5 Ma
for n in t1.nodes():
    if n.parent is not None and not n.is_tip() and age[id(n.parent)] - age[id(n)] < 0.5:
        old = age[id(n)]; age[id(n)] = age[id(n.parent)] - 0.5
        say("zero-length branch above", sorted(t.name for t in n.tips()), ": node age", round(old, 4), "->", round(age[id(n)], 4))
for k in age: age[k] = round(age[k], 4)
T.from_ages(t1, age)

# ---------------- tree 2 (STAG, rerooted on T. rosablanca, MPL)
st = T.parse(open(STAG).read())
# STAG: (Plotosus:a,(Trich:b,N2:c)N1:a2)N0  -> (Trich:b/2,(Plotosus:a+a2,N2:c):b/2)
plo = [c for c in st.children if c.is_tip()][0]
n1 = [c for c in st.children if not c.is_tip()][0]
tr = [c for c in n1.children if c.is_tip()][0]
n2 = [c for c in n1.children if not c.is_tip()][0]
say("STAG root children:", plo.name, "| N1 children:", tr.name, n2.name)
b = tr.length
r2 = T.Node(); inn = T.Node()
tr.length = b / 2; tr.parent = r2
inn.length = b / 2; inn.parent = r2
plo.length = plo.length + n1.length; plo.parent = inn
n2.parent = inn
inn.children = [plo, n2]; r2.children = [tr, inn]
t2 = r2
for n in t2.nodes():
    if not n.is_tip(): n.name = None
ROOT_AGE = age[id(t1)]
a2 = T.mpl_ages(t2, ROOT_AGE)
for k in a2: a2[k] = round(a2[k], 4)
T.from_ages(t2, a2)
mn = min(n.length for n in t2.nodes() if n.parent is not None)
say("tree2 MPL root age", ROOT_AGE, "min branch", mn)

def check(t, label):
    a, d, H = T.heights(t)
    rt = [d[id(x)] for x in t.tips()]
    bin_ok = all(len(n.children) in (0, 2) for n in t.nodes())
    say(label, "tips", len(t.tips()), "binary", bin_ok, "root-to-tip", round(min(rt), 4), round(max(rt), 4),
        "min branch", round(min(n.length for n in t.nodes() if n.parent is not None), 4))
    cl = T.mrca(t, ["Clarias_fuscus", "Clarias_gariepinus"]) if {"Clarias_fuscus", "Clarias_gariepinus"} <= {x.name for x in t.tips()} else None
    if cl is not None:
        say("   Clariidae crown age", round(a[id(cl)], 3), "stem from", round(a[id(cl.parent)], 3))

sets = {
    "17": sp,
    # project 13-taxon set: without the four projected proteomes (C. apus, C. dussumieri from C. gariepinus RefSeq; P. lineatus
    # from N. graeffei RefSeq; T. rosablanca from I. punctatus RefSeq)
    "13": [s for s in sp if s not in ("Channallabes_apus", "Clarias_dussumieri", "Plotosus_lineatus", "Trichomycterus_rosablanca")],
    # one proteome per annotation source: 13-set minus the Mac LiftOn set (Clariidae = Gar LiftOn of RefSeq + C. fuscus maker)
    "12": [s for s in sp if s not in ("Channallabes_apus", "Clarias_dussumieri", "Plotosus_lineatus", "Trichomycterus_rosablanca",
                                      "Clarias_macrocephalus")],
}
import copy
trees = {}
for tname, tt in (("t1", t1), ("t2", t2)):
    for sname, ss in sets.items():
        t = copy.deepcopy(tt)
        t = T.prune(t, [x.name for x in t.tips() if x.name not in ss])
        t.length = 0.0
        # re-derive lengths from ages to keep exact ultrametry after pruning
        a, d, H = T.heights(t)
        check(t, f"{tname}_{sname}")
        nw = T.write(t, 4)
        open(os.path.join(DOUT, f"tree_{tname}_{sname}.nwk"), "w").write(nw + "\n")
        open(os.path.join(OUT, f"tree_{tname}_{sname}.nwk"), "w").write(nw + "\n")
        trees[(tname, sname)] = t

# ---------------- filters per set (root split taken from tree1 of the set; tree2 has the same root split)
rows = []
CLA = ["Channallabes_apus", "Clarias_dussumieri", "Clarias_fuscus", "Clarias_gariepinus", "Clarias_macrocephalus"]
inputs = dict(sets)
inputs["17x"] = sets["17"]   # 17 taxa, crown-Siluroidei presence filter (rescues families absent from projected T. rosablanca)
for sname, ss in inputs.items():
    base = "17" if sname == "17x" else sname
    t = trees[("t1", base)]
    t2r = trees[("t2", base)]
    if sname == "17x":
        sil = [x for x in ss if x != "Trichomycterus_rosablanca"]
        A = [x for x in sil if x in CLA]; B = [x for x in sil if x not in CLA]
        A2, B2 = A, B
        same_root = "n/a (filter on the crown-Siluroidei split of tree 1)"
    else:
        A = [x.name for x in t.children[0].tips()]; B = [x.name for x in t.children[1].tips()]
        A2 = sorted(x.name for x in t2r.children[0].tips()); B2 = sorted(x.name for x in t2r.children[1].tips())
        same_root = sorted([sorted(A), sorted(B)]) == sorted([A2, B2])
    c = cnt[["Orthogroup"] + ss].copy()
    n0 = len(c)
    anyg = c[ss].sum(axis=1) > 0
    # presence on both sides of the root of tree 1 AND of tree 2 (same family set for both trees)
    root_ok = (c[A].sum(axis=1) > 0) & (c[B].sum(axis=1) > 0) & (c[A2].sum(axis=1) > 0) & (c[B2].sum(axis=1) > 0)
    spread = c[ss].max(axis=1) - c[ss].min(axis=1)
    keep = anyg & root_ok
    small = c[keep & (spread < 100)]; large = c[keep & (spread >= 100)]
    rows.append(dict(set=sname, taxa=len(ss), root_side_A=";".join(sorted(A)), root_side_B=";".join(sorted(B)), tree2_same_root_split=same_root,
                     tree2_side_A=";".join(sorted(A2)), tree2_side_B=";".join(sorted(B2)),
                     orthogroups=n0, no_gene_in_set=int((~anyg).sum()), dropped_not_on_both_root_sides=int((anyg & ~root_ok).sum()),
                     kept=int(keep.sum()), small_spread_lt100=len(small), large_spread_ge100=len(large)))
    for nm, df in (("small", small), ("large", large)):
        o = df.rename(columns={"Orthogroup": "Family ID"})
        o.insert(0, "Desc", "(null)")
        o.to_csv(os.path.join(DOUT, f"counts_{sname}_{nm}.tsv"), sep="\t", index=False)
    say("set", sname, rows[-1])
pd.DataFrame(rows).to_csv(os.path.join(OUT, "A2_filters_per_set_2026-12-02.tsv"), sep="\t", index=False)
open(os.path.join(LANE, "logs", "a01_prepare_inputs.log"), "w").write("\n".join(log) + "\n")
say("done")
