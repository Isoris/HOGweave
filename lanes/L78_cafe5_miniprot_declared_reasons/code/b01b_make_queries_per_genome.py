"""L78 B1 v2: per-genome query files (the universal 1,128-protein file made one 51-Mb chromosome take > 4 min).
For each target genome: for every focus orthogroup, representatives = up to 2 members (the two longest) from each of 8 proteomes of
independent annotation (Gar LiftOn of C. gariepinus RefSeq, C. fuscus GWH maker, I. punctatus, S. aristotelis, T. fulvidraco,
P. hypophthalmus, N. graeffei RefSeq, A. melas GenBank), plus ALL members of the target's own proteome (to mark annotated loci),
plus the 20 POS- / 20 NEG- control proteins. Header as in b01: >OG|species|protein|role.
usage: python b01b_make_queries_per_genome.py   (light; reads queries_L78.faa written by b01)
"""
import os
from collections import defaultdict
MP = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L78_2026-12-02\miniprot"
GENOME_SPECIES = {"Gar": "Clarias_gariepinus", "Mac": "Clarias_macrocephalus", "C_fuscus": "Clarias_fuscus", "C_apus": "Channallabes_apus",
                  "I_punctatus": "Ictalurus_punctatus", "I_furcatus": "Ictalurus_furcatus", "A_melas": "Ameiurus_melas",
                  "S_aristotelis": "Silurus_aristotelis", "S_meridionalis": "Silurus_meridionalis", "T_fulvidraco": "Tachysurus_fulvidraco",
                  "T_vachellii": "Tachysurus_vachellii", "H_wyckioides": "Hemibagrus_wyckioides", "P_hypophthalmus": "Pangasianodon_hypophthalmus"}
REP = ["Clarias_gariepinus", "Clarias_fuscus", "Ictalurus_punctatus", "Silurus_aristotelis", "Tachysurus_fulvidraco",
       "Pangasianodon_hypophthalmus", "Neoarius_graeffei", "Ameiurus_melas"]
recs = []; h = None
for line in open(os.path.join(MP, "queries_L78.faa")):
    line = line.rstrip("\n")
    if line.startswith(">"):
        h = line[1:]; recs.append([h, ""])
    else:
        recs[-1][1] += line
by = defaultdict(list)
for h, s in recs:
    og, sp, pid, role = h.split("|")
    by[(og, sp, role)].append((len(s), h, s))
for lab, tsp in GENOME_SPECIES.items():
    out = []
    for (og, sp, role), L in by.items():
        if role != "member":
            out += [(hh, ss) for _, hh, ss in L]
        elif sp == tsp:
            out += [(hh, ss) for _, hh, ss in L]
        elif sp in REP:
            out += [(hh, ss) for _, hh, ss in sorted(L, reverse=True)[:2]]
    seen = set(); uniq = []
    for hh, ss in out:
        if hh not in seen:
            seen.add(hh); uniq.append((hh, ss))
    with open(os.path.join(MP, f"queries_{lab}.faa"), "w", newline="\n") as f:
        for hh, ss in uniq:
            f.write(">" + hh + "\n" + ss + "\n")
    print(lab, len(uniq))
