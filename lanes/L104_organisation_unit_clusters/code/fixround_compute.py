"""Lane L104 fix round after the verifier (2 Dec 2026): three recomputations on the finished run 2, nothing refitted.

    python -B fixround_compute.py

(C4) class-dependent features (gfcarch features.F_CLASSDEP) recomputed on the path WITHOUT the members that have no protein, so that
     a member without sequence class is not counted as one class of its own; spacing / orientation / interruption features stay
     those of the full path. Module statements of the reduced path are drawn with the same seeds as the run.
(C5) TRIM-G06 without the path unit Gar:LOC128541170 (a copy of the cluster table of record that is not a unit member because an
     unannotated member record is nested in it): the interruption features before and after.
(C3) sequence classes cut inside the pool of ONE cluster (sensitivity: the classes of record of this lane use the family-unit pool).
Outputs in the run folder: fixround_class_features_protein_only_L104.tsv, fixround_extra_L104.json"""
import hashlib
import json
import os
import pickle
import random
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l104_paths as L                      # noqa: E402
from gfcarch import features as F           # noqa: E402
from gfcarch import modules as M            # noqa: E402
from gfcarch import paths as P              # noqa: E402
from gfcarch import seqclass as S           # noqa: E402

NOCLASS = re.compile(r"^u[A-Z]+$")
NESTED = {"TRIM-G06": ["LOC128541170"]}
INTERRUPT = ["uninterrupted_step_fraction", "intervening_per_step", "steps_ge2_intervening_fraction", "intervening_unit_fraction"]


def store(cfg, fam):
    akey = hashlib.sha1(repr(sorted(cfg["align"].items())).encode()).hexdigest()[:8]
    with np.load(os.path.join(cfg["similarity_cache_dir"], f"simstore_{fam}_{akey}.npz"), allow_pickle=False) as z:
        return S.Similarity([str(x) for x in z["ids"]], z["ident"], z["cov"], z["sim"])


def fingerprint(c, units, st, sims, cfg, cuts):
    f, h = st["qc"][c]["family_id"], st["qc"][c]["hap"]
    s = sims[f]
    simf = lambda a, b: s.get(f"{h}|{a}", f"{h}|{b}", "sim")                                   # noqa: E731
    lab = {k: {u["gene_id"]: st["labels"][k][f].get(f"{h}|{u['gene_id']}", "?") for u in P.members(units)} for k in cuts}
    stc = {k: M.analyse(units, lab[k], random.Random(f'{cfg["seed"]}|{c}|{k}'), cfg, sim=simf, nulls=True)["statements"] for k in cuts}
    v, _ = F.fingerprint(units, lab, simf, cfg, random.Random(f'{cfg["seed"]}|{c}|features'), statements_by_cut=stc)
    return v


def main():
    with open(os.path.join(L.RUN, "run_state_L104.pkl"), "rb") as fh:
        st = pickle.load(fh)
    cfg, cuts = st["cfg"], list(st["cuts"])
    dk = "%g" % cfg["class_display_identity"]
    sims = {f: store(cfg, f) for f in L.UNITS}
    names = sorted(F.F_CLASSDEP)
    rows, pool = [], {}
    for c, us in st["units"].items():
        f, h = st["qc"][c]["family_id"], st["qc"][c]["hap"]
        mem = P.members(us)
        dl = {u["gene_id"]: st["labels"][dk][f].get(f"{h}|{u['gene_id']}", "?") for u in mem}
        drop = {g for g, l in dl.items() if NOCLASS.match(l)}
        r = dict(cluster_id=c, n_members=len(mem), n_members_without_sequence_class=len(drop), share_without_sequence_class=round(len(drop) / len(mem), 4))
        red = P.finish_path([dict(u) for u in us if not (u["is_core"] and u["gene_id"] in drop)])
        if len(P.members(red)) >= 1:
            v = fingerprint(c, red, st, sims, cfg, cuts)
            for n in names:
                r["raw__" + n] = v.get(n, float("nan"))
        else:
            for n in names:
                r["raw__" + n] = float("nan")
        rows.append(r)
        # sequence classes inside the pool of this cluster alone
        ids = [f"{h}|{u['gene_id']}" for u in mem if u["gene_id"] not in drop]
        if len(ids) >= 1:
            ix = [sims[f].idx[g] for g in ids]
            sub = S.Similarity(ids, sims[f].ident[np.ix_(ix, ix)], sims[f].cov[np.ix_(ix, ix)], sims[f].sim[np.ix_(ix, ix)])
            lb, _, _ = S.classes(sub, cfg["class_display_identity"], cfg["class_min_coverage"], cfg["class_linkage"])
            cnt = {}
            for g in ids:
                cnt[lb[g]] = cnt.get(lb[g], 0) + 1
            unit_cnt = {}
            for g in ids:
                unit_cnt[dl[g.split("|", 1)[1]]] = unit_cnt.get(dl[g.split("|", 1)[1]], 0) + 1
            pool[c] = dict(classes_cluster_pool=len(cnt), largest_class_cluster_pool=max(cnt.values()), classes_unit_pool=len(unit_cnt), largest_class_unit_pool=max(unit_cnt.values()), members_with_protein=len(ids))
        else:
            pool[c] = dict(classes_cluster_pool=0, largest_class_cluster_pool=0, classes_unit_pool=0, largest_class_unit_pool=0, members_with_protein=0)
    cols = ["cluster_id", "n_members", "n_members_without_sequence_class", "share_without_sequence_class"] + ["raw__" + n for n in names]
    L.write_tsv(os.path.join(L.RUN, "fixround_class_features_protein_only_L104.tsv"), rows, cols,
                L.HEAD + ["fix round (verifier C4): class-dependent features of gfcarch (features.F_CLASSDEP) recomputed on the path without the members that have no protein; same seeds; every other feature of a cluster stays that of the full path"])
    nested = {}
    for c, genes in NESTED.items():
        us = st["units"][c]
        a = fingerprint(c, us, st, sims, cfg, cuts)
        red = P.finish_path([dict(u) for u in us if u["gene_id"] not in genes])
        b = fingerprint(c, red, st, sims, cfg, cuts)
        nested[c] = dict(genes=genes, unit_kind=[u["unit_kind"] for u in us if u["gene_id"] in genes], other_family_id=[u["other_family_id"] for u in us if u["gene_id"] in genes],
                         other_genes_before=sum(u["unit_kind"] == "other_gene" for u in us), other_genes_after=sum(u["unit_kind"] == "other_gene" for u in red),
                         before={n: a[n] for n in INTERRUPT}, after={n: b[n] for n in INTERRUPT},
                         features_changed=sorted(n for n in F.F_NAMES if not (a[n] == b[n] or (a[n] != a[n] and b[n] != b[n]))))
        print(c, json.dumps(nested[c]))
    pools = {f: dict(copies=len(sims[f].ids), with_protein=int(np.sum(~np.isnan(np.diag(sims[f].ident))))) for f in L.UNITS}
    with open(os.path.join(L.RUN, "fixround_extra_L104.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(nested=nested, cluster_pool=pool, unit_pools=pools, class_dependent_features=names), fh, indent=1)
    print("unit pools:", pools, "| class-dependent features:", names)
    for c in ("TRIM-G06", "TRIM-M13"):
        print(c, pool[c])
    print("clusters with >= 20 % members without sequence class:", sum(r["share_without_sequence_class"] >= 0.2 for r in rows))


if __name__ == "__main__":
    main()
