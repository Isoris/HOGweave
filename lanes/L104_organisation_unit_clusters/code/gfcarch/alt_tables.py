"""Sensitivity to the cluster rule. Another rule = another cluster table through the same input path; two finished runs are
compared here on the loci they share. Homologous pairs are carried to another cluster table by member overlap only (the
correspondence itself still comes from the independent anchors of the source pair table)."""
import os
import pickle

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

from . import inputs as I


def load_state(run_dir):
    with open(os.path.join(run_dir, "run_state_location.txt"), encoding="utf-8") as fh:
        p = fh.read().strip()
    with open(p, "rb") as fh:
        return pickle.load(fh)


def map_pairs(pairs_cfg, source_clusters_cfg, target_clusters_cfg, to, min_share=0.5):
    """pairs between SOURCE clusters -> pairs between TARGET clusters. A source cluster maps to every target cluster of the
    same family and haplotype that holds >= min_share of the target's members or of the source's members; ambiguous
    (several targets) mappings are kept, each row says how many. -> number of rows written"""
    src = I.read_clusters(source_clusters_cfg)
    tgt = I.read_clusters(target_clusters_cfg)
    df = pd.read_csv(pairs_cfg["path"], sep="\t", comment="#", dtype=str, keep_default_na=False)
    cm = pairs_cfg["column_map"]
    smem = {r.cluster_id: (r.family_id, r.hap, set(r.members)) for r in src.itertuples()}
    by = {}
    for r in tgt.itertuples():
        by.setdefault((r.family_id, r.hap), []).append((r.cluster_id, set(r.members)))

    def hits(cid):
        if cid not in smem:
            return []
        fam, hap, mem = smem[cid]
        out = []
        for tid, tm in by.get((fam, hap), []):
            sh = len(mem & tm)
            if sh and (sh / len(tm) >= min_share or sh / len(mem) >= min_share):
                out.append((tid, sh, sh / len(mem), sh / len(tm)))
        return out
    rows, seen = [], set()
    for r in df.to_dict("records"):
        A, B = hits(r[cm["cluster_a"]]), hits(r[cm["cluster_b"]])
        # a source cluster split under the target rule: only the fragment holding most of its members is carried
        # (fragment-to-fragment homology is not established by the source anchors); the row says how many fragments there are
        nA, nB = len(A), len(B)
        A = sorted(A, key=lambda x: (-x[1], x[0]))[:1]
        B = sorted(B, key=lambda x: (-x[1], x[0]))[:1]
        for ta, sa, fa, ga in A:
            for tb, sb, fb, gb in B:
                if (ta, tb) in seen:
                    continue
                seen.add((ta, tb))
                rows.append(dict(pair_id=f'{r.get(cm.get("pair_id", ""), "")}>{len(rows) + 1}', cluster_a=ta, cluster_b=tb,
                                 klass=r.get(cm.get("class", ""), ""), support=r.get(cm.get("support", ""), ""),
                                 source_pair=r.get(cm.get("pair_id", ""), ""), source_cluster_a=r[cm["cluster_a"]], source_cluster_b=r[cm["cluster_b"]],
                                 share_of_source_a=round(fa, 3), share_of_target_a=round(ga, 3), share_of_source_b=round(fb, 3), share_of_target_b=round(gb, 3),
                                 n_targets_a=nA, n_targets_b=nB))
    with open(to, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"# homologous cluster pairs carried from {pairs_cfg['path']} to the clusters of {target_clusters_cfg['path']} by member overlap (>= {min_share} of either member set)\n")
        fh.write("# the correspondence class and support are those of the source pair (independent anchors); n_targets > 1 = the source cluster is split under this rule\n")
        pd.DataFrame(rows).to_csv(fh, sep="\t", index=False, lineterminator="\n")
    return len(rows)


def _members(state, c):
    return frozenset(u["gene_id"] for u in state["units"][c] if u["is_core"])


def compare_runs(dir_a, dir_b, to=None, name_a=None, name_b=None):
    """two runs (two cluster rules): loci with the SAME member set are shared loci; ARI of the Ward cuts on them; shift of
    every feature on them; and what each rule's model holds. -> rows"""
    A, B = load_state(dir_a), load_state(dir_b)
    name_a, name_b = name_a or A["label"], name_b or B["label"]
    ka = {(A["qc"][c]["hap"], _members(A, c)): c for c in A["units"]}
    kb = {(B["qc"][c]["hap"], _members(B, c)): c for c in B["units"]}
    shared = [(ka[k], kb[k]) for k in ka if k in kb]
    rows = [dict(dimension="cluster rule", configuration="loci with identical member sets", statistic="count", value=len(shared),
                 n_loci=len(shared), note=f"{len(ka)} loci under A, {len(kb)} under B", rule_a=name_a, rule_b=name_b)]
    for mm in sorted(set(A["fits"]) & set(B["fits"])):
        fa, fb = A["fits"][mm], B["fits"][mm]
        rows.append(dict(dimension="cluster rule", configuration=f"minimum {mm} member genes", statistic="verdict A | verdict B", value=float("nan"),
                         n_loci=fa.get("n", 0), note=f"A ({fa.get('n', 0)} loci): {fa.get('verdict')} | B ({fb.get('n', 0)} loci): {fb.get('verdict')}", rule_a=name_a, rule_b=name_b))
        if "ward" not in fa or "ward" not in fb:
            continue
        ia = {c: i for i, c in enumerate(fa["design"]["ids"])}
        ib = {c: i for i, c in enumerate(fb["design"]["ids"])}
        sh = [(a, b) for a, b in shared if a in ia and b in ib]
        for k in sorted(set(fa["ward"]) & set(fb["ward"])):
            if len(sh) >= 5:
                rows.append(dict(dimension="cluster rule", configuration=f"minimum {mm} member genes; Ward k = {k}",
                                 statistic="adjusted Rand index on the loci both rules call with the same members",
                                 value=float(adjusted_rand_score([fa["ward"][k][ia[a]] for a, _ in sh], [fb["ward"][k][ib[b]] for _, b in sh])),
                                 n_loci=len(sh), rule_a=name_a, rule_b=name_b))
        # centre and spread of every model feature under the two rules (all loci of each model)
        for j, n in enumerate(fa["design"]["names"]):
            if n in fb["design"]["names"]:
                xa, xb = fa["design"]["T"][:, j], fb["design"]["T"][:, fb["design"]["names"].index(n)]
                rows.append(dict(dimension="cluster rule: feature distribution", configuration=f"minimum {mm} member genes; {n}",
                                 statistic="median (IQR) under A | under B", value=float(np.median(xb) - np.median(xa)), n_loci=len(xa),
                                 note=f"A {np.median(xa):.3g} ({np.percentile(xa, 25):.3g}-{np.percentile(xa, 75):.3g}), n {len(xa)} | "
                                      f"B {np.median(xb):.3g} ({np.percentile(xb, 25):.3g}-{np.percentile(xb, 75):.3g}), n {len(xb)}", rule_a=name_a, rule_b=name_b))
    if to:
        with open(to, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(f"# comparison of two runs of gfcarch on two cluster rules\n# A = {name_a} ({dir_a})\n# B = {name_b} ({dir_b})\n")
            pd.DataFrame(rows).to_csv(fh, sep="\t", index=False, lineterminator="\n", float_format="%.6g")
    return rows
