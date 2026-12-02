"""Lane L104 step 4: the unit clusters projected onto the FITTED model of the run of record (no refit).

    python -B project_units.py

The model of record (primary: minimum 5 member genes, 385 loci) is rebuilt from the features table of the record run exactly
as gfcarch does in its element-removal step (additions_run.Additions.model + step_damage.vec): shape.design gives the kept
features, their centre / scale (median, IQR), the clip and the group weights; shape.pca gives the loadings. A unit cluster
is scaled with THESE centres and scales and placed with THESE loadings; nothing of the unit clusters enters the model.
Regression: the record loci projected the same way reproduce cluster_architecture_pca_scores.tsv of the record run."""
import json
import math
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l104_paths as L                      # noqa: E402
from gfcarch import features as F           # noqa: E402
from gfcarch import shape as SH             # noqa: E402

MIN = 5


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def table_of(run_dir):
    f = pd.read_csv(os.path.join(run_dir, "cluster_architecture_features.tsv"), sep="\t", comment="#", low_memory=False).set_index("cluster_id")
    return {c: {n: fnum(f.loc[c, "raw__" + n]) for n in F.F_NAMES if ("raw__" + n) in f.columns} for c in f.index}


def main():
    with open(os.path.join(L.L21_RUN, "cluster_architecture_config_used.json"), encoding="utf-8") as fh:
        cfg = json.load(fh)["config"]
    qc = pd.read_csv(os.path.join(L.L21_RUN, "cluster_architecture_qc_clusters.tsv"), sep="\t", comment="#", keep_default_na=False).set_index("cluster_id")
    elig = [c for c, q in qc.iterrows() if int(q["n_members_found"]) >= MIN and not q["excluded_interval"] and q["physical_locus_representative"] == c]
    rec = table_of(L.L21_RUN)
    des = SH.design(rec, elig, cfg)
    pc = SH.pca(des["X"])
    mu = des["X"].mean(axis=0)
    names, w, clip = des["names"], des["weights"], cfg["scale_clip"]
    sc = {r["feature"]: (r["center"], r["scale"]) for r in des["log"] if r["decision"] == "kept" and "center" in r}
    Lo = pc["loadings"][:6]

    def vec(v):
        x, und, ncl = [], [], 0
        for n in names:
            t = F.transform(n, v.get(n, float("nan")))
            if math.isnan(t):
                und.append(n)
                x.append(float("nan"))
                continue
            z = (t - sc[n][0]) / sc[n][1]
            ncl += abs(z) > clip
            x.append(float(np.clip(z, -clip, clip)))
        return np.array(x) * w, und, ncl
    # regression on the record loci
    ps = pd.read_csv(os.path.join(L.L21_RUN, "cluster_architecture_pca_scores.tsv"), sep="\t", comment="#").set_index("cluster_id")
    worst = 0.0
    for c in des["ids"]:
        x, und, _ = vec(rec[c])
        s = (x - mu) @ Lo.T
        worst = max(worst, float(np.max(np.abs(s[:2] - ps.loc[c, ["PC1", "PC2"]].values))))
    print(f"model of record: {len(des['ids'])} loci, {len(names)} features; regression: largest |projected - stored| axis score of the record loci = {worst:.3g}")
    sd = pc["scores"][:, :2].std(axis=0)
    uq = pd.read_csv(os.path.join(L.RUN, "cluster_architecture_qc_clusters.tsv"), sep="\t", comment="#", keep_default_na=False).set_index("cluster_id")
    ut = table_of(L.RUN)
    ap = os.path.join(L.RUN, "fixround_class_features_protein_only_L104.tsv")
    alt = {r["cluster_id"]: r for r in L.read_tsv(ap)} if os.path.exists(ap) else {}
    rows = []
    for c in uq.index:
        n = int(uq.loc[c, "n_members_found"])
        r = dict(cluster_id=c, family_id=uq.loc[c, "family_id"], haplotype=uq.loc[c, "hap"], n_members=n)
        if n < MIN:
            r["projection_state"] = f"not projected: {n} member genes < {MIN} (minimum of the model of record)"
        elif uq.loc[c, "excluded_interval"]:
            r["projection_state"] = "not projected: inside an excluded / masked assembly interval"
        else:
            x, und, ncl = vec(ut[c])
            if und:
                r["projection_state"] = "not projected: undefined model feature(s): " + ", ".join(und)
            else:
                s = (x - mu) @ Lo.T
                d = np.sqrt(((des["X"] - x) ** 2).sum(axis=1))
                j = int(np.argmin(d))
                r.update(projection_state="projected onto the model of record (not refitted)", **{f"PC{k + 1}": round(float(s[k]), 5) for k in range(len(s))},
                         PC1_in_SD_of_record_scores=round(float(s[0] / sd[0]), 4), PC2_in_SD_of_record_scores=round(float(s[1] / sd[1]), 4),
                         share_of_record_loci_with_lower_PC1=round(float((pc["scores"][:, 0] < s[0]).mean()), 4), share_of_record_loci_with_lower_PC2=round(float((pc["scores"][:, 1] < s[1]).mean()), 4),
                         nearest_record_cluster=des["ids"][j], distance_to_nearest_record_cluster=round(float(d[j]), 4), median_distance_between_record_loci=round(float(np.median(d)), 4),
                         n_features_clipped=int(ncl))
        # ---- fix round (verifier C4): class-dependent features over the members WITH a protein only
        a = alt.get(c)
        if a is not None:
            sh = float(a["share_without_sequence_class"])
            r.update(n_members_without_sequence_class=a["n_members_without_sequence_class"], share_members_without_sequence_class=a["share_without_sequence_class"],
                     ge_20pct_members_without_sequence_class="yes" if sh >= 0.2 else "no")
            if not r["projection_state"].startswith("projected"):
                r["projection_state_classes_over_members_with_protein"] = r["projection_state"]
            else:
                v2 = dict(ut[c])
                v2.update({k[5:]: fnum(v) for k, v in a.items() if k.startswith("raw__")})
                x2, und2, _ = vec(v2)
                if und2:
                    r["projection_state_classes_over_members_with_protein"] = "not projected: undefined model feature(s) without the members without protein: " + ", ".join(und2)
                else:
                    s2 = (x2 - mu) @ Lo.T
                    r.update(projection_state_classes_over_members_with_protein="projected onto the model of record (not refitted); class-dependent features over the members with a protein",
                             PC1_classes_over_members_with_protein=round(float(s2[0]), 5), PC2_classes_over_members_with_protein=round(float(s2[1]), 5),
                             shift_PC1=round(float(s2[0] - s[0]), 5), shift_PC2=round(float(s2[1] - s[1]), 5))
        rows.append(r)
    cols = ["cluster_id", "family_id", "haplotype", "n_members", "n_members_without_sequence_class", "share_members_without_sequence_class", "ge_20pct_members_without_sequence_class",
            "projection_state_classes_over_members_with_protein", "PC1_classes_over_members_with_protein", "PC2_classes_over_members_with_protein", "shift_PC1", "shift_PC2", "projection_state"] + [f"PC{k + 1}" for k in range(6)] + \
           ["PC1_in_SD_of_record_scores", "PC2_in_SD_of_record_scores", "share_of_record_loci_with_lower_PC1", "share_of_record_loci_with_lower_PC2", "nearest_record_cluster",
            "distance_to_nearest_record_cluster", "median_distance_between_record_loci", "n_features_clipped"]
    ev = pc["ratio"]
    L.write_tsv(os.path.join(L.RES, f"organisation_model_projection_UNITS_{L.DATE}.tsv"), rows, cols,
                L.HEAD + [f"unit clusters placed on the axes of the model of record (lane L21, primary model: minimum {MIN} member genes, {len(des['ids'])} loci, {len(names)} features: {', '.join(names)}); the model is NOT refitted: centres, scales, clip, group weights and loadings are those of the record loci",
                          f"axis 1 / axis 2 share of variance in the record model: {ev[0]:.4f} / {ev[1]:.4f}; regression of the projection code on the record loci: largest |projected - stored| axis score {worst:.3g}",
                          "median_distance_between_record_loci = median distance of THIS cluster to the record loci (scale for the nearest-cluster distance); class-dependent features of a unit cluster use sequence classes pooled over the family unit, the record loci over one catalogue label {definition}",
                          "a continuum, no types: the record model has no supported cut at minimum 5; an axis score is a position, not a class",
                          "TWO SETS of coordinates (fix round, verifier C4): PC1..PC6 = gfcarch rule (a member without protein is one sequence class of its own in the class-dependent features); PC1 / PC2 _classes_over_members_with_protein = the class-dependent features ("
                          + ", ".join(sorted(F.F_CLASSDEP)) + ") recomputed on the path without the members that have no protein, every other feature from the full path",
                          "SET TO SHOW in the export: the _classes_over_members_with_protein one. Reason: the record loci were built from gene models (members with a protein, apart from single cases), so a unit cluster with recovered copies without protein is otherwise shifted by its own-class singletons, not by its organisation; "
                          f"clusters with >= 20 % members without sequence class: {sum(1 for r in rows if r.get('ge_20pct_members_without_sequence_class') == 'yes')} of 81, {sum(1 for r in rows if r.get('ge_20pct_members_without_sequence_class') == 'yes' and r['projection_state'].startswith('projected'))} of the projected ones (column ge_20pct_members_without_sequence_class)",
                          "the regression on the 385 record loci is a self-consistency check of this code against the scores stored by gfcarch, not an independent re-implementation"])
    n_ok = sum(1 for r in rows if r["projection_state"].startswith("projected"))
    print(f"unit clusters: {len(rows)}; projected {n_ok}; not projected {len(rows) - n_ok}")
    with open(os.path.join(L.RUN, "projection_regression_L104.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(record_loci=len(des["ids"]), features=names, largest_abs_difference_axis_scores=worst, projected=n_ok, not_projected=len(rows) - n_ok), fh, indent=1)


if __name__ == "__main__":
    main()
