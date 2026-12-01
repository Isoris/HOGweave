"""Numbers of finished runs for the report (reads the run states; computes nothing new).
    python -B tools\\summarise_runs.py --runs DIR [DIR ...] --to REPORT.txt"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from gfcarch import alt_tables, features as F          # noqa: E402


def q(v):
    v = np.array([x for x in v if x == x], dtype=float)
    return f"{np.median(v):.2f} ({np.percentile(v, 25):.2f}-{np.percentile(v, 75):.2f}; n = {len(v)})" if len(v) else "no value"


def one(d):
    S = alt_tables.load_state(d)
    cfg = S["cfg"]
    dk = f'{cfg["class_display_identity"]:g}'
    L = [f"=== {S['label']}", f"    folder: {d}", f"    clusters read: {len(S['units'])}; step seconds: {S['times']}"]
    nm = np.array([S["table"][c]["n_members"] for c in S["units"]])
    L.append(f"    member genes per cluster: median {np.median(nm):.0f} (IQR {np.percentile(nm, 25):.0f}-{np.percentile(nm, 75):.0f}; max {nm.max()}); clusters of 3-4 genes: {(nm < 5).sum()}; of 5+: {(nm >= 5).sum()}")
    fl = {}
    for c in S["qc"]:
        for x in S["qc"][c]["flags"].split(";"):
            if x:
                fl[x] = fl.get(x, 0) + 1
    L.append(f"    QC flags: {fl}; second label of a locus already counted: {sum(1 for c in S['qc'] if S['qc'][c]['physical_locus_representative'] != c)}")
    for mm, fit in S["fits"].items():
        L.append(f"  -- model, minimum {mm} member genes: {fit.get('n', 0)} loci; features {len(fit['design']['names'])}: {', '.join(fit['design']['names'])}")
        L.append("     dropped: " + "; ".join(f"{r['feature']} ({r['reason']})" for r in fit["design"]["log"] if r["decision"] == "dropped"))
        L.append("     rare patterns (not model axes): " + (", ".join(fit["design"].get("rare", [])) or "none"))
        if "ward" not in fit:
            L.append(f"     {fit.get('verdict')}")
            continue
        pc = fit["pca"]
        L.append("     variance of axes 1-4: " + ", ".join(f"{x * 100:.1f} %" for x in pc["ratio"][:4]))
        for k in (0, 1):
            ld = pc["loadings"][k]
            o = np.argsort(-np.abs(ld))[:5]
            L.append(f"     axis {k + 1}: " + ", ".join(f"{fit['design']['names'][j]} {ld[j]:+.2f}" for j in o))
        L.append(f"     VERDICT: {fit['verdict']}")
        if "null" in fit:
            for k in sorted(fit["ward"]):
                g, m = np.array(fit["null"]["gaussian"][k]), np.array(fit["null"]["marginal"][k])
                s = fit["silhouette"][k]
                ar = fit["subsample_ari"][k]
                sizes = np.bincount(fit["ward"][k])[1:]
                L.append(f"     k = {k}: silhouette {s:.3f}; NEG- one cloud median {np.median(g):.3f}, 95th {np.percentile(g, 95):.3f}, P {(1 + (g >= s).sum()) / (1 + len(g)):.3f}; "
                         f"NEG- features shuffled alone 95th {np.percentile(m, 95):.3f}, P {(1 + (m >= s).sum()) / (1 + len(m)):.3f}; subsample ARI {np.median(ar):.2f} "
                         f"({np.percentile(ar, 25):.2f}-{np.percentile(ar, 75):.2f}); held-out family agreement {fit['lofo'][k][0]:.2f} (largest group share {sizes.max() / sizes.sum():.2f}); group sizes {list(sizes)}")
            for k in sorted(set(fit.get("types_supported_k", [])) | {2}):
                lab = fit["ward"][k]
                nmem = np.array([S["table"][c]["n_members"] for c in fit["design"]["ids"]])
                Z = fit["design"]["Z"]
                for g in sorted(set(lab)):
                    m = lab == g
                    dz = np.median(Z[m], axis=0) - np.median(Z[~m], axis=0)
                    o = np.argsort(-np.abs(dz))[:5]
                    L.append(f"     cut k = {k}{' (supported)' if k in fit.get('types_supported_k', []) else ' (candidate cut, not supported)'}, group {g}: {int(m.sum())} loci; "
                             f"3-4 member genes: {int((nmem[m] < 5).sum())} ({(nmem[m] < 5).mean():.2f}); gene number median {np.median(nmem[m]):.0f}; "
                             "largest differences to the other loci (scaled medians): " + ", ".join(f"{fit['design']['names'][j]} {dz[j]:+.1f}" for j in o))
            bcol = [k for k in next(iter(S["ext_rows"].values())) if k.startswith("benchmark_")]
            for bc in bcol:                                   # benchmark labels: reported, never used for fitting
                from sklearn.metrics import adjusted_rand_score
                bl = [str(S["ext_rows"][c].get(bc, "")) for c in fit["design"]["ids"]]
                L.append(f"     benchmark '{bc}' ({len(set(bl))} labels; never a training label): ARI with the Ward cuts "
                         + ", ".join(f"k {k}: {adjusted_rand_score(bl, fit['ward'][k]):.2f}" for k in sorted(fit["ward"])))
            for mcs, (lab, pr) in fit.get("hdbscan", {}).items():
                L.append(f"     HDBSCAN min_cluster_size {mcs}: {len(set(lab) - {-1})} groups, {(lab == -1).sum()} of {len(lab)} loci unassigned")
            sa = [r for r in fit["size_association"]]
            top = sorted([r for r in sa if r["kind"] == "feature"], key=lambda r: -abs(r["rho_n_members"]))[:4]
            L.append("     size: strongest rank correlations with gene number: " + ", ".join(f"{r['variable']} {r['rho_n_members']:+.2f}" for r in top)
                     + "; axes: " + ", ".join(f"{r['variable']} {r['rho_n_members']:+.2f}" for r in sa if r["kind"] == "component"))
            dims = {}
            for r in fit["stability_rows"]:
                if "adjusted Rand" in r["statistic"] and r["value"] == r["value"]:
                    dims.setdefault(r["dimension"].split(" (")[0], []).append(r["value"])
            for kx, v in dims.items():
                L.append(f"     stability, {kx}: ARI {q(v)}")
    # statements at the display cut-off and over the grid
    cnt = {}
    kinds = {}
    for c in S["units"]:
        st = S["mod"][c][dk]["statements"]
        for key, t, s_ in (("run", "run_tested", "run_supported"), ("module", "module_tested", "module_called"), ("lag", "lag_tested", "lag_supported"),
                           ("strand blocks", "orient_tested", "orient_supported"), ("regular spacing", "spacing_tested", "spacing_regular")):
            a = cnt.setdefault(key, [0, 0])
            a[0] += bool(st[t])
            a[1] += bool(st[s_])
        for m in S["mod"][c][dk]["modules"]:
            if m["called"]:
                kinds[m["kind"]] = kinds.get(m["kind"], 0) + 1
    L.append(f"  -- statements at class identity {dk} (supported / tested): " + "; ".join(f"{k} {v[1]} / {v[0]}" for k, v in cnt.items()))
    L.append(f"     expected false calls at alpha 0.01: about 1 % of the tested loci per statement (module: two tests per locus)")
    L.append(f"     called blocks by kind: {kinds}")
    any_mod = sum(1 for c in S["units"] if any(S["mod"][c][k]["statements"]["module_called"] for k in S["cuts"]))
    all_mod = sum(1 for c in S["units"] if all(S["mod"][c][k]["statements"]["module_called"] for k in S["cuts"]))
    L.append(f"     clusters with a called block at any cut-off of the grid: {any_mod}; at every cut-off: {all_mod}")
    reg_only = sum(1 for c in S["units"] if S["mod"][c][dk]["statements"]["spacing_regular"] and not S["mod"][c][dk]["statements"]["module_called"])
    L.append(f"     regular spacing without a called block (physical regularity only): {reg_only}")
    # homologous comparison
    gm = [r for r in S["pair_rows"] if r.get("cutoff_key") == "grid_median"]
    ind = set(S.get("indep_pairs", []))
    gi = [r for r in gm if (r["cluster_a"], r["cluster_b"]) in ind]
    L.append(f"  -- homologous pairs compared: {len(gm)}; one per family block: {len(gi)}; not compared: {sum(1 for r in S['pair_rows'] if r.get('state') != 'compared')}")
    for nme, sel in (("all", lambda r: True), ("copy number equal", lambda r: r["n_a"] == r["n_b"]), ("copy number differs", lambda r: r["n_a"] != r["n_b"])):
        g = [r for r in gi if sel(r)]
        if g:
            L.append(f"     {nme}: d {q([r['d_signed'] for r in g])}; copy number {q([r['part_copy_number'] for r in g])}; class turnover {q([r['part_class_turnover'] for r in g])}; "
                     f"reordering {q([r['part_reordering'] for r in g])}; orientation {q([r['part_orientation'] for r in g])}; neighbours kept {q([r['neighbours_kept_share'] for r in g])}; "
                     f"relative orientation kept {q([r['relative_orientation_kept_share'] for r in g])}")
    cs = [r for r in S["pair_rows"] if r.get("state") == "compared" and r["cutoff_key"] != "grid_median"]
    stt = {}
    for r in cs:
        k = r["correspondence_state"].split(" (")[0]
        stt[k] = stt.get(k, 0) + 1
    L.append(f"     copy-to-copy correspondence (pair x cut-off rows): {stt}")
    for sub in ("all independent pairs", "copy number differs", "copy number equal"):
        rr = [r for r in S["cons_rows"] if r["subset"] == sub and r.get("state") == "tested" and r.get("in_test_family")]
        nfe = rr[0]["n_tests_in_family"] if rr else 0
        keep = sorted([r for r in rr if r["kept_between_haplotypes"]], key=lambda r: r["ratio_to_random_pairs"])
        L.append(f"     kept between haplotypes ({sub}; {max([r['n_pairs'] for r in rr] + [0])} pairs; {nfe} model features tested, P <= 0.05 / {nfe}; value = difference relative to random pairs): "
                 + (", ".join(f"{r['feature']} {r['ratio_to_random_pairs']:.2f}" for r in keep) or "none"))
        no = [r["feature"] for r in rr if r["p_more_alike_than_random_pairs"] > 0.05]
        L.append(f"       not distinguishable from random pairs (P > 0.05): {', '.join(no) or 'none'}")
    return L


ap = argparse.ArgumentParser()
ap.add_argument("--runs", nargs="+", required=True)
ap.add_argument("--to")
a = ap.parse_args()
out = []
for d in a.runs:
    out += one(d) + [""]
txt = "\n".join(out)
print(txt)
if a.to:
    with open(a.to, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(txt + "\n")
