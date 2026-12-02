"""L3 model (spec 11, section 4): QC, robust scaling, group balance, PCA ordination, a SMALL predeclared set of clusterings
(Ward on scaled Euclidean; average linkage on Gower; HDBSCAN), stability, and the types-or-continuum rule.

No fixed number of groups, no labels: groups are numbered by size. "Only a continuum is supported" is a valid outcome:
`verdict` then says so and the report gives axes (principal components with loadings) and representative loci.
Family ids are used ONLY to block the leave-one-family-out check (never as a feature)."""
import math

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist, squareform
from scipy.stats import spearmanr
from sklearn.metrics import adjusted_rand_score, silhouette_score

from . import features as F


def design(table, eligible, cfg, drop_groups=(), swap=None, features=None):
    """table: {cluster_id: {feature: raw}}; eligible: ordered cluster ids. swap: {feature: column to read instead}.
    -> dict(ids, X (weighted scaled), Z (scaled), T (transformed), names, groups, log rows, not_in_model {id: reason})"""
    swap = swap or {}
    names0 = [n for n in (features or F.F_SHAPE) if F.F_GROUP[n] not in drop_groups]
    T = np.array([[F.transform(n, table[c].get(swap.get(n, n), float("nan"))) for n in names0] for c in eligible], dtype=float)
    log = []
    keep = []
    nloc = len(eligible)
    for j, n in enumerate(names0):
        d = float(np.mean(~np.isnan(T[:, j]))) if nloc else 0.0
        if d < cfg["feature_min_defined"]:
            log.append(dict(feature=n, feature_group=F.F_GROUP[n], defined_share=round(d, 4), decision="dropped",
                            reason=f"defined in {d:.3f} of the eligible loci < {cfg['feature_min_defined']}"))
        else:
            keep.append(j)
            log.append(dict(feature=n, feature_group=F.F_GROUP[n], defined_share=round(d, 4), decision="kept", reason=""))
    rows_ok = ~np.isnan(T[:, keep]).any(axis=1) if keep else np.zeros(nloc, bool)
    not_in = {c: "undefined: " + ", ".join(names0[j] for j in keep if np.isnan(T[i, j])) for i, c in enumerate(eligible) if not rows_ok[i]}
    ids = [c for i, c in enumerate(eligible) if rows_ok[i]]
    Tm = T[rows_ok][:, keep]
    names = [names0[j] for j in keep]
    # zero spread
    Z = np.zeros_like(Tm)
    ok2 = []
    scale_rows = {}
    for j, n in enumerate(names):
        x = Tm[:, j]
        med = np.median(x) if len(x) else 0.0
        iqr = (np.percentile(x, 75) - np.percentile(x, 25)) if len(x) else 0.0
        how = "IQR"
        if iqr <= 1e-12:
            iqr = 1.4826 * np.median(np.abs(x - med)) if len(x) else 0.0
            how = "MAD x 1.4826 (IQR = 0)"
        if iqr <= 1e-12:
            sd = float(np.std(x)) if len(x) else 0.0
            if sd <= 1e-12:
                next(r for r in log if r["feature"] == n).update(decision="dropped", reason="no spread among the eligible loci")
                continue
            if cfg.get("zero_iqr_rule", "drop") != "sd":
                nz = int((np.abs(x - med) > 1e-12).sum())
                next(r for r in log if r["feature"] == n).update(decision="dropped", rare_pattern=True, n_loci_off_the_common_value=nz,
                                                                  reason=f"no robust scale: IQR and MAD are 0 ({nz} of {len(x)} loci differ from the common value {med:.3g}); reported as a rare pattern, not a model axis")
                continue
            iqr = sd
            how = "SD (IQR and MAD = 0)"
        Z[:, j] = np.clip((x - med) / iqr, -cfg["scale_clip"], cfg["scale_clip"])
        scale_rows[n] = dict(center=float(med), scale=float(iqr), scale_kind=how)
        ok2.append(j)
    Z = Z[:, ok2]
    Tm = Tm[:, ok2]
    names = [names[j] for j in ok2]
    # redundancy inside a feature group: the later of two features above the |rho| limit is dropped
    drop = set()
    for a in range(len(names)):
        if a in drop:
            continue
        for b in range(a + 1, len(names)):
            if b in drop or F.F_GROUP[names[a]] != F.F_GROUP[names[b]]:
                continue
            r = spearmanr(Tm[:, a], Tm[:, b]).statistic if len(ids) > 3 else 0.0
            if not np.isnan(r) and abs(r) > cfg["redundancy_max_abs_rho"]:
                drop.add(b)
                next(x for x in log if x["feature"] == names[b]).update(decision="dropped", reason=f"redundant with {names[a]} (|Spearman| {abs(r):.3f} > {cfg['redundancy_max_abs_rho']})")
    k2 = [j for j in range(len(names)) if j not in drop]
    Z, Tm, names = Z[:, k2], Tm[:, k2], [names[j] for j in k2]
    groups = [F.F_GROUP[n] for n in names]
    w = np.array([1.0 / math.sqrt(groups.count(g)) for g in groups]) if names else np.array([])
    for r in log:
        if r["decision"] == "kept":
            g = r["feature_group"]
            r["weight"] = round(1.0 / math.sqrt(groups.count(g)), 4)
            r.update(scale_rows.get(r["feature"], {}))
    return dict(ids=ids, X=Z * w, Z=Z, T=Tm, names=names, groups=groups, weights=w, log=log, not_in_model=not_in,
                rare=[r["feature"] for r in log if r.get("rare_pattern")],
                groups_present=sorted(set(groups), key=F.GROUPS.index if all(g in F.GROUPS for g in groups) else None))


def pca(X):
    Xc = X - X.mean(axis=0)
    U, s, Vt = np.linalg.svd(Xc, full_matrices=False)
    var = s ** 2 / max(1, len(X) - 1)
    # deterministic sign: the largest absolute loading of each component is positive
    for k in range(Vt.shape[0]):
        if Vt[k, np.argmax(np.abs(Vt[k]))] < 0:
            Vt[k] *= -1
            U[:, k] *= -1
    return dict(scores=U * s, loadings=Vt, var=var, ratio=var / var.sum() if var.sum() > 0 else var)


def ward(X):
    return linkage(X, method="ward")


def cut(Zl, k):
    lab = fcluster(Zl, k, criterion="maxclust")
    # number groups by decreasing size
    order = sorted(set(lab), key=lambda c: (-int((lab == c).sum()), int(np.where(lab == c)[0][0])))
    m = {c: i + 1 for i, c in enumerate(order)}
    return np.array([m[c] for c in lab])


def sil(X, lab, D=None):
    """mean silhouette (Euclidean); D = precomputed square distance matrix (reused over several cuts)"""
    lab = np.asarray(lab)
    cl = np.unique(lab)
    if not (1 < len(cl) < len(lab)):
        return float("nan")
    if D is None:
        D = squareform(pdist(X))
    S = np.column_stack([D[:, lab == c].sum(axis=1) for c in cl])
    cnt = np.array([(lab == c).sum() for c in cl], dtype=float)
    own = np.searchsorted(cl, lab)
    n_own = cnt[own]
    a = S[np.arange(len(lab)), own] / np.maximum(1.0, n_own - 1)
    M = S / cnt
    M[np.arange(len(lab)), own] = np.inf
    b = M.min(axis=1)
    sv = np.where(n_own > 1, (b - a) / np.maximum(np.maximum(a, b), 1e-300), 0.0)
    return float(sv.mean())


def gower(table, ids, names, cfg):
    """Gower distance on transformed features with group weights (each feature group weighs 1); a feature missing in one
    locus of a pair is left out of that pair (audit: share of pairs using each feature count)."""
    T = np.array([[F.transform(n, table[c].get(n, float("nan"))) for n in names] for c in ids], dtype=float)
    rng_ = np.nanmax(T, axis=0) - np.nanmin(T, axis=0)
    use = rng_ > 1e-12
    T, rng_ = T[:, use], rng_[use]
    names = [n for n, u in zip(names, use) if u]
    groups = [F.F_GROUP[n] for n in names]
    w = np.array([1.0 / groups.count(g) for g in groups])
    n = len(ids)
    D = np.zeros((n, n))
    Wt = np.zeros((n, n))
    for j in range(T.shape[1]):
        x = T[:, j]
        d = np.abs(x[:, None] - x[None, :]) / rng_[j]
        ok = ~np.isnan(d)
        D += np.where(ok, d, 0.0) * w[j]
        Wt += ok * w[j]
    with np.errstate(invalid="ignore", divide="ignore"):
        G = D / Wt
    n_missing_pairs = int(np.isnan(G[np.triu_indices(n, 1)]).sum())
    G = np.where(np.isnan(G), np.nanmax(G) if np.isfinite(np.nanmax(G)) else 1.0, G)
    np.fill_diagonal(G, 0.0)
    return (G + G.T) / 2, dict(features=names, n_features=len(names), pairs_without_shared_feature=n_missing_pairs,
                               mean_share_of_weight_used=float((Wt[np.triu_indices(n, 1)] / w.sum()).mean()) if n > 1 else float("nan"))


def hdbscan_labels(X, mcs):
    try:
        from sklearn.cluster import HDBSCAN
    except Exception as e:                                  # not available: reported, never installed
        return None, f"sklearn.cluster.HDBSCAN not importable: {e}"
    if len(X) < 2 * mcs:
        return None, f"{len(X)} loci < 2 x min_cluster_size {mcs}: not run"
    lab = HDBSCAN(min_cluster_size=mcs, copy=True).fit(X)
    return lab, ""


def continuum_null(X, ks, n_draws, rng, kind="gaussian"):
    """silhouette of Ward cuts on structureless reference data. gaussian = one multivariate normal with the observed
    covariance (unimodal continuum that keeps the correlations); marginal = each column permuted on its own (keeps every
    one-feature distribution, removes the joint structure). -> {k: [silhouettes]}"""
    out = {k: [] for k in ks}
    mu, cov = X.mean(axis=0), np.cov(X, rowvar=False)
    for _ in range(n_draws):
        if kind == "gaussian":
            Y = rng.multivariate_normal(mu, cov, size=len(X), method="svd")
        else:
            Y = np.column_stack([rng.permutation(X[:, j]) for j in range(X.shape[1])])
        Zl = ward(Y)
        Dy = squareform(pdist(Y))
        for k in ks:
            out[k].append(sil(Y, fcluster(Zl, k, criterion="maxclust"), Dy))
    return out


def co_assignment(X, ks, n_rep, frac, rng, bootstrap=False, refs=None, keep=True):
    """one Ward tree per resample, cut at every k. -> {k: (ARI list vs the full-data partition on the drawn loci,
    co-assignment count matrix or None, times-drawn-together matrix or None, full-data partition)}"""
    n = len(X)
    Zf = ward(X)
    refs = refs or {k: cut(Zf, k) for k in ks}
    co = {k: np.zeros((n, n)) for k in ks} if keep else {}
    tog = np.zeros((n, n)) if keep else None
    aris = {k: [] for k in ks}
    kmax = max(ks)
    for _ in range(n_rep):
        idx = np.unique(rng.integers(0, n, n)) if bootstrap else np.sort(rng.choice(n, max(kmax + 1, int(round(frac * n))), replace=False))
        if len(idx) <= kmax:
            continue
        Zr = ward(X[idx])
        if keep:
            tog[np.ix_(idx, idx)] += 1.0
        for k in ks:
            lab = fcluster(Zr, k, criterion="maxclust")
            aris[k].append(adjusted_rand_score(refs[k][idx], lab))
            if keep:
                co[k][np.ix_(idx, idx)] += (lab[:, None] == lab[None, :])
    return {k: (aris[k], co.get(k), tog, refs[k]) for k in ks}


def locus_uncertainty(co, tog, ref):
    """per locus: 1 - mean agreement between 'same group in the full fit' and 'same group in the resamples' over the other loci"""
    n = len(ref)
    with np.errstate(invalid="ignore", divide="ignore"):
        f = co / tog
    same = ref[:, None] == ref[None, :]
    agree = np.where(same, f, 1.0 - f)
    np.fill_diagonal(agree, np.nan)
    agree = np.where(tog > 0, agree, np.nan)
    return 1.0 - np.nanmean(agree, axis=1)


def leave_one_family_out(X, families, ks, refs):
    """fit without one family block (all its loci, both haplotypes), place its loci at the nearest group centre, and compare
    with their group in the full fit (groups matched through the training loci).
    -> {k: (share agreeing, n loci tested, n blocks)}"""
    fam = np.array(families)
    agree = {k: 0 for k in ks}
    tot = nf = 0
    for f in sorted(set(families)):
        te = fam == f
        tr = ~te
        if tr.sum() <= max(ks) or te.sum() == 0:
            continue
        Zr = ward(X[tr])
        Xtr, Xte = X[tr], X[te]
        for k in ks:
            lab = fcluster(Zr, k, criterion="maxclust")
            ref = refs[k]
            cs = sorted(set(lab))
            cen = np.array([Xtr[lab == c].mean(axis=0) for c in cs])
            mapto = []
            for c in cs:
                vals, cnt = np.unique(ref[tr][lab == c], return_counts=True)
                mapto.append(vals[np.argmax(cnt)])
            d = ((Xte[:, None, :] - cen[None, :, :]) ** 2).sum(axis=2)
            pred = np.array(mapto)[d.argmin(axis=1)]
            agree[k] += int((pred == ref[te]).sum())
        tot += int(te.sum())
        nf += 1
    return {k: ((agree[k] / tot if tot else float("nan")), tot, nf) for k in ks}


def medoid(D, idx):
    sub = D[np.ix_(idx, idx)]
    return idx[int(np.argmin(sub.sum(axis=1)))]


def size_association(des, pc, table):
    """Spearman of every model feature and of the first components with log10 member number and log10 span"""
    rows = []
    n = np.array([math.log10(table[c]["n_members"]) for c in des["ids"]])
    s = np.array([math.log10(max(1, table[c]["span_bp"])) for c in des["ids"]])
    for j, name in enumerate(des["names"]):
        rows.append(dict(variable=name, kind="feature", rho_n_members=float(spearmanr(des["T"][:, j], n).statistic),
                         rho_span=float(spearmanr(des["T"][:, j], s).statistic)))
    for k in range(min(5, pc["scores"].shape[1])):
        rows.append(dict(variable=f"PC{k + 1}", kind="component", rho_n_members=float(spearmanr(pc["scores"][:, k], n).statistic),
                         rho_span=float(spearmanr(pc["scores"][:, k], s).statistic)))
    return rows


def fit(table, eligible, families, cfg, rng, light=False, swap=None):
    """the whole predeclared model on one feature table. light=True: design + PCA + Ward cuts only (used for alternates)."""
    des = design(table, eligible, cfg, swap=swap)
    X = des["X"]
    out = dict(design=des, n=len(des["ids"]))
    if len(des["ids"]) < 12 or X.shape[1] < 2:
        out["verdict"] = f"not fitted: {len(des['ids'])} loci with {X.shape[1]} features"
        return out
    out["pca"] = pca(X)
    Zl = ward(X)
    out["ward_linkage"] = Zl
    ks = [k for k in cfg["ward_k"] if k < len(X) // 2]
    out["ward"] = {k: cut(Zl, k) for k in ks}
    out["D"] = squareform(pdist(X))
    out["silhouette"] = {k: sil(X, out["ward"][k], out["D"]) for k in ks}
    if light:
        return out
    fam = [families.get(c, c) for c in des["ids"]]
    st = cfg["stability"]
    rows = []
    # ---- continuum references
    nd = cfg["continuum_null_draws"]
    out["null"] = {}
    for kind in ("gaussian", "marginal"):
        nl = continuum_null(X, ks, nd, rng, kind)
        out["null"][kind] = nl
        for k in ks:
            v = np.array(nl[k])
            p = (1 + int((v >= out["silhouette"][k] - 1e-12).sum())) / (1 + len(v))
            rows.append(dict(dimension=f"structureless reference ({'one Gaussian with the observed covariance' if kind == 'gaussian' else 'each feature permuted on its own'})",
                             configuration=f"Ward k = {k}", statistic="mean silhouette", value=out["silhouette"][k],
                             reference_median=float(np.median(v)), reference_q95=float(np.percentile(v, 95)), p=p, n_draws=len(v),
                             n_loci=len(X), note="NEG- reference"))
    # ---- resampling
    out["subsample_ari"], out["uncertainty"] = {}, {}
    sub = co_assignment(X, ks, st["n_subsample"], st["subsample_fraction"], rng, refs=out["ward"])
    boot = co_assignment(X, ks, st["n_bootstrap"], 1.0, rng, bootstrap=True, refs=out["ward"], keep=False)
    for k in ks:
        ar, co, tog, ref = sub[k]
        out["subsample_ari"][k] = ar
        out["uncertainty"][k] = locus_uncertainty(co, tog, ref)
        rows.append(dict(dimension=f"locus subsampling ({int(st['subsample_fraction'] * 100)} % without replacement)", configuration=f"Ward k = {k}",
                         statistic="adjusted Rand index vs the full fit", value=float(np.median(ar)), q25=float(np.percentile(ar, 25)),
                         q75=float(np.percentile(ar, 75)), min=float(np.min(ar)), n_draws=len(ar), n_loci=len(X),
                         co_assignment_uncertainty_median=float(np.nanmedian(out["uncertainty"][k]))))
        ab = boot[k][0]
        rows.append(dict(dimension="locus bootstrap (with replacement, compared on the drawn loci)", configuration=f"Ward k = {k}",
                         statistic="adjusted Rand index vs the full fit", value=float(np.median(ab)), q25=float(np.percentile(ab, 25)),
                         q75=float(np.percentile(ab, 75)), min=float(np.min(ab)), n_draws=len(ab), n_loci=len(X)))
    # ---- feature-group removal
    for g in des["groups_present"]:
        d2 = design(table, des["ids"], cfg, drop_groups=(g,))
        if d2["ids"] != des["ids"] or d2["X"].shape[1] < 2:
            continue
        Z2 = ward(d2["X"])
        for k in ks:
            rows.append(dict(dimension="feature-group removal", configuration=f"without {g}; Ward k = {k}", statistic="adjusted Rand index vs the full fit",
                             value=float(adjusted_rand_score(out["ward"][k], fcluster(Z2, k, criterion="maxclust"))), n_loci=len(X)))
    # ---- size
    out["size_association"] = size_association(des, out["pca"], table)
    ssz = np.array([[F.transform("n_members", table[c]["n_members"]), F.transform("span_bp", max(1, table[c]["span_bp"]))] for c in des["ids"]])
    ssz = (ssz - np.median(ssz, axis=0)) / np.maximum(1e-9, np.percentile(ssz, 75, axis=0) - np.percentile(ssz, 25, axis=0))
    Xs = np.hstack([X, np.clip(ssz, -cfg["scale_clip"], cfg["scale_clip"]) / math.sqrt(2)])
    Zs = ward(Xs)
    out["ward_size_model"] = {k: cut(Zs, k) for k in ks}
    nm = np.array([table[c]["n_members"] for c in des["ids"]])
    edges = np.quantile(nm, np.linspace(0, 1, st["size_strata"] + 1))
    strata = np.clip(np.searchsorted(edges, nm, side="right") - 1, 0, st["size_strata"] - 1)
    for k in ks:
        rows.append(dict(dimension="size-sensitive model (shape features + gene number + span as a ninth group)", configuration=f"Ward k = {k}",
                         statistic="adjusted Rand index vs the shape model", value=float(adjusted_rand_score(out["ward"][k], out["ward_size_model"][k])), n_loci=len(X)))
        vals = []
        for s_ in range(st["size_strata"]):
            m = strata == s_
            if m.sum() > 2 * k:
                vals.append((float(adjusted_rand_score(out["ward"][k][m], fcluster(ward(X[m]), k, criterion="maxclust"))), int(m.sum()),
                             int(nm[m].min()), int(nm[m].max())))
        for a, n_, lo, hi in vals:
            rows.append(dict(dimension="size-matched (fit inside one size stratum)", configuration=f"{lo}-{hi} member genes; Ward k = {k}",
                             statistic="adjusted Rand index vs the full fit on the same loci", value=a, n_loci=n_))
        eta = _eta2(np.log10(nm), out["ward"][k])
        rows.append(dict(dimension="size association of the groups", configuration=f"Ward k = {k}", statistic="share of the variance of log10 gene number between groups (eta squared)",
                         value=eta, n_loci=len(X)))
    # ---- family blocks
    lofo = leave_one_family_out(X, fam, ks, out["ward"])
    out["lofo"] = lofo
    for k in ks:
        a, n_, nf = lofo[k]
        rows.append(dict(dimension="leave one family out (all its loci of both haplotypes held out together)", configuration=f"Ward k = {k}",
                         statistic="share of held-out loci placed in their full-fit group", value=a, n_loci=n_, n_draws=nf,
                         note="expected by chance about the share of the largest group"))
    # ---- other predeclared configurations
    G, gaud = gower(table, des["ids"], [n for n in F.F_SHAPE], cfg)
    Zg = linkage(squareform(G, checks=False), method="average")
    out["gower"] = {k: cut(Zg, k) for k in ks}
    out["gower_audit"] = gaud
    for k in ks:
        rows.append(dict(dimension="other configuration: average linkage on Gower distance (all predeclared features, missing values left out per pair)",
                         configuration=f"k = {k}", statistic="adjusted Rand index vs Ward", value=float(adjusted_rand_score(out["ward"][k], out["gower"][k])), n_loci=len(X)))
    out["hdbscan"] = {}
    for mcs in cfg["hdbscan_min_cluster_size"]:
        h, why = hdbscan_labels(X, mcs)
        if h is None:
            rows.append(dict(dimension="other configuration: HDBSCAN", configuration=f"min_cluster_size {mcs}", statistic="not run", value=float("nan"), note=why, n_loci=len(X)))
            continue
        lab = h.labels_
        out["hdbscan"][mcs] = (lab, h.probabilities_)
        ng = len(set(lab) - {-1})
        rows.append(dict(dimension="other configuration: HDBSCAN", configuration=f"min_cluster_size {mcs}", statistic="number of groups",
                         value=ng, n_loci=len(X), note=f"{int((lab == -1).sum())} loci unassigned (noise)"))
        for k in ks:
            if ng >= 2:
                m = lab >= 0
                rows.append(dict(dimension="other configuration: HDBSCAN", configuration=f"min_cluster_size {mcs} vs Ward k = {k}",
                                 statistic="adjusted Rand index on the assigned loci", value=float(adjusted_rand_score(out["ward"][k][m], lab[m])), n_loci=int(m.sum())))
    out["stability_rows"] = rows
    # ---- the rule (PROPOSAL): groups are supported at k only if BOTH hold
    tr = cfg["types_rule"]
    alpha_k = tr["alpha"] / len(ks)
    ok = []
    for k in ks:
        v = np.array(out["null"]["gaussian"][k])
        p = (1 + int((v >= out["silhouette"][k] - 1e-12).sum())) / (1 + len(v))
        a = float(np.median(out["subsample_ari"][k]))
        if p <= alpha_k and a >= tr["min_subsample_ari"]:
            ok.append((a, k))
    floor = 1.0 / (1 + cfg["continuum_null_draws"])
    out["types_supported_k"] = sorted(k for _, k in ok)
    out["display_k"] = max(ok)[1] if ok else None
    out["verdict"] = ("discrete groups supported at k = " + ", ".join(map(str, sorted(k for _, k in ok))) if ok else
                      f"continuum only: no Ward cut (k = {ks[0]}-{ks[-1]}) has both a silhouette above the unimodal reference (P <= {tr['alpha']} / {len(ks)} cuts) "
                      f"and a median subsample adjusted Rand index >= {tr['min_subsample_ari']}"
                      + (f" [NOT RESOLVABLE: {cfg['continuum_null_draws']} reference draws give a smallest P of {floor:.4f} > {alpha_k:.4f}]" if floor > alpha_k else ""))
    return out


def _eta2(x, lab):
    tot = float(((x - x.mean()) ** 2).sum())
    if tot <= 0:
        return float("nan")
    bet = sum(float((lab == c).sum()) * (x[lab == c].mean() - x.mean()) ** 2 for c in set(lab))
    return bet / tot


def compare_partitions(ids_a, lab_a, ids_b, lab_b):
    """ARI on the loci shared by two fits (alternative thresholds / rules). -> (ari, n shared)"""
    ia = {c: i for i, c in enumerate(ids_a)}
    sh = [c for c in ids_b if c in ia]
    if len(sh) < 5:
        return float("nan"), len(sh)
    ib = {c: i for i, c in enumerate(ids_b)}
    return float(adjusted_rand_score([lab_a[ia[c]] for c in sh], [lab_b[ib[c]] for c in sh])), len(sh)
