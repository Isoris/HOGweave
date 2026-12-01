"""L3: the architecture fingerprint of one cluster. The W37 pilot features (`w37_lib.path_features`) are computed unchanged
and carried as `w37__*` columns; the features of the spec's table are added here.

NOT in any discovery feature: family name or id, species / haplotype, gene function, SD class, chromosome, coordinates.
Class labels enter only through label-free summaries (how many classes, how they are ordered), so clusters of unrelated
families are comparable. Size (gene number, span) is kept in the table and stays OUT of the shape model.

Class-dependent features are computed at every identity cut-off of the grid; the fingerprint value is the MEDIAN over the
grid (no cut-off is the default); the per-cut-off values are kept (`<feature>@<cutoff>`) for the threshold sensitivity.
An undefined feature is NaN with a reason (`missing` dict); it is never set to zero.
Every feature is unchanged by whole-locus reversal (tested)."""
import math
from collections import Counter

import numpy as np
from scipy.stats import spearmanr

from . import modules as M
from . import w37_lib as W
from .paths import flip, members

# name, group, in shape model (predeclared), transform, unit, denominator, defined when, class dependent, description
FEATURES = [
    ("intermember_dist_median", "compactness", True, "log10p1", "bp", "consecutive member pairs", "n >= 2", False,
     "median distance from the end of a member gene to the start of the next member gene (overlap counted as 0; signed values are in the path table)"),
    ("intermember_dist_qcd", "compactness", True, "identity", "ratio 0-1", "(Q3 + Q1) of the same distances", "n >= 4", False,
     "quartile coefficient of dispersion (Q3 - Q1) / (Q3 + Q1) of the member-to-member distances"),
    ("spacing_per_gene_length", "compactness", True, "log10p1", "ratio", "median member gene length", "n >= 2", False,
     "median member-to-member distance divided by the median member gene length"),
    ("member_bp_fraction", "compactness", True, "identity", "fraction", "callable span (span minus assembly-gap bp)", "n >= 2", False,
     "share of the callable span covered by member genes (union)"),
    ("uninterrupted_step_fraction", "continuity", True, "identity", "fraction", "consecutive member pairs", "n >= 2", False,
     "share of consecutive member pairs with no other protein-coding gene between them (pseudogene records and assembly gaps are not counted as interruptions)"),
    ("intervening_per_step", "continuity", True, "log10p1", "genes per step", "consecutive member pairs", "n >= 2", False,
     "mean number of other protein-coding genes between consecutive members"),
    ("steps_ge2_intervening_fraction", "continuity", True, "identity", "fraction", "consecutive member pairs", "n >= 2", False,
     "share of consecutive member pairs separated by two or more other protein-coding genes"),
    ("cooriented_fraction", "orientation", True, "identity", "fraction", "consecutive member pairs", "n >= 2", False,
     "share of consecutive member pairs on the same strand"),
    ("strand_entropy", "orientation", True, "identity", "bits 0-1", "members", "n >= 2", False,
     "binary entropy of the share of members on the minority strand"),
    ("longest_strand_run_share", "orientation", True, "identity", "fraction", "members", "n >= 2", False,
     "longest run of consecutive members on one strand, divided by the number of members"),
    ("convergent_fraction", "orientation", True, "identity", "fraction", "consecutive member pairs", "n >= 2", False,
     "share of consecutive member pairs pointing at each other (first on the forward, second on the reverse strand)"),
    ("divergent_fraction", "orientation", True, "identity", "fraction", "consecutive member pairs", "n >= 2", False,
     "share of consecutive member pairs pointing away from each other"),
    ("class_richness", "composition", True, "identity", "fraction", "members - 1", "n >= 2", True,
     "(number of sequence classes - 1) / (members - 1): 0 = one class, 1 = every copy its own class"),
    ("class_entropy_norm", "composition", True, "identity", "fraction", "log(members)", "n >= 2", True,
     "Shannon entropy of the class counts divided by log(number of members)"),
    ("class_dominance", "composition", True, "identity", "fraction", "members", "n >= 2", True,
     "share of the members in the most frequent class"),
    ("intervening_unit_fraction", "composition", True, "identity", "fraction", "members + other protein-coding genes in the span", "n >= 2", False,
     "share of the protein-coding genes of the span that are not members"),
    ("self_transition_fraction", "path_organisation", True, "identity", "fraction", "consecutive member pairs", "n >= 2", True,
     "share of consecutive member pairs with the same class and the same strand"),
    ("dispersed_recurrence_fraction", "path_organisation", True, "identity", "fraction", "classes", "n >= 3", True,
     "share of the classes that occur in two or more separate runs along the path"),
    ("transition_entropy_norm", "path_organisation", True, "identity", "fraction", "log(consecutive member pairs)", "n >= 3", True,
     "entropy of the distribution of neighbouring signed class pairs (read in either direction) divided by log(number of pairs)"),
    ("identity_rank_distance_rho", "path_organisation", True, "identity", "Spearman rho", "member pairs with a protein", "n >= 4 with protein", False,
     "rank correlation between the distance in gene order and protein similarity over member pairs (negative = neighbours are more alike)"),
    ("lag_match_excess", "periodicity", True, "identity", "difference of fractions", "positions at the best lag", "n >= 4", True,
     "share of positions whose class recurs at the best lag, minus the share expected from composition (W37 period_profile)"),
    ("start_step_qcd", "periodicity", True, "identity", "ratio 0-1", "(Q3 + Q1) of the start-to-start distances", "n >= 4", False,
     "quartile coefficient of dispersion of the start-to-start distances of consecutive members (low = regular spacing)"),
    ("start_regular_share", "periodicity", True, "identity", "fraction", "start-to-start steps", "n >= 4", False,
     "share of start-to-start steps within 25 % of their median (W37)"),
    ("exact_repeat_coverage", "modularity", True, "identity", "fraction", "members", "n >= 4", True,
     "share of the members inside the best exact tandem repeat of a unit of two or more tokens (0 = none found)"),
    ("module_coverage", "modularity", True, "identity", "fraction", "members", "module test done (n >= 6, more than one class)", True,
     "share of the members inside blocks called by the order test (0 = tested, nothing called)"),
    ("sim_median", "sequence_conservation", True, "identity", "fraction", "member pairs with a protein", ">= 2 members with protein", False,
     "median protein similarity (identical positions / longer protein) over all member pairs"),
    ("sim_iqr", "sequence_conservation", True, "identity", "fraction", "member pairs with a protein", ">= 3 members with protein", False,
     "interquartile range of the same pairwise similarities"),
    ("adjacent_minus_nonadjacent_sim", "sequence_conservation", True, "identity", "difference of fractions", "member pairs with a protein", ">= 3 members with protein", False,
     "median similarity of neighbouring members minus median similarity of non-neighbouring members"),
    # ---- kept for interpretation, never in the shape model
    ("n_members", "size", False, "log10", "genes", "-", "always", False, "number of member genes (size; separate size-sensitive model only)"),
    ("span_bp", "size", False, "log10", "bp", "-", "always", False, "span from the first to the last unit (size; separate size-sensitive model only)"),
    ("module_unit_share", "modularity", False, "identity", "fraction", "members", "a module was called", True, "genes in one unit of the first called block / members"),
    ("n_modules", "modularity", False, "identity", "count", "-", "module test done", True, "number of distinct called blocks"),
    ("module_interruption_fraction", "modularity", False, "identity", "fraction", "members in called blocks", "a module was called", True,
     "(lost members + mismatches + other genes inside) / members of the called blocks"),
    ("best_lag", "periodicity", False, "identity", "gene ranks", "-", "n >= 4", True, "lag with the highest class recurrence (W37)"),
]
F_NAMES = [f[0] for f in FEATURES]
F_GROUP = {f[0]: f[1] for f in FEATURES}
F_SHAPE = [f[0] for f in FEATURES if f[2]]
F_TRANSFORM = {f[0]: f[3] for f in FEATURES}
F_CLASSDEP = {f[0] for f in FEATURES if f[7]}
GROUPS = ["compactness", "continuity", "orientation", "composition", "path_organisation", "periodicity", "modularity", "sequence_conservation"]


def dictionary_rows():
    rows = []
    for n, g, shp, tr, unit, den, when, cd, desc in FEATURES:
        rows.append(dict(feature=n, feature_group=g, predeclared_in_shape_model=shp, transform=tr, unit=unit, denominator=den,
                         defined_when=when, missing_convention="NaN with a reason in missing_reasons; never 0",
                         class_dependent="median over the identity grid; per-cut-off values kept" if cd else "no", description=desc))
    return rows


def transform(name, x):
    t = F_TRANSFORM[name]
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return float("nan")
    if t == "log10p1":
        return math.log10(1.0 + max(0.0, x))
    if t == "log10":
        return math.log10(x) if x > 0 else float("nan")
    return float(x)


def _entropy(counts):
    n = sum(counts)
    return -sum((c / n) * math.log(c / n) for c in counts if c) if n else 0.0


def _class_features(mem, labels):
    """label-free summaries of one class assignment"""
    n = len(mem)
    lab = [labels.get(u["gene_id"], "?") for u in mem]
    tok = [f'{l}{u["strand_chrom"]}' for l, u in zip(lab, mem)]
    f = {}
    cnt = Counter(lab)
    if n >= 2:
        f["class_richness"] = (len(cnt) - 1) / (n - 1)
        f["class_entropy_norm"] = _entropy(cnt.values()) / math.log(n)
        f["class_dominance"] = max(cnt.values()) / n
        f["self_transition_fraction"] = sum(a == b for a, b in zip(tok, tok[1:])) / (n - 1)
    if n >= 3:
        runs = Counter(t for t, _ in W.run_length(lab))
        f["dispersed_recurrence_fraction"] = sum(1 for v in runs.values() if v >= 2) / len(cnt)
        big = Counter(min((a, b), (flip(b), flip(a))) for a, b in zip(tok, tok[1:]))
        f["transition_entropy_norm"] = _entropy(big.values()) / math.log(n - 1) if n > 2 else float("nan")
    return f


def fingerprint(units, labels_by_cut, sim, cfg, rng, statements_by_cut=None, count_pseudogenes=False):
    """-> (values {feature or feature@cut: raw value}, missing {feature: reason})
    labels_by_cut: {cutoff key: {gene_id: class}}; sim(a, b) -> similarity or nan (None = no sequence evidence)
    statements_by_cut: {cutoff key: statements dict of modules.analyse} (computed here without nulls when absent)"""
    mem = members(units)
    n = len(mem)
    v, miss = {}, {}

    def need(k, names, why):
        if not k:
            for x in names:
                miss[x] = why
        return k

    v["n_members"] = n
    lo, hi = (min(u["start0"] for u in units), max(u["end"] for u in units)) if units else (0, 0)
    v["span_bp"] = hi - lo
    oth, pse, gap = M.between_counts(units)
    if count_pseudogenes:
        oth = [a + b for a, b in zip(oth, pse)]
    n_other = sum(1 for u in units if u["unit_kind"] == "other_gene" or (count_pseudogenes and u["unit_kind"] == "pseudogene_record"))
    if need(n >= 2, ["intermember_dist_median", "spacing_per_gene_length", "member_bp_fraction", "uninterrupted_step_fraction",
                     "intervening_per_step", "steps_ge2_intervening_fraction", "cooriented_fraction", "strand_entropy",
                     "longest_strand_run_share", "convergent_fraction", "divergent_fraction", "intervening_unit_fraction"],
            "fewer than 2 members"):
        d = [max(0, b["start0"] - a["end"]) for a, b in zip(mem, mem[1:])]
        v["intermember_dist_median"] = float(np.median(d))
        gl = float(np.median([u["length_bp"] for u in mem]))
        v["spacing_per_gene_length"] = v["intermember_dist_median"] / gl if gl > 0 else float("nan")
        if need(n >= 4, ["intermember_dist_qcd"], "fewer than 4 members"):
            q = M._qcd(d)
            if isinstance(q, float) and math.isnan(q):
                # all distances zero (overlapping or abutting genes): dispersion is 0 by observation, not missing
                q = 0.0
            v["intermember_dist_qcd"] = q
        iv = sorted((u["start0"], u["end"]) for u in mem)
        cov, ce = 0, lo
        for s, e in iv:
            s = max(s, ce)
            if e > s:
                cov += e - s
                ce = e
        gap_bp = sum(u["length_bp"] for u in units if u["unit_kind"] == "assembly_gap")
        call = (hi - lo) - gap_bp
        v["member_bp_fraction"] = cov / call if call > 0 else float("nan")
        v["uninterrupted_step_fraction"] = sum(1 for x in oth if x == 0) / len(oth)
        v["intervening_per_step"] = sum(oth) / len(oth)
        v["steps_ge2_intervening_fraction"] = sum(1 for x in oth if x >= 2) / len(oth)
        v["intervening_unit_fraction"] = n_other / (n + n_other)
        st = [u["strand_chrom"] for u in mem]
        known = [s for s in st if s in "+-"]
        if need(len(known) >= 2, ["cooriented_fraction", "strand_entropy", "longest_strand_run_share", "convergent_fraction", "divergent_fraction"],
                "fewer than 2 members with a strand"):
            pairs = list(zip(known, known[1:]))
            v["cooriented_fraction"] = sum(a == b for a, b in pairs) / len(pairs)
            v["convergent_fraction"] = sum(a == "+" and b == "-" for a, b in pairs) / len(pairs)
            v["divergent_fraction"] = sum(a == "-" and b == "+" for a, b in pairs) / len(pairs)
            p = min(known.count("+"), known.count("-")) / len(known)
            v["strand_entropy"] = 0.0 if p in (0.0, 1.0) else -(p * math.log2(p) + (1 - p) * math.log2(1 - p))
            v["longest_strand_run_share"] = max(c for _, c in W.run_length(known)) / len(known)
    s2s = [b["start0"] - a["start0"] for a, b in zip(mem, mem[1:])]
    if need(n >= 4, ["start_step_qcd", "start_regular_share"], "fewer than 4 members"):
        q = M._qcd(s2s)
        v["start_step_qcd"] = q
        per = W.median(s2s)
        v["start_regular_share"] = sum(1 for x in s2s if abs(x - per) <= cfg["spacing_test"]["regular_tolerance"] * per) / len(s2s) if per else float("nan")
    # ---- sequence conservation
    ids = [u["gene_id"] for u in mem]
    S = None
    if sim is not None and n >= 2:
        S = np.array([[sim(a, b) if a != b else np.nan for b in ids] for a in ids], dtype=float)
    seq_names = ["sim_median", "sim_iqr", "adjacent_minus_nonadjacent_sim", "identity_rank_distance_rho"]
    if S is None:
        for x in seq_names:
            miss[x] = "no sequence similarity evidence for this cluster"
    else:
        iu = np.triu_indices(n, 1)
        allp = S[iu]
        dist = (iu[1] - iu[0]).astype(float)
        okp = ~np.isnan(allp)
        nprot = int((~np.isnan(S).all(axis=1)).sum()) if n > 1 else 0
        if need(okp.sum() >= 1, ["sim_median"], "fewer than 2 members with a protein"):
            v["sim_median"] = float(np.median(allp[okp]))
        if need(okp.sum() >= 3, ["sim_iqr", "adjacent_minus_nonadjacent_sim"], "fewer than 3 members with a protein"):
            v["sim_iqr"] = float(np.percentile(allp[okp], 75) - np.percentile(allp[okp], 25))
            adj = allp[okp & (dist == 1)]
            non = allp[okp & (dist > 1)]
            if need(len(adj) and len(non), ["adjacent_minus_nonadjacent_sim"], "no adjacent or no non-adjacent pair with proteins"):
                v["adjacent_minus_nonadjacent_sim"] = float(np.median(adj) - np.median(non))
        if need(nprot >= 4 and okp.sum() >= 6, ["identity_rank_distance_rho"], "fewer than 4 members with a protein"):
            if np.ptp(allp[okp]) < 1e-12:
                v["identity_rank_distance_rho"] = 0.0        # all copies equally similar: no trend with distance (observed, not missing)
            else:
                v["identity_rank_distance_rho"] = float(spearmanr(dist[okp], allp[okp]).statistic)
    # ---- class-dependent features: every cut-off, then the median over the grid
    per = {}
    for ck, labels in labels_by_cut.items():
        cf = _class_features(mem, labels)
        stt = (statements_by_cut or {}).get(ck)
        if stt is None:
            stt = M.analyse(units, labels, rng, cfg, sim=None, nulls=False)["statements"]
        if n >= 4:
            cf["lag_match_excess"] = stt["lag_match_excess"]
            cf["exact_repeat_coverage"] = stt["exact_repeat_coverage"]
            cf["best_lag"] = stt["best_lag"]
        if stt.get("module_tested"):
            cf["module_coverage"] = stt["module_coverage"]
            cf["n_modules"] = stt["n_modules"]
            if stt.get("module_called"):
                cf["module_unit_share"] = stt["module_unit_genes"] / n
                cf["module_interruption_fraction"] = stt["module_interruption_fraction"]
        per[ck] = cf
        for k2, x in cf.items():
            v[f"{k2}@{ck}"] = x
    for name in F_CLASSDEP:
        xs = [per[ck][name] for ck in per if name in per[ck] and not (isinstance(per[ck][name], float) and math.isnan(per[ck][name]))]
        if xs:
            v[name] = float(np.median(xs))
            v[f"{name}@n_cutoffs_defined"] = len(xs)
    if n < 2:
        for x in ("class_richness", "class_entropy_norm", "class_dominance", "self_transition_fraction"):
            miss[x] = "fewer than 2 members"
    if n < 3:
        for x in ("dispersed_recurrence_fraction", "transition_entropy_norm"):
            miss[x] = "fewer than 3 members"
    if n < 4:
        for x in ("lag_match_excess", "exact_repeat_coverage", "best_lag"):
            miss[x] = "fewer than 4 members"
    if "module_coverage" not in v:
        miss["module_coverage"] = miss["n_modules"] = (f"module test not done: fewer than {cfg['module']['min_tokens']} members" if n < cfg["module"]["min_tokens"]
                                                       else "module test not done at any cut-off (one class, or the order null is degenerate, or nulls were not run)")
    for x in ("module_unit_share", "module_interruption_fraction"):
        if x not in v:
            miss[x] = "no module called"
    for name in F_NAMES:
        if name not in v or (isinstance(v[name], float) and math.isnan(v[name])):
            v[name] = float("nan")
            miss.setdefault(name, "undefined for this cluster")
    return v, miss


def w37_features(units, labels):
    """the pilot's feature row, computed by the unchanged pilot code (label_path = class label)"""
    from .paths import with_labels
    return W.path_features(with_labels(units, labels))
