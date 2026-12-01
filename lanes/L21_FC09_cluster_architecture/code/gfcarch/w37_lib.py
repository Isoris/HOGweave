"""W37 shared path representation and descriptive path features (pilot, 2026-11-27).

One locus (gene-family cluster or satellite array) = one ordered PATH of units.
Every unit has the same fields whatever the substrate (see UNIT_COLUMNS).
Features are descriptive measurements of a path (no classes, no clustering).

core unit  = a unit of the repeated kind (family-member gene / pseudogene record of the
             family; satellite monomer).
other unit = everything else in the path (other gene; interruption; assembly gap).
"""
from __future__ import annotations

import math
import random
from collections import Counter

UNIT_COLUMNS = [
    "path_id", "substrate", "haplotype", "locus_name", "source_locus_id", "chrom",
    "order", "unit_kind", "is_core", "label_path", "label_alt", "label_source",
    "start0", "end", "length_bp", "strand_chrom", "strand_rel", "gap_to_prev_bp",
    "divergence_to_class_ref", "divergence_source", "copy_category", "detail",
]

# ----------------------------------------------------------------------------------------
# small helpers


def shannon_norm(counts: Counter) -> float:
    n = sum(counts.values())
    k = len(counts)
    if n == 0 or k <= 1:
        return 0.0
    h = -sum((c / n) * math.log(c / n) for c in counts.values())
    return h / math.log(k)


def run_length(tokens: list) -> list[tuple]:
    """[(token, count), ...] for consecutive identical tokens."""
    out = []
    for t in tokens:
        if out and out[-1][0] == t:
            out[-1] = (t, out[-1][1] + 1)
        else:
            out.append((t, 1))
    return out


def period_profile(labels: list, max_p: int = 20) -> tuple[int, float, float]:
    """Best lag p (1..max_p) by the share of positions i with labels[i] == labels[i+p].

    Returns (best_p, match_share_at_best_p, expected_share_from_composition).
    Expected share = sum of squared label frequencies (what a random order gives).
    """
    n = len(labels)
    if n < 4:
        return (0, float("nan"), float("nan"))
    cnt = Counter(labels)
    expected = sum((c / n) ** 2 for c in cnt.values())
    best_p, best_s = 0, -1.0
    for p in range(1, min(max_p, n // 2) + 1):
        m = sum(1 for i in range(n - p) if labels[i] == labels[i + p])
        s = m / (n - p)
        if s > best_s + 1e-9:  # smallest lag wins ties
            best_p, best_s = p, s
    return (best_p, best_s, expected)


def best_module(labels: list, kmin: int = 2, kmax: int = 6) -> tuple[str, int, int]:
    """Most frequent k-gram (k in kmin..kmax) holding >= 2 distinct labels, counted
    without overlap. Score = copies * k (sequence explained). Returns (module, k, copies)."""
    best = ("", 0, 0)
    best_score = 0
    n = len(labels)
    for k in range(kmin, min(kmax, n // 2) + 1):
        seen: dict[tuple, list[int]] = {}
        for i in range(n - k + 1):
            g = tuple(labels[i:i + k])
            if len(set(g)) < 2:
                continue
            seen.setdefault(g, []).append(i)
        for g, pos in seen.items():
            last, c = -10 ** 9, 0
            for p in pos:
                if p >= last + k:
                    c += 1
                    last = p
            if c >= 2 and c * k > best_score:
                best_score = c * k
                best = ("-".join(map(str, g)), k, c)
    return best


def trigram_beyond_adjacency(labels: list) -> tuple[int, int]:
    """Observed distinct 3-grams vs 3-grams allowed by the observed adjacency (2-gram) graph.
    A ratio < 1 means the adjacency graph alone admits paths that never occur:
    the path itself carries order information that an adjacency graph loses."""
    if len(labels) < 3:
        return (0, 0)
    bi = set(zip(labels, labels[1:]))
    tri = set(zip(labels, labels[1:], labels[2:]))
    out_edges: dict = {}
    for a, b in bi:
        out_edges.setdefault(a, set()).add(b)
    possible = sum(len(out_edges.get(b, ())) for (a, b) in bi)
    return (len(tri), possible)


def jsd(c1: Counter, c2: Counter) -> float:
    keys = set(c1) | set(c2)
    n1, n2 = sum(c1.values()), sum(c2.values())
    if n1 == 0 or n2 == 0:
        return float("nan")
    p = {k: c1.get(k, 0) / n1 for k in keys}
    q = {k: c2.get(k, 0) / n2 for k in keys}
    m = {k: (p[k] + q[k]) / 2 for k in keys}

    def kl(a, b):
        return sum(a[k] * math.log2(a[k] / b[k]) for k in keys if a[k] > 0)

    return 0.5 * kl(p, m) + 0.5 * kl(q, m)


def median(xs):
    xs = sorted(x for x in xs if x is not None and not (isinstance(x, float) and math.isnan(x)))
    if not xs:
        return float("nan")
    n = len(xs)
    return xs[n // 2] if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2])


def quantile(xs, q):
    xs = sorted(x for x in xs if x is not None and not (isinstance(x, float) and math.isnan(x)))
    if not xs:
        return float("nan")
    i = (len(xs) - 1) * q
    lo, hi = math.floor(i), math.ceil(i)
    return xs[lo] + (xs[hi] - xs[lo]) * (i - lo)


# ----------------------------------------------------------------------------------------
# path features (T18 sec. 4 dimensions)


def path_features(units: list[dict]) -> dict:
    """units: dicts with keys of UNIT_COLUMNS, in path order. Returns one feature row."""
    core = [u for u in units if u["is_core"]]
    labels = [u["label_path"] for u in core]
    lab_str = [f'{u["label_path"]}{u["strand_rel"]}' for u in core]
    n = len(core)
    cnt = Counter(labels)
    f: dict = {}
    f["n_units_all"] = len(units)
    f["n_core_units"] = n
    f["n_other_units"] = len(units) - n
    # composition
    f["alphabet_size"] = len(cnt)
    f["top_label_share"] = round(cnt.most_common(1)[0][1] / n, 3) if n else float("nan")
    f["composition_entropy_norm"] = round(shannon_norm(cnt), 3)
    # homogeneity (sequence level)
    divs = [u["divergence_to_class_ref"] for u in core]
    divs = [d for d in divs if d is not None and not (isinstance(d, float) and math.isnan(d))]
    f["n_core_with_divergence"] = len(divs)
    f["divergence_median"] = round(median(divs), 4) if divs else float("nan")
    f["divergence_q10"] = round(quantile(divs, 0.10), 4) if divs else float("nan")
    f["divergence_q90"] = round(quantile(divs, 0.90), 4) if divs else float("nan")
    # local recurrence: runs of the same label
    rl = run_length(labels)
    f["n_label_runs"] = len(rl)
    f["run_compression"] = round(len(rl) / n, 3) if n else float("nan")  # 1 = no adjacent repeats
    f["longest_run"] = max((c for _, c in rl), default=0)
    # dispersed recurrence: labels seen in >= 2 separate runs
    runs_per_label = Counter(t for t, _ in rl)
    f["labels_in_ge2_separate_runs"] = sum(1 for v in runs_per_label.values() if v >= 2)
    # periodicity
    p, s, e = period_profile(labels)
    f["best_lag"] = p
    f["lag_match_share"] = round(s, 3) if not math.isnan(s) else s
    f["lag_match_expected"] = round(e, 3) if not math.isnan(e) else e
    f["lag_match_excess"] = round(s - e, 3) if not math.isnan(s) else s
    # modularity / hierarchy
    mod, k, c = best_module(labels)
    f["best_module"] = mod
    f["best_module_k"] = k
    f["best_module_copies"] = c
    f["best_module_share_of_core"] = round(c * k / n, 3) if n and k else 0.0
    mod_tandem = 0
    if k:
        g = tuple(mod.split("-"))
        i = 0
        cur = 0
        while i <= n - k:
            if tuple(labels[i:i + k]) == g:
                cur += 1
                mod_tandem = max(mod_tandem, cur)
                i += k
            else:
                cur = 0
                i += 1
    f["best_module_max_tandem_copies"] = mod_tandem
    # orientation
    strands = [u["strand_rel"] for u in core if u["strand_rel"] in "+-"]
    f["minority_strand_share"] = round(min(strands.count("+"), strands.count("-")) / len(strands), 3) if strands else float("nan")
    f["strand_switches"] = sum(1 for a, b in zip(strands, strands[1:]) if a != b)
    # continuity / spacing (bp)
    span = (max(u["end"] for u in units) - min(u["start0"] for u in units)) if units else 0
    core_bp = sum(u["length_bp"] for u in core)
    f["span_bp"] = span
    f["core_bp_share_of_span"] = round(core_bp / span, 3) if span else float("nan")
    gaps = []
    for a, b in zip(core, core[1:]):
        gaps.append(max(0, b["start0"] - a["end"]))
    f["core_spacing_median_bp"] = round(median(gaps), 1) if gaps else float("nan")
    f["core_spacing_q90_bp"] = round(quantile(gaps, 0.9), 1) if gaps else float("nan")
    # spacing period: start-to-start distance of consecutive core units
    s2s = [b["start0"] - a["start0"] for a, b in zip(core, core[1:]) if b["start0"] > a["start0"]]
    if len(s2s) >= 3:
        per = median(s2s)
        f["start_to_start_median_bp"] = round(per, 1)
        f["start_to_start_regular_share"] = round(sum(1 for x in s2s if abs(x - per) <= 0.25 * per) / len(s2s), 3)
        # steps close (+-10 %) to an integer multiple >= 2 of the period: candidate empty slots
        # (a missing, unannotated or deleted unit) - to be checked, never a call
        mult = 0
        for x in s2s:
            k = round(x / per) if per else 0
            if k >= 2 and abs(x - k * per) <= 0.10 * per:
                mult += 1
        f["steps_at_period_multiple"] = mult
    else:
        f["start_to_start_median_bp"] = float("nan")
        f["start_to_start_regular_share"] = float("nan")
        f["steps_at_period_multiple"] = 0
    # other units between consecutive core units
    idx = [i for i, u in enumerate(units) if u["is_core"]]
    between = [j - i - 1 for i, j in zip(idx, idx[1:])]
    f["core_steps_with_other_unit_share"] = round(sum(1 for b in between if b > 0) / len(between), 3) if between else float("nan")
    # path vs adjacency graph
    to, tp = trigram_beyond_adjacency(lab_str)
    f["trigrams_observed"] = to
    f["trigrams_allowed_by_adjacency"] = tp
    f["trigram_ratio"] = round(to / tp, 3) if tp else float("nan")
    # spatial organisation: composition change first vs second half
    h = n // 2
    f["composition_jsd_halves"] = round(jsd(Counter(labels[:h]), Counter(labels[h:])), 3) if n >= 4 else float("nan")
    return f


SHUFFLE_FEATURES = ["run_compression", "lag_match_excess", "best_module_share_of_core",
                    "strand_switches", "composition_jsd_halves", "trigram_ratio"]


def shuffled_null(units: list[dict], n_iter: int = 200, seed: int = 37) -> dict:
    """NEG- control: shuffle the order of core units (label + strand + divergence travel
    together), keep composition, keep the positions of other units. Returns mean and sd of
    SHUFFLE_FEATURES under the shuffle."""
    rng = random.Random(seed)
    core_idx = [i for i, u in enumerate(units) if u["is_core"]]
    payload = [(units[i]["label_path"], units[i]["strand_rel"], units[i]["divergence_to_class_ref"]) for i in core_idx]
    acc = {k: [] for k in SHUFFLE_FEATURES}
    for _ in range(n_iter):
        rng.shuffle(payload)
        sh = [dict(u) for u in units]
        for i, (lab, st, dv) in zip(core_idx, payload):
            sh[i]["label_path"], sh[i]["strand_rel"], sh[i]["divergence_to_class_ref"] = lab, st, dv
        ff = path_features(sh)
        for k in SHUFFLE_FEATURES:
            v = ff[k]
            if not (isinstance(v, float) and math.isnan(v)):
                acc[k].append(v)
    out = {}
    for k, v in acc.items():
        if v:
            m = sum(v) / len(v)
            sd = (sum((x - m) ** 2 for x in v) / max(1, len(v) - 1)) ** 0.5
        else:
            m, sd = float("nan"), float("nan")
        out[f"NEG_{k}_mean"] = round(m, 3)
        out[f"NEG_{k}_sd"] = round(sd, 3)
    return out


# ----------------------------------------------------------------------------------------
# POS- synthetic paths with a known architecture


def synthetic_path(path_id: str, tokens: list[str], unit_bp: int = 1000, spacing: int = 200) -> list[dict]:
    """tokens like 'A+', 'B-', 'x' (other unit), '_' (gap / deleted slot: skipped, adds spacing)."""
    units = []
    pos = 0
    order = 0
    for t in tokens:
        if t == "_":
            pos += unit_bp + spacing
            continue
        order += 1
        core = t != "x"
        lab = t[0] if core else "other"
        st = t[1] if core and len(t) > 1 else "."
        units.append({
            "path_id": path_id, "substrate": "synthetic", "haplotype": "none", "locus_name": path_id,
            "source_locus_id": "", "chrom": "", "order": order, "unit_kind": "core" if core else "other",
            "is_core": core, "label_path": lab, "label_alt": lab, "label_source": "synthetic",
            "start0": pos, "end": pos + unit_bp, "length_bp": unit_bp, "strand_chrom": st, "strand_rel": st,
            "gap_to_prev_bp": spacing if order > 1 else 0, "divergence_to_class_ref": float("nan"),
            "divergence_source": "none", "copy_category": "synthetic", "detail": "",
        })
        pos += unit_bp + spacing
    return units


POS_PATHS = {
    # expected: one label, longest run = 12, no module, lag 1 trivially, excess 0
    "POS-homogeneous_array": ["A+"] * 12,
    # expected: module A-B-C, 4 tandem copies, lag 3, positive excess
    "POS-compound_ABCx4": ["A+", "B+", "C+"] * 4,
    # expected: module found despite one deleted B; fewer tandem copies
    "POS-compound_with_deletion": ["A+", "B+", "C+", "A+", "B+", "C+", "A+", "_", "C+", "A+", "B+", "C+"],
    # expected: strand switch at the block junction; module A-B-C and C-B-A both present
    "POS-inverted_block": ["A+", "B+", "C+", "A+", "B+", "C+", "C-", "B-", "A-", "C-", "B-", "A-"],
    # expected: other units between most core steps; dispersed recurrence of A
    "POS-interspersed_cluster": ["A+", "x", "A+", "x", "x", "B+", "x", "C-", "x", "x", "B+", "x", "A+"],
}
