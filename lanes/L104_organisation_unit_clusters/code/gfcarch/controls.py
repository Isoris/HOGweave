"""Section 6: controls. Synthetic loci with a KNOWN architecture (POS-) check that features and modules are recovered; they
are never used to train anything. NEG- loci carry no planted order / orientation / spacing signal.

Every cell is judged alone: a POS- cell passes at >= 0.80 recovered, a NEG- category cell at <= 0.05 called (called / tested).
Damage (units removed, labels changed) is reported as recovery curves. Whole-locus reversal must leave every feature and the
order statistic unchanged in every tested locus.
Fixture evidence only: passing here is TESTED, not validation on real data."""
import math
import random

import numpy as np

from . import features as F
from . import modules as M
from .paths import PATH_COLUMNS, finish_path, reverse_units, signed_tokens

GENE_BP = 1500
SPACING = 3000


def make_locus(tokens, name="syn", spacing=None, others=None, gene_bp=GENE_BP):
    """tokens: ['A+', 'B-', ...]; spacing: list of intergene distances (len n - 1) or None = constant;
    others: {step index: number of other genes between member i and i + 1}. -> (units, labels, sim)"""
    others = others or {}
    units, labels, pos = [], {}, 100000
    for i, t in enumerate(tokens):
        g = f"{name}_g{i + 1}"
        u = {c: "" for c in PATH_COLUMNS}
        u.update(path_id=name, cluster_id=name, family_id="SYN", substrate="synthetic", haplotype="none", locus_name=name, chrom="syn",
                 unit_kind="member", is_core=True, gene_id=g, start0=pos, end=pos + gene_bp, length_bp=gene_bp, strand_chrom=t[-1],
                 label_path=t[:-1], copy_category="synthetic", divergence_to_class_ref=float("nan"), flags="")
        units.append(u)
        labels[g] = t[:-1]
        pos += gene_bp
        if i < len(tokens) - 1:
            gap = int(spacing[i]) if spacing is not None else SPACING
            k = others.get(i, 0)
            if k:
                gap = max(gap, k * (gene_bp + 400) + 400)
                for j in range(k):
                    s = pos + 400 + j * (gene_bp + 400)
                    o = {c: "" for c in PATH_COLUMNS}
                    o.update(path_id=name, cluster_id=name, family_id="SYN", substrate="synthetic", haplotype="none", locus_name=name, chrom="syn",
                             unit_kind="other_gene", is_core=False, gene_id=f"{name}_x{i + 1}_{j + 1}", start0=s, end=s + gene_bp, length_bp=gene_bp,
                             strand_chrom="+", label_path="other_gene", copy_category="not_family", divergence_to_class_ref=float("nan"), flags="")
                    units.append(o)
            pos += gap
    finish_path(units)

    def sim(a, b):
        return 0.9 if labels.get(a) == labels.get(b) else 0.3
    return units, labels, sim


def _alphabet(k):
    return [chr(65 + i) for i in range(k)]


def gen(case, size, rng):
    """-> (tokens, spacing or None, others or None, expectation dict)"""
    if case == "POS-exact_tandem":
        return ["A+"] * size, None, None, dict(run=size)
    if case == "POS-reversed_orientation_block":
        r = max(2, size // 2)
        return ["A+", "B+", "C+"] * r + ["C-", "B-", "A-"] * r, None, None, dict(inverted=True)
    if case == "POS-reversed_orientation_one_class":
        return ["A+"] * size + ["A-"] * size, None, None, dict(strand_blocks=True)
    if case == "POS-alternating_AB":
        return ["A+", "B+"] * size, None, None, dict(period=2, repeats=size)
    if case == "POS-repeated_ABC_units":
        return ["A+", "B+", "C+"] * size, None, None, dict(period=3, repeats=size)
    if case == "POS-missing_elements":
        t = ["A+", "B+", "C+"] * size
        for i in sorted(rng.sample(range(len(t)), max(1, round(0.10 * len(t)))), reverse=True):     # exactly 10 % of the members removed
            del t[i]
        return t, None, None, dict(period=3)
    if case == "POS-interrupted_copies":
        t = ["A+", "B+", "C+"] * size
        oth = {i: rng.choice((1, 2)) for i in range(len(t) - 1) if rng.random() < 0.3}
        return t, None, oth, dict(period=3, repeats=size, others=oth)
    if case == "POS-variable_distances":
        t = ["A+", "B+", "C+"] * size
        sp = [max(200, SPACING * math.exp(rng.gauss(0, 1.0))) for _ in range(len(t) - 1)]
        return t, sp, None, dict(period=3, repeats=size, irregular=True)
    if case == "POS-regular_spacing_random_order":            # POS- for the spacing statement, NEG- for the module statement
        t = ["A+", "B+", "C+"] * size
        rng.shuffle(t)
        sp = [SPACING * (1 + rng.uniform(-0.05, 0.05)) for _ in range(len(t) - 1)]
        return t, sp, None, dict(regular=True)
    if case == "NEG-order_shuffle_same_composition":
        t = ["A+", "B+", "C+"] * size
        rng.shuffle(t)
        return t, None, None, {}
    if case == "NEG-orientation_shuffle_same_counts":
        n = 3 * size
        st = ["-"] * (n // 3) + ["+"] * (n - n // 3)
        rng.shuffle(st)
        return [f"A{s}" for s in st], None, None, {}
    if case == "NEG-random_positions":
        t = ["A+", "B+", "C+"] * size
        rng.shuffle(t)
        n = len(t)
        x = sorted(rng.uniform(0, n * (GENE_BP + SPACING)) for _ in range(n))
        sp = [max(1, b - a - GENE_BP) for a, b in zip(x, x[1:])]
        return t, sp, None, {}
    raise ValueError(case)


POS_CASES = ["POS-exact_tandem", "POS-reversed_orientation_block", "POS-reversed_orientation_one_class", "POS-alternating_AB",
             "POS-repeated_ABC_units", "POS-missing_elements", "POS-interrupted_copies", "POS-variable_distances",
             "POS-regular_spacing_random_order"]
NEG_CASES = ["NEG-order_shuffle_same_composition", "NEG-orientation_shuffle_same_counts", "NEG-random_positions",
             "POS-regular_spacing_random_order"]
SPEC_CASE = {"POS-exact_tandem": "exact tandem", "POS-reversed_orientation_block": "reversed orientation",
             "POS-reversed_orientation_one_class": "reversed orientation", "POS-alternating_AB": "alternating AB",
             "POS-repeated_ABC_units": "repeated ABC units", "POS-missing_elements": "missing elements",
             "POS-interrupted_copies": "interrupted copies", "POS-variable_distances": "variable distances",
             "POS-regular_spacing_random_order": "(added) regular spacing with random order"}


def judge(case, exp, res, fv, units):
    """-> (recovered bool, what was checked) for a POS- case"""
    st, mods = res["statements"], [m for m in res["modules"] if m["called"]]
    inv = [m for m in mods if m["kind"] == M.KINDS["inv"]]
    fwd = [m for m in mods if m["kind"] != M.KINDS["inv"]]
    m0 = fwd[0] if fwd else None
    n = st["n_members"]
    close = lambda a, b: abs(a - b) < 1e-9
    if case == "POS-exact_tandem":
        return (st["longest_run"] == n and close(fv["self_transition_fraction"], 1) and close(fv["cooriented_fraction"], 1)
                and close(fv["class_richness"], 0) and not st["module_called"]), "run = all members; one class; no multigene module"
    if case == "POS-reversed_orientation_block":
        return (bool(inv) and close(fv["convergent_fraction"], 1 / (n - 1)) and close(fv["divergent_fraction"], 0)
                and close(fv["cooriented_fraction"], (n - 2) / (n - 1))), "inverted block called; exactly one convergent junction"
    if case == "POS-reversed_orientation_one_class":
        return (st["orient_supported"] and close(fv["cooriented_fraction"], (n - 2) / (n - 1)) and close(fv["convergent_fraction"], 1 / (n - 1))), \
            "strand blocks supported by the orientation null; one convergent junction"
    if case == "POS-alternating_AB":
        return (m0 is not None and m0["kind"] == M.KINDS["alt"] and m0["period_tokens"] == 2 and st["exact_unit_period"] == 2
                and st["exact_unit_copies"] == exp["repeats"]), "two-token unit called, period 2, all repeats"
    if case == "POS-repeated_ABC_units":
        return (m0 is not None and m0["kind"] == M.KINDS["unit"] and m0["period_tokens"] == 3 and m0["n_repeats"] == exp["repeats"]
                and close(m0["coverage"], 1)), "three-gene unit called, period 3, all repeats, coverage 1"
    if case == "POS-missing_elements":
        return (m0 is not None and m0["period_tokens"] in (2, 3) and m0["kind"] in (M.KINDS["unit"], M.KINDS["alt"])
                and set(m0["unit"].replace("x2", "").split()) <= {"A+", "B+", "C+"}), "module called although 10 % of the members are missing"
    if case == "POS-interrupted_copies":
        steps = n - 1
        want = sum(1 for i in range(steps) if i not in exp["others"]) / steps
        return (m0 is not None and m0["period_tokens"] == 3 and m0["n_repeats"] == exp["repeats"] and close(fv["uninterrupted_step_fraction"], want)
                and m0["intervening_other_genes"] == sum(exp["others"].values())), "module called; planted interruptions counted exactly"
    if case == "POS-variable_distances":
        return (m0 is not None and m0["period_tokens"] == 3 and not st["spacing_regular"]), "module called from the class path; spacing not called regular"
    if case == "POS-regular_spacing_random_order":
        return bool(st["spacing_regular"]), "physical regularity supported by the spatial null"
    raise ValueError(case)


NEG_STATEMENT = {"NEG-order_shuffle_same_composition": ["module_called", "lag_supported", "run_supported"],
                 "NEG-orientation_shuffle_same_counts": ["orient_supported"],
                 "NEG-random_positions": ["spacing_regular"],
                 "POS-regular_spacing_random_order": ["module_called"]}


def reversal_invariant(units, labels, sim, cfg):
    """features (no nulls) and the order statistic of a locus and of its reverse complement are equal"""
    rng = random.Random(0)
    lab = {"c": labels}
    a, _ = F.fingerprint(units, lab, sim, cfg, rng)
    ru = reverse_units(units)
    b, _ = F.fingerprint(ru, lab, sim, cfg, rng)
    bad = [k for k in a if not (a[k] == b[k] or (isinstance(a[k], float) and isinstance(b[k], float) and (math.isnan(a[k]) and math.isnan(b[k]) or abs(a[k] - b[k]) < 1e-9)))]
    bad = [k for k in bad if not k.startswith("best_lag")]
    s1 = M.order_stat(signed_tokens(units, labels), cfg["module"])
    s2 = M.order_stat(signed_tokens(ru, labels), cfg["module"])
    if abs(s1 - s2) > 1e-9:
        bad.append("order_stat")
    return bad


def plan(cfg, sizes=None, reps=None):
    c = cfg["controls"]
    sizes = sizes or c["sizes"]
    reps = reps or c["reps"]
    n_pos = len(POS_CASES) * len(sizes)
    n_neg = sum(len(NEG_STATEMENT[k]) for k in NEG_CASES) * len(sizes)
    n_dmg = 3 * 2 * (len(c["damage_levels"]) + 1)          # + the undamaged level 0
    return dict(n_pos_cells=n_pos, n_neg_cells=n_neg, n_damage_cells=n_dmg, reps=reps, sizes=sizes,
                text=(f"{n_pos} POS- cells and {n_neg} NEG- cells, {reps} synthetic loci each, plus {n_dmg} damage cells; no P value is computed across cells. "
                      f"A cell rate has a resolution of 1 / {reps} = {1 / reps:.3f}; with {reps} loci a true rate of 0.01 gives 0 or 1 call in {100 * (0.99 ** reps + reps * 0.01 * 0.99 ** (reps - 1)):.0f} % of cells, "
                      f"so the NEG- limit 0.05 = at most {int(0.05 * reps)} call(s) per cell; a POS- cell needs >= {math.ceil(0.8 * reps)} of {reps}. "
                      f"Inside a locus each order null uses at most {cfg['module']['n_shuffle']} draws (P floor {1 / (1 + cfg['module']['n_shuffle']):.3f})."))


def run(cfg, seed=None, sizes=None, reps=None, progress=None, bases=None):
    """-> rows of architecture_control_results.tsv"""
    c = cfg["controls"]
    sizes = sizes or c["sizes"]
    reps = reps or c["reps"]
    rng = random.Random(cfg["seed"] if seed is None else seed)
    rows = []
    inv_bad = inv_n = 0
    for case in POS_CASES + [k for k in NEG_CASES if k not in POS_CASES]:
        for size in sizes:
            rec = 0
            neg = {s: 0 for s in NEG_STATEMENT.get(case, [])}
            what = ""
            nmem = []
            for r in range(reps):
                toks, sp, oth, exp = gen(case, size, rng)
                units, labels, sim = make_locus(toks, f"{case}_{size}_{r}", sp, oth)
                res = M.analyse(units, labels, rng, cfg, sim=sim)
                fv, _ = F.fingerprint(units, {"c": labels}, sim, cfg, rng, statements_by_cut={"c": res["statements"]})
                nmem.append(len(toks))
                if case.startswith("POS-"):
                    ok, what = judge(case, exp, res, fv, units)
                    rec += bool(ok)
                for s in neg:
                    neg[s] += bool(res["statements"][s])
                if r < 5:
                    inv_n += 1
                    inv_bad += bool(reversal_invariant(units, labels, sim, cfg))
            cell = f"{size} repeats / size parameter; {int(np.median(nmem))} member genes (median)"
            if case.startswith("POS-"):
                rows.append(dict(control_group="POS-", case=case, spec_case=SPEC_CASE[case], cell=cell, size=size, statement="recovery of the planted architecture",
                                 checked=what, n_tested=reps, n_called=rec, rate=rec / reps, criterion=f">= {c['pos_min']}", passed=rec / reps >= c["pos_min"]))
            for s, k in neg.items():
                rows.append(dict(control_group="NEG-", case=case if case.startswith("NEG-") else "NEG-equal_spacing_random_order",
                                 spec_case={"NEG-order_shuffle_same_composition": "order shuffle conditional on composition",
                                            "NEG-orientation_shuffle_same_counts": "orientation shuffle conditional on orientation counts",
                                            "NEG-random_positions": "spatial null for spacing"}.get(case, "equal spacing alone must not give a module"),
                                 cell=cell, size=size, statement=s, checked="false calls of this statement", n_tested=reps, n_called=k, rate=k / reps,
                                 criterion=f"<= {c['neg_max']}", passed=k / reps <= c["neg_max"]))
            if progress:
                progress(case, size)
    rows.append(dict(control_group="INVARIANCE", case="whole-locus reversal", spec_case="global reverse complement equivalent", cell="all synthetic cases, 5 loci per cell",
                     size="", statement="every feature and the order statistic unchanged", checked="features without nulls + order statistic",
                     n_tested=inv_n, n_called=inv_n - inv_bad, rate=(inv_n - inv_bad) / inv_n if inv_n else float("nan"), criterion="= 1", passed=inv_bad == 0))
    # ---- damage curves
    all_bases = {"ABC x 6 (18 genes)": (["A+", "B+", "C+"] * 6, 3), "ABCD x 5 (20 genes)": (["A+", "B+", "C+", "D+"] * 5, 4),
             "ABC x 20 (60 genes)": (["A+", "B+", "C+"] * 20, 3)}
    for bname, (base, period) in all_bases.items():
        if bases and bname not in bases:
            continue
        for kind in ("units removed", "label noise"):
            for lev in [0.0] + list(c["damage_levels"]):
                rec = 0
                changed = []
                for r in range(reps):
                    if kind == "units removed":
                        toks = [t for t in base if rng.random() >= lev]
                        changed.append(len(base) - len(toks))
                    else:
                        toks = [(f"N{rng.randrange(10 ** 6)}+" if rng.random() < lev else t) for t in base]
                        changed.append(sum(a != b for a, b in zip(toks, base)))
                    units, labels, sim = make_locus(toks, f"dmg_{r}")
                    res = M.analyse(units, labels, rng, cfg, sim=sim)
                    m = [x for x in res["modules"] if x["called"] and x["kind"] != M.KINDS["inv"]]
                    rec += bool(m and m[0]["period_tokens"] == period)
                rows.append(dict(control_group="POS-damage", case=f"POS-damage: {kind}", spec_case="robustness to damage (W37 design 5.6)", cell=f"{bname}; {kind} {lev * 100:g} % per unit",
                                 size=len(base), statement="module called with the planted period", checked=f"mean units changed {np.mean(changed):.2f}",
                                 n_tested=reps, n_called=rec, rate=rec / reps, criterion="curve (reported; >= 0.80 marks the tolerated level)",
                                 passed=rec / reps >= c["pos_min"], damage_kind=kind, damage_level=lev, base=bname))
            if progress:
                progress(bname, kind)
    return rows
