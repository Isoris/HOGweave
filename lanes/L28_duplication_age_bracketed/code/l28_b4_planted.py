"""Planted known-answer control of the B4 GROUP ASSIGNMENT at N12 (coordinator follow-up, 2026-11-30).

Same synthetic trees as l28_pos_control (build / sampling reused), run through the B4 assignment path exactly as
gfcgraph.b4.process_tree computes the stored groups (read-only import of L08): species tree pruned to the taxa of the tree,
level resolved with reconcile.resolve_level, one Rooted reading per root of the ensemble (b4.DEFAULT_ROOTS = min_dup, min_dup_min_loss,
midpoint; + outgroup Trichomycterus_rosablanca where present; support from settings [80, 95]), reconcile.partition_of at N12 with
the Gar / Mac leaves as the catalogue copies, then b4._core (groups identical under every root; the rest unresolved_by_root).
The same is repeated with the loss-aware root set (min_dup_min_loss + outgroup) as the candidate fix.
Per replicate: RIGHT (core groups == expected partition, every copy assigned), WRONG_STABLE (a returned root-stable group merges copies
of two expected groups, or copies of one expected group sit in two returned groups), UNRESOLVED (no wrong group, some copies unresolved_by_root).

    python -B l28_b4_planted.py --cells 1-6 --reps 200 ; python -B l28_b4_planted.py --cells 7-12 --reps 200 --append
"""
import os, sys, random, argparse, time, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import l28_lib as L
import l28_pos_control as PC
from gfcgraph import b4 as B4

RES = os.path.join(os.path.dirname(HERE), "RESULTS")
GAR, MAC = "Clarias_gariepinus", "Clarias_macrocephalus"
# id, planted X, loss rule, low support on planted node, noise elsewhere, expected partition (as copy tags), kind
CELLS = [
    ("B4-1 before the split, both paralogues kept in both species (two groups)", "N12", None, False, False, [["G1", "M1"], ["G2", "M2"]], "POS-"),
    ("B4-2 after the split on the Gar lineage (N13) (one group, both Gar copies)", "N13", None, False, False, [["G1", "G2", "M"]], "POS-"),
    ("B4-3 after the split, Gar tip (one group, both Gar copies)", GAR, None, False, False, [["G1", "G2", "M"]], "POS-"),
    ("B4-4 after the split, Mac tip (one group, both Mac copies)", MAC, None, False, False, [["G", "M1", "M2"]], "POS-"),
    ("B4-5 above the panel root (two groups)", "N0", None, False, False, [["G1", "M1"], ["G2", "M2"]], "POS-"),
    ("B4-6 before the split, Mac lost from paralogue 2 (two groups, one Gar-only)", "N12", "mac_one", False, False, [["G1", "M1"], ["G2"]], "POS-"),
    ("B4-7 before the split, 20% of other branches under the support rule (two groups)", "N12", None, False, True, [["G1", "M1"], ["G2", "M2"]], "POS-"),
    ("B4-8 after the split (N13), planted node under the support rule (one group)", "N13", None, True, False, [["G1", "G2", "M"]], "POS-"),
    ("B4-9 before the split, planted node under the support rule (two groups expected; unresolved acceptable)", "N12", None, True, False, [["G1", "M1"], ["G2", "M2"]], "POS-"),
    ("B4-10 before the split, Gar lost from paralogue 2 (two groups, one Mac-only)", "N12", "gar_one", False, False, [["G1", "M1"], ["M2"]], "POS-"),
    ("LIMIT-1 before the split, reciprocal loss (truth: two single-copy groups; tree looks like a speciation)", "N12", "reciprocal", False, False, [["M1"], ["G2"]], "known limitation"),
]


def tag_of(label):
    sp, _, rest = label.split("|", 2)
    h = "G" if sp == GAR else "M" if sp == MAC else None
    if h is None:
        return None
    c = rest[-1] if rest.endswith(("c1", "c2")) else ""
    return h + c


def run_ensemble(gt, st_full, spec_list):
    st, _, _ = L.R.prune_species_tree(st_full, set(gt.leaf.values()))
    lv = L.R.resolve_level(st_full, "N12", st, set(gt.leaf.values()))
    if lv["state"] == L.R.NOT_ASSESSABLE:
        return None, "N12 NOT_ASSESSABLE"
    ms = L.min_support(); parts = []
    name_of = lambda i: gt.label[i] if gt.leaf[i] in (GAR, MAC) else None
    for spec in spec_list:
        try:
            rs = L.R.roots(gt, st, spec)
        except L.R.RootError:
            continue
        for key, r in rs:
            rd = L.R.Rooted(gt, st, r, "species_overlap", ms, 0)
            parts.append(L.R.partition_of(rd, lv["node"], name_of))
    core, unres = B4._core(parts)
    return (core, unres, len(parts)), ""


def judge(core, unres, expected_sets):
    exp_of = {}
    for gi, s in enumerate(expected_sets):
        for m in s:
            exp_of[m] = gi
    wrong = False
    for g in core:
        if len({exp_of.get(m) for m in g}) > 1:
            wrong = True
    seen = {}
    for gi, g in enumerate(core):
        for m in g:
            e = exp_of.get(m)
            if e in seen and seen[e] != gi:
                wrong = True
            seen[e] = gi
    if wrong:
        return "WRONG_STABLE"
    if not unres and sorted(sorted(g) for g in core) == sorted(sorted(s) for s in expected_sets):
        return "RIGHT"
    return "UNRESOLVED"


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--reps", type=int, default=200); ap.add_argument("--seed", type=int, default=20261130)
    ap.add_argument("--cells", default="1-11"); ap.add_argument("--date", default="2026-11-30"); ap.add_argument("--append", action="store_true")
    a = ap.parse_args(); lo, hi = map(int, a.cells.split("-")); rng = random.Random(a.seed + lo)
    st = L.species_tree(); PC.GAR_SIDE, PC.MAC_SIDE = L.side_sets(st)
    gar_one_patch()
    out = os.path.join(RES, f"L28_B4_group_assignment_planted_control_{a.date}.tsv"); rows = []; t0 = time.time()
    for ci, (cid, X, loss, lowsup, noise, exp_tags, kind) in enumerate(CELLS, 1):
        if not lo <= ci <= hi:
            continue
        res = {"full": {}, "loss": {}}; groups_ret = {"full": {}, "loss": {}}
        for rep in range(a.reps):
            while True:
                drop = frozenset(s for s in st.leaves if s not in PC.FOCAL and rng.random() < 0.25)
                keep = set(st.leaves) - drop
                if X not in st.leaves and sum(1 for k in PC.kids_of(st, X) if set(L.taxa_of(st, k)) & keep) < 2:
                    continue
                par = st.parent.get(X)
                if par is not None and not ((set(L.taxa_of(st, par)) - set(L.taxa_of(st, X))) & keep):
                    continue
                break
            body = PC.build(st, st.root, X, loss, lowsup, noise, rng, [0], "", drop)
            body = body[0] if isinstance(body, tuple) else body
            nwk = body.rsplit(":", 1)[0] + ";"
            gt = L.R.gene_tree_from_newick(nwk)
            lab_tag = {gt.label[i]: tag_of(gt.label[i]) for i in gt.leaf if tag_of(gt.label[i])}
            # expected sets as labels (tags without copy suffix match the single unduplicated copy)
            expected = []
            for s in exp_tags:
                expected.append(sorted(l for l, t in lab_tag.items() if t in s))
            expected = [e for e in expected if e]
            taxa = set(gt.leaf.values())
            for ens, specs in (("full", list(B4.DEFAULT_ROOTS) + ([{"outgroup": [L.OUTGROUP]}] if L.OUTGROUP in taxa else [])),
                               ("loss", ["min_dup_min_loss"] + ([{"outgroup": [L.OUTGROUP]}] if L.OUTGROUP in taxa else []))):
                r, why = run_ensemble(gt, st, specs)
                if r is None:
                    v = "N12 NOT_ASSESSABLE"; ng = ""
                else:
                    core, unres, n = r; v = judge(core, unres, expected); ng = len(core)
                res[ens][v] = res[ens].get(v, 0) + 1; groups_ret[ens][ng] = groups_ret[ens].get(ng, 0) + 1
        for ens, name in (("full", "B4 root set as run (min_dup ties + min_dup_min_loss ties + midpoint + outgroup)"), ("loss", "loss-aware roots only (min_dup_min_loss ties + outgroup) - candidate fix")):
            n = a.reps; right = res[ens].get("RIGHT", 0) / n; wrong = res[ens].get("WRONG_STABLE", 0) / n; unr = res[ens].get("UNRESOLVED", 0) / n
            if kind == "POS-":
                verdict = "DEFECT (wrong-and-stable > 0.05)" if wrong > 0.05 else ("pass (right >= 0.80)" if right >= 0.8 else "no wrong claim; stated as unresolved (right < 0.80)")
            else:
                verdict = "known limitation: " + ("wrong-and-stable (inevitable: the tree is a speciation pattern)" if wrong > 0.05 else "not wrong")
            rows.append(dict(label="synthetic known-answer trees (not real data)", cell=cid, kind=kind, root_set=name, reps=n,
                             expected_groups=len(exp_tags), expected_partition=" | ".join("{" + ",".join(s) + "}" for s in exp_tags),
                             groups_returned_distribution=";".join(f"{k}:{v}" for k, v in sorted(groups_ret[ens].items(), key=lambda t: str(t[0]))),
                             right_partition=round(right, 3), unresolved_by_root_no_wrong_claim=round(unr, 3), wrong_and_stable=round(wrong, 3),
                             n12_not_assessable=round(res[ens].get("N12 NOT_ASSESSABLE", 0) / n, 3), verdict=verdict))
        print(cid[:6], {k: v for k, v in res.items()}, round(time.time() - t0, 1), flush=True)
    head = ("Planted control of the B4 group assignment at N12 (gfcgraph.b4 path: prune, resolve_level, Rooted per root, partition_of, b4._core). "
            f"Synthetic trees as l28_pos_control (taxon drop p 0.25, supports 100/100 unless stated); seed {a.seed}+first cell; {a.date}. "
            "Copy tags: G / M = Gar / Mac copy; 1 / 2 = paralogue. RIGHT = core groups equal the expected partition; WRONG_STABLE = a root-stable group mixes two expected groups or one expected group is split; UNRESOLVED = no wrong group, some copies unresolved_by_root.")
    if a.append and os.path.exists(out):
        old = L.read_tsv(out); rows = old + rows
    L.write_tsv(out, rows, head)
    print(json.dumps(dict(seconds=round(time.time() - t0, 1), out=out)))


def gar_one_patch():
    """add the 'gar_one' loss rule (Gar copy lost from paralogue 2) to the shared builder without editing it"""
    orig = PC.build
    def build(st, node, X, loss, lowsup, noise, rng, ctr, tag="", drop=frozenset(), copy=None):
        if loss == "gar_one" and copy == 2 and node == GAR:
            return None
        if loss == "gar_one" and node in st.leaves:
            return orig(st, node, X, None, lowsup, noise, rng, ctr, tag, drop, copy)
        return orig(st, node, X, loss, lowsup, noise, rng, ctr, tag, drop, copy)
    PC.build = build


if __name__ == "__main__":
    main()
