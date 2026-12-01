"""POS- control of the bracket step: planted known-answer gene trees on the 17-taxon species tree (collapsed, as used).

A duplication is planted on a known species-tree branch (the branch ending at node X), the tree is written unrooted-agnostic
(Newick, all supports 100/100 unless the cell says otherwise), taxa are sub-sampled at random, and the SAME code as the real run
(l28_lib.reconcile_ensemble -> node_events -> classify_node: L08 root ensemble, species-overlap call, support rule) is applied.
Recovered = the planted duplication clade is found with the expected state, the expected mapped node (the pruned-tree node that
holds the branch) and the expected age class. Each POS- cell is judged alone against >= 0.80.

    python -B l28_pos_control.py [--reps 200] [--seed 20261130] [--date 2026-11-30]
"""
import os, sys, random, argparse, time, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import l28_lib as L

RES = os.path.join(os.path.dirname(HERE), "RESULTS")
FOCAL = ("Clarias_gariepinus", "Clarias_macrocephalus")
CELLS = [
    # id, planted node X, loss rule, low support on planted node, noise, expected state, expected age class, kind
    ("POS-1 before the split (branch to N12)", "N12", None, False, False, "BRACKETED", "before the Gar-Mac split", "POS-"),
    ("POS-2 after the split, Gar lineage (branch to N13)", "N13", None, False, False, "BRACKETED", "after the split, Gar lineage", "POS-"),
    ("POS-3 after the split, Gar tip", "Clarias_gariepinus", None, False, False, "ONE_SIDED_TIP", "after the split, Gar lineage", "POS-"),
    ("POS-4 after the split, Mac tip", "Clarias_macrocephalus", None, False, False, "ONE_SIDED_TIP", "after the split, Mac lineage", "POS-"),
    ("POS-5 above the root of the sampled species (branch to N0)", "N0", None, False, False, "ONE_SIDED_ROOT", "before the Gar-Mac split", "POS-"),
    ("POS-6 before the split, Mac copy lost from one paralogue", "N12", "mac_one", False, False, "BRACKETED", "before the Gar-Mac split", "POS-"),
    ("POS-7 before the split, 20% of other branches under the support rule", "N12", None, False, True, "BRACKETED", "before the Gar-Mac split", "POS-"),
    ("POS-8 after the split (N13), the planted node itself under the support rule", "N13", None, True, False, "UNRESOLVED_SUPPORT", "after the split, Gar lineage", "POS-"),
    ("LIMIT-1 before the split, reciprocal loss (paralogue 1 kept only on the Mac side, paralogue 2 only on the Gar side)", "N12", "reciprocal", False, False, "BRACKETED", "before the Gar-Mac split", "known limitation (expected not recovered)"),
]


def kids_of(st, n):
    return sorted(k for k, p in st.parent.items() if p == n)


def build(st, node, X, loss, lowsup, noise, rng, ctr, tag="", drop=frozenset(), copy=None):
    """Newick text of the gene tree below species node `node`; the duplication at X makes two copies of X's subtree"""
    if node == X and copy is None:
        a = build(st, node, X, loss, lowsup, noise, rng, ctr, tag, drop, 1)
        b = build(st, node, X, loss, lowsup, noise, rng, ctr, tag, drop, 2)
        if a is None or b is None:
            return a or b
        sup = "50/60" if lowsup else "100/100"
        return f"({a},{b}){sup}:{rng.uniform(0.05, 0.3):.4f}", True
    if node in st.leaves:
        if node in drop:
            return None
        if loss == "mac_one" and copy == 2 and node == "Clarias_macrocephalus":
            return None
        if loss == "reciprocal" and copy == 1 and node in GAR_SIDE:
            return None
        if loss == "reciprocal" and copy == 2 and node in MAC_SIDE:
            return None
        ctr[0] += 1
        return f"{node}|g{ctr[0]}|SIM{tag}{'' if copy is None else 'c' + str(copy)}:{rng.uniform(0.02, 0.3):.4f}"
    parts = []
    for k in kids_of(st, node):
        r = build(st, k, X, loss, lowsup, noise, rng, ctr, tag, drop, copy)
        if isinstance(r, tuple):
            r = r[0]
        if r is not None:
            parts.append(r)
    if not parts:
        return None
    if len(parts) == 1:
        return parts[0]
    rng.shuffle(parts)
    while len(parts) > 2:                         # random binary resolution of a polytomy (N0 of the collapsed tree)
        i, j = sorted(rng.sample(range(len(parts)), 2))
        b = parts.pop(j); a = parts.pop(i)
        sup = "50/60" if (noise and rng.random() < 0.2) else "100/100"
        parts.append(f"({a},{b}){sup}:{rng.uniform(0.01, 0.2):.4f}")
    sup = "50/60" if (noise and rng.random() < 0.2) else "100/100"
    return f"({parts[0]},{parts[1]}){sup}:{rng.uniform(0.01, 0.2):.4f}"


def leaves_of_text(t):
    import re
    return frozenset(m for m in re.findall(r"([A-Za-z_]+\|g\d+\|SIM[^:,()]*)", t))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--reps", type=int, default=200); ap.add_argument("--seed", type=int, default=20261130); ap.add_argument("--date", default="2026-11-30")
    a = ap.parse_args(); rng = random.Random(a.seed); st = L.species_tree()
    global GAR_SIDE, MAC_SIDE
    GAR_SIDE, MAC_SIDE = L.side_sets(st)
    rows = []; cells = []; t0 = time.time()
    for cid, X, loss, lowsup, noise, exp_state, exp_age, kind in CELLS:
        ok = {"": 0, "_LA": 0}; n = 0; reasons = {"": {}, "_LA": {}}
        for rep in range(a.reps):
            # random taxon sub-sampling: each non-focal species dropped with probability 0.25, but the planted branch keeps
            # at least one species on two sides where it has two sides (otherwise the branch is not identifiable by design)
            while True:
                drop = frozenset(s for s in st.leaves if s not in FOCAL and rng.random() < 0.25)
                keep = set(st.leaves) - drop
                if X not in st.leaves:
                    sides = [set(L.taxa_of(st, k)) & keep for k in kids_of(st, X)]
                    if sum(1 for s in sides if s) < 2:
                        continue
                par = st.parent.get(X)
                if par is not None:                 # the sister lineage of X must be sampled, so the older bound exists
                    sis = (set(L.taxa_of(st, par)) - set(L.taxa_of(st, X))) & keep
                    if not sis:
                        continue
                break
            ctr = [0]
            body = build(st, st.root, X, loss, lowsup, noise, rng, ctr, "", drop)
            if isinstance(body, tuple):
                body = body[0]
            nwk = body.rsplit(":", 1)[0] + ";"
            # the planted clade: rebuild the two copies' leaf sets from the labels (copy tags c1 / c2)
            planted = frozenset(x for x in leaves_of_text(nwk) if x.endswith(("c1", "c2")))
            ens = L.reconcile_ensemble(nwk, st)
            evs = L.node_events(ens); split_ok = ens["split_state"]["state"] != L.R.NOT_ASSESSABLE
            rec = next((e for e in evs if e["leaves"] == planted), None)
            # expected mapped node: lowest node of the pruned species tree holding the species of the planted clade
            spp = {x.split("|")[0] for x in planted}; m = 0
            for s in spp:
                m |= ens["st"].bit[s]
            exp_M = ens["st"].lca(m)
            n += 1
            lak = L.loss_aware_keys([k for k, _ in ens["readings"]])
            for sfx, keys in (("", None), ("_LA", lak)):
                if rec is None:
                    got = dict(state="planted clade not called duplication-type in any reading", M="", age_class="")
                else:
                    got = L.classify_node(rec, ens["st"], st, GAR_SIDE, MAC_SIDE, split_ok, keys)
                hit = got["state"] == exp_state and got["M"] == exp_M and got["age_class"] == exp_age
                ok[sfx] += hit
                if not hit:
                    k = f"{got['state']} | M={got['M']} (expected {exp_M}) | {got['age_class']}"
                    reasons[sfx][k] = reasons[sfx].get(k, 0) + 1
                rows.append(dict(cell=cid, root_ensemble=L.LOSS_AWARE if sfx else L.STRICT, rep=rep, planted_node=X, species_dropped=";".join(sorted(drop)), expected_state=exp_state, expected_M=exp_M, expected_age_class=exp_age,
                                 got_state=got["state"], got_M=got["M"], got_age_class=got["age_class"], recovered=hit, readings=len(ens["readings"]) if keys is None else len(keys)))
        for sfx in ("", "_LA"):
            frac = ok[sfx] / n
            cells.append(dict(label="synthetic known-answer trees (not real data)", cell=cid, root_ensemble=L.LOSS_AWARE if sfx else L.STRICT, kind=kind, planted_node=X, reps=n, recovered=ok[sfx], recovered_fraction=round(frac, 3),
                              criterion=">= 0.80 (each POS- cell alone)" if kind == "POS-" else "none: documents a blind spot of the method",
                              state=("pass" if frac >= 0.8 else "fail") if kind == "POS-" else ("as expected: not recovered" if frac < 0.2 else "recovered more often than expected"),
                              main_reasons_not_recovered="; ".join(f"{k} x{v}" for k, v in sorted(reasons[sfx].items(), key=lambda t: -t[1])[:3])))
        print(cid, ok, n, round(time.time() - t0, 1), flush=True)
    head = (f"POS- control of the bracket step (synthetic, {a.date}); same code path as the real run (L08 gfcgraph.reconcile via l28_lib). Seed {a.seed}; reps per cell {a.reps}; "
            "taxa: each non-focal species dropped with probability 0.25 (redrawn when the planted branch would not be identifiable); branch lengths uniform; supports 100/100 unless the cell says 50/60.")
    L.write_tsv(os.path.join(RES, f"L28_control_POS_cells_{a.date}.tsv"), cells, head)
    L.write_tsv(os.path.join(RES, f"L28_control_POS_replicates_{a.date}.tsv"), rows, head)
    print(json.dumps(dict(seconds=round(time.time() - t0, 1))))


if __name__ == "__main__":
    main()
