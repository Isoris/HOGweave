"""Planted known-answer cells of the B4 group assignment at the Gar-Mac ancestor (N12), run through the STORED-SCHEME path
(gfcgraph.b4.process_tree on a graph: catalogue copies -> imported tree -> root ensemble -> groups, kind, flags, per-copy state).

    python -B validation/b4_planted_cells.py                    # 200 replicates per cell, table to RESULTS\\planted_cells_B4_2026-12-01\\
    python -B validation/b4_planted_cells.py --reps 20          # the replicates the unit suite uses (tests/test_b4_residual_rootset.py)

The 11 cells, the tree builder and the replicate stream are those of the L28 control that found the defect
(L28_duplication_age_bracketed\\code\\l28_pos_control.py::build and l28_b4_planted.py, seed 20261130, run there as cells 1-6 and
7-11 with seed + first cell). The builder is REWRITTEN here line for line (L28 is another lane and is not imported), so the
same seed gives the same trees: the full-root-set columns of this run reproduce the L28 table
(L28_B4_group_assignment_planted_control_2026-11-30.tsv), which is checked by `--check-l28` (default on when that table exists).
Synthetic trees are not real data. Species tree: the 17-taxon collapsed ASTRAL tree of the fixtures.

Verdict per replicate (stored scheme = loss-aware roots; the same judgement is repeated on the full root set):
 N12_NOT_ASSESSABLE  the Gar-Mac level is not a node of the pruned species tree;
 WRONG_STABLE        a returned group that is NOT residual holds copies of two expected groups, or the copies of one expected
                     group sit in two returned groups: a wrong statement presented as a group of one ancestral gene;
 RESIDUAL            no wrong-and-stable group, and at least one returned group has kind 'residual' (reported as "may hold > 1
                     ancestral gene", never stable);
 RIGHT               the returned groups equal the expected partition, every copy assigned, no group residual;
 UNRESOLVED          no wrong group, no residual group, some copies unresolved_by_root.
Acceptance per POS- cell, each judged alone: wrong-and-stable <= 0.05 AND (right >= 0.80 OR the cell is reported as unresolved /
residual). B4-9 (planted duplication under the support rule) must come back RESIDUAL, not stable. LIMIT-1 (reciprocal loss) is a
documented limitation of tree methods: the gene tree is a speciation pattern, one group is returned and it is not flagged.
"""
import argparse, json, os, random, sys, tempfile, time, shutil
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE)
import gfcgraph as G
from gfcgraph import b4 as P4
from gfcgraph.evidence import EvidenceRecord as ER
from gfcgraph.model import read_tsv, write_tsv

LANE = os.path.dirname(CODE)
SPTREE = os.path.join(CODE, "fixtures", "family_trim", "trees", "species_tree_17sp_ASTRAL_collapsed.nwk")
if not os.path.exists(SPTREE):          # 2026-12-08: the same file (md5 d5de01c94b10284ac506140b34d252fa) is in the tracked NLR fixture folder; the TRIM real-data folder is left out of the HOGweave repository
    SPTREE = os.path.join(CODE, "fixtures", "family_nlr", "trees", "species_tree_17sp_ASTRAL_collapsed.nwk")
L28_TABLE = os.path.join(os.path.dirname(LANE), "L28_duplication_age_bracketed", "RESULTS", "L28_B4_group_assignment_planted_control_2026-11-30.tsv")
GAR, MAC = "Clarias_gariepinus", "Clarias_macrocephalus"; FOCAL = (GAR, MAC); OUTGROUP = "Trichomycterus_rosablanca"; SPLIT = "N12"
SEED = 20261130; BLOCKS = ((1, 6), (7, 11))          # the two invocations of the L28 run: rng = Random(seed + first cell of the block)
# id, planted node X, loss rule, low support on the planted node, low support elsewhere (20 %), expected partition (copy tags), kind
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
CELL_IDS = [c[0].split(" ")[0] for c in CELLS]


def species_tree():
    with open(SPTREE, encoding="utf-8") as f:
        return G.SpeciesTree(f.read())


def taxa_of(st, node):
    return sorted(s for s in st.leaves if st.bit[s] & st.mask[node])


def kids_of(st, n):
    return sorted(k for k, p in st.parent.items() if p == n)


def side_sets(st):
    sides = {k: set(taxa_of(st, k)) for k in kids_of(st, SPLIT)}
    return next(v for v in sides.values() if GAR in v), next(v for v in sides.values() if MAC in v)


def build(st, node, X, loss, lowsup, noise, rng, ctr, drop, sides, copy=None):
    """Newick text of the gene tree below species node `node`; the duplication at X makes two copies of X's subtree
    (l28_pos_control.build with the 'gar_one' rule of l28_b4_planted.gar_one_patch; same order of the random draws)"""
    if loss == "gar_one":
        if copy == 2 and node == GAR:
            return None
        if node in st.leaves:
            loss = None
    if node == X and copy is None:
        a = build(st, node, X, loss, lowsup, noise, rng, ctr, drop, sides, 1)
        b = build(st, node, X, loss, lowsup, noise, rng, ctr, drop, sides, 2)
        if a is None or b is None:
            return a or b
        sup = "50/60" if lowsup else "100/100"
        return f"({a},{b}){sup}:{rng.uniform(0.05, 0.3):.4f}", True
    if node in st.leaves:
        if node in drop:
            return None
        if loss == "mac_one" and copy == 2 and node == MAC:
            return None
        if loss == "reciprocal" and copy == 1 and node in sides[0]:
            return None
        if loss == "reciprocal" and copy == 2 and node in sides[1]:
            return None
        ctr[0] += 1
        return f"{node}|g{ctr[0]}|SIM{'' if copy is None else 'c' + str(copy)}:{rng.uniform(0.02, 0.3):.4f}"
    parts = []
    for k in kids_of(st, node):
        r = build(st, k, X, loss, lowsup, noise, rng, ctr, drop, sides, copy)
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


def tag_of(label):
    sp, _, rest = label.split("|", 2); h = "G" if sp == GAR else "M" if sp == MAC else None
    if h is None:
        return None
    return h + (rest[-1] if rest.endswith(("c1", "c2")) else "")


def planted_trees(reps=200, seed=SEED, cells=None, total_reps=200):
    """-> list of dict(cell (index 1-11), cell_id, rep, newick, expected (list of sorted lists of leaf labels), kind). The stream
    is the L28 stream: per block of cells one generator, `total_reps` trees drawn per cell; `reps` <= total_reps of them are
    returned (the first ones), so a short run analyses the first replicates of the 200-replicate run."""
    st = species_tree(); sides = side_sets(st); out = []
    for lo, hi in BLOCKS:
        rng = random.Random(seed + lo)
        for ci in range(lo, hi + 1):
            cid, X, loss, lowsup, noise, exp_tags, kind = CELLS[ci - 1]
            for rep in range(total_reps):
                while True:
                    drop = frozenset(s for s in st.leaves if s not in FOCAL and rng.random() < 0.25); keep = set(st.leaves) - drop
                    if X not in st.leaves and sum(1 for k in kids_of(st, X) if set(taxa_of(st, k)) & keep) < 2:
                        continue
                    par = st.parent.get(X)
                    if par is not None and not ((set(taxa_of(st, par)) - set(taxa_of(st, X))) & keep):
                        continue
                    break
                body = build(st, st.root, X, loss, lowsup, noise, rng, [0], drop, sides)
                body = body[0] if isinstance(body, tuple) else body
                if rep >= reps or (cells and ci not in cells):
                    continue
                nwk = body.rsplit(":", 1)[0] + ";"
                labs = [x.split(":")[0].lstrip("(") for x in nwk.replace(")", ",").split(",") if "|" in x]
                tags = {l: tag_of(l) for l in labs if tag_of(l)}
                expected = [e for e in (sorted(l for l, t in tags.items() if t in s) for s in exp_tags) if e]
                out.append(dict(cell=ci, cell_id=cid, rep=rep, newick=nwk, expected=expected, kind=kind, expected_tags=exp_tags))
    return out


def planted_graph(newick, workdir, tree_id="P"):
    """a graph whose catalogue holds one copy per Gar / Mac leaf of the planted tree, with the tree imported (the path of the
    command: copies -> import_tree with a leaf bridge). -> (graph, {leaf label: copy id})"""
    labs = [x.split(":")[0].lstrip("(") for x in newick.replace(")", ",").split(",") if "|" in x]
    hap = {GAR: "Gar", MAC: "Mac"}; recs = []; bridge = ["leaf_id\tgene"]; n = 0
    for l in labs:
        sp, gid, _ = l.split("|", 2)
        if sp in hap:
            n += 1; gene = f"SIM{hap[sp]}{gid}"; s = 10000 * n
            recs.append(ER("lifton", f"rna-{gene}", hap[sp], f"C_{hap[sp].lower()}_SIM", s, s + 2000, "+", "gene_model", parent=gene, blocks=[(s, s + 2000)]))
            bridge.append(f"{gid}\t{gene}")
    g = G.Graph(G.make_settings({}), dict(name="planted", status="PROVISIONAL", genome_version="synthetic", schema=G.SCHEMA_VERSION)); G.build_copies(g, recs, [])
    with open(os.path.join(workdir, f"{tree_id}.nwk"), "w", encoding="utf-8") as f:
        f.write(newick)
    with open(os.path.join(workdir, "bridge.tsv"), "w", encoding="utf-8") as f:
        f.write("\n".join(bridge) + "\n")
    G.import_tree(g, dict(tree_id=tree_id, file=f"{tree_id}.nwk", source_lane="planted cell (synthetic)", support_labels=["SH-aLRT", "UFBoot"], leaf={"sep": "|", "species": 0, "id": 1, "og": 2},
                          hap_of_species=hap, bridge={"file": "bridge.tsv", "from": "leaf_id", "to": "gene"}, rooting_as_given="synthetic planted tree"), workdir)
    N = g.nodes; leaf_copy = {N[e["src"]]["label_as_given"]: e["dst"] for e in g.edges_of("leaf_is_copy") if N[e["src"]]["tree_id"] == tree_id}
    return g, leaf_copy


def judge(groups, unresolved, kinds, expected):
    """groups: list of member sets; kinds: {frozenset: 'hog' | 'singleton' | 'residual'}; expected: list of member lists"""
    exp_of = {m: gi for gi, s in enumerate(expected) for m in s}; wrong = False; seen = {}
    for gi, g in enumerate(groups):
        if kinds.get(frozenset(g)) != "residual" and len({exp_of.get(m) for m in g}) > 1:
            wrong = True
        for m in g:
            e = exp_of.get(m)
            if e in seen and seen[e] != gi:
                wrong = True
            seen[e] = gi
    if wrong:
        return "WRONG_STABLE"
    if any(kinds.get(frozenset(g)) == "residual" for g in groups):
        return "RESIDUAL"
    if not unresolved and sorted(sorted(g) for g in groups) == sorted(sorted(s) for s in expected):
        return "RIGHT"
    return "UNRESOLVED"


def run_tree(t, workdir, st_txt, residual_scope=P4.RESIDUAL_SCOPE, root_rule=None):
    """one planted tree through b4.process_tree -> dict(core verdict, full verdict (no kind: the earlier stored scheme), copy states ...)"""
    g, leaf_copy = planted_graph(t["newick"], workdir); taxa = {x.split("|")[0] for x in leaf_copy} | {l.split("|")[0] for l in t["newick"].replace("(", ",").replace(")", ",").split(",") if "|" in l}
    exp = [[leaf_copy[l] for l in s] for s in t["expected"]]
    r = P4.process_tree(g, "P", st_txt, [SPLIT], outgroup=[OUTGROUP] if OUTGROUP in taxa else None, residual_scope=residual_scope, **P4.root_rule(root_rule or P4.ROOT_RULE_DEFAULT))
    if not r["scheme"]:
        return dict(core="N12_NOT_ASSESSABLE", full="N12_NOT_ASSESSABLE", full_flagged="N12_NOT_ASSESSABLE", n_groups="", n_groups_full="", states={}, result=r, graph=g)
    L = r["levels"][SPLIT]; kinds = {S: k["kind"] for S, k in L["kinds"].items()}; F = L["full_root_set"]
    st = {}
    for c in r["copies"]:
        st[c["assignment_state"]] = st.get(c["assignment_state"], 0) + 1
    # the full root set as the EARLIER code stored it (every group kind hog / singleton, no flag) -> the L28 'B4 root set as run' judgement
    return dict(core=judge(L["groups"], L["unresolved"], kinds, exp), full=judge(F["groups"], F["unresolved"], {}, exp),
                core_no_flag=judge(L["groups"], L["unresolved"], {}, exp), n_groups=len(L["groups"]), n_groups_full=len(F["groups"]), states=st, result=r, graph=g,
                residual_groups=sum(1 for k in kinds.values() if k == "residual"), stable_text=sorted({c["group_stability"] for c in r["copies"] if c["group"]}))


def run_cells(reps=200, cells=None, residual_scope=P4.RESIDUAL_SCOPE, keep=False, root_rule=None):
    """-> (rows per cell x root set, replicate records). Each POS- cell is judged alone.
    root_rule (0.7.6): name of the root rule of the stored scheme (gfcgraph.b4.ROOT_RULES); None = the default rule at the time of the call."""
    root_rule = root_rule or P4.ROOT_RULE_DEFAULT; loss_aware = root_rule == "H19_loss_aware_2026-12-01"
    with open(SPTREE, encoding="utf-8") as f:
        st_txt = f.read()
    trees = planted_trees(reps, cells=cells); work = tempfile.mkdtemp(prefix="b4planted_"); per = {}; recs = []
    try:
        for t in trees:
            x = run_tree(t, work, st_txt, residual_scope, root_rule); d = per.setdefault(t["cell"], dict(core={}, full={}, core_no_flag={}, ng={}, ngf={}, n=0, states={}))
            d["n"] += 1
            for k in ("core", "full", "core_no_flag"):
                v = x.get(k, x["core"]); d[k][v] = d[k].get(v, 0) + 1
            d["ng"][x["n_groups"]] = d["ng"].get(x["n_groups"], 0) + 1; d["ngf"][x["n_groups_full"]] = d["ngf"].get(x["n_groups_full"], 0) + 1
            for s, n in x["states"].items():
                d["states"][s] = d["states"].get(s, 0) + n
            recs.append(dict(cell=CELL_IDS[t["cell"] - 1], rep=t["rep"], core=x["core"], full=x["full"], core_without_the_residual_flag=x.get("core_no_flag", x["core"]), groups_core=x["n_groups"], groups_full=x["n_groups_full"],
                             **({"result": x["result"], "graph": x["graph"], "tree": t} if keep else {})))
    finally:
        shutil.rmtree(work, ignore_errors=True)
    rows = []
    for ci in sorted(per):
        d = per[ci]; n = d["n"]; cid, X, loss, lowsup, noise, exp_tags, kind = CELLS[ci - 1]
        for key, name in (("core", "STORED SCHEME: " + P4.ROOT_RULES[root_rule]["label"] + "; residual kind carried"), ("full", "SENSITIVITY: " + P4.ROOT_SET_FULL + " (as stored before 2026-12-01: no residual kind)"),
                          ("core_no_flag", "loss-aware roots WITHOUT the residual kind (the candidate fix of L28 alone; shown to reproduce the L28 table)" if loss_aware else
                           "stored scheme (" + P4.ROOT_RULES[root_rule]["label"] + ") WITHOUT the residual kind")):
            f = lambda v: round(d[key].get(v, 0) / n, 3); right, wrong, resid, unr = f("RIGHT"), f("WRONG_STABLE"), f("RESIDUAL"), f("UNRESOLVED")
            if kind == "POS-":
                verdict = ("DEFECT (wrong-and-stable > 0.05)" if wrong > 0.05 else "pass (right >= 0.80)" if right >= 0.8 else
                           "pass (returned as residual, not stable; no wrong claim)" if resid + right >= 0.8 and resid > 0 else "no wrong claim; stated as unresolved (right < 0.80)")
            else:
                verdict = "known limitation: " + ("wrong-and-stable (the gene tree is a speciation pattern: no tree method can see the reciprocal loss)" if wrong > 0.05 else "not wrong (unresolved)")
            rows.append(dict(label="synthetic known-answer trees (not real data)", cell=cid, kind=kind, root_set=name, reps=n, called=d[key].get("RIGHT", 0), tested=n, expected_groups=len(exp_tags),
                             expected_partition=" | ".join("{" + ",".join(s) + "}" for s in exp_tags),
                             groups_returned_distribution=";".join(f"{k}:{v}" for k, v in sorted((d["ng"] if key != "full" else d["ngf"]).items(), key=lambda t: str(t[0]))),
                             right_partition=right, returned_as_residual_not_stable=resid, unresolved_by_root_no_wrong_claim=unr, wrong_and_stable=wrong, n12_not_assessable=f("N12_NOT_ASSESSABLE"), verdict=verdict,
                             copy_assignment_states="; ".join(f"{k} {v}" for k, v in sorted(d["states"].items())) if key == "core" else ""))
    return rows, recs


def check_against_l28(rows):
    """the full-root-set rows and the loss-aware rows without the flag against the L28 table (same trees, same seed) -> list of differences"""
    if not os.path.exists(L28_TABLE):
        return ["L28 table not found: " + L28_TABLE]
    old = {(r["cell"], "full" if r["root_set"].startswith("B4 root set") else "loss"): r for r in read_tsv(L28_TABLE)}; diff = []
    for r in rows:
        key = "full" if r["root_set"].startswith("SENSITIVITY") else "loss" if r["root_set"].startswith("loss-aware roots WITHOUT") else None
        if key is None or int(r["reps"]) != 200:
            continue
        o = old.get((r["cell"], key))
        if o is None:
            diff.append(f"{r['cell'][:8]} {key}: no row in the L28 table"); continue
        for a, b in (("right_partition", "right_partition"), ("wrong_and_stable", "wrong_and_stable"), ("unresolved_by_root_no_wrong_claim", "unresolved_by_root_no_wrong_claim"), ("groups_returned_distribution", "groups_returned_distribution")):
            x, y = str(r[a]), str(o[b])
            if (x != y) and not (a != "groups_returned_distribution" and abs(float(x) - float(y)) < 1e-9):
                diff.append(f"{r['cell'][:8]} {key} {a}: here {x}, L28 {y}")
    return diff


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--reps", type=int, default=200); ap.add_argument("--date", default="2026-12-01"); ap.add_argument("--residual-scope", default=P4.RESIDUAL_SCOPE, choices=P4.RESIDUAL_SCOPES)
    ap.add_argument("--out", default=os.path.join(LANE, "RESULTS", "planted_cells_B4_2026-12-01"))
    a = ap.parse_args(); t0 = time.time(); rows, recs = run_cells(a.reps, residual_scope=a.residual_scope); os.makedirs(a.out, exist_ok=True)
    tag = f"reps{a.reps}_{a.residual_scope}"
    head = (f"Planted control of the B4 group assignment at N12 through gfcgraph.b4.process_tree (stored scheme + sensitivity), {a.date}. Synthetic trees, builder and seed of the L28 control "
            f"(seed {SEED} + first cell of each block 1-6 / 7-11; 200 trees drawn per cell, the first {a.reps} analysed; taxon drop p 0.25; supports 100/100 unless stated). residual_scope = {a.residual_scope}. "
            "called / tested = replicates with the right partition / replicates run; each POS- cell judged alone. RIGHT = groups equal the expected partition, none residual; RESIDUAL = a group returned with kind residual "
            "(never stable), no wrong-and-stable group; WRONG_STABLE = a non-residual group mixes two expected groups, or one expected group is split; UNRESOLVED = no wrong group, some copies unresolved_by_root.")
    p = os.path.join(a.out, f"B4_planted_cells_{tag}_{a.date}.tsv"); write_tsv(p, rows, list(rows[0]), head)
    write_tsv(os.path.join(a.out, f"B4_planted_replicates_{tag}_{a.date}.tsv"), recs, list(recs[0]), head)
    diff = check_against_l28(rows) if a.reps == 200 else ["not checked: the L28 table has 200 replicates per cell"]
    for r in rows:
        if r["root_set"].startswith("STORED"):
            print(f"{r['cell'][:8]:8s} {r['kind']:17s} right {r['called']}/{r['tested']} = {r['right_partition']:<5} residual {r['returned_as_residual_not_stable']:<5} unresolved {r['unresolved_by_root_no_wrong_claim']:<5} wrong-and-stable {r['wrong_and_stable']:<5} | {r['verdict']}")
    print(json.dumps(dict(seconds=round(time.time() - t0, 1), out=p, differences_from_the_L28_table=diff)))


if __name__ == "__main__":
    main()
