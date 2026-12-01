"""F-C05 correspondence controls: C016 (planted relocation / swap), C017 (shuffled partners), S009 (tolerance sweep).

Run with no arguments: regression against the W32 table of record, the three controls at the default parameters on the
fixtures and on the real inputs, then the sweep. Everything is read-only on the inputs; outputs go to ..\\RESULTS.

  python run_fc05_controls.py                      all steps
  python run_fc05_controls.py --steps regression,components,default
  python run_fc05_controls.py --clusters <table>   other cluster calls (e.g. the F-C04 rank-first calls): the ONLY change needed.
                                                   Columns are found by alias; other names -> <table>.colmap.json next to the table.
  --cluster-members <table>  one row per (cluster, member), when the cluster table has no member column (or <table>.members.tsv)
  --kinds cluster   keep only the rows of these kinds when the table has a kind column (comma separated)
  --inputs <json>   other evidence files (default config\\inputs_w32_2026-11-30.json)
  --tag <text>      suffix of the output files (default: date; use it to keep the W32 and the F-C04 runs apart)
  --genomes N --shuffles B --fixture-shuffles b    sizes (defaults 60 / 200 / 10)
  --no-real         fixtures only
"""
import sys, os, time, json, csv, argparse, collections
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fc05_controls import inputs, matcher, controls as C, fixtures as FX
from fc05_controls.matcher import Params

LANE = os.path.dirname(HERE); RES = os.path.join(LANE, "RESULTS")
TOLS = (0, 100_000, 250_000, 500_000, 1_000_000, 2_000_000, 5_000_000)
NEARS = (3, 5, 10, 20)
NEARBYS = (0, 50_000, 250_000, None)          # the default 100 kb is in the tol x near grid
A_CUTS = (0.3, 0.7)
COLS = ["dataset", "control", "cell", "tol", "near", "nearby", "a_cut", "n", "observed", "rate", "ci95_lo", "ci95_hi", "expected", "verdict",
        "B", "unshuffled", "shuffle_mean", "shuffle_sd", "shuffle_min", "shuffle_max", "perm_P", "note"]
T0 = time.time()


def say(*a):
    print(f"[{time.time() - T0:6.1f}s]", *a, flush=True)


def write(path, rows, cols, header):
    with open(path, "w", encoding="utf-8", newline="") as f:
        for h in header:
            f.write("# " + h + "\n")
        w = csv.DictWriter(f, cols, delimiter="\t", extrasaction="ignore", restval=""); w.writeheader(); w.writerows(rows)
    say("written", path, len(rows), "rows")


def regression(clusters, ev, cfg):
    """the callable rule at its defaults against the W32 tables of record, pair by pair"""
    P, s = matcher.match(clusters, ev, keep_all=True)
    ref = {(r["Gar_cluster"], r["Mac_cluster"]): r for r in inputs.read_tsv(cfg["w32_all_pairs_of_record"])}
    rec = {(r["Gar_cluster"], r["Mac_cluster"]): r["class"] for r in inputs.read_tsv(cfg["w32_pairs_of_record"])}
    bad = collections.Counter(); n = 0
    for e in P:
        r = ref.get((e["Gar_cluster"], e["Mac_cluster"]))
        if r is None:
            bad["pair not in the W32 table"] += 1; continue
        n += 1
        for k in ("B_support", "C1_support", "C2_support", "A_support"):
            bad[k] += str(e[k]) != r[k]
        bad["base_class"] += (e["base_class"] or "") != r["base_class"]
    mine = {(e["Gar_cluster"], e["Mac_cluster"]): e["class"] for e in P if e.get("class")}
    bad["class (final table)"] += sum(rec.get(k) != v for k, v in mine.items()) + len(set(rec) - set(mine))
    out = dict(pairs_compared=n, pairs_of_record=len(ref), classed_pairs=len(mine), classed_pairs_of_record=len(rec),
               differences={k: v for k, v in bad.items()}, total_differences=sum(bad.values()), classes=s["classes"])
    return out


def real_summary(clusters, ev, p, base=None):
    """S009 discriminator on the real inputs: classes per pair and the largest-to-largest count"""
    pairs, s = matcher.match(clusters, ev, p)
    cls = {(e["Gar_cluster"], e["Mac_cluster"]): e["class"] for e in pairs}
    cons = matcher.consensus_pairs(pairs)
    big = {(c.group, c.hap): c.cluster_id for c in clusters if c.is_largest}
    sets = collections.defaultdict(set)
    for c in clusters:
        sets[getattr(c, "member_set", "") or "all"].add(c.group)
    cat = sets.get("catalogue 132") or set().union(*sets.values())
    both = [g for g in cat if (g, "Gar") in big and (g, "Mac") in big]
    l2l = sum((big[(g, "Gar")], big[(g, "Mac")]) in cons for g in both)
    gar = {c.cluster_id for c in clusters if c.hap == "Gar"}; mac = {c.cluster_id for c in clusters if c.hap == "Mac"}
    r = dict(dataset="real", control="S009", tol=p.tol, near=p.near, nearby="off" if p.nearby is None else p.nearby, a_cut=p.a_cut,
             n_pairs_classed=len(pairs), n_consensus_pairs=len(cons), Gar_clusters_with_consensus=len({a for a, _ in cons}), Gar_clusters=len(gar),
             Mac_clusters_with_consensus=len({b for _, b in cons}), Mac_clusters=len(mac), largest_to_largest=l2l, largest_to_largest_of=len(both),
             largest_to_largest_scope="catalogue 132 labels" if sets.get("catalogue 132") else "all groups with clusters in both haplotypes")
    for k in matcher.CLASSES:
        r[k] = s["classes"].get(k, 0)
    if base is not None:
        keys = set(cls) | set(base)
        r["pairs_class_differs_from_default"] = sum(cls.get(k) != base.get(k) for k in keys)
        r["pairs_gained_vs_default"] = len(set(cls) - set(base)); r["pairs_lost_vs_default"] = len(set(base) - set(cls))
    return r, cls


def cell(p, genomes, real, B, b_fix, with_components=False):
    rows = C.c016_fixture(genomes, p)
    if with_components:
        rows += C.c016_fixture_components(genomes[:20], p)       # read through the L08 graph: 20 genomes (about 1 s each)
    rows += C.c017_fixture(genomes, p, B=b_fix) + C.c017_fixture_targets_shuffled(genomes, p)
    if real:
        clusters, ev = real
        rows += C.real_plants(clusters, ev, p)[0]
        rows += C.c017_shuffles([C.slot_model(ev, clusters, ev, p)], p, B, 11, "real")
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", default=os.path.join(HERE, "config", "inputs_w32_2026-11-30.json"))
    ap.add_argument("--clusters", default=None); ap.add_argument("--cluster-members", default=None); ap.add_argument("--kinds", default=None)
    ap.add_argument("--steps", default="regression,components,default,sweep")
    ap.add_argument("--tag", default="2026-11-30")
    ap.add_argument("--genomes", type=int, default=60); ap.add_argument("--shuffles", type=int, default=200); ap.add_argument("--fixture-shuffles", type=int, default=10)
    ap.add_argument("--no-real", action="store_true")
    a = ap.parse_args(); steps = a.steps.split(","); os.makedirs(RES, exist_ok=True)
    cfg = json.load(open(a.inputs, encoding="utf-8")); real = None; info = {}
    if not a.no_real:
        clusters, ev, info = inputs.load_real(a.inputs, a.clusters, a.kinds.split(",") if a.kinds else None, a.cluster_members); real = (clusters, ev)
        say("real inputs loaded:", json.dumps({k: v for k, v in info.items() if k != "colmap"}))
    hdr = [f"F-C05 correspondence controls, run {time.strftime('%Y-%m-%d %H:%M')}; code {HERE}",
           f"real inputs: {info.get('label', 'none')}; clusters = {info.get('clusters_path', 'none')}",
           "fixture = synthetic genomes with planted relations (fc05_controls\\fixtures.py); real = in-silico plants / shuffles on the real evidence (reference-side check, not real-data validation)",
           f"verdict per cell alone: POS- passes at rate >= {C.POS_MIN}, NEG- at rate <= {C.NEG_MAX}; 'not judged' = outside what the rule can resolve, reason in note; ci95 = Wilson",
           "rule tested = M126 (W32 step 03) with its constants as parameters; C2 (k-mer) line is taken as recorded on real inputs and is absent on fixtures"]
    timing = {}
    if "regression" in steps and real and not a.clusters:
        t = time.time(); reg = regression(clusters, ev, cfg); timing["regression_s"] = round(time.time() - t, 1)
        json.dump(reg, open(os.path.join(RES, f"regression_vs_W32_{a.tag}.json"), "w"), indent=1); say("regression vs W32 of record:", json.dumps(reg))
    if "components" in steps and real:
        # the real pairs at the default parameters read through the L08 API (typed edges, components); pre-freeze, not production
        from fc05_controls import graphio
        pairs, _ = matcher.match(clusters, ev, Params()); rows = []
        for mode in ("all", "consensus"):
            g, vid, lid, comps, n = graphio.to_graph(clusters, pairs, edges=mode)
            G = graphio.gfcgraph(); shapes = collections.Counter(g.nodes[c]["multiplicity"] for c in comps)
            et = collections.Counter(e["evidence_type"] for e in g.edges_of("locus_match")); ec = collections.Counter(e["evidence_type"] for e in g.edges_of("locus_shared_composition"))
            st = collections.Counter((g.nodes[l]["hap"], G.r5_state(g, l)[0]) for l in lid.values())
            for k, v in sorted(shapes.items()):
                rows.append(dict(edges=mode, what="components by multiplicity", key=k, n=v))
            for k, v in sorted(et.items()) + sorted(ec.items()):
                rows.append(dict(edges=mode, what="edges by evidence type", key=k, n=v))
            for k, v in sorted(st.items()):
                rows.append(dict(edges=mode, what="locus state (no absence record supplied: never 'absent')", key=f"{k[0]} {k[1]}", n=v))
            rows.append(dict(edges=mode, what="rows that found no locus pair", key="unresolved_inputs", n=n["unresolved"]))
        write(os.path.join(RES, f"real_components_default_{a.tag}.tsv"), rows, ["edges", "what", "key", "n"], hdr + ["this file: real pairs at the default parameters passed through gfcgraph (add_locus_matches, build_components); edges = all: every supported positional line; consensus: only pairs where B and C agree. Pre-freeze catalogue: not a production table"])
    genomes = None
    if "default" in steps or "sweep" in steps:
        t = time.time(); genomes = C.make_genomes(a.genomes); timing["fixture_generation_s"] = round(time.time() - t, 1)
        inv = sum(len(g.invalid) for g in genomes); nfam = sum(len(g.truth) for g in genomes)
        say(f"{len(genomes)} fixture genomes, {nfam} planted families, {inv} not usable (called clusters differ from the plant; left out), {sum(len(g.clusters) for g in genomes)} clusters")
        hdr.append(f"fixtures: {len(genomes)} genomes (seeds from 20261130), {nfam} planted families, {inv} left out because the called clusters differ from the plant; spec {FX.FixtureSpec()}")
    if "default" in steps:
        p = Params(); t = time.time(); rows = cell(p, genomes, real, a.shuffles, a.fixture_shuffles, with_components=True); timing["default_cell_s"] = round(time.time() - t, 1)
        if real:
            rs, _ = real_summary(clusters, ev, p); json.dump(rs, open(os.path.join(RES, f"real_default_summary_{a.tag}.json"), "w"), indent=1); say("real, default:", json.dumps(rs))
        write(os.path.join(RES, f"C016_C017_S009_{a.tag}.tsv"), rows, COLS, hdr + ["this file: the controls at the DEFAULT parameters (tol 1 Mb, 10 anchors, margin 100 kb, A cut 0.5); the sweep is in S009_sweep_*.tsv"])
        for r in rows:
            say(f"  {r['dataset']:8s} {r['control']} {r['cell']:62s} {r['observed']}/{r['n']} = {r['rate']} {r['verdict']}")
    if "sweep" in steps:
        grid = [Params(tol=t_, near=n_) for n_ in NEARS for t_ in TOLS] + [Params(nearby=x) for x in NEARBYS] + [Params(a_cut=x) for x in A_CUTS]
        # sample = one whole cell at an anchor count not used before (projections not cached: the slowest kind of cell)
        t = time.time(); cell(Params(tol=TOLS[0], near=NEARS[0] + 1), genomes, real, a.shuffles, a.fixture_shuffles); s1 = time.time() - t
        proj = s1 * len(grid)
        say(f"SWEEP PLAN: {len(grid)} cells (tol x near {len(TOLS)} x {len(NEARS)} + margin {len(NEARBYS)} + A cut {len(A_CUTS)}); sample = one whole cell with uncached projections "
            f"({len(genomes)} genomes, {a.shuffles} shuffles): {s1:.1f} s; projected upper bound {s1:.1f} x {len(grid)} = {proj / 60:.1f} min (cells that reuse an anchor count are faster)")
        timing["sweep_plan"] = dict(cells=len(grid), sample_cell_s=round(s1, 1), projected_upper_min=round(proj / 60, 1))
        if proj > 40 * 60:
            say("projected wall time over 40 min: stopping before the sweep (lower --genomes / --shuffles)"); return
        rows = []; summ = []; base = None
        if real:
            _, base = real_summary(clusters, ev, Params())
        ck = os.path.join(RES, f"S009_sweep_{a.tag}.partial.tsv"); t = time.time()
        for i, p in enumerate(grid):
            tc = time.time(); rows += cell(p, genomes, real, a.shuffles, a.fixture_shuffles)
            if real:
                summ.append(real_summary(clusters, ev, p, base)[0])
            write(ck, rows, COLS, hdr + ["PARTIAL (checkpoint after every cell)"])
            say(f"cell {i + 1}/{len(grid)} tol {p.tol} near {p.near} nearby {p.nearby} a_cut {p.a_cut}: {time.time() - tc:.1f} s")
        timing["sweep_s"] = round(time.time() - t, 1); timing["sweep_s_per_cell"] = round((time.time() - t) / len(grid), 1)
        write(os.path.join(RES, f"S009_sweep_{a.tag}.tsv"), rows, COLS, hdr + ["this file: every control cell at every parameter value of the sweep (one row per cell and parameter set)"])
        os.remove(ck)
        if summ:
            write(os.path.join(RES, f"S009_real_class_counts_{a.tag}.tsv"), summ, list(summ[0].keys()) + [k for k in ("pairs_class_differs_from_default", "pairs_gained_vs_default", "pairs_lost_vs_default") if k not in summ[0]],
                  hdr + ["this file: real inputs, classes per pair and largest-to-largest count per parameter set (S009 discriminator: class per pair; 120/132)"])
    timing["total_s"] = round(time.time() - T0, 1)
    json.dump(timing, open(os.path.join(RES, f"timing_{a.tag}_{'_'.join(steps)}.json"), "w"), indent=1); say("timing", json.dumps(timing))


if __name__ == "__main__":
    main()
