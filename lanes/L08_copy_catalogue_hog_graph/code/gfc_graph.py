#!/usr/bin/env python
"""gfc_graph: command line of the physical-copy catalogue and typed family / HOG graph (F-C03).

  python gfc_graph.py                       no argument = self-test on the synthetic fixture (build, gates, expected values)
  python gfc_graph.py selftest [--keep DIR] same; --keep writes the fixture export to DIR
  python gfc_graph.py schema                node / edge / view schema
  python gfc_graph.py discover [--out F]    check the paths of config/production_inputs.template.json, write a config; builds nothing
  python gfc_graph.py build [--config F] [--out DIR] [--no-gate]
                                            config: --config, else $GFCGRAPH_CONFIG, else ./gfc_graph_config.json;
                                            out: --out, else "out_dir" of the config, else <config folder>/gfcgraph_out_<name>
  python gfc_graph.py check DIR             reload an export and run the invariant gate
  python gfc_graph.py attach DIR --mapping M.json [--out DIR2]
                                            attach existing results to an export through a mapping file (PROVISIONAL records)
  python gfc_graph.py evidence DIR [--target ID [--other ID] | --view NAME [--level copy|locus|physical_locus|group] | --summary NAME DIM MEASURE]
                                            no option = counts per dimension, resolution and state
  python gfc_graph.py query DIR [--copy ID | --gene HAP:ID | --view NAME [--group G] [--members-only] | --loci NAME | --counts NAME]

Code only: `build` on production inputs is run by the coordinating chat on the approved (frozen) copy universe.
"""
import argparse, json, os, sys, tempfile
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass
import gfcgraph as G
from gfcgraph.model import write_tsv, _cell

FIXTURE = os.path.join(HERE, "fixtures", "synth", "config.json")
EXPECTED = os.path.join(HERE, "fixtures", "synth", "EXPECTED.json")
TEMPLATE = os.path.join(HERE, "config", "production_inputs.template.json")


def fixture_summary(g):
    """the numbers the self-test compares with fixtures/synth/EXPECTED.json"""
    N = g.nodes; vid = g.meta["view_names"]["units"]
    nt, et = {}, {}
    for a in N.values():
        nt[a["type"]] = nt.get(a["type"], 0) + 1
    for k in g.edges:
        et[k[0]] = et.get(k[0], 0) + 1
    return dict(node_counts=dict(sorted(nt.items())), edge_counts=dict(sorted(et.items())),
                copies_by_hap={h: len(G.find_copies(g, hap=h, include_excluded=True)) for h in ("Gar", "Mac")},
                excluded_copies=sorted(c for c in g.nodes_of("copy") if N[c]["excluded"]),
                copy_classes={c: len(G.find_copies(g, copy_class=c, include_excluded=True)) for c in sorted({N[x]["copy_class"] for x in g.nodes_of("copy")})},
                unit_view_counts={"|".join(k): v for k, v in G.count_copies(g, vid).items()},
                unit_view_loci={r["R4_locus"].split("|", 2)[2]: [r["kind"], r["n_members"], r["n_context"], r["R5_state"]] for r in G.loci_table(g, vid)},
                components=sorted([N[c]["component_set"], N[c]["shape"], N[c]["n_loci"], N[c]["evidence_types"]] for c in g.nodes_of("component")),
                ledger_rows={k: len(v) for k, v in sorted(g.ledgers.items())}, digest=g.digest())


def cmd_selftest(a):
    print("gfcgraph self-test on the SYNTHETIC fixture (not genome data)")
    g = G.build_file(FIXTURE); rep = G.check(g)
    for r in rep:
        print(f"  {'ok  ' if r['ok'] else 'FAIL'} {r['name']}: {r['what']}" + ("" if r["ok"] else f"  -> {r['n_violations']} e.g. {r['examples'][:2]}"))
    ok = all(r["ok"] for r in rep)
    try:
        d = G.rebuild_gate(lambda rev: G.build_file(FIXTURE, rev)); print(f"  ok   rebuild gate: same ids and digest with the inputs reversed ({d[:16]})")
    except G.GateError as e:
        ok = False; print("  FAIL rebuild gate:", e)
    got = fixture_summary(g)
    if os.path.exists(EXPECTED):
        with open(EXPECTED, encoding="utf-8") as f:
            exp = json.load(f)
        for k in sorted(exp):
            same = json.loads(json.dumps(got[k])) == exp[k]; ok &= same
            print(f"  {'ok  ' if same else 'FAIL'} expected {k}" + ("" if same else f"\n       expected {exp[k]}\n       got      {got[k]}"))
    else:
        ok = False; print("  FAIL fixtures/synth/EXPECTED.json is missing")
    with tempfile.TemporaryDirectory() as tmp:
        out = a.keep or tmp
        G.export(g, out); g2 = G.Graph.load(out); same = g2.digest() == g.digest(); ok &= same
        print(f"  {'ok  ' if same else 'FAIL'} export -> reload gives the same digest" + (f" (kept in {out})" if a.keep else ""))
    print(f"copies {got['copies_by_hap']} | excluded {got['excluded_copies']} | unit view {got['unit_view_counts']}")
    print("SELF-TEST PASSED" if ok else "SELF-TEST FAILED")
    return 0 if ok else 1


def cmd_schema(a):
    print(G.schema_text())
    print("VIEWS: R1_unit | R1_label | R2:<run> | R3:<scheme>[@<level>]  x  copy filter  x  locus rule (gap_rule | imported | caller)")
    print("SETTINGS (proposals / inherited baselines, none approved):")
    print(json.dumps(G.DEFAULTS, indent=1))
    return 0


def cmd_discover(a):
    with open(TEMPLATE, encoding="utf-8") as f:
        t = json.load(f)
    missing = 0

    def walk(x):
        nonlocal missing
        if isinstance(x, dict):
            if isinstance(x.get("path"), str):
                ok = os.path.exists(x["path"]); missing += not ok; print(f"  {'found  ' if ok else 'MISSING'} {x['path']}")
            for v in x.values():
                walk(v)
        elif isinstance(x, list):
            for v in x:
                walk(v)
    print("production inputs named in", TEMPLATE)
    walk(t)
    bed = t.get("exclusion_bed", ""); ok = os.path.exists(bed); missing += not ok; print(f"  {'found  ' if ok else 'MISSING'} {bed}  (exclusion BED)")
    out = a.out or os.path.join(os.getcwd(), "gfc_graph_config.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(t, f, indent=1)
    print(f"{missing} missing. Config written to {out} (status {t.get('status')}); review it, then: python gfc_graph.py build --config {out}")
    print("Nothing was built.")
    return 0


def _config(a):
    for p in (a.config, os.environ.get("GFCGRAPH_CONFIG"), os.path.join(os.getcwd(), "gfc_graph_config.json")):
        if p and os.path.exists(p):
            return os.path.abspath(p)
    sys.exit("no config: pass --config, set GFCGRAPH_CONFIG, or run `python gfc_graph.py discover` to write ./gfc_graph_config.json")


def cmd_build(a):
    cp = _config(a)
    with open(cp, encoding="utf-8") as f:
        cfg = json.load(f)
    out = a.out or cfg.get("out_dir") or os.path.join(os.path.dirname(cp), "gfcgraph_out_" + (cfg.get("name") or "graph"))
    print(f"config {cp}\nstatus {cfg.get('status', 'PROVISIONAL')} | genome {cfg.get('genome_version', '')} | exclusion BED {cfg.get('exclusion_bed') or 'NONE'}")
    g = G.build_file(cp); man = G.export(g, out, gate=not a.no_gate)
    bad = [r for r in man["invariants"] if not r["ok"]]
    print(f"nodes {man['node_counts']}\nedges {man['edge_counts']}\nledgers {man['ledger_rows']}")
    print(f"invariants: {len(man['invariants']) - len(bad)} ok, {len(bad)} failed | digest {man['digest'][:16]} | written to {out}")
    return 1 if bad else 0


def cmd_check(a):
    g = G.Graph.load(a.dir); rep = G.check(g)
    for r in rep:
        print(f"  {'ok  ' if r['ok'] else 'FAIL'} {r['name']}" + ("" if r["ok"] else f": {r['n_violations']} e.g. {r['examples'][:3]}"))
    return 0 if all(r["ok"] for r in rep) else 1


def _print_rows(rows):
    if not rows:
        print("(no rows)"); return
    cols = list(rows[0]); print("\t".join(cols))
    for r in rows:
        print("\t".join(str(_cell(r[c])) for c in cols))


def cmd_query(a):
    g = G.Graph.load(a.dir); names = g.meta.get("view_names", {})
    if a.copy or a.gene:
        cid = a.copy or g.resolve(*a.gene.split(":", 1))
        if not cid or cid not in g.nodes:
            sys.exit("copy not found")
        print(json.dumps(G.copy_record(g, cid), indent=1, sort_keys=True))
    elif a.view:
        rows = G.view_table(g, names[a.view], roles=("member",) if a.members_only else ("member", "context"))
        _print_rows([r for r in rows if not a.group or r["group"] == a.group])
    elif a.loci:
        _print_rows(G.loci_table(g, names[a.loci]))
    elif a.counts:
        _print_rows([dict(group=k[0], hap=k[1], member_copies=v) for k, v in G.count_copies(g, names[a.counts]).items()])
    else:
        print("views:", ", ".join(f"{k} ({v})" for k, v in sorted(names.items())))
    return 0


def cmd_attach(a):
    g = G.Graph.load(a.dir)
    for lane, f, what, n in G.import_mapping(g, a.mapping):
        print(f"  {lane}\t{f}\t{what}\t{n}")
    man = G.export(g, a.out or a.dir); bad = [r for r in man["invariants"] if not r["ok"]]
    print(f"records {len(g.nodes_of('measure'))}, duplication nodes {len(g.nodes_of('dup_node'))}, ledger rows {len(g.ledgers.get('evidence_reconcile', []))}; "
          f"PROVISIONAL, catalogue {G.catalogue_digest(g)[:16]}; invariants failed {len(bad)}; written to {a.out or a.dir}")
    return 1 if bad else 0


def cmd_evidence(a):
    g = G.Graph.load(a.dir); names = g.meta.get("view_names", {})
    if a.target:
        _print_rows(G.evidence_of(g, a.target, a.other))
    elif a.view:
        _print_rows(G.evidence_view_table(g, names[a.view], a.level))
    elif a.summary:
        _print_rows(G.summarize(g, names[a.summary[0]], a.summary[1], a.summary[2], a.level))
    else:
        _print_rows([dict(dimension=k[0], resolution=k[1], state=k[2], records=v) for k, v in G.evidence_counts(g).items()])
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd")
    s = sub.add_parser("selftest"); s.add_argument("--keep")
    sub.add_parser("schema")
    s = sub.add_parser("discover"); s.add_argument("--out")
    s = sub.add_parser("build"); s.add_argument("--config"); s.add_argument("--out"); s.add_argument("--no-gate", action="store_true")
    s = sub.add_parser("check"); s.add_argument("dir")
    s = sub.add_parser("query"); s.add_argument("dir"); s.add_argument("--copy"); s.add_argument("--gene"); s.add_argument("--view"); s.add_argument("--group")
    s.add_argument("--members-only", action="store_true"); s.add_argument("--loci"); s.add_argument("--counts")
    s = sub.add_parser("attach"); s.add_argument("dir"); s.add_argument("--mapping", required=True); s.add_argument("--out")
    s = sub.add_parser("evidence"); s.add_argument("dir"); s.add_argument("--target"); s.add_argument("--other"); s.add_argument("--view")
    s.add_argument("--level", default="copy"); s.add_argument("--summary", nargs=3)
    a = p.parse_args(argv)
    if a.cmd is None:
        a.cmd = "selftest"; a.keep = None
    return {"selftest": cmd_selftest, "schema": cmd_schema, "discover": cmd_discover, "build": cmd_build, "check": cmd_check, "query": cmd_query,
            "attach": cmd_attach, "evidence": cmd_evidence}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
