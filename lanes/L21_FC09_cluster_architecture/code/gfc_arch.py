"""gfc_arch.py: command line of gfcarch (order F-C09: unsupervised gene-cluster internal architecture, spec 11 v1.0).

Run with NO argument: self-test on the synthetic fixture (reads no project data; about 1-2 minutes).

    python gfc_arch.py                                   self-test on the fixture
    python gfc_arch.py run      [--config C.json] [--out DIR] [--no-nulls]     the eleven output tables + QC tables
    python gfc_arch.py controls [--config C.json] [--out DIR] [--reps N]       architecture_control_results.tsv (POS- / NEG- / damage)
    python gfc_arch.py figures  [--out DIR]                                    figures + gallery from a finished run
    python gfc_arch.py map-pairs --config C.json --source-config S.json --to T.tsv   carry homologous pairs of S to the clusters of C
    python gfc_arch.py compare  --a DIR --b DIR [--to T.tsv]                   partitions of two runs on their shared loci
    python gfc_arch.py settings                                                print the settings block

Arguments resolve themselves: command line > gfc_arch_paths.json beside this script ({"config":, "out":}) > the fixture.
A run on the fixture is marked as such in its tables and is never a result.
The cluster calls are an input named in the config block `cluster_table` (path, version label, rule label, column map):
another set of calls needs another config file, not another code."""
import argparse
import json
import os
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from gfcarch import config as CFG       # noqa: E402


def resolve(a):
    pf = {}
    p = os.path.join(HERE, "gfc_arch_paths.json")
    if os.path.isfile(p):
        with open(p, encoding="utf-8") as fh:
            pf = json.load(fh)
    conf = a.config or pf.get("config")
    out = a.out or pf.get("out")
    if conf:
        cfg = CFG.load(conf)
        kind = "user"
        print(f"  config = {conf}   [{'command line' if a.config else 'paths file'}]")
    else:
        from gfcarch import fixture
        d = tempfile.mkdtemp(prefix="gfcarch_fixture_")
        ov, _, _ = fixture.write(d)
        cfg = CFG.make(ov)
        kind = "fixture"
        print(f"  config = synthetic FIXTURE written to {d}   [no --config given: test outputs, not a result]")
    if not out:
        out = tempfile.mkdtemp(prefix="gfcarch_out_")
        print(f"  out    = {out}   [temporary folder: no --out given]")
    else:
        print(f"  out    = {out}")
    return cfg, conf, out, kind


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not argv:
        from gfcarch import selftest
        return selftest.main()
    ap = argparse.ArgumentParser(prog="gfc_arch.py", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["selftest", "run", "controls", "figures", "map-pairs", "compare", "settings"])
    ap.add_argument("--config")
    ap.add_argument("--out")
    ap.add_argument("--no-nulls", action="store_true", help="run: skip every permutation (descriptors only; module features undefined)")
    ap.add_argument("--reps", type=int)
    ap.add_argument("--source-config")
    ap.add_argument("--to")
    ap.add_argument("--a")
    ap.add_argument("--b")
    ap.add_argument("--gallery-max", type=int, default=0, help="figures: at most this many gallery pages (0 = all clusters; -1 = no gallery)")
    ap.add_argument("--examples", nargs="*", default=[], help="figures: family-name keywords whose largest cluster per haplotype is always drawn (e.g. trim16)")
    a = ap.parse_args(argv)
    t0 = time.time()
    if a.command == "settings":
        print(CFG.VERSION, "|", CFG.PROPOSAL_NOTE)
        print(json.dumps(CFG.DEFAULTS, indent=1))
        return 0
    if a.command == "selftest":
        from gfcarch import selftest
        return selftest.main()
    print(f"{CFG.VERSION}  {a.command}")
    if a.command == "run":
        from gfcarch import pipeline
        cfg, conf, out, kind = resolve(a)
        pipeline.run(cfg, out, nulls=not a.no_nulls, config_path=conf)
        print(f"  done in {time.time() - t0:.0f} s; tables in {out}")
    elif a.command == "controls":
        from gfcarch import controls, pipeline
        cfg, conf, out, kind = resolve(a)
        os.makedirs(out, exist_ok=True)
        pl = controls.plan(cfg, reps=a.reps)
        print("  BEFORE the run:", pl["text"])
        rows = controls.run(cfg, reps=a.reps, progress=lambda c, s: print(f"   {c} {s}  {time.time() - t0:.0f} s", flush=True))
        pipeline.write_tsv(os.path.join(out, "architecture_control_results.tsv"), rows,
                           ["control_group", "case", "spec_case", "cell", "statement", "checked", "n_tested", "n_called", "rate", "criterion", "passed"],
                           [f"{CFG.VERSION} | synthetic loci only (fixture evidence = TESTED, not validation on real data)", "plan written before the run: " + pl["text"],
                            f"seed {cfg['seed']}; every cell judged alone; NEG- real-data shuffles per locus are the order / orientation / spatial nulls inside the run tables"])
        bad = [r for r in rows if not r["passed"] and r["control_group"] in ("POS-", "NEG-", "INVARIANCE")]
        print(f"  {len(rows)} cells; POS- / NEG- / invariance cells outside their criterion: {len(bad)}")
        for r in bad:
            print(f"    {r['control_group']} {r['case']} | {r['cell']} | {r['statement']}: {r['n_called']}/{r['n_tested']}")
        print(f"  done in {time.time() - t0:.0f} s; {os.path.join(out, 'architecture_control_results.tsv')}")
    elif a.command == "figures":
        from gfcarch import figures
        if not a.out:
            raise SystemExit("figures needs --out (the folder of a finished run)")
        figures.make_all(a.out, gallery_max=a.gallery_max, log=print, examples=a.examples)
        print(f"  done in {time.time() - t0:.0f} s")
    elif a.command == "map-pairs":
        from gfcarch import alt_tables
        if not (a.config and a.source_config and a.to):
            raise SystemExit("map-pairs needs --config (target clusters), --source-config (clusters + pair table) and --to")
        src = CFG.load(a.source_config)
        n = alt_tables.map_pairs(src["correspondence_table"], src["cluster_table"], CFG.load(a.config)["cluster_table"], a.to)
        print(f"  {n} pairs written to {a.to}")
    elif a.command == "compare":
        from gfcarch import alt_tables
        if not (a.a and a.b):
            raise SystemExit("compare needs --a and --b (two run folders)")
        rows = alt_tables.compare_runs(a.a, a.b, a.to)
        for r in rows:
            if r["dimension"] == "cluster rule":
                print("  ", r["configuration"], "|", r["statistic"], "|", f"{r['value']:.3f}", "| n =", r["n_loci"], "|", r.get("note", ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
