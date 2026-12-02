"""gfc_arch_additions.py: command line of the gfcarch 0.2.0 additions (A1-A10 of the L39 brief). gfc_arch.py is unchanged.

Run with NO argument: lists the finished runs it finds beside this script (RESULTS\\run_*) and runs the quick fixture
check (synthetic loci, 5 per control cell; about 1 minute). It never starts a real step by itself.

    python -B gfc_arch_additions.py                                   discover runs + quick fixture check
    python -B gfc_arch_additions.py run --run ..\\RESULTS\\run_X [--steps path spacer matrix flags family damage sens named plot]
                                                                      [--limit N] [--min-free-mb 500] [--te-bed FILE]
    python -B gfc_arch_additions.py controls [--reps 30]              POS- / NEG- cells -> additions_control_results.tsv
    python -B gfc_arch_additions.py settings                          the ADD block and the flag rules

Outputs: small tables in RESULTS\\additions_2026-12-01\\<run>\\ ; large ones (TE units, spacer pairs, similarity matrices,
checkpoints) in D:\\_WL_GFC_SD_closure_2026-11-29_data\\L21_additions_2026-12-01\\<run>\\ . Every long step resumes from its
per-cluster checkpoint: rerun the same command after a stop. A run stops by itself when free memory falls under --min-free-mb."""
import argparse
import glob
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
RES = os.path.join(os.path.dirname(HERE), "RESULTS")
OUT = os.path.join(RES, "additions_2026-12-01")
BIG = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L21_additions_2026-12-01"


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    from gfcarch import additions as A
    if not argv:
        runs = sorted(glob.glob(os.path.join(RES, "run_*")))
        print(A.VERSION)
        print("  finished runs found:")
        for r in runs:
            print("   ", r, "| additions:", "present" if os.path.isdir(os.path.join(OUT, os.path.basename(r))) else "not run")
        print("  quick fixture check (5 synthetic loci per cell; not a result):")
        from gfcarch import additions_fixture as X
        rows = X.run(reps=5)
        bad = [r for r in rows if not r["passed"] and "OUTSIDE" not in r["note"]]
        for r in rows:
            print(f"    {r['control_group']} {r['addition']} | {r['case']} | {r['cell']}: {r['n_called']}/{r['n_tested']}")
        print("  QUICK CHECK", "PASSED" if not bad else f"FAILED in {len(bad)} cells")
        return 1 if bad else 0
    ap = argparse.ArgumentParser(prog="gfc_arch_additions.py", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["run", "controls", "settings"])
    ap.add_argument("--run")
    ap.add_argument("--steps", nargs="*")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--min-free-mb", type=float, default=500)
    ap.add_argument("--te-bed")
    ap.add_argument("--force", action="store_true", help="run: redo steps that left a finished marker")
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--big", default=BIG)
    ap.add_argument("--reps", type=int, default=30)
    a = ap.parse_args(argv)
    t0 = time.time()
    if a.command == "settings":
        print(A.VERSION)
        print(json.dumps(A.ADD, indent=1))
        for n, lst, text, conds, note in A.FLAG_RULES:
            print(f"{n} [{lst}] {text}: " + " AND ".join(f"{c} {op} {'' if v is None else v}".strip() for c, op, v in conds) + f"  ({note})")
        return 0
    if a.command == "controls":
        from gfcarch import additions_fixture as X
        from gfcarch.pipeline import write_tsv
        os.makedirs(a.out, exist_ok=True)
        pl = X.plan(a.reps)
        print("  BEFORE the run:", pl)
        rows = X.run(reps=a.reps, progress=lambda s: print("   ", s, f"{time.time() - t0:.0f} s", flush=True))
        p = os.path.join(a.out, "additions_control_results.tsv")
        write_tsv(p, rows, ["control_group", "addition", "case", "cell", "n_tested", "n_called", "rate", "criterion", "passed", "note"],
                  [f"{A.VERSION} | synthetic loci only (fixture evidence = TESTED, not validation on real data)", "plan written before the run: " + pl,
                   f"seed {A.ADD['seed']}; every cell judged alone"])
        bad = [r for r in rows if not r["passed"]]
        print(f"  {len(rows)} cells; outside their criterion: {len(bad)}")
        for r in bad:
            print(f"    {r['control_group']} {r['addition']} | {r['case']} | {r['cell']}: {r['n_called']}/{r['n_tested']} {r['note']}")
        print(f"  done in {time.time() - t0:.0f} s; {p}")
        return 0
    if not a.run:
        raise SystemExit("run needs --run (the folder of a finished gfcarch run)")
    from gfcarch import additions_run as AR
    try:
        AR.run(a.run, a.out, a.big, steps=a.steps, log=lambda s: print(s, flush=True), min_free_mb=a.min_free_mb, te_bed=a.te_bed, limit=a.limit, force=a.force)
    except AR.LowMemory as e:
        print("STOPPED:", e)
        return 3
    print(f"  done in {time.time() - t0:.0f} s; tables in {os.path.join(a.out, os.path.basename(os.path.normpath(a.run)))}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
