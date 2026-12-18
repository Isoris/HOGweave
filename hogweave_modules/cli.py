"""Command line of HOGweave: `python hogweave_cli.py <module> <command> ...` (or `python -m hogweave_modules ...`).

  modules                      list the registered modules and what each offers
  maturity                     the maturity label of every step, export and feature ([TESTED] / [EXPERIMENTAL] / [METHOD NOT YET CORRECT])
  selftest                     run the planted checks of every module that has them (no project data)
  <module> <command> ...       the commands of one module (family, igh, export, transcripts, plot; multispecies when registered)
  family <step> ...            the family run for a declared unit table: units, catalogue, import-b4, levels, clusters, compare-clusters, trees, export, run
Every command passes the identity guard (guardroute.py): GUARD_MANIFEST_<command>.json beside its outputs; RAW / UNBOUND without a configuration.
The lane script run_hogweave.py of hogweave 0.1 / 0.2 is replaced by `family run` for new runs (MANUAL.md, section on the family run)."""
import argparse
import sys

from . import NAME, VERSION, DATE
from . import plugin as P
from . import maturity as MT
from . import contract as K
from . import guardroute as GR


def cmd_modules(a):
    reg = P.registry()
    cols = ["name", "state", "NAME", "VERSION", "CONTRACT", "LEVELS_WRITTEN", "entry", "origin", "missing_requested"]
    print("\t".join(cols))
    bad = 0
    for n in sorted(reg):
        d = P.describe(n, reg)
        bad += d["state"] != "loaded"
        print("\t".join(str(d[c]) for c in cols))
    return 1 if bad else 0


def cmd_selftest(a):
    reg = P.registry()
    rows = []
    for n in sorted(reg):
        try:
            mod = P.load(n, reg)
        except Exception as e:
            print("%s\tnot loaded: %s: %s" % (n, type(e).__name__, e))
            continue
        st = getattr(mod, "selftest", None)
        if not callable(st):
            print("%s\tno selftest" % n)
            continue
        for r in st():
            rows.append(r)
            print("%s\t%s\t%s\t%s\texpected %s\tobserved %s" % (n, r["result"], r["check_kind"], r["check"], r["expected"], r["observed"]))
    for s in P.summarise_checks(rows):
        print("# %s: %d checks, %d pass, %d FAIL (%s)" % (s["check_kind"], s["n"], s["n_pass"], s["n_FAIL"], s["what_this_kind_shows"]))
    return 1 if any(r["result"] != "pass" for r in rows) else 0


def external_maturity():
    """maturity rows of the external modules (a module gives MATURITY_STEPS: rows with the keys of maturity.COLS)"""
    rows, reg = [], P.registry()
    for n in sorted(reg):
        if reg[n]["origin"] == "built-in":
            continue
        try:
            mod = P.load(n, reg)
        except Exception as e:
            rows.append(dict(tool="HOGweave", module=n, step="module", kind="external module", maturity=MT.tag(MT.EXPERIMENTAL), reason="module not loaded: %s" % e, outputs=""))
            continue
        got = P._attr(mod, "MATURITY_STEPS")
        if not got:                                         # a module may keep its labels in <package>.maturity.TABLE = {item: (kind, label, basis)}
            try:
                import importlib
                tab = importlib.import_module(mod.__name__.split(".")[0] + ".maturity").TABLE
                got = [dict(step=item, kind=v[0], maturity=v[1], reason=v[2], outputs="") for item, v in tab.items()]
            except Exception:
                got = None
        if got:
            rows += [dict(r, tool="HOGweave", module=r.get("module", n)) for r in got]
        else:
            rows.append(dict(tool="HOGweave", module=n, step="every step of the module", kind="external module", maturity=MT.tag(MT.EXPERIMENTAL),
                             reason="the module declares no MATURITY_STEPS: counted as not validated until it does", outputs=""))
    return rows


def cmd_maturity(a):
    rows = MT.table(external=external_maturity())
    if a.out:
        K.write_tsv(a.out, rows, MT.COLS, K.provenance("maturity table", module="maturity"), ["exactly one label per step, export and documented feature"])
    for r in rows:
        print("%s\t%s\t%s\t%s" % (r["maturity"], r["module"], r["step"], r["reason"]))
    for r in rows:
        if r["maturity"] == MT.tag(MT.NOT_CORRECT):
            MT.caution(r["module"] + " " + r["step"], r["reason"])
    return 0


def build_parser():
    ap = argparse.ArgumentParser(prog="hogweave", description="%s %s (%s)" % (NAME, VERSION, DATE))
    ap.add_argument("--guard-config", dest="top_guard_config", default="",
                    help="weave_guard.json of the identity guard for every command (default: WEAVE_GUARD_CONFIG, then above the working and the output folder; 'none' = no guard)")
    sub = ap.add_subparsers(dest="module")
    sub.add_parser("modules", help="list the registered modules").set_defaults(func=cmd_modules)
    m = sub.add_parser("maturity", help="the maturity label of every step, export and documented feature")
    m.add_argument("--out", default="", help="also write the table to this file")
    m.set_defaults(func=cmd_maturity)
    sub.add_parser("selftest", help="planted checks of every module (no project data)").set_defaults(func=cmd_selftest)
    reg = P.registry()
    for n in sorted(reg):
        try:
            P.load(n, reg).add_subparser(sub)
        except Exception as e:                              # one module that does not load never hides the others
            p = sub.add_parser(n, help="not loaded: %s: %s" % (type(e).__name__, e))
            p.set_defaults(func=lambda a, n=n, e=e: (print("module %s is not loaded: %s: %s" % (n, type(e).__name__, e)) or 3))
    return ap


def main(argv=None):
    ap = build_parser()
    a = ap.parse_args(argv)
    if not getattr(a, "func", None):
        ap.print_help()
        return 2
    return GR.run(a, getattr(a, "top_guard_config", ""))          # every command passes the identity guard (guardroute.py)
