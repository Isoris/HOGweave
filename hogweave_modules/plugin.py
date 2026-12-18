"""ONE interface for the modules of HOGweave (family modules such as IgH, species modules such as multispecies).

A module is a Python module (the "entry") that offers:

  required   add_subparser(subparsers) -> parser    adds `hogweave <name> ...` to the top-level parser; every command of the
                                                    module sets `func` (a function of the parsed arguments -> exit code)
  required   NAME, VERSION                           on the entry module or on its top package ("hogweave.<name>", own version)
  requested  CONTRACT                                "weave-contract <version>" the module writes
  requested  LEVELS_WRITTEN                          contract feature levels of the features the module writes
  optional   selftest() -> rows                      planted checks that need no project data: dicts with the keys of CHECK_COLS

Every module that writes results writes them in the same form, so that the integration lane reads all modules alike:
  features.tsv, links.tsv, crosswalk.tsv   contract tables (hogweave_modules.contract; column lists FEATURE_COLS, LINK_COLS, XWALK_COLS)
  feature_annotation.tsv                   one row per interval feature with its groups at every level (ANNOT_BASE_COLS first)
  values.tsv                               per-fish values, only when the module holds per-fish data (VALUE_COLS)
  CHECKS.tsv                               CHECK_COLS; check_kind is one of CHECK_KINDS

Registration, without a change of code:
  built-in modules      BUILTIN below
  external modules      config/modules.json of the repository, or a file named by the environment variable HOGWEAVE_MODULES:
                        {"<name>": {"path": "<folder put on sys.path>", "entry": "<module with add_subparser>"}}
"""
import importlib
import json
import os
import sys

REQUIRED = ("add_subparser",)
REQUESTED = ("NAME", "VERSION", "CONTRACT", "LEVELS_WRITTEN")
BUILTIN = {"igh": "hogweave_modules.igh", "export": "hogweave_modules.exports", "transcripts": "hogweave_modules.transcripts", "plot": "hogweave_modules.plot",
           "family": "hogweave_modules.family", "comparative": "hogweave_modules.comparative"}
CHECK_KINDS = ("by construction", "two counts of the same data", "partition invariant", "external known answer")
KIND_NOTE = {"by construction": "cannot fail: the two sides are computed from one another (bookkeeping, not validation)",
             "two counts of the same data": "internal consistency: the same items counted by two routes (catches a counting bug, not a wrong input or rule)",
             "partition invariant": "an invariant of the partition (each item once; classes exclusive and complete): catches lost or doubled items",
             "external known answer": "the answer comes from outside the tables under test: a recorded number of an earlier analysis, or a planted fixture with the answer written by hand"}
CHECK_COLS = ["check", "check_kind", "result", "expected", "observed", "detail"]
ANNOT_BASE_COLS = ["feature_id", "level", "genome", "haplotype", "contig", "start0", "end", "strand"]
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def check_row(check, kind, expected, observed, detail="", ok=None):
    """one row of CHECKS.tsv; result = pass / FAIL (ok given, or expected == observed)"""
    if kind not in CHECK_KINDS:
        raise ValueError("unknown check kind %r" % kind)
    if ok is None:
        ok = expected == observed
    return dict(check=check, check_kind=kind, result="pass" if ok else "FAIL", expected=expected, observed=observed, detail=detail)


def summarise_checks(rows):
    """-> rows (check_kind, n, n_pass, n_FAIL, what_this_kind_shows). A total over kinds is not a validation statement:
    only 'external known answer' checks are validation, the other kinds are bookkeeping."""
    out = []
    for k in CHECK_KINDS:
        rs = [r for r in rows if r["check_kind"] == k]
        out.append(dict(check_kind=k, n=len(rs), n_pass=sum(r["result"] == "pass" for r in rs), n_FAIL=sum(r["result"] != "pass" for r in rs),
                        what_this_kind_shows=KIND_NOTE[k]))
    return out


def registry(extra_file=None):
    """-> {name: {"entry": module name, "path": folder or "", "origin": "built-in" | file}}"""
    reg = {n: dict(entry=e, path="", origin="built-in") for n, e in BUILTIN.items()}
    files = [os.path.join(REPO, "config", "modules.json")]
    if os.environ.get("HOGWEAVE_MODULES"):
        files.append(os.environ["HOGWEAVE_MODULES"])
    if extra_file:
        files.append(extra_file)
    for f in files:
        if not os.path.exists(f):
            continue
        with open(f, encoding="utf-8") as fh:
            d = json.load(fh)
        for n, spec in d.items():
            if n.startswith("_"):
                continue
            p = spec.get("path", "")
            if p and not os.path.isabs(p):                      # relative to the repository for config/modules.json, else to the file
                base = REPO if os.path.abspath(f) == os.path.abspath(os.path.join(REPO, "config", "modules.json")) else os.path.dirname(os.path.abspath(f))
                p = os.path.normpath(os.path.join(base, p))
            reg[n] = dict(entry=spec["entry"], path=p, origin=f)
    return reg


def load(name, reg=None):
    """import the entry module of one registered module"""
    reg = reg or registry()
    if name not in reg:
        raise KeyError("no HOGweave module named %r (registered: %s)" % (name, ", ".join(sorted(reg))))
    spec = reg[name]
    if spec["path"] and spec["path"] not in sys.path:
        sys.path.insert(0, spec["path"])
    return importlib.import_module(spec["entry"])


def _attr(mod, key):
    if hasattr(mod, key):
        return getattr(mod, key)
    top = sys.modules.get(mod.__name__.split(".")[0])
    pk = sys.modules.get(mod.__name__.rpartition(".")[0]) if "." in mod.__name__ else None
    for m in (pk, top):
        if m is not None and hasattr(m, key):
            return getattr(m, key)
    return None


def describe(name, reg=None):
    """-> dict(name, entry, origin, state, NAME, VERSION, CONTRACT, LEVELS_WRITTEN, missing_required, missing_requested)"""
    reg = reg or registry()
    d = dict(name=name, entry=reg[name]["entry"], origin=reg[name]["origin"], state="loaded", NAME="", VERSION="", CONTRACT="",
             LEVELS_WRITTEN="", missing_required="", missing_requested="")
    try:
        mod = load(name, reg)
    except Exception as e:                                  # a module that cannot be imported is listed with its reason
        d["state"] = "not loaded: %s: %s" % (type(e).__name__, e)
        return d
    d["missing_required"] = ";".join(k for k in REQUIRED if not callable(getattr(mod, k, None)))
    miss = []
    for k in REQUESTED:
        v = _attr(mod, k)
        if v is None:
            miss.append(k)
        else:
            d[k] = ";".join(v) if isinstance(v, (list, tuple)) else str(v)
    d["missing_requested"] = ";".join(miss)
    if d["missing_required"]:
        d["state"] = "not usable: required name not found: " + d["missing_required"]
    return d
