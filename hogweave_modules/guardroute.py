"""guardroute: the identity guard on every command of the launcher (lane WL142, item MS15, 18 Dec 2026).

Every command started through `hogweave_cli.py` (or `python -m hogweave_modules`) passes here:
  * a command that asks the guard itself (`family ...`, `plot tiptracks`) sets `guarded_by_step` and is left alone;
  * a command without biological objects (`modules`, `maturity`, `selftest`) is exempt, with the reason in EXEMPT;
  * every other command is guarded AFTER it ran (postflight): the tables it wrote in its output folder are read, the object keys of
    the key columns (KEY_COLUMNS; feature ids of level copy) are sent to the guard in one call, and GUARD_MANIFEST_<command>.json is
    written beside the outputs with the mark and the md5 of every file. Without a guard configuration the mark is RAW / UNBOUND
    (exit code unchanged: a raw run stays possible, publication is blocked).
Limits: a Python caller who imports a module function and never goes through the launcher is not guarded here (the `family` functions
ask the guard inside their steps); a table without a key column gives no object to the guard and the manifest says so."""
import json
import os
import time

from . import contract as K
from . import weaveguard as WG

EXEMPT = {
    "modules": "lists the registered modules; no biological object",
    "maturity": "lists the maturity labels; no biological object",
    "selftest": "planted checks without project data; no biological object",
}
EXEMPT_COMMANDS = {
    "plot_check_links": "reads a link table and prints the verdict on its evidence declarations; writes no table and draws no object "
                        "(the identity of the link ends is guarded where the link table is written or drawn)",
}
KEY_COLUMNS = ("copy_id", "object_key")
FEATURE_COLUMNS = ("feature_id", "child_id")
COPY_PREFIX = "copy:"


def route_name(a):
    parts = [getattr(a, "module", "") or ""]
    for k, v in sorted(vars(a).items()):
        if k.endswith("_command") and v:
            parts.append(str(v))
    return "_".join(p for p in parts if p).replace("-", "_") or "command"


def output_folder(a):
    out = getattr(a, "out", "") or ""
    if not out:
        return ""
    out = os.path.abspath(out)
    return out if os.path.isdir(out) else os.path.dirname(out)          # a folder, or the base / file path of a figure or table


def written_files(folder, since):
    """files written in the folder (and one level below) since the command started; the guard's own files excluded"""
    out = []
    if not folder or not os.path.isdir(folder):
        return out
    for root, dirs, files in os.walk(folder):
        if os.path.relpath(root, folder).count(os.sep) > 0:
            dirs[:] = []
        for f in files:
            p = os.path.join(root, f)
            if f.startswith("GUARD_") or f.endswith(".part"):
                continue
            try:
                if os.path.getmtime(p) >= since - 1:
                    out.append(p)
            except OSError:
                pass
    return sorted(out)


def object_keys(files):
    keys = []
    for p in files:
        if not p.endswith((".tsv", ".txt")):
            continue
        try:
            rows, cols, _, _ = K.read_tsv(p, with_meta=True)
        except (UnicodeDecodeError, ValueError, OSError):
            continue
        for c in KEY_COLUMNS:
            if c in cols:
                keys += [r[c] for r in rows if r.get(c)]
        for c in FEATURE_COLUMNS:
            if c in cols:
                keys += [r[c][len(COPY_PREFIX):] for r in rows if str(r.get(c, "")).startswith(COPY_PREFIX)]
    seen, out = set(), []
    for k in keys:
        if k not in seen:
            seen.add(k)
            out.append(k)
    return out


def postflight(a, since, guard_config=""):
    """-> path of the manifest written, or '' when the command is exempt or guarded by its own step"""
    if getattr(a, "guarded_by_step", False) or getattr(a, "module", "") in EXEMPT or route_name(a) in EXEMPT_COMMANDS:
        return ""
    folder = output_folder(a)
    if not folder:
        return ""
    name = route_name(a)
    files = written_files(folder, since)
    keys = object_keys(files)
    if not keys:
        os.makedirs(folder, exist_ok=True)
        p = os.path.join(folder, "GUARD_MANIFEST_%s.json" % name)
        m = dict(guard="hogweave guardroute (postflight)", output=name, mark="NO OBJECTS", publication="not assessed",
                 reasons=["the command wrote no table with an object key column (%s, or a feature id of level copy)" % ", ".join(KEY_COLUMNS)],
                 objects=0, outputs=[dict(file=os.path.relpath(f, folder).replace("\\", "/"), md5=WG._md5(f)) for f in files], provider_calls=0, snapshot=None)
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(m, fh, indent=1, sort_keys=True, ensure_ascii=False)
            fh.write("\n")
        return p
    page = WG.Page(folder, guard_config or getattr(a, "guard_config", "") or "")
    page.ask([dict(object_key=k) for k in keys])
    side = page.export(name, files)
    print("guard %s: %s (%d objects; %s)" % (name, page.mark, len(keys), os.path.basename(side[-1])))
    return side[-1]


def run(a, guard_config=""):
    """start the command, then the postflight guard; the exit code of the command is kept"""
    since = time.time()
    rc = a.func(a) or 0
    try:
        postflight(a, since, guard_config)
    except WG.BridgeError as e:
        print("guard %s: RAW / UNBOUND (%s)" % (route_name(a), e))
    return rc
