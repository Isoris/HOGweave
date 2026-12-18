"""weaveguard: the identity guard of WeaveSuite for a tool that does not import it (lane WL135, 17 Dec 2026).

Origin: weavesuite/bridge.py. HOGweave and ArchWeave hold a byte-identical copy (a test of each tool compares the md5 sum); change the
origin, then copy. Standard library only. The tool names its objects by their keys (`Gar:LOC1`, `protein:Gar:XM_1.1`); the labels, states
and the mark come from `python -m weavesuite guard labels`, the check of the finished output from `weave guard page`. Nothing is resolved
here, and nothing is matched by name.

Configuration: the file weave_guard.json (argument, WEAVE_GUARD_CONFIG, above the working folder, above the output folder; `none` = no
search) with the key `weavesuite` = folder that holds the package. Without a configuration, or when the guard does not answer, the run is
RAW / UNBOUND: labels are the record keys with the sign of a missing identity, the page carries the mark, publication is blocked."""
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile

CONFIG_NAME, CONFIG_ENV = "weave_guard.json", "WEAVE_GUARD_CONFIG"
RAW, NO_ID = "RAW / UNBOUND", "‡"
KEY_TEXT = "Labels: ‡ identity not assessed."
IDENTITY_COLS = ["object_id", "identity_resolution_state", "classification_state", "object_label"]


class BridgeError(RuntimeError):
    pass


def find_config(start):
    d = os.path.abspath(start)
    while True:
        p = os.path.join(d, CONFIG_NAME)
        if os.path.isfile(p):
            return p
        if os.path.dirname(d) == d:
            return ""
        d = os.path.dirname(d)


def raw_label(key):
    """the label of an object that nobody resolved: its record key and the sign, never a name"""
    k = key.split("|")[0]
    k = k.split(":", 1)[1] if k.startswith(("protein:", "domain:", "copy:")) else k
    scope, sep, rec = k.partition(":")
    if sep and "_" in scope:
        scope = re.sub(r"^([A-Z])_", r"\1. ", scope).replace("_", " ")
    return "%s %s" % (scope + " " + rec if sep else k, NO_ID)


def _md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def _table(path, rows, cols):
    for r in rows:
        if any(ch in str(r.get(c, "")) for c in cols for ch in "\t\r\n"):
            raise BridgeError("a tab or line break in a field: %r" % (r,))
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(["\t".join(cols)] + ["\t".join(str(r.get(c, "")) for c in cols) for r in rows]) + "\n")
    return path


class Page:
    """one output of the tool: ask for the labels, draw or write, then let the guard check what was printed"""

    def __init__(self, out_dir, config=""):
        self.out = os.path.abspath(out_dir or ".")
        c = config or os.environ.get(CONFIG_ENV, "") or find_config(os.getcwd()) or find_config(self.out)
        self.config, self.suite, self.why = "" if c == "none" else os.path.abspath(c) if c else "", "", ""
        self.answers, self.banner, self.key = {}, "", []
        if not self.config:
            self.why = "no guard configuration"
            return
        with open(self.config, encoding="utf-8") as fh:
            s = json.load(fh).get("weavesuite", "")
        self.suite = s if not s or os.path.isabs(s) else os.path.join(os.path.dirname(self.config), s)
        if not self.suite or not os.path.isfile(os.path.join(self.suite, "weavesuite", "bridge.py")):
            self.why = "the configuration names no WeaveSuite with a guard {missing runtime dependency}"

    @property
    def mark(self):
        return RAW if self.why or not self.answers or self.banner.startswith(RAW) else "IDENTITY BOUND" if not self.banner else self.banner.split(":")[0]

    def _call(self, cmd, tmp, ok=(0,)):
        env = dict(os.environ, PYTHONPATH=self.suite, PYTHONIOENCODING="utf-8")
        try:
            r = subprocess.run([sys.executable, "-B", "-m", "weavesuite", "guard"] + cmd + ["--guard-config", self.config], capture_output=True, text=True, encoding="utf-8", errors="replace",
                               env=env, cwd=tmp, timeout=600)
        except (OSError, subprocess.TimeoutExpired) as e:
            return "the guard did not run: %s {missing runtime dependency}" % type(e).__name__
        tail = [x for x in (r.stderr or r.stdout).strip().splitlines() if x.strip()]
        return "" if r.returncode in ok else "the guard failed (exit %s): %s" % (r.returncode, tail[-1][:200] if tail else "no message")

    def ask(self, objects):
        """objects: rows with object_key and optional row_role, copies, row_kind, seq_md5 -> one answer row per object, in order"""
        objects = [dict(o) for o in objects]
        if not self.why and objects:
            with tempfile.TemporaryDirectory(prefix="weaveguard_") as tmp:
                q, a = _table(os.path.join(tmp, "q.tsv"), objects, ["object_key", "row_role", "copies", "row_kind", "seq_md5"]), os.path.join(tmp, "a.json")
                self.why = self._call(["labels", "--input", q, "--answer", a], tmp)
                if not self.why:
                    with open(a, encoding="utf-8") as fh:
                        d = json.load(fh)
                    rows = d["rows"]
                    if [r["object_key"] for r in rows] != [o["object_key"] for o in objects]:
                        raise BridgeError("the guard answered other objects than were asked")
                    self.banner, self.key = d["banner"], d["key"]
        if self.why:
            rows = [dict(object_key=o["object_key"], figure_label=raw_label(o["object_key"]) + (", %s" % o["row_role"] if o.get("row_role") else "") + (" (%d copies)" % int(o["copies"]) if int(o.get("copies") or 1) > 1 else ""),
                         object_id="", identity_resolution_state="not assessed {%s}" % self.why.replace("{", "(").replace("}", ")"),
                         classification_state="not assessed {identity not assessed}", object_label=raw_label(o["object_key"]).replace(NO_ID, "(identity not assessed)")) for o in objects]
            n = len({o["object_key"] for o in objects})
            self.banner, self.key = "%s: identity of %d of %d objects not resolved; not for publication" % (RAW, n, n) if n else "", [KEY_TEXT] if n else []
        self.answers.update({r["object_key"]: r for r in rows} if objects else {})
        return rows if objects else []

    def identity(self, key):
        """the identity columns of a table row"""
        r = self.answers.get(key)
        return {c: r[c] for c in IDENTITY_COLS} if r else dict.fromkeys(IDENTITY_COLS, "")

    def export(self, name, outputs, labels=(), texts=()):
        """labels: [(object key, printed label, declared role)]; texts: [(where, text)] -> files written beside the output"""
        os.makedirs(self.out, exist_ok=True)
        if not self.why:
            with tempfile.TemporaryDirectory(prefix="weaveguard_") as tmp:
                L = [dict(object_key=k, printed_label=s, row_role=r) for k, s, r in labels] or [dict(object_key=k) for k in self.answers]
                q = _table(os.path.join(tmp, "l.tsv"), L, ["object_key", "printed_label", "row_role"])
                t = _table(os.path.join(tmp, "t.tsv"), [dict(where=w, text=x) for w, x in texts], ["where", "text"])
                self.why = self._call(["page", "--input", q, "--texts", t, "--out", self.out, "--name", name, "--outputs"] + [os.path.abspath(p) for p in outputs], tmp)
            if not self.why:
                return [os.path.join(self.out, "GUARD_%s_%s.tsv" % (x, name)) for x in ("OBJECTS", "LEDGER", "COUNTS")] + [os.path.join(self.out, "GUARD_MANIFEST_%s.json" % name)]
        m = dict(guard="weaveguard bridge", output=name, mark=RAW, publication="blocked", reasons=["identity provider: " + self.why], objects=len(self.answers),
                 outputs=[dict(file=os.path.basename(p), md5=_md5(p)) for p in outputs], sidecars=[], provider_calls=0, snapshot=None)
        p = os.path.join(self.out, "GUARD_MANIFEST_%s.json" % name)
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(m, fh, indent=1, sort_keys=True, ensure_ascii=False)
            fh.write("\n")
        return [p]
