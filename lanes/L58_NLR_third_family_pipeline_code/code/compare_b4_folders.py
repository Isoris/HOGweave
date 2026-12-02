"""L58 regression: the B4 tables of a new run folder against a reference folder made by gfcgraph 0.7.1.

    python -B compare_b4_folders.py REFERENCE_DIR NEW_DIR OUT.tsv

Per table of the reference (B4_*.tsv): md5 of both files as they are, and md5 of the new file after the ONE substitution the
version rule of 0.7.1 forces (the scheme id carries the package version): 'gfcgraph_<new>' -> 'gfcgraph_<reference>', and the
value of the column gfcgraph_version where a table has it. Verdict per table:
  identical                          the bytes are equal
  identical but for the version      equal after the substitution; the number of lines that differ before it is given
  DIFFERENT                          not equal after the substitution: number of differing lines and the first one
B4_run_info_<FAM>.json is not a table (it holds seconds and paths): its keys are compared apart, without seconds / trees_dir.
Reads only; writes OUT.tsv. Exit code 1 when a table is DIFFERENT or missing.
"""
import csv, hashlib, json, os, re, sys

ref, new, out = sys.argv[1], sys.argv[2], sys.argv[3]
fams = sorted(f[len("B4_run_info_"):-5] for f in os.listdir(new) if f.startswith("B4_run_info_"))
rv = {f: json.load(open(os.path.join(ref, f"B4_run_info_{f}.json"), encoding="utf-8")).get("gfcgraph_version") for f in fams if os.path.exists(os.path.join(ref, f"B4_run_info_{f}.json"))}
nv = {f: json.load(open(os.path.join(new, f"B4_run_info_{f}.json"), encoding="utf-8")).get("gfcgraph_version") for f in fams}
rows = []; bad = 0
for fn in sorted(os.listdir(ref)):
    if not (fn.startswith("B4_") and fn.endswith(".tsv")):
        continue
    fam = fn[:-4].rsplit("_", 1)[1]
    if fam not in fams:
        continue
    a = open(os.path.join(ref, fn), "rb").read(); p = os.path.join(new, fn)
    if not os.path.exists(p):
        rows.append(dict(table=fn, family=fam, verdict="MISSING in the new folder")); bad += 1; continue
    b = open(p, "rb").read(); r, n = rv[fam], nv[fam]
    b2 = b.replace(f"gfcgraph_{n}".encode(), f"gfcgraph_{r}".encode())
    la, lb, lb2 = a.split(b"\n"), b.split(b"\n"), b2.split(b"\n")
    if lb2 != la and len(lb2) == len(la):                     # a column gfcgraph_version (B4_trees): substitute the bare version in that column only
        hdr = next((x for x in la if not x.startswith(b"#")), b"").split(b"\t")
        if b"gfcgraph_version" in hdr:
            i = hdr.index(b"gfcgraph_version"); fixed = []
            for x in lb2:
                c = x.split(b"\t")
                if not x.startswith(b"#") and len(c) > i and c[i] == n.encode():
                    c[i] = r.encode()
                fixed.append(b"\t".join(c))
            lb2 = fixed
    raw_diff = sum(1 for x, y in zip(la, lb) if x != y) + abs(len(la) - len(lb)); sub_diff = sum(1 for x, y in zip(la, lb2) if x != y) + abs(len(la) - len(lb2))
    verdict = "identical" if a == b else "identical but for the version token" if sub_diff == 0 else "DIFFERENT"
    bad += verdict == "DIFFERENT"
    first = next((y.decode("utf-8", "replace")[:300] for x, y in zip(la, lb2) if x != y), "") if sub_diff else ""
    rows.append(dict(table=fn, family=fam, reference_version=r, new_version=n, md5_reference=hashlib.md5(a).hexdigest(), md5_new=hashlib.md5(b).hexdigest(), md5_new_after_version_substitution=hashlib.md5(b"\n".join(lb2)).hexdigest(),
                     lines=len(la), lines_differing_as_written=raw_diff, lines_differing_after_substitution=sub_diff, verdict=verdict, first_differing_line_of_the_new_file=first))
info = []
for f in fams:
    A = json.load(open(os.path.join(ref, f"B4_run_info_{f}.json"), encoding="utf-8")); B = json.load(open(os.path.join(new, f"B4_run_info_{f}.json"), encoding="utf-8"))
    skip = ("seconds", "trees_dir", "gfcgraph_version"); norm = lambda d: re.sub(r'("gfcgraph_version": ")[0-9.]+"', r'\1X"', re.sub(r"gfcgraph_[0-9.]+\d", "gfcgraph_X", json.dumps({k: v for k, v in d.items() if k not in skip}, sort_keys=True, default=str)))
    da = json.loads(norm(A)); db = json.loads(norm(B)); dk = sorted(k for k in set(da) | set(db) if da.get(k) != db.get(k))
    info.append(dict(table=f"B4_run_info_{f}.json (not a table)", family=f, reference_version=A.get("gfcgraph_version"), new_version=B.get("gfcgraph_version"),
                     verdict="same content (without seconds, trees_dir, version)" if not dk else "keys that differ: " + ", ".join(dk)))
cols = ["table", "family", "reference_version", "new_version", "verdict", "lines", "lines_differing_as_written", "lines_differing_after_substitution", "md5_reference", "md5_new", "md5_new_after_version_substitution", "first_differing_line_of_the_new_file"]
with open(out, "w", encoding="utf-8", newline="") as f:
    f.write(f"# L58 regression. Reference: {ref} | new: {new}. Substitution: gfcgraph_<new version> -> gfcgraph_<reference version> (scheme ids; column gfcgraph_version). Nothing else is normalised.\n")
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore"); w.writeheader(); w.writerows(rows + info)
from collections import Counter
print("tables compared:", len(rows), dict(Counter(r["verdict"] for r in rows)), "| families:", fams, "| reference versions", rv, "new", nv)
for r in info:
    print(r["table"], "->", r["verdict"])
for r in rows:
    if r["verdict"] not in ("identical", "identical but for the version token"):
        print("  ", r["table"], r["verdict"], r.get("lines_differing_after_substitution"), r.get("first_differing_line_of_the_new_file", "")[:200])
sys.exit(1 if bad else 0)
