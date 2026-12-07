"""regression: the small summary tables of two hogweave runs on the SAME B4 folder (old version vs 0.2.0), data rows only.
    python -B -X utf8 compare_summary_folders.py <old folder> <new folder>
Files are matched by name after the run label and the date are removed; lines that start with '#' (headers with version / date) are not
compared; the run label text inside a row is neutralised. The levels_* files are new in 0.2.0 and are listed, not compared. Prints only."""
import os, re, sys
old, new = sys.argv[1], sys.argv[2]


def key(fn):
    k = re.sub(r"_(RECORD|CHECK|TEST)_.*$", "", os.path.splitext(fn)[0])
    return k + os.path.splitext(fn)[1]


def rows(p):
    out = []
    for l in open(p, encoding="utf-8"):
        if l.startswith("#"):
            continue
        l = re.sub(r"(RECORD|CHECK|TEST)_[A-Za-z0-9_.\-]*20\d\d-\d\d-\d\d(_not_of_record)?", "<run>", l)
        l = re.sub(r"\b(RECORD|CHECK)\b", "<label>", l)
        l = re.sub(r"hogweave 0\.\d\.\d \(20\d\d-\d\d-\d\d\)", "<version>", l)
        l = re.sub(r"20\d\d-\d\d-\d\d", "<date>", l)
        out.append(l.rstrip("\n"))
    return out


A = {key(f): f for f in os.listdir(old) if os.path.isfile(os.path.join(old, f))}
B = {key(f): f for f in os.listdir(new) if os.path.isfile(os.path.join(new, f))}
same = diff = 0
for k in sorted(set(A) | set(B)):
    if k not in A:
        print("only new:", k); continue
    if k not in B:
        print("only old:", k); continue
    if k.endswith(".json"):
        import json
        a, b = json.load(open(os.path.join(old, A[k]), encoding="utf-8")), json.load(open(os.path.join(new, B[k]), encoding="utf-8"))

        def flat(x, pre=""):
            if isinstance(x, dict):
                for q, v in x.items():
                    yield from flat(v, pre + "/" + str(q))
            elif isinstance(x, list):
                for i, v in enumerate(x):
                    yield from flat(v, pre + "/" + str(i))
            else:
                yield pre, x
        fa, fb = dict(flat(a)), dict(flat(b))
        d = [(q, fa.get(q), fb.get(q)) for q in sorted(set(fa) | set(fb)) if fa.get(q) != fb.get(q)]
        num = [x for x in d if isinstance(x[1], (int, float)) or isinstance(x[2], (int, float))]
        print(f"json {k}: {len(fa)} old values, {len(fb)} new; {len(d)} differing, of them numeric {len(num)}")
        for x in num[:12]:
            print("     ", str(x)[:300])
        for x in [y for y in d if y not in num][:6]:
            print("      text:", str(x)[:300])
        continue
    ra, rb = rows(os.path.join(old, A[k])), rows(os.path.join(new, B[k]))
    if ra == rb:
        same += 1
    else:
        diff += 1; sa, sb = set(ra), set(rb)
        print(f"DIFFERENT {k}: rows old {len(ra)} new {len(rb)}; only old {len(sa - sb)}; only new {len(sb - sa)}; header same {ra[:1] == rb[:1]}")
        for x in sorted(sa - sb)[:3]:
            print("    old:", x[:400])
        for x in sorted(sb - sa)[:3]:
            print("    new:", x[:400])
print(f"tables with identical data rows: {same}; different: {diff}")
