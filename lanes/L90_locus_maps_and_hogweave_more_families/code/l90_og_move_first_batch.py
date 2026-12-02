"""Lane L90, last piece for the orthogroup-layer maps: the pages of the first batch (39 classes, style v1: grey mark per gene) are MOVED
(not deleted) into the subfolder old_style_first_batch, so that `maps --pending` renders those classes again in the new style.
Also a one-line run-time change: the renderer line 'Not in a fragment: 0 ...' is not written on single-track pages of the new style."""
import os, glob, json, shutil
OUT = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\locus_maps_orthogroup_layer_only"
OLD = os.path.join(OUT, "old_style_first_batch"); os.makedirs(OLD, exist_ok=True); n = 0; classes = 0
for d in sorted(glob.glob(os.path.join(OUT, "GFC*"))):
    if not os.path.isdir(d):
        continue
    recs = [json.load(open(f, encoding="utf-8")) for f in glob.glob(os.path.join(d, "*.done.json"))]
    if not recs or not any(str(r.get("style", "v1")).startswith("v1") for r in recs):
        continue
    lab = os.path.basename(d); dst = os.path.join(OLD, lab); os.makedirs(dst, exist_ok=True); classes += 1
    for f in glob.glob(os.path.join(d, "*")):
        if os.path.isfile(f):
            shutil.move(f, os.path.join(dst, os.path.basename(f))); n += 1
    cp = os.path.join(OUT, f"L90_LOCUS_MAPS_OGlayer_{lab}_2026-12-02.pdf")
    if os.path.exists(cp):
        shutil.move(cp, os.path.join(OLD, os.path.basename(cp)))
print("classes moved:", classes, "| files moved:", n, "->", OLD)
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "l90_locus_maps_og_classes.py"); t = open(p, encoding="utf-8").read()
a = '''    if STYLE["v2"] and isinstance(s, str):
        for a_, b_ in V2WORDS:
            s = s.replace(a_, b_)
'''
if "Not in a fragment" not in t:
    assert t.count(a) == 1
    t = t.replace(a, a + '''        if s.startswith("Not in a fragment"):          # line of render_fragments that has no meaning on a single-track page of one window
            s = ""
''')
    open(p, "w", encoding="utf-8").write(t); print("script patched")
