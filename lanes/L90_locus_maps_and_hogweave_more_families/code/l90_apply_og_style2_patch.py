"""Lane L90, third piece (coordinator message of 2 Dec, after VERIFIER2): the orthogroup-layer pages of the classes not yet rendered
are drawn in a cleaner style ('v2'), the 115 pages already made are left as they are (a class never mixes the two styles):
(1) no per-copy grey mark; said once in the header and in the key; (2) key text 'ids in _VALUES_SHOWN'; (3) full class name in the
title (titles are wrapped with the bold-width measure of l90_locus_maps_record); (4) INDEX columns audit_not_applicable /
audit_fail_other_checks; + option --pending, command gallery, LOG with what is left. File before: *_before_style2."""
import os, shutil
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "l90_locus_maps_og_classes.py")
if not os.path.exists(p + "_before_style2"):
    shutil.copy2(p, p + "_before_style2")
t = open(p, encoding="utf-8").read()


def rep(a, b):
    global t
    assert t.count(a) == 1, (t.count(a), a[:70]); t = t.replace(a, b)


rep("def load():", '''# ---- style v2 (classes rendered from the third piece on): no per-copy mark
NOTE2 = NOTE + "; member genes carry no mark above or below the track, their orthogroup is the strip beside the track"
NA_CHECKS = ("copies_drawn_equal_catalogue_interval", "one_glyph_per_copy_drawn", "glyphs_by_state", "every_copy_has_a_glyph")          # checks that cannot hold on a page without per-copy marks / without a family candidate table
V2WORDS = (("Strip beside each track, orthogroup of the copy (independent of the group label):", "Strip beside each track = orthogroup of the member gene (no tree-group mark: this class has no tree group of record):"),
           ("another orthogroup (id in the size table)", "another orthogroup (ids in _VALUES_SHOWN)"))
STYLE = dict(v2=False)
_t2 = R.Page.t
def _tv2(self, x, y, s, kind="text", **kw):
    if STYLE["v2"] and isinstance(s, str):
        for a_, b_ in V2WORDS:
            s = s.replace(a_, b_)
    return _t2(self, x, y, s, kind=kind, **kw)
R.Page.t = _tv2
def plan_none(seg, cp, lab, xlo, xhi, tmax=3, codes_on=True):
    return dict(idx=[], xs=[], gx=np.array([]), tier=np.array([], int), mode="stagger", nt=0, labs=[], codes=[], ws=[])
def draw_none(K, seg, yt, up, cp, plan):
    return None


def load():''')
rep('def render(p, ann, oto, pg, name, force=False):', 'def render(p, ann, oto, pg, name, force=False, v2=False):')
rep('    sub = [NOTE, "Clusters of the cluster table', '    sub = [NOTE2 if v2 else NOTE, "Clusters of the cluster table')
rep('    tf = f"{short} ({lab}), locus map {pid.split(\'_\')[1]}"', '    tf = f"{name if v2 else short} ({lab}), locus map {pid.split(\'_\')[1]}"')
rep('''    try:
        rows, info = call(True)
    except R.AuditError as e:
        note = str(e)[:500]; rows, info = call(False)
        if "copies_drawn_equal_catalogue_interval" in note and note.count(" | ") == 0:
            note = "audit check 'copies drawn = catalogue copies' not applicable to this page (it re-reads the TRIM candidate table of lane L08; this class has no such table); all other audit checks pass"
''', '''    keep = (M.plan_glyphs, M.draw_glyphs); STYLE["v2"] = bool(v2); na_n = None
    if v2:
        M.plan_glyphs, M.draw_glyphs = plan_none, draw_none
    try:
        try:
            rows, info = call(True)
        except R.AuditError as e:
            note = str(e)[:500]; rows, info = call(False)
            if "copies_drawn_equal_catalogue_interval" in note and note.count(" | ") == 0:
                note = "audit check 'copies drawn = catalogue copies' not applicable to this page (it re-reads the TRIM candidate table of lane L08; this class has no such table); all other audit checks pass"
            if v2:
                fails = list(rows[rows.status == "FAIL"].check); other = [c_ for c_ in fails if c_ not in NA_CHECKS]; na_n = len(fails) - len(other)
                note = (f"{na_n} audit check(s) not applicable to a page without per-copy marks and without a family candidate table ({', '.join(c_ for c_ in fails if c_ in NA_CHECKS)})"
                        + ("; all other audit checks pass" if not other else "; OTHER FAILING CHECKS: " + "; ".join(f"{r_.check}: {str(r_.detail)[:160]}" for r_ in rows[rows.status == "FAIL"].itertuples() if r_.check in other)))
    finally:
        M.plan_glyphs, M.draw_glyphs = keep; STYLE["v2"] = False
''')
rep('png=base + ".png", pdf=base + ".pdf", values_shown=base + "_VALUES_SHOWN.tsv", seconds=round(time.time() - t, 1), layer="orthogroup layer only")',
    'png=base + ".png", pdf=base + ".pdf", values_shown=base + "_VALUES_SHOWN.tsv", seconds=round(time.time() - t, 1), layer="orthogroup layer only", style="v2: no per-copy mark" if v2 else "v1: grey mark per member gene")\n    if na_n is not None:\n        rec["audit_na"] = na_n')
rep('''                na = int("not applicable" in str(r.get("audit_note", "")))''', '''                na = int(r.pop("audit_na")) if "audit_na" in r else int("not applicable" in str(r.get("audit_note", "")))''')
rep('''            n_done = sum(1 for r in allrecs if r["label"] == g)
''', '''            n_done = sum(1 for r in allrecs if r["label"] == g)
            onp = {x_.split("=")[1] for r in allrecs if r["label"] == g for x_ in str(r.get("catalogue_cluster_ids", "")).split("; ") if "=" in x_}; left = sorted(set(cc.cluster_id) - onp)
''')
rep('''state="rendered (all or part: see pages)" if n_done else "NOT RENDERED (time budget)", declared_reason_L75=reason.get(g, ("", ""))[1]))''',
    '''state=("rendered, every cluster on a page" if n_done and not left else "rendered in part (page cap): clusters left" if n_done else "NOT RENDERED (time budget)"), clusters_on_a_page=len(set(cc.cluster_id) & onp), clusters_left=len(left),
                             clusters_left_ids="; ".join(left), style="; ".join(sorted({str(r.get("style", "v1: grey mark per member gene")) for r in allrecs if r["label"] == g})), declared_reason_L75=reason.get(g, ("", ""))[1]))''')
rep('''        print("index", f, len(allrecs), "pages;", len(done), "classes | log", f2); return''',
    '''        print("index", f, len(allrecs), "pages;", len(done), "classes | log", f2)
        if a.cmd == "gallery":          # ONE PDF of all orthogroup-layer pages in class order
            gal = pymupdf.open(); n_ = 0
            for g in labs:
                f3 = os.path.join(OUT, f"L90_LOCUS_MAPS_OGlayer_{g}_{L.DATE}.pdf")
                if os.path.exists(f3) and any(r["label"] == g for r in allrecs):
                    with pymupdf.open(f3) as s:
                        gal.insert_pdf(s); n_ += len(s)
            go = os.path.join(OUT, f"L90_GALLERY_locus_maps_orthogroup_layer_all_classes_{L.DATE}.pdf"); gal.save(go, garbage=3, deflate=True); gal.close(); print("gallery", go, n_, "pages")
        return''')
rep('    if a.cmd == "merge":', '    if a.cmd in ("merge", "gallery"):')
rep('''    p = C.paths("TRIM", dict(results=L.RES, bulk=OUT, bulk_2026_12=OUT)); oto = D.load_oto(p); t0 = time.time()
    for g in labs:''', '''    p = C.paths("TRIM", dict(results=L.RES, bulk=OUT, bulk_2026_12=OUT)); oto = D.load_oto(p); t0 = time.time()
    if a.pending:          # only classes without a page so far; they are drawn in style v2
        labs = [g for g in labs if not any(json.load(open(f_, encoding="utf-8")).get("style", "v1").startswith("v1") for f_ in glob.glob(os.path.join(OUT, g, "*.done.json")))]
        print("pending classes:", len(labs), flush=True)
    for g in labs:''')
rep('                r = render(p, ann, oto, pg, name, force=a.force)', '                r = render(p, ann, oto, pg, name, force=a.force, v2=a.pending)')
rep('ap.add_argument("cmd", choices=("list", "maps", "merge"))', 'ap.add_argument("cmd", choices=("list", "maps", "merge", "gallery")); ap.add_argument("--pending", action="store_true", help="only the classes without a v1 page; drawn in style v2 (no per-copy mark)")')
open(p, "w", encoding="utf-8").write(t); print("patched")
