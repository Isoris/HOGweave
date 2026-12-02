"""Lane L90: one-time patch for fix round 2 (after VERIFIER2, 2 Dec 2026): titles of three check-run pages, suffix _b, the compact panel
key, the audit column of the orthogroup-layer INDEX, a wording in the headline script. Files before the patch: *_before_fixround2."""
import os, shutil
HERE = os.path.dirname(os.path.abspath(__file__))


def patch(name, pairs):
    p = os.path.join(HERE, name)
    if not os.path.exists(p + "_before_fixround2"):
        shutil.copy2(p, p + "_before_fixround2")
    t = open(p, encoding="utf-8").read()
    for a, b in pairs:
        assert t.count(a) == 1, (name, t.count(a), a[:70]); t = t.replace(a, b)
    open(p, "w", encoding="utf-8").write(t); print("patched", name, len(pairs))


patch("l90_locus_maps_record.py", [
    ('TAG = "checkrun" if CHECK else "record"',
     'TAG = "checkrun" if CHECK else "record"\nSUFFIX = os.environ.get("L90_SUFFIX", "")          # fix round 2: files of re-titled pages and of their merge / index carry _b\n'
     '# fix round 2 (VERIFIER2 C20, C25): three clusters of the check-run candidate tables are NOT clusters of the labelled family: the title says what they are\n'
     'TITLE_OVERRIDE = {"MYG_P01": ("haemoglobin cluster in the myoglobin-like candidate table (Pfam globin class)", "No copy on this page carries the catalogue label myoglobin-like (GFC053): the copies are haemoglobin genes that entered the candidate table through the Pfam globin class"),\n'
     '                  "CYS_P02": ("cystatin-B-like cluster in the cystatin-like candidate table", "No copy on this page carries the catalogue label cystatin-like (GFC086): the copies entered the candidate table through the Pfam cystatin class"),\n'
     '                  "CYS_P04": ("fetuin B / AHSG cluster in the cystatin-like candidate table", "No copy on this page carries the catalogue label cystatin-like (GFC086): fetuin B / alpha-2-HS-glycoprotein-like genes, in the candidate table through the Pfam cystatin class")}'),
    ('    base = os.path.join(d, f"L90_locus_map_{pid}_{pg[\'lead_cluster\']}_{DATE}"); done = base + ".done.json"\n    if os.path.exists(done) and not force:',
     '    over = TITLE_OVERRIDE.get(pid) if CHECK else None\n    base = os.path.join(d, f"L90_locus_map_{pid}_{pg[\'lead_cluster\']}_{DATE}" + (SUFFIX if over else "")); done = base + ".done.json"\n    if os.path.exists(done) and not force:'),
    ('    tf = f"{C.FAMILY_NAME[fam]}, locus map {pid.split(\'_\')[1]}"',
     '    tf = f"{C.FAMILY_NAME[fam]}, locus map {pid.split(\'_\')[1]}"\n    if over:\n        tf = f"{over[0]}, locus map {pid.split(\'_\')[1]}"; sub = [over[1]] + sub'),
    ('        f = glob.glob(os.path.join(OUT, fam, f"L90_locus_map_{pg[\'locus_pair_id\']}_*.done.json"))\n        if f:\n            recs.append(json.load(open(f[0], encoding="utf-8")))',
     '        f = sorted(glob.glob(os.path.join(OUT, fam, f"L90_locus_map_{pg[\'locus_pair_id\']}_*.done.json")), key=lambda x: (x.endswith("_b.done.json"), x))          # a re-titled page (_b) replaces the first one\n        if f:\n            recs.append(json.load(open(f[-1], encoding="utf-8")))'),
    ('f"L90_LOCUS_MAPS_{fam}_{TAG}_{DATE}.pdf"', 'f"L90_LOCUS_MAPS_{fam}_{TAG}_{DATE}{SUFFIX}.pdf"'),
    ('f"INDEX_locus_maps_{fam}_{TAG}_{DATE}.tsv"', 'f"INDEX_locus_maps_{fam}_{TAG}_{DATE}{SUFFIX}.tsv"'),
])
patch("l90_fig3c_compact_panel.py", [
    # a run of copies WITHOUT a tree group: 'n x' is written BEFORE the mark (the mark with 'x3' after it could be read as two marks times three)
    ('            bb = M.draw_mark(P, st, gx, yc, plan["codes"][j], owner=r.copy_id); K.used.add("glyph:" + C.STATE_CLASS.get(st, st))',
     '            code = plan["codes"][j]\n            if code:\n                wc = M.cw(code); n_txt = code[1:] + "\\u2009" + TIMES\n'
     '                tx = P.t(gx - (M.MARKm + wc) / 2, yc + 0.05, n_txt, fontsize=M.FS, color=M.INK, kind="code", zorder=7.3, fontweight="bold"); tx._fc10_owner = r.copy_id; tx._fc10_boxed_ok = True\n'
     '                M.draw_mark(P, st, gx + wc / 2, yc, ""); bb = (gx - (M.MARKm + wc) / 2, yc - M.MARKm / 2, gx + (M.MARKm + wc) / 2, yc + M.MARKm / 2)\n'
     '            else:\n                bb = M.draw_mark(P, st, gx, yc, "", owner=r.copy_id)\n            K.used.add("glyph:" + C.STATE_CLASS.get(st, st))'),
    ('    ws = [M.gw(l) + M.cw(c) for l, c in zip(labs, codes)]', '    ws = [M.gw(l) + (M.cw(c) + 1.0 if c else 0.0) for l, c in zip(labs, codes)]'),
    ('"outlined: residual group (may hold more than one ancestral gene); {l2} holds {int(big.iloc[0])} of the {len(inw)} copies", "glyph:assigned_residual")',
     '"outlined (any colour): residual group (may hold more than one ancestral gene); {l2} holds {int(big.iloc[0])} of the {len(inw)} copies", "glyph:assigned_residual")\n'
     '        for g3 in big.index[1:]:          # every further residual group gets its own key entry (VERIFIER2 C21: H5 has an outline of another colour)\n'
     '            l3, c3 = K.lab[g3]\n'
     '            F.entry(lambda x, y_, l3=l3, c3=c3: M.pill(P, x + M.gw(l3) / 2, y_, M.gw(l3), c3, l3, residual=True, h=M.PILL, fontsize=M.FS), M.gw(l3), f"also a residual group ({int(big[g3])} cop{\'y\' if int(big[g3]) == 1 else \'ies\'})", "glyph:assigned_residual")'),
    ('    F.entry(None, 0, f"{TIMES}n and bar: n copies in a row with this label, no other gene between them", "runs")',
     '    F.entry(None, 0, f"H1{TIMES}5 or 3\\u2009{TIMES} before a mark, with a bar: that many copies in a row with this label or mark, no other gene between them", "runs")'),
    ('base = os.path.join(d, f"Fig3C_layout_TRIM16like_44_40_compact_panel_{L.DATE}")', 'base = os.path.join(d, f"Fig3C_layout_TRIM16like_44_40_compact_panel_{L.DATE}_b")'),
])
patch("l90_locus_maps_og_classes.py", [
    ('n_orthogroups=len(ogs), orthogroups=json.dumps(ogs.to_dict()), members_without_orthogroup=int((inw.orthogroup == "").sum()),\n               flags=" | ".join(flags), n_neighbour_pairs=pg["n_neighbour_pairs"], audit_fail=int((rows.status == "FAIL").sum()), audit_note=note,',
     'n_orthogroups=len(ogs), orthogroups=json.dumps(ogs.to_dict()), members_without_orthogroup=int((inw.orthogroup == "").sum()),\n               flags=" | ".join(flags), n_neighbour_pairs=pg["n_neighbour_pairs"], audit_fail=int((rows.status == "FAIL").sum()), audit_note=note,'),
    ('            for r in recs:\n                r["class_pdf"] = out; r["declared_reason_L75"] = reason.get(g, ("", ""))[1]',
     '            for r in recs:\n                r["class_pdf"] = out; r["declared_reason_L75"] = reason.get(g, ("", ""))[1]\n'
     '                na = int("not applicable" in str(r.get("audit_note", "")))          # fix round 2 (VERIFIER2 C24): the one failing check does not apply to these pages; it is not reported as a failure\n'
     '                r["audit_not_applicable"] = na; r["audit_fail_other_checks"] = int(r.pop("audit_fail", 0)) - na'),
    ('One row per page; one PDF per class (column class_pdf).',
     'One row per page; one PDF per class (column class_pdf). Column audit_not_applicable = 1: the renderer check "copies drawn = catalogue copies" re-reads the TRIM candidate table of lane L08, which does not exist for these classes, so it cannot hold here and is not a failure of the page; audit_fail_other_checks = every other audit check.'),
])
patch("l90_part2_headline_b.py", [
    ('+ f", over {na.R4_locus.nunique()} loci, all with copies of the label\'s orthogroups nearby" if len(na) else "none")',
     '+ f", in {na.R4_locus.nunique()} cluster loci of the myoglobin-like copies, none in the haemoglobin cluster (VERIFIER2 claim C12)" if len(na) else "none")'),
])
