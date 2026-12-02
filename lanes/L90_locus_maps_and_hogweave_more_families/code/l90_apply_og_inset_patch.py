"""Lane L90, follow-up: run-time switch for the orthogroup-layer pages (fc10 not edited): an inset is omitted when a gene model that
overlaps the inset window reaches beyond it (its orthogroup strip and run arrow would be drawn past the inset, up to the page edge);
the page then says 'inset omitted on the <haplotype> track: gene models longer than the inset window'. Same rule as the table scan
of code\\l90_find_inset_overflow.py. File before: *_before_inset_patch."""
import os, shutil
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "l90_locus_maps_og_classes.py")
if not os.path.exists(p + "_before_inset_patch"):
    shutil.copy2(p, p + "_before_inset_patch")
t = open(p, encoding="utf-8").read()


def rep(a, b):
    global t
    assert t.count(a) == 1, (t.count(a), a[:70]); t = t.replace(a, b)


rep('''    keep = (M.plan_glyphs, M.draw_glyphs); STYLE["v2"] = bool(v2); na_n = None
    if v2:
        M.plan_glyphs, M.draw_glyphs = plan_none, draw_none
''', '''    keep = (M.plan_glyphs, M.draw_glyphs); STYLE["v2"] = bool(v2); na_n = None; ci0 = M.choose_inset; OM = []
    def ci(seg, cp_, WD, xlo, xhi):
        s_ = ci0(seg, cp_, WD, xlo, xhi)
        if s_ is not None and v2:
            x_ = cp_[(cp_.end > s_["lo"]) & (cp_.start < s_["hi"])]
            if ((x_.start < s_["lo"]) | (x_.end > s_["hi"])).any():
                if seg["hap"] not in OM:
                    OM.append(seg["hap"])
                return None
        return s_
    M.choose_inset = ci
    if v2:
        M.plan_glyphs, M.draw_glyphs = plan_none, draw_none
''')
rep('''    finally:
        M.plan_glyphs, M.draw_glyphs = keep; STYLE["v2"] = False
''', '''        if OM:          # second pass with the note on the page (the inset is omitted in both passes)
            plt.close(info["fig"]); om_txt = "inset omitted on the " + " and the ".join("Cgar" if h_ == "Gar" else "Cmac" for h_ in OM) + " track: gene models longer than the inset window"
            flags.append(om_txt); kw["subtitle"] = sub + [om_txt]
            try:
                rows, info = call(True)
            except R.AuditError:
                rows, info = call(False)
    finally:
        M.plan_glyphs, M.draw_glyphs = keep; STYLE["v2"] = False; M.choose_inset = ci0
''')
rep('''    if na_n is not None:
        rec["audit_na"] = na_n''', '''    if na_n is not None:
        rec["audit_na"] = na_n
    rec["inset_omitted"] = ";".join(OM)''')
open(p, "w", encoding="utf-8").write(t); print("patched")
