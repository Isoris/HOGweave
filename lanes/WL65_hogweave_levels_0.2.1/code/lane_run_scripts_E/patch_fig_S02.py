"""WL65 2026-12-08: panel H / caption / banner 3 of the draft ED figure read the S02 state from the levels table instead of a fixed 'pending'.
Patches E:\\...\\code_0.2.1\\figure\\fig_nlr_lg12_draft.py in place (the D: original is kept unchanged); every replacement must match once."""
import sys
p = sys.argv[1]
t = open(p, encoding="utf-8").read()
R = [
    ('FID = "CHECK_DRAFT_EDF_NLR_LG12_2026-12-07"', 'FID = "CHECK_DRAFT_EDF_NLR_LG12_2026-12-08"'),
    ('''def panel_H(fig, D, l, t, w):
    def st(r):
        if r["subset"] == "NLR_S02":
            return "pending"''',
     '''def s02_state(D):
    """(pending, copies): S02 is pending while its count-eligible copies carry assignment_state analysis_not_completed (no tree in the B4 run)."""
    rows = [r for r in D.lev if r["subset"] == "NLR_S02" and r["count_eligible"] == "yes"]
    return any(r["assignment_state"] == "analysis_not_completed" for r in rows), len(rows)


def panel_H(fig, D, l, t, w):
    pending, D.s02_n = s02_state(D); D.s02_pending = pending

    def st(r):
        if pending and r["subset"] == "NLR_S02":
            return "pending"'''),
    ('''    order = ["stable", "residual0", "unresolved", "pending", "no_tree", "not_input"]
    names = {''', '''    order = [k for k in ("stable", "residual0", "unresolved", "pending", "no_tree", "not_input") if k != "pending" or pending]
    names = {'''),
    ('''cnt[h][k], D.levp, "count-eligible copies; subset NLR_S02 = tree pending, else assignment_state")''',
     '''cnt[h][k], D.levp, "count-eligible copies; subset NLR_S02 = tree pending, else assignment_state" if pending else "count-eligible copies; assignment_state (B4 run with 11 trees, NLR_S02 included)")'''),
    ('''    keyrow(fig, l + 0.05, yk, [(STATE_FACE[k], STATE_HATCH.get(k), names[k]) for k in order[:3]], per_row=1)
    keyrow(fig, l + 0.05 + 0.82, yk, [(STATE_FACE[k], STATE_HATCH.get(k), names[k]) for k in order[3:]], per_row=1)''',
     '''    keyrow(fig, l + 0.05, yk, [(STATE_FACE[k], STATE_HATCH.get(k), names[k]) for k in order[:3]], per_row=1)
    keyrow(fig, l + 0.05 + 0.82, yk, [(STATE_FACE[k], STATE_HATCH.get(k), names[k]) for k in order[3:]], per_row=1)
    if not pending:
        led("H", "count-eligible copies of subset NLR_S02 (tree included)", D.s02_n, D.levp)'''),
    ('''; the tree of {pend} family copies is pending.\\n")''', '''{'; the tree of ' + str(pend) + ' family copies is pending' if pend else ''}.\\n")'''),
    ('''"Not assessed (tree pending)" = {pend} copies ({f['Gar']['pending']} Gar, {f['Mac']['pending']} Mac) of one phylogenetic subset whose tree is still being computed; none of them is on the LG12 row.''',
     '''{h_pend}'''),
    ('''    co = lambda k: f"{c[k][1]:.2f} ({c[k][0]} pairs)" if k in c else "not assessed"''',
     '''    co = lambda k: f"{c[k][1]:.2f} ({c[k][0]} pairs)" if k in c else "not assessed"
    h_pend = (f'"Not assessed (tree pending)" = {pend} copies ({f["Gar"]["pending"]} Gar, {f["Mac"]["pending"]} Mac) of one phylogenetic subset whose tree is still being computed; none of them is on the LG12 row.' if pend else
              f"The gene tree of subset NLR_S02 ({D.s02_n} count-eligible copies, none on the LG12 row) is included; every phylogenetic subset with a tree is counted.")'''),
    ('''    banner(fig, y3, 3, "Assignment stays open: most residual records lack an identified cause and one gene tree is pending")''',
     '''    banner(fig, y3, 3, "Assignment stays open: most residual records lack an identified cause" + (" and one gene tree is pending" if s02_state(D)[0] else ""))'''),
    ('''Script: `code_0.2.1\\\\figure\\\\fig_nlr_lg12_draft.py`''', '''Script: `E:\\\\_WL_NLR_HOGweave_EDF_2026-12-07\\\\code_0.2.1\\\\figure\\\\fig_nlr_lg12_draft.py` (2026-12-08: S02 state read from the levels table)'''),
]
for a, b in R:
    n = t.count(a)
    assert n == 1, (n, a[:80])
    t = t.replace(a, b)
open(p, "w", encoding="utf-8", newline="").write(t)
print("patched", len(R), "replacements")
