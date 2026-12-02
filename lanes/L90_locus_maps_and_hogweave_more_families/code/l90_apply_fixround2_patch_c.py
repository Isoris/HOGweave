"""Lane L90, fix round 2, third small patch. Cause found for the title that ran under the stamp (MYG_P01_b, and the long class names
of 21 orthogroup-layer pages before): the renderer's line wrap measures a title line in regular weight and draws it in bold, so a
line can be wider than measured {renderer behaviour, fc10 not edited}. Here the wrap function is replaced at run time by one that
measures title lines in bold. Also: the note of a re-titled page is given in two parts (the renderer wraps between parts only)."""
import os
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "l90_locus_maps_record.py"); t = open(p, encoding="utf-8").read()


def rep(a, b):
    global t
    assert t.count(a) == 1, (t.count(a), a[:70]); t = t.replace(a, b)


rep("M.legend = _legend\n", '''M.legend = _legend
def _wrap_bold(P, parts, width, sep="  \\u00b7  ", fontsize=M.FS):
    """as fc10.render._wrap, but a title line (font size FS + 1) is measured in bold, as it is drawn"""
    kw = dict(fontweight="bold") if abs(fontsize - (M.FS + 1)) < 1e-9 else {}
    lines = []; cur = ""
    for s in parts:
        cand = (cur + sep + s) if cur else s
        t_ = P.t(0, 0, cand, fontsize=fontsize, **kw); w = P.wmm(t_); t_.remove()
        if w <= width or not cur:
            cur = cand
        else:
            lines.append(cur); cur = s
    if cur:
        lines.append(cur)
    return lines
M._wrap = _wrap_bold
''')
rep('''        tf = f"{over[0]}, locus map {pid.split('_')[1]}"; sub = [over[1]] + sub''',
    '''        tf = f"{over[0]}, locus map {pid.split('_')[1]}"; sub = [x_ + (":" if i_ == 0 and ": " in over[1] else "") for i_, x_ in enumerate(over[1].split(": ", 1))] + sub''')
open(p, "w", encoding="utf-8").write(t); print("patched")
