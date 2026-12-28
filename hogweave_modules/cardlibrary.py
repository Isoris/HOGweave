"""cardlibrary: one family locus card (familycard.py) per family, with an index page to search, filter and sort (28 Dec 2026, lane WL142).

  <out>/cards/<family>.png, .pdf     the cards
  <out>/tables/part_<i>of<n>_*.tsv   companion tables of a part; --index-only joins them to CARDS_COPIES / _LINKS / _AUDIT.tsv
  <out>/index.html                   works without a network; reads the pictures in cards/
A family whose card cannot be drawn is listed in the audit table and on the index page with the reason; it is never left out silently."""
import collections
import glob
import html
import json
import os
import re

from . import familycard as FC


def file_name(fam):
    return re.sub(r"[^A-Za-z0-9._-]", "_", fam)


def names(families):
    out, seen = {}, {}
    for f in families:
        n = file_name(f)
        if n.lower() in seen:
            raise FC.CardError("families %s and %s would have one file name" % (seen[n.lower()], f))
        seen[n.lower()] = out[f] = n
        seen[n.lower()] = f
    return out


def summary(copies, links, haps):
    """family -> counts shown on the index page"""
    out = collections.OrderedDict()
    for c in copies.values():
        r = out.setdefault(c["family"], dict(family=c["family"], copies=0, clusters=set(), low=0, readable=0, contigs=set(), links=0, supported=0, cs=[]))
        r["copies"] += 1
        r["cs"].append(c)
        r["contigs"].add(c["contig"])
        r[c["haplotype"]] = r.get(c["haplotype"], 0) + 1
        if c["cluster"]:
            r["clusters"].add(c["cluster"])
        if c["reading"] == "readable":
            r["readable"] += 1
            r["low"] += c["n_low"] > 0
    for l in links:
        r = out[copies[l["copy_a"]]["family"]]
        r["links"] += 1
        r["supported"] += l["support"] == "supported"
    for r in out.values():
        r["name"] = FC.common_name(r.pop("cs"))
        r["clusters"], r["contigs"] = len(r["clusters"]), len(r["contigs"])
        for h in haps:
            r.setdefault(h, 0)
        r["difference"] = r[haps[0]] - r[haps[1]] if len(haps) == 2 else ""
    return out


def parts(s):
    m = re.fullmatch(r"(\d+)/(\d+)", s)
    if not m or not 1 <= int(m[1]) <= int(m[2]):
        raise FC.CardError("--part must look like 1/2")
    return int(m[1]), int(m[2])


def run(a, tables):
    _, copies, links, haps, hc, dom, styles, comment, au = tables
    i, n = parts(a.part)
    fams = sorted({c["family"] for c in copies.values()})
    if a.families:
        want = [f for f in a.families.split(",") if f]
        miss = set(want) - set(fams)
        if miss:
            raise FC.CardError("family %s is not in the copies table" % sorted(miss)[0])
        fams = [f for f in fams if f in set(want)]
    fn = names(fams)
    meta = [m for m in FC.read_cards(a.cards, {c["family"] for c in copies.values()}) if m["family"] in set(fams)] if a.cards else []
    cd, td = os.path.join(a.out, "cards"), os.path.join(a.out, "tables")
    os.makedirs(cd, exist_ok=True)
    os.makedirs(td, exist_ok=True)
    if not a.index_only:
        rec, lk, audit = [], [], (list(au) if i == 1 else [])
        done = 0
        cards = {c["family"]: c for c in FC.build_cards(copies, links, haps, fams, None, a.run_gap)}
        for m in meta:
            for k in ("title", "explanation", "mark", "pin", "colour", "section", "section_explanation"):
                if m.get(k) and m["family"] in cards:
                    cards[m["family"]][k] = m[k]
        for f in fams[i - 1::n]:
            c = cards[f]
            try:
                w = min(183.0, max([120.0] + [FC.natural_width(dict(panels=[p]), 180.0) + 3 for p in c["panels"]]))
                pages = FC.draw_page([c], haps, hc, dom, styles, w, 1e4, a.run_gap)
                pg, d = pages[0]
                for k, x, y in pg.check():
                    audit.append(dict(family=f, check="text " + k, item=x, value=y, detail=""))
                FC.S.save(pg.fig, os.path.join(cd, fn[f]), dpi=a.dpi, formats=a.formats.split(","))
                FC.plt_close(pg)
                rec += d.rec
                lk += d.links
                audit += d.audit
                done += 1
            except (FC.CardError, ValueError) as e:
                audit.append(dict(family=f, check="CARD NOT DRAWN", item=type(e).__name__, value=str(e), detail=""))
        by = collections.defaultdict(list)
        for r in (r for r in lk if r["line"] != "not drawn"):
            by[r["copy_a"]].append("%s (%s)" % (r["copy_b"], r["line"]))
            by[r["copy_b"]].append("%s (%s)" % (r["copy_a"], r["line"]))
        for r in rec:
            r["links_drawn"] = "; ".join(by[r["copy_id"]])
        first = next(iter(copies.values()))
        extra = [k for k in first if k not in FC.COMPANION]
        b = os.path.join(td, "part_%dof%d_" % (i, n))
        FC.write(b + "COPIES.tsv", rec, FC.COMPANION + extra, comment)
        FC.write(b + "LINKS.tsv", lk, FC.LINKCOLS, comment)
        FC.write(b + "AUDIT.tsv", audit, FC.AUDITCOLS, comment)
        print("part %d/%d: %d cards drawn, %d not drawn, %d text problems" % (i, n, done, sum(x["check"] == "CARD NOT DRAWN" for x in audit), sum(x["check"].startswith("text ") for x in audit)))
    if n == 1 or a.index_only:
        index(a, copies, links, haps, hc, fams, fn, comment, cd, td)
    return 0


def index(a, copies, links, haps, hc, fams, fn, comment, cd, td):
    sizes = {re.search(r"of(\d+)_", os.path.basename(p))[1] for p in glob.glob(os.path.join(td, "part_*_COPIES.tsv"))}
    if len(sizes) != 1:
        raise FC.CardError("tables/ holds parts of different runs (%s); use a new --out folder" % (", ".join(sorted(sizes)) or "none"))
    n = int(sizes.pop())
    joined = {}
    for t in ("COPIES", "LINKS", "AUDIT"):
        rows, cols = [], None
        for i in range(1, n + 1):
            p = os.path.join(td, "part_%dof%d_%s.tsv" % (i, n, t))
            if not os.path.isfile(p):
                raise FC.CardError("part %d/%d is missing; run it before --index-only" % (i, n))
            cols, r = FC._rows(p)
            rows += r
        FC.write(os.path.join(a.out, "CARDS_%s.tsv" % t), rows, cols, comment)
        joined[t] = rows
    bad = {r["family"]: r["value"] for r in joined["AUDIT"] if r["check"] == "CARD NOT DRAWN"}
    want = set(fams) - set(bad)
    drawn = collections.Counter(r["copy_id"] for r in joined["COPIES"])
    lost = [c for c in copies if copies[c]["family"] in want and drawn[c] != 1]
    if lost:
        raise FC.CardError("%d copies are not in the companion table exactly once, first %s" % (len(lost), lost[0]))
    feat, fcols = {}, []
    if a.features:
        fc, rows = FC._rows(a.features)
        FC._need(fc, ["family"], "features")
        fcols = [c for c in fc if c != "family"]
        for r in rows:
            if r["family"] in feat:
                raise FC.CardError("features: family %s occurs twice" % r["family"])
            feat[r["family"]] = r
    S = summary(copies, links, haps)
    base = ["family", "name"] + haps + (["difference"] if len(haps) == 2 else []) + ["clusters", "links", "supported", "readable", "low"]
    data = []
    for f in fams:
        r = S[f]
        d = [r[c] for c in base]
        for c in fcols:
            v = feat.get(f, {}).get(c, "")
            try:
                d.append(float(v))
            except ValueError:
                d.append(v)
        data.append(d + [fn[f] if f in want else "", bad.get(f, "")])
    label = dict(family="family", name="most frequent name", links="links", supported="supported links", readable="copies read in the cohort", low="copies low in some samples", difference="%s − %s" % (haps[0], haps[1]) if len(haps) == 2 else "")
    heads = [label.get(c, c.replace("_", " ")) for c in base + fcols]
    page = TEMPLATE.replace("@@TITLE@@", html.escape(a.title)).replace("@@DATA@@", json.dumps(data, ensure_ascii=False).replace("</", "<\\/")).replace("@@HEADS@@", json.dumps(heads, ensure_ascii=False)).replace("@@PDF@@", "true" if "pdf" in a.formats else "false").replace(
        "@@HAPS@@", json.dumps([[h, hc[h]] for h in haps]))
    with open(os.path.join(a.out, "index.html"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(page)
    print("index: %d families, %d cards, %d not drawn" % (len(fams), len(want), len(bad)))


TEMPLATE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>@@TITLE@@</title>
<style>
body{font:15px/1.45 Arial,Helvetica,sans-serif;color:#17252D;margin:0;background:#fff}
header{padding:18px 24px 10px;border-bottom:1px solid #c9d0d5;position:sticky;top:0;background:#fff;z-index:2}
h1{font-size:20px;margin:0 0 10px}
.bar{display:flex;flex-wrap:wrap;gap:8px 14px;align-items:center}
input,select,button{font:inherit;color:inherit;padding:5px 8px;border:1px solid #9aa5ae;border-radius:4px;background:#fff}
input[type=search]{width:260px} input[type=number]{width:80px}
label{color:#54636c} #n{font-weight:bold}
main{padding:14px 24px;display:grid;grid-template-columns:repeat(auto-fill,minmax(min(620px,100%),1fr));gap:18px}
article{border:1px solid #dfe4e8;border-radius:6px;padding:10px 12px;min-width:0}
article img{max-width:100%;height:auto;display:block}
article h2{font-size:15px;margin:0 0 2px} article p{margin:0 0 8px;color:#54636c;font-size:13px}
article a{color:#1c5796} #more{margin:0 24px 30px}
</style></head><body>
<header><h1>@@TITLE@@</h1><div class="bar">
<input type="search" id="q" placeholder="family or name" aria-label="family or name">
<label>sort by <select id="s"></select></label><button id="d" type="button">high first</button>
<label>only where <select id="f"></select> ≥ <input type="number" id="m" step="any" aria-label="minimum"></label>
<span><span id="n"></span> families</span></div></header>
<main id="g"></main><button id="more" type="button">show more</button>
<script>
const H=@@HEADS@@,D=@@DATA@@,PDF=@@PDF@@,N=H.length,$=i=>document.getElementById(i);let up=false,shown=30,cur=[];
H.forEach((h,i)=>{$('s').add(new Option(h,i));if(D.some(r=>typeof r[i]==='number'))$('f').add(new Option(h,i))});
const e=t=>{const x=document.createElement('span');x.textContent=t;return x.innerHTML};
const v=x=>typeof x==='number'?(Number.isInteger(x)?x:+x.toPrecision(3)):x;
function draw(){const g=$('g');g.innerHTML=cur.slice(0,shown).map(r=>{const k=+$('s').value,j=+$('f').value,L=[k,j].filter((x,i,a)=>x>1&&a.indexOf(x)===i&&r[x]!=='').map(x=>e(H[x])+': '+e(String(v(r[x])))).join(' · ');
return '<article><h2>'+e(r[0])+' · '+e(r[1])+'</h2><p>'+L+(r[N]&&PDF?(L?' · ':'')+'<a href="cards/'+encodeURIComponent(r[N])+'.pdf">PDF</a>':'')+'</p>'+(r[N]?'<img loading="lazy" src="cards/'+encodeURIComponent(r[N])+'.png" alt="Locus card of family '+e(r[0])+'">':'<p>Card not drawn: '+e(r[N+1])+'</p>')+'</article>'}).join('');$('more').hidden=cur.length<=shown}
function go(){const q=$('q').value.toLowerCase().split(/\\s+/).filter(Boolean),k=+$('s').value,j=+$('f').value,m=$('m').value;shown=30;
cur=D.filter(r=>q.every(w=>(r[0]+' '+r[1]).toLowerCase().includes(w))&&(m===''||(typeof r[j]==='number'&&r[j]>=+m)));
cur.sort((a,b)=>{const x=a[k],y=b[k],nx=typeof x==='number',ny=typeof y==='number';if(nx!==ny)return nx?-1:1;const c=nx?x-y:String(x).localeCompare(String(y));return (up?c:-c)||a[0].localeCompare(b[0])});
$('n').textContent=cur.length;$('d').textContent=up?'low first':'high first';draw()}
['q','s','f','m'].forEach(i=>$(i).addEventListener('input',go));$('d').onclick=()=>{up=!up;go()};$('more').onclick=()=>{shown+=30;draw()};up=true;go();
</script></body></html>
"""
