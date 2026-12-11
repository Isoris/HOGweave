"""hogweave plot: figures drawn from HOGweave tables in the house style (lane WL121, 9 Dec 2026; PROPOSAL, not released).

  hogweave plot locusmap   --spec page.json --out <base> [--dpi 1200]
        locus map page (tracks, gene boxes, links from a link table with evidence, cluster outlines, zones, SD / gap marks,
        group labels, strips, insets, value tracks); writes <base>.png, .pdf, _VALUES_SHOWN.tsv, _AUDIT.tsv
  hogweave plot alluvial   --members members.tsv --title "..." --out <base> [--gar-locus LG02 --gar-span 2.65 ...]
        members in genomic order against their tree groups (one cluster pair)
  hogweave plot arraypath  --loci L.tsv --paths P.tsv --copies C.tsv --metrics metrics.json --out <base> [--elements E.tsv]
        class paths of tandem arrays + path distance + per-copy metric violins
  hogweave plot check-links --links links.tsv
        only the evidence check of a link table (identifier / name / symbol links are refused)

matplotlib and numpy are needed by the drawing commands only (the portable layer still loads without them).
Genes are never matched by name, symbol or identifier: see hogweave_modules/locusmap.py."""
import json
import os

from . import maturity as MT
from . import contract as K

NAME = "hogweave.plot"
VERSION = "0.1.0.dev0"            # PROPOSAL of lane WL121; not released
CONTRACT = K.CONTRACT
LEVELS_WRITTEN = []               # figures only; no contract feature is written


def _gate(a):
    K.memory_gate(a.min_free_mb)


def cmd_locusmap(a):
    from . import locusmap as LM
    MT.announce("plot", "locusmap")
    _gate(a)
    spec = LM.load_spec(a.spec)
    res = LM.render_page(spec, a.out, base_dir=os.path.dirname(os.path.abspath(a.spec)), dpi=a.dpi)
    for f in res["files"]:
        print("written", f)
    for r in res["audit"]:
        print("audit\t%s\t%s\t%s\t%s\t%s" % (r.get("panel", ""), r["check"], r["item"], r["value"], r["detail"]))
    return 0


def cmd_check_links(a):
    from . import locusmap as LM
    rows = LM.check_links(LM.read_table(a.links))
    kinds = {}
    for r in rows:
        kinds[r["evidence_kind"]] = kinds.get(r["evidence_kind"], 0) + 1
    for k, n in sorted(kinds.items()):
        print("%s\t%d\t%s" % (k, n, LM.LINK_EVIDENCE_KINDS[k]))
    return 0


def cmd_alluvial(a):
    from . import locusmap as LM, alluvial as AL, figstyle as S
    MT.announce("plot", "alluvial")
    _gate(a)
    S.setup()
    members = LM.read_table(a.members)
    W, h = 90.0, a.height
    KEY_H = 5 * 2.7 + 1.0
    fig = S.new_figure(W, AL.HEAD + h + 6.0 + KEY_H)
    hd = {}
    if a.gar_locus:
        hd["Gar"] = (a.gar_locus, a.gar_span)
    if a.mac_locus:
        hd["Mac"] = (a.mac_locus, a.mac_span)
    res = AL.draw_alluvial(fig, 4.0, 1.0, W - 6.0, h, members, a.title, header=hd, reverse=a.reverse if a.reverse != "auto" else "auto")
    AL.draw_key(fig, 4.0, 1.0 + AL.HEAD + h + 5.0, line_mm=2.7)
    files = S.save(fig, a.out, dpi=a.dpi)
    files.append(LM.write_table(a.out + "_VALUES_SHOWN.tsv", res["shown"], ["haplotype", "member", "rank_drawn", "group", "state"],
                                ["alluvial %s; Spearman of group positions %.3f on %d shared groups; Mac drawn reversed: %s" % (AL.VERSION, res["spearman"], res["n_shared_for_rho"], res["reversed"])]))
    audit = [dict(item="member outside the trees: strip tick drawn, no line", haplotype=r["haplotype"], member=r["member"], value=r["group"] or "(empty)")
             for r in res["shown"] if r["state"] == "notree"]
    audit.append(dict(item="Spearman of group positions computed on shared groups only", haplotype="both", member="",
                      value="%d shared of %d groups" % (res["n_shared_for_rho"], res["n"]["groups"])))
    files.append(LM.write_table(a.out + "_AUDIT.tsv", audit, ["item", "haplotype", "member", "value"], ["alluvial %s: what was not drawn, and why" % AL.VERSION]))
    for f in files:
        print("written", f)
    print("groups", res["n"], "percent equal %.1f" % res["pct_equal"])
    return 0


def cmd_arraypath(a):
    from . import locusmap as LM, arraypath as AP
    MT.announce("plot", "arraypath")
    _gate(a)
    with open(a.metrics, encoding="utf-8") as fh:
        metrics = json.load(fh)
    res = AP.render_page(LM.read_table(a.loci), LM.read_table(a.paths), LM.read_table(a.copies), metrics, a.out,
                         elements=LM.read_table(a.elements) if a.elements else None, title_banner=a.banner or None, dpi=a.dpi)
    for f in res["files"]:
        print("written", f)
    return 0


def add_subparser(subparsers):
    p = subparsers.add_parser("plot", help="locus maps, alluvials, array class paths (house style, tables in, figures out)")
    sub = p.add_subparsers(dest="plot_command")
    m = sub.add_parser("locusmap", help="locus map page from a JSON spec and TSV tables")
    m.add_argument("--spec", required=True)
    m.add_argument("--out", required=True, help="output base path (no extension)")
    m.add_argument("--dpi", type=int, default=None)
    m.add_argument("--min-free-mb", type=float, default=1200)
    m.set_defaults(func=cmd_locusmap)
    c = sub.add_parser("check-links", help="evidence check of a link table")
    c.add_argument("--links", required=True)
    c.set_defaults(func=cmd_check_links)
    al = sub.add_parser("alluvial", help="alluvial of one cluster pair")
    al.add_argument("--members", required=True, help="haplotype, rank or start0, group [, copy_id]")
    al.add_argument("--title", required=True)
    al.add_argument("--out", required=True)
    al.add_argument("--height", type=float, default=56.0)
    al.add_argument("--reverse", default="auto", choices=["auto", "yes", "no"])
    al.add_argument("--gar-locus", default="")
    al.add_argument("--gar-span", type=float, default=0.0)
    al.add_argument("--mac-locus", default="")
    al.add_argument("--mac-span", type=float, default=0.0)
    al.add_argument("--dpi", type=int, default=1200)
    al.add_argument("--min-free-mb", type=float, default=1200)
    al.set_defaults(func=cmd_alluvial)
    ap = sub.add_parser("arraypath", help="class paths of tandem arrays and per-copy metric violins")
    for k in ("loci", "paths", "copies", "metrics", "out"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--elements", default="")
    ap.add_argument("--banner", default="")
    ap.add_argument("--dpi", type=int, default=1200)
    ap.add_argument("--min-free-mb", type=float, default=1200)
    ap.set_defaults(func=cmd_arraypath)
    p.set_defaults(func=lambda a: (p.print_help() or 2))
    return p


def selftest():
    """planted checks without project data and without matplotlib: the link evidence guard and the track geometry"""
    from .plugin import check_row
    from . import locusmap as LM
    k = "external known answer"
    base = dict(link_id="L1", link_type="one_to_one_supported", evidence_kind="protein_one_to_one_synteny", evidence="OrthoFinder single-copy pair, W5 supported", evidence_source="planted_pairs.tsv",
                a_haplotype="Gar", a_contig="c1", a_start0="10", a_end="20", b_haplotype="Mac", b_contig="c2", b_start0="30", b_end="40")
    out = [check_row("link guard: a sequence-evidence link passes (planted)", k, 1, len(LM.check_links([dict(base)])))]
    for name, bad in (("identifier link type", dict(base, link_type="same_identifier")), ("lift-over id evidence", dict(base, evidence="same LiftOn id")),
                      ("unknown evidence kind", dict(base, evidence_kind="gene_name")), ("symbol category", dict(base, category="same symbol")),
                      ("gene_id join", dict(base, evidence="joined on gene_id")), ("same_gene type", dict(base, link_type="same_gene")),
                      ("no evidence source", dict(base, evidence_source="")), ("name in an extra column", dict(base, notes="joined by gene name"))):
        try:
            LM.check_links([bad])
            got = "accepted"
        except LM.LinkEvidenceError:
            got = "refused"
        out.append(check_row("link guard: %s is refused (planted)" % name, k, "refused", got))
    g = LM.TrackGeom(dict(track_id="t", haplotype="Mac", contig="c", start0=0, end=1000, reversed="yes"), 10.0, 110.0, 0.0)
    out.append(check_row("track geometry: a reversed track maps its start to the right edge (planted)", k, 110.0, g.x(0)))
    out.append(check_row("track geometry: midpoint in the middle (planted)", k, 60.0, g.x(500)))
    return out
