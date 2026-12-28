"""hogweave plot: figures drawn from HOGweave tables in the house style (lane WL121, 9 Dec 2026; PROPOSAL, not released).

  hogweave plot locusmap   --spec page.json --out <base> [--dpi 1200]
        locus map page (tracks, gene boxes, links from a link table with evidence, cluster outlines, zones, SD / gap marks,
        group labels, strips, insets, value tracks); writes <base>.png, .pdf, _VALUES_SHOWN.tsv, _AUDIT.tsv
  hogweave plot alluvial   --members members.tsv --title "..." --out <base> [--gar-locus LG02 --gar-span 2.65 ...]
        members in genomic order against their tree groups (one cluster pair)
  hogweave plot arraypath  --loci L.tsv --paths P.tsv --copies C.tsv --metrics metrics.json --out <base> [--elements E.tsv]
        class paths of tandem arrays + path distance + per-copy metric violins
  hogweave plot tiptracks  --leaves B4_figure_leaves.tsv --nodes B4_figure_nodes.tsv --tree-id T --architecture architecture.tsv
                           --instances domain_instance.tsv --call-basis B --set copies.tsv --set-label "..." --out <base>
        clade of a stored gene tree with observed tracks at its leaves: tree group, declared set, domains (ArchWeave domain atlas)
  hogweave plot familycard --copies C.tsv [--links L.tsv --domains D.tsv --styles S.tsv --cards K.tsv --families A,B] --out <base>
        family locus cards on pages of 183 mm: copies of every haplotype at true position, ancestral groups, links, cohort dosage, domains
  hogweave plot cardlibrary --copies C.tsv [...same tables... --features F.tsv] --out DIR [--part 1/2]
  hogweave plot cardpatterns --copies C.tsv [--links L.tsv] --out DIR
  hogweave plot cardrecords --copies C.tsv --dataset D.json [--links L.tsv --domains D.tsv --patterns DIR --cards-dir DIR] --out DIR
        one card per family of the copies table, with an index page (search, filter, sort) and the companion tables
  hogweave plot clusterlayers --values V.tsv --layers L.tsv --rank LAYER,... --out <base>
        many measurements of many gene clusters on one page: classes per group, rank correlations of the layers, highest and chosen clusters with every value
  hogweave plot locuspage | treeprofile --spec PAGE.json --out <base>
  hogweave plot copydifference --families F.tsv --a NAME=COLOUR --b NAME=COLOUR --out <base>
        where the copy-number differences of gene families between two genomes lie: inside the matched cluster or elsewhere
  hogweave plot check-links --links links.tsv --registry evidence_registry.tsv
        only the provenance check of a link table (registered run, md5, kind of the run, ends equal to the source row)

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
    w = []
    rows = LM.check_links(LM.read_table(a.links), registry=a.registry, warnings=w)
    for r in w:
        print("warning\t%s\t%s\t%s" % (r["item"], r["value"], r["detail"]))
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


def _per_hap(items):
    bad = [x for x in items if "=" not in x]
    if bad:
        raise SystemExit("write <haplotype>=<file>: %s" % bad)
    return dict(x.split("=", 1) for x in items)


def cmd_tiptracks(a):
    from . import locusmap as LM, tiptracks as TT
    MT.announce("plot", "tiptracks")
    _gate(a)
    res = TT.render(a.leaves, a.nodes, a.tree_id, a.architecture, a.instances, a.call_basis, [r[a.set_column] for r in LM.read_table(a.set)], a.set_label, a.out, share=a.share,
                    root_edge=tuple(int(x) for x in a.root_edge.split(",")) if a.root_edge else None, dpi=a.dpi, row_mm=a.row_mm,
                    tree_proteins=_per_hap(a.tree_proteins), searched_proteins=_per_hap(a.searched_proteins), guard=a.guard_config)
    for f in res["files"]:
        print("written", f)
    print("shown", res["n"])
    print("guard:", res["mark"])
    return 0


def _card_tables(a):
    from . import familycard as FC
    copies = FC.read_copies(a.copies)
    links, left = FC.read_links(a.links, copies) if a.links else ([], {})
    haps = [h for h in a.haplotypes.split(",") if h] or sorted({c["haplotype"] for c in copies.values()})
    miss = {c["haplotype"] for c in copies.values()} - set(haps)
    if miss:
        raise SystemExit("--haplotypes: %s of the copies table is not in the list" % sorted(miss)[0])
    if len(haps) > len(FC.HAP_COLOURS) and not a.colours:
        raise SystemExit("more than %d haplotypes: give --colours" % len(FC.HAP_COLOURS))
    col = a.colours.split(",") if a.colours else FC.HAP_COLOURS
    if len(col) < len(haps):
        raise SystemExit("--colours: fewer colours than haplotypes")
    dom = FC.read_domains(a.domains, copies) if a.domains else {}
    styles = FC.read_styles(a.styles) if a.styles else {}
    comment = ["hogweave plot %s %s [EXPERIMENTAL]" % (a.plot_command, FC.VERSION), "copies and links joined by copy_id only; start0 / end 0-based half-open; an empty dosage is not measured, never 0",
               "a copy without a link is not evidence of a loss; a low call is not a missing copy"]
    for k in ("copies", "links", "domains", "styles", "cards", "features"):
        if getattr(a, k, None):
            comment.append("%s %s md5 %s" % (k, os.path.basename(getattr(a, k)), _md5(getattr(a, k))))
    au = [dict(family="", check="link not used", item=k, value=n, detail="") for k, n in sorted(left.items())]
    return FC, copies, links, haps, dict(zip(haps, col)), dom, styles, comment, au


def _unused(left):
    out = ["%d links not used: %s" % (n, k) for k, n in sorted(left.items())]
    for x in out:
        print(x)
    return out


def _md5(p):
    import hashlib
    with open(p, "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


def cmd_familycard(a):
    MT.announce("plot", "familycard")
    _gate(a)
    from . import familycard as FC
    try:
        FC, copies, links, haps, hc, dom, styles, comment, au = _card_tables(a)
        cards = FC.build_cards(copies, links, haps, [f for f in a.families.split(",") if f], FC.read_cards(a.cards, {c["family"] for c in copies.values()}) if a.cards else None, a.run_gap)
        if len(cards) > 60:
            raise SystemExit("%d families on pages: name them with --families or --cards, or use cardlibrary" % len(cards))
        pages = FC.draw_page(cards, haps, hc, dom, styles, a.width, a.max_height, a.run_gap)
        pages[0][1].audit[:0] = au
        res = FC.finish(pages, a.out, a.dpi, a.formats.split(","), comment)
    except FC.CardError as e:
        raise SystemExit("REFUSED: %s" % e)
    for f in res["files"]:
        print("written", f)
    print("%d families, %d copies, %d links drawn, %d not drawn (see _LINKS.tsv); text problems %d" % (len(cards), len(res["copies"]), sum(r["line"] != "not drawn" for r in res["links"]), sum(r["line"] == "not drawn" for r in res["links"]), len(res["problems"])))
    return 0


def cmd_clusterlayers(a):
    MT.announce("plot", "clusterlayers")
    _gate(a)
    from . import clusterlayers as LY, familycard as FC
    try:
        files, units, layers, audit = LY.run(a)
    except (LY.LayerError, FC.CardError) as e:
        raise SystemExit("REFUSED: %s" % e)
    for f in files:
        print("written", f)
    print("%d clusters, %d layers; text problems %d" % (len(units), len(layers), len(audit)))
    return 0


def cmd_copydifference(a):
    MT.announce("plot", "copydifference")
    _gate(a)
    from . import copydifference as CD, familycard as FC
    try:
        files, D, P, tests, audit = CD.run(a)
    except (CD.DifferenceError, FC.CardError) as e:
        raise SystemExit("REFUSED: %s" % e)
    for f in files:
        print("written", f)
    print("%d families, %d numbered; text problems %d" % (len(D), len(P), sum(x["check"].startswith(("text", "overlap", "outside")) for x in audit)))
    return 0


def cmd_locuspage(a):
    MT.announce("plot", "locuspage")
    _gate(a)
    from . import familycard as FC, locuspage as LP
    try:
        files, d, C, links, audit = LP.run(a)
    except (LP.LocusError, FC.CardError) as e:
        raise SystemExit("REFUSED: %s" % e)
    for f in files:
        print("written", f)
    print("%d copies, %d groups on both tracks, %d links; text problems %d" % (len(C), len(d["G"]), len(links), sum(x["check"].startswith(("text", "overlap", "outside")) for x in audit)))
    return 0


def cmd_treeprofile(a):
    MT.announce("plot", "treeprofile")
    _gate(a)
    from . import familycard as FC, treeprofile as TP
    try:
        files, d, tips, audit = TP.run(a)
    except (TP.ProfileError, FC.CardError) as e:
        raise SystemExit("REFUSED: %s" % e)
    for f in files:
        print("written", f)
    print("%d leaves, %d variants; text problems %d" % (len(tips), len(d["vs"]), sum(x["check"].startswith(("text", "overlap", "outside")) for x in audit)))
    return 0


def cmd_cardlibrary(a):
    MT.announce("plot", "cardlibrary")
    _gate(a)
    from . import cardlibrary as CL, familycard as FC
    try:
        return CL.run(a, _card_tables(a))
    except FC.CardError as e:
        raise SystemExit("REFUSED: %s" % e)


def cmd_cardpatterns(a):
    MT.announce("plot", "cardpatterns")
    from . import cardpatterns as CP, familycard as FC
    try:
        copies = FC.read_copies(a.copies)
        links, left = FC.read_links(a.links, copies) if a.links else ([], {})
        r = CP.run(copies, links, a.out, _unused(left) + ["hogweave plot cardpatterns %s [EXPERIMENTAL]" % CP.VERSION] + ["%s %s md5 %s" % (k, os.path.basename(v), _md5(v)) for k, v in (("copies", a.copies), ("links", a.links)) if v], a.min_low, a.draws, a.seed, a.fdr)
    except FC.CardError as e:
        raise SystemExit("REFUSED: %s" % e)
    for f in r["files"]:
        print("written", f)
    n = lambda rows: (sum(x["state"] == "TESTED" for x in rows), sum(x["q"] is not None and x["q"] <= a.fdr for x in rows), len(rows))
    print("clusters x patterns: %d tested, %d with q <= FDR, of %d rows" % n(r["C"]))
    print("cluster pairs: %d tested, %d with q <= FDR, of %d rows" % n(r["P"]))
    return 0


def cmd_cardrecords(a):
    MT.announce("plot", "cardrecords")
    import json
    from . import cardrecords as CR, familycard as FC
    try:
        copies = FC.read_copies(a.copies)
        links, left = FC.read_links(a.links, copies) if a.links else ([], {})
        _unused(left)
        dom = FC.read_domains(a.domains, copies) if a.domains else {}
        with open(a.dataset, encoding="utf-8") as fh:
            tables = json.load(fh).get("tables", [])
        fams = [f for f in a.families.split(",") if f]
        miss = set(fams) - {c["family"] for c in copies.values()}
        if miss:
            raise FC.CardError("family %s is not in the copies table" % sorted(miss)[0])
        n = CR.run(copies, links, dom, a.dataset, a.out, a.patterns, a.cards_dir, tables, [a.copies, a.links, a.domains], fams, left)
    except FC.CardError as e:
        raise SystemExit("REFUSED: %s" % e)
    print("; ".join("%s %d" % (k, v) for k, v in n.items()))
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
    c.add_argument("--registry", required=True, help="evidence registry TSV (run_id, path, md5, evidence_kinds, layout, source columns)")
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
    tt = sub.add_parser("tiptracks", help="clade of a stored gene tree with observed tracks at its leaves")
    for k in ("leaves", "nodes", "tree-id", "architecture", "instances", "call-basis", "set", "set-label", "out"):
        tt.add_argument("--" + k, required=True)
    tt.add_argument("--set-column", default="copy_id", help="column of --set that holds the full copy id (<Hap>:<gene copy>)")
    tt.add_argument("--share", type=float, default=0.85, help="displayed clade = smallest clade with at least this share of the set")
    tt.add_argument("--root-edge", default="", help="parent,child node index: display root on this branch (default: root as stored)")
    tt.add_argument("--row-mm", type=float, default=2.45)
    tt.add_argument("--tree-proteins", nargs="*", default=[], metavar="HAP=FASTA", help="proteins of the tree; with --searched-proteins a leaf whose domain search read another protein is marked")
    tt.add_argument("--searched-proteins", nargs="*", default=[], metavar="HAP=FASTA", help="proteins that the domain search read (ids as in seq_id of the architecture table)")
    tt.add_argument("--guard-config", default="", help="weave_guard.json of the identity guard, or none; default: WEAVE_GUARD_CONFIG, or the file above the working or output folder")
    tt.add_argument("--dpi", type=int, default=1200)
    tt.add_argument("--min-free-mb", type=float, default=1200)
    tt.set_defaults(func=cmd_tiptracks, guarded_by_step=True)          # asks the guard itself (weaveguard.Page)
    for name, fn, hlp in (("familycard", cmd_familycard, "family locus cards packed on pages"), ("cardlibrary", cmd_cardlibrary, "one family locus card per family, with an index page")):
        fc = sub.add_parser(name, help=hlp)
        fc.add_argument("--copies", required=True, help="copy_id, family, haplotype, contig, start0, end, strand [, group, cluster, description, reading, dosage_median, n_low, n_samples]")
        fc.add_argument("--links", default="", help="copy_a, copy_b, support (supported | unsupported) [, grade]")
        fc.add_argument("--domains", default="", help="copy_id, protein_length, accession, start, end [, name]")
        fc.add_argument("--styles", default="", help="accession, name [, colour] of the domains")
        fc.add_argument("--cards", default="", help="family [, title, explanation, pin, colour, section, section_explanation]")
        fc.add_argument("--families", default="", help="comma-separated family ids (default: every family of --cards or --copies)")
        fc.add_argument("--haplotypes", default="", help="comma-separated order of the tracks (default: alphabetical)")
        fc.add_argument("--colours", default="", help="comma-separated colours of the haplotypes")
        fc.add_argument("--run-gap", type=int, default=500000, help="neighbours within this distance form one dashed track of a haplotype without a cluster (bp)")
        fc.add_argument("--dpi", type=int, default=600 if name == "familycard" else 220)
        fc.add_argument("--formats", default="png,pdf")
        fc.add_argument("--min-free-mb", type=float, default=600)
        fc.add_argument("--out", required=True, help="output base path (familycard) or folder (cardlibrary)")
        if name == "familycard":
            fc.add_argument("--width", type=float, default=183.0)
            fc.add_argument("--max-height", type=float, default=247.0)
        else:
            fc.add_argument("--features", default="", help="table with a column family; its other columns are shown and can be sorted on the index page")
            fc.add_argument("--title", default="Family locus cards")
            fc.add_argument("--part", default="1/1", help="i/n: draw every n-th family from the i-th; run the parts side by side, then once more with --index-only")
            fc.add_argument("--index-only", action="store_true")
        fc.set_defaults(func=fn)
    ly = sub.add_parser("clusterlayers", help="many measurements of many gene clusters on one page")
    ly.add_argument("--values", required=True, help="unit_id, one column per layer [, <layer>_state, group column]; empty = not measurable")
    ly.add_argument("--layers", required=True, help="layer, limits (separated by |; class limits of a number, or the categories) [, code, words, group, type (number | category | ordered = categories with an order, lowest first), labels, colours, decimals, in_rows, short (text of a category in panel C)]")
    ly.add_argument("--labels", default="", help="unit_id [, label, place, pin, colour, note]; a note is printed under panel C (see nameweave family-label)")
    ly.add_argument("--checks", default="", help="panel D: code of a layer, words, confirmed, calls [, control = share confirmed in a control, 0 to 1]")
    ly.add_argument("--group-column", default="", help="column of --values with the group of a cluster")
    ly.add_argument("--last-group", default="", help="groups drawn last, separated by |")
    ly.add_argument("--rename", action="append", default=[], metavar="GROUP=TEXT", help="shorter name of a group")
    ly.add_argument("--rank", required=True, help="layers that rank panel C, comma-separated")
    ly.add_argument("--at-least", action="append", default=[], metavar="LAYER=NUMBER")
    ly.add_argument("--top", type=int, default=18)
    ly.add_argument("--chosen", default="", help="unit_ids shown below the ranked clusters, comma-separated")
    ly.add_argument("--certain", default="measured", help="states that need no mark, comma-separated")
    ly.add_argument("--mark-words", default="less certain value")
    ly.add_argument("--unit-word", default="cluster")
    ly.add_argument("--units-word", default="clusters")
    ly.add_argument("--title", default="")
    ly.add_argument("--rows-title", default="")
    ly.add_argument("--chosen-title", default="Chosen clusters")
    ly.add_argument("--dpi", type=int, default=600)
    ly.add_argument("--formats", default="png,pdf")
    ly.add_argument("--min-free-mb", type=float, default=600)
    ly.add_argument("--out", required=True, help="output base path")
    ly.set_defaults(func=cmd_clusterlayers)
    for nm, what, fn in (("locuspage", "one gene-family locus in two genomes at true scale, with groups, links and categories of every copy", cmd_locuspage),
                         ("treeprofile", "a gene tree with the substitutions of every protein and the variants of a cohort below its leaves", cmd_treeprofile)):
        q = sub.add_parser(nm, help=what)
        q.add_argument("--spec", required=True, help="page spec (JSON); its fields stand at the top of hogweave_modules/%s.py" % nm)
        q.add_argument("--dpi", type=int, default=600)
        q.add_argument("--formats", default="png,pdf")
        q.add_argument("--min-free-mb", type=float, default=600)
        q.add_argument("--out", required=True, help="output base path")
        q.set_defaults(func=fn)
    cd = sub.add_parser("copydifference", help="where the copy-number differences of gene families between two genomes lie")
    cd.add_argument("--families", required=True, help="family, inside_a, inside_b, elsewhere_a, elsewhere_b (copies inside the matched cluster of the family and elsewhere) [, label, colour, numbered (yes, or the number itself), columns for --split and --compare]; empty = not counted")
    cd.add_argument("--a", required=True, metavar="NAME[=COLOUR]", help="first genome")
    cd.add_argument("--b", required=True, metavar="NAME[=COLOUR]", help="second genome")
    cd.add_argument("--least", type=int, default=6, help="summed difference from which a family stands in panel B")
    cd.add_argument("--min-copies", type=int, default=6, help="copies in both genomes together from which a family stands in panel C")
    cd.add_argument("--split", default="", metavar="COLUMN[=TEXT]", help="panel E: a count per family; 0 against 1 or more")
    cd.add_argument("--split-title", default="")
    cd.add_argument("--compare", default="", metavar="COLUMN[=TEXT]", help="panel F: a number per family; empty = not in the panel")
    cd.add_argument("--compare-title", default="")
    cd.add_argument("--title", default="")
    cd.add_argument("--family-word", default="family")
    cd.add_argument("--families-word", default="families")
    cd.add_argument("--dpi", type=int, default=600)
    cd.add_argument("--formats", default="png,pdf")
    cd.add_argument("--min-free-mb", type=float, default=600)
    cd.add_argument("--out", required=True, help="output base path")
    cd.set_defaults(func=cmd_copydifference)
    cp = sub.add_parser("cardpatterns", help="tested patterns of the family cards: neighbours of one group, strand runs, low copies, kept order")
    cp.add_argument("--copies", required=True, help="copies table of familycard")
    cp.add_argument("--links", default="", help="links table of familycard")
    cp.add_argument("--out", required=True, help="output folder")
    cp.add_argument("--min-low", type=int, default=3, help="a copy counts as low when it is low in at least this many samples")
    cp.add_argument("--draws", type=int, default=10000)
    cp.add_argument("--seed", type=int, default=1)
    cp.add_argument("--fdr", type=float, default=0.05)
    cp.set_defaults(func=cmd_cardpatterns)
    cr = sub.add_parser("cardrecords", help="the family cards as records (CARDS.jsonl, HEADER.json) for a knowledge store")
    cr.add_argument("--copies", required=True, help="copies table of familycard; columns gene_id and reading_reason are used when present")
    cr.add_argument("--links", default="", help="links table of familycard; every further column is kept as named support")
    cr.add_argument("--domains", default="")
    cr.add_argument("--dataset", required=True, help="JSON: dataset, assemblies, copy_ids, group_rule, cluster_rule, membership_evidence [, link_grades, tables, cohort, open_points, tools]")
    cr.add_argument("--patterns", default="", help="output folder of cardpatterns")
    cr.add_argument("--cards-dir", default="", help="folder with the pictures of cardlibrary")
    cr.add_argument("--families", default="")
    cr.add_argument("--out", required=True, help="output folder")
    cr.set_defaults(func=cmd_cardrecords)
    p.set_defaults(func=lambda a: (p.print_help() or 2))
    return p


def planted_evidence(d):
    """a planted pair table (rows layout, 1-based starts) and its evidence registry in folder d; returns (registry path, base link row)"""
    from . import locusmap as LM
    src = os.path.join(d, "planted_pairs.tsv")
    with open(src, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("pair_row\tgar_chrom\tgar_start\tgar_end\tmac_chrom\tmac_start\tmac_end\n1\tc1\t11\t20\tc2\t31\t40\n2\tc1\t101\t200\tc2\t301\t400\n3\tc1\t101\t200\tc2\t5001\t5100\n")
    reg = os.path.join(d, "evidence_registry.tsv")
    LM.write_table(reg, [dict(run_id="planted_run1", path="planted_pairs.tsv", md5=LM._md5(src), evidence_kinds="protein_one_to_one_synteny,protein_one_to_one",
                              layout="rows", a_haplotype="=Gar", a_contig="gar_chrom", a_start="gar_start", a_end="gar_end", b_haplotype="=Mac",
                              b_contig="mac_chrom", b_start="mac_start", b_end="mac_end", start_base=1)], LM.REGISTRY_COLS)
    base = dict(link_id="L1", link_type="one_to_one_supported", evidence_kind="protein_one_to_one_synteny", evidence="OrthoFinder single-copy pair, W5 supported",
                evidence_source="planted_run1", source_row="1", a_haplotype="Gar", a_contig="c1", a_start0="10", a_end="20", b_haplotype="Mac",
                b_contig="c2", b_start0="30", b_end="40")
    return reg, base


def selftest():
    """planted checks without project data and without matplotlib: the link provenance guard and the track geometry"""
    import tempfile
    from .plugin import check_row
    from . import locusmap as LM
    k = "external known answer"
    with tempfile.TemporaryDirectory() as d:
        reg, base = planted_evidence(d)
        R = LM.load_registry(reg)
        out = [check_row("link guard: a link traceable to a registered run passes (planted)", k, 1, len(LM.check_links([dict(base)], registry=R)))]
        w = []
        LM.check_links([dict(base, evidence="joined by gene name")], registry=R, warnings=w)
        out.append(check_row("link guard: name words give a warning, not a refusal (planted)", k, 1, len(w)))
        for name, bad in (("unregistered source", dict(base, evidence_source="manual")), ("kind not declared by the run", dict(base, evidence_kind="gene_tree_group")),
                          ("unknown evidence kind", dict(base, evidence_kind="gene_name")), ("no evidence source", dict(base, evidence_source="")),
                          ("ends differ from the source row", dict(base, b_start0="31")), ("source row out of range", dict(base, source_row="9")),
                          ("wrong md5", dict(base, evidence_md5="0" * 32)), ("field without a header", {**base, None: ["joined by gene name"]})):
            try:
                LM.check_links([bad], registry=R)
                got = "accepted"
            except LM.LinkEvidenceError:
                got = "refused"
            out.append(check_row("link guard: %s is refused (planted)" % name, k, "refused", got))
    g = LM.TrackGeom(dict(track_id="t", haplotype="Mac", contig="c", start0=0, end=1000, reversed="yes"), 10.0, 110.0, 0.0)
    out.append(check_row("track geometry: a reversed track maps its start to the right edge (planted)", k, 110.0, g.x(0)))
    out.append(check_row("track geometry: midpoint in the middle (planted)", k, 60.0, g.x(500)))
    return out
