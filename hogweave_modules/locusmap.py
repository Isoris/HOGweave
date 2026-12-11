"""locusmap: locus maps of gene copies on two or more chromosome tracks (lane WL121, 9 Dec 2026).

Learned from four figure scripts of the repetitive part and the gene-cluster lanes (inventory: INVENTORY_WL121.tsv):
  S-R6 locus maps of flank cases (MS2 Supplementary Fig. R-GF)   two tracks, gene boxes, cluster outlines, +-2 Mb zone, SD bars,
                                                                 assembly gaps, links coloured by flank class
  L90 / fc10 0.3.1 locus maps                                     group labels (H1, residual outline, reason codes), orthogroup
                                                                 strip, insets, strand runs, one-to-one neighbour links
  S-R5 duplicated segment                                         three tracks, genes coloured by a supplied category, interval
                                                                 ribbons, segment band, gap bar, end line, value track
The page is drawn from TABLES ONLY; nothing biological is computed here (display geometry only: positions, label tiers,
strand runs of the drawn rows). In particular:

  GENES ARE NEVER MATCHED BY NAME, SYMBOL OR IDENTIFIER.
  A line or ribbon between two tracks is drawn only when it is a row of the link table, and the row names its evidence
  kind (LINK_EVIDENCE_KINDS: sequence alignment, one-to-one protein pair with synteny, gene-tree group, GENESPACE synteny,
  k-mer anchors, segment alignment) and its PROVENANCE (check_links, fix round 2 of 11 Dec 2026): evidence_source must be a run
  of the evidence registry (spec key evidence_registry: run id, file path, md5, the evidence kinds of the run, the source columns of
  the two ends), the file must exist and match its md5, the kind must be one the registry declares for that run, and the two ends of
  the link (haplotype, contig, start, end) must equal the two ends of its source row (source_row). A row that fails is refused (LinkEvidenceError); a field without
  a header is refused. Words that often mark a name join are listed as warnings in the AUDIT table, never refused (a word list can
  neither be complete nor avoid false refusals). The ends of a link are coordinates, so no gene id is read to place it. The key
  names every link type drawn.

Tables (tab-separated; '#' lines are comments; coordinates 0-based half-open, as every table of the portable layer):
  genes     haplotype, contig, start0, end, strand, gene_id, gene_class [, colour, pale, label, label_kind, strip]
            gene_class -> style through spec["gene_classes"] (colour, tall, key text); label = text of a group pill
            (label_kind group | residual | reason); strip = category of the strip beside the track (e.g. orthogroup)
  links     link_id, link_type, evidence_kind, evidence, evidence_source, source_row [, evidence_md5], a_haplotype, a_contig, a_start0, a_end, b_haplotype,
            b_contig, b_start0, b_end [, category, panel]      drawn between ADJACENT tracks that hold both ends; every row not
            drawn is listed in the AUDIT table with the reason. A row with a 'panel' value (any table) belongs to that panel only.
  outlines  haplotype, contig, start0, end [, label]              cluster outline
  zones     haplotype, contig, start0, end, zone [, colour]       shaded interval (window around a cluster, identical segment)
  marks     haplotype, contig, start0, end, mark                  mark = sd | gap | gap_bar | edge
  values    track_id, start0, end, value                          points of a value track (e.g. aligned fraction of windows)
Tracks are given in the page spec (render_page) or as dicts to draw_panel: track_id, haplotype, contig, start0, end,
reversed, label [, colour, parent (inset of that track), kind = "values" with of = <track_id>, ylim, ylabel].
"""
import csv
import json
import os
import re

from . import figstyle as S

NAME = "locusmap"
VERSION = "0.1.0.dev0"            # PROPOSAL of lane WL121 (branch feat/locusmap-2026-12-09); not released
LINK_EVIDENCE_KINDS = {
    "protein_one_to_one_synteny": "one-to-one protein pair with microsynteny support",
    "protein_one_to_one": "one-to-one protein pair",
    "sequence_alignment": "genomic sequence alignment",
    "segment_alignment": "alignment of a duplicated segment",
    "gene_tree_group": "same group of a reconciled gene tree",
    "genespace_synteny": "GENESPACE syntenic pan-gene row",
    "kmer_anchor": "exact unique k-mer anchors",
}
# secondary, whole-word WARNING only (never a refusal): words that often mark a name / identifier join. A link is accepted or
# refused by its PROVENANCE (check_links), not by its words, because a word list can neither be complete nor avoid false refusals.
WARN_WORDS = re.compile(r"\b(gene[ _-]?names?|gene[ _-]?symbols?|symbols?|locus[ _-]?tags?|accessions?|GeneIDs?|same[ _-]gene|LOC\d+)\b", re.IGNORECASE)
# columns not read for the warning words (coordinates, track keys, the pair key)
LINK_UNSCANNED = ("a_haplotype", "a_contig", "a_start0", "a_end", "b_haplotype", "b_contig", "b_start0", "b_end", "panel", "source_row", "evidence_md5")
# evidence registry (TSV, '#' comments): one row per registered run of evidence. The registry is the authority on the evidence kind.
#   run_id, path (relative to the registry file or absolute), md5 (of the file), evidence_kinds (comma list of LINK_EVIDENCE_KINDS),
#   layout (rows | keyvalue), a_haplotype, a_contig, a_start, a_end, b_haplotype, b_contig, b_start, b_end (source column names;
#   '=text' = a literal value, allowed for haplotype and contig only), start_base (0 or 1: base of the start columns)
REGISTRY_COLS = ("run_id", "path", "md5", "evidence_kinds", "layout", "a_haplotype", "a_contig", "a_start", "a_end", "b_haplotype", "b_contig",
                 "b_start", "b_end", "start_base")
# cheap checks of a registered source (warnings only): id-like column names / values, and equal a / b id columns
SOURCE_WARN_NAME = re.compile(r"gene[ _-]?names?|symbols?|^loc$|locus[ _-]?tags?", re.IGNORECASE)
SOURCE_WARN_VALUE = re.compile(r"^LOC\d+$")
GENE_COLS = ("haplotype", "contig", "start0", "end", "gene_class")
LINK_COLS = ("link_id", "link_type", "evidence_kind", "evidence", "evidence_source", "source_row", "a_haplotype", "a_contig", "a_start0", "a_end", "b_haplotype", "b_contig", "b_start0", "b_end")
DEFAULT_GENE_CLASSES = {
    "family": dict(colour=S.TEAL, tall=True, key="family gene", z=3),
    "other": dict(colour=S.GREY_GENE, tall=False, key="other gene", z=2),
    "anchor": dict(colour=S.PURPLE, tall=False, key="neighbour with a supported one-to-one partner", z=2.5),
}
HTR = 2.4          # track height, mm
LBL = 8.1          # label column at the left of a panel, mm
MIN_BOX_MM = 0.25  # S-R6 rule: one quarter of a mm (window / (width_mm x 4)); family boxes 1.5 x
PILL_H = 2.6
TIER = 3.1


class LinkEvidenceError(ValueError):
    """a link row without an accepted evidence kind, or one that names an identifier / name / symbol join"""


# ------------------------------------------------------------------ tables
def read_table(path):
    """TSV -> list of dicts; lines starting with '#' are skipped (contract provenance and comment lines)"""
    with open(path, encoding="utf-8", newline="") as fh:
        lines = [l for l in fh if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def write_table(path, rows, cols, comments=()):
    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# coordinates: 0-based half-open\n")
        for c in comments:
            fh.write("# %s\n" % c)
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in cols) + "\n")
    return path


def _need(rows, cols, what):
    if rows:
        miss = [c for c in cols if c not in rows[0]]
        if miss:
            raise KeyError("%s table lacks column(s): %s" % (what, ", ".join(miss)))


def _md5(path):
    import hashlib
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


_SOURCE_CACHE = {}


def _source_rows(path, layout):
    """data rows of a registered source (TSV, optionally .gz; '#' lines skipped). layout keyvalue: two columns key, value -> one row"""
    k = (os.path.abspath(path), layout)
    if k not in _SOURCE_CACHE:
        import gzip
        op = gzip.open if path.endswith(".gz") else open
        with op(path, "rt", encoding="utf-8", newline="") as fh:
            lines = [l for l in fh if not l.startswith("#")]
        if layout == "keyvalue":
            kv = {}
            for l in lines:
                c = l.rstrip("\r\n").split("\t")
                if len(c) >= 2:
                    kv[c[0]] = c[1]
            _SOURCE_CACHE[k] = [kv]
        else:
            _SOURCE_CACHE[k] = list(csv.DictReader(lines, delimiter="\t"))
    return _SOURCE_CACHE[k]


def load_registry(path):
    """read an evidence registry (REGISTRY_COLS); every file must exist and match its md5, else LinkEvidenceError.
    Returns dict(path=, entries={run_id: entry}, by_path={abs path: entry})"""
    base = os.path.dirname(os.path.abspath(path))
    rows = read_table(path)
    _need(rows, REGISTRY_COLS, "evidence registry")
    reg = dict(path=os.path.abspath(path), base=base, entries={}, by_path={})
    for r in rows:
        if None in r:
            raise LinkEvidenceError("evidence registry %s: a row has more fields than the header" % path)
        e = dict(r)
        e["abs"] = os.path.normcase(os.path.abspath(os.path.join(base, r["path"])))
        e["kinds"] = {x.strip() for x in (r["evidence_kinds"] or "").split(",") if x.strip()}
        bad = e["kinds"] - set(LINK_EVIDENCE_KINDS)
        if bad or not e["kinds"]:
            raise LinkEvidenceError("evidence registry: run %s declares kind(s) %s; accepted: %s" % (r["run_id"], sorted(bad) or "none", ", ".join(sorted(LINK_EVIDENCE_KINDS))))
        if (r.get("layout") or "rows") not in ("rows", "keyvalue"):
            raise LinkEvidenceError("evidence registry: run %s layout %r (rows | keyvalue)" % (r["run_id"], r.get("layout")))
        lit = [c for c in ("a_start", "a_end", "b_start", "b_end") if (r.get(c) or "").startswith("=")]
        if lit:
            raise LinkEvidenceError("evidence registry: run %s gives literal coordinates (%s); start and end must be source columns" % (r["run_id"], ", ".join(lit)))
        if not os.path.isfile(e["abs"]):
            raise LinkEvidenceError("evidence registry: run %s: file %s does not exist" % (r["run_id"], e["abs"]))
        got = _md5(e["abs"])
        if got != (r["md5"] or "").strip().lower():
            raise LinkEvidenceError("evidence registry: run %s: md5 of %s is %s, registered %s (the file changed)" % (r["run_id"], e["abs"], got, r["md5"]))
        if r["run_id"] in reg["entries"]:
            raise LinkEvidenceError("evidence registry: run id %s given twice" % r["run_id"])
        reg["entries"][r["run_id"]] = e
        reg["by_path"][e["abs"]] = e
    return reg


def _resolve_source(reg, src):
    e = reg["entries"].get(src)
    if e is None:
        e = reg["by_path"].get(os.path.normcase(os.path.abspath(os.path.join(reg["base"], src))))
    return e


def _side(e, srow, side, start_base):
    def get(col):
        col = col or ""
        return col[1:] if col.startswith("=") else srow.get(col)
    h, c, a, b = get(e[side + "_haplotype"]), get(e[side + "_contig"]), get(e[side + "_start"]), get(e[side + "_end"])
    try:
        return (h, c, int(float(a)) - start_base, int(float(b)))
    except (TypeError, ValueError):
        return None


def _trace(r, e):
    """the link's two ends equal the two ends of its source row (either orientation); returns '' or the reason"""
    layout = e.get("layout") or "rows"
    rows = _source_rows(e["abs"], layout)
    sr = (r.get("source_row") or "").strip()
    if layout == "keyvalue":
        idx = 0
    else:
        if not sr.isdigit() or not 1 <= int(sr) <= len(rows):
            return "source_row %r is not a data row (1..%d) of %s" % (sr, len(rows), e["run_id"])
        idx = int(sr) - 1
    srow = rows[idx]
    sb = int(e.get("start_base") or 0)
    sa, sbb = _side(e, srow, "a", sb), _side(e, srow, "b", sb)
    try:
        la = (r["a_haplotype"], r["a_contig"], int(float(r["a_start0"])), int(float(r["a_end"])))
        lb = (r["b_haplotype"], r["b_contig"], int(float(r["b_start0"])), int(float(r["b_end"])))
    except (TypeError, ValueError):
        return "link coordinates are not integers"
    if (la, lb) == (sa, sbb) or (la, lb) == (sbb, sa):
        return ""
    return "ends %s / %s differ from source row %s of %s (%s / %s)" % (la, lb, sr or "-", e["run_id"], sa, sbb)


def source_warnings(e, max_rows=5000):
    """cheap look at a registered source (rows layout; first max_rows rows): warnings when a column name looks like a gene name /
    symbol / LOC column, a value looks like a LOC id, or two id columns ('*_id' / '*id') are equal on a row (a name-join table)"""
    if (e.get("layout") or "rows") != "rows":
        return []
    rows = _source_rows(e["abs"], "rows")[:max_rows]
    if not rows:
        return []
    out = []
    cols = [c for c in rows[0] if c is not None]
    for c in cols:
        if SOURCE_WARN_NAME.search(c):
            out.append("column %r looks like a gene name / symbol / locus column" % c)
    loc = sorted({c for r in rows for c in cols if SOURCE_WARN_VALUE.match(str(r.get(c) or "").strip())})
    if loc:
        out.append("LOC-like values in column(s) %s" % ", ".join(loc))
    ids = [c for c in cols if c.lower().endswith("id") and c.lower() not in ("run_id",)]
    for i, c1 in enumerate(ids):
        for c2 in ids[i + 1:]:
            n = sum(1 for r in rows if (r.get(c1) or "").strip() and (r.get(c1) or "").strip() == (r.get(c2) or "").strip())
            if n:
                out.append("id columns %s and %s are equal on %d row(s): a name-join table?" % (c1, c2, n))
    return out


def check_links(rows, registry=None, warnings=None):
    """refuse every link whose PROVENANCE is not shown (see the module docstring). Each row must:
      - have no field without a header (a csv row longer than its header);
      - name an accepted evidence_kind (LINK_EVIDENCE_KINDS);
      - name in evidence_source a run of the evidence registry (its run id, or its file path), whose file exists and matches its md5;
        an evidence_md5 column, when given, must equal the registered md5;
      - use a kind that the registry declares for that run;
      - be traceable: its two ends equal the two ends of the source row 'source_row' (1-based data row; not needed for keyvalue sources).
    Text that names an identifier / name / symbol join is listed in `warnings` (list of dicts), never refused: the decision rests on
    the provenance. registry: dict from load_registry, or a path to a registry TSV."""
    if not rows:
        return rows
    if rows and "evidence_source" not in rows[0]:
        raise LinkEvidenceError("links table has no evidence_source column; every link must name a registered run of its evidence")
    for r in rows:
        if None in r:
            raise LinkEvidenceError("link %s: the row has field(s) without a header (%r); every column of a link table must be named"
                                    % (r.get("link_id"), r[None]))
    _need(rows, tuple(c for c in LINK_COLS if c != "source_row"), "links")
    if registry is None:
        raise LinkEvidenceError("no evidence registry: links are drawn only from registered runs (spec key 'evidence_registry', see MANUAL.md)")
    if isinstance(registry, str):
        registry = load_registry(registry)
    looked = set()
    for r in rows:
        lid = r.get("link_id")
        kind = (r.get("evidence_kind") or "").strip()
        if kind not in LINK_EVIDENCE_KINDS:
            raise LinkEvidenceError("link %s: evidence_kind %r is not an accepted evidence kind (%s)" % (lid, kind, ", ".join(sorted(LINK_EVIDENCE_KINDS))))
        src = (r.get("evidence_source") or "").strip()
        if not src:
            raise LinkEvidenceError("link %s: evidence_source is empty; give the run id or file of a registered run" % lid)
        e = _resolve_source(registry, src)
        if e is None:
            raise LinkEvidenceError("link %s: evidence_source %r is not a run of the evidence registry %s" % (lid, src, registry["path"]))
        md = (r.get("evidence_md5") or "").strip().lower()
        if md and md != e["md5"].strip().lower():
            raise LinkEvidenceError("link %s: evidence_md5 %s differs from the registered md5 of run %s" % (lid, md, e["run_id"]))
        if kind not in e["kinds"]:
            raise LinkEvidenceError("link %s: evidence_kind %s is not a kind of run %s (%s)" % (lid, kind, e["run_id"], ", ".join(sorted(e["kinds"]))))
        why = _trace(r, e)
        if why:
            raise LinkEvidenceError("link %s: not traceable to its source: %s" % (lid, why))
        if warnings is not None and e["run_id"] not in looked:
            looked.add(e["run_id"])
            for t in source_warnings(e):
                warnings.append(dict(check="source warning", item=e["run_id"], value=os.path.basename(e["abs"]), detail=t + " (not refused)"))
        if warnings is not None:
            for f, v in r.items():
                if f in LINK_UNSCANNED:
                    continue
                m = WARN_WORDS.search(str(v or ""))
                if m:
                    warnings.append(dict(check="link text warning", item=lid, value=f,
                                         detail="%r contains %r (not refused: the link is traceable to run %s)" % (v, m.group(0), e["run_id"])))
    return rows


def _f(v, default=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def _true(v):
    return str(v).strip().lower() in ("1", "true", "yes", "y")


# ------------------------------------------------------------------ geometry
class TrackGeom:
    def __init__(self, t, x0, x1, y):
        self.t = t
        self.id = t["track_id"]
        self.hap = t.get("haplotype", "")
        self.contig = t.get("contig", "")
        self.lo = _f(t["start0"])
        self.hi = _f(t["end"])
        self.rev = _true(t.get("reversed", False))
        self.x0, self.x1, self.y = x0, x1, y          # y = top of the track band, mm
        self.colour = t.get("colour") or S.SPECIES_COLOUR.get(self.hap, S.NAVY)
        self.parent = t.get("parent", "")

    def x(self, pos):
        f = (pos - self.lo) / (self.hi - self.lo)
        if self.rev:
            f = 1 - f
        return self.x0 + f * (self.x1 - self.x0)

    def holds(self, hap, contig, a, b):
        return hap == self.hap and contig == self.contig and b > self.lo and a < self.hi

    def inside(self, hap, contig, a, b):
        return hap == self.hap and contig == self.contig and a >= self.lo and b <= self.hi

    @property
    def bp_per_mm(self):
        return (self.hi - self.lo) / (self.x1 - self.x0)


def _span(g, a, b):
    xa, xb = sorted((g.x(max(a, g.lo)), g.x(min(b, g.hi))))
    return xa, xb


# ------------------------------------------------------------------ panel
def draw_panel(fig, left, top, width, tracks, tables, opts=None):
    """one locus-map panel at (left, top) mm, `width` mm wide. tracks: list of dicts (top to bottom), tables: dict of row lists
    (genes, links, outlines, zones, marks, values). opts: gap (mm between tracks, 12), value_h (mm, 12), gene_classes,
    link_styles {category or link_type: dict(colour, lw, alpha, style 'line'|'ribbon', key, z)}, strand (boxes above / below by
    strand), min_box_mm, label_tiers, runs (strand runs of the tall classes), ticks ('outer' default).
    Returns dict(bottom=mm, shown=[rows of VALUES_SHOWN], audit=[rows], legend=[entries])."""
    from matplotlib.patches import Rectangle, Polygon, FancyBboxPatch
    o = dict(gap=12.0, value_h=12.0, strand=False, min_box_mm=MIN_BOX_MM, label_tiers=3, runs=False, ticks="outer", label_col=LBL,
             ribbon_min_mm=0.6)
    o.update(opts or {})
    classes = dict(DEFAULT_GENE_CLASSES)
    classes.update(o.get("gene_classes") or {})
    lstyles = o.get("link_styles") or {}
    genes = tables.get("genes") or []
    warn = []
    links = check_links(list(tables.get("links") or []), registry=o.get("evidence_registry"), warnings=warn)
    _need(genes, GENE_COLS, "genes")
    x0, x1 = left + o["label_col"], left + width
    # vertical layout: track bands, value tracks, label rows on the outer sides
    has_lab = any((r.get("label") or "") for r in genes)
    has_strip = any((r.get("strip") or "") for r in genes)
    y = top + (o["label_tiers"] * TIER + 1.5 if has_lab else 0) + (1.6 if has_strip else 0) + 3.2
    geoms, order = {}, []
    for i, t in enumerate(tracks):
        if t.get("kind") == "values":
            g = TrackGeom(dict(tracks[[k["track_id"] for k in tracks].index(t["of"])], track_id=t["track_id"]), x0, x1, y)
            g.kind, g.h, g.spec = "values", _f(t.get("height"), o["value_h"]), t
            y += g.h + 4.5
        else:
            g = TrackGeom(t, x0, x1, y)
            g.kind, g.h, g.spec = "track", HTR, t
            nxt = tracks[i + 1] if i < len(tracks) - 1 else None
            y += HTR + (0 if nxt is None else (o.get("gap_before_values", 7.5) if nxt.get("kind") == "values" else o["gap"]))
        geoms[g.id] = g
        order.append(g)
    bottom = y + 3.6 + (o["label_tiers"] * TIER + 1.5 if has_lab else 0)
    ax = S.canvas_mm(fig, left, top, width, bottom - top)
    shown, audit, used = [], list(warn), {}

    def key(k, entry):
        used.setdefault(k, entry)

    plain = [g for g in order if g.kind == "track"]
    # zones and track lines
    for g in plain:
        for z in tables.get("zones") or []:
            a, b = _f(z["start0"]), _f(z["end"])
            if g.holds(z["haplotype"], z["contig"], a, b):
                xa, xb = _span(g, a, b)
                c = z.get("colour") or (S.SEGMENT if "segment" in z.get("zone", "") else g.colour)
                al = 1.0 if c == S.SEGMENT else 0.10
                ax.add_patch(Rectangle((xa, g.y - 0.25), xb - xa, HTR + 0.5, fc=c, alpha=al, lw=0, zorder=0.5))
                key("zone:" + z.get("zone", ""), dict(kind="box", colour=S.blend(c, al), label=z.get("zone", "")))
                shown.append(dict(kind="zone", track=g.id, start0=int(a), end=int(b), label=z.get("zone", "")))
        ax.plot([g.x0, g.x1], [g.y + HTR / 2] * 2, color=g.colour, lw=0.5, zorder=1, solid_capstyle="butt")
    # genes
    widened = {}
    for g in plain:
        rows = [r for r in genes if g.holds(r["haplotype"], r["contig"], _f(r["start0"]), _f(r["end"]))]
        rows.sort(key=lambda r: classes.get(r["gene_class"], {}).get("z", 2))
        for r in rows:
            st = classes.get(r["gene_class"])
            if st is None:
                raise KeyError("gene_class %r has no style; give it in gene_classes" % r["gene_class"])
            xa, xb = _span(g, _f(r["start0"]), _f(r["end"]))
            mw = o["min_box_mm"] * (1.5 if st.get("tall") else 1.0)
            if xb - xa < mw:
                m = (xa + xb) / 2
                xa, xb = m - mw / 2, m + mw / 2
                widened[r["gene_class"]] = widened.get(r["gene_class"], 0) + 1
            c = r.get("colour") or st["colour"]
            if _true(r.get("pale")):
                c = S.blend(c, 0.45)
            tall = bool(st.get("tall"))
            hh = HTR * (0.92 if tall else 0.40)
            if o["strand"] and r.get("strand") in "+-":
                hh = HTR * (0.46 if tall else 0.30)
                y0 = g.y + HTR / 2 - 0.05 * HTR - hh if r["strand"] == "+" else g.y + HTR / 2 + 0.05 * HTR
            else:
                y0 = g.y + (HTR - hh) / 2
            ec = st.get("ec", "none")
            ax.add_patch(Rectangle((xa, y0), xb - xa, hh, fc=c if st.get("fill", True) else "white", ec=ec, lw=0.3 if ec != "none" else 0,
                                   hatch=st.get("hatch"), zorder=st.get("z", 2)))
            ck = r.get("colour_key") or ""
            if ck:
                key("gene:" + ck, dict(kind="box", colour=c, label=ck))
            else:
                key("gene:" + r["gene_class"], dict(kind="box", colour=st["colour"] if st.get("fill", True) else "white", label=st.get("key", r["gene_class"]), ec=ec))
            shown.append(dict(kind="gene", track=g.id, id=r.get("gene_id", ""), start0=r["start0"], end=r["end"], label=r.get("label", ""),
                              category=r["gene_class"] + ((":" + ck) if ck else "")))
    for k, n in widened.items():
        audit.append(dict(check="boxes widened to the minimum width", item=k, value=n, detail="minimum %.2f mm (tall classes 1.5 x)" % o["min_box_mm"]))
    # outlines, marks
    inner = {}
    for i, g in enumerate(plain):
        inner[g.id] = 1 if i < len(plain) - 1 else -1          # the inner side faces the next track (last track: the previous)
        for r in tables.get("outlines") or []:
            a, b = _f(r["start0"]), _f(r["end"])
            if g.holds(r["haplotype"], r["contig"], a, b):
                xa, xb = _span(g, a, b)
                ax.add_patch(Rectangle((xa, g.y), xb - xa, HTR, fc="none", ec=g.colour, lw=0.6, zorder=4))
                key("outline", dict(kind="outline", colour=g.colour, label=r.get("label") or "cluster"))
                shown.append(dict(kind="outline", track=g.id, start0=int(a), end=int(b), label=r.get("label", "")))
        for r in tables.get("marks") or []:
            a, b = _f(r["start0"]), _f(r["end"])
            if not g.holds(r["haplotype"], r["contig"], a, b):
                continue
            xa, xb = _span(g, a, b)
            side = inner[g.id]
            edge = g.y + HTR if side > 0 else g.y
            m = r["mark"]
            if m == "sd":
                ax.add_patch(Rectangle((xa, edge + side * 0.9 - 0.3), max(xb - xa, 0.25), 0.6, fc=S.NAVY, lw=0, zorder=5))
                key("mark:sd", dict(kind="bar", colour=S.NAVY, label=r.get("key") or "segmental duplication"))
            elif m == "gap":
                ax.plot([(xa + xb) / 2], [edge + side * 1.0], marker="v" if side > 0 else "^", ms=1.8, color=S.NAVY, mew=0, zorder=5)
                key("mark:gap", dict(kind="triangle", colour=S.NAVY, label="assembly gap"))
            elif m == "gap_bar":
                ax.plot([(xa + xb) / 2] * 2, [g.y - 0.4, g.y + HTR + 0.4], color=S.NAVY, lw=1.0, zorder=5)
                key("mark:gap_bar", dict(kind="vbar", colour=S.NAVY, label="assembly gap"))
            elif m == "edge":
                ax.plot([(xa + xb) / 2] * 2, [g.y - 0.4, g.y + HTR + 0.4], color=S.NAVY, lw=0.6, ls=(0, (2, 1.5)), zorder=5)
                key("mark:edge", dict(kind="dash", colour=S.NAVY, label=r.get("key") or "end of the segment"))
            shown.append(dict(kind="mark:" + m, track=g.id, start0=int(a), end=int(b)))
    # links (adjacent tracks only; ends are coordinates)
    pairs = [(plain[i], plain[i + 1]) for i in range(len(plain) - 1) if not plain[i + 1].parent and not plain[i].parent]
    n_drawn, n_out = {}, {}
    for r in links:
        a = (r["a_haplotype"], r["a_contig"], _f(r["a_start0"]), _f(r["a_end"]))
        b = (r["b_haplotype"], r["b_contig"], _f(r["b_start0"]), _f(r["b_end"]))
        cat = r.get("category") or r["link_type"]
        done = False
        for up, lo in pairs:
            for e1, e2 in ((a, b), (b, a)):
                if up.inside(*e1) and lo.inside(*e2):
                    st = dict(colour=S.GREY_LINK, lw=0.25, alpha=1.0, style="line", z=1)
                    st.update(lstyles.get(cat) or lstyles.get(r["link_type"]) or {})
                    ua, ub = _span(up, e1[2], e1[3])
                    la, lb = _span(lo, e2[2], e2[3])
                    yu, yl = up.y + HTR + 0.15, lo.y - 0.15
                    if st["style"] == "ribbon" and (ub - ua >= o["ribbon_min_mm"] or lb - la >= o["ribbon_min_mm"]):
                        ax.add_patch(Polygon([(ua, yu), (ub, yu), (lb, yl), (la, yl)], closed=True, fc=st["colour"], ec="none", alpha=st["alpha"], zorder=st["z"]))
                    else:
                        ax.plot([(ua + ub) / 2, (la + lb) / 2], [yu, yl], color=st["colour"], lw=st["lw"], alpha=st["alpha"], zorder=st["z"],
                                solid_capstyle="butt")
                    key("link:" + cat, dict(kind="ribbon" if st["style"] == "ribbon" else "line", colour=st["colour"], alpha=st["alpha"],
                                            label=st.get("key") or "%s (%s)" % (cat, LINK_EVIDENCE_KINDS[r["evidence_kind"]])))
                    shown.append(dict(kind="link", track=up.id + "|" + lo.id, id=r["link_id"], label=r["link_type"], category=cat,
                                      start0=int(e1[2]), end=int(e2[2])))
                    n_drawn[cat] = n_drawn.get(cat, 0) + 1
                    done = True
                    break
            if done:
                break
        if not done:
            n_out[cat] = n_out.get(cat, 0) + 1
            ina = any(g.inside(*a) for g in plain)
            inb = any(g.inside(*b) for g in plain)
            why = ("end a outside every drawn window; " if not ina else "") + ("end b outside every drawn window" if not inb else "")
            audit.append(dict(check="link not drawn", item=r["link_id"], value=cat,
                              detail=why.strip("; ") or "both ends drawn, but not on adjacent non-inset tracks"))
    for cat in sorted(set(n_drawn) | set(n_out)):
        audit.append(dict(check="links drawn", item=cat, value=n_drawn.get(cat, 0), detail="%d rows not drawn (an end outside the windows or tracks not adjacent)" % n_out.get(cat, 0)))
    # insets: connectors from the parent interval
    for g in plain:
        if g.parent and g.parent in geoms:
            p = geoms[g.parent]
            pa, pb = _span(p, g.lo, g.hi)
            ya = p.y + HTR if g.y > p.y else p.y
            yb = g.y if g.y > p.y else g.y + HTR
            for xp, xi in ((pa, g.x0 if not (g.rev ^ p.rev) else g.x1), (pb, g.x1 if not (g.rev ^ p.rev) else g.x0)):
                ax.plot([xp, xi], [ya, yb], color=S.MUTED, lw=0.3, zorder=0.6)
            mag = p.bp_per_mm / g.bp_per_mm
            key("inset:" + g.id, dict(kind="text", label="inset: %s %.3f-%.3f Mb magnified %.1f times" % (g.spec.get("key_label", g.id), g.lo / 1e6, g.hi / 1e6, mag)))
            audit.append(dict(check="inset magnification", item=g.id, value=round(mag, 2), detail="parent %s" % p.id))
    # strips and labels (outer sides of the first and last track)
    outer = {plain[0].id: -1, plain[-1].id: 1} if len(plain) > 1 else {plain[0].id: -1}
    pal, pi = {}, 0
    for r in sorted((r for r in genes if r.get("label") and r.get("label_kind", "group") != "reason"), key=lambda r: (r["haplotype"] != "Gar", _f(r["start0"]))):
        if r["label"] not in pal:
            pal[r["label"]] = S.GROUP_PALETTE[pi % len(S.GROUP_PALETTE)]
            pi += 1
    strip_counts = {}
    for r in genes:
        if r.get("strip"):
            strip_counts[r["strip"]] = strip_counts.get(r["strip"], 0) + 1
    strip_col = {k: (S.STRIP_PALETTE[i] if i < len(S.STRIP_PALETTE) and strip_counts[k] >= 2 else S.STRIP_SINGLE)
                 for i, k in enumerate(sorted(strip_counts, key=lambda k: -strip_counts[k]))}
    for g in plain:
        if g.id not in outer:
            continue
        side = outer[g.id]
        edge = g.y if side < 0 else g.y + HTR
        rows = [r for r in genes if g.holds(r["haplotype"], r["contig"], _f(r["start0"]), _f(r["end"]))]
        for r in rows:
            if r.get("strip"):
                xa, xb = _span(g, _f(r["start0"]), _f(r["end"]))
                w_ = max(xb - xa, 0.6)
                m = (xa + xb) / 2
                ax.add_patch(Rectangle((m - w_ / 2, edge + side * 0.45 - (1.1 if side < 0 else 0)), w_, 1.1, fc=strip_col[r["strip"]], lw=0, zorder=4))
                key("strip:" + r["strip"], dict(kind="box", colour=strip_col[r["strip"]], label=r["strip"]))
        lab = [r for r in rows if r.get("label")]
        lab.sort(key=lambda r: g.x((_f(r["start0"]) + _f(r["end"])) / 2))
        tiers = [[] for _ in range(o["label_tiers"])]
        base = edge + side * (1.6 + (1.3 if any(r.get("strip") for r in rows) else 0))
        for r in lab:
            xg = g.x((_f(r["start0"]) + _f(r["end"])) / 2)
            kind = r.get("label_kind", "group")
            w_ = 1.4 + 1.25 * len(r["label"]) if kind != "reason" else 2.0 + 1.1 * len(r["label"])
            for k, tl in enumerate(tiers):
                if not tl or xg - w_ / 2 > tl[-1] + 0.5:
                    break
            else:
                k = len(tiers) - 1
                xg = max(xg, tiers[k][-1] + 0.5 + w_ / 2)
            tiers[k].append(xg + w_ / 2)
            yc = base + side * (TIER * (k + 0.5))
            xgene = g.x((_f(r["start0"]) + _f(r["end"])) / 2)
            ax.plot([xgene, xgene, xg], [edge, base, yc - side * PILL_H / 2], color=pal.get(r["label"], S.MUTED), lw=0.3, zorder=5)
            if kind == "reason":
                ax.plot([xg - w_ / 2 + 0.9], [yc], marker="v", ms=3.0, mfc="white", mec=S.MUTED, mew=0.4, zorder=6)
                ax.text(xg - w_ / 2 + 1.8, yc, r["label"], fontsize=S.FS_MIN, color="#3D4650", va="center", ha="left", zorder=6)
                key("label:reason", dict(kind="text", label="hollow mark: not in a tree group (code = recorded reason)"))
            else:
                c = pal[r["label"]]
                fill = "white" if kind == "residual" else c
                ax.add_patch(FancyBboxPatch((xg - w_ / 2, yc - PILL_H / 2), w_, PILL_H, boxstyle="round,pad=0,rounding_size=1.0", fc=fill, ec=c,
                                            lw=0.7 if kind == "residual" else 0, zorder=6))
                ax.text(xg, yc, r["label"], fontsize=S.FS_MIN, color=(S.NAVY if kind == "residual" else "white"), ha="center", va="center", zorder=7,
                        fontweight="bold")
                key("label:" + kind, dict(kind="text", label="filled pill: tree group" if kind == "group" else "outlined pill: residual group (may hold more than one ancestral gene)"))
    # strand runs of the tall classes
    if o["runs"]:
        for g in plain:
            rows = sorted((r for r in genes if g.holds(r["haplotype"], r["contig"], _f(r["start0"]), _f(r["end"])) and classes[r["gene_class"]].get("tall")),
                          key=lambda r: _f(r["start0"]))
            runs = []
            for r in rows:
                if runs and runs[-1]["strand"] == r.get("strand"):
                    runs[-1]["end"] = max(runs[-1]["end"], _f(r["end"]))
                    runs[-1]["n"] += 1
                else:
                    runs.append(dict(start=_f(r["start0"]), end=_f(r["end"]), strand=r.get("strand"), n=1))
            yr = g.y + HTR + 1.7 if inner.get(g.id, 1) > 0 else g.y - 1.7
            for rr in runs:
                if rr["strand"] not in ("+", "-"):
                    continue
                xa, xb = _span(g, rr["start"], rr["end"])
                fwd = (rr["strand"] == "+") != g.rev
                ax.annotate("", xy=(xb if fwd else xa, yr), xytext=(xa if fwd else xb, yr),
                            arrowprops=dict(arrowstyle="-|>", lw=0.4, color="#3D4650", mutation_scale=3.5, shrinkA=0, shrinkB=0), zorder=5)
                key("runs", dict(kind="text", label="arrow: run of consecutive family copies on one strand"))
    # ticks and track names
    for i, g in enumerate(order):
        if g.kind == "values":
            continue
        span = (g.hi - g.lo) / 1e6
        step = S.nice_step(span, 5)
        first = (int(g.lo / 1e6 / step) + (0 if (g.lo / 1e6) % step == 0 else 1)) * step
        side = g.spec.get("ticks") or ("top" if i == 0 else "bottom")
        v = first
        while v <= g.hi / 1e6 + 1e-9 and side != "none":
            xv = g.x(v * 1e6)
            if side == "top":
                ax.plot([xv, xv], [g.y - 0.15, g.y - 0.7], color=S.NAVY, lw=0.4)
                ax.text(xv, g.y - 0.9, "%g" % round(v, 6), fontsize=S.FS, ha="center", va="bottom")
            else:
                ax.plot([xv, xv], [g.y + HTR + 0.15, g.y + HTR + 0.7], color=S.NAVY, lw=0.4)
                ax.text(xv, g.y + HTR + 0.9, "%g" % round(v, 6), fontsize=S.FS, ha="center", va="top",
                        bbox=dict(fc="white", ec="none", pad=0.2, alpha=0.85) if 0 < i < len(order) - 1 else None)
            v += step
        ax.text(left, g.y + HTR / 2, g.spec.get("label", g.id), fontsize=S.FS, color=g.colour, ha="left", va="center", linespacing=1.0)
    # value tracks
    for g in order:
        if g.kind != "values":
            continue
        sp = g.spec
        va = S.ax_mm(fig, g.x0, g.y, g.x1 - g.x0, g.h)
        lo_, hi_ = (g.hi, g.lo) if g.rev else (g.lo, g.hi)
        va.set_xlim(lo_ / 1e6, hi_ / 1e6)
        yl = sp.get("ylim") or [0, 1.08]
        va.set_ylim(*yl)
        for z in tables.get("zones") or []:
            if g.holds(z["haplotype"], z["contig"], _f(z["start0"]), _f(z["end"])) and "segment" in z.get("zone", ""):
                va.axvspan(_f(z["start0"]) / 1e6, _f(z["end"]) / 1e6, fc=z.get("colour") or S.SEGMENT, ec="none", zorder=0)
        for r in tables.get("marks") or []:
            if g.holds(r["haplotype"], r["contig"], _f(r["start0"]), _f(r["end"])) and r["mark"] in ("gap_bar", "edge"):
                va.axvline(_f(r["end"] if r["mark"] == "gap_bar" else r["start0"]) / 1e6, color=S.NAVY, lw=1.0 if r["mark"] == "gap_bar" else 0.6,
                           ls="-" if r["mark"] == "gap_bar" else (0, (2, 1.5)), zorder=2)
        pts = [r for r in tables.get("values") or [] if r["track_id"] == g.id]
        xs = [(_f(r["start0"]) + (_f(r["end"]) - _f(r["start0"])) * 0.0) / 1e6 for r in pts]
        va.plot(xs, [_f(r["value"]) for r in pts], ls="none", marker="o", ms=1.5, mfc=sp.get("colour", S.ORANGE), mec=S.NAVY, mew=0.15, zorder=3, clip_on=False)
        va.set_ylabel(sp.get("ylabel", "value"), fontsize=S.FS, labelpad=2)
        va.set_xlabel(sp.get("xlabel", ""), fontsize=S.FS, labelpad=1)
        va.tick_params(labelsize=S.FS, length=1.6, pad=1)
        if sp.get("yticks"):
            va.set_yticks(sp["yticks"])
        for r in pts:
            shown.append(dict(kind="value", track=g.id, start0=r["start0"], end=r["end"], label=r["value"]))
        audit.append(dict(check="value points drawn", item=g.id, value=len(pts), detail=""))
        if sp.get("note"):
            va.text(sum(va.get_xlim()) / 2, sum(yl) * 0.4, sp["note"], fontsize=S.FS, ha="center", va="center")
    return dict(bottom=bottom, shown=shown, audit=audit, legend=list(used.values()), axes=ax)


# ------------------------------------------------------------------ key
def draw_legend(fig, x, y, width, entries, fs=S.FS):
    """flowing key at (x, y) mm, wrapped at x + width; entries from draw_panel()['legend'] (duplicates by label dropped).
    Returns the y below the last line."""
    from matplotlib.patches import Rectangle
    from matplotlib.lines import Line2D
    W, H = S.size_mm(fig)
    seen, cx, cy = set(), x, y
    for e in entries:
        if e["label"] in seen:
            continue
        seen.add(e["label"])
        t = S.text_mm(fig, 0, 0, e["label"], fontsize=fs)
        wl = S.text_width_mm(fig, t)
        sw = 0 if e["kind"] == "text" else 2.6
        if cx + sw + wl > x + width and cx > x:
            cx, cy = x, cy + 3.1
        yy = 1 - (cy + 1.05) / H
        k = e["kind"]
        if k in ("box", "outline", "ribbon"):
            fc = "none" if k == "outline" else e["colour"]
            fig.add_artist(Rectangle((cx / W, 1 - (cy + 1.9) / H), 2.0 / W, 1.7 / H, transform=fig.transFigure, fc=fc,
                                     ec=e.get("colour") if k == "outline" else e.get("ec", "none"), lw=0.6 if k == "outline" else 0.3,
                                     alpha=e.get("alpha", 1.0) if k == "ribbon" else 1.0))
        elif k == "line":
            fig.add_artist(Line2D([cx / W, (cx + 2.2) / W], [yy, yy], transform=fig.transFigure, color=e["colour"], lw=0.8))
        elif k == "dash":
            fig.add_artist(Line2D([(cx + 1) / W] * 2, [yy - 0.8 / H, yy + 0.8 / H], transform=fig.transFigure, color=e["colour"], lw=0.6, ls=(0, (2, 1.5))))
        elif k == "vbar":
            fig.add_artist(Line2D([(cx + 1) / W] * 2, [yy - 0.8 / H, yy + 0.8 / H], transform=fig.transFigure, color=e["colour"], lw=1.0))
        elif k == "bar":
            fig.add_artist(Rectangle((cx / W, yy - 0.35 / H), 2.0 / W, 0.7 / H, transform=fig.transFigure, fc=e["colour"], lw=0))
        elif k == "triangle":
            fig.add_artist(Line2D([(cx + 1) / W], [yy], transform=fig.transFigure, marker="v", ms=2.2, color=e["colour"], mew=0, ls="none"))
        t.set_position(((cx + sw + (0.7 if sw else 0)) / W, 1 - (cy + 0.1) / H))
        cx += sw + (0.7 if sw else 0) + wl + 3.0
    return cy + 3.1


# ------------------------------------------------------------------ page from a spec
def _load(spec_tables, base):
    out = {}
    for k, p in (spec_tables or {}).items():
        if p:
            out[k] = read_table(p if os.path.isabs(p) else os.path.join(base, p))
    return out


SHOWN_COLS = ["panel", "kind", "track", "id", "start0", "end", "label", "category"]
AUDIT_COLS = ["panel", "check", "item", "value", "detail"]


def render_page(spec, out_base, base_dir=".", dpi=None, formats=("png", "pdf")):
    """one page from a spec dict (JSON form: see MANUAL.md): width_mm, height_mm (optional), banners [{top, num, text}],
    tables {genes, links, outlines, zones, marks, values} (paths, shared by the panels unless a panel names its own),
    gene_classes, link_styles, panels [{letter, title, subtitle, left, top, width, tracks, opts, tables}], legend {left, top, width}.
    Writes <out_base>.png / .pdf, <out_base>_VALUES_SHOWN.tsv and <out_base>_AUDIT.tsv. Returns dict(files, height, audit)."""
    S.setup()
    W = float(spec.get("width_mm", 183.0))
    shared = _load(spec.get("tables"), base_dir)
    reg = load_registry(os.path.join(base_dir, spec["evidence_registry"])) if spec.get("evidence_registry") else None
    H = float(spec.get("height_mm") or 230.0)
    fig = S.new_figure(W, H)
    shown, audit, legend, bottom = [], [], [], 0.0
    for b in spec.get("banners") or []:
        S.banner(fig, b["top"], b["num"], b["text"], rule=b.get("rule", True))
    for p in spec.get("panels") or []:
        tabs = dict(shared)
        tabs.update(_load(p.get("tables"), base_dir))
        # a row with a non-empty 'panel' value belongs to that panel only
        tabs = {k: [r for r in v if not (r.get("panel") or "").strip() or r.get("panel") == p.get("letter")] for k, v in tabs.items()}
        opts = dict(spec.get("opts") or {})
        opts.update(p.get("opts") or {})
        opts.setdefault("gene_classes", spec.get("gene_classes"))
        opts.setdefault("link_styles", spec.get("link_styles"))
        opts["evidence_registry"] = reg
        if p.get("letter"):
            S.letter(fig, p["left"], p["top"] + 0.1, p["letter"])
        if p.get("title"):
            S.text_mm(fig, p["left"] + 4.6, p["top"] + 0.1, p["title"], fontsize=S.FS_TITLE, fontweight="bold")
        if p.get("subtitle"):
            S.text_mm(fig, p["left"] + 4.6, p["top"] + 2.9, p["subtitle"], fontsize=S.FS)
        res = draw_panel(fig, p["left"], p["top"] + (5.6 if p.get("subtitle") else 3.0 if p.get("title") else 0), p["width"], p["tracks"], tabs, opts)
        bottom = max(bottom, res["bottom"])
        shown += [dict(r, panel=p.get("letter", "")) for r in res["shown"]]
        audit += [dict(r, panel=p.get("letter", "")) for r in res["audit"]]
        legend += res["legend"]
    lg = spec.get("legend") or {}
    if lg is not False:
        bottom = draw_legend(fig, lg.get("left", 0.5), lg.get("top", bottom + 1.0), lg.get("width", W - 1.0), legend)
    files = S.save(fig, out_base, dpi=dpi or spec.get("dpi", S.DPI), formats=formats)
    files.append(write_table(out_base + "_VALUES_SHOWN.tsv", shown, SHOWN_COLS, ["every item drawn on the page (locusmap %s)" % VERSION]))
    files.append(write_table(out_base + "_AUDIT.tsv", audit, AUDIT_COLS, ["counts of the drawing (locusmap %s)" % VERSION]))
    import matplotlib.pyplot as plt
    plt.close(fig)
    return dict(files=files, height=H, bottom=bottom, audit=audit)


def load_spec(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)
