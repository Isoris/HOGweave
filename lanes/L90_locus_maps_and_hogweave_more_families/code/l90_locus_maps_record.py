"""Lane L90 (WL12), 2 Dec 2026. Locus maps of the physical clusters of the two families of record (TRIM family, C-type lectin) on the
run of record, drawn with the EXISTING renderer fc10 (lane L22; imported, not edited): fc10.data.build_pair + fc10.ms.render_pair
(supplementary / diagnostic version: every catalogue record, tree-group label and colour, residual outline, orthogroup strip, anchors).

What this script adds (and nothing else): (1) the pages are defined by the cluster loci of the HOGweave run of record
(hogweave 0.1.1, view inclusive_gap500kb_min3: 500-kb rule, >= 3 members) and their counterpart windows (table neighbour_windows),
(2) short cluster ids, (3) INDEX and _VALUES_SHOWN tables, (4) a red footer and the words 'tree group' in the key (text replaced at
drawing time; the renderer file is not touched), (5) a Fig. 3C-layout page of the TRIM16-like locus whose copies are the members of
the cluster table of record (44 / 40) instead of the earlier 45 / 41.

  python -B -X utf8 l90_locus_maps_record.py list                      pages that would be drawn (nothing written)
  python -B -X utf8 l90_locus_maps_record.py fig3c                     TRIM16-like locus in the Fig. 3C layout (main + supplementary version)
  python -B -X utf8 l90_locus_maps_record.py maps --family TRIM [--only TRIM_P01] [--limit N] [--force]
  python -B -X utf8 l90_locus_maps_record.py merge --family TRIM       multi-page PDF + INDEX from the finished pages
Outputs: figures on D:\\_WL_GFC_SD_closure_2026-11-29_data\\L90_2026-12-02\\locus_maps_record\\ ; tables in ..\\RESULTS."""
import sys, os, json, time, argparse, glob, io, contextlib, re
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); WL = os.path.dirname(LANE)
L22 = os.environ.get("L90_L22_CODE") or os.path.join(WL, "L22_FC10_microsynteny_hog_glyphs", "code"); sys.path.insert(0, L22)          # L90_L22_CODE: fc10 lane copy for a check-run family
import numpy as np, pandas as pd, psutil
from fc10 import config as C, data as D, extra as E
from fc10 import render as R
from fc10 import ms as M
import fc10_fig3c as F3

CHECK = bool(os.environ.get("L90_CHECK"))          # check run of a new family (Part 2): labels C, never H; nothing is called "of record"
RUN = os.environ.get("L90_RUN") or "L14_RECORD_T1_17taxa_gfc071_2026-12-01"
HW = os.environ.get("L90_HW") or (r"D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01\RECORD_" + RUN)
VIEW = "inclusive_gap500kb_min3"
OUT = os.environ.get("L90_OUT") or r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\locus_maps_record"
RES = os.path.join(LANE, "RESULTS")
CLUSTER_TABLE = os.path.join(WL, "L21_FC09_cluster_architecture", "RESULTS", "inputs_derived", "clusters_bp_gap_500kb_v1.0.2_2026-12-01.tsv")
DATE = "2026-12-02"; DPI = 600
RUNLINE = "run of record: gfcgraph 0.7.1 (tree groups), hogweave 0.1.1 (clusters, 500-kb rule, 3 or more copies)"
CHECKLINE = "check run, gfcgraph 0.7.3 lane copy (configuration of record), new family, definition proposed, not of record"
if CHECK:
    RUNLINE = CHECKLINE + "; clusters: hogweave 0.1.1 lane copy"
TAG = "checkrun" if CHECK else "record"
SUFFIX = os.environ.get("L90_SUFFIX", "")          # fix round 2: files of re-titled pages and of their merge / index carry _b
# fix round 2 (VERIFIER2 C20, C25): three clusters of the check-run candidate tables are NOT clusters of the labelled family: the title says what they are
TITLE_OVERRIDE = {"MYG_P01": ("haemoglobin cluster in the myoglobin-like candidate table (Pfam globin class)", "No copy on this page carries the catalogue label myoglobin-like (GFC053): the copies are haemoglobin genes that entered the candidate table through the Pfam globin class"),
                  "CYS_P02": ("cystatin-B-like cluster in the cystatin-like candidate table", "No copy on this page carries the catalogue label cystatin-like (GFC086): the copies entered the candidate table through the Pfam cystatin class"),
                  "CYS_P04": ("fetuin B / AHSG cluster in the cystatin-like candidate table", "No copy on this page carries the catalogue label cystatin-like (GFC086): fetuin B / alpha-2-HS-glycoprotein-like genes, in the candidate table through the Pfam cystatin class")}
FOOT = "DRAFT, not placed"

# ---- words of the key (rule of the lane: 'tree group'; 'residual group (may hold more than one ancestral gene)'): replaced when the text is drawn
WORDS = (("H, hierarchical orthologous group", "H, tree group (HOG layer of the run of record)"), ("C, clade of the gene tree", "C, tree group of the CHECK RUN (not of record)"), ("Group labels: C, groups not from the run of record", "Group labels: C, check run, not of record"),
         ("outlined: residual group, may contain more than one ancestral gene", "outlined: residual group (may hold more than one ancestral gene)"),
         ("assignment pending", "analysis not yet completed"))
WORDS = WORDS + (("gariepinus}$ haplotype", "gariepinus}$ haplotype of the F1 assembly"), ("macrocephalus}$ haplotype", "macrocephalus}$ haplotype of the F1 assembly"))
import re as _re
_t0 = R.Page.t
def _t(self, x, y, s, kind="text", **kw):
    if isinstance(s, str):
        for a, b in WORDS:
            s = s.replace(a, b)
        if STATE["insets_note"]:
            s = _re.sub(r"\((\d+) of (\d+) copy boxes\)", r"(\1 of \2 copy boxes as drawn; a copy inside an inset is drawn twice, on the track and in the inset)", s)
    return _t0(self, x, y, s, kind=kind, **kw)
R.Page.t = _t

# fix round of 2 Dec (verifier of Part 1): switches read by the wrappers below; set per page by the caller
STATE = dict(insets_note=False, letters=True, end_coords=False, seg=None, mask_drawn=False)
MASKFC = "#f6dedb"; MASKEC = "#8B0000"
_rect0 = R.Page.rect
def _rect(self, x, y, w, h, **kw):
    s = STATE["seg"]
    if s is not None and kw.get("zorder") == 6.5 and abs(h - 2.0) < 1e-9:          # an assembly-gap box of draw_track: inside an interval masked in v1.0.2 it gets its own glyph
        f = (x + w / 2 - s["x0"]) / (s["x1"] - s["x0"]); f = 1 - f if s["rev"] else f; pos = s["lo"] + f * (s["hi"] - s["lo"])
        if any(hh == s["hap"] and ch == s["chrom"] and a - 1000 <= pos <= b + 1000 for hh, ch, a, b in C.MASKED):
            kw.update(fc=MASKFC, ec=MASKEC, hatch="xxxx"); STATE["mask_drawn"] = True
    return _rect0(self, x, y, w, h, **kw)
R.Page.rect = _rect
_track0 = M.draw_track
def _track(K, seg, yt, up, cp, show_disc=True):
    STATE["seg"] = seg
    try:
        _track0(K, seg, yt, up, cp, show_disc=show_disc and STATE["letters"])
    finally:
        STATE["seg"] = None
    if STATE["end_coords"] and "mag" not in seg:                                  # coordinates at the two ends of a main track (not of an inset)
        inner = 1 if up else -1; edge = yt + M.HTR if up else yt; a, b = (seg["hi"], seg["lo"]) if seg["rev"] else (seg["lo"], seg["hi"])
        for x_, v, ha in ((seg["x0"], a, "left"), (seg["x1"], b, "right")):
            tx = K.P.t(x_, edge + inner * 2.45, f"{v / 1e6:.2f} Mb", ha=ha, fontsize=M.SMALL, color=M.GREYT, kind="coord", zorder=6.6, bbox=dict(fc="white", ec="none", pad=0.15)); tx._fc10_boxed_ok = True
M.draw_track = _track
_legend0 = M.legend
def _legend(K, y, W, inw, meta, links_drawn, insets, bar_words, family_words="family gene"):
    F = _legend0(K, y, W, inw, meta, links_drawn, insets, bar_words, family_words)
    if STATE["mask_drawn"]:
        F.newline(force=True); F.entry(lambda x, y_: K.P.rect(x + 0.6, y_ - 1.0, 1.6, 2.0, fc=MASKFC, ec=MASKEC, hatch="xxxx", lw=0.5), 2.8, "interval masked in assembly v1.0.2 (run of N; its records are outside the run of record)", "gap")
    return F
M.legend = _legend
def _wrap_bold(P, parts, width, sep="  \u00b7  ", fontsize=M.FS):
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


def wait_memory(need_gb=1.0, floor_gb=0.7, max_min=float(os.environ.get('L90_WAIT_MIN', 5)), log=None):
    # one 600-dpi page holds about 0.3 GB: not a heavy step; the 1.5-GB rule of the lane is kept for the tree / network steps of Part 2
    t = time.time()
    while True:
        f = psutil.virtual_memory().available / 1e9
        if f >= need_gb:
            return f
        if f >= floor_gb and time.time() - t > 8:
            print(f"NOTE memory: {f:.2f} GB free after a short wait (< {need_gb}); a page render is light, continuing", flush=True); return f
        if time.time() - t > max_min * 60:
            raise SystemExit(f"STOP (memory): {f:.2f} GB free after {max_min} min")
        time.sleep(20)


def hw(fam, table):
    f = glob.glob(os.path.join(HW, fam, f"{table}_{fam}_*.tsv"))
    d = pd.read_csv(f[0], sep="\t", comment="#"); return d[d["view"] == VIEW].reset_index(drop=True) if "view" in d else d


def context(fam):
    p = C.paths(fam, dict(results=RES, bulk=OUT, bulk_2026_12=OUT, assignment_run=RUN))
    if not CHECK:
        why = D.check_run_of_record(p)
        if why:
            raise SystemExit("run of record refused by fc10: " + "; ".join(why))
        p["of_record"] = True
    with contextlib.redirect_stdout(io.StringIO()):
        cat = D.load_catalogue(p); asg = D.load_assignments(p); ann = D.annotate(cat, asg); oto = D.load_oto(p); leg, _ = D.group_legend(p, ann, write=False); pairs = D.locus_pairs(p, ann, oto)
    used = sorted(set(asg.assignment_run))
    if used != [RUN]:
        raise SystemExit(f"assignment rows come from {used}, expected only {RUN}")
    return dict(p=p, cat=cat, asg=asg, ann=ann, oto=oto, leg=leg, pairs=pairs)


def clusters(fam):
    n = hw(fam, "cluster_network_nodes"); c = n[n.node_kind == "cluster_locus"].copy()
    c = c.sort_values(["hap", "chrom", "start"]).reset_index(drop=True)
    c["short"] = [f"{fam}-{h[0]}{i + 1:02d}" for h in ("Gar", "Mac") for i in range(int((c.hap == h).sum()))]
    return c


def masked_overlap(hap, chrom, lo, hi):
    return [f"{ch}:{a}-{b}" for h, ch, a, b in C.MASKED if h == hap and ch == chrom and a < hi and b > lo]


def plan_pages(fam):
    """one page per lead cluster; the counterpart window of the other haplotype is the window of table neighbour_windows of the record
    (built from one-to-one pairs of neighbouring genes), widened to whole clusters of the family that it touches. A cluster that is
    wholly inside the window of an earlier page is not given a page of its own."""
    c = clusters(fam); w = hw(fam, "neighbour_windows"); w = w[w.lead_kind == "cluster"].set_index("lead_locus")
    pages = []; covered = set()
    order = pd.concat([c[c.hap == "Gar"].sort_values("n_copies", ascending=False), c[c.hap == "Mac"].sort_values("n_copies", ascending=False)])
    for r in order.itertuples():
        if r.node in covered:
            continue
        lead = r.hap; other = "Mac" if lead == "Gar" else "Gar"; pa = D._pad(r.start, r.end); la = (r.chrom, max(0, int(r.start) - pa), int(r.end) + pa)
        pg = dict(family=fam, lead=lead, lead_cluster=r.short, state_record=r.r5_state, reversed=False, window_state="", n_neighbour_pairs=0)
        pg.update({f"{lead}_chrom": la[0], f"{lead}_start": la[1], f"{lead}_end": la[2], f"{other}_chrom": "", f"{other}_start": 0, f"{other}_end": 0})
        if r.node in w.index:
            x = w.loc[r.node]
            if isinstance(x, pd.DataFrame):
                x = x[x.window_hap == other].iloc[0]
            pg["window_state"] = str(x.state); pg["n_neighbour_pairs"] = int(x.n_neighbour_pairs) if pd.notna(x.n_neighbour_pairs) else 0
            if pd.notna(x.window_chrom) and pd.notna(x.window_start) and str(x.window_chrom):
                ws, we = int(x.window_start), int(x.window_end); pg["rec_window"] = (str(x.window_chrom), ws, we)
                m = c[(c.hap == other) & (c.chrom == x.window_chrom) & (c.start < we + 200_000) & (c.end > ws - 200_000)]
                lo = min([ws] + list(m.start)); hi = max([we] + list(m.end)); cap = 3 * (r.end - r.start) + 1_500_000
                if hi - lo > cap:
                    lo, hi = ws, we
                pb = D._pad(lo, hi); pg.update({f"{other}_chrom": x.window_chrom, f"{other}_start": max(0, int(lo) - pb), f"{other}_end": int(hi) + pb, "reversed": bool(x.reversed)})
        on = []
        for h in ("Gar", "Mac"):
            if not pg[f"{h}_chrom"]:
                continue
            m = c[(c.hap == h) & (c.chrom == pg[f"{h}_chrom"]) & (c.start < pg[f"{h}_end"]) & (c.end > pg[f"{h}_start"])]
            for q in m.itertuples():
                whole = q.start >= pg[f"{h}_start"] and q.end <= pg[f"{h}_end"]
                rw = pg.get("rec_window"); beyond = 0
                if rw and h != lead and q.chrom == rw[0]:
                    beyond = max(0, rw[1] - int(q.end), int(q.start) - rw[2])
                on.append(dict(short=q.short, node=q.node, hap=h, chrom=q.chrom, start=int(q.start), end=int(q.end), n_copies=int(q.n_copies), state=q.r5_state, whole=bool(whole), beyond_bp=int(beyond),
                               W32=str(q.W32_cluster_ids) if pd.notna(q.W32_cluster_ids) else "", n_residual=int(q.n_residual_groups_HOG) if pd.notna(q.n_residual_groups_HOG) else 0))
                if whole:
                    covered.add(q.node)
        covered.add(r.node); pg["clusters"] = on; pages.append(pg)
    # priority: the TRIM16-like locus first, then by copies of the lead cluster
    def key(pg):
        t16 = fam == "TRIM" and pg.get("Gar_chrom") == "C_gar_LG02" and pg.get("Gar_start", 0) < 5_565_938 and pg.get("Gar_end", 0) > 3_769_897 and pg["lead"] == "Gar" and any(x["n_copies"] >= 40 for x in pg["clusters"])
        return (0 if t16 else 1, -max(x["n_copies"] for x in pg["clusters"] if x["short"] == pg["lead_cluster"]))
    pages.sort(key=key)
    for i, pg in enumerate(pages):
        pg["page"] = i + 1; pg["locus_pair_id"] = f"{fam}_P{i + 1:02d}"
    return pages, c


def mb(a, b):
    return f"{a / 1e6:.2f}\u2013{b / 1e6:.2f} Mb"


def footer(fig):
    fig.text(0.997, 0.0035, FOOT, color="#c0392b", fontweight="bold", fontsize=7.0, ha="right", va="bottom")


def save_page(fig, base):
    footer(fig); fig.savefig(base + ".png", dpi=DPI); fig.savefig(base + ".pdf")


def values_table(tabs, info, pg, mem, path, head):
    cp = tabs["copies"]; inw = cp[cp.role == "in the plotted neighbourhood"].copy(); lab = info.get("label_of_copy", {}); drawn = set(info.get("expected_ids", []))
    mm = mem.drop_duplicates("copy_id").set_index("copy_id") if len(mem) else pd.DataFrame()
    short_of = {x["node"]: x["short"] for x in pg.get("clusters", [])}
    rows = []
    for r in inw.itertuples():
        hwrow = mm.loc[r.copy_id] if len(mm) and r.copy_id in mm.index else None
        node = str(hwrow.R4_locus) if hwrow is not None else ""
        rows.append(dict(page=pg["locus_pair_id"], record="family copy", haplotype=r.haplotype, chromosome=r.chromosome, start=int(r.start), end=int(r.end), strand=r.strand, id=r.copy_id, gene_id=r.gene_id,
                         description=r.description, drawn=r.copy_id in drawn, label_on_page=lab.get(r.copy_id, ""), tree_group_id=r.group_id if r.assignment_status in C.GROUPED else "",
                         tree_group_kind={"assigned": "group", "assigned_residual": "residual", "residual_singleton": "singleton"}.get(r.assignment_status, ""), discovery_route=getattr(r, "discovery_source", ""), residual_group=r.group_residual, state_on_page=C.STATE_CLASS.get(r.assignment_status, r.assignment_status), assignment_state_record=r.assignment_state,
                         reason_code=r.reason_code, orthogroup=r.orthogroup, cluster=short_of.get(node, "") if hwrow is not None and str(hwrow.R4_locus_kind) == "cluster" else "",
                         cluster_locus_record=node, in_hogweave_universe=hwrow is not None, copy_class=r.copy_class, membership_state=r.membership_state,
                         nested_in=getattr(r, "nested_in", ""), in_named_universe=getattr(r, "in_named_universe", ""), masked_interval=";".join(masked_overlap(r.haplotype, r.chromosome, r.start, r.end))))
    for r in tabs["neighbours"].itertuples():
        rows.append(dict(page=pg["locus_pair_id"], record="neighbouring gene (" + r.neighbour_class + ")", haplotype=r.haplotype, chromosome=r.chromosome, start=int(r.start), end=int(r.end), strand=r.strand, id=r.gene_id,
                         gene_id=r.gene_id, description=r.description, drawn=True, label_on_page=r.label if r.neighbour_class.startswith("supported") else ""))
    d = pd.DataFrame(rows).sort_values(["haplotype", "chromosome", "start"])
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("# " + head + "\n"); d.to_csv(fh, sep="\t", index=False)
    return d


def page_counts(tabs):
    cp = tabs["copies"]; inw = M.mark_nested(cp[cp.role == "in the plotted neighbourhood"].reset_index(drop=True)); k = inw[inw.nested_in == ""]
    g = k[k.assignment_status.isin(C.GROUPED)]
    out = dict(n_Gar=int((k.haplotype == "Gar").sum()), n_Mac=int((k.haplotype == "Mac").sum()), n_tree_groups=int(g.group_id.nunique()),
               n_residual_groups=int(g[g.group_residual == "yes"].group_id.nunique()), copies_in_tree_groups=int(len(g)), copies_in_residual_groups=int((g.group_residual == "yes").sum()),
               copies_without_tree_group=int(len(k) - len(g)), nested_records=int((inw.nested_in != "").sum()),
               groups_in_both_haplotypes=int((g.groupby("group_id").haplotype.nunique() == 2).sum()) if len(g) else 0,
               states=json.dumps(k.assignment_status.map(lambda s: C.STATE_CLASS.get(s, s)).value_counts().to_dict()))
    return out


def render_map(ctx, pg, mem, force=False):
    import matplotlib.pyplot as plt
    p = ctx["p"]; fam = p["family"]; pid = pg["locus_pair_id"]; d = os.path.join(OUT, fam); os.makedirs(d, exist_ok=True)
    over = TITLE_OVERRIDE.get(pid) if CHECK else None
    base = os.path.join(d, f"L90_locus_map_{pid}_{pg['lead_cluster']}_{DATE}" + (SUFFIX if over else "")); done = base + ".done.json"
    if os.path.exists(done) and not force:
        return json.load(open(done, encoding="utf-8"))
    wait_memory(); t = time.time(); other = "Mac" if pg["lead"] == "Gar" else "Gar"; placed = bool(pg[f"{other}_chrom"])
    pair = dict(pg)
    if not placed:                                   # no window on the other haplotype: its track is not drawn (render_fragments, one row)
        pair[f"{other}_chrom"] = "none"; pair[f"{other}_start"] = 0; pair[f"{other}_end"] = 1
    tabs = D.build_pair(p, ctx["ann"], ctx["oto"], pair, ctx["leg"])
    try:
        tabs = F3.add_gaps(p, tabs) if placed else tabs
    except Exception as e:
        tabs["meta"]["gap_state"] = f"not read ({type(e).__name__})"
    cnt = page_counts(tabs); cl = pg["clusters"]
    def cwords(x):
        return f"{x['short']} ({'Cgar' if x['hap'] == 'Gar' else 'Cmac'} LG{x['chrom'][-2:]} {mb(x['start'], x['end'])}, {x['n_copies']} copies" + ("" if x["whole"] else ", partly in the window") + ")"
    flags = []
    lead = [x for x in cl if x["short"] == pg["lead_cluster"]][0]; oth = [x for x in cl if x["hap"] == other]
    nsup = int(tabs["meta"].get("n_supported_neighbour_pairs", 0)); drawn_w = f"{nsup if nsup else 'none'} drawn as links on this page"
    if not placed:
        flags.append("counterpart not placed")
    elif "widened" in pg["window_state"]:
        pass
    elif not oth:
        flags.append(f"counterpart region placed from {pg['n_neighbour_pairs']} one-to-one pairs of neighbouring genes ({drawn_w}); no cluster of the family in it (not evidence of absence)")
    else:
        flags.append(f"counterpart window of the record from {pg['n_neighbour_pairs']} one-to-one pairs of neighbouring genes ({drawn_w})")
    for x in oth:
        if x.get("beyond_bp", 0) > 0:
            flags.append(f"{x['short']} lies {x['beyond_bp'] / 1e3:.0f} kb beyond the counterpart window of the record; drawn in the 200-kb widening")
    if "widened" in pg["window_state"]:
        flags.append(f"counterpart not placed with support: the window drawn is built from {pg['n_neighbour_pairs']} one-to-one pairs within the 1-Mb reach (0 within 300 kb), state 'unresolved' in the record")
    if pg["reversed"]:
        flags.append("Cmac track drawn right to left")
    mk = [m_ for h in ("Gar", "Mac") if pg[f"{h}_chrom"] and pg[f"{h}_chrom"] != "none" for m_ in masked_overlap(h, pg[f"{h}_chrom"], pg[f"{h}_start"], pg[f"{h}_end"])]
    if mk:
        flags.append("window overlaps an LG15 interval masked in assembly v1.0.2: " + ", ".join(mk))
    sub = [("Clusters of the check run on this page: " if CHECK else "Clusters of the run of record on this page: ") + cwords(cl[0])] + [cwords(x) for x in cl[1:8]] + ([f"and {len(cl) - 8} more (INDEX table)"] if len(cl) > 8 else []) + [
           f"tree groups (label {'C' if CHECK else 'H'}, at the ancestor of the two species): {cnt['n_tree_groups']}, of them residual groups: {cnt['n_residual_groups']}; records without a tree group (grey marks): {cnt['copies_without_tree_group']} of {cnt['n_Gar'] + cnt['n_Mac']}",
           "counts in the title = catalogue records drawn inside the window, second records overlapping a copy left out", "counts beside a cluster id = copies of the cluster in the table of the run"]
    if CHECK:          # a check run is never called the record
        flags = [f_.replace("of the record", "of the check run").replace("in the record", "in the check run") for f_ in flags]
    sub += flags + [RUNLINE]
    sub = [q for s_ in sub for q in ([s_] if len(s_) <= 150 else [x_ + (";" if i_ < s_.count("; ") else "") for i_, x_ in enumerate(s_.split("; "))])]          # a part longer than the page is cut at its semicolons (the renderer wraps between parts only)
    tf = f"{C.FAMILY_NAME[fam]}, locus map {pid.split('_')[1]}"
    if over:
        tf = f"{over[0]}, locus map {pid.split('_')[1]}"; sub = [x_ + (":" if i_ == 0 and ": " in over[1] else "") for i_, x_ in enumerate(over[1].split(": ", 1))] + sub
    kw = dict(outbase=base, stamp="CHECK RUN, not of record; DRAFT: not placed" if CHECK else "DRAFT: not placed", dpi=DPI, formats=(), detail="diagnostic", subtitle=sub)
    audit_note = ""
    def call(strict):
        if placed:
            if over:
                k3 = dict(kw); k3["stamp"] = "CHECK RUN, not of record"
                return M.render_pair(tabs, title_parts=[over[0].split(" (")[0] + ",", f"locus map {pid.split('_')[1]}" + (" (" + over[0].split(" (")[1] if " (" in over[0] else "") + f": {cnt['n_Gar']} and {cnt['n_Mac']} copies", f"on {M.CG} LG{pg['Gar_chrom'][-2:]} and {M.CM} LG{pg['Mac_chrom'][-2:]}"], strict=strict, **k3)
            return M.render_pair(tabs, title_family=tf, strict=strict, **kw)
        fr = pd.DataFrame([dict(haplotype=pg["lead"], chromosome=pg[f"{pg['lead']}_chrom"], start=pg[f"{pg['lead']}_start"], end=pg[f"{pg['lead']}_end"])])
        k2 = {k: v for k, v in kw.items() if k != "detail"}
        return M.render_fragments(tabs, fr, title_parts=[tf + ":", f"{cnt['n_' + pg['lead']]} records on " + (M.CG if pg["lead"] == "Gar" else M.CM) + f" LG{pg[pg['lead'] + '_chrom'][-2:]};", "counterpart not placed"], strict=strict, pad_frac=0.0, **k2)
    STATE.update(letters=True, mask_drawn=False, insets_note=False, end_coords=False)
    try:
        rows, info = call(True)
    except R.AuditError as e:
        first = str(e)[:300]
        try:                                          # second try, strict audit: the letters of the discovery route are left off (they overprint at this density)
            STATE.update(letters=False, mask_drawn=False)
            kw["subtitle"] = sub + ["letters of the discovery route of unannotated candidates are not drawn on this page (they overprint at this density): column discovery_route of the values table"]
            rows, info = call(True); audit_note = "strict audit passed with the discovery letters left off; with them: " + first
        except R.AuditError as e2:
            audit_note = str(e2)[:600]; rows, info = call(False)
    fig = info["fig"]; save_page(fig, base); plt.close(fig); STATE.update(letters=True)
    vt = values_table(tabs, info, pg, mem, base + "_VALUES_SHOWN.tsv",
                      f"Lane L90, {DATE}. Records drawn on locus map {pid} ({C.FAMILY_NAME[fam]}); tree groups of the run {RUN} ({RUNLINE}); clusters of view {VIEW}; label_on_page = H label local to this page. DRAFT, not placed.")
    D.write_tables(tabs, os.path.join(d, "source_data"), f"L90_source_data_{pid}_{DATE}")
    rec = dict(page=pg["page"], page_id=pid, family=fam, lead_haplotype=pg["lead"], lead_cluster=pg["lead_cluster"], clusters_on_page="; ".join(x["short"] for x in cl),
               cluster_coordinates="; ".join(f"{x['short']}={x['chrom']}:{x['start']}-{x['end']}" for x in cl), cluster_copies_record="; ".join(f"{x['short']}={x['n_copies']}" for x in cl),
               cluster_state_record="; ".join(f"{x['short']}={x['state']}" for x in cl), catalogue_cluster_ids="; ".join(f"{x['short']}={x['W32']}" for x in cl if x["W32"]),
               Gar_window=f"{pg['Gar_chrom']}:{pg['Gar_start']}-{pg['Gar_end']}" if pg["Gar_chrom"] else "counterpart not placed",
               Mac_window=f"{pg['Mac_chrom']}:{pg['Mac_start']}-{pg['Mac_end']}" if pg["Mac_chrom"] else "counterpart not placed",
               n_records_Gar=cnt["n_Gar"], n_records_Mac=cnt["n_Mac"], n_tree_groups=cnt["n_tree_groups"], n_residual_groups=cnt["n_residual_groups"], n_groups_in_both_haplotypes=cnt["groups_in_both_haplotypes"],
               copies_in_tree_groups=cnt["copies_in_tree_groups"], copies_in_residual_groups=cnt["copies_in_residual_groups"], records_without_tree_group=cnt["copies_without_tree_group"], nested_records_not_counted=cnt["nested_records"],
               states_on_page=cnt["states"], flags=" | ".join(flags), window_state_record=pg["window_state"], n_neighbour_pairs_record=pg["n_neighbour_pairs"],
               audit_fail=int((rows.status == "FAIL").sum()), audit_warn=int((rows.status == "WARN").sum()), audit_note=audit_note, width_mm=round(info["width_mm"], 1), height_mm=round(info["height_mm"], 1),
               png=base + ".png", pdf=base + ".pdf", values_shown=base + "_VALUES_SHOWN.tsv", audit_file=info.get("audit_file", ""), seconds=round(time.time() - t, 1), layer="tree groups of record + orthogroup strip")
    json.dump(rec, open(done, "w", encoding="utf-8"), indent=1)
    return rec


def cmd_maps(a):
    ctx = context(a.family); pages, c = plan_pages(a.family); mem = hw(a.family, "locus_membership"); n = 0
    cw = c[["short", "node", "hap", "chrom", "start", "end", "n_copies", "r5_state", "W32_cluster_ids", "n_residual_groups_HOG", "composition_HOG", "composition_OG"]]
    cw.to_csv(os.path.join(RES, f"CLUSTER_SHORT_IDS_{a.family}_{TAG}_{DATE}.tsv"), sep="\t", index=False)
    for pg in pages:
        if a.only and pg["locus_pair_id"] not in a.only.split(","):
            continue
        try:
            rec = render_map(ctx, pg, mem, force=a.force)
            print(pg["locus_pair_id"], rec["clusters_on_page"], rec["n_records_Gar"], rec["n_records_Mac"], "groups", rec["n_tree_groups"], "res", rec["n_residual_groups"], "fail", rec["audit_fail"], rec["seconds"], "s", rec["flags"][:80], flush=True)
        except SystemExit:
            raise
        except Exception as e:
            import traceback; traceback.print_exc(); print(pg["locus_pair_id"], "NOT RENDERED:", type(e).__name__, str(e)[:300], flush=True)
            json.dump(dict(page=pg["page"], page_id=pg["locus_pair_id"], family=a.family, lead_cluster=pg["lead_cluster"], error=f"{type(e).__name__}: {str(e)[:400]}"), open(os.path.join(OUT, a.family, f"L90_locus_map_{pg['locus_pair_id']}.failed.json"), "w"))
        n += 1
        if a.limit and n >= a.limit:
            break


def cmd_merge(a):
    import pymupdf
    fam = a.family; pages, c = plan_pages(fam); recs = []; miss = []
    for pg in pages:
        f = sorted(glob.glob(os.path.join(OUT, fam, f"L90_locus_map_{pg['locus_pair_id']}_*.done.json")), key=lambda x: (x.endswith("_b.done.json"), x))          # a re-titled page (_b) replaces the first one
        if f:
            recs.append(json.load(open(f[-1], encoding="utf-8")))
        else:
            miss.append(dict(page_id=pg["locus_pair_id"], lead_cluster=pg["lead_cluster"], state="not rendered"))
    out = os.path.join(OUT, f"L90_LOCUS_MAPS_{fam}_{TAG}_{DATE}{SUFFIX}.pdf"); doc = pymupdf.open()
    for r in recs:
        with pymupdf.open(r["pdf"]) as s:
            doc.insert_pdf(s)
    doc.save(out); doc.close()
    idx = os.path.join(RES, f"INDEX_locus_maps_{fam}_{TAG}_{DATE}{SUFFIX}.tsv")
    with open(idx, "w", encoding="utf-8", newline="") as fh:
        fh.write(f"# Lane L90, {DATE}. Locus maps of the cluster loci of {C.FAMILY_NAME[fam]} {'on the run of record' if not CHECK else 'CHECK RUN, NOT OF RECORD: ' + CHECKLINE} ({RUN}; view {VIEW}); renderer {C.VERSION} (imported, supplementary version). One row per page of {out}. Counts n_records_* = catalogue records (supported + candidate) drawn in the window, second records overlapping a copy not counted. DRAFT, not placed.\n")
        pd.DataFrame(recs).to_csv(fh, sep="\t", index=False)
    cov = {s for r in recs for s in r["clusters_on_page"].split("; ")}
    print("merged", len(recs), "pages ->", out); print("index", idx); print("clusters of the run:", len(c), "| on a page:", len(cov & set(c.short)), "| not on any page:", sorted(set(c.short) - cov), "| pages missing:", miss)


def cmd_list(a):
    for fam in ([a.family] if a.family else ["TRIM", "CTL"]):
        pages, c = plan_pages(fam); print(f"== {fam}: {len(c)} cluster loci ({(c.hap == 'Gar').sum()} Gar, {(c.hap == 'Mac').sum()} Mac) -> {len(pages)} pages")
        for pg in pages:
            print(f"  {pg['locus_pair_id']} lead {pg['lead_cluster']} | Gar {pg['Gar_chrom']}:{pg['Gar_start']}-{pg['Gar_end']} | Mac {pg['Mac_chrom']}:{pg['Mac_start']}-{pg['Mac_end']} | rev {pg['reversed']} | " + ", ".join(f"{x['short']}({x['n_copies']}{'' if x['whole'] else '~'})" for x in pg["clusters"]) + " | " + pg["window_state"][:50])


# ------------------------------------------------------------------ TRIM16-like locus, Fig. 3C layout, members of the cluster table of record
def record_members():
    """union of the members of the three TRIM labels (GFC007, GFC008, GFC009) in the cluster table of record over the span of the Fig. 3C locus
    (same selection as lane L61 probe_trim16_45_41_vs_union.py, verified by lane L77: 44 / 40)"""
    d = pd.read_csv(CLUSTER_TABLE, sep="\t", comment="#"); u = {"Gar": set(), "Mac": set()}
    span = {"Gar": ("C_gar_LG02", 3769897, 5570000), "Mac": ("C_mac_LG08", 40859076, 42048471)}
    for r in d[d.gfc_id.isin(["GFC007", "GFC008", "GFC009"])].itertuples():
        ch, lo, hi = span[r.hap]
        if r.chrom == ch and r.start < hi and r.end > lo:
            u[r.hap] |= set(str(r.gids).split(";"))
    return u


def cmd_fig3c(a):
    import matplotlib.pyplot as plt
    ctx = context("TRIM"); p = ctx["p"]; wait_memory()
    tabs, frags = F3.trim16_tabs(ctx); cp = tabs["copies"]; u = record_members(); inw = cp.role == "in the plotted neighbourhood"
    before = {h: int((inw & (cp.haplotype == h) & cp.in_named_universe).sum()) for h in ("Gar", "Mac")}
    gid = cp.gene_id.astype(str).str.replace("gene-", "", regex=False)
    keep = pd.Series([bool(n) and (g in u[h]) for n, g, h in zip(cp.in_named_universe, gid, cp.haplotype)], index=cp.index)
    dropped = cp[inw & cp.in_named_universe & ~keep][["haplotype", "copy_id", "gene_id", "chromosome", "start", "end", "assignment_state"]]
    cp["in_named_universe"] = keep; tabs["copies"] = cp
    after = {h: int((inw & (cp.haplotype == h) & cp.in_named_universe).sum()) for h in ("Gar", "Mac")}
    missing = {h: sorted(u[h] - set(gid[inw & (cp.haplotype == h) & keep])) for h in u}
    print("named copies before", before, "after", after, "| members of the record table:", {h: len(u[h]) for h in u}, "| record members without a drawn copy:", missing); print(dropped.to_string())
    if after != {"Gar": 44, "Mac": 40}:
        raise SystemExit(f"the members of the cluster table of record give {after}, not 44 / 40: nothing drawn")
    tabs["meta"]["named_universe"]["expected"] = after
    tabs["meta"]["named_universe"]["detail"] = "members of the cluster table of record (clusters_bp_gap_500kb_v1.0.2_2026-12-01.tsv; union of the three TRIM labels over the locus)"
    d = os.path.join(OUT, "FIG3C_layout_TRIM16_LG02_LG08"); os.makedirs(d, exist_ok=True)
    ex = [dict(check="copies_counted_follow_the_cluster_table_of_record", status="PASS", value=f"{after['Gar']} / {after['Mac']}", expected="44 / 40 (lanes L61, L77; decision H58)",
               detail="dropped from the 45 / 41 of the earlier table: " + "; ".join(f"{r.copy_id} ({r.assignment_state})" for r in dropped.itertuples()))]
    fw = "TRIM16-like copy"; rw = "run of consecutive copies on one strand"; recs = []
    title = ["Internal organization of the TRIM16-like gene cluster:", f"{after['Gar']} and {after['Mac']} copies", f"on {M.CG} LG02 and {M.CM} LG08"]
    pg = dict(locus_pair_id="TRIM16_LG02_LG08", clusters=[])
    mem = hw("TRIM", "locus_membership"); c = clusters("TRIM"); W = tabs["meta"]["windows"]
    for h in ("Gar", "Mac"):
        for q in c[(c.hap == h) & (c.chrom == W[h][0]) & (c.start < W[h][2]) & (c.end > W[h][1])].itertuples():
            pg["clusters"].append(dict(short=q.short, node=q.node))
    nm = cp[inw & cp.in_named_universe.astype(bool) & cp.assignment_status.isin(C.GROUPED)]; big = nm.group_id.value_counts()
    gid0 = big.index[0]; n0 = int(big.iloc[0]); res0 = bool((nm[nm.group_id == gid0].group_residual == "yes").all()); ntot = after["Gar"] + after["Mac"]
    h1line = (f"The largest tree group ({n0} of the {ntot} copies; label H1) is a RESIDUAL group: the tree of record does not split these copies into separate ancestral genes" if res0
              else f"The largest tree group holds {n0} of the {ntot} copies")
    print("largest group", gid0, n0, "residual:", res0)
    for detail, name, dpi, tparts, letter in (("main", f"Fig3C_layout_TRIM16like_44_40_main_{DATE}", 1200, title, "C"),
                                               ("diagnostic", f"Fig3C_layout_TRIM16like_44_40_supplementary_all_records_{DATE}", 600,
                                                ["TRIM16-like gene cluster, supplementary version of the Fig. 3C layout:", f"the {after['Gar']} and {after['Mac']} copies of the main page and every further catalogue record", f"on {M.CG} LG02 and {M.CM} LG08"], None)):
        base = os.path.join(d, name)
        if a.only and detail not in a.only.split(","):
            continue
        STATE.update(letters=True, mask_drawn=False, insets_note=True, end_coords=(detail == "main"))          # supplementary version: the slot holds the discovery letters; its ends are in the line "Drawn, left to right"
        rows, info = M.render_pair(tabs, outbase=base, title_parts=tparts, stamp="DRAFT: not placed", letter=letter, dpi=dpi, strict=True, family_words=fw, audit_rows=ex, inset=True, run_words=rw, detail=detail, formats=(),
                                   subtitle=[h1line] if detail == "main" else [h1line, "supplementary version: every catalogue record, orthogroup strip, discovery letters, reason codes", RUNLINE])
        STATE.update(insets_note=False, end_coords=False)
        fig = info["fig"]; footer(fig); fig.savefig(base + ".png", dpi=dpi); fig.savefig(base + ".pdf"); plt.close(fig)
        vt = values_table(tabs, info, pg, mem, base + "_VALUES_SHOWN.tsv", f"Lane L90, {DATE}. TRIM16-like locus, Fig. 3C layout ({detail}); copies counted = members of the cluster table of record (44 / 40); tree groups of {RUN}. DRAFT, not placed.")
        sz = E.size_table(p, tabs, ctx["cat"], labels=info.get("label_of_copy", {})); sz = sz[sz.copy_id.isin(set(info["expected_ids"]))]; E.write_size_table(sz, base + "_SIZES_per_copy.tsv", head=f"Figure: {name}."); M.crosswalk(tabs, info, base + "_LABEL_CROSSWALK.tsv")
        a_ = rows.set_index("check")
        recs.append(dict(what=f"TRIM16-like locus, Fig. 3C layout, {detail} version", png=base + ".png", pdf=base + ".pdf", copies_counted=json.dumps(info.get("copies_counted", "")),
                         glyphs_by_state=str(a_["detail"].get("glyphs_by_state", "")), glyphs_drawn=str(a_["value"].get("one_glyph_per_copy_drawn", "")), left_out=len(info.get("not_drawn", [])), nested=len(info.get("nested", [])),
                         insets=json.dumps(info.get("insets", {})), anchors_named=info.get("anchors_named", ""), width_mm=round(info["width_mm"], 1), height_mm=round(info["height_mm"], 1), audit_fail=int((rows.status == "FAIL").sum()),
                         audit_warn=int((rows.status == "WARN").sum()), audit_file=info.get("audit_file", ""), values_shown=base + "_VALUES_SHOWN.tsv", dropped_from_45_41="; ".join(dropped.copy_id)))
        print(json.dumps(recs[-1], indent=0)[:1500], flush=True)
    D.write_tables(tabs, os.path.join(d, "source_data"), f"L90_fig3C_layout_source_data_{DATE}")
    f = os.path.join(RES, f"INDEX_fig3C_layout_TRIM16like_44_40_{DATE}.tsv")
    with open(f, "w", encoding="utf-8", newline="") as fh:
        fh.write(f"# Lane L90, {DATE}. TRIM16-like locus in the Fig. 3C layout (renderer {C.VERSION}, function ms.render_pair as for the record render of 1 Dec), copies counted = members of the cluster table of record (44 / 40). Candidate replacement of the Fig. 3C picture; NOT placed.\n")
        pd.DataFrame(recs).to_csv(fh, sep="\t", index=False)
    print("index", f)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("list", "maps", "merge", "fig3c")); ap.add_argument("--family"); ap.add_argument("--only"); ap.add_argument("--limit", type=int, default=0); ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    if a.cmd in ("maps", "merge") and not a.family:
        raise SystemExit("--family TRIM or CTL")
    {"list": cmd_list, "maps": cmd_maps, "merge": cmd_merge, "fig3c": cmd_fig3c}[a.cmd](a)


if __name__ == "__main__":
    main()
