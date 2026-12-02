"""Lane L90, 2 Dec 2026. Locus maps of the cluster classes that have NO tree groups of record (every catalogue label except the
TRIM family and C-type lectin): the same page as the record maps (renderer fc10, imported: data.build_pair + ms.render_pair,
supplementary version), with the ORTHOGROUP LAYER ONLY. Stated on every page.

Universe of a class = member genes of one catalogue label (W33 membership_genome.tsv, the table behind the cluster table of record);
clusters = rows of the cluster table of record (L21 inputs_derived\\clusters_bp_gap_500kb_v1.0.2_2026-12-01.tsv: 500-kb rule, >= 3
members of one label); counterpart window = one-to-one pairs of the NEIGHBOURING genes (fc10.data._partner_window, as for the
record pages). Order of the classes: labels that hold an orthogroup named in the seven declared reasons of lane L75 (order of that
table), then by the number of clustered copies.

  python -B -X utf8 l90_locus_maps_og_classes.py list
  python -B -X utf8 l90_locus_maps_og_classes.py maps [--labels GFC053,GFC001] [--minutes 60] [--max-pages-per-class 6]
  python -B -X utf8 l90_locus_maps_og_classes.py merge"""
import sys, os, json, time, argparse, glob, re
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
import l90_locus_maps_record as L
from l90_locus_maps_record import C, D, M, R

W33 = r"F:\data\manuscript_ready\_worklines_2026-11-26\W33_family_graph_resolutions\work\membership_genome.tsv"
GENES = r"F:\data\manuscript_ready\_worklines_2026-11-26\W33_family_graph_resolutions\work\genes_all.tsv"
L75 = os.path.join(L.WL, "L75_find_deep_dive_families_by_declared_reason", "RESULTS", "CANDIDATES_by_reason_2026-12-02.tsv")
OUT = os.path.join(os.path.dirname(L.OUT), "locus_maps_orthogroup_layer_only")
RECORD_LABELS = {"GFC007", "GFC008", "GFC009", "GFC003", "GFC005"}          # unit labels of the two families of record: drawn by l90_locus_maps_record.py
NOTE = "ORTHOGROUP LAYER ONLY: this class has no tree groups of record (tree groups of record exist for the TRIM family and C-type lectin only)"
L.WORDS = L.WORDS + (("not in a tree (code: recorded reason)", "member gene; no tree group of record for this class"), ("not in a tree", "member gene; no tree group of record for this class"),
                     ("family gene", "member gene of the class"), ("Group labels: C, groups not from the run of record", "No tree-group labels on this page (orthogroup layer only)"),
                     ("run none", "clusters: cluster table of record, assembly v1.0.2"), ("labels numbered along this page (crosswalk file beside the figure)", "orthogroups: OrthoFinder, 17 species"),
                     ("states and reasons of copies outside the trees: ", "tree groups: "))
NWORDS = 7
# the replacement list is read at drawing time by the patched Page.t of l90_locus_maps_record
_t1 = R.Page.t
def _t(self, x, y, s, kind="text", **kw):
    if isinstance(s, str):
        for a, b in L.WORDS[-NWORDS:]:
            s = s.replace(a, b)
    return _t1(self, x, y, s, kind=kind, **kw)
R.Page.t = _t


# ---- style v2 (classes rendered from the third piece on): no per-copy mark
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
        if s.startswith("Not in a fragment"):          # line of render_fragments that has no meaning on a single-track page of one window
            s = ""
    return _t2(self, x, y, s, kind=kind, **kw)
R.Page.t = _tv2
def plan_none(seg, cp, lab, xlo, xhi, tmax=3, codes_on=True):
    return dict(idx=[], xs=[], gx=np.array([]), tier=np.array([], int), mode="stagger", nt=0, labs=[], codes=[], ws=[])
def draw_none(K, seg, yt, up, cp, plan):
    return None


def load():
    m = pd.read_csv(W33, sep="\t", comment="#", dtype=str).fillna(""); m["start"] = m.start.astype(int); m["end"] = m.end.astype(int)
    c = pd.read_csv(L.CLUSTER_TABLE, sep="\t", comment="#"); c = c[~c.gfc_id.isin(RECORD_LABELS)].copy()
    return m, c


def class_order(m, c):
    reason = {}
    if os.path.exists(L75):
        d = pd.read_csv(L75, sep="\t", comment="#", dtype=str).fillna("")
        for i, r in enumerate(d.itertuples()):
            for og in re.findall(r"OG\d{7}", r.orthogroup):
                for g in sorted(set(m[m.og.str.contains(og)].gfc_id)):
                    if (m[(m.gfc_id == g)].og.str.contains(og)).sum() >= 3:
                        reason.setdefault(g, (i, r.reason + " (rank " + r.rank + "; " + og + ")"))
            for g in re.findall(r"GFC\d{3}", r.orthogroup + " " + r.name):
                reason.setdefault(g, (i, r.reason + " (rank " + r.rank + ")"))
    tot = c.groupby("gfc_id").copies.sum()
    labs = [g for g in tot.index if g not in RECORD_LABELS]
    labs.sort(key=lambda g: (0, reason[g][0]) if g in reason else (1, -int(tot[g])))
    return labs, reason


def synth_ann(m, lab):
    x = m[m.gfc_id == lab].drop_duplicates(["hap", "gid"]).copy(); n = len(x); e = [""] * n
    gd = {}
    try:
        if not hasattr(synth_ann, "g"):
            g = pd.read_csv(GENES, sep="\t", comment="#", dtype=str).fillna(""); k = [c_ for c_ in g.columns if c_ in ("gid", "gene", "gene_id")][0]
            dcol = [c_ for c_ in g.columns if "desc" in c_.lower()]; hcol = [c_ for c_ in g.columns if c_ in ("hap", "haplotype")]
            synth_ann.g = {(r[hcol[0]] if hcol else "", r[k]): (r[dcol[0]] if dcol else "") for _, r in g.iterrows()}
        gd = synth_ann.g
    except Exception as ex:
        print("NOTE: gene descriptions not read:", ex)
    a = pd.DataFrame(dict(copy_id=x.hap + ":" + x.gid, hap=x.hap, chrom=x.chrom, start=x.start, end=x.end, strand=x.strand, gene_id=x.gid,
                          description=[gd.get((h, g), gd.get(("", g), "")) or f for h, g, f in zip(x.hap, x.gid, x.fam)], copy_class="annotated protein-coding", membership_state="supported",
                          orthogroup=x.og.str.split(r"[;,| ]").str[0], seq_id="", physical_locus_id=x.cluster_id, plotted=True, assignment_status="not_in_a_tree", assignment_state="no tree group of record for this class",
                          assignment_note="class without a tree-group run of record", reason_text="class without a tree-group run of record", reason_code="", discovery_source="L", assignment_version=""))
    for k in ("subset_id", "scheme", "taxonomic_level", "group_id", "group_kind", "group_stability", "node_cut_support", "group_root_node_id", "assignment_file", "assignment_run", "assignment_run_kind",
              "group_residual", "group_kind_source", "group_flags", "fallbacks"):
        a[k] = ""
    return a.reset_index(drop=True)


def plan(lab, c, oto):
    cc = c[c.gfc_id == lab].sort_values(["hap", "chrom", "start"]).reset_index(drop=True)
    cc["short"] = [f"{lab}-{h[0]}{i + 1:02d}" for h in ("Gar", "Mac") for i in range(int((cc.hap == h).sum()))]
    pages = []; covered = set(); side = {"Gar": "gar", "Mac": "mac"}
    for r in pd.concat([cc[cc.hap == "Gar"].sort_values("copies", ascending=False), cc[cc.hap == "Mac"].sort_values("copies", ascending=False)]).itertuples():
        if r.cluster_id in covered:
            continue
        lead = r.hap; other = "Mac" if lead == "Gar" else "Gar"; pa = D._pad(r.start, r.end); la = (r.chrom, max(0, int(r.start) - pa), int(r.end) + pa)
        pg = dict(family=lab, lead=lead, lead_cluster=r.short, reversed=False, window_state="no counterpart window from one-to-one neighbours", n_neighbour_pairs=0, state_record="")
        pg.update({f"{lead}_chrom": la[0], f"{lead}_start": la[1], f"{lead}_end": la[2], f"{other}_chrom": "", f"{other}_start": 0, f"{other}_end": 0})
        w = D._partner_window(oto, side[lead], side[other], r.chrom, int(r.start), int(r.end))
        if w is not None:
            mm = cc[(cc.hap == other) & (cc.chrom == w["chrom"]) & (cc.start < w["end"] + 200_000) & (cc.end > w["start"] - 200_000)]
            lo = min([w["start"]] + list(mm.start)); hi = max([w["end"]] + list(mm.end)); cap = 3 * (r.end - r.start) + 1_500_000
            if hi - lo > cap:
                lo, hi = w["start"], w["end"]
            pb = D._pad(lo, hi); pg.update({f"{other}_chrom": w["chrom"], f"{other}_start": max(0, int(lo) - pb), f"{other}_end": int(hi) + pb, "reversed": bool(w["reversed"]),
                                           "window_state": "window found from one-to-one neighbours", "n_neighbour_pairs": int(w["n_neighbour_pairs"])})
        on = []
        for h in ("Gar", "Mac"):
            if not pg[f"{h}_chrom"]:
                continue
            for q in cc[(cc.hap == h) & (cc.chrom == pg[f"{h}_chrom"]) & (cc.start < pg[f"{h}_end"]) & (cc.end > pg[f"{h}_start"])].itertuples():
                whole = q.start >= pg[f"{h}_start"] and q.end <= pg[f"{h}_end"]
                on.append(dict(short=q.short, node=q.cluster_id, hap=h, chrom=q.chrom, start=int(q.start), end=int(q.end), n_copies=int(q.copies), state="", whole=bool(whole), W32=q.cluster_id, n_residual=0))
                if whole:
                    covered.add(q.cluster_id)
        covered.add(r.cluster_id); pg["clusters"] = on; pages.append(pg)
    for i, pg in enumerate(pages):
        pg["page"] = i + 1; pg["locus_pair_id"] = f"{lab}_P{i + 1:02d}"
    return pages, cc


def render(p, ann, oto, pg, name, force=False, v2=False):
    import matplotlib.pyplot as plt
    lab = pg["family"]; pid = pg["locus_pair_id"]; d = os.path.join(OUT, lab); os.makedirs(d, exist_ok=True)
    base = os.path.join(d, f"L90_locus_map_OGlayer_{pid}_{pg['lead_cluster']}_{L.DATE}"); done = base + ".done.json"
    if os.path.exists(done) and not force:
        return json.load(open(done, encoding="utf-8"))
    L.wait_memory(); t = time.time(); other = "Mac" if pg["lead"] == "Gar" else "Gar"; placed = bool(pg[f"{other}_chrom"]); pair = dict(pg)
    if not placed:
        pair[f"{other}_chrom"] = "none"; pair[f"{other}_start"] = 0; pair[f"{other}_end"] = 1
    tabs = D.build_pair(p, ann, oto, pair, None); tabs["meta"]["family_name"] = name
    tabs["meta"]["reason_source"] = "none of record for this class"; tabs["meta"]["catalogue_version"] = f"label {lab}: member genes of the W33 membership table"
    cp = tabs["copies"]; inw = cp[cp.role == "in the plotted neighbourhood"]; nG = int((inw.haplotype == "Gar").sum()); nM = int((inw.haplotype == "Mac").sum()); cl = pg["clusters"]
    ogs = inw[inw.orthogroup != ""].orthogroup.value_counts()
    flags = []
    if not placed:
        flags.append("counterpart not placed")
    elif not [x for x in cl if x["hap"] == other]:
        flags.append(f"counterpart region placed from {pg['n_neighbour_pairs']} one-to-one pairs of neighbouring genes; no cluster of the class in it (not evidence of absence)")
    if pg["reversed"]:
        flags.append("Cmac track drawn right to left")
    mk = [m_ for h in ("Gar", "Mac") if pg[f"{h}_chrom"] for m_ in L.masked_overlap(h, pg[f"{h}_chrom"], pg[f"{h}_start"], pg[f"{h}_end"])]
    if mk:
        flags.append("window overlaps an LG15 interval masked in assembly v1.0.2: " + ", ".join(mk))
    def cw(x):
        return f"{x['short']} ({'Cgar' if x['hap'] == 'Gar' else 'Cmac'} LG{x['chrom'][-2:]} {L.mb(x['start'], x['end'])}, {x['n_copies']} copies" + ("" if x["whole"] else ", partly in the window") + ")"
    sub = ([NOTE, "member genes carry no mark above or below the track: their orthogroup is the strip beside the track"] if v2 else [NOTE]) + ["Clusters of the cluster table of record on this page (500-kb rule, 3 or more members of the label):"] + [cw(x) for x in cl[:8]] + ([f"and {len(cl) - 8} more (INDEX table)"] if len(cl) > 8 else []) + [
           f"orthogroups of the member genes drawn: {len(ogs)} (" + ", ".join(f"{k} {v}" for k, v in ogs.head(4).items()) + (", ..." if len(ogs) > 4 else "") + f"); members without an orthogroup: {int((inw.orthogroup == '').sum())} of {len(inw)}"] + flags
    short = name if len(name) <= 30 else name[:29].rstrip() + "…"          # a long class name ran under the stamp at the top right (21 pages of the first pass): cut here, full name in the INDEX
    tf = f"{name if v2 else short} ({lab}), locus map {pid.split('_')[1]}"
    kw = dict(outbase=base, stamp="DRAFT: not placed", dpi=L.DPI, formats=(), subtitle=sub); note = ""
    def call(strict):
        if placed:
            return M.render_pair(tabs, title_family=tf, strict=strict, detail="diagnostic", **kw)
        fr = pd.DataFrame([dict(haplotype=pg["lead"], chromosome=pg[f"{pg['lead']}_chrom"], start=pg[f"{pg['lead']}_start"], end=pg[f"{pg['lead']}_end"])])
        return M.render_fragments(tabs, fr, title_parts=[tf + ":", f"{nG if pg['lead'] == 'Gar' else nM} member genes on " + (M.CG if pg["lead"] == "Gar" else M.CM) + f" LG{pg[pg['lead'] + '_chrom'][-2:]};", "counterpart not placed"], strict=strict, pad_frac=0.0, **kw)
    keep = (M.plan_glyphs, M.draw_glyphs); STYLE["v2"] = bool(v2); na_n = None; ci0 = M.choose_inset; OM = []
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
        if OM:          # second pass with the note on the page (the inset is omitted in both passes)
            plt.close(info["fig"]); om_txt = "inset omitted on the " + " and the ".join("Cgar" if h_ == "Gar" else "Cmac" for h_ in OM) + " track: gene models longer than the inset window"
            flags.append(om_txt); kw["subtitle"] = sub + [om_txt]
            try:
                rows, info = call(True)
            except R.AuditError:
                rows, info = call(False)
    finally:
        M.plan_glyphs, M.draw_glyphs = keep; STYLE["v2"] = False; M.choose_inset = ci0
    fig = info["fig"]; L.save_page(fig, base); plt.close(fig)
    L.values_table(tabs, info, pg, pd.DataFrame(columns=["copy_id"]), base + "_VALUES_SHOWN.tsv", f"Lane L90, {L.DATE}. Genes drawn on locus map {pid} ({name}, label {lab}). {NOTE}. DRAFT, not placed.")
    rec = dict(page=pg["page"], page_id=pid, label=lab, class_name=name, lead_haplotype=pg["lead"], lead_cluster=pg["lead_cluster"], clusters_on_page="; ".join(x["short"] for x in cl),
               cluster_coordinates="; ".join(f"{x['short']}={x['chrom']}:{x['start']}-{x['end']}" for x in cl), cluster_copies_record="; ".join(f"{x['short']}={x['n_copies']}" for x in cl),
               catalogue_cluster_ids="; ".join(f"{x['short']}={x['W32']}" for x in cl),
               Gar_window=f"{pg['Gar_chrom']}:{pg['Gar_start']}-{pg['Gar_end']}" if pg["Gar_chrom"] else "counterpart not placed", Mac_window=f"{pg['Mac_chrom']}:{pg['Mac_start']}-{pg['Mac_end']}" if pg["Mac_chrom"] else "counterpart not placed",
               n_members_Gar=nG, n_members_Mac=nM, n_tree_groups="none of record", n_residual="none of record", n_orthogroups=len(ogs), orthogroups=json.dumps(ogs.to_dict()), members_without_orthogroup=int((inw.orthogroup == "").sum()),
               flags=" | ".join(flags), n_neighbour_pairs=pg["n_neighbour_pairs"], audit_fail=int((rows.status == "FAIL").sum()), audit_note=note, width_mm=round(info["width_mm"], 1), height_mm=round(info["height_mm"], 1),
               png=base + ".png", pdf=base + ".pdf", values_shown=base + "_VALUES_SHOWN.tsv", seconds=round(time.time() - t, 1), layer="orthogroup layer only", style="v2: no per-copy mark" if v2 else "v1: grey mark per member gene")
    if na_n is not None:
        rec["audit_na"] = na_n
    rec["inset_omitted"] = ";".join(OM)
    json.dump(rec, open(done, "w", encoding="utf-8"), indent=1)
    return rec


def cmd(a):
    m, c = load(); labs, reason = class_order(m, c); names = m.drop_duplicates("gfc_id").set_index("gfc_id").fam.to_dict()
    if a.labels:
        labs = a.labels.split(",")
    if a.cmd == "list":
        for i, g in enumerate(labs):
            x = c[c.gfc_id == g]; print(i + 1, g, names.get(g, ""), "| clusters Gar / Mac:", int((x.hap == "Gar").sum()), "/", int((x.hap == "Mac").sum()), "| clustered copies:", int(x.copies.sum()), "|", reason.get(g, ("", ""))[1])
        return
    if a.cmd in ("merge", "gallery"):
        import pymupdf
        allrecs = []; log = []
        for g in labs:
            fs = sorted(glob.glob(os.path.join(OUT, g, "*.done.json")))
            if not fs:
                continue
            recs = sorted([json.load(open(f, encoding="utf-8")) for f in fs], key=lambda r: r["page"]); doc = pymupdf.open()
            for r in recs:
                with pymupdf.open(r["pdf"]) as s:
                    doc.insert_pdf(s)
            out = os.path.join(OUT, f"L90_LOCUS_MAPS_OGlayer_{g}_{L.DATE}.pdf"); doc.save(out); doc.close()
            for r in recs:
                r["class_pdf"] = out; r["declared_reason_L75"] = reason.get(g, ("", ""))[1]
                na = int(r.pop("audit_na")) if "audit_na" in r else int("not applicable" in str(r.get("audit_note", "")))          # fix round 2 (VERIFIER2 C24): the one failing check does not apply to these pages; it is not reported as a failure
                r["audit_not_applicable"] = na; r["audit_fail_other_checks"] = int(r.pop("audit_fail", 0)) - na
            allrecs += recs
        f = os.path.join(L.RES, f"INDEX_locus_maps_orthogroup_layer_only_{L.DATE}.tsv")
        with open(f, "w", encoding="utf-8", newline="") as fh:
            fh.write(f"# Lane L90, {L.DATE}. Locus maps of cluster classes without tree groups of record. {NOTE}. One row per page; one PDF per class (column class_pdf). Column audit_not_applicable = 1: the renderer check 'copies drawn = catalogue copies' re-reads the TRIM candidate table of lane L08, which does not exist for these classes, so it cannot hold here and is not a failure of the page; audit_fail_other_checks = every other audit check. Renderer {C.VERSION} (imported). DRAFT, not placed.\n")
            pd.DataFrame(allrecs).to_csv(fh, sep="\t", index=False)
        done = {r["label"] for r in allrecs}; rest = []
        for g in labs:
            pages, cc = plan(g, c, None) if False else (None, c[c.gfc_id == g])
            n_done = sum(1 for r in allrecs if r["label"] == g)
            onp = {x_.split("=")[1] for r in allrecs if r["label"] == g for x_ in str(r.get("catalogue_cluster_ids", "")).split("; ") if "=" in x_}; left = sorted(set(cc.cluster_id) - onp)
            rest.append(dict(label=g, class_name=names.get(g, ""), clusters_Gar=int((cc.hap == "Gar").sum()), clusters_Mac=int((cc.hap == "Mac").sum()), clustered_copies=int(cc.copies.sum()), pages_rendered=n_done,
                             state=("rendered, every cluster on a page" if n_done and not left else "rendered in part (page cap): clusters left" if n_done else "NOT RENDERED (time budget)"), clusters_on_a_page=len(set(cc.cluster_id) & onp), clusters_left=len(left),
                             clusters_left_ids="; ".join(left), style="; ".join(sorted({str(r.get("style", "v1: grey mark per member gene")) for r in allrecs if r["label"] == g})), declared_reason_L75=reason.get(g, ("", ""))[1]))
        f2 = os.path.join(L.RES, f"LOG_classes_rendered_and_not_rendered_{L.DATE}.tsv"); pd.DataFrame(rest).to_csv(f2, sep="\t", index=False)
        print("index", f, len(allrecs), "pages;", len(done), "classes | log", f2)
        if a.cmd == "gallery":          # ONE PDF of all orthogroup-layer pages in class order
            gal = pymupdf.open(); n_ = 0
            for g in labs:
                f3 = os.path.join(OUT, f"L90_LOCUS_MAPS_OGlayer_{g}_{L.DATE}.pdf")
                if os.path.exists(f3) and any(r["label"] == g for r in allrecs):
                    with pymupdf.open(f3) as s:
                        gal.insert_pdf(s); n_ += len(s)
            go = os.path.join(OUT, f"L90_GALLERY_locus_maps_orthogroup_layer_all_classes_{L.DATE}.pdf"); gal.save(go, garbage=3, deflate=True); gal.close(); print("gallery", go, n_, "pages")
        return
    p = C.paths("TRIM", dict(results=L.RES, bulk=OUT, bulk_2026_12=OUT)); oto = D.load_oto(p); t0 = time.time()
    if a.pending:          # only classes without a page so far; they are drawn in style v2
        labs = [g for g in labs if not any(json.load(open(f_, encoding="utf-8")).get("style", "v1").startswith("v1") for f_ in glob.glob(os.path.join(OUT, g, "*.done.json")))]
        print("pending classes:", len(labs), flush=True)
    for g in labs:
        if a.minutes and time.time() - t0 > a.minutes * 60:
            print("STOP: time budget", a.minutes, "min reached before class", g, flush=True); break
        name = names.get(g, g); C.FAMILY_NAME[g] = name; p["family"] = g; ann = synth_ann(m, g); pages, cc = plan(g, c, oto)
        os.makedirs(os.path.join(OUT, g), exist_ok=True); cc.drop(columns=["gids"]).to_csv(os.path.join(OUT, g, f"CLUSTER_SHORT_IDS_{g}_{L.DATE}.tsv"), sep="\t", index=False)
        for pg in pages[:a.max_pages_per_class or None]:
            if a.minutes and time.time() - t0 > a.minutes * 60:
                break
            try:
                r = render(p, ann, oto, pg, name, force=a.force, v2=a.pending)
                print(pg["locus_pair_id"], r["clusters_on_page"], r["n_members_Gar"], r["n_members_Mac"], "OGs", r["n_orthogroups"], "fail", r["audit_fail"], r["seconds"], "s", r["flags"][:60], r["audit_note"][:120], flush=True)
            except SystemExit:
                raise
            except Exception as e:
                import traceback; traceback.print_exc(); print(pg["locus_pair_id"], "NOT RENDERED:", type(e).__name__, str(e)[:300], flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=("list", "maps", "merge", "gallery")); ap.add_argument("--pending", action="store_true", help="only the classes without a v1 page; drawn in style v2 (no per-copy mark)"); ap.add_argument("--labels"); ap.add_argument("--minutes", type=float, default=0); ap.add_argument("--max-pages-per-class", type=int, default=0); ap.add_argument("--force", action="store_true")
    cmd(ap.parse_args())
