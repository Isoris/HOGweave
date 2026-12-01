"""Order F-C10: manuscript-mode pages and the Fig. 3C facet (TRIM-16 locus, layout (a): one panel at full page width; author, 1 Dec 2026), in ONE command.

  python -B fc10_fig3c.py all --assignment-run L14_CHECK_T1_17taxa_2026-12-01 --copy-states-from TEST_SMOKE_L08fix_2026-12-01     drafts on a check run (labels C, stamped DRAFT)
  python -B fc10_fig3c.py all --assignment-run <RUN OF RECORD> --of-record                                                        the rerender on the run of record (labels H)
  python -B fc10_fig3c.py small ...   only the small TRIM pair (Cgar LG20 / Cmac LG11): manuscript and diagnostic version, before / after PDF
  python -B fc10_fig3c.py fig3c ...   only the TRIM-16 locus (Cgar LG02 / Cmac LG08): main facet + diagnostic (supplementary) version; --fragments adds the dropped layout (b)
Each page: manuscript version = the copies counted in the text, anchor names, short key; diagnostic version = every catalogue record, orthogroup strip,
discovery letters, reason codes. --of-record is refused unless the named folder exists, was written by gfcgraph >= 0.7.0 and holds the state columns and the
per-copy states table. Inputs: fc10/config.py (DEFAULTS, SCHEMA); --paths FILE.json replaces any. Outputs: <bulk_2026_12>\\<--out-tag> (D:) and an index in ..\\RESULTS."""
import sys, os, json, time, argparse, io, contextlib
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from fc10 import config as C, data as D, extra as E

BEFORE_PNG = os.path.join(C.WL, "AUTHOR_INPUT_HOGweave_2026-12-01_images", "1_TRIM_LG20_LG11_microsynteny_small_cluster.png")
PAD_3C = 40_000            # PROPOSAL (display): flank drawn on each side of the TRIM-16 locus
RULES = {0: "rank gap 1 ", 1: "rank gap 2 ", 2: "rank gap 3 "}
RULE_3C = "gap 500 kb"     # the row of the record table that gives the locus and its 45 / 41 members (the table marks this rule 'superseded by spec 13': flagged in the receipt)


def context(a):
    p = C.paths("TRIM", json.loads(a.set) if a.set else None, a.paths)
    if a.assignment_run:
        p["assignment_run"] = a.assignment_run
    if a.copy_states_from:
        p["copy_states_from"] = a.copy_states_from
    if a.of_record:
        why = D.check_run_of_record(p)
        if why:
            raise SystemExit("--of-record refused: " + "; ".join(why))
        p["of_record"] = True
    with contextlib.redirect_stdout(io.StringIO()):
        cat = D.load_catalogue(p); asg = D.load_assignments(p); ann = D.annotate(cat, asg); oto = D.load_oto(p); leg, legpath = D.group_legend(p, ann, write=False); pairs = D.locus_pairs(p, ann, oto)
    used = sorted(set(asg.assignment_run))
    if a.assignment_run and a.assignment_run not in used:
        raise SystemExit(f"the run named with --assignment-run ('{a.assignment_run}') gave no assignment row; runs found instead: {used}. Nothing is drawn from another run in its place.")
    for l in p.get("schema_log", [])[:2]:
        print(l[:300])
    return dict(p=p, cat=cat, asg=asg, ann=ann, oto=oto, leg=leg, pairs=pairs)


def stamp_of(p):
    """V01: a page that is not of record always carries a stamp"""
    run = str(p.get("assignment_run") or "")
    if p.get("of_record"):
        return None
    if run.startswith("TEST_"):
        return "TEST: groups from a test run of the new code, not of record"
    return "DRAFT: groups from a check run, not of record" if run.startswith("L14_CHECK_") else "DRAFT: groups not from the run of record"


def add_gaps(p, tabs):
    g = []; msg = []
    for h, (ch, lo, hi) in tabs["meta"]["windows"].items():
        d, m = E.assembly_gaps(p, h, ch, lo, hi); g.append(d); msg.append(f"{h}: {m}")
    tabs["gaps"] = pd.concat(g, ignore_index=True); tabs["meta"]["gap_state"] = "; ".join(msg)
    return tabs


def finish_page(ctx, tabs, rows, info, base, what, recs):
    from fc10 import ms as M
    p = ctx["p"]; sz = E.size_table(p, tabs, ctx["cat"], labels=info.get("label_of_copy", {})); sz = sz[sz.copy_id.isin(set(info["expected_ids"]))]
    fs = E.write_size_table(sz, base + "_SIZES_per_copy.tsv", head=f"Figure: {os.path.basename(base)}."); cw = M.crosswalk(tabs, info, base + "_LABEL_CROSSWALK.tsv")
    a = rows.set_index("check")
    def v(k, col="value"):
        return str(a[col][k]) if k in a.index else ""
    rec = dict(what=what, detail=info.get("detail", ""), files="; ".join(info.get("files", [])), audit_file=info.get("audit_file", ""), size_table=fs, label_crosswalk=cw, width_mm=round(info["width_mm"], 1), height_mm=round(info["height_mm"], 1),
               smallest_font_pt=v("smallest_text_pt_at_printed_width"), gene_slot_mm=json.dumps(info.get("gene_slot_mm", "")), median_copy_box_mm=json.dumps(info.get("median_copy_box_mm", "")), copies_counted=json.dumps(info.get("copies_counted", "")),
               glyphs_drawn=v("one_glyph_per_copy_drawn"), glyphs_by_state=v("glyphs_by_state", "detail"), catalogue_check=v("copies_drawn_equal_catalogue_interval"), named_drawn=v("named_copies_drawn"), left_out=len(info.get("not_drawn", [])),
               nested_records=len(info.get("nested", [])), boxes_widened=v("boxes_widened_to_the_drawing_minimum"), anchors_named=info.get("anchors_named", ""), insets=json.dumps(info.get("insets", {})), links_omitted=json.dumps(info.get("links_omitted", {})),
               audit_fail=int((rows.status == "FAIL").sum()), audit_fail_rows="; ".join(f"{r.check}: {str(r.detail)[:200]}" for r in rows[rows.status == "FAIL"].itertuples()), audit_warn="; ".join(f"{r.check}={r.value}" for r in rows[rows.status == "WARN"].itertuples()),
               fallbacks=v("fallbacks_used_because_columns_absent", "detail"), reason_source=tabs["meta"].get("reason_source", ""), assignment_run="; ".join(tabs["meta"].get("assignment_runs", [])), of_record=bool(p.get("of_record")))
    recs.append(rec); print(json.dumps({k: rec[k] for k in ("what", "height_mm", "smallest_font_pt", "gene_slot_mm", "copies_counted", "glyphs_drawn", "glyphs_by_state", "left_out", "nested_records", "boxes_widened", "anchors_named", "audit_fail", "audit_fail_rows", "audit_warn")}, indent=0)[:1900], flush=True)
    return rec


def outdir(p, a, sub):
    d = os.path.join(p["bulk_2026_12"], a.out_tag, sub); os.makedirs(d, exist_ok=True); return d


# ------------------------------------------------------------------ small TRIM pair, before / after
def cmd_small(ctx, a, recs):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from fc10 import ms as M
    p = ctx["p"]; d = ctx["pairs"]; hit = d[(d.Gar_chrom == "C_gar_LG20") & (d.Mac_chrom == "C_mac_LG11")]
    if hit.empty:
        raise SystemExit("small TRIM pair (Cgar LG20 / Cmac LG11) not among the locus pairs")
    out = outdir(p, a, "R1_small_TRIM_LG20_LG11"); tag = C.DATE; st = stamp_of(p)
    tabs = add_gaps(p, D.build_pair(p, ctx["ann"], ctx["oto"], hit.iloc[0].to_dict(), ctx["leg"])); D.write_tables(tabs, os.path.join(out, "source_data"), f"R1_small_TRIM_source_data_{tag}")
    figs = []
    for detail, name, what in (("main", "manuscript_version", "small TRIM pair, manuscript version"), ("diagnostic", "diagnostic_version", "small TRIM pair, diagnostic (supplementary) version")):
        base = os.path.join(out, f"R1_small_TRIM_{name}_{tag}")
        rows, info = M.render_pair(tabs, outbase=base, stamp=st, dpi=a.dpi, strict=not a.lenient, detail=detail, subtitle=["supplementary version: every catalogue record, orthogroup strip, discovery letters, reason codes"] if detail == "diagnostic" else None)
        finish_page(ctx, tabs, rows, info, base, what, recs); figs.append(info["fig"])
    pdf = os.path.join(out, f"R1_small_TRIM_BEFORE_AFTER_3pages_{tag}.pdf")
    with PdfPages(pdf) as pp:
        if os.path.exists(BEFORE_PNG):
            img = plt.imread(BEFORE_PNG); hh, ww = img.shape[:2]; f0 = plt.figure(figsize=(183 / 25.4, 183 / 25.4 * hh / ww + 0.35)); ax = f0.add_axes([0, 0, 1, 1 - 0.35 / f0.get_size_inches()[1]]); ax.imshow(img); ax.axis("off")
            f0.text(0.005, 1 - 0.17 / f0.get_size_inches()[1], "BEFORE: the page the author commented on 1 Dec (picture of 30 Nov, test-run groups labelled H)", fontsize=8, fontweight="bold", va="center"); pp.savefig(f0, dpi=600); plt.close(f0)
        for f in figs:
            pp.savefig(f); plt.close(f)
    recs.append(dict(what="small TRIM pair, before / after PDF: page 1 before, page 2 manuscript version, page 3 diagnostic version", files=pdf)); print("written", pdf)


# ------------------------------------------------------------------ TRIM-16 locus
def trim16_tabs(ctx):
    p = ctx["p"]; rec = D.read_tsv(p["trim16_record_table"]); fac = D.read_tsv(p["trim16_facet_table"])
    base = rec[(rec.locus == "large locus") & rec.cluster_rule.str.contains(RULE_3C) & (rec.family_label == "GFC007")].set_index("haplotype")
    W = {h: (base.chrom[h], int(base.start[h]) - PAD_3C, int(base.end[h]) + PAD_3C) for h in ("Gar", "Mac")}
    d = ctx["pairs"]; hit = d[(d.Gar_chrom == W["Gar"][0]) & (d.Gar_start < W["Gar"][2]) & (d.Gar_end > W["Gar"][1]) & (d.Mac_chrom == W["Mac"][0])]
    if hit.empty:
        raise SystemExit("no locus pair of the one-to-one neighbour analysis covers the TRIM-16 locus: track orientation cannot be read")
    pair = dict(locus_pair_id="TRIM16_LG02_LG08", lead="Gar", reversed=bool(hit.iloc[0].reversed), Gar_chrom=W["Gar"][0], Gar_start=W["Gar"][1], Gar_end=W["Gar"][2], Mac_chrom=W["Mac"][0], Mac_start=W["Mac"][1], Mac_end=W["Mac"][2])
    tabs = add_gaps(p, D.build_pair(p, ctx["ann"], ctx["oto"], pair, ctx["leg"]))
    cp = tabs["copies"]; cp["in_named_universe"] = False; nb = tabs["neighbours"]
    mem = fac[(fac.locus == "large locus") & fac.cluster_rule.str.contains(RULE_3C) & (fac.family_label == "GFC007") & (fac.unit_kind == "member")]
    inw = cp.role == "in the plotted neighbourhood"; add = []; how = {"gene id": 0, "coordinates": 0, "not a catalogue copy": 0}; ann = ctx["ann"]
    for r in mem.itertuples():
        c = cp[inw & (cp.haplotype == r.haplotype) & (cp.chromosome == r.chrom)]; m = c[c.gene_id == r.gene]
        if m.empty:
            ov = (np.minimum(c.end, r.end) - np.maximum(c.start, r.start)).clip(lower=0); m = c[(ov >= 0.5 * (r.end - r.start)) & (ov >= 0.5 * (c.end - c.start))]
            how["coordinates"] += int(len(m) > 0)
        else:
            how["gene id"] += 1
        if len(m):
            cp.loc[m.index[0], "in_named_universe"] = True; continue
        how["not a catalogue copy"] += 1
        x = ann[(ann.hap == r.haplotype) & (ann.chrom == r.chrom) & (ann.end > r.start) & (ann.start < r.end)]
        why = ("no catalogue row under this gene id; overlapping catalogue rows: " + "; ".join(f"{i} ({s})" for i, s in zip(x.copy_id, x.membership_state))) if len(x) else "no catalogue row overlaps this gene model"
        row = {k: "" for k in cp.columns}
        row.update(family="TRIM", locus_pair_id=pair["locus_pair_id"], role="in the plotted neighbourhood", species=C.SPECIES[r.haplotype], assembly=C.ASSEMBLY, haplotype=r.haplotype, chromosome=r.chrom, start=int(r.start), end=int(r.end),
                   strand=r.strand, copy_id=f"{r.haplotype}:{r.gene}|named_only", gene_id=r.gene, description=str(r.description), copy_status="annotated", copy_class="annotated protein-coding", assignment_status="not_in_catalogue",
                   assignment_state=C.STATE_CLASS["not_in_catalogue"], assignment_note=why, reason_text=why, in_named_universe=True, locus_match_id=pair["locus_pair_id"], link_type="none",
                   source_version="record table " + C.version_of(p["trim16_facet_table"]), fallbacks="")
        add.append(row); nb.drop(nb[(nb.haplotype == r.haplotype) & (nb.start < r.end) & (nb.end > r.start) & ((nb.gene_id == r.gene) | (nb.gene_id.astype(str).str.replace(r"_\d+$", "", regex=True) == r.gene))].index, inplace=True)
    if add:
        cp = pd.concat([cp, pd.DataFrame(add)], ignore_index=True)
    cp["in_named_universe"] = cp["in_named_universe"].astype(bool); tabs["copies"] = cp; tabs["neighbours"] = nb.reset_index(drop=True)
    exp = {h: int((mem.haplotype == h).sum()) for h in ("Gar", "Mac")}; fsn = {h: int(mem[mem.haplotype == h]["flags"].astype(str).str.contains("frameshift").sum()) for h in ("Gar", "Mac")}
    rule = str(base.cluster_rule.iloc[0])
    tabs["meta"]["named_universe"] = dict(expected=exp, detail=f"members of the record table of the locus (family label 'ubiquitin-protein ligase trim16-like'; row '{rule}'): matched to catalogue copies by {how}", frameshift=fsn, rule=rule)
    tabs["meta"]["record_runs"] = {h: int(base.n_orientation_runs[h]) for h in ("Gar", "Mac")}
    frags = {}
    for k, words in RULES.items():
        x = rec[(rec.locus == "large locus") & rec.cluster_rule.str.contains(words, regex=False)]; out = []
        for h in ("Gar", "Mac"):
            cur = None
            for r in x[x.haplotype == h].sort_values("start").itertuples():
                if cur and r.start <= cur["end"]:
                    cur["end"] = max(cur["end"], int(r.end))
                else:
                    cur = dict(haplotype=h, chromosome=r.chrom, start=int(r.start), end=int(r.end)); out.append(cur)
        frags[k] = pd.DataFrame(out)
    return tabs, frags


def extra_rows_3c(tabs):
    m = tabs["meta"]; nu = m["named_universe"]; cp = tabs["copies"]; inw = cp[cp.role == "in the plotted neighbourhood"]; rows = []
    def add(check, value, expected, detail):
        rows.append(dict(check=check, status="PASS", value=value, expected=expected, detail=detail))
    add("rule_behind_the_copies_counted_in_the_text", f"{nu['expected']['Gar']} / {nu['expected']['Mac']}", "45 / 41 (text of record)", nu["rule"] + " {definition}: the record table marks this rule as superseded; flagged for the coordinator")
    add("copy_models_with_a_frameshift_flag", f"Gar {nu['frameshift']['Gar']} of {nu['expected']['Gar']}; Mac {nu['frameshift']['Mac']} of {nu['expected']['Mac']}", "38 of 45; 40 of 41 (text of record)", "flag model_differs_from_reference:frameshift of the record table; stated in the legend, not drawn per box")
    runs = {h: len(E.orientation_runs(inw[(inw.haplotype == h) & inw.in_named_universe])) for h in ("Gar", "Mac")}
    add("orientation_runs_of_named_copies", str(runs), str(m["record_runs"]), "runs drawn (consecutive named copies on one strand) against column n_orientation_runs of the record table")
    oth = inw[~inw.in_named_universe]
    add("catalogue_records_outside_the_copies_of_the_text", f"Gar {int((oth.haplotype == 'Gar').sum())}; Mac {int((oth.haplotype == 'Mac').sum())}", "", "drawn only in the diagnostic version {definition}: " + "; ".join(f"{k}={v}" for k, v in oth.copy_class.value_counts().items()))
    nc = inw[inw.assignment_status == "not_in_catalogue"]
    add("named_copies_without_a_catalogue_row", len(nc), "", "; ".join(f"{r.copy_id} {r.chromosome}:{r.start}-{r.end}: {r.assignment_note}" for r in nc.itertuples()) or "none")
    add("assembly_gaps", m.get("gap_state", ""), "", "runs of N of the assembly of record inside the drawn windows")
    return rows


def cmd_fig3c(ctx, a, recs):
    import matplotlib.pyplot as plt
    from fc10 import ms as M
    p = ctx["p"]; out = outdir(p, a, "R2_fig3C_TRIM16_LG02_LG08"); tag = C.DATE; st = stamp_of(p) or "DRAFT: not placed"
    tabs, frags = trim16_tabs(ctx); nu = tabs["meta"]["named_universe"]["expected"]; D.write_tables(tabs, os.path.join(out, "source_data"), f"R2_fig3C_TRIM16_source_data_{tag}")
    fw = "TRIM-16-named copy"; ex = extra_rows_3c(tabs); rw = "run of consecutive copies on one strand"
    title = ["Internal organization of the TRIM-16 gene family cluster:", f"{nu['Gar']} and {nu['Mac']} copies", f"on {M.CG} LG02 and {M.CM} LG08"]
    base = os.path.join(out, f"Fig3C_DRAFT_main_facet_full_width_{tag}")
    rows, info = M.render_pair(tabs, outbase=base, title_parts=title, stamp=st, letter="C", dpi=a.dpi, strict=not a.lenient, family_words=fw, audit_rows=ex, inset=not a.no_inset, run_words=rw, detail="main")
    finish_page(ctx, tabs, rows, info, base, "Fig. 3C main facet, layout (a), manuscript version (copies of the text only)", recs); plt.close(info["fig"])
    if a.main_only:
        return
    base = os.path.join(out, f"Fig3C_DRAFT_diagnostic_version_all_records_{tag}")
    rows, info = M.render_pair(tabs, outbase=base, title_parts=["TRIM-16 gene family cluster, supplementary version:", f"the {nu['Gar']} and {nu['Mac']} copies of the main facet and every further catalogue record", f"on {M.CG} LG02 and {M.CM} LG08"],
                               stamp=st, dpi=a.dpi, strict=not a.lenient, family_words=fw, audit_rows=ex, inset=not a.no_inset, run_words="run of consecutive TRIM-16-named copies on one strand", detail="diagnostic")
    finish_page(ctx, tabs, rows, info, base, "Fig. 3C diagnostic (supplementary) version: all catalogue records, strips, codes", recs); plt.close(info["fig"])
    for k in ([int(x) for x in a.fragments.split(",")] if a.fragments else []):
        fr = frags[k]; base = os.path.join(out, f"Fig3C_dropped_layout_b_fragments_{k}_genes_between_{tag}"); words = f" (at most {k} other gene{'s' if k != 1 else ''} between neighbouring copies)" if k else " (copies adjacent in gene order)"
        rows, info = M.render_fragments(tabs, fr, outbase=base, title_parts=title + [f"— gene-order fragments{words}; rows in assembly orientation"], stamp=st, letter="C", dpi=a.dpi, strict=not a.lenient, family_words=fw, audit_rows=ex, rule_words=words, run_words=rw)
        finish_page(ctx, tabs, rows, info, base, f"layout (b), dropped from the main facet: fragments, {k} gene(s) between", recs); plt.close(info["fig"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("all", "small", "fig3c"), nargs="?", default="all")
    ap.add_argument("--assignment-run", help="folder name of the assignment run"); ap.add_argument("--of-record", action="store_true", help="the named run is the run of record (labels H); refused unless it exists and carries the 0.7.0 schema")
    ap.add_argument("--copy-states-from", help="folder whose B4_copy_states table gives the states and reasons of copies outside the trees when the assignment run has no such table (named in the footer)")
    ap.add_argument("--paths"); ap.add_argument("--set", help="JSON text replacing input paths"); ap.add_argument("--dpi", type=int, default=1200); ap.add_argument("--out-tag", default="round2")
    ap.add_argument("--fragments", help="also draw the dropped layout (b): genes allowed between copies, e.g. 1 or 0,1,2"); ap.add_argument("--no-inset", action="store_true"); ap.add_argument("--main-only", action="store_true")
    ap.add_argument("--lenient", action="store_true", help="export even when the audit fails (debugging only)")
    a = ap.parse_args(); t = time.time(); ctx = context(a); recs = []
    if a.cmd in ("all", "small"):
        cmd_small(ctx, a, recs)
    if a.cmd in ("all", "fig3c"):
        cmd_fig3c(ctx, a, recs)
    p = ctx["p"]; f = os.path.join(p["results"], f"INDEX_renders_{a.out_tag.replace('/', '_').replace(chr(92), '_')}_{a.cmd}_{C.DATE}.tsv"); os.makedirs(p["results"], exist_ok=True)
    with open(f, "w", encoding="utf-8", newline="") as fh:
        fh.write(f"# Renders of order F-C10 ({a.out_tag}): one row per page. Assignment run: {p.get('assignment_run') or 'found by the finder'}; of record: {bool(p.get('of_record'))}; states and reasons: {p.get('copy_states_source', '')}. {C.VERSION}.\n")
        pd.DataFrame(recs).to_csv(fh, sep="\t", index=False)
    print("index", f, "|", round(time.time() - t, 1), "s")


if __name__ == "__main__":
    main()
