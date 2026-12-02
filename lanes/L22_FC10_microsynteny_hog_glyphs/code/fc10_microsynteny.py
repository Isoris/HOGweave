"""Order F-C10: comparative microsynteny of a multicopy gene family with a group glyph per gene copy.

Run with no argument: lists the families, the assignment files found and every locus pair, then prints the commands.
  python -B fc10_microsynteny.py                                   what exists (nothing is written)
  python -B fc10_microsynteny.py render --family TRIM --pair TRIM_P01          one locus pair: tables, audit, gallery page + main facet
  python -B fc10_microsynteny.py gallery --family TRIM                         every locus pair of the family + one PDF (resumes)
  python -B fc10_microsynteny.py compare                                       candidate main examples compared (table for the author)
Inputs are found by fc10/config.py (DEFAULTS); replace any of them with --paths FILE.json. Outputs: ..\\RESULTS."""
import sys, os, json, time, argparse
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from fc10 import config as C, data as D

FAMILIES = C.FAMILIES                      # fc10 0.3.1 (L58): from the L08 family registry; a run without --family = TRIM, CTL as before
CANDIDATE_LEGACY = C.CANDIDATE_LEGACY      # label of the family in panels A / D (names.candidate_legacy of the family definition)


def context(fam, a):
    p = C.paths(fam, json.loads(a.set) if getattr(a, "set", None) else None, getattr(a, "paths", None))
    if getattr(a, "assignment_run", None):
        p["assignment_run"] = a.assignment_run
    if getattr(a, "of_record", False):                       # decision 23: H labels only on the run of record, which must be named
        why = D.check_run_of_record(p)
        if why:
            raise SystemExit("--of-record refused: " + "; ".join(why))
        p["of_record"] = True
    cat = D.load_catalogue(p); asg = D.load_assignments(p); ann = D.annotate(cat, asg); oto = D.load_oto(p)
    leg, legpath = D.group_legend(p, ann); pairs = D.locus_pairs(p, ann, oto)
    return dict(p=p, cat=cat, asg=asg, ann=ann, oto=oto, leg=leg, legpath=legpath, pairs=pairs)


def stem(fam, pid, mode):
    return f"FC10_{'gallery' if mode == 'gallery' else 'main_facet'}_{fam}_{pid}_{C.DATE}"


def render_pair(ctx, pid, modes=("gallery", "main"), letter="C", force=False):
    from fc10 import render as R
    import matplotlib.pyplot as plt
    p = ctx["p"]; fam = p["family"]; res = p["results"]; bulk = p.get("bulk") or res; pair = ctx["pairs"].set_index("locus_pair_id", drop=False).loc[pid].to_dict(); out = []
    if not pair["Gar_chrom"] or not pair["Mac_chrom"]:
        return [dict(family=fam, locus_pair_id=pid, mode="", state="not drawn: " + pair["state"])]
    tabs = None
    for mode in modes:
        sub = os.path.join(bulk, "gallery", fam) if mode == "gallery" else os.path.join(res, "main_facet_candidates", fam); base = os.path.join(sub, stem(fam, pid, mode)); done = base + ".done.json"
        if os.path.exists(done) and not force:
            out.append(json.load(open(done, encoding="utf-8"))); continue
        t = time.time()
        if tabs is None:
            tabs = D.build_pair(p, ctx["ann"], ctx["oto"], pair, ctx["leg"])
            src = D.write_tables(tabs, os.path.join(bulk, "source_data", fam), f"FC10_source_data_{fam}_{pid}_{C.DATE}")
        rows, info = R.render(tabs, mode=mode, outbase=base, letter=letter if mode == "main" else None, audit_dir=os.path.join(bulk, "audit"))
        lab = (f"Fig. 3C (short manuscript Fig. 2C), candidate {fam} {pid} |" if mode == "main" else f"Extended-data microsynteny gallery, {tabs['meta']['family_name']}, locus pair {pid[-2:]} |")
        cap = R.caption(tabs, info, lab); plt.close(info.pop("fig"))
        inw = tabs["copies"][tabs["copies"].role == "in the plotted neighbourhood"]
        rec = dict(family=fam, locus_pair_id=pid, mode=mode, state="rendered", files=info.get("files", []), audit_file=info.get("audit_file", ""), source_data=src, width_mm=round(info["width_mm"], 1),
                   height_mm=round(info["height_mm"], 1), glyph_mode=info["glyph_mode"], glyph_tiers=info["glyph_tiers"], audit_fail=int((rows.status == "FAIL").sum()), audit_warn=int((rows.status == "WARN").sum()),
                   warnings="; ".join(f"{r.check}={r.value}" for r in rows[rows.status == "WARN"].itertuples()), status_counts=inw.assignment_status.value_counts().to_dict(),
                   copies={h: int((inw.haplotype == h).sum()) for h in ("Gar", "Mac")}, caption=cap, seconds=round(time.time() - t, 1), integration=info["integration"])
        json.dump(rec, open(done, "w", encoding="utf-8"), indent=1); out.append(rec)
    return out


def cmd_list(a):
    for fam in ([a.family] if a.family else FAMILIES):
        ctx = context(fam, a); p = ctx["p"]; runs = D.assignment_runs(p)
        print(f"\n== {fam}: catalogue {C.version_of(p['catalogue'])}: {len(ctx['cat'])} copies, {int(ctx['ann'].plotted.sum())} supported + candidate (drawn)")
        print(f"   assignment files: {sum(1 for r in runs if r[1] == 'run of record')} run of record, {sum(1 for r in runs if r[1] != 'run of record')} per-subset test runs after the node fix")
        print("   status of the drawn copies:", ctx["ann"][ctx["ann"].plotted].assignment_status.value_counts().to_dict())
        d = ctx["pairs"]; ann = ctx["ann"]; pl = ann[ann.plotted]
        for r in d.itertuples():
            n = sum(int(((pl.hap == h) & (pl.chrom == getattr(r, h + "_chrom")) & (pl.end > getattr(r, h + "_start")) & (pl.start < getattr(r, h + "_end")) & pl.assignment_status.isin(C.GROUPED)).sum()) for h in ("Gar", "Mac"))
            print(f"   {r.locus_pair_id}  Cgar {r.Gar_chrom}:{r.Gar_start}-{r.Gar_end} ({r.Gar_copies})  Cmac {r.Mac_chrom}:{r.Mac_start}-{r.Mac_end} ({r.Mac_copies})  reversed={r.reversed}  copies with a group: {n}")
    print("\nnext:  python -B fc10_microsynteny.py render --family TRIM --pair TRIM_P01     |     gallery --family TRIM     |     compare")


def write_pairs(ctx):
    p = ctx["p"]; f = os.path.join(p["results"], f"LOCUS_PAIRS_{p['family']}_{C.DATE}.tsv"); os.makedirs(p["results"], exist_ok=True)
    with open(f, "w", encoding="utf-8", newline="") as fh:
        fh.write("# Order F-C10: locus pairs of the family. A region = family copies (supported + candidate) at most 500 kb apart; pairs listed for regions with 3 or more copies. The window of the other haplotype comes from the supported one-to-one pairs of the NEIGHBOURING genes (+-5 gene window of the one-to-one analysis), never from family copies or groups. PROVISIONAL (catalogue not frozen).\n")
        ctx["pairs"].to_csv(fh, sep="\t", index=False)
    ld = os.path.join(p["results"], "legend"); os.makedirs(ld, exist_ok=True)
    D.status_legend().to_csv(os.path.join(ld, "LEGEND_status_glyphs.tsv"), sep="\t", index=False)
    pd.DataFrame([dict(link_type=k, reader_words=v[0], drawn_in_main_facet=v[1], line_colour=v[2]["color"], line_style=str(v[2]["ls"])) for k, v in C.LINKS.items()]).to_csv(os.path.join(ld, "LEGEND_link_types.tsv"), sep="\t", index=False)
    return f


def cmd_render(a):
    ctx = context(a.family, a); write_pairs(ctx)
    for rec in render_pair(ctx, a.pair, modes=("gallery", "main") if a.mode == "both" else (a.mode,), letter=a.letter, force=True):
        print(json.dumps({k: v for k, v in rec.items() if k != "caption"}, indent=1)); print("CAPTION:", rec.get("caption", ""))


def cmd_gallery(a):
    for fam in ([a.family] if a.family else FAMILIES):
        ctx = context(fam, a); write_pairs(ctx); recs = []
        for pid in ctx["pairs"].locus_pair_id:
            t = time.time(); r = render_pair(ctx, pid, modes=("gallery",) + (("main",) if a.main else ()), force=a.force); recs += r
            print(pid, [x["state"] for x in r], [x.get("audit_fail") for x in r], round(time.time() - t, 1), "s", flush=True)
        write_index(ctx, recs)


def write_index(ctx, recs):
    p = ctx["p"]; fam = p["family"]; res = p["results"]
    rows = [dict(family=r["family"], locus_pair_id=r["locus_pair_id"], mode=r["mode"], state=r["state"], figure="; ".join(r.get("files", [])), width_mm=r.get("width_mm", ""), height_mm=r.get("height_mm", ""),
                 copies_Gar=r.get("copies", {}).get("Gar", ""), copies_Mac=r.get("copies", {}).get("Mac", ""), status_counts=json.dumps(r.get("status_counts", {})), glyph_layout=json.dumps(r.get("glyph_mode", {})),
                 audit_fail=r.get("audit_fail", ""), audit_warn=r.get("audit_warn", ""), warnings=r.get("warnings", ""), audit_file=r.get("audit_file", ""), caption=r.get("caption", "")) for r in recs]
    f = os.path.join(res, f"FIGURES_AND_CAPTIONS_{fam}_{C.DATE}.tsv"); pd.DataFrame(rows).to_csv(f, sep="\t", index=False)
    return f


def comparison_families(family=None):
    """families of one `compare` call: the default pair (TRIM, CTL) without --family; the named family alone with --family
    (lane L64: the option was read and then ignored, the loop always ran over the default pair)"""
    return (family,) if family else tuple(FAMILIES)


def comparison_file_name(families, date=None):
    """name of the comparison table. The default pair keeps the name of before (no family token); any other family set carries
    its ids, so a run for another family (e.g. NLR) never overwrites the table of the default pair (lane L64, verifier Y10 of L58)."""
    fams = tuple(families); tok = "" if fams == tuple(FAMILIES) else "_".join(fams) + "_"
    return f"CANDIDATE_COMPARISON_main_facet_{tok}{date or C.DATE}.tsv"


def cmd_compare(a):
    rows = []; fams = comparison_families(getattr(a, "family", None))
    for fam in fams:
        ctx = context(fam, a); p = ctx["p"]; write_pairs(ctx); d = ctx["pairs"]
        # the candidate locus pair of the family = the pair that holds the largest cluster of the family label of panels A / D
        s9 = D.read_tsv(p["legacy_clusters"]).set_index("fam").loc[CANDIDATE_LEGACY[fam]]; lo, hi = D._iv(s9.Gar_new_interval_Mb)
        hit = d[(d.Gar_chrom == "C_gar_" + s9.Gar_new_chrom) & (d.Gar_start < hi) & (d.Gar_end > lo)]
        for pid in hit.locus_pair_id:
            recs = render_pair(ctx, pid, force=a.force); tabs = D.build_pair(p, ctx["ann"], ctx["oto"], d.set_index("locus_pair_id", drop=False).loc[pid].to_dict(), ctx["leg"])
            cp = tabs["copies"]; inw = cp[cp.role == "in the plotted neighbourhood"]; m = tabs["meta"]; it = m["integration"]; L = tabs["links"]; dr = L[L.drawable]
            asg = inw[inw.assignment_status.isin(C.GROUPED)]; g = asg.groupby("group_id").haplotype.nunique() if len(asg) else pd.Series(dtype=int)
            pa = [x for x in it["panel_A"] if x["family_label"] == CANDIDATE_LEGACY[fam]]; co = [x for x in it["correspondence"] if x["largest"]]
            main = [r for r in recs if r["mode"] == "main"][0]; gal = [r for r in recs if r["mode"] == "gallery"][0]
            def n(h, **kw):
                x = inw[inw.haplotype == h]
                for k, v in kw.items():
                    x = x[x[k] == v]
                return len(x)
            rows.append({
                "family (reader name)": m["family_name"], "locus pair": pid, "Cgar window": f"{m['windows']['Gar'][0]}:{m['windows']['Gar'][1]}-{m['windows']['Gar'][2]}", "Cmac window": f"{m['windows']['Mac'][0]}:{m['windows']['Mac'][1]}-{m['windows']['Mac'][2]}",
                "Cmac track reversed": m["reversed"],
                "copies drawn Cgar / Cmac (supported + candidate catalogue copies)": f"{n('Gar')} / {n('Mac')}",
                "of which supported members Cgar / Cmac": f"{n('Gar', membership_state='supported')} / {n('Mac', membership_state='supported')}",
                "annotated / disrupted / unannotated Cgar": " / ".join(str(n("Gar", copy_status=k)) for k in ("annotated", "disrupted", "unannotated")),
                "annotated / disrupted / unannotated Cmac": " / ".join(str(n("Mac", copy_status=k)) for k in ("annotated", "disrupted", "unannotated")),
                "catalogue candidates rejected as members, not drawn Cgar / Cmac": f"{m['rejected_not_plotted']['Gar']} / {m['rejected_not_plotted']['Mac']}",
                "copies with a tree-based group": f"{len(asg)} of {len(inw)}", "share resolved": round(len(asg) / max(len(inw), 1), 3), "groups in the neighbourhood": int(asg.group_id.nunique()),
                "groups with copies in both haplotypes": int((g == 2).sum()) if len(g) else 0, "assignment status counts": json.dumps(inw.assignment_status.value_counts().to_dict()),
                "subset trees that hold the copies": json.dumps(inw[inw.subset_id != ""].subset_id.value_counts().to_dict()),
                "locus correspondence: supported one-to-one pairs of neighbours in both windows": m["n_supported_neighbour_pairs"], "Cgar neighbours with a one-to-one partner": m["n_gar_neighbours_with_partner"],
                "cluster-pair class of the earlier correspondence analysis (largest pair)": co[0]["pair_class"] if co else "no row",
                "copy-level links drawn: gene-based pair with one partner each": int((dr.link_type == "gene_based_pair").sum()), "copy-level links: ambiguous (several partners)": int((dr.link_type == "ambiguous_many").sum()),
                "one-to-one links not supported (drawn)": int((dr.link_type == "one_to_one_not_supported").sum()),
                "panel A / supplementary table count for this cluster (Cgar / Cmac)": f"{pa[0]['Gar_copies']} / {pa[0]['Mac_copies']}" if pa else "no row", "panel A family label": CANDIDATE_LEGACY[fam],
                "difference drawn minus panel A (Cgar / Cmac)": f"{n('Gar') - pa[0]['Gar_copies']} / {n('Mac') - pa[0]['Mac_copies']}" if pa else "",
                "other family labels of the supplementary table inside the window": "; ".join(f"{x['family_label']} {x['Gar_copies']}/{x['Mac_copies']}" for x in it["panel_A"] if x["family_label"] != CANDIDATE_LEGACY[fam]),
                "legacy flank measure (transferred identifier within 2 Mb; not microsynteny support)": "; ".join(f"{x['share_within_2Mb']:.2f} of {x['n_flanks']}" for x in it["legacy_flank"] if x["family_label"] == CANDIDATE_LEGACY[fam]),
                "segmental-duplication intervals in the windows": len(tabs["sd"]),
                "main facet size mm (slot of the present facet C: 90 x about 43)": f"{main.get('width_mm')} x {main.get('height_mm')}", "main facet glyph layout": json.dumps(main.get("glyph_mode")), "main facet glyph tiers": json.dumps(main.get("glyph_tiers")),
                "main facet audit warnings": main.get("warnings", ""), "gallery page size mm": f"{gal.get('width_mm')} x {gal.get('height_mm')}", "gallery audit warnings": gal.get("warnings", ""),
                "main facet file": (main.get("files") or [""])[0], "gallery file": (gal.get("files") or [""])[0]})
    t = pd.DataFrame(rows).set_index("locus pair").T; t.index.name = "criterion"
    f = os.path.join(C.DEFAULTS["results"] if not getattr(a, "paths", None) else ctx["p"]["results"], comparison_file_name(fams))
    with open(f, "w", encoding="utf-8", newline="") as fh:
        fh.write("# Order F-C10: the candidate examples for the main facet compared on the criteria of the specification (section 5). No example is chosen here: the choice is the author's. PROVISIONAL (catalogue not frozen; assignment run of record pending where stated).\n")
        t.to_csv(fh, sep="\t")
    print(t.to_string()); print("written", f)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sub = ap.add_subparsers(dest="cmd")
    for name in ("list", "render", "gallery", "compare"):
        s = sub.add_parser(name); s.add_argument("--family", choices=C.ALL_FAMILIES); s.add_argument("--paths", help="JSON file replacing input paths of fc10/config.py DEFAULTS")
        s.add_argument("--assignment-run", help="folder name of the assignment run of record (default: newest non-test folder)"); s.add_argument("--force", action="store_true", help="redo finished pages")
        s.add_argument("--of-record", action="store_true", help="the run named with --assignment-run is the run of record: group labels H at the Gar-Mac ancestor (default: C)")
        if name == "render":
            s.add_argument("--pair", required=True); s.add_argument("--mode", choices=("gallery", "main", "both"), default="both"); s.add_argument("--letter", default="C")
        if name == "gallery":
            s.add_argument("--main", action="store_true", help="also draw the main-facet version of every pair")
    a = ap.parse_args()
    if a.cmd is None:
        a = ap.parse_args(["list"])
    if a.cmd == "render" and not a.family:
        a.family = a.pair.split("_")[0]
    {"list": cmd_list, "render": cmd_render, "gallery": cmd_gallery, "compare": cmd_compare}[a.cmd](a)


if __name__ == "__main__":
    main()
