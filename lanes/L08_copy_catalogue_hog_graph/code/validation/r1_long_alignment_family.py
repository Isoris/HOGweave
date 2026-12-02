"""Long spliced alignment rule (item HOG.FC03.I065; requests of 2026-12-01): the catalogue step on ONE family label, before and after.

    python -B validation/r1_long_alignment_family.py                 # label GFC089 (hatching enzyme 2-like), inputs of config/production_inputs.template.json
    python -B validation/r1_long_alignment_family.py --label GFC003 [--config F] [--out DIR] [--sweep-kb 20,30,50]

What it does (no full rebuild): the chromosomes that hold a member of the label (membership table) or a candidate row of the label
are cut out of every evidence file of the config (LiftOn genes and pseudogenes, BRAKER3, raw miniprot alignments, candidate table);
the copy catalogue is built on that cut twice with the same code, once with settings.long_spliced_alignment_max_span_bp = None
(rule off = the behaviour before 2026-12-01) and once with the value of settings.py (author value 30000); the copies of the label in
the conservative and the inclusive view (gfcgraph.view_presets, PROPOSAL presets) are listed for both, with every flag and reason.
Outputs: RESULTS\\long_alignment_rule_<label>_2026-12-01\\ (tables, summary); the cut inputs and both exports go to
D:\\_WL_GFC_SD_closure_2026-11-29_data\\L08_long_alignment_rule\\<label>\\. Read-only on every input.
PROVISIONAL: the catalogue is not frozen; these are method-validation counts on a chromosome cut, not family counts of record.
"""
import argparse, json, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE)
import gfcgraph as G
from gfcgraph.model import read_tsv, write_tsv

LANE = os.path.dirname(CODE); TEMPLATE = os.path.join(CODE, "config", "production_inputs.template.json")
BULK = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L08_long_alignment_rule"
LABEL = "PROVISIONAL: method validation on an unfrozen catalogue, chromosome cut of one family label; not family counts of record. "
FLAG = "long_spliced_alignment"; OLD = "spanned_by_long_alignment"


def cut_lines(src, dst, chroms, tsv_chrom_col=None):
    """keep the lines of the chromosomes (GFF: column 1; miniprot '##PAF' lines: target name column; TSV: the named column)"""
    n = 0
    with open(src, encoding="utf-8") as f, open(dst, "w", encoding="utf-8", newline="\n") as o:
        col = None
        for line in f:
            if tsv_chrom_col is not None:
                if line.startswith("#"):
                    o.write(line); continue
                c = line.rstrip("\n").split("\t")
                if col is None:
                    col = c.index(tsv_chrom_col); o.write(line); continue
                if c[col] in chroms:
                    o.write(line); n += 1
            elif line.startswith("##PAF"):
                p = line.split("\t")
                if len(p) > 6 and p[6] in chroms:
                    o.write(line)
            elif line.startswith("#"):
                continue
            elif line.split("\t", 1)[0] in chroms:
                o.write(line); n += 1
    return n


def family_state(g, label):
    """state of EVERY copy of the cut (the rows of the output table are chosen afterwards, on both builds together)"""
    N = g.nodes; P = G.view_presets("R1_label", scope_labels=[label]); out = {}
    lab = {}
    for e in g.edges_of("member_of_label"):
        if e["dst"] == "LB|" + label:
            lab[e["src"]] = "member" if e["eligible"] else "linked evidence only"
    longs = {}
    for c in g.nodes_of("copy"):
        if FLAG in N[c]["flags"]:
            longs.setdefault(N[c]["chrom"], []).append(c)
    for c in g.nodes_of("copy"):
        a = N[c]
        under = [x for x in longs.get(a["chrom"], []) if x != c and N[x]["start"] <= a["end"] and a["start"] <= N[x]["end"]]
        why = {k: G.rejection_reasons(g, v, c) for k, v in P.items()}
        out[c] = dict(copy_id=c, hap=a["hap"], chrom=a["chrom"], start=a["start"], end=a["end"], span_bp=a["end"] - a["start"] + 1, copy_class=a["copy_class"], gene_ids=";".join(a["gene_ids"]),
                      sources=";".join(a["sources"]), n_sources=a["n_sources"], label_membership=lab.get(c, "no membership edge to the label"), flags=";".join(a["flags"]), excluded=a["excluded"],
                      exclusion_names=";".join(a["exclusion_names"]), in_inclusive_view=(c in lab and lab[c] == "member" and not why["inclusive"]), in_conservative_view=(c in lab and lab[c] == "member" and not why["conservative"]),
                      conservative_reasons="; ".join(why["conservative"]) or ("" if c in lab and lab[c] == "member" else "not an eligible member of the label"), overlaps_long_row=";".join(under))
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--label", default="GFC089"); ap.add_argument("--config", default=TEMPLATE); ap.add_argument("--out"); ap.add_argument("--sweep-kb", default="20,30,50"); ap.add_argument("--recut", action="store_true", help="cut the evidence files again even when a cut of the same source file exists")
    # 0.7.4 (lane L64): the same before / after comparison with copies.py rule g (settings['canonical_model_anchor']) ON in EVERY build of the run.
    # 'on' needs --out and --bulk (the tables and exports of the stored run, made with the rule off, are never rewritten). Default: off, as before.
    ap.add_argument("--canonical-anchor", choices=("on", "off"), default="off"); ap.add_argument("--bulk", help="folder of the cut inputs and the two exports (default: " + BULK + ")"); ap.add_argument("--no-export", action="store_true", help="do not write the two graph exports")
    a = ap.parse_args(); t0 = time.time(); label = a.label; CANON = {"canonical_model_anchor": True} if a.canonical_anchor == "on" else {}
    if CANON and not (a.out and a.bulk):
        sys.exit("STOPPED: --canonical-anchor on is a comparison run: give --out DIR and --bulk DIR (other folders than those of the stored run). Nothing was written.")
    with open(a.config, encoding="utf-8") as f:
        cfg = json.load(f)
    out = a.out or os.path.join(LANE, "RESULTS", f"long_alignment_rule_{label}_2026-12-01"); bulk = os.path.join(a.bulk or BULK, label); cut = os.path.join(bulk, "cut"); os.makedirs(out, exist_ok=True); os.makedirs(cut, exist_ok=True)
    mem = [r for m in cfg.get("memberships", []) for r in read_tsv(m["path"]) if r.get(m.get("columns", {}).get("label_id", "label_id")) == label]
    cand_spec = [e for e in cfg["evidence"] if e["loader"] == "candidates_tsv"]; cand = [r for e in cand_spec for r in read_tsv(e["path"]) if label in (r.get("gfc_id"), r.get("label_id"), r.get("label"))]
    chroms = sorted({r["chrom"] for r in mem if r.get("chrom")} | {r["chrom"] for r in cand})
    if not chroms:
        sys.exit(f"no member or candidate row of label {label} in the membership / candidate tables of the config")
    print(f"label {label}: {len(mem)} membership rows, {len(cand)} candidate rows, chromosomes {', '.join(chroms)}")
    ev = []; cuts = []
    for i, e in enumerate(cfg["evidence"]):
        dst = os.path.join(cut, f"{i:02d}_{e.get('hap', 'both')}_{e['source']}" + (".tsv" if e["loader"] == "candidates_tsv" else ".gff3")); t = time.time()
        side = dst + ".cut.json"; key = dict(source_file=e["path"], bytes=os.path.getsize(e["path"]), mtime=os.path.getmtime(e["path"]), chromosomes=chroms); n = None
        if os.path.exists(dst) and os.path.exists(side) and not a.recut:                 # a cut made from the same source file (size, time) and chromosomes is read again
            with open(side, encoding="utf-8") as f:
                old = json.load(f)
            n = old["lines_kept"] if old.get("key") == key else None
        reused = n is not None
        if not reused:
            n = cut_lines(e["path"], dst, set(chroms), "chrom" if e["loader"] == "candidates_tsv" else None)
            with open(side, "w", encoding="utf-8") as f:
                json.dump(dict(key=key, lines_kept=n), f)
        cuts.append(dict(source_file=e["path"], cut_file=dst, lines_kept=n, seconds=round(time.time() - t, 1), cut_reused=reused))
        ev.append(dict(e, path=dst))
    t_cut = round(time.time() - t0, 1); print(f"cut of the evidence files: {t_cut} s; lines kept {[c['lines_kept'] for c in cuts]}")
    base = dict(name=f"{label}_chromosome_cut", status="PROVISIONAL", genome_version=cfg.get("genome_version", ""), exclusion_bed=cfg.get("exclusion_bed", ""), evidence=ev, labels=cfg.get("labels"),
                memberships=cfg.get("memberships", []), views=[])
    author = G.DEFAULTS["long_spliced_alignment_max_span_bp"]; runs = {}; secs = {}
    for name, val in [("before_rule_off", None), ("after_rule_on", author)] + [(f"sweep_{k}kb", int(k) * 1000) for k in a.sweep_kb.split(",") if k and int(k) * 1000 != author]:
        t = time.time(); g = G.build(dict(base, settings=dict({"long_spliced_alignment_max_span_bp": val}, **CANON)), os.path.dirname(os.path.abspath(a.config))); G.gate(g); secs[name] = round(time.time() - t, 1)
        if not name.startswith("sweep") and not a.no_export:
            G.export(g, os.path.join(bulk, name))
        runs[name] = g; print(f"build {name} (setting {val}): {secs[name]} s; copies {len(g.nodes_of('copy'))}; long rows {sum(1 for c in g.nodes_of('copy') if FLAG in g.nodes[c]['flags'])}")
    states = {k: family_state(g, label) for k, g in runs.items()}; b, c = states["before_rule_off"], states["after_rule_on"]; rows = []
    member = lambda r: r is not None and r["label_membership"] != "no membership edge to the label"
    scope = [x for x in set(b) | set(c) if member(b.get(x)) or member(c.get(x)) or (x in c and (FLAG in c[x]["flags"] or c[x]["overlaps_long_row"])) or (x in b and OLD in b[x]["flags"]) or (x in c and OLD in c[x]["flags"])
             or (x in b) != (x in c) or (b[x]["flags"], b[x]["sources"], b[x]["start"], b[x]["end"]) != (c[x]["flags"], c[x]["sources"], c[x]["start"], c[x]["end"])]
    for cid in sorted(scope, key=lambda x: ((b.get(x) or c[x])["hap"], (b.get(x) or c[x])["chrom"], (b.get(x) or c[x])["start"], x)):
        x, y = b.get(cid), c.get(cid); z = y or x
        rows.append(dict(copy_id=cid, hap=z["hap"], chrom=z["chrom"], start=z["start"], end=z["end"], span_bp=z["span_bp"], copy_class=z["copy_class"], gene_ids=z["gene_ids"], label_membership=z["label_membership"],
                         row_before=("copy row, excluded" if x["excluded"] else "copy row") if x else "no copy row (its records were linked evidence of, or merged into, another copy)",
                         row_after=("copy row, excluded" if y["excluded"] else "copy row") if y else "no copy row", start_before=x["start"] if x else "", end_before=x["end"] if x else "",
                         flags_before=x["flags"] if x else "", flags_after=y["flags"] if y else "", sources_before=x["sources"] if x else "", sources_after=y["sources"] if y else "",
                         excluded_before=x["excluded"] if x else "", excluded_after=y["excluded"] if y else "", exclusion_names_after=y["exclusion_names"] if y else "",
                         conservative_before=bool(x and x["in_conservative_view"]), conservative_after=bool(y and y["in_conservative_view"]),
                         inclusive_before=bool(x and x["in_inclusive_view"]), inclusive_after=bool(y and y["in_inclusive_view"]),
                         conservative_reasons_before=x["conservative_reasons"] if x else "", conservative_reasons_after=y["conservative_reasons"] if y else "",
                         overlaps_long_row_after=y["overlaps_long_row"] if y else "",
                         change=("long row (rule): excluded, not a copy" if y and FLAG in y["flags"] else "enters the conservative view" if (y and y["in_conservative_view"]) and not (x and x["in_conservative_view"])
                                 else "leaves the conservative view" if (x and x["in_conservative_view"]) and not (y and y["in_conservative_view"]) else "flags or sources changed" if x and y and (x["flags"], x["sources"]) != (y["flags"], y["sources"]) else "unchanged")))
    def counts(st, key):
        d = {}
        for r in st.values():
            if r[key]:
                d[r["hap"]] = d.get(r["hap"], 0) + 1
        return dict(sorted(d.items()))
    sweep = {}
    for name, g in runs.items():
        v = g.settings["long_spliced_alignment_max_span_bp"]; lr = [x for x in g.nodes_of("copy") if FLAG in g.nodes[x]["flags"]]; st = states[name]
        sweep[name] = dict(setting_bp=v, long_rows_on_the_cut_chromosomes=len(lr), long_evidence_records=sum(len(g.sources(x, "evidence_of")) for x in lr), copies_flagged_spanned_by_long_alignment=sum(1 for x in g.nodes_of("copy") if OLD in g.nodes[x]["flags"]),
                           label_copies_conservative=counts(st, "in_conservative_view"), label_copies_inclusive=counts(st, "in_inclusive_view"),
                           copy_rows_not_excluded_on_the_cut=sum(1 for x in g.nodes_of("copy") if not g.nodes[x]["excluded"]), build_seconds=secs[name])
    write_tsv(os.path.join(out, f"LONG_ALIGNMENT_before_after_copies_{label}_2026-12-01.tsv"), rows, list(rows[0]) if rows else [],
              LABEL + ("BOTH builds with settings['canonical_model_anchor'] ON (copies.py rule g, lane L64): a comparison run, not the stored run. " if CANON else "") + f"Label {label}. One row per copy of the cut chromosomes that is a member of the label, or is a long row of the rule, or overlaps one, or carries the flag spanned_by_long_alignment, or whose row, flags, sources or coordinates differ between the two builds. before = settings.long_spliced_alignment_max_span_bp None (rule off), after = {author} (author value). Views = gfcgraph.view_presets('R1_label', scope_labels=[label]) (PROPOSAL presets).")
    write_tsv(os.path.join(out, f"LONG_ALIGNMENT_setting_sweep_{label}_2026-12-01.tsv"), [dict(run=k, **{kk: (json.dumps(vv) if isinstance(vv, dict) else vv) for kk, vv in v.items()}) for k, v in sweep.items()], None,
              LABEL + "Setting sweep on the same chromosome cut: rows excluded as long_spliced_alignment and copies of the label in the two views.")
    info = dict(label=label, canonical_model_anchor=a.canonical_anchor, canonical_gene_models_released_and_kept={k: g.meta.get("canonical_model_anchor", {}).get("canonical_gene_models_released_and_kept", []) for k, g in runs.items()} if CANON else {},
                chromosomes=chroms, config=os.path.abspath(a.config), genome_version=cfg.get("genome_version", ""), author_value_bp=author, rule=G.DEFAULTS["long_spliced_alignment_rule"], cuts=cuts, seconds_cut=t_cut,
                seconds_total=round(time.time() - t0, 1), runs=sweep, changes={k: sum(1 for r in rows if r["change"] == k) for k in sorted({r["change"] for r in rows})}, exports=bulk,
                catalogue_digest={k: G.catalogue_digest(g) for k, g in runs.items() if not k.startswith("sweep")})
    with open(os.path.join(out, f"LONG_ALIGNMENT_run_info_{label}_2026-12-01.json"), "w", encoding="utf-8") as f:
        json.dump(info, f, indent=1, default=str)
    print(json.dumps({k: info[k] for k in ("seconds_total", "changes")}));
    for k, v in sweep.items():
        print(" ", k, json.dumps(v))
    return info


if __name__ == "__main__":
    main()
