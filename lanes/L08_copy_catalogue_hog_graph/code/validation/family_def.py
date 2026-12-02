"""family_def (0.7.2, lane L58): the family definition files (code/families/<ID>.family.json) from the command line.

    python -B validation/family_def.py                                   list: every registered family, its labels, switches, folders (nothing is written)
    python -B validation/family_def.py check [--family ID]               definitions + orthogroup snapshot against the orthogroup run each one names
    python -B validation/family_def.py rebuild-orthogroups --family ID [--og-table FILE --run-id NAME]
                                                                         ONE command after a new OrthoFinder run: the snapshot is derived again from the catalogue labels
                                                                         (catalogue.genes_table must carry the orthogroups of that run) and written into the definition file
    python -B validation/family_def.py dry-run --family ID [--out FILE]  proxy subsets, sizes and projected tree time from the definition alone: NOTHING is computed
                                                                         (no alignment, no network, no tree); for the real subsets after b5: L14 l14_20_stage2.py plan --dry-run --family ID
    python -B validation/family_def.py blocks --family ID [--scope 17|13] [--out DIR]
                                                                         per-sequence block occupancy + 'fragment model' flag of the trimmed alignments of the family (a table; no filter)
"""
import argparse, csv, json, math, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE)
from gfcgraph import families as F, blocks as BL
from gfcgraph.version import __version__

COSTFIT = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L14_tree_rebuild_TRIM_CTL\RESULTS\COST_MODEL_fit_2026-11-29.json"
PROJECTED = ["Channallabes_apus", "Clarias_dussumieri", "Plotosus_lineatus", "Trichomycterus_rosablanca"]          # b2 PROJECTED (13-taxon scope = 17 minus these)
HAPSP = {"Gar": "Clarias_gariepinus", "Mac": "Clarias_macrocephalus"}
SLOWDOWN = 2.0; COLS = (600, 900); MIN_LEAVES = 4          # measured local slowdown and assumed trimmed columns of L47 s4; subsets.SUBSET_SETTINGS min_tree_leaves


def cmd_list(a):
    for fid in F.ids():
        d = F.get(fid); sw = F.resolve_switches(d)
        print(f"{fid}  [{d['status']}; default runs: {d['in_default_runs']}]  {d['name']}")
        print(f"   unit labels {', '.join(d['unit_labels'])}; fixture {d['fixture']} ({'cut' if os.path.isfile(os.path.join(F.fixture_dir(fid), 'L13_candidates.cut.tsv')) else 'NOT cut yet'}); orthogroup snapshot: {len(d['orthogroups']['ids'])} ids of run '{d['orthogroups']['run_id']}'")
        print(f"   folders: {F.results_dir(fid, 'tree_inputs')} | {F.results_dir(fid, 'og_network')} | {F.results_dir(fid, 'rebuilt_trees')} | {F.work_root(fid)}")
        for r in sw["report"]:
            print(f"   switch {r['switch']}: {r['value']} (default {r['default']}; options {r['options']}) - {r['status']}")


def cmd_check(a):
    bad = 0
    for fid in ([a.family] if a.family else F.ids()):
        d = F.get(fid)
        try:
            r = F.check_orthogroups(d); idl, per, n, none = F.derive_orthogroups(d); acc = F.check_domain_accessions(d)
            if acc:
                print(f"{fid}: genes of the annotation table per added Pfam accession: " + "; ".join(f"{c}: " + ", ".join(f"{a} {v}" for a, v in sorted(x.items())) for c, x in sorted(acc.items())))
            same = idl == sorted(d["orthogroups"]["ids"])
            print(f"{fid}: definition valid; orthogroup snapshot {r['n_ids']} ids, all in run '{r['run_id']}' (table md5 {r['md5']}); derived again from the labels: {len(idl)} ids, {'equal to the snapshot' if same else 'DIFFERENT from the snapshot: rebuild-orthogroups'}; member genes {n}, without an orthogroup {none}")
            bad += not same
        except F.FamilyDefinitionError as e:
            print(f"{fid}: REFUSED: {e}"); bad += 1
    sys.exit(1 if bad else 0)


def cmd_rebuild(a):
    d = F.get(a.family); og, per = F.rebuild_orthogroups(d["definition_file"], a.og_table, a.run_id, a.date)
    print(f"{a.family}: orthogroup snapshot rebuilt from the labels {', '.join(d['unit_labels'])}: {len(og['ids'])} ids of run '{og['run_id']}' (table md5 {og['table_md5']}); member genes {og['member_genes']}, without an orthogroup {og['member_genes_without_orthogroup']}; "
          f"single-haplotype orthogroups Gar {len(og['single_haplotype_ids']['Gar'])} / Mac {len(og['single_haplotype_ids']['Mac'])}. Written: {d['definition_file']}")


def _cpu_h(fit, n, p):
    return math.exp(fit[0] + fit[1] * math.log(n) + fit[2] * math.log(p)) / 3600


def dry_run_rows(fid, flagged=None, max_sequences=None, domain_classes=None):
    """proxy subsets of a family from its definition and the orthogroup table of the run it names. -> (rows, summary dict)"""
    d = F.get(fid); sw = F.resolve_switches(d, domain_classes, max_sequences, flagged); F.check_orthogroups(d)
    idl, per, n_genes, n_none = F.derive_orthogroups(d)
    with open(COSTFIT, encoding="utf-8") as fh:
        fit = json.load(fh)["all_cpu"]["coef"]
    fl_og = {}                                   # orthogroups reached only through a flagged class
    for fc in d.get("flagged_classes", []):
        s = fc["source"]
        with open(s["table"], encoding="utf-8", newline="") as f:
            genes = {(r[s.get("hap_column", "hap")], r[s.get("gene_column", "gene_id")]) for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t") if all(r.get(k) == v for k, v in s["where"].items())}
        hit = {}
        for r in F._rows(d["catalogue"]["genes_table"]):
            if (r["hap"], r["gid"]) in genes:
                for o in [x.strip() for x in (r.get("og") or "").replace(",", ";").split(";") if x.strip()]:
                    hit[o] = hit.get(o, 0) + 1
        fl_og[fc["id"]] = dict(genes=len(genes), orthogroups={o: c for o, c in hit.items() if o not in per})
    want = set(idl) | {o for v in fl_og.values() for o in v["orthogroups"]}; counts = {}
    with open(d["orthogroups"]["table"], encoding="utf-8", newline="") as f:
        rd = csv.reader(f, delimiter="\t"); hdr = next(rd)
        for c in rd:
            if c and c[0] in want:
                counts[c[0]] = {hdr[i]: len([x for x in c[i].split(",") if x.strip()]) if i < len(c) else 0 for i in range(1, len(hdr))}
    hp = d["subset_rules"]["haplotype_partner"]; rows = []
    for o in sorted(want, key=lambda o: (-sum(counts.get(o, {}).values()), o)):
        v = counts.get(o, {}); n17 = sum(v.values()); n13 = sum(c for s, c in v.items() if s not in PROJECTED); g, m = v.get(HAPSP["Gar"], 0), v.get(HAPSP["Mac"], 0)
        cls = [k for k, x in fl_og.items() if o in x["orthogroups"]]; lab = per.get(o, {})
        hapclass = "Gar only" if g and not m else "Mac only" if m and not g else "both haplotypes" if g and m else "no Gar / Mac protein"
        r = dict(family=fid, proxy_subset=o, basis="orthogroup of a gene with a unit label" if not cls else f"reached only through flagged class {';'.join(cls)}", in_run_with_flagged_out=not cls, in_run_with_flagged_in=True,
                 label_genes_Gar=lab.get("Gar", 0), label_genes_Mac=lab.get("Mac", 0), panel_Gar=g, panel_Mac=m, haplotype_class=hapclass,
                 haplotype_partner_candidate=bool(hp["enabled"] and hapclass in ("Gar only", "Mac only") and max(g, m) >= hp.get("min_members", 1)),
                 n_17taxa=n17, n_13taxa=n13, tree_input_proxy=n17 >= MIN_LEAVES, size_check=("" if n17 < MIN_LEAVES else f"within ({n17} <= {sw['max_sequences']})" if n17 <= sw["max_sequences"] else f"LARGER ({n17} > {sw['max_sequences']}): held by the runner (Galaxy or split: author decision)"))
        for cols in COLS:
            for scope, n in (("17", n17), ("13", n13)):
                c = _cpu_h(fit, n, cols) if n >= MIN_LEAVES else 0.0
                r[f"cpu_h_{scope}taxa_{cols}col"] = round(c, 2); r[f"local_wall_h_{scope}taxa_{cols}col"] = round(c / 1.6 * SLOWDOWN, 2); r[f"galaxy_wall_h_{scope}taxa_{cols}col"] = round(c / 3.9, 2)
        rows.append(r)
    def total(sel):
        return {f"{cols}col": round(sum(r[f"local_wall_h_17taxa_{cols}col"] + r[f"local_wall_h_13taxa_{cols}col"] for r in rows if sel(r)), 1) for cols in COLS}
    over = lambda r: r["size_check"].startswith("LARGER")
    # 0.7.3 (verifier Y10 step 4d): where `l14_20_stage2.py plan` AS CODED places each job: 'local' when the projected local time of the
    # cost fit (CPU / 1.6, no slowdown) is under tree_jobs.local_max_min (20 min), else 'galaxy'; run-local never runs a galaxy job.
    lim = float(d["tree_jobs"].get("local_max_min", 20)); placed = {}
    hpc = [r for r in rows if r["haplotype_partner_candidate"]]; gmax = max((r for r in hpc if r["haplotype_class"] == "Gar only"), key=lambda r: r["panel_Gar"], default=None); mmax = max((r for r in hpc if r["haplotype_class"] == "Mac only"), key=lambda r: r["panel_Mac"], default=None)          # the two with most copies of their haplotype
    joined = None
    if gmax and mmax:
        joined = dict(proxy_subset=f"{gmax['proxy_subset']} + {mmax['proxy_subset']} (if the haplotype-partner rule joins them: decided by b5, not here)", n_17taxa=gmax["n_17taxa"] + mmax["n_17taxa"], n_13taxa=gmax["n_13taxa"] + mmax["n_13taxa"], in_run_with_flagged_out=True, size_check="", tree_input_proxy=True)
    for cols in COLS:
        loc = gal = 0.0; gj = []
        for r in rows:
            for scope in ("17", "13"):
                n = r[f"n_{scope}taxa"]; c = r[f"cpu_h_{scope}taxa_{cols}col"]
                pl = "" if n < MIN_LEAVES else "held (above the size check)" if over(r) else "local" if c / 1.6 * 60 < lim else "galaxy"
                r[f"plan_places_{scope}taxa_{cols}col"] = pl
                if r["in_run_with_flagged_out"] and pl == "local":
                    loc += c / 1.6 * SLOWDOWN
                elif r["in_run_with_flagged_out"] and pl == "galaxy":
                    gal += c / 3.9; gj.append(f"{r['proxy_subset']} {scope} taxa ({c / 1.6 * 60:.0f} min local fit; {c / 3.9:.2f} h Galaxy)")
        placed[f"{cols}col"] = dict(local_jobs_wall_h_with_slowdown=round(loc, 1), galaxy_jobs=gj, galaxy_wall_h=round(gal, 2))
        if joined:
            for scope in ("17", "13"):
                c = _cpu_h(fit, joined[f"n_{scope}taxa"], cols); joined[f"{scope}taxa_{cols}col"] = f"{c / 1.6 * 60:.0f} min local fit -> {'local' if c / 1.6 * 60 < lim else 'galaxy'} ({c / 1.6 * SLOWDOWN:.2f} h local with slowdown; {c / 3.9:.2f} h Galaxy)"
    summ = dict(family=fid, gfcgraph=__version__, definition=d["definition_file"], definition_md5=d["definition_md5"], status=d["status"], orthogroup_run=d["orthogroups"]["run_id"], switches=sw["report"],
                member_genes_with_a_unit_label=n_genes, of_them_without_an_orthogroup=n_none, orthogroups_of_unit_genes=len(idl), flagged_classes=fl_og,
                proxy_subsets_with_4plus_proteins=dict(flagged_out=sum(1 for r in rows if r["tree_input_proxy"] and r["in_run_with_flagged_out"]), flagged_in=sum(1 for r in rows if r["tree_input_proxy"])),
                panel_proteins_17taxa=dict(flagged_out=sum(r["n_17taxa"] for r in rows if r["in_run_with_flagged_out"]), flagged_in=sum(r["n_17taxa"] for r in rows)),
                above_the_size_check=[r["proxy_subset"] for r in rows if over(r)],
                local_wall_h_T1_17_and_13_taxa=dict(all_flagged_out=total(lambda r: r["in_run_with_flagged_out"]), all_flagged_in=total(lambda r: True),
                                                    without_the_subsets_above_the_size_check_flagged_out=total(lambda r: r["in_run_with_flagged_out"] and not over(r)),
                                                    without_the_subsets_above_the_size_check_flagged_in=total(lambda r: not over(r)), the_subsets_above_the_size_check=total(over)),
                plan_as_coded_flagged_out=dict(rule=f"l14_20 plan: a job is local when its projected local time (cost fit, no slowdown) is under {lim:g} min, else Galaxy; run-local runs local jobs only; submit needs --galaxy; jobs above the size check are held", **placed),
                joined_haplotype_pair_example=joined,
                haplotype_partner=dict(enabled=hp["enabled"], candidates_Gar_only=[r["proxy_subset"] for r in rows if r["haplotype_partner_candidate"] and r["haplotype_class"] == "Gar only"],
                                       candidates_Mac_only=[r["proxy_subset"] for r in rows if r["haplotype_partner_candidate"] and r["haplotype_class"] == "Mac only"],
                                       note="candidates only: the pairing (reciprocal best partner above the NEG- floor) is decided by b5 on the sequences; a joined pair is ONE subset whose size is the sum of the two"),
                what_this_is="PROJECTION from the definition and the orthogroup table: one orthogroup = one proxy subset. The real subsets are cut by b5 (network; they can join or split orthogroups). Nothing was aligned, built or run.",
                cost_model=f"L14 cost fit all_cpu (CPU h = exp(a) n^b p^c / 3600; error about a factor 1.7 either way); local wall = CPU / 1.6 x measured slowdown {SLOWDOWN}; Galaxy wall = CPU / 3.9; trimmed columns unknown before alignment: {COLS[0]} and {COLS[1]} assumed")
    return rows, summ


def cmd_dry(a):
    F.note_in_use(F.get(a.family), F.resolve_switches(F.get(a.family), a.domain_classes, a.max_sequences, a.flagged), "family_def dry-run")          # 0.7.4 (L64): values in use
    rows, summ = dry_run_rows(a.family, a.flagged, a.max_sequences, a.domain_classes); cols = list(rows[0]) if rows else []
    lines = ["# DRY RUN (family_def.py dry-run): " + summ["what_this_is"], "# " + summ["cost_model"]] + ["# " + k + ": " + json.dumps(v, ensure_ascii=False, default=str) for k, v in summ.items() if k not in ("what_this_is", "cost_model", "switches")]
    lines += [f"# switch {r['switch']}: {r['value']} (default {r['default']}; options {r['options']}) - {r['status']}" for r in summ["switches"]]
    lines += ["\t".join(cols)] + ["\t".join(str(r[c]) for c in cols) for r in rows]
    if a.out:
        with open(a.out, "w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(lines) + "\n")
        print("written:", a.out)
    for l in lines[:len(lines) - len(rows)] + lines[len(lines) - len(rows):][:12]:
        print(l[:900])
    if len(rows) > 12:
        print(f"... {len(rows) - 12} more proxy subsets" + (" (in the file)" if a.out else " (use --out FILE for all)"))


def cmd_blocks(a):
    fid = a.family; sub = F.subsets_dir(fid); st = os.path.join(F.work_root(fid), "stage2"); rd = lambda p: list(F._rows(p))
    if not os.path.exists(os.path.join(sub, f"{fid}_subsets.tsv")):
        sys.exit(f"STOPPED: no subset table for family {fid} in {sub}. Nothing was written.")
    jobs = []; reused = []
    for r in rd(os.path.join(sub, f"{fid}_subsets.tsv")):
        if r["tree_state"] != "tree_input":
            continue
        job = f"{r['subset_id']}_{a.scope}taxa_T1"; src = job
        if a.scope == "13" and F.file_13taxa(r)[0] == "same_as_17":          # 0.7.4 (L64): placeholder 'same as 17taxa': the 13-taxon label reads the alignment of the 17-taxon job (one job, two labels)
            src = f"{r['subset_id']}_17taxa_T1"; reused.append(job)
        jobs.append((job, r["subset_id"], os.path.join(st, src, src + ".trim.faa"), src if src != job else ""))          # 0.7.5 (F5): the table carries reuse_of for such a label
    if reused:
        print(f"{fid}: {len(reused)} 13-taxon label(s) read the alignment of the 17-taxon job ({F.REUSE_NOTE}): {', '.join(reused)}")
    out = a.out or os.path.join(os.path.dirname(F.results_dir(fid, "tree_inputs")), f"block_occupancy_{F.get(fid)['outputs']['tag']}"); os.makedirs(out, exist_ok=True)
    p, n, missing = BL.family_table(fid, jobs, rd(os.path.join(sub, f"{fid}_subset_leaf_map.tsv")), os.path.join(out, f"{fid}_block_occupancy_{a.scope}taxa_T1.tsv"))
    print(f"{fid}: {n} sequence rows of {len(jobs) - len(missing)} alignments -> {p}; subsets without a trimmed alignment in {st}: {len(missing)} ({', '.join(missing[:6])}{' ...' if len(missing) > 6 else ''})")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sp = ap.add_subparsers(dest="cmd")
    sp.add_parser("list"); c = sp.add_parser("check"); c.add_argument("--family")
    r = sp.add_parser("rebuild-orthogroups"); r.add_argument("--family", required=True); r.add_argument("--og-table"); r.add_argument("--run-id"); r.add_argument("--date")
    d = sp.add_parser("dry-run"); d.add_argument("--family", required=True); d.add_argument("--flagged", choices=("in", "out")); d.add_argument("--max-sequences", type=int); d.add_argument("--domain-classes"); d.add_argument("--out")
    b = sp.add_parser("blocks"); b.add_argument("--family", required=True); b.add_argument("--scope", default="17", choices=("17", "13")); b.add_argument("--out")
    a = ap.parse_args()
    try:
        {None: cmd_list, "list": cmd_list, "check": cmd_check, "rebuild-orthogroups": cmd_rebuild, "dry-run": cmd_dry, "blocks": cmd_blocks}[a.cmd](a)
    except F.FamilyDefinitionError as e:
        sys.exit(f"REFUSED: {e}")


if __name__ == "__main__":
    main()
