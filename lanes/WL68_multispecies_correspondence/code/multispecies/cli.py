"""Command line of the multispecies module.

Standalone:        python -m multispecies <command> ...
Inside HOGweave:   hogweave multispecies <command> ...   (the HOGweave parser calls add_subparser(); see MERGE_NOTE_for_WL88.md)

Commands: build (the correspondence tables + sqlite), query (by gene / by interval), export (contract tables, feature
annotation, set files), annotate-variants (variant -> copy / HOG / slot set files), validate is part of build (--validate)."""
import argparse
import json
import os
import sys

from . import NAME, VERSION, DATE
from . import util as U


def _log(*a):
    import datetime
    print(datetime.datetime.now().strftime("%H:%M:%S"), *a, flush=True)


def cmd_build(a):
    from .engine import Build
    from . import controls as K
    cfg = U.load_json(a.config)
    out = a.out or cfg.get("out_dir")
    if not out:
        raise SystemExit("no output folder: give --out or out_dir in the configuration")
    from . import maturity as MT
    MT.announce("build", _log)
    U.memory_gate(a.min_free_gb, _log)
    b = Build(cfg, _log).run(spool_dir=out)
    os.makedirs(out, exist_ok=True)
    head = ["%s %s (%s); focus node %s" % (NAME, VERSION, DATE, b.focus)]
    ok = True
    inv = K.invariants(b)
    U.write_tsv(os.path.join(out, "CHECKS.tsv"), [dict(check=n, result="pass" if o else "FAIL", detail=d) for n, o, d in inv], ["check", "result", "detail"], head, maturity="CHECKS.tsv")
    for n, o, d in inv:
        _log("  [%s] %s: %s" % ("pass" if o else "FAIL", n, d))
        ok = ok and o
    if a.controls or a.validate:
        vd = os.path.join(out, "validation")
        gk = sorted(k for k, g in cfg["genomes"].items() if g.get("genespace_genome"))
        rows = []
        if len(gk) >= 2:
            ga = cfg.get("genespace", {}).get("reference")
            first = [k for k in gk if cfg["genomes"][k]["genespace_genome"] == ga] or gk[:1]
            x, y = first[0], [k for k in gk if k != first[0]][0]
            rows, _pairs = K.run_controls(b, x, y, seed=a.seed)
            rows += K.crosswalk_shift_control(b)
        loci = cfg.get("validation_loci", [])
        for locus in loci:
            for g in gk:
                r = K.window_null(b, locus, g, seed=a.seed)
                if r:
                    rows.append(r)
        U.write_tsv(os.path.join(vd, "CONTROLS.tsv"), rows, K.CONTROL_COLS, head + ["POS- / NEG- controls; sampling procedure in multispecies/controls.py"], maturity="validation/CONTROLS.tsv")
        for r in rows:
            _log("  %s: %s / %s = %s (expected: %s)" % (r["control"], r["n_same_slot"], r["n_units"], U.cell(r["share_same_slot"]), r["expected"]))
        if loci:
            lr = list(K.locus_rows(b, loci))
            U.write_tsv(os.path.join(vd, "LOCI.tsv"), lr, K.LOCUS_COLS, head + ["per validation locus and genome: states of the copies, slots, partner positions"], maturity="validation/LOCI.tsv")
            U.write_tsv(os.path.join(vd, "LOCI_species_counts.tsv"), K.locus_species_rows(b, loci),
                        ["locus", "node", "n_hogs", "species", "n_copies_in_these_hogs", "annotation_is_projection", "note"],
                        head + ["copies of every species of the focus clade in the HOGs of the locus copies; counts only, no gain or loss is stated"], maturity="validation/LOCI_species_counts.tsv")
            for r in lr:
                _log("  locus %s %s: copies %s; ASSIGNED %s, AMBIGUOUS %s, NOT_FOUND %s, NOT_TESTABLE %s; slots %s (one copy in each genome %s); partners: %s"
                     % (r["locus"], r["genome"], r["n_copies"], r["n_ASSIGNED"], r["n_AMBIGUOUS"], r["n_NOT_FOUND"], r["n_NOT_TESTABLE"], r["n_slots"],
                        r["n_slots_one_copy_in_each_genome"], r["partner_contigs"]))
    # the large tables last: the checks and the validation tables above need only the copies of the configured genomes
    counts = b.write(out)
    _log("copies %d; slots %d; HOGs at %s %d" % (counts["copies"], counts["slots"], b.focus, counts["hogs_at_focus"]))
    _log("states: " + "; ".join("%s %d" % kv for kv in sorted(counts["states"].items())))
    for g, st in sorted(counts["states_by_genome"].items()):
        if g in cfg["genomes"]:
            _log("  %s: " % g + "; ".join("%s %d" % kv for kv in sorted(st.items())))
    U.write_manifest(out, head[0])
    _log("done")
    return 0 if ok else 1


def _print_rows(rows, cols, out=None):
    fh = open(out, "w", encoding="utf-8", newline="\n") if out else sys.stdout
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(U.cell(r.get(c, "")) for c in cols) + "\n")
    if out:
        fh.close()


SHORT = ["relation", "copy_id", "genome", "contig", "start0", "end", "strand", "hog_focus", "pg_ref_id", "syn_ref_chr", "syn_ref_ord", "slot_id", "state", "reason"]


def cmd_query(a):
    from .query import Correspondence, parse_region
    from .engine import COPY_COLS
    q = Correspondence(a.db)
    rows = []
    if a.gene:
        for gid in a.gene:
            hits = q.by_gene(gid)
            if not hits:
                rows.append(dict(relation="query", copy_id=gid, state="NOT_FOUND", reason="no copy with this gene id, copy id, protein id or GENESPACE id in the table"))
            for h in hits:
                if a.partners:
                    rows += [dict(r, relation=rel if rel != "self" else "query") for rel, r in q.partners(h["copy_id"])]
                else:
                    rows.append(dict(h, relation="query"))
    if a.region:
        for reg in a.region:
            c, s, e = parse_region(reg)
            for h in q.by_interval(c, s, e, a.genome, a.contained):
                if a.partners:
                    rows += [dict(r, relation=rel if rel != "self" else "query") for rel, r in q.partners(h["copy_id"])]
                else:
                    rows.append(dict(h, relation="query"))
    if a.bed:
        with open(a.bed, encoding="utf-8") as fh:
            for line in fh:
                f = line.split()
                if len(f) < 3 or line.startswith(("#", "track", "browser")):
                    continue
                name = f[3] if len(f) > 3 else "%s:%s-%s" % (f[0], f[1], f[2])
                hits = q.by_interval(f[0], int(f[1]), int(f[2]), a.genome, a.contained)
                if not hits:
                    rows.append(dict(relation="query", query_interval=name, copy_id="none", state="NOT_FOUND", reason="no copy overlaps the interval"))
                for h in hits:
                    if a.partners:
                        rows += [dict(r, relation=rel if rel != "self" else "query", query_interval=name) for rel, r in q.partners(h["copy_id"])]
                    else:
                        rows.append(dict(h, relation="query", query_interval=name))
    cols = (["query_interval"] if a.bed else []) + (["relation"] + COPY_COLS if a.full else SHORT)
    _print_rows(rows, cols, a.out)
    q.close()
    return 0


def cmd_export(a):
    from . import exports as X, maturity as MT
    MT.announce("export", _log)
    X.export(a.db, a.out, a.genomes.split(","), [x for x in (a.family or "").split(",") if x] or None, _log)
    return 0


def cmd_annotate(a):
    from . import exports as X, maturity as MT
    MT.announce("annotate-variants", _log)
    X.annotate_variants(a.db, a.variants, a.out, a.genomes.split(","), tuple(a.levels.split(",")), a.flank, _log)
    return 0


def add_arguments(p):
    sub = p.add_subparsers(dest="ms_command")
    b = sub.add_parser("build", help="build the per-copy correspondence tables from existing HOG and GENESPACE tables")
    b.add_argument("--config", required=True, help="paths file (JSON); the code holds no project path")
    b.add_argument("--out", help="output folder (default: out_dir of the configuration)")
    b.add_argument("--controls", action="store_true", help="also run the POS- / NEG- controls")
    b.add_argument("--validate", action="store_true", help="also write the per-locus validation tables (validation_loci of the configuration)")
    b.add_argument("--seed", type=int, default=20261208)
    b.add_argument("--min-free-gb", type=float, default=1.2)
    b.set_defaults(func=cmd_build)
    q = sub.add_parser("query", help="query the correspondence by gene id or by interval (0-based half-open)")
    q.add_argument("--db", required=True, help="correspondence.sqlite written by build")
    q.add_argument("--gene", action="append", help="gene id, copy id, protein id or GENESPACE id (repeatable)")
    q.add_argument("--region", action="append", help="contig:start0-end, 0-based half-open (repeatable)")
    q.add_argument("--bed", help="BED file of intervals (0-based half-open); column 4 = name of the interval")
    q.add_argument("--genome", help="restrict interval queries to one genome key")
    q.add_argument("--contained", action="store_true", help="copies inside the interval only (default: overlap)")
    q.add_argument("--partners", action="store_true", help="also list the copies of the same slot, HOG at the focus node and pangene entry")
    q.add_argument("--full", action="store_true", help="every column")
    q.add_argument("--out", help="write to a file instead of the screen")
    q.set_defaults(func=cmd_query)
    e = sub.add_parser("export", help="contract tables, feature annotation table and interval set files")
    e.add_argument("--db", required=True)
    e.add_argument("--out", required=True)
    e.add_argument("--genomes", required=True, help="genome keys with coordinates, comma separated (the frame of the population reads first)")
    e.add_argument("--family", help="catalogue family labels, comma separated (default: every copy)")
    e.set_defaults(func=cmd_export)
    v = sub.add_parser("annotate-variants", help="variant -> copy / HOG / slot; REGENIE, SAIGE-GENE and GCTA / PLINK set files")
    v.add_argument("--db", required=True)
    v.add_argument("--variants", required=True, help=".bim, VCF (.vcf / .vcf.gz) or a table with a CHROM POS ID REF ALT header")
    v.add_argument("--out", required=True)
    v.add_argument("--genomes", required=True, help="genome key(s) whose contigs the variants are called on")
    v.add_argument("--levels", default="copy,hog,copy_slot")
    v.add_argument("--flank", type=int, default=0, help="bp added on both sides of a copy")
    v.set_defaults(func=cmd_annotate)
    return p


def add_subparser(subparsers):
    """for the HOGweave top-level parser: subparsers.add_parser('multispecies') with the commands of this module"""
    p = subparsers.add_parser("multispecies", help="per-copy correspondence across species and haplotypes")
    add_arguments(p)
    p.set_defaults(func=lambda a: (p.print_help() or 2))
    return p


def main(argv=None):
    p = argparse.ArgumentParser(prog="hogweave multispecies", description="%s %s (%s)" % (NAME, VERSION, DATE))
    add_arguments(p)
    a = p.parse_args(argv)
    if not getattr(a, "func", None):
        p.print_help()
        return 2
    return a.func(a)
