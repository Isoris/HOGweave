"""Cuts the Pfam / COILS rows (with amino-acid positions) of the candidate proteins of the two pilot families from the raw
InterProScan 5.78-109.0 TSVs (read-only, 5.6 GB per haplotype, one pass each) into fixtures/family_<x>/domains.cut.tsv.
Run once:  python -B validation/cut_domains.py      (cost: 2 x one sequential read of 5.6 GB; a few minutes)
The protein of a gene is the panel protein (protein_ids.cut.tsv: default_id = rna-<transcript>); InterProScan ids are
<hap>_<gene>_<transcript>. Nothing is computed: rows are selected. C. fuscus per-protein accession SETS (no positions) are cut too.
Other panel species have no per-protein domain table on disk (L14 step 07): said in SOURCES_domains.tsv.
"""
import csv, glob, hashlib, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); FIX = os.path.join(os.path.dirname(HERE), "fixtures")
ANN = r"F:\data\fClaHyb_func_annotation_v1.0"
IPR = {h: ANN + rf"\fClaHyb_{h}\fClaHyb_{h}_interpro\fClaHyb_{h}.genomewide.proteins.interproscan.tsv" for h in ("Gar", "Mac")}
CFUS = r"F:\data\Siluriformes_comparative_v1.0\_domain_comparison_2026-10-28\tables"
PANEL = r"F:\data\Siluriformes_comparative_v1.0\_panel_annotations_2026-10\orthofinder_inputs_v5_noX"
KEEP = ("Pfam", "Coils")


def rows(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def missing_inputs(family_ids, fixtures, fix_root=None, raw=None):
    """-> None when every input exists, else the message the script stops with (0.7.4, L64). fixtures: fixture folder name per
    family id; raw: the raw tables read by the cut (default: the two InterProScan tables and the panel ID map)."""
    fix_root = fix_root or FIX
    missing = [f"{fid}: {os.path.join(fix_root, fx, 'protein_ids.cut.tsv')}" for fid, fx in zip(family_ids, fixtures) if not os.path.isfile(os.path.join(fix_root, fx, "protein_ids.cut.tsv"))]
    if missing:
        return ("STOPPED: cut_domains needs the frozen cut of the family first (protein_ids.cut.tsv not found: " + "; ".join(missing) + "). Run before it: L13 l13_extend.py --family <ID>, "
                "then validation/cut_family_fixtures.py --family <ID>. Nothing was read or written.")
    gone = [p for p in (raw if raw is not None else list(IPR.values()) + [os.path.join(PANEL, "ID_MAP.tsv")]) if not os.path.isfile(p)]
    if gone:
        return "STOPPED: cut_domains cannot find its raw input table(s): " + "; ".join(gone) + ". Nothing was written."
    return None


def main():
    want = {}                                   # (hap, transcript) -> [(family, gene, panel id)]
    sys.path.insert(0, os.path.dirname(HERE)); from gfcgraph import families as FAMREG          # 0.7.2 (L58): --family ID[,ID]; default = the default families (TRIM, CTL)
    A = FAMREG.script_args("cut_domains.py", flags=("--overwrite",))          # 0.7.3: strict command line; an existing cut is not rewritten without --overwrite
    FIXS = [FAMREG.get(f)["fixture"] for f in A.family_ids]
    FAMREG.refuse_overwrite([os.path.join(FIX, f, "domains.cut.tsv") for f in FIXS], A.overwrite, "the domain cut of a frozen fixture"); FAMREG.preflight(A.family_ids, "cut_domains", memory=False)
    # 0.7.4 (L64): inputs are checked before anything is read: a family whose cut does not exist yet, or a missing raw table, stops the
    # script with a message (it stopped with a Python traceback: FileNotFoundError on protein_ids.cut.tsv)
    stop = missing_inputs(A.family_ids, FIXS)
    if stop:
        sys.exit(stop)
    for fam in FIXS:
        for r in rows(os.path.join(FIX, fam, "protein_ids.cut.tsv")):
            t = r["default_id"].replace("rna-", "", 1)
            want.setdefault((r["hap"], t), []).append((fam, r["gene_id"], r["panel_protein_id"]))
    out = {f: [] for f in FIXS}; seen = {f: set() for f in FIXS}
    for hap, path in IPR.items():
        wt = {t for h, t in want if h == hap}; n = 0
        with open(path, encoding="utf-8", errors="replace") as f:
            for line in f:
                n += 1
                pid, _, rest = line.partition("\t")
                t = pid.rsplit("_", 2)
                t = "_".join(t[-2:]) if len(t) >= 3 else ""
                if t not in wt:
                    continue
                c = line.rstrip("\n").split("\t")
                if len(c) < 9:
                    continue
                for fam, gene, panel in want[(hap, t)]:
                    seen[fam].add((hap, t))
                    if c[3] in KEEP:
                        out[fam].append(dict(hap=hap, gene_id=gene, panel_protein_id=panel, transcript=t, ipr_protein=pid, aa_len=c[2], analysis=c[3], accession=c[4],
                                             name=c[5], start=c[6], end=c[7], score=c[8], interpro=c[11] if len(c) > 11 else ""))
        print(hap, "lines read", n, flush=True)
    cf = {}
    for x in glob.glob(os.path.join(CFUS, "Cfus_ipr559_part*_per_protein.tsv")):
        for r in rows(x):
            cf[r["protein"]] = r.get("pfam_accessions", "")
    idmap = {}
    with open(os.path.join(PANEL, "ID_MAP.tsv"), encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["id_v4"].startswith("Cfusc"):
                idmap[r["id_v4"]] = r["default_id"]
    for fam in out:
        d = os.path.join(FIX, fam)
        rs = sorted(out[fam], key=lambda r: (r["hap"], r["gene_id"], r["analysis"], int(r["start"]), int(r["end"]), r["accession"]))
        cols = ["hap", "gene_id", "panel_protein_id", "transcript", "ipr_protein", "aa_len", "analysis", "accession", "name", "start", "end", "score", "interpro"]
        with open(os.path.join(d, "domains.cut.tsv"), "w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(cols)
            for r in rs:
                w.writerow([r[c] for c in cols])
        with open(os.path.join(d, "domains_scanned_proteins.cut.tsv"), "w", encoding="utf-8", newline="") as f:
            f.write("hap\ttranscript\n")
            for h, t in sorted(seen[fam]):
                f.write(f"{h}\t{t}\n")
        with open(os.path.join(d, "domains_cfus_sets.cut.tsv"), "w", encoding="utf-8", newline="") as f:
            f.write("panel_protein_id\tdefault_id\tpfam_accessions\tfound\n")
            for pid, did in sorted(idmap.items()):
                acc = cf.get(did, cf.get(did.replace("rna-", "", 1)))
                f.write(f"{pid}\t{did}\t{acc or ''}\t{acc is not None}\n")
        with open(os.path.join(d, "SOURCES_domains.tsv"), "w", encoding="utf-8", newline="") as f:
            f.write("source\tcut\n")
            for h, p in IPR.items():
                f.write(f"{p}\tPfam and Coils rows of the panel proteins of the candidate genes ({h}); size {os.path.getsize(p)} bytes (md5 not computed: 5.6 GB)\n")
            f.write(f"{CFUS}\\Cfus_ipr559_part*_per_protein.tsv\tC. fuscus per-protein Pfam accession sets (InterProScan 5.59; no positions, no order)\n")
            f.write("other panel species\tno per-protein domain table on disk (L14 l14_07_length_outliers.py searched)\n")
        print(fam, "domain rows", len(rs), "proteins with any InterProScan row", len(seen[fam]))


if __name__ == "__main__":
    main()
