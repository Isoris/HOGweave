"""Cuts the GENESPACE pangene rows of the candidate genes of the two pilot families from the Gar-referenced pangene table of the
W32 run (read-only) into fixtures/family_<x>/genespace_pangenes_Garref.cut.tsv. In ONE reference's table a pgID is one syntenic
position: Gar and Mac genes with the same pgID are a positional (microsynteny) pair. The pgID values of the L13 table come from
each haplotype's own table and are NOT comparable between haplotypes (found 2026-11-29: 0 shared pgID in TRIM).
Run once:  python -B validation/cut_pangenes.py     (cost: one 48,000-row gz table per family; seconds)
"""
import csv, gzip, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); FIX = os.path.join(os.path.dirname(HERE), "fixtures")
SRC = r"D:\worklines_2026-11-27\W32\genespace_run\pangenes\fClaHybGar_pangenes.txt.gz"
PRE = {"fClaHybGar": ("Gar", "fClaHybGar_"), "fClaHybMac": ("Mac", "fClaHybMac_")}


def main():
    with gzip.open(SRC, "rt", encoding="utf-8") as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if r["genome"] in PRE]
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from gfcgraph import families as FAMREG      # 0.7.2 (L58): --family ID[,ID]; default = the default families (TRIM, CTL)
    A = FAMREG.script_args("cut_pangenes.py", flags=("--overwrite",))         # 0.7.3: strict command line; an existing cut is not rewritten without --overwrite
    FAMREG.refuse_overwrite([os.path.join(FIX, FAMREG.get(f)["fixture"], "genespace_pangenes_Garref.cut.tsv") for f in A.family_ids], A.overwrite, "the pangene cut of a frozen fixture"); FAMREG.preflight(A.family_ids, "cut_pangenes", memory=False)
    for fam in [FAMREG.get(f)["fixture"] for f in A.family_ids]:
        with open(os.path.join(FIX, fam, "protein_ids.cut.tsv"), encoding="utf-8", newline="") as f:
            want = {(r["hap"], r["gene_id"].replace(":", "_").replace("/", "_")): r["gene_id"] for r in csv.DictReader(f, delimiter="\t")}
        out = []
        for r in rows:
            hap, pre = PRE[r["genome"]]; core = r["id"][len(pre):] if r["id"].startswith(pre) else r["id"]
            if (hap, core) in want:
                out.append(dict(pgID=r["pgID"], hap=hap, gene_id=want[(hap, core)], genespace_id=r["id"], flag=r["flag"], og=r["og"], interpChr=r["interpChr"], interpOrd=r["interpOrd"]))
        with open(os.path.join(FIX, fam, "genespace_pangenes_Garref.cut.tsv"), "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["pgID", "hap", "gene_id", "genespace_id", "flag", "og", "interpChr", "interpOrd"], delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
        with open(os.path.join(FIX, fam, "SOURCES_pangenes.tsv"), "w", encoding="utf-8", newline="") as f:
            f.write(f"source\tcut\n{SRC}\t{len(out)} rows of the candidate genes (Gar-referenced pangene table; ids normalised as in the validated crosswalk: ':' and '/' written '_')\n")
        pg = {}
        for r in out:
            pg.setdefault(r["pgID"], set()).add(r["hap"])
        print(fam, "rows", len(out), "pgID with both haplotypes", sum(1 for v in pg.values() if len(v) == 2))


if __name__ == "__main__":
    main()
