"""Lane L104 (2026-12-02): every path of the lane in one place. Inputs are read-only."""
import os

WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
LANE = os.path.join(WL, "L104_organisation_unit_clusters")
CODE = os.path.join(LANE, "code")
RES = os.path.join(LANE, "RESULTS")
DER = os.path.join(RES, "inputs_derived")
BIG = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L104_2026-12-02"
DATE = "2026-12-02"

EXPORT = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L93_2026-12-02\HOGweave_out\RECORD_L14_T1_17taxa_gfc071_2026-12-01"
EXP_T = os.path.join(EXPORT, "tables")
SNAP = os.path.join(LANE, "VERIFIER", "input_snapshot")      # copies.tsv / clusters.tsv of the export as read by run 2 (md5 checked by the verifier); the L93 export was rewritten at 22:16 of 2 Dec with another column layout
KEYED = os.path.join(BIG, "for_L93_exporter_keyed_by_source_cluster_id_fixround")
L95_T = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L95_2026-12-02\SD_out\tables"
L21 = os.path.join(WL, "L21_FC09_cluster_architecture")
L21_CFG = os.path.join(L21, "code", "config", "run_L24_gap500kb_record.json")
L21_RUN = os.path.join(L21, "RESULTS", "run_L24_gap500kb_record")
L21_ADD = os.path.join(L21, "RESULTS", "additions_fix_2026-12-01", "run_L24_gap500kb_record")
L21_STORE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L21_FC09_cache\similarity_store"

RUN_NAME = "run_L104_unit_clusters"
RUN = os.path.join(BIG, RUN_NAME)                       # gfcarch run tables (large)
ADD_OUT = os.path.join(BIG, "additions")                # additions tables: ADD_OUT\RUN_NAME
ADD_BIG = os.path.join(BIG, "additions_big")
ADD = os.path.join(ADD_OUT, RUN_NAME)
CACHE = os.path.join(BIG, "cache")
CONFIG = os.path.join(CODE, "config", "run_L104_unit_clusters.json")
UNITS = ("TRIM", "CTL")
HEAD = ["lane L104 (2026-12-02): internal organisation of the 81 clusters of the two family units of record (TRIM 38, C-type lectin 43) of the HOGweave run of record RECORD_L14_T1_17taxa_gfc071_2026-12-01",
        "computed with a COPY of gfcarch (0.1.0 pipeline + 0.2.1 additions of lane L21; changes of the copy: code\\CHANGES_L104_gfcarch_copy_2026-12-02.tsv); every setting is a proposal of the record run, not a new decision; values are not numbers of record",
        "RUN 2 (coordinator decision of 2 Dec): every member enters by its copies.tsv interval and strand; where copies.tsv records no strand and the annotation record has one, that strand is kept and marked 'strand from the annotation record'; run 1 (gene-record intervals) is kept under the suffix _run1_annotation_intervals",
        "haplotypes: Gar = C. gariepinus haplotype, Mac = C. macrocephalus haplotype of the F1 assembly fClaHyb v1.0.2; coordinates 1-based, closed"]


def read_tsv(path):
    """list of dicts; '#' lines skipped"""
    rows, cols = [], None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip("\n"):
                continue
            p = line.rstrip("\n").split("\t")
            if cols is None:
                cols = p
                continue
            rows.append(dict(zip(cols, p + [""] * (len(cols) - len(p)))))
    return rows


def write_tsv(path, rows, cols, head=()):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".part"
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        for h in head:
            fh.write("# " + h + "\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")).replace("\t", " ").replace("\n", " ") for c in cols) + "\n")
    os.replace(tmp, path)
    return len(rows)
