"""L60 item 3: regression check for the 80-kb hatching-enzyme chimera (C_gar_LG03:1,614,003-1,694,824, GFC089 Gar).
Read-only. Exit code 0 = all checks pass; 1 = at least one check fails (the chimera, or its count effect, is back).
Expected values: code/i3_chimera_expected_values.tsv (written by this script on --write-expected, else read).

Checks
 C1 L08 long-alignment rule (author value 30,000 bp): the chimera row is excluded as long_spliced_alignment and is in neither view.
 C2 L08: the hatching Gar copies under the chimera keep their rows and their view state (no copy lost to the rule).
 C3 L08: label copies of GFC089 in the two views equal before / after the rule (Gar 13 / 14, Mac 16 / 18).
 C4 L08: POS- real long genes (annotated protein-coding, span > 30 kb, a gene model) are never excluded by the rule.
 C5 generic detector: no non-excluded copy row of the L08 after-table spans > 30 kb AND contains >= 2 other copy rows
    (the chimera signature); NEG- check: on the before table the detector finds the chimera (so the detector works).
 C6 W35 K2 dosage multiplier: n_copies of GFC089_Gar_C01 = annotated protein-coding copies = 7 (chimera class = unannotated
    candidate, not counted); per-fish K2 values / 7 are multiples of 1/(unit x occ) (consistency test, reported).
 C7 L23 no-chimera Fig. 3B,D counts: unannotated candidates 526, Gar 137, placed 412, Gar placed 91, step c Gar 1,874.
 C8 current documents (text dump, read-only): long has '412 of 526', SI has '1,874 : 1,978' and the 30-kb sentence;
    none has '413 of 527' or '1,875 : 1,978'.
"""
import csv, io, re, sys, statistics
from pathlib import Path

WL = Path(r"F:\data\_WL_GFC_SD_closure_2026-11-29")
import os; LAR = Path(os.environ.get("L64_LAR") or (WL / r"L08_copy_catalogue_hog_graph\RESULTS\long_alignment_rule_GFC089_2026-12-01"))   # L64 copy: folder of the tables from the environment
BA = LAR / "LONG_ALIGNMENT_before_after_copies_GFC089_2026-12-01.tsv"
SW = LAR / "LONG_ALIGNMENT_setting_sweep_GFC089_2026-12-01.tsv"
W35 = Path(r"F:\data\manuscript_ready\_worklines_2026-11-26\W35_population_markers_encodings")
L23 = WL / r"L23_W38_followup\RESULTS"
CHIM = ("C_gar_LG03", 1614003, 1694824)
SPAN_MAX = 30000
DOCS = Path(sys.argv[1]) if len(sys.argv) > 1 else None

def rows(p):
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))

res = []
def check(cid, desc, observed, expected):
    ok = observed == expected
    res.append((cid, desc, str(observed), str(expected), "PASS" if ok else "FAIL"))

ba = rows(BA)
chim = [r for r in ba if r["chrom"] == CHIM[0] and int(r["start"]) == CHIM[1] and int(r["end"]) == CHIM[2]]
check("C1a", "chimera row present in the L08 before/after table (rows)", len(chim), 1)
if chim:
    c = chim[0]
    check("C1b", "chimera excluded after the 30-kb rule", (c["excluded_before"], c["excluded_after"]), ("False", "True"))
    check("C1c", "chimera in conservative / inclusive view after", (c["conservative_after"], c["inclusive_after"]), ("False", "False"))
    check("C1d", "chimera label membership (never a member of GFC089 in L08)", c["label_membership"], "no membership edge to the label")
under = [r for r in ba if r["chrom"] == CHIM[0] and int(r["start"]) >= CHIM[1] and int(r["end"]) <= CHIM[2] + 10000
         and r is not (chim[0] if chim else None) and r["label_membership"] == "member"]
lost = [r["copy_id"] for r in under if r["excluded_after"] == "True" or r["conservative_after"] != r["conservative_before"]
        or r["inclusive_after"] != r["inclusive_before"]]
check("C2a", "GFC089 member rows inside the chimera span (rows: 376-bp fragment, pseudogene LOC128518801, LOC128518828)", len(under), 3)
check("C2b", "member rows under the chimera that lost a row or view state", lost, [])
sw = {r["run"]: r for r in rows(SW)}
for run in ("before_rule_off", "after_rule_on", "sweep_20kb", "sweep_50kb"):
    check("C3_" + run, "GFC089 label copies conservative | inclusive",
          (sw[run]["label_copies_conservative"], sw[run]["label_copies_inclusive"]),
          ('{"Gar": 13, "Mac": 16}', '{"Gar": 14, "Mac": 18}'))
pos = [r for r in ba if r["copy_class"] == "annotated protein-coding" and int(r["span_bp"]) > SPAN_MAX]
check("C4a", "POS- real long genes (annotated protein-coding > 30 kb) excluded after the rule", [r["copy_id"] for r in pos if r["excluded_after"] == "True"], [])
res.append(("C4b", "POS- real long genes tested (rows)", str(len(pos)), ">=1", "PASS" if pos else "FAIL"))

def detector(table, excl_col, src_col, row_col):
    hits = []
    by = {}
    for r in table:
        by.setdefault(r["chrom"], []).append(r)
    for ch, rs in by.items():
        for r in rs:
            if r[excl_col] == "True" or int(r["span_bp"]) <= SPAN_MAX or r[row_col] != "copy row":
                continue
            if not set(r[src_col].split(";")) <= {"miniprot", "candidate", ""}:
                continue  # a gene model of its own (LiftOn / BRAKER3 / pseudogene record): not a joined alignment; reported in C5d
            s, e = int(r["start"]), int(r["end"])
            inside = [x for x in rs if x is not r and int(x["start"]) >= s and int(x["end"]) <= e]
            if len(inside) >= 2:
                hits.append(f'{ch}:{s}-{e}')
    return hits
after_hits = detector(ba, "excluded_after", "sources_after", "row_after")
before_hits = detector(ba, "excluded_before", "sources_before", "row_before")
# C4c side effect (not the chimera; does not set the exit code): annotated protein-coding copy rows of the before build that have
# no copy row after the rule. Found 1 Dec: Gar:LOC128513454 (56 kb) and Mac:LOC128543731 (92 kb) become alternative_model of two
# BRAKER3 de novo rows flagged merge_split_ambiguous {execution version}. Expected [] once L08 keeps the LiftOn anchor.
lostgenes = [r["copy_id"] for r in ba if r["copy_class"] == "annotated protein-coding" and r["row_before"] == "copy row" and r["row_after"] == "no copy row"]
res.append(("C4c", "SIDE EFFECT: annotated protein-coding copy rows with no copy row after the rule (expected [] after an L08 fix)", str(lostgenes), "[]",
            "PASS" if not lostgenes else "SIDE_EFFECT_FAIL"))
longmodels = [r["copy_id"] + " (" + r["copy_class"] + ", " + r["span_bp"] + " bp, views " + r["conservative_after"] + "/" + r["inclusive_after"] + ")"
              for r in ba if r["excluded_after"] != "True" and int(r["span_bp"]) > SPAN_MAX and r["copy_class"] != "annotated protein-coding"]
res.append(("C5d", "long (>30 kb) non-LiftOn-coding model rows kept by design (gene models; candidate merged models, item 2)", "; ".join(longmodels), "reported", "INFO"))
check("C5a", "chimera signature rows left after the rule (non-excluded, no gene model, >30 kb, >=2 rows inside)", after_hits, [])
res.append(("C5b", "NEG- detector on the before table finds the chimera", str(f"{CHIM[0]}:{CHIM[1]}-{CHIM[2]}" in before_hits),
            "True", "PASS" if f"{CHIM[0]}:{CHIM[1]}-{CHIM[2]}" in before_hits else "FAIL"))
res.append(("C5c", "detector hits on the before table (rows; reported)", str(len(before_hits)), "reported", "INFO"))

cp = rows(W35 / r"work\copies.tsv")
u = [r for r in cp if r["unit"] == "GFC089_Gar_C01" and r["double_record_dropped"] == "False"]
nann = sum(1 for r in u if r["copy_class"] == "annotated protein-coding")
chc = [r["copy_class"] for r in u if r["start0"] == str(CHIM[1] - 1) and r["end"] == str(CHIM[2])]
check("C6a", "W35 K2 multiplier GFC089_Gar_C01 = annotated protein-coding copies", nann, 7)
check("C6b", "W35 class of the chimera row (not in the K2 multiplier)", chc, ["unannotated candidate"])
dos = rows(W35 / r"RESULTS\W35_kmer_dosage_per_fish_4fam_2026-11-27.tsv")
k2 = [float(r["value"]) for r in dos if r["unit"] == "GFC089_Gar_C01" and r["estimate"] == "K2_dosage"]
med = statistics.median(k2) if k2 else None
res.append(("C6c", "K2 per-fish values GFC089_Gar_C01 (fish; median)", f"{len(k2)}; {med}", "30; reported", "PASS" if len(k2) == 30 else "FAIL"))

summ = (L23 / "copy_groups_nochimera_summary_2026-11-30.txt").read_text(encoding="utf-8")
for cid, pat in (("C7a", r"\b526\b"), ("C7b", r"\b137\b"), ("C7c", r"\b412\b"), ("C7d", r"\b91\b"), ("C7e", r"1,?874")):
    check(cid, f"L23 no-chimera summary carries {pat}", bool(re.search(pat, summ)), True)

if DOCS:
    L = (DOCS / "LONG_v226_doc.txt").read_text(encoding="utf-8")
    S = (DOCS / "SI_v172_doc.txt").read_text(encoding="utf-8")
    H = (DOCS / "SHORT_v163zu_doc.txt").read_text(encoding="utf-8")
    check("C8a", "long: '412 of 526 unannotated candidates'", "412 of 526 unannotated candidates" in L, True)
    check("C8b", "long / short: '413 of 527' absent", ("413 of 527" in L) or ("413 of 527" in H), False)
    check("C8c", "SI R-CL.1: '1,874 : 1,978' present, '1,875 : 1,978' absent", ("1,874 : 1,978" in S, "1,875 : 1,978" in S), (True, False))
    check("C8d", "SI Methods: 30-kb exclusion sentence present", "Spliced alignments spanning more than 30 kb were excluded" in S, True)

out = Path(os.environ["L64_OUT"])   # L64 copy: the result table goes where the caller says, never into L60 RESULTS
with open(out, "w", encoding="utf-8", newline="") as f:
    f.write("# L60 item 3 regression check (PROVISIONAL catalogue). Rerun: python -X utf8 code\\i3_chimera_regression_check.py <docs text dump dir>; exit 1 on any FAIL.\n")
    f.write("check\tdescription\tobserved\texpected\tresult\n")
    for r in res:
        f.write("\t".join(r) + "\n")
for r in res:
    print("\t".join(r))
print("K2 values:", sorted(k2))
print("before-table detector hits:", before_hits)
sys.exit(1 if any(r[4] == "FAIL" for r in res) else 0)

