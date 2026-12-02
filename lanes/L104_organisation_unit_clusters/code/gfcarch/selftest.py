"""Self-test on the synthetic fixture (no project data): the whole run, then checks of planted facts. Fixture evidence only."""
import os
import tempfile
import time

from . import config as CFG
from . import fixture, pipeline


def run_fixture(folder=None, long_layout=False, nulls=True, log=lambda *a: None):
    folder = folder or tempfile.mkdtemp(prefix="gfcarch_selftest_")
    ov, long_table, built = fixture.write(os.path.join(folder, "fixture"))
    if long_layout:
        ov["cluster_table"] = long_table
    ov["continuum_null_draws"] = 199
    ov["stability"] = {"n_subsample": 20, "subsample_fraction": 0.8, "n_bootstrap": 20, "size_strata": 3}
    ov["homolog"] = {"n_perm": 99, "max_alternates": 1000}
    cfg = CFG.make(ov)
    R = pipeline.run(cfg, os.path.join(folder, "out_long" if long_layout else "out"), nulls=nulls, log=log)
    return R, built, folder


def checks(R):
    """-> [(name, ok, detail)]"""
    out = []

    def add(name, ok, detail=""):
        out.append((name, bool(ok), detail))
    for f in pipeline.OUTPUT_FILES:
        if f != "architecture_control_results.tsv":
            add(f"output file {f}", os.path.exists(R.path(f)))
    t, q = R.table, R.qc
    add("one row per cluster", len(R.units) == 49, str(len(R.units)))
    add("member without protein is its own flagged class", any(r["flags"].startswith("no_protein") for r in R.class_rows if r["gene_id"] == "F01HAg03"))
    add("excluded interval flagged and out of the model", q["F02_HA_C01"]["excluded_interval"] != "" and "F02_HA_C01" not in R.primary["design"]["ids"])
    add("assembly gap recorded, not an interruption", q["F03_HA_C01"]["n_assembly_gaps"] == 1 and t["F03_HA_C01"]["uninterrupted_step_fraction"] == 1.0)
    add("member id missing from the annotation is reported", q["F04_HA_C01"]["members_not_found"] == "F04HA_not_annotated")
    add("pseudogene record listed, not counted as intervening", q["F17_HA_C01"]["n_pseudogene_records"] == 1
        and t["F17_HA_C01"]["uninterrupted_step_fraction@pseudogenes_counted"] < t["F17_HA_C01"]["uninterrupted_step_fraction"])
    add("two labels of one physical locus counted once", q["F25_HA_C01"]["physical_locus_representative"] == "F05_HA_C01" and "F25_HA_C01" not in R.primary["design"]["ids"])
    st = R.mod["F05_HA_C01"]["0.7"]
    add("ABC unit called, period 3, 5 repeats", any(m["called"] and m["period_tokens"] == 3 and m["n_repeats"] == 5 for m in st["modules"]), str([(m["kind"], m["called"], m["period_tokens"], m["n_repeats"]) for m in st["modules"]]))
    add("classes merge at the low cut-off and split at the high one", t["F05_HA_C01"]["class_richness@0.5"] < t["F05_HA_C01"]["class_richness@0.7"],
        f'{t["F05_HA_C01"]["class_richness@0.5"]} {t["F05_HA_C01"]["class_richness@0.7"]}')
    add("tandem of one class: no module, run = all members", not R.mod["F01_HB_C01"]["0.7"]["statements"]["module_called"]
        and R.mod["F02_HB_C01"]["0.7"]["statements"]["longest_run"] == t["F02_HB_C01"]["n_members"])
    add("strand blocks: one head-on junction", abs(t["F21_HA_C01"]["convergent_fraction"] - 1 / 9) < 1e-9)
    add("interrupted copies: continuity below 1", t["F17_HB_C01"]["uninterrupted_step_fraction"] < 1)
    pr = {(r["cluster_a"], r["cutoff_key"]): r for r in R.pair_rows}
    r = pr[("F05_HA_C01", "0.7")]
    add("whole-locus reversal of the partner: distance 0, orientation 'reversed'", r["d_signed"] == 0 and r["orientation_used"] == "reversed", f'{r["d_signed"]} {r["orientation_used"]}')
    r = pr[("F01_HA_C01", "grid_median")]
    add("one copy fewer: distance = copy-number part only", abs(r["d_signed"] - r["part_copy_number"]) < 1e-9 and r["part_reordering"] == 0, f'{r["d_signed"]} {r["part_copy_number"]}')
    r = pr[("F13_HA_C01", "0.7")]
    add("shuffled partner: no copy-number part, distance > 0", r["part_copy_number"] == 0 and r["d_signed"] > 0)
    add("split of the distance is additive", all(abs(x["d_signed"] - (x["part_copy_number"] + x["part_class_turnover"] + x["part_reordering"] + x["part_orientation"])) < 1e-9
                                                 for x in R.pair_rows if x.get("state") == "compared" and x["cutoff_key"] != "grid_median"))
    add("family, haplotype and SD are not model features", not any(k in n for n in R.primary["design"]["names"] for k in ("family", "hap", "sd_", "species")))
    add("size is not a model feature", "n_members" not in R.primary["design"]["names"] and "span_bp" not in R.primary["design"]["names"])
    add("model fitted with a verdict", "verdict" in R.primary and "ward" in R.primary, R.primary.get("verdict", ""))
    add("overlay table has SD and family-copy columns", "sd_copies_overlapping" in R.ext_rows["F01_HA_C01"] and "family_copies_HA" in R.ext_rows["F01_HA_C01"])
    return out


def main():
    t0 = time.time()
    print(f"{CFG.VERSION} self-test on the synthetic fixture (test outputs, not a result)")
    R, built, folder = run_fixture()
    res = checks(R)
    bad = [x for x in res if not x[1]]
    for name, ok, detail in res:
        print(f"  {'ok  ' if ok else 'FAIL'} {name}" + (f"   [{detail}]" if detail and not ok else ""))
    print(f"  verdict on the fixture: {R.primary.get('verdict')}")
    print(f"{'SELF-TEST PASSED' if not bad else 'SELF-TEST FAILED'}: {len(res) - len(bad)} of {len(res)} checks; {time.time() - t0:.0f} s; outputs in {folder}")
    return 0 if not bad else 1
