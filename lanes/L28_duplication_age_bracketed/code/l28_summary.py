"""L28 summary counts from the node / locus tables: per family x root ensemble x state x age class, per haplotype, traps.
    python -B l28_summary.py [--tag 2026-11-30_TEST]
"""
import os, sys, csv, argparse, json, statistics as S
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import l28_lib as L
RES = os.path.join(os.path.dirname(HERE), "RESULTS")
STABLE = ("BRACKETED", "ONE_SIDED_TIP", "ONE_SIDED_ROOT")
AGE3 = ("before the Gar-Mac split", "after the split, Gar lineage", "after the split, Mac lineage")


def rd(p):
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def q(v):
    v = sorted(v)
    if not v:
        return ""
    n = len(v)
    return f"{S.median(v):.3f} [{v[int(0.25 * (n - 1))]:.3f}-{v[int(0.75 * (n - 1))]:.3f}], n = {n}"


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--tag", default="2026-11-30_TEST"); ap.add_argument("--families", default=",".join(L.DEFAULT_FAMILIES)); a = ap.parse_args()
    N = rd(os.path.join(RES, f"L28_duplication_nodes_{a.tag}.tsv")); label = N[0]["label"] if N else ""
    rows = []; key = {}
    for fam in a.families.split(","):
        for sfx, ens in (("", L.STRICT), ("_LA", L.LOSS_AWARE)):
            X = [r for r in N if r["family"] == fam and (int(r["Gar_leaves"]) or int(r["Mac_leaves"]))]
            def add(measure, value, note=""):
                rows.append(dict(label=label, family=fam, root_ensemble=ens, measure=measure, value=value, note=note)); key[f"{fam}{sfx}|{measure}"] = value
            add("duplication-type clades with a Gar or Mac copy below", len(X))
            for st in ("BRACKETED", "ONE_SIDED_TIP", "ONE_SIDED_ROOT", "UNRESOLVED_SUPPORT", "UNRESOLVED_ROOT", "NOT_CALLED_IN_THESE_READINGS"):
                add(f"state {st}", sum(1 for r in X if r["state" + sfx] == st))
            stb = [r for r in X if r["state" + sfx] in STABLE]
            for age in AGE3:
                ss = [r for r in stb if r["age_class" + sfx] == age]
                add(f"stable: {age}", len(ss), "BRACKETED + ONE_SIDED")
                if age == AGE3[0]:
                    add("stable before the split, with Gar copies under >= 2 children (retained in Gar)", sum(1 for r in ss if int(r["Gar_n_pairs"] or 0) > 0))
                    add("stable before the split, with Mac copies under >= 2 children (retained in Mac)", sum(1 for r in ss if int(r["Mac_n_pairs"] or 0) > 0))
                    add("stable before the split, mapped to N12", sum(1 for r in ss if r["M" + sfx] == "N12"))
                    add("stable before the split, ONE_SIDED_ROOT (older than the panel root)", sum(1 for r in ss if r["state" + sfx] == "ONE_SIDED_ROOT"))
                else:
                    h = "Gar" if "Gar" in age else "Mac"
                    add(f"stable {age}: one-sided (mapped to the tip species)", sum(1 for r in ss if r["state" + sfx] == "ONE_SIDED_TIP"))
                    add(f"stable {age}: tandem neighbours (upper bounds of recency only)", sum(1 for r in ss if r[f"{h}_tandem"] == "True"))
                    add(f"stable {age}: same 500-kb region incl. tandem", sum(1 for r in ss if r[f"{h}_org_class"] in ("tandem neighbours (no locus between the closest pair)", "same 500-kb region")))
                    ks = [float(r[f"{h}_Ks_ratio_age_APPROX"]) for r in ss if r[f"{h}_Ks_ratio_age_APPROX"]]
                    add(f"stable {age}: Ks-ratio age APPROX (split units) median [IQR]", q(ks), "approximate, never used for a claim")
            ks = [float(r[f"{h}_Ks_ratio_age_APPROX"]) for r in stb if r["age_class" + sfx] == AGE3[0] for h in ("Gar", "Mac") if r[f"{h}_Ks_ratio_age_APPROX"]]
            add("stable before the split: Ks-ratio age APPROX (split units) median [IQR]", q(ks), "approximate, never used for a claim; values < 1 contradict the bracket (conversion, rate, saturation)")
            add("stable before the split: Ks-ratio < 1 (younger than the split by Ks while the tree brackets it before)", sum(1 for r in stb if r["age_class" + sfx] == AGE3[0] for h in ("Gar", "Mac") if r[f"{h}_Ks_ratio_age_APPROX"] and float(r[f"{h}_Ks_ratio_age_APPROX"]) < 1))
            add("stable with losses inferred (children species sets differ)", sum(1 for r in stb if r["loss_inferred"] == "True"))
            add("local amplification nodes (all leaves one haplotype, one region), stable", sum(1 for r in stb if r["local_amplification"] == "True"))
            conv = [r for r in X if r["conversion_flag"].startswith("tree sisters")]
            add("conversion flag: within-haplotype tree sisters in one region whose positional partners differ (all states)", len(conv), ";".join(r["node_id"] for r in conv))
            add("conversion flag: of these, stable after-the-split", sum(1 for r in conv if r["state" + sfx] in STABLE and r["age_class" + sfx] in AGE3[1:]))
            add("conversion check not assessable (a positional partner missing)", sum(1 for r in X if r["conversion_flag"].startswith("not assessable")))
            add("conversion check: partners shared (no conflict)", sum(1 for r in X if r["conversion_flag"].startswith("no:")))
    L.write_tsv(os.path.join(RES, f"L28_counts_{a.tag}.tsv"), rows, f"{label}. Counts per family and root ensemble from L28_duplication_nodes_{a.tag}.tsv (clades with a Gar or Mac copy below). 'stable' = BRACKETED + ONE_SIDED_TIP + ONE_SIDED_ROOT.")
    with open(os.path.join(RES, f"L28_counts_{a.tag}.json"), "w", encoding="utf-8") as f:
        json.dump(key, f, indent=1)
    for r in rows:
        print(r["family"], "LA" if r["root_ensemble"] == L.LOSS_AWARE else "strict", "|", r["measure"], "=", r["value"])


if __name__ == "__main__":
    main()
