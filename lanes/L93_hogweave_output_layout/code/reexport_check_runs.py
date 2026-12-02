"""Re-export every check run with the current code: the runs of the paths file and the flow runs (stage 9 only: their b4 / hogweave folders are read, nothing is recomputed, flow_state.json is not touched).
  python -B -X utf8 reexport_check_runs.py"""
import os, sys, glob, argparse
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
from hogweave_export import cli, sources as SRC, util as U


def args(**k):
    d = dict(out=None, dry_run=False, family=None, force=True, no_cards=False, no_data=False, flank=10000, max_region_gb=5.0, sd_intervals=None, sd_organisation=None, organisation_units=None)
    return argparse.Namespace(**dict(d, **k))


def main():
    P = SRC.load_paths(); bad = 0
    for rid, r in P["runs"].items():
        if r.get("kind") != "run of record":
            bad += cli.export_run(P, rid, r, args())
    for sf in sorted(glob.glob(os.path.join(P["out_root"], "_flow_runs", "*", "flow_state.json"))):
        st = U.read_json(sf); rd = os.path.dirname(sf); label = os.path.basename(rd); fam = st["family"]
        b4 = os.path.join(rd, "b4", label); hw = U.newest(os.path.join(rd, "hogweave", "*" + label + "*", fam))
        if not os.path.exists(os.path.join(b4, f"B4_end_to_end_{fam}.tsv")):
            print("no B4 tables:", b4); bad += 1; continue
        pin = os.path.basename(st.get("pinned_code", "") or "pin")
        run = dict(kind="check run, not of record", top_folder="check_runs_not_of_record", rules={"cluster_rule": "gap 500 kb, minimum 3 members", "view": "inclusive_gap500kb_min3", "note": f"flow run {label} of hogweave_export (pinned code {pin}); stage 9 exported again"},
                   units=[dict(id=fam, name=f"{fam} (flow run, check run)", labels=[], b4_dir=b4, hogweave_dir=hw)])
        bad += cli.export_run(P, label, run, args(no_data=True))
    print("check runs: failing checks", bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
