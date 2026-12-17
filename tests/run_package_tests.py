#!/usr/bin/env python3
"""run_package_tests.py: run each package's own test suite from this repository copy, one process at a time.

Run with no arguments:   python -B tests/run_package_tests.py             (every package of the table)
                         python -B tests/run_package_tests.py L19 L21     (only these lanes)
Options: --timeout <s> (default 300 per command), --min-free-mb <MB> (default 300: a package is skipped when free memory
is lower; Windows only, elsewhere the check is skipped).

The commands are the ones the lanes use (RESUME_STATE.md of each lane). Each command runs in the package folder
(lanes/<lane>/code). Output goes to test_logs/ (ignored by git); the summary goes to docs/TEST_RESULTS_<date>.tsv.
"""
import datetime, os, re, subprocess, sys, time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SIBLING_KWEAVE_L07 = os.path.join(os.path.dirname(REPO), "KWeave", "lanes", "L07_multik_protein_matcher", "code")
PY = [sys.executable, "-B"]
# lane, package folder, list of commands (argument lists after python), extra PYTHONPATH entries, note
TABLE = [
    ("L19", "lanes/L19_FC04_rank_first_clusters/code", [["-W", "error", "-m", "unittest", "discover", "-s", "tests"]], [], ""),
    ("L20", "lanes/L20_FC05_correspondence_controls/code", [["-m", "unittest", "-v", "tests.test_fc05_controls"]], [], ""),
    ("L21", "lanes/L21_FC09_cluster_architecture/code", [["-W", "error", "-m", "unittest", "discover", "-s", "tests"],
                                                         ["gfc_arch.py"]], [], "second command = self-test"),
    ("L22", "lanes/L22_FC10_microsynteny_hog_glyphs/code", [["-m", "unittest", "discover", "-s", "tests"]], [], ""),
    ("L35", "lanes/L35_HOGweave_cluster_matrices_network/code",
     [["-W", "ignore", "-m", "unittest", "tests.test_core", "tests.test_integration", "tests.test_fixround", "-v"]], [], ""),
    ("L08", "lanes/L08_copy_catalogue_hog_graph/code", [["-W", "error", "-m", "unittest", "discover", "-s", "tests"],
                                                        ["gfc_graph.py"]], [SIBLING_KWEAVE_L07],
     "needs aamultik (KWeave, lane L07) on PYTHONPATH; second command = self-test"),
    # review branch of 2026-12-08
    ("MODULES", ".", [["-X", "utf8", "-W", "ignore", "-m", "unittest", "tests.test_modules", "tests.test_srcrecords", "tests.test_tiptracks"], ["hogweave_cli.py", "selftest"]], [],
     "portable layer hogweave_modules (contract, plug-in interface, exports, IgH); the REAL classes need the germline scan tables"),
    ("WL65", "lanes/WL65_hogweave_levels_0.2.1/code",
     [["-X", "utf8", "-W", "ignore", "-m", "unittest", "tests.test_review_fixes", "tests.test_levels", "tests.test_followup", "tests.test_p5_p6"]], [], "hogweave 0.2.x levels"),
    ("WL58", "lanes/WL58_hogweave_graph_object_layer", [["-m", "unittest", "discover", "-s", "tests"]], [], "object graph"),
    ("WL68", "lanes/WL68_multispecies_correspondence/code", [["-W", "error", "-m", "unittest", "discover", "-s", "tests/multispecies"]], [], "multispecies module"),
    ("L08root", "lanes/L08_copy_catalogue_hog_graph/code", [["-W", "error", "-m", "unittest", "tests.test_root_rule_review"]], [], "root rule by name (no real-data fixture needed)"),
]


def free_mb():
    if os.name != "nt":
        return None
    try:
        out = subprocess.run(["powershell", "-NoProfile", "-Command",
                              "(Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory"],
                             capture_output=True, text=True, timeout=60).stdout.strip()
        return int(out) // 1024
    except Exception:
        return None


def summarise(text, rc):
    ran = re.findall(r"Ran (\d+) tests? in ([\d.]+)s", text)
    tail = [l for l in text.strip().splitlines()[-6:] if l.strip()]
    status = re.findall(r"^(OK.*|FAILED \(.*\))$", text, re.M)
    n = ran[-1][0] if ran else ""
    selftest = re.findall(r"(SELF-TEST (?:PASSED|FAILED)[^;\n]*)", text)
    verdict = status[-1] if status else (selftest[-1] if selftest else ("exit 0" if rc == 0 else f"exit {rc}"))
    return n, verdict, (tail[-1] if tail else "")


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = sys.argv[1:]
    timeout = int(opts[opts.index("--timeout") + 1]) if "--timeout" in opts else 300
    min_free = int(opts[opts.index("--min-free-mb") + 1]) if "--min-free-mb" in opts else 300
    args = [a for a in args if not a.isdigit()]
    day = datetime.date.today().isoformat()
    logs = os.path.join(REPO, "test_logs"); os.makedirs(logs, exist_ok=True)
    out_tsv = os.path.join(REPO, "docs", f"TEST_RESULTS_{day}.tsv")
    rows = []
    for lane, folder, cmds, extra, note in TABLE:
        if args and lane not in args:
            continue
        cwd = os.path.join(REPO, *folder.split("/"))
        for i, cmd in enumerate(cmds, 1):
            fm = free_mb()
            if fm is not None and fm < min_free:
                rows.append([lane, " ".join(["python", "-B"] + cmd), "", "SKIPPED", f"free memory {fm} MB < {min_free} MB", "", note])
                print(f"[{lane}] skipped: free memory {fm} MB"); continue
            env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
            if extra:
                env["PYTHONPATH"] = os.pathsep.join([p for p in extra if os.path.isdir(p)] + [env.get("PYTHONPATH", "")]).strip(os.pathsep)
            t0 = time.time()
            try:
                p = subprocess.run(PY + cmd, cwd=cwd, env=env, capture_output=True, text=True, encoding="utf-8",
                                   errors="replace", timeout=timeout)
                text, rc = p.stdout + "\n" + p.stderr, p.returncode
            except subprocess.TimeoutExpired as e:
                text, rc = f"TIMEOUT after {timeout} s\n" + str(e.stdout or "") + str(e.stderr or ""), -9
            dt = round(time.time() - t0, 1)
            log = os.path.join(logs, f"TEST_{lane}_{i}_{day}.log")
            open(log, "w", encoding="utf-8").write(text)
            n, verdict, last = summarise(text, rc)
            if rc == -9:
                verdict = f"TIMEOUT {timeout} s"
            rows.append([lane, " ".join(["python", "-B"] + cmd), n, verdict, f"{dt} s; free before {fm} MB", os.path.relpath(log, REPO), note])
            print(f"[{lane}] {' '.join(cmd)}: {verdict} ({n} tests, {dt} s)")
    old = []
    if os.path.isfile(out_tsv):
        done = {r[0] for r in rows}
        old = [l.rstrip("\n").split("\t") for l in open(out_tsv, encoding="utf-8").readlines()[1:]]
        old = [r for r in old if r and r[0] not in done]
    with open(out_tsv, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("lane\tcommand (run in the package folder)\ttests_run\tresult\ttime_and_memory\tlog\tnote\n")
        for r in old + rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("wrote", os.path.relpath(out_tsv, REPO))


if __name__ == "__main__":
    main()
