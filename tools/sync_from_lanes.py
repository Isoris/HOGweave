#!/usr/bin/env python3
"""sync_from_lanes.py: copy the code of the WL12 lanes into this repository (a snapshot; the lanes stay the working copies).

Run with no arguments from anywhere:   python -B tools/sync_from_lanes.py            (copies, writes SYNC_MANIFEST.tsv)
                                       python -B tools/sync_from_lanes.py --dry-run  (prints what would change, writes nothing)

What it copies: code, tests and small fixtures of each lane in TABLE below. Never RESULTS, never a file over 5 MB, never a
file that matches a secret pattern (key, token, password, e-mail address), never the folders listed as excluded (real-data
cuts of unpublished assemblies: see docs/PRE_PUBLICATION_CHECK.md). Files under a destination that are no longer in the
source selection are removed (the destination mirrors the lane). Nothing is ever written into a lane folder.

It also rewrites the block between the SYNC markers in README.md (sync date, fix-round notes) and writes SYNC_MANIFEST.tsv
(source path, repo path, sha256, source mtime, lane, package version, note).
"""
import argparse, datetime, fnmatch, hashlib, os, re, shutil, sys

# ----------------------------------------------------------------------------------------------------------------------
# THE TABLE: lane source folder -> repo destination, include / exclude globs (paths relative to the source folder, '/')
# ----------------------------------------------------------------------------------------------------------------------
WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
STATUS_DIR = r"F:\data\_WORK_CONTROL\agent_status"
TOOL = "HOGweave"
INCLUDE_DEFAULT = ["*.py", "*.json", "*.tsv", "*.gff3", "*.gff", "*.bed", "*.nwk", "*.treefile", "*.faa", "*.fa", "*.sh",
                   "*.md", "*.txt", "*.toml", "*.yml", "*.yaml"]
EXCLUDE_DEFAULT = ["*__pycache__*", "*.pyc", "*.bak", "*.bak_*", "*.bak*", ".pytest_cache*", "RESULTS/*", "*/RESULTS/*",
                   "*.npy", "*.npz", "*.pdf", "*.png", "*.log", "*.zip", "*.gz", "*.bam", "*.cram", "*.bai", "*.crai"]
TABLE = [
    # lane id, source folder (lane code), repo destination, version (file, regex) or None, extra excludes, agent status files
    dict(lane="L08", src=WL + r"\L08_copy_catalogue_hog_graph\code", dst="lanes/L08_copy_catalogue_hog_graph/code",
         package="gfcgraph", version=("gfcgraph/version.py", r'__version__\s*=\s*"([^"]+)"'),
         exclude=["fixtures/family_trim/*", "fixtures/family_ctl/*", "fixtures/family_chitinase/*", "fixtures/real_layout/*"],
         status=["STATUS_L08_B4_fix.md", "STATUS_verify_L08.md"],
         # gfcgraph 0.7.6 / 0.7.7 (root rule by name; author's rule as the default; outgroup root as sensitivity) was made in THIS repository on branch review-2026-12-08
         keep_repo=["gfcgraph/b4.py", "gfcgraph/version.py", "validation/b4_rebuilt_trees.py", "validation/b4_planted_cells.py", "tests/test_root_rule_review.py",
                    "tests/test_b4.py", "tests/test_group_provenance.py", "tests/test_b4_residual_rootset.py", "tests/test_families.py"],
         note="the repository holds gfcgraph 0.7.7 (author's root rule as the default, outgroup root as sensitivity, 8 Dec 2026); the lane copy is 0.7.5: the files of that change are kept by the sync"),
    dict(lane="L19", src=WL + r"\L19_FC04_rank_first_clusters\code", dst="lanes/L19_FC04_rank_first_clusters/code",
         package="gfcrank", version=("gfcrank/__init__.py", r'__version__\s*=\s*"([^"]+)"'), exclude=[], status=[]),
    dict(lane="L20", src=WL + r"\L20_FC05_correspondence_controls\code", dst="lanes/L20_FC05_correspondence_controls/code",
         package="fc05_controls", version=None, exclude=[], status=[]),
    dict(lane="L21", src=WL + r"\L21_FC09_cluster_architecture\code", dst="lanes/L21_FC09_cluster_architecture/code",
         package="gfcarch", version=None, exclude=[], status=["STATUS_L39_architecture_map.md"]),
    dict(lane="L22", src=WL + r"\L22_FC10_microsynteny_hog_glyphs\code", dst="lanes/L22_FC10_microsynteny_hog_glyphs/code",
         package="fc10", version=None, exclude=[], status=["STATUS_L22_glyphs_fig3C.md"]),
    dict(lane="L35", src=WL + r"\L35_HOGweave_cluster_matrices_network\code",
         dst="lanes/L35_HOGweave_cluster_matrices_network/code",
         package="hogweave", version=("hogweave/__init__.py", r'VERSION\s*=\s*"([^"]+)"'), exclude=[],
         status=["STATUS_L35_HOGweave_matrices.md", "STATUS_verify_L35.md"],
         keep_repo=["hogweave/universe.py", "run_hogweave.py"]),          # record gate + root-scheme caution of 8 Dec 2026, made in this repository
    dict(lane="L28", src=WL + r"\L28_duplication_age_bracketed\code", dst="lanes/L28_duplication_age_bracketed/code",
         package="l28 scripts", version=None, exclude=[], status=[]),
    dict(lane="L18", src=WL + r"\L18_hog_network_figures\code", dst="lanes/L18_hog_network_figures/code",
         package="l18 scripts", version=None, exclude=[], status=[]),
    # ---- added 2026-12-02 (second sync): lanes of 1-2 Dec that belong to the gene-family / gene-cluster workflow
    dict(lane="L14", src=WL + r"\L14_tree_rebuild_TRIM_CTL\code", dst="lanes/L14_tree_rebuild_TRIM_CTL/code",
         package="l14 tree rebuild scripts", version=None, exclude=[], status=[]),
    dict(lane="L58", src=WL + r"\L58_NLR_third_family_pipeline_code\code", dst="lanes/L58_NLR_third_family_pipeline_code/code",
         package="l58 family-as-parameter notes and scripts", version=None, exclude=[], status=[]),
    dict(lane="L64", src=WL + r"\L64_small_code_fixes_L08_L14\code", dst="lanes/L64_small_code_fixes_L08_L14/code",
         package="l64 fix scripts and final checks (gfcgraph 0.7.5)", version=None, exclude=[], status=[]),
    dict(lane="L86", src=WL + r"\L86_sign_test_dependence_check\code", dst="lanes/L86_sign_test_dependence_check/code",
         package="l86 locus-level sign tests", version=None, exclude=[], status=[]),
    dict(lane="L88", src=WL + r"\L88_family_trees_for_SI\code", dst="lanes/L88_family_trees_for_SI/code",
         package="l88 Supplementary tree figures", version=None, exclude=[], status=[]),
    dict(lane="L90", src=WL + r"\L90_locus_maps_and_hogweave_more_families\code",
         dst="lanes/L90_locus_maps_and_hogweave_more_families/code",
         package="l90 locus maps (fc10 0.3.1) and check runs on new families", version=None, exclude=[], status=[],
         note="snapshot taken while a re-render round of the orthogroup-layer maps was running: resync before use (2026-12-02)"),
    dict(lane="L78", src=WL + r"\L78_cafe5_miniprot_declared_reasons\code", dst="lanes/L78_cafe5_miniprot_declared_reasons/code",
         package="l78 CAFE5 and miniprot scripts", version=None, exclude=[], status=[],
         note="snapshot taken while the miniprot part was running: resync before use (2026-12-02)"),
    dict(lane="L91", src=WL + r"\L91_cafe_figures\code", dst="lanes/L91_cafe_figures/code",
         package="l91 CAFE figures", version=None, exclude=[], status=[]),
    # ---- added 2026-12-03 (third sync): output layer (export, annotation release) and unit-cluster organisation
    dict(lane="L93", src=WL + r"\L93_hogweave_output_layout\code", dst="lanes/L93_hogweave_output_layout/code",
         package="hogweave_export 0.1.1", version=None,
         exclude=["code_before_fix*", "code_before_fix*/*", "*_before_bracefix", "RESULTS/*", "VERIFIER/*"], status=[],
         note="fix round of 3 Dec 2026 finished (106 checks pass); independent verification running: resync after it"),
    dict(lane="L93t", src=WL + r"\L93_hogweave_output_layout\tests", dst="lanes/L93_hogweave_output_layout/tests",
         package="hogweave_export tests", version=None, exclude=[], status=[]),
    dict(lane="L104", src=WL + r"\L104_organisation_unit_clusters\code", dst="lanes/L104_organisation_unit_clusters/code",
         package="l104 organisation of the family-unit clusters (gfcarch run)", version=None,
         exclude=["code_before_fix*", "code_before_fix*/*"], status=[]),
    # ---- added 2026-12-08 (review branch review-2026-12-08, lane WL88): three lanes outside the WL12 folder
    dict(lane="WL65", src=r"E:\_WL_NLR_HOGweave_EDF_2026-12-07\code_0.2.1", dst="lanes/WL65_hogweave_levels_0.2.1/code",
         package="hogweave (levels)", version=("hogweave/__init__.py", r'VERSION\s*=\s*"hogweave ([0-9.]+)'), exclude=[], status=[], include_extra=["*.ps1"],
         # 0.2.2 = the two review fixes, made in this repository; lane_run_scripts_E comes from the row WL65s
         keep_repo=["hogweave/hoglayer.py", "hogweave/__init__.py", "hogweave/universe.py", "run_hogweave.py", "tests/test_review_fixes.py", "lane_run_scripts_E/*"],
         note="lane copy = 0.2.1; the repository holds 0.2.2 (two review fixes of 8 Dec 2026, kept by the sync)"),
    dict(lane="WL65s", src=r"E:\_WL_NLR_HOGweave_EDF_2026-12-07\code", dst="lanes/WL65_hogweave_levels_0.2.1/code/lane_run_scripts_E",
         package="hogweave (levels): run helpers of the B4 rebuild with the S02 tree", version=None, exclude=[], status=[], include_extra=["*.ps1"]),
    dict(lane="WL58", src=r"D:\_WL_HOGweave_KWeave_integrated_upgrade_2026-12-06\src", dst="lanes/WL58_hogweave_graph_object_layer/code",
         package="hogweave_graph 0.2.0 (object graph; version label of resolution WL88-Q1-versions, 8 Dec 2026)", version=None,
         exclude=["kweave*/*"], status=[], keep_repo=["hogweave_graph/__init__.py"],
         note="only hogweave_graph is copied; the kweave packages of that lane belong to KWeave; tests/test_object_graph.py is written in this repository"),
    dict(lane="WL68", src=r"D:\_WL_multispecies_haplotype_correspondence_2026-12-07\hogweave_multispecies", dst="lanes/WL68_multispecies_correspondence/code",
         package="multispecies", version=("multispecies/__init__.py", r'VERSION\s*=\s*"([^"]+)"'), exclude=["*.md", "docs/*"], status=[],
         note="copied on 8 Dec 2026 while the real build of that lane was running: resync when the lane closes; its documents are in docs/multispecies"),
]
MAX_BYTES = 5 * 1024 * 1024
SECRET_PATTERNS = [r"api[_-]?key\s*[=:]", r"passw(or)?d\s*[=:]", r"\bsecret\s*[=:]", r"\btoken\s*[=:]\s*['\"][A-Za-z0-9]",
                   r"ghp_[A-Za-z0-9]{20,}", r"\bsk-[A-Za-z0-9]{20,}", r"AKIA[0-9A-Z]{16}", r"[Bb]earer\s+[A-Za-z0-9._-]{20,}",
                   r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+\.[A-Za-z0-9.-]*[a-z]{2,}"]
EMAIL_OK = ["noreply@anthropic.com"]
# ----------------------------------------------------------------------------------------------------------------------

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MARK_A, MARK_B = "<!-- SYNC:BEGIN (written by tools/sync_from_lanes.py) -->", "<!-- SYNC:END -->"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def matches(rel, globs):
    return any(fnmatch.fnmatch(rel, g) or fnmatch.fnmatch(os.path.basename(rel), g) for g in globs)


def secret_hit(path):
    try:
        with open(path, "r", encoding="utf-8", errors="ignore") as fh:
            text = fh.read()
    except OSError:
        return None
    for pat in SECRET_PATTERNS:
        for m in re.finditer(pat, text):
            if m.group(0) in EMAIL_OK or m.group(0).endswith("@anthropic.com"):
                continue
            return pat
    return None


def lane_version(row):
    if not row["version"]:
        return "no version string"
    f, rx = row["version"]
    p = os.path.join(row["src"], *f.split("/"))
    try:
        m = re.search(rx, open(p, encoding="utf-8").read())
        return m.group(1) if m else "no version string"
    except OSError:
        return "version file missing"


def fix_round_note(row, newest_src_mtime):
    """A fix round counts as possibly running if a status file says 'state: running' or if the lane code changed after
    the newest status file was written."""
    notes, newest_status = [], 0.0
    for name in row["status"]:
        p = os.path.join(STATUS_DIR, name)
        if not os.path.isfile(p):
            continue
        newest_status = max(newest_status, os.path.getmtime(p))
        txt = open(p, encoding="utf-8", errors="ignore").read()
        m = re.search(r"^state:\s*(\S+)", txt, re.M)
        if m and m.group(1).lower() in ("running", "started", "in_progress"):
            notes.append(f"{name}: state {m.group(1)}")
    if row["status"] and newest_status and newest_src_mtime > newest_status + 60:
        notes.append("code changed after the last status file")
    out = []
    if row.get("note"):
        out.append(row["note"])
    if notes:
        out.append("snapshot taken while a fix round (or its verification) was running: resync before use ("
                   + "; ".join(notes) + ")")
    return " | ".join(out)


def kept_in_repo(row, rel):
    """files of a lane folder that were edited or written in this repository: the sync neither overwrites nor removes them"""
    return matches(rel, row.get("keep_repo", []))


def select(row):
    keep, skipped = [], []
    src = row["src"]
    for root, dirs, files in os.walk(src):
        dirs[:] = [d for d in dirs if d not in ("__pycache__", ".pytest_cache", "RESULTS", ".git")]
        for fn in files:
            p = os.path.join(root, fn)
            rel = os.path.relpath(p, src).replace("\\", "/")
            if not matches(rel, INCLUDE_DEFAULT + row.get("include_extra", [])):
                skipped.append((rel, "not a code / fixture type")); continue
            if matches(rel, EXCLUDE_DEFAULT + row["exclude"]):
                skipped.append((rel, "excluded by table")); continue
            if os.path.getsize(p) > MAX_BYTES:
                skipped.append((rel, "over 5 MB")); continue
            hit = secret_hit(p)
            if hit:
                skipped.append((rel, "secret pattern " + hit)); continue
            keep.append((rel, p))
    return sorted(keep), sorted(skipped)


def update_readme(date, notes, dry):
    p = os.path.join(REPO, "README.md")
    if not os.path.isfile(p):
        return
    txt = open(p, encoding="utf-8").read()
    if MARK_A not in txt or MARK_B not in txt:
        return
    lines = [MARK_A, f"> **Snapshot.** This repository is a snapshot of the WL12 lane code taken on {date} by "
             "`tools/sync_from_lanes.py`. The lanes under `F:\\data\\_WL_GFC_SD_closure_2026-11-29\\` stay the working copies "
             "until the author decides otherwise. File-by-file provenance: `SYNC_MANIFEST.tsv`."]
    for lane, note in notes:
        lines.append(f"> **{lane}: {note}.**")
    lines.append(MARK_B)
    new = txt[:txt.index(MARK_A)] + "\n".join(lines) + txt[txt.index(MARK_B) + len(MARK_B):]
    if new != txt and not dry:
        open(p, "w", encoding="utf-8", newline="\n").write(new)


# evidence table: lane id, lane folder, include globs (relative to the lane folder), exclude globs
EVIDENCE = [
    ("L08", "L08_copy_catalogue_hog_graph",
     ["RESULTS/RECEIPT_*", "VERIFY_*/VERIFY_REPORT_*", "RESULTS/planted_cells_B4_*/*", "RESULTS/validation_TRIM_CTL_*/*"], []),
    ("L19", "L19_FC04_rank_first_clusters",
     ["RECEIPT_*", "RESULTS/REPORT_*", "RESULTS/FC04_control_*"], []),
    ("L20", "L20_FC05_correspondence_controls",
     ["RECEIPT_*", "RESULTS/REPORT_*", "RESULTS/test_output_*", "RESULTS/regression_*", "RESULTS/FC05_controls_*"], []),
    ("L21", "L21_FC09_cluster_architecture",
     ["RECEIPT_*", "RESULTS/receipt_item_table.md", "RESULTS/REPORT_*", "RESULTS/controls/*control*"], []),
    ("L22", "L22_FC10_microsynteny_hog_glyphs",
     ["RECEIPT_*", "RESULTS/TEST_OUTPUT_*", "VERIFY_*/VERIFY_REPORT_*", "VERIFY_*/TEST_OUTPUT_*"], []),
    ("L35", "L35_HOGweave_cluster_matrices_network",
     ["RESULTS/RECEIPT_*", "RESULTS/test_output*", "RESULTS/REGRESSION_*", "RESULTS/CONTROLS_*", "RESULTS/CHECK_*/NEG_*",
      "VERIFY_*/VERIFY_*"], []),
    ("L28", "L28_duplication_age_bracketed",
     ["RESULTS/REPORT_*", "RESULTS/*control*", "RESULTS/*planted*"], []),
    ("L18", "L18_hog_network_figures", ["RESULTS/REPORT_*"], []),
]


# ----------------------------------------------------------------------------------------------------------------------
# DEVELOPMENT EVIDENCE (author rule of 1 Dec 2026: each step's supporting code, known-answer tests and figures belong in the
# tool's repo). Small text evidence only (receipts, verifier reports, test outputs, planted / NEG- / POS- control and
# regression tables), each under 1 MB, copied to docs/dev_evidence/<lane folder>/; figures are listed in INDEX.md by path.
# Results data (per-family tables, decompositions, cohort tables) are not copied.
# ----------------------------------------------------------------------------------------------------------------------
EV_MAX = 1024 * 1024
EV_TYPES = ["*.md", "*.txt", "*.tsv", "*.json"]
EV_FIG = ["*.pdf", "*.png", "*.svg"]


def sync_evidence(dry, rows, counts):
    base = os.path.join(REPO, "docs", "dev_evidence")
    index = ["# Development evidence", "",
             "Small text evidence of each development step, copied from the WL12 lanes by `tools/sync_from_lanes.py` (receipts,",
             "verifier reports, test outputs, planted / NEG- / POS- control and regression tables; each file under 1 MB). Results",
             "data are not copied. Figures are listed by their lane path only. The receipts give the state of each step; nothing",
             "here upgrades it. Labels CHECK / TEST in file names mean check runs, not runs of record.", ""]
    for lane, folder, inc, exc in EVIDENCE:
        root = os.path.join(WL, folder)
        dst = os.path.join(base, folder)
        wanted, copied, figs = set(), [], []
        for r, ds, fs in os.walk(root):
            ds[:] = [x for x in ds if x not in ("code", "SOURCES", "__pycache__", ".git")]
            for fn in fs:
                p = os.path.join(r, fn); rel = os.path.relpath(p, root).replace("\\", "/")
                if matches(rel, EV_FIG) and matches(rel, ["*RESULTS/*", "*VERIFY*"]):
                    figs.append((rel, os.path.getsize(p))); continue
                if not matches(rel, EV_TYPES) or not any(fnmatch.fnmatch(rel, g) for g in inc):
                    continue
                if any(fnmatch.fnmatch(rel, g) for g in exc) or os.path.getsize(p) > EV_MAX or secret_hit(p):
                    continue
                d = os.path.join(dst, *rel.split("/"))
                wanted.add(os.path.normcase(d))
                h = sha256(p)
                state = "NEW" if not os.path.isfile(d) else ("SAME" if sha256(d) == h else "CHANGED")
                counts[state] += 1
                if state != "SAME":
                    print(f"   {state:8s} docs/dev_evidence/{folder}/{rel}")
                    if not dry:
                        os.makedirs(os.path.dirname(d), exist_ok=True); shutil.copy2(p, d)
                mt = datetime.datetime.fromtimestamp(os.path.getmtime(p)).strftime("%Y-%m-%d %H:%M:%S")
                rows.append([p, f"docs/dev_evidence/{folder}/{rel}", h, mt, lane, "dev evidence", ""])
                copied.append((rel, os.path.getsize(p)))
        if os.path.isdir(dst):
            for r, _, fs in os.walk(dst):
                for fn in fs:
                    d = os.path.join(r, fn)
                    if os.path.normcase(d) not in wanted:
                        counts["REMOVED"] += 1; print(f"   REMOVED  {os.path.relpath(d, REPO)}")
                        if not dry:
                            os.remove(d)
        print(f"[{lane}] dev evidence: {len(copied)} files, {len(figs)} figures listed")
        index += [f"## {lane}: `{folder}`", "", "| copied file | KB |", "|---|---|"]
        index += [f"| [`{rel}`]({folder}/{rel}) | {max(1, round(s / 1024))} |" for rel, s in sorted(copied)]
        if figs:
            index += ["", "Figures (not copied; lane path under `" + WL + "\\" + folder + "\\`):", ""]
            index += [f"- `{rel}` ({round(s / 1024)} KB)" for rel, s in sorted(figs)]
        index.append("")
    if not dry:
        os.makedirs(base, exist_ok=True)
        open(os.path.join(base, "INDEX.md"), "w", encoding="utf-8", newline="\n").write("\n".join(index))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dry-run", action="store_true", help="print what would change; write nothing")
    ap.add_argument("--lane", action="append", help="only these lane ids (default: every lane of the table)")
    a = ap.parse_args()
    now = datetime.datetime.now()
    date = now.strftime("%Y-%m-%d %H:%M")
    rows, counts, notes = [], {"NEW": 0, "CHANGED": 0, "SAME": 0, "REMOVED": 0, "SKIPPED": 0}, []
    print(f"{TOOL}: sync from lanes -> {REPO}{'  (DRY RUN)' if a.dry_run else ''}")
    for row in TABLE:
        if a.lane and row["lane"] not in a.lane:
            continue
        if not os.path.isdir(row["src"]):
            print(f"[{row['lane']}] SOURCE MISSING {row['src']}"); continue
        keep, skipped = select(row)
        ver = lane_version(row)
        newest = max((os.path.getmtime(p) for _, p in keep), default=0.0)
        note = fix_round_note(row, newest)
        if note:
            notes.append((row["lane"], note))
        dst_root = os.path.join(REPO, *row["dst"].split("/"))
        wanted = set()
        print(f"[{row['lane']}] {row['package']} {ver}: {len(keep)} files selected, {len(skipped)} skipped"
              + (f"\n      NOTE {note}" if note else ""))
        for rel, p in keep:
            d = os.path.join(dst_root, *rel.split("/"))
            wanted.add(os.path.normcase(d))
            if kept_in_repo(row, rel) and os.path.isfile(d):
                counts["SAME"] += 1
                if sha256(d) != sha256(p):
                    print(f"   KEPT     {row['dst']}/{rel}  (edited in the repository; the lane file is not copied over it)")
                mt = datetime.datetime.fromtimestamp(os.path.getmtime(d)).strftime("%Y-%m-%d %H:%M:%S")
                rows.append([p, f"{row['dst']}/{rel}", sha256(d), mt, row["lane"], f"{row['package']} {ver}",
                             "edited in the repository: sha256 and time are those of the repository file, not of the lane file"])
                continue
            h = sha256(p)
            state = "NEW" if not os.path.isfile(d) else ("SAME" if sha256(d) == h else "CHANGED")
            counts[state] += 1
            if state != "SAME":
                print(f"   {state:8s} {row['dst']}/{rel}")
                if not a.dry_run:
                    os.makedirs(os.path.dirname(d), exist_ok=True)
                    shutil.copy2(p, d)
            mt = datetime.datetime.fromtimestamp(os.path.getmtime(p)).strftime("%Y-%m-%d %H:%M:%S")
            rows.append([p, f"{row['dst']}/{rel}", h, mt, row["lane"], f"{row['package']} {ver}", note])
        groups = {}
        for rel, why in skipped:
            if matches(rel, ["*__pycache__*", "*.pyc"]):
                continue
            counts["SKIPPED"] += 1
            groups.setdefault((os.path.dirname(rel) or ".", why), []).append(rel)
        for (folder, why), rels in sorted(groups.items()):
            if len(rels) > 3:
                print(f"   skip     {folder}/  {len(rels)} files  ({why})")
            else:
                for rel in rels:
                    print(f"   skip     {rel}  ({why})")
        if os.path.isdir(dst_root):
            for root, _, files in os.walk(dst_root):
                for fn in files:
                    d = os.path.join(root, fn)
                    reld = os.path.relpath(d, dst_root).replace("\\", "/")
                    if os.path.normcase(d) not in wanted and kept_in_repo(row, reld):
                        mt = datetime.datetime.fromtimestamp(os.path.getmtime(d)).strftime("%Y-%m-%d %H:%M:%S")
                        if not reld.startswith("lane_run_scripts_E/"):          # that folder has its own row
                            rows.append(["(written in the repository)", f"{row['dst']}/{reld}", sha256(d), mt, row["lane"], f"{row['package']} {ver}", "written in the repository: no lane source"])
                        continue
                    if os.path.normcase(d) not in wanted:
                        counts["REMOVED"] += 1
                        print(f"   REMOVED  {os.path.relpath(d, REPO)}")
                        if not a.dry_run:
                            os.remove(d)
    if not a.lane:
        sync_evidence(a.dry_run, rows, counts)
    print("summary: " + ", ".join(f"{k} {v}" for k, v in counts.items()))
    if a.dry_run:
        print("dry run: nothing written"); return 0
    if not a.lane:
        with open(os.path.join(REPO, "SYNC_MANIFEST.tsv"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write("source_path\trepo_path\tsha256\tsource_mtime\tlane\tpackage_version\tnote\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
        update_readme(date, notes, a.dry_run)
        print(f"wrote SYNC_MANIFEST.tsv ({len(rows)} rows); README sync block dated {date}")
    else:                                                    # partial sync: the manifest rows of the named lanes are replaced, the others stay
        mp = os.path.join(REPO, "SYNC_MANIFEST.tsv")
        with open(mp, encoding="utf-8") as fh:
            old = [l.rstrip("\n").split("\t") for l in fh][1:]
        keep_rows = [r for r in old if len(r) > 4 and r[4] not in a.lane]
        with open(mp, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("source_path\trepo_path\tsha256\tsource_mtime\tlane\tpackage_version\tnote\n")
            for r in keep_rows + rows:
                fh.write("\t".join(r) + "\n")
        print(f"partial sync (--lane): SYNC_MANIFEST.tsv rows of {a.lane} replaced ({len(rows)} rows; {len(keep_rows)} rows of other lanes kept); README sync block not rewritten")
    return 0


if __name__ == "__main__":
    sys.exit(main())
