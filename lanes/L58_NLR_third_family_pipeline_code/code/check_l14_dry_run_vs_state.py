"""L58 check: the jobs listed by `l14_20_stage2.py plan --dry-run` (default families, job rules now read from the family
definitions) against the jobs of the stored state file of the TRIM / CTL runs. Reads only; prints the comparison.
Also parses every script this lane edited but did not execute."""
import ast, json, os, subprocess, sys
WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"; L14 = os.path.join(WL, "L14_tree_rebuild_TRIM_CTL")
r = subprocess.run([sys.executable, "-X", "utf8", "-B", os.path.join(L14, "code", "l14_20_stage2.py"), "plan", "--dry-run"], capture_output=True, text=True, encoding="utf-8")
dry = [l.split("\t") for l in r.stdout.splitlines() if l and not l.startswith(("#", "job\t"))]
st = json.load(open(os.path.join(L14, "RESULTS", "STAGE2_STATE_2026-11-29.json"), encoding="utf-8"))["jobs"]
a = {x[0] for x in dry}; b = set(st); sk = {x[0] for x in dry if x[-1].startswith("skip")}; sk2 = {k for k, v in st.items() if v.get("skip")}
print("dry-run exit", r.returncode, "| jobs listed", len(a), "| jobs in the state file", len(b), "| same set", a == b, "| only in the dry run", sorted(a - b), "| only in the state file", sorted(b - a))
print("skipped jobs equal", sk == sk2, len(sk), "| guide / scope / tier equal for every job:", all(st[x[0]].get("scope") == x[3] and st[x[0]].get("tier") == x[4] for x in dry if x[0] in st))
print(r.stdout.splitlines()[-2][:260])
for p in (r"L08_copy_catalogue_hog_graph\code\validation\cut_domains.py", r"L08_copy_catalogue_hog_graph\code\validation\cut_pangenes.py", r"L08_copy_catalogue_hog_graph\code\validation\cut_7sp_trees.py",
          r"L08_copy_catalogue_hog_graph\code\validation\cut_family_fixtures.py", r"L08_copy_catalogue_hog_graph\code\validation\b5_og_network_subsets.py", r"L08_copy_catalogue_hog_graph\code\validation\b4_rebuilt_trees.py",
          r"L13_orthogroup_HOG_inputs_inventory\code\l13_extend.py", r"L14_tree_rebuild_TRIM_CTL\code\l14_20_stage2.py", r"L28_duplication_age_bracketed\code\l28_run.py",
          r"L28_duplication_age_bracketed\code\l28_summary.py", r"L28_duplication_age_bracketed\code\l28_figure.py", r"L28_duplication_age_bracketed\code\l28_b4_residual_check.py",
          r"L22_FC10_microsynteny_hog_glyphs\code\fc10_microsynteny.py"):
    ast.parse(open(os.path.join(WL, p), encoding="utf-8").read())
print("13 edited scripts parse")
