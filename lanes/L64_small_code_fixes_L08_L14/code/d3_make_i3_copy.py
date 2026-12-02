"""L64: makes code\\i3_chimera_regression_check_L64copy.py = lane L60's code\\i3_chimera_regression_check.py with TWO lines changed, so that
the check can be run without rewriting L60's result table and on another folder of long-alignment tables:
  LAR  (folder of the two L08 long-alignment tables)  <- environment variable L64_LAR (default: the stored L08 folder, as in L60)
  out  (the result table)                             <- environment variable L64_OUT (required; L60 writes into its own RESULTS)
Everything else (checks C1-C8, expected values, exit code) is the L60 script, byte for byte. The diff is written beside the copy."""
import difflib, hashlib, os
SRC = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L60_catalogue_checks_WP_A\code\i3_chimera_regression_check.py"
DST = os.path.join(os.path.dirname(os.path.abspath(__file__)), "i3_chimera_regression_check_L64copy.py")
with open(SRC, encoding="utf-8", newline="") as f:
    s = f.read()
a = 'LAR = WL / r"L08_copy_catalogue_hog_graph\\RESULTS\\long_alignment_rule_GFC089_2026-12-01"'
b = 'out = WL / r"L60_catalogue_checks_WP_A\\RESULTS\\I3_chimera_regression_check_2026-12-01.tsv"'
assert s.count(a) == 1 and s.count(b) == 1, (s.count(a), s.count(b))
t = s.replace(a, 'import os; LAR = Path(os.environ.get("L64_LAR") or (WL / r"L08_copy_catalogue_hog_graph\\RESULTS\\long_alignment_rule_GFC089_2026-12-01"))   # L64 copy: folder of the tables from the environment')
t = t.replace(b, 'out = Path(os.environ["L64_OUT"])   # L64 copy: the result table goes where the caller says, never into L60 RESULTS')
with open(DST, "w", encoding="utf-8", newline="") as f:
    f.write(t)
d = list(difflib.unified_diff(s.splitlines(), t.splitlines(), "L60 i3_chimera_regression_check.py", "L64 copy", lineterm=""))
with open(DST + ".diff_vs_L60.txt", "w", encoding="utf-8", newline="\n") as f:
    f.write("\n".join(d) + "\n")
print("source md5", hashlib.md5(s.encode("utf-8")).hexdigest(), "| changed lines:", sum(1 for x in d if x.startswith("+") and not x.startswith("+++")), "| written", DST)
