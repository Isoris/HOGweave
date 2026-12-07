"""WL65 2026-12-08: run the L08 B4 command UNCHANGED except its scratch folder, which is hard-coded on D: (0 bytes free on 8 Dec).
The L08 source file is read, the one SCR assignment is replaced in memory (asserted to match once), and the result is executed as
__main__ with __file__ = the original path, so imports, LANE / CODE paths and arguments are those of the original command.
    python -B -X utf8 run_b4_scratch_E.py <the original b4_rebuilt_trees.py arguments>"""
import hashlib, sys
SRC = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code\validation\b4_rebuilt_trees.py"
SCR_E = r"E:\_WL_NLR_HOGweave_EDF_2026-12-07\work\b4_scratch"
raw = open(SRC, "rb").read()
src = raw.decode("utf-8")
old = 'SCR = r"D:\\_WL_GFC_SD_closure_2026-11-29_data\\L08_b4_scratch"'
assert src.count(old) == 1, "SCR line not found once"
print("b4 source md5", hashlib.md5(raw).hexdigest(), "; scratch ->", SCR_E, flush=True)
src = src.replace(old, f'SCR = r"{SCR_E}"')
sys.argv = [SRC] + sys.argv[1:]
exec(compile(src, SRC, "exec"), {"__name__": "__main__", "__file__": SRC})
