"""smoke run of the HOG layer on the real orthogroup runs (read only; prints, writes nothing)"""
import ast, collections, sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, r"D:\_WL_NLR_HOGweave_EDF_2026-12-07\code")
for f in ("run_hogweave.py", "hogweave/levels.py", "hogweave/hoglayer.py", "hogweave/seqnet.py", "hogweave/universe.py", "hogweave/graphlayer.py"):
    ast.parse(open(r"D:\_WL_NLR_HOGweave_EDF_2026-12-07\code" + "\\" + f, encoding="utf-8").read()); print("syntax ok", f)
from hogweave import hoglayer as HL
for r in HL.verify_focal_nodes():
    print(r["tree"], r["focal_node"], r["member_species"], "| path", r["path_root_to_focal"], "|", r["same_member_species_as_ASTRAL17"])
t = time.time(); L = HL.Layer17(); print("L17", L.focal, L.path, len(L.og_of), "genes;", len(L.unassigned), "unassigned;", round(time.time() - t, 1), "s")
for og in ("OG0000412", "OG0000177", "OG0000062", "OG0020215", "OG0020500", "OG0006497", "OG0000002"):
    r = L.of_orthogroup(og)
    for lv in L.path:
        h, k, s = r[lv]; c = collections.Counter(h.values())
        print(og, lv, "genes", len(h), "hogs", len(c), "sizes", sorted(c.values(), reverse=True)[:8], "support-sensitive", sum(s.values()))
L7 = HL.Layer7(); print("L7", L7.focal, L7.path, {k: len(v) for k, v in L7.hog.items()})
print(L.assign("Cgari_005646"), L7.assign("Cgari_005646")); print(L.assign("Cmacr_021280"), L7.assign("Cmacr_021280"))
