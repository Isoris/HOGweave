"""Lane L90 fix round: mark the CTL / TRIM pages that still are the page of the first round (no fix-round line in their record) so that
`maps --family X` (without --force) renders exactly those again. A record file that another process holds open is retried."""
import glob, os, json, time, sys
fam = sys.argv[1]; n = 0
for f in glob.glob(rf"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\locus_maps_record\{fam}\*.done.json"):
    r = json.load(open(f, encoding="utf-8")); fl = r.get("flags", "")
    old = ("drawn as links" not in fl and "not placed with support" not in fl) or ("not placed with support" in fl and os.path.getmtime(f) < time.time() - 3600)
    if old:
        for k in range(5):
            try:
                os.replace(f, f + ".first_round"); n += 1; break
            except PermissionError:
                time.sleep(2)
print(fam, "pages marked to render again:", n)
