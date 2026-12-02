"""Lane L90, fix round 2, second small patch: the long titles of the three re-titled check-run pages ran under the stamp at the top
right (the renderer's audit refused MYG_P01). They get the title in three parts (so that it wraps after the first) and the short
stamp 'CHECK RUN, not of record' (the red footer keeps 'DRAFT, not placed')."""
import os
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "l90_locus_maps_record.py"); t = open(p, encoding="utf-8").read()
a = "            return M.render_pair(tabs, title_family=tf, strict=strict, **kw)"
assert t.count(a) == 1
t = t.replace(a, "            if over:\n"
                 "                k3 = dict(kw); k3[\"stamp\"] = \"CHECK RUN, not of record\"\n"
                 "                return M.render_pair(tabs, title_parts=[over[0] + \",\", f\"locus map {pid.split('_')[1]}: {cnt['n_Gar']} and {cnt['n_Mac']} copies\", f\"on {M.CG} LG{pg['Gar_chrom'][-2:]} and {M.CM} LG{pg['Mac_chrom'][-2:]}\"], strict=strict, **k3)\n" + a)
open(p, "w", encoding="utf-8").write(t); print("patched")
