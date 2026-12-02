"""L14 stage-2 figures (2026-11-30): one figure per built subset tree (house rules as l14_11_fig_tree.draw_tree): ML tree as written by IQ-TREE,
support classes (high confidence = SH-aLRT >= 80 and UFBoot >= 95), branches absent from the tree's own UFBoot consensus in orange,
Gar / Mac / C. fuscus / projected-clariid / outgroup label colours. For the 17-taxon T1 trees with B4 results (run of record): a coloured square and a
bracket text per Gar / Mac copy with its group at the Gar-Mac ancestor (named by letters in leaf order inside each subset: no internal ids) and the
group's stability in words, or 'not assigned: unresolved by root' / 'not assessable at the Gar-Mac ancestor'. Integration (author rule 2026-11-30):
one short grey note after each Gar / Mac label with what other analyses establish about the copy: annotated or recovered (copy class) and where
it sits (largest cluster / other cluster / dispersed, chromosome), from the L08 end-to-end table. Then one PDF gallery of all figures (selectable text).
usage: python l14_21_fig_subsets.py [--b4-dir <L08 RESULTS\\rebuilt_trees_TRIM_CTL_2026-11-29\\<label>>] [--only JOB]"""
import os, sys, csv, json, string, glob
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import l14_11_fig_tree as F
RES = os.path.join(HERE, "..", "RESULTS"); FIG = os.path.join(RES, "figures")
SUB = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\tree_inputs_TRIM_CTL_2026-11-29\subsets"
PAL = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#1f78b4", "#b2df8a", "#fb9a99", "#cab2d6", "#6a3d9a", "#b15928", "#8dd3c7", "#bebada", "#80b1d3"]
STAB = {"stable": "stable across roots, topologies and taxon panels", "conditional": "conditional (changes in some configurations)", "unstable": "unstable (changes across configurations)"}
COPY = {"annotated protein-coding": "annotated gene", "unannotated candidate": "recovered copy, not annotated", "de novo model only": "de novo gene model only", "pseudogene record": "pseudogene record"}


def rtsv(p):
    return list(csv.DictReader((l for l in open(p, encoding="utf-8") if not l.startswith("#")), delimiter="\t")) if os.path.exists(p) else []


b4 = sys.argv[sys.argv.index("--b4-dir") + 1] if "--b4-dir" in sys.argv else None
only = sys.argv[sys.argv.index("--only") + 1] if "--only" in sys.argv else None
T = rtsv(os.path.join(RES, "STAGE2_TREES_2026-11-29.tsv"))
LM = {}; CP = {}; EE = {}
for fam in ("TRIM", "CTL"):
    for r in rtsv(os.path.join(SUB, f"{fam}_subset_leaf_map.tsv")):
        LM[(r["subset_id"], r["leaf_id"])] = r
    if b4:
        for r in rtsv(os.path.join(b4, f"B4_copies_{fam}.tsv")):
            CP[(r["subset_id"], r["copy_id"])] = r
        for r in rtsv(os.path.join(b4, f"B4_end_to_end_{fam}.tsv")):
            EE[r["copy_id"]] = r
RESID = {(r["subset_id"], r["copy_id"]) for r in rtsv(os.path.join(RES, "B4_CHECK_residual_copies_2026-11-30.tsv")) if r.get("level") == "N12"}
written = []
from matplotlib.backends.backend_pdf import PdfPages
GAL = PdfPages(os.path.join(FIG, 'GALLERY_L14_subset_trees_2026-11-30.pdf'))
import re as _re
T = sorted(T, key=lambda t: (t['subset'].split('_')[0] != 'TRIM', int(_re.sub(r'\D', '', t['subset'].split('_')[1]) or 0), t['taxa'] != '17', t['tier']))
for t in T:
    if t.get("state") != "finished" or (only and t["job"] != only):
        continue
    sid = t["subset"]; P = t["path_prefix"]
    def parse_leaf(name, sid=sid):
        r = LM.get((sid, name), {}); return r.get("species", "unknown"), name
    def lab(tag, sp, pid, sid=sid):
        r = LM.get((sid, pid), {})
        if tag in ("Gar", "Mac"):
            c = r.get("copy_id", "").split(":", 1)[-1]; return f"{tag} {c or r.get('seq_id', pid)}"
        return f"{tag} {r.get('seq_id', pid)}"
    extra = {}; letters = {}; colours = {}
    with_groups = bool(b4) and t["tier"] == "T1" and t["taxa"] == "17"
    from l14_lib import parse_newick, leaves as _lv
    order = _lv(parse_newick(open(P + ".treefile").read()))
    for leaf in order:
        r = LM.get((sid, leaf), {}); cid = r.get("copy_id", "")
        if not cid:
            continue
        e = EE.get(cid, {}); loc = e.get("locus_class", "") or r.get("position_check", ""); loc = {"dispersed (below_minimum)": "dispersed, in a group below the cluster minimum", "dispersed (single)": "dispersed, single copy"}.get(loc, loc)
        chrom = (e.get("chrom", "") or "").replace("C_gar_", "").replace("C_mac_", "")
        grey = "; ".join(x for x in (COPY.get(e.get("copy_class", ""), e.get("copy_class", "")), (loc + (" " + chrom if chrom else "")).strip()) if x)
        col, txt = "", ""
        if with_groups:
            c = CP.get((sid, cid))
            if c and c.get("state") == "assigned" and c.get("group") and c.get("group") != "NOT_ASSESSABLE":
                g = c["group"]
                if g not in letters:
                    i = len(letters); letters[g] = (string.ascii_uppercase[i % 26] + ("" if i < 26 else str(i // 26))); colours[g] = PAL[i % len(PAL)]
                stab = "residual, may hold more than one ancestral gene" if (sid, cid) in RESID else (c.get('group_stability') or 'stability not stated')
                col = colours[g]; txt = f"  [group {letters[g]}: {stab}]"
            elif c:
                txt = "  [" + ("unresolved by root" if "unresolved" in c.get("state", "") else "not assigned: " + c.get("state", "").replace("_", " ")) + "]"
        extra[leaf] = (col, txt, grey)
    key = None
    if with_groups:
        key = ("Coloured square and bracket after a Gar / Mac label: its group at the Gar-Mac ancestor (letters name groups within this tree only) and the "
               "group's stability; copies without a group (unresolved by root, not assessable) are shown as such, never forced into a group; 'residual' marks a group that may hold more than one ancestral gene. "
               "Groups come from a check run of the assignment step (its residual flag and root set are being revised). Grey note: copy class and where the copy sits.")
    else:
        key = "Grey note after a Gar / Mac label: copy class and where the copy sits (largest cluster, other cluster or dispersed; chromosome)."
    title = f"{sid}: {t['tier']} tree, {t['taxa']} taxa, {t['n_leaves']} leaves, model {t['model']}"
    note = f"Built with {'IQ-TREE 3.1.3 on usegalaxy.org' if '3.1.3' in t['program'] else 'IQ-TREE 2.4.0 on the local Windows machine'}. Drawn as written by IQ-TREE (unrooted)."
    out = os.path.join(FIG, f"{t['job']}_2026-11-29")
    F.draw_tree(P + ".treefile", P + ".contree" if os.path.exists(P + ".contree") else None, title, out, lab, "UFBoot consensus tree", t["job"], note,
                parse_leaf=parse_leaf, extra=extra, extra_key=key, gallery=GAL)
    if letters:
        with open(out + "_groups_key.tsv", "w", encoding="utf-8", newline="\n") as f:
            f.write("letter_on_figure\tgroup_id_in_B4_tables\tcolour\n")
            for g, l in letters.items():
                f.write(f"{l}\t{g}\t{colours[g]}\n")
    written.append(out); print("figure", out, flush=True)
json.dump(written, open(os.path.join(FIG, "_subset_figures_written_2026-11-29.json"), "w"), indent=1)
GAL.close(); print('gallery', os.path.join(FIG, 'GALLERY_L14_subset_trees_2026-11-30.pdf'))
