"""Compare every table of the export of record with the copy before the fix round of 3 Dec 2026: columns added / removed / with changed cells, rows added / removed.
  python -B -X utf8 compare_exports.py   -> RESULTS/COMPARISON_export_before_after_fix_2026-12-03.tsv and RESULTS/TIER_CHANGES_2026-12-03.tsv"""
import os, sys, glob, gzip
from collections import Counter, defaultdict
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
from hogweave_export import util as U
D = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L93_2026-12-02"
OLD = os.path.join(D, "previous_before_fix_2026-12-03"); NEW = os.path.join(D, "HOGweave_out", "RECORD_L14_T1_17taxa_gfc071_2026-12-01"); RES = os.path.join(os.path.dirname(HERE), "RESULTS")
KEYS = {"cluster_edges": None, "cluster_members": ("cluster_id", "copy_id"), "organisation_gene_path": ("cluster_id", "order"), "organisation_modules": ("cluster_id", "module_id"), "organisation_homologous_comparison": ("pair_id", "cluster_a", "cluster_b"),
        "organisation_cluster_crosswalk": ("cluster_id", "organisation_cluster_id"), "members": ("cluster_id", "copy_id"), "organisation": ("cluster_id", "order"), "DATA_DICTIONARY": ("file", "column"), "relationships": None, "outputs_not_produced": ("output",),
        "MANIFEST": ("file",), "orthogroup_membership": ("orthogroup", "orthofinder_id", "species"), "figures_index": ("path",), "tree_group_membership": ("copy_id",)}
WHY = {"counterpart_state": "change 4", "counterpart_class": "change 4", "state": "change 4 (component of one haplotype)", "component_state": "change 4", "confidence_flags": "changes 4, 5", "organisation": "changes 1, 3", "modules": "change 3", "signed_class_path": "change 1 (nc)",
       "label_path": "change 1 (nc)", "signed_token": "change 1 (nc; words for a unit that is not a member)", "sequence_class": "change 1 (joined by copy id; nc)", "evidence_tier": "change 5", "release_protein_id": "change 5", "partial": "change 10 (yes / no)",
       "called": "change 10 (yes / no)", "in_shape_model": "changes 1, 10", "correspondence_support": "change 10 (yes / no)", "support": "change 10 (yes / no)", "n_sequence_classes": "change 1 (classes of members with a protein)", "n_intervening_genes": "change 1 (TRIM-G06)",
       "copy_category": "change 1 (lane L104)", "flags": "change 1 (lane L104)", "other_family_id": "change 1", "organisation_reason": "change 1 (lane L104 wording)", "call_wording": "changes 1, 3", "unit": "change 1 (nc)", "first_member_rank": "change 3 (words)", "last_member_rank": "change 3 (words)",
       "first_member_order_gfcarch_0based": "change 3 (words)", "last_member_order_gfcarch_0based": "change 3 (words)", "catalogue_labels": "change 10 (empty cells)", "family_unit": "change 10 (empty cells)", "n_copies_tier1": "change 5", "n_copies_tier2": "change 5",
       "unit_of": "change 7", "description": "change 7", "allowed_values": "change 7", "type": "change 7", "missing_input": "change 10"}


BYFILE = {          # reasons that depend on the file (a column name means another thing in another table)
    ("organisation_modules", "reason"): "change 3 (words: 'none' instead of 'not given' when a called block has no reason)",
    ("organisation_modules", "order_p"): "change 3 (words: 'not tested' instead of 'not given')",
    ("organisation_modules", "module_P_nominal"): "change 3 (words: 'not tested' instead of 'not given')",
    ("organisation_modules", "module_q_BH"): "change 3 (words: 'not computed for this run' instead of 'not given')",
    ("relationships", "relationship_class"): "change 2 (wording: an SD pair whose two ends both overlap one cluster is 'both ends overlap the same cluster'; an end may reach beyond the span, 'in' said contained)",
    ("COVERAGE_of_the_annotation_layer", "where_in_the_release"): "change 4 (counterpart_class named among the columns)",
    ("COVERAGE_of_the_annotation_layer", "complete_for"): "changes 2, 4, 5 (SD clusters with an end in the span; counts of the three counterpart classes; coverage of release_protein_id)",
    ("COVERAGE_of_the_annotation_layer", "missing_and_why"): "change 5 (release_protein_id: the release protein file gives no protein id for most transcripts)",
    ("COVERAGE_of_the_annotation_layer", "state"): "change 5 (coverage statement corrected: partial for release_protein_id)",
    ("DATA_DICTIONARY", "unit"): "change 7 (explicit unit table)",
}
SD_SOURCE = "change 2 (the source text names the third table read, sd_x_gene_clusters.tsv)"
TREES = "same 70 entries; 68 byte-identical; the 2 TREES_MANIFEST.tsv entries differ in their first comment line only (tool version and date of the export: 0.1.0 / 2026-12-02 -> 0.1.1 / 2026-12-03)"


def stem(p):
    b = os.path.basename(p)
    for x in ("fClaHyb_v1.0.2.geneclusters.", "fClaHyb_v1.0.2."):
        b = b[len(x):] if b.startswith(x) else b
    return b.replace(".tsv.gz", "").replace(".tsv", "")


def main():
    out = []
    for sub in ("tables", "annotation_release"):
        names = sorted({os.path.basename(f) for d in (OLD, NEW) for f in glob.glob(os.path.join(d, sub, "*")) if os.path.isfile(f)})
        for n in names:
            a, b = os.path.join(OLD, sub, n), os.path.join(NEW, sub, n)
            base = dict(file=sub + "/" + n)
            if not os.path.exists(a) or not os.path.exists(b):
                out.append(dict(base, column="(file)", change="file added" if not os.path.exists(a) else "file removed", cells="", example_before="", example_after="", why="")); continue
            if not n.endswith((".tsv", ".tsv.gz")):
                if n.endswith((".pdf", ".tar.gz", ".faa.gz")):
                    if U.filehash(a) != U.filehash(b):
                        out.append(dict(base, column="(file)", change="bytes differ", cells="", example_before="", example_after="", why=TREES if "trees.tar" in n else "drawn again (version stamp in the footer)"))
                    continue
                la, lb = ([l for l in U.lines(p) if not l.startswith("#")] for p in (a, b))
                ca, cb = Counter(la), Counter(lb); x, y = list((ca - cb).elements()), list((cb - ca).elements())
                if x or y:
                    out.append(dict(base, column="(lines)", change=f"{len(la)} lines before, {len(lb)} after", cells=f"{len(x)} / {len(y)}", example_before=(x or [""])[0][:200].strip(), example_after=(y or [""])[0][:200].strip(), why="attributes of changes 1-5" if n.endswith((".gff3", ".gff3.gz")) else "read the columns"))
                continue
            A, B = U.read_tsv(a), U.read_tsv(b)
            if n == "MANIFEST.tsv":
                continue
            ka, kb = (list(A[0]) if A else []), (list(B[0]) if B else [])
            for c in kb:
                if c not in ka:
                    out.append(dict(base, column=c, change="column added", cells=len(B), example_before="", example_after=B[0][c][:120], why="change 2" if c.startswith("sd_") else "change 1" if "sequence_class" in c or c in ("copy_id", "n_classes_counting_each_member_without_protein_as_its_own") else "change 4"))
            for c in ka:
                if c not in kb:
                    out.append(dict(base, column=c, change="column removed or renamed", cells=len(A), example_before=A[0][c][:120], example_after="", why="change 2 (renamed: contained_in_span / one_end_in_cluster)" if c.startswith("sd_") else "change 8 (l104__ columns of another definition dropped)"))
            key = KEYS.get(stem(n), "first")
            com = [c for c in ka if c in kb]
            if key is None:
                pairs = list(zip(A, B)) if len(A) == len(B) else []
            else:
                key = (ka[0],) if key == "first" else key
                ia = defaultdict(list)
                for r in A:
                    ia[tuple(r.get(k) for k in key)].append(r)
                pairs = []; extra = 0
                for r in B:
                    q = ia.get(tuple(r.get(k) for k in key))
                    if q:
                        pairs.append((q.pop(0), r))
                    else:
                        extra += 1
                gone = sum(map(len, ia.values()))
                if extra or gone:
                    out.append(dict(base, column="(rows)", change=f"{len(A)} rows before, {len(B)} after", cells=f"{gone} gone / {extra} new", example_before="", example_after="", why="change 1 (rows of lane L104)" if "homologous" in n else "change 7 (columns)" if "DICT" in n else "change 10 (rows for families without a network folder)" if "not_produced" in n else ""))
            if key is None and not pairs:
                out.append(dict(base, column="(rows)", change=f"{len(A)} rows before, {len(B)} after", cells="", example_before="", example_after="", why=""))
            for c in com:
                d = [(x[c], y[c]) for x, y in pairs if x[c] != y[c]]
                if d:
                    out.append(dict(base, column=c, change="cells changed", cells=len(d), example_before=d[0][0][:160], example_after=d[0][1][:160], why=BYFILE.get((stem(n), c)) or ("change 8" if c.startswith("sd_org__") else SD_SOURCE if c == "sd_source" else WHY.get(c, "change 7" if "DICT" in n and c == "unit" else ""))))
    for o in out:
        if not o["why"]:
            o["why"] = "NO REASON FOUND"
    U.write_tsv(os.path.join(RES, "COMPARISON_export_before_after_fix_2026-12-03.tsv"), out, ["file", "column", "change", "cells", "example_before", "example_after", "why"], ["lane L93, fix round of 3 Dec 2026: export of record before (previous_before_fix_2026-12-03) and after; comment lines and MANIFEST not compared"])
    m = lambda d: {r["copy_id"]: r for f in ("members", "copies_outside_clusters") for r in U.read_tsv(os.path.join(d, "annotation_release", f"fClaHyb_v1.0.2.geneclusters.{f}.tsv.gz"))}
    a, b = m(OLD), m(NEW); ann = {r["copy_id"]: r for r in U.read_tsv(os.path.join(NEW, "tables", "copy_annotation.tsv"))}
    ch = [dict(copy_id=k, tier_before=a[k]["evidence_tier"], tier_after=b[k]["evidence_tier"], model_label=ann[k]["model_label"], internal_stop_codons=ann[k]["internal_stop_codons"], transcript_id=ann[k]["transcript_id"],
               reason="no CDS feature in the annotation of record" if ann[k]["transcript_id"].startswith("none") else "in-frame insertion / deletion only: not a flagged label of the README rule") for k in b if a[k]["evidence_tier"] != b[k]["evidence_tier"]]
    U.write_tsv(os.path.join(RES, "TIER_CHANGES_2026-12-03.tsv"), ch, ["copy_id", "tier_before", "tier_after", "model_label", "internal_stop_codons", "transcript_id", "reason"], ["copies whose evidence_tier changed when the code was set to the README rule (change 5)"])
    print(len(out), "rows;", "tier changes", Counter((r["tier_before"], r["tier_after"], r["reason"][:30]) for r in ch))
    for r in out:
        print(r["file"], "|", r["column"], "|", r["change"], "|", r["cells"], "|", str(r["example_before"])[:60], "->", str(r["example_after"])[:60], "|", r["why"])


if __name__ == "__main__":
    main()
