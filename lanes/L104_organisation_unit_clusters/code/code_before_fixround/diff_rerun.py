"""Lane L104: which cells differ between the run and the two-cluster rerun; which members differ in order / strand from copies.tsv."""
import collections
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l104_paths as L                      # noqa: E402

RERUN = os.path.join(L.BIG, "rerun_two_clusters")
IDS = ("TRIM-G06", "CTL-M15")
for n in ("cluster_path_statements.tsv", "cluster_architecture_features.tsv", "cluster_recurrent_modules.tsv"):
    a = [r for r in L.read_tsv(os.path.join(L.RUN, n)) if r["cluster_id"] in IDS]
    b = [r for r in L.read_tsv(os.path.join(RERUN, n)) if r["cluster_id"] in IDS]
    cols = collections.Counter()
    ex = {}
    for x, y in zip(a, b):
        for k in x:
            if x[k] != y.get(k):
                cols[k] += 1
                ex.setdefault(k, (x["cluster_id"], x.get("cutoff_key", ""), x[k][:60], str(y.get(k))[:60]))
    print(n, len(a), len(b), "columns that differ:", dict(cols))
    for k, v in ex.items():
        print("   ", k, v)
man = L.read_tsv(os.path.join(L.DER, f"unit_cluster_members_L104_{L.DATE}.tsv"))
gp = {(r["cluster_id"], r["copy_id"]): r for r in L.read_tsv(os.path.join(L.RES, f"organisation_gene_path_UNITS_{L.DATE}.tsv")) if r["unit_kind"] == "member"}
d = [(m["cluster_id"], m["copy_id"], m["strand"], gp[(m["cluster_id"], m["copy_id"])]["strand_chrom"], m["how_entered"][:50]) for m in man if (m["strand"] if m["strand"] in "+-" else ".") != gp[(m["cluster_id"], m["copy_id"])]["strand_chrom"]]
print("strand differs:", len(d), collections.Counter((x[2], x[4]) for x in d), collections.Counter(x[0] for x in d))
print("identical-interval entries:", collections.Counter((m["strand"], gp[(m["cluster_id"], m["copy_id"])]["strand_chrom"]) for m in man if m["how_entered"].startswith("gene record with the identical")))
o = [(m["cluster_id"], m["copy_id"], m["member_order"], gp[(m["cluster_id"], m["copy_id"])]["member_order"], m["start"], m["end"], gp[(m["cluster_id"], m["copy_id"])]["start"], gp[(m["cluster_id"], m["copy_id"])]["end"], m["note"][:90])
     for m in man if m["member_order"] != gp[(m["cluster_id"], m["copy_id"])]["member_order"]]
print("order differs:", len(o))
for x in o:
    print("   ", x)
print("members with an interval note:", sum(1 for m in man if "interval of the gene record" in m["note"]))
