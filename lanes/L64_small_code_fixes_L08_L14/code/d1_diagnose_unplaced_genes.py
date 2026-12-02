"""L64 diagnostic (read-only): annotated candidate genes of one family that have no copy row of their own in the b2 graph,
with the decision the copy builder took on their source locus (merge ledger) and the loci they were linked to.
    python -B d1_diagnose_unplaced_genes.py NLR [on|off]
"""
import os, sys
sys.dont_write_bytecode = True
CODE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code"
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "validation"))
import b2_family_repertoire as B2

name = sys.argv[1]; kw = {}
if len(sys.argv) > 2:
    kw["canonical_anchor"] = sys.argv[2]
g, crec, ga = B2.build_family(name, os.path.join(CODE, "fixtures", B2.FAMILIES[name]["fix"]), **kw)
N = g.nodes; led = g.ledgers.get("merge", [])
by_parent = {}
for r in led:
    by_parent.setdefault((r["hap"], r["source_locus"].split("|")[1] if "|" in r["source_locus"] else r["source_locus"]), []).append(r)
n = 0
for c in crec:
    if not c["gene_id"] or c.get("missing"):
        continue
    cid = g.resolve(c["hap"], c["gene_id"])
    if cid:
        continue
    n += 1
    print("UNPLACED", c["hap"], c["gene_id"], c["row"].get("chrom"), c["row"].get("start"), c["row"].get("end"), "| sources:", c["sources"][:80])
    for r in by_parent.get((c["hap"], c["gene_id"]), []):
        print("    ledger:", r["source_locus"], r["kind"], r["chrom"], r["start"], r["end"], r["strand"], "->", r["decision"], "|", r["copy_ids"], "|", r["flags"])
        for t in r["copy_ids"].split(";"):
            if t in N:
                a = N[t]; print("        target:", t, a["start"], a["end"], a["strand"], a["copy_class"], a["sources"], a["flags"])
    if (c["hap"], c["gene_id"]) not in by_parent:
        print("    no merge-ledger row with this parent id (gene absent from the GFF cut?)")
print("unplaced annotated candidate genes:", n, "| copies:", len(g.nodes_of("copy")), "| settings canonical:", g.settings.get("canonical_model_anchor"))
