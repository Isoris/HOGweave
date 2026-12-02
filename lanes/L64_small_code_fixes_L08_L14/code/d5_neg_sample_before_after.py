"""L64 (read-only): why the NEG- floors of the NLR network differ between the L59 run (rule off) and the L64 run (rule on).
b5 draws its 300 NEG- proteins with a fixed seed from the SORTED pool of C. gariepinus panel proteins that are not network nodes:
when the network gains or loses a node the pool shifts and the same seed draws another sample. This script repeats the draw of
b5_og_network_subsets.load_family for the two node tables and reports how many NEG- proteins the two samples share.
    python -B d5_neg_sample_before_after.py <nodes_sequences before> <nodes_sequences after> <out.tsv>
"""
import csv, os, random, sys
sys.dont_write_bytecode = True
CODE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code"
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "validation"))
import b2_family_repertoire as B2
import b5_og_network_subsets as B5


def ids(p):
    with open(p, encoding="utf-8", newline="") as f:
        return {r["seq_id"] for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t")}


fa = B2.fasta(os.path.join(B2.PANEL, "Clarias_gariepinus.faa")); out = {}
for lab, p in (("before", sys.argv[1]), ("after", sys.argv[2])):
    have = ids(p); rng = random.Random(B5.NEG_SEED); pool = sorted(x for x in fa if x not in have and 100 <= len(fa[x]) <= 1500)
    out[lab] = dict(have=have, pool=pool, neg=rng.sample(pool, B5.N_NEG))
b, a = out["before"], out["after"]; sb, sa = set(b["neg"]), set(a["neg"])
gained = sorted(a["have"] - b["have"]); lost = sorted(b["have"] - a["have"])
with open(sys.argv[3], "w", encoding="utf-8", newline="\n") as f:
    f.write(f"# L64 2026-12-01. NEG- sample of b5 (seed {B5.NEG_SEED}, {B5.N_NEG} proteins) for the NLR network before (L59, rule off) and after (L64, rule on). Network nodes {len(b['have'])} -> {len(a['have'])}; "
            f"nodes gained {len(gained)}, lost {len(lost)}; pool {len(b['pool'])} -> {len(a['pool'])}; NEG- proteins in both samples {len(sb & sa)} of {B5.N_NEG}; same protein at the same draw position {sum(1 for x, y in zip(b['neg'], a['neg']) if x == y)}.\n")
    f.write("item\tvalue\n")
    f.write("network nodes gained (after, not before)\t" + ";".join(gained) + "\n"); f.write("network nodes lost (before, not after)\t" + ";".join(lost) + "\n")
    f.write("gained nodes that are C. gariepinus panel proteins (they leave the NEG- pool)\t" + ";".join(x for x in gained if x in fa) + "\n")
    f.write("NEG- only in the before sample\t" + ";".join(sorted(sb - sa)) + "\n"); f.write("NEG- only in the after sample\t" + ";".join(sorted(sa - sb)) + "\n")
print(open(sys.argv[3], encoding="utf-8").readline().strip()); print("gained", gained, "lost", lost)
