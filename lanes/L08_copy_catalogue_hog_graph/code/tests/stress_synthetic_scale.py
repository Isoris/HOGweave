"""Runtime check on SYNTHETIC records at about the size of one annotated haplotype pair (not a test of results, not real data).
    python -B tests/stress_synthetic_scale.py [n_genes_per_hap]
Prints seconds per step; fails if an invariant fails."""
import os, sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import gfcgraph as G
from gfcgraph.evidence import EvidenceRecord as ER

n = int(sys.argv[1]) if len(sys.argv) > 1 else 25000
recs, mem, ogs = [], [], []
t0 = time.time()
for hap in ("Gar", "Mac"):
    for i in range(n):
        chrom = f"{hap}_chr{i // 1000:02d}"; s = (i % 1000) * 20000 + 1000; cds = [(s, s + 400), (s + 2000, s + 2600)]
        gid = f"{hap}g{i}"
        for t in range(2):
            recs.append(ER("lifton", f"{gid}.t{t}", hap, chrom, s, s + 2600, "+", "gene_model", parent=gid, blocks=cds))
        if i % 3:
            recs.append(ER("braker3", f"b{hap}{i}.t1", hap, chrom, s, s + 2600, "+", "de_novo_model", parent=f"b{hap}{i}", blocks=cds))
        for t in range(3):
            recs.append(ER("miniprot", f"MP{hap}{i}_{t}", hap, chrom, s, s + 2600, "+", "protein_alignment", target=f"p{i % 500}_{t}", tstart=1, tend=300, blocks=cds))
        if i % 50 == 0:
            mem.append(dict(label_id=f"L{i % 7}", hap=hap, id=gid))
        ogs.append((hap, gid, f"OG{i % 4000:07d}"))
g = G.Graph(G.make_settings()); print(f"{len(recs)} records made in {time.time() - t0:.1f} s")
t0 = time.time(); G.build_copies(g, recs, [("Gar_chr03", 1, 500000, "iv")]); print(f"copies: {len(g.nodes_of('copy'))} in {time.time() - t0:.1f} s")
t0 = time.time(); G.add_memberships(g, mem); G.add_orthogroups(g, "r1", ogs); print(f"layers in {time.time() - t0:.1f} s")
t0 = time.time(); v = G.build_view(g, G.View("labels", "R1_label")); v2 = G.build_view(g, G.View("og", "R2:r1")); print(f"2 views ({len(G.view_loci(g, v))} + {len(G.view_loci(g, v2))} loci) in {time.time() - t0:.1f} s")
t0 = time.time(); G.gate(g); print(f"gate in {time.time() - t0:.1f} s"); t0 = time.time(); d = g.digest(); print(f"digest in {time.time() - t0:.1f} s; nodes {len(g.nodes)}, edges {len(g.edges)}")
