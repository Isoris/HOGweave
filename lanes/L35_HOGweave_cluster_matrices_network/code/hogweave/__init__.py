"""HOGweave (lane L35, WL12): cluster x OG / HOG matrices, group x cluster occupancy, typed cluster network,
shared / species-only / unresolved classes and T = M + U + D + R, on the copy catalogue and groups of a NAMED B4 run folder.

Hierarchical orthogroup-guided characterization of multicopy gene clusters. Code only: every output of a check run carries the
label CHECK. Nothing here builds a tree, a group or a copy: groups are read from the B4 tables, copies and loci from the L08
graph (gfcgraph, read-only import), rank-first loci from L19 (gfcrank), neighbour windows from L22 (fc10).
"""
VERSION = "hogweave 0.1.0 (2026-12-01)"
