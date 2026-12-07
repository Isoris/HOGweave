"""HOGweave (lane L35, WL12): cluster x OG / HOG matrices, group x cluster occupancy, typed cluster network,
shared / species-only / unresolved classes and T = M + U + D + R, on the copy catalogue and groups of a NAMED B4 run folder.

Hierarchical orthogroup-guided characterization of multicopy gene clusters. Code only: every output of a check run carries the
label CHECK. Nothing here builds a tree, a group or a copy: groups are read from the B4 tables, copies and loci from the L08
graph (gfcgraph, read-only import), rank-first loci from L19 (gfcrank), neighbour windows from L22 (fc10).
"""
VERSION = "hogweave 0.2.2 (2026-12-08)"          # 0.2.2 = review branch: Layer17 uses the focal pair it is given; input folders by environment variable. No table of the default run changes.
# 0.2.1 (2026-12-07)          # 0.2.0 = levels step for every family: explicit HOG layer (hoglayer), sequence-network components and communities (seqnet), crosswalks and orthogroup-pair tests (levels); family-aware paths. Copy of 0.1.1 (lane L35), which is unchanged where it is.
# 0.1.1 (2026-12-01)          # 0.1.1 = fix round 2 after the second verifier (W03 / W06 / W07 / W08 / W10 / W11 / W12 / W14); see code\CHANGES.md
