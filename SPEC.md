# HOGweave: specification

Branch `review-2026-12-08`, 8 Dec 2026. Part of the hatchery ecosystem (SatChain, ArchWeave, KWeave, HOGweave, BroodLink, WeaveSuite).
Companion documents: MANUAL.md (how to run), INTERFACE.md (inputs, outputs, ids, exports), REVIEW.md (state of the code).

## 1. Purpose

HOGweave characterises multicopy gene families and their physical clusters on a haplotype-resolved assembly. For every gene copy it records the levels the copy belongs to (sequence-network community, orthogroup, hierarchical orthogroup, tree group, physical cluster, matched clusters), keeps resolved and unresolved relationships apart, and exports these as features and links so that population data of the other tools can be read at every resolution.

It is not an orthology inference tool: OrthoFinder and GENESPACE provide the orthogroups and the positional layer. It holds no population genomics.

Principle (author, 3 Dec 2026): "I would prefer an unresolved but genomically characterized group over an apparently resolved group obtained solely by minimizing hypothetical losses. We should not confuse computational resolution with biological confidence."

## 2. Objects and levels

Levels are complementary classifications of the same copies, not one nested hierarchy. Where one level nests in another by definition, the tables say so.

| level | definition | made by | maturity |
|---|---|---|---|
| copy | one physical gene copy on one haplotype, `<Hap>:<gene id>`; merged from LiftOn, BRAKER3, miniprot and candidate tables | gfcgraph | [TESTED] |
| gene | the gene id of the annotation, over haplotypes | annotation | [TESTED] |
| transcript | every transcript of a copy; one model transcript per gene (longest CDS, then longest exon sum, then smallest id) | transcripts | [TESTED] |
| domain | one protein-domain match on the protein of a copy | domain table (InterProScan) | [TESTED] as a feature; genome blocks [EXPERIMENTAL] |
| sequence-network component | connected component of the amino-acid k-mer similarity network | seqnet | [METHOD NOT YET CORRECT] as a group |
| network community | Louvain community at the primary k, 20 seeds | seqnet | [EXPERIMENTAL] |
| orthogroup | orthogroup of the 17-species OrthoFinder run | OrthoFinder | [TESTED] |
| HOG | hierarchical orthogroup at a named species-tree node: HOG17r (reconstructed from the duplication table of the 17-species run) and HOG7 (N-level files of the 7-species run); two sources, never merged | hoglayer | HOG7 [TESTED]; HOG17r [EXPERIMENTAL] |
| phylogenetic subset | the sequences of one ML tree | gfcgraph subsets | [TESTED] |
| tree group | group of a reconciled ML tree at the ancestor of the two haplotypes, identical under every fewest-duplication root; kind `hog`, `singleton` or `residual` (may hold more than one ancestral gene) | gfcgraph B4 | 0.7.7 code [TESTED] (planted cells); rerun tables of 8 Dec 2026 [EXPERIMENTAL]; tables made before 8 Dec 2026 (loss-aware roots as the primary set) and everything built from them [METHOD NOT YET CORRECT] |
| cluster | physical locus of at least three copies of a family within 500 kb on one haplotype | hogweave views; `family clusters` (any declared unit; parity 652 of 652 with the table of record) | [TESTED] |
| component | matched clusters across haplotypes (positional evidence) | hogweave graph layer | [TESTED] |
| family | catalogue label of the gene family | catalogue | [TESTED] |
| segment | one V / D / J / C gene segment of a complex locus | IgH module | section 5 |
| copy slot | correspondence candidate across species and haplotypes | multispecies module | per item of the module |

Every level value of a copy is a group id or a state text ("not assessed: ...", "unresolved: ..."). A state is never a group and never a zero.

## 3. Rules

1. **Root rule.** Author's rule: every fewest-duplication root, ties kept, is primary; loss-aware, midpoint and outgroup roots are sensitivity comparisons; no tied root is picked. Code state: since gfcgraph 0.7.7 (8 Dec 2026) this rule is the default of a B4 run, with the outgroup root in the sensitivity set (0.7.6, earlier the same day, still had it in the primary set); the earlier loss-aware scheme stays selectable for comparisons (`--root-rule H19_loss_aware_2026-12-01`). Consequence, measured on planted trees (20 replicates per cell): no wrong group is written stable, and a reciprocal-loss case changes from wrong and stable to unresolved; a duplication before the split of the two haplotype species comes back in 0.85 to 1.0 of the replicates of three cells, in 0.70 of one cell (below the 0.80 threshold) and in 0.40 of the cell with low support on other branches (0.55 residual); **recovery of a duplication after the split drops from 100 % to 0 %, by design of the rule**: its copies are unresolved by root. Rerun of 8 Dec 2026 against the stored scheme: TRIM16-like 99 -> 95 groups and 7 -> 22 copies unresolved by root (4 groups removed, 3 kept groups relabelled residual); C-type lectin 90 -> 81 groups and 23 -> 61 copies unresolved by root (11 groups removed, 1 kept group relabelled residual, 2 groups that the stored scheme did not hold). Tables made before 0.7.6 hold the loss-aware scheme [METHOD NOT YET CORRECT]; for them the exports apply the reading of `hogweave_modules/rootrule.py`: a group that exists only under the loss-aware roots is `unresolved_root_dependent`.
2. **Evidence layers of a group:** gene-tree topology; species-tree reconciliation; microsynteny; genomic sequence evidence (found, not found, degenerated). Root choice uses the first two only. Conserved flanks alone do not establish copy-level orthology; syntenic copies are never forced into one group.
3. **Residual groups** are a class of their own, never counted as one ancestral gene.
4. **One copy is counted once**, whatever its number of transcripts.
5. **No gain or loss is inferred** from a copy without a partner. A loss in the reconciliation is an LCA-mapping inference: a copy missing from an annotation counts as one.
6. **Checks carry their kind:** by construction; two counts of the same data; partition invariant; external known answer. Only the last kind is validation.
7. **Controls:** NEG- (label shuffles, permutations) and POS- (planted cells, recorded numbers) are named with unit, n, rule and seed.
8. **Coordinates:** 0-based half-open in every table of the portable layer; the lane tables are 1-based closed and say so; conversion happens once, at the reader.
9. **Maturity:** every step, export and documented feature has exactly one of [TESTED], [EXPERIMENTAL], [METHOD NOT YET CORRECT]; a file of the last kind opens with a caution line, and the command prints a caution.

## 4. Architecture

```text
lanes/L08   gfcgraph        copy catalogue, typed graph, views, tree import, reconciliation, B4 tree groups
lanes/L19, L20, L21, L22    rank-first clusters, correspondence controls, cluster architecture, microsynteny glyphs
lanes/L35   hogweave 0.1.1  cluster x group matrices, occupancy, typed cluster network, T = M + U + D + R
lanes/WL65  hogweave 0.2.x  = 0.1.1 + levels (hoglayer, seqnet, levels): the per-copy lookup table
lanes/WL58  hogweave_graph  biological object graph (many-to-many; OG x locus native)
lanes/L93   hogweave_export standard output tree of a run
lanes/WL68  multispecies    correspondence across species and haplotypes (module)
hogweave_modules/           portable layer: contract, plugin, maturity, transcripts, rootrule, exports, sets, complexlocus, igh,
                            plot (locusmap, alluvial, arraypath, tiptracks), family (family run for a declared unit table),
                            guardroute + weaveguard (identity guard of every command)
hogweave_cli.py             one launcher for the portable layer and the registered modules
config/                     modules.json, igh_fclahyb.json, igh_ms1_expected.json
```

Data flow of the stored runs: catalogue and trees (gfcgraph) -> B4 tables -> `run_hogweave.py` (matrices, network, levels) -> `levels_per_copy` -> `hogweave export annotate` -> contract tables -> WeaveSuite and the other tools.

Data flow of a new run (18 Dec 2026): declared unit table -> `family catalogue` (round 0, model sources) -> `family levels` -> `family clusters` -> B4 (trees outside the tool) -> `family trees` -> `family export` -> contract tables; every step guarded. MANUAL.md section 3.

## 5. Complex families: the IgH module

Unit: the gene segment. The module reads the germline scan of the first manuscript and does not call segments again.

| item | rule | maturity |
|---|---|---|
| V segment | scan candidate with a recombination signal, or within 150 kb of two candidates of its class that have one; F / ORF / P by sequence | [TESTED] (counts reproduce MS1) |
| J segment | scan within 60 kb 5' of each IGHM-like constant region | [TESTED] counts; intervals derived [EXPERIMENTAL] |
| C region | constant-domain hits merged within 15 kb, bitscore at least 50; role from the configuration | [TESTED] counts |
| D segment | not called by the source analysis | [METHOD NOT YET CORRECT] |
| locus | V segments of one class on one contig, single linkage within 500 kb; reported from three V segments; C and J within 150 kb are listed with it | [TESTED] |
| order | rank along the contig; rank in the 5'->3' direction of the majority strand | [TESTED] |
| one-to-one pair | reciprocal best hit of V proteins (at least 60 residues) of a locus pair; a sequence relationship, not called orthology | [TESTED] |
| order conservation | Spearman rho of the pair ranks; longest collinear chain | [TESTED] |
| arrangement | blocks along the contig per haplotype; same / mirror / different | [EXPERIMENTAL] |
| per-fish segment value | ALT allele count of depth-supported deletion calls that overlap the segment; frame haplotype only | [EXPERIMENTAL] |

Orthogroup, HOG and tree group are "not assessed" for segments. The generic code is `complexlocus.py`; IgH is a profile (readers, class, roles, expected numbers).

## 6. Exports

See INTERFACE.md, sections 5 and 6: contract tables (`features`, `links`, `crosswalk`, `values`), `feature_annotation.tsv`, interval sets, aggregation of per-fish values with missing states kept, domain mapping, variant set files for REGENIE, SAIGE-GENE, PLINK and GCTA.

## 7. Validation state

| item | evidence |
|---|---|
| IgH module | 33 numbers of MS1 reproduced; pair alignments rerun (85 of 85); NEG- permutations; planted locus pair |
| exports | planted levels table with hand-written answers; NLR check run: 1,240 copies, 7 checks pass |
| root rule (gfcgraph 0.7.7) | independent verify of 8 Dec 2026 on 0.7.6 (numbers and control reproduced; its fixes applied in 0.7.7); planted cells: 0 wrong stable groups in 11 cells x 20 replicates; rerun of TRIM16-like and C-type lectin from the existing trees; control: the earlier rule with the same code gives the stored tables back (0 copies changed in both families) |
| root-rule reading of older tables | planted cases; NLR check run: 48 copies become unresolved root-dependent |
| id reissue plan | planted table; the counts of the integration lane come back (923 ids with a strand, 115 differing) |
| levels (0.2.x) | 39 tests; external check of the HOG17r rule: 2.2 % of genes in another member set |
| multispecies | 38 tests on a planted fixture (resynced 8 Dec); the real build was running in lane WL68 on 8 Dec |
| not validated here | set files in the target tools; domain blocks on real data; any family run of record |

## 8. Maturity table

`python hogweave_cli.py maturity`; file `docs/MATURITY.tsv`; short form in INTERFACE.md, section 9.

## 9. Limits

- The rerun of TRIM16-like and C-type lectin under the author's root rule stops at the B4 tables: the matrices, levels, standard output tree, figures and manuscript numbers were not rebuilt from it and still rest on the stored scheme.
- The NLR tables used here are a check run (loss-aware scheme) with a family definition that is a proposal.
- The lane family run (`run_hogweave.py`) reads lane folders by absolute path; the launcher family run (`family`) reads only what its arguments name, but it builds no trees, calls no matched clusters without anchors and does not build the units (MANUAL.md section 3).
- The object graph (`hogweave_graph`) is not yet fed by a family run and lacks the levels `hog` at a node, `copy_slot` and `segment`.
- One assembly per haplotype: every count is an assembly-level count.

## 10. Commands ported from lane code (WL142 MS25, 18 Dec 2026)

The lane state is the ceiling of the label; a port without parity is [EXPERIMENTAL]. Parity numbers: PORT_LEDGER_HOGweave.tsv of the lane.

| Command | Lane (state in the lane) | Label | Basis |
|---|---|---|---|
| family subfamilies | WL52 s10 layer 1 (verified, V2.1) | [EXPERIMENTAL] | planted trees; parity of the reference rule with the 862 TRIM copies of the lane (175 resolved calls equal); tree-group and declared sources planted only; not verified by a second agent |
| family repertoire | WL54 CTL-01 (verified, V3) | [EXPERIMENTAL] | planted sets; parity with the 42 counts of the lane crosswalk (42 equal) on the run of record; reasons of absence by states (lane: labels); not verified by a second agent |
| family dup-ages | L28 / WL12 (run of record 1 Dec) | [EXPERIMENTAL] | planted trees with hand-written brackets (bracketed, tip, unsupported, split not sampled, calibration, root sets, refusals); parity with the L28 node table: 1,427 of 1,427 nodes equal in state, M, bounds, bracket kind and age class under the full and the loss-aware root sets (TRIM 743, CTL 684); organisation, locus and test tables not compared; not verified by a second agent |
| family imbalance | WL62 (family_imbalance 0.1.0, 7 Dec) | [EXPERIMENTAL] | lane tests carried over (author example net 0, G_evo 10, G_spatial 20, G_combined 20; unresolved apart; inequalities); planted unit through the CLI; parity with FAMILY_IMBALANCE_DECOMPOSITION.tsv: 132 / 132 units, 8,844 / 8,844 values equal; variants v10A and v10B both written, neither chosen (author); not verified by a second agent |
| family rank-clusters | L19 / WL12 gfcrank 0.1.0 (35 lane tests; sweep on a pre-freeze universe; no rule chosen, AD042 / AD043) | [EXPERIMENTAL] | planted ranks, between-ranks member, arrays, runs per D, sweep, POS states, crosswalk classes, exclusion, null determinism, refusals; parity with the lane sweep not run {missing runtime resource}; not verified by a second agent |
| family correspondence | L20 / WL12 fc05_controls (regression against W32 of record in the lane; controls on fixtures and real; not of record) | [EXPERIMENTAL] | planted genomes: concordant, relocated candidate, unresolved without composition, grid side by side, C017 within-contig NEG PASS, C016 relocation POS PASS, move inside tolerance not judged, refusals; parity with the W32 pair table not run {missing runtime resource}; synthetic fixture generator and gfcgraph component bridge not ported; not verified by a second agent |
| family locus-pairs | L22 / WL12 fc10 0.3.x data layer (54 lane fixture tests; gallery on check runs; no main example chosen) | [EXPERIMENTAL] | planted windows by hand (found with padding and merge, not found, reversed, copies below the minimum); parity with the lane locus-pair table not run {missing runtime resource}; renderer covered by plot locusmap (WL121); not verified by a second agent |
| comparative cafe-branches | L78 / WL12 a03_read_cafe.py (rule fixed before the runs, A0; lane state unknown) | [EXPERIMENTAL] | planted CAFE5 folder: node of a declared clade, BH q over every family (0.003 / 0.06 / 1 by hand), summary, rule over two runs; parity with the lane A4 tables not run {missing runtime resource}; not verified by a second agent |
| comparative miniprot-loci | L78 / WL12 b03_read_miniprot.py (thresholds fixed from controls, B0) | [EXPERIMENTAL] | planted miniprot GFF: counted / not counted hits, two loci, intact, annotated / new; parity with B2 counts not run {missing runtime resource}; not verified by a second agent |
| family mobile-state | domain and repeat rules: family_spread screen of MS2B (28 Dec 2026); element rule new | [EXPERIMENTAL] | planted families for every state, tandem array as one place, enzyme beside a gene, both strands; the 444 families of the screen: domain, host, repeat and searched counts equal 444/444 before the independent check, host now 442/444 {definition: lipoprotein signal PS51257 is no host domain}; checked by a second agent 29 Dec 2026, second check 29 Dec 2026: numbers of the real page confirmed again, remaining faults on hard inputs corrected with regression tests |
| family sign-test | L86 / WL12 s1 (2 Dec; reproduced the printed 111 / 65, 138 / 107, 150 / 175) | [EXPERIMENTAL] | exact binomial equals the three printed P values (0.00065, 0.055, 0.18); planted copies: shared / equal / one-genome groups, joined loci, exact flip, LOCO min / max contig, cumulative steps; parity on the lane inputs not run (inputs are manuscript-folder tables, not read here); not verified by a second agent |
| family arch-classes | L21 / WL12 gfcarch seqclass.classes (38 lane tests; 'not validation, no number of record') | [EXPERIMENTAL] | planted chaining case (complete 2 classes, single linkage 1 with a failing pair), no-protein class, cut-off grid; stdlib agglomeration instead of scipy (ties by copy order {execution version}); parity not run; not verified by a second agent |
| family arch-compare | L21 / WL12 gfcarch homolog.compare_paths | [EXPERIMENTAL] | hand-computed distances (reversal, copy-number part, orientation part, co-optimal count) and a CLI chain classes -> compare; parity not run; not verified by a second agent |
| comparative topo-weights | WL22 topoweight.py (15 lane tests) + A01 summary core | [EXPERIMENTAL] | hand-counted weights on planted trees (polytomy, support collapse, missing group, 15 five-group topologies), CLI with regions and NEG; Bio.Phylo / numpy removed (bootstrap and permutation streams differ {execution version}); parity not run; not verified by a second agent |
| family comembership | WL22 C01_hog_comembership.py | [EXPERIMENTAL] | planted gene trees with hand-derived groups (ML-like replicates co-group, a discordant replicate unresolved under the root set), POS / NEG controls; level mapping = level_state + equivalent-node check (lane: gfcgraph resolve_level); parity not run; not verified by a second agent |
| family tree-figure | new (WL142; layout after a slide figure) | [EXPERIMENTAL] | planted trees by hand (known duplications and speciations, single-copy tree, tied roots that change the event, a selection that changes the event); one stored unit by its node counts; no independent check |
| comparative miniprot-subloci | WL55 w04_reconcile.py (rules fixed before the runs) | [EXPERIMENTAL] | planted GFF: spanning hit attached, 4 sub-loci in 3 merged loci, classes intact 2 / pseudogenic 1 / partial 1, records matched, verdict undercount, POS / NEG controls; parity not run; not verified by a second agent |
| comparative anchor-loci | WL55 w14_anchor_locus_class.py | [EXPERIMENTAL] | planted anchors: d1, d1, d2, unassigned; GFF starts converted to 0-based (lane used them as written: midpoint differs by at most 1 bp {definition}); parity not run |
| family dup-modes | WL05 / D1 collinear.py, s04, s04b, s06 | [EXPERIMENTAL] | planted genome with one pair of each mode (collinear block of 6 anchors, tandem, proximal, transposed retro copy against an outgroup block, dispersed), sweeps by hand, null run; mode 'WGD' renamed 'collinear', '3R' renamed 'old collinear' {definition}; polarity by an id crosswalk instead of LiftOn base names {definition}; parity not run; not verified by a second agent |
| comparative locus-outcomes | WL06 EVOL v02 C6_locus_outcomes.py (outcome rule) | [EXPERIMENTAL] | every outcome by hand, not placed kept apart, tolerance flag; outcome names use the declared genome names (lane: GAR_ / MAC_) {definition}; parity not run; not verified by a second agent |
| input rules of the ported commands | independent check of 18 Dec 2026 (105 planted inputs) | [EXPERIMENTAL] | `tests/test_ports_attacks.py`: one planted test per command (duplicate keys, state texts, blanks, unknown names, empty tables, scales) |
| family trees --tree-folder | WL142 MS09 ms09_groups.py (first run, no independent check) | [EXPERIMENTAL] | planted trees with groups by hand, rerun from scratch, refusals; COMPUTED: 158 of 158 copy x level rows equal to the stored groups of four MS09 units (CTL_U10, HE_U01, CTL_U04, CTL_U08) |
