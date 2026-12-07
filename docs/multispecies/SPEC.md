# SPEC: HOGweave multispecies module

Module `multispecies` 0.1.0.dev0, 8 Dec 2026. Lane WL68. This document fixes what the module computes. The manual (`MANUAL.md`) says how to run it; the interface (`INTERFACE.md`) says what other tools read.

## 1. Scope of this version

In scope:
- one per-copy correspondence table across the species of one OrthoFinder run and the genomes of one GENESPACE run;
- the HOG of each copy at the focus node and at every node above its species;
- the syntenic position of each copy of a crosswalked genome, in two reference frames;
- the copy slot and its state, with a reason;
- queries by gene id and by interval;
- exports for GWAS / QTL use: feature annotation table, contract tables, set files.

Not in this version (planned phases of the WL68 build plan, 7 Dec 2026):
- pairwise evidence channels (protein and DNA similarity, domain blocks), path alignment, the evidence matrix (plan phases P2 to P4);
- the strategy benchmark A to E (P5);
- gene models for the extra *Clarias* haplotypes and the projected species (P6);
- the population dosage and phase-status layer (P7);
- figures (P8).

## 2. Objects

| object | definition | id |
|---|---|---|
| genome | one gene-model set on one assembly or haplotype | alphanumeric key: `Gar`, `Mac`, `Cfusc`, `gsCfuscus` |
| copy | one gene of one genome | `<genome>:<gene id>` |
| node | internal node of the species tree, named by its label and listed with its species | `N6` |
| HOG at a node | OrthoFinder hierarchical orthogroup of that node | `N6.HOG0000003` |
| pangene entry | one row group of a GENESPACE pangenes table of one reference genome | `pg<id>` inside one frame |
| copy slot | one HOG at the focus node at one pangene entry of the reference frame | `<HOG id>|<reference genome>.pg<id>` |

Per genome the table also carries `species`, `assembly`, `haplotype` and `phase_status`. For fClaHyb: Gar = the *C. gariepinus* haplotype and Mac = the *C. macrocephalus* haplotype of the F1 assembly; both are phased haplotypes. The other species of the panel have one assembly each, and their phase status is `not audited`.

## 3. Rules

**R1. Focus node.** The focus node is the MRCA of the configured focus species in the species tree that is read. The configuration states the expected label; the build stops when they differ. A node label written in another file is never trusted.

**R2. HOG membership.** A protein belongs to at most one HOG of a node. A protein that is in no HOG of a node is "not found" at that node. A gene with several proteins in different HOGs of the focus node gets no HOG id (the cell holds words) and the state `AMBIGUOUS`.

**R3. Species outside the clade.** A copy of a species outside the clade of the focus node has no HOG at the focus node ("not applicable"). Its relation to a HOG of the focus node goes through the parent HOG at a node above; `hog_focus.tsv` gives, for each HOG of the focus node, its parent HOG at each node above and the number of copies of each outside species in that parent.

**R4. Identifier crosswalk (author decision AD015).** A GENESPACE id is accepted only if (a) it starts with the genome prefix, (b) the rest names one gene of the GFF3, (c) the contig is the same, and (d) the coordinates are equal or overlap reciprocally by at least 0.9. Two GENESPACE ids for one gene are both refused. Refused ids are listed with the reason.

**R5. Slot.** A copy enters a slot when it has exactly one HOG at the focus node and exactly one pangene entry in the reference frame. The slot is the pair of the two.

**R6. State.** In this order:
1. no protein in the HOG run: `NOT_TESTABLE`;
2. genome not in the GENESPACE run: `NOT_TESTABLE`;
3. proteins of the gene in several HOGs at the focus node: `AMBIGUOUS`;
4. no accepted GENESPACE id: `NOT_TESTABLE`;
5. no HOG at the focus node: `NOT_FOUND`;
6. no pangene entry in the reference frame: `NOT_FOUND`;
7. several pangene entries in the reference frame: `AMBIGUOUS`;
8. several copies of the genome in the slot: `AMBIGUOUS`;
9. the slot members differ between the two reference frames: `AMBIGUOUS`;
10. otherwise: `ASSIGNED`.

**R7. Wording.** "Not found" is never written as "absent". No gain, loss or direction is stated. A slot with copies of one genome only says "no copy of <genome> found in the slot".

**R8. Evidence kind.** A slot has evidence kind `lineage_proposal`. It is not a HOG scheme and must be refused as a scheme of record (decision AD001).

**R9. Coordinates.** 0-based half-open in every table of the module. GFF3 and the HOGweave copy table (1-based closed) are converted once, at reading.

**R10. Maturity.** Every step, export and feature has one label, [TESTED], [EXPERIMENTAL] or [METHOD NOT YET CORRECT], in `multispecies/maturity.py`. The label is in the provenance line and the header of each table, in `MANIFEST.tsv` and in `MATURITY.tsv`.

## 4. Inputs of the fClaHyb run

| input | path | note |
|---|---|---|
| species tree, HOG tables N0 to N15 | `D:\_WL_orthofinder_17sp_rerun_2026-12-01\galaxy_of17_v255\` | OrthoFinder 2.5.5 rerun of 1 Dec 2026, 17 species |
| protein list | `...\_panel_annotations_2026-10\orthofinder_inputs_v5_noX\ID_MAP.tsv`, `SPECIES.tsv` | protein id, transcript id, projection flag |
| gene models | `F:\data\fClaHyb_func_annotation_v1.0\fClaHyb_<Hap>\fClaHyb_<Hap>_genes_lifton\*.lifton.gff3` | LiftOn annotation of Gar and Mac |
| pangenes | `D:\worklines_2026-11-27\W32\genespace_run\pangenes\` | GENESPACE 1.3.1, 5 genomes; frames fClaHybGar (reference) and fClaHybMac |
| copy catalogue | `...\HOGweave_out\RECORD_L14_T1_17taxa_gfc071_2026-12-01\tables\copies.tsv` | family labels and clusters |

Two numbering systems meet here {data version}: the HOG tables come from the rerun of 1 Dec 2026, and the orthogroup ids of the HOGweave catalogue from the run of 29 Oct 2026. They are kept in separate columns and never joined by id.

## 5. Outputs

See `INTERFACE.md`, sections 5 and 7.

## 6. Controls

| control | kind | what it shows |
|---|---|---|
| planted fixture, 21 planted copies with known states | POS- and NEG- | every state rule gives its planted answer |
| pairs from root HOGs with one protein of every species | POS- | the two haplotype copies of a conserved single-copy gene share one slot |
| pangene entries permuted among Gar copies | NEG- | a shared HOG alone does not make a slot |
| HOG labels permuted among Mac copies | NEG- | a shared position alone does not make a slot |
| position taken 1, 5, 50 genes further | NEG- | a slot needs the copy's own position |
| crosswalk on coordinates moved by 1 Mb | NEG- | the crosswalk refuses ids whose coordinates differ |
| windows of the locus size elsewhere in the genome | NEG- | partners of other windows do not fall in the expected partner interval |

Sampling procedure of the real-data controls: unit = one pair (Gar copy, Mac copy); all root HOGs with exactly one protein in each of the 17 species are used (no sub-sampling); permutations use `random.Random(seed)`, seed 20261208, written in the table.

## 7. Validation loci

Results of the run of 8 Dec 2026 are in section 8.

| locus | selection |
|---|---|
| TRIM16-like | catalogue labels GFC007 and GFC008 |
| hatching enzyme | catalogue label GFC089 |
| aerolysin-like | catalogue label GFC139 |
| miR-430 | windows `C_gar_LG14:1000000-2600000` and `C_mac_LG27:28200000-29400000`; the miR-430 genes have no gene model, so the locus is read through its flanking protein-coding genes |
