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

## 8. Results of the run of 8 Dec 2026 (fClaHyb v1.0.2; label CHECK, not a run of record)

Output folder: `E:\_WL68_work\out_fclahyb_17sp\`; log: `E:\_WL68_work\logs\build_fclahyb_17sp_2026-12-08.log`. All numbers are COMPUTED by this run.

### 8.1 Layers

- Focus node: N6 = MRCA of *C. gariepinus* and *C. macrocephalus* = *Channallabes apus*, *C. dussumieri*, *C. fuscus*, *C. gariepinus*, *C. macrocephalus*. HOGs at N6: 24,103.
- GENESPACE id crosswalk: Gar 24,313 ids accepted, 0 refused; Mac 23,647 accepted, 0 refused. Of these, 1,029 Gar ids and 1,016 Mac ids are accepted through the character normalisation (`:` and `/` written as `_` by GENESPACE; example `si:ch73-174h16.4`, `il17a/f1`), each with one annotation id and agreeing coordinates {definition}.

### 8.2 States of the copies of the two haplotypes

| haplotype | copies (rows) | with a protein in the HOG run | ASSIGNED | AMBIGUOUS | NOT_FOUND | NOT_TESTABLE (with a protein) | NOT_TESTABLE (no protein) |
|---|---|---|---|---|---|---|---|
| Gar | 32,750 | 24,074 | 22,104 (91.8 %) | 1,767 (7.3 %) | 177 (0.7 %) | 26 (0.1 %) | 8,676 |
| Mac | 31,708 | 22,997 | 21,446 (93.3 %) | 1,125 (4.9 %) | 408 (1.8 %) | 18 (0.1 %) | 8,711 |

Percentages are of the copies with a protein in the HOG run (the testable denominator).

- `AMBIGUOUS`: several copies of the haplotype share the slot (Gar 1,682; Mac 1,081) or the copy has several pangene entries (Gar 85; Mac 44). No copy is ambiguous through a disagreement of the two reference frames in this run.
- `NOT_FOUND`: no HOG at N6 holds the copy (all cases).
- `NOT_TESTABLE` with a protein: the gene is not in the GENESPACE tables.
- `NOT_TESTABLE` without a protein: tRNA (Gar 4,797; Mac 4,414), lncRNA (1,398; 1,185), candidate loci of the catalogue without a gene model (627; 1,062), pseudogenes (556; 407), snRNA, snoRNA, rRNA, other ncRNA, IgH V segments (195; 191) and C regions (41; 31), and protein-coding genes without a protein in the HOG run (287; 773).
- Rows of the other genomes (`copy_correspondence_other_genomes.tsv`): 345,956 copies of the other 15 species (HOG columns only) and the gene models known to GENESPACE only.

### 8.3 Controls

| control | kind | n units | n in one slot | share | expected |
|---|---|---|---|---|---|
| single-copy pairs (root HOG with one protein in each of the 17 species) share one slot | POS- | 9,175 | 9,170 | 0.9995 | high |
| pangene entries permuted among Gar copies | NEG- | 9,175 | 0 | 0 | near 0 |
| HOG labels permuted among Mac copies | NEG- | 9,175 | 0 | 0 | near 0 |
| position taken 1 gene further on the Gar contig | NEG- | 9,175 | 4 | 0.0004 | near 0 |
| position taken 5 genes further | NEG- | 9,175 | 0 | 0 | near 0 |
| position taken 50 genes further | NEG- | 9,175 | 0 | 0 | near 0 |
| crosswalk on Gar gene coordinates moved by 1 Mb | NEG- | 24,313 ids | 0 accepted | 0 | 0 |
| crosswalk on Mac gene coordinates moved by 1 Mb | NEG- | 23,647 ids | 0 accepted | 0 | 0 |
| 20 windows of the miR-430 window size elsewhere in Gar: partners in the Mac miR-430 window | NEG- | 751 one-to-one slots | 0 | 0 | near 0 |
| the same from Mac | NEG- | 512 one-to-one slots | 0 | 0 | near 0 |

- The 18,350 copies of the POS- pairs: 18,348 `ASSIGNED`, 2 `AMBIGUOUS`.
- The six invariants of `CHECKS.tsv` pass.
- Dependence, stated: the POS- pairs are defined by the HOG tables, and GENESPACE used the gene order of the same two annotations; the control shows that the two layers meet on conserved single-copy genes. It is not an independent truth set for multicopy families.

### 8.4 Validation loci

| locus | haplotype | copies | ASSIGNED | AMBIGUOUS | NOT_FOUND | NOT_TESTABLE | HOGs at N6 | slots | slots with one copy on each haplotype |
|---|---|---|---|---|---|---|---|---|---|
| miR-430 window (flanking genes) | Gar | 38 | 31 | 2 | 0 | 5 | 32 | 32 | 29 |
| miR-430 window (flanking genes) | Mac | 41 | 33 | 2 | 1 | 5 | 34 | 34 | 29 |
| hatching enzyme (GFC089) | Gar | 11 | 2 | 9 | 0 | 0 | 4 | 4 | 2 |
| hatching enzyme (GFC089) | Mac | 14 | 2 | 12 | 0 | 0 | 4 | 4 | 2 |
| aerolysin-like (GFC139) | Gar | 7 | 3 | 4 | 0 | 0 | 5 | 5 | 1 |
| aerolysin-like (GFC139) | Mac | 12 | 2 | 10 | 0 | 0 | 3 | 3 | 1 |
| TRIM16-like (GFC007 + GFC008) | Gar | 104 | 53 | 43 | 2 | 6 | 63 | 67 | 15 |
| TRIM16-like (GFC007 + GFC008) | Mac | 81 | 41 | 14 | 12 | 14 | 47 | 47 | 15 |

**miR-430.** The miR-430 genes have no gene model in the annotation (no miRNA biotype in the GFF3), so the array itself is not testable by this module. The window is read through its flanking protein-coding genes. All 29 one-to-one slots of the Gar window `C_gar_LG14:1000000-2600000` have their Mac copy inside `C_mac_LG27:28200000-29400000`, and the reverse; no partner lies on another chromosome. The gene order is reversed between the two haplotypes (Spearman rho = -1.00 on 29 pairs), as the earlier SUNK analysis reported. The 5 `NOT_TESTABLE` copies per haplotype are lncRNA genes, a pseudogene, protein-coding genes without a protein in the HOG run and one candidate locus.

**Hatching enzyme.** The copies fall in 4 HOGs at N6 and 4 slots on each haplotype. One slot (`N6.HOG0001302|Gar.pg2312`) holds 7 Gar copies and 10 Mac copies (one HOG, one syntenic position): these copies are `AMBIGUOUS` inside a known slot. Copies of the 4 HOGs per clariid proteome: *C. gariepinus* 11, *C. macrocephalus* 14, *C. fuscus* 10; *C. apus* 11 and *C. dussumieri* 11 are projections of the *C. gariepinus* proteome and cannot be read as counts.

**Aerolysin-like.** 7 Gar copies in 5 slots and 12 Mac copies in 3 slots. One slot (`N6.HOG0002021|Gar.pg193`) holds 2 Gar copies and 10 Mac copies. One slot has one copy on each haplotype (Gar LG16, Mac LG10). Copies of the 5 HOGs: *C. gariepinus* 7, *C. macrocephalus* 12, *C. fuscus* 10; the two projected proteomes 7 each (not readable as counts).

**TRIM16-like.** 104 Gar and 81 Mac copies in 74 HOGs at N6. 15 slots have one copy on each haplotype; their partners lie on 8 chromosome pairs (6 on Gar LG02 / Mac LG08, 3 on Gar LG16 / Mac LG10). For Mac, 26 of 81 copies (32 %) have no slot: 14 genes have no protein in the HOG run and 12 copies are in no HOG at N6. This is above the 30 % line of the UNEXPLAINED-30 rule; both causes are named per copy, and neither was investigated further in this lane (recovery route: targeted protein search, plan phase P6).

The family loci are selected by catalogue label over the whole haplotype, not by one physical cluster. Cluster ids are in the column `cluster_ids` for narrower selections.

### 8.5 What is not concluded

- No statement on gain, loss or direction for any family.
- A slot with copies on one haplotype only means that no copy of the other haplotype was found in that slot by these two layers.
- The numbers of *C. apus*, *C. dussumieri*, *P. lineatus* and *T. rosablanca* follow their source proteomes.
