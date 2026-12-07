# INTERFACE: HOGweave multispecies module

Module `multispecies` 0.1.0.dev0 (8 Dec 2026). This is the version of the module only. It is not a HOGweave version label.
Contract: weave-contract 0.1.0 (`F:\data\WeaveSuite\weavesuite\contract.py`).

## 1. What the module gives to the ecosystem

One table links every gene copy to a cross-species group:

`copy -> gene -> HOG at the focus node (N6) -> copy slot`

- **Copy**: one gene of one genome. For fClaHyb it is one physical gene copy on one haplotype: `Gar:LOC128520615`.
- **HOG at the focus node**: the OrthoFinder hierarchical orthogroup at the ancestor of the focus species. For fClaHyb the focus node is N6, the ancestor of the five clariids of the panel. The node is found as the MRCA of *C. gariepinus* and *C. macrocephalus* in the tree that is read.
- **Copy slot**: one HOG at the focus node at one syntenic position (one GENESPACE pangene entry of the reference frame). It is a correspondence candidate (evidence kind `lineage_proposal`). It is not a HOG scheme, and it says nothing on gain or loss.

A per-fish signal on a copy (variant, k-mer dosage, expression) reaches the HOG and the slot through the links, and so reaches the other species.

## 2. Identifiers

| level (contract) | feature id | example |
|---|---|---|
| `copy` | `copy:<genome>:<gene id>` | `copy:Gar:LOC128520615` |
| `gene` | `gene:<gene id>` | `gene:LOC128520615` |
| `hog` | `hog:<node>.<HOG id>` | `hog:N6.HOG0000003` |
| `copy_slot` | `copy_slot:<node>.<HOG id>|<reference genome>.pg<pangene id>` | `copy_slot:N6.HOG0000003|Gar.pg1234` |
| `variant` | `variant:<contig>:<POS 1-based>:<REF>:<ALT>` | `variant:C_gar_LG01:4787500:A:G` |

- The id prefix is the level name (contract decision D1).
- Genome keys are alphanumeric. Configured genomes keep their key (`Gar`, `Mac`). Other species of the HOG run use the prefix of their protein ids (`Cfusc`, `Ipunc`). Gene models known to GENESPACE only use `gs<genome>` (`gsCfuscus`).
- HOG ids and pangene ids belong to one run each. The run is named in the provenance line of every table. HOG ids of the 1-Dec rerun and orthogroup ids of the 29-Oct run are different numbering systems {data version}; the catalogue orthogroup is kept in its own column (`orthogroup_catalogue`).

## 3. Coordinates

All tables: 0-based half-open `[start0, end)` on the contig names of the assembly. Two target formats define their own base, and each file says so:
- `sets/<level>.plink_make_set.txt`: 1-based closed (PLINK `--make-set`).
- variant positions: POS 1-based, as in the variant file.

## 4. States

Per copy, for the slot:

| state | meaning |
|---|---|
| `ASSIGNED` | one HOG at the focus node, one pangene entry, and the copy is the only copy of its genome in the slot |
| `AMBIGUOUS` | several copies of the genome share the slot, or the copy has several entries, or the two reference frames disagree |
| `NOT_FOUND` | the copy was tested and one layer has no entry for it |
| `NOT_TESTABLE` | a layer cannot be read for this copy (no protein, genome not in the GENESPACE run, id refused by the crosswalk) |

Every row has a `reason`. A copy without a slot is never written as 0 and never enters a slot set. "Not found" is never "absent".

## 5. Tables written by `build`

Folder: `out_dir` of the configuration (fClaHyb: `E:\_WL68_work\out_fclahyb_17sp`).

| file | one row per | use |
|---|---|---|
| `copy_correspondence.tsv` | copy of the configured genomes (Gar, Mac) | the per-copy table of the assembly; this is the table WeaveSuite reads |
| `copy_correspondence_other_genomes.tsv` | copy of the other 15 species of the HOG run, and gene model known to GENESPACE only | same columns; HOG columns only, or pangene columns only |
| `correspondence.sqlite` | copy | both tables with indexes, for queries by gene id and by interval |
| `slots.tsv` | slot | members, occupancy per genome, pangene members of other genomes |
| `hog_focus.tsv` | HOG at the focus node | copies per species, parent HOGs at the nodes above, copies of species outside the clade |
| `genespace_crosswalk_rejected.tsv` | refused GENESPACE id | reason of the refusal |
| `proteins_without_gene.tsv` | protein of the HOG run without a gene in the GFF3 | audit |
| `CHECKS.tsv` | invariant | pass / FAIL |
| `validation/CONTROLS.tsv`, `LOCI.tsv`, `LOCI_species_counts.tsv` | control / locus | POS- / NEG- controls and the validation loci |
| `run_info.json` | run | inputs, counts, md5 of the outputs |
| `MANIFEST.tsv`, `MATURITY.tsv` | file / item | maturity label and md5 of every file; label of every step, export and feature |

Main columns of `copy_correspondence.tsv`:
`copy_id, genome, species, assembly, haplotype, phase_status, gene_id, protein_id, contig, start0, end, strand, hog_focus, hog_path, pg_ref_id, syn_ref_chr, syn_ref_ord, pg_alt_id, slot_id, slot_occupancy, state, reason, family_labels, cluster_ids, orthogroup_catalogue, evidence_kind`.
- `hog_path`: the HOG at every node from the root to the species (`N0.HOG…|N1.HOG…|…`; `<node>.none` = not found at that node).
- A cell that starts with `none` or `not ` holds words, not an id.

## 6. Queries (for other lanes; first consumer: the SD lane)

Python:

```python
from multispecies.query import Correspondence
q = Correspondence("E:/_WL68_work/out_fclahyb_17sp/correspondence.sqlite")
q.by_gene("LOC128520615")                      # gene id, copy id, protein id or GENESPACE id
q.by_interval("C_gar_LG01", 4787405, 4967032)  # 0-based half-open; copies that overlap
q.partners("Gar:LOC128520615")                 # [(relation, row)]: self, same_slot, same_hog_focus, same_pangene
```

Command line:

```text
python -m multispecies query --db <correspondence.sqlite> --gene LOC128520615 --partners
python -m multispecies query --db <correspondence.sqlite> --region C_gar_LG01:4787405-4967032 --partners
python -m multispecies query --db <correspondence.sqlite> --bed sd_pair_ends.bed --partners --out anchors.tsv
```

- `--bed`: one interval per line (BED, 0-based half-open); column 4 names the interval and comes back in the column `query_interval`. An interval without a copy gives one row with state `NOT_FOUND`.
- `--partners` adds, for each copy, the copies of the same slot, of the same HOG at the focus node, and of the same pangene entry. Each partner appears once, under the closest relation.
- Partners of the genomes `gsCdussumieri`, `gsCfuscus` and `gsHfossilis` carry coordinates on the outgroup assemblies of the GENESPACE run. They come from the pangene entry only (relation `same_pangene`).

## 7. EXPORTS

`python -m multispecies export --db <sqlite> --out <folder> --genomes Gar,Mac [--family GFC089]`

| file | content |
|---|---|
| `features.tsv` | contract FEATURE columns: copies (with interval), genes, HOGs, slots |
| `links.tsv` | contract LINK columns: `copy_of_gene`, `copy_in_hog`, `copy_in_slot`, `slot_of_hog` |
| `crosswalk.tsv` | contract CROSSWALK columns: copy to GENESPACE id, copy to protein id of the HOG run |
| `copy_slots_interface.tsv` | a short table for declared-table adapters: `copy_id, contig, start0, end, strand, hog_id, copy_slot_id, species_id, assembly_id, haplotype_id, phase_status, slot_state, slot_reason, gene_id, hog_node, family, cluster`; base 0-based half-open; `hog_id` and `copy_slot_id` hold an id or the word `none` |
| `feature_annotation.tsv` | the feature annotation table: copy to gene, orthogroup, HOG, slot, state, reason, family, cluster, syntenic position |
| `sets/<level>.members.tsv` | set to member copies with intervals; levels `copy`, `hog`, `copy_slot` |
| `sets/<level>.intervals.bed` | BED: contig, start, end, set id, copy id |
| `sets/<level>.plink_make_set.txt` | ranges for `plink --make-set` (1-based closed) |

Variant-level set files, from any variant list (`.bim`, VCF, or a `CHROM POS ID REF ALT` table):

`python -m multispecies annotate-variants --db <sqlite> --variants cohort.bim --out <folder> --genomes Gar [--flank 2000]`

| file | target |
|---|---|
| `variant_to_feature.tsv` | long table: variant id (contract), native id, contig, POS, feature id, level |
| `<level>.regenie.anno-file.txt`, `.set-list.txt`, `.mask-def.txt` | REGENIE `--anno-file`, `--set-list`, `--mask-def` |
| `<level>.saige.group.txt` | SAIGE-GENE group file (`var` and `anno` lines) |
| `<level>.gcta_plink.set` | GCTA / PLINK `--set` file (set name, variant ids, `END`) |

- The variant ids in the set files are the ids of the input file, so they match the genotype files.
- A set that lies on two contigs is written once per contig in the REGENIE and SAIGE files (`<set>@<contig>`), because these tools test one chromosome at a time.
- Population reads of the cohort are aligned to the Gar frame. Give `--genomes Gar` for cohort variants. Mac copies reach the same HOG and slot sets through the links, not through cohort variants.

### Slot links of AMBIGUOUS copies

An `AMBIGUOUS` copy can carry a `slot_id`: the slot is known as a group, the one-to-one copy inside it is not. `links.tsv` of this module links such a copy to its slot and writes the state in the `evidence` column (`lineage_proposal; state AMBIGUOUS`). The WeaveSuite adapter (`weavesuite/adapters/multispecies.py`) links only `ASSIGNED` copies. Both are valid readings: use the wider one for set tests on a slot, and the narrower one for copy-to-copy statements.

## 8. Maturity labels

Every step, export and feature has one label ([TESTED], [EXPERIMENTAL], [METHOD NOT YET CORRECT]) in `multispecies/maturity.py`. It is machine-readable in four places: the `maturity` field of the `#weave-provenance:` line, a `# maturity:` header line of each table, the `maturity` column of `MANIFEST.tsv`, and `MATURITY.tsv`. The command line prints the label of each step and warns on stderr for [METHOD NOT YET CORRECT]. Today: `build`, `query`, `export` and their tables are [TESTED]; `annotate-variants`, the PLINK / REGENIE / SAIGE-GENE / GCTA files, the two-frame agreement, the outgroup partners and the validation locus tables are [EXPERIMENTAL]; nothing is [METHOD NOT YET CORRECT].

## 9. What this module does not give

- No per-fish values. It gives feature groups and set files. Per-fish values come from the tools that count or call (KWeave, BroodLink, variant callers) and join here by `copy` id or by variant.
- No domain level. Domain intervals come from InterProScan through WeaveSuite and link to the same `copy` ids.
- No slot for the genomes outside the GENESPACE run (12 of the 17 species): their copies carry HOG columns only.
- No HOG columns for the gene models that only GENESPACE knows (projection models of *C. dussumieri*, *C. fuscus*, *H. fossilis* in the W32 run): their ids are not crosswalked to the 17-species run yet.

## 10. Entry points for the integration (`weave run` / `weave export`)

- `multispecies.cli.main(argv)`: `build`, `query`, `export`, `annotate-variants`.
- `multispecies.cli.add_subparser(subparsers)`: adds `multispecies` under a `hogweave` parser.
- `multispecies.engine.Build(cfg).run().write(out_dir)`; `multispecies.exports.export(...)`; `multispecies.exports.annotate_variants(...)`; `multispecies.query.Correspondence(db)`.
- Standard library only. Python 3.11.
