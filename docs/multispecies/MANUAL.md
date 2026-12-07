# MANUAL: HOGweave multispecies module

Module `multispecies` 0.1.0.dev0, 8 Dec 2026. Python 3.11, standard library only.

## 1. What it does

It links every gene copy of the two fClaHyb haplotypes, and of the other species of the panel, to a cross-species group:

`copy -> HOG at the focus node -> syntenic position -> copy slot`

It reads tables that exist already:
- the N-level HOG tables of an OrthoFinder run (one table per species-tree node);
- the pangene tables of a GENESPACE run;
- the GFF3 of each configured genome;
- optionally the HOGweave copy table (family labels and clusters).

It starts neither OrthoFinder nor GENESPACE. It needs no WSL.

## 2. Run it

All commands run from the folder that holds `multispecies/`.

```text
python -m multispecies build --config config/fclahyb_17sp.json --controls --validate
python -m multispecies query --db <out>/correspondence.sqlite --gene LOC128520615 --partners
python -m multispecies export --db <out>/correspondence.sqlite --out <out>/export --genomes Gar,Mac
python -m multispecies annotate-variants --db <out>/correspondence.sqlite --variants cohort.bim
       --out <out>/variant_sets --genomes Gar
```

Inside HOGweave the same commands are `hogweave multispecies <command>`.

| command | what it writes | maturity |
|---|---|---|
| `build` | the correspondence tables, the sqlite index, checks; with `--controls` and `--validate` the validation tables | [TESTED] |
| `query` | rows for a gene id, an interval or a BED file, with partners on request | [TESTED] |
| `export` | contract tables, feature annotation table, interval set files | [TESTED] |
| `annotate-variants` | variant to copy / HOG / slot, and set files for REGENIE, SAIGE-GENE, GCTA / PLINK | [EXPERIMENTAL] |

Every command prints its maturity label. A step labelled [METHOD NOT YET CORRECT] also prints a warning; no step has this label today.

### Memory and time

- `build` waits until 1.2 GB of memory is free (`--min-free-gb`), then starts.
- It holds about 0.6 GB. On a machine that is paging, the build is slow: start it when other heavy jobs are idle.
- Outputs are written to `<name>.part` and renamed at the end. If `.part` files are left after a stop, delete them and run again.

## 3. The configuration file

A JSON file names every input. The code holds no project path.

| key | meaning |
|---|---|
| `species_tree` | OrthoFinder `species_tree_label.newick` (internal nodes labelled) |
| `hog_dir` | folder with the HOG tables `N0`, `N1`, ... (with or without `.tsv`) |
| `focus_species` | two or more species; their MRCA is the focus node |
| `expected_focus_node` | the label you expect; the build stops if the MRCA has another label |
| `id_map`, `id_map_columns` | the list of every protein of the HOG run: species, protein id, transcript id, set |
| `species_table` | annotation source and projection flag per proteome (optional) |
| `genomes` | one entry per genome with a GFF3: `species`, `haplotype`, `assembly`, `phase_status`, `gff3`, `genespace_genome`, `genespace_prefix` |
| `genespace` | `pangenes_dir`, `reference` (frame of the slots), `alt_reference` (second frame, for the agreement check) |
| `catalogue_copies` | HOGweave `tables/copies.tsv` (optional) |
| `validation_loci` | loci for `--validate`: catalogue labels or intervals, with expected partner intervals |
| `out_dir` | output folder |

## 4. How a slot is made

1. **Focus node.** The MRCA of the focus species in the tree that is read. For fClaHyb: N6, the five clariids.
2. **HOG.** Each protein of the HOG run is looked up in the HOG table of every node above its species. The HOG at the focus node is the orthology group of the copy at that ancestor.
3. **GENESPACE id crosswalk.** A GENESPACE id is accepted when, without its genome prefix, it names one gene of the GFF3 and the coordinates agree (exact, or reciprocal overlap of at least 0.9 on the same contig). Every other id is refused and listed with the reason.
4. **Syntenic position.** The pangene entry of the copy in the reference frame, with its interpolated chromosome and gene order.
5. **Slot.** One HOG at the focus node at one pangene entry. Id: `<HOG id>|<reference genome>.pg<pangene id>`.
6. **State.** See the next section.

A slot is a correspondence candidate. It is not a HOG scheme and it is never used as one. The module states no gain and no loss: when a genome has no copy in a slot, the reason says "no copy of <genome> found in the slot".

## 5. States and how to read them

| state | read it as |
|---|---|
| `ASSIGNED` | this copy is the only copy of its genome in its slot. If the other haplotype also has one copy there, the two copies are one-to-one correspondence candidates. |
| `AMBIGUOUS` | the slot is known, the copy inside it is not: several copies of the genome share the slot (a tandem array is the usual case), or the copy has several pangene entries, or the two reference frames give different slot members. |
| `NOT_FOUND` | the copy has a protein and an accepted GENESPACE id, and one layer has no entry: no HOG at the focus node, or no pangene entry in the reference frame. |
| `NOT_TESTABLE` | the copy cannot be tested: no protein in the HOG run (non-coding genes, candidate loci without a gene model), genome not in the GENESPACE run, or GENESPACE id refused. |

An `AMBIGUOUS` copy with a `slot_id` still belongs to that slot as a group. Use the slot for group-level tests (burden, set tests). Use only `ASSIGNED` copies for copy-to-copy statements.

## 6. Queries

```text
python -m multispecies query --db <sqlite> --gene LOC128520615 --partners
python -m multispecies query --db <sqlite> --region C_gar_LG14:1000000-2600000 --genome Gar
python -m multispecies query --db <sqlite> --bed intervals.bed --partners --out hits.tsv
```

- `--gene` takes a gene id, a copy id, a protein id of the HOG run or a GENESPACE id.
- `--region` and `--bed` are 0-based half-open. `--contained` keeps only copies inside the interval.
- `--partners` lists the copies of the same slot, then of the same HOG at the focus node, then of the same pangene entry.
- `--full` prints every column.

From Python: `multispecies.query.Correspondence` (`by_gene`, `by_interval`, `partners`, `state_counts`).

## 7. Exports for GWAS and QTL work

`export` writes the feature annotation table and the set files; `annotate-variants` turns a variant list into set files of the association tools. See `INTERFACE.md`, section 7, for every file.

Typical use for a cohort called on the Gar frame:

```text
python -m multispecies export --db <sqlite> --out <out>/export --genomes Gar,Mac
python -m multispecies annotate-variants --db <sqlite> --variants cohort.bim
       --out <out>/variant_sets --genomes Gar --flank 2000
regenie --step 2 ... --anno-file hog.regenie.anno-file.txt --set-list hog.regenie.set-list.txt
       --mask-def hog.regenie.mask-def.txt
```

A signal on a HOG set or a slot set then names a cross-species group: `hog_focus.tsv` gives its copies in each of the 17 species, and `slots.tsv` gives its copies on the two haplotypes and the pangene members in the GENESPACE outgroups.

## 8. Checks, controls and validation

- `CHECKS.tsv`: six invariants of every build (for example: a copy without a protein never has a slot). The build returns exit code 1 if one fails.
- `validation/CONTROLS.tsv` (`--controls`): a POS- control (pairs of one copy per haplotype from root HOGs that hold one protein of every species) and NEG- controls (pangene entries permuted, HOG labels permuted, position taken 1, 5 and 50 genes further, crosswalk on coordinates moved by 1 Mb, windows of the locus size elsewhere in the genome). The seed is in the table.
- `validation/LOCI.tsv` and `LOCI_species_counts.tsv` (`--validate`): per locus of the configuration, the states, slots and partner positions, and the copies of each species of the focus clade in the HOGs of the locus.

## 9. Limits to keep in mind

- Slots exist only for genomes in the GENESPACE run and crosswalked to the HOG run: the two fClaHyb haplotypes today.
- Four proteomes of the panel are projections of another species' proteome (*C. dussumieri*, *C. apus*, *P. lineatus*, *T. rosablanca*). Their copy numbers follow the source proteome and cannot be read as counts.
- The GENESPACE outgroups of the W32 run carry projected gene models with their own ids. They appear as pangene partners with coordinates, without HOG columns.
- Genes without a protein in the HOG run (miR-430, tRNA, V and C segments of IgH) are `NOT_TESTABLE` here.
- HOG ids belong to the OrthoFinder rerun of 1 Dec 2026. The orthogroup ids of the HOGweave catalogue come from the run of 29 Oct 2026 and are a different numbering.

## 10. Tests

```text
python -B -W error -m unittest discover -s tests/multispecies -v
```

37 tests on a planted fixture: every state has a planted case with a known answer, and the query, export, set-file, control and maturity code are tested on it.
