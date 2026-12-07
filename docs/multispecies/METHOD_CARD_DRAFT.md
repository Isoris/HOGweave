# METHOD CARD DRAFT: HOGweave multispecies module 0.1.0.dev0 (lane WL68, 8 Dec 2026)

For WL95 to place in `F:\data\_METHODS_REGISTRY`. One method, one block. No M number is proposed here.

## Per-copy correspondence across species and haplotypes (HOG at the clariid ancestor x syntenic position)

- **Status:** provisional. Tests and controls pass (below). No independent verifier has tried to defeat it yet; the run is labelled CHECK, not a run of record.
- **Maturity:** [TESTED] for `build`, `query`, `export` and their tables; [EXPERIMENTAL] for `annotate-variants`, the PLINK / REGENIE / SAIGE-GENE / GCTA set files, the two-frame agreement, the partners in the GENESPACE outgroups and the validation locus tables. Nothing is [METHOD NOT YET CORRECT]. Table: `multispecies/maturity.py`, `MATURITY.tsv` in each output folder.
- **Answers:** for a gene copy on one fClaHyb haplotype, which orthology group does it belong to at the ancestor of the clariids, where does it lie in the shared gene order, and which copies of the other haplotype and of the other species correspond to it?
- **Unit of output:** copy (one gene of one genome); HOG at node N6; copy slot (one HOG at N6 at one GENESPACE pangene entry).
- **Code:** `D:\_WL_multispecies_haplotype_correspondence_2026-12-07\hogweave_multispecies\` (local git; package `multispecies/`: `tree.py`, `hogs.py`, `genespace.py`, `engine.py`, `query.py`, `exports.py`, `controls.py`, `maturity.py`, `cli.py`). To be merged into `F:\data\HOGweave` by WL88 (`MERGE_NOTE_for_WL88.md`). Commit: see `git log` of that folder.
- **Version:** `multispecies 0.1.0.dev0 (2026-12-08)`. This is not a HOGweave version label.
- **Outputs:** `E:\_WL68_work\out_fclahyb_17sp\` (`copy_correspondence.tsv`, `copy_correspondence_other_genomes.tsv`, `correspondence.sqlite`, `slots.tsv`, `hog_focus.tsv`, `CHECKS.tsv`, `validation\`, `export\`, `MANIFEST.tsv`, `run_info.json` with the md5 of every table).
- **How it works:**
  1. The focus node is the MRCA of *C. gariepinus* and *C. macrocephalus* in the OrthoFinder species tree (N6 in the rerun of 1 Dec 2026; checked at every run).
  2. Each protein is looked up in the HOG table of every node above its species; the HOG at N6 is kept as the group of the copy.
  3. GENESPACE ids are crosswalked to the annotation ids by id and coordinates (decision AD015); ids changed by GENESPACE (`:` and `/` written as `_`) are accepted only through the same replacement, when one annotation id fits and the coordinates agree.
  4. The pangene entry of the copy in the Gar reference frame gives the syntenic position; the Mac frame is read as a second view.
  5. Slot = HOG at N6 x pangene entry. State per copy: `ASSIGNED`, `AMBIGUOUS`, `NOT_FOUND` or `NOT_TESTABLE`, with a reason.
- **Parameters:** reciprocal overlap for the crosswalk 0.9; reference frame fClaHybGar, second frame fClaHybMac; seed of the permutation controls 20261208. Configuration: `config/fclahyb_17sp.json`.
- **Inputs:** OrthoFinder 2.5.5 rerun of 1 Dec 2026, 17 species, HOG tables N0 to N15 (`D:\_WL_orthofinder_17sp_rerun_2026-12-01\galaxy_of17_v255\`); GENESPACE 1.3.1 run W32, 5 genomes, pangenes (`D:\worklines_2026-11-27\W32\genespace_run\pangenes\`); LiftOn GFF3 of fClaHyb v1.0.2 Gar and Mac; HOGweave copy table of the run of record of 3 Dec 2026 (family labels, clusters). No new GENESPACE or OrthoFinder run.
- **Tests:** `python -B -W error -m unittest discover -s tests/multispecies` -> 38 passed (8 Dec 2026). Planted fixture: 21 planted copies, one known state each (one-to-one pair, tandem pair, no copy on the other haplotype, one HOG at two positions, two pangene entries, no HOG, no protein, refused id, no entry in the reference frame, frames in disagreement, species outside the GENESPACE run, species outside the clade, GENESPACE-only gene model).
- **Controls (real run, 8 Dec 2026):**
  - POS-: 9,175 pairs (Gar copy, Mac copy) from root HOGs with one protein in each of the 17 species; 9,170 share one slot (0.9995).
  - NEG-: pangene entries permuted among Gar copies 0 / 9,175; HOG labels permuted among Mac copies 0 / 9,175; position taken 1, 5, 50 genes further 4, 0, 0 / 9,175; crosswalk on coordinates moved by 1 Mb accepts 0 of 24,313 (Gar) and 0 of 23,647 (Mac) ids; 20 windows of the miR-430 window size elsewhere: 0 of 751 (Gar) and 0 of 512 (Mac) one-to-one partners in the expected window.
  - Invariants: 6 of 6 pass (`CHECKS.tsv`).
- **Validation loci:** miR-430 window: 29 one-to-one flank slots, all partners in the expected window of the other haplotype, order reversed (rho = -1.00). Hatching enzyme, aerolysin-like, TRIM16-like: states and slots in `SPEC.md`, section 8.4.
- **Evidence:** `E:\_WL68_work\logs\build_fclahyb_17sp_2026-12-08.log`; `E:\_WL68_work\out_fclahyb_17sp\validation\CONTROLS.tsv`, `LOCI.tsv`, `LOCI_species_counts.tsv`; `SPEC.md` section 8.
- **Limits:**
  - Slots exist for the two fClaHyb haplotypes only; the other 15 species carry HOG columns, and the GENESPACE outgroups carry pangene columns.
  - Four panel proteomes are projections of another species' proteome: their copy numbers are not readable as counts.
  - Genes without a protein in the HOG run are `NOT_TESTABLE` (miR-430, tRNA, IgH V and C segments).
  - The POS- control shares its inputs with the method (same HOG tables, same annotations); it is not an independent truth set for multicopy families.
  - In tandem arrays most copies are `AMBIGUOUS` inside a known slot: the method gives the group, not the one-to-one copy.
- **Not concluded:** gain, loss or direction of any copy-number difference; orthology of a single copy pair inside an array.
- **Open before promotion:** an independent verify-defeat round; a crosswalk of the GENESPACE outgroup gene models; the author's decision on the version label and on the name and status of the slot layer.
