## HOGweave multispecies module: per-copy correspondence across species and haplotypes

Module `multispecies` 0.1.0.dev0 (8 Dec 2026), lane WL68. Code: `D:\_WL_multispecies_haplotype_correspondence_2026-12-07\hogweave_multispecies\` (local git; to be merged into HOGweave by WL88, see `MERGE_NOTE_for_WL88.md`). Full documents in that folder: `SPEC.md`, `MANUAL.md` (+ PDF), `INTERFACE.md`.

**Purpose.** The module links every gene copy to a cross-species group, so that a per-fish signal on a copy of a hatchery fish can be read in the other catfish species. The chain is `copy -> gene -> HOG at the ancestor of the clariids (node N6) -> copy slot`. A copy slot is one HOG at N6 at one syntenic position; it is a correspondence candidate, not a HOG scheme, and it states no gain or loss. The module runs neither OrthoFinder nor GENESPACE: it reads their tables.

**Inputs.**

| Input | From | Format |
|---|---|---|
| HOG tables of every species-tree node, labelled species tree | OrthoFinder (17 species, rerun of 1 Dec 2026) | `N0` … `N15` tables, Newick |
| Protein list with transcript ids and projection flag | panel annotation folder | `ID_MAP.tsv`, `SPECIES.tsv` |
| Gene models of each haplotype | annotation (LiftOn) | GFF3 |
| Pangene tables of two reference frames | GENESPACE (5 genomes, run W32) | `*_pangenes.txt.gz` |
| Copy table: family labels, clusters (optional) | HOGweave | `tables/copies.tsv` (1-based closed) |
| Variant list (for the set files) | variant callers | `.bim`, VCF or TSV |

**Outputs.**

| Output | Content |
|---|---|
| `copy_correspondence.tsv`, `correspondence.sqlite` | one row per copy of every genome: HOG at N6 and along the species-tree path, pangene entry, syntenic position, slot, state, reason |
| `slots.tsv` | one row per slot: member copies, copies per haplotype, pangene members in the GENESPACE outgroups |
| `hog_focus.tsv` | one row per HOG at N6: copies per species, parent HOGs at N3, N2, N1, N0, copies of the species outside the clade |
| `features.tsv`, `links.tsv`, `crosswalk.tsv` | contract tables (levels `copy`, `gene`, `hog`, `copy_slot`) |
| `feature_annotation.tsv` | copy to gene, orthogroup, HOG, slot, state, family, cluster |
| `sets/` and variant set files | interval sets (BED, PLINK `--make-set`) and variant sets for REGENIE, SAIGE-GENE, GCTA / PLINK at the levels copy, HOG and slot |
| `CHECKS.tsv`, `validation/` | invariants, POS- / NEG- controls, validation loci |
| `MANIFEST.tsv`, `MATURITY.tsv` | every file with its maturity label and md5 |

**Identifiers and coordinates.** Contract ids: `copy:<genome>:<gene id>`, `gene:<gene id>`, `hog:N6.HOG<n>`, `copy_slot:N6.HOG<n>|Gar.pg<n>`. All tables are 0-based half-open. The PLINK range file is 1-based closed and says so.

**States.** Each copy has one state for its slot, with a reason: `ASSIGNED` (the only copy of its haplotype in the slot), `AMBIGUOUS` (several copies share the slot, or the entries disagree), `NOT_FOUND` (tested, one layer has no entry), `NOT_TESTABLE` (no protein, genome outside the GENESPACE run, or id refused). A copy without a slot is never written as 0 and never enters a slot set. "Not found" is never "absent".

**Link to the other tools.**
- HOGweave gives the `copy` ids, the family labels and the clusters; this module adds the `hog` and `copy_slot` levels above the copy.
- KWeave, BroodLink and the variant callers give per-fish values on copies and variants; the links of this module carry them to the HOG and the slot.
- ArchWeave and the SD pipeline can ask for the copies in an interval and their partners in the other haplotype and in the GENESPACE outgroups (`query --bed … --partners`).
- WeaveSuite reads `copy_correspondence.tsv` through its adapter `weavesuite/adapters/multispecies.py`.

**Commands.** `hogweave multispecies build | query | export | annotate-variants` (standalone: `python -m multispecies …`).

**Maturity.**

| Item | Label | Basis |
|---|---|---|
| `build`: HOG at N6 and along the path, id crosswalk, slot and states | [TESTED] | planted fixture with a known answer for every state; POS- and NEG- controls on the real run |
| `query` by gene id, interval, partners | [TESTED] | fixture tests, half-open interval edges |
| `export`: contract tables, feature annotation, interval sets | [TESTED] | fixture tests; columns and ids compared with the contract |
| PLINK range file; `annotate-variants` and the REGENIE, SAIGE-GENE, GCTA / PLINK set files | [EXPERIMENTAL] | file forms tested on the fixture; not yet read by the target tools |
| Agreement of the two reference frames | [EXPERIMENTAL] | one planted case; no independent answer on real data |
| Partners in the GENESPACE outgroups (projected gene models) | [EXPERIMENTAL] | pangene membership only; ids not crosswalked to the 17-species run |
| Validation locus tables | [EXPERIMENTAL] | descriptive counts; only the miR-430 flank test has an expected answer |

No item is [METHOD NOT YET CORRECT].

**Validation (run of 8 Dec 2026, fClaHyb v1.0.2).** See `SPEC.md`, section 8, for the numbers: POS- control on 9,175 single-copy pairs, six NEG- controls, and the four validation loci (miR-430 flanks, hatching enzyme, aerolysin-like, TRIM16-like).

**Limits.** Slots exist for the two fClaHyb haplotypes only. The 12 species outside the GENESPACE run carry HOG columns only. Four panel proteomes are projections of another species' proteome, so their copy numbers cannot be read as counts. Genes without a protein in the HOG run (miR-430, tRNA, IgH V and C segments) are `NOT_TESTABLE`.
