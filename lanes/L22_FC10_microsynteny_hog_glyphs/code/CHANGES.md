# fc10: changes (file started by lane L58; earlier rounds are described in the receipts of lane L22)

## fc10 0.3.1 (2026-12-01, lane L58: the family is a parameter)
- `fc10\config.py`: families registered in the L08 family registry (`L08 code\families\<ID>.family.json`, read through
  `gfcgraph.families`) are accepted without a code edit. `FAMILY_NAME`, `FAMILY_SHORT`, `LEGACY_KEYWORDS` keep their literal values
  for TRIM, CTL and SYN; a registered family that is not in them is added from its definition (`names`). New: `REGISTRY`,
  `FAMILIES` (families of a run without `--family`: TRIM, CTL), `ALL_FAMILIES` (ids accepted by `--family`), `CANDIDATE_LEGACY`,
  `LEGACY_TAG`, `FAMILY_FOLDER_KEYS`. `paths(fam)`: the five L08 inputs (catalogue, nodes, position edges, leaf map, assignment
  root) are taken from the folders of the family (TRIM / CTL: the same paths as before).
- `fc10_microsynteny.py`: `FAMILIES` and `CANDIDATE_LEGACY` come from `fc10.config`; `--family` accepts every registered id.
- Not changed: `fc10_fig3c.py` (Fig. 3C is the TRIM16-like figure; it names TRIM on purpose), `fc10\data.py`, `ms.py`, `render.py`.
- No output of TRIM / CTL changes (test `L08 code\tests\test_families.py :: TestReaders`: names, keywords and every path equal to
  the file as it was, `fc10\config.py_before_L58`).
- If the L08 registry cannot be read, a NOTE is printed and only the literal families are known.
