"""Maturity labels (author rule, 8 Dec 2026): every step, export and documented feature carries exactly one label.

[TESTED]                 tests pass and a known-answer or POS- / NEG- control passes
[EXPERIMENTAL]           runs, not validated against an independent answer
[METHOD NOT YET CORRECT] known or suspected wrong method; a warning is printed at run time

Machine-readable: `maturity` in the provenance line and a `# maturity:` header line of every table, a `maturity` column in
MANIFEST.tsv, and MATURITY.tsv (this table) in every output folder."""
import sys

TESTED, EXPERIMENTAL, NOT_CORRECT = "[TESTED]", "[EXPERIMENTAL]", "[METHOD NOT YET CORRECT]"
LABELS = (TESTED, EXPERIMENTAL, NOT_CORRECT)

# item -> (kind, label, basis)
TABLE = {
    "build": ("step", TESTED, "planted fixture (every state has a known answer) + POS- / NEG- controls on the real run"),
    "query": ("step", TESTED, "fixture tests of gene, interval (half-open edges) and partner queries"),
    "export": ("step", TESTED, "fixture tests; columns and id forms compared with weave-contract 0.1.0"),
    "annotate-variants": ("step", EXPERIMENTAL, "fixture tests of the file forms; not yet read by REGENIE, SAIGE-GENE, GCTA or PLINK"),
    "copy_correspondence.tsv": ("export", TESTED, "fixture states; POS- single-copy HOG pairs and NEG- permutations on the real run"),
    "copy_correspondence_other_genomes.tsv": ("export", TESTED, "fixture: HOG columns of the species without a GENESPACE genome; state NOT_TESTABLE for the slot"),
    "correspondence.sqlite": ("export", TESTED, "rows of the two copy tables; query tests"),
    "slots.tsv": ("export", TESTED, "fixture known answers; invariants in CHECKS.tsv"),
    "hog_focus.tsv": ("export", TESTED, "fixture known answers for members, parent HOGs and counts of species outside the clade"),
    "genespace_crosswalk_rejected.tsv": ("export", TESTED, "fixture: planted coordinate mismatch refused; NEG- coordinate shift accepts nothing"),
    "proteins_without_gene.tsv": ("export", TESTED, "audit list; fixture"),
    "hog_table_problems.tsv": ("export", TESTED, "audit list; fixture"),
    "CHECKS.tsv": ("export", TESTED, "invariants of the build"),
    "validation/CONTROLS.tsv": ("export", TESTED, "fixture known answers for the control code"),
    "validation/LOCI.tsv": ("export", EXPERIMENTAL, "descriptive per-locus counts; only the miR-430 flank test has an expected answer"),
    "validation/LOCI_species_counts.tsv": ("export", EXPERIMENTAL, "counts from the HOG tables; four species are projections of another proteome"),
    "features.tsv": ("export", TESTED, "fixture; contract columns"),
    "links.tsv": ("export", TESTED, "fixture; every link end is a feature; no slot link for a copy without a slot"),
    "crosswalk.tsv": ("export", TESTED, "fixture; contract columns"),
    "feature_annotation.tsv": ("export", TESTED, "fixture"),
    "copy_slots_interface.tsv": ("export", TESTED, "fixture; id cells accepted by the contract"),
    "sets/<level>.members.tsv": ("export", TESTED, "fixture"),
    "sets/<level>.intervals.bed": ("export", TESTED, "fixture"),
    "sets/<level>.plink_make_set.txt": ("export", EXPERIMENTAL, "form tested on the fixture (1-based closed); not yet read by PLINK"),
    "variant_to_feature.tsv": ("export", TESTED, "fixture: interval edges, levels reached"),
    "<level>.regenie.*": ("export", EXPERIMENTAL, "form tested on the fixture; not yet read by REGENIE"),
    "<level>.saige.group.txt": ("export", EXPERIMENTAL, "form tested on the fixture; not yet read by SAIGE-GENE"),
    "<level>.gcta_plink.set": ("export", EXPERIMENTAL, "form tested on the fixture; not yet read by GCTA / PLINK"),
    "feature: HOG at the focus node and along the species-tree path": ("feature", TESTED, "fixture; focus node verified as an MRCA at every run"),
    "feature: GENESPACE id crosswalk (rule AD015)": ("feature", TESTED, "fixture; NEG- coordinate shift"),
    "feature: copy slot and its four states": ("feature", TESTED, "fixture; POS- / NEG- controls"),
    "feature: agreement of the two reference frames": ("feature", EXPERIMENTAL, "one planted case; no independent answer on real data"),
    "feature: partners through a pangene entry in genomes outside the HOG run": ("feature", EXPERIMENTAL, "gene models of the GENESPACE run are projections and are not crosswalked to the HOG run"),
    "feature: slots for species outside the GENESPACE run": ("feature", EXPERIMENTAL, "not built: these copies carry HOG columns only (state NOT_TESTABLE)"),
}
COLS = ["item", "kind", "maturity", "basis"]


def label(item):
    return TABLE[item][1]


def header(item):
    return "maturity: %s %s (%s)" % (label(item), item, TABLE[item][2])


def rows():
    return [dict(item=k, kind=v[0], maturity=v[1], basis=v[2]) for k, v in TABLE.items()]


def announce(step, log=print):
    """the label of a CLI step; a [METHOD NOT YET CORRECT] step also warns on stderr"""
    lab = label(step)
    log("step %s: maturity %s" % (step, lab))
    if lab == NOT_CORRECT:
        sys.stderr.write("WARNING %s: the method of step '%s' is not yet correct (%s). Do not use its output as a result.\n" % (NOT_CORRECT, step, TABLE[step][2]))
    return lab


def of_file(relpath):
    """label of an output file by its path inside the output folder ('' = not an export of the table)"""
    rel = relpath.replace("\\", "/")
    if rel in TABLE:
        return TABLE[rel][1]
    name = rel.split("/")[-1]
    if name in TABLE:
        return TABLE[name][1]
    if rel.startswith("sets/") or "/sets/" in rel:
        tail = name.split(".", 1)[1] if "." in name else name
        k = "sets/<level>." + tail
        return TABLE[k][1] if k in TABLE else ""
    if ".regenie." in name:
        return TABLE["<level>.regenie.*"][1]
    for k in ("<level>.saige.group.txt", "<level>.gcta_plink.set"):
        if name.endswith(k.split(">", 1)[1]):
            return TABLE[k][1]
    return ""
