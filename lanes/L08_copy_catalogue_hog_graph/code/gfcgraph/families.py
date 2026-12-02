"""families: the gene family is a PARAMETER (lane L58, 2026-12-01; gfcgraph 0.7.2).

One definition file per family, `code/families/<ID>.family.json` (schema gfc_family_definition/1). Every script of the tree /
group pipeline (L13 l13_extend, L08 cut_* / b2 / b5 / b4, L14 l14_20) and every downstream reader (L35 hogweave, L22 fc10, L28)
takes the family id, its catalogue labels, folders, names and switches from here. A new family = a new definition file; no
code edit per family.

    from gfcgraph import families as F
    F.get("NLR")["catalogue"]["unit_labels"]      # ['GFC012', 'GFC015']
    F.ids(); F.default_ids()                       # all registered ids; the ids a no-argument run loops over
    F.resolve_switches(F.get("NLR"))               # domain classes, size cap, flagged classes: value, default, status
    F.check_orthogroups(F.get("NLR"))              # the orthogroup snapshot against the orthogroup run it names

What a definition is NOT: it is not a list of orthogroup ids. The unit of a family is its CATALOGUE LABELS. The orthogroup
section is a snapshot derived from the labels on ONE named orthogroup run (run id, table path, md5, date); it is checked
against that run and rebuilt from the labels when the run changes (`validation/family_def.py rebuild-orthogroups`). Nothing in
b2 / b5 / b4 filters on the snapshot ids: they read the orthogroups of the member genes from the frozen cut.

Refusals (FamilyDefinitionError, each with the reason): unknown / malformed / reserved id, id that is not the file name, a unit
label that is also a unit label of another family or a related label of the same family, an orthogroup id that is not in the
named orthogroup run, a definition built on another orthogroup table (md5), a domain class without Pfam accessions, a Pfam
accession in two classes, an unknown switch option.
"""
import csv, hashlib, json, os, re

SCHEMA = "gfc_family_definition/1"
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); LANE = os.path.dirname(CODE)
REGISTRY_DIR = os.path.join(CODE, "families"); SUFFIX = ".family.json"
ID_RE = re.compile(r"^[A-Z][A-Z0-9]{1,11}$"); LABEL_RE = re.compile(r"^[A-Z]{2,6}\d{3}$"); PFAM_RE = re.compile(r"^PF\d{5}$")
RESERVED = ("ALL", "NONE", "SYN", "TEST", "FAM")          # SYN = the synthetic family of the fc10 tests
STATUSES = ("of_record", "PROPOSAL")
PROPOSAL_NOTE = "PROPOSAL: the author has not decided this setting; it is a switch, and its value is written into every manifest"
_CACHE = {}


class FamilyDefinitionError(ValueError):
    pass


class Family(dict):
    """the definition as read, plus the two keys the earlier code used (`fix`, `unit_labels`) so that
    `B2.FAMILIES[fam]["unit_labels"]` of the readers keeps working"""
    @property
    def id(self):
        return self["id"]

    def label(self, which, default=None):
        """reader name of the family for one use (keys of `names`); the id when the definition gives none"""
        return (self.get("names") or {}).get(which, default if default is not None else self["id"])


def _md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def _need(cond, path, msg):
    if not cond:
        raise FamilyDefinitionError(f"family definition {path}: {msg}")


def validate(d, path="<dict>", base_domain_classes=None, allow_empty_snapshot=False):
    """structure and single-family rules. base_domain_classes: {class: [Pfam accessions]} already known to the network code
    (ognet.OGNET_SETTINGS['domain_classes']); read from there when None."""
    if base_domain_classes is None:
        from .ognet import OGNET_SETTINGS
        base_domain_classes = OGNET_SETTINGS["domain_classes"]
    _need(isinstance(d, dict), path, "not a JSON object")
    _need(d.get("schema") == SCHEMA, path, f"schema is {d.get('schema')!r}, expected {SCHEMA!r}")
    fid = d.get("id")
    _need(isinstance(fid, str) and ID_RE.match(fid or ""), path, f"wrong id {fid!r}: an id is 2-12 characters, capital letters and digits, starting with a letter (it is written into every output file name)")
    _need(fid not in RESERVED, path, f"wrong id {fid!r}: reserved word ({', '.join(RESERVED)})")
    if path != "<dict>" and os.path.basename(path).endswith(SUFFIX):
        _need(os.path.basename(path) == fid + SUFFIX, path, f"wrong id: the file is named {os.path.basename(path)} and its id is {fid!r} (the file name must be <id>{SUFFIX})")
    _need(isinstance(d.get("name"), str) and d["name"].strip(), path, "no name")
    _need(d.get("status") in STATUSES, path, f"status {d.get('status')!r} is not one of {STATUSES}")
    # 0.7.3 (fix round, verifier Y03): a PROPOSAL family never runs by default; a family of record never carries a PROPOSAL rule
    _need(not (d.get("status") == "PROPOSAL" and d.get("in_default_runs") is True), path, "a PROPOSAL family cannot have in_default_runs true: every command without --family would then run it beside the families of record")
    _need(not (d.get("status") == "of_record" and ((d.get("subset_rules") or {}).get("haplotype_partner") or {}).get("enabled") is True), path,
          "a family of record cannot switch the haplotype-partner rule on: its record was made without it (a PROPOSAL rule)")
    _need(isinstance(d.get("in_default_runs"), bool), path, "in_default_runs must be true or false (true = a command run without --family loops over this family)")
    _need(isinstance(d.get("fixture"), str) and re.match(r"^family_[a-z0-9_]+$", d["fixture"]), path, f"fixture {d.get('fixture')!r} is not of the form family_<lower case>")
    cat = d.get("catalogue") or {}; ul = cat.get("unit_labels"); rl = cat.get("related_labels", [])
    _need(isinstance(ul, list) and ul and all(isinstance(x, str) and LABEL_RE.match(x) for x in ul), path, f"catalogue.unit_labels {ul!r}: a non-empty list of catalogue label ids (e.g. GFC012) is required: the unit of a family is its catalogue labels")
    _need(len(set(ul)) == len(ul), path, f"catalogue.unit_labels repeats a label: {ul}")
    _need(isinstance(rl, list) and all(isinstance(x, str) and LABEL_RE.match(x) for x in rl), path, f"catalogue.related_labels {rl!r} is not a list of label ids")
    _need(not set(ul) & set(rl), path, f"overlapping labels: {sorted(set(ul) & set(rl))} are both unit labels and related labels of the family")
    og = d.get("orthogroups") or {}
    _need(isinstance(og.get("run_id"), str) and og["run_id"].strip(), path, "orthogroups.run_id is missing: the definition must name the orthogroup run its snapshot was built on")
    _need(isinstance(og.get("table"), str) and og["table"].strip(), path, "orthogroups.table (path of the orthogroup table of that run) is missing")
    _need(isinstance(og.get("ids"), list) and all(isinstance(x, str) and x for x in og["ids"]) and len(set(og["ids"])) == len(og["ids"]), path, "orthogroups.ids must be a list of distinct orthogroup ids (the snapshot derived from the labels; may be empty before the first rebuild)")
    _need(allow_empty_snapshot or og["ids"], path, "empty orthogroup snapshot (orthogroups.ids is []): nothing could be checked against the orthogroup run; build it from the labels first "
          f"(python -B validation/family_def.py rebuild-orthogroups --family {fid})")
    _need(allow_empty_snapshot or not og["ids"] or (isinstance(og.get("table_md5"), str) and re.match(r"^[0-9a-f]{32}$", og["table_md5"])), path,
          "orthogroups.table_md5 is missing: without it a snapshot built on another orthogroup run cannot be told from this one (rebuild-orthogroups writes it)")
    _need(og.get("derived_from") == "catalogue.unit_labels", path, "orthogroups.derived_from must be 'catalogue.unit_labels': the snapshot is derived from the labels, never a hand list")
    dc = d.get("domain_classes") or {}; opts = dc.get("options") or {}; pf = dict(dc.get("pfam") or {})
    _need(isinstance(opts, dict) and opts and dc.get("default") in opts, path, f"domain_classes: default {dc.get('default')!r} is not one of the options {sorted(opts)}")
    known = {c: list(a) for c, a in base_domain_classes.items()}
    for c, accs in pf.items():
        _need(isinstance(accs, list) and accs and all(isinstance(a, str) and PFAM_RE.match(a) for a in accs), path, f"domain_classes.pfam[{c!r}] must be a non-empty list of Pfam accessions")
        _need(c not in known or sorted(known[c]) == sorted(accs), path, f"domain class {c!r} is already defined in the network settings with other accessions ({known.get(c)})")
        known[c] = list(accs)
    owner = {}
    for c, accs in known.items():
        for a in accs:
            _need(a not in owner or owner[a] == c, path, f"Pfam accession {a} is in two domain classes ({owner.get(a)} and {c})")
            owner[a] = c
    for o, classes in opts.items():
        _need(isinstance(classes, list) and classes and len(set(classes)) == len(classes), path, f"domain_classes.options[{o!r}] must be a non-empty list of distinct classes")
        miss = [c for c in classes if c not in known]
        _need(not miss, path, f"domain class(es) {miss} of option {o!r} have no Pfam accessions (domain_classes.pfam)")
    mx = d.get("max_sequences") or {}
    _need(isinstance(mx.get("default"), int) and mx["default"] > 0, path, "max_sequences.default must be a positive integer")
    _need(isinstance(mx.get("options", [mx.get("default")]), list) and mx["default"] in mx.get("options", [mx["default"]]), path, "max_sequences.options must list the default")
    seen = set()
    for fc in d.get("flagged_classes", []):
        _need(isinstance(fc, dict) and isinstance(fc.get("id"), str) and re.match(r"^[a-z][a-z0-9_]+$", fc["id"]) and fc["id"] not in seen, path, f"flagged class id {fc.get('id') if isinstance(fc, dict) else fc!r}: lower case, distinct")
        seen.add(fc["id"])
        _need(fc.get("default") in ("in", "out"), path, f"flagged class {fc['id']}: default must be 'in' or 'out'")
        src = fc.get("source") or {}
        _need(isinstance(src.get("table"), str) and isinstance(src.get("where"), dict) and src["where"], path, f"flagged class {fc['id']}: source needs a table and a 'where' rule (column: value); a flagged class is a rule on a table, not a hand list")
    hp = (d.get("subset_rules") or {}).get("haplotype_partner")
    _need(isinstance(hp, dict) and isinstance(hp.get("enabled"), bool), path, "subset_rules.haplotype_partner.enabled must be true or false")
    _need(isinstance(hp.get("min_members", 1), int) and hp.get("min_members", 1) >= 1, path, "subset_rules.haplotype_partner.min_members must be an integer >= 1")
    # 0.7.5 (L64 fix round, F2): the block `pipeline_settings` holds the explicit settings of a family (see PIPELINE_DEFAULTS). Nothing in it
    # depends on `status`: a definition of any status may carry any value, and a family promoted to of_record keeps what its block says.
    _need("copy_builder" not in d, path, "the block copy_builder (gfcgraph 0.7.4) was replaced by pipeline_settings: move canonical_model_anchor there (a definition that kept the old block would silently run with the rule off)")
    ps = d.get("pipeline_settings")
    _need(ps is None or isinstance(ps, dict), path, "pipeline_settings must be an object")
    for k, v in (ps or {}).items():
        if k == "note":
            continue
        _need(k in PIPELINE_DEFAULTS, path, f"pipeline_settings: unknown setting {k!r}; known: {', '.join(sorted(PIPELINE_DEFAULTS))}")
        try:
            _pipeline_value(k, v)
        except FamilyDefinitionError as e:
            _need(False, path, str(e))
    tj = d.get("tree_jobs") or {}
    _need(tj.get("scope13") in ("all", "none") or isinstance(tj.get("scope13"), list), path, "tree_jobs.scope13 must be 'all', 'none' or a list of subset ids")
    _need(isinstance(tj.get("t2", []), list), path, "tree_jobs.t2 must be a list of subset ids")
    for k in ("scope13", "t2"):
        v = tj.get(k)
        if isinstance(v, list):
            _need(all(isinstance(x, str) and x.startswith(fid + "_S") for x in v), path, f"tree_jobs.{k}: subset ids of this family start with {fid}_S")
    out = d.get("outputs") or {}
    _need(isinstance(out.get("tag"), str) and re.match(r"^[A-Za-z0-9_\-]+$", out["tag"]), path, "outputs.tag (suffix of the RESULTS folders) is missing or has other characters than letters, digits, _ and -")
    _need(isinstance(out.get("work_root"), str) and out["work_root"].strip(), path, "outputs.work_root (folder of the tree runs) is missing")
    return d


_WARNED = set()


def proposal_line(d):
    """one line naming every PROPOSAL setting of a PROPOSAL family (printed once per process when it is loaded)"""
    dc = d["domain_classes"]; hp = d["subset_rules"]["haplotype_partner"]; tj = d.get("tree_jobs", {})
    return (f"NOTE (gfcgraph.families): family {d['id']} is a PROPOSAL, not decided by the author. DEFAULTS of its definition file (a step run with options prints the values IN USE on its own NOTE line): unit labels {' + '.join(d['catalogue']['unit_labels'])}; domain classes '{dc['default']}' = {', '.join(dc['options'][dc['default']])}; "
            f"size check {d['max_sequences']['default']}; " + "; ".join(f"flagged class {fc['id']} {fc['default']}" for fc in d.get("flagged_classes", [])) + ("; " if d.get("flagged_classes") else "")
            + f"haplotype-partner rule {'on' if hp['enabled'] else 'off'} (min_members {hp.get('min_members', 1)}); tree jobs: 13-taxon scope {tj.get('scope13')}, T2 {tj.get('t2') or 'none'}, "
            f"local under {tj.get('local_max_min', 20)} min, memory stop {tj.get('min_free_mb')} MB, step {tj.get('max_step_hours')} h; orthogroup run '{d['orthogroups']['run_id']}'")


def load_family(path, base_domain_classes=None, allow_empty_snapshot=False):
    try:
        with open(path, encoding="utf-8") as f:
            d = json.load(f)
    except (OSError, ValueError) as e:
        raise FamilyDefinitionError(f"family definition {path}: cannot be read as JSON ({e})")
    validate(d, path, base_domain_classes, allow_empty_snapshot)
    if d["status"] == "PROPOSAL" and os.path.abspath(path) not in _WARNED:
        import sys
        _WARNED.add(os.path.abspath(path)); print(proposal_line(d), file=sys.stderr)
    fam = Family(d); fam["fix"] = d["fixture"]; fam["unit_labels"] = list(d["catalogue"]["unit_labels"]); fam["definition_file"] = os.path.abspath(path); fam["definition_md5"] = _md5(path)
    return fam


def cross_check(fams):
    """rules between families: one label is a unit label of at most one family; one fixture and one id per family"""
    owner = {}; fix = {}
    for fid in sorted(fams):
        f = fams[fid]
        for lab in f["unit_labels"]:
            if lab in owner:
                raise FamilyDefinitionError(f"overlapping labels: catalogue label {lab} is a unit label of both {owner[lab]} and {fid} ({fams[owner[lab]]['definition_file']}; {f['definition_file']}): "
                                            "a copy would be counted in two families; give the label to one family (the other may list it under related_labels)")
            owner[lab] = fid
        if f["fixture"] in fix:
            raise FamilyDefinitionError(f"fixture {f['fixture']} is named by both {fix[f['fixture']]} and {fid}")
        fix[f["fixture"]] = fid
    # 0.7.3 (verifier Y03): output folders. Two families share a tag / work folder / state tag only when BOTH are of record (TRIM + CTL share
    # theirs); a PROPOSAL family never writes into the folders of another family, and never inside a work folder of a family of record.
    ids_ = sorted(fams)
    for i, a in enumerate(ids_):
        for b in ids_[i + 1:]:
            A, B = fams[a], fams[b]
            if A["status"] == "of_record" and B["status"] == "of_record":
                continue
            for k in ("tag", "work_root", "state_tag"):
                va, vb = str(A["outputs"].get(k, "")), str(B["outputs"].get(k, ""))
                if va and os.path.normcase(os.path.normpath(va)) == os.path.normcase(os.path.normpath(vb)):
                    raise FamilyDefinitionError(f"outputs.{k} {va!r} is used by both {a} ({A['status']}) and {b} ({B['status']}): a PROPOSAL family would write into the folders of another family (record folders included); give it its own {k}")
            for X, Y in ((A, B), (B, A)):
                wx = os.path.normcase(os.path.normpath(X["outputs"]["work_root"])); wy = os.path.normcase(os.path.normpath(Y["outputs"]["work_root"]))
                if Y["status"] == "of_record" and wx.startswith(wy + os.sep):
                    raise FamilyDefinitionError(f"outputs.work_root of {X['id']} ({X['outputs']['work_root']}) lies inside the work folder of the family of record {Y['id']}")
    return fams


def load_registry(directory=None, base_domain_classes=None):
    directory = directory or REGISTRY_DIR; fams = {}
    if not os.path.isdir(directory):
        raise FamilyDefinitionError(f"family registry folder not found: {directory}")
    for fn in sorted(os.listdir(directory)):
        if fn.endswith(SUFFIX):
            f = load_family(os.path.join(directory, fn), base_domain_classes); fams[f["id"]] = f
    if not fams:
        raise FamilyDefinitionError(f"no family definition (<ID>{SUFFIX}) in {directory}")
    return cross_check(fams)


def registry(directory=None, reload=False):
    """the live registry of a folder (one dict per folder; `register` adds to it)"""
    directory = os.path.abspath(directory or REGISTRY_DIR)
    if reload or directory not in _CACHE:
        new = load_registry(directory); cur = _CACHE.setdefault(directory, {})          # refreshed IN PLACE: modules hold this dict (B2.FAMILIES)
        cur.clear(); cur.update(new)
    return _CACHE[directory]


def get(fid, directory=None):
    reg = registry(directory)
    if fid not in reg:
        raise FamilyDefinitionError(f"wrong id: unknown family {fid!r}; registered families: {', '.join(sorted(reg))}. A new family needs a definition file {fid}{SUFFIX} in {os.path.abspath(directory or REGISTRY_DIR)} "
                                    "(nothing else: no code edit per family)")
    return reg[fid]


def ids(directory=None):
    return sorted(registry(directory))


def default_ids(directory=None):
    """families a command run WITHOUT --family loops over (in_default_runs: true). A PROPOSAL family is run only when named."""
    return sorted(k for k, v in registry(directory).items() if v["in_default_runs"])


def ordered_default_ids(directory=None):
    """the default ids in the order the earlier code looped over them (l13.table_order, then id): TRIM, CTL"""
    reg = registry(directory)
    return sorted(default_ids(directory), key=lambda f: (reg[f]["l13"].get("table_order", 1), f))


def register(path, directory=None):
    """add one definition file to the live registry (tests; a family kept outside the registry folder). Cross-family rules apply."""
    reg = registry(directory); f = load_family(path)
    if f["id"] in reg and os.path.abspath(reg[f["id"]]["definition_file"]) != os.path.abspath(path):
        raise FamilyDefinitionError(f"wrong id: family {f['id']} is already registered from {reg[f['id']]['definition_file']}")
    trial = dict(reg); trial[f["id"]] = f; cross_check(trial); reg[f["id"]] = f
    return f


def unregister(fid, directory=None):
    registry(directory).pop(fid, None)


def parse_ids(text=None, directory=None):
    """'TRIM,CTL' -> ['TRIM', 'CTL'] (each checked); None / '' -> the default ids"""
    if not text:
        return default_ids(directory)
    out = [x.strip() for x in str(text).split(",") if x.strip()]
    for x in out:
        get(x, directory)
    return out


def argv_ids(argv=None, directory=None):
    """family ids of a command line: the value after --family (comma-separated), else the default ids"""
    import sys
    argv = sys.argv if argv is None else argv
    return parse_ids(argv[argv.index("--family") + 1] if "--family" in argv and argv.index("--family") + 1 < len(argv) else None, directory)


# ------------------------------------------------------------------------------------------------ folders (file names carry the family id)
def results_dir(fid, kind, directory=None):
    """kind: tree_inputs | og_network | rebuilt_trees -> RESULTS/<kind>_<outputs.tag> of lane L08"""
    if kind not in ("tree_inputs", "og_network", "rebuilt_trees"):
        raise KeyError(kind)
    return os.path.join(LANE, "RESULTS", f"{kind}_{get(fid, directory)['outputs']['tag']}")


def subsets_dir(fid, directory=None):
    return os.path.join(results_dir(fid, "tree_inputs", directory), "subsets")


def fixture_dir(fid, directory=None):
    return os.path.join(CODE, "fixtures", get(fid, directory)["fixture"])


def work_root(fid, directory=None):
    return get(fid, directory)["outputs"]["work_root"]


# ------------------------------------------------------------------------------------------------ 0.7.4 (L64): the 13-taxon file column of a subset table
# gfcgraph.subsets.export_subsets writes in column file_13taxa either a FASTA name, or one of two texts: SAME_AS_17 when the
# 13-taxon sequence set equals the 17-taxon set (no second file is written), or a text starting with FEWER_13 when the 13-taxon
# set is under the minimum number of leaves. Every reader of the column goes through file_13taxa() (L14 l14_20_stage2.py plan /
# run-local / validate / stage-b4; validation/family_def.py blocks).
SAME_AS_17 = "same as 17taxa"; FEWER_13 = "fewer than the minimum number of leaves"
REUSE_NOTE = "identical input to 17 taxa: not run twice, result reused"


def file_13taxa(row):
    """one row of <FAM>_subsets.tsv -> (kind, file, note). kind: 'own' (a 13-taxon FASTA of its own: file = its name) |
    'same_as_17' (placeholder: file = the 17-taxon file of the same subset, note = REUSE_NOTE) | 'none' (no 13-taxon input:
    file = '', note = the text of the cell). An unknown text raises FamilyDefinitionError (never read as a file name)."""
    v = (row.get("file_13taxa") or "").strip()
    if not v:
        return "none", "", "no 13-taxon file named"
    if v == SAME_AS_17:
        if not (row.get("file_17taxa") or "").strip():
            raise FamilyDefinitionError(f"subset {row.get('subset_id')}: file_13taxa is '{SAME_AS_17}' but the row names no 17-taxon file")
        return "same_as_17", row["file_17taxa"].strip(), REUSE_NOTE
    if v.startswith("fewer than"):
        return "none", "", "13-taxon set: " + v
    if not v.lower().endswith((".faa", ".fa", ".fasta")):
        raise FamilyDefinitionError(f"subset {row.get('subset_id')}: file_13taxa holds {v!r}: neither a FASTA name nor a known placeholder ('{SAME_AS_17}', '{FEWER_13}')")
    return "own", v, ""


# ------------------------------------------------------------------------------------------------ 0.7.4 (L64): copy-builder switch of a family
def canonical_anchor_of(fam, value=None):
    """-> (True | False, where the value comes from). The switch settings['canonical_model_anchor'] of gfcgraph.copies for the
    b2 graph of one family. value: None | True | False | 'on' | 'off' (command line). Without a value (0.7.5): pipeline_settings.
    canonical_model_anchor of the definition file when given, else OFF (PIPELINE_DEFAULTS). The status of the family is not read
    (0.7.4 took OFF for of_record and ON otherwise: a promoted family would have fallen back silently)."""
    try:
        v, src = pipeline_settings(fam, {"canonical_model_anchor": value} if value is not None and value != "" else None)
    except FamilyDefinitionError:
        raise FamilyDefinitionError(f"{fam['id']}: canonical anchor must be 'on' or 'off', got {value!r}")
    return v["canonical_model_anchor"], src["canonical_model_anchor"]


# ------------------------------------------------------------------------------------------------ 0.7.5 (L64 fix round, F2): explicit pipeline settings
# The values below are the behaviour of gfcgraph <= 0.7.3, i.e. the settings the TRIM / CTL record was built with: a definition file
# WITHOUT a block `pipeline_settings` (TRIM, CTL) runs with exactly these, whatever its status. A definition file overrides them in
# its block (NLR does); a command line overrides the definition (b2 / b5 / b4: --set key=value) and such a run is a comparison run
# that may not write into the folders of the family. The values in use are written into the manifests and into B4_run_info whenever
# one of them differs from these defaults (the files of a default run keep the keys they had), and gfcgraph.runcheck refuses to call
# two runs equivalent when their settings differ.
PIPELINE_DEFAULTS = {
    "canonical_model_anchor": False,             # copies.py rule g (True: a LiftOn gene model always has a copy row of its own, with the span of the model)
    "exclusion_reason_rule": "single_text",      # 'single_text' = every excluded row reads "copy in an excluded assembly interval" (wording stored in the record) | 'named_per_rule'
    "neg_pool_rule": "all_non_nodes",            # NEG- pool of b5: every C. gariepinus panel protein of 100-1,500 residues that is not a network node | 'pfam_annotated_no_shared_domain' (coordinator decision H39)
    "neg_floor": "seed_draw",                    # NEG- floor = the floor of the one seeded draw of 300 | 'median_over_seeds' = median of the floors of neg_floor_seeds draws
    "neg_floor_seeds": 200,                      # number of draws of the floor distribution (seeds 1..n); written into the manifest when the floor is the median
    "length_reference_min_aa": 0,                # reference median of the length rule of step 2: 0 = every supported model | n = supported models of at least n residues
    "long_model_tree_input": "keep",             # a copy flagged long_model_over_<n>kb: 'keep' = the flag is reported and does not touch the tree input | 'exclude'
}
PIPELINE_OPTIONS = {"exclusion_reason_rule": ("single_text", "named_per_rule"), "neg_pool_rule": ("all_non_nodes", "pfam_annotated_no_shared_domain"),
                    "neg_floor": ("seed_draw", "median_over_seeds"), "long_model_tree_input": ("keep", "exclude")}


def _pipeline_value(key, value):
    """one setting value, checked and normalised ('on' / 'off' / 'true' / 'false' accepted for the switch; digits for the numbers)"""
    if key not in PIPELINE_DEFAULTS:
        raise FamilyDefinitionError(f"unknown pipeline setting {key!r}; known: {', '.join(sorted(PIPELINE_DEFAULTS))}")
    d = PIPELINE_DEFAULTS[key]
    if isinstance(d, bool):
        if isinstance(value, bool):
            return value
        if str(value).lower() in ("on", "true"):
            return True
        if str(value).lower() in ("off", "false"):
            return False
        raise FamilyDefinitionError(f"pipeline setting {key} must be on / off (true / false), got {value!r}")
    if isinstance(d, int):
        if isinstance(value, bool) or not str(value).strip().isdigit():
            raise FamilyDefinitionError(f"pipeline setting {key} must be a whole number >= 0, got {value!r}")
        n = int(str(value).strip())
        if key == "neg_floor_seeds" and n < 1:
            raise FamilyDefinitionError("pipeline setting neg_floor_seeds must be at least 1")
        return n
    if value not in PIPELINE_OPTIONS[key]:
        raise FamilyDefinitionError(f"pipeline setting {key} must be one of {', '.join(PIPELINE_OPTIONS[key])}, got {value!r}")
    return value


def pipeline_settings(fam, overrides=None):
    """-> ({setting: value in use}, {setting: where it comes from}). Order: `overrides` (the call / command line; None values are
    skipped), then the block pipeline_settings of the definition file, then PIPELINE_DEFAULTS. `status` is not read."""
    block = {k: v for k, v in (fam.get("pipeline_settings") or {}).items() if k != "note"}; out = {}; src = {}
    for k, d in PIPELINE_DEFAULTS.items():
        if overrides and overrides.get(k) is not None and overrides.get(k) != "":
            out[k] = _pipeline_value(k, overrides[k]); src[k] = "given to the call"
        elif k in block:
            out[k] = _pipeline_value(k, block[k]); src[k] = "definition file (pipeline_settings)"
        else:
            out[k] = d; src[k] = "default of the package (= gfcgraph 0.7.3, the settings of the TRIM / CTL record)"
    unknown = sorted(set(overrides or {}) - set(PIPELINE_DEFAULTS))
    if unknown:
        raise FamilyDefinitionError(f"{fam['id']}: unknown pipeline setting(s) {unknown}; known: {', '.join(sorted(PIPELINE_DEFAULTS))}")
    return out, src


def pipeline_overrides(pairs, canonical_anchor=None):
    """command-line form -> overrides dict: pairs = ['key=value', ...] (option --set), canonical_anchor = 'on' | 'off' | None"""
    out = {}
    for p in pairs or []:
        if "=" not in p:
            raise FamilyDefinitionError(f"--set needs key=value, got {p!r}")
        k, v = p.split("=", 1); out[k.strip()] = _pipeline_value(k.strip(), v.strip())
    if canonical_anchor is not None and canonical_anchor != "":
        out["canonical_model_anchor"] = _pipeline_value("canonical_model_anchor", canonical_anchor)
    return out


def pipeline_differs(values, reference=None):
    """settings whose value differs from `reference` (default: PIPELINE_DEFAULTS) -> {setting: (value, reference value)}.
    neg_floor_seeds only counts when the floor is the median over seeds."""
    ref = dict(PIPELINE_DEFAULTS, **(reference or {})); v = dict(PIPELINE_DEFAULTS, **(values or {}))
    return {k: (v[k], ref[k]) for k in PIPELINE_DEFAULTS if v[k] != ref[k] and not (k == "neg_floor_seeds" and v["neg_floor"] != "median_over_seeds" and ref["neg_floor"] != "median_over_seeds")}


def refuse_comparison_run_into_family_folder(fam, values, folder, family_folder, what):
    """a run whose settings differ from those of the definition file is a comparison run: it stops (exit code 2) before anything is
    written when its output folder is the folder of the family. Independent of `status`."""
    import sys
    diff = pipeline_differs(values, pipeline_settings(fam)[0])
    if diff and os.path.normcase(os.path.abspath(folder)) == os.path.normcase(os.path.abspath(family_folder)):
        print(f"STOPPED: {what} of family {fam['id']} with settings that differ from its definition file (" + "; ".join(f"{k} = {a}, definition {b}" for k, (a, b) in sorted(diff.items()))
              + f") is a comparison run and never writes into the folder of the family ({family_folder}): give another output folder. Nothing was written.", file=sys.stderr)
        raise SystemExit(2)
    return diff


# ------------------------------------------------------------------------------------------------ switches
def resolve_switches(fam, domain_classes=None, max_sequences=None, flagged=None, canonical_anchor=None, pipeline=None):
    """-> dict(domain_classes option + class list + Pfam map of the classes the network settings lack, max_sequences,
    flagged {class id: 'in' | 'out'}, canonical_anchor (bool, 0.7.4), report rows). `flagged` : None | 'in' | 'out' |
    {class id: 'in' | 'out'}; `canonical_anchor`: None | 'on' | 'off' | bool (see canonical_anchor()).
    Every row of `report` says the value used, the default of the definition, and whether the author has decided."""
    prop = fam["status"] == "PROPOSAL"; dc = fam["domain_classes"]; opt = domain_classes or dc["default"]
    if opt not in dc["options"]:
        raise FamilyDefinitionError(f"{fam['id']}: unknown domain-class option {opt!r}; options: {', '.join(sorted(dc['options']))}")
    mx = fam["max_sequences"]["default"] if max_sequences in (None, "") else int(max_sequences)
    if mx <= 0:
        raise FamilyDefinitionError(f"{fam['id']}: max_sequences must be positive, got {mx}")
    fl = {}
    for fc in fam.get("flagged_classes", []):
        v = flagged if isinstance(flagged, str) else (flagged or {}).get(fc["id"]) if flagged else None
        v = v or fc["default"]
        if v not in ("in", "out"):
            raise FamilyDefinitionError(f"{fam['id']}: flagged class {fc['id']} must be 'in' or 'out', got {v!r}")
        fl[fc["id"]] = v
    if isinstance(flagged, dict):
        unknown = sorted(set(flagged) - set(fl))
        if unknown:
            raise FamilyDefinitionError(f"{fam['id']}: unknown flagged class(es) {unknown}")
    status = PROPOSAL_NOTE if prop else "of record (setting of the run of record)"
    rep = [dict(family=fam["id"], switch="domain_classes", value=f"{opt} = {', '.join(dc['options'][opt])}", default=dc["default"], is_default=opt == dc["default"], options="; ".join(f"{k} = {', '.join(v)}" for k, v in sorted(dc["options"].items())), status=status),
           dict(family=fam["id"], switch="max_sequences", value=mx, default=fam["max_sequences"]["default"], is_default=mx == fam["max_sequences"]["default"], options="; ".join(str(x) for x in fam["max_sequences"].get("options", [fam["max_sequences"]["default"]])),
                status=status + " (a size CHECK of a subset, never a cut: a larger subset is reported, not truncated)")]
    for fc in fam.get("flagged_classes", []):
        rep.append(dict(family=fam["id"], switch=f"flagged_class:{fc['id']}", value=fl[fc["id"]], default=fc["default"], is_default=fl[fc["id"]] == fc["default"], options="in; out", status=status))
    hp = fam["subset_rules"]["haplotype_partner"]
    rep.append(dict(family=fam["id"], switch="subset_rule:haplotype_partner", value="on" if hp["enabled"] else "off", default="on" if hp["enabled"] else "off", is_default=True, options="on; off (definition file)", status=status))
    # 0.7.5 (F2): the explicit pipeline settings (PIPELINE_DEFAULTS < definition file < call); one report row per setting
    ov = dict(pipeline or {})
    if canonical_anchor is not None and canonical_anchor != "":
        ov["canonical_model_anchor"] = canonical_anchor
    try:
        pv, psrc = pipeline_settings(fam, ov)
    except FamilyDefinitionError as e:
        raise FamilyDefinitionError(f"{fam['id']}: canonical anchor must be 'on' or 'off', got {canonical_anchor!r}" if set(ov) == {"canonical_model_anchor"} else str(e))
    pdef = pipeline_settings(fam)[0]; ca = pv["canonical_model_anchor"]; show = lambda x: ("on" if x else "off") if isinstance(x, bool) else x
    for k in PIPELINE_DEFAULTS:
        rep.append(dict(family=fam["id"], switch="copy_builder:canonical_model_anchor" if k == "canonical_model_anchor" else "pipeline:" + k, value=show(pv[k]), default=show(pdef[k]), is_default=pv[k] == pdef[k],
                        options="on; off" if isinstance(PIPELINE_DEFAULTS[k], bool) else "; ".join(PIPELINE_OPTIONS[k]) if k in PIPELINE_OPTIONS else "a whole number",
                        status=(status if pv[k] == pdef[k] else "NOT the setting of the definition file: a comparison run, never written into the folders of the family") + f" [{psrc[k]}]"))
    return dict(domain_classes_option=opt, domain_classes=list(dc["options"][opt]), domain_class_pfam={c: list(a) for c, a in (dc.get("pfam") or {}).items()}, max_sequences=mx, flagged=fl, canonical_anchor=ca,
                pipeline=pv, pipeline_source=psrc, report=rep)


_NOTED = set()


def note_in_use(fam, sw, step):
    """0.7.4 (L64): one NOTE line on stderr with the switch values IN USE in this step (`sw` = result of resolve_switches with the
    options of the command line), for a PROPOSAL family or whenever a value differs from its default. Printed once per step and
    value set. The line printed when the definition is loaded shows the DEFAULTS; this one shows what the step runs with."""
    import sys
    changed = [r for r in sw["report"] if not r["is_default"]]
    if fam["status"] != "PROPOSAL" and not changed:
        return None
    line = (f"NOTE (gfcgraph.families): values IN USE for family {fam['id']} in {step}: " + "; ".join(f"{r['switch']} = {r['value']}" + ("" if r["is_default"] else f" (NOT the default {r['default']})") for r in sw["report"])
            + (". All values are the defaults of the definition." if not changed else f". {len(changed)} value(s) differ from the defaults.") + (" PROPOSAL family: none of these is decided by the author." if fam["status"] == "PROPOSAL" else ""))
    if (step, line) not in _NOTED:
        _NOTED.add((step, line)); print(line, file=sys.stderr)
    return line


# ------------------------------------------------------------------------------------------------ orthogroup snapshot
def _rows(path):
    with open(path, encoding="utf-8", newline="") as f:
        yield from csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t")


def og_table_ids(path):
    with open(path, encoding="utf-8", newline="") as f:
        rd = csv.reader(f, delimiter="\t"); next(rd)
        return {c[0] for c in rd if c}


def derive_orthogroups(fam, membership_table=None, genes_table=None):
    """the orthogroups of the catalogue genes that carry a unit label, read from the two catalogue tables the definition names
    (membership: gfc_id / hap / gid; genes: hap / gid / og). -> (sorted ids, {og: {hap: n member genes}}, n member genes, n without an orthogroup)"""
    cat = fam["catalogue"]; mt = membership_table or cat["membership_table"]; gt = genes_table or cat["genes_table"]; lab = set(fam["unit_labels"])
    genes = {(r["hap"], r["gid"]) for r in _rows(mt) if r["gfc_id"] in lab}; per = {}; none = 0; seen = set()
    for r in _rows(gt):
        k = (r["hap"], r["gid"])
        if k in genes and k not in seen:
            seen.add(k); ogs = [x.strip() for x in (r.get("og") or "").replace(",", ";").split(";") if x.strip()]
            none += not ogs
            for o in ogs:
                per.setdefault(o, {}); per[o][r["hap"]] = per[o].get(r["hap"], 0) + 1
    return sorted(per), per, len(genes), none + len(genes - seen)


def check_orthogroups(fam, og_table=None, require_md5=True):
    """the snapshot against the orthogroup run it names. Raises when the table is another file than the one the snapshot was
    built on (md5), or when a listed orthogroup is missing from it. -> dict(run_id, table, md5, n_ids)"""
    og = fam["orthogroups"]; table = og_table or og["table"]
    if not os.path.exists(table):
        raise FamilyDefinitionError(f"{fam['id']}: orthogroup table of run {og['run_id']} not found: {table}")
    m = _md5(table)
    if require_md5 and og.get("table_md5") and m != og["table_md5"]:
        raise FamilyDefinitionError(f"{fam['id']}: the orthogroup snapshot was built on run {og['run_id']} (table md5 {og['table_md5']}); {table} has md5 {m}: another orthogroup run. "
                                    f"Orthogroup ids do not carry over between runs: rebuild the snapshot from the catalogue labels (python -B validation/family_def.py rebuild-orthogroups --family {fam['id']} --og-table <table> --run-id <name>)")
    have = og_table_ids(table); miss = [x for x in og["ids"] if x not in have]
    if miss:
        raise FamilyDefinitionError(f"{fam['id']}: missing orthogroup(s) {', '.join(miss[:8])}{' ...' if len(miss) > 8 else ''} ({len(miss)} of {len(og['ids'])}) in the table of run {og['run_id']} ({table}): "
                                    "the snapshot does not belong to this run; rebuild it from the catalogue labels")
    return dict(run_id=og["run_id"], table=table, md5=m, n_ids=len(og["ids"]))


def rebuild_orthogroups(path, og_table=None, run_id=None, date=None, write=True):
    """derive the snapshot again from the catalogue labels and write it into the definition file (only the `orthogroups` section
    changes). The genes table must carry the orthogroups of the SAME run as og_table (said in the section; checked: every derived
    id must be in og_table)."""
    import datetime
    with open(path, encoding="utf-8") as f:
        d = json.load(f)
    fam = load_family(path, allow_empty_snapshot=True); og = dict(d["orthogroups"]); table = og_table or og["table"]; idl, per, n, none = derive_orthogroups(fam)
    have = og_table_ids(table); miss = [x for x in idl if x not in have]
    if miss:
        raise FamilyDefinitionError(f"{fam['id']}: {len(miss)} orthogroup id(s) of the genes table ({fam['catalogue']['genes_table']}) are not in {table} (e.g. {miss[:3]}): the genes table carries another orthogroup run; "
                                    "name the genes table of the new run in catalogue.genes_table before the rebuild")
    og.update(run_id=run_id or og["run_id"], table=table, table_md5=_md5(table), derived_on=date or datetime.date.today().isoformat(), ids=idl,
              member_genes=n, member_genes_without_orthogroup=none, single_haplotype_ids={h: sorted(o for o, c in per.items() if set(c) == {h}) for h in ("Gar", "Mac")})
    d["orthogroups"] = og
    if write:
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            json.dump(d, f, indent=1, ensure_ascii=False); f.write("\n")
        for reg in _CACHE.values():                                    # the live registries take the rebuilt definition in place (modules hold these dicts)
            for k, v in list(reg.items()):
                if os.path.abspath(v["definition_file"]) == os.path.abspath(path):
                    reg[k] = load_family(path)
    return og, per


# ------------------------------------------------------------------------------------------------ 0.7.3 (fix round after the verifier)
def check_domain_accessions(fam, genes_table=None):
    """genes of the annotation table (catalogue.genes_table, column pfam) that carry each Pfam accession the definition adds
    (domain_classes.pfam). An accession found in NO gene gives an empty class without any error downstream: refused here,
    unless domain_classes.allow_empty_class is true. -> {class: {accession: n genes}}"""
    pf = (fam["domain_classes"].get("pfam") or {})
    if not pf:
        return {}
    want = {a for accs in pf.values() for a in accs}; n = {a: 0 for a in want}; gt = genes_table or fam["catalogue"]["genes_table"]
    for r in _rows(gt):
        for a in set((r.get("pfam") or "").split(";")) & want:
            n[a] += 1
    out = {c: {a: n[a] for a in accs} for c, accs in pf.items()}; empty = sorted(a for a, v in n.items() if v == 0)
    if empty:
        msg = f"{fam['id']}: Pfam accession(s) {', '.join(empty)} of domain_classes.pfam occur in no gene of {gt}: the class would be empty or smaller than written, silently"
        if not fam["domain_classes"].get("allow_empty_class"):
            raise FamilyDefinitionError(msg + " (correct the accession, or set domain_classes.allow_empty_class true to keep it on purpose)")
        import sys
        print("WARNING (gfcgraph.families): " + msg + " (allowed by allow_empty_class)", file=sys.stderr)
    return out


def free_mb():
    """free physical memory in MB (Windows; None where it cannot be read)"""
    try:
        import ctypes
        class M(ctypes.Structure):
            _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong)] + [(k, ctypes.c_ulonglong) for k in ("ullTotalPhys", "ullAvailPhys", "ullTotalPageFile", "ullAvailPageFile", "ullTotalVirtual", "ullAvailVirtual", "ullAvailExtendedVirtual")]
        m = M(); m.dwLength = ctypes.sizeof(M); ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m)); return m.ullAvailPhys / 1048576
    except Exception:
        return None


def preflight(fids, step, min_free_mb=1000, memory=True):
    """start of a pipeline step (L13 l13_extend, cut_*, b2, b5, b4, L14 plan / run-local): for each family the orthogroup snapshot
    is checked against the orthogroup run it names and the added Pfam accessions against the annotation table; then the memory
    stop of the tree runner (no start under min_free_mb of free memory). Stops the step with a message (exit code 3); nothing
    has been written at that point. -> {family: dict(orthogroup_run, table_md5, n_ids, domain_accessions)} for the manifest."""
    import sys
    out = {}
    try:
        for fid in fids:
            fam = get(fid); og = check_orthogroups(fam); out[fid] = dict(orthogroup_run=og["run_id"], table_md5=og["md5"], n_ids=og["n_ids"], domain_accessions=check_domain_accessions(fam))
    except FamilyDefinitionError as e:
        print(f"STOPPED before {step}: {e}. Nothing was written.", file=sys.stderr); raise SystemExit(3)
    fm = free_mb()
    if memory and min_free_mb and fm is not None and fm < float(min_free_mb):
        print(f"STOP (memory) before {step}: {fm:.0f} MB free < {float(min_free_mb):.0f} MB. Nothing was started or written; run the same command again when memory is free (--min-free-mb N to change the limit).", file=sys.stderr)
        raise SystemExit(3)
    return out


def script_args(prog, valued=(), flags=(), modes=None, argv=None, rewrite=True, description=None):
    """THE command line of every pipeline script that takes --family (0.7.3; verifier Y08a: hand parsing let '--family=NLR',
    '--Family NLR' or a bare '--family' fall back to the default families and rewrite their files). argparse without
    abbreviations: '--family X' and '--family=X' are accepted; a bare '--family', an unknown flag (any spelling) or an unknown
    family id stops the script with a message and exit code 2 before anything is read or written.
    valued / flags: names of the other options with / without a value; modes: choices of one positional argument.
    rewrite: sys.argv is rewritten in the canonical form ('--family X' as two tokens, flags as given) for code that reads it.
    -> namespace with .family_ids (the default ids when --family is absent) and .family_given."""
    import argparse, sys
    argv = sys.argv if argv is None else argv
    ap = argparse.ArgumentParser(prog=prog, allow_abbrev=False, description=description)
    if modes:
        ap.add_argument("mode", choices=list(modes))
    ap.add_argument("--family", help="family id(s) of the registry, comma-separated; default: " + ", ".join(ordered_default_ids()))
    for v in valued:
        ap.add_argument(v)
    for f in flags:
        ap.add_argument(f, action="store_true")
    ns = ap.parse_args(argv[1:])
    if ns.family is not None and not ns.family.strip(", "):
        ap.error("--family needs a family id (an empty value would fall back to the default families)")
    try:
        ns.family_ids = parse_ids(ns.family) if ns.family is not None else ordered_default_ids()
    except FamilyDefinitionError as e:
        ap.error(str(e))
    if ns.family is not None and not ns.family_ids:
        ap.error("--family needs at least one family id")
    ns.family_given = ns.family is not None
    if rewrite:
        new = [argv[0]] + ([ns.mode] if modes else []) + (["--family", ",".join(ns.family_ids)] if ns.family_given else [])
        for v in valued:
            val = getattr(ns, v.lstrip("-").replace("-", "_"))
            if val is not None:
                new += [v, val]
        new += [f for f in flags if getattr(ns, f.lstrip("-").replace("-", "_"))]
        argv[:] = new
    return ns


def refuse_overwrite(paths, overwrite, what):
    """stop (exit code 2) when one of `paths` exists and --overwrite was not given: a frozen cut, a candidate table, a state file
    or a record table is never rewritten by a command that did not say so"""
    import sys
    have = [p for p in paths if os.path.exists(p)]
    if have and not overwrite:
        print(f"STOPPED: {what} exists ({have[0]}{' and ' + str(len(have) - 1) + ' more' if len(have) > 1 else ''}); nothing was read or written. Use --overwrite to write it again, or --family <ID> for another family.", file=sys.stderr)
        raise SystemExit(2)
