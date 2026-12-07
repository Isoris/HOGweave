"""The part of the shared contract (weave-contract 0.1.0, F:/data/WeaveSuite/weavesuite/contract.py) that HOGweave writes.

A local copy on purpose: HOGweave runs without WeaveSuite on the path. tests/test_modules_contract.py compares every name
below with the contract module when that module can be imported, so a drift is seen as a failed test.
Coordinates: 0-based half-open [start0, end). A variant id is the one exception (VCF POS, 1-based)."""
import json
import os
import re

from . import NAME, VERSION, CONTRACT, COORDINATES

# (level, id prefix, rank in the upward hierarchy): the rows of the contract table that HOGweave features use.
# Decision D1 of the contract: feature id = <level>:<key>, so the prefix IS the level name.
LEVEL_TABLE = [
    ("variant", "variant", 0), ("domain", "domain", 1), ("segment", "segment", 1), ("copy", "copy", 2), ("gene", "gene", 3),
    ("cluster", "cluster", 4), ("component", "component", 5), ("tree_group", "tree_group", 5), ("hog", "hog", 5), ("copy_slot", "copy_slot", 5),
    ("orthogroup", "orthogroup", 6), ("family", "family", 7), ("locus", "locus", 8),
]
LEVELS = [r[0] for r in LEVEL_TABLE]
PREFIX = {r[0]: r[1] for r in LEVEL_TABLE}
LEVEL_OF_PREFIX = {r[1]: r[0] for r in LEVEL_TABLE}
RANK = {r[0]: r[2] for r in LEVEL_TABLE}
INTERVAL_LEVELS = ["domain", "segment", "copy", "cluster", "locus"]
GROUP_LEVELS = ["gene", "component", "tree_group", "hog", "copy_slot", "orthogroup", "family"]

STATE_VALUE = "VALUE"
MISSING_STATES = ["NOT_FOUND", "LOW_SIGNAL", "NOT_TESTABLE", "NOT_ASSESSED", "NOT_CALLED"]
STATES = [STATE_VALUE] + MISSING_STATES
NUMERIC_STATES = ["EXPECTED", "ESTIMATED", "COMPUTED", "VERIFIED", ""]
VALUE_TYPES = ["genotype_alt_count", "arrangement_alt_count", "kmer_dosage", "kmer_copy_equivalents", "word_share_found",
               "ancestry_q", "statistic"]

FEATURE_COLS = ["feature_id", "level", "label", "genome", "haplotype", "contig", "start0", "end", "strand", "coordinate_note",
                "source_tool", "source_table", "attributes"]
LINK_COLS = ["child_id", "relation", "parent_id", "evidence", "source_tool", "source_table"]
XWALK_COLS = ["feature_id", "tool", "native_id", "native_table", "note"]
VALUE_COLS = ["fish_id", "feature_id", "feature_level", "value", "value_type", "state", "missing_reason", "raw_value", "estimator",
              "quality", "numeric_state", "source_tool", "source_table"]
# words that tools write in the place of a group label and that mean "no group"; kept as text, never as a group
NO_GROUP_WORDS = ("", "unassigned", "not in network", "none", "NA", "not assessed")
# a level value that starts with one of these is a STATE TEXT of HOGweave (hoglayer.is_state), never a group id
STATE_PREFIXES = ("not assessed", "not found", "unresolved", "not in ", "isolated", "no ", "excluded", "none:", "not ")
MATURITY_TOKENS = {"[TESTED]": "TESTED", "[EXPERIMENTAL]": "EXPERIMENTAL", "[METHOD NOT YET CORRECT]": "METHOD_NOT_YET_CORRECT"}

_BODY_FORBIDDEN = re.compile(r"[\t\r\n ]")


def fid(level, body):
    """contract feature id = <prefix>:<body>; the body is the tool's own id, unchanged"""
    if level not in PREFIX:
        raise KeyError("unknown feature level: %s" % level)
    body = str(body)
    if not body or _BODY_FORBIDDEN.search(body):
        raise ValueError("feature id body is empty or holds white space: %r" % body)
    return PREFIX[level] + ":" + body


def parse_fid(feature_id):
    pre, sep, body = str(feature_id).partition(":")
    if not sep or pre not in LEVEL_OF_PREFIX or not body:
        raise ValueError("not a contract feature id: %r" % feature_id)
    return LEVEL_OF_PREFIX[pre], body


def level_of(feature_id):
    return parse_fid(feature_id)[0]


def is_state(v):
    """is this level value a state text or a no-group word (and therefore not a group id)?"""
    v = "" if v is None else str(v)
    return v in NO_GROUP_WORDS or v.startswith(STATE_PREFIXES)


def from_1based_closed(start1, end1):
    """1-based closed (GFF3, the tables of hogweave 0.1 / 0.2 and of the R15 scan) -> 0-based half-open"""
    return int(start1) - 1, int(end1)


def to_1based_closed(start0, end):
    return int(start0) + 1, int(end)


def check_interval(start0, end, what=""):
    start0, end = int(start0), int(end)
    if start0 < 0 or end <= start0:
        raise ValueError("not a 0-based half-open interval: [%d, %d) %s" % (start0, end, what))
    return start0, end


def variant_id(contig, pos1, ref, alt):
    """variant:<contig>:<POS as in the VCF, 1-based>:<REF>:<ALT>; a symbolic allele without <>"""
    return fid("variant", "%s:%d:%s:%s" % (contig, int(pos1), ref, str(alt).strip("<>")))


def value_row(fish_id, feature_id, value, value_type, state=STATE_VALUE, missing_reason="", raw_value="", estimator="",
              quality="", numeric_state="", source_tool="", source_table=""):
    """one fish x feature cell. Only state VALUE carries a number; every other state is missing WITH its reason, never 0."""
    if state not in STATES:
        raise ValueError("unknown state %r" % state)
    if value_type not in VALUE_TYPES:
        raise ValueError("unknown value type %r" % value_type)
    if state == STATE_VALUE:
        if value in ("", None):
            raise ValueError("state VALUE needs a value (%s, %s)" % (fish_id, feature_id))
        if missing_reason:
            raise ValueError("state VALUE carries no missing reason")
    else:
        if not missing_reason:
            raise ValueError("a missing state needs its reason (%s, %s, %s)" % (fish_id, feature_id, state))
        if raw_value in ("", None) and value not in ("", None):
            raw_value = value
        value = ""
    return dict(fish_id=fish_id, feature_id=feature_id, feature_level=level_of(feature_id), value=value, value_type=value_type,
                state=state, missing_reason=missing_reason, raw_value=raw_value, estimator=estimator, quality=quality,
                numeric_state=numeric_state, source_tool=source_tool, source_table=source_table)


# --------------------------------------------------------------------------------------------- tables
PROV_PREFIX = "#weave-provenance: "


def provenance(step, tool_version=VERSION, module="", inputs=(), parameters=None, **extra):
    d = dict(contract=CONTRACT, written_by=NAME, tool="HOGweave" + ((" " + module) if module else ""), tool_version=tool_version,
             step=step, coordinates=COORDINATES, inputs=[str(x).replace("\\", "/") for x in inputs], parameters=parameters or {})
    d.update(extra)
    return d


def _cell(v):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, float):
        return "%.6g" % v
    if isinstance(v, (dict, list, tuple)):
        return json.dumps(v, ensure_ascii=False, sort_keys=True)
    return str(v).replace("\t", " ").replace("\r", " ").replace("\n", " ")


def write_tsv(path, rows, cols, prov=None, comments=()):
    """the contract file form: `#weave-provenance: {json}` line, # comment lines, header, rows; LF; written through .part"""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + ".part"
    n = 0
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        if prov is not None:
            fh.write(PROV_PREFIX + json.dumps(prov, ensure_ascii=False, sort_keys=True) + "\n")
        fh.write("# coordinates: %s\n" % COORDINATES)             # one fixed header line in every table (request CR-ALL-1 of the integration lane)
        for c in comments:
            fh.write("# " + str(c).replace("\n", " ") + "\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(_cell(r.get(c, "")) for c in cols) + "\n")
            n += 1
    os.replace(tmp, path)
    return n


def read_tsv(path, with_meta=False):
    """-> rows (list of dict); with_meta -> (rows, columns, provenance or None, comment lines). Lines that start with # before
    the header are comments (the tables of hogweave 0.1 / 0.2 carry such lines too)."""
    prov, cols, rows, comments = None, None, [], []
    with open(path, "rt", encoding="utf-8-sig", newline="") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if cols is None and line.startswith(PROV_PREFIX):
                prov = json.loads(line[len(PROV_PREFIX):])
                continue
            if cols is None and line.startswith("#"):
                comments.append(line)
                continue
            if cols is None:
                cols = line.split("\t")
                continue
            if not line:
                continue
            f = line.split("\t")
            rows.append(dict(zip(cols, f + [""] * (len(cols) - len(f)))))
    return (rows, cols or [], prov, comments) if with_meta else rows


def memory_gate(min_free_mb=1200, wait_minutes=30, log=print):
    """wait until `min_free_mb` of physical memory are free (lane rule); starts nothing else, stops nothing. Without psutil: no gate."""
    try:
        import psutil
    except ImportError:
        return None
    import time
    t0 = time.time()
    while True:
        free = psutil.virtual_memory().available / 2 ** 20
        if free >= min_free_mb:
            return free
        if time.time() - t0 > wait_minutes * 60:
            raise SystemExit("memory gate: %d MB free, %d MB needed, after %g min: not started" % (free, min_free_mb, wait_minutes))
        log("memory gate: %d MB free, waiting for %d MB" % (free, min_free_mb))
        time.sleep(20)
