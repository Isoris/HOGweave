"""Reissue of candidate copy ids whose embedded coordinates are not the coordinates of the row (delegated resolution WL88-Q6-candidate-ids of 8 Dec 2026:
"reissue ... at the next version, keeping the old ids as aliases in the crosswalk"). PREPARED here: a plan and the alias
rows are written; no stored table is rewritten, and the exports use the new ids only when the plan is given (--id-aliases).

Cause {definition} (gfcgraph.copies._copy_id): a copy without a gene id of the first annotation source gets the id
`<Hap>:<source>:<contig>:<start>-<end>:<strand>` from the interval of its ANCHOR evidence record (first source of the order,
then the first record by start), while `start` / `end` of the row are the merged interval of ALL evidence records of the copy.
For a copy with one evidence record the two are equal; for a copy merged from several records they differ. The id is a name
of the anchor record: no tool may read a coordinate out of it.

New id: `<Hap>:<source>:<contig>:<row start>-<row end>:<strand>`, coordinates 1-based closed as in the stored tables (the form
of the other candidate ids). A new id that already names another copy is not issued (state in the plan). Ids that agree with
their row are not touched. The coordinates of a feature stay in the columns; the contract never reads them from an id."""
import collections
import os
import re

from . import contract as K
from . import maturity as MT
from .plugin import check_row, CHECK_COLS

CANDIDATE = re.compile(r"^(?P<hap>[A-Za-z0-9]+):(?P<source>[^:]+):(?P<contig>[^:]+):(?P<start>\d+)-(?P<end>\d+):(?P<strand>[+\-.])$")
PLAN_COLS = ["old_copy_id", "new_copy_id", "state", "haplotype", "source", "contig", "id_start", "id_end", "row_start", "row_end", "start_difference", "end_difference",
             "difference_class", "cause", "source_table"]
CAUSE = ("{definition}: the id was built from the interval of the anchor evidence record (gfcgraph.copies._copy_id); the row holds the merged interval of all "
         "evidence records of the copy")


def difference_class(ds, de):
    """ds = id start - row start; de = id end - row end"""
    if ds == 0 and de == 0:
        return "same"
    if ds == 0 and abs(de) == 1 or de == 0 and abs(ds) == 1:
        return "one end differs by 1 bp"
    if ds >= 0 and de <= 0:
        return "row interval contains the id interval"
    if ds <= 0 and de >= 0:
        return "id interval contains the row interval"
    return "intervals overlap or are apart"


def plan(rows, id_col="copy_id", start_col="start", end_col="end", contig_col=None, source_table=""):
    """rows of a copy table (1-based closed start / end) -> (plan rows for the candidate ids that differ from their row, counts)"""
    contig_col = contig_col or ("chromosome" if rows and "chromosome" in rows[0] else "chrom" if rows and "chrom" in rows[0] else "contig")
    ids = {r[id_col] for r in rows}
    out, n_cand, n_stranded = [], 0, 0
    issued = collections.Counter()
    for r in rows:
        m = CANDIDATE.match(r[id_col])
        if not m:
            continue
        n_cand += 1
        n_stranded += m.group("strand") in "+-"
        ds, de = int(m.group("start")) - int(r[start_col]), int(m.group("end")) - int(r[end_col])
        if ds == 0 and de == 0:
            continue
        new = "%s:%s:%s:%d-%d:%s" % (m.group("hap"), m.group("source"), r.get(contig_col) or m.group("contig"), int(r[start_col]), int(r[end_col]), m.group("strand"))
        issued[new] += 1
        out.append(dict(old_copy_id=r[id_col], new_copy_id=new, state="", haplotype=m.group("hap"), source=m.group("source"), contig=r.get(contig_col) or m.group("contig"),
                        id_start=m.group("start"), id_end=m.group("end"), row_start=r[start_col], row_end=r[end_col], start_difference=ds, end_difference=de,
                        difference_class=difference_class(ds, de), cause=CAUSE, source_table=source_table))
    for p in out:
        if p["new_copy_id"] in ids:
            p["state"] = "not reissued: the new id already names another copy of the table"
        elif issued[p["new_copy_id"]] > 1:
            p["state"] = "not reissued: two copies would get the same new id"
        else:
            p["state"] = "reissue at the next version; old id kept as an alias"
    # the integration lane counted the ids that end with + or - (its pattern); ids of records without a strand (".") are candidate ids too
    counts = dict(candidate_ids=n_cand, differing=len(out), candidate_ids_with_a_strand=n_stranded, differing_with_a_strand=sum(p["old_copy_id"][-1] in "+-" for p in out), to_reissue=sum(p["state"].startswith("reissue") for p in out),
                  by_class=dict(collections.Counter(p["difference_class"] for p in out)), by_source=dict(collections.Counter(p["source"] for p in out)))
    return out, counts


def alias_rows(plan_rows, native_table=""):
    """crosswalk rows: the contract id of the new copy id <-> the old id as an alias"""
    return [dict(feature_id=K.fid("copy", p["new_copy_id"]), tool="HOGweave", native_id=p["old_copy_id"], native_table=native_table or p["source_table"],
                 note="alias: copy id of the stored tables until the reissue (the id of the anchor evidence record)") for p in plan_rows if p["state"].startswith("reissue")]


def mapping(plan_rows):
    return {p["old_copy_id"]: p["new_copy_id"] for p in plan_rows if p["state"].startswith("reissue")}


def read_mapping(path):
    return mapping(K.read_tsv(path))


def cmd_reissue(a):
    row = MT.lookup("export", "reissue-ids")
    MT.announce("export", "reissue-ids")
    rows = K.read_tsv(a.copies)
    pl, counts = plan(rows, a.id_column, a.start_column, a.end_column, a.contig_column or None, os.path.basename(a.copies))
    W = MT.Writer(a.out, row)
    prov = K.provenance("plan of the reissue of candidate copy ids", module="export", inputs=[a.copies], parameters=dict(expected_differing=a.expect_differing))
    head = ["PREPARED ONLY: no stored table is rewritten; start / end of the copy table are 1-based closed, and so are the numbers inside the ids",
            "cause " + CAUSE]
    W(os.path.join(a.out, "copy_id_reissue_plan.tsv"), pl, PLAN_COLS, prov, head)
    W(os.path.join(a.out, "crosswalk_aliases.tsv"), alias_rows(pl, os.path.basename(a.copies)), K.XWALK_COLS, prov, head)
    ch = [check_row("candidate ids = ids of the form <Hap>:<source>:<contig>:<start>-<end>:<strand>", "by construction", counts["candidate_ids"], counts["candidate_ids"]),
          check_row("plan rows by difference class add up", "partition invariant", counts["differing"], sum(counts["by_class"].values())),
          check_row("no new id is issued twice or collides with an id of the table", "partition invariant", counts["to_reissue"],
                    len({p["new_copy_id"] for p in pl if p["state"].startswith("reissue")} - {r[a.id_column] for r in rows}))]
    if a.expect_candidates >= 0:
        ch.append(check_row("candidate ids in the table = the count recorded by the integration lane", "external known answer", a.expect_candidates, counts["candidate_ids_with_a_strand"],
                            "the recorded count is of ids that end with + or -; ids of records without a strand are counted in candidate_ids"))
    if a.expect_differing >= 0:
        ch.append(check_row("ids that differ from their row = the count recorded by the integration lane", "external known answer", a.expect_differing, counts["differing_with_a_strand"],
                            "same scope: ids that end with + or -"))
    W(os.path.join(a.out, "CHECKS.tsv"), ch, CHECK_COLS, prov)
    W.finish(prov)
    print("candidate ids %(candidate_ids)d (%(candidate_ids_with_a_strand)d with a strand); differing from their row %(differing)d (%(differing_with_a_strand)d with a strand); to reissue %(to_reissue)d; by class %(by_class)s; by source %(by_source)s" % counts)
    for c in ch:
        print("  [%s] (%s) %s: expected %s, observed %s" % (c["result"], c["check_kind"], c["check"], c["expected"], c["observed"]))
    return 1 if any(c["result"] != "pass" for c in ch) else 0


def add_commands(sub):
    r = sub.add_parser("reissue-ids", help="plan of the reissue of candidate copy ids whose embedded coordinates differ from the row (prepared; nothing is rewritten)")
    r.add_argument("--copies", required=True, help="copy table with copy_id, start, end (1-based closed), e.g. tables/copies.tsv of a run or a levels_per_copy table")
    r.add_argument("--out", required=True)
    r.add_argument("--id-column", default="copy_id")
    r.add_argument("--start-column", default="start")
    r.add_argument("--end-column", default="end")
    r.add_argument("--contig-column", default="")
    r.add_argument("--expect-candidates", type=int, default=-1, help="recorded count of candidate ids that end with + or - (external known answer)")
    r.add_argument("--expect-differing", type=int, default=-1, help="recorded count of ids that differ from their row (external known answer)")
    r.set_defaults(func=cmd_reissue)
