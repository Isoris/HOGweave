"""cardrecords: the family locus cards as records for a knowledge store (ROS3) or any other reader (28 Dec 2026, lane WL142; format agreed with the ROS3 side).

  <out>/CARDS.jsonl    one line per family: copies, clusters, groups, links, copies without a link, tested patterns, address of the picture
  <out>/HEADER.json    dataset, assemblies, rules, grades, tables with md5 and grain, what must never be concluded, md5 of CARDS.jsonl
Nothing is computed here. The dataset file (JSON) says what the tables cannot: schema of the copy ids, assemblies with accession and organism, meaning
of the link grades, evidence behind family and group. A fact that is not known is listed in open_points; it is never filled by the tool.

A copy without a link: no_detected_match when its cluster has a link to another haplotype (so the clusters were compared), otherwise not_assessed.
Neither is a loss. searched_cluster_ids names the clusters that its cluster was compared with. The picture is named only when it lies inside <out>.
0.2 (28 Dec 2026): searched_cluster_ids, family_ids and group_ids with source and revision, protein_id, picture inside the folder. A pattern that could not be tested carries its reason and no P. Labels are text and join nothing."""
import collections
import hashlib
import json
import math
import os
import re

from . import familycard as FC

SCHEMA, SCHEMA_VERSION = "weave.family_card", "0.2"
LINK_STATES = ("candidate", "supported", "ambiguous", "contradicted", "rejected", "unassessable")
EVIDENCE = ("lineage_group", "tree", "sequence_similarity", "domain_architecture", "microsynteny", "exon_structure", "function")
NEVER = ["no link = the copy was lost", "low dosage = the copy is missing (it can be a diverged copy)", "dosage = copy number", "not assessed = no difference", "a tested pattern = a cause or a trait"]
TESTS = dict(group_neighbours=("number of neighbouring copies of one group", "labels permuted along the cluster", "two-sided"), strand_neighbours=("number of neighbouring copies on one strand", "labels permuted along the cluster", "two-sided"),
             low_neighbours=("number of neighbouring low copies", "low copies permuted among the readable copies of the cluster", "one-sided (more)"), order_kept=("Kendall tau between the ranks of linked copies", "partners permuted", "two-sided on |tau|"))


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def number(v):
    """text of a table -> number, text or None (empty). A code such as 007 stays text; inf has no JSON number and stays text"""
    s = "" if v is None else str(v).strip()
    if s in ("", "nan", "NaN", "None", "NA", "N/A"):
        return None
    if re.fullmatch(r"-?(0|[1-9]\d*)", s):
        return int(s)
    if re.fullmatch(r"-?(0|[1-9]\d*)?(\.\d*)?([eE][-+]?\d+)?", s) and re.search(r"\d", s) and not s.lower().startswith("e"):
        x = float(s)
        return x if math.isfinite(x) else s
    return v


def read_dataset(path, haps):
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    for k in ("dataset", "assemblies", "copy_ids", "family_ids", "group_ids", "cluster_rule", "group_rule", "membership_evidence"):
        if not d.get(k):
            raise FC.CardError("dataset file: %s is missing" % k)
    keys = [a.get("key") for a in d["assemblies"]]
    if sorted(keys) != sorted(haps):
        raise FC.CardError("dataset file: assemblies %s, copies table %s" % (sorted(map(str, keys)), sorted(haps)))
    for a in d["assemblies"]:
        if not a.get("organism") or not (a.get("accession") or (a.get("name") and a.get("fasta_md5"))):
            raise FC.CardError("dataset file: assembly %s needs an organism and an accession, or a name with fasta_md5" % a["key"])
        if a.get("accession") and not re.search(r"\.\d+$", a["accession"]):
            raise FC.CardError("dataset file: accession %s has no version" % a["accession"])
    for i in ("copy_ids", "family_ids", "group_ids"):
        for k in ("source", "revision"):
            if not d[i].get(k):
                raise FC.CardError("dataset file: %s.%s is missing" % (i, k))
    for k in ("family", "group"):
        bad = set(d["membership_evidence"].get(k, [])) - set(EVIDENCE)
        if bad or not d["membership_evidence"].get(k):
            raise FC.CardError("dataset file: membership_evidence.%s must be one or more of %s" % (k, ", ".join(EVIDENCE)))
    for g, r in (d.get("link_grades") or {}).items():
        if r.get("state") not in LINK_STATES or not r.get("meaning"):
            raise FC.CardError("dataset file: link grade %s needs a meaning and a state (%s)" % (g, " | ".join(LINK_STATES)))
    return d


def link_state(l, grades):
    if l.get("grade"):
        if l["grade"] not in grades:
            raise FC.CardError("link grade %s has no meaning in the dataset file" % l["grade"])
        s = grades[l["grade"]]["state"]
        if (s == "contradicted") != (l["support"] == "contradicted"):
            raise FC.CardError("link %s - %s: grade %s means %s, but support says %s" % (l["copy_a"], l["copy_b"], l["grade"], s, l["support"]))
        return s
    return dict(supported="supported", contradicted="contradicted").get(l["support"], "candidate")


def patterns(folder, copies):
    """family -> tested and not testable patterns, from the tables of cardpatterns"""
    out, tables = collections.defaultdict(list), []
    if not folder:
        return out, tables
    for n in ("PATTERNS_CLUSTERS.tsv", "PATTERNS_PAIRS.tsv"):
        p = os.path.join(folder, n)
        _, rows = FC._rows(p)
        with open(p, encoding="utf-8") as fh:
            m = re.search(r"draws (\d+), seed (\d+)", "".join(l for l in fh if l.startswith("#")))
        if not m:
            raise FC.CardError("%s: draws and seed are not in the header" % n)
        tables.append(p)
        pair = "tau" in rows[0] if rows else False
        count = collections.Counter("order_kept" if pair else r["pattern"] for r in rows if r["state"] == "TESTED")
        clusters = {c["cluster"]: c["family"] for c in copies.values() if c["cluster"]}
        for r in rows:
            scope = [r["cluster_a"], r["cluster_b"]] if pair else [r["cluster"]]
            if any(clusters.get(s) != r["family"] for s in scope):
                raise FC.CardError("%s: cluster %s is not a cluster of family %s in the copies table" % (n, scope[0], r["family"]))
            name = "order_kept" if pair else r["pattern"]
            what, null, side = TESTS[name]
            d = dict(pattern=name, clusters=scope, state=r["state"].lower())
            if r["state"] == "TESTED":
                k = number(r["links_used"] if pair else r["copies_used"])
                d.update(estimated=what, effect=number(r["tau"] if pair else r["observed"]), expected_under_null=None if pair else number(r["expected"]), interval=None, interval_reason="the test gives no interval", n=k,
                         n_unit="one-to-one links" if pair else "copies", P=float(r["P"]), q=float(r["q"]), correction="Benjamini-Hochberg inside this pattern", tests_in_family=count[name], null_model=null, side=side,
                         draws="all permutations" if pair and k <= 7 else int(m[1]), seed=None if pair and k <= 7 else int(m[2]))
                if pair:
                    d["limit"] = "kept order is partly built in when links were chosen with the help of neighbouring genes; the sign follows the direction in which the sequences were written"
            else:
                d["reason"] = r["reason"]
            out[r["family"]].append(d)
    return out, tables


def card(fam, cs, links, dom, d, pats, picture):
    linked = {c for l in links for c in (l["copy_a"], l["copy_b"])}
    of, compared = {c["copy_id"]: c["cluster"] for c in cs}, collections.defaultdict(set)
    for l in links:
        a, b = of[l["copy_a"]], of[l["copy_b"]]
        if a and b:
            compared[a].add(b)
            compared[b].add(a)
    cs = sorted(cs, key=lambda c: (c["haplotype"], c["contig"], c["start0"], c["end"], c["copy_id"]))
    rows, none, cl = [], [], collections.OrderedDict()
    ev = d["membership_evidence"]
    for c in cs:
        r = dict(copy_id=c["copy_id"], assembly=c["haplotype"], gene_id=c.get("gene_id") or None, protein_id=c.get("protein_id") or None, contig=c["contig"], start0=c["start0"], end=c["end"], strand=c["strand"], group_id=c["group"] or None, cluster_id=c["cluster"] or None, label=c["description"] or None,
                 membership_evidence=sorted(set(ev["family"]) | (set(ev["group"]) if c["group"] else set())))
        x = dom.get(c["copy_id"])
        r["domains"] = x
        if not x:
            r["domains_reason"] = "no row in the domain table; not evidence that the protein has no domain"
        read = c["reading"] == "readable"
        r["dosage"] = dict(reading=c["reading"], median=c["dosage_median"] if read else None, n_samples_read=int(c["n_samples"]) if read else None, n_low=int(c["n_low"]) if read else None)
        if not read and c.get("reading_reason"):
            r["dosage"]["reason"] = c["reading_reason"]
        rows.append(r)
        if c["cluster"]:
            q = cl.setdefault(c["cluster"], dict(cluster_id=c["cluster"], assembly=c["haplotype"], contig=c["contig"], copies=0, readable=0))
            q["copies"] += 1
            q["readable"] += read
        if c["copy_id"] not in linked:
            none.append(dict(copy_id=c["copy_id"], state="no_detected_match", searched_cluster_ids=sorted(compared[c["cluster"]])) if c["cluster"] in compared else
                        dict(copy_id=c["copy_id"], state="not_assessed", reason="its cluster has no link to a cluster of another haplotype" if c["cluster"] else "not in a cluster"))
    lk = [dict(copy_a=l["copy_a"], copy_b=l["copy_b"], state=link_state(l, d.get("link_grades") or {}), grade=l.get("grade") or None, support={k: number(v) for k, v in l.items() if k not in ("copy_a", "copy_b", "grade", "support") and number(v) is not None}) for l in links]
    return dict(schema=SCHEMA, schema_version=SCHEMA_VERSION, family_id=fam, copies=rows, clusters=list(cl.values()), groups=sorted({c["group"] for c in cs if c["group"]}), links=lk, copies_without_link=none, patterns=pats, picture=picture)


def run(copies, links, domains, dataset, out, pattern_dir="", cards_dir="", tables=(), sources=(), families=None, unused=None):
    haps = sorted({c["haplotype"] for c in copies.values()})
    d = read_dataset(dataset, haps)
    os.makedirs(out, exist_ok=True)
    rel = lambda p: os.path.relpath(p, out).replace("\\", "/")
    dom = {c: [dict(accession=a, start=x, end=y, protein_length=n) for n, a, x, y, _ in v] for c, v in domains.items()}
    pats, used = patterns(pattern_dir, copies)
    F, L = collections.OrderedDict(), collections.defaultdict(list)
    for c in sorted(copies.values(), key=lambda c: c["family"]):
        if " " in c["copy_id"] or "#" in c["copy_id"]:
            raise FC.CardError("copy_id %r holds a blank or #" % c["copy_id"])
        F.setdefault(c["family"], []).append(c)
    for l in links:
        L[copies[l["copy_a"]]["family"]].append(l)
    if families:
        F = collections.OrderedDict((f, F[f]) for f in families)
    tabs = []
    for t in tables:
        miss = [k for k in ("path", "grain", "columns") if not t.get(k)]
        if miss:
            raise FC.CardError("dataset file: table %s without %s" % (t.get("path"), miss[0]))
        p = os.path.join(os.path.dirname(os.path.abspath(dataset)), t["path"])
        if not os.path.isfile(p):
            raise FC.CardError("table %s is not there" % t["path"])
        tabs.append(dict(t, path=rel(p), md5=md5(p)))
    n, p = collections.Counter({"link not used, " + k: v for k, v in (unused or {}).items()}), os.path.join(out, "CARDS.jsonl")
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        for f, cs in F.items():
            pic = os.path.join(cards_dir, re.sub(r"[^A-Za-z0-9._-]", "_", f) + ".png") if cards_dir else ""
            c = card(f, cs, L[f], dom, d, pats.get(f, []), rel(pic) if pic and os.path.isfile(pic) and not rel(pic).startswith("..") else None)
            fh.write(json.dumps(c, ensure_ascii=False, allow_nan=False) + "\n")
            n["families"] += 1
            n["copies"] += len(c["copies"])
            n["links"] += len(c["links"])
            n["clusters"] += len(c["clusters"])
            n["without picture"] += c["picture"] is None
            for x in c["links"]:
                n["link " + x["state"]] += 1
            for x in c["copies_without_link"]:
                n["copy " + x["state"]] += 1
            for x in c["patterns"]:
                n["pattern " + x["state"]] += 1
    head = dict(schema=SCHEMA, schema_version=SCHEMA_VERSION, **{k: v for k, v in d.items() if k not in ("tables", "schema", "schema_version")})
    head.update(counts=dict(n), cards_file="CARDS.jsonl", cards_md5=md5(p), coordinates="0-based half-open; domains in residues, 1-based inclusive", tables=tabs, never_conclude=NEVER + [x for x in d.get("never_conclude", []) if x not in NEVER],
                sources=[dict(file=os.path.basename(s), md5=md5(s)) for s in list(sources) + used if s])
    h = os.path.join(out, "HEADER.json")
    with open(h, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(head, fh, indent=1, ensure_ascii=False, allow_nan=False)
    with open(p, encoding="utf-8") as fh:
        text = fh.read()
    with open(h, encoding="utf-8") as fh:
        text += fh.read()
    if re.search(r'"[A-Za-z]:[\\/]|/home/|/Users/|\\\\Users\\\\', text):                          # the files are made to be shared
        raise FC.CardError("a full path of this computer is in the records; use file names in the dataset file")
    return n
