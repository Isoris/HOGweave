"""fc05_controls.inputs - read the real inputs. ONE input path decides which cluster calls are used: `clusters` in the
inputs JSON (or --clusters on the command line). Today = the W32 cluster table of record (M047 500-kb rule, pre-freeze
catalogue); later = the F-C04 rank-first calls. Column names are found through ALIASES; a table with other names gets a
sidecar file `<table>.colmap.json` ({"our_name": "their_name"}), so no code changes. Standard library only."""
import csv, gzip, json, os
from .matcher import Cluster, Points, Evidence

ALIASES = {
    "cluster_id": ["cluster_id", "locus_id", "R4_locus", "locus", "id"],
    "group": ["gfc_id", "group", "family_id", "label_id", "unit_id", "family"],
    "hap": ["hap", "haplotype"],
    "chrom": ["chrom", "chr", "seqid"],
    "start": ["start", "locus_start", "lo"],
    "end": ["end", "locus_end", "hi"],
    "members": ["gids", "members", "member_ids", "copy_ids", "gene_ids"],
    "n_members": ["copies", "n_members", "n_copies", "n_genes"],
    "kind": ["kind", "R4_locus_kind", "locus_kind"],
}
REQUIRED = ["cluster_id", "group", "hap", "chrom", "start", "end"]


def read_tsv(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


MEMBER_ALIASES = {"cluster_id": ALIASES["cluster_id"] + ["cluster"], "member": ["copy_id", "gene_id", "gid", "member", "rank_gene_id"]}


def load_clusters(path, kinds=None, members_path=None, where=None, min_members=None):
    """-> [Cluster]. `kinds`: keep only rows whose kind column is in this list (e.g. ["cluster"]) when the table has one.
    Members: a column of the cluster table (ids joined by ; or ,), or a second table with one row per (cluster, member):
    `members_path`, else `<table>.members.tsv` when it exists. Without members the composition line (A) cannot be computed:
    that is an error, never a silent 'no shared orthogroups'. A member id written '<hap>:<gene id>' is read as the gene id."""
    rows = read_tsv(path)
    if where:                                             # row filter on any column of the table, e.g. {"delta_r_max": "2"}
        miss = [k for k in where if rows and k not in rows[0]]
        if miss:
            raise ValueError(f"cluster table {path}: filter column(s) {miss} not in the table")
        rows = [r for r in rows if all(r[k] == str(v) for k, v in where.items())]
    if not rows:
        raise ValueError(f"empty cluster table (after filters {where}): {path}")
    cm = {}
    side = str(path) + ".colmap.json"
    if os.path.exists(side):
        cm = json.load(open(side, encoding="utf-8"))
    for k, al in ALIASES.items():
        if k not in cm:
            hit = [a for a in al if a in rows[0]]
            if hit:
                cm[k] = hit[0]
    miss = [k for k in REQUIRED if k not in cm]
    if miss:
        raise ValueError(f"cluster table {path}: no column for {miss}; columns are {list(rows[0])}; add {side}")
    hapmap = {"gar": "Gar", "mac": "Mac"}
    ext = None
    if "members" not in cm:
        mp = members_path or (str(path) + ".members.tsv" if os.path.exists(str(path) + ".members.tsv") else None)
        if not mp:
            raise ValueError(f"cluster table {path}: no member column ({ALIASES['members']}) and no member table (--cluster-members or {path}.members.tsv)")
        mrows = read_tsv(mp); mc = {k: [a for a in al if a in mrows[0]] for k, al in MEMBER_ALIASES.items()}
        if not mc["cluster_id"] or not mc["member"]:
            raise ValueError(f"member table {mp}: needs a cluster id column and a member column; columns are {list(mrows[0])}")
        ext = {}
        for r in mrows:
            ext.setdefault(r[mc["cluster_id"][0]], []).append(r[mc["member"][0]])
        cm["members"] = f"table {mp} ({mc['cluster_id'][0]}, {mc['member'][0]})"
    out = []
    for r in rows:
        if kinds and "kind" in cm and r[cm["kind"]] not in kinds:
            continue
        hap = hapmap.get(r[cm["hap"]].lower(), r[cm["hap"]])
        mem = ext.get(r[cm["cluster_id"]], []) if ext is not None else [x for x in r[cm["members"]].replace(",", ";").split(";") if x]
        mem = tuple(x[len(hap) + 1:] if x.startswith(hap + ":") else x for x in mem)
        out.append(Cluster(r[cm["cluster_id"]], r[cm["group"]], hap, r[cm["chrom"]], int(float(r[cm["start"]])), int(float(r[cm["end"]])), mem,
                           int(float(r[cm["n_members"]])) if "n_members" in cm and r[cm["n_members"]] != "" else len(mem)))
        out[-1].member_set = r.get("member_set", "")
    if min_members:
        out = [c for c in out if c.n_members >= int(min_members)]
    bad = sorted({c.hap for c in out} - {"Gar", "Mac"})
    if bad:
        raise ValueError(f"haplotype values {bad} are not Gar / Mac")
    best = {}
    for c in out:                                         # largest per (group, hap): most members, then position (rule of W32 step 03)
        k = (c.group, c.hap)
        if k not in best or (-c.n_members, c.chrom, c.start) < (-best[k].n_members, best[k].chrom, best[k].start):
            best[k] = c
    for c in best.values():
        c.is_largest = True
    return out, cm


def load_synhits(path, genome1="fClaHybGar"):
    rows = []
    with gzip.open(path, "rt") as fh:
        for x in csv.DictReader(fh, delimiter="\t"):
            if x["isAnchor"] == "TRUE" and x["genome1"] == genome1:
                rows.append((x["chr1"], (int(float(x["start1"])) + int(float(x["end1"]))) // 2, x["chr2"], (int(float(x["start2"])) + int(float(x["end2"]))) // 2))
    g = Points(rows)
    return {"Gar": g, "Mac": g.reverse()}


def load_m105(path):
    rows = []
    for t in read_tsv(path):
        if t["class"] in ("one-to-one", "partial", "one-to-many") and t["counterpart_chr"] != "":
            gid = t["locus"][5:] if t["locus"].startswith("gene-") else t["locus"]
            rows.append((t["chr"], (int(t["start"]) + int(t["end"])) // 2, t["counterpart_chr"], (int(t["counterpart_start"]) + int(t["counterpart_end"])) // 2, gid))
    return Points(rows)


def _locus(s):
    ch, r = s.rsplit(":", 1); a, b = r.split("-")
    return ch, int(a), int(b)


def load_real(cfg_path, clusters_path=None, kinds=None, members_path=None):
    """-> (clusters, Evidence, info). cfg = inputs JSON (see config\\inputs_w32_2026-11-30.json)."""
    cfg = json.load(open(cfg_path, encoding="utf-8"))
    cpath = clusters_path or cfg["clusters"]
    clusters, cm = load_clusters(cpath, kinds or cfg.get("cluster_kinds"), members_path or cfg.get("cluster_members"))
    B = load_synhits(cfg["genespace_synhits"])
    C1 = {"Gar": load_m105(cfg["m105_gar_to_mac"]), "Mac": load_m105(cfg["m105_mac_to_gar"])}
    og = {"Gar": {}, "Mac": {}}
    if cfg.get("orthogroups"):
        for r in read_tsv(cfg["orthogroups"]):
            og[r["hap"]][r["gid"]] = r["og"]
    mem = {}
    if cfg.get("members"):
        for r in read_tsv(cfg["members"]):
            mem.setdefault((r["group"], r["hap"]), set()).add(r["gid"])
    km = []
    if cfg.get("kmer_pairs"):
        for r in read_tsv(cfg["kmer_pairs"]):
            if r["C2_kmer_GarToMac"] == "True" or r["C2_kmer_MacToGar"] == "True":
                km.append((_locus(r["Gar_locus"]), _locus(r["Mac_locus"]), r.get(cfg.get("kmer_pairs_group_column") or "", "")))
    ev = Evidence(B, C1, og, mem, km, cfg.get("label", ""))
    info = dict(clusters_path=cpath, colmap=cm, n_clusters=len(clusters), n_B=B["Gar"].n, n_C1={h: C1[h].n for h in C1},
                n_kmer_pairs=len(km), n_groups_with_members=len(mem), label=cfg.get("label", ""))
    return clusters, ev, info
