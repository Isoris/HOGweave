"""igh: the immunoglobulin heavy-chain (IgH) module of HOGweave, a profile of hogweave_modules.complexlocus.

The IgH locus is a complex multigene family: hundreds of V gene segments, J segments and constant (C) regions, which
annotation transfer and orthogroups split or merge. This module does NOT call segments again. It reads the germline scan
of the first manuscript (review item R15, 19 Nov 2026: DIAMOND blastx of IMGT V-REGION and constant-domain proteins on both
haplotypes, V-REGION realignment, recombination signal search, F / ORF / P classes, J scan 5' of the IGHM-like regions) and
gives its segments what the copies of the other families have: stable ids, groups, levels, checks and exports.

Segment definitions kept from the scan (not changed here):
  V   counted when the candidate has a recombination signal, or lies within 150 kb of two candidates of its class that have one;
      functional class F / ORF / P by sequence (IMGT categories on V-REGION and signal only; leader, splice sites and expression not assessed)
  J   scanned within 60 kb 5' of each IGHM-like constant region
  C   constant-domain hits merged within 15 kb, bitscore >= 50; the role (Cmu, partial Cmu, Cmu-like) comes from the configuration
  D   NOT CALLED by the scan: every D count is the state 'not assessed', never 0
  locus = V segments of one class on one contig, single linkage <= 500 kb; reported from 3 V segments

Commands
  hogweave igh build --config config/igh_fclahyb.json --out <folder>
        segments.tsv, loci.tsv, arrangement.tsv, arrangement_comparison.tsv, counts.tsv, pairs.tsv, pair_summary.tsv,
        features.tsv, links.tsv, crosswalk.tsv, feature_annotation.tsv, CHECKS.tsv, CONTROLS.tsv,
        and, when the configuration names deletion calls: values.tsv, segment_measurability.tsv
The per-fish table holds what exists: genotypes of deletion calls over the IGH locus of the haplotype that is the frame of
the population reads. A segment without a call has NO per-fish value (state and reason in segment_measurability.tsv)."""
import collections
import json
import os

from . import NAME, VERSION, CONTRACT
from . import contract as K
from . import complexlocus as CL
from . import maturity as MT
from .plugin import check_row, CHECK_COLS, ANNOT_BASE_COLS, summarise_checks

LEVELS_WRITTEN = ["segment", "cluster", "component", "family", "variant"]
TOOL = "HOGweave"
MODULE = "igh"
CLS = "IGH"
ANNOT_COLS = ANNOT_BASE_COLS + ["label", "class", "segment_type", "functional_class", "role", "gene_family", "cluster", "locus_state", "component", "rank_on_contig",
                                "rank_5to3", "reference_label", "pair_state", "partner", "partner_identity", "orthogroup", "hog", "tree_group", "source_tool", "source_table"]
COUNT_COLS = ["haplotype", "class", "locus", "segment_type", "functional_class", "n", "state"]
PAIR_COLS = ["locus_pair", "a_segment", "b_segment", "a_rank", "b_rank", "identity", "a_functional_class", "b_functional_class"]
PSUM_COLS = ["locus_pair", "n_a", "n_b", "n", "share_a", "share_b", "identity_mid", "spearman_rho", "collinear_chain", "collinear_share", "method"]
MEAS_COLS = ["segment_id", "haplotype", "state", "reason", "n_overlapping_calls", "calls"]
D_STATE = "not assessed: D segments were not called by the source analysis"
SEG_VALUE_ESTIMATOR = ("ALT allele count of the depth-supported deletion call(s) that overlap the segment (maximum over calls); "
                       "0 = no deleted allele called for this fish; a deletion genotype, not a copy number")


def _tsv(path):
    return K.read_tsv(path)


def load_config(path):
    with open(path, encoding="utf-8") as fh:
        cfg = json.load(fh)
    base = os.path.dirname(os.path.abspath(path))
    exp = cfg.get("expected")
    if exp and not os.path.isabs(exp):
        cfg["expected"] = os.path.join(base, exp)
    return cfg


# --------------------------------------------------------------------------------------------- readers (1-based closed tables -> 0-based half-open)
def read_v(path, hap):
    """V call table of the scan -> (counted segments of every class, number of candidates not counted)"""
    segs, not_counted = [], 0
    for i, r in enumerate(_tsv(path)):
        if r["segment"] != "True":
            not_counted += 1
            continue
        s0, e = K.from_1based_closed(r["start"], r["end"])
        ref = r.get("best_ref", "").split("|")
        segs.append(CL.make_segment(hap, r["cls"], "V", r["chrom"], s0, e, r["strand"], r["functionality"], "",
                                    (ref[2].rsplit("_", 1)[0] + " (" + ref[3] + ")") if len(ref) > 3 else "", r.get("protein", ""),
                                    os.path.basename(path), i + 1, stored_locus=r.get("locus", ""), rss=r.get("rss", "")))
    return segs, not_counted


def read_c(path, hap, roles, cls=CLS):
    """C call table -> C segments of the class; role from the configuration (matched on the 1-based coordinates of the table)"""
    role_of = {(int(x["start"]), int(x["end"])): x["role"] for x in roles}
    out = []
    for i, r in enumerate(_tsv(path)):
        if r["cls"] != cls:
            continue
        s0, e = K.from_1based_closed(r["start"], r["end"])
        out.append(CL.make_segment(hap, cls, "C", r["chrom"], s0, e, r["strand"], "", role_of.get((int(r["start"]), int(r["end"])), "constant-domain hit without a role in the configuration"),
                                   r.get("gene", ""), "", os.path.basename(path), i + 1, bitscore=r.get("bits", "")))
    return out


def read_j(path, cls=CLS):
    """J scan table -> J segments. The table gives the first base of the J-REGION on its strand and its length: the interval is
    derived from them (+: pos .. pos+length-1; -: pos-length+1 .. pos, 1-based) and may be 1 bp off on the minus strand."""
    out = []
    for i, r in enumerate(_tsv(path)):
        pos, n = int(r["pos"]), int(r["length"])
        s1, e1 = (pos, pos + n - 1) if r["strand"] == "+" else (pos - n + 1, pos)
        s0, e = K.from_1based_closed(s1, e1)
        out.append(CL.make_segment(r["hap"], cls, "J", r["chrom"], s0, e, r["strand"], "", "J of " + r["region"], r.get("best_IMGT_IGHJ", "").split("|")[0], "",
                                   os.path.basename(path), i + 1))
    return out


# --------------------------------------------------------------------------------------------- build
class Build:
    def __init__(self, cfg, log=print):
        self.cfg, self.log, self.cls = cfg, log, cfg.get("class", CLS)
        self.segments, self.loci, self.not_counted, self.inputs = [], {}, {}, []
        self.pairs, self.pair_summary, self.blocks, self.checks, self.controls = {}, {}, {}, [], []
        self.values, self.variants, self.var_links, self.measurability = [], [], [], []

    def run(self, controls=True):
        cfg = self.cfg
        for hap, h in cfg["haplotypes"].items():
            v, nc = read_v(h["v_calls"], hap)
            self.not_counted[hap] = nc
            self.inputs.append(h["v_calls"])
            self.segments += v
            self.all_loci = getattr(self, "all_loci", {})
            self.all_loci[hap] = CL.call_loci(self.segments, hap, max_gap=cfg.get("max_gap", CL.MAX_GAP), min_anchors=cfg.get("min_anchors", CL.MIN_ANCHORS))
            extra = []
            if h.get("c_calls"):
                extra += read_c(h["c_calls"], hap, cfg.get("c_roles", {}).get(hap, []), self.cls)
                self.inputs.append(h["c_calls"])
            self.segments += extra
        if cfg.get("j_calls"):
            self.segments += read_j(cfg["j_calls"], self.cls)
            self.inputs.append(cfg["j_calls"])
        for s in self.segments:                                   # the V segments keep their locus; C / J are attached to the loci of their class
            if s["segment_type"] == "V":
                s["counted_in_locus"] = True
        for hap in cfg["haplotypes"]:
            for L in self.all_loci[hap]:
                self.loci[L["locus"]] = L
            CL.attach([s for s in self.segments if s["haplotype"] == hap and s["segment_type"] != "V"], self.all_loci[hap], cfg.get("attach_reach", CL.ATTACH_REACH))
            for s in self.segments:
                if s["haplotype"] == hap and s["segment_type"] != "V":
                    s["counted_in_locus"] = False
            CL.rank(self.all_loci[hap])
        CL.assign_ids(self.segments)                              # the id holds the locus: given once the loci and the attached segments are known
        for a, b in cfg.get("locus_pairs", []):
            pid = "%s|%s+%s" % (CL.cls_token(self.cls), a, b)
            for x in (a, b):
                if x in self.loci:
                    self.loci[x]["locus_pair"] = pid
                    for s in self.loci[x]["members"]:
                        s["locus_pair"] = pid
        self.class_loci = [L for L in self.loci.values() if L["class"] == self.cls]
        for L in self.class_loci:
            if L["reported"].startswith("yes"):
                self.blocks[L["locus"]] = CL.arrangement(L)
        self._pairs()
        for s in self.segments:
            for k in ("orthogroup", "hog", "tree_group"):
                s[k] = CL.NOT_FOR_SEGMENTS
            s.setdefault("label", "")
            for k in ("rank_on_contig", "rank_5to3"):
                s.setdefault(k, "not assessed: segment not in a locus")
            s.setdefault("pair_state", "not assessed: segment not in a locus of the class")
            s.setdefault("partner", "")
            s.setdefault("partner_identity", "")
        self.class_segments = [s for s in self.segments if s["class"] == self.cls]
        if cfg.get("deletions"):
            self._deletions()
        self._checks()
        if controls:
            self._controls()
        return self

    # ---- one-to-one V pairs
    def _pairs(self):
        ident, how = CL.identity_function()
        self.pair_method = how
        stored = self.cfg.get("stored_pairs")
        for a, b in self.cfg.get("locus_pairs", []):
            if a not in self.loci or b not in self.loci:
                continue
            pid = self.loci[a]["locus_pair"]
            if ident:
                self.pairs[pid], self.pair_summary[pid] = CL.pair_loci(self.loci[a], self.loci[b], ident)
            elif stored:                                           # without parasail: the stored pair table of the source analysis, matched on the start coordinate
                A, B = CL.pairable(self.loci[a]), CL.pairable(self.loci[b])
                ia = {s["start0"] + 1: i for i, s in enumerate(A)}
                ib = {s["start0"] + 1: i for i, s in enumerate(B)}
                ps = []
                for r in _tsv(stored):
                    if r["gar_locus"] == a and int(r["gar_pos"]) in ia and int(r["mac_pos"]) in ib:
                        i, j = ia[int(r["gar_pos"])], ib[int(r["mac_pos"])]
                        ps.append(dict(a=A[i], b=B[j], a_rank=i, b_rank=j, identity=float(r["identity"])))
                ids = sorted(p["identity"] for p in ps)
                self.pairs[pid] = ps
                self.pair_summary[pid] = dict(CL.order_statistics([(p["a_rank"], p["b_rank"]) for p in ps]), n_a=len(A), n_b=len(B), identity_mid=ids[len(ids) // 2] if ids else "",
                                              share_a=len(ps) / len(A) if A else "", share_b=len(ps) / len(B) if B else "")
                self.pair_method = "pairs read from the stored table of the source analysis (parasail is not installed)"
        done = bool(ident or stored)
        CL.set_pair_states(self.class_loci, self.pairs, pairing_done=done, why_not=how if not done else "")

    # ---- per-fish deletion genotypes
    def _deletions(self):
        d = self.cfg["deletions"]
        frame = d["frame_haplotype"]
        calls = _tsv(d["calls"])
        self.inputs += [d["calls"], d["gt_matrix"]]
        segs = [s for s in self.class_segments if s["haplotype"] == frame and s["segment_type"] == "V"]
        contig = d.get("contig") or collections.Counter(s["contig"] for s in segs).most_common(1)[0][0]
        self.del_calls = calls
        hit = {}                                                   # call id -> segments it overlaps (rule of the source analysis: any overlap)
        for c in calls:
            p, e = int(c["s"]), int(c["e"])
            hs = [s for s in segs if s["contig"] == contig and (s["start0"] + 1) < e and s["end"] > p]
            if hs:
                hit[c["id"]] = hs
        want = {c["id"]: c for c in calls if c["id"] in hit}
        gts, fish = {}, []
        with open(d["gt_matrix"], encoding="utf-8") as fh:
            head = fh.readline().rstrip("\r\n").split("\t")
            fish = head[5:]
            for line in fh:
                if not line.startswith(contig + "\t"):
                    continue
                f = line.rstrip("\r\n").split("\t")
                if f[3] in want:
                    gts[f[3]] = f[5:]
        self.fish = fish
        table = os.path.basename(d["gt_matrix"])
        code = {"0/0": 0, "0/1": 1, "1/1": 2, "0|0": 0, "0|1": 1, "1|0": 1, "1|1": 2}
        per_seg = collections.defaultdict(dict)                    # segment -> call id -> list of values per fish
        seg_calls = collections.defaultdict(list)
        for cid, c in sorted(want.items()):
            sup = c["depth_supported"] == "True"
            vid = K.variant_id(contig, int(c["s"]), "N", "DEL")
            self.variants.append(dict(feature_id=vid, level="variant", label=cid, genome="", haplotype=frame, contig=contig, start0=int(c["s"]) - 1, end=int(c["e"]), strand="",
                                      coordinate_note="deletion call; start0 = POS - 1, end = END of the call; REF base not in the genotype matrix (written N)",
                                      source_tool="DELLY (deletion catalogue of the cohort)", source_table=os.path.basename(d["calls"]),
                                      attributes=dict(size=c["size"], depth_supported=sup, relative_depth_01=c["D01"], n00=c["n00"], n01=c["n01"], n11=c["n11"])))
            for s in hit[cid]:
                whole = int(c["s"]) <= s["start0"] + 1 and s["end"] <= int(c["e"])
                self.var_links.append(dict(child_id=vid, relation="deletion_overlaps_segment", parent_id=s["segment_id"],
                                           evidence="whole segment inside the call" if whole else "partial overlap", source_tool=TOOL, source_table=os.path.basename(d["calls"])))
                seg_calls[s["segment_id"]].append((cid, sup))
            row = gts.get(cid)
            for k, fid_ in enumerate(fish):
                g = row[k] if row else ""
                if g not in code:
                    v = K.value_row(fid_, vid, "", "genotype_alt_count", state="NOT_CALLED", missing_reason="genotype not called (%s)" % (g or "call not in the genotype matrix"),
                                    estimator="DELLY genotype", source_tool=TOOL, source_table=table)
                elif not sup:
                    v = K.value_row(fid_, vid, "", "genotype_alt_count", state="LOW_SIGNAL", raw_value=code[g],
                                    missing_reason="deletion call without depth support (relative depth of 0/1 fish above 0.70, or too few fish per genotype)",
                                    estimator="DELLY genotype", source_tool=TOOL, source_table=table)
                else:
                    v = K.value_row(fid_, vid, code[g], "genotype_alt_count", estimator="DELLY genotype; call with depth support (relative depth of 0/1 fish <= 0.70)",
                                    numeric_state="COMPUTED", source_tool=TOOL, source_table=table)
                self.values.append(v)
                for s in hit[cid]:
                    per_seg[s["segment_id"]].setdefault(cid, {})[fid_] = v
        for sid, bycall in sorted(per_seg.items()):
            sup_calls = [cid for cid, sup in seg_calls[sid] if sup]
            for fid_ in fish:
                if not sup_calls:
                    self.values.append(K.value_row(fid_, sid, "", "statistic", state="LOW_SIGNAL", estimator=SEG_VALUE_ESTIMATOR, source_tool=TOOL, source_table=table,
                                                   missing_reason="only deletion calls without depth support overlap the segment"))
                    continue
                vs = [bycall[cid][fid_] for cid in sup_calls]
                if all(v["state"] == K.STATE_VALUE for v in vs):
                    self.values.append(K.value_row(fid_, sid, max(int(v["value"]) for v in vs), "statistic", estimator=SEG_VALUE_ESTIMATOR, quality="%d call(s)" % len(vs),
                                                   numeric_state="COMPUTED", source_tool=TOOL, source_table=table))
                else:
                    self.values.append(K.value_row(fid_, sid, "", "statistic", state="NOT_CALLED", estimator=SEG_VALUE_ESTIMATOR, source_tool=TOOL, source_table=table,
                                                   missing_reason="genotype not called for %d of %d overlapping call(s)" % (sum(v["state"] != K.STATE_VALUE for v in vs), len(vs))))
        for s in self.class_segments:
            cs = seg_calls.get(s["segment_id"], [])
            if s["haplotype"] != frame:
                st, why = "NOT_TESTABLE", "the population reads are aligned to the %s frame: no per-fish data on this haplotype" % frame
            elif s["segment_type"] != "V":
                st, why = "NOT_ASSESSED", "deletion calls were intersected with V segments only"
            elif any(sup for _, sup in cs):
                st, why = "VALUE", "per-fish deletion genotype written in values.tsv"
            elif cs:
                st, why = "LOW_SIGNAL", "only deletion calls without depth support overlap the segment"
            else:
                st, why = "NOT_ASSESSED", "no deletion call overlaps the segment: presence per fish is not measured (no per-segment depth or k-mer estimate exists)"
            self.measurability.append(dict(segment_id=s["segment_id"], haplotype=s["haplotype"], state=st, reason=why, n_overlapping_calls=len(cs),
                                           calls=";".join("%s%s" % (c, "" if sup else " (no depth support)") for c, sup in cs)))
        self.del_hit = hit

    # ---- checks
    def summary_numbers(self):
        """the numbers that the expected file can name: {key: value}"""
        n = {}
        for hap in self.cfg["haplotypes"]:
            allv = [s for s in self.segments if s["haplotype"] == hap and s["segment_type"] == "V"]
            fc = collections.Counter(s["functional_class"] for s in allv)
            n["%s all classes V" % hap] = len(allv)
            n["%s all classes F/ORF/P" % hap] = "%d/%d/%d" % (fc["F"], fc["ORF"], fc["P"])
            n["%s V-like candidates not counted" % hap] = self.not_counted[hap]
            cv = [s for s in allv if s["class"] == self.cls]
            n["%s %s class V" % (hap, self.cls)] = len(cv)
            loci = sorted([L for L in self.class_loci if L["haplotype"] == hap and L["reported"].startswith("yes")], key=lambda L: -L["n_anchor"])
            n["%s %s reported loci" % (hap, self.cls)] = len(loci)
            if loci:
                L = loci[0]
                v = [s for s in L["members"] if s["segment_type"] == "V"]
                f = collections.Counter(s["functional_class"] for s in v)
                n["%s %s locus" % (hap, self.cls)] = L["locus"]
                n["%s %s locus contig" % (hap, self.cls)] = L["contig"]
                n["%s %s locus V" % (hap, self.cls)] = len(v)
                n["%s %s locus F/ORF/P" % (hap, self.cls)] = "%d/%d/%d" % (f["F"], f["ORF"], f["P"])
                n["%s %s locus span Mb" % (hap, self.cls)] = "%.2f" % (L["span_bp"] / 1e6)
                n["%s %s locus interval Mb" % (hap, self.cls)] = "%.2f-%.2f" % ((L["start0"] + 1) / 1e6, L["end"] / 1e6)
                n["%s %s locus J" % (hap, self.cls)] = sum(s["segment_type"] == "J" for s in L["members"])
                n["%s %s locus C regions" % (hap, self.cls)] = sum(s["segment_type"] == "C" for s in L["members"])
                n["%s %s locus C roles along the contig" % (hap, self.cls)] = " > ".join(s["role"] + s["strand"] for s in sorted(L["members"], key=lambda s: s["start0"]) if s["segment_type"] == "C")
            n["%s %s D segments" % (hap, self.cls)] = D_STATE
        for pid, s in self.pair_summary.items():
            n["pairs %s proteins" % pid] = "%d/%d" % (s["n_a"], s["n_b"])
            n["pairs %s one-to-one" % pid] = s["n"]
            n["pairs %s identity mid" % pid] = "%.3f" % s["identity_mid"] if s["identity_mid"] != "" else ""
            n["pairs %s spearman rho" % pid] = "%.3f" % s["spearman_rho"] if s["spearman_rho"] != "" else ""
            n["pairs %s collinear chain" % pid] = s["collinear_chain"]
            n["pairs %s collinear share" % pid] = "%.2f" % s["collinear_share"] if s["collinear_share"] != "" else ""
        if hasattr(self, "del_calls"):
            sup = [c for c in self.del_calls if c["depth_supported"] == "True"]
            hs = [c for c in sup if c["id"] in self.del_hit]
            segs = {}
            for c in hs:
                for s in self.del_hit[c["id"]]:
                    segs[s["segment_id"]] = s["functional_class"]
            f = collections.Counter(segs.values())
            n["deletions calls over the locus"] = len(self.del_calls)
            n["deletions depth-supported"] = len(sup)
            n["deletions depth-supported overlapping V"] = len(hs)
            n["deletions V segments overlapped"] = len(segs)
            n["deletions V segments overlapped F/ORF/P"] = "%d/%d/%d" % (f["F"], f["ORF"], f["P"])
        blocks = [(L, self.blocks[L]) for L in sorted(self.blocks)]
        for a, b in self.cfg.get("locus_pairs", []):
            if a in self.blocks and b in self.blocks:
                n["arrangement %s vs %s" % (a, b)] = CL.compare_arrangements(self.blocks[a], self.blocks[b])
        return n

    def _checks(self):
        ch = self.checks
        segs = self.class_segments
        ch.append(check_row("one segment id per segment of the class", "partition invariant", len(segs), len({s["segment_id"] for s in segs})))
        for hap in self.cfg["haplotypes"]:
            allv = [s for s in self.segments if s["haplotype"] == hap and s["segment_type"] == "V"]
            ch.append(check_row("%s: every counted V segment has a locus group" % hap, "by construction", len(allv), sum(1 for s in allv if s["locus"])))
            ch.append(check_row("%s: locus of the rule here = locus column of the scan table (all classes)" % hap, "two counts of the same data", 0,
                                sum(1 for s in allv if s["locus"] != s.get("stored_locus", "")),
                                "the single-linkage rule of this module applied to the counted V segments, against the locus the scan wrote for each segment"))
            for L in [x for x in self.class_loci if x["haplotype"] == hap]:
                v = [s for s in L["members"] if s["segment_type"] == "V"]
                f = collections.Counter(s["functional_class"] for s in v)
                ch.append(check_row("%s: F + ORF + P = V segments of the locus" % L["locus"], "partition invariant", len(v), f["F"] + f["ORF"] + f["P"]))
            lt = self.cfg["haplotypes"][hap].get("loci_table")
            if lt:
                st = {r["locus"]: r for r in _tsv(lt)}
                bad = [L["locus"] for L in self.all_loci[hap] if L["locus"] not in st or int(st[L["locus"]]["n_V"]) != L["n_anchor"]
                       or (int(st[L["locus"]]["start"]) - 1, int(st[L["locus"]]["end"])) != (L["start0"], L["end"])]
                ch.append(check_row("%s: loci of this module = loci table of the scan (id, V count, interval; all classes)" % hap, "two counts of the same data",
                                    (len(st), 0), (len(self.all_loci[hap]), len(bad)), ";".join(bad)))
        if self.cfg.get("stored_pairs") and self.pairs and "parasail" in self.pair_method:
            st = collections.defaultdict(set)
            for r in _tsv(self.cfg["stored_pairs"]):
                st[r["gar_locus"]].add((int(r["gar_pos"]), int(r["mac_pos"])))
            for a, b in self.cfg.get("locus_pairs", []):
                pid = self.loci[a]["locus_pair"]
                mine = {(p["a"]["start0"] + 1, p["b"]["start0"] + 1) for p in self.pairs.get(pid, [])}
                ch.append(check_row("%s: pairs recomputed here = pairs of the stored table" % pid, "two counts of the same data", (len(st[a]), 0), (len(mine), len(mine ^ st[a])),
                                    "alignments run again from the protein column of the V tables; compared pair by pair on the start coordinates"))
        if hasattr(self, "del_calls"):
            stored = sum(int(c["nV"]) for c in self.del_calls)
            ch.append(check_row("deletion calls: V overlaps found here = nV column of the call table", "two counts of the same data", stored, sum(len(v) for v in self.del_hit.values())))
            segv = [v for v in self.values if v["feature_level"] == "segment"]
            ch.append(check_row("per-fish segment rows = segments with a call x fish", "by construction", len({v["feature_id"] for v in segv}) * len(self.fish), len(segv)))
            ch.append(check_row("no per-fish row with a missing state carries a value", "partition invariant", 0, sum(1 for v in self.values if v["state"] != K.STATE_VALUE and v["value"] != "")))
        ch.append(check_row("features written = segments of the class", "by construction", len(segs), len(self.feature_rows()[0])))
        exp = self.cfg.get("expected")
        if exp and os.path.exists(exp):
            with open(exp, encoding="utf-8") as fh:
                E = json.load(fh)
            nums = self.summary_numbers()
            for e in E["checks"]:
                obs = nums.get(e["key"], "not computed: key not produced by this run")
                ch.append(check_row("%s: %s" % (E.get("label", "expected"), e["key"]), "external known answer", str(e["expected"]), str(obs), e.get("source", "")))

    def _controls(self):
        for hap in self.cfg["haplotypes"]:
            r = CL.neg_label_permutation(self.segments, hap, self.cls, self.cfg.get("n_label_permutations", 200), self.cfg.get("seed", 20261208), self.cfg.get("max_gap", CL.MAX_GAP))
            r["control"] += " (%s)" % hap
            r["result"] = "pass" if r["n_permuted_ge_observed"] == 0 else "FAIL"
            self.controls.append(r)
        for pid, ps in self.pairs.items():
            if len(ps) >= 3:
                r = CL.neg_order_permutation([(p["a_rank"], p["b_rank"]) for p in ps], self.cfg.get("n_order_permutations", 1000), self.cfg.get("seed", 20261208))
                r["control"] += " (%s)" % pid
                r["result"] = "pass" if r["n_permuted_ge_observed"] == "0; 0" else "FAIL"
                self.controls.append(r)

    # ---- tables
    def feature_rows(self):
        feats, links, xw = [], [], []
        fam = K.fid("family", CL.cls_token(self.cls))
        groups = {fam: dict(feature_id=fam, level="family", label="%s gene segments (complex locus)" % self.cls, source_tool=TOOL, source_table="segments.tsv", attributes={})}
        for s in self.class_segments:
            feats.append(dict(feature_id=s["segment_id"], level="segment", label=s["label"], genome="", haplotype=s["haplotype"], contig=s["contig"], start0=s["start0"], end=s["end"],
                              strand=s["strand"], coordinate_note="J: interval derived from scan position and length" if s["segment_type"] == "J" else "",
                              source_tool=TOOL, source_table=s["source_table"],
                              attributes=dict(segment_type=s["segment_type"], functional_class=s["functional_class"], role=s["role"], reference_label=s["reference_label"])))
            xw.append(dict(feature_id=s["segment_id"], tool="R15 germline scan", native_id="%s:%d-%d" % (s["contig"], s["start0"] + 1, s["end"]), native_table=s["source_table"],
                           note="row %s; the scan names a segment by contig:start-end, 1-based closed" % s["source_row"]))
            links.append(dict(child_id=s["segment_id"], relation="segment_of_family", parent_id=fam, evidence="receptor class of the best IMGT reference (no V subgroup is defined by the source analysis)", source_tool=TOOL, source_table=s["source_table"]))
            L = self.loci.get(s["locus"])
            if L and L["reported"].startswith("yes"):
                cl = K.fid("cluster", L["locus"])
                groups.setdefault(cl, dict(feature_id=cl, level="cluster", label="%s locus" % self.cls, haplotype=L["haplotype"], contig=L["contig"], start0=L["start0"], end=L["end"],
                                           coordinate_note="span of the V segments of the locus", source_tool=TOOL, source_table="loci.tsv",
                                           attributes=dict(n_V=L["n_anchor"], extended_start0=L["extended_start0"], extended_end=L["extended_end"])))
                links.append(dict(child_id=s["segment_id"], relation="segment_in_locus", parent_id=cl, evidence="physical_coordinates (%s)" % s["locus_state"], source_tool=TOOL, source_table="loci.tsv"))
                if L.get("locus_pair"):
                    co = K.fid("component", L["locus_pair"])
                    if co not in groups:
                        groups[co] = dict(feature_id=co, level="component", label="matched %s loci of the haplotypes" % self.cls, coordinate_note="a matched set of loci: no single interval",
                                          source_tool=TOOL, source_table="configuration (locus_pairs)", attributes={})
                    if not any(l["child_id"] == cl and l["parent_id"] == co for l in links):
                        links.append(dict(child_id=cl, relation="cluster_of_component", parent_id=co, evidence="counterpart loci of the source analysis", source_tool=TOOL, source_table="configuration"))
            if s.get("partner") and s["haplotype"] == sorted(self.cfg["haplotypes"])[0]:
                links.append(dict(child_id=s["segment_id"], relation="one_to_one_partner_of", parent_id=s["partner"],
                                  evidence="reciprocal best hit of V proteins, identity %s; a sequence relationship, not a statement of orthology" % s["partner_identity"],
                                  source_tool=TOOL, source_table="pairs.tsv"))
        return feats, list(groups.values()), links, xw

    def write(self, out):
        cfg = self.cfg
        prov = K.provenance("IgH module build", module=MODULE, inputs=self.inputs,
                            parameters=dict(cls=self.cls, max_gap=cfg.get("max_gap", CL.MAX_GAP), min_anchors=cfg.get("min_anchors", CL.MIN_ANCHORS),
                                            attach_reach=cfg.get("attach_reach", CL.ATTACH_REACH), min_pair_aa=CL.MIN_PAIR_AA, pair_method=self.pair_method, seed=cfg.get("seed", 20261208)))
        head = ["coordinates 0-based half-open; segments are read from the germline scan, not called here; functional class is sequence-based (no expression data)",
                "a state text is never a group; no gain or loss is inferred from a segment without a partner; " + D_STATE]
        n = {}
        seg_row, pair_row, arr_row, val_row = (MT.lookup(MODULE, x) for x in ("build: segments", "build: one-to-one", "build: arrangement", "build: per-fish"))
        W = MT.Writer(out, seg_row, {"pairs.tsv": pair_row, "pair_summary.tsv": pair_row, "arrangement.tsv": arr_row, "arrangement_comparison.tsv": arr_row,
                                     "values.tsv": val_row, "segment_measurability.tsv": val_row})
        segs = sorted(self.class_segments, key=lambda s: (s["haplotype"], s["contig"], s["start0"]))
        n["segments"] = W(os.path.join(out, "segments.tsv"), segs, CL.SEG_COLS, prov, head)
        n["loci"] = W(os.path.join(out, "loci.tsv"), sorted(self.class_loci, key=lambda L: L["locus"]), CL.LOCUS_COLS, prov, head)
        blocks = [b for L in sorted(self.blocks) for b in self.blocks[L]]
        n["arrangement"] = W(os.path.join(out, "arrangement.tsv"), blocks, CL.BLOCK_COLS, prov, head + ["blocks along the contig (ascending coordinate), not in transcription order"])
        comp = []
        for a, b in cfg.get("locus_pairs", []):
            if a in self.blocks and b in self.blocks:
                comp.append(dict(locus_pair=self.loci[a]["locus_pair"], a=a, b=b, a_signature=CL.signature(self.blocks[a], True), b_signature=CL.signature(self.blocks[b], True),
                                 comparison=CL.compare_arrangements(self.blocks[a], self.blocks[b]),
                                 note="block tokens compared (type, role and strand of C and J blocks; V blocks without strand); block sizes not compared; one assembly per haplotype"))
        n["arrangement_comparison"] = W(os.path.join(out, "arrangement_comparison.tsv"), comp, ["locus_pair", "a", "b", "a_signature", "b_signature", "comparison", "note"], prov, head)
        cnt = CL.counts(self.class_segments, self.loci)
        for hap in cfg["haplotypes"]:
            cnt.append({"haplotype": hap, "class": self.cls, "locus": "all", "segment_type": "D", "functional_class": "", "n": "", "state": D_STATE})
            cnt.append({"haplotype": hap, "class": "all classes", "locus": "all", "segment_type": "V-like candidate", "functional_class": "", "n": self.not_counted[hap],
                        "state": "not counted: V-like domain without a recombination signal outside segment clusters (all classes)"})
        n["counts"] = W(os.path.join(out, "counts.tsv"), cnt, COUNT_COLS, prov, head)
        prow = [dict(locus_pair=pid, a_segment=p["a"]["segment_id"], b_segment=p["b"]["segment_id"], a_rank=p["a_rank"], b_rank=p["b_rank"], identity=round(p["identity"], 3),
                     a_functional_class=p["a"]["functional_class"], b_functional_class=p["b"]["functional_class"]) for pid, ps in sorted(self.pairs.items()) for p in ps]
        n["pairs"] = W(os.path.join(out, "pairs.tsv"), prow, PAIR_COLS, prov, head + ["ranks = position among the paired-eligible V segments in the 5'->3' direction of each locus, from 0"])
        n["pair_summary"] = W(os.path.join(out, "pair_summary.tsv"), [dict(s, locus_pair=pid, method=self.pair_method) for pid, s in sorted(self.pair_summary.items())], PSUM_COLS, prov, head)
        feats, groups, links, xw = self.feature_rows()
        n["features"] = W(os.path.join(out, "features.tsv"), feats + groups + self.variants, K.FEATURE_COLS, prov, head)
        n["links"] = W(os.path.join(out, "links.tsv"), links + self.var_links, K.LINK_COLS, prov, head)
        n["crosswalk"] = W(os.path.join(out, "crosswalk.tsv"), xw, K.XWALK_COLS, prov, head)
        fam = K.fid("family", CL.cls_token(self.cls))
        ann = []
        for s in segs:
            L = self.loci.get(s["locus"])
            rep = bool(L and L["reported"].startswith("yes"))
            ann.append(dict(s, feature_id=s["segment_id"], level="segment", genome="", gene_family=fam, cluster=K.fid("cluster", s["locus"]) if rep else "none: " + (s["locus_state"] or "not in a locus"),
                            component=K.fid("component", s["locus_pair"]) if rep and s["locus_pair"] else "none: no counterpart locus in the configuration", source_tool=TOOL))
        n["feature_annotation"] = W(os.path.join(out, "feature_annotation.tsv"), ann, ANNOT_COLS, prov, head)
        if self.cfg.get("deletions"):
            n["values"] = W(os.path.join(out, "values.tsv"), self.values, K.VALUE_COLS, prov,
                                      ["per-fish deletion genotypes over the locus; fish ID = SRA sample name; a deletion genotype is not a copy number; a missing state is never 0"])
            n["segment_measurability"] = W(os.path.join(out, "segment_measurability.tsv"), self.measurability, MEAS_COLS, prov,
                                                     ["one row per segment: is there a per-fish value, and if not, why"])
        n["checks"] = W(os.path.join(out, "CHECKS.tsv"), self.checks, CHECK_COLS, prov, ["only 'external known answer' checks are validation; the other kinds are bookkeeping"])
        n["checks_by_kind"] = W(os.path.join(out, "CHECKS_by_kind.tsv"), summarise_checks(self.checks), ["check_kind", "n", "n_pass", "n_FAIL", "what_this_kind_shows"], prov)
        n["controls"] = W(os.path.join(out, "CONTROLS.tsv"), self.controls, CL.CONTROL_COLS, prov, ["sampling procedure of each control: hogweave_modules/complexlocus.py"])
        n["manifest"] = W.finish(prov)
        with open(os.path.join(out, "summary_numbers.json"), "w", encoding="utf-8", newline="\n") as fh:
            json.dump(self.summary_numbers(), fh, indent=1, ensure_ascii=False)
        return n


def cmd_build(a):
    K.memory_gate(a.min_free_mb)
    for st in ("build: segments", "build: one-to-one", "build: arrangement", "build: per-fish", "D segments"):
        MT.announce(MODULE, st)
    b = Build(load_config(a.config)).run(controls=not a.no_controls)
    n = b.write(a.out)
    print("written: " + "; ".join("%s %d" % kv for kv in n.items()))
    for k, v in b.summary_numbers().items():
        print("  %s = %s" % (k, v))
    for c in b.checks:
        print("  [%s] (%s) %s: expected %s, observed %s" % (c["result"], c["check_kind"], c["check"], c["expected"], c["observed"]))
    for c in b.controls:
        print("  [%s] %s: observed %s; permuted max %s" % (c["result"], c["control"], c["observed"], c["permuted_max"]))
    return 1 if any(c["result"] != "pass" for c in b.checks + b.controls) else 0


def add_subparser(subparsers):
    p = subparsers.add_parser("igh", help="immunoglobulin heavy-chain locus: segments, loci, order, arrangements, pairs, exports")
    sub = p.add_subparsers(dest="igh_command")
    b = sub.add_parser("build", help="segment tables, contract tables, checks and controls from the germline scan tables named in the configuration")
    b.add_argument("--config", required=True, help="JSON configuration (paths, C roles, locus pairs, expected numbers)")
    b.add_argument("--out", required=True)
    b.add_argument("--no-controls", action="store_true")
    b.add_argument("--min-free-mb", type=float, default=1200)
    b.set_defaults(func=cmd_build)
    p.set_defaults(func=lambda a: (p.print_help() or 2))
    return p


def selftest():
    """planted locus pair, answers written by hand: 5 V + 1 C on haplotype A (plus strand), the mirror image on haplotype B"""
    def seg(h, t, s, e, strand, f="", role="", cls="IGH", contig=None):
        return CL.make_segment(h, cls, t, contig or ("S_%s_1" % h.lower()), s, e, strand, f, role, protein="M" * 80 if t == "V" else "")
    A = [seg("A", "V", 1000 * i, 1000 * i + 300, "+", "F") for i in range(1, 6)] + [seg("A", "V", 2_000_000, 2_000_300, "+", "P")]
    B = [seg("B", "V", 1000 * i, 1000 * i + 300, "-", "ORF") for i in range(3, 8)]
    la, lb = CL.call_loci(A, "A"), CL.call_loci(B, "B")
    ca, cb = seg("A", "C", 9000, 9900, "+", role="Cmu"), seg("B", "C", 500, 1400, "-", role="Cmu")
    CL.attach([ca], la)
    CL.attach([cb], lb)
    k = "external known answer"
    out = [check_row("planted: 5 V within the gap form one locus, the V 2 Mb away another group", k, (2, 5, "no"), (len(la), la[0]["n_anchor"], la[1]["reported"][:2])),
           check_row("planted: locus span is 0-based half-open", k, (1000, 5300), (la[0]["start0"], la[0]["end"])),
           check_row("planted: a C region within reach is attached, the V span is unchanged", k, ("A_IGH_01", 5300, 9900), (ca["locus"], la[0]["end"], la[0]["extended_end"])),
           check_row("planted: mirror arrangement is recognised", k, "mirror image (reverse order, opposite strands)", CL.compare_arrangements(CL.arrangement(la[0]), CL.arrangement(lb[0]))),
           check_row("planted: collinear chain of a reversed order is 1, rho -1", k, (1, -1.0), (CL.order_statistics([(0, 3), (1, 2), (2, 1), (3, 0)])["collinear_chain"],
                                                                                           CL.order_statistics([(0, 3), (1, 2), (2, 1), (3, 0)])["spearman_rho"])),
           check_row("planted: reciprocal best hits of a 3 x 2 matrix", k, [(0, 1), (2, 0)], CL.reciprocal_best([[0.1, 0.9], [0.2, 0.8], [0.7, 0.3]])),
           check_row("planted: segment id form", k, "segment:A:A_IGH_01|V|S_a_1:1000-1300", CL.segment_id("A", A[0]["locus"], "V", "S_a_1", 1000, 1300))]
    return out
