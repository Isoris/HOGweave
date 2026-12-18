"""portcommon: the reviewer-proof defaults shared by the ported family commands (lane WL142, item MS25, 18 Dec 2026; PORT_RULES rule 11).

Every ported command (family subfamilies, repertoire, dup-ages, imbalance, ...) uses these helpers, so that by default:
  * the scope of a comparison of haplotypes / assemblies is written ("two haplotypes of one individual" unless declared otherwise);
  * the sampling statement is written from a declared table, or "sampling not declared";
  * locus confounders are computed where the inputs allow it (length, GC, repeat share, assembly gap bases nearby, distance to the
    contig end, local gene density, annotation source of the model) and every missing one is "not assessed: <missing input>";
    declared confounders (a table keyed by copy_id) are added; none declared -> "confounders not declared" in the header;
  * every between-group difference is given raw AND stratified by each confounder, side by side (never only the stratified one);
  * an unresolved / not-assessed count stands beside every resolved count;
  * a scheme column (tree-group scheme) must hold ONE value per run: mixed schemes are refused.
A control variable is not a null model: nothing here tests; it describes and stratifies.
Standard library only. Coordinates: 0-based half-open."""
import collections
import os
import statistics

from . import contract as K

NOT_DECLARED = "not declared"
CONF_NOT_DECLARED = "confounders not declared"
SAMPLING_NOT_DECLARED = "sampling not declared"
LOCUS_CONFOUNDERS = ["length_bp", "gc_fraction", "repeat_share", "gap_bases_window", "dist_contig_end_bp", "gene_density_per_mb", "annotation_source"]
CONCERTED_NOTE = ("copies that group by haplotype inside a tandem array are described as such; this pattern is also expected under concerted "
                  "evolution (gene conversion homogenises copies of one array), so it is not by itself evidence of separate amplification")
TRANSFER_NOTE = ("annotation source matters most: when the records of one haplotype are transfers from the other, a between-haplotype difference "
                 "can follow the annotation route; read the stratified rows by annotation_source")


class PortError(RuntimeError):
    """an input is refused; the message says why"""


# --------------------------------------------------------------------------------------------- scope and sampling
def scope_line(haplotypes, declared=""):
    """the scope of a comparison of haplotypes / assemblies"""
    hs = sorted(set(h for h in haplotypes if h))
    if declared:
        return "scope (declared): %s" % declared
    if len(hs) == 2:
        return "scope: two haplotypes of one individual (%s); no cohort or second assembly declared, so a difference is a difference of these two haplotypes, not a lineage state" % " / ".join(hs)
    if len(hs) == 1:
        return "scope: one haplotype (%s); no between-haplotype statement" % hs[0]
    return "scope: %d genomes / haplotypes (%s); per-pair scope not declared" % (len(hs), ", ".join(hs))


def sampling_line(path=""):
    """sampling statement from a declared table (columns what, value) or the label"""
    if not path:
        return SAMPLING_NOT_DECLARED + " (no sampling or permutation in this command unless stated below)"
    rows = K.read_tsv(path)
    return "sampling (declared, %s): %s" % (os.path.basename(path), "; ".join("%s = %s" % (r.get("what", ""), r.get("value", "")) for r in rows))


def one_scheme(rows, col, what="tree-group scheme"):
    """-> the single value of `col`; refuses a table with two or more schemes (two were in use side by side before WL142)"""
    vals = sorted({str(r.get(col, "")).strip() for r in rows if str(r.get(col, "")).strip()})
    if len(vals) > 1:
        raise PortError("%s: %d values in column %s (%s); one scheme per run, mixed schemes are refused" % (what, len(vals), col, ", ".join(vals)))
    return vals[0] if vals else ""


# --------------------------------------------------------------------------------------------- inputs of the locus confounders
def read_fasta(path, wanted=None):
    """-> {contig: sequence} (only the wanted contigs when given), and {contig: length} of all contigs"""
    seqs, lens, cur, buf = {}, {}, None, []

    def close():
        if cur is not None:
            s = "".join(buf)
            lens[cur] = len(s)
            if wanted is None or cur in wanted:
                seqs[cur] = s
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                close()
                cur, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    close()
    return seqs, lens


def read_bed_intervals(path):
    """BED (0-based half-open by the format) -> {contig: sorted [(start, end)]}"""
    d = collections.defaultdict(list)
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\r\n").split("\t")
            d[f[0]].append((int(f[1]), int(f[2])))
    for c in d:
        d[c].sort()
    return d


def read_gene_starts(path):
    """genes of a genome for the local density: BED of genes, or GFF3 (type gene / pseudogene; converted to 0-based half-open)"""
    d = collections.defaultdict(list)
    gff = path.lower().endswith((".gff", ".gff3"))
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if gff:
                if len(f) < 9 or f[2] not in ("gene", "pseudogene"):
                    continue
                d[f[0]].append((int(f[3]) - 1, int(f[4])))
            else:
                d[f[0]].append((int(f[1]), int(f[2])))
    for c in d:
        d[c].sort()
    return d


def _covered(ivs, s, e):
    n = 0
    for a, b in ivs:
        if b <= s:
            continue
        if a >= e:
            break
        n += min(b, e) - max(a, s)
    return n


def _merge(ivs):
    out = []
    for a, b in sorted(ivs):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [tuple(x) for x in out]


def parse_hap_paths(items, what):
    d = {}
    for x in items or []:
        h, sep, p = x.partition("=")
        if not sep or not h or not p:
            raise PortError("%s %r is not HAP=PATH" % (what, x))
        d[h] = p
    return d


class LocusContext:
    """locus confounders of intervals of several genomes. genomes / repeats / genes: {haplotype: path}. Missing input -> state text."""

    def __init__(self, genomes=None, repeats=None, genes=None, contigs=None, window=100_000, density_window=1_000_000):
        self.genomes, self.repeats, self.genes = genomes or {}, repeats or {}, genes or {}
        self.window, self.density_window = window, density_window
        self.contigs = contigs                                    # {hap: set of contigs needed}, to read only those sequences
        self._seq, self._len, self._rep, self._gen = {}, {}, {}, {}
        self.inputs = [p for d in (self.genomes, self.repeats, self.genes) for p in d.values()]

    def _load(self, hap):
        if hap in self._seq or hap in self._len:
            return
        if hap in self.genomes:
            s, l = read_fasta(self.genomes[hap], (self.contigs or {}).get(hap))
            self._seq[hap], self._len[hap] = s, l
        if hap in self.repeats:
            self._rep[hap] = {c: _merge(v) for c, v in read_bed_intervals(self.repeats[hap]).items()}
        if hap in self.genes:
            self._gen[hap] = read_gene_starts(self.genes[hap])
        self._seq.setdefault(hap, {})
        self._len.setdefault(hap, {})

    def of(self, hap, contig, start0, end, annotation_source=""):
        self._load(hap)
        s, e = int(start0), int(end)
        out = dict(length_bp=e - s, annotation_source=annotation_source or "not assessed: no source column")
        seq = self._seq[hap].get(contig)
        if seq is None:
            why = "not assessed: no genome FASTA for %s" % hap if hap not in self.genomes else "not assessed: contig %s not in the FASTA" % contig
            out.update(gc_fraction=why, gap_bases_window=why, dist_contig_end_bp=why)
        else:
            sub = seq[s:e].upper()
            acgt = sum(sub.count(x) for x in "ACGT")
            out["gc_fraction"] = round((sub.count("G") + sub.count("C")) / acgt, 4) if acgt else "not assessed: no A/C/G/T base in the interval"
            w = seq[max(0, s - self.window):min(len(seq), e + self.window)].upper()
            out["gap_bases_window"] = w.count("N")
            out["dist_contig_end_bp"] = min(s, len(seq) - e)
        if hap in self._rep:
            out["repeat_share"] = round(_covered(self._rep[hap].get(contig, []), s, e) / (e - s), 4) if e > s else 0
        else:
            out["repeat_share"] = "not assessed: no repeat BED for %s" % hap
        if hap in self._gen:
            mid = (s + e) // 2
            a, b = mid - self.density_window // 2, mid + self.density_window // 2
            n = sum(1 for x, y in self._gen[hap].get(contig, []) if y > a and x < b)
            out["gene_density_per_mb"] = round(n * 1_000_000 / self.density_window, 3)
        else:
            out["gene_density_per_mb"] = "not assessed: no gene table for %s" % hap
        return out


def add_context_args(p):
    """the options of the locus confounders and of the reviewer-proof header, the same in every ported command"""
    p.add_argument("--genome", action="append", help="HAP=FASTA: GC, assembly gap bases in the window, distance to the contig end")
    p.add_argument("--repeats", action="append", help="HAP=BED of repeat / low-complexity intervals: repeat share")
    p.add_argument("--genes", action="append", help="HAP=GFF3 or BED of all genes: local gene density (1 Mb window)")
    p.add_argument("--confounders", default="", help="declared confounder table keyed by copy_id (any further columns)")
    p.add_argument("--scope", default="", help="scope of the comparison when it is not two haplotypes of one individual (cohort, second assembly)")
    p.add_argument("--sampling", default="", help="declared sampling table (what, value): unit, n, families or groups, selection rule, seed")
    p.add_argument("--confounder-bins", type=int, default=3, help="number of quantile bins of a numeric confounder in the stratified tables (default 3)")
    return p


def context_from_args(a, rows):
    contigs = collections.defaultdict(set)
    for r in rows:
        contigs[r.get("haplotype", "")].add(r.get("contig", ""))
    return LocusContext(parse_hap_paths(a.genome, "--genome"), parse_hap_paths(a.repeats, "--repeats"), parse_hap_paths(a.genes, "--genes"), contigs)


def declared_confounders(path, key="copy_id"):
    if not path:
        return {}, []
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    if key not in cols:
        raise PortError("%s: confounder table without the column %s" % (path, key))
    return {r[key]: {c: r[c] for c in cols if c != key} for r in rows}, [c for c in cols if c != key]


def confounder_header(declared_cols):
    return ("declared confounders: %s" % ", ".join(declared_cols)) if declared_cols else CONF_NOT_DECLARED + " (only the locus confounders computed from the inputs are used)"


# --------------------------------------------------------------------------------------------- raw and stratified, side by side
def _num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if x == x else None


def strata(rows, col, nbins=3):
    """-> {row index: stratum label}. Numeric column -> quantile bins (labels with the bounds); text column -> its value;
    a state text (not assessed ...) -> its own stratum 'not assessed'."""
    nums = [(i, _num(r.get(col))) for i, r in enumerate(rows)]
    vals = sorted(x for _, x in nums if x is not None)
    numeric = len(vals) >= max(1, 0.5 * len(rows)) and all(_num(r.get(col)) is not None or K.is_state(str(r.get(col, ""))) or str(r.get(col, "")) == "" for r in rows)
    out = {}
    if numeric and vals:
        k = max(1, min(nbins, len(set(vals))))
        cuts = [vals[min(len(vals) - 1, int(len(vals) * q / k))] for q in range(1, k)]
        for i, x in nums:
            if x is None:
                out[i] = "not assessed"
                continue
            b = sum(1 for c in cuts if x >= c)
            lo = vals[0] if b == 0 else cuts[b - 1]
            hi = cuts[b] if b < len(cuts) else vals[-1]
            out[i] = "Q%d of %d [%s, %s]" % (b + 1, k, "%.4g" % lo, "%.4g" % hi)
    else:
        for i, r in enumerate(rows):
            v = str(r.get(col, "")).strip()
            out[i] = "not assessed" if (not v or K.is_state(v)) else v
    return out


def raw_and_stratified(rows, group_col, outcome_col, confounders, nbins=3, resolved=None):
    """counts of the outcome per group, raw and in every stratum of every confounder (side by side, long table).
    resolved(row) -> bool decides whether the outcome is resolved; the unresolved count stands beside the resolved one."""
    resolved = resolved or (lambda r: not K.is_state(str(r.get(outcome_col, ""))) and str(r.get(outcome_col, "")) != "")
    out = []

    def block(conf, label, idx):
        c = collections.Counter()
        u = collections.Counter()
        for i in idx:
            r = rows[i]
            g = r.get(group_col, "")
            if resolved(r):
                c[(g, r.get(outcome_col, ""))] += 1
            else:
                u[g] += 1
        groups = sorted({g for g, _ in c} | set(u))
        outs = sorted({o for _, o in c})
        for o in outs:
            for g in groups:
                out.append(dict(confounder=conf, stratum=label, outcome=o, group=g, n=c[(g, o)], n_unresolved_in_group=u[g],
                                n_group_in_stratum=sum(c[(g, x)] for x in outs) + u[g]))
    block("(raw)", "all", range(len(rows)))
    for conf in confounders:
        st = strata(rows, conf, nbins)
        by = collections.defaultdict(list)
        for i, lab in st.items():
            by[lab].append(i)
        for lab in sorted(by):
            block(conf, lab, by[lab])
    return out


RS_COLS = ["confounder", "stratum", "outcome", "group", "n", "n_unresolved_in_group", "n_group_in_stratum"]


def association(rows, group_col, confounders):
    """association of a group column with each confounder: per group, n, median and range of a numeric confounder, or the counts of a
    text confounder; descriptive only (no test)."""
    out = []
    for conf in confounders:
        by = collections.defaultdict(list)
        for r in rows:
            by[r.get(group_col, "")].append(r.get(conf, ""))
        for g in sorted(by):
            xs = [_num(v) for v in by[g]]
            num = [x for x in xs if x is not None]
            if num and len(num) >= 0.5 * len(xs):
                out.append(dict(confounder=conf, group=g, n=len(xs), n_assessed=len(num), summary="median %.4g; range %.4g - %.4g" % (statistics.median(num), min(num), max(num))))
            else:
                cnt = collections.Counter(str(v) if v not in ("", None) else "not assessed" for v in by[g])
                out.append(dict(confounder=conf, group=g, n=len(xs), n_assessed=sum(n for k, n in cnt.items() if not K.is_state(k)),
                                summary="; ".join("%s %d" % kv for kv in sorted(cnt.items()))))
    return out


ASSOC_COLS = ["confounder", "group", "n", "n_assessed", "summary"]


def attach_confounders(rows, ctx, declared, declared_cols=(), source_col="source"):
    """adds the locus confounders (and the declared ones; a copy missing from the declared table reads 'not declared') to rows with
    haplotype, contig, start0, end; -> confounder column names"""
    for r in rows:
        if r.get("contig") not in (None, "") and str(r.get("start0", "")).lstrip("-").isdigit():
            r.update(ctx.of(r.get("haplotype", ""), r["contig"], r["start0"], r["end"], r.get(source_col, "")))
        else:
            r.update({c: "not assessed: no interval" for c in LOCUS_CONFOUNDERS})
            r["annotation_source"] = r.get(source_col, "") or "not assessed: no source column"
        d = declared.get(r.get("copy_id", ""), {})
        for k in declared_cols:
            v = d.get(k, "")
            r["declared:" + k] = v if v != "" else NOT_DECLARED
    return LOCUS_CONFOUNDERS + ["declared:" + k for k in declared_cols]


def standard_header(haplotypes, a, declared_cols, extra=()):
    """the reviewer-proof header lines of every ported table"""
    return [scope_line(haplotypes, getattr(a, "scope", "")), sampling_line(getattr(a, "sampling", "")), confounder_header(declared_cols), TRANSFER_NOTE] + list(extra)
