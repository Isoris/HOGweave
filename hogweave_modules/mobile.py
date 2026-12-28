"""mobile: is a gene family a mobile element that was annotated as a gene? One state per family with its evidence (29 Dec 2026, lane WL142;
domain and repeat rules after family_spread/s03 of paper MS2B, the element rule is new).

    python -B hogweave_cli.py family mobile-state --copies COPIES.tsv --domains DOMAINS.tsv [--repeats HAP=GFF3 ...]
           [--genome HAP=FASTA ... --hmm PF00078.hmm.gz ...] --out MOBILE

Evidence, kept apart:
  D domain   the protein carries an enzyme of a mobile element (list SIGNATURES, or --signatures)
  H host     the protein carries any other domain, except the neutral ones (enzymes that both genes and elements have)
  R repeat   share of the gene covered by NAMED repeats; unnamed repeats apart; the longest element owns a base
  E element  the gene lies inside an element: at least two different enzymes on the strand of the gene, in the order of a known element, with gaps
             of at most --max-gap, and the span from the first to the last covers at least half of the gene. An enzyme near the gene is no evidence.
             Copies within --place-gap of each other are ONE place: a tandem array repeats its surroundings too.
States, first rule that holds:
  mobile          D in >= 2 copies and in >= half of the copies with any domain; or E in >= --min-places places and >= half of the places read,
                  while fewer than half of the copies with a domain result carry a host domain
  probable        median of R >= --repeat-share, no D, no H, and a domain result for at least half of the copies
  host            at least one copy with H (R >= --repeat-share is then written as a warning about the repeat library)
  not_assessable  a domain result for fewer than half of the copies
  not_indicated   the rest
No family is removed. A table that is not given = `not assessed` for that evidence, never `no`."""
import collections
import gzip
import math
import os
import random

from . import contract as K
from . import familycard as FC
from . import portcommon as PC

__version__ = "0.1.0 (29 Dec 2026)"

SIGNATURES = dict(
    PF00078="reverse transcriptase", PF07727="reverse transcriptase", PF13966="reverse transcriptase (zinc-binding)", PF14529="endonuclease-reverse transcriptase", PF00665="integrase", PF13683="integrase",
    PF13333="integrase", PF22936="integrase/pol", PF17921="integrase zinc binding", PF02022="integrase zinc binding", PF18697="retroviral integrase C-terminal", PF00552="integrase DNA binding", PF24626="integrase SH3",
    PF00075="RNase H", PF13456="RNase H", PF17917="RNase H of reverse transcriptase", PF17919="RNase H of reverse transcriptase", PF00077="retroviral protease", PF08284="retroviral protease", PF13975="retroviral protease",
    PF03732="gag", PF02093="gag", PF14223="gag", PF19259="gag (PNMA/LDOC1 type)", PF16297="gag (LDOC1/PNMA type)", PF01359="transposase", PF13358="transposase DDE", PF03184="transposase DDE", PF13359="transposase DDE",
    PF04827="transposase", PF13612="transposase DDE", PF13586="transposase DDE", PF01609="transposase DDE", PF13843="transposase IS4 / piggyBac", PF13842="piggyBac zinc ribbon", PF01498="transposase Tc3 HTH",
    PF05699="hAT dimerisation", PF14291="hAT, DUF4371", PF05485="THAP (transposase-derived)", PF10551="MULE transposase", PF00872="transposase mutator", PF12017="P-element transposase", PF21787="P-element transposase",
    PF21788="P-element transposase", PF14214="Helitron-like helicase N", PF21530="Pif1/Helitron", PF20209="Helitron, DUF6570", PF18701="DUF5641 (Pao)", PF05380="Pao peptidase", PF03564="DUF1759 (Pao gag)", PF03221="Tc5 HTH")
NEUTRAL = dict(PF03372="endonuclease / exonuclease / phosphatase", cd09076="L1 endonuclease", cd09273="RNase H", cd09274="RNase H", PS50994="integrase catalytic", PS50879="RNase H", PS50878="reverse transcriptase", SSF53098="RNase H-like",
               SSF56672="DNA/RNA polymerases", SSF56219="DNase I-like")
# part of an element that a model marks; the orders in which the parts follow each other in an element
PART = dict(PF03372="endonuclease", PF14529="endonuclease", PF00078="reverse transcriptase", PF07727="reverse transcriptase", PF00665="integrase", PF00075="RNase H", PF13456="RNase H", PF17917="RNase H", PF17919="RNase H",
            PF00077="protease", PF08284="protease", PF13975="protease", PF03732="gag", PF02093="gag", PF14223="gag", PF01359="transposase", PF13359="transposase", PF13843="transposase")
ORDERS = [("LINE", ["endonuclease", "reverse transcriptase", "RNase H"]), ("LTR, Gypsy order", ["gag", "protease", "reverse transcriptase", "RNase H", "integrase"]), ("LTR, Copia order", ["gag", "protease", "integrase", "reverse transcriptase", "RNase H"])]
FAMILY_COLS = ["family", "state", "basis", "warning", "copies", "copies_with_domain_result", "copies_with_any_domain", "copies_mobile_domain", "copies_host_domain", "mobile_domains", "repeat_share_median", "unnamed_repeat_share_median", "main_repeat_class",
               "places", "places_read", "places_inside_element", "copies_inside_element", "element_type"]
COPY_COLS = ["copy_id", "family", "haplotype", "contig", "start0", "end", "strand", "place", "domain_result", "mobile_domain", "host_domain", "repeat_share", "unnamed_repeat_share", "repeat_class", "element", "element_from", "element_to", "enzymes_same_strand"]
NA = "not assessed"
SKIP = {"repeat_region", "target_site_duplication", "long_terminal_repeat"}


# --------------------------------------------------------------------------------------------- repeats
def repeat_class(text, kind=""):
    """class of a repeat row -> name, or '' for repeats without a name and for tandem repeats"""
    u = (text or kind).lower()
    if "ltr" in u:
        return "LTR/Gypsy" if "gypsy" in u else "LTR/Copia" if "copia" in u else "LTR"
    if "helitron" in u:
        return "DNA/Helitron"
    if u.startswith("line"):
        return "LINE"
    if u.startswith(("dna", "mite", "tir")) or "polinton" in u or "maverick" in u:
        return "DNA/TIR"
    if "dirs" in u or "penelope" in u or "sine" in u or "retro" in u:
        return "other retroelement"
    return ""


def repeat_cover(path, loci):
    """GFF3 of repeats, loci [(id, contig, start0, end)] -> {id: (named share, unnamed share, main class)}"""
    import numpy as np
    want = collections.defaultdict(list)
    for x in loci:
        want[x[1]].append(x)
    names, rows = [], {c: [] for c in want}
    code = {}
    seen = set()
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 9:
                continue
            seen.add(f[0])
            if f[2] in SKIP or f[0] not in rows:
                continue
            a = dict(q.split("=", 1) for q in f[8].split(";") if "=" in q)
            k = repeat_class(a.get("classification", a.get("Classification", "")), f[2])
            if k not in code:
                code[k] = len(names)
                names.append(k)
            rows[f[0]].append((int(f[4]) - int(f[3]) + 1, int(f[3]) - 1, int(f[4]), code[k]))
    if not seen & set(want):
        raise PC.PortError("%s: no contig of the copies table is in the repeat annotation" % path)
    out = {}
    for c, L in want.items():
        v = sorted(rows[c])
        n = max([x[2] for x in v] + [x[3] for x in L])
        A = np.full(n, 255, np.uint8)
        for _w, s, e, k in v:                                     # short first: a base belongs to the longest element over it
            A[s:e] = k
        for i, _c, s, e in L:
            b = np.bincount(A[s:e], minlength=256)[:len(names)] if names else np.zeros(0)
            unnamed = float(b[code[""]]) if "" in code else 0.0
            named = {names[j]: int(b[j]) for j in range(len(names)) if names[j]}
            top = max(named, key=lambda k: (named[k], k)) if named else ""
            out[i] = (sum(named.values()) / (e - s), unnamed / (e - s), top if named and named[top] else "")
    return out


# --------------------------------------------------------------------------------------------- the element around the gene
RC = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")
_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {(a + b + c).encode(): _AA[16 * i + 4 * j + k] for i, a in enumerate(_B) for j, b in enumerate(_B) for k, c in enumerate(_B)}


def frames(seq, shift, least=40):
    """open stretches of the three frames of `seq` (bytes, reading direction) -> [(start on the scale of the gene, protein)]"""
    out = []
    for f in range(3):
        p = "".join(CODON.get(seq[i:i + 3], "X") for i in range(f, len(seq) - 2, 3))
        k = 0
        for o in p.split("*"):
            if len(o) >= least:
                out.append((f + 3 * k - shift, o))
            k += len(o) + 1
    return out


def scan(copies, genomes, hmms, window, evalue, threads):
    """-> {copy_id: [(part, accession, start, end)]}: enzymes on the strand of the gene, positions from the first base of the gene (0), reading direction"""
    try:
        import pyhmmer
    except ImportError:
        raise PC.PortError("--hmm needs the Python package pyhmmer (pip install pyhmmer), or give the enzymes as a table with --enzymes")
    ab, H = pyhmmer.easel.Alphabet.amino(), []
    text = lambda x: x.decode() if isinstance(x, bytes) else (x or "")
    for p in hmms:
        with (gzip.open if p.endswith(".gz") else open)(p, "rb") as fh:
            with pyhmmer.plan7.HMMFile(fh) as f:
                H += list(f)
    acc = {text(h.name): text(h.accession).split(".")[0] or text(h.name) for h in H}
    bad = [a for a in acc.values() if a not in PART]
    if bad:
        raise PC.PortError("--hmm %s: no part of an element is defined for this model (known: %s)" % (bad[0], ", ".join(sorted(PART))))
    ids, Q, G = [c["copy_id"] for c in copies], [], {}
    for i, c in enumerate(copies):
        if c["haplotype"] not in G:
            G[c["haplotype"]] = Fasta(genomes[c["haplotype"]])
        g = G[c["haplotype"]]
        a, b = max(0, c["start0"] - window), min(g.length(c["contig"]), c["end"] + window)
        s = g.fetch(c["contig"], a, b)
        left = c["start0"] - a
        if c["strand"] == "-":
            s, left = s.translate(RC)[::-1], b - c["end"]
        for x, o in frames(s, left):
            Q.append(pyhmmer.easel.TextSequence(name=("%d|%d" % (i, x)).encode(), sequence=o).digitize(ab))
    out = collections.defaultdict(list)
    for top in pyhmmer.hmmsearch(H, Q, Z=20000, cpus=threads):
        a = acc[text(top.query.name)]
        for h in top:
            if h.evalue < evalue:
                i, x = text(h.name).split("|")
                for d in h.domains:
                    if d.i_evalue < evalue:
                        out[ids[int(i)]].append((PART[a], a, int(x) + 3 * (d.alignment.target_from - 1), int(x) + 3 * d.alignment.target_to))
    return {k: sorted(set(v), key=lambda t: (t[2], t[3], t[1])) for k, v in out.items()}


class Fasta:
    def __init__(self, path):
        if not os.path.isfile(path + ".fai"):
            raise PC.PortError("%s: no .fai beside the FASTA" % path)
        self.fh, self.ix = open(path, "rb"), {}
        with open(path + ".fai", encoding="utf-8") as fh:
            for x in fh:
                f = x.split("\t")
                self.ix[f[0]] = tuple(int(v) for v in f[1:5])

    def length(self, c):
        if c not in self.ix:
            raise PC.PortError("contig %s is not in the FASTA" % c)
        return self.ix[c][0]

    def fetch(self, c, a, b):
        _n, o, w, lw = self.ix[c]
        p = lambda x: o + (x // w) * lw + x % w
        self.fh.seek(p(a))
        return self.fh.read(p(b) - p(a)).replace(b"\n", b"").replace(b"\r", b"").upper()


def element(hits, length, max_gap):
    """best chain of at least two different parts in the order of an element that covers at least half of the gene -> (type, from, to) or None"""
    best = None
    for name, order in ORDERS:
        h = [x for x in hits if x[0] in order]
        chain = []                                                # (parts, from, to), extended hit by hit
        for part, _a, s, e in h:
            r = order.index(part)
            new = [((r,), s, e)]
            for ps, a, b in chain:
                if s - b <= max_gap and r >= ps[-1]:
                    new.append((ps if r == ps[-1] else ps + (r,), a, max(b, e)))
            chain += new
            chain = list({(ps, a): (ps, a, b) for ps, a, b in sorted(chain, key=lambda t: t[2])}.values())
        for ps, a, b in chain:
            if len(ps) > 1 and min(b, length) - max(a, 0) >= 0.5 * length:
                k = (len(ps), min(b, length) - max(a, 0), b - a)
                if best is None or k > best[0]:
                    best = (k, (name, a, b))
    return best and best[1]


def places(copies, gap):
    """copy_id -> number of its place: copies of one family closer than `gap` on one contig are one place"""
    out, n, last = {}, 0, None
    for c in sorted(copies, key=lambda c: (c["family"], c["haplotype"], c["contig"], c["start0"], c["end"])):
        k = (c["family"], c["haplotype"], c["contig"])
        if last is None or last[0] != k or c["start0"] - last[1] > gap:
            n += 1
            last = (k, c["end"])
        else:
            last = (k, max(last[1], c["end"]))
        out[c["copy_id"]] = n
    return out


# --------------------------------------------------------------------------------------------- states
def median(v):
    v = sorted(v)
    return None if not v else v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2


def judge(rows, o):
    """rows of one family (COPY_COLS as Python values; None = not assessed) -> dict FAMILY_COLS"""
    n = len(rows)
    res = [r for r in rows if r["domain_result"]]
    D, H = [r for r in res if r["mobile_domain"]], [r for r in res if r["host_domain"]]
    anyd = sum(bool(r["mobile_domain"] or r["host_domain"]) for r in res)
    R = median([r["repeat_share"] for r in rows if r["repeat_share"] is not None])
    U = median([r["unnamed_repeat_share"] for r in rows if r["unnamed_repeat_share"] is not None])
    P = collections.defaultdict(list)
    for r in rows:
        if r["element"] is not None:
            P[r["place"]].append(bool(r["element"]))
    inside = sum(any(v) for v in P.values())
    kinds = collections.Counter(r["element"] for r in rows if r["element"])
    dom = collections.Counter(x for r in D for x in r["mobile_domain"].split("; "))
    cl = collections.Counter(r["repeat_class"] for r in rows if r["repeat_class"])
    by_d, by_e = len(D) >= 2 and 2 * len(D) >= anyd, inside >= o.min_places and 2 * inside >= len(P) and 2 * len(H) < max(len(res), 1)
    warn = []
    if by_d or by_e:
        st = "mobile"
        b = (["enzyme of a mobile element in %d of %d copies with a domain" % (len(D), anyd)] if by_d else []) + (["gene inside an element (%s) at %d of %d independent places" % (kinds.most_common(1)[0][0], inside, len(P))] if by_e else [])
        basis = "; ".join(b)
        if by_d and not by_e and 2 * len(D) < len(res):
            warn.append("weaker evidence: the enzyme is seen in %d of %d copies with a domain result" % (len(D), len(res)))
        if H:
            warn.append("%d copies also carry a host domain" % len(H))
    elif R is not None and R >= o.repeat_share and not D and not H and 2 * len(res) >= n:
        st, basis = "probable", "named repeats cover %.2f of the gene (median); no domain in any copy" % R
    elif H:
        st, basis = "host", "host domain in %d of %d copies with a domain result" % (len(H), len(res))
        if D:
            warn.append("enzyme of a mobile element in %d copies" % len(D))
        if R is not None and R >= o.repeat_share:
            warn.append("named repeats cover %.2f of the gene: the repeat library may contain this gene family" % R)
    elif 2 * len(res) < n:
        st, basis = "not_assessable", "domain result for %d of %d copies" % (len(res), n)
        if R is not None and R >= o.repeat_share:
            warn.append("named repeats cover %.2f of the gene" % R)
    else:
        st, basis = "not_indicated", "no enzyme of a mobile element and no host domain" + ("" if R is None else "; named repeats cover %.2f of the gene" % R)
    if inside and st != "mobile":
        warn.append("gene inside an element at %d of %d places" % (inside, len(P)))
    f = lambda v: NA if v is None else round(v, 4)
    return dict(family=rows[0]["family"], state=st, basis=basis, warning="; ".join(warn), copies=n, copies_with_domain_result=len(res), copies_with_any_domain=anyd, copies_mobile_domain=len(D), copies_host_domain=len(H),
                mobile_domains="; ".join("%s (%d)" % x for x in dom.most_common()), repeat_share_median=f(R), unnamed_repeat_share_median=f(U), main_repeat_class=cl.most_common(1)[0][0] if cl else "", places=len({r["place"] for r in rows}), places_read=len(P) or NA,
                places_inside_element=inside if P else NA, copies_inside_element=sum(bool(r["element"]) for r in rows) if P else NA, element_type="; ".join("%s (%d)" % x for x in kinds.most_common()))


def read_domains(path, copies, searched, mobile, neutral, databases):
    cols, rows = FC._rows(path)
    FC._need(cols, ["copy_id", "accession"] + (["database"] if databases else []), "--domains")
    res, D, H = set(), collections.defaultdict(set), collections.defaultdict(set)
    if searched:
        c2, r2 = FC._rows(searched)
        FC._need(c2, ["copy_id"], "--searched")
        res = {r["copy_id"] for r in r2 if r["copy_id"] in copies}
    left = 0
    for r in rows:
        c, a = r["copy_id"], r["accession"].split(".")[0]
        if c not in copies:
            left += 1
            continue
        res.add(c)
        if databases and r["database"] not in databases:
            continue
        if a in mobile:
            D[c].add("%s %s" % (a, mobile[a]))
        elif a not in neutral:
            H[c].add(a)
    return res, D, H, left


def cmd_mobile(a):
    from . import family as F
    try:
        copies = FC.read_copies(a.copies)
        haps = {c["haplotype"] for c in copies.values()}
        rep, gen = PC.parse_pairs(a.repeats, "--repeats"), PC.parse_pairs(a.genome, "--genome")
        PC.known(list(rep) + list(gen), haps, "haplotype of --repeats / --genome", "the copies table")
        PC.option_range(a, ["repeat_share"], 0, 1)
        PC.option_range(a, ["max_gap", "place_gap", "window", "min_places", "controls"], 0)
        if bool(a.hmm) != bool(gen):
            raise PC.PortError("--hmm and --genome belong together")
        if a.enzymes and a.hmm:
            raise PC.PortError("give --enzymes or --hmm, not both")
        mob, neu = dict(SIGNATURES), dict(NEUTRAL)
        if a.signatures:
            c_, r_ = FC._rows(a.signatures)
            FC._need(c_, ["accession", "kind", "name"], "--signatures")
            PC.unique([r["accession"] for r in r_], a.signatures, "accession")
            PC.known([r["kind"] for r in r_], ["mobile", "neutral"], "kind", "mobile, neutral")
            mob, neu = ({r["accession"]: r["name"] for r in r_ if r["kind"] == k} for k in ("mobile", "neutral"))
        res, D, H, left = read_domains(a.domains, copies, a.searched, mob, neu, {x for x in a.databases.split(",") if x})
        cover = {}
        for h, p in rep.items():
            cover.update(repeat_cover(p, [(i, c["contig"], c["start0"], c["end"]) for i, c in copies.items() if c["haplotype"] == h]))
        hits, read = {}, set()
        if a.enzymes:
            c_, r_ = FC._rows(a.enzymes)
            FC._need(c_, ["copy_id", "accession", "start", "end"], "--enzymes")
            PC.known([r["accession"] for r in r_], PART, "accession", "the list of element parts")
            PC.known([r["copy_id"] for r in r_], copies, "copy_id of --enzymes", "the copies table")
            read, hits = set(copies), collections.defaultdict(list)
            for r in r_:
                hits[r["copy_id"]].append((PART[r["accession"]], r["accession"], int(r["start"]), int(r["end"])))
            hits = {k: sorted(v, key=lambda t: (t[2], t[3])) for k, v in hits.items()}
        elif a.hmm:
            sel = [c for c in copies.values() if c["haplotype"] in gen]
            read = {c["copy_id"] for c in sel}
            hits = scan(sel, gen, a.hmm, a.window, a.evalue, a.threads)
    except (PC.PortError, FC.CardError, F.FamilyError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    pl, rows = places(copies.values(), a.place_gap), []
    for i, c in copies.items():
        r = dict(c, place=pl[i], domain_result=i in res, mobile_domain="; ".join(sorted(D[i])) if i in D else "", host_domain="; ".join(sorted(H[i])) if i in H else "", element=None)
        r["repeat_share"], r["unnamed_repeat_share"], r["repeat_class"] = cover.get(i, (None, None, ""))
        if i in read:
            h = hits.get(i, [])
            e = element(h, c["end"] - c["start0"], a.max_gap)
            r.update(element=e[0] if e else "", element_from=e[1] if e else "", element_to=e[2] if e else "", enzymes_same_strand="; ".join("%s %d..%d" % (p, s, t) for p, _a, s, t in h))
        rows.append(r)
    fam = collections.OrderedDict()
    for r in sorted(rows, key=lambda r: (r["family"], r["haplotype"], r["contig"], r["start0"])):
        fam.setdefault(r["family"], []).append(r)
    J = [judge(v, a) for v in fam.values()]
    st = {j["family"]: j["state"] for j in J}
    ctl = []
    if read:                                                      # how often ordinary genes show the same signs
        rng = random.Random(a.seed)
        pool = [r for r in rows if st[r["family"]] == "host" and r["element"] is not None]
        for j in J:
            if j["places_inside_element"] in (NA, 0):
                continue
            me = [r for r in fam[j["family"]] if r["element"] is not None]
            L = median([r["end"] - r["start0"] for r in me])
            near = sorted(pool, key=lambda r: (abs(math.log((r["end"] - r["start0"]) / L)), r["copy_id"]))[:max(4 * a.controls, 1)]
            near = [r for r in near if r["family"] != j["family"]]
            q = rng.sample(near, min(a.controls, len(near)))
            sh = lambda v, f: round(sum(map(f, v)) / len(v), 4) if v else NA
            ctl.append(dict(family=j["family"], state=j["state"], copies=len(me), share_inside_element=sh(me, lambda r: bool(r["element"])), share_enzyme_on_strand=sh(me, lambda r: bool(r["enzymes_same_strand"])), control_copies=len(q),
                            control_share_inside_element=sh(q, lambda r: bool(r["element"])), control_share_enzyme_on_strand=sh(q, lambda r: bool(r["enzymes_same_strand"]))))
    ins = [a.copies, a.domains, a.searched, a.signatures, a.enzymes] + list(rep.values()) + list(a.hmm or [])
    S = F.Step(a.out, "mobile-state", a.guard_config, False, [x for x in ins if x], {k: v for k, v in vars(a).items() if k not in ("func", "out", "guard_config", "copies", "domains", "genome", "repeats", "hmm") and not callable(v)})
    S.ask(list(copies))
    cnt = collections.Counter(st.values())
    head = ["states: " + ", ".join("%s %d" % (k, cnt[k]) for k in ("mobile", "probable", "host", "not_indicated", "not_assessable")),
            "no family or cluster is removed; a state is a note for the reader", "repeat evidence: %s; element evidence: %s" % (("read for " + ", ".join(sorted(rep))) if rep else NA, "read for %d copies" % len(read) if read else NA),
            "rules: repeat share %.2f; element: gaps up to %d bp, at least %d independent places (copies within %d bp are one place)" % (a.repeat_share, a.max_gap, a.min_places, a.place_gap),
            "host = the protein carries a domain of a normal gene; it does not prove that the gene works. A gene that came from an element and now serves the organism can be called mobile", "domain rows of copies that are not in the copies table: %d" % left]
    f = lambda v: NA if v is None else "yes" if v is True else "no" if v is False else round(v, 4) if isinstance(v, float) else v
    S.write("MOBILE_FAMILIES.tsv", J, FAMILY_COLS, head)
    S.write("MOBILE_COPIES.tsv", [{k: f(r.get(k, "")) if not (k == "element" and r[k] == "") else "none" for k in COPY_COLS} for r in rows], COPY_COLS, head)
    if ctl:
        S.write("MOBILE_CONTROLS.tsv", ctl, list(ctl[0]), head + ["controls = copies of `host` families of similar length; an enzyme near a gene is common, the gene inside an element should not be"])
    S.finish()
    print(head[0])
    for j in J:
        if j["state"] in ("mobile", "probable"):
            print("  %s: %s: %s" % (j["family"], j["state"], j["basis"]))
    return 0


def add_commands(sub, common):
    s = common(sub.add_parser("mobile-state", help="is a family a mobile element annotated as a gene? one state per family with the evidence; removes nothing"))
    s.add_argument("--copies", required=True, help="copy_id, family, haplotype, contig, start0, end, strand (0-based half-open; the table of `plot familycard`)")
    s.add_argument("--domains", required=True, help="copy_id, accession [, database]: every domain row of every copy")
    s.add_argument("--searched", default="", help="table with copy_id: copies whose protein was searched, also those without a domain (default: copies with a row in --domains)")
    s.add_argument("--databases", default="", help="comma list: use only these values of the column `database` for the domains; the other rows still count as searched")
    s.add_argument("--signatures", default="", help="table accession, kind (mobile | neutral), name; replaces the built-in list")
    s.add_argument("--repeats", action="append", default=[], metavar="HAP=GFF3", help="repeat annotation with the attribute `classification`")
    s.add_argument("--genome", action="append", default=[], metavar="HAP=FASTA", help="with --hmm; .fai beside it")
    s.add_argument("--hmm", action="append", default=[], help="profile of an enzyme (repeat), e.g. PF00078 reverse transcriptase, PF03372 endonuclease, PF00665 integrase; needs pyhmmer")
    s.add_argument("--enzymes", default="", help="instead of --hmm: copy_id, accession, start, end on the strand of the gene, 0 = first base of the gene; no row = searched, none found")
    s.add_argument("--window", type=int, default=6000)
    s.add_argument("--evalue", type=float, default=1e-3)
    s.add_argument("--max-gap", type=int, default=1500)
    s.add_argument("--place-gap", type=int, default=500_000)
    s.add_argument("--min-places", type=int, default=3)
    s.add_argument("--repeat-share", type=float, default=0.8)
    s.add_argument("--controls", type=int, default=100)
    s.add_argument("--threads", type=int, default=2)
    s.add_argument("--seed", type=int, default=1)
    s.set_defaults(func=cmd_mobile, guarded_by_step=True)
    return [s]
