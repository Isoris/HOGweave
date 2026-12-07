"""POS- / NEG- controls on the built correspondence, and the per-locus validation tables.

Sampling procedure (stated for every control): unit = one pair (copy of genome A, copy of genome B) taken from every HOG at
the root node that holds exactly one protein of every species of the tree; n = all such HOGs (no sub-sampling);
permutations use random.Random(seed) with the seed written in the table."""
import random

from . import util as U
from .engine import ASSIGNED, AMBIGUOUS, NOT_FOUND, NOT_TESTABLE, STATES

CONTROL_COLS = ["control", "kind", "unit", "n_units", "n_same_slot", "share_same_slot", "expected", "seed", "note"]
LOCUS_COLS = ["locus", "selection", "genome", "n_copies", "n_ASSIGNED", "n_AMBIGUOUS", "n_NOT_FOUND", "n_NOT_TESTABLE", "share_without_slot",
              "n_hogs_focus", "n_slots", "n_slots_one_copy_in_each_genome", "biotypes", "top_reasons", "partner_contigs", "expected_partner_interval",
              "n_partners_in_expected_interval", "order_spearman_rho", "note"]


def _single(row, which="ref"):
    pgs = {p[0] for p in row["_pg"].get(which, [])}
    return (next(iter(row["_hogs"])) if len(row["_hogs"]) == 1 else None, next(iter(pgs)) if len(pgs) == 1 else None)


def single_copy_pairs(build, a, b):
    """[(copy id in a, copy id in b)] from root HOGs with exactly one protein of every species"""
    H, tree = build.hogs, build.tree
    root = tree.root.name
    sp_a, sp_b = build.cfg["genomes"][a]["species"], build.cfg["genomes"][b]["species"]
    prot_copy = {}
    for cid, row in build.copies.items():
        if row["n_proteins"]:
            for p in row["protein_id"].split("; "):
                prot_copy[p] = cid
    n_sp = len(tree.leaves)
    pairs = []
    for h, mem in enumerate(H.hog_members[root]):
        if len(mem) != n_sp or len({H.gene_species[g] for g in mem}) != n_sp:
            continue
        ga = [H.genes[g] for g in mem if H.gene_species[g] == sp_a][0]
        gb = [H.genes[g] for g in mem if H.gene_species[g] == sp_b][0]
        if ga in prot_copy and gb in prot_copy:
            pairs.append((prot_copy[ga], prot_copy[gb]))
    return pairs


def _share(pairs, key_a, key_b):
    n = 0
    for x, y in pairs:
        ka, kb = key_a(x), key_b(y)
        if None not in ka and ka == kb:
            n += 1
    return n


def run_controls(build, a, b, seed=20261208, shifts=(1, 5, 50)):
    C = build.copies
    pairs = single_copy_pairs(build, a, b)
    rows = []
    unit = "pair (%s copy, %s copy) of one root HOG with one protein in each of the %d species" % (a, b, len(build.tree.leaves))

    def add(name, kind, n_same, expected, note, sd=""):
        rows.append(dict(control=name, kind=kind, unit=unit, n_units=len(pairs), n_same_slot=n_same,
                         share_same_slot=(n_same / len(pairs)) if pairs else "", expected=expected, seed=sd, note=note))

    true_key = lambda cid: _single(C[cid])
    add("POS-single-copy-HOG pairs in one slot", "POS-", _share(pairs, true_key, true_key), "high",
        "pairs whose two copies have one HOG at the focus node, one pangene entry, and share both")
    st = {}
    for x, y in pairs:
        for cid in (x, y):
            st[C[cid]["state"]] = st.get(C[cid]["state"], 0) + 1
    rows.append(dict(control="POS-single-copy-HOG copies: states", kind="POS-", unit="copy of a pair above", n_units=2 * len(pairs),
                     n_same_slot="", share_same_slot="", expected="mostly ASSIGNED", seed="",
                     note="; ".join("%s %d" % (s, st.get(s, 0)) for s in STATES)))
    # NEG-1: pangene entries permuted among the copies of genome a
    rnd = random.Random(seed)
    ids_a = [cid for cid, r in C.items() if r["genome"] == a and _single(r)[1] is not None]
    perm = ids_a[:]; rnd.shuffle(perm)
    pg_perm = {cid: _single(C[p])[1] for cid, p in zip(ids_a, perm)}
    add("NEG-pangene entries permuted among %s copies" % a, "NEG-", _share(pairs, lambda c: (_single(C[c])[0], pg_perm.get(c)), true_key), "near 0",
        "the syntenic position of each %s copy is replaced by that of another %s copy; HOGs unchanged" % (a, a), seed)
    # NEG-2: HOG labels permuted among the copies of genome b
    ids_b = [cid for cid, r in C.items() if r["genome"] == b and _single(r)[0] is not None]
    perm = ids_b[:]; rnd.shuffle(perm)
    hog_perm = {cid: _single(C[p])[0] for cid, p in zip(ids_b, perm)}
    add("NEG-HOG labels permuted among %s copies" % b, "NEG-", _share(pairs, true_key, lambda c: (hog_perm.get(c), _single(C[c])[1])), "near 0",
        "the HOG at the focus node of each %s copy is replaced by that of another %s copy; pangene entries unchanged" % (b, b), seed)
    # NEG-3: rank shift along the genome of a (the pangene entry of the gene k genes further on the same contig)
    order = sorted((r["contig"], r["start0"], cid) for cid, r in C.items() if r["genome"] == a and r["n_proteins"])
    pos = {cid: i for i, (_c, _s, cid) in enumerate(order)}
    for k in shifts:
        def shifted(cid, k=k):
            i = pos.get(cid)
            if i is None or i + k >= len(order) or order[i + k][0] != order[i][0]:
                return (None, None)
            return (_single(C[cid])[0], _single(C[order[i + k][2]])[1])
        add("NEG-syntenic position taken %d genes further on the %s contig" % (k, a), "NEG-", _share(pairs, shifted, true_key), "near 0",
            "tests that a slot needs the copy's own position, not a nearby one")
    return rows, pairs


def crosswalk_shift_control(build, shift=1000000):
    """NEG-: the crosswalk run on gene coordinates moved by `shift` bp must accept no GENESPACE id"""
    from . import genespace as GS
    cfg = build.cfg
    gs = cfg["genespace"]
    pg_path = GS.pangenes_path(gs["pangenes_dir"], gs["reference"])
    out = []
    for k, g in cfg["genomes"].items():
        if not g.get("genespace_genome"):
            continue
        genes = {gid: (v[0], v[1] + shift, v[2] + shift, v[3]) for gid, v in build.gen[k][0].items()}
        acc, rej = GS.crosswalk(((r["id"], r["chr"], GS.num(r["start"]), GS.num(r["end"])) for r in GS.read_pangenes(pg_path) if r["genome"] == g["genespace_genome"]),
                                g.get("genespace_prefix", g["genespace_genome"] + "_"), genes, float(gs.get("min_reciprocal_overlap", 0.9)))
        out.append(dict(control="NEG-crosswalk with %s gene coordinates moved by %d bp" % (k, shift), kind="NEG-", unit="GENESPACE id of %s" % k,
                        n_units=len(acc) + len(rej), n_same_slot=len(acc), share_same_slot=(len(acc) / (len(acc) + len(rej))) if (acc or rej) else "",
                        expected="0 accepted", seed="", note="n_same_slot column = ids accepted by the crosswalk"))
    return out


def invariants(build):
    """checks that must hold on every build -> [(name, ok, detail)]"""
    C = build.copies
    out = []
    bad = [c for c, r in C.items() if r["n_proteins"] == 0 and r["slot_id"] != "none"]
    out.append(("a copy without a protein never has a slot", not bad, "%d copies" % len(bad)))
    bad = [c for c, r in C.items() if r["state"] == ASSIGNED and r["slot_n_copies_this_genome"] != 1]
    out.append(("an ASSIGNED copy is the only copy of its genome in its slot", not bad, "%d copies" % len(bad)))
    bad = [c for c, r in C.items() if r["state"] in (NOT_FOUND, NOT_TESTABLE) and r["slot_id"] != "none"]
    out.append(("NOT_FOUND / NOT_TESTABLE copies carry no slot", not bad, "%d copies" % len(bad)))
    bad = [c for c, r in C.items() if not r.get("reason")]
    out.append(("every copy has a state and a reason", not bad, "%d copies" % len(bad)))
    n = sum(len(v) for v in build.slots.values())
    m = sum(1 for r in C.values() if r["slot_id"] != "none")
    out.append(("slot members = copies that carry a slot id", n == m, "%d vs %d" % (n, m)))
    bad = [k for k, v in build.slots.items() if len({build.copies[c]["hog_focus"] for c in v}) != 1]
    out.append(("every slot lies inside one HOG at the focus node", not bad, "%d slots" % len(bad)))
    return out


# ---------------------------------------------------------------------------------------------------- loci
def _spearman(xs, ys):
    n = len(xs)
    if n < 3:
        return ""

    def rank(v):
        o = sorted(range(n), key=lambda i: v[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and v[o[j + 1]] == v[o[i]]:
                j += 1
            for t in range(i, j + 1):
                r[o[t]] = (i + j) / 2.0
            i = j + 1
        return r
    rx, ry = rank(xs), rank(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    sx = sum((a - mx) ** 2 for a in rx) ** 0.5
    sy = sum((b - my) ** 2 for b in ry) ** 0.5
    if not sx or not sy:
        return ""
    return sum((a - mx) * (b - my) for a, b in zip(rx, ry)) / (sx * sy)


def select_locus(build, locus, genome):
    C = build.copies
    out = []
    if locus.get("family_labels"):
        want = set(locus["family_labels"])
        for cid, r in C.items():
            cat = build.cat.get(cid)
            if r["genome"] == genome and cat and want & {x.strip() for x in cat["family_labels"].split(";")}:
                out.append(cid)
    for iv in locus.get("intervals", []):
        if iv["genome"] != genome:
            continue
        for cid, r in C.items():
            if r["genome"] == genome and r["contig"] == iv["contig"] and r["end"] > iv["start0"] and r["start0"] < iv["end"]:
                out.append(cid)
    return sorted(set(out), key=lambda c: (C[c]["contig"], C[c]["start0"]))


def locus_rows(build, loci):
    C = build.copies
    genomes = sorted(build.cfg["genomes"])
    for locus in loci:
        for g in genomes:
            ids = select_locus(build, locus, g)
            st = {s: 0 for s in STATES}
            reasons, bio, hogs, slots = {}, {}, set(), set()
            for cid in ids:
                r = C[cid]
                st[r["state"]] += 1
                key = r["state"] + ": " + r["reason"].split(";")[0].split("(")[0].strip()
                reasons[key] = reasons.get(key, 0) + 1
                bio[r["gene_biotype"]] = bio.get(r["gene_biotype"], 0) + 1
                hogs |= r["_hogs"]
                if r["slot_id"] != "none":
                    slots.add(build._slot_key(r, "ref"))
            one_each = 0
            partner_contigs, xs, ys = {}, [], []
            exp = [iv for iv in locus.get("expected_partner_intervals", []) if iv["from_genome"] == g]
            n_exp = 0
            for k in slots:
                occ = {}
                for m in build.slots[k]:
                    occ[C[m]["genome"]] = occ.get(C[m]["genome"], 0) + 1
                if all(occ.get(x) == 1 for x in genomes):
                    one_each += 1
                    me = [m for m in build.slots[k] if C[m]["genome"] == g][0]
                    for m in build.slots[k]:
                        if C[m]["genome"] != g:
                            partner_contigs[C[m]["contig"]] = partner_contigs.get(C[m]["contig"], 0) + 1
                            xs.append(C[me]["start0"]); ys.append(C[m]["start0"])
                            if any(C[m]["contig"] == e["contig"] and C[m]["end"] > e["start0"] and C[m]["start0"] < e["end"] for e in exp):
                                n_exp += 1
            sel = []
            if locus.get("family_labels"):
                sel.append("catalogue labels " + ", ".join(locus["family_labels"]))
            sel += ["%s:%d-%d" % (iv["contig"], iv["start0"], iv["end"]) for iv in locus.get("intervals", []) if iv["genome"] == g]
            rho = _spearman(xs, ys) if len(set(partner_contigs)) == 1 else ("" if not xs else "not computed: partners on %d contigs" % len(partner_contigs))
            no_slot = st[NOT_FOUND] + st[NOT_TESTABLE]
            yield dict(locus=locus["name"], selection="; ".join(sel) or "none for this genome", genome=g, n_copies=len(ids), n_ASSIGNED=st[ASSIGNED],
                       n_AMBIGUOUS=st[AMBIGUOUS], n_NOT_FOUND=st[NOT_FOUND], n_NOT_TESTABLE=st[NOT_TESTABLE],
                       share_without_slot=(no_slot / len(ids)) if ids else "", n_hogs_focus=len(hogs), n_slots=len(slots),
                       n_slots_one_copy_in_each_genome=one_each, biotypes="; ".join("%s %d" % kv for kv in sorted(bio.items())),
                       top_reasons=" | ".join("%s: %d" % kv for kv in sorted(reasons.items(), key=lambda kv: -kv[1])[:4]),
                       partner_contigs="; ".join("%s %d" % kv for kv in sorted(partner_contigs.items(), key=lambda kv: -kv[1])) or "none",
                       expected_partner_interval="; ".join("%s:%d-%d" % (e["contig"], e["start0"], e["end"]) for e in exp) or "none stated",
                       n_partners_in_expected_interval=n_exp if exp else "", order_spearman_rho=rho, note=locus.get("note", ""))


def locus_species_rows(build, loci):
    """per locus: copies of every species in the HOGs at the focus node that the locus copies belong to (HOG tables only)"""
    H, focus = build.hogs, build.focus
    for locus in loci:
        hogs = set()
        for g in build.cfg["genomes"]:
            for cid in select_locus(build, locus, g):
                hogs |= build.copies[cid]["_hogs"]
        tot = {}
        for h in hogs:
            for sp, n in H.species_counts(focus, h).items():
                tot[sp] = tot.get(sp, 0) + n
        for sp in sorted(build.tree.species[focus]):
            src, proj = build.sp_info.get(sp, ("", "not stated"))
            yield dict(locus=locus["name"], node=focus, n_hogs=len(hogs), species=sp, n_copies_in_these_hogs=tot.get(sp, 0),
                       annotation_is_projection=proj,
                       note=("copy number follows the source proteome of the projection: not assessable as a count" if proj == "yes" else "")
                       + ("" if tot.get(sp, 0) else " no copy found in these HOGs (not found; no statement on the genome)"))


def window_null(build, locus, genome, n=20, seed=20261208):
    """NEG- for an interval locus: windows of the same size at other places of the genome; share of one-to-one partners that fall in
    the expected partner interval. Sampling: unit = window; contig drawn in proportion to its last gene end, start uniform; seed fixed."""
    C = build.copies
    ivs = [iv for iv in locus.get("intervals", []) if iv["genome"] == genome]
    exp = [iv for iv in locus.get("expected_partner_intervals", []) if iv["from_genome"] == genome]
    if not ivs or not exp:
        return None
    size = ivs[0]["end"] - ivs[0]["start0"]
    ends = {}
    for r in C.values():
        if r["genome"] == genome:
            ends[r["contig"]] = max(ends.get(r["contig"], 0), r["end"])
    contigs = sorted(c for c, e in ends.items() if e > size)
    rnd = random.Random(seed)
    tot = hit = done = 0
    while done < n:
        c = rnd.choices(contigs, weights=[ends[x] for x in contigs])[0]
        s = rnd.randrange(0, ends[c] - size)
        if c == ivs[0]["contig"] and s < ivs[0]["end"] and s + size > ivs[0]["start0"]:
            continue
        done += 1
        fake = dict(name="null", intervals=[dict(genome=genome, contig=c, start0=s, end=s + size)], expected_partner_intervals=exp)
        for row in locus_rows(build, [fake]):
            if row["genome"] == genome:
                tot += row["n_slots_one_copy_in_each_genome"]; hit += row["n_partners_in_expected_interval"] or 0
    return dict(control="NEG-%s: %d windows of the locus size elsewhere in %s" % (locus["name"], n, genome), kind="NEG-", unit="one-to-one slot of a window",
                n_units=tot, n_same_slot=hit, share_same_slot=(hit / tot) if tot else "", expected="near 0", seed=seed,
                note="n_same_slot column = partners inside the expected partner interval of the locus")
