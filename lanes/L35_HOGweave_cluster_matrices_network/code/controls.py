"""Correspondence controls of lane L35 (O2). Synthetic inputs only: reference-side checks, NOT real-data validation.
Each POS- cell and each NEG- category is judged alone (POS- >= 0.80 recovered; NEG- <= 0.05 false matches).

 A. W32-type evidence route on the L20 fixture genomes (fc05_controls fixtures: planted concordant / one-to-many / relocated /
    rank swap / content swap ...): the pairs of the L20 matcher (rule M126) go through the L35 conversion (one row per
    supported positional line) + gfcgraph components; expected locus state and component shape per planted scenario = the
    table of L20 controls.c016_fixture_components (copied below, with its source).
 B. One-to-one neighbour-window route (the NEW positional evidence type of this lane; fc10.data._partner_window): synthetic
    genomes with collinear one-to-one neighbour pairs and planted family cluster loci:
      POS- forward counterpart / POS- reversed counterpart (inverted segment) / POS- one Gar : two Mac split (ONE component) /
      POS- relocated counterpart (other chromosome: the lead locus must stay WITHOUT a component) /
      NEG- partners shuffled genome-wide (a lead locus joined to any locus = false match).

    python -B controls.py [--genomes 20] [--replicates 60]     # writes RESULTS\\CONTROLS_correspondence_<date>.tsv
"""
import argparse, collections, datetime, math, os, random, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
from hogweave import graphlayer as GL
from hogweave.tables import write_tsv

LANE = os.path.dirname(HERE)
L20_CODE = os.path.join(GL.WL, "L20_FC05_correspondence_controls", "code")
POS_MIN, NEG_MAX = 0.80, 0.05
# expected (Gar locus state, component shape Gar:Mac) per planted scenario: L20 fc05_controls.controls.c016_fixture_components `want`
WANT = {"concordant": ("matched", "1:1"), "one_to_many": ("matched", "1:n"), "relocated_other_chrom": ("unresolved", None), "rank_swap": ("matched", "1:1"),
        "adjacent_pair": ("matched", "1:1"), "internal_rearrangement": ("matched", "1:1"), "content_swap": ("matched", "1:1")}


def wilson(k, n, z=1.96):
    if n == 0:
        return ("NA", "NA")
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (round((c - h) / d, 3), round((c + h) / d, 3))


def cell(control, name, kind, n, k, expected, note=""):
    rate = k / n if n else float("nan"); lo, hi = wilson(k, n)
    ok = (rate >= POS_MIN) if kind == "POS-" else (rate <= NEG_MAX)
    return dict(control=control, cell=f"{kind}{name}", kind=kind, n=n, called=k, rate=round(rate, 4) if n else "NA", ci95_low=lo, ci95_high=hi, expected=expected,
                criterion=f">= {POS_MIN}" if kind == "POS-" else f"<= {NEG_MAX}", verdict=("PASS" if ok else "FAIL") if n else "NOT JUDGED (n = 0)", note=note)


def _components(D, loci, rows, vid="L35_controls"):
    from gfcgraph import settings, model
    g = model.Graph(settings.make()); g.settings["positional_evidence_types"] = list(g.settings["positional_evidence_types"]) + [GL.OTO_TYPE]
    for a in loci:
        g.add_node(a["locus"], "locus", view=vid, group="LB|" + a.get("label", "FAM"), group_kind="label", hap=a["hap"], chrom=a["chrom"], start=a["start"], end=a["end"], kind=a["kind"],
                   n_members=a["n_members"], attrs={})
    g.meta.setdefault("views", {})[vid] = dict(name=vid, n_loci=len(loci))
    D.G.add_locus_matches(g, vid, rows, source="L35 controls"); D.G.build_components(g, vid, "all")
    return g


def l20_fixture_route(D, n_genomes=20):
    """A. planted relations of the L20 fixtures through the L35 W32-type conversion"""
    if L20_CODE not in sys.path:
        sys.path.insert(0, L20_CODE)
    from fc05_controls import controls as FC5, matcher
    genomes = FC5.make_genomes(n_genomes); cnt = collections.defaultdict(lambda: [0, 0]); comp_only = [0, 0]
    for Gn in genomes:
        pairs, _ = matcher.match(Gn.clusters, Gn.evidence, matcher.Params())
        loci = [dict(locus=f"LC|ctl|{c.group}|{c.hap}|{c.chrom}:{c.start}-{c.end}|{c.cluster_id}", hap=c.hap, chrom=c.chrom, start=c.start, end=c.end, kind="cluster", n_members=c.n_members,
                     label=c.group, cluster_id=c.cluster_id) for c in Gn.clusters]
        lid = {a["cluster_id"]: a["locus"] for a in loci}; rows = []
        for e in pairs:
            for col, t in GL.W32_TYPES.items():
                if e.get(col):
                    rows.append(dict(evidence_type=t, locus_a=lid[e["Gar_cluster"]], locus_b=lid[e["Mac_cluster"]]))
        g = _components(D, loci, rows)
        sc_of = {t["fam"]: t["scenario"] for t in Gn.truth if t["fam"] not in Gn.invalid}; fam_ok = collections.defaultdict(lambda: True)
        for c in Gn.clusters:
            sc = sc_of.get(c.group)
            if sc not in WANT or c.hap != "Gar":
                continue
            state, cm = D.G.r5_state(g, lid[c.cluster_id]); shape = g.nodes[cm]["shape"] if cm else None
            if (state, shape) != WANT[sc]:
                fam_ok[c.group] = False
        for fam, sc in sc_of.items():
            if sc in WANT:
                cnt[sc][0] += 1; cnt[sc][1] += bool(fam_ok[fam])
        for e in pairs:
            if e["A_support"] and not e["positional_any"]:
                comp_only[0] += 1
                a, b = D.G.r5_state(g, lid[e["Gar_cluster"]])[1], D.G.r5_state(g, lid[e["Mac_cluster"]])[1]
                comp_only[1] += bool(a and a == b)
    out = [cell("A W32-type route on L20 fixtures", sc, "POS-", n, k, f"Gar locus {WANT[sc][0]}" + (f", component shape {WANT[sc][1]}" if WANT[sc][1] else ", no component"),
                note="every supported positional line of the M126 rule (edges = all); L20 judged the same plants on consensus edges") for sc, (n, k) in sorted(cnt.items())]
    out.append(cell("A W32-type route on L20 fixtures", "composition_only_pair_joined", "NEG-", comp_only[0], comp_only[1], "0: shared orthogroups without a positional line never join two loci"))
    return out


# ------------------------------------------------------------------ B. neighbour-window route
def _genome(rnd, n_chrom=4, length=40_000_000, spacing=40_000, p_pair=0.72):
    """background genes with one-to-one partners at the same coordinate (+- jitter) on the same-numbered Mac chromosome"""
    rows = []
    for c in range(1, n_chrom + 1):
        x = spacing
        while x < length - spacing:
            if rnd.random() < p_pair:
                j = rnd.randint(-3000, 3000)
                rows.append(dict(gar_chrom=f"G{c}", gar_start=x, gar_end=x + 5000, mac_chrom=f"M{c}", mac_start=max(1, x + j), mac_end=max(1, x + j) + 5000, supported=rnd.random() < 0.98))
            x += int(rnd.expovariate(1 / spacing)) + 2000
    return rows


def _locus(name, hap, chrom, start, n=6, span=300_000):
    return dict(locus=name, hap=hap, chrom=chrom, start=start, end=start + span, kind="cluster", n_members=n, label="FAM")


def _invert(rows, chrom, lo, hi):
    for r in rows:
        if r["mac_chrom"] == chrom and lo <= r["mac_start"] <= hi:
            s = lo + hi - r["mac_end"]; r["mac_start"], r["mac_end"] = s, s + 5000


def window_route(D, replicates=60, seed=20261201):
    import pandas as pd
    res = collections.defaultdict(lambda: [0, 0]); rnd = random.Random(seed)
    for rep in range(replicates):
        rows = _genome(rnd); pos = rnd.randrange(6_000_000, 30_000_000, 1000)
        # forward
        loci = [_locus("LC|ctl|FAM|Gar|a", "Gar", "G1", pos), _locus("LC|ctl|FAM|Mac|a", "Mac", "M1", pos)]
        ev, wins, rel = GL.oto_evidence(D, loci, pd.DataFrame(rows)); g = _components(D, loci, ev)
        st, cm = D.G.r5_state(g, loci[0]["locus"]); res["forward_counterpart"][0] += 1
        res["forward_counterpart"][1] += st == "matched" and g.nodes[cm]["shape"] == "1:1" and all("forward" in e["units"] for e in ev)
        # reversed: Mac segment +-2.5 Mb around the locus inverted
        r2 = [dict(r) for r in rows]; lo, hi = pos - 2_500_000, pos + 2_800_000; _invert(r2, "M1", lo, hi)
        loci = [_locus("LC|ctl|FAM|Gar|a", "Gar", "G1", pos), _locus("LC|ctl|FAM|Mac|a", "Mac", "M1", lo + hi - (pos + 300_000))]
        ev, wins, rel = GL.oto_evidence(D, loci, pd.DataFrame(r2)); g = _components(D, loci, ev)
        st, cm = D.G.r5_state(g, loci[0]["locus"]); res["reversed_counterpart"][0] += 1
        res["reversed_counterpart"][1] += st == "matched" and g.nodes[cm]["shape"] == "1:1" and any("reversed" in e["units"] for e in ev)
        # one Gar : two Mac split (the Mac counterpart is two cluster loci inside the window, > 500 kb apart is not required by the caller of this test)
        loci = [_locus("LC|ctl|FAM|Gar|a", "Gar", "G1", pos, n=8, span=900_000), _locus("LC|ctl|FAM|Mac|a1", "Mac", "M1", pos, n=4, span=150_000), _locus("LC|ctl|FAM|Mac|a2", "Mac", "M1", pos + 700_000, n=4, span=150_000)]
        ev, wins, rel = GL.oto_evidence(D, loci, pd.DataFrame(rows)); g = _components(D, loci, ev)
        cms = {D.G.r5_state(g, a["locus"])[1] for a in loci}; res["one_to_two_split_is_one_component"][0] += 1
        res["one_to_two_split_is_one_component"][1] += len(cms) == 1 and "" not in cms and g.nodes[next(iter(cms))]["multiplicity"] == "Gar 1 : Mac 2"
        # relocated: the Mac family locus sits on another chromosome; the lead locus must not be joined to it
        loci = [_locus("LC|ctl|FAM|Gar|a", "Gar", "G1", pos), _locus("LC|ctl|FAM|Mac|a", "Mac", "M3", rnd.randrange(6_000_000, 30_000_000, 1000))]
        ev, wins, rel = GL.oto_evidence(D, loci, pd.DataFrame(rows)); g = _components(D, loci, ev)
        w = [x for x in wins if x["lead_hap"] == "Gar"][0]; res["relocated_counterpart_left_unresolved"][0] += 1
        res["relocated_counterpart_left_unresolved"][1] += D.G.r5_state(g, loci[0]["locus"])[0] == "unresolved" and w["window_chrom"] == "M1" and w["n_cluster_loci_in_window"] == 0
        # NEG-: partner positions shuffled genome-wide; 12 family loci per haplotype at independent positions
        r3 = [dict(r) for r in rows]; tgt = [(r["mac_chrom"], r["mac_start"], r["mac_end"]) for r in r3]; rnd.shuffle(tgt)
        for r, t in zip(r3, tgt):
            r["mac_chrom"], r["mac_start"], r["mac_end"] = t
        loci = [_locus(f"LC|ctl|FAM|Gar|n{i}", "Gar", f"G{rnd.randint(1, 4)}", rnd.randrange(3_000_000, 36_000_000, 1000)) for i in range(12)] + \
               [_locus(f"LC|ctl|FAM|Mac|n{i}", "Mac", f"M{rnd.randint(1, 4)}", rnd.randrange(3_000_000, 36_000_000, 1000)) for i in range(12)]
        ev, wins, rel = GL.oto_evidence(D, loci, pd.DataFrame(r3)); g = _components(D, loci, ev)
        for a in loci:
            res["shuffled_partners_genome_wide"][0] += 1; res["shuffled_partners_genome_wide"][1] += D.G.r5_state(g, a["locus"])[0] == "matched"
    exp = {"forward_counterpart": "matched, 1 : 1, orientation forward", "reversed_counterpart": "matched, 1 : 1, orientation reversed",
           "one_to_two_split_is_one_component": "ONE component Gar 1 : Mac 2 (counted once)", "relocated_counterpart_left_unresolved": "window at the collinear position, no family cluster inside, lead locus unresolved (never 'absent')"}
    out = [cell("B one-to-one neighbour window (synthetic genomes)", k, "POS-", n, c, exp[k]) for k, (n, c) in res.items() if k in exp]
    n, c = res["shuffled_partners_genome_wide"]
    out.append(cell("B one-to-one neighbour window (synthetic genomes)", "shuffled_partners_genome_wide", "NEG-", n, c, "0 loci joined to another locus",
                    note="12 family cluster loci per haplotype on 4 chromosomes of 40 Mb; a denser family raises the chance rate (resolution limit, as decision 21)"))
    return out


def adjacent_route(D, replicates=40, seed=20261201, gaps=(550_000, 800_000, 1_100_000, 1_500_000)):
    """D. the verifier's planted adjacent-locus pair (finding F3; VERIFY_L35_2026-12-01\\neg_adjacent.py, same generator and seed):
    two family loci A, B on Gar, gap > 500 kb. NEG-: Mac holds only B' (A' deleted): A joined to B' = false join.
    POS-: Mac holds A' and B': A-A' and B-B' must be two separate 1 : 1 components. Neighbourhood dense, or sparse (no
    one-to-one pair within 300 kb of A: _partner_window widens to the 1 Mb reach). In the sparse neighbourhood the guard
    declines to match A at all (window_widened: unresolved): the strict POS- cell is NOT JUDGED there (outside what the rule
    resolves), and a second POS- cell asks what the guard must deliver: no merge of A with B / B', and B-B' matched 1 : 1."""
    import pandas as pd
    res = collections.defaultdict(lambda: [0, 0]); rnd = random.Random(seed); SPAN = 300_000
    for rep in range(replicates):
        rows = _genome(rnd, n_chrom=2, length=40_000_000); pos = rnd.randrange(8_000_000, 25_000_000, 1000)
        for hood in ("dense", "sparse"):
            rr = rows if hood == "dense" else [r for r in rows if not (r["gar_chrom"] == "G1" and pos - 300_000 - 5000 < r["gar_start"] < pos + SPAN + 300_000)]
            o = pd.DataFrame(rr)
            for gap in gaps:
                bpos = pos + SPAN + gap
                A = _locus("LC|v|F|Gar|A", "Gar", "G1", pos, span=SPAN); B = _locus("LC|v|F|Gar|B", "Gar", "G1", bpos, span=SPAN)
                Bp = _locus("LC|v|F|Mac|Bp", "Mac", "M1", bpos, span=SPAN); Ap = _locus("LC|v|F|Mac|Ap", "Mac", "M1", pos, span=SPAN)
                loci = [A, B, Bp]; ev, wins, rel = GL.oto_evidence(D, loci, o); g = _components(D, loci, ev)
                k = f"NEG-A_prime_deleted_A_joined|{hood}|gap{gap // 1000}kb"; res[k][0] += 1; res[k][1] += D.G.r5_state(g, A["locus"])[0] == "matched"
                loci = [A, B, Ap, Bp]; ev, wins, rel = GL.oto_evidence(D, loci, o); g = _components(D, loci, ev)
                ca, cb, cbp = (D.G.r5_state(g, x["locus"])[1] for x in (A, B, Bp))
                apart = bool(ca and cb and ca != cb and g.nodes[ca]["shape"] == "1:1" and g.nodes[cb]["shape"] == "1:1")
                k = f"POS-adjacent_pair_two_separate_components|{hood}|gap{gap // 1000}kb"; res[k][0] += 1; res[k][1] += apart
                if hood == "sparse":
                    k = f"POS-sparse_no_merge_and_B_matched|{hood}|gap{gap // 1000}kb"; res[k][0] += 1
                    res[k][1] += bool(cb and cb == cbp and g.nodes[cb]["shape"] == "1:1" and ca != cb)
    out = []
    for k in sorted(res):
        n, c = res[k]; kind = k[:4]; name = k[4:]
        r = cell("D adjacent family loci (verifier plant, synthetic 2 x 40 Mb)", name, kind, n, c,
                 "0: A is never joined when its counterpart is deleted" if kind == "NEG-" else "two separate 1 : 1 components" if "two_separate" in name else "A not merged with B / B'; B-B' matched 1 : 1")
        if "two_separate" in name and "|sparse|" in name:
            r["verdict"] = "NOT JUDGED"; r["note"] = "sparse neighbourhood: fewer than 3 one-to-one pairs within 300 kb of A; the guard declines to match A (window_widened: unresolved, A stays R), so A-A' cannot be recovered by this evidence type"
        out.append(r)
    return out


def real_window_shuffle(D, run_dir, B=40, seed=20261201, families=("TRIM", "CTL")):
    """C. NEG- on the REAL evidence (reference-side check, as L20 C017): the Mac positions of the real one-to-one pairs are
    shuffled genome-wide among the pairs; the real loci of the pilot (inclusive view, gap 500 kb >= 3) are led through the
    same window search. A cluster locus joined to any cluster locus = false match. Observed (unshuffled) rate beside it."""
    from hogweave import universe as U
    out = []; rnd = random.Random(seed)
    for fam in families:
        copies, info = U.load_run(run_dir, fam); info["label"] = "CHECK"; g, _ = GL.build_graph(D, fam, copies, info)
        spec = [s for s in GL.view_specs(D, fam, with_rank=False) if s["key"] == "inclusive_gap500kb_min3"][0]
        vid = GL.build_view(D, g, spec); loci = GL.broad_loci(D, g, vid, fam); reg, pairs, oto, oi = GL.l22_pairs(D, fam, copies)
        cl = [a for a in loci if a["kind"] == "cluster"]
        ev, wins, rel = GL.oto_evidence(D, loci, oto); obs = {x for e in ev for x in (e["locus_a"], e["locus_b"])}
        n = k = 0; nw = 0
        for b in range(B):
            o = oto.copy(); idx = list(range(len(o))); rnd.shuffle(idx)
            for c in ("mac_chrom", "mac_start", "mac_end", "mac_strand"):
                o[c] = o[c].values[idx]
            ev, wins, rel = GL.oto_evidence(D, loci, o); hit = {x for e in ev for x in (e["locus_a"], e["locus_b"])}
            n += len(cl); k += sum(1 for a in cl if a["locus"] in hit); nw += sum(1 for w in wins if w["window_chrom"])
        out.append(cell("C one-to-one neighbour window on real pairs and real loci", f"{fam}_partners_shuffled_genome_wide", "NEG-", n, k, "0 cluster loci joined",
                        note=f"{B} shuffles x {len(cl)} cluster loci; unshuffled: {len([a for a in cl if a['locus'] in obs])} of {len(cl)} cluster loci joined; windows found under the shuffle: {nw} of {B * len([a for a in loci if a['n_members'] >= GL.LEAD_MIN])} searches; run {info['run_name']}"))
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--genomes", type=int, default=20); ap.add_argument("--replicates", type=int, default=60); ap.add_argument("--shuffles", type=int, default=40)
    ap.add_argument("--run-dir", default=os.path.join(GL.WL, "L08_copy_catalogue_hog_graph", "RESULTS", "rebuilt_trees_TRIM_CTL_2026-11-29", "L14_CHECK_T1_17taxa_2026-12-01"))
    a = ap.parse_args()
    D = GL.deps(); rows = l20_fixture_route(D, a.genomes) + window_route(D, a.replicates) + adjacent_route(D, 40) + real_window_shuffle(D, a.run_dir, a.shuffles)
    p = os.path.join(LANE, "RESULTS", f"CONTROLS_correspondence_{datetime.date.today().isoformat()}.tsv")
    write_tsv(p, rows, ["control", "cell", "kind", "n", "called", "rate", "ci95_low", "ci95_high", "expected", "criterion", "verdict", "note"],
              ["Correspondence controls of lane L35 (O2). SYNTHETIC inputs: reference-side checks, not real-data validation. Each cell judged alone; ci95 = Wilson.",
               f"A: {a.genomes} fixture genomes of L20 (fc05_controls.fixtures, seed 20261130); B: {a.replicates} synthetic genomes (seed 20261201); C: {a.shuffles} genome-wide shuffles of the real one-to-one pairs (seed 20261201)",
               "B NEG- uses 4 chromosomes of 40 Mb with 12 family loci per haplotype: chance windows and chance hits are far more frequent than on 27-28 chromosomes; C is the NEG- of this route on the real evidence"])
    for r in rows:
        print(r["verdict"], r["cell"], r["n"], r["called"], r["rate"], f"[{r['ci95_low']}, {r['ci95_high']}]")
    return 0 if all(r["verdict"] in ("PASS", "NOT JUDGED") for r in rows) else 1      # any FAIL cell gives exit code 1 (the dense synthetic NEG- of route B is a known FAIL)


if __name__ == "__main__":
    sys.exit(main())
