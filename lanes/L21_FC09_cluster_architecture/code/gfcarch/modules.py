"""L2: recurring patterns, modules and periodicity of one signed class path.

Approach taken from the ordered-token engine of SatChain (`F:\\data\\SatChain\\code\\module_order.py`, read 2026-11-30; the
algorithm is REIMPLEMENTED here, nothing is imported across repositories): the token string is aligned to itself off the main
diagonal (Smith-Waterman, gaps allowed), so a block repeated in the same relative order is found even when a later copy lost
a member; the score is compared with ORDER nulls that keep the composition. Differences for gene paths, each stated:
  * the null permutes the UNCOLLAPSED signed tokens and collapses afterwards (module_order permutes collapsed tokens, which
    makes a two-class alternation A B A B untestable; for genes that alternation is a pattern to recover);
  * the string is also aligned to its own reverse complement (order reversed, signs inverted) to find inverted blocks;
  * a called block needs >= 2 different labels (module_order: 3), because a two-gene unit is a legitimate module.

FOUR SEPARATE statements per path, never merged (spec 11, L2: a periodic module is never called from equal spacing alone):
  run      single-gene repetition: adjacent copies of one signed class more often than the order null gives
  module   recurring ordered block of >= 2 labels (tandem unit, dispersed repeat, inverted block): self-alignment vs order null
  lag      lagged similarity of the class path (W37 `period_profile`) vs order null
  spacing  physical regularity of start-to-start distances vs a SPATIAL null (random positions between the two end copies)
  (+ orientation: co-oriented neighbours vs a null that permutes strands, conditional on the orientation counts)
"""
import math
from collections import Counter

import numpy as np

from . import w37_lib as W
from .paths import flip, members, revcomp

KINDS = {"run": "single_gene_run", "alt": "alternating_two_tokens", "unit": "multigene_unit_tandem",
         "disp": "repeated_block_dispersed", "inv": "inverted_repeat_block"}


# ------------------------------------------------------------------------------------------------ token helpers
def collapse(tokens):
    """consecutive equal tokens -> [(token, first index, n)]"""
    out = []
    for i, t in enumerate(tokens):
        if out and out[-1][0] == t:
            out[-1] = (t, out[-1][1], out[-1][2] + 1)
        else:
            out.append((t, i, 1))
    return out


def _codes(*lists):
    code = {}
    return [[code.setdefault(v, len(code)) for v in x] for x in lists]


def _sw_score(x, y, mode, MA, MI, GP):
    """best local alignment score of x (rows) against y (columns) inside the allowed region.
    mode 'self': y = x, cells j > i (copy 1 before copy 2). mode 'inv': y = reverse complement of x, cells i + j <= n
    (a token is never paired with itself and each arm pair is seen once). Plain Python lists: paths are short."""
    n = len(x)
    if n < 2:
        return 0
    prev = [0] * (n + 1)
    best = 0
    for i in range(1, n + 1):
        if mode == "self":
            lo, hi = i + 1, n
        else:
            lo, hi = 1, n - i
        if lo > hi:
            break
        cur = [0] * (n + 1)
        xi = x[i - 1]
        left = 0
        for j in range(lo, hi + 1):
            v = prev[j - 1] + (MA if y[j - 1] == xi else MI)
            u = prev[j] + GP
            if u > v:
                v = u
            u = left + GP
            if u > v:
                v = u
            if v < 0:
                v = 0
            cur[j] = v
            left = v
            if v > best:
                best = v
        prev = cur
    return best


def _sw_trace(x, y, mode, MA, MI, GP):
    """as _sw_score with the traceback: (score, [(i, j)] 0-based index pairs in x and y)"""
    n = len(x)
    H = [[0] * (n + 1) for _ in range(n + 1)]
    Pt = [[0] * (n + 1) for _ in range(n + 1)]
    best, bi, bj = 0, 0, 0
    for i in range(1, n + 1):
        lo, hi = (i + 1, n) if mode == "self" else (1, n - i)
        Hi, Hp, Pi = H[i], H[i - 1], Pt[i]
        xi = x[i - 1]
        for j in range(lo, hi + 1):
            dg = Hp[j - 1] + (MA if xi == y[j - 1] else MI)
            up = Hp[j] + GP
            lf = Hi[j - 1] + GP
            m = max(0, dg, up, lf)
            Hi[j] = m
            Pi[j] = 0 if m == 0 else 1 if m == dg else 2 if m == up else 3
            if m > best:
                best, bi, bj = m, i, j
    i, j = bi, bj
    pairs = []
    while i > 0 and j > 0 and Pt[i][j]:
        if Pt[i][j] == 1:
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif Pt[i][j] == 2:
            i -= 1
        else:
            j -= 1
    return float(best), pairs[::-1]


def order_stats(tokens, mc):
    """statistics of the module statement: best self-alignment score of the run-collapsed path, (forward, inverted)"""
    ct = [t for t, _, _ in collapse(tokens)]
    if len(ct) < 2:
        return 0.0, 0.0
    c, r = _codes(ct, revcomp(ct))
    return float(_sw_score(c, c, "self", mc["MA"], mc["MI"], mc["GP"])), float(_sw_score(c, r, "inv", mc["MA"], mc["MI"], mc["GP"]))


def order_stat(tokens, mc):
    return max(order_stats(tokens, mc))


def trim_block(pairs, same):
    """cut an aligned block at every run of >= 2 consecutive mismatched pairs (a block must not bridge a stretch that does
    not match); keep the piece with most same-label pairs. same(i, k) -> bool"""
    segs, cur, bad = [], [], 0
    for p in pairs:
        if same(*p):
            if bad >= 2 and cur:
                while cur and not same(*cur[-1]):
                    cur.pop()
                segs.append(cur)
                cur = []
            bad = 0
            cur.append(p)
        else:
            bad += 1
            if cur:
                cur.append(p)
    while cur and not same(*cur[-1]):
        cur.pop()
    if cur:
        segs.append(cur)
    segs = [s for s in segs if s]
    return max(segs, key=lambda s: sum(1 for p in s if same(*p))) if segs else []


def perm_p(obs, draw, n, h_stop=None, tail="upper"):
    """Monte-Carlo P with the +1 rule; stops early after h_stop draws at least as extreme (P is then >= h_stop / n region)."""
    h = 0
    k = 0
    vals = []
    for k in range(1, n + 1):
        v = draw()
        vals.append(v)
        if (v >= obs - 1e-12) if tail == "upper" else (v <= obs + 1e-12):
            h += 1
            if h_stop and h >= h_stop:
                break
    return (1 + h) / (1 + k), k, vals


# ------------------------------------------------------------------------------------------------ descriptors
def exact_units(tokens, max_lag=20):
    """exact tandem repeats of the UNCOLLAPSED signed path, by lag. -> (best single-gene run, best multi-token unit or None)
    multi-token unit: period p >= 2, >= 2 different tokens, primitive, >= 2 full copies; ranked by members explained."""
    n = len(tokens)
    rl = W.run_length(tokens)
    run = max(rl, key=lambda r: r[1]) if rl else ("", 0)
    best = None
    for p in range(2, min(max_lag, n // 2) + 1):
        i = 0
        while i < n - p:
            if tokens[i] != tokens[i + p]:
                i += 1
                continue
            s = i
            while i < n - p and tokens[i] == tokens[i + p]:
                i += 1
            L = i - s
            if L >= p:
                unit = tokens[s:s + p]
                prim = not any(p % q == 0 and unit == unit[:q] * (p // q) for q in range(1, p))
                if prim and len(set(unit)) >= 2:
                    region = L + p
                    cand = dict(start=s, period=p, region=region, copies=region // p, partial=region % p, unit=unit)
                    if best is None or (cand["region"], -cand["period"]) > (best["region"], -best["period"]):
                        best = cand
    return dict(token=run[0], length=run[1]), best


def _qcd(v):
    v = [x for x in v if x is not None and not (isinstance(x, float) and math.isnan(x))]
    if len(v) < 2:
        return float("nan")
    q1, q3 = W.quantile(v, 0.25), W.quantile(v, 0.75)
    return (q3 - q1) / (q3 + q1) if (q3 + q1) > 0 else float("nan")


def _unit_string(ctoks):
    return " ".join(f"{t}x{n}" if n > 1 else t for t, _, n in ctoks)


def _block_record(kind_key, ct, pairs_c, mem, sim, others_between, gap_between, extra):
    """ct: collapsed tokens [(tok, first member index, n)]; pairs_c: aligned (i, k) collapsed indices, i < k"""
    same = [(i, k) for i, k in pairs_c if (ct[i][0] == ct[k][0]) or (kind_key == "inv" and ct[i][0] == flip(ct[k][0]))]
    i0, i1 = pairs_c[0][0], pairs_c[-1][0]
    ks = [k for _, k in pairs_c]
    k0, k1 = min(ks), max(ks)
    first = lambda c: ct[c][1]
    last = lambda c: ct[c][1] + ct[c][2] - 1
    m_lo, m_hi = first(min(i0, k0)), last(max(i1, k1))
    rec = dict(kind=KINDS.get(kind_key, ""), period_tokens="", n_repeats=2, repeats_partial_tokens=0, unit_classes="")
    if kind_key == "inv":
        unit = ct[i0:i1 + 1]
        covered = set(range(first(i0), last(i1) + 1)) | set(range(first(k0), last(k1) + 1))
        rec["boundary_uncertainty"] = "arms end at a mismatch or at the path end" + ("; arm at the path end" if i0 == 0 or k1 == len(ct) - 1 else "")
    else:
        off = int(np.median([k - i for i, k in pairs_c]))
        tandem = k0 <= i1 + 1
        if tandem:
            total = k1 - i0 + 1
            unit = ct[i0:i0 + off]
            rec.update(period_tokens=off, n_repeats=total // off, repeats_partial_tokens=total % off)
            covered = set(range(first(i0), last(k1) + 1))
            rec["boundary_uncertainty"] = (f"unit phase not determined ({off} equivalent rotations of the unit)"
                                           + (f"; {total % off} extra token(s) = partial copy at one end" if total % off else "")
                                           + ("; block reaches the path end" if i0 == 0 or k1 == len(ct) - 1 else ""))
            ul = len({t[:-1] for t, _, _ in unit})
            rec["kind"] = KINDS["alt"] if off == 2 else KINDS["unit"] if off >= 3 else KINDS["run"]
            rec["unit_classes"] = ul
        else:
            unit = ct[i0:i1 + 1]
            rec["period_tokens"] = off
            covered = set(range(first(i0), last(i1) + 1)) | set(range(first(k0), last(k1) + 1))
            rec["kind"] = KINDS["disp"]
            rec["boundary_uncertainty"] = "two copies; each ends at a mismatch or at the path end" + ("; copy at the path end" if i0 == 0 or k1 == len(ct) - 1 else "")
    span_tok1 = i1 - i0 + 1
    span_tok2 = k1 - k0 + 1
    starts = [(mem[first(i)]["start0"], mem[first(k)]["start0"]) for i, k in same]
    d_bp = [abs(b - a) for a, b in starts]
    sims = [sim(mem[first(i)]["gene_id"], mem[first(k)]["gene_id"]) for i, k in same] if sim else []
    sims = [s for s in sims if not (isinstance(s, float) and math.isnan(s))]
    rec.update(unit=_unit_string(unit), unit_tokens=len(unit), unit_genes=sum(n for _, _, n in unit),
               members_in_module=len(covered), first_member_order=m_lo, last_member_order=m_hi,
               span_start0=mem[m_lo]["start0"], span_end=mem[m_hi]["end"], span_bp=mem[m_hi]["end"] - mem[m_lo]["start0"],
               aligned_pairs=len(pairs_c), same_label_pairs=len(same), mismatches=len(pairs_c) - len(same),
               lost_members=(span_tok1 - len(pairs_c)) + (span_tok2 - len(pairs_c)),
               intervening_other_genes=sum(others_between[m_lo:m_hi]), assembly_gaps_in_span=sum(gap_between[m_lo:m_hi]),
               period_bp_median=float(np.median(d_bp)) if d_bp else float("nan"), period_bp_qcd=_qcd(d_bp),
               sequence_support_partner_sim_median=float(np.median(sims)) if sims else float("nan"),
               sequence_support_n_pairs=len(sims), n_pair_labels=len({ct[i][0] for i, _ in same}))
    rec.update(extra)
    return rec, covered


def between_counts(units):
    """per member step (member k -> k+1): number of other protein-coding genes, pseudogene records, assembly gaps between them"""
    idx = [i for i, u in enumerate(units) if u["is_core"]]
    oth, pse, gap = [], [], []
    for a, b in zip(idx, idx[1:]):
        seg = units[a + 1:b]
        oth.append(sum(u["unit_kind"] == "other_gene" for u in seg))
        pse.append(sum(u["unit_kind"] == "pseudogene_record" for u in seg))
        gap.append(sum(u["unit_kind"] == "assembly_gap" for u in seg))
    return oth, pse, gap


# ------------------------------------------------------------------------------------------------ the four statements
def analyse(units, labels, rng, cfg, sim=None, nulls=True):
    """units: one path (members carry gene_id). labels: {gene_id: class}. -> dict(statements=..., modules=[...])
    nulls=False skips every permutation (descriptors only; used inside feature sweeps)."""
    mc = cfg["module"]
    mem = members(units)
    n = len(mem)
    toks = [f'{labels.get(u["gene_id"], "?")}{u["strand_chrom"] if u["strand_chrom"] in ("+", "-") else "."}' for u in mem]
    oth, pse, gap = between_counts(units)
    st = dict(n_members=n, n_signed_labels=len(set(toks)))
    mods = []

    # ---- descriptors (always)
    run, eu = exact_units(toks, mc["max_lag"])
    st["longest_run"] = run["length"]
    st["longest_run_token"] = run["token"]
    st["self_transition_fraction"] = (sum(a == b for a, b in zip(toks, toks[1:])) / (n - 1)) if n >= 2 else float("nan")
    st["exact_unit"] = " ".join(eu["unit"]) if eu else ""
    st["exact_unit_period"] = eu["period"] if eu else 0
    st["exact_unit_copies"] = eu["copies"] if eu else 0
    st["exact_repeat_coverage"] = (eu["region"] / n if eu else 0.0) if n >= 4 else float("nan")
    lab_u = [t[:-1] for t in toks]
    lag, share, expd = W.period_profile(lab_u, mc["max_lag"])
    st["best_lag"] = lag
    st["lag_match_share"] = share
    st["lag_match_excess"] = share - expd if not (isinstance(share, float) and math.isnan(share)) else float("nan")
    strands = [t[-1] for t in toks if t[-1] in "+-"]
    st["cooriented_fraction"] = (sum(a == b for a, b in zip(strands, strands[1:])) / (len(strands) - 1)) if len(strands) >= 2 else float("nan")
    s2s = [b["start0"] - a["start0"] for a, b in zip(mem, mem[1:])]
    st["start_step_qcd"] = _qcd(s2s) if len(s2s) >= 3 else float("nan")

    # ---- run statement
    rt = cfg["run_test"]
    st.update(run_tested=False, run_p=float("nan"), run_supported=False, run_reason="")
    if n < rt["min_members"]:
        st["run_reason"] = f"{n} members < {rt['min_members']}: not tested"
    elif len(set(toks)) < 2:
        st["run_reason"] = "one signed class: every order gives the same path (order null not applicable); repetition follows from composition"
    elif nulls:
        obs = st["self_transition_fraction"]

        def d_run():
            y = list(toks)
            rng.shuffle(y)
            return sum(a == b for a, b in zip(y, y[1:])) / (n - 1)
        p, k, _ = perm_p(obs, d_run, rt["n_shuffle"], mc["h_stop"])
        st.update(run_tested=True, run_p=p, run_supported=bool(p <= rt["alpha"] and run["length"] >= 2), run_draws=k)

    # ---- module statement (self-alignment of the collapsed path; forward and inverted blocks are two tests per search round)
    st.update(module_tested=False, module_p=float("nan"), module_called=False, module_reason="", module_coverage=float("nan"),
              n_modules=0, module_null="")
    if n < mc["min_tokens"]:
        st["module_reason"] = f"{n} members < {mc['min_tokens']}: not tested"
    elif len(set(toks)) < 2:
        st["module_reason"] = "one signed class: no order to test"
    elif nulls:
        work = list(toks)
        covered_all = set()
        for rnd in range(mc["max_modules"]):
            ct = collapse(work)
            cs = [t for t, _, _ in ct]
            sf, pf = _sw_trace(cs, cs, "self", mc["MA"], mc["MI"], mc["GP"])
            rc = revcomp(cs)
            si, pi_ = _sw_trace(cs, rc, "inv", mc["MA"], mc["MI"], mc["GP"])
            if max(sf, si) <= 0:
                if rnd == 0:
                    st["module_tested"] = True
                    st["module_reason"] = "no repeated block in the path (self-alignment score 0)"
                    st["module_coverage"] = 0.0
                break
            hf = hi_ = k = 0
            nf, ni = [], []
            for k in range(1, mc["n_shuffle"] + 1):
                y = list(work)
                rng.shuffle(y)
                a, b = order_stats(y, mc)
                nf.append(a)
                ni.append(b)
                hf += a >= sf - 1e-12
                hi_ += b >= si - 1e-12
                if hf >= mc["h_stop"] and hi_ >= mc["h_stop"]:
                    break
            p_f, p_i = (1 + hf) / (1 + k), (1 + hi_) / (1 + k)
            deg = all(abs(v - sf) < 1e-12 for v in nf) and all(abs(v - si) < 1e-12 for v in ni)
            if rnd == 0:
                st.update(module_tested=not deg, module_p=min(p_f, p_i), module_p_forward=p_f, module_p_inverted=p_i, module_draws=k,
                          module_score_forward=sf, module_score_inverted=si, module_null_median_forward=float(np.median(nf)),
                          module_null_median_inverted=float(np.median(ni)),
                          module_null="free permutation of the signed member tokens, then run-collapse; forward and inverted blocks tested separately")
            if deg:
                if rnd == 0:
                    st["module_reason"] = "degenerate order null: every order gives the same score"
                break
            new_cov = set()
            reasons = []
            for kind_key, score, p, pairs, null in (("fwd", sf, p_f, pf, nf), ("inv", si, p_i, [(i, len(cs) - 1 - j) for i, j in pi_], ni)):
                if score <= 0:
                    continue
                same = (lambda i, k2: cs[i] == cs[k2]) if kind_key == "fwd" else (lambda i, k2: cs[i] == flip(cs[k2]))
                pairs = trim_block([(i, k2) for i, k2 in pairs if i != k2], same)
                if not pairs:
                    continue
                rec, covered = _block_record(kind_key, ct, pairs, mem, sim, oth, gap,
                                             dict(order_p=p, order_draws=k, order_score=score, order_null_median=float(np.median(null)), search_round=rnd + 1))
                ok = bool(p <= mc["alpha"] and rec["same_label_pairs"] >= mc["min_pairs"] and rec["n_pair_labels"] >= mc["min_labels"])
                rec["called"] = ok
                rec["reason"] = "" if ok else (f"P {p:.3f} > {mc['alpha']}" if p > mc["alpha"] else
                                               f"{rec['same_label_pairs']} same-label pairs of {rec['n_pair_labels']} labels (needs >= {mc['min_pairs']} pairs of >= {mc['min_labels']} labels)")
                rec["coverage"] = rec["members_in_module"] / n
                mods.append(rec)
                if ok:
                    new_cov |= covered
                else:
                    reasons.append(rec["reason"])
            if not new_cov:
                if rnd == 0:
                    st["module_reason"] = "; ".join(reasons)
                break
            covered_all |= new_cov
            for m in new_cov:
                work[m] = f"#used{m}."
        called = [m for m in mods if m["called"]]
        st["n_modules"] = len(called)
        st["module_called"] = bool(called)
        if st["module_tested"]:
            st["module_coverage"] = len(covered_all) / n
        if called:
            st["module_unit_genes"] = called[0]["unit_genes"]
            st["module_kind"] = "; ".join(dict.fromkeys(m["kind"] for m in called))
            st["module_unit"] = called[0]["unit"]
            st["module_interruption_fraction"] = float(np.mean([(m["lost_members"] + m["mismatches"] + m["intervening_other_genes"])
                                                                 / max(1, m["members_in_module"]) for m in called]))

    # ---- lag statement
    st.update(lag_tested=False, lag_p=float("nan"), lag_supported=False, lag_reason="")
    if n < mc["min_tokens"]:
        st["lag_reason"] = f"{n} members < {mc['min_tokens']}: not tested"
    elif len(set(lab_u)) < 2:
        st["lag_reason"] = "one class: lag similarity equals its expectation at every lag"
    elif nulls:
        obs = st["lag_match_excess"]

        def d_lag():
            y = list(lab_u)
            rng.shuffle(y)
            _, s, e = W.period_profile(y, mc["max_lag"])
            return s - e
        p, k, _ = perm_p(obs, d_lag, mc["n_shuffle"], mc["h_stop"])
        st.update(lag_tested=True, lag_p=p, lag_supported=bool(p <= mc["alpha"] and lag >= 2), lag_draws=k)
        if p <= mc["alpha"] and lag < 2:
            st["lag_reason"] = "best lag 1 = single-gene repetition (see the run statement), not a multigene period"

    # ---- orientation statement
    ot = cfg["orientation_test"]
    st.update(orient_tested=False, orient_p=float("nan"), orient_supported=False, orient_reason="")
    if len(strands) < ot["min_members"]:
        st["orient_reason"] = f"{len(strands)} stranded members < {ot['min_members']}: not tested"
    elif len(set(strands)) < 2:
        st["orient_reason"] = "all members on one strand: orientation null not applicable"
    elif nulls:
        obs = st["cooriented_fraction"]

        def d_or():
            y = list(strands)
            rng.shuffle(y)
            return sum(a == b for a, b in zip(y, y[1:])) / (len(y) - 1)
        p, k, _ = perm_p(obs, d_or, ot["n_shuffle"], mc["h_stop"])
        st.update(orient_tested=True, orient_p=p, orient_supported=bool(p <= ot["alpha"]), orient_draws=k)

    # ---- spacing statement (spatial null: interior starts uniform between the first and the last member start)
    sp = cfg["spacing_test"]
    st.update(spacing_tested=False, spacing_p=float("nan"), spacing_regular=False, spacing_reason="")
    if n < sp["min_members"]:
        st["spacing_reason"] = f"{n} members < {sp['min_members']}: not tested"
    elif not (mem[-1]["start0"] > mem[0]["start0"]):
        st["spacing_reason"] = "no physical extent"
    elif nulls:
        a, b = mem[0]["start0"], mem[-1]["start0"]
        obs = st["start_step_qcd"]

        def d_sp():
            x = sorted([a, b] + [rng.uniform(a, b) for _ in range(n - 2)])
            return _qcd([q - p_ for p_, q in zip(x, x[1:])])
        p, k, _ = perm_p(obs, d_sp, sp["n_draws"], mc["h_stop"], tail="lower")
        st.update(spacing_tested=True, spacing_p=p, spacing_regular=bool(p <= sp["alpha"]), spacing_draws=k)
    per = W.median(s2s) if s2s else float("nan")
    st["start_step_median_bp"] = per
    st["start_regular_share"] = (sum(1 for x in s2s if abs(x - per) <= sp["regular_tolerance"] * per) / len(s2s)) if len(s2s) >= 3 and per else float("nan")
    # steps close to an integer multiple >= 2 of the median step (W37: candidate empty slots, to be checked, never a call)
    st["steps_at_period_multiple"] = sum(1 for x in s2s if per and round(x / per) >= 2 and abs(x - round(x / per) * per) <= 0.10 * per) if len(s2s) >= 3 else 0
    st["periodic_module_statement"] = ("class-path module called" + ("; spacing regular" if st["spacing_regular"] else "; spacing not regular") if st["module_called"]
                                       else "no module from the class path" + ("; spacing regular (physical regularity only, NOT a periodic module)" if st["spacing_regular"] else ""))
    return dict(statements=st, modules=mods, tokens=toks)
