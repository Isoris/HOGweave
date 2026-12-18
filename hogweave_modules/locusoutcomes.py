"""locusoutcomes: polarised outcome of each locus from copy counts in two focal genomes and one sister genome of each (port of lane WL06
EVOL registry v02 C6_locus_outcomes.py, outcome rule and tolerance sweep, 10 Nov 2026; lane WL142 MS25).

    python -B hogweave_cli.py comparative locus-outcomes --counts COUNTS.tsv --focal G,M --sister G=A --sister M=F --out OUT

Species tree assumed by the rule (declared by --sister): ((M, F), (G, A)): each focal genome has its own sister genome.
Counts table: locus_id, genome, copies (a non-number = not placed: the locus could not be placed in that genome).
eq(a, b) under three tolerances, side by side: exact; +-1; |a - b| <= max(1, --tol-share x the larger) (primary).
  SIMILAR                      eq(G, M)
  <G>_LINEAGE_GAIN|LOSS        A placed, not eq(G, A), and A equals M or F: the change sits on the branch of G since its split from A
  <M>_LINEAGE_GAIN|LOSS        the same for M against F
  BOTH_LINEAGES                both of the above
  BETWEEN_CLADES_UNPOLARISED   eq(G, A) and eq(M, F) but not eq(G, M): internal branch; direction needs an outgroup (not done)
  UNRESOLVED                   anything else (a focal or sister locus not placed, or sisters disagree with both)
  kind of a lineage change: NEW (sister 0, focal > 0), LOST (focal 0, sister > 0), EXPANDED, CONTRACTED.
Copy counting and locus placement are done before (e.g. KWeave / CopyWeave, anchor-loci); this command only applies the rule."""
import collections

from . import contract as K
from . import portcommon as PC

__version__ = "0.1.0 (WL06 C6 outcome rule, 10 Nov 2026)"


def eqf(mode, share):
    if mode == "exact":
        return lambda a, b: a == b
    if mode == "pm1":
        return lambda a, b: abs(a - b) <= 1
    return lambda a, b: abs(a - b) <= max(1, share * max(a, b))


def outcome(G, M, A, F, eq, gname, mname):
    if G is None or M is None:
        return "UNRESOLVED", ""
    if eq(G, M):
        return "SIMILAR", ""
    gch = A is not None and not eq(G, A) and (eq(A, M) or (F is not None and eq(A, F)))
    mch = F is not None and not eq(M, F) and (eq(F, G) or (A is not None and eq(F, A)))

    def kind(foc, sis):
        return "NEW" if sis == 0 and foc > 0 else ("LOST" if foc == 0 and sis > 0 else ("EXPANDED" if foc > sis else "CONTRACTED"))
    if gch and mch:
        return "BOTH_LINEAGES", kind(G, A) + "/" + kind(M, F)
    if gch:
        return "%s_LINEAGE_%s" % (gname, "GAIN" if G > A else "LOSS"), kind(G, A)
    if mch:
        return "%s_LINEAGE_%s" % (mname, "GAIN" if M > F else "LOSS"), kind(M, F)
    if A is not None and F is not None and eq(G, A) and eq(M, F):
        return "BETWEEN_CLADES_UNPOLARISED", ""
    return "UNRESOLVED", ""


def cmd_locus_outcomes(a):
    from . import family as F
    try:
        focal = [x.strip() for x in a.focal.split(",") if x.strip()]
        if len(focal) != 2 or focal[0] == focal[1]:
            raise PC.PortError("--focal needs two genome names G,M")
        sis = dict(x.split("=", 1) for x in (a.sister or []))
        if set(sis) != set(focal) or len(set(sis.values()) | set(focal)) != 4:
            raise PC.PortError("--sister G=A --sister M=F: one sister per focal genome, four different genomes")
        rows = K.read_tsv(a.counts)
        if not rows or not {"locus_id", "genome", "copies"} <= set(rows[0]):
            raise PC.PortError("%s: counts table needs locus_id, genome, copies" % a.counts)
        C = collections.defaultdict(dict)
        for r in rows:
            if r["genome"] in C[r["locus_id"]]:
                raise PC.PortError("%s: locus %s genome %s twice" % (a.counts, r["locus_id"], r["genome"]))
            try:
                C[r["locus_id"]][r["genome"]] = int(r["copies"])
            except ValueError:
                C[r["locus_id"]][r["genome"]] = None
    except (PC.PortError, F.FamilyError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    g, m = focal
    A_, F_ = sis[g], sis[m]
    modes = ["exact", "pm1", "tol"]
    out, sweep = [], []
    for loc in sorted(C):
        c = C[loc]
        vals = [c.get(x) for x in (g, m, A_, F_)]
        res = {}
        for md in modes:
            res[md] = outcome(*vals, eqf(md, a.tol_share), g, m)
            sweep.append(dict(locus_id=loc, tolerance=md, outcome=res[md][0], kind=res[md][1]))
        o, k = res["tol"]
        out.append(dict(locus_id=loc, **{"copies_" + x: ("not placed" if c.get(x) is None else c[x]) for x in (g, m, A_, F_)}, outcome=o, kind=k,
                        outcome_exact=res["exact"][0], outcome_pm1=res["pm1"][0], stable_over_tolerances=len({res[x][0] for x in modes}) == 1))
    params = dict(focal=focal, sisters=sis, tol_share=a.tol_share, version=__version__)
    S = F.Step(a.out, "locus-outcomes", a.guard_config, False, [a.counts] + [x for x in (a.sampling,) if x], params, module="comparative")
    S.ask([])
    cnt = collections.Counter(r["outcome"] for r in out)
    head = [PC.sampling_line(a.sampling),
            "species tree assumed: ((%s, %s), (%s, %s)); each focal genome against its own sister" % (m, F_, g, A_),
            "tolerances side by side: exact, +-1, max(1, %g x larger) (primary)" % a.tol_share,
            "UNRESOLVED counted beside resolved: %d of %d loci; not placed is never 0 copies" % (cnt["UNRESOLVED"], len(out)),
            "BETWEEN_CLADES_UNPOLARISED needs an outgroup outside the four genomes (not done)",
            "outcomes: %s" % ", ".join("%s %d" % kv for kv in sorted(cnt.items()))]
    cols = ["locus_id"] + ["copies_" + x for x in (g, m, A_, F_)] + ["outcome", "kind", "outcome_exact", "outcome_pm1", "stable_over_tolerances"]
    S.write("locus_outcomes.tsv", out, cols, head)
    S.write("locus_outcomes_sweep.tsv", sweep, ["locus_id", "tolerance", "outcome", "kind"], head)
    S.finish()
    print("locus-outcomes: %d loci; %s" % (len(out), dict(cnt)))
    return 0


def add_comparative(sub, common):
    s = common(sub.add_parser("locus-outcomes", help="polarised outcome per locus from copy counts in two focal genomes and their sisters (port of WL06 C6)"))
    s.add_argument("--counts", required=True, help="table locus_id, genome, copies (non-number = not placed)")
    s.add_argument("--focal", required=True, help="G,M: the two focal genomes")
    s.add_argument("--sister", action="append", help="FOCAL=SISTER (twice)")
    s.add_argument("--tol-share", type=float, default=0.20)
    s.set_defaults(func=cmd_locus_outcomes)
