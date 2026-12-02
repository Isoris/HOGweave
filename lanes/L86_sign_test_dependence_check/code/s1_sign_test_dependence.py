"""L86 s1 (2026-12-02): reproduce the three printed sign tests of the gene-family copy-number paragraph (MS v250 p97; Fig. 3B legend p112;
short Fig. 2B / p76) and add dependence-aware versions.

Printed: 111 vs 65 (P = 0.00065), 138 vs 107 (P = 0.055), 150 vs 175 (P = 0.18): shared groups of orthologues at the Gar/Mac divergence
with more copies in one haplotype, at three counting steps (a) annotated tree members, (b) + disrupted/partial members placed by alignment,
(c) + unannotated miniprot copies placed via their target protein's group.
Source logic: F:/data/manuscript_ready/_repetitive/analysis_array_catalogue_lifton/code/28_all_copies_groups.py (rerun verbatim in
L23_W38_followup/code/04_copy_groups_nochimera.py). Inputs are read-only; the 'nochimera' unannotated set (526 candidates, 412 placed) is the
one printed in the Fig. 3 legend; the counts of the three steps are identical with and without the chimera row.

Dependence-aware versions, per step:
 (a) LOCUS collapse: every copy counted at the step is placed on its haplotype; copies of one haplotype within 500 kb of each other (single
     linkage, same chromosome; the cluster rule of the paper) form a physical locus; groups that have a copy in the same physical locus in
     either haplotype are joined (union-find). One sign per joined locus = sign of the summed copy difference (Gar minus Mac) of its unequal
     groups; loci with sum 0 are left out; two-sided binomial sign test over loci. Also CHROMOSOME blocks: groups joined when they share a
     chromosome in either haplotype.
 (b) Locus-level sign flip: statistic S = (groups Gar more) - (groups Mac more); under the null each joined locus flips the signs of all its
     groups together; P = share of |S*| >= |S| (200,000 draws; exact enumeration when <= 20 loci).
 (c) Leave-one-chromosome-out: each group is assigned to the Gar chromosome holding most of its Gar copies; drop one Gar chromosome at a
     time and recompute the group-level sign test and the locus-collapsed sign test; report min-max.
usage: python -B -X utf8 s1_sign_test_dependence.py"""
import os, sys, itertools
import numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(os.path.dirname(HERE), "RESULTS"); os.makedirs(RES, exist_ok=True)
SRC = "F:/data/manuscript_ready/_repetitive/analysis_array_catalogue_lifton/out"
BASE = "F:/data/gene_trees_loci_2026-10-30"; K = "F:/data/manuscript_ready/_repetitive/analysis_k2p_method_check/work"
GAP = 500_000; NDRAW = 200_000; SEED = 86
DATE = "2026-12-02"

# ---- inputs, exactly as 04_copy_groups_nochimera.py / 28_all_copies_groups.py
G = pd.read_csv(SRC + "/hog_n8_ml_sh80_c0.5_genes.tsv", sep="\t"); hog_of = {(r.slug, r.hap, r.gid): r.hog for r in G.itertuples()}
man = pd.read_csv(BASE + "/manifest_families.tsv", sep="\t"); slug_of = dict(zip(man.fam, man.slug))
m = pd.read_csv(K + "/lifton_members_final.tsv", sep="\t"); m["slug"] = m.fam.map(slug_of)
m["hog"] = [hog_of.get((s, h, g)) for s, h, g in zip(m.slug, m.hap, m.gid)]
P = pd.read_csv(SRC + "/disrupted_placement_v2.tsv", sep="\t"); P = P[(P.best_score >= 100) & P.hog.notna()]
U0 = pd.read_csv(SRC + "/unannotated_copies_primary.tsv", sep="\t"); U0["slug"] = U0.fam.map(slug_of)
im = pd.read_csv("F:/data/Siluriformes_comparative_v1.0/_panel_annotations_2026-10/default_sets/fClaHyb_Gar.default_id_map.tsv", sep="\t", dtype=str)[["protein", "gene"]]
gene_of = dict(zip(im.protein, im.gene.str.replace("^gene-", "", regex=True)))
U0["tgene"] = U0.target.map(gene_of); U0["hog"] = [hog_of.get((s, "Gar", g)) for s, g in zip(U0.slug, U0.tgene)]
CHIM = (U0.hap == "Gar") & (U0.chrom == "C_gar_LG03") & (U0.start == 1614003) & (U0.end == 1694824)
assert CHIM.sum() == 1
U = U0[~CHIM].copy()
assert len(U) == 526 and int(U.hog.notna().sum()) == 412, (len(U), int(U.hog.notna().sum()))

# coordinates for the disrupted members (all 420 are rows of lifton_members_final)
crd = m.set_index(["hap", "gid"])[["chrom", "start", "end"]]
crd = crd[~crd.index.duplicated()]
Pc = P.join(crd, on=["hap", "gid"]); assert Pc.chrom.notna().all()
cols = ["fam", "hap", "hog", "chrom", "start", "end"]
A = m[m.hog.notna()][cols].assign(src="annotated")
B = Pc[cols].assign(src="disrupted")
C = U[U.hog.notna()][cols].assign(src="unannotated")
STEPS = [("a", "annotated members", A, 111, 65, 0.00065),
         ("b", "+ disrupted/partial members", pd.concat([A, B]), 138, 107, 0.055),
         ("c", "+ unannotated copies", pd.concat([A, B, C]), 150, 175, 0.18)]


class UF:
    def __init__(s): s.p = {}
    def f(s, x):
        s.p.setdefault(x, x)
        while s.p[x] != x: s.p[x] = s.p[s.p[x]]; x = s.p[x]
        return x
    def u(s, a, b): s.p[s.f(a)] = s.f(b)


def phys_loci(df):
    """physical locus id per copy: single linkage <= GAP within haplotype + chromosome."""
    df = df.sort_values(["hap", "chrom", "start"]).copy(); lid = []; cur = -1; last = (None, None, -10 ** 12)
    for h, c, s, e in zip(df.hap, df.chrom, df.start, df.end):
        if (h, c) != last[:2] or s - last[2] > GAP: cur += 1; last = (h, c, e)
        else: last = (h, c, max(last[2], e))
        lid.append(cur)
    df["ploc"] = lid
    return df


def joined(df, groups, key):
    """union-find of groups (fam, hog) that share a value of `key` (column of df) in either haplotype."""
    uf = UF()
    for g in groups: uf.f(g)
    for _, sub in df[df.gk.isin(groups)].groupby(["hap", key]):
        gs = list(dict.fromkeys(sub.gk))
        for x in gs[1:]: uf.u(gs[0], x)
    return {g: uf.f(g) for g in groups}


def binom_p(k, n): return stats.binomtest(int(k), int(n), 0.5).pvalue if n > 0 else float("nan")


def locus_test(d_by_group, loc_of):
    """one sign per locus (sign of summed d); returns (loci_Gar_more, loci_Mac_more, loci_zero, P)."""
    s = pd.Series(d_by_group).groupby(pd.Series(loc_of)).sum()
    g, mm, z = int((s > 0).sum()), int((s < 0).sum()), int((s == 0).sum())
    return g, mm, z, binom_p(g, g + mm), s


def flip_p(sign_by_group, loc_of, rng):
    S_L = pd.Series(sign_by_group).groupby(pd.Series(loc_of)).sum().values.astype(np.int64)
    S = S_L.sum(); S_L = S_L[S_L != 0]; n = len(S_L)
    if n <= 20:
        tot = np.array([np.dot(e, S_L) for e in itertools.product((-1, 1), repeat=n)])
        return float(np.mean(np.abs(tot) >= abs(S))), n, "exact"
    hits = 0; done = 0
    while done < NDRAW:
        k = min(20_000, NDRAW - done)
        e = rng.integers(0, 2, size=(k, n), dtype=np.int8) * 2 - 1
        hits += int((np.abs(e.astype(np.int64) @ S_L) >= abs(S)).sum()); done += k
    return (hits + 1) / (NDRAW + 1), n, f"MC {NDRAW}"


rng = np.random.default_rng(SEED)
rows = []; detail = []
for sid, lab, df, pg, pm, pp in STEPS:
    df = df.copy(); df["gk"] = list(zip(df.fam, df.hog))
    w = df.groupby(["fam", "hog", "hap"]).size().unstack("hap", fill_value=0).reset_index()
    both = w[(w.Gar > 0) & (w.Mac > 0)].copy(); both["d"] = both.Gar - both.Mac
    both["gk"] = list(zip(both.fam, both.hog))
    nz = both[both.d != 0]; ng, nm_ = int((nz.d > 0).sum()), int((nz.d < 0).sum())
    p_rep = binom_p(ng, ng + nm_)
    groups = list(nz.gk)
    dfl = phys_loci(df[df.gk.isin(set(both.gk))])           # physical loci from all copies of the shared groups at this step
    loc = joined(dfl, groups, "ploc")
    chrblk = joined(dfl, groups, "chrom")
    d_of = dict(zip(nz.gk, nz.d)); sg_of = {g: int(np.sign(v)) for g, v in d_of.items()}
    lg, lm, lz, lp, sL = locus_test(d_of, loc)
    # majority-vote variant (sign of the count of group signs per locus)
    vg, vm, vz, vp, _ = locus_test(sg_of, loc)
    cg, cm, cz, cp, _ = locus_test(d_of, chrblk)
    fp, nfl, how = flip_p(sg_of, loc, rng)
    fpc, nflc, howc = flip_p(sg_of, chrblk, rng)
    # leave-one-Gar-chromosome-out
    gar = dfl[(dfl.hap == "Gar") & dfl.gk.isin(groups)]
    main_chr = gar.groupby("gk").chrom.agg(lambda s: s.value_counts().index[0])
    lo_g, lo_l = [], []
    for ch in sorted(main_chr.unique()):
        keep = [g for g in groups if main_chr.get(g) != ch]
        kg = sum(d_of[g] > 0 for g in keep); km = sum(d_of[g] < 0 for g in keep)
        lo_g.append((binom_p(kg, kg + km), ch, kg, km))
        a, b, _, p2, _ = locus_test({g: d_of[g] for g in keep}, {g: loc[g] for g in keep})
        lo_l.append((p2, ch, a, b))
    n_loc = len(set(loc.values())); n_chr = len(set(chrblk.values()))
    sizes = pd.Series(list(loc.values())).value_counts()
    rows.append(dict(step=sid, step_label=lab, printed=f"{pg} vs {pm}", printed_P=pp,
                     reproduced=f"{ng} vs {nm_}", reproduced_P=p_rep, shared_groups=len(both), equal=int((both.d == 0).sum()),
                     unequal_groups=len(nz), joined_loci=n_loc, loci_Gar_more=lg, loci_Mac_more=lm, loci_sum0=lz, P_locus=lp,
                     P_locus_majority=vp, majority=f"{vg} vs {vm} ({vz} tied)",
                     largest_locus_groups=int(sizes.max()), loci_with_1_group=int((sizes == 1).sum()),
                     chr_blocks=n_chr, chr_blocks_Gar_more=cg, chr_blocks_Mac_more=cm, P_chr_blocks=cp,
                     P_flip_locus=fp, flip_nonzero_loci=nfl, flip_method=how, P_flip_chrblock=fpc, flip_chr_nonzero=nflc,
                     LOCO_group_P_min=min(lo_g)[0], LOCO_group_P_max=max(lo_g)[0],
                     LOCO_group_P_min_chr=min(lo_g)[1], LOCO_group_P_max_chr=max(lo_g)[1],
                     LOCO_locus_P_min=min(lo_l)[0], LOCO_locus_P_max=max(lo_l)[0],
                     LOCO_locus_P_min_chr=min(lo_l)[1], LOCO_locus_P_max_chr=max(lo_l)[1], n_gar_chrom=len(lo_g)))
    for g in groups:
        detail.append(dict(step=sid, fam=g[0], hog=g[1], d_Gar_minus_Mac=d_of[g], joined_locus=str(loc[g]), main_Gar_chrom=main_chr.get(g, "")))
    print(f"[{sid}] printed {pg}/{pm} P={pp} | reproduced {ng}/{nm_} P={p_rep:.3g} | shared {len(both)} unequal {len(nz)} | "
          f"loci {n_loc} -> {lg}/{lm} (0: {lz}) P={lp:.3g}; majority {vg}/{vm} P={vp:.3g}; chr blocks {n_chr} -> {cg}/{cm} P={cp:.3g} | "
          f"flip P={fp:.3g} ({nfl} loci, {how}); chr-block flip P={fpc:.3g} ({nflc}) | LOCO group {min(lo_g)[0]:.3g}-{max(lo_g)[0]:.3g}; "
          f"LOCO locus {min(lo_l)[0]:.3g}-{max(lo_l)[0]:.3g} | largest locus {sizes.max()} groups; {int((sizes == 1).sum())} single-group loci", flush=True)

R = pd.DataFrame(rows)
R.to_csv(os.path.join(RES, f"L86_dependence_numbers_{DATE}.tsv"), sep="\t", index=False, float_format="%.4g")
pd.DataFrame(detail).to_csv(os.path.join(RES, f"L86_unequal_groups_with_locus_{DATE}.tsv"), sep="\t", index=False)
print("wrote", RES)
