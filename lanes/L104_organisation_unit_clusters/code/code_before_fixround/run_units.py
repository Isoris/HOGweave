"""Lane L104 step 2: gfcarch on the 81 unit clusters, SAME settings as the run of record, model NOT refitted.

    python -B run_units.py                       the run (paths from l104_paths.py)
    python -B run_units.py --only TRIM-G06 CTL-M15 --out <dir>      the same code on two clusters (check: seeded, identical rows)

The driver calls the steps of gfcarch.pipeline.Run one by one and leaves out Run.model (the PCA / Ward fit): the model of
record is the one of lane L21; the unit clusters are projected onto it afterwards (project_units.py).
Two things happen outside the package, both stated in the outputs:
  (1) the pair similarity store is seeded READ-ONLY from the stores of lane L21 (same aligner settings, same copy id, same
      sequence hash): only pairs that the catalogue-label run never aligned (copies of two different labels) are aligned here;
  (2) the label of a gene (column other_family_id) comes from the cluster table of the run of record (catalogue labels of the
      clustered genes, as in lane L21) in addition to the unit cluster table, so that intervening genes of other catalogue
      families are named as in the run of record."""
import argparse
import glob
import hashlib
import json
import os
import pickle
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l104_paths as L                      # noqa: E402
from gfcarch import config as CFG           # noqa: E402
from gfcarch import inputs as I             # noqa: E402
from gfcarch import paths as P              # noqa: E402
from gfcarch import pipeline as PL          # noqa: E402
from gfcarch import seqclass as S           # noqa: E402

INPUT_KEYS = ("cluster_table", "genes", "gaps_bed", "excluded_bed", "correspondence_table", "external", "cache_dir", "similarity_cache_dir")


def settings_equal(cfg, log):
    """every setting that is not an input path equals the config the record run wrote"""
    with open(os.path.join(L.L21_RUN, "cluster_architecture_config_used.json"), encoding="utf-8") as fh:
        rec = json.load(fh)["config"]
    diff = [k for k in sorted(set(cfg) | set(rec)) if k not in INPUT_KEYS and json.dumps(cfg.get(k), sort_keys=True) != json.dumps(rec.get(k), sort_keys=True)]
    same_inputs = [k for k in ("gaps_bed", "excluded_bed") if json.dumps(cfg.get(k), sort_keys=True) == json.dumps(rec.get(k), sort_keys=True)]
    log(f"settings compared with the record run: {len([k for k in cfg if k not in INPUT_KEYS])} blocks, different: {diff or 'none'}; inputs equal to the record run: {same_inputs} + gene GFF3 / protein files (one GFF3 of candidate loci added per haplotype)")
    return diff


def seed_store(R, log):
    """build the unit stores from the L21 stores (read-only); a pair is reused when both copies are in one L21 store with the same sequence hash"""
    cfg = R.cfg
    akey = hashlib.sha1(repr(sorted(cfg["align"].items())).encode()).hexdigest()[:8]
    os.makedirs(cfg["similarity_cache_dir"], exist_ok=True)
    fam_seqs = {}
    for c, us in R.units.items():
        f, h = R.qc[c]["family_id"], R.qc[c]["hap"]
        for u in P.members(us):
            fam_seqs.setdefault(f, {})[f"{h}|{u['gene_id']}"] = R.prot.get(h, {}).get(u["gene_id"], "")
    rows = []
    for f, seqs in fam_seqs.items():
        dst = os.path.join(cfg["similarity_cache_dir"], f"simstore_{f}_{akey}.npz")
        ids = sorted(seqs)
        n_prot = sum(1 for g in ids if seqs[g])
        if os.path.exists(dst):
            log(f"  store of {f} exists ({dst}): not seeded again")
            rows.append(dict(family_id=f, copies=len(ids), copies_with_protein=n_prot, state="store existed"))
            continue
        idx = {g: i for i, g in enumerate(ids)}
        hs = {g: S._h(seqs[g]) for g in ids}
        n = len(ids)
        M = {k: np.full((n, n), np.nan) for k in ("ident", "cov", "sim")}
        used = 0
        for sf in sorted(glob.glob(os.path.join(L.L21_STORE, f"simstore_*_{akey}.npz"))):
            with np.load(sf, allow_pickle=False) as z:
                kid = [str(x) for x in z["ids"]]
                kh = [str(x) for x in z["hashes"]]
                ok = [(i, idx[g]) for i, g in enumerate(kid) if g in idx and kh[i] == hs[g] and seqs[g]]
                if len(ok) < 2:
                    continue
                a = [x[0] for x in ok]
                b = [x[1] for x in ok]
                for k in M:
                    sub = z[k][np.ix_(a, a)]
                    cur = M[k][np.ix_(b, b)]
                    M[k][np.ix_(b, b)] = np.where(np.isnan(cur), sub, cur)
                used += 1
        # L104 fix after the first run: count the upper triangle only (np.triu fills the rest with 0, which is not NaN: the
        # first log line counted n (n + 1) / 2 cells too many; the store itself was right)
        seeded = int(np.sum(~np.isnan(M["ident"][np.triu_indices(n, 1)])))
        np.savez_compressed(dst + ".part.npz", ids=np.array(ids), hashes=np.array([hs[g] for g in ids]), ident=M["ident"], cov=M["cov"], sim=M["sim"])
        os.replace(dst + ".part.npz", dst)
        tot = n_prot * (n_prot - 1) // 2
        log(f"  store of {f}: {len(ids)} copies ({n_prot} with a protein); pairs between copies with a protein {tot}; reused from {used} L21 stores {seeded}; to align {tot - seeded}")
        rows.append(dict(family_id=f, copies=len(ids), copies_with_protein=n_prot, pairs=tot, pairs_reused_from_L21_store=seeded, pairs_aligned_here=tot - seeded, L21_stores_used=used, state="seeded"))
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=[])
    ap.add_argument("--out", default=L.RUN)
    a = ap.parse_args(argv)
    t0 = time.time()
    lines = []

    def log(s):
        print(s, flush=True)
        lines.append(s)
    cfg = CFG.load(L.CONFIG)
    log(f"{CFG.VERSION} | lane L104 driver | config {L.CONFIG}")
    diff = settings_equal(cfg, log)
    if diff:
        raise SystemExit(f"settings differ from the record run: {diff}")
    if a.only:
        cfg["cache_dir"] = None                 # no module checkpoint: the nulls are drawn again
    R = PL.Run(cfg, a.out, log)
    R.timed("inputs", R.load)
    # catalogue labels of the clustered genes, as in the run of record (other_family_id)
    with open(L.L21_CFG, encoding="utf-8") as fh:
        rct = CFG.make(json.load(fh))["cluster_table"]
    n0 = len(R.fam_of_gene)
    for r in I.read_clusters(rct).itertuples():
        for g in r.members:
            R.fam_of_gene.setdefault((r.hap, g), set()).add(r.family_id)
    log(f"genes with a family label: {n0} from the unit clusters; {len(R.fam_of_gene)} with the catalogue labels of the cluster table of record")
    R.timed("paths", R.build_paths)
    lost = {c: q["members_not_found"] for c, q in R.qc.items() if q["members_not_found"]}
    if lost:
        raise SystemExit(f"members not found in the gene records: {lost}")
    stray = [(c, u["gene_id"]) for c, us in R.units.items() for u in us if not u["is_core"] and u.get("biotype") == "candidate_locus_no_gene_model"]
    log(f"members listed = members in the path for all {len(R.units)} clusters; candidate loci that sit in the span of a cluster of the OTHER unit as a non-member: {len(stray)} {stray[:6]}")
    seed_rows = R.timed("similarity store seeded from lane L21 (read-only)", lambda: seed_store(R, log))
    R.timed("similarity + classes", R.similarity_and_classes)
    if a.only:
        keep = [c for c in R.units if c in set(a.only)]
        R.units = {c: R.units[c] for c in keep}
        R.qc = {c: R.qc[c] for c in keep}
        R.clusters = R.clusters[R.clusters.cluster_id.isin(keep)].reset_index(drop=True)
        log(f"--only: {keep}")
    R.timed("modules", lambda: R.modules(nulls=True))
    R.timed("features", R.features)
    R.fits, R.primary, R.stab_rows = {}, {}, []          # the model of record is NOT refitted here
    R.timed("homologous comparison", R.homologs)
    R.timed("overlays", R.external)
    R.timed("write", R.write)
    R.manifest([L.CONFIG])
    with open(os.path.join(L.DER, "family_unit_map.json"), encoding="utf-8") as fh:
        fm = fh.read()
    with open(os.path.join(a.out, "family_unit_map.json"), "w", encoding="utf-8") as fh:
        fh.write(fm)
    PL.write_tsv(os.path.join(a.out, "similarity_store_seeding_L104.tsv"), seed_rows, None, R.head + ["pair similarity store of this run: pairs reused read-only from the stores of lane L21 and pairs aligned here"])
    spath = os.path.join(a.out, "run_state_L104.pkl")
    with open(os.path.join(a.out, "run_state_location.txt"), "w", encoding="utf-8") as fh:
        fh.write(spath + "\n")
    with open(spath, "wb") as fh:
        pickle.dump(dict(units=R.units, qc=R.qc, table=R.table, missing=R.missing, labels=R.labels, block=R.block, mod=R.mod, pair_rows=R.pair_rows,
                         ext_rows=R.ext_rows, label=R.label, cuts=R.cuts, times=R.times, cfg=cfg), fh)
    log(f"done in {time.time() - t0:.0f} s; tables in {a.out}; step seconds {R.times}")
    with open(os.path.join(a.out, "run_units.log"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
