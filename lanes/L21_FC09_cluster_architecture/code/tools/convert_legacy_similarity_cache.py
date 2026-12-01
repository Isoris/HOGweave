"""One-off: the first run of 2026-11-30 saved one alignment file per family and exact member set (sim_<family>_<key>.npz).
The pair store that later runs share (simstore_<family>_<settings>.npz) keeps copy ids + sequence hashes, so another
cluster rule aligns only its new pairs. This script copies the old files into the store format (no alignment is redone).

    python -B tools\\convert_legacy_similarity_cache.py --config config\\run_W32_gap500kb_baseline.json --legacy <dir with sim_*.npz>
"""
import argparse
import hashlib
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from gfcarch import config as CFG, paths as P, pipeline, seqclass as S          # noqa: E402

def family_key(seqs, align_cfg):
    """the key of the old per-member-set files"""
    h = hashlib.sha1()
    for g in sorted(seqs):
        h.update(g.encode())
        h.update(b"\t")
        h.update(seqs[g].encode())
        h.update(b"\n")
    h.update(repr(sorted(align_cfg.items())).encode())
    return h.hexdigest()[:16]


ap = argparse.ArgumentParser()
ap.add_argument("--config", required=True)
ap.add_argument("--legacy", required=True)
a = ap.parse_args()
cfg = CFG.load(a.config)
R = pipeline.Run(cfg, os.path.join(os.environ.get("TEMP", "."), "gfcarch_convert_tmp"), log=print)
R.load()
R.build_paths()
fam = {}
for c, us in R.units.items():
    f, h = R.qc[c]["family_id"], R.qc[c]["hap"]
    for u in P.members(us):
        fam.setdefault(f, {})[f"{h}|{u['gene_id']}"] = R.prot.get(h, {}).get(u["gene_id"], "")
store = cfg["similarity_cache_dir"]
os.makedirs(store, exist_ok=True)
akey = hashlib.sha1(repr(sorted(cfg["align"].items())).encode()).hexdigest()[:8]
n = 0
for f, seqs in fam.items():
    safe = "".join(ch if ch.isalnum() else "_" for ch in str(f))
    old = os.path.join(a.legacy, f"sim_{safe}_{family_key(seqs, cfg['align'])}.npz")
    new = os.path.join(store, f"simstore_{safe}_{akey}.npz")
    if not os.path.exists(old) or os.path.exists(new):
        continue
    with np.load(old, allow_pickle=False) as z:
        ids = [str(x) for x in z["ids"]]
        np.savez_compressed(new + ".part.npz", ids=np.array(ids), hashes=np.array([S._h(seqs[g]) for g in ids]), ident=z["ident"], cov=z["cov"], sim=z["sim"])
    os.replace(new + ".part.npz", new)
    n += 1
print(f"{n} of {len(fam)} family files copied into {store}")
