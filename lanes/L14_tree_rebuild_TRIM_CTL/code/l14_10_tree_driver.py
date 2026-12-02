"""L14 stage-2 driver (written 2026-11-29, NOT RUN in stage 1): one bounded family tree = alignment -> trimming audit -> IQ-TREE ModelFinder + UFBoot + SH-aLRT.
Same tools and rules as build 2 unless stated:
  1. alignment: pyfamsa 0.7.0 Aligner(threads=2), library defaults (as 20_build_family_trees.py); '*' and 'X' removed before alignment (as build 1/2).
  2. trimming: drop alignment columns with > 80 % gaps (build-1/2 rule). Sequence rule of build 1/2 (> 60 % gaps after column trimming) is NOT applied
     as a side effect: every sequence it would remove is written to <prefix>.trim_audit.tsv with its gap fractions and reason; a sequence leaves the
     tree only if it is listed in an explicit decision file (--exclude <tsv with column leaf_id + reason>), and that removal is logged too.
     Leaves with no residue left after column trimming cannot enter IQ-TREE: they are listed as 'empty_after_trim' and stop the run unless excluded by decision.
  3. IQ-TREE 2.4.0 Windows (F:/data/gene_trees_loci_2026-10-30/tools/iqtree/iqtree-2.4.0-Windows/bin/iqtree2.exe):
       -s <prefix>.trim.faa --prefix <prefix> -m MFP -mset LG,WAG,JTT -merit BIC -B 1000 -alrt 1000 -wbtl -T 2 -mem 6G -seed 20261129
     (build 2 = same -m / -mset / BIC / -B / -alrt; -wbtl added to keep the .ufboot trees; seed new). Resume: rerun the same command (IQ-TREE checkpoint
     <prefix>.ckp.gz; no -redo). --from-contree <tree>: second run started from a given topology: -t <tree> -m <best model of the first run> -B 1000 -alrt 1000 -wbtl ...
  4. writes <prefix>.run.json (commands, md5 of inputs / outputs, wall time, peak working set from psutil) and keeps every IQ-TREE file.
usage: python l14_10_tree_driver.py <input.faa> <out_prefix> [--exclude decisions.tsv] [--from-contree tree.nwk --model MODEL] [--threads 2]"""
import os, sys, json, time, subprocess, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from l14_lib import read_fasta, write_fasta, md5
IQ = "F:/data/gene_trees_loci_2026-10-30/tools/iqtree/iqtree-2.4.0-Windows/bin/iqtree2.exe"
FOCAL = ("Clarias_gariepinus", "Clarias_macrocephalus", "Gar", "Mac")

ap = argparse.ArgumentParser(); ap.add_argument("faa"); ap.add_argument("prefix"); ap.add_argument("--exclude"); ap.add_argument("--from-contree")
ap.add_argument("--model"); ap.add_argument("--threads", default="2"); ap.add_argument("--mset", default="JTT,JTTDCMut,LG,WAG,Q.pfam"); ap.add_argument("--prepare-only", action="store_true"); ap.add_argument("--leaf-map", help="tsv with leaf_id and species columns (subset leaf map)"); ap.add_argument("--subset-id"); ap.add_argument("--guide-tree", default="sl", help="pyfamsa guide tree: sl (library default, build 1/2) or upgma / nj (T2 alternative alignment)"); ap.add_argument("--seed", default="20261129"); ap.add_argument("--mem", default="6G")
a = ap.parse_args(); P = a.prefix; os.makedirs(os.path.dirname(os.path.abspath(P)), exist_ok=True); info = {"input": a.faa, "input_md5": md5(a.faa)}
seqs = read_fasta(a.faa); info["n_input"] = len(seqs)
SPECIES = {}
if a.leaf_map:
    import csv
    for r in csv.DictReader((l for l in open(a.leaf_map, encoding="utf-8") if not l.startswith("#")), delimiter="\t"):
        if (not a.subset_id) or r.get("subset_id") == a.subset_id:
            SPECIES[r["leaf_id"]] = r["species"]
if not a.from_contree:
    if not os.path.exists(P + ".aln.faa"):
        from pyfamsa import Aligner, Sequence
        t0 = time.time()
        info["famsa_guide_tree"] = a.guide_tree; res = Aligner(threads=int(a.threads), guide_tree=a.guide_tree).align([Sequence(k.encode(), v.replace("*", "").replace("X", "").encode() or b"A") for k, v in seqs.items()])
        write_fasta(P + ".aln.faa", {s.id.decode(): s.sequence.decode() for s in res}); info["t_align_s"] = round(time.time() - t0, 1)
    A = read_fasta(P + ".aln.faa"); names = list(A); M = np.array([list(A[n]) for n in names])
    gf = (M == "-").mean(0); keep = gf <= 0.8; T = M[:, keep]; sg_before = (M == "-").mean(1); sg = (T == "-").mean(1)
    excl = {}
    if a.exclude:
        for l in open(a.exclude, encoding="utf-8"):
            p = l.rstrip("\n").split("\t")
            if p and p[0] and p[0] != "leaf_id":
                excl[p[0]] = p[1] if len(p) > 1 else "excluded by decision file"
    with open(P + ".trim_audit.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("leaf_id\tspecies_field\tfocal_Gar_Mac\tungapped_len\tgap_frac_full_aln\tgap_frac_after_col_trim\tbuild2_rule_would_drop\tempty_after_trim\tdecision\treason\n")
        for i, n in enumerate(names):
            would = sg[i] > 0.6; empty = sg[i] >= 1.0; dec = "excluded" if n in excl else "kept"
            why = excl.get(n, "") or ("build-2 rule (> 60 % gaps after column trim) would drop it; kept (no decision to exclude)" if would else "")
            sp_ = SPECIES.get(n, n.split("|")[0]); f.write(f"{n}\t{sp_}\t{sp_ in FOCAL}\t{int((M[i] != '-').sum())}\t{sg_before[i]:.3f}\t{sg[i]:.3f}\t{would}\t{empty}\t{dec}\t{why}\n")
    bad = [n for i, n in enumerate(names) if sg[i] >= 1.0 and n not in excl]
    if bad:
        sys.exit(f"STOP: {len(bad)} leaves empty after column trimming and not excluded by decision: {bad[:10]}")
    write_fasta(P + ".trim.faa", {n: "".join(T[i]) for i, n in enumerate(names) if n not in excl})
    info.update(aln_columns=int(M.shape[1]), cols_kept=int(keep.sum()), n_tree=len(names) - len([n for n in names if n in excl]),
                n_would_drop_build2_rule=int((sg > 0.6).sum()), n_excluded_by_decision=len([n for n in names if n in excl]))
    if a.prepare_only:
        json.dump(info, open(P + ".prepare.json", "w"), indent=1); print(json.dumps(info)); sys.exit(0)
    cmd = [IQ, "-s", P + ".trim.faa", "--prefix", P, "-m", "MFP", "-mset", a.mset, "-merit", "BIC", "-B", "1000", "-alrt", "1000", "-wbtl",
           "-T", a.threads, "-mem", a.mem, "-seed", a.seed]
else:
    base = P.rsplit("_from_contree", 1)[0]
    cmd = [IQ, "-s", base + ".trim.faa", "--prefix", P, "-t", a.from_contree, "-m", a.model, "-B", "1000", "-alrt", "1000", "-wbtl",
           "-T", a.threads, "-mem", a.mem, "-seed", a.seed]
info["iqtree_cmd"] = " ".join(cmd); info["program"] = "IQ-TREE 2.4.0 Windows (local)"; t0 = time.time(); peak = 0
try:
    import psutil
except ImportError:
    psutil = None
pr = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
while pr.poll() is None:
    if psutil:
        try:
            peak = max(peak, psutil.Process(pr.pid).memory_info().peak_wset)
        except Exception:
            pass
    time.sleep(30)
err = pr.stderr.read()
info.update(iqtree_rc=pr.returncode, wall_s=round(time.time() - t0, 1), peak_working_set_MB=round(peak / 2**20, 1), stderr_tail=err[-400:])
info["outputs_md5"] = {x: md5(P + x) for x in (".iqtree", ".treefile", ".contree", ".ufboot", ".log", ".splits.nex", ".ckp.gz", ".trim.faa", ".aln.faa", ".trim_audit.tsv") if os.path.exists(P + x)}
json.dump(info, open(P + ".run.json", "w"), indent=1)
print(json.dumps(info, indent=1)[:3000])
