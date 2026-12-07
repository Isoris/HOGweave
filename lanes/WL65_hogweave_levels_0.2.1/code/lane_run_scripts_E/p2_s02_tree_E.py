"""Phase 2 of the NLR follow-up (2026-12-07): tree of subset NLR_S02 (270 sequences), local, in checkpointed steps under 4 h each.
    python -B -X utf8 p2_s02_tree.py mf        step 1: ModelFinder only (-m MF), prefix <P>_MF
    python -B -X utf8 p2_s02_tree.py search    step 2 (repeat to resume): tree search + UFBoot 1000 + SH-aLRT 1000 with the model of step 1, prefix <P>;
                                               IQ-TREE resumes from <P>.ckp.gz. The step ends itself after MAX_MIN minutes (it stops ITS OWN iqtree2
                                               process, pid recorded) and returns 75 = 'resume with the same command'.
Same alignment as the plan step of the tree lane (the prepared trim.faa is copied, md5 checked), same options and seed as the other trees
(-mset JTT,JTTDCMut,LG,WAG,Q.pfam -merit BIC -B 1000 -alrt 1000 -wbtl -T 2 -mem 6G -seed 20261129). The other trees ran ModelFinder and
the search in one command (-m MFP); here the two are separate commands {execution version: two-step run because of the 4 h step limit}."""
import hashlib, json, os, re, shutil, subprocess, sys, time
IQ = "F:/data/gene_trees_loci_2026-10-30/tools/iqtree/iqtree-2.4.0-Windows/bin/iqtree2.exe"
SRC = r"D:\_WL_tree_rebuild_NLR_2026-12-01\stage2\NLR_S02_17taxa_T1\NLR_S02_17taxa_T1"
# DIR moved from D: (0 bytes free; crash 1 at 00:53 8 Dec at a checkpoint write); IQ-TREE options unchanged
DIR = r"E:\_WL_NLR_HOGweave_EDF_2026-12-07\trees\NLR_S02_17taxa_T1"; P = DIR + r"\NLR_S02_17taxa_T1"
MAX_MIN = 225
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
os.makedirs(DIR, exist_ok=True)
for ext in (".trim.faa", ".aln.faa", ".trim_audit.tsv", ".prepare.json"):
    if not os.path.exists(P + ext):
        shutil.copy2(SRC + ext, P + ext)
    assert md5(P + ext) == md5(SRC + ext), ext
step = sys.argv[1]; log = P + f".steps.jsonl"


def run(cmd, tag, limit_min):
    t0 = time.time(); so = open(P + f".{tag}.stdout.txt", "a"); p = subprocess.Popen(cmd, stdout=so, stderr=subprocess.STDOUT)
    rec = dict(step=tag, pid=p.pid, started=time.strftime("%Y-%m-%d %H:%M:%S"), cmd=" ".join(cmd))
    open(log, "a", encoding="utf-8").write(json.dumps(rec) + "\n"); print("started", rec, flush=True)
    while p.poll() is None:
        if (time.time() - t0) / 60 > limit_min:
            p.terminate(); p.wait(60)                       # own process only; IQ-TREE keeps its checkpoint
            rec2 = dict(step=tag, pid=p.pid, ended=time.strftime("%Y-%m-%d %H:%M:%S"), minutes=round((time.time() - t0) / 60, 1), state="stopped by its own time limit; resume with the same command")
            open(log, "a", encoding="utf-8").write(json.dumps(rec2) + "\n"); print(rec2, flush=True); sys.exit(75)
        time.sleep(20)
    rec2 = dict(step=tag, pid=p.pid, ended=time.strftime("%Y-%m-%d %H:%M:%S"), minutes=round((time.time() - t0) / 60, 1), state=f"exit {p.returncode}")
    open(log, "a", encoding="utf-8").write(json.dumps(rec2) + "\n"); print(rec2, flush=True)
    return p.returncode


if step == "mf":
    rc = run([IQ, "-s", P + ".trim.faa", "--prefix", P + "_MF", "-m", "MF", "-mset", "JTT,JTTDCMut,LG,WAG,Q.pfam", "-merit", "BIC", "-T", "2", "-mem", "6G", "-seed", "20261129"], "MF", MAX_MIN)
    sys.exit(rc)
if step == "search":
    m = re.search(r"Best-fit model according to BIC: (\S+)", open(P + "_MF.iqtree", encoding="utf-8").read())
    if not m:
        sys.exit("no best-fit model in the ModelFinder report: run step mf first")
    rc = run([IQ, "-s", P + ".trim.faa", "--prefix", P, "-m", m.group(1), "-B", "1000", "-alrt", "1000", "-wbtl", "-T", "2", "-mem", "6G", "-seed", "20261129"], "search", MAX_MIN)
    if rc == 0:
        info = dict(subset="NLR_S02", model=m.group(1), model_source=P + "_MF.iqtree", execution="two-step: ModelFinder (-m MF), then tree search with the selected model {execution version: 4 h step limit}",
                    outputs_md5={x: md5(P + x) for x in (".iqtree", ".treefile", ".contree", ".trim.faa") if os.path.exists(P + x)}, steps=[json.loads(l) for l in open(log, encoding="utf-8")])
        json.dump(info, open(P + ".run.json", "w"), indent=1)
    sys.exit(rc)
