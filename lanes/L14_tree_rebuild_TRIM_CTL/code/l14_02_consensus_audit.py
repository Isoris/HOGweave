"""L14 step 02 (2026-11-29): recover and audit the build-2 consensus trees (C-type lectin GFC003 = c_type_lectin_domain; TRIM16-like GFC007 as a side check).
Sources (read only):
  ML tree   F:/data/manuscript_ready/_gene_functional/_status_2026-10-31/family_trees_rerun/families/<slug>/<slug>.treefile (labels SH-aLRT/UFBoot)
  .iqtree   same folder (ML Newick under 'Tree in newick format:', consensus Newick under 'Consensus tree in newick format:', likelihoods, RF)
  .contree  ../RESULTS/galaxy_build2_download/<slug>.consensus_tree.nwk (downloaded 2026-11-29 by l14_01 from the Galaxy history)
  splits    ../RESULTS/galaxy_build2_download/<slug>.splits.splits.nex (bootstrap split frequencies, %)
Outputs (../RESULTS): CTL_build2_consensus_2026-11-29.contree (copy of the recovered consensus), CTL_ML_vs_consensus_splits_2026-11-29.tsv,
  consensus_audit_2026-11-29.json (numbers quoted in CTL_consensus_recovery_2026-11-29.md).
usage: python l14_02_consensus_audit.py"""
import os, re, json, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from l14_lib import parse_newick, splits, leaves, parse_support, md5

B2 = "F:/data/manuscript_ready/_gene_functional/_status_2026-10-31/family_trees_rerun/families"
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "RESULTS"); DL = os.path.join(RES, "galaxy_build2_download")
GAR, MAC = "Clarias_gariepinus", "Clarias_macrocephalus"


def iqtree_text(p):
    L = open(p, encoding="utf-8").read().splitlines(); r = {}
    for i, l in enumerate(L):
        if l.startswith("Tree in newick format:"):
            r["ml_newick"] = next(x for x in L[i + 1:] if x.strip())
        if l.startswith("Consensus tree in newick format:"):
            r["con_newick"] = next(x for x in L[i + 1:] if x.strip())
        if l.startswith("Log-likelihood of the tree:"):
            r["lnL_ml"] = l.split(":")[1].strip()
        if l.startswith("Log-likelihood of consensus tree:"):
            r["lnL_con"] = l.split(":")[1].strip()
        if l.startswith("Robinson-Foulds distance between ML tree and consensus tree:"):
            r["RF_reported"] = int(l.split(":")[1])
        if l.startswith("Best-fit model according to BIC:"):
            r["model"] = l.split(":")[1].strip()
        if "Consensus tree has higher likelihood" in l:
            r["note"] = l.strip()
        if l.startswith("Branches with support"):
            r["consensus_rule"] = l.strip()
    return r


def read_splits_nex(p, A):
    L = open(p, encoding="utf-8").read().splitlines(); tax = {}; freq = {}; inmat = False; ref = min(A)
    for l in L:
        m = re.match(r"^\[(\d+)\]\s+'(.*)'$", l.strip())
        if m:
            tax[int(m.group(1))] = m.group(2); continue
        if l.strip().upper() == "MATRIX":
            inmat = True; continue
        if inmat:
            if l.strip().startswith(";"):
                break
            m = re.match(r"^\s*([0-9.]+)\s+([0-9 ]+),?\s*$", l)
            if not m:
                continue
            side = frozenset(tax[int(x)] for x in m.group(2).split())
            if len(side) < 2 or len(side) > len(A) - 2:
                continue
            key = side if ref not in side else A - side
            freq[key] = float(m.group(1))
    return freq, tax


def sp(name):
    return name.split("|")[0]


def audit(slug, tag, write_tsv):
    d = f"{B2}/{slug}"; it = iqtree_text(f"{d}/{slug}.iqtree")
    ml_file = open(f"{d}/{slug}.treefile", encoding="utf-8").read().strip()
    con_dl_path = os.path.join(DL, f"{slug}.consensus_tree.nwk"); con_dl = open(con_dl_path, encoding="utf-8").read().strip()
    ml = parse_newick(ml_file); con = parse_newick(con_dl); con_txt = parse_newick(it["con_newick"]); ml_txt = parse_newick(it["ml_newick"])
    Sml, A = splits(ml); Scon, Ac = splits(con); Sct, Act = splits(con_txt); Smt, Amt = splits(ml_txt)
    freq, tax = read_splits_nex(os.path.join(DL, f"{slug}.splits.splits.nex"), A)
    r = {"slug": slug, "model": it.get("model"), "lnL_ml_reported": it.get("lnL_ml"), "lnL_consensus_reported": it.get("lnL_con"),
         "RF_reported": it.get("RF_reported"), "note": it.get("note"), "consensus_rule": it.get("consensus_rule"),
         "ml_treefile_md5": md5(f"{d}/{slug}.treefile"), "contree_download_md5": md5(con_dl_path),
         "n_leaves_ml": len(A), "n_leaves_contree": len(Ac), "n_leaves_contree_in_iqtree_text": len(Act),
         "leafsets_identical_ml_vs_contree": A == Ac, "leafsets_identical_contree_vs_iqtree_text": Ac == Act,
         "contree_download_string_equal_iqtree_text": con_dl == it["con_newick"].strip(),
         "contree_download_same_splits_as_iqtree_text": set(Scon) == set(Sct),
         "ml_treefile_same_splits_as_iqtree_text": set(Sml) == set(Smt),
         "gar_leaves": sum(sp(x) == GAR for x in A), "mac_leaves": sum(sp(x) == MAC for x in A),
         "nontrivial_splits_ml": len(Sml), "nontrivial_splits_contree": len(Scon),
         "splits_nex_taxa": len(tax), "splits_nex_nontrivial_splits": len(freq)}
    only_ml = [k for k in Sml if k not in Scon]; only_con = [k for k in Scon if k not in Sml]
    r["ml_only_splits"] = len(only_ml); r["contree_only_splits"] = len(only_con); r["RF_computed"] = len(only_ml) + len(only_con)
    # contree: count polytomies (resolution)
    r["contree_internal_nodes_with_gt2_children_excl_root"] = sum(1 for x in [n for n in _internal(con) if n is not con] if len(x.children) > 2)
    rows = []
    for which, keys in (("ML_only", only_ml), ("consensus_only", only_con)):
        for k in keys:
            side = k if len(k) <= len(A) / 2 else A - k
            sh, uf = parse_support(Sml.get(k)) if which == "ML_only" else (None, None)
            _, cuf = parse_support(Scon.get(k)) if which == "consensus_only" else (None, None)
            rows.append(dict(family=tag, split_in=which, smaller_side_n=len(side), smaller_side_gar=sum(sp(x) == GAR for x in side),
                             smaller_side_mac=sum(sp(x) == MAC for x in side), species_in_smaller_side=len({sp(x) for x in side}),
                             ml_sh_alrt=sh if sh is not None else "", ml_ufboot=uf if uf is not None else "",
                             consensus_support=cuf if cuf is not None else "", bootstrap_split_frequency_pct=freq.get(k, 0.0),
                             smaller_side_leaves=";".join(sorted(side))))
    rows.sort(key=lambda z: (z["split_in"], z["smaller_side_n"]))
    mlrows = [x for x in rows if x["split_in"] == "ML_only"]
    r["ml_only_ufboot_values"] = sorted(x["ml_ufboot"] for x in mlrows if x["ml_ufboot"] != "")
    r["ml_only_sh_values"] = sorted(x["ml_sh_alrt"] for x in mlrows if x["ml_sh_alrt"] != "")
    r["ml_only_with_sh80_and_uf95"] = sum(1 for x in mlrows if x["ml_sh_alrt"] != "" and x["ml_sh_alrt"] >= 80 and x["ml_ufboot"] >= 95)
    r["ml_only_max_ufboot"] = max(r["ml_only_ufboot_values"]) if r["ml_only_ufboot_values"] else None
    cr = [x for x in rows if x["split_in"] == "consensus_only"]
    r["consensus_only_support_values"] = sorted(x["consensus_support"] for x in cr if x["consensus_support"] != "")
    r["consensus_only_max_support"] = max(r["consensus_only_support_values"]) if r["consensus_only_support_values"] else None
    r["differing_splits_touching_gar_or_mac"] = sum(1 for x in rows if x["smaller_side_gar"] or x["smaller_side_mac"])
    # ML splits passing 80/95 overall, and whether all of them are in the consensus
    hc = [k for k, v in Sml.items() if (lambda a: a[0] is not None and a[0] >= 80 and a[1] >= 95)(parse_support(v))]
    r["ml_splits_sh80_uf95"] = len(hc); r["ml_splits_sh80_uf95_absent_from_consensus"] = sum(1 for k in hc if k not in Scon)
    if write_tsv:
        cols = list(rows[0].keys()) if rows else []
        with open(os.path.join(RES, "CTL_ML_vs_consensus_splits_2026-11-29.tsv"), "w", encoding="utf-8", newline="\n") as f:
            f.write("\t".join(cols) + "\n")
            for x in rows:
                f.write("\t".join(str(x[c]) for c in cols) + "\n")
        shutil.copyfile(con_dl_path, os.path.join(RES, "CTL_build2_consensus_2026-11-29.contree"))
        r["contree_copy"] = os.path.abspath(os.path.join(RES, "CTL_build2_consensus_2026-11-29.contree"))
    return r


def _internal(root):
    out = []; st = [root]
    while st:
        x = st.pop()
        if x.children:
            out.append(x); st.extend(x.children)
    return out


rep = {"CTL": audit("c_type_lectin_domain", "C-type lectin GFC003 build 2", True),
       "TRIM": audit("ubiquitin_protein_ligase_trim16_like", "TRIM16-like GFC007 build 2", False)}
json.dump(rep, open(os.path.join(RES, "consensus_audit_2026-11-29.json"), "w"), indent=1)
for k, v in rep.items():
    print(k, json.dumps({a: b for a, b in v.items() if not isinstance(b, list)}, indent=1))
    print(k, "ML-only UFBoot:", v["ml_only_ufboot_values"]); print(k, "ML-only SH:", v["ml_only_sh_values"]); print(k, "consensus-only support:", v["consensus_only_support_values"])
