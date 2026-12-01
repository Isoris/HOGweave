"""l18_main.py (lane L18, 2026-11-30): draw every figure of the HOG evidence network for TRIM and C-type lectin.
usage: python l18_main.py [TRIM] [CTL]   (no arguments: both families). Read-only on all inputs; writes only RESULTS\\.
Outputs per family: fig1 (2 pages), fig2 (matrix pages + node-link pages), fig3, fig4 as PNG (450 dpi) + PDF + source TSV,
GALLERY_hog_network_<F>_2026-11-30.pdf, CHECKS_<F>_2026-11-30.tsv (counts and text checks)."""
import sys, os, json, time
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
from l18_common import *
from l18_fig1 import fig1_network, fig1_matrix
from l18_fig2 import seq_table, edge_sets, matrix_page, nodelink_pages, MAXN_NODELINK
from l18_fig34 import fig3_layers, fig4_schematic


def tsv(df, name):
    df.to_csv(os.path.join(OUT, name), sep="\t", index=False)


def upairs(df, ids):
    a = df.seq_a.values; b = df.seq_b.values
    ok = np.isin(a, ids) & np.isin(b, ids) & (a != b)
    return len(set(zip(np.minimum(a[ok], b[ok]), np.maximum(a[ok], b[ok]))))


def run(F):
    rc(); t0 = time.time(); d = load(F); man = d["man"]; checks = []; pages = []

    def C(fig_, item, shown, table, src):
        checks.append(dict(figure=fig_, item=item, on_figure=shown, in_table=table, equal=str(shown) == str(table), source=src))

    def T(fig_, fig):
        s, o, out = check_text(fig)
        checks.append(dict(figure=fig_, item="text: < 11 pt / overlapping pairs / outside canvas", on_figure=f"{len(s)} / {len(o)} / {len(out)}",
                           in_table="0 / 0 / 0", equal=(len(s) + len(o) + len(out)) == 0, source="; ".join(f"{a}|{b}" for a, b in o)[:300] + " " + "; ".join(out)[:200]))
    gal = PdfPages(os.path.join(OUT, f"GALLERY_hog_network_{F}_{DATE}.pdf"))
    # ---- figure 1
    fig, Tog, src, E, c = fig1_network(F, d)
    T("fig1 p1", fig); stem = f"{F}_fig1_og_network_p1_{DATE}"; save(fig, stem, gal); plt.close(fig); pages.append(stem)
    tsv(src.drop(columns=["so"]), f"{F}_fig1_og_network_nodes_source_data_{DATE}.tsv"); tsv(E, f"{F}_fig1_og_network_edges_source_data_{DATE}.tsv")
    C("fig1 p1", "orthogroup nodes", c["nodes"], man["nodes"]["orthogroups"], "manifest nodes.orthogroups")
    C("fig1 p1", "member sequences", c["member_sequences"], int(d["no"].n_sequences.astype(int).sum()), "nodes_orthogroups n_sequences sum")
    C("fig1 p1", "member sequences = sequences with an orthogroup", c["member_sequences"], int(d["ns"].orthogroup.notna().sum()), "nodes_sequences orthogroup not empty")
    C("fig1 p1", "related pairs drawn", c["rel"], man["pair_proposals"]["related_distinct"] + man["pair_proposals"]["merge"] + man["pair_proposals"]["candidate_merge"], "manifest pair_proposals")
    C("fig1 p1", "domain-level-only pairs (not drawn)", c["domain_only"], man["pair_proposals"]["domain_level_only"], "manifest pair_proposals")
    C("fig1 p1", "proposed merges", c["merge"], man["pair_proposals"]["merge"], "manifest"); C("fig1 p1", "candidate merges", c["cand"], man["pair_proposals"]["candidate_merge"], "manifest")
    C("fig1 p1", "architecture-variation flags", c["split_flags"], man["split_proposals"].get("architecture_variation", 0), "manifest split_proposals")
    C("fig1 p1", "proposed missing members", c["recovered"], int((d["mm"].state == "proposed_member").sum()), "missing_members.tsv")
    fig, cnt, ntree = fig1_matrix(F, d, Tog)
    T("fig1 p2", fig); stem = f"{F}_fig1_og_network_p2_matrix_{DATE}"; save(fig, stem, gal); plt.close(fig); pages.append(stem)
    C("fig1 p2", "pairs in matrix (all categories)", sum(v for k, v in cnt.items() if k > 0), len(d["pp"]), "orthogroup_pair_proposals.tsv rows")
    C("fig1 p2", "domain-only cells", cnt[1], man["pair_proposals"]["domain_level_only"], "manifest")
    C("fig1 p2", "subsets with a tree input (squares)", ntree, int((d["st"].tree_state == "tree_input").sum()), "subsets.tsv")
    # ---- figure 2
    S = seq_table(F, d); Ed = edge_sets(d); ids = S.seq_id.values
    fig, c2 = matrix_page(F, S, Ed, f"{FAMNAME[F]}: every sequence pair, by evidence layer",
                          f"{len(S):,} network sequences ordered by coherent subset, revised group, species.", "subset", 0.025, fam_page=True)
    T("fig2 p1", fig); stem = f"{F}_fig2_seq_network_p01_matrix_family_{DATE}"; save(fig, stem, gal); plt.close(fig); pages.append(stem)
    C("fig2 p1", "sequences", c2["n"], man["nodes"]["sequences"], "manifest nodes.sequences")
    for key, mk in (("sim", "sequence_pairs_multik"), ("dom", "sequence_pairs_domain_level_only"), ("pos", "sequence_pairs_position"), ("evo", "sequence_pairs_evolution")):
        C("fig2 p1", f"{key} pairs (unique unordered pairs of network nodes)", c2[key], upairs(Ed[key], ids), f"edge table, unique pairs (table rows: manifest {mk} = {man['edges'][mk]})")
    seqsrc = S[["seq_id", "copy_id", "species", "g", "orthogroup", "revised_group", "subset", "priority", "status", "reasons", "proposed_member"]].rename(columns={"g": "species_group"})
    seqsrc["matrix_row_family_page"] = range(len(S))
    st = d["st"]; p1 = [r.subset_id for _, r in st.iterrows() if str(r.priority).startswith("1")]
    big = [x for x in p1 if (S.subset == x).sum() > MAXN_NODELINK]; small = [x for x in p1 if x not in big]
    pg = 1; pagerows = []
    for sid in big:
        Sb = S[S.subset == sid]; pg += 1
        fig, cb = matrix_page(F, Sb, Ed, f"{FAMNAME[F]}: {disp_subset(sid)}, every sequence pair", f"{len(Sb)} sequences (Gar {int((Sb.g == 'Gar').sum())}, Mac {int((Sb.g == 'Mac').sum())}) ordered by revised group, then species.", "revised_group", 0.04)
        T(f"fig2 p{pg}", fig); stem = f"{F}_fig2_seq_network_p{pg:02d}_matrix_{sid}_{DATE}"; save(fig, stem, gal); plt.close(fig); pages.append(stem)
        nnet = int(st.loc[st.subset_id == sid, "n_sequences_network"].astype(int).iloc[0])
        C(f"fig2 p{pg}", f"{sid} sequences", cb["n"], nnet, "subsets.tsv n_sequences_network")
        pagerows.append(dict(page=pg, view="matrix", subset=sid, nodes=cb["n"], sim=cb["sim"], pos=cb["pos"], evo=cb["evo"], dom_only=cb["dom"], bin=cb["bin"]))
    nl = nodelink_pages(F, S, Ed, small)
    allxy = []
    for fig, rows, pc in nl:
        pg += 1
        T(f"fig2 p{pg}", fig); stem = f"{F}_fig2_seq_network_p{pg:02d}_nodelink_{DATE}"; save(fig, stem, gal); plt.close(fig); pages.append(stem)
        for r in rows:
            r["page"] = pg
        allxy += rows
        for sid, v in pc.items():
            nnet = int(st.loc[st.subset_id == sid, "n_sequences_network"].astype(int).iloc[0])
            C(f"fig2 p{pg}", f"{sid} nodes", v["nodes"], nnet, "subsets.tsv n_sequences_network")
            pagerows.append(dict(page=pg, view="node-link", subset=sid, nodes=v["nodes"], sim=v["sim"], pos=v["pos"], evo=v["evo"], dom_only=v["dom"],
                                 sim_leaving=v["sim_leaving"], pos_leaving=v["pos_leaving"], evo_leaving=v["evo_leaving"], dom_leaving=v["dom_leaving"]))
    xy = pd.DataFrame(allxy)
    seqsrc = seqsrc.merge(xy[["seq_id", "page", "x", "y"]] if len(xy) else pd.DataFrame(columns=["seq_id", "page", "x", "y"]), on="seq_id", how="left")
    tsv(seqsrc, f"{F}_fig2_seq_network_sequences_source_data_{DATE}.tsv")
    pr = pd.DataFrame(pagerows); pr.loc[len(pr)] = dict(page=1, view="matrix (family)", subset="all", nodes=c2["n"], sim=c2["sim"], pos=c2["pos"], evo=c2["evo"], dom_only=c2["dom"], bin=c2["bin"])
    tsv(pr.sort_values("page"), f"{F}_fig2_seq_network_pages_source_data_{DATE}.tsv")
    # ---- figure 3
    fig, src3, c3 = fig3_layers(F, d)
    T("fig3", fig); stem = f"{F}_fig3_layer_comparison_{DATE}"; save(fig, stem, gal); plt.close(fig); pages.append(stem)
    tsv(src3, f"{F}_fig3_layer_comparison_source_data_{DATE}.tsv")
    C("fig3", "universe copies (Gar + Mac with OG, revised group, N2 HOG)", c3["universe"], len(src3), "nodes_sequences + revised_layer")
    rvw = d["rv"][d["rv"].original_orthogroup.notna() & d["rv"].revised_group.notna()]
    mg = rvw[rvw.change == "merged"]
    maj = mg.groupby("revised_group").original_orthogroup.agg(lambda s: s.value_counts().sort_index().idxmax())
    minority = int((mg.original_orthogroup != mg.revised_group.map(maj)).sum())
    C("fig3", "copies changing group original -> revised (whole network, majority rule) = moved_member + merged copies outside the majority orthogroup",
      sum(v for k, v in c3["whole"].items() if k != "same"), int((rvw.change == "moved_member").sum()) + minority,
      "revised_layer.tsv change column: " + str(rvw.change.value_counts().to_dict()) + f"; minority merged {minority}")
    # ---- figure 4
    fig, src4, c4 = fig4_schematic(F, d)
    T("fig4", fig); stem = f"{F}_fig4_method_schematic_{DATE}"; save(fig, stem, gal); plt.close(fig); pages.append(stem)
    tsv(src4, f"{F}_fig4_method_schematic_source_data_{DATE}.tsv")
    gal.close()
    ch = pd.DataFrame(checks); tsv(ch, f"CHECKS_{F}_{DATE}.tsv")
    summ = dict(family=F, pages=pages, fig1=c, fig1_matrix={int(k): v for k, v in cnt.items()}, fig2_family=c2, fig2_pages=pagerows, fig3=c3, fig4=c4,
                checks_failed=ch[~ch.equal].to_dict("records"), seconds=round(time.time() - t0, 1))
    json.dump(summ, open(os.path.join(OUT, f"_summary_{F}_{DATE}.json"), "w"), indent=1, default=str)
    print(F, "pages", len(pages), "checks failed", int((~ch.equal).sum()), "seconds", summ["seconds"])
    print(ch[~ch.equal].to_string())


if __name__ == "__main__":
    for F in (sys.argv[1:] or ["TRIM", "CTL"]):
        run(F)
