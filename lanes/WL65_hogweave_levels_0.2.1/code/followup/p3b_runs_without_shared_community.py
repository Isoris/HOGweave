"""Phase 3 addition (fix 7 of the phases 3-6 verify, 2026-12-07): the Louvain runs in which no community holds copies of both orthogroups.
    python -B -X utf8 p3b_runs_without_shared_community.py <P3 folder>
Reads P3_community_runs_all_settings (one row per run) and writes one row per setting (k x threshold factor x resolution, 5 seeds each).
No community detection is run here. Communities are a description of the network at one setting, never evidence of orthology."""
import collections, os, sys
import p1_tree_evidence as P1


def summarise(runs):
    g = collections.OrderedDict()
    for r in runs:
        g.setdefault((r["k"], r["threshold_factor"], r["resolution"]), []).append(r)
    out = []
    for (k, f, res), x in g.items():
        no = [r for r in x if int(r["n_communities_with_copies_of_both"]) == 0]
        out.append(dict(k=k, threshold_factor=f, resolution=res, n_runs=len(x), n_edges=x[0]["n_edges"], n_runs_without_a_community_holding_both_orthogroups=len(no),
                        largest_share_of_OG0000412_copies_in_one_community__max_over_those_runs=max((float(r["largest_share_of_OG0000412_copies_in_one_community"]) for r in no), default="not applicable"),
                        largest_share_of_OG0000177_copies_in_one_community__max_over_those_runs=max((float(r["largest_share_of_OG0000177_copies_in_one_community"]) for r in no), default="not applicable")))
    return out


if __name__ == "__main__":
    d = sys.argv[1]; src = os.path.join(d, "P3_community_runs_all_settings_2026-12-07.tsv"); runs = P1.rd(src); rows = summarise(runs)
    n = sum(r["n_runs_without_a_community_holding_both_orthogroups"] for r in rows)
    H = ["source: " + src, f"{n} of {len(runs)} runs have no community holding copies of both OG0000412 and OG0000177. One row per setting (5 seeds).",
         "Reading: where the largest share of each orthogroup in one community is small, the network at that setting is fragmented into many small communities (few edges pass the threshold); "
         "the two orthogroups are then not in two blocks, they are each spread over many communities. A run without a shared community is therefore not by itself a separation of the two orthogroups."]
    P1.wr(os.path.join(d, "P3_runs_without_a_community_holding_both_orthogroups_2026-12-07.tsv"), rows, H)
    print(n, "of", len(runs)); [print(r["k"], r["threshold_factor"], r["resolution"], r["n_edges"], r["n_runs_without_a_community_holding_both_orthogroups"], r["largest_share_of_OG0000412_copies_in_one_community__max_over_those_runs"], r["largest_share_of_OG0000177_copies_in_one_community__max_over_those_runs"]) for r in rows if r["n_runs_without_a_community_holding_both_orthogroups"]]
