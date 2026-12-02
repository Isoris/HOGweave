"""L78 join of every orthogroup (OrthoFinder 17-species run; rerun memberships byte-identical to 29 Oct) to the gene-family workflow:
 - catalogue family labels + LiftOn annotation labels (L46 T4a, run OF17)
 - physical clusters per haplotype under the 500-kb rule of record (L46 T1, run OF17, rule dist_500kb): n clusters, cluster ids
 - legacy catalogue family unit (GFC id) holding the orthogroup with annotated copies per haplotype (L65 B01_groups_long, level L1)
   + the family unit's counted totals (B01_net_vs_gross: Gar_T_family / Mac_T_family) vs its annotated orthogroup totals
 - HOGweave run of record (L14 CANDIDATE_FAMILY_INPUTS: TRIM / CTL copies of the tree inputs per haplotype). Tree-group counts per
   orthogroup are NOT in the stored record (L77: orthogroup per tree group not determined) -> family-level group counts from
   B01_groups_long level L2 are given per family only.
output: RESULTS\JOIN_orthogroup_workflow_2026-12-02.tsv   (light)
"""
import os
import pandas as pd
W = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
OUT = os.path.join(W, "L78_cafe5_miniprot_declared_reasons", "RESULTS")
OG = r"D:\_WL_orthofinder_17sp_rerun_2026-12-01\galaxy_of17_v255\orthogroups2.tsv"
og = pd.read_csv(OG, sep="\t", usecols=["Orthogroup"])
J = og.rename(columns={"Orthogroup": "orthogroup"})

t4 = pd.read_csv(os.path.join(W, r"L46_orthogroup_first_cluster_universe\RESULTS\T4a_ORTHOGROUPS_with_their_labels_2026-12-01.tsv"),
                 sep="\t", comment="#")
t4 = t4[t4.orthogroup_run == "OF17"][["orthogroup", "catalogue_labels", "annotation_labels", "clusters_under"]]
J = J.merge(t4, on="orthogroup", how="left")

t1 = pd.read_csv(os.path.join(W, r"L46_orthogroup_first_cluster_universe\RESULTS\T1_OG_CLUSTERS_2026-12-01.tsv"), sep="\t", comment="#",
                 usecols=["cluster_id", "orthogroup_run", "orthogroup", "hap", "chrom", "start", "end", "rule", "n_members"])
t1 = t1[(t1.orthogroup_run == "OF17") & (t1.rule == "dist_500kb")]
for hap in ("Gar", "Mac"):
    x = t1[t1.hap == hap].copy()
    x["cid"] = x.chrom.str.replace("C_gar_", "").str.replace("C_mac_", "") + ":" + x.start.astype(str) + "-" + x.end.astype(str) + "(" + x.n_members.astype(str) + ")"
    g = x.groupby("orthogroup").agg(n=("cid", "size"), members=("n_members", "sum"), ids=("cid", lambda s: ";".join(s))).reset_index()
    g.columns = ["orthogroup", f"clusters500kb_{hap}_n", f"clusters500kb_{hap}_members", f"clusters500kb_{hap}_ids"]
    J = J.merge(g, on="orthogroup", how="left")

b = pd.read_csv(os.path.join(W, r"L65_interpretation_maps\B_families_hatchery\data\B01_groups_long.tsv"), sep="\t")
b1 = b[(b.level == "L1") & (b.group_kind == "orthogroup")].rename(columns={"group": "orthogroup", "unit": "family_unit",
                                                                            "n_Gar": "unit_og_annotated_Gar", "n_Mac": "unit_og_annotated_Mac"})
b1 = b1.groupby("orthogroup").agg(family_unit=("family_unit", lambda s: ";".join(sorted(set(s)))),
                                  unit_og_annotated_Gar=("unit_og_annotated_Gar", "max"),
                                  unit_og_annotated_Mac=("unit_og_annotated_Mac", "max")).reset_index()
J = J.merge(b1, on="orthogroup", how="left")
nv = pd.read_csv(os.path.join(W, r"L65_interpretation_maps\B_families_hatchery\data\B01_net_vs_gross_imbalance.tsv"), sep="\t")
nv = nv[nv.level.str.startswith("L1")][["unit", "label", "n_Gar", "n_Mac", "Gar_T_family", "Mac_T_family"]].rename(columns={
    "unit": "family_unit", "label": "family_unit_label", "n_Gar": "unit_annotated_in_orthogroups_Gar", "n_Mac": "unit_annotated_in_orthogroups_Mac",
    "Gar_T_family": "unit_counted_total_Gar", "Mac_T_family": "unit_counted_total_Mac"})
J = J.merge(nv.drop_duplicates("family_unit"), on="family_unit", how="left")
J["unit_counted_differs_from_annotated"] = ((J.unit_counted_total_Gar != J.unit_annotated_in_orthogroups_Gar) |
                                            (J.unit_counted_total_Mac != J.unit_annotated_in_orthogroups_Mac)) & J.family_unit.notna()

c = pd.read_csv(os.path.join(W, r"L14_tree_rebuild_TRIM_CTL\RESULTS\CANDIDATE_FAMILY_INPUTS_2026-11-29.tsv"), sep="\t", comment="#", low_memory=False)
c = c[c.og_run1_17sp.notna()].drop_duplicates(["side", "hap", "gid"])
h = c.groupby(["og_run1_17sp", "side", "hap"]).gid.nunique().unstack(["side", "hap"]).fillna(0).astype(int)
h.columns = [f"HOGweave_input_{s}_{hp}" for s, hp in h.columns]
h = h.reset_index().rename(columns={"og_run1_17sp": "orthogroup"})
J = J.merge(h, on="orthogroup", how="left")
fam_groups = b[b.level == "L2"].groupby("unit").agg(record_tree_groups=("group", "nunique")).reset_index()
J.attrs["note"] = "tree groups per orthogroup not determined"
J.to_csv(os.path.join(OUT, "JOIN_orthogroup_workflow_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
fam_groups.to_csv(os.path.join(OUT, "JOIN_HOGweave_record_tree_groups_per_family_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
print(len(J), "orthogroups;", int(J.catalogue_labels.notna().sum()), "with catalogue label;",
      int(J.clusters500kb_Gar_n.notna().sum()), "with a Gar 500-kb cluster;", int(J.clusters500kb_Mac_n.notna().sum()), "Mac;",
      int(J.filter(like="HOGweave").notna().any(axis=1).sum()), "in HOGweave inputs")
print(fam_groups.to_string())
print(J[J.orthogroup.isin(["OG0000091", "OG0000528", "OG0000010", "OG0000003"])].T.to_string())
