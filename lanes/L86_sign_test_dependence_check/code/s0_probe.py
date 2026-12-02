"""L86 s0: probe whether the disrupted / partial members (disrupted_placement_v2.tsv) have coordinates in lifton_members_final.tsv."""
import pandas as pd
SRC = "F:/data/manuscript_ready/_repetitive/analysis_array_catalogue_lifton/out"
K = "F:/data/manuscript_ready/_repetitive/analysis_k2p_method_check/work"
m = pd.read_csv(K + "/lifton_members_final.tsv", sep="\t")
P = pd.read_csv(SRC + "/disrupted_placement_v2.tsv", sep="\t"); P = P[(P.best_score >= 100) & P.hog.notna()]
print("members", len(m), "disrupted placed", len(P))
key = set(zip(m.hap, m.gid))
print("disrupted gid in members:", sum((h, g) in key for h, g in zip(P.hap, P.gid)))
print(P.head().to_string())
print(m.chrom.str[:6].value_counts().to_string())
