"""L78 plot-ready locus map of the myoglobin-like copies (OG0000091) in Gar and Mac from the stored E5 gene-context tables
(LiftOn annotation v1.0 coordinates; the same frame as the panel genome FASTAs used for miniprot) + any other gene named
'myoglobin' (e.g. OG0021963). Arrays = consecutive copies with gaps <= 100 kb (stated rule) on one chromosome.
usage: python c01_myoglobin_locus_map.py   (light)
"""
import os
import pandas as pd
E5 = r"F:\data\Siluriformes_comparative_v1.0\_orthogroup_discovery_2026-10-29\E5_tandem_arrays"
OUT = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L78_cafe5_miniprot_declared_reasons\RESULTS\C_plot_ready"
os.makedirs(OUT, exist_ok=True)
rows = []
for hap in ("Gar", "Mac"):
    g = pd.read_csv(os.path.join(E5, f"genes_context_{hap}.tsv"), sep="\t")
    m = g[(g.og == "OG0000091") | g["product"].astype(str).str.contains("myoglobin", case=False)].copy()
    m["haplotype"] = hap
    rows.append(m)
M = pd.concat(rows).sort_values(["haplotype", "chrom", "start"])
arr = []; last = None; k = 0
for r in M.itertuples():
    key = (r.haplotype, r.chrom)
    if last is None or key != last[0] or r.start - last[1] > 100000:
        k += 1
    arr.append(f"{r.haplotype}_A{k}"); last = (key, r.end)
M["array_100kb"] = arr
M["strand_note"] = "strand not in the E5 table"
M["length_bp"] = M.end - M.start + 1
cols = ["haplotype", "chrom", "start", "end", "length_bp", "id", "gene", "product", "og", "array_100kb", "SD", "TE20kb", "inversion",
        "subtelomeric", "centromeric", "strand_note"]
M[cols].to_csv(os.path.join(OUT, "PLOT_myoglobin_like_locus_map_Gar_Mac_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
S = M.groupby(["haplotype", "chrom", "array_100kb"]).agg(copies=("id", "size"), OG0000091=("og", lambda x: int((x == "OG0000091").sum())),
                                                         start=("start", "min"), end=("end", "max"), inversion=("inversion", "max"),
                                                         SD=("SD", "max")).reset_index()
S["span_kb"] = (S.end - S.start) / 1000
S["spacing_kb_median"] = [M[M.array_100kb == a].start.diff().median() / 1000 for a in S.array_100kb]
S.to_csv(os.path.join(OUT, "PLOT_myoglobin_like_arrays_Gar_Mac_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
print(S.to_string())
print(M.groupby("haplotype").og.value_counts().to_string())
