"""Lane L90: pages whose inset holds a gene model that reaches beyond the inset window (the orthogroup strip and the run arrows of
such a model are drawn past the inset, up to the page edge: seen on GFC016_P01). Found from tables, not by eye:
inset windows = text of the page PDF ('inset: Cgar 1.042-1.259 Mb ...', printed to 1 kb); gene models = family-copy rows of the
page's _VALUES_SHOWN table. A page is listed when a copy of the inset's haplotype overlaps the window and starts before it or ends
after it by more than 600 bp (the rounding of the printed window).
-> RESULTS\\PAGES_inset_overflow_2026-12-02.tsv"""
import os, re, glob
import pandas as pd, pymupdf
ROOT = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02"; RES = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L90_locus_maps_and_hogweave_more_families\RESULTS"
pats = [("orthogroup layer", os.path.join(ROOT, "locus_maps_orthogroup_layer_only", "GFC*", "L90_locus_map_*_VALUES_SHOWN.tsv")), ("record", os.path.join(ROOT, "locus_maps_record", "*", "L90_locus_map_*_VALUES_SHOWN.tsv")),
        ("check run", os.path.join(ROOT, "locus_maps_checkrun", "*", "L90_locus_map_*_VALUES_SHOWN.tsv"))]
rx = re.compile(r"inset:\s*(Cgar|Cmac)\s*([\d.]+)\s*[\u2013-]\s*([\d.]+)\s*Mb"); rows = []; n = 0; n_ins = 0
for kind, pat in pats:
    for f in sorted(glob.glob(pat)):
        pdf = f.replace("_VALUES_SHOWN.tsv", ".pdf")
        if not os.path.exists(pdf):
            continue
        n += 1
        with pymupdf.open(pdf) as doc:
            txt = " ".join(doc[0].get_text().split())
        ins = rx.findall(txt)
        if not ins:
            continue
        d = pd.read_csv(f, sep="\t", comment="#", dtype=str).fillna(""); d = d[d.record == "family copy"].copy(); d["start"] = d.start.astype(int); d["end"] = d.end.astype(int)
        for hap_w, lo, hi in ins:
            n_ins += 1; h = "Gar" if hap_w == "Cgar" else "Mac"; lo = int(round(float(lo) * 1e6)); hi = int(round(float(hi) * 1e6))
            x = d[(d.haplotype == h) & (d.end > lo) & (d.start < hi)]; over = x[(x.start < lo - 600) | (x.end > hi + 600)]
            if len(over):
                rows.append(dict(kind=kind, page=str(d.page.iloc[0]), haplotype=h, inset_window=f"{lo}-{hi}", inset_kb=round((hi - lo) / 1e3, 1), n_copies_in_inset=len(x), n_reaching_beyond=len(over),
                                 longest_model_kb=round(float((over.end - over.start).max()) / 1e3, 1), largest_overshoot_kb=round(float(max((lo - over.start).max(), (over.end - hi).max())) / 1e3, 1),
                                 copies="; ".join(f"{r.id} {r.start}-{r.end}" for r in over.itertuples())[:400], pdf=pdf))
out = os.path.join(RES, "PAGES_inset_overflow_2026-12-02.tsv")
with open(out, "w", encoding="utf-8", newline="") as fh:
    fh.write(f"# Lane L90, 2 Dec 2026. Pages with a gene model reaching beyond its inset window. Scanned: {n} pages, {n_ins} insets. Rule and sources: docstring of code\\l90_find_inset_overflow.py.\n")
    pd.DataFrame(rows, columns=["kind", "page", "haplotype", "inset_window", "inset_kb", "n_copies_in_inset", "n_reaching_beyond", "longest_model_kb", "largest_overshoot_kb", "copies", "pdf"]).to_csv(fh, sep="\t", index=False)
r = pd.DataFrame(rows); print("pages scanned", n, "| insets", n_ins, "| insets with overflow", len(r), "| pages", r.page.nunique() if len(r) else 0)
if len(r):
    print(r.groupby("kind").page.nunique().to_dict()); print(r[["kind", "page", "haplotype", "inset_kb", "longest_model_kb", "largest_overshoot_kb"]].to_string())
