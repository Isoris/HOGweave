"""l18_common.py (lane L18, 2026-11-30): shared loading, style and checks for the HOG-network figures.
Read-only on every input. Species colours copied from L14 code\\l14_11_fig_tree.py (GROUP)."""
import json, gzip, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.text import Text

ROOT = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
NET = ROOT + r"\L08_copy_catalogue_hog_graph\RESULTS\og_network_TRIM_CTL_2026-11-29"
SUB = ROOT + r"\L08_copy_catalogue_hog_graph\RESULTS\tree_inputs_TRIM_CTL_2026-11-29\subsets"
STAGE2 = ROOT + r"\L14_tree_rebuild_TRIM_CTL\RESULTS\STAGE2_TREES_2026-11-29.tsv"
B4DIR = ROOT + r"\L08_copy_catalogue_hog_graph\RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29"
OUT = ROOT + r"\L18_hog_network_figures\RESULTS"
DATE = "2026-11-30"
DPI = 450
FAMNAME = {"TRIM": "TRIM", "CTL": "C-type lectin"}

# species groups: same hex values as L14 l14_11_fig_tree.py GROUP (Okabe-Ito)
SPG = [("Gar", "#0072B2", "Gar", r"Gar ($\it{C.\ gariepinus}$ haplotype)"),
       ("Mac", "#D55E00", "Mac", r"Mac ($\it{C.\ macrocephalus}$ haplotype)"),
       ("fus", "#009E73", "C. fuscus", r"$\it{C.\ fuscus}$"),
       ("apu", "#CC79A7", "Ch. apus / C. dussumieri", r"$\it{Ch.\ apus}$ / $\it{C.\ dussumieri}$"),
       ("oth", "#B0B0B0", "other species", "other catfish species")]
SPCOL = {k: c for k, c, _, _ in SPG}
SPORDER = {k: i for i, (k, _, _, _) in enumerate(SPG)}


def spgroup(species):
    return {"Clarias_gariepinus": "Gar", "Clarias_macrocephalus": "Mac", "Clarias_fuscus": "fus",
            "Channallabes_apus": "apu", "Clarias_dussumieri": "apu"}.get(species, "oth")


# evidence-layer colours (edges); chosen apart from the species fills
LAYER = {"sim": ("#8C8C8C", "k-mer similarity (multi-k, above the NEG- floor)"),
         "cov": ("#3A3A3A", "similarity with reciprocal k-mer coverage >= 0.5"),
         "dom": ("#A6761D", "shared Pfam domain class"),
         "pos": ("#E69F00", "position (same locus, pangene pair or microsynteny)"),
         "evo": ("#56B4E9", "existing evolutionary evidence (old trees, imported groups)")}


def rc():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "axes.titlesize": 12, "axes.labelsize": 11, "xtick.labelsize": 11, "ytick.labelsize": 11,
                         "legend.fontsize": 11, "axes.linewidth": 0.6})


def rd(path, **kw):
    return pd.read_csv(path, sep="\t", skiprows=1, dtype=str, **kw)


def load(F):
    d = {}
    d["man"] = json.load(open(os.path.join(NET, f"{F}_network_manifest.json")))
    d["no"] = rd(os.path.join(NET, f"{F}_nodes_orthogroups.tsv"))
    d["ns"] = rd(os.path.join(NET, f"{F}_nodes_sequences.tsv"))
    d["pp"] = rd(os.path.join(NET, f"{F}_orthogroup_pair_proposals.tsv"))
    d["sp"] = rd(os.path.join(NET, f"{F}_orthogroup_split_proposals.tsv"))
    d["mm"] = rd(os.path.join(NET, f"{F}_missing_members.tsv"))
    d["rv"] = rd(os.path.join(NET, f"{F}_revised_layer.tsv"))
    d["e_mk"] = rd(os.path.join(NET, f"{F}_edges_sequences_multik.tsv.gz"), usecols=["seq_a", "seq_b", "og_a", "og_b", "kmer_span_a", "kmer_span_b"])
    d["e_dm"] = rd(os.path.join(NET, f"{F}_edges_sequences_domain.tsv.gz"), usecols=["seq_a", "seq_b", "og_a", "og_b", "domain_level_only"])
    d["e_po"] = rd(os.path.join(NET, f"{F}_edges_sequences_position.tsv.gz"), usecols=["seq_a", "seq_b", "og_a", "og_b", "kind"])
    d["e_ev"] = rd(os.path.join(NET, f"{F}_edges_sequences_evolution.tsv"))
    d["st"] = rd(os.path.join(SUB, f"{F}_subsets.tsv"))
    d["lm"] = rd(os.path.join(SUB, f"{F}_subset_leaf_map.tsv"))
    d["red"] = rd(os.path.join(SUB, f"{F}_reduced.tsv"))
    d["nt"] = rd(os.path.join(SUB, f"{F}_not_in_any_tree.tsv"))
    d["s2"] = pd.read_csv(STAGE2, sep="\t", dtype=str)
    return d


def short_og(og):
    if not isinstance(og, str) or not og.startswith("OG"):
        return str(og)
    return "OG" + str(int(og[2:]))


def save(fig, stem, gallery=None):
    png = os.path.join(OUT, stem + ".png"); pdf = os.path.join(OUT, stem + ".pdf")
    fig.savefig(png, dpi=DPI); fig.savefig(pdf)
    if gallery is not None:
        gallery.savefig(fig)
    return png, pdf


def _poly(t, r):
    """oriented box of a text in display pixels (exact for rotation_mode='anchor'; axis-aligned box otherwise)"""
    rot = t.get_rotation() % 360
    if rot == 0 or t.get_rotation_mode() != "anchor":
        bb = Text.get_window_extent(t, r); return np.array([[bb.x0, bb.y0], [bb.x1, bb.y0], [bb.x1, bb.y1], [bb.x0, bb.y1]])
    t.set_rotation(0); bb = t.get_window_extent(r); t.set_rotation(rot)
    ax_, ay_ = t.get_transform().transform(t.get_position())
    c, s = np.cos(np.radians(rot)), np.sin(np.radians(rot))
    P = np.array([[bb.x0, bb.y0], [bb.x1, bb.y0], [bb.x1, bb.y1], [bb.x0, bb.y1]]) - [ax_, ay_]
    return P @ np.array([[c, s], [-s, c]]) + [ax_, ay_]


def _sat(P, Q, tol=1.0):
    for poly in (P, Q):
        for i in range(4):
            e = poly[(i + 1) % 4] - poly[i]; nrm = np.array([-e[1], e[0]]); nn = np.hypot(*nrm)
            if nn == 0:
                continue
            nrm = nrm / nn; a = P @ nrm; b = Q @ nrm
            if a.max() - tol <= b.min() or b.max() - tol <= a.min():
                return False
    return True


def check_text(fig, min_pt=11.0, ignore=()):
    """Return (small, overlaps, outside): texts below min_pt, overlapping text pairs (oriented boxes, 1-px tolerance),
    texts outside the canvas."""
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    W, H = fig.bbox.width, fig.bbox.height
    items = []
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text().strip() or t in ignore:
            continue
        try:
            P = _poly(t, r)
        except Exception:
            continue
        if np.ptp(P[:, 0]) <= 0:
            continue
        items.append((t, P))
    small = [(t.get_text()[:40], t.get_fontsize()) for t, P in items if t.get_fontsize() < min_pt - 1e-6]
    outside = [t.get_text()[:40] for t, P in items if P[:, 0].min() < -1 or P[:, 1].min() < -1 or P[:, 0].max() > W + 1 or P[:, 1].max() > H + 1]
    ov = []
    for i in range(len(items)):
        Pi = items[i][1]
        for j in range(i + 1, len(items)):
            Pj = items[j][1]
            if Pi[:, 0].max() < Pj[:, 0].min() or Pj[:, 0].max() < Pi[:, 0].min() or Pi[:, 1].max() < Pj[:, 1].min() or Pj[:, 1].max() < Pi[:, 1].min():
                continue
            if _sat(Pi, Pj):
                ov.append((items[i][0].get_text()[:30], items[j][0].get_text()[:30]))
    return small, ov, outside


def disp_subset(s):
    """reader words for a subset id: TRIM_S01 -> 'subset 1'; network-only groups -> 'not used for trees'"""
    import re as _re
    m = _re.match(r"^(TRIM|CTL)_S0*(\d+)$", str(s))
    if m:
        return f"subset {m.group(2)}"
    return {"network only": "not used for trees", "network-only groups": "not used for trees",
            "(none)": "not used for trees"}.get(str(s), str(s))


# case-study clusters of the manuscript Results (windows from lane L22 CANDIDATE_COMPARISON_main_facet_2026-11-30.tsv,
# TRIM_P01 = 'ubiquitin-protein ligase trim16-like' cluster, CTL_P01 = 'c-type lectin domain' cluster of main-figure panel A)
CASE = {"TRIM": ("TRIM16-like cluster", [("C_gar_LG02", 3277630, 5811113), ("C_mac_LG08", 40407203, 42224321)]),
        "CTL": ("C-type lectin cluster", [("C_gar_LG20", 16887297, 23353412), ("C_mac_LG11", 15652443, 22342101)])}
CASE_MIN = 3   # orthogroups marked when they hold >= 3 supported catalogue copies whose locus cluster overlaps a window


def case_study_ogs(F, d):
    import re as _re
    ns = d["ns"]; wins = CASE[F][1]

    def inw(l):
        m = _re.search(r"(C_(?:gar|mac)_LG\d+):(\d+)-(\d+)", str(l))
        if not m:
            return False
        c, s, e = m.group(1), int(m.group(2)), int(m.group(3))
        return any(c == wc and s <= we and e >= ws for wc, ws, we in wins)
    x = ns[ns.locus.map(inw) & (ns.membership_state == "supported") & ns.orthogroup.notna()]
    vc = x.orthogroup.value_counts()
    return vc[vc >= CASE_MIN].to_dict(), vc.to_dict()


def it(name):
    """species name in italics (mathtext) for figure text"""
    return r"$\it{" + name.replace(" ", r"\ ") + "}$"
