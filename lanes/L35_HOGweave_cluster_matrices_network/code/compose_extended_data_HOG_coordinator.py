"""[NEW: Extended Data Fig. HOG] composed by the coordinator (Fable) from two figures of the run of record:
A = HOGweave workflow with the counts of the run; B = the same TRIM16-like copies grouped by orthogroup and by tree group.
Usage: python -B -X utf8 compose_extended_data_HOG_coordinator.py [dpi]   (page 7.2 in wide; the two source PNGs are rendered at 600 dpi first)
The C-type lectin layer figure is kept as a separate Supplementary figure (at half width its labels would be about 3 pt)."""
import sys, os
from PIL import Image, ImageDraw, ImageFont

DPI = int(sys.argv[1]) if len(sys.argv) > 1 else 600
RUN = "RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01"
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "..", "RESULTS", "FIGURE_by_coordinator", "matrices_network_" + RUN)
A = os.path.join(D, f"FIGURE_workflow_real_counts_{RUN}.png"); B = os.path.join(D, f"FIGURE_layers_orthogroup_to_tree_group_TRIM_{RUN}.png")
Image.MAX_IMAGE_PIXELS = None
W = int(7.2 * DPI); pad = int(0.10 * DPI); wa = int(6.5 * DPI); wb = int(5.35 * DPI)
def fit(path, w):
    im = Image.open(path).convert("RGB"); return im.resize((w, round(im.height * w / im.width)), Image.LANCZOS)
a = fit(A, wa); b = fit(B, wb)
H = pad + a.height + pad + b.height + pad
page = Image.new("RGB", (W, H), "white"); xa = (W - wa) // 2 + int(0.2 * DPI); xb = (W - wb) // 2 + int(0.2 * DPI)
page.paste(a, (xa, pad)); page.paste(b, (xb, pad + a.height + pad))
d = ImageDraw.Draw(page); f = ImageFont.truetype("arialbd.ttf", int(11 / 72 * DPI))
d.text((int(0.06 * DPI), pad), "A", fill="black", font=f); d.text((int(0.06 * DPI), pad + a.height + pad), "B", fill="black", font=f)
out = os.path.join(D, f"EXTENDED_DATA_FIG_HOG_composed_{RUN}")
page.save(out + ".png", dpi=(DPI, DPI)); page.save(out + ".pdf", resolution=DPI)
print(out + ".png", page.size, f"{W / DPI:.2f} x {H / DPI:.2f} in")
prev = page.resize((1300, round(H * 1300 / W)), Image.LANCZOS); prev.save(out + "_preview.png")
