"""Redraw the two supplementary figures (sensitivity, controls) of finished runs without the gallery.
    python -B tools\\redraw_small_figures.py DIR [DIR ...]"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from gfcarch import figures as G          # noqa: E402

for d in sys.argv[1:]:
    ctx = G.Ctx(d)
    fd = os.path.join(d, "figures")
    G.fig_sensitivity(ctx, os.path.join(fd, "FigS_cluster_architecture_sensitivity_2026-11-30"))
    G.fig_controls(d, os.path.join(fd, "FigS_cluster_architecture_controls_2026-11-30"))
