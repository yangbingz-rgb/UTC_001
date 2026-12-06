# -*- coding: utf-8 -*-
"""
Extended Data Fig. 5, split over two pages (option A).

Page 1 : a-f
Page 2 : g-j ("Extended Data Fig. 5 (continued)")

Same production rules as Figure 5: 180 mm page width, one uniform type size,
panel letters added once at assembly time. Each row is fitted to the content
width; small panels are enlarged to fill their row (max 1.6x) so that their
labels stay legible, larger rows are reduced.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
import matplotlib.image as mpimg

sys.stdout.reconfigure(encoding="utf-8")

HERE = os.path.dirname(os.path.abspath(__file__))
PAN = os.path.join(HERE, "panels")
DPI = 600

CONTENT_W = 6.90
GAP_X = 0.10
GAP_Y = 0.13
LM = 0.20
TOP = 0.10
FOOT = 0.34
S_MIN, S_MAX = 0.40, 1.60

PAGES = {
    "page1": [
        [("a", "a_stemness_state"), ("b", "b_pseudotime")],
        [("c", "c_dc_velocity"),    ("d", "d_gdt")],
        [("e", "e_circle_C"),       ("",  "e_circle_LC")],
        [("f", "f_chord_MIF"),      ("",  "f_chord_SPP1")],
    ],
    "page2": [
        [("g", "g_cellchat"),       ("h", "h_dot_allDC")],
        [("",  "h_dot_cDC1"),       ("j", "j_model")],
        [("i", "i_dc_modules")],
    ],
}

NOTE1 = ("N, non-treatment \u00b7 C, CAR-T alone \u00b7 LC, LACO-Stim-CAR-T.  "
         "a, CD8+ T-cell stemness-exhaustion axis and state composition.  "
         "b, Monocle3 pseudotime density of CD8+ T cells (n = 2,416).  "
         "c, DC RNA velocity (n = 4,528) and per-cell velocity confidence.  "
         "d, gdT cells (n = 207) by leiden cluster and by treatment arm.  "
         "e, CellChat interaction counts for the C and LC arms.  "
         "f, MIF and SPP1 signalling chords in the LC arm.")
NOTE2 = ("Extended Data Fig. 5 (continued).  "
         "g, composition-matched CellChat pathway strength (log scale) and "
         "per-cell log2CPM changes in the macrophage compartment "
         "(* q < 0.05, Benjamini-Hochberg).  "
         "h, dendritic-cell module gene dot plots from the MC38 CD40 reference "
         "atlas (all DC, n = 1,206; cDC1, n = 220).  "
         "i, DC module scores by arm; labels from two-sided Wilcoxon tests.  "
         "j, causal model of the two decoupled arms.")


def load(stem):
    p = os.path.join(PAN, stem + ".png")
    if not os.path.exists(p):
        raise SystemExit("missing panel: " + p)
    img = mpimg.imread(p)
    return img, img.shape[1] / DPI, img.shape[0] / DPI


def build(tag, rows_spec, note):
    rows = []
    for row in rows_spec:
        items = []
        for letter, stem in row:
            img, w, h = load(stem)
            items.append(dict(letter=letter, img=img, w=w, h=h))
        nat = sum(it["w"] for it in items) + GAP_X * (len(items) - 1)
        s = max(S_MIN, min(S_MAX, CONTENT_W / nat))
        for it in items:
            it["w"] *= s; it["h"] *= s
        rows.append((items, s, nat))

    content_h = sum(max(it["h"] for it in items) for items, _, _ in rows) \
        + GAP_Y * (len(rows) - 1)
    PAGE_W = LM + CONTENT_W
    PAGE_H = TOP + content_h + FOOT
    print("%s: %.2f x %.2f in = %.0f x %.0f mm"
          % (tag, PAGE_W, PAGE_H, PAGE_W * 25.4, PAGE_H * 25.4))
    for items, s, nat in rows:
        print("   row %.2f in -> scale %.3f  [%s]"
              % (nat, s, ",".join(it["letter"] or "-" for it in items)))

    fig = plt.figure(figsize=(PAGE_W, PAGE_H), dpi=DPI)
    fig.patch.set_facecolor("white")
    lf = FontProperties(family="DejaVu Sans", weight="bold", size=13)
    ff = FontProperties(family="DejaVu Sans", size=7)

    def fx(x): return x / PAGE_W
    def fy(y): return 1.0 - y / PAGE_H

    y = TOP
    for items, s, nat in rows:
        row_h = max(it["h"] for it in items)
        x = LM
        for it in items:
            top = y + (row_h - it["h"]) / 2.0
            ax = fig.add_axes([fx(x), fy(top + it["h"]),
                               it["w"] / PAGE_W, it["h"] / PAGE_H])
            ax.imshow(it["img"], aspect="equal", interpolation="lanczos")
            ax.set_axis_off()
            if it["letter"]:
                fig.text(fx(x - 0.055), fy(top + 0.015), it["letter"],
                         fontproperties=lf, ha="right", va="top", color="black")
            x += it["w"] + GAP_X * s
        y += row_h + GAP_Y

    fig.text(fx(LM - 0.14), fy(PAGE_H - FOOT + 0.14), note,
             fontproperties=ff, ha="left", va="top", color="#222222")

    for ext in ("png", "pdf"):
        out = os.path.join(HERE, "EDFig5_%s.%s" % (tag, ext))
        fig.savefig(out, dpi=DPI, facecolor="white")
    plt.close(fig)
    print("   wrote EDFig5_%s.png/.pdf" % tag)
    return PAGE_W, PAGE_H


build("page1", PAGES["page1"], NOTE1)
build("page2", PAGES["page2"], NOTE2)
print("done")
