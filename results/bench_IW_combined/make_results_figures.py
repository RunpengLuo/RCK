#!/usr/bin/env python
"""Combined, print-size Results figures for the IW report (CoRAL / CE with linear walks dropped).

Each function draws one multi-panel figure from tables that already exist; nothing is rerun.
Panels reuse the drawing conventions of ../bench_IW/make_figures.py (colours, class markers,
fonts) and of make_combined_figures.py (three classes: discrete, nested, sibling).

    fig_5_1  (a) ecDNA copy-number recall vs precision per case          <- fig2_cn_recall_precision
             (b) inferred vs true cell-average copies v_s per species    <- vs_summary, top row
             (c) total-variation distance of species proportions per case <- fig5_proportions, bottom

Inputs: combined_table.tsv (walks_dropped variants), figures_walks_dropped/figure_data/vs_pairs.tsv.
Writes figures_walks_dropped/fig_5_1.{pdf,png} and figure_data/fig_5_1_*.tsv.

    python make_results_figures.py
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_combined_figures as mcf  # noqa: E402  (sets the three classes on make_figures)

mf = mcf.mf
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

OUT = os.path.join(HERE, "figures_walks_dropped")
CLASSES = mcf.CLASSES


def class_of_case(name):
    return "sibling" if name.startswith("sib_") else ("hard" if name.startswith("hard_") else "simple")


def panel_letter(fig, ax, letter, dx=-0.02, dy=0.0):
    pos = ax.get_position()
    return fig.text(pos.x0 + dx, pos.y1 + dy, letter, fontsize=11, fontweight="bold", ha="right",
                    va="bottom", color=mf.INK)


def box_panels(fig, groups, pad=0.010, outer_pad=0.006, gap=0.012):
    """Box each panel group (a list of artists), all boxes sharing one width, and box the figure."""
    from matplotlib.patches import Rectangle
    from matplotlib.transforms import Bbox
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    boxes = []
    for artists in groups:
        bb = Bbox.union([a.get_window_extent(r) if hasattr(a, "get_text") else a.get_tightbbox(r)
                         for a in artists])
        (x0, y0), (x1, y1) = inv.transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
        boxes.append([x0 - pad, y0 - pad, x1 + pad, y1 + pad])
    left = min(b[0] for b in boxes)
    right = max(b[2] for b in boxes)
    for k, (x0, y0, x1, y1) in enumerate(boxes):
        if k + 1 < len(boxes):  # keep a gap to the box below
            y0 = max(y0, boxes[k + 1][3] + gap / 2)
        if k > 0:
            y1 = min(y1, boxes[k - 1][1] - gap / 2)
        fig.add_artist(Rectangle((left, y0), right - left, y1 - y0, transform=fig.transFigure,
                                 fill=False, lw=0.8, ec=mf.MUTED, zorder=10))
    fig.add_artist(Rectangle((outer_pad, outer_pad), 1 - 2 * outer_pad, 1 - 2 * outer_pad,
                             transform=fig.transFigure, fill=False, lw=1.0, ec=mf.INK2, zorder=10))

def fig_5_1():
    _, main, _ = mf.load(os.path.join(HERE, "combined_table.tsv"), "walks_dropped")
    main = mcf.as_classes(main)
    vs = pd.read_csv(os.path.join(OUT, "figure_data", "vs_pairs.tsv"), sep="\t")
    vs["class"] = vs["case"].map(class_of_case)

    fig = plt.figure(figsize=(6.5, 6.6))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.0, 1.0, 0.62], hspace=0.95, wspace=0.28,
                          left=0.12, right=0.96, top=0.86, bottom=0.075)

    # (a) CN recall vs precision
    axes_a = [fig.add_subplot(gs[0, k]) for k in range(3)]
    for k, (ax, m) in enumerate(zip(axes_a, mf.METHODS)):
        d = main[main.m == m]
        for c in CLASSES:
            s = d[d["class"] == c]
            ax.scatter(s.cn_recall, s.cn_precision, s=22, marker=mf.MARKER[c], color=mf.COLOR[m],
                       edgecolors="white", linewidths=0.6, alpha=0.9, zorder=3)
        mr, mp = d.cn_recall.mean(), d.cn_precision.mean()
        ax.scatter([mr], [mp], marker="+", s=80, color=mf.INK, linewidths=1.4, zorder=4)
        ax.set_title("{}\nmean {:.2f} / {:.2f}".format(mf.LABEL[m], mr, mp), color=mf.INK, fontsize=8)
        ax.set_xlim(0, 1.04)
        ax.set_ylim(0, 1.04)
        ax.set_aspect("equal")
        ax.set_xlabel("CN recall")
        if k == 0:
            ax.set_ylabel("CN precision")
        else:
            ax.set_yticklabels([])

    # (b) inferred vs true v_s
    m_all = vs[vs.inferred_v.notna()]
    lo = min(m_all.truth_v.min(), m_all.inferred_v.min()) / 1.3
    hi = max(m_all.truth_v.max(), m_all.inferred_v.max()) * 1.3
    axes_b = [fig.add_subplot(gs[1, k]) for k in range(3)]
    for k, (ax, m) in enumerate(zip(axes_b, mf.METHODS)):
        sub = vs[vs.method == m]
        pts = sub[sub.inferred_v.notna()]
        ax.plot([lo, hi], [lo, hi], color=mf.MUTED, lw=0.9, ls="--", zorder=1)
        for c in CLASSES:
            s = pts[pts["class"] == c]
            ax.scatter(s.truth_v, s.inferred_v, s=18, marker=mf.MARKER[c], color=mf.COLOR[m],
                       edgecolors="white", linewidths=0.5, alpha=0.9, zorder=3)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        n, missed = len(sub), int(sub.inferred_v.isna().sum())
        ax.set_title("{}\n{} / {} species matched".format(mf.LABEL[m], n - missed, n), color=mf.INK, fontsize=8)
        ax.set_xlabel("true $v_s$ (copies / cell)")
        if k == 0:
            ax.set_ylabel("inferred $v_s$")
        else:
            ax.set_yticklabels([])
            ax.yaxis.set_minor_formatter(plt.NullFormatter())

    # (c) TV per case
    ax_c = fig.add_subplot(gs[2, :])
    rows = []
    for k, m in enumerate(mf.METHODS):
        d = main[main.m == m]
        mf.dots(ax_c, k, d.proportion_tv.values, d["class"].values, mf.COLOR[m], seed=10 + k)
        v = mf.mean_bar(ax_c, k, d.proportion_tv.values)
        ax_c.text(k + 0.33, v, "mean {:.2f}".format(v), fontsize=7, color=mf.INK2, va="center")
        rows.append({"m": m, "mean_tv": v, "n": len(d)})
    ax_c.set_xticks(range(3))
    ax_c.set_xticklabels([mf.LABEL[m] for m in mf.METHODS])
    ax_c.set_xlim(-0.5, 2.9)
    ax_c.set_ylim(-0.03, 0.9)
    ax_c.set_ylabel("proportion TV\n(lower is better)")
    ax_c.grid(axis="x", visible=False)

    # shared legend
    handles = [Line2D([], [], marker=mf.MARKER[c], linestyle="", markersize=6, markerfacecolor="white",
                      markeredgecolor=mf.INK2, label=mf.CLASS_LABEL[c]) for c in CLASSES]
    handles += [Line2D([], [], marker="+", linestyle="", markersize=8, color=mf.INK, markeredgewidth=1.4,
                       label="mean (a)"),
                Line2D([], [], color=mf.MUTED, lw=0.9, ls="--", label="y = x (b)"),
                Line2D([], [], color=mf.INK, lw=1.5, label="mean (c)")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.53, 0.99), ncol=6, frameon=False,
               fontsize=7, handletextpad=0.3, columnspacing=1.0)
    letters = {}
    for ax, letter in ((axes_a[0], "a"), (axes_b[0], "b"), (ax_c, "c")):
        letters[letter] = panel_letter(fig, ax, letter, dx=-0.055, dy=0.035)
    box_panels(fig, [axes_a + [letters["a"]], axes_b + [letters["b"]], [ax_c, letters["c"]]])

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, "fig_5_1." + ext))
    plt.close(fig)
    main[["name", "class", "m", "cn_recall", "cn_precision", "proportion_tv"]].to_csv(
        os.path.join(OUT, "figure_data", "fig_5_1_ac.tsv"), sep="\t", index=False)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "figure_data", "fig_5_1_c_means.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    fig_5_1()
    print("wrote", os.path.join(OUT, "fig_5_1.pdf"))
