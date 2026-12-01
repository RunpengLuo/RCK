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
    left = max(min(b[0] for b in boxes), outer_pad + 0.008)
    right = min(max(b[2] for b in boxes), 1 - outer_pad - 0.008)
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


TOPO = os.path.join(HERE, "..", "bench_IW_allele", "topology_plots", "compare_ce")


def _structure_panels(fig, rect, main, fs=6, legend=True):
    """Structure vs S: rows J_seg / J_adj (blind), one column per class, inside rect (figure fraction)."""
    x0, y0, w, h = rect
    Ss = {c: sorted(main[main["class"] == c].S.unique()) for c in CLASSES}
    widths = [len(Ss[c]) + 0.6 for c in CLASSES]
    gs = fig.add_gridspec(2, 3, left=x0, right=x0 + w, bottom=y0, top=y0 + h, width_ratios=widths,
                          hspace=0.28, wspace=0.12)
    off = {m: (k - 1) * 0.12 for k, m in enumerate(mf.METHODS)}
    axes = []
    for r, (col, lab) in enumerate([("blind_jseg_best_mean", "$J_{\\mathrm{seg}}$"),
                                    ("blind_jadj_best_mean", "$J_{\\mathrm{adj}}$")]):
        for k, c in enumerate(CLASSES):
            ax = fig.add_subplot(gs[r, k])
            axes.append(ax)
            for m in mf.METHODS:
                d = main[(main.m == m) & (main["class"] == c)]
                g = d.groupby("S")[col].mean().reindex(Ss[c])
                xs = np.arange(len(Ss[c])) + off[m]
                ax.scatter(np.concatenate([[x] * int((d.S == s).sum()) for x, s in zip(xs, Ss[c])]),
                           np.concatenate([d[d.S == s][col].values for s in Ss[c]]),
                           s=4, color=mf.COLOR[m], alpha=0.45, linewidths=0, zorder=2)
                ax.plot(xs, g.values, color=mf.COLOR[m], marker="o", markersize=3, lw=1.2,
                        markeredgecolor="white", markeredgewidth=0.5, zorder=3, label=mf.LABEL[m])
            ax.set_xticks(range(len(Ss[c])))
            ax.set_xticklabels([str(int(s)) for s in Ss[c]] if r == 1 else [], fontsize=fs)
            ax.set_xlim(-0.55, len(Ss[c]) - 0.45)
            ax.set_ylim(-0.03, 1.05)
            ax.set_yticks([0, 0.5, 1])
            ax.tick_params(labelsize=fs, length=2, pad=1)
            if k == 0:
                ax.set_ylabel(lab, fontsize=fs + 1, labelpad=1)
            else:
                ax.set_yticklabels([])
            if r == 0:
                ax.set_title(mf.CLASS_LABEL[c], fontsize=fs + 1, pad=2, color=mf.INK)
            if r == 1 and k == 1:
                ax.set_xlabel("species per case ($S$)", fontsize=fs, labelpad=1)
    if legend:
        axes[0].legend(loc="lower left", frameon=False, fontsize=fs - 0.5, handlelength=1.2, borderaxespad=0.1,
                       handletextpad=0.3, labelspacing=0.2)
    return axes


def fig_5_2():
    """(a) structure vs S; (b) nested topology s15001 (cluster render); (c) phased vs blind J_seg;
    (d) missed + false species, absolute vs within phase blocks. a, c, d use the topology's white space."""
    _, main, _ = mf.load(os.path.join(HERE, "combined_table.tsv"), "walks_dropped")
    main = mcf.as_classes(main)
    rck = main[main.m == "rck_mc"].copy()
    img = plt.imread(os.path.join(TOPO, "hard_S2_s15001", "topology_compare_ce_2col_walks_dropped.png"))
    ih, iw = img.shape[:2]

    W, scale, top_m, bot_m = 6.5, 0.8, 0.22, 0.08
    tw, th = 6.5 * scale, 8.5 * scale
    H = th + top_m + bot_m
    fig = plt.figure(figsize=(W, H))
    L = W - tw - 0.06                                   # topology left edge (in)
    fx = lambda x: x / W
    fy = lambda y: y / H
    ax_b = fig.add_axes([fx(L), fy(bot_m), fx(tw), fy(th)])
    ax_b.imshow(img, interpolation="lanczos")
    ax_b.axis("off")
    # white space below the RCK MC column, measured on the image (pixels -> inches): the left
    # column ends at row 1401, the right column starts at x = 1016, the legend spans x 487-1523 and
    # rows 2400-2531
    px = lambda x: L + x / iw * tw
    py = lambda y: bot_m + (1 - y / ih) * th
    free_r, free_top, free_bot, leg_l = px(940), py(1418), py(2392), px(470)
    strip_r = L - 0.06
    g = 0.04
    split = free_bot + 0.92
    # (c) phased vs blind J_seg, in the left strip
    ax_c = fig.add_axes([fx(0.42), fy(H - top_m - 1.45), fx(strip_r - 0.55), fy(strip_r - 0.55) * W / H])
    ax_c.plot([0, 1], [0, 1], color=mf.MUTED, lw=0.7, ls="--", zorder=1)
    for cl in CLASSES:
        q = rck[rck["class"] == cl]
        ax_c.scatter(q.blind_jseg_best_mean, q.phased_jseg_best_mean, s=10, marker=mf.MARKER[cl],
                     color=mf.COLOR["rck_mc"], edgecolors="white", linewidths=0.4, zorder=3)
    ax_c.set_xlim(0.6, 1.02)
    ax_c.set_ylim(0.6, 1.02)
    ax_c.set_xticks([0.6, 0.8, 1.0])
    ax_c.set_yticks([0.6, 0.8, 1.0])
    ax_c.tick_params(labelsize=5.5, length=2, pad=1)
    ax_c.set_xlabel("$J_{\\mathrm{seg}}$, blind", fontsize=6, labelpad=1)
    ax_c.set_ylabel("$J_{\\mathrm{seg}}$, phased", fontsize=6, labelpad=1)
    n11 = int(((rck.blind_jseg_best_mean > 0.999) & (rck.phased_jseg_best_mean > 0.999)).sum())
    ax_c.set_title("RCK MC: {} of {}\ncases at (1, 1)".format(n11, len(rck)), fontsize=6, pad=2, color=mf.INK)

    # class legend in the strip, under (c)
    handles = [Line2D([], [], marker=mf.MARKER[cl], linestyle="", markersize=4, markerfacecolor="white",
                      markeredgecolor=mf.INK2, label=mf.CLASS_LABEL[cl]) for cl in CLASSES]
    leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(fx(0.08), fy(H - top_m - 1.95)),
                     frameon=False, fontsize=6, handletextpad=0.3, labelspacing=0.3, title="class",
                     title_fontsize=6)

    # (a) structure vs S, top of the white space
    a_bot, a_top = split + 0.36, free_top - 0.24
    axes_a = _structure_panels(fig, (fx(0.42), fy(a_bot), fx(free_r - 0.5), fy(a_top - a_bot)), main)

    # (d) missed + false species, absolute vs within blocks, bottom of the white space
    ax_d = fig.add_axes([fx(0.42), fy(free_bot + 0.27), fx(free_r - 0.5), fy(split - free_bot - 0.56)])
    rck["errors_within"] = rck.n_missed + rck.n_false
    rck["errors_absolute"] = rck.n_missed_absolute + rck.n_false_absolute
    s = rck.sort_values(["class", "S", "name"], ascending=[False, True, True])
    x = np.arange(len(s))
    for xi, a, wv in zip(x, s.errors_absolute, s.errors_within):
        if a != wv:
            ax_d.plot([xi, xi], [wv, a], color=mf.MUTED, lw=0.7, zorder=1)
    ax_d.scatter(x, s.errors_absolute, s=8, facecolors="white", edgecolors=mf.COLOR["rck_mc"], linewidths=0.8,
                 zorder=3, label="absolute A/B")
    ax_d.scatter(x, s.errors_within, s=8, color=mf.COLOR["rck_mc"], edgecolors="white", linewidths=0.3, zorder=4,
                 label="within phase blocks")
    groups = list(zip(s["class"], s.S))
    centers, names = [], []
    for grp in dict.fromkeys(groups):
        idx = [i for i, hh in enumerate(groups) if hh == grp]
        centers.append(np.mean(idx))
        names.append("{}\n{}".format({"simple": "disc.", "hard": "nest.", "sibling": "sib."}[grp[0]], int(grp[1])))
        if idx[0] > 0:
            ax_d.axvline(idx[0] - 0.5, color=mf.GRID, lw=0.8, zorder=0)
    ax_d.set_xticks(centers)
    ax_d.set_xticklabels(names, fontsize=5)
    ax_d.tick_params(axis="x", length=0, pad=1)
    ax_d.tick_params(axis="y", labelsize=5.5, length=2, pad=1)
    ax_d.set_yticks([0, 3, 6])
    ax_d.grid(axis="x", visible=False)
    ax_d.set_ylabel("missed +\nfalse", fontsize=6, labelpad=1)
    ax_d.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, frameon=False, fontsize=5.5, borderaxespad=0.1,
                handletextpad=0.2, columnspacing=0.8)

    # letters
    lt = dict(fontsize=10, fontweight="bold", color=mf.INK, ha="left", va="top")
    t_a = fig.text(fx(0.1), fy(free_top - 0.04), "a", **lt)
    t_b = fig.text(fx(L + 0.03), fy(H - 0.04), "b", **lt)
    t_c = fig.text(fx(0.1), fy(H - 0.04), "c", **lt)
    t_d = fig.text(fx(0.1), fy(split - 0.04), "d", **lt)

    # boxes: c-strip, a, d, the L-shaped b, and the outer frame
    from matplotlib.patches import Rectangle, Polygon
    ec = dict(fill=False, lw=0.8, ec=mf.MUTED, zorder=10, transform=fig.transFigure)
    R = lambda x0, y0, x1, y1: fig.add_artist(Rectangle((fx(x0), fy(y0)), fx(x1 - x0), fy(y1 - y0), **ec))
    R(g, free_top + g / 2, strip_r, H - g)                    # c
    R(g, split + g / 2, free_r + g / 2, free_top - g / 2)      # a
    R(g, free_bot + g / 2, free_r + g / 2, split - g / 2)      # d
    fig.add_artist(Polygon([(fx(strip_r + g), fy(H - g)), (fx(W - g), fy(H - g)), (fx(W - g), fy(bot_m - 0.02)),
                            (fx(leg_l), fy(bot_m - 0.02)), (fx(leg_l), fy(free_bot)),
                            (fx(free_r + g), fy(free_bot)), (fx(free_r + g), fy(free_top + g / 2)),
                            (fx(strip_r + g), fy(free_top + g / 2))], closed=True, **ec))   # b
    fig.add_artist(Rectangle((0.004, 0.004), 0.992, 0.992, transform=fig.transFigure, fill=False, lw=1.0,
                             ec=mf.INK2, zorder=10))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, "fig_5_2." + ext), dpi=300)
    plt.close(fig)


def fig_5_2_v2():
    """Figure 2 with each topology block as its own panel. Printed letters: (a) phased vs blind J_seg and
    (b) missed + false species, stacked between the topology columns; (c) truth, (d) RCK MC, (e) CoRAL,
    (f) CE (nested case s15001, cluster render); (g) structure vs S; one legend at the bottom."""
    from matplotlib.patches import Rectangle, Patch
    _, main, _ = mf.load(os.path.join(HERE, "combined_table.tsv"), "walks_dropped")
    main = mcf.as_classes(main)
    rck = main[main.m == "rck_mc"].copy()
    img = plt.imread(os.path.join(TOPO, "hard_S2_s15001", "topology_compare_ce_2col_walks_dropped.png"))
    # blocks of the 300-dpi render (rows, columns), measured from its blank rows and columns
    crops = {"b": (0, 611, 0, 975), "c": (674, 1401, 0, 975), "d": (0, 652, 980, 1950),
             "e": (715, 2394, 980, 1950)}
    s, dpi = 0.79, 300.0
    size = {k: ((x1 - x0) / dpi * s, (y1 - y0) / dpi * s) for k, (y0, y1, x0, x1) in crops.items()}

    W, H, m, gap, leg_h = 6.5, 6.78, 0.07, 0.10, 0.34
    fig = plt.figure(figsize=(W, H))
    fx = lambda x: x / W
    fy = lambda y: y / H
    top = H - m
    # right column: CoRAL above CE; left column: truth above RCK MC
    xr = W - m - size["d"][0]
    xl = m + 0.03
    pos = {"d": (xr, top - size["d"][1]), "b": (xl, top - size["b"][1])}
    pos["e"] = (xr, pos["d"][1] - gap - size["e"][1])
    pos["c"] = (xl, pos["b"][1] - gap - size["c"][1])
    for k, (y0, y1, x0, x1) in crops.items():
        ax = fig.add_axes([fx(pos[k][0]), fy(pos[k][1]), fx(size[k][0]), fy(size[k][1])])
        ax.imshow(img[y0:y1, x0:x1], interpolation="lanczos")
        ax.axis("off")
    mid_l, mid_r = xl + size["b"][0] + 0.06, xr - 0.06          # column between the two topology columns
    low_top = pos["c"][1] - gap                                   # area under the left column
    bot = m + leg_h + 0.04

    # (f) phased vs blind J_seg, top of the middle column
    fw = mid_r - mid_l - 0.42
    ax_f = fig.add_axes([fx(mid_l + 0.33), fy(top - 0.42 - fw), fx(fw), fy(fw)])
    ax_f.plot([0, 1], [0, 1], color=mf.MUTED, lw=0.7, ls="--", zorder=1)
    for cl in CLASSES:
        q = rck[rck["class"] == cl]
        ax_f.scatter(q.blind_jseg_best_mean, q.phased_jseg_best_mean, s=9, marker=mf.MARKER[cl],
                     color=mf.COLOR["rck_mc"], edgecolors="white", linewidths=0.4, zorder=3)
    ax_f.set_xlim(0.6, 1.02)
    ax_f.set_ylim(0.6, 1.02)
    ax_f.set_xticks([0.6, 0.8, 1.0])
    ax_f.set_yticks([0.6, 0.8, 1.0])
    ax_f.tick_params(labelsize=5.5, length=2, pad=1)
    ax_f.set_xlabel("$J_{\\mathrm{seg}}$, blind", fontsize=6, labelpad=1)
    ax_f.set_ylabel("$J_{\\mathrm{seg}}$, phased", fontsize=6, labelpad=1)
    n11 = int(((rck.blind_jseg_best_mean > 0.999) & (rck.phased_jseg_best_mean > 0.999)).sum())
    ax_f.set_title("RCK MC: {} of {}\ncases at (1, 1)".format(n11, len(rck)), fontsize=6, pad=2, color=mf.INK)
    f_bot = top - 0.42 - fw - 0.38

    # (g) missed + false species per case, transposed: cases down the page
    rck["errors_within"] = rck.n_missed + rck.n_false
    rck["errors_absolute"] = rck.n_missed_absolute + rck.n_false_absolute
    srt = rck.sort_values(["class", "S", "name"], ascending=[False, True, True])
    g_top, g_bot = f_bot - 0.42, low_top + 0.36
    ax_g = fig.add_axes([fx(mid_l + 0.42), fy(g_bot), fx(mid_r - mid_l - 0.52), fy(g_top - g_bot)])
    y = np.arange(len(srt))
    for yi, a, wv in zip(y, srt.errors_absolute, srt.errors_within):
        if a != wv:
            ax_g.plot([wv, a], [yi, yi], color=mf.MUTED, lw=0.7, zorder=1)
    ax_g.scatter(srt.errors_absolute, y, s=7, facecolors="white", edgecolors=mf.COLOR["rck_mc"], linewidths=0.7,
                 zorder=3, label="absolute A/B")
    ax_g.scatter(srt.errors_within, y, s=7, color=mf.COLOR["rck_mc"], edgecolors="white", linewidths=0.3,
                 zorder=4, label="within blocks")
    groups = list(zip(srt["class"], srt.S))
    centers, names = [], []
    for grp in dict.fromkeys(groups):
        idx = [i for i, hh in enumerate(groups) if hh == grp]
        centers.append(np.mean(idx))
        names.append("{} {}".format({"simple": "disc.", "hard": "nest.", "sibling": "sib."}[grp[0]], int(grp[1])))
        if idx[0] > 0:
            ax_g.axhline(idx[0] - 0.5, color=mf.GRID, lw=0.8, zorder=0)
    ax_g.set_yticks(centers)
    ax_g.set_yticklabels(names, fontsize=5)
    ax_g.invert_yaxis()
    ax_g.set_ylim(len(srt) - 0.5, -0.5)
    ax_g.tick_params(axis="y", length=0, pad=1)
    ax_g.tick_params(axis="x", labelsize=5.5, length=2, pad=1)
    ax_g.set_xticks([0, 3, 6])
    ax_g.grid(axis="y", visible=False)
    ax_g.set_xlabel("missed + false\nspecies (RCK MC)", fontsize=6, labelpad=1)
    ax_g.legend(loc="lower left", bbox_to_anchor=(-0.45, 1.0), ncol=1, frameon=False, fontsize=5.5,
                borderaxespad=0.1, handletextpad=0.2, labelspacing=0.2)

    # (a) structure vs S, the area under the left column
    a_left, a_right = xl + 0.36, mid_r - 0.02
    _structure_panels(fig, (fx(a_left), fy(bot + 0.34), fx(a_right - a_left), fy(low_top - 0.30 - bot - 0.34)), main,
                      legend=False)

    # one legend at the bottom: haplotypes, methods, classes
    hand = [Patch(color="#2a7ab9", label="haplotype A"), Patch(color=mf.COLOR["rck_mc"], label="haplotype B"),
            Patch(color="#a0a0a0", label="no allele (CoRAL, CE)")]
    hand += [Line2D([], [], color=mf.COLOR[k], lw=1.4, marker="o", markersize=3, label=mf.LABEL[k])
             for k in mf.METHODS]
    hand += [Line2D([], [], marker=mf.MARKER[cl], linestyle="", markersize=4, markerfacecolor="white",
                    markeredgecolor=mf.INK2, label=mf.CLASS_LABEL[cl]) for cl in CLASSES]
    fig.legend(handles=hand, loc="center", bbox_to_anchor=(0.5, fy(m + leg_h / 2)), ncol=9, frameon=False,
               fontsize=5.6, handlelength=1.4, handletextpad=0.35, columnspacing=0.9)

    # boxes and letters
    ec = dict(fill=False, lw=0.8, ec=mf.MUTED, zorder=10, transform=fig.transFigure)
    R = lambda x0, y0, x1, y1: fig.add_artist(Rectangle((fx(x0), fy(y0)), fx(x1 - x0), fy(y1 - y0), **ec))
    p = 0.03
    lt = dict(fontsize=10, fontweight="bold", color=mf.INK, ha="left", va="top")
    # printed letters: (a) phased vs blind, (b) errors, (c) truth, (d) RCK MC, (e) CoRAL, (f) CE, (g) structure
    shown = {"b": "c", "c": "d", "d": "e", "e": "f"}
    for k in "bcde":
        x0, y0 = pos[k]
        R(x0 - p, y0 - p, x0 + size[k][0] + p, y0 + size[k][1] + p)
        fig.text(fx(x0 + size[k][0] - 0.16), fy(y0 + size[k][1] - 0.01), shown[k], **lt)
    R(mid_l, f_bot, mid_r, top + p)                                   # phased vs blind
    fig.text(fx(mid_l + 0.04), fy(top - 0.01), "a", **lt)
    R(mid_l, low_top, mid_r, f_bot - 0.06)                            # missed + false
    fig.text(fx(mid_l + 0.04), fy(f_bot - 0.08), "b", **lt)
    R(xl - p, bot, mid_r, low_top - 0.04)                             # structure vs S
    fig.text(fx(xl + 0.01), fy(low_top - 0.06), "g", **lt)
    fig.add_artist(Rectangle((0.004, 0.004), 0.992, 0.992, transform=fig.transFigure, fill=False, lw=1.0,
                             ec=mf.INK2, zorder=10))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, "fig_5_2_v2." + ext), dpi=300)
    plt.close(fig)


def fig_5_3():
    """(a) allele-specific ecDNA CN recall and (b) phased J_adj, own haplotypes vs post-hoc phasing,
    single-allele cases (left) and cases with both alleles amplified (right); (c) true vs inferred
    ecDNA copies per allele and segment, per method."""
    maf = mcf.maf
    from matplotlib.patches import Rectangle
    a_all = pd.read_csv(os.path.join(HERE, "combined_allele_table.tsv"), sep="\t")
    a = mcf.allele_load(a_all)("walks_dropped")
    long = pd.read_csv(os.path.join(OUT, "figure_data", "fig8_allele_cn.tsv"), sep="\t")
    cols = maf.columns()
    groups = maf.GROUPS
    metrics = [("as_cn_recall_block", "allele-specific\nCN recall"), ("phased_jadj_best_mean_block", "phased $J_{\\mathrm{adj}}$")]

    fig = plt.figure(figsize=(6.5, 6.6))
    gs_ab = fig.add_gridspec(2, 2, left=0.12, right=0.965, top=0.89, bottom=0.45, hspace=0.95, wspace=0.07)
    gs_c = fig.add_gridspec(1, 3, left=0.12, right=0.965, top=0.29, bottom=0.1, wspace=0.12)
    rows_axes = [[], []]
    extra = [[], []]
    for i, (metric, ylabel) in enumerate(metrics):
        for j, (g, title) in enumerate(groups):
            ax = fig.add_subplot(gs_ab[i, j])
            rows_axes[i].append(ax)
            n = a[a.group == g]["name"].nunique()
            for x, (m, ph) in enumerate(cols):
                d = a[(a.group == g) & (a.m == m) & (a.phasing == ph)]
                xs = x + mf.jitter(len(d), seed=x)
                for cl in CLASSES:
                    sel = d["class"].values == cl
                    if ph == "native":
                        ax.scatter(xs[sel], d[metric].values[sel], s=14, marker=mf.MARKER[cl], color=mf.COLOR[m],
                                   edgecolors="white", linewidths=0.5, alpha=0.9, zorder=3)
                    else:
                        ax.scatter(xs[sel], d[metric].values[sel], s=13, marker=mf.MARKER[cl], facecolors="white",
                                   edgecolors=mf.COLOR[m], linewidths=0.8, zorder=3)
                mf.mean_bar(ax, x, d[metric].values)
            ax.set_xticks(range(len(cols)))
            ax.set_xticklabels([maf.PHASE_LABEL[ph] for _, ph in cols], fontsize=6, rotation=35, ha="right",
                               rotation_mode="anchor")
            ax.set_ylim(-0.03, 1.05)
            ax.tick_params(axis="y", labelsize=6.5)
            ax.grid(axis="x", visible=False)
            starts = {}
            for x, (m, _) in enumerate(cols):
                starts.setdefault(m, []).append(x)
            for m, xs_ in list(starts.items())[1:]:
                ax.axvline(xs_[0] - 0.5, color=mf.GRID, lw=0.8, zorder=1)
            for m, xs_ in starts.items():
                extra[i].append(ax.text(np.mean(xs_), -0.33, mf.SHORT[m], transform=ax.get_xaxis_transform(),
                                        ha="center", va="top", fontsize=6.5, color=mf.INK))
            if j == 0:
                ax.set_ylabel(ylabel, fontsize=7)
            else:
                ax.set_yticklabels([])
            ax.set_title("{} (n = {})".format(title, n), fontsize=7.5, color=mf.INK, pad=3)

    # (c) true vs inferred copies per allele and segment
    phasing_of = {"rck_mc": "native", "coral": "baf_major", "ce": "baf_major"}
    lim = max(long.truth.max(), long.inferred.max()) * 1.15
    axes_c = []
    for k, m in enumerate(mf.METHODS):
        ax = fig.add_subplot(gs_c[0, k])
        axes_c.append(ax)
        d = long[long.m == m]
        for mixed, face in ((False, mf.COLOR[m]), (True, "white")):
            s_ = d[d.mixed_base == mixed]
            ax.scatter(s_.truth, s_.inferred, s=7, facecolors=face, edgecolors=mf.COLOR[m], linewidths=0.6,
                       alpha=0.85, zorder=3 if mixed else 2)
        ax.plot([0, lim], [0, lim], color=mf.MUTED, lw=0.7, ls="--", zorder=1)
        ax.set_xscale("symlog", linthresh=2)
        ax.set_yscale("symlog", linthresh=2)
        ax.set_xlim(-0.2, lim)
        ax.set_ylim(-0.2, lim)
        for f in (ax.set_xticks, ax.set_yticks):
            f([0, 1, 10, 100])
        ax.set_xticklabels(["0", "1", "10", "100"], fontsize=6.5)
        ax.set_yticklabels(["0", "1", "10", "100"] if k == 0 else [], fontsize=6.5)
        rec = a[(a.m == m) & (a.phasing == phasing_of[m]) & (a.group == "mixed")]
        ax.set_title("{} ({})\nrecall {:.2f}, BAF error {:.2f}".format(
            mf.SHORT[m], maf.PHASE_LABEL[phasing_of[m]], rec.as_cn_recall_block.mean(), rec.baf_mae_block.mean()),
            fontsize=6.5, color=mf.INK, pad=3)
        ax.set_xlabel("true copies (allele)", fontsize=6.5)
        if k == 0:
            ax.set_ylabel("inferred copies", fontsize=7)

    # legends: (a, b) at the top; (c) under its panels
    h1 = [Line2D([], [], marker="s", linestyle="", markersize=5, color=mf.INK2, label="filled: own haplotypes"),
          Line2D([], [], marker="s", linestyle="", markersize=5, markerfacecolor="white", markeredgecolor=mf.INK2,
                 label="open: post-hoc phasing")]
    h1 += [Line2D([], [], marker=mf.MARKER[cl], linestyle="", markersize=5, markerfacecolor="white",
                  markeredgecolor=mf.INK2, label=mf.CLASS_LABEL[cl]) for cl in CLASSES]
    h1 += [Line2D([], [], color=mf.INK, lw=1.5, label="mean")]
    fig.legend(handles=h1, loc="upper center", bbox_to_anchor=(0.54, 0.99), ncol=6, frameon=False, fontsize=6.3,
               handletextpad=0.3, columnspacing=1.0)
    h2 = [Line2D([], [], marker="o", linestyle="", markersize=4, color=mf.INK2, label="one allele amplified"),
          Line2D([], [], marker="o", linestyle="", markersize=4, markerfacecolor="white", markeredgecolor=mf.INK2,
                 label="both alleles amplified"),
          Line2D([], [], color=mf.MUTED, lw=0.7, ls="--", label="y = x")]
    fig.legend(handles=h2, loc="lower center", bbox_to_anchor=(0.54, 0.012), ncol=3, frameon=False, fontsize=6.3,
               handletextpad=0.3, columnspacing=1.2)

    letters = {}
    for key, ax in (("a", rows_axes[0][0]), ("b", rows_axes[1][0]), ("c", axes_c[0])):
        letters[key] = panel_letter(fig, ax, key, dx=-0.06, dy=0.03)
    box_panels(fig, [rows_axes[0] + extra[0] + [letters["a"]], rows_axes[1] + extra[1] + [letters["b"]],
                     axes_c + [letters["c"]]])
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, "fig_5_3." + ext), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    import sys as _s
    which = _s.argv[1:] or ["fig_5_1", "fig_5_2"]
    for name in which:
        globals()[name]()
        print("wrote", os.path.join(OUT, name + ".pdf"))
