import calendar
from itertools import combinations

import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.transforms import blended_transform_factory
from scipy.stats import gaussian_kde

# -----------------------------
# INPUT
# -----------------------------

OVERLAP_FILE = "shared_vOTUs_per_month_year_exclusive_fraction.tsv"
CATEGORY_FILE = "category_counts_per_timepoint.tsv"
CHANGE_EFF_FILE = "abundance_change_EFF.tsv"
CHANGE_US_FILE = "abundance_change_US.tsv"
SAMPLING_FILE = "Supplementary_Table_1.xlsx"
HYDROLOGY_FILE = "Supplementary_Table_15.xlsx"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_PREFIX = "fig4_final"

# -----------------------------
# PARAMETERS
# -----------------------------

MM = 1 / 25.4
PAGE_W = 180 * MM

A_W, H_AB = 95 * MM, 82 * MM
A_MARGIN = dict(left=0.95, right=0.04, top=0.44, bottom=0.40)
A_MATRIX_H = 15.8 * MM
KEY_BASE = 3.64 * MM

B_X = 97 * MM
B_W = 168 * MM + 0.12 - B_X
B_MARGIN = dict(left=0.55, right=0.12, top=0.28, bottom=0.80, gap=0.26, ylabel_x=0.14)

D_X = 10.16 * MM
D_W = 169.79 * MM
D_TOP = H_AB - 3.39 * MM + 7.1 * MM - 3.9 * MM
D_LEFT, D_RIGHT = 0.55, 0.47
D_H = dict(top=0.12, title=0.20, flow=0.86, month=0.26, nlabel=0.10, dens=0.88, xlabel=0.36, legend=0.50)
D_BLOCK = sum(D_H[k] for k in ("title", "flow", "month", "nlabel", "dens", "xlabel"))
PAGE_H = D_TOP + D_H["top"] + 2 * D_BLOCK + D_H["legend"]

LOCATIONS = ["US", "DS1", "DS2", "EFF"]
LOCATION_COLOR = {"US": "#1F77B4", "DS1": "#8FD175", "DS2": "#2E7D32", "EFF": "#E6A817"}
KEY_ENTRIES = [("Upstream (US)", "US"), ("Downstream 1 (DS1)", "DS1"), ("Downstream 2 (DS2)", "DS2"),
               ("Effluent (EFF)", "EFF")]
SECTION_TITLE = {1: "Unique to\none location", 2: "Shared within\nthe river", 3: "Shared with the effluent"}
BOX_FILL, BOX_EDGE, JITTER_COLOR, HOLLOW_EDGE, CONNECTOR_COLOR = "#D9D9D9", "#444444", "#666666", "#BBBBBB", "#333333"

CATEGORIES = ["persisting", "recurring", "disappearing"]
CATEGORY_COLOR = {"persisting": "#9EBCDA", "recurring": "#80306C", "disappearing": "#A9A9A9"}
MONTH_SEQUENCE = [
    ("2023_april", "Apr 23"), ("2023_may", "May 23"), ("2023_june", "Jun 23"),
    ("2023_august", "Aug 23"), ("2023_september", "Sep 23"), ("2023_october", "Oct 23"),
    ("2024_may", "May 24"), ("2024_june", "Jun 24"), ("2024_july", "Jul 24"),
    ("2024_august", "Aug 24"), ("2024_october", "Oct 24"),
]

YEARS = {
    2023: ["2023-04", "2023-05", "2023-06", "2023-08", "2023-09", "2023-10"],
    2024: ["2024-05", "2024-06", "2024-07", "2024-08", "2024-09", "2024-10"],
}
C_US, C_EFF = "#1F77B4", "#E6A817"
C_US_TEXT, C_EFF_TEXT, C_EFF_BOX = "#1F77B4", "#B87F00", "#C48A00"
C_FLOW, C_NOTE, C_RAIN, C_MEAN = "#222222", "#8A8A8A", "#B8B8B8", "#888888"
FS, FS_SMALL = 6.5, 5.5
BREAK_WIDTH = 4.0
GRID = np.linspace(-8, 8, 500)
DENSITY_YMAX = 0.78
DENSITY_LINE_TOP = 0.74

BASE_RC = {"font.family": "DejaVu Sans", "pdf.fonttype": 42, "font.size": FS, "axes.linewidth": 0.6}
FLOW_RC = {"xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.0, "ytick.major.size": 2.0,
           "xtick.major.pad": 1.5, "ytick.major.pad": 1.5}

# -----------------------------
# FUNCTIONS
# -----------------------------

def rect(x, top, w, h):
    return [x / PAGE_W, 1 - (top + h) / PAGE_H, w / PAGE_W, h / PAGE_H]


def fx(x):
    return x / PAGE_W


def fy(top):
    return 1 - top / PAGE_H


def build_combinations():
    combos = []
    for size in range(1, len(LOCATIONS) + 1):
        for members in combinations(LOCATIONS, size):
            block = 1 if size == 1 else 3 if "EFF" in members else 2
            combos.append({"key": "+".join(sorted(members)), "members": set(members), "block": block})
    return combos


def load_overlap(path):
    df = pd.read_csv(path, sep="\t")
    missing = df[(df["n_locations_in_combo"] == 1) & (df["union_vOTUs"] == 0)]
    missing = set(zip(missing["month_year"], missing["combination"]))
    combos = build_combinations()
    df = df[df["combination"].isin({c["key"] for c in combos})]
    unobserved = df.apply(lambda r: any((r["month_year"], m) in missing for m in r["combination"].split("+")), axis=1)
    df = df[~unobserved]
    medians = df.groupby("combination")["fraction_vOTUs"].median()
    for c in combos:
        c["median"] = medians.get(c["key"], np.nan)
        c["values"] = df.loc[df["combination"] == c["key"], "fraction_vOTUs"].values
    combos.sort(key=lambda c: (c["block"], -c["median"]))
    return combos


def draw_box_panel(ax, combos):
    rng = np.random.default_rng(0)
    positions = np.arange(len(combos))
    bp = ax.boxplot([c["values"] for c in combos], positions=positions, widths=0.5, patch_artist=True,
                    showfliers=False, zorder=3)
    for patch in bp["boxes"]:
        patch.set_facecolor(BOX_FILL)
        patch.set_edgecolor(BOX_EDGE)
        patch.set_linewidth(0.5)
    for element in ("whiskers", "caps"):
        for line in bp[element]:
            line.set_color(BOX_EDGE)
            line.set_linewidth(0.5)
    for line in bp["medians"]:
        line.set_color("black")
        line.set_linewidth(0.8)
    for i, c in enumerate(combos):
        if len(c["values"]) == 0:
            continue
        jitter = rng.uniform(-0.13, 0.13, size=len(c["values"]))
        ax.scatter(np.full(len(c["values"]), i) + jitter, c["values"], s=2.6, color=JITTER_COLOR, alpha=0.75,
                   linewidths=0, zorder=4)
    ax.set_xlim(-0.6, len(combos) - 0.4)
    ax.set_ylabel("Fraction of unique and\nshared vOTUs", fontsize=6.5, labelpad=2)
    ax.set_xticks([])
    ax.grid(axis="y", color="#EDEDED", linewidth=0.6, zorder=0)
    for spine in ax.spines.values():
        spine.set_linewidth(0.6)
        spine.set_color("black")


def draw_dot_matrix(ax, combos):
    row_y = {loc: len(LOCATIONS) - 1 - i for i, loc in enumerate(LOCATIONS)}
    for i, c in enumerate(combos):
        ys = [row_y[loc] for loc in LOCATIONS if loc in c["members"]]
        if len(ys) > 1:
            ax.plot([i, i], [min(ys), max(ys)], color=CONNECTOR_COLOR, linewidth=0.6, zorder=4)
        for loc in LOCATIONS:
            if loc in c["members"]:
                ax.scatter(i, row_y[loc], s=26, color=LOCATION_COLOR[loc], edgecolors="none", zorder=5)
            else:
                ax.scatter(i, row_y[loc], s=17, facecolors="white", edgecolors=HOLLOW_EDGE, linewidths=0.5, zorder=3)
    ax.set_xlim(-0.6, len(combos) - 0.4)
    ax.set_ylim(-0.7, len(LOCATIONS) - 0.3)
    ax.set_yticks([row_y[loc] for loc in LOCATIONS])
    ax.set_yticklabels(LOCATIONS, fontsize=6.2, fontweight="bold", color="black")
    ax.set_xticks([])
    for spine in ax.spines.values():
        spine.set_linewidth(0.6)
        spine.set_color("black")
    ax.tick_params(axis="y", length=0)


def draw_block_dividers(axes, combos):
    for i in range(1, len(combos)):
        if combos[i]["block"] != combos[i - 1]["block"]:
            for ax in axes:
                ax.axvline(i - 0.5, color="#999999", linewidth=0.6, linestyle="--", zorder=1)


def draw_section_banners(ax, combos):
    transform = blended_transform_factory(ax.transData, ax.transAxes)
    for block in (1, 2, 3):
        idx = [i for i, c in enumerate(combos) if c["block"] == block]
        x0, x1 = min(idx) - 0.4, max(idx) + 0.4
        ax.plot([x0, x1], [1.025, 1.025], color="#444444", linewidth=0.6, transform=transform, clip_on=False)
        for xe in (x0, x1):
            ax.plot([xe, xe], [1.025, 1.005], color="#444444", linewidth=0.6, transform=transform, clip_on=False)
        ax.text((x0 + x1) / 2, 1.045, SECTION_TITLE[block], transform=transform, ha="center", va="bottom",
                fontsize=5.8, fontweight="bold", color="#222222", linespacing=1.1)


def draw_location_key(fig):
    m = A_MARGIN
    axes_w = A_W - m["left"] - m["right"]
    available = min(axes_w + 14 * MM, A_W - 0.04 - 6 * MM)
    renderer = fig.canvas.get_renderer()
    font_size = 6.0
    for _ in range(2):
        probes = [fig.text(0, 0, label, fontsize=font_size) for label, _ in KEY_ENTRIES]
        widths = [p.get_window_extent(renderer).width / fig.dpi for p in probes]
        for p in probes:
            p.remove()
        dot, pad, gap = 0.85 * font_size / 72, 0.8 * MM, 2.8 * MM
        total = sum(dot + pad + w for w in widths) + gap * (len(KEY_ENTRIES) - 1)
        if total <= available:
            break
        font_size *= available / total
    x = m["left"] + axes_w - total
    dot = 0.85 * font_size / 72
    baseline = H_AB - KEY_BASE
    center = baseline - 0.365 * font_size / 72
    for (label, loc), w in zip(KEY_ENTRIES, widths):
        fig.add_artist(Line2D([fx(x + dot / 2)], [fy(center)], marker="o", markersize=dot * 72,
                              markerfacecolor=LOCATION_COLOR[loc], markeredgecolor="none",
                              transform=fig.transFigure, linestyle="none"))
        fig.text(fx(x + dot + pad), fy(baseline), label, ha="left", va="baseline", fontsize=font_size)
        x += dot + pad + w + gap


def draw_overlap_panel(fig, combos):
    m = A_MARGIN
    matrix_h = A_MATRIX_H
    box_h = H_AB - m["top"] - m["bottom"] - matrix_h
    grid = fig.add_gridspec(2, 1, left=fx(m["left"]), right=fx(A_W - m["right"]), top=fy(m["top"]),
                            bottom=fy(H_AB - m["bottom"]), height_ratios=(box_h, matrix_h), hspace=0.03)
    ax_box = fig.add_subplot(grid[0])
    ax_matrix = fig.add_subplot(grid[1], sharex=ax_box)
    draw_box_panel(ax_box, combos)
    draw_dot_matrix(ax_matrix, combos)
    draw_block_dividers((ax_box, ax_matrix), combos)
    draw_section_banners(ax_box, combos)
    ax_box.tick_params(labelbottom=False)
    draw_location_key(fig)


def percentage_matrix(counts, origin):
    pivot = counts[counts["origin"] == origin].pivot_table(index="timepoint", columns="zero_category",
                                                           values="pct_of_timepoint")
    matrix = np.array([[pivot.loc[tp].get(cat, 0.0) for cat in CATEGORIES] for tp, _ in MONTH_SEQUENCE])
    assert np.allclose(matrix.sum(axis=1), 100), f"{origin}: percentages do not add up to 100"
    return matrix


def draw_category_panel(fig, counts):
    m = B_MARGIN
    plot_w = B_W - m["left"] - m["right"]
    plot_h = (H_AB - m["top"] - m["gap"] - m["bottom"]) / 2
    x = np.arange(len(MONTH_SEQUENCE))
    ax_us = fig.add_axes(rect(B_X + m["left"], m["top"], plot_w, plot_h))
    ax_eff = fig.add_axes(rect(B_X + m["left"], m["top"] + plot_h + m["gap"], plot_w, plot_h), sharex=ax_us)
    for ax, origin, name in ((ax_us, "US", "Upstream"), (ax_eff, "EFF", "Effluent")):
        matrix = percentage_matrix(counts, origin)
        bottoms = np.zeros(len(x))
        for j, category in enumerate(CATEGORIES):
            ax.bar(x, matrix[:, j], bottom=bottoms, width=0.65, color=CATEGORY_COLOR[category], zorder=3)
            bottoms += matrix[:, j]
        ax.set_ylim(0, 100)
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.tick_params(axis="y", labelsize=6, length=2, pad=1.5)
        ax.tick_params(axis="x", length=2, pad=1.5)
        for spine in ax.spines.values():
            spine.set_linewidth(0.6)
            spine.set_zorder(10)
        ax.set_title(name, loc="left", fontsize=7, fontweight="bold", pad=2.5)
    ax_us.tick_params(labelbottom=False)
    ax_eff.set_xticks(x)
    ax_eff.set_xticklabels([label for _, label in MONTH_SEQUENCE], fontsize=6, rotation=45, ha="right",
                           rotation_mode="anchor")
    fig.text(fx(B_X + m["ylabel_x"]), fy(m["top"] + plot_h + m["gap"] / 2), "Percentage of vOTUs per category",
             rotation=90, va="center", ha="center", fontsize=6.5)

    handles = [plt.Rectangle((0, 0), 1, 1, fc=CATEGORY_COLOR[c], ec="none", label=c.capitalize()) for c in CATEGORIES]
    center_x = fx(B_X + m["left"] + plot_w / 2)
    tile_bottom = 1 - H_AB / PAGE_H
    legend = fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(center_x, tile_bottom), ncol=3,
                        frameon=False, handlelength=1.1, handleheight=1.0, columnspacing=1.4, fontsize=6.5,
                        borderaxespad=0.0)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    first = legend.get_texts()[0]
    descent = renderer.get_text_width_height_descent(first.get_text(), first.get_fontproperties(), False)[2]
    baseline = (first.get_window_extent(renderer).y0 + descent) / fig.dpi - tile_bottom * PAGE_H
    legend.set_bbox_to_anchor((center_x, tile_bottom + (KEY_BASE - baseline) / PAGE_H), transform=fig.transFigure)


def month_length(year, month):
    return calendar.monthrange(year, month)[1]


def month_layout(year):
    starts, x, previous = {}, 0.0, None
    for tp in YEARS[year]:
        month = int(tp[-2:])
        if previous is not None and month != previous + 1:
            x += BREAK_WIDTH
        starts[month] = x
        x += month_length(year, month)
        previous = month
    return starts, x


def density(values):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if len(values) < 5:
        return None
    return gaussian_kde(values)(GRID)


def timepoint_to_month(timepoint):
    year, month = timepoint.split("_")
    return f"{year}-{list(calendar.month_name).index(month.capitalize()):02d}"


def draw_year(fig, year, top, data):
    flow, rain, river_day, eff_day, mean_flow, eff, us = data
    axes_w = D_W - D_LEFT - D_RIGHT
    starts, total = month_layout(year)
    inch_per_day = axes_w / total
    months = [int(tp[-2:]) for tp in YEARS[year]]

    xs, flow_values, rain_values = [], [], []
    for month in months:
        for day in range(1, month_length(year, month) + 1):
            date = pd.Timestamp(year, month, day)
            xs.append(starts[month] + day - 0.5)
            flow_values.append(flow[date])
            rain_values.append(float(rain.get(date, 0.0)))
    xs, flow_values, rain_values = np.array(xs), np.array(flow_values), np.array(rain_values)

    def xpos(date):
        return starts[date.month] + date.day - 0.5

    flow_top = top + D_H["title"]
    ax_f = fig.add_axes(rect(D_X + D_LEFT, flow_top, axes_w, D_H["flow"]))
    ax_f.set_yscale("log")
    ax_f.set_ylim(0.5, 300)
    ax_f.set_xlim(0, total)
    ax_r = ax_f.twinx()
    ax_r.bar(xs, rain_values, width=0.85, color=C_RAIN, linewidth=0, zorder=1)
    ax_r.set_ylim(0, 100)
    ax_r.set_xlim(0, total)
    ax_r.set_yticks([0, 50, 100])
    ax_r.tick_params(axis="y", labelsize=FS_SMALL)
    for spine in ax_r.spines.values():
        spine.set_visible(False)
    ax_f.set_zorder(2)
    ax_r.set_zorder(1)
    ax_f.patch.set_visible(False)

    start = 0
    for k in range(1, len(xs) + 1):
        if k == len(xs) or xs[k] - xs[k - 1] > 1.5:
            ax_f.plot(xs[start:k], flow_values[start:k], color=C_FLOW, lw=0.8, zorder=3, solid_joinstyle="round")
            start = k

    ax_f.set_yticks([1, 3, 10, 30, 100, 300])
    ax_f.set_yticklabels(["1", "3", "10", "30", "100", "300"])
    ax_f.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax_f.tick_params(axis="y", labelsize=FS_SMALL)
    position = ax_f.get_position()
    middle = (position.y0 + position.y1) / 2
    fig.text(fx(D_X + 0.13), middle, "Log flow (m³/s)", rotation=90, ha="center", va="center", fontsize=FS)
    fig.text(fx(D_X + D_LEFT + axes_w + 0.34), middle, "Rain (mm in 24h)", rotation=90, ha="center", va="center",
             fontsize=FS)
    ax_f.set_axisbelow(True)

    ax_f.set_xticks(sorted({starts[m] for m in months} | {total}))
    ax_f.set_xticklabels([])
    ax_f.tick_params(axis="x", length=2.5)
    for month in months:
        ax_f.text(starts[month] + month_length(year, month) / 2, -0.05, calendar.month_abbr[month],
                  transform=ax_f.get_xaxis_transform(), ha="center", va="top", fontsize=FS, fontweight="bold")

    for a, b in zip(months[:-1], months[1:]):
        if b != a + 1:
            g0, g1 = starts[a] + month_length(year, a), starts[b]
            ax_f.axvspan(g0, g1, ymin=-0.02, ymax=0.985, color="white", zorder=8, lw=0, clip_on=False)
            ax_f.text((g0 + g1) / 2, 0.5, "Jul excluded" if year == 2023 else "Excluded",
                      transform=ax_f.get_xaxis_transform(), rotation=90, ha="center", va="center",
                      fontsize=FS_SMALL - 1, color=C_NOTE, style="italic", zorder=9)
            for xx in (g0, g1):
                ax_f.plot([xx - 0.9, xx + 0.9], [-0.035, 0.035], transform=ax_f.get_xaxis_transform(),
                          color="black", lw=0.6, clip_on=False, zorder=9)

    ax_f.axhline(mean_flow, color=C_MEAN, lw=0.7, ls=(0, (4, 3)), zorder=1.5)
    renderer = fig.canvas.get_renderer()
    px_per_pt = fig.dpi / 72.0
    axes_box = ax_f.get_window_extent(renderer)
    curve = []
    for k in range(len(xs) - 1):
        if xs[k + 1] - xs[k] > 1.5:
            continue
        for t in np.linspace(0, 1, 6)[:-1]:
            curve.append((xs[k] + t * (xs[k + 1] - xs[k]), flow_values[k] + t * (flow_values[k + 1] - flow_values[k])))
    curve_px = ax_f.transData.transform(np.array(curve))
    occupied = []

    def box_size(text):
        probe = ax_f.text(0, 1, text, fontsize=FS, fontweight="bold")
        extent = probe.get_window_extent(renderer)
        probe.remove()
        return extent.width + 1.6 * px_per_pt, extent.height + 1.6 * px_per_pt

    def collides(box, ignore_curve):
        x0, y0, x1, y1 = box
        pad = 2.5 * px_per_pt
        on_curve = ((curve_px[:, 0] > x0 - pad) & (curve_px[:, 0] < x1 + pad) &
                    (curve_px[:, 1] > y0 - pad) & (curve_px[:, 1] < y1 + pad)).any()
        for ox0, oy0, ox1, oy1 in occupied:
            if x0 < ox1 + pad and x1 > ox0 - pad and y0 < oy1 + pad and y1 > oy0 - pad:
                return True
        return on_curve and not ignore_curve

    def flow_label(x, f, side, colour):
        text = f"{f:.1f}"
        high = f > mean_flow
        w, h = box_size(text)
        ax_px, ay_px = ax_f.transData.transform((x, f))
        dx_pt = {-1: -2.0, 1: 2.0, 0: 0.0}[side]
        candidates = [(0.0, dy) for dy in np.arange(7, 80, 2.0)]
        if side:
            candidates += sorted(((dx, dy) for dx in np.arange(6, 60, 6.0) for dy in np.arange(3, 80, 2.0)),
                                 key=lambda c: c[1] + 0.6 * c[0])
        best = None
        for extra_dx, dy_pt in candidates:
            anchor = ax_px + (dx_pt + side * extra_dx) * px_per_pt
            x0 = anchor - w if side < 0 else (anchor if side > 0 else anchor - w / 2)
            y0 = ay_px + dy_pt * px_per_pt
            box = (x0, y0, x0 + w, y0 + h)
            if box[3] > axes_box.y1 + 2 or x0 < axes_box.x0 or box[2] > axes_box.x1:
                continue
            if not collides(box, ignore_curve=not high):
                best = (dy_pt, box, dx_pt + side * extra_dx)
                break
        if best is None:
            x0 = ax_px + dx_pt * px_per_pt
            x0 = x0 - w if side < 0 else (x0 if side > 0 else x0 - w / 2)
            y0 = ay_px + 7.0 * px_per_pt
            best = (7.0, (x0, y0, x0 + w, y0 + h), dx_pt)
        dy_pt, box, dx_pt = best
        occupied.append(box)
        text_colour = C_US_TEXT if colour == C_US else (C_EFF_TEXT if colour == C_EFF_BOX else "#444444")
        label = ax_f.annotate(text, xy=(x, f), xytext=(dx_pt, dy_pt), textcoords="offset points",
                              ha={-1: "right", 1: "left", 0: "center"}[side], va="bottom", fontsize=FS + 0.5,
                              fontweight="bold" if high else "normal", color=text_colour, zorder=6,
                              annotation_clip=False,
                              arrowprops=dict(arrowstyle="-", color=colour, lw=0.7,
                                              relpos={-1: (1, 0), 1: (0, 0), 0: (0.5, 0)}[side],
                                              shrinkA=0, shrinkB=0))
        label.set_path_effects([pe.withStroke(linewidth=2.4, foreground="white")])

    for month in months:
        tp = f"{year}-{month:02d}"
        d_river, d_eff = river_day[tp], eff_day[tp]
        x_river, x_eff = xpos(d_river), xpos(d_eff)
        f_river, f_eff = flow[d_river], flow[d_eff]
        same = d_river == d_eff
        ax_f.vlines(x_river, 0.5, f_river, color=C_US, lw=0.9, zorder=2.5)
        ax_f.vlines(x_eff, 0.5, f_eff, color=C_EFF, lw=0.9, zorder=2.5, linestyles=(0, (2, 2)) if same else "solid")
        ax_f.plot([x_river], [f_river], "o", ms=4.6, color=C_US, mec="white", mew=0.5, zorder=4, clip_on=False)
        if same:
            ax_f.plot([x_eff], [f_eff], "o", ms=2.3, color=C_EFF, mec="none", zorder=4.1, clip_on=False)
            flow_label(x_river, f_river, 0, "#555555")
        else:
            ax_f.plot([x_eff], [f_eff], "o", ms=4.6, color=C_EFF, mec="white", mew=0.5, zorder=4, clip_on=False)
            flow_label(x_river, f_river, -1, C_US)
            flow_label(x_eff, f_eff, 1, C_EFF_BOX)

    ax_f.text(0, 1.04, str(year), transform=ax_f.transAxes, ha="left", va="bottom", fontsize=9, fontweight="bold")

    dens_top = flow_top + D_H["flow"] + D_H["month"] + D_H["nlabel"]
    first = True
    for month in months:
        tp = f"{year}-{month:02d}"
        start_day, n_days = starts[month], month_length(year, month)
        ax = fig.add_axes(rect(D_X + D_LEFT + (start_day + 1.5) * inch_per_day, dens_top,
                               (n_days - 3.0) * inch_per_day, D_H["dens"]))
        e = eff.loc[eff["tp"] == tp, "log2FC_DS2"]
        u = us.loc[us["tp"] == tp, "log2FC_DS2"]
        for values, colour, z in ((e, C_EFF, 2), (u, C_US, 3)):
            dens = density(values)
            if dens is None:
                continue
            ax.fill_between(GRID, dens, color=colour, alpha=0.38, lw=0, zorder=z)
            ax.plot(GRID, dens, color=colour, lw=1.0, zorder=z + 0.1)
        ax.axvline(-1, ymax=DENSITY_LINE_TOP, color="black", lw=0.7, ls=":", zorder=5)
        ax.axvline(0, ymax=DENSITY_LINE_TOP, color="#555555", lw=0.7, ls=(0, (3, 2)), zorder=5)
        ax.set_xlim(-8, 8)
        ax.set_ylim(0, DENSITY_YMAX)
        ax.set_xticks([-6, 0, 6])
        ax.set_yticks([0, 0.2, 0.4, 0.6])
        ax.tick_params(labelsize=FS_SMALL + 0.5)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
        counts = f"n(EFF) = {len(e):,}\n" + (f"n(US) = {len(u):,}" if len(u) else "n(US) = n/a")
        ax.text(0.99, 0.99, counts, transform=ax.transAxes, ha="right", va="top", fontsize=5, color="black",
                linespacing=1.25)
        if first:
            ax.set_yticklabels(["0", "0.2", "0.4", "0.6"])
            first = False
        else:
            ax.set_yticklabels([])

    fig.text(fx(D_X + D_LEFT + axes_w / 2), fy(dens_top + D_H["dens"] + D_H["xlabel"] - 0.04),
             "Log$_2$ fold change in abundance between origin and DS2", ha="center", va="bottom", fontsize=FS)
    fig.text(fx(D_X + 0.13), fy(dens_top + D_H["dens"] / 2), "Kernel density", rotation=90, ha="center",
             va="center", fontsize=FS)


def draw_flow_legends(fig, mean_flow):
    axes_w = D_W - D_LEFT - D_RIGHT
    center = fx(D_X + D_LEFT + axes_w / 2)
    top = PAGE_H - D_H["legend"] + 0.02
    flow_handles = [
        Line2D([], [], color=C_FLOW, lw=0.9, label="Daily flow"),
        Line2D([], [], color=C_US, lw=1.0, label="River sampling day"),
        Line2D([], [], color=C_EFF, lw=1.0, label="Effluent sampling day"),
        Line2D([], [], color=C_MEAN, lw=0.8, ls=(0, (4, 3)), label=f"Average sampling day flow ({mean_flow:.1f} m³/s)"),
        Patch(fc=C_RAIN, ec="none", label="Rain (mm in 24h)"),
    ]
    density_handles = [
        Patch(fc=mpl.colors.to_rgba(C_EFF, 0.38), ec=C_EFF, lw=0.9, label="Effluent (EFF)"),
        Patch(fc=mpl.colors.to_rgba(C_US, 0.38), ec=C_US, lw=0.9, label="Upstream (US)"),
        Line2D([], [], color="black", lw=0.8, ls=":", label="2-fold decrease"),
        Line2D([], [], color="#555555", lw=0.8, ls=(0, (3, 2)), label="No change (0)"),
    ]
    style = dict(loc="upper center", frameon=False, fontsize=FS - 0.5, handlelength=1.8, columnspacing=1.3,
                 handletextpad=0.5, borderpad=0.2)
    first = fig.legend(handles=flow_handles, ncol=5, bbox_to_anchor=(center, fy(top)), **style)
    fig.add_artist(first)
    fig.legend(handles=density_handles, ncol=4, bbox_to_anchor=(center, fy(top + 0.2)), **style)


def load_flow_data():
    hydrology = pd.read_excel(HYDROLOGY_FILE, sheet_name="Suppl.Table_15a")
    hydrology["sampling_date"] = pd.to_datetime(hydrology["sampling_date"])
    hydrology = hydrology.set_index("sampling_date")
    flow = hydrology["flow_rate_Vir_[m3/s]"]
    rain = hydrology["precipitation_24h_[mm]"]

    sampling = pd.read_excel(SAMPLING_FILE)
    sampling["sampling_date"] = pd.to_datetime(sampling["sampling_date"])
    sampling["tp"] = sampling["sampling_date"].dt.strftime("%Y-%m")
    river_day = sampling[sampling["location_id"].isin(["US", "DS1", "DS2"])].groupby("tp")["sampling_date"].min()
    eff_day = sampling[sampling["location_id"] == "EFF"].groupby("tp")["sampling_date"].min()

    sampling_days = [d for year in YEARS for tp in YEARS[year] for d in (river_day[tp], eff_day[tp])]
    mean_flow = float(np.mean([flow[d] for d in sampling_days]))
    return flow, rain, river_day, eff_day, mean_flow


# -----------------------------
# MAIN
# -----------------------------

def main():
    combos = load_overlap(OVERLAP_FILE)
    counts = pd.read_csv(CATEGORY_FILE, sep="\t")
    eff = pd.read_csv(CHANGE_EFF_FILE, sep="\t", usecols=["timepoint", "log2FC_DS2"])
    us = pd.read_csv(CHANGE_US_FILE, sep="\t", usecols=["timepoint", "log2FC_DS2"])
    eff["tp"] = eff["timepoint"].map(timepoint_to_month)
    us["tp"] = us["timepoint"].map(timepoint_to_month)
    flow, rain, river_day, eff_day, mean_flow = load_flow_data()

    plt.rcParams.update(BASE_RC)
    fig = plt.figure(figsize=(PAGE_W, PAGE_H))
    draw_overlap_panel(fig, combos)
    draw_category_panel(fig, counts)
    with plt.rc_context(FLOW_RC):
        data = (flow, rain, river_day, eff_day, mean_flow, eff, us)
        draw_year(fig, 2023, D_TOP + D_H["top"], data)
        draw_year(fig, 2024, D_TOP + D_H["top"] + D_BLOCK, data)
        draw_flow_legends(fig, mean_flow)

    for letter, x, top in (("a", 0.0, 0.0), ("b", B_X, 0.0), ("c", 0.0, D_TOP)):
        fig.text(fx(x), fy(top), letter, ha="left", va="top", fontsize=11, fontweight="bold")

    fig.savefig(f"{OUTPUT_PREFIX}.png", dpi=300)
    fig.savefig(f"{OUTPUT_PREFIX}.pdf")


if __name__ == "__main__":
    main()