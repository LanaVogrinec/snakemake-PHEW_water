import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cbook import boxplot_stats
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D

# -----------------------------
# INPUT
# -----------------------------

METADATA_FILE = "sample_metadata.tsv"
CURVES_FILE = "rarefaction_total_read_depths_summary.tsv"
SLOPES_FILE = "tail_slopes_last10pct_per_iteration.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_PREFIX = "supp_fig5_final"

# -----------------------------
# PARAMETERS
# -----------------------------

LOCATIONS = ["US", "DS1", "DS2", "EFF", "INF"]
CURVE_DRAW_ORDER = ["US", "DS1", "DS2", "INF", "EFF"]
COLORS = {"US": "#1f77b4", "DS1": "#8fd175", "DS2": "#2e7d32", "EFF": "#e6a817", "INF": "#808080"}
NAMES = {"US": "Upstream", "DS1": "Downstream 1", "DS2": "Downstream 2", "EFF": "Effluent", "INF": "Influent"}
YEARS = {"2023": "W23", "2024": "W24"}

FIG_W, FIG_H = 8.27, 6.95
AX_A = (0.535, 3.997, 2.67, 2.45)
AX_B = (4.837, 3.997, 2.67, 2.45)
AX_C = (0.774, 0.713, 7.35, 2.30)
LETTERS = [("a", 0.178, 6.78), ("b", 4.30, 6.78), ("c", 0.178, 3.274)]
LEGEND_Y = 3.457

X_MAX, X_SPLIT, X_LABEL = 52, 54.0, 58.5
Y_MAX = 7.5
LABEL_MIN_GAP, LABEL_LO, LABEL_HI = 0.27, 0.1, 7.4
BOX_GAP = 1.3
PER_MILLION = 1e6

plt.rcParams.update({"pdf.fonttype": 42, "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"],
                     "mathtext.default": "regular", "font.size": 7})

# -----------------------------
# FUNCTIONS
# -----------------------------

def darker(color, factor=0.78):
    return tuple(v * factor for v in to_rgb(color))


def spread_labels(y, min_gap, lo, hi, n_iter=2000):
    y = np.array(y, float)
    order = np.argsort(y)
    ys = y[order].copy()
    for _ in range(n_iter):
        moved = False
        for i in range(len(ys) - 1):
            gap = ys[i + 1] - ys[i]
            if gap < min_gap:
                shift = (min_gap - gap) / 2
                ys[i] -= shift
                ys[i + 1] += shift
                moved = True
        ys = np.clip(ys, lo, hi)
        if not moved:
            break
    out = np.empty_like(ys)
    out[order] = ys
    return out


def draw_curves(ax, curves, year, prefix):
    sub = curves[curves["sample_id"].str.startswith(prefix)]
    ends = []
    for loc in CURVE_DRAW_ORDER:
        for sample in sub.loc[sub["location_id"] == loc, "sample_id"].unique():
            sdf = sub[sub["sample_id"] == sample].sort_values("total_depth")
            x = sdf["total_depth"].to_numpy() / 1e6
            y = sdf["richness"].to_numpy() / 1e4
            ax.plot(x, y, color=COLORS[loc], lw=0.9, zorder=2)
            ax.plot(x[-1], y[-1], "o", color=COLORS[loc], ms=2.2, zorder=3)
            ends.append((sample, loc, x[-1], y[-1]))

    label_y = spread_labels([e[3] for e in ends], LABEL_MIN_GAP, LABEL_LO, LABEL_HI)
    for (sample, loc, x_end, y_end), y_label in zip(ends, label_y):
        ax.plot([x_end + 0.5, X_SPLIT], [y_end, y_end], color="#8c8c8c", lw=0.4, ls=":", zorder=1, clip_on=False)
        ax.plot([X_SPLIT, X_LABEL - 0.6], [y_end, y_label], color="#c4c4c4", lw=0.35, zorder=1, clip_on=False)
        ax.text(X_LABEL, y_label, sample, color=darker(COLORS[loc]), fontsize=5.5, ha="left", va="center",
                clip_on=False)

    ax.set_xlim(0, X_MAX)
    ax.set_ylim(0, Y_MAX)
    ax.set_xticks(range(0, 51, 10))
    ax.set_yticks(range(0, 8))
    ax.set_title(year, fontsize=9, fontweight="bold", pad=7)
    ax.set_xlabel("Subsampling depth (million total reads)", fontsize=7)
    ax.text(0, 1.015, r"$\times$10$^{4}$", transform=ax.transAxes, ha="center", va="bottom", fontsize=7)
    ax.tick_params(labelsize=7, length=2.5, width=0.6)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)


def draw_boxes(ax, slopes, location_of):
    samples = sorted(slopes["sample_id"].unique(), key=lambda s: (LOCATIONS.index(location_of[s]), s))
    positions, groups, x = [], {}, 0.0
    for k, sample in enumerate(samples):
        loc = location_of[sample]
        if k and loc != location_of[samples[k - 1]]:
            x += BOX_GAP
        x += 1
        positions.append(x)
        groups.setdefault(loc, []).append(x)

    stats = []
    for sample in samples:
        values = slopes.loc[slopes["sample_id"] == sample, "slope"].to_numpy() * PER_MILLION
        stats.append(boxplot_stats(values, whis=1.5)[0])

    bp = ax.bxp(stats, positions=positions, widths=0.72, patch_artist=True, showfliers=True,
                flierprops=dict(marker="o", markersize=1.6, markeredgewidth=0.4), manage_ticks=False)
    for i, sample in enumerate(samples):
        color = COLORS[location_of[sample]]
        bp["boxes"][i].set(facecolor=to_rgb(color) + (0.35,), edgecolor=color, linewidth=0.7)
        for k in (2 * i, 2 * i + 1):
            bp["whiskers"][k].set(color=color, linewidth=0.6)
            bp["caps"][k].set(color=color, linewidth=0.6)
        bp["medians"][i].set(color=color, linewidth=1.3)
        bp["fliers"][i].set(markerfacecolor="white", markeredgecolor=color)

    ax.set_xticks(positions)
    ax.set_xticklabels(samples, rotation=90, fontsize=5.5)
    ax.set_xlim(positions[0] - 0.8, positions[-1] + 1.0)
    ax.set_ylim(-20, 360)
    ax.set_yticks(range(0, 351, 50))
    ax.tick_params(axis="y", labelsize=7, length=2.5, width=0.6)
    ax.tick_params(axis="x", length=1.8, width=0.5, pad=1.5)
    ax.yaxis.grid(True, color="#e3e3e3", lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.set_ylabel("Richness increase, last 10% of curve\n(vOTUs per million reads)", fontsize=7)

    transform = ax.get_xaxis_transform()
    for loc in LOCATIONS:
        x0, x1 = min(groups[loc]) - 0.4, max(groups[loc]) + 0.4
        ax.plot([x0, x1], [-0.165, -0.165], color=COLORS[loc], lw=1.5, transform=transform, clip_on=False,
                solid_capstyle="butt")
        ax.text((x0 + x1) / 2, -0.185, NAMES[loc], transform=transform, ha="center", va="top", fontsize=6.5,
                fontweight="bold", color=darker(COLORS[loc], 0.9))

# -----------------------------
# MAIN
# -----------------------------

def main():
    metadata = pd.read_csv(METADATA_FILE, sep="\t")
    location_of = dict(zip(metadata["sample_id"], metadata["location_id"]))
    curves = pd.read_csv(CURVES_FILE, sep="\t")
    curves["location_id"] = curves["sample_id"].map(location_of)
    slopes = pd.read_csv(SLOPES_FILE, sep="\t")

    fig = plt.figure(figsize=(FIG_W, FIG_H))

    def add_axes(box):
        x0, y0, w, h = box
        return fig.add_axes([x0 / FIG_W, y0 / FIG_H, w / FIG_W, h / FIG_H])

    ax_a, ax_b, ax_c = add_axes(AX_A), add_axes(AX_B), add_axes(AX_C)
    for ax, (year, prefix) in zip([ax_a, ax_b], YEARS.items()):
        draw_curves(ax, curves, year, prefix)
    ax_a.set_ylabel("Mean vOTU richness (100 iterations)", fontsize=7)
    draw_boxes(ax_c, slopes, location_of)

    for letter, x, y in LETTERS:
        fig.text(x / FIG_W, y / FIG_H, letter, fontsize=11, fontweight="bold", va="center", ha="left")
    handles = [Line2D([0], [0], color=COLORS[loc], lw=1.8, marker="o", ms=3, label=NAMES[loc])
               for loc in LOCATIONS]
    fig.legend(handles=handles, loc="center", ncol=5, frameon=False, fontsize=6.5,
               bbox_to_anchor=(0.5, LEGEND_Y / FIG_H), columnspacing=1.4, handletextpad=0.5)

    fig.savefig(f"{OUTPUT_PREFIX}.png", dpi=300)
    fig.savefig(f"{OUTPUT_PREFIX}.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()