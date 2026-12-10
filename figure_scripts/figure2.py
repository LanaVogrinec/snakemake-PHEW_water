import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["svg.fonttype"] = "none"
matplotlib.rcParams["font.family"] = "DejaVu Sans"
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
from matplotlib.patches import Rectangle

# -----------------------------
# INPUT
# -----------------------------

RICHNESS_FILE = "vOTU_richness_Shannon_diversity.tsv"
CONSECUTIVE_FILE = "votu_consecutive_months_by_dataset_cumulative.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_PREFIX = "fig2_final"

# -----------------------------
# PARAMETERS
# -----------------------------

PAL = {"INF": "#8C8C8C", "EFF": "#E6A817", "US": "#1F77B4", "DS1": "#8FD175", "DS2": "#2E7D32"}
LEGEND_LABELS = {"EFF": "Effluent (EFF)", "US": "Upstream (US)", "DS1": "Downstream 1 (DS1)", "DS2": "Downstream 2 (DS2)"}
COLUMN_NAMES = {"effluent": "EFF", "influent": "INF"}
SITES = ["INF", "EFF", "US", "DS1", "DS2"]
SITE_LABELS = {"INF": "Influent", "EFF": "Effluent", "US": "US", "DS1": "DS1", "DS2": "DS2"}
MARKS = {
    "Shannon_H": ["*", "***", "**", "**"],
    "R4": ["**", "***", "***", "***"],
}
CAT_X = {"INF": 0, "EFF": 1, "US": 2.4, "DS1": 3.4, "DS2": 4.4}
DIV = (CAT_X["EFF"] + CAT_X["US"]) / 2
YEAR_OFFSET = 6.0

FW = 11.0
LEFT, USABLE = 0.77, 10.07
WC = USABLE - 0.95
GAP = 1.07
WP = (WC - GAP) / 2
H2, H3 = 2.8, 1.7

# -----------------------------
# FUNCTIONS
# -----------------------------

def draw_box(ax, x, values, color, w=0.5):
    q1, med, q3 = np.percentile(values, [25, 50, 75])
    iqr = q3 - q1
    lo, hi = max(values.min(), q1 - 1.5 * iqr), min(values.max(), q3 + 1.5 * iqr)
    ax.add_patch(Rectangle((x - w / 2, q1), w, q3 - q1, facecolor=color, edgecolor="none", alpha=.28, zorder=2))
    ax.add_patch(Rectangle((x - w / 2, q1), w, q3 - q1, facecolor="none", edgecolor=color, linewidth=1.6, zorder=3))
    ax.plot([x - w / 2, x + w / 2], [med, med], color=color, lw=2.2, zorder=4)
    ax.plot([x, x], [q3, hi], color=color, lw=1.1, zorder=2)
    ax.plot([x, x], [q1, lo], color=color, lw=1.1, zorder=2)


def draw_points(ax, x, sub, col, color, inf_timepoints, rng, w=0.5):
    jitter = (rng.random(len(sub)) - .5) * w * .65
    for jx, (_, row) in zip(jitter, sub.iterrows()):
        matched = (row.year, row.month) in inf_timepoints
        ax.scatter(x + jx, row[col], s=62 if matched else 46, facecolor=color, edgecolor="black", linewidth=.6,
                   marker="^" if matched else "o", zorder=5)


def bracket(ax, x1, x2, y, h, text):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], color="black", lw=.9, zorder=6)
    ax.text((x1 + x2) / 2, y + h * 1.05, text, ha="center", va="bottom", fontsize=9, zorder=7)


def banner(ax, x0, x1, text, fc="#EDEDED", y0=1.0, h=0.07):
    transform = ax.get_xaxis_transform()
    ax.add_patch(Rectangle((x0, y0), x1 - x0, h, transform=transform, facecolor=fc, edgecolor="black",
                           linewidth=0.6, clip_on=False))
    ax.text((x0 + x1) / 2, y0 + h / 2, text, transform=transform, ha="center", va="center", fontsize=10.5,
            fontweight="bold", color="#222222", clip_on=False)


def panel_diversity(ax, df, col, ylab, inf_timepoints, rng):
    for site in SITES:
        sub = df[df.location_id == site].sort_values(["year", "month"])
        draw_box(ax, CAT_X[site], sub[col].values, PAL[site])
        draw_points(ax, CAT_X[site], sub, col, PAL[site], inf_timepoints, rng)
    ax.set_xticks([CAT_X[s] for s in SITES])
    ax.set_xticklabels([SITE_LABELS[s] for s in SITES])
    ax.axvline(DIV, color="black", ls="--", lw=.8, zorder=1)
    ax.set_ylabel(ylab)
    ax.set_xlim(-0.7, 5.1)

    pairs = [(CAT_X["INF"], CAT_X["EFF"]), (CAT_X["EFF"], CAT_X["US"]),
             (CAT_X["EFF"], CAT_X["DS1"]), (CAT_X["EFF"], CAT_X["DS2"])]
    top = df[col].max()
    base, step, h = top * 1.07, top * 0.09, top * 0.018
    for i, ((a, b), mark) in enumerate(zip(pairs, MARKS[col])):
        bracket(ax, a, b, base + i * step, h, mark)
    ax.set_ylim(0, (base + 3 * step + h) * 1.10)
    banner(ax, -0.7, DIV, "Wastewater", "#D9D9D9")
    banner(ax, DIV, 5.1, "River")


def panel_retained(ax, cons):
    for year, offset in ((2023, 0.0), (2024, YEAR_OFFSET)):
        sub = cons[cons.year == year].sort_values("max_consecutive_months")
        months = sub["max_consecutive_months"].values
        for site in ["EFF", "US", "DS1", "DS2"]:
            retained = sub[site].values / sub[site].values[0] * 100
            ax.plot(months + offset, retained, marker="o", color=PAL[site], lw=2, ms=5.5, zorder=3)

    n23 = int(cons[cons.year == 2023].max_consecutive_months.max())
    n24 = int(cons[cons.year == 2024].max_consecutive_months.max())
    assert n23 == 6 and n24 == 5, (n23, n24)

    ax.axvline(YEAR_OFFSET + .5, color="black", ls="--", lw=.8, zorder=1)
    ax.set_xlim(.5, YEAR_OFFSET + n24 + .5)
    ax.set_ylim(0, 105)
    ax.set_xticks(list(range(1, n23 + 1)) + [YEAR_OFFSET + i for i in range(1, n24 + 1)])
    ax.set_xticklabels([str(i) for i in range(1, n23 + 1)] + [str(i) for i in range(1, n24 + 1)])
    ax.grid(axis="y", color="#E6E6E6", lw=.8)
    ax.set_axisbelow(True)
    ax.set_ylabel("% of vOTUs retained")
    ax.set_xlabel("Consecutive months detected (≥)", fontsize=10)
    banner(ax, .5, YEAR_OFFSET + .5, "2023", h=0.28 / H3)
    banner(ax, YEAR_OFFSET + .5, YEAR_OFFSET + n24 + .5, "2024", h=0.28 / H3)


# -----------------------------
# MAIN
# -----------------------------

def main():
    rng = np.random.default_rng(7)

    df = pd.read_csv(RICHNESS_FILE, sep="\t")
    df["R4"] = df["vOTU_richness"] / 1e4
    cons = pd.read_csv(CONSECUTIVE_FILE, sep="\t").rename(columns=COLUMN_NAMES)
    inf = df[df.location_id == "INF"]
    inf_timepoints = set(zip(inf["year"], inf["month"]))

    y3 = 0.95
    y2 = y3 + H3 + 1.45
    fh = y2 + H2 + 0.75
    fig = plt.figure(figsize=(FW, fh))

    def add_axes(left, bottom, width, height):
        return fig.add_axes([left / FW, bottom / fh, width / FW, height / fh])

    x_right = LEFT + WP + GAP
    panel_diversity(add_axes(LEFT, y2, WP, H2), df, "Shannon_H", "Shannon diversity (H')", inf_timepoints, rng)
    panel_diversity(add_axes(x_right, y2, WP, H2), df, "R4", "vOTU richness (×10⁴)", inf_timepoints, rng)
    for left, letter in ((LEFT, "a"), (x_right, "b")):
        fig.text((left - .8) / FW, (y2 + H2 + .3) / fh, letter, fontsize=15, fontweight="bold")

    panel_retained(add_axes(LEFT, y3, WC, H3), cons)
    handles = [mlines.Line2D([], [], color=PAL[s], marker="o", label=LEGEND_LABELS[s]) for s in ["EFF", "US", "DS1", "DS2"]]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=((LEFT + WC / 2) / FW, (y3 + H3 + .75) / fh), fontsize=9.5,
               frameon=False, ncol=4, columnspacing=1.5, handlelength=1.6)
    fig.text((LEFT - .8) / FW, (y3 + H3 + .75) / fh, "c", fontsize=15, fontweight="bold", va="center")

    for ext, kwargs in (("png", {"dpi": 300}), ("pdf", {}), ("svg", {})):
        fig.savefig(f"{OUTPUT_PREFIX}.{ext}", bbox_inches="tight", **kwargs)


if __name__ == "__main__":
    main()