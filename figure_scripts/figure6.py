import colorsys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["svg.fonttype"] = "none"
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "DejaVu Sans",
                            "mathtext.it": "DejaVu Sans:italic"})
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# -----------------------------
# INPUT
# -----------------------------

BC_DIR = "braycurtis_time_decay"
PAIRWISE_FILE = BC_DIR + "/{loc}_pairwise_bc_all_timepoints.tsv"
HARMONIC_FILE = BC_DIR + "/harmonic_stats.tsv"
SEASONAL_STATS_FILE = "seasonal_vOTUs_stats_per_location.tsv"
ENRICHMENT_FILE = "taxon_enrichment_seasonally_recurring_vOTUs.tsv"
MONTH_COUNTS_FILE = "enriched_taxon_month_counts.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_PREFIX = "fig6_final"

# -----------------------------
# PARAMETERS
# -----------------------------

LOCATIONS = ["US", "EFF", "DS1", "DS2"]
RIVER = ["US", "DS1", "DS2"]
COLORS = {"US": "#3B6FA0", "EFF": "#E0A22D", "DS1": "#8FC63F", "DS2": "#2E7D32"}
NAMES = {"US": "Upstream", "EFF": "Effluent", "DS1": "Downstream 1", "DS2": "Downstream 2"}
GRAY = "#D6D6D2"
TICK_COLOR = "#333333"
BAND_COLOR = "#eef1f4"

PANEL_LETTER_FS, TITLE_FS, LABEL_FS, TICK_FS, LEGEND_FS = 12, 8.5, 7.3, 6.6, 6.3

FIG_W, FIG_H = 8.27, 9.3
LEFT, RIGHT = 0.126, 0.982
LETTER_X = 0.012
C_LEFT, C_RIGHT = 0.148, 0.465
MAX_DAYS = 560
JULY_2024_LOCATION = "EFF"
JULY_2024_MODEL = "without_July2024"
ALL_MODEL = "all_timepoints"

KYANO = "Kyanoviridae"
SAMPLED_2023 = ["April", "May", "June", "July", "August", "September", "October"]
SAMPLED_2024 = ["May", "June", "July", "August", "September", "October"]
MISSING = {("DS1", 2023, "July"), ("US", 2024, "September")}
D_YTICKS = [0, 250, 500]
DODGE = {"US": 0.24, "EFF": 0.08, "DS1": -0.08, "DS2": -0.24}
P_THRESHOLD = 0.05

# -----------------------------
# FUNCTIONS
# -----------------------------

def darken(color, factor=0.62):
    color = color.lstrip("#")
    r, g, b = (int(color[i:i + 2], 16) / 255 for i in (0, 2, 4))
    h, l, s = colorsys.rgb_to_hls(r, g, b)
    return colorsys.hls_to_rgb(h, l * factor, s)


def clean_ax(ax, grid=True, all_spines=False):
    if not all_spines:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    if grid:
        ax.grid(axis="y", color="#eeeeee", linewidth=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(colors=TICK_COLOR, labelsize=TICK_FS)


def fit_harmonic(pairs):
    t = pairs["time_diff_days"].values
    design = np.column_stack([np.ones(len(t)), np.sin(2 * np.pi * t / 365.25), np.cos(2 * np.pi * t / 365.25)])
    coef = np.linalg.lstsq(design, pairs["bray_curtis"].values, rcond=None)[0]
    return coef


def panel_letter(fig, ax, letter, x=None, dy=0.016):
    pos = ax.get_position()
    fig.text(pos.x0 - 0.048 if x is None else x, pos.y1 + dy, letter, fontsize=PANEL_LETTER_FS,
             fontweight="bold", va="bottom", ha="left")


def draw_panel_a(axes, pairs, stats):
    all_bc = pd.concat(pairs.values())["bray_curtis"]
    ylim = (max(0.0, all_bc.min() - 0.05), min(1.0, all_bc.max() + 0.05))
    grid_t = np.linspace(0, MAX_DAYS, 300)

    for i, (ax, loc) in enumerate(zip(axes, LOCATIONS)):
        df = pairs[loc]
        coef = fit_harmonic(df)
        row = stats[(stats["location_id"] == loc) & (stats["model"] == ALL_MODEL)].iloc[0]

        hollow = pd.Series(False, index=df.index)
        r2, p_value, star = row["R2"], row["p_value"], ""
        if loc == JULY_2024_LOCATION:
            hollow = (((df["year_1"] == 2024) & (df["month_1"] == 7)) |
                      ((df["year_2"] == 2024) & (df["month_2"] == 7)))
            july_row = stats[(stats["location_id"] == loc) & (stats["model"] == JULY_2024_MODEL)].iloc[0]
            r2, p_value, star = july_row["R2"], july_row["p_value"], "*"

        ax.scatter(df.loc[~hollow, "time_diff_days"], df.loc[~hollow, "bray_curtis"], s=9,
                   color=COLORS[loc], alpha=0.6, linewidths=0, zorder=2)
        if hollow.any():
            ax.scatter(df.loc[hollow, "time_diff_days"], df.loc[hollow, "bray_curtis"], s=11,
                       facecolor="white", edgecolor=COLORS[loc], linewidths=0.8, zorder=2.5)

        fit = (coef[0] + coef[1] * np.sin(2 * np.pi * grid_t / 365.25)
               + coef[2] * np.cos(2 * np.pi * grid_t / 365.25))
        ax.plot(grid_t, fit, color="black", linewidth=1.3, zorder=3)
        ax.axhline(row["mean_bray_curtis"], color="black", linestyle="--", linewidth=0.8, zorder=2.8)

        ax.set_title(NAMES[loc], fontsize=TITLE_FS, fontweight="bold", color="black", loc="left")
        ax.text(0.96, 0.04,
                f"R²{star}={r2:.2f}, p{star}={p_value:.3f}\nA={row['amplitude']:.3f}, Mean={row['mean_bray_curtis']:.2f}",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=LEGEND_FS - 0.4,
                color="#444444", zorder=5)
        ax.set_xlim(0, MAX_DAYS)
        ax.set_ylim(ylim)
        ax.set_xticks([0, 200, 400])
        ax.set_xlabel("Time difference (days)", fontsize=LABEL_FS)
        if i > 0:
            ax.tick_params(labelleft=False)
        clean_ax(ax, grid=False)
    axes[0].set_ylabel("Bray-Curtis\ndissimilarity", fontsize=LABEL_FS)


def draw_panel_b(ax, seasonal):
    bar_w, spacing = 0.42, 0.84
    xs = np.arange(len(LOCATIONS)) * spacing
    pct = np.array([seasonal.loc[loc, "pct"] for loc in LOCATIONS])
    ax.bar(xs, pct, color=[COLORS[l] for l in LOCATIONS], width=bar_w, zorder=3,
           edgecolor="white", linewidth=0.6)
    ax.bar(xs, 100 - pct, bottom=pct, color=GRAY, width=bar_w, zorder=3,
           edgecolor="white", linewidth=0.6)
    for x, value in zip(xs, pct):
        ax.text(x, value + 2, f"{value:.1f}%", ha="center", va="bottom",
                fontsize=LEGEND_FS + 0.2, color="#222222", fontweight="bold")
    ax.set_xlim(xs[0] - bar_w / 2 - 0.02, xs[-1] + bar_w / 2 + 0.02)
    ax.set_xticks(xs)
    ax.set_xticklabels([NAMES[l] for l in LOCATIONS], fontsize=TICK_FS - 0.8)
    ax.set_ylim(0, 108)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("% of seasonally\nrecurring vOTUs", fontsize=LABEL_FS)
    clean_ax(ax)


def taxon_label(taxon):
    if taxon.startswith("unclassified "):
        return "Uncl. $\\mathit{" + taxon.replace("unclassified ", "") + "}$"
    return taxon


def draw_panel_c(ax, enrichment):
    significant = enrichment[(enrichment["direction"] == "enriched") & (enrichment["p_adj"] < P_THRESHOLD)]
    taxa = sorted(significant["taxon"].unique(), key=lambda t: (t.startswith("unclassified"), t))
    n_taxa = len(taxa)

    for i in range(n_taxa):
        if i % 2 == 0:
            ax.axhspan(n_taxa - 1 - i - 0.5, n_taxa - 1 - i + 0.5, color=BAND_COLOR, zorder=0)
    ax.axvline(0, color="0.45", linestyle="--", linewidth=0.9, zorder=1)

    for loc in LOCATIONS:
        sub = significant[significant["location_id"] == loc].set_index("taxon")
        for i, taxon in enumerate(taxa):
            if taxon not in sub.index:
                continue
            row = sub.loc[taxon]
            y = n_taxa - 1 - i + DODGE[loc]
            ax.plot([np.log2(row["ci_lower_corrected"]), np.log2(row["ci_higher_corrected"])], [y, y],
                    color=COLORS[loc], linewidth=1.3, solid_capstyle="round", zorder=3)
            ax.scatter([np.log2(row["odds_ratio_corrected"])], [y], s=20, color=COLORS[loc],
                       edgecolor="white", linewidth=0.4, zorder=4)

    ax.set_xlim(np.log2(0.8), np.log2(1000))
    ax.set_xticks([0, 2, 4, 6, 8])
    ax.set_xticklabels(["0", "2", "4", "6", "8"], fontsize=TICK_FS)
    ax.set_xlabel("Log$_2$(odds ratio)", fontsize=LABEL_FS)
    ax.set_ylim(-0.8, n_taxa - 0.2)
    ax.set_yticks(range(n_taxa))
    ax.set_yticklabels([taxon_label(t) for t in taxa[::-1]], fontsize=TICK_FS - 0.2)
    for label, taxon in zip(ax.get_yticklabels(), taxa[::-1]):
        if not taxon.startswith("unclassified"):
            label.set_style("italic")
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.tick_params(left=False, colors=TICK_COLOR)
    ax.grid(axis="x", which="major", color="white", linewidth=0.8, zorder=0.5)
    ax.set_axisbelow(True)

    handles = [Line2D([0], [0], marker="o", color=COLORS[l], linestyle="-", linewidth=1.3, markersize=5,
                      markerfacecolor=COLORS[l], markeredgecolor="white", markeredgewidth=0.4,
                      label=NAMES[l]) for l in LOCATIONS]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=False, ncol=4,
              columnspacing=1.3, handletextpad=0.5, handlelength=1.6, fontsize=LEGEND_FS)


def draw_panel_d(axes, counts, enrichment):
    counts = counts[counts["taxon"] == KYANO]
    n_gap = len(SAMPLED_2023)
    x_2023 = list(range(n_gap))
    x_2024 = list(range(n_gap + 1, n_gap + 1 + len(SAMPLED_2024)))
    tick_labels = [m[:3] + " 23" for m in SAMPLED_2023] + [m[:3] + " 24" for m in SAMPLED_2024]
    gap_x = (n_gap - 1 + n_gap + 1) / 2.0

    for ax, loc in zip(axes, RIVER):
        sub = counts[counts["location_id"] == loc]
        for year, months, xs in [(2023, SAMPLED_2023, x_2023), (2024, SAMPLED_2024, x_2024)]:
            by_month = sub[sub["year"] == year].set_index("month")["n_detections"]
            heights = [int(by_month.get(m, 0)) for m in months]
            ax.bar(xs, heights, color=COLORS[loc], width=0.72, zorder=3)
            for x, month in zip(xs, months):
                if (loc, year, month) in MISSING:
                    ax.text(x, D_YTICKS[-1] * 0.05, "no data", ha="center", va="bottom",
                            fontsize=LEGEND_FS - 0.3, color="0.5", rotation=90, zorder=2)

        ax.axvline(gap_x, color="0.55", linestyle=":", linewidth=1.0, zorder=1)
        ax.set_xticks(x_2023 + x_2024)
        ax.set_xticklabels(tick_labels, fontsize=TICK_FS - 0.3, rotation=45, ha="right")
        ax.set_xlim(-0.7, n_gap + len(SAMPLED_2024) + 0.7)
        ax.set_ylim(0, D_YTICKS[-1])
        ax.set_yticks(D_YTICKS)
        n_vOTUs = int(enrichment[(enrichment["taxon"] == KYANO) & (enrichment["location_id"] == loc)]
                      ["n_seasonally_recurring_vOTUs_taxon"].iloc[0])
        ax.set_title(f"Kyanoviridae — {NAMES[loc]} (n={n_vOTUs})", fontsize=TITLE_FS - 0.5,
                     fontweight="bold", color=darken(COLORS[loc]), loc="left")
        ax.set_ylabel("Number of\nvOTU detections", fontsize=LABEL_FS - 0.3)
        clean_ax(ax, all_spines=True)


def build_figure(pairs, stats, seasonal, enrichment, counts):
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 3.5], hspace=0.22, top=0.95, bottom=0.075,
                             left=LEFT, right=RIGHT)

    gs_a = outer[0].subgridspec(1, 4, wspace=0.12)
    axes_a = [fig.add_subplot(gs_a[0, i]) for i in range(4)]
    draw_panel_a(axes_a, pairs, stats)
    panel_letter(fig, axes_a[0], "a", x=LETTER_X)

    gs_bottom = outer[1].subgridspec(1, 2, width_ratios=[0.88, 1.12], wspace=0.38)
    gs_left = gs_bottom[0].subgridspec(2, 1, height_ratios=[1.15, 6.2], hspace=0.45)
    ax_b = fig.add_subplot(gs_left[0])
    ax_c = fig.add_subplot(gs_left[1])
    draw_panel_b(ax_b, seasonal)
    panel_letter(fig, ax_b, "b", x=LETTER_X)
    draw_panel_c(ax_c, enrichment)
    box = ax_c.get_position()
    ax_c.set_position([C_LEFT, box.y0, C_RIGHT - C_LEFT, box.height])
    panel_letter(fig, ax_c, "c", x=LETTER_X)

    gs_right = gs_bottom[1].subgridspec(3, 1, hspace=0.7)
    axes_d = [fig.add_subplot(gs_right[i]) for i in range(3)]
    draw_panel_d(axes_d, counts, enrichment)
    panel_letter(fig, axes_d[0], "d")
    return fig

# -----------------------------
# MAIN
# -----------------------------

def main():
    pairs = {loc: pd.read_csv(PAIRWISE_FILE.format(loc=loc), sep="\t").dropna(
        subset=["bray_curtis", "time_diff_days"]) for loc in LOCATIONS}
    stats = pd.read_csv(HARMONIC_FILE, sep="\t")
    seasonal = pd.read_csv(SEASONAL_STATS_FILE, sep="\t").set_index("location_id")
    enrichment = pd.read_csv(ENRICHMENT_FILE, sep="\t")
    counts = pd.read_csv(MONTH_COUNTS_FILE, sep="\t")

    fig = build_figure(pairs, stats, seasonal, enrichment, counts)
    fig.savefig(f"{OUTPUT_PREFIX}.pdf", dpi=300)
    fig.savefig(f"{OUTPUT_PREFIX}.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()