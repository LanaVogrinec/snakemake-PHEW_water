import colorsys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "DejaVu Sans:bold",
                            "mathtext.it": "DejaVu Sans:italic:bold"})
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

# -----------------------------
# INPUT
# -----------------------------

ENRICHMENT_FILE = "taxon_enrichment_seasonally_recurring_vOTUs.tsv"
MONTH_COUNTS_FILE = "enriched_taxon_month_counts.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_PREFIX = "supp_fig3_final"

# -----------------------------
# PARAMETERS
# -----------------------------

LOCATIONS = ["US", "EFF", "DS1", "DS2"]
COLORS = {"US": "#3B6FA0", "EFF": "#E0A22D", "DS1": "#8FC63F", "DS2": "#2E7D32"}
EXCLUDE_TAXA = ["Kyanoviridae"]
P_THRESHOLD = 0.05
SAMPLED_2023 = ["April", "May", "June", "July", "August", "September", "October"]
SAMPLED_2024 = ["May", "June", "July", "August", "September", "October"]
MISSING = {("DS1", 2023, "July"), ("US", 2024, "September")}

N_COLS = 5
FIG_W, FIG_H = 8.27, 10.7
AXES_LEFT, AXES_WIDTH, AXES_HEIGHT = 0.77, 1.21, 1.02
COL_PITCH, ROW_PITCH = 1.515, 1.745
AXES_TOP = 0.46
TITLE_FS, LABEL_FS, TICK_FS, MONTH_FS, YEAR_FS = 5.9, 6.3, 6.0, 5.4, 5.2
TICK_COLOR = "#333333"

# -----------------------------
# FUNCTIONS
# -----------------------------

def darken(color, factor=0.62):
    color = color.lstrip("#")
    r, g, b = (int(color[i:i + 2], 16) / 255 for i in (0, 2, 4))
    h, l, s = colorsys.rgb_to_hls(r, g, b)
    return colorsys.hls_to_rgb(h, l * factor, s)


def taxon_label(taxon):
    if taxon.startswith("unclassified "):
        return "Uncl. $\\mathit{" + taxon.replace("unclassified ", "") + "}$"
    return "$\\mathit{" + taxon + "}$"


def list_targets(enrichment):
    significant = enrichment[(enrichment["direction"] == "enriched") & (enrichment["p_adj"] < P_THRESHOLD)
                             & (~enrichment["taxon"].isin(EXCLUDE_TAXA))]
    targets = []
    for loc in LOCATIONS:
        taxa = significant.loc[significant["location_id"] == loc, "taxon"].unique()
        taxa = sorted(taxa, key=lambda t: (t.startswith("unclassified"), t))
        targets += [(loc, t) for t in taxa]
    return targets


def draw_panel(ax, loc, taxon, n_vOTUs, counts, show_ylabel):
    n_gap = len(SAMPLED_2023)
    x_2023 = list(range(n_gap))
    x_2024 = list(range(n_gap + 1, n_gap + 1 + len(SAMPLED_2024)))
    gap_x = (n_gap - 1 + n_gap + 1) / 2.0
    sub = counts[(counts["taxon"] == taxon) & (counts["location_id"] == loc)]

    heights = {}
    for year, months, xs in [(2023, SAMPLED_2023, x_2023), (2024, SAMPLED_2024, x_2024)]:
        by_month = sub[sub["year"] == year].set_index("month")["n_detections"]
        heights[year] = [int(by_month.get(m, 0)) for m in months]
        ax.bar(xs, heights[year], color=COLORS[loc], width=0.72, zorder=3)

    y_max = max(heights[2023] + heights[2024] + [1])
    for year, months, xs in [(2023, SAMPLED_2023, x_2023), (2024, SAMPLED_2024, x_2024)]:
        for x, month in zip(xs, months):
            if (loc, year, month) in MISSING:
                ax.text(x, y_max * 0.05, "no data", ha="center", va="bottom", fontsize=MONTH_FS,
                        color="0.5", rotation=90, zorder=2)

    ax.axvline(gap_x, color="0.55", linestyle=":", linewidth=1.0, zorder=1)
    ax.set_xticks(x_2023 + x_2024)
    ax.set_xticklabels([m[:3] for m in SAMPLED_2023 + SAMPLED_2024], fontsize=MONTH_FS, rotation=90)
    ax.set_xlim(-0.7, n_gap + len(SAMPLED_2024) + 0.7)
    ax.set_ylim(0, y_max * 1.12)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 5, 10], integer=True))
    ax.tick_params(axis="y", labelsize=TICK_FS)
    ax.tick_params(axis="x", length=2.5, pad=1.5)
    ax.text(np.mean(x_2023), -0.27, "2023", transform=ax.get_xaxis_transform(), ha="center", va="top",
            fontsize=YEAR_FS, color="0.35")
    ax.text(np.mean(x_2024), -0.27, "2024", transform=ax.get_xaxis_transform(), ha="center", va="top",
            fontsize=YEAR_FS, color="0.35")

    ax.set_title(f"{taxon_label(taxon)}\n{loc} (n={n_vOTUs})", fontsize=TITLE_FS, fontweight="bold",
                 color=darken(COLORS[loc]), loc="left", pad=4)
    if show_ylabel:
        ax.set_ylabel("Number of\nvOTU detections", fontsize=LABEL_FS)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#eeeeee", linewidth=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(colors=TICK_COLOR)

# -----------------------------
# MAIN
# -----------------------------

def main():
    enrichment = pd.read_csv(ENRICHMENT_FILE, sep="\t")
    counts = pd.read_csv(MONTH_COUNTS_FILE, sep="\t")
    targets = list_targets(enrichment)
    n_rows = int(np.ceil(len(targets) / N_COLS))

    fig = plt.figure(figsize=(FIG_W, FIG_H))
    for i, (loc, taxon) in enumerate(targets):
        row, col = divmod(i, N_COLS)
        left = AXES_LEFT + col * COL_PITCH
        bottom = FIG_H - AXES_TOP - row * ROW_PITCH - AXES_HEIGHT
        ax = fig.add_axes([left / FIG_W, bottom / FIG_H, AXES_WIDTH / FIG_W, AXES_HEIGHT / FIG_H])
        n_vOTUs = int(enrichment[(enrichment["taxon"] == taxon) & (enrichment["location_id"] == loc)]
                      ["n_seasonally_recurring_vOTUs_taxon"].iloc[0])
        draw_panel(ax, loc, taxon, n_vOTUs, counts, show_ylabel=(col == 0))

    print(f"{len(targets)} panels, {n_rows} rows")
    fig.savefig(f"{OUTPUT_PREFIX}.png", dpi=300)
    fig.savefig(f"{OUTPUT_PREFIX}.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()