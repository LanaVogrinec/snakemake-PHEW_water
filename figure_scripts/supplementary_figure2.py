import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["svg.fonttype"] = "none"
matplotlib.rcParams["font.family"] = "DejaVu Sans"
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

# -----------------------------
# INPUT
# -----------------------------

DNA_FILE = "matrix_month_year_family_DNA_for_bubble_plot_tpm.tsv"
RNA_FILE = "matrix_month_year_family_RNA_for_bubble_plot_tpm.tsv"
HOSTS_FILE = "Supplementary_Table_10.xlsx"
HOSTS_SHEET = "Suppl.Table_10a"

# -----------------------------
# OUTPUT
# -----------------------------

DNA_OUTPUT_PREFIX = "supp_fig2a_final"
RNA_OUTPUT_PREFIX = "supp_fig2b_final"

# -----------------------------
# PARAMETERS
# -----------------------------

EXCLUDED_FAMILY = "Caudoviricetes_unclassified"

COLORS = ["#6f52b8", "#7a4fb0", "#9b3f9a", "#b63220", "#c54a1e", "#cc630e",
          "#d97a1c", "#e39a2c", "#0e654c", "#1b7a5a", "#2a8f6b"]
FAMILY_CMAP = LinearSegmentedColormap.from_list("family_ramp", COLORS)

GROUP_ORDER = ["algae", "fungi", "invertebrates", "mammals", "mixed hosts", "plants",
               "prokaryotes", "protists", "unknown", "vertebrates", "viruses"]

LOCATIONS = ["US", "EFF", "DS1", "DS2"]
LOCATION_LABEL = {"US": "Upstream", "EFF": "Effluent", "DS1": "Downstream 1", "DS2": "Downstream 2"}
TIMEPOINTS = ["Apr23", "May23", "Jun23", "Jul23", "Aug23", "Sep23", "Oct23",
              "May24", "Jun24", "Jul24", "Aug24", "Sep24", "Oct24"]

MAX_AREA, MIN_AREA = 4800, 12
LEGEND_VALUES = [10, 100, 1000, 10000, 100000]
FONT = 14

# -----------------------------
# FUNCTIONS
# -----------------------------

def read_matrix(path):
    df = pd.read_csv(path, sep="\t")
    df = df[(df["family"] != EXCLUDED_FAMILY) & (df["sum_RPKM"] > 0)].copy()
    return df


def marker_area(tpm, max_tpm):
    fraction = np.sqrt(np.asarray(tpm, dtype=float)) / np.sqrt(max_tpm)
    return MIN_AREA + fraction * (MAX_AREA - MIN_AREA)


def order_families(df, family_group):
    families = pd.DataFrame({"family": df["family"].unique()})
    families["group"] = families["family"].map(family_group)
    families["rank"] = families["group"].map({g: i for i, g in enumerate(GROUP_ORDER)})
    families = families.sort_values(["rank", "family"])
    order = families["family"].tolist()
    colors = {f: FAMILY_CMAP(i / max(len(order) - 1, 1)) for i, f in enumerate(order)}
    blocks = []
    for group in GROUP_ORDER:
        idx = [i for i, f in enumerate(order) if family_group[f] == group]
        if idx:
            blocks.append((group, min(idx), max(idx)))
    return order, colors, blocks


def draw_figure(df, order, colors, blocks, max_tpm):
    n_family, n_time = len(order), len(TIMEPOINTS)
    x_of = {f: i for i, f in enumerate(order)}
    y_of = {t: i for i, t in enumerate(TIMEPOINTS)}

    fig_w = max(9.0, 0.26 * n_family + 2.0)
    fig_h = fig_w * 1.20
    top, bottom, hspace = 0.965, 0.145, 0.22
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = fig.add_gridspec(len(LOCATIONS), 1, hspace=hspace, top=top, bottom=bottom,
                          left=0.072, right=0.995)
    panel_h = fig_h * (top - bottom) / (len(LOCATIONS) + (len(LOCATIONS) - 1) * hspace)
    axes = [fig.add_subplot(gs[i, 0]) for i in range(len(LOCATIONS))]

    for ax, location in zip(axes, LOCATIONS):
        sub = df[df["location"] == location]
        ax.scatter(sub["family"].map(x_of), sub["month_year"].map(y_of),
                   s=marker_area(sub["sum_RPKM"], max_tpm), c=[colors[f] for f in sub["family"]],
                   alpha=0.85, edgecolors="white", linewidths=0.3, zorder=3)
        ax.set_xlim(-0.6, n_family - 0.4)
        ax.set_ylim(-0.6, n_time - 0.4)
        ax.invert_yaxis()
        ax.set_yticks(range(n_time))
        ax.set_yticklabels([t[:3] + " " + t[3:] for t in TIMEPOINTS], fontsize=FONT)
        ax.set_xticks(range(n_family))
        for spine in ax.spines.values():
            spine.set_color("0.15")
            spine.set_linewidth(0.9)
        ax.text(-0.085, 0.5, LOCATION_LABEL[location], transform=ax.transAxes, ha="right",
                va="center", rotation=90, fontsize=24, fontweight="bold", color="0.15")

    for ax in axes[:-1]:
        ax.set_xticklabels([])
    axes[-1].set_xticklabels(order, rotation=45, ha="right", fontsize=FONT)

    transform = axes[-1].get_xaxis_transform()
    line_y = -1.55 / panel_h
    label_y = line_y - 0.06 / panel_h
    for group, first, last in blocks:
        axes[-1].plot([first - 0.35, last + 0.35], [line_y, line_y], color="0.6", lw=0.7,
                      transform=transform, clip_on=False)
        axes[-1].text((first + last) / 2, label_y, group.capitalize(), transform=transform,
                      rotation=45, ha="right", va="top", rotation_mode="anchor",
                      fontsize=FONT, color="0.2", clip_on=False)

    handles = [Line2D([0], [0], marker="o", linestyle="", markerfacecolor="0.4",
                      markeredgecolor="white", markersize=np.sqrt(marker_area(v, max_tpm)),
                      label=f"{v:,}") for v in LEGEND_VALUES]
    legend = fig.legend(handles=handles, title="Bubble area $\\propto$ $\\sqrt{TPM}$",
                        loc="upper right", bbox_to_anchor=(0.995, 1.025), ncol=len(LEGEND_VALUES),
                        frameon=False, fontsize=17, title_fontsize=18, handletextpad=0.8,
                        columnspacing=1.6, labelspacing=1.4)
    fig.add_artist(legend)
    return fig


def make_figure(df, family_group, max_tpm, output_prefix):
    df["month_year"] = pd.Categorical(df["month_year"], categories=TIMEPOINTS, ordered=True)
    order, colors, blocks = order_families(df, family_group)
    fig = draw_figure(df, order, colors, blocks, max_tpm)
    fig.savefig(f"{output_prefix}.pdf", dpi=300, bbox_inches="tight")
    fig.savefig(f"{output_prefix}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

# -----------------------------
# MAIN
# -----------------------------

def main():
    dna = read_matrix(DNA_FILE)
    rna = read_matrix(RNA_FILE)
    max_tpm = max(dna["sum_RPKM"].max(), rna["sum_RPKM"].max())

    hosts = pd.read_excel(HOSTS_FILE, sheet_name=HOSTS_SHEET)
    family_group = hosts.set_index("family")["host_group"].to_dict()

    make_figure(dna, family_group, max_tpm, DNA_OUTPUT_PREFIX)
    make_figure(rna, family_group, max_tpm, RNA_OUTPUT_PREFIX)


if __name__ == "__main__":
    main()