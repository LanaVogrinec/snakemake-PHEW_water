import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# -----------------------------
# INPUT
# -----------------------------

INTERACTION_US = "deseq2_distance_flow_interaction_model_centered_US.tsv"
INTERACTION_EFF = "deseq2_distance_flow_interaction_model_centered_EFF.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_PREFIX = "supp_fig1_final"

# -----------------------------
# PARAMETERS
# -----------------------------

PANELS = [
    ("US", "Upstream (US)", "#1F77B4", INTERACTION_US),
    ("EFF", "Effluent (EFF)", "#E6A817", INTERACTION_EFF),
]
COEF_COLUMN = "interaction_coef"
XLIM = (-0.3, 0.3)
YLIM = (0, 1200)
BIN_WIDTH = 0.01
LIGHT_AMOUNT = 0.55
XLABEL = "Flow × distance coefficient (log, per km per m³/s)"
YLABEL = "Number of vOTUs"
FIG_W, FIG_H = 5.3, 3.45
AXES_LEFT, AXES_WIDTH = 0.62, 4.6
AXES_HEIGHT = 1.23
AXES_BOTTOMS = [2.09, 0.57]

plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["font.size"] = 7.2
plt.rcParams["axes.linewidth"] = 1.2

# -----------------------------
# FUNCTIONS
# -----------------------------

def load_reliable(path):
    df = pd.read_csv(path, sep="\t")
    notes = df["fit_note"].fillna("").astype(str)
    unreliable = notes.str.contains("alternation limit reached") | notes.str.contains("did not converge")
    return df.loc[~unreliable, COEF_COLUMN].values


def lighten(hex_color, amount):
    h = hex_color.lstrip("#")
    rgb = [int(h[i:i + 2], 16) for i in (0, 2, 4)]
    rgb = [round(c + (255 - c) * amount) for c in rgb]
    return "#{:02x}{:02x}{:02x}".format(*rgb)


def draw_panel(ax, coef, title, color, show_xlabel):
    light = lighten(color, LIGHT_AMOUNT)
    edges = np.arange(XLIM[0], XLIM[1] + BIN_WIDTH / 2, BIN_WIDTH)
    counts, edges = np.histogram(coef, bins=edges)
    centers = edges[:-1] + BIN_WIDTH / 2
    ax.bar(centers, counts, width=BIN_WIDTH, color=[color if c < 0 else light for c in centers],
           edgecolor="white", linewidth=0.3, zorder=3)

    median = np.median(coef)
    ax.axvline(0, color="black", linewidth=1.2, zorder=4)
    ax.axvline(median, color="black", linewidth=1.5, linestyle=":", zorder=5)

    handles = [
        plt.Rectangle((0, 0), 1, 1, facecolor=color, edgecolor="none"),
        plt.Rectangle((0, 0), 1, 1, facecolor=light, edgecolor="none"),
        plt.Line2D([], [], color="black", linewidth=1.5, linestyle=":"),
    ]
    labels = ["Coefficient < 0", "Coefficient > 0", f"Median = {median:.3f}".replace("-", "−")]
    ax.legend(handles, labels, loc="upper right", frameon=False, fontsize=7.2,
              handlelength=1.5, handleheight=1.5, borderaxespad=0.6, labelspacing=0.6)

    ax.text(0.02, 0.92, title, transform=ax.transAxes, ha="left", va="top", fontsize=8, fontweight="bold")
    ax.text(0.02, 0.76, f"n = {len(coef)}", transform=ax.transAxes, ha="left", va="top",
            fontsize=7.2, fontweight="bold")

    ax.set_xlim(*XLIM)
    ax.set_ylim(*YLIM)
    ax.set_xticks(np.arange(-0.3, 0.31, 0.1))
    ax.set_xticklabels(["\u22120.3", "\u22120.2", "\u22120.1", "0", "0.1", "0.2", "0.3"])
    ax.set_yticks([0, 400, 800, 1200])
    ax.tick_params(length=3.5, width=1.2)
    ax.set_ylabel(YLABEL)
    if show_xlabel:
        ax.set_xlabel(XLABEL, labelpad=6)
    else:
        ax.tick_params(labelbottom=False)

# -----------------------------
# MAIN
# -----------------------------

def main():
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    for i, (location, title, color, path) in enumerate(PANELS):
        coef = load_reliable(path)
        ax = fig.add_axes([AXES_LEFT / FIG_W, AXES_BOTTOMS[i] / FIG_H, AXES_WIDTH / FIG_W, AXES_HEIGHT / FIG_H])
        draw_panel(ax, coef, title, color, show_xlabel=(i == len(PANELS) - 1))
        print(f"{location}: n = {len(coef)}, median = {np.median(coef):.3f}")
    fig.savefig(f"{OUTPUT_PREFIX}.png", dpi=300)
    fig.savefig(f"{OUTPUT_PREFIX}.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()