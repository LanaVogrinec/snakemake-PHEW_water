import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["svg.fonttype"] = "none"
matplotlib.rcParams["font.family"] = "DejaVu Sans"
matplotlib.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "DejaVu Sans",
                            "mathtext.it": "DejaVu Sans:italic", "mathtext.bf": "DejaVu Sans:bold"})
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

# -----------------------------
# INPUT
# -----------------------------

SAMPLES_FILE = "Supplementary_Table_1.xlsx"
SAMPLES_SHEET = "Suppl.Table_1b"
INDICATORS_FILE = "IndVal_locations_significant_vOTUs.tsv"
ENRICHMENT_FILE = "IndVal_family_enrichment_locations.tsv"
HOSTS_FILE = "Supplementary_Table_10.xlsx"
HOSTS_SHEET = "Suppl.Table_10a"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_PREFIX = "fig5_final"

# -----------------------------
# PARAMETERS
# -----------------------------

GROUPS = ["DNA", "RNA", "Caudo", "other"]
GROUP_COLOR = {"DNA": "#8171B5", "RNA": "#770C73", "Caudo": "#B4CCE2", "other": "#341872"}
GROUP_LABEL = {"DNA": "DNA viral families", "RNA": "RNA viral families",
               "Caudo": "Unclassified $\\mathit{Caudoviricetes}$", "other": "Unclassified other"}
TPM_COLUMN = {"DNA": "sum_TPM_DNA", "RNA": "sum_TPM_RNA", "Caudo": "sum_TPM_Caudo", "other": "sum_TPM_unclassified"}
PERCENT_COLOR, PERCENT_BACKGROUND = "#4D4D4D", "#E0E0E0"
RIVER_COLOR, EFFLUENT_COLOR, OTHER_COLOR = "#247AB5", "#E6A91A", "#999999"
RIVER_GROUP, EFFLUENT_GROUP = "US-DS1-DS2", "EFF-DS1-DS2"

MONTHS = ["Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct"]
YEAR_MONTHS = [(2023, MONTHS), (2024, MONTHS[1:])]
RIVER_ORDER = ["US", "DS1", "DS2"]
BAR_WIDTH, STEP, YEAR_GAP = 0.86, 0.92, 0.20

HOST_COLOR = {"Eukaryotes": "#7DC868", "Prokaryotes": "#8C5A2B", "Viruses": "#8A6FDB", "Unknown": "#BDBDBD"}
HOST_BY_DOMAIN = {"eukaryotes": "Eukaryotes", "bacteria": "Prokaryotes", "archaea": "Prokaryotes",
                  "bacteria, archaea": "Prokaryotes", "viruses": "Viruses"}
HOST_BY_TAXON = {"unclassified Cressdnaviricota": "Eukaryotes", "unclassified Picornavirales": "Eukaryotes",
                 "unclassified Caudoviricetes": "Prokaryotes", "unclassified Crassvirales": "Prokaryotes"}

FIG_W = 8.27
LEFT, RIGHT, RIVER_EFFLUENT_GAP = 0.80, 0.25, 0.18
PLOT_W = FIG_W - LEFT - RIGHT - RIVER_EFFLUENT_GAP
RIVER_W, EFFLUENT_W = PLOT_W * 3.0 / 4.05, PLOT_W * 1.05 / 4.05
Y_PERCENT, H_PERCENT = 0.62, 0.72
Y_TPM, H_TPM = Y_PERCENT + H_PERCENT + 0.14, 1.45
Y_LEGEND = Y_TPM + H_TPM + 0.88
Y_BOTTOM_ROW = Y_TPM + H_TPM + 1.15
ROW_HEIGHT = 0.150
X_COUNTS, W_COUNTS = 0.95, 2.55
X_LOLLIPOP, W_LOLLIPOP = 5.60, 1.90

# -----------------------------
# FUNCTIONS
# -----------------------------

def load_samples(path, sheet):
    df = pd.read_excel(path, sheet_name=sheet)
    df = df[df["location_id"] != "INF"].copy()
    df["month"] = df["timepoint"].str[:3]
    df["year"] = 2000 + df["timepoint"].str[3:].astype(int)
    for group in GROUPS:
        df[group] = df[TPM_COLUMN[group]] / 1e6
    assert np.allclose(df[GROUPS].sum(axis=1), 1.0, atol=1e-4)
    return df


def sample_layout(samples, river):
    bars, spans, x, previous_year, year_break = [], [], 0.0, None, None
    for year, months in YEAR_MONTHS:
        for month in months:
            sub = samples[(samples["year"] == year) & (samples["month"] == month)]
            sub = sub[sub["location_id"] != "EFF"] if river else sub[sub["location_id"] == "EFF"]
            if sub.empty:
                continue
            if previous_year is not None:
                step = STEP + (YEAR_GAP if year != previous_year else 0)
                if year != previous_year:
                    year_break = x + step / 2
                x += step
            if river:
                sub = sub.set_index("location_id").reindex(RIVER_ORDER).dropna(subset=["DNA"])
            first_x = x
            rows = list(sub.iterrows()) if river else [(None, sub.iloc[0])]
            for i, (location, row) in enumerate(rows):
                if i > 0:
                    x += STEP
                bars.append((x, row, location))
            spans.append((first_x, x, f"{month} {str(year)[-2:]}"))
            previous_year = year
    return bars, spans, year_break, x


def draw_composition(ax, x, row):
    bottom = 0.0
    for group in GROUPS:
        ax.bar(x, row[group], bottom=bottom, width=BAR_WIDTH, color=GROUP_COLOR[group], linewidth=0, zorder=3)
        bottom += row[group]


def draw_percent(ax, x, value):
    ax.bar(x, value, width=BAR_WIDTH, color=PERCENT_COLOR, linewidth=0, zorder=3)
    ax.bar(x, 100 - value, bottom=value, width=BAR_WIDTH, color=PERCENT_BACKGROUND, linewidth=0, zorder=3)


def draw_bracket(ax, x0, x1, y, height):
    transform = ax.get_xaxis_transform()
    ax.plot([x0, x1], [y, y], color="0.35", lw=0.8, transform=transform, clip_on=False)
    for x in (x0, x1):
        ax.plot([x, x], [y, y + height], color="0.35", lw=0.8, transform=transform, clip_on=False)


def draw_composition_panels(samples, axin):
    ax_percent_river = axin(LEFT, Y_PERCENT, RIVER_W, H_PERCENT)
    ax_percent_effluent = axin(LEFT + RIVER_W + RIVER_EFFLUENT_GAP, Y_PERCENT, EFFLUENT_W, H_PERCENT)
    ax_tpm_river = axin(LEFT, Y_TPM, RIVER_W, H_TPM, sharex=ax_percent_river)
    ax_tpm_effluent = axin(LEFT + RIVER_W + RIVER_EFFLUENT_GAP, Y_TPM, EFFLUENT_W, H_TPM, sharex=ax_percent_effluent)

    for river, ax_percent, ax_tpm in ((True, ax_percent_river, ax_tpm_river), (False, ax_percent_effluent, ax_tpm_effluent)):
        bars, spans, year_break, x_max = sample_layout(samples, river)
        for x, row, _ in bars:
            draw_percent(ax_percent, x, row["percentage_filtered_viral_reads"])
            draw_composition(ax_tpm, x, row)
        ax_percent.set_xlim(-0.7, x_max + 0.7)
        for ax in (ax_percent, ax_tpm):
            if year_break is not None:
                ax.axvline(year_break, color="0.35", lw=0.9, linestyle=(0, (2, 2)), zorder=2)
            ax.set_xticks([])
            ax.spines[["top", "right"]].set_visible(False)
        ax_percent.set_ylim(0, 100)
        ax_percent.set_yticks([0, 100])
        ax_tpm.set_ylim(0, 1)
        ax_tpm.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
        transform = ax_tpm.get_xaxis_transform()
        if river:
            for x, _, location in bars:
                ax_tpm.text(x + 0.12, -0.03 / H_TPM, location, transform=transform, rotation=45, ha="right",
                            va="top", rotation_mode="anchor", fontsize=6.5, color="0.25", clip_on=False)
            for first_x, last_x, label in spans:
                draw_bracket(ax_tpm, first_x - BAR_WIDTH / 2, last_x + BAR_WIDTH / 2, -0.40 / H_TPM, 0.05 / H_TPM)
                ax_tpm.text((first_x + last_x) / 2, -0.46 / H_TPM, label, transform=transform, ha="center",
                            va="top", fontsize=5.6, color="0.25")
        else:
            for first_x, last_x, label in spans:
                draw_bracket(ax_tpm, first_x - BAR_WIDTH / 2, last_x + BAR_WIDTH / 2, -0.06 / H_TPM, 0.05 / H_TPM)
                ax_tpm.text((first_x + last_x) / 2, -0.12 / H_TPM, label, transform=transform, ha="center",
                            va="top", fontsize=5.5, color="0.25", rotation=90)
        ax_percent.text(0.5, 1.10, "River" if river else "Effluent", transform=ax_percent.transAxes, ha="center",
                        va="bottom", fontsize=9, fontweight="bold")

    ax_percent_river.tick_params(axis="y", labelsize=6.5)
    ax_percent_river.set_ylabel("% of viral reads", fontsize=6.3, labelpad=4)
    ax_percent_effluent.tick_params(axis="y", labelleft=False)
    ax_tpm_river.tick_params(axis="y", labelsize=6.5)
    ax_tpm_river.set_ylabel("Relative abundance (TPM $\\times$ 10$^6$)", fontsize=6.3, labelpad=4)
    ax_tpm_effluent.tick_params(axis="y", labelleft=False)


def draw_composition_legend(fig, fig_h):
    center_x = (LEFT + (LEFT + RIVER_W + RIVER_EFFLUENT_GAP + EFFLUENT_W - LEFT) / 2) / FIG_W
    handles = [Rectangle((0, 0), 1, 1, color=GROUP_COLOR[g]) for g in GROUPS]
    fig.legend(handles, [GROUP_LABEL[g] for g in GROUPS], loc="center", ncol=4, frameon=False, fontsize=6.5,
               bbox_to_anchor=(center_x, 1 - Y_LEGEND / fig_h), handlelength=1.6, columnspacing=1.8, handletextpad=0.6)
    fig.text(center_x, 1 - (Y_LEGEND + 0.22) / fig_h,
             "US = Upstream      DS1 = Downstream 1      DS2 = Downstream 2      EFF = Effluent",
             ha="center", va="center", fontsize=6.5)


def draw_indicator_counts(ax, indicators):
    counts = indicators["group"].value_counts().rename_axis("group").reset_index(name="n")
    counts = counts.sort_values("n", ascending=False).reset_index(drop=True)
    colors = [RIVER_COLOR if g == RIVER_GROUP else EFFLUENT_COLOR if g == EFFLUENT_GROUP else OTHER_COLOR
              for g in counts["group"]]
    x = np.arange(len(counts))
    ax.bar(x, counts["n"], color=colors, width=0.7)
    for xi, value in zip(x, counts["n"]):
        ax.text(xi, value + counts["n"].max() * 0.02, f"{value:,}", ha="center", va="bottom", fontsize=5.5,
                rotation=60, color="0.2")
    ax.set_xticks(x)
    ax.set_xticklabels(counts["group"], rotation=45, ha="right", va="top", rotation_mode="anchor", fontsize=6.5)
    ax.set_ylabel("Number of indicator vOTUs", fontsize=7.5)
    ax.tick_params(axis="y", labelsize=6.5)
    ax.set_ylim(0, counts["n"].max() * 1.22)
    ax.set_xlim(-0.7, len(counts) - 0.3)
    ax.spines[["top", "right"]].set_visible(False)


def load_host_types(path, sheet):
    hosts = pd.read_excel(path, sheet_name=sheet).set_index("family")["host_domain"].str.lower()
    return hosts.map(HOST_BY_DOMAIN).fillna("Unknown")


def prepare_enrichment(enrichment, host_types, group):
    df = enrichment[(enrichment["group"] == group) & (enrichment["p_adj"] < 0.05) &
                    (enrichment["odds_ratio_corrected"] > 1)].copy()
    df["log2OR"] = np.log2(df["odds_ratio_corrected"])
    df["lo"] = np.log2(df["ci_lower_corrected"])
    df["hi"] = np.log2(df["ci_higher_corrected"])
    df["host"] = [HOST_BY_TAXON.get(t, host_types.get(t, "Unknown")) for t in df["taxon"]]
    return df.sort_values("log2OR", ascending=False)


def taxon_label(taxon):
    if taxon == "unclassified":
        return "Uncl. Viruses"
    if taxon == "unclassified environmental samples":
        return "Uncl. environmental samples"
    if taxon.startswith("unclassified "):
        return "Uncl. $\\mathit{" + taxon[len("unclassified "):].replace(" ", "\\ ") + "}$"
    return "$\\mathit{" + taxon + "}$"


def draw_enrichment(fig, ax, ax_numbers, plot_df, n_river, fig_h):
    n_taxa = len(plot_df)
    y = np.arange(n_taxa)[::-1]
    plot_df = plot_df.assign(y=y)
    x_max = 2 * np.ceil(max(plot_df["hi"].max(), plot_df["log2OR"].max()) / 2)
    for _, row in plot_df.iterrows():
        river = row["group"] == RIVER_GROUP
        color, sign = (RIVER_COLOR, 1) if river else (EFFLUENT_COLOR, -1)
        value, low, high = sign * row["log2OR"], sign * row["lo"], sign * row["hi"]
        ax.plot([0, value], [row["y"], row["y"]], color=color, lw=1.6, solid_capstyle="round", zorder=3)
        ax.plot([min(low, high), max(low, high)], [row["y"], row["y"]], color=color, lw=0.7, alpha=0.55, zorder=2)
        for edge in (low, high):
            ax.plot([edge, edge], [row["y"] - 0.11, row["y"] + 0.11], color=color, lw=0.7, alpha=0.55, zorder=2)
        ax.scatter([value], [row["y"]], color=color, s=14, zorder=4, edgecolor="white", linewidth=0.4)
    ax.axvline(0, color="0.3", lw=0.8)
    ax.set_xlim(-x_max - 0.3, x_max + 0.3)
    ax.set_ylim(-1, n_taxa)
    ax.set_yticks(y)
    ax.set_yticklabels([taxon_label(t) for t in plot_df["taxon"]], fontsize=6.3)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=11)
    ticks = np.arange(-int(x_max), int(x_max) + 1, 2)
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(abs(t)) for t in ticks], fontsize=6.5)
    ax.set_xlabel("Log$_2$(odds ratio)", fontsize=7.5)
    ax.axhline(y[n_river - 1] - 0.5, color="0.85", lw=0.8, zorder=1)
    ax.text(0.98, 1.035, RIVER_GROUP, transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5,
            fontweight="bold", color=RIVER_COLOR)
    ax.text(0.02, 1.035, EFFLUENT_GROUP, transform=ax.transAxes, ha="left", va="bottom", fontsize=7.5,
            fontweight="bold", color=EFFLUENT_COLOR)

    ax_numbers.set_ylim(-1, n_taxa)
    ax_numbers.axis("off")
    ax_numbers.text(0.5, 1.035, "Indicator vOTUs\nin group / total", transform=ax_numbers.transAxes, ha="center",
                    va="bottom", fontsize=5.5, color="0.35")
    for _, row in plot_df.iterrows():
        ax_numbers.text(0.5, row["y"], f"{int(row['n_indicator_vOTUs_within_group_taxon']):,} / {int(row['total_taxon']):,}",
                        transform=ax_numbers.get_yaxis_transform(), ha="center", va="center", fontsize=6,
                        color="0.25", clip_on=False)

    fig.canvas.draw()
    for _, row in plot_df.iterrows():
        y_pixel = ax.transData.transform((0, row["y"]))[1]
        fig.add_artist(Line2D([(X_LOLLIPOP - 0.07) / FIG_W], [y_pixel / (fig.dpi * fig_h)], marker="s",
                              markersize=3.8, linestyle="none", markerfacecolor=HOST_COLOR[row["host"]],
                              markeredgewidth=0, transform=fig.transFigure))
    handles = [Line2D([], [], marker="s", markersize=4.2, linestyle="none", markerfacecolor=color,
                      markeredgewidth=0, label=host) for host, color in HOST_COLOR.items()]
    return handles


# -----------------------------
# MAIN
# -----------------------------

def main():
    samples = load_samples(SAMPLES_FILE, SAMPLES_SHEET)
    indicators = pd.read_csv(INDICATORS_FILE, sep="\t")
    enrichment = pd.read_csv(ENRICHMENT_FILE, sep="\t")
    host_types = load_host_types(HOSTS_FILE, HOSTS_SHEET)

    enriched_river = prepare_enrichment(enrichment, host_types, RIVER_GROUP)
    enriched_effluent = prepare_enrichment(enrichment, host_types, EFFLUENT_GROUP)
    plot_df = pd.concat([enriched_river, enriched_effluent], ignore_index=True)

    y_lollipop = Y_BOTTOM_ROW + 0.55
    h_lollipop = (len(plot_df) + 1) * ROW_HEIGHT
    fig_h = y_lollipop + h_lollipop + 1.15
    fig = plt.figure(figsize=(FIG_W, fig_h))

    def axin(x, y, w, h, **kwargs):
        return fig.add_axes([x / FIG_W, 1 - (y + h) / fig_h, w / FIG_W, h / fig_h], **kwargs)

    draw_composition_panels(samples, axin)
    draw_composition_legend(fig, fig_h)
    draw_indicator_counts(axin(X_COUNTS, y_lollipop, W_COUNTS, h_lollipop), indicators)
    ax_lollipop = axin(X_LOLLIPOP, y_lollipop, W_LOLLIPOP, h_lollipop)
    ax_numbers = axin(X_LOLLIPOP + W_LOLLIPOP + 0.02, y_lollipop, FIG_W - (X_LOLLIPOP + W_LOLLIPOP + 0.02) - 0.12,
                      h_lollipop)
    host_handles = draw_enrichment(fig, ax_lollipop, ax_numbers, plot_df, len(enriched_river), fig_h)
    fig.legend(handles=host_handles, title="Host type", loc="upper center", ncol=4, frameon=False, fontsize=6.2,
               title_fontsize=6.5, columnspacing=1.4, handletextpad=0.3, labelspacing=0.4,
               bbox_to_anchor=((3.6 + FIG_W) / 2 / FIG_W + 0.02, 1 - (y_lollipop + h_lollipop + 0.60) / fig_h))

    for letter, x, y_top in (("a", 0.10, Y_PERCENT - 0.14), ("b", 0.10, Y_TPM - 0.14),
                             ("c", 0.10, Y_BOTTOM_ROW - 0.02), ("d", 3.55, Y_BOTTOM_ROW - 0.02)):
        fig.text(x / FIG_W, 1 - y_top / fig_h, letter, fontsize=12, fontweight="bold", va="top")

    fig.savefig(f"{OUTPUT_PREFIX}.pdf", dpi=300)
    fig.savefig(f"{OUTPUT_PREFIX}.png", dpi=300)


if __name__ == "__main__":
    main()