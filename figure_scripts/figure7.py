import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["svg.fonttype"] = "none"
matplotlib.rcParams["font.family"] = "DejaVu Sans"
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

# -----------------------------
# INPUT
# -----------------------------

PC_FILE = "Supplementary_Table_1.xlsx"
PC_SHEET = "Suppl.Table_1a"
UNIQUE_FILE = "votu_uniqueness_summary.tsv"
FAMILY_FILE = "family_group_tpm.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_PREFIX = "fig7_final"

# -----------------------------
# PARAMETERS
# -----------------------------

FIG_W, FIG_H = 8.27, 9.0

TIMEPOINTS = ["Apr23", "May23", "Jun23", "Jul23", "Aug23", "Sep23", "Oct23",
              "May24", "Jun24", "Jul24", "Aug24", "Sep24", "Oct24"]
HIGHLIGHT = ["Oct23", "Jul24"]
HEAT_LOCATIONS = ["US", "DS1", "DS2", "EFF"]
BAR_LOCATIONS = ["US", "EFF", "DS1", "DS2"]
MONTH_NAMES = {"April": "Apr", "May": "May", "June": "Jun", "July": "Jul",
               "August": "Aug", "September": "Sep", "October": "Oct"}

HEATMAPS = [("chemical_oxygen_demand_[mg/L]", "Chemical oxygen demand (mg/L)"),
            ("total_suspended_solids_[mg/L]", "Total suspended solids (mg/L)"),
            ("temperature_[°C]", "Temperature (°C)"),
            ("dissolved_oxygen_[mg/L]", "Dissolved oxygen (mg/L)")]
HEAT_CMAP = LinearSegmentedColormap.from_list(
    "heat", ["#F3F6EC", "#D3E5D4", "#A0C8C8", "#7E9BC3", "#6D6C9F"])
MISSING_COLOR = [0.92, 0.92, 0.92]

HEAT_X, HEAT_W, HEAT_H = 1.12, 2.09, 0.575
HEAT_TOPS = [0.60, 1.44, 2.267, 3.093]
SCATTER_BOX = (4.62, 0.61, 3.337, 3.147)
BARS_BOX = (1.133, 4.383, 6.794, 3.30)
LETTERS = {"a": (0.27, 0.40), "b": (3.93, 0.40), "c": (0.27, 4.20)}
KEY_TEXTS = [("US = Upstream", 1.127), ("DS1 = Downstream 1", 1.903),
             ("DS2 = Downstream 2", 3.01), ("EFF = Effluent", 4.10)]

LOC_COLORS = {"US": "#3B6FA0", "DS1": "#8FC63F", "DS2": "#2E7D32", "EFF": "#E0A22D"}
LOC_LABELS = {"US": "Upstream (US)", "DS1": "Downstream 1 (DS1)",
              "DS2": "Downstream 2 (DS2)", "EFF": "Effluent (EFF)"}
YEAR_MARKER = {"23": "o", "24": "^"}

DNA_LABEL, UNCLASSIFIED_LABEL, OTHER_LABEL = "DNA viral families", "Unclassified", "RNA viral families (other)"
NON_RNA = [DNA_LABEL, UNCLASSIFIED_LABEL]
DNA_COLOR, UNCLASSIFIED_COLOR, OTHER_COLOR = "#D9D9D9", "#9E9E9E", "#E5D8BD"
FAMILY_COLORS = {"Tombusviridae": "#6C6A9E", "Nodaviridae": "#5295D8", "Picornaviridae": "#57C4C4",
                 "Dicistroviridae": "#D3758D", "Marnaviridae": "#75CC8A", "Picobirnaviridae": "#E57B4C",
                 "Fiersviridae": "#9F8BCC", "Virgaviridae": "#EDAC3A"}
TOP_N, MIN_PERCENT = 3, 0.5
BAR_W, STEP, YEAR_GAP = 0.86, 0.92, 0.20

FS_TITLE, FS_ROW, FS_TICK, FS_CBAR = 7.4, 6.9, 6.1, 5.8
FS_LABEL, FS_SCATTER_TICK, FS_LEGEND, FS_LETTER = 7.5, 7.2, 6.1, 12
FS_BARS_LEGEND, FS_BARS_MONTH, FS_BARS_LOCATION = 6.5, 7.2, 6.3

LABEL_OFFSETS = {("US", "Oct23"): (1, -8), ("DS1", "Oct23"): (-7, 8), ("EFF", "Oct23"): (14, 6),
                 ("DS2", "Oct23"): (14, 6), ("US", "Jul24"): (15, 2), ("EFF", "Jul24"): (15, 2),
                 ("DS2", "Jul24"): (14, 5), ("DS1", "Jul24"): (13, -6)}

# -----------------------------
# FUNCTIONS
# -----------------------------

def timepoint_label(timepoint):
    return f"{timepoint[:3]} {timepoint[3:]}"


def place_axes(fig, x, y_top, w, h):
    return fig.add_axes([x / FIG_W, (FIG_H - y_top - h) / FIG_H, w / FIG_W, h / FIG_H])


def read_below_detection(series):
    def parse(value):
        text = str(value).strip().replace(",", ".")
        match = re.match(r"^<\s*([\d.]+)$", text)
        return float(match.group(1)) / 2 if match else float(text)
    return series.map(parse)


def read_heatmap_data():
    df = pd.read_excel(PC_FILE, sheet_name=PC_SHEET)
    df = df[df["location_id"].isin(HEAT_LOCATIONS)].copy()
    for column, _ in HEATMAPS:
        df[column] = read_below_detection(df[column])
    return df


def format_tick(value, span):
    return f"{value:.0f}" if span >= 12 else f"{value:.1f}"


def draw_heatmap(fig, df, column, title, top, show_x):
    ax = place_axes(fig, HEAT_X, top, HEAT_W, HEAT_H)
    grid = (df.pivot(index="location_id", columns="timepoint", values=column)
              .reindex(index=HEAT_LOCATIONS, columns=TIMEPOINTS)).values.astype(float)
    n_rows, n_cols = grid.shape
    river_norm = Normalize(np.nanmin(grid[:3]), np.nanmax(grid[:3]))
    eff_norm = Normalize(np.nanmin(grid[3:]), np.nanmax(grid[3:]))

    image = np.ones((n_rows, n_cols, 3))
    for r in range(n_rows):
        norm = river_norm if r < 3 else eff_norm
        for c in range(n_cols):
            value = grid[r, c]
            image[r, c] = HEAT_CMAP(norm(value))[:3] if not np.isnan(value) else MISSING_COLOR
    ax.imshow(image, aspect="auto")
    ax.axhline(2.5, color="#999999", linewidth=1.0, linestyle=(0, (4, 2)), zorder=6)
    for timepoint in HIGHLIGHT:
        c = TIMEPOINTS.index(timepoint)
        ax.add_patch(Rectangle((c - 0.5, -0.5), 1, n_rows, fill=False, edgecolor="#1A1A1A",
                               linewidth=1.3, zorder=5))
    ax.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.0, zorder=4)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.set_xticks(range(n_cols))
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(HEAT_LOCATIONS, fontsize=FS_ROW, fontweight="bold")
    if show_x:
        ax.set_xticklabels([timepoint_label(t) for t in TIMEPOINTS], fontsize=FS_TICK, rotation=90)
        for label, timepoint in zip(ax.get_xticklabels(), TIMEPOINTS):
            if timepoint in HIGHLIGHT:
                label.set_fontweight("bold")
    else:
        ax.set_xticklabels([])
    ax.tick_params(length=0, pad=2)
    for spine in ax.spines.values():
        spine.set_color("black")
        spine.set_linewidth(0.9)
        spine.set_zorder(10)
    ax.set_title(title, fontsize=FS_TITLE, fontweight="bold", loc="left", pad=3)

    row_h = HEAT_H / n_rows
    bar_x, bar_w = HEAT_X + HEAT_W + 0.05, 0.09
    cbars = [(river_norm, top + 0.017, top + 3 * row_h - 0.06, 3),
             (eff_norm, top + 3 * row_h + 0.023, top + HEAT_H - 0.003, 2)]
    for norm, y0, y1, n_ticks in cbars:
        cax = place_axes(fig, bar_x, y0, bar_w, y1 - y0)
        colorbar = fig.colorbar(ScalarMappable(norm=norm, cmap=HEAT_CMAP), cax=cax)
        ticks = np.linspace(norm.vmin, norm.vmax, n_ticks)
        span = norm.vmax - norm.vmin
        colorbar.set_ticks(ticks)
        colorbar.set_ticklabels([format_tick(t, span) for t in ticks])
        colorbar.ax.tick_params(labelsize=FS_CBAR, length=2, pad=1.5)
        colorbar.outline.set_linewidth(0.5)


def draw_scatter(fig):
    df = pd.read_csv(UNIQUE_FILE, sep="\t")
    df = df[df["location_id"].isin(HEAT_LOCATIONS)].copy()
    df["pct_unique"] = 100 * df["n_unique_vOTUs"] / (df["n_unique_vOTUs"] + df["n_non_unique_vOTUs"])

    ax = place_axes(fig, SCATTER_BOX[0], SCATTER_BOX[1], SCATTER_BOX[2], SCATTER_BOX[3])
    for _, row in df.iterrows():
        location, timepoint = row["location_id"], row["timepoint"]
        highlighted = timepoint in HIGHLIGHT
        x, y = row["pct_unique"], row["TPM_unique_vOTUs"]
        ax.scatter(x, y, s=36 * (1.25 if highlighted else 1), color=LOC_COLORS[location],
                   marker=YEAR_MARKER[timepoint[3:]], edgecolor="black" if highlighted else "white",
                   linewidth=1.2 if highlighted else 0.6, zorder=4 if highlighted else 3)
        if highlighted:
            dark = tuple(0.6 * c for c in to_rgb(LOC_COLORS[location]))
            ax.annotate(timepoint_label(timepoint), (x, y), xytext=LABEL_OFFSETS[(location, timepoint)],
                        textcoords="offset points", ha="center", va="center",
                        fontsize=FS_LABEL - 0.2, color=dark, zorder=5)

    ax.set_yscale("function", functions=(np.sqrt, np.square))
    ax.set_xscale("function", functions=(np.sqrt, np.square))
    ax.set_ylim(0, 400_000)
    ax.set_xlim(0, 56)
    ax.set_yticks([0, 10_000, 50_000, 100_000, 200_000, 300_000])
    ax.set_yticklabels(["0", "10,000", "50,000", "100,000", "200,000", "300,000"])
    ax.set_xticks([0, 1, 5, 10, 20, 30, 40, 50])
    ax.set_xlabel("Percentage of unique vs. all vOTUs (√)", fontsize=FS_LABEL)
    ax.set_ylabel("Relative abundance of unique vOTUs (√TPM)", fontsize=FS_LABEL)
    ax.tick_params(labelsize=FS_SCATTER_TICK, pad=2)
    for spine in ax.spines.values():
        spine.set_linewidth(0.9)

    ms = 6.0
    handles = [Line2D([], [], marker="o", ls="", color=LOC_COLORS[l], ms=ms, label=LOC_LABELS[l])
               for l in HEAT_LOCATIONS]
    handles += [Line2D([], [], marker="o", ls="", color="0.55", ms=ms, label="2023"),
                Line2D([], [], marker="^", ls="", color="0.55", ms=ms, label="2024"),
                Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor="black",
                       markeredgewidth=1.2, ms=ms, label="Oct 23"),
                Line2D([], [], marker="^", ls="", markerfacecolor="white", markeredgecolor="black",
                       markeredgewidth=1.2, ms=ms, label="Jul 24")]
    ax.legend(handles=handles, frameon=False, fontsize=FS_LEGEND, loc="lower right", ncol=2,
              columnspacing=1.0, handletextpad=0.2, labelspacing=0.3, borderaxespad=0.2)


def read_family_data():
    fam = pd.read_csv(FAMILY_FILE, sep="\t")
    fam = fam[fam["location_id"].isin(BAR_LOCATIONS)].copy()
    fam["percent"] = 100 * fam["summed_TPM"] / fam.groupby("sample_id")["summed_TPM"].transform("sum")
    return fam


def top_families(rna_sample):
    top = rna_sample.nlargest(TOP_N, "percent")
    return set(top.loc[top["percent"] > MIN_PERCENT, "taxon"])


def build_stacks(fam):
    rna = fam[~fam["taxon"].isin(NON_RNA)]
    promoted = {sample: top_families(sub) for sample, sub in rna.groupby("sample_id")}
    ranked = (rna[rna["taxon"].isin(set().union(*promoted.values()))]
              .groupby("taxon")["percent"].max().sort_values(ascending=False).index.tolist())
    missing = [f for f in ranked if f not in FAMILY_COLORS]
    if missing:
        raise ValueError(f"No color defined for: {missing}")

    rows = {}
    for sample, sub in fam.groupby("sample_id"):
        values = sub.groupby("taxon")["summed_TPM"].sum()
        row = {UNCLASSIFIED_LABEL: values.get(UNCLASSIFIED_LABEL, 0.0)}
        rna_sub = sub[~sub["taxon"].isin(NON_RNA)]
        row[OTHER_LABEL] = rna_sub.loc[~rna_sub["taxon"].isin(promoted.get(sample, set())), "summed_TPM"].sum()
        for family in ranked:
            row[family] = values.get(family, 0.0) if family in promoted.get(sample, set()) else 0.0
        row[DNA_LABEL] = values.get(DNA_LABEL, 0.0)
        rows[sample] = row
    wide = pd.DataFrame(rows).T
    used = [f for f in ranked if wide[f].sum() > 0]
    order = [UNCLASSIFIED_LABEL, OTHER_LABEL] + used + [DNA_LABEL]
    return wide[order], order, used


def stack_color(category):
    if category == UNCLASSIFIED_LABEL:
        return UNCLASSIFIED_COLOR
    if category == OTHER_LABEL:
        return OTHER_COLOR
    if category == DNA_LABEL:
        return DNA_COLOR
    return FAMILY_COLORS[category]


def draw_bracket(ax, x0, x1, y, tick):
    transform = ax.get_xaxis_transform()
    ax.plot([x0, x1], [y, y], color="0.35", lw=0.8, transform=transform, clip_on=False)
    ax.plot([x0, x0], [y, y + tick], color="0.35", lw=0.8, transform=transform, clip_on=False)
    ax.plot([x1, x1], [y, y + tick], color="0.35", lw=0.8, transform=transform, clip_on=False)


def draw_bars(fig):
    fam = read_family_data()
    wide, order, used = build_stacks(fam)
    samples = fam.drop_duplicates("sample_id").set_index(["timepoint", "location_id"])["sample_id"]

    x0, y_top, w, h = BARS_BOX
    ax = place_axes(fig, x0, y_top, w, h)
    y_bracket, tick, y_month = -0.28 / h, 0.05 / h, -0.35 / h

    position, spans, year_gap_x, previous_year = 0.0, [], None, None
    for timepoint in TIMEPOINTS:
        locations = [l for l in BAR_LOCATIONS if (timepoint, l) in samples.index]
        if not locations:
            continue
        year = timepoint[3:]
        if previous_year is not None:
            gap = STEP + (YEAR_GAP if year != previous_year else 0)
            if year != previous_year:
                year_gap_x = position + gap / 2
            position += gap
        start = position
        for i, location in enumerate(locations):
            if i > 0:
                position += STEP
            row = wide.loc[samples[(timepoint, location)]]
            bottom = 0.0
            for category in order:
                ax.bar(position, row[category] / 1e6, bottom=bottom, width=BAR_W,
                       color=stack_color(category), linewidth=0, zorder=3)
                bottom += row[category] / 1e6
            ax.text(position, -0.04 / h, location, transform=ax.get_xaxis_transform(), rotation=45,
                    ha="right", va="top", fontsize=FS_BARS_LOCATION, color="0.25", rotation_mode="anchor")
        spans.append((start, position, timepoint_label(timepoint)))
        previous_year = year

    for start, end, label in spans:
        draw_bracket(ax, start - BAR_W / 2 - 0.1, end + BAR_W / 2 + 0.1, y_bracket, tick)
        ax.text((start + end) / 2, y_month, label, transform=ax.get_xaxis_transform(), ha="center",
                va="top", fontsize=FS_BARS_MONTH, color="0.25", fontweight="bold")
    ax.axvline(year_gap_x, color="0.35", lw=0.9, linestyle=(0, (2, 2)), zorder=2)

    ax.set_xticks([])
    ax.set_xlim(-0.7, position + 0.7)
    ax.set_ylim(0, 1)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
    ax.set_ylabel("Summed relative abundance (TPM x 10⁶)", fontsize=FS_LABEL)
    ax.tick_params(axis="y", labelsize=6.5, pad=2)
    for spine in ax.spines.values():
        spine.set_linewidth(0.9)
        spine.set_zorder(10)

    legend_order = [UNCLASSIFIED_LABEL, DNA_LABEL] + used + [OTHER_LABEL]
    handles = [Patch(facecolor=stack_color(c), label=c) for c in legend_order]
    legend = ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.60 / h), ncol=6,
                       fontsize=FS_BARS_LEGEND, frameon=False, columnspacing=1.0, handletextpad=0.4,
                       title=f"Top {TOP_N} RNA families per sample, >{MIN_PERCENT * 10_000:,.0f} TPM",
                       title_fontsize=7.1)
    for text in legend.get_texts():
        if text.get_text() in used:
            text.set_style("italic")

    for text, x in KEY_TEXTS:
        fig.text(x / FIG_W, (FIG_H - y_top + 0.12) / FIG_H, text, fontsize=6.1,
                 ha="left", va="bottom")

# -----------------------------
# MAIN
# -----------------------------

def main():
    fig = plt.figure(figsize=(FIG_W, FIG_H))

    heatmap_data = read_heatmap_data()
    for i, ((column, title), top) in enumerate(zip(HEATMAPS, HEAT_TOPS)):
        draw_heatmap(fig, heatmap_data, column, title, top, show_x=(i == len(HEATMAPS) - 1))
    draw_scatter(fig)
    draw_bars(fig)

    for letter, (x, y) in LETTERS.items():
        fig.text(x / FIG_W, (FIG_H - y) / FIG_H, letter, fontsize=FS_LETTER, fontweight="bold",
                 va="center", ha="left")

    fig.savefig(f"{OUTPUT_PREFIX}.pdf", dpi=300)
    fig.savefig(f"{OUTPUT_PREFIX}.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()