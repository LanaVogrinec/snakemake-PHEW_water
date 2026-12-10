import colorsys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["svg.fonttype"] = "none"
matplotlib.rcParams["font.family"] = "DejaVu Sans"
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D

# -----------------------------
# INPUT
# -----------------------------

NMDS_FILE = "NMDS_coordinates.tsv"
DISPERSION_FILE = "location_dispersion.tsv"
PERMANOVA_FILE = "permanova_timepoint_and_pairwise.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_PREFIX = "fig3_final"

# -----------------------------
# PARAMETERS
# -----------------------------

LOCATIONS = ["US", "INF", "EFF", "DS1", "DS2"]
LEGEND_LABELS = {"US": "Upstream (US)", "INF": "Influent (INF)", "EFF": "Effluent (EFF)",
                 "DS1": "Downstream 1 (DS1)", "DS2": "Downstream 2 (DS2)"}
BASE_COLOR = {"US": "#3B6FA0", "INF": "#9E9E9E", "EFF": "#E0A22D", "DS1": "#8FC63F", "DS2": "#2E7D32"}
YEAR_MARKER = {2023: "o", 2024: "^"}
X_AXIS, Y_AXIS = "NMDS2", "NMDS1"
SCATTER_S = 95
CENTROID_SIZE = 17
CENTROID_WIDTH = 2.8
CENTROID_INNER_WIDTH = 0.4
CENTROID_ALPHA = 0.8
CENTROID_Z = 2
FIGSIZE = (15.8, 5.9)
WIDTH_RATIOS = [2.2, 1]
WSPACE = 0.62

# -----------------------------
# FUNCTIONS
# -----------------------------

def darken(hex_color, factor=0.5):
    h = hex_color.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))
    hue, light, sat = colorsys.rgb_to_hls(r, g, b)
    return colorsys.hls_to_rgb(hue, max(0, light * factor), sat)


def centroid_style(color):
    outer = dict(marker=(8, 2, 0), markersize=CENTROID_SIZE, markeredgewidth=CENTROID_WIDTH,
                 markeredgecolor=color, linestyle="none", alpha=CENTROID_ALPHA)
    inner = dict(marker=(8, 2, 0), markersize=CENTROID_SIZE - 1.5, markeredgewidth=CENTROID_INNER_WIDTH,
                 markeredgecolor="black", linestyle="none")
    return outer, inner


def overlap(a, b):
    w = min(a[2], b[2]) - max(a[0], b[0])
    h = min(a[3], b[3]) - max(a[1], b[1])
    return max(w, 0) * max(h, 0)


def place_dispersion_labels(ax, df, centroids, annotations):
    ax.figure.canvas.draw()
    k = 72.0 / ax.figure.dpi
    pts = ax.transData.transform(df[[X_AXIS, Y_AXIS]].values) * k
    obstacles = [(x - 6, y - 6, x + 6, y + 6) for x, y in pts]
    obstacles += [(x + 4, y + 3, x + 22, y + 13) for x, y in pts]
    bbox = ax.get_window_extent()
    axis_box = (bbox.x0 * k, bbox.y0 * k, bbox.x1 * k, bbox.y1 * k)
    centers = {loc: ax.transData.transform(centroids[[X_AXIS, Y_AXIS]].loc[loc].values) * k for loc in LOCATIONS}
    width, height = 30, 13
    placed = []
    for loc in sorted(LOCATIONS, key=lambda l: -annotations[l][1]):
        cx, cy = centers[loc]
        best = None
        for radius in (13, 18, 24, 30, 38):
            for angle in range(0, 360, 20):
                dx, dy = radius * np.cos(np.radians(angle)), radius * np.sin(np.radians(angle))
                ha = "left" if dx > 4 else "right" if dx < -4 else "center"
                x0 = cx + dx - (0 if ha == "left" else width if ha == "right" else width / 2)
                box = (x0, cy + dy - height / 2, x0 + width, cy + dy + height / 2)
                if box[0] < axis_box[0] + 2 or box[2] > axis_box[2] - 2 or box[1] < axis_box[1] + 2 or box[3] > axis_box[3] - 2:
                    continue
                score = sum(overlap(box, o) for o in obstacles) + 3 * sum(overlap(box, p) for p in placed)
                for other, (qx, qy) in centers.items():
                    if other != loc:
                        score += overlap(box, (qx - 11, qy - 11, qx + 11, qy + 11)) * 2
                score += overlap(box, (cx - 11, cy - 11, cx + 11, cy + 11)) * 2 + radius * 0.15
                if best is None or score < best[0]:
                    best = (score, dx, dy, ha, box)
        _, dx, dy, ha, box = best
        annotation = annotations[loc][0]
        annotation.xyann = (dx, dy)
        annotation.set_ha(ha)
        placed.append(box)


def plot_nmds(ax, df, centroids, dispersion):
    annotations = {}
    for loc in LOCATIONS:
        sub = df[df["location_id"] == loc]
        color, text_color = BASE_COLOR[loc], darken(BASE_COLOR[loc])
        cx, cy = centroids[[X_AXIS, Y_AXIS]].loc[loc]
        for _, row in sub.iterrows():
            ax.plot([row[X_AXIS], cx], [row[Y_AXIS], cy], color="0.75", linewidth=1.0, zorder=1)
        for year, marker in YEAR_MARKER.items():
            s = sub[sub["year"] == year]
            ax.scatter(s[X_AXIS], s[Y_AXIS], marker=marker, s=SCATTER_S, facecolor=color,
                       edgecolor="black", linewidth=0.83, zorder=3)
        for _, row in sub.iterrows():
            ax.annotate(row["month"][:3].capitalize(), (row[X_AXIS], row[Y_AXIS]), textcoords="offset points",
                        xytext=(6, 5), fontsize=9, color=text_color, zorder=4)
        outer, inner = centroid_style(color)
        ax.plot([cx], [cy], zorder=CENTROID_Z, **outer)
        ax.plot([cx], [cy], zorder=CENTROID_Z + 0.05, **inner)
        annotations[loc] = (ax.annotate(f"{dispersion[loc]:.2f}", (cx, cy), textcoords="offset points",
                                        xytext=(0, 0), va="center", fontsize=12, fontweight="bold",
                                        color=text_color, zorder=6,
                                        path_effects=[pe.withStroke(linewidth=2.5, foreground="white")]),
                            dispersion[loc])

    ax.set_xlabel(X_AXIS, fontsize=13)
    ax.set_ylabel(Y_AXIS, fontsize=13)
    ax.tick_params(labelsize=11)

    handles = [tuple(Line2D([0], [0], **style) for style in centroid_style(BASE_COLOR[loc])) for loc in LOCATIONS]
    year_handles = [Line2D([0], [0], marker=marker, color="none", markerfacecolor="0.5", markeredgecolor="black",
                           markersize=9.2, label=str(year)) for year, marker in YEAR_MARKER.items()]
    legend_style = dict(frameon=False, fontsize=10, title_fontsize=12, handletextpad=0.6, labelspacing=0.8,
                        alignment="left", loc="upper left")
    location_legend = ax.legend(handles=handles, labels=[LEGEND_LABELS[l] for l in LOCATIONS], title="Location ID",
                                bbox_to_anchor=(1.02, 0.80), handler_map={tuple: HandlerTuple(ndivide=1, pad=0)},
                                **legend_style)
    ax.add_artist(location_legend)
    ax.legend(handles=year_handles, title="Year", bbox_to_anchor=(1.02, 0.36), **legend_style)
    return annotations


def plot_heatmap(ax, permanova):
    pairwise = permanova[(permanova["dataset"] == "all_without_INF") & (permanova["PERMANOVA_type"] == "pairwise")]
    r2 = {frozenset(c.split(" vs ")): r for c, r in zip(pairwise["comparison"], pairwise["R2"])}
    rows, columns = ["DS1", "DS2", "EFF"], ["US", "DS1", "DS2"]
    matrix = np.full((3, 3), np.nan)
    for i, row in enumerate(rows):
        for j, column in enumerate(columns):
            if j <= i and row != column:
                matrix[i, j] = r2[frozenset((row, column))]
    image = ax.pcolormesh(np.ma.masked_invalid(matrix), cmap=plt.get_cmap("BuPu"), vmin=0,
                          vmax=np.nanmax(matrix) * 1.05, edgecolors="white", linewidth=2.5)
    ax.invert_yaxis()
    ax.set_aspect("equal")
    for i in range(3):
        for j in range(3):
            if not np.isnan(matrix[i, j]):
                ax.text(j + .5, i + .5, f"{matrix[i, j]:.2f}", ha="center", va="center", fontsize=12,
                        fontweight="bold", color="white" if matrix[i, j] > np.nanmax(matrix) * .55 else "black")
    ax.set_xticks(np.arange(3) + .5)
    ax.set_xticklabels(columns, fontsize=12)
    ax.set_yticks(np.arange(3) + .5)
    ax.set_yticklabels(rows, fontsize=12)
    for label, loc in zip(ax.get_xticklabels(), columns):
        label.set_color(BASE_COLOR[loc])
        label.set_fontweight("bold")
    for label, loc in zip(ax.get_yticklabels(), rows):
        label.set_color(BASE_COLOR[loc])
        label.set_fontweight("bold")
    ax.tick_params(bottom=False, left=False)
    colorbar = plt.colorbar(image, ax=ax, fraction=0.045, pad=0.06, shrink=0.8)
    colorbar.ax.set_title("R²", fontsize=12, pad=14)
    colorbar.ax.tick_params(labelsize=11)


# -----------------------------
# MAIN
# -----------------------------

def main():
    df = pd.read_csv(NMDS_FILE, sep="\t")
    dispersion = pd.read_csv(DISPERSION_FILE, sep="\t").set_index("location_id")["mean_dispersion"]
    permanova = pd.read_csv(PERMANOVA_FILE, sep="\t")
    centroids = df.groupby("location_id")[["NMDS1", "NMDS2"]].mean()

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=FIGSIZE, gridspec_kw={"width_ratios": WIDTH_RATIOS})
    annotations = plot_nmds(ax_a, df, centroids, dispersion)
    plot_heatmap(ax_b, permanova)
    ax_a.text(-0.08, 1.05, "a", transform=ax_a.transAxes, fontsize=19, fontweight="bold")
    ax_b.text(-0.15, 1.05, "b", transform=ax_b.transAxes, fontsize=19, fontweight="bold")
    fig.subplots_adjust(wspace=WSPACE)
    place_dispersion_labels(ax_a, df, centroids, annotations)
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUTPUT_PREFIX}.{ext}", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()