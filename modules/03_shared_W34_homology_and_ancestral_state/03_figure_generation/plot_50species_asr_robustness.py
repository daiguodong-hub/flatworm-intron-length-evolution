#!/usr/bin/env python3
"""Create the 50-species four-way ancestral-state robustness figure."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch


ANALYSIS_ORDER = ["MAIN_FREE", "MAIN_FIXED", "ALL_STRICT_FREE", "ALL_STRICT_FIXED"]
ANALYSIS_LABELS = ["MAIN\nfree", "MAIN\nfixed", "ALL_STRICT\nfree", "ALL_STRICT\nfixed"]
P34 = "#0072B2"
P73 = "#D55E00"
OTHER = "#009E73"
ABSENT = "#8C8C8C"
PRESENT = "#56B4E9"
INK = "#222222"
GRID = "#D9D9D9"


def panel_label(ax, label):
    ax.text(-0.08, 1.06, label, transform=ax.transAxes, fontsize=18,
            fontweight="bold", va="top", ha="left", color=INK)


def read_event_count(path: Path, dataset: str | None):
    df = pd.read_csv(path, sep="\t")
    mask = ((df["Overlap_class"] == "ALL_TARGET_CLASSES")
            & (df["Target_lineage"] == "Cestoda")
            & (df["Target_state"] == "P73"))
    if dataset is not None:
        mask &= df["Dataset"].eq(dataset)
    hit = df.loc[mask & df["Stem_event"].eq("P34_TO_P73"), "Count"]
    return int(hit.iloc[0]) if len(hit) else 0


def draw_design(ax):
    ax.set_axis_off()
    panel_label(ax, "A")
    ax.text(0.0, 1.04, "Four-analysis sensitivity design", transform=ax.transAxes,
            fontsize=14, fontweight="bold", va="top", color=INK)
    ax.text(0.0, 0.90, "50 species: 19 cestodes, 11 trematodes, 20 outgroups",
            transform=ax.transAxes, fontsize=9.5, color="#555555")
    x0, y0, w, h = 0.08, 0.16, 0.40, 0.24
    labels = [
        (0, 1, "MAIN", "6,197 sites", "free branches"),
        (1, 1, "MAIN", "6,197 sites", "fixed relative branches"),
        (0, 0, "ALL_STRICT", "6,464 sites", "free branches"),
        (1, 0, "ALL_STRICT", "6,464 sites", "fixed relative branches"),
    ]
    for col, row, title, nsites, branch in labels:
        x = x0 + col * 0.47
        y = y0 + row * 0.32
        edge = "#3C8DBC" if col == 0 else "#7A5195"
        box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.018",
                             transform=ax.transAxes, facecolor="#F8FAFC", edgecolor=edge,
                             linewidth=1.6)
        ax.add_patch(box)
        ax.text(x + 0.03, y + 0.17, title, transform=ax.transAxes,
                fontsize=10.5, fontweight="bold", color=INK)
        ax.text(x + 0.03, y + 0.10, nsites, transform=ax.transAxes, fontsize=9, color="#555555")
        ax.text(x + 0.03, y + 0.035, branch, transform=ax.transAxes, fontsize=8.3, color=edge)
    ax.text(0.08, 0.055, "Two site filters × two branch-length treatments",
            transform=ax.transAxes, fontsize=9, color="#555555")


def draw_heatmap(ax, agg):
    panel_label(ax, "B")
    ax.set_title("Posterior support for ancestral and crown states", loc="left",
                 fontsize=14, fontweight="bold", pad=18, color=INK)
    columns = [
        ("Trematoda", "P34", "Parent_P34_given_present", "Trematoda 34\nancestor P34"),
        ("Trematoda", "P34", "Child_P34_given_present", "Trematoda 34\ncrown P34"),
        ("Cestoda", "P34", "Parent_P34_given_present", "Cestoda 34\nancestor P34"),
        ("Cestoda", "P34", "Child_P34_given_present", "Cestoda 34\ncrown P34"),
        ("Cestoda", "P73", "Parent_POTHER_given_present", "Cestoda 73\nancestor OTHER"),
        ("Cestoda", "P73", "Parent_P34_given_present", "Cestoda 73\nancestor P34"),
        ("Cestoda", "P73", "Child_P73_given_present", "Cestoda 73\ncrown P73"),
    ]
    matrix = np.zeros((4, len(columns)))
    for i, analysis in enumerate(ANALYSIS_ORDER):
        for j, (lineage, target, metric, _) in enumerate(columns):
            row = agg[(agg.Analysis == analysis) & (agg.Target_lineage == lineage)
                      & (agg.Target_state == target)].iloc[0]
            matrix[i, j] = float(row[metric])
    cmap = LinearSegmentedColormap.from_list("pubblue", ["#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"])
    im = ax.imshow(matrix, aspect="auto", cmap=cmap, vmin=0, vmax=1)
    for i in range(4):
        for j in range(len(columns)):
            color = "white" if matrix[i, j] >= 0.68 else INK
            ax.text(j, i, f"{matrix[i,j]:.2f}", ha="center", va="center",
                    fontsize=9.5, fontweight="bold" if j in (0,1,2,3,4,6) else "normal", color=color)
    ax.set_yticks(range(4), ANALYSIS_LABELS, fontsize=9.5)
    ax.set_xticks(range(len(columns)), [c[3] for c in columns], fontsize=8.4)
    ax.tick_params(axis="x", top=True, bottom=False, labeltop=True, labelbottom=False, length=0, pad=7)
    ax.tick_params(axis="y", length=0)
    for x in (1.5, 3.5):
        ax.axvline(x, color="white", linewidth=4)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cb = plt.colorbar(im, ax=ax, fraction=0.027, pad=0.025)
    cb.set_label("Mean posterior probability", fontsize=9)
    cb.ax.tick_params(labelsize=8)


def stacked_pairs(ax, rowset, length=True):
    width = 0.34
    centers = np.arange(4) * 2.0
    positions = np.ravel(np.column_stack((centers - width/1.7, centers + width/1.7)))
    labels = []
    if length:
        states = [("P34_given_present", P34, "P34"), ("P73_given_present", P73, "P73"),
                  ("POTHER_given_present", OTHER, "OTHER")]
    else:
        states = [("P_absent", ABSENT, "Absent"), ("P_present", PRESENT, "Present")]
    for i, analysis in enumerate(ANALYSIS_ORDER):
        row = rowset[rowset.Analysis == analysis].iloc[0]
        for k, role in enumerate(("Parent", "Child")):
            bottom = 0.0
            for suffix, color, name in states:
                value = float(row[f"{role}_{suffix}"])
                ax.bar(positions[2*i+k], value, width=width, bottom=bottom,
                       color=color, edgecolor="white", linewidth=0.5,
                       label=name if i == 0 and k == 0 else None)
                bottom += value
            labels.append("Anc." if k == 0 else "Crown")
    ax.set_xticks(positions, labels, fontsize=7.8)
    for i, center in enumerate(centers):
        ax.text(center, -0.17, ANALYSIS_LABELS[i].replace("\n", " "), ha="center", va="top",
                fontsize=8.2, transform=ax.get_xaxis_transform())
    ax.set_ylim(0, 1)
    ax.set_ylabel("Mean posterior probability", fontsize=9)
    ax.set_yticks([0, .25, .5, .75, 1])
    ax.grid(axis="y", color=GRID, linewidth=0.7)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, ncol=len(states), fontsize=8.5, loc="upper center",
              bbox_to_anchor=(0.5, 1.13))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--posterior-long", type=Path, required=True)
    ap.add_argument("--free-events", type=Path, required=True)
    ap.add_argument("--fixed-main-events", type=Path, required=True)
    ap.add_argument("--fixed-strict-events", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--prefix", default="Figure_50species_ASR_robustness_v1")
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    data = pd.read_csv(args.posterior_long, sep="\t")
    agg = data[data.Overlap_class == "ALL_TARGET_CLASSES"].copy()
    events = [
        read_event_count(args.free_events, "MAIN"),
        read_event_count(args.fixed_main_events, None),
        read_event_count(args.free_events, "ALL_STRICT"),
        read_event_count(args.fixed_strict_events, None),
    ]

    mpl.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9.5,
        "axes.edgecolor": INK, "axes.labelcolor": INK,
        "xtick.color": INK, "ytick.color": INK,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    fig = plt.figure(figsize=(16.8, 12.2), facecolor="white")
    gs = fig.add_gridspec(3, 2, width_ratios=[1.0, 1.62], height_ratios=[0.88, 1.12, 1.0],
                          left=0.06, right=0.975, top=0.94, bottom=0.085, wspace=0.26, hspace=0.55)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0:2, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[2, 0])
    ax_e = fig.add_subplot(gs[2, 1])

    draw_design(ax_a)
    draw_heatmap(ax_b, agg)

    cest73 = agg[(agg.Target_lineage == "Cestoda") & (agg.Target_state == "P73")]
    panel_label(ax_c, "C")
    ax_c.set_title("Cestoda-73 length-state shift", loc="left", fontsize=13,
                   fontweight="bold", pad=22, color=INK)
    stacked_pairs(ax_c, cest73, length=True)

    panel_label(ax_d, "D")
    ax_d.set_title("Cestoda-73 intron-presence uncertainty", loc="left", fontsize=13,
                   fontweight="bold", pad=22, color=INK)
    stacked_pairs(ax_d, cest73, length=False)

    panel_label(ax_e, "E")
    ax_e.set_title("High-confidence P34→P73 stem candidates", loc="left",
                   fontsize=13, fontweight="bold", pad=14, color=INK)
    x = np.arange(4)
    colors = ["#3C8DBC", "#7A5195", "#3C8DBC", "#7A5195"]
    bars = ax_e.bar(x, events, width=0.62, color=colors, edgecolor="white")
    denominators = [1238, 1238, 1276, 1276]
    for bar, count, den in zip(bars, events, denominators):
        ax_e.text(bar.get_x()+bar.get_width()/2, max(count, 0)+0.18,
                  f"{count}\n({100*count/den:.2f}%)", ha="center", va="bottom", fontsize=9)
    ax_e.set_xticks(x, ANALYSIS_LABELS, fontsize=9)
    ax_e.set_ylabel("Number of sites", fontsize=9)
    ax_e.set_ylim(0, max(6, max(events)+1.8))
    ax_e.grid(axis="y", color=GRID, linewidth=0.7)
    ax_e.set_axisbelow(True)
    ax_e.spines[["top", "right"]].set_visible(False)
    ax_e.text(0.53, 0.76,
              "Robust result\n\nAncestor length state:\nOTHER dominates in all four analyses\n\n"
              "P34 precursor probability:\n0.042–0.077\n\n"
              "Cestoda-crown P73 probability:\n0.549–0.727",
              transform=ax_e.transAxes, fontsize=10, va="top", ha="left",
              bbox=dict(boxstyle="round,pad=0.55", facecolor="#F5F9FC", edgecolor="#7F8C8D"))

    fig.suptitle("Robustness of 34- and 73-bp intron-state reconstruction across 50 species",
                 x=0.06, ha="left", fontsize=18, fontweight="bold", color=INK)
    fig.text(0.06, 0.035,
             "Ancestor = ANC_CESTODA_TREMATODA; crown = the focal lineage crown ancestor. "
             "Length-state probabilities are conditional on intron presence. Hard calls use posterior ≥ 0.70.",
             fontsize=9, color="#555555", ha="left")

    base = args.output_dir / args.prefix
    fig.savefig(f"{base}.pdf", bbox_inches="tight")
    fig.savefig(f"{base}.svg", bbox_inches="tight")
    fig.savefig(f"{base}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{base}.tif", dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)

    with Path(f"{base}_plot_data.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Analysis", "P34_to_P73_candidates", "Cestoda73_target_sites", "Percent"])
        for label, count, den in zip(ANALYSIS_ORDER, events, denominators):
            writer.writerow([label, count, den, f"{100*count/den:.6f}"])


if __name__ == "__main__":
    main()
