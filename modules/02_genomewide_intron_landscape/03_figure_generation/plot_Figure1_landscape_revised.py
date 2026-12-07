#!/usr/bin/env python3
"""Redraw Figure 1 as a tree-aligned, genome-wide short-intron landscape.

Inputs: exact-length counts, 50-species Newick tree, and species-group table.
Outputs: publication-size PNG/TIFF/PDF, plot-data tables, QC, and species key.
Uses only the Python standard library plus Pillow (no pandas/matplotlib).
"""
from __future__ import annotations

import argparse
import csv
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


GROUP_COLORS = {
    "Cestoda": "#D55E00", "Trematoda": "#0072B2", "Nematoda": "#009E73",
    "Tricladida": "#CC79A7", "Macrostomorpha": "#7B61A8", "Polycladida": "#56B4E9",
    "Monogenea": "#A63D40", "Annelida": "#A67C00", "Vertebrata": "#4D908E",
}
GENOME_RESOURCE = {
    "EgG3": "Newly sequenced, assembled and annotated",
    "EcG6": "Newly sequenced, assembled and annotated",
    "Eshi": "Newly sequenced, assembled and annotated",
    "Emul": "Resequenced, reassembled and reannotated",
}
RESOURCE_COLOR = {"new": "#5A9F68", "updated": "#8A63B8"}


class Node:
    def __init__(self, name="", length=0.0, children=None):
        self.name = name
        self.length = length
        self.children = children or []
        self.x = self.y = 0.0


def parse_newick(text):
    tokens = [x.strip() for x in re.findall(r"\(|\)|,|:|;|[^(),:;]+", text) if x.strip()]
    i = 0

    def subtree():
        nonlocal i
        if tokens[i] == "(":
            i += 1
            children = [subtree()]
            while i < len(tokens) and tokens[i] == ",":
                i += 1
                children.append(subtree())
            if i >= len(tokens) or tokens[i] != ")":
                raise ValueError("Malformed Newick tree")
            i += 1
            name = ""
            if i < len(tokens) and tokens[i] not in {":", ",", ")", ";"}:
                name = tokens[i]
                i += 1
            n = Node(name, children=children)
        else:
            n = Node(tokens[i])
            i += 1
        if i < len(tokens) and tokens[i] == ":":
            i += 1
            n.length = float(tokens[i])
            i += 1
        return n

    root = subtree()
    return root


def iter_tips(n):
    if not n.children:
        yield n
    else:
        for c in n.children:
            yield from iter_tips(c)


def set_tree_layout(root, y_by_name):
    def walk(n, x=0.0):
        n.x = x
        if n.children:
            for c in n.children:
                walk(c, x + max(c.length, 0.00001))
            n.y = sum(c.y for c in n.children) / len(n.children)
        else:
            n.y = y_by_name[n.name]
    walk(root)


def load_font(size, bold=False):
    candidates = [
        "C:/Windows/Fonts/arialbd.ttf" if bold else "C:/Windows/Fonts/arial.ttf",
        "C:/Windows/Fonts/segoeuib.ttf" if bold else "C:/Windows/Fonts/segoeui.ttf",
        "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf",
    ]
    for f in candidates:
        try:
            return ImageFont.truetype(f, size)
        except OSError:
            pass
    return ImageFont.load_default()


def lerp_color(stops, x):
    x = min(1.0, max(0.0, x))
    for j in range(len(stops) - 1):
        p0, c0 = stops[j]
        p1, c1 = stops[j + 1]
        if x <= p1:
            t = (x - p0) / (p1 - p0) if p1 != p0 else 0
            return tuple(round(c0[k] + t * (c1[k] - c0[k])) for k in range(3))
    return stops[-1][1]


VIRIDIS = [
    (0.0, (250, 249, 246)), (0.12, (218, 230, 226)), (0.35, (111, 190, 164)),
    (0.60, (39, 143, 143)), (0.82, (54, 96, 141)), (1.0, (68, 1, 84)),
]


def read_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", required=True, help="Species_code, Length_nt, Count TSV")
    p.add_argument("--tree", required=True, help="50-tip Newick tree")
    p.add_argument("--groups", required=True, help="Species, Group TSV")
    p.add_argument("--outdir", required=True)
    p.add_argument("--prefix", default="Figure1_length_landscape_revised")
    p.add_argument("--max-length", type=int, default=120)
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("--expected-species", type=int, default=50)
    return p.parse_args()


def main():
    a = read_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    groups = {}
    with open(a.groups, encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            groups[r["Species"].strip()] = r["Group"].strip()
    root = parse_newick(Path(a.tree).read_text(encoding="utf-8").strip())
    tips = list(iter_tips(root))
    species = [t.name for t in tips]
    if len(species) != a.expected_species or set(species) != set(groups):
        raise SystemExit(f"Tree/group mismatch: tree={len(species)}, groups={len(groups)}")

    counts = {s: Counter() for s in species}
    totals = Counter()
    rows = 0
    with open(a.counts, encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = set(reader.fieldnames or [])
        if not {"Species_code", "Length_nt", "Count"} <= fields:
            raise SystemExit(f"Unexpected count-table columns: {reader.fieldnames}")
        for r in reader:
            s = r["Species_code"].strip()
            if s not in counts:
                continue
            length, n = int(float(r["Length_nt"])), int(float(r["Count"]))
            if length < 1 or n < 0:
                continue
            counts[s][length] += n
            totals[s] += n
            rows += 1
    if any(totals[s] == 0 for s in species):
        raise SystemExit("At least one species has no intron counts")

    # Figure geometry, pixels at final 300-dpi publication size (~13 x 9 in).
    W, H, dpi = 3900, 2700, a.dpi
    img = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(img)
    f_title, f_panel, f_label = load_font(54, True), load_font(38, True), load_font(22)
    f_small, f_tiny, f_code = load_font(20), load_font(17), load_font(18, True)
    d.text((W // 2, 55), "Genome-wide intron-length landscapes across 50 species", fill="#18212B", font=f_title, anchor="ma")

    top, bottom = 330, 2310
    row_h = (bottom - top) / len(species)
    y_by = {s: bottom - (i + 0.5) * row_h for i, s in enumerate(species)}
    set_tree_layout(root, y_by)
    max_depth = max(t.x for t in tips)
    # Panel A: phylogeny, colored group band and in-house genome resource markers.
    d.text((75, 185), "A  Phylogeny and genome resources", fill="#1E2934", font=f_panel)
    tx0, tx1, label_x = 95, 735, 770
    scale = (tx1 - tx0) / max_depth if max_depth else 1

    def draw_tree(n):
        x = tx0 + n.x * scale
        if n.children:
            ys = [c.y for c in n.children]
            d.line((x, min(ys), x, max(ys)), fill="#39434D", width=2)
            for c in n.children:
                cx = tx0 + c.x * scale
                d.line((x, c.y, cx, c.y), fill="#39434D", width=2)
                draw_tree(c)
        else:
            d.line((x, n.y, tx1 + 8, n.y), fill="#AAB1B7", width=1)
            d.text((label_x, n.y), n.name, fill="#26313A", font=f_code, anchor="lm")
    draw_tree(root)
    d.text((1100, 250), "Group", fill="#404A54", font=f_small, anchor="mm")
    d.text((1215, 250), "Genome resource", fill="#404A54", font=f_small, anchor="mm")
    for s in species:
        y = y_by[s]
        gc = GROUP_COLORS.get(groups[s], "#777777")
        d.rectangle((1084, y - 11, 1110, y + 11), fill=gc)
        if s in GENOME_RESOURCE:
            color = RESOURCE_COLOR["updated" if s == "Emul" else "new"]
            d.ellipse((1198, y - 9, 1216, y + 9), fill=color, outline="white", width=1)
    # Group legend and resource key below tree.
    legend_y = 2380
    d.text((78, legend_y), "Lineage", fill="#303A43", font=f_small)
    lx, ly = 190, legend_y + 3
    for g in sorted(set(groups.values())):
        d.rectangle((lx, ly, lx + 20, ly + 20), fill=GROUP_COLORS.get(g, "#777777"))
        d.text((lx + 27, ly + 1), g, fill="#303A43", font=f_tiny)
        lx += 150 if len(g) < 12 else 190
    d.ellipse((78, 2440, 96, 2458), fill=RESOURCE_COLOR["new"])
    d.text((105, 2441), "Newly sequenced, assembled and annotated genomes", fill="#303A43", font=f_tiny)
    d.ellipse((78, 2480, 96, 2498), fill=RESOURCE_COLOR["updated"])
    d.text((105, 2481), "Resequenced, reassembled and reannotated genome", fill="#303A43", font=f_tiny)

    # Panel B: full-genome-denominator heatmap; sparse table omissions display as zero.
    x0, x1 = 1460, 2760
    d.text((x0, 185), "B  Short-intron frequency by species", fill="#1E2934", font=f_panel)
    cell_w = (x1 - x0) / a.max_length
    denom = max(totals.values())
    # Fixed scale: 0–8% of all introns, clipped only above 8%.
    hmax = 0.08
    for s in species:
        y = y_by[s]
        y0, y1 = round(y - row_h / 2), round(y + row_h / 2)
        for length in range(1, a.max_length + 1):
            frac = counts[s].get(length, 0) / totals[s]
            color = lerp_color(VIRIDIS, min(frac / hmax, 1.0))
            xa = round(x0 + (length - 1) * cell_w)
            xb = round(x0 + length * cell_w + 0.2)
            d.rectangle((xa, y0, xb, y1), fill=color)
    for length in [1, 20, 34, 40, 60, 73, 80, 100, 120]:
        x = x0 + (length - 0.5) * cell_w
        d.line((x, bottom + 4, x, bottom + 15), fill="#404A54", width=2)
        d.text((x, bottom + 25), str(length), fill="#303A43", font=f_tiny, anchor="ma")
    d.text(((x0 + x1) / 2, bottom + 62), "Intron length (nt)", fill="#303A43", font=f_small, anchor="ma")
    # Reference windows marked on the heatmap.
    for lo, hi, col, lab in [(30, 39, "#1E6DA8", "~34 nt"), (68, 78, "#B84C00", "~73 nt")]:
        xa, xb = x0 + (lo - 1) * cell_w, x0 + hi * cell_w
        d.rectangle((xa, top - 22, xb, top - 8), fill=col)
        d.text(((xa + xb) / 2, top - 27), lab, fill=col, font=f_tiny, anchor="ms")
    # Heat scale.
    cbx, cby, cbw, cbh = 2790, 485, 33, 520
    for j in range(cbh):
        c = lerp_color(VIRIDIS, 1 - j / (cbh - 1))
        d.line((cbx, cby + j, cbx + cbw, cby + j), fill=c, width=1)
    d.rectangle((cbx, cby, cbx + cbw, cby + cbh), outline="#56616B", width=1)
    d.text((cbx + 48, cby), "8%", fill="#303A43", font=f_tiny, anchor="lm")
    d.text((cbx + 48, cby + cbh / 2), "4%", fill="#303A43", font=f_tiny, anchor="lm")
    d.text((cbx + 48, cby + cbh), "0%", fill="#303A43", font=f_tiny, anchor="lm")
    d.multiline_text((cbx - 8, cby - 100), "Fraction of all\nintrons", fill="#404A54", font=f_tiny, spacing=3)

    # Panel C: equally weighted species means for the two focal lineages.
    px0, px1, py0, py1 = 2970, 3790, top + 120, bottom - 30
    d.text((px0, 185), "C  Focal-lineage profiles", fill="#1E2934", font=f_panel)
    d.text((px0, 245), "Species-balanced mean; denominator = all introns", fill="#59636D", font=f_small)
    xlo, xhi = 1, a.max_length
    # Mean per-species exact-length fraction, then smooth over a 5-nt window.
    profiles = {}
    for group in ["Trematoda", "Cestoda"]:
        members = [s for s in species if groups[s] == group]
        vals = []
        for nt in range(1, a.max_length + 1):
            vals.append(sum(counts[s].get(nt, 0) / totals[s] for s in members) / len(members))
        smoothed = []
        for i in range(a.max_length):
            lo, hi = max(0, i - 2), min(a.max_length, i + 3)
            smoothed.append(sum(vals[lo:hi]) / (hi - lo))
        profiles[group] = (members, vals, smoothed)
    ymax = max(v for _, _, vs in profiles.values() for v in vs) * 1.15
    ymax = max(ymax, 0.01)

    def xp(nt): return px0 + (nt - xlo) * (px1 - px0) / (xhi - xlo)
    def yp(v): return py1 - v * (py1 - py0) / ymax
    for nt in range(0, 121, 20):
        x = xp(max(1, nt))
        d.line((x, py0, x, py1), fill="#E6E9EC", width=1)
        d.text((x, py1 + 22), str(nt), fill="#303A43", font=f_tiny, anchor="ma")
    for j in range(5):
        frac = ymax * j / 4
        y = yp(frac)
        d.line((px0, y, px1, y), fill="#E6E9EC", width=1)
        d.text((px0 - 18, y), f"{frac*100:.1f}%", fill="#303A43", font=f_tiny, anchor="rm")
    # Peak ranges as pale background bands.
    for lo, hi, fill in [(30, 39, "#EAF3F8"), (68, 78, "#FBF0E8")]:
        d.rectangle((xp(lo), py0, xp(hi), py1), fill=fill)
    # redraw grid over bands
    for nt in range(0, 121, 20):
        x = xp(max(1, nt)); d.line((x, py0, x, py1), fill="#E1E5E8", width=1)
    for j in range(5):
        y = yp(ymax * j / 4); d.line((px0, y, px1, y), fill="#E1E5E8", width=1)
    for group in ["Trematoda", "Cestoda"]:
        _, _, vals = profiles[group]
        col = GROUP_COLORS[group]
        points = [(xp(nt), yp(v)) for nt, v in enumerate(vals, 1)]
        d.line(points, fill=col, width=7, joint="curve")
    d.rectangle((px0, py0, px1, py1), outline="#59636D", width=2)
    d.text(((px0 + px1) / 2, py1 + 62), "Intron length (nt)", fill="#303A43", font=f_small, anchor="ma")
    # Line legend.
    legend_y2 = py1 + 115
    for j, group in enumerate(["Trematoda", "Cestoda"]):
        xx = px0 + j * 300
        d.line((xx, legend_y2 + 8, xx + 45, legend_y2 + 8), fill=GROUP_COLORS[group], width=7)
        d.text((xx + 58, legend_y2), group, fill="#303A43", font=f_small)
    # Footer explicitly states normalization and peak-window meaning.
    footer = ("Heatmap and curves show per-species fractions of all introns; group curves weight each species equally. "
              "Shaded/outlined ranges indicate 30–39 nt and 68–78 nt classes. Values describe frequency, not statistical tests.")
    d.text((80, 2615), footer, fill="#4F5963", font=f_tiny)

    prefix = out / a.prefix
    img.save(str(prefix) + ".png", dpi=(dpi, dpi), optimize=True)
    img.save(str(prefix) + ".tif", dpi=(dpi, dpi), compression="tiff_lzw")
    img.save(str(prefix) + ".pdf", resolution=dpi, save_all=False)

    # Save transparent input summaries for reproducibility and QC.
    with open(str(prefix) + "_plot_data.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["Species", "Group", "Total_introns", "Length_nt", "Count", "Fraction_of_all_introns"])
        for s in species:
            for nt in range(1, a.max_length + 1):
                n = counts[s].get(nt, 0)
                w.writerow([s, groups[s], totals[s], nt, n, f"{n/totals[s]:.10g}"])
    with open(str(prefix) + "_species_key.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["Species_code", "Group", "Genome_resource_note"])
        for s in species:
            w.writerow([s, groups[s], GENOME_RESOURCE.get(s, "")])
    with open(str(prefix) + "_run_qc.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["Metric", "Value"])
        for key, value in [
            ("Run_status", "PASS"), ("Species", len(species)), ("Species_tree_tips", len(tips)),
            ("Length_count_rows_used", rows), ("Total_introns", sum(totals.values())),
            ("Heatmap_length_range_nt", f"1-{a.max_length}"), ("Heatmap_denominator", "all introns per species"),
            ("Group_profile_denominator", "all introns per species; equal species weighting"),
            ("Cestoda_species", sum(groups[s] == "Cestoda" for s in species)),
            ("Trematoda_species", sum(groups[s] == "Trematoda" for s in species)),
            ("Genome_resource_marked", ",".join(sorted(GENOME_RESOURCE))),
            ("Output_resolution_dpi", dpi),
        ]:
            w.writerow([key, value])
    print(f"PASS: species={len(species)} introns={sum(totals.values())} rows={rows}")
    print(f"PDF: {prefix}.pdf")


if __name__ == "__main__":
    main()

