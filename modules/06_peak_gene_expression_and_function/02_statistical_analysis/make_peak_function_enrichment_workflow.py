#!/usr/bin/env python3
"""Draw the data-processing workflow for peak-intron functional enrichment."""

from __future__ import annotations

import argparse
import shutil
import subprocess
from pathlib import Path

from PIL import Image
from reportlab.graphics import renderPDF, renderPM, renderSVG
from reportlab.graphics.shapes import Circle, Drawing, Line, Polygon, Rect, String
from reportlab.lib.colors import Color, HexColor, white


BLUE = HexColor("#0072B2")
GREEN = HexColor("#009E73")
PURPLE = HexColor("#7B4F9D")
ORANGE = HexColor("#D55E00")
DARK = HexColor("#252525")
MID = HexColor("#666666")
LIGHT = HexColor("#D9D9D9")
PALE_BLUE = HexColor("#E8F4FA")
PALE_GREEN = HexColor("#E8F6F1")
PALE_PURPLE = HexColor("#F1EAF6")
PALE_ORANGE = HexColor("#FCEEE7")
PALE_GRAY = HexColor("#F5F5F5")


def parse_args():
    p = argparse.ArgumentParser(description="Draw the functional-enrichment data-processing workflow.")
    p.add_argument("--output-prefix", default="Figure_Peak_Function_Enrichment_Workflow_v1")
    p.add_argument("--png-dpi", type=int, default=150)
    p.add_argument("--tiff-dpi", type=int, default=300)
    return p.parse_args()


def text(d, x, y, value, size=10, color=DARK, bold=False, anchor="start"):
    d.add(String(x, y, str(value), fontName="Helvetica-Bold" if bold else "Helvetica",
                 fontSize=size, fillColor=color, textAnchor=anchor))


def wrap(d, x, y, value, width, size=10, leading=14, color=DARK, bold=False, anchor="start"):
    words = str(value).split()
    lines, current, n = [], [], 0
    for word in words:
        extra = len(word) + (1 if current else 0)
        if current and n + extra > width:
            lines.append(" ".join(current))
            current, n = [word], len(word)
        else:
            current.append(word)
            n += extra
    if current:
        lines.append(" ".join(current))
    for i, line in enumerate(lines):
        text(d, x, y - i * leading, line, size, color, bold, anchor)
    return y - len(lines) * leading


def box(d, x, y, w, h, fill, stroke, radius=10, width=1.3):
    d.add(Rect(x, y, w, h, rx=radius, ry=radius, fillColor=fill,
               strokeColor=stroke, strokeWidth=width))


def number_badge(d, x, y, number, color):
    d.add(Circle(x, y, 14, fillColor=color, strokeColor=None))
    text(d, x, y - 4, number, 10, white, True, "middle")


def process_box(d, x, y, w, h, number, title, lines, fill, stroke):
    box(d, x, y, w, h, fill, stroke)
    number_badge(d, x + 23, y + h - 23, number, stroke)
    text(d, x + 45, y + h - 28, title, 12, DARK, True)
    yy = y + h - 52
    for line in lines:
        d.add(Circle(x + 25, yy + 3, 2.5, fillColor=stroke, strokeColor=None))
        yy = wrap(d, x + 36, yy, line, max(24, int((w - 50) / 6.2)), 8.8, 12, MID) - 4


def arrow(d, x1, y1, x2, y2, color=MID, width=1.7):
    d.add(Line(x1, y1, x2, y2, strokeColor=color, strokeWidth=width))
    import math
    angle = math.atan2(y2 - y1, x2 - x1)
    length, spread = 10, 4.5
    p1 = (x2, y2)
    p2 = (x2 - length * math.cos(angle) + spread * math.sin(angle),
          y2 - length * math.sin(angle) - spread * math.cos(angle))
    p3 = (x2 - length * math.cos(angle) - spread * math.sin(angle),
          y2 - length * math.sin(angle) + spread * math.cos(angle))
    d.add(Polygon([p1[0], p1[1], p2[0], p2[1], p3[0], p3[1]],
                  fillColor=color, strokeColor=None))


def stage_header(d, x, y, w, roman, title, color):
    text(d, x, y, f"{roman}  {title}", 14, color, True)
    d.add(Line(x, y - 10, x + w, y - 10, strokeColor=color, strokeWidth=3))


def mini_chip(d, x, y, w, label, fill, stroke, color=DARK):
    box(d, x, y, w, 27, fill, stroke, radius=6, width=0.9)
    text(d, x + w / 2, y + 8, label, 8.3, color, True, "middle")


def build_drawing():
    W, H = 1800, 1080
    d = Drawing(W, H)
    d.add(Rect(0, 0, W, H, fillColor=white, strokeColor=None))
    text(d, 55, 1035, "Functional enrichment of peak-length intron gene sets", 24, DARK, True)
    text(d, 55, 1005,
         "From homologous intron evidence to comparable annotation universes, stratified tests and cross-database interpretation",
         11.5, MID)

    stage_header(d, 55, 965, 300, "I", "Gene-set construction", BLUE)
    stage_header(d, 390, 965, 300, "II", "Annotation and universes", GREEN)
    stage_header(d, 725, 965, 515, "III", "Statistical testing", PURPLE)
    stage_header(d, 1275, 965, 245, "IV", "Interpretation", ORANGE)
    stage_header(d, 1555, 965, 200, "V", "Synthesis", DARK)

    # Stage I
    process_box(d, 55, 790, 300, 135, 1, "Homologous intron evidence", [
        "One aligned homologous site per row",
        "Observed intron length or determinable absence",
        "Species, group, protein and gene identifiers",
    ], PALE_BLUE, BLUE)
    process_box(d, 55, 620, 300, 135, 2, "Map sites to genes", [
        "Collapse target introns to unique proteins/genes",
        "Retain peak-state flags for every focal class",
        "Keep original protein IDs for annotation joins",
    ], PALE_BLUE, BLUE)
    process_box(d, 55, 380, 300, 205, 3, "Encode analysis gene sets", [
        "One-vs-background: TREM34, CEST34 and CEST73 targets",
        "Direct contrast: 73-only, 34-only, BOTH and NEITHER",
        "Exclude BOTH and NEITHER from the primary direct test",
    ], PALE_BLUE, BLUE)
    mini_chip(d, 72, 405, 75, "34-only", PALE_BLUE, BLUE, BLUE)
    mini_chip(d, 154, 405, 75, "73-only", PALE_ORANGE, ORANGE, ORANGE)
    mini_chip(d, 236, 405, 48, "BOTH", PALE_GRAY, MID, MID)
    mini_chip(d, 290, 405, 48, "NONE", PALE_GRAY, MID, MID)
    process_box(d, 55, 215, 300, 130, 4, "Attach gene architecture", [
        "Unique total intron count",
        "Maximum CDS length",
        "Species and parasite-group metadata",
    ], PALE_BLUE, BLUE)
    arrow(d, 205, 790, 205, 756, BLUE)
    arrow(d, 205, 620, 205, 586, BLUE)
    arrow(d, 205, 380, 205, 346, BLUE)

    # Stage II
    process_box(d, 390, 790, 300, 135, 5, "Exact annotation input", [
        "Recover the exact proteins represented in gene sets",
        "Audit missing and duplicated protein IDs",
        "Use consistent eggNOG-mapper parameters",
    ], PALE_GREEN, GREEN)
    process_box(d, 390, 600, 300, 155, 6, "Parse functional annotations", [
        "GO, KEGG KO, KEGG pathway, COG and PFAM",
        "Canonicalize KEGG aliases and obsolete GO identifiers",
        "Record database-specific annotation status per protein",
    ], PALE_GREEN, GREEN)
    process_box(d, 390, 380, 300, 185, 7, "Build comparable universes", [
        "One annotated background per species and database",
        "Targets and controls must share the same universe",
        "Require minimum sample size in both comparison classes",
        "Do not treat unannotated proteins as functional absence",
    ], PALE_GREEN, GREEN)
    process_box(d, 390, 215, 300, 130, 8, "Coverage and balance QC", [
        "Species-level coverage and foreground/background balance",
        "Flag mapping conflicts before statistical testing",
    ], PALE_GREEN, GREEN)
    arrow(d, 355, 505, 388, 505, MID)
    arrow(d, 540, 790, 540, 756, GREEN)
    arrow(d, 540, 600, 540, 566, GREEN)
    arrow(d, 540, 380, 540, 346, GREEN)

    # Stage III, two parallel branches
    box(d, 725, 570, 515, 355, PALE_PURPLE, PURPLE, radius=12, width=1.5)
    text(d, 750, 892, "A. Peak class versus annotated background", 13, PURPLE, True)
    text(d, 750, 866, "Purpose: identify the broad functional landscape of each peak class", 9.2, MID)
    process_box(d, 750, 735, 220, 105, "9a", "Within-species tables", [
        "Target vs non-target genes",
        "Database-specific universe",
    ], white, PURPLE)
    process_box(d, 995, 735, 220, 105, "9b", "Species-stratified CMH", [
        "Common odds ratio",
        "Avoid pooling species counts",
    ], white, PURPLE)
    process_box(d, 750, 605, 220, 100, "9c", "Multiple testing", [
        "BH-FDR within database",
        "Minimum species and hits",
    ], white, PURPLE)
    process_box(d, 995, 605, 220, 100, "9d", "Robustness", [
        "Species direction consistency",
        "Leave-one-species-out",
    ], white, PURPLE)
    arrow(d, 970, 787, 993, 787, PURPLE)
    arrow(d, 860, 735, 860, 706, PURPLE)
    arrow(d, 970, 655, 993, 655, PURPLE)

    box(d, 725, 215, 515, 325, Color(0.96, 0.94, 0.98), PURPLE, radius=12, width=1.5)
    text(d, 750, 508, "B. Direct 73-only versus 34-only contrast", 13, PURPLE, True)
    text(d, 750, 482, "Purpose: test functional divergence between the two cestode peak states", 9.2, MID)
    process_box(d, 750, 355, 220, 105, "10a", "Architecture strata", [
        "Species x intron-count bin",
        "x within-species CDS quartile",
    ], white, PURPLE)
    process_box(d, 995, 355, 220, 105, "10b", "Adjusted CMH model", [
        "73-only vs 34-only",
        "Architecture-adjusted OR",
    ], white, PURPLE)
    process_box(d, 750, 235, 220, 95, "10c", "Sensitivity model", [
        "Species-only CMH",
        "Concordant effect direction",
    ], white, PURPLE)
    process_box(d, 995, 235, 220, 95, "10d", "Robust selection", [
        "FDR + effect-size threshold",
        "LOO direction stability",
    ], white, PURPLE)
    arrow(d, 970, 407, 993, 407, PURPLE)
    arrow(d, 860, 355, 860, 331, PURPLE)
    arrow(d, 970, 282, 993, 282, PURPLE)
    arrow(d, 690, 505, 723, 505, MID)

    # Stage IV
    process_box(d, 1275, 720, 245, 205, 11, "Annotate terms", [
        "Official GO names and ontology",
        "KEGG KO/pathway descriptions",
        "COG categories and PFAM names",
        "Retain mapping audit",
    ], PALE_ORANGE, ORANGE)
    process_box(d, 1275, 455, 245, 230, 12, "Reduce redundancy", [
        "Map GO terms to generic GO-slim or depth fallback",
        "Select representative terms within themes",
        "Prefer finite effects over sparse Inf estimates",
        "Keep original rows for reproducibility",
    ], PALE_ORANGE, ORANGE)
    process_box(d, 1275, 215, 245, 205, 13, "Biological safeguards", [
        "Exclude broad GO labels from the main figure",
        "Exclude disease-like or taxon-inappropriate pathways",
        "Interpret conserved components, not literal diseases",
    ], PALE_ORANGE, ORANGE)
    arrow(d, 1240, 585, 1273, 585, MID)
    arrow(d, 1398, 720, 1398, 686, ORANGE)
    arrow(d, 1398, 455, 1398, 421, ORANGE)

    # Stage V
    process_box(d, 1555, 710, 200, 215, 14, "Cross-database themes", [
        "Predeclared mechanism categories",
        "One representative per database and theme",
        "At least two databases for a core theme",
    ], PALE_GRAY, DARK)
    process_box(d, 1555, 440, 200, 235, 15, "Final outputs", [
        "Robust enrichment tables",
        "GO-slim summaries",
        "34-only vs 73-only theme comparison",
        "Database-resolved evidence matrix",
    ], PALE_GRAY, DARK)
    process_box(d, 1555, 215, 200, 190, 16, "Evolutionary inference", [
        "Non-random functional association",
        "Differential retention of peak states",
        "Association is not proof of causation",
    ], PALE_GRAY, DARK)
    arrow(d, 1520, 570, 1553, 570, MID)
    arrow(d, 1655, 710, 1655, 676, DARK)
    arrow(d, 1655, 440, 1655, 406, DARK)

    # Bottom safeguards ribbon
    box(d, 55, 55, 1700, 115, PALE_GRAY, LIGHT, radius=10, width=1)
    text(d, 75, 140, "Key safeguards", 11.5, DARK, True)
    safeguards = [
        ("Exact ID joins", "No gene/protein-name guessing"),
        ("Species-specific universe", "No pooled-species background"),
        ("Database-specific universe", "Missing annotation != absence"),
        ("Architecture adjustment", "Controls length/opportunity bias"),
        ("LOO sensitivity", "No single-species dependence"),
        ("Conservative interpretation", "No literal disease-pathway claims"),
    ]
    for i, (head, sub) in enumerate(safeguards):
        xx = 75 + i * 278
        d.add(Circle(xx + 7, 108, 5, fillColor=GREEN, strokeColor=None))
        text(d, xx + 19, 105, head, 9.2, DARK, True)
        text(d, xx + 19, 82, sub, 7.9, MID)
    text(d, 1755, 24, "Workflow reflects the analyses used for peak-intron functional interpretation.", 8.3, MID, False, "end")
    return d


def export(d, prefix, png_dpi, tiff_dpi):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    renderSVG.drawToFile(d, str(prefix) + ".svg")
    renderPDF.drawToFile(d, str(prefix) + ".pdf")
    high_png = str(prefix) + "_highres.png"
    try:
        renderPM.drawToFile(d, str(prefix) + ".png", fmt="PNG", dpi=png_dpi)
        renderPM.drawToFile(d, high_png, fmt="PNG", dpi=tiff_dpi)
    except Exception as exc:
        converter = shutil.which("pdftoppm")
        if not converter:
            raise RuntimeError("Raster export needs ReportLab renderPM or pdftoppm") from exc
        subprocess.run([converter, "-png", "-singlefile", "-r", str(png_dpi),
                        str(prefix) + ".pdf", str(prefix)], check=True)
        subprocess.run([converter, "-png", "-singlefile", "-r", str(tiff_dpi),
                        str(prefix) + ".pdf", str(prefix) + "_highres"], check=True)
    with Image.open(high_png) as image:
        image.save(str(prefix) + ".tif", format="TIFF", compression="tiff_lzw",
                   dpi=(tiff_dpi, tiff_dpi))
    Path(high_png).unlink()
    return prefix


def main():
    args = parse_args()
    prefix = export(build_drawing(), args.output_prefix, args.png_dpi, args.tiff_dpi)
    print("Wrote:")
    for extension in ("png", "pdf", "svg", "tif"):
        print(f"  {prefix}.{extension}")


if __name__ == "__main__":
    main()
