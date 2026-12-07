#!/usr/bin/env python3
"""Draw the 50-species fine-state CTMC and Cestoda 73-bp origin figure.

The SVG is journal-ready vector artwork and uses only Python's standard
library. Overall confidence limits are the validated 2,000-replicate
Orthogroup-cluster bootstrap results from the preceding analysis step.
"""

import argparse
import csv
import html
import math
import os


COLORS = {
    "A": "#7A7A7A",
    "S": "#CC79A7",
    "34": "#0072B2",
    "M": "#009E73",
    "73": "#D55E00",
    "L": "#6A3D9A",
    "stem": "#6A3D9A",
    "crown": "#D55E00",
    "ink": "#222222",
    "muted": "#666666",
    "grid": "#D9D9D9",
    "light": "#F4F5F6",
    "blue_light": "#E8F3F8",
    "orange_light": "#FBEDE6",
}

# Previously validated overall Orthogroup-cluster event-contribution CIs.
OVERALL_CI = {
    "A": (50.0739282306, 53.1342017680),
    "S": (0.0438400898193, 0.0561669835171),
    "34": (0.455334270575, 0.601320277313),
    "M": (17.7876374002, 19.6226778236),
    "L": (28.4331113206, 29.8961381355),
}


def parse_args():
    p = argparse.ArgumentParser()
    desk = os.path.join(os.path.expanduser("~"), "Desktop")
    p.add_argument("--source-summary", default=os.path.join(
        desk, "All_50_species_fine_ctmc_balanced_F3_events_subregime_source_summary.tsv"))
    p.add_argument("--subregime-ci", default=os.path.join(
        desk, "All_50_species_fine_ctmc_balanced_F3_events_stem_crown_bootstrap_subregime_ci_summary.tsv"))
    p.add_argument("--contrasts", default=os.path.join(
        desk, "All_50_species_fine_ctmc_balanced_F3_events_stem_crown_bootstrap_stem_crown_contrasts.tsv"))
    p.add_argument("--bootstrap-qc", default=os.path.join(
        desk, "All_50_species_fine_ctmc_balanced_F3_events_stem_crown_bootstrap_run_qc.tsv"))
    p.add_argument("--output", required=True)
    return p.parse_args()


def read_tsv(path):
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def esc(value):
    return html.escape(str(value), quote=True)


class SVG:
    def __init__(self, width=4800, height=3000):
        self.w = width
        self.h = height
        self.out = [
            '<?xml version="1.0" encoding="UTF-8"?>',
            '<svg xmlns="http://www.w3.org/2000/svg" width="{}" height="{}" viewBox="0 0 {} {}">'.format(
                width, height, width, height),
            '<rect width="100%" height="100%" fill="#FFFFFF"/>',
            '<style>text{font-family:Arial,Helvetica,sans-serif} .title{font-weight:700} .muted{fill:#666}</style>',
            '<defs><marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="8" markerHeight="8" orient="auto-start-reverse"><path d="M 0 0 L 10 5 L 0 10 z" fill="#555"/></marker></defs>',
        ]

    def add(self, text):
        self.out.append(text)

    def text(self, x, y, value, size=32, weight=400, anchor="start", fill=None,
             rotate=None, italic=False):
        attrs = ['x="{}"'.format(x), 'y="{}"'.format(y),
                 'font-size="{}"'.format(size), 'font-weight="{}"'.format(weight),
                 'text-anchor="{}"'.format(anchor)]
        attrs.append('fill="{}"'.format(fill or COLORS["ink"]))
        if rotate is not None:
            attrs.append('transform="rotate({} {} {})"'.format(rotate, x, y))
        if italic:
            attrs.append('font-style="italic"')
        self.add('<text {}>{}</text>'.format(" ".join(attrs), esc(value)))

    def line(self, x1, y1, x2, y2, stroke="#333", width=3, dash=None,
             arrow=False, opacity=1.0):
        attrs = 'stroke="{}" stroke-width="{}" opacity="{}"'.format(stroke, width, opacity)
        if dash:
            attrs += ' stroke-dasharray="{}"'.format(dash)
        if arrow:
            attrs += ' marker-end="url(#arrow)"'
        self.add('<line x1="{}" y1="{}" x2="{}" y2="{}" {}/>'.format(
            x1, y1, x2, y2, attrs))

    def rect(self, x, y, w, h, fill="none", stroke="none", width=2, rx=0,
             opacity=1.0):
        self.add('<rect x="{}" y="{}" width="{}" height="{}" rx="{}" fill="{}" stroke="{}" stroke-width="{}" opacity="{}"/>'.format(
            x, y, w, h, rx, fill, stroke, width, opacity))

    def circle(self, x, y, r, fill, stroke="white", width=3):
        self.add('<circle cx="{}" cy="{}" r="{}" fill="{}" stroke="{}" stroke-width="{}"/>'.format(
            x, y, r, fill, stroke, width))

    def path(self, d, fill="none", stroke="#333", width=3, arrow=False):
        attr = 'fill="{}" stroke="{}" stroke-width="{}"'.format(fill, stroke, width)
        if arrow:
            attr += ' marker-end="url(#arrow)"'
        self.add('<path d="{}" {}/>'.format(d, attr))

    def save(self, path):
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        self.out.append('</svg>')
        with open(path, "w", encoding="utf-8", newline="\n") as handle:
            handle.write("\n".join(self.out))


def panel_title(svg, x, y, letter, title):
    svg.text(x, y, letter, 54, 700)
    svg.text(x + 82, y, title, 43, 700)


def axis_ticks(svg, x0, x1, y, ticks, labels, mapper, title=None):
    svg.line(x0, y, x1, y, COLORS["ink"], 3)
    for tick, label in zip(ticks, labels):
        x = mapper(tick)
        svg.line(x, y, x, y + 12, COLORS["ink"], 2)
        svg.text(x, y + 48, label, 25, anchor="middle", fill=COLORS["muted"])
    if title:
        svg.text((x0 + x1) / 2, y + 94, title, 27, anchor="middle", fill=COLORS["muted"])


def draw_panel_a(svg, x, y, w, h):
    panel_title(svg, x, y, "A", "Six-state evolutionary model")
    labels = [
        ("A", "absent"), ("S", "<30"), ("34", "30–39"),
        ("M", "40–67"), ("73", "68–78"), ("L", ">78"),
    ]
    gap = 18
    box_w = (w - gap * 5) / 6
    by = y + 75
    for i, (code, meaning) in enumerate(labels):
        bx = x + i * (box_w + gap)
        fill = COLORS[code]
        svg.rect(bx, by, box_w, 118, fill=fill, rx=24)
        svg.text(bx + box_w / 2, by + 49, code, 35, 700, "middle", "#FFFFFF")
        svg.text(bx + box_w / 2, by + 91, meaning + (" bp" if code != "A" else ""),
                 23, 400, "middle", "#FFFFFF")
    svg.text(x, by + 158, "The ‘73’ state denotes the 68–78 bp peak interval.",
             26, fill=COLORS["muted"])

    # Branch-regime schematic.
    ty = by + 330
    svg.line(x + 80, ty + 170, x + 330, ty + 170, COLORS["ink"], 5)
    svg.line(x + 330, ty + 40, x + 330, ty + 300, COLORS["ink"], 5)
    svg.line(x + 330, ty + 40, x + 570, ty + 40, COLORS["ink"], 5)
    svg.line(x + 330, ty + 300, x + 570, ty + 300, COLORS["ink"], 5)
    svg.text(x + 75, ty + 158, "Background", 28, 700)
    svg.text(x + 590, ty + 50, "Trematoda", 31, 700, fill="#009E73")
    svg.line(x + 570, ty + 300, x + 750, ty + 300, COLORS["stem"], 14)
    svg.line(x + 750, ty + 225, x + 750, ty + 375, COLORS["crown"], 8)
    svg.line(x + 750, ty + 225, x + 1010, ty + 225, COLORS["crown"], 8)
    svg.line(x + 750, ty + 375, x + 1010, ty + 375, COLORS["crown"], 8)
    svg.text(x + 615, ty + 270, "stem", 25, 700, fill=COLORS["stem"])
    svg.text(x + 800, ty + 337, "Cestoda crown", 31, 700, fill=COLORS["crown"])
    svg.text(x + 40, ty + 470, "F3 model: separate background, Trematoda and Cestoda rate regimes",
             27, fill=COLORS["muted"])
    svg.rect(x + 35, ty + 520, w - 70, 135, fill=COLORS["light"], rx=20)
    svg.text(x + 65, ty + 572, "Model support", 27, 700)
    svg.text(x + 65, ty + 620,
             "F3 vs F2: 2ΔlnL = 1,200.46; ΔAIC = −1,192.46",
             29, 700)


def draw_panel_b(svg, x, y, w, h, rates):
    panel_title(svg, x, y, "B", "Cestoda transition rates into 73")
    left = x + 235
    right = x + w - 90
    top = y + 125
    bottom = y + h - 125
    min_log, max_log = -2.1, 0.35
    mapper = lambda value: left + (math.log10(value) - min_log) / (max_log - min_log) * (right - left)
    for tick in [0.01, 0.03, 0.1, 0.3, 1.0]:
        tx = mapper(tick)
        svg.line(tx, top, tx, bottom - 80, COLORS["grid"], 2)
    order = ["A", "34", "S", "L", "M"]
    for i, source in enumerate(order):
        yy = top + 70 + i * 155
        svg.text(left - 55, yy + 10, source + "→73", 31, 700, "end")
        x0 = mapper(0.01)
        xv = mapper(rates[source])
        svg.line(x0, yy, xv, yy, COLORS[source], 15)
        svg.circle(xv, yy, 18, COLORS[source])
        svg.text(min(xv + 35, right - 15), yy + 10, "{:.3g}".format(rates[source]),
                 28, 700)
    axis_ticks(svg, left, right, bottom - 70,
               [0.01, 0.03, 0.1, 0.3, 1.0],
               ["0.01", "0.03", "0.1", "0.3", "1"], mapper,
               "Effective CTMC rate (log scale)")
    svg.text(x + 60, y + h - 25,
             "Rate measures propensity; contribution also depends on source-state opportunity.",
             25, fill=COLORS["muted"])


def draw_panel_c(svg, x, y, w, h, overall):
    panel_title(svg, x, y, "C", "Overall sources of the 73 state")
    left = x + 245
    right = x + w - 120
    top = y + 135
    bottom = y + h - 135
    mapper = lambda value: left + value / 60.0 * (right - left)
    for tick in [0, 20, 40, 60]:
        tx = mapper(tick)
        svg.line(tx, top, tx, bottom - 70, COLORS["grid"], 2)
    order = ["A", "L", "M", "34", "S"]
    for i, source in enumerate(order):
        yy = top + 65 + i * 155
        point = overall[source]
        lo, hi = OVERALL_CI[source]
        svg.text(left - 55, yy + 10, source + "→73", 31, 700, "end")
        svg.line(mapper(lo), yy, mapper(hi), yy, COLORS[source], 8)
        svg.line(mapper(lo), yy - 16, mapper(lo), yy + 16, COLORS[source], 5)
        svg.line(mapper(hi), yy - 16, mapper(hi), yy + 16, COLORS[source], 5)
        svg.circle(mapper(point), yy, 19, COLORS[source])
        svg.text(min(mapper(point) + 38, right - 5), yy + 10,
                 "{:.2f}%".format(point), 28, 700)
    axis_ticks(svg, left, right, bottom - 65, [0, 20, 40, 60],
               ["0", "20", "40", "60"], mapper,
               "Posterior event contribution (%)")
    svg.text(x + 60, y + h - 20,
             "Points and 95% CIs: Orthogroup-cluster bootstrap (2,000 replicates)",
             25, fill=COLORS["muted"])


def draw_panel_d(svg, x, y, w, h, ci):
    panel_title(svg, x, y, "D", "Source composition shifts from stem to crown")
    left = x + 375
    right = x + w - 130
    top = y + 145
    bottom = y + h - 150
    mapper = lambda value: left + value / 85.0 * (right - left)
    for tick in [0, 20, 40, 60, 80]:
        tx = mapper(tick)
        svg.line(tx, top, tx, bottom - 80, COLORS["grid"], 2)
    categories = ["A", "M", "L", "M_PLUS_L_REMODELING",
                  "ALL_PREEXISTING_REMODELING", "34"]
    pretty = {
        "A": "A: intron gain", "M": "M→73", "L": "L→73",
        "M_PLUS_L_REMODELING": "M+L remodeling",
        "ALL_PREEXISTING_REMODELING": "All pre-existing",
        "34": "34→73",
    }
    row_gap = 135
    for i, category in enumerate(categories):
        yy = top + 55 + i * row_gap
        svg.text(left - 65, yy + 10, pretty[category], 29, 700, "end")
        for regime, offset, color in [
            ("CESTODA_STEM", -22, COLORS["stem"]),
            ("CESTODA_CROWN", 22, COLORS["crown"]),
        ]:
            point, lo, hi = ci[(regime, category)]
            yp = yy + offset
            svg.line(mapper(lo), yp, mapper(hi), yp, color, 7)
            svg.line(mapper(lo), yp - 12, mapper(lo), yp + 12, color, 4)
            svg.line(mapper(hi), yp - 12, mapper(hi), yp + 12, color, 4)
            svg.circle(mapper(point), yp, 14, color)
    axis_ticks(svg, left, right, bottom - 60, [0, 20, 40, 60, 80],
               ["0", "20", "40", "60", "80"], mapper,
               "Within-subregime event contribution (%)")
    ly = y + h - 25
    svg.circle(x + 760, ly - 8, 13, COLORS["stem"])
    svg.text(x + 790, ly, "Cestoda stem", 27)
    svg.circle(x + 1040, ly - 8, 13, COLORS["crown"])
    svg.text(x + 1070, ly, "Cestoda crown", 27)


def draw_panel_e(svg, x, y, w, h, contrasts):
    panel_title(svg, x, y, "E", "Bootstrap contrasts")
    left = x + 120
    right = x + w - 110
    top = y + 200
    bottom = y + h - 160
    mapper = lambda value: left + value / 65.0 * (right - left)
    svg.line(mapper(0), top - 20, mapper(0), bottom - 80, COLORS["ink"], 3, dash="10,10")
    items = [
        ("STEM_PREEXISTING_MINUS_A", "Stem: remodeling − gain"),
        ("CROWN_A_MINUS_PREEXISTING", "Crown: gain − remodeling"),
        ("CROWN_MINUS_STEM_A_FRACTION", "Crown − stem gain fraction"),
        ("SHIFT_IN_A_VS_PREEXISTING_BALANCE", "Shift in gain/remodel balance"),
    ]
    for i, (key, label) in enumerate(items):
        yy = top + i * 205
        point, lo, hi = contrasts[key]
        svg.text(left, yy - 42, label, 27, 700)
        svg.line(mapper(lo), yy, mapper(hi), yy, "#333333", 8)
        svg.line(mapper(lo), yy - 15, mapper(lo), yy + 15, "#333333", 5)
        svg.line(mapper(hi), yy - 15, mapper(hi), yy + 15, "#333333", 5)
        svg.circle(mapper(point), yy, 18,
                   COLORS["stem"] if i == 0 else COLORS["crown"])
        svg.text(mapper(point), yy + 55,
                 "{:.1f} [{:.1f}, {:.1f}]".format(point, lo, hi),
                 25, 700, "middle")
    axis_ticks(svg, left, right, bottom - 35, [0, 20, 40, 60],
               ["0", "20", "40", "60"], mapper,
               "Difference in contribution (percentage points)")


def draw_panel_f(svg, x, y, w, h):
    panel_title(svg, x, y, "F", "Two-stage origin model")
    bx = x + 55
    bw = w - 110
    svg.rect(bx, y + 125, bw, 365, fill="#F0EBF5", stroke=COLORS["stem"], width=5, rx=28)
    svg.text(bx + 35, y + 190, "Cestoda stem", 36, 700, fill=COLORS["stem"])
    svg.text(bx + 35, y + 250, "Establishment", 31, 700)
    svg.text(bx + 35, y + 315, "76.3% pre-existing remodeling", 30, 700)
    svg.text(bx + 35, y + 365, "M→73: 37.5%", 27)
    svg.text(bx + 35, y + 410, "L→73: 38.4%", 27)
    svg.text(bx + 35, y + 460, "Bidirectional convergence", 27, 700)
    svg.line(x + w / 2, y + 515, x + w / 2, y + 610, "#555", 6, arrow=True)
    svg.rect(bx, y + 635, bw, 365, fill=COLORS["orange_light"], stroke=COLORS["crown"], width=5, rx=28)
    svg.text(bx + 35, y + 700, "Cestoda crown", 36, 700, fill=COLORS["crown"])
    svg.text(bx + 35, y + 760, "Expansion and maintenance", 31, 700)
    svg.text(bx + 35, y + 825, "53.5% intron gain", 30, 700)
    svg.text(bx + 35, y + 875, "46.5% pre-existing remodeling", 27)
    svg.text(bx + 35, y + 930, "Gain becomes the largest source", 27, 700)
    svg.rect(bx, y + 1035, bw, 115, fill=COLORS["blue_light"], rx=22)
    svg.text(x + w / 2, y + 1085, "34→73 remains <0.6% in both stages",
             29, 700, "middle", COLORS["34"])
    svg.text(x + w / 2, y + 1127, "The 73 peak is not derived mainly from the 34 peak.",
             24, 400, "middle", COLORS["muted"])


def main():
    args = parse_args()
    for path in [args.source_summary, args.subregime_ci, args.contrasts,
                 args.bootstrap_qc]:
        if not os.path.isfile(path) or os.path.getsize(path) == 0:
            raise RuntimeError("Missing or empty input: {}".format(path))

    source_rows = read_tsv(args.source_summary)
    focal_rows = [r for r in source_rows if r["Scope"] == "FOCAL_EXACT_73_SITES"]
    if len(focal_rows) != 5:
        raise RuntimeError("Expected five focal source rows")
    rates = {r["Source_state"]: float(r["Effective_rate_to_destination"])
             for r in focal_rows}
    overall = {r["Source_state"]: float(r["Event_contribution_percent"])
               for r in focal_rows}

    ci_rows = read_tsv(args.subregime_ci)
    ci = {}
    for row in ci_rows:
        if (row["Resampling_scheme"] == "ORTHOGROUP_CLUSTER" and
                row["Metric"] == "EVENT_CONTRIBUTION"):
            ci[(row["Regime_5"], row["Category"])] = (
                float(row["Point_estimate_percent"]),
                float(row["CI_lower_percent"]),
                float(row["CI_upper_percent"]),
            )
    required_categories = ["A", "M", "L", "M_PLUS_L_REMODELING",
                           "ALL_PREEXISTING_REMODELING", "34"]
    missing = [(r, c) for r in ["CESTODA_STEM", "CESTODA_CROWN"]
               for c in required_categories if (r, c) not in ci]
    if missing:
        raise RuntimeError("Missing CI rows: {}".format(missing))

    contrast_rows = read_tsv(args.contrasts)
    contrasts = {}
    for row in contrast_rows:
        if (row["Resampling_scheme"] == "ORTHOGROUP_CLUSTER" and
                row["Metric"] == "EVENT_CONTRIBUTION"):
            contrasts[row["Contrast"]] = (
                float(row["Point_difference_percentage_points"]),
                float(row["CI_lower_percentage_points"]),
                float(row["CI_upper_percentage_points"]),
            )

    qc = {r["Metric"]: r["Value"] for r in read_tsv(args.bootstrap_qc)}
    if qc.get("Run_status") != "PASS":
        raise RuntimeError("Bootstrap QC is not PASS")

    svg = SVG()
    svg.text(120, 105, "Origin and lineage-stage turnover of the Cestoda 73-bp intron state",
             70, 700)
    svg.text(120, 175,
             "Six-state CTMC analysis of 50 species; 27,802 focal sites in 2,919 Orthogroups",
             34, fill=COLORS["muted"])
    svg.line(120, 225, 4680, 225, "#222", 4)

    draw_panel_a(svg, 120, 340, 1370, 1040)
    draw_panel_b(svg, 1555, 340, 1450, 1040, rates)
    draw_panel_c(svg, 3070, 340, 1610, 1040, overall)
    draw_panel_d(svg, 120, 1540, 2050, 1190, ci)
    draw_panel_e(svg, 2240, 1540, 1320, 1190, contrasts)
    draw_panel_f(svg, 3630, 1540, 1050, 1190)

    svg.line(120, 2830, 4680, 2830, COLORS["grid"], 3)
    svg.text(120, 2890,
             "Event contributions are posterior expected entries into the 68–78 bp state, conditional on the fitted F3 model.",
             26, fill=COLORS["muted"])
    svg.text(120, 2935,
             "Error bars show 95% Orthogroup-cluster bootstrap intervals (2,000 replicates); endpoint results provide concordant sensitivity support.",
             26, fill=COLORS["muted"])
    svg.save(args.output)
    print("PASS: wrote {}".format(os.path.abspath(args.output)))


if __name__ == "__main__":
    main()
