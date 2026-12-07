#!/usr/bin/env python3
"""Create a vector SVG overview of genome assembly metrics for 50 species.

This is the assembly-metrics draft of Supplementary Figure 1. BUSCO and
annotation-derived gene counts are intentionally not shown because they are
not yet complete for all 50 species.
"""

import argparse
import csv
import html
import math
from pathlib import Path


GROUP_ORDER = [
    "Cestoda", "Trematoda", "Nematoda", "Rhabditophora",
    "Macrostomorpha", "Monogenea", "Annelida", "Vertebrata",
]
GROUP_COLORS = {
    "Cestoda": "#277DA1",
    "Trematoda": "#F3722C",
    "Nematoda": "#43AA8B",
    "Rhabditophora": "#8064A2",
    "Macrostomorpha": "#C49A31",
    "Monogenea": "#D05A77",
    "Annelida": "#8C6D4F",
    "Vertebrata": "#687386",
}
ORIGINAL_COLOR = "#46627A"
NEW_COLOR = "#D97736"


def esc(value):
    return html.escape(str(value), quote=True)


def fmt_number(value):
    return f"{int(round(value)):,}"


def fmt_mb(value):
    mb = float(value) / 1_000_000
    return f"{mb:,.1f}"


def fmt_pct(value, digits=2):
    return f"{100 * float(value):.{digits}f}%"


def load_data(path):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 50:
        raise ValueError(f"Expected 50 species, found {len(rows)}")
    for row in rows:
        if row.get("Metric_status") != "PASS":
            raise ValueError(
                f"{row.get('Species')} has Metric_status={row.get('Metric_status')}"
            )
    rows.sort(
        key=lambda r: (
            GROUP_ORDER.index(r["Group"]) if r["Group"] in GROUP_ORDER else 999,
            r["Species"],
        )
    )
    return rows


def make_svg(rows, output):
    width = 1570
    left_group = 22
    left_species = 206
    col_start = 320
    col_width = 232
    col_gap = 15
    plot_width = 126
    row_height = 19
    group_gap = 10
    top = 154
    bottom = 95
    group_counts = {}
    for row in rows:
        group_counts[row["Group"]] = group_counts.get(row["Group"], 0) + 1

    positions = {}
    y = top
    previous_group = None
    group_spans = {}
    for row in rows:
        group = row["Group"]
        if previous_group is not None and group != previous_group:
            y += group_gap
        positions[row["Species"]] = y + row_height / 2
        if group not in group_spans:
            group_spans[group] = [y, y]
        group_spans[group][1] = y + row_height
        y += row_height
        previous_group = group
    height = int(y + bottom)

    metrics = [
        {
            "title": "Assembly size",
            "field": "Assembly_bp",
            "transform": math.log10,
            "formatter": fmt_mb,
            "units": "Mb · log scale",
        },
        {
            "title": "Sequence count",
            "field": "Sequence_count",
            "transform": math.log10,
            "formatter": fmt_number,
            "units": "sequences · log scale",
        },
        {
            "title": "N50",
            "field": "N50_bp",
            "transform": math.log10,
            "formatter": fmt_mb,
            "units": "Mb · log scale",
        },
        {
            "title": "GC content",
            "field": "GC_fraction",
            "transform": float,
            "formatter": lambda v: fmt_pct(v, 1),
            "units": "% · linear scale",
        },
        {
            "title": "N content",
            "field": "N_fraction",
            "transform": float,
            "formatter": lambda v: fmt_pct(v, 2),
            "units": "% · linear scale",
        },
    ]

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        """<style>
          text{font-family:Arial,Helvetica,sans-serif;fill:#263746}
          .title{font-size:27px;font-weight:700}
          .subtitle{font-size:13px;fill:#536575}
          .paneltitle{font-size:15px;font-weight:700}
          .units{font-size:10px;fill:#6B7B88}
          .species{font-size:10.5px}
          .group{font-size:11px;font-weight:700}
          .tick{font-size:9px;fill:#71808D}
          .value{font-size:9.5px;fill:#425565}
          .foot{font-size:10px;fill:#566675}
          .grid{stroke:#E8EDF1;stroke-width:1}
          .track{stroke:#F0F3F5;stroke-width:2}
          .separator{stroke:#CBD4DB;stroke-width:1}
        </style>""",
        '<rect width="100%" height="100%" fill="#FFFFFF"/>',
        '<text x="22" y="38" class="title">Supplementary Figure 1 | Assembly metrics of 50 analyzed species</text>',
        '<text x="22" y="62" class="subtitle">Genome-wide assembly descriptors from the FASTA inputs used in the 50-species analysis</text>',
        '<text x="22" y="84" class="subtitle">Species are grouped by taxonomic class; orange markers identify the seven added species.</text>',
    ]

    # Panel headings, three-position reference scales, and grid lines.
    for index, metric in enumerate(metrics):
        x = col_start + index * (col_width + col_gap)
        values = [float(r[metric["field"]]) for r in rows]
        transformed = [metric["transform"](v) for v in values]
        lo, hi = min(transformed), max(transformed)
        if hi == lo:
            hi = lo + 1
        px = x + 4
        parts.extend([
            f'<text x="{x}" y="112" class="paneltitle">{esc(metric["title"])}</text>',
            f'<text x="{x}" y="130" class="units">{esc(metric["units"])}</text>',
        ])
        for fraction in (0, 0.5, 1):
            gx = px + fraction * plot_width
            parts.append(
                f'<line x1="{gx:.1f}" y1="{top-8}" x2="{gx:.1f}" y2="{y-3}" class="grid"/>'
            )
            raw = metric["transform"] and (
                10 ** (lo + fraction * (hi - lo))
                if metric["transform"] is math.log10
                else lo + fraction * (hi - lo)
            )
            if metric["field"] in ("Assembly_bp", "N50_bp"):
                label = f"{raw/1_000_000:.1f}"
            elif metric["field"] == "Sequence_count":
                label = fmt_number(raw)
            else:
                label = f"{100*raw:.1f}"
            parts.append(
                f'<text x="{gx:.1f}" y="{top-13}" text-anchor="middle" class="tick">{esc(label)}</text>'
            )

    # Taxonomic group bands and row separators.
    for group, (y0, y1) in group_spans.items():
        color = GROUP_COLORS.get(group, "#777777")
        parts.append(
            f'<rect x="8" y="{y0:.1f}" width="5" height="{y1-y0:.1f}" '
            f'rx="2" fill="{color}"/>'
        )
        cy = (y0 + y1) / 2 + 3
        parts.append(
            f'<text x="{left_group}" y="{cy:.1f}" class="group" fill="{color}">'
            f'{esc(group)} ({group_counts[group]})</text>'
        )
        if y1 < y - 5:
            parts.append(
                f'<line x1="8" y1="{y1+group_gap/2:.1f}" x2="{width-20}" '
                f'y2="{y1+group_gap/2:.1f}" class="separator"/>'
            )

    # Species labels and metric markers.
    for row in rows:
        cy = positions[row["Species"]]
        source = row.get("Source", "")
        marker_color = NEW_COLOR if source == "new7" else ORIGINAL_COLOR
        marker = "triangle" if source == "new7" else "circle"
        if marker == "triangle":
            points = f"{left_species-10},{cy-4} {left_species-3},{cy+4} {left_species-17},{cy+4}"
            parts.append(f'<polygon points="{points}" fill="{marker_color}"/>')
        else:
            parts.append(
                f'<circle cx="{left_species-10}" cy="{cy:.1f}" r="3" fill="{marker_color}"/>'
            )
        parts.append(
            f'<text x="{left_species}" y="{cy+3.5:.1f}" class="species">{esc(row["Species"])}</text>'
        )

        for index, metric in enumerate(metrics):
            x = col_start + index * (col_width + col_gap)
            px = x + 4
            v = float(row[metric["field"]])
            values = [float(r[metric["field"]]) for r in rows]
            t = metric["transform"](v)
            tmin = min(metric["transform"](z) for z in values)
            tmax = max(metric["transform"](z) for z in values)
            norm = (t - tmin) / (tmax - tmin) if tmax > tmin else 0.5
            cx = px + norm * plot_width
            parts.append(f'<line x1="{px}" y1="{cy:.1f}" x2="{px+plot_width}" y2="{cy:.1f}" class="track"/>')
            if source == "new7":
                points = f"{cx:.1f},{cy-4} {cx+4:.1f},{cy+4} {cx-4:.1f},{cy+4}"
                parts.append(f'<polygon points="{points}" fill="{marker_color}" stroke="#FFFFFF" stroke-width="0.7"/>')
            else:
                parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.3" fill="{marker_color}" stroke="#FFFFFF" stroke-width="0.7"/>')
            parts.append(
                f'<text x="{px+plot_width+7}" y="{cy+3.2:.1f}" class="value">'
                f'{esc(metric["formatter"](v))}</text>'
            )

    # Legend and interpretation note.
    legend_y = height - 58
    parts.extend([
        f'<circle cx="28" cy="{legend_y}" r="4" fill="{ORIGINAL_COLOR}"/>',
        f'<text x="39" y="{legend_y+3.5}" class="foot">Original 43 species</text>',
        f'<polygon points="177,{legend_y-5} 182,{legend_y+4} 172,{legend_y+4}" fill="{NEW_COLOR}"/>',
        f'<text x="189" y="{legend_y+3.5}" class="foot">Seven added species</text>',
        f'<text x="350" y="{legend_y+3.5}" class="foot">GC and N are fractions of all assembled bases; N50 and assembly size are shown on log scales.</text>',
        f'<text x="22" y="{height-24}" class="foot">Draft assembly panel only. BUSCO completeness and annotation-derived gene counts are not included here.</text>',
    ])
    parts.append("</svg>")
    Path(output).write_text("\n".join(parts), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        default=r"C:\Users\代国栋\Desktop\S1_genome_assembly_metrics.tsv",
    )
    parser.add_argument(
        "--output",
        default="manuscript_tables/Supplementary_Figure1_assembly_metrics_draft.svg",
    )
    args = parser.parse_args()
    rows = load_data(args.input)
    make_svg(rows, args.output)
    print(f"Species plotted: {len(rows)}")
    print(f"Output SVG: {Path(args.output).resolve()}")


if __name__ == "__main__":
    main()
