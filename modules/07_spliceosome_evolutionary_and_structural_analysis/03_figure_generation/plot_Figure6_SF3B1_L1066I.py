#!/usr/bin/env python3
"""Render editable vector panels a-b for Figure 6 (SF3B1 L1066I).

Panel c-d require user-generated, residue-mapped AlphaFold models and are
intentionally not fabricated by this script. Inputs are copied into the
figure6_inputs folder so the drawing remains reproducible.
"""
from __future__ import annotations

import argparse
import csv
import html
from pathlib import Path

ROOT = Path(__file__).resolve().parent
INPUTS = ROOT / "figure6_inputs"
DEFAULT_CONTEXT = INPUTS / "SF3B1_L1066I_species_local_context.tsv"
DEFAULT_TREE = INPUTS / "SF3B1_named_species_tree.nwk"

COLORS = {
    "ink": "#213449", "muted": "#64748B", "grid": "#D9E1E8",
    "paper": "#FFFFFF", "panel": "#F7F9FB", "cestoda": "#D8872D",
    "trematoda": "#287E8E", "other": "#68819B", "unknown": "#C7CFD8",
    "hydrophobic": "#F1D99B", "polar": "#B9D9C7",
    "positive": "#A9C7E6", "negative": "#E9B3A9", "aromatic": "#D2B8D9",
    "special": "#D8DEE6", "focal": "#23384D", "white": "#FFFFFF",
}


def read_tsv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def aa_color(aa: str) -> str:
    if aa in "LIVAM": return COLORS["hydrophobic"]
    if aa in "FYW": return COLORS["aromatic"]
    if aa in "KRH": return COLORS["positive"]
    if aa in "DE": return COLORS["negative"]
    if aa in "STNQ": return COLORS["polar"]
    return COLORS["special"]


class NewickParser:
    def __init__(self, s: str):
        self.s, self.i = s.strip(), 0

    def parse(self):
        node = self.subtree()
        return node

    def subtree(self):
        children = []
        if self.s[self.i] == "(":
            self.i += 1
            while True:
                children.append(self.subtree())
                if self.s[self.i] == ",": self.i += 1; continue
                if self.s[self.i] == ")": self.i += 1; break
                raise ValueError("Malformed Newick tree")
        label = []
        while self.i < len(self.s) and self.s[self.i] not in ",():;":
            label.append(self.s[self.i]); self.i += 1
        name = "".join(label).strip()
        length = 0.0
        if self.i < len(self.s) and self.s[self.i] == ":":
            self.i += 1; num = []
            while self.i < len(self.s) and self.s[self.i] not in ",();":
                num.append(self.s[self.i]); self.i += 1
            try: length = float("".join(num))
            except ValueError: length = 0.0
        return {"name": name, "length": length, "children": children}


def walk(node, dist=0.0):
    node["xdepth"] = dist
    if not node["children"]:
        yield node
    else:
        for child in node["children"]:
            yield from walk(child, dist + child["length"])


def assign_y(node, ymap, next_y):
    if not node["children"]:
        node["y"] = ymap[node["name"]]
    else:
        for child in node["children"]:
            assign_y(child, ymap, next_y)
        node["y"] = sum(c["y"] for c in node["children"]) / len(node["children"])


def svg_text(x, y, text, size=10, fill=None, weight="normal", anchor="start", family="Arial, Helvetica, sans-serif"):
    return (f'<text x="{x:.2f}" y="{y:.2f}" font-family="{family}" font-size="{size}" '
            f'font-weight="{weight}" fill="{fill or COLORS["ink"]}" text-anchor="{anchor}">'
            f'{html.escape(str(text))}</text>')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--context", type=Path, default=DEFAULT_CONTEXT)
    ap.add_argument("--tree", type=Path, default=DEFAULT_TREE)
    ap.add_argument("--id-map", type=Path, default=None,
                    help="Optional TSV with Species and Protein_ID columns")
    ap.add_argument("--outdir", type=Path, default=ROOT)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    records = read_tsv(args.context)
    by_species = {r["Species"]: r for r in records}
    protein_ids = {}
    if args.id_map:
        id_rows = read_tsv(args.id_map)
        if not id_rows or not {"Species", "Protein_ID"}.issubset(id_rows[0]):
            raise SystemExit("ID map must be a TSV with Species and Protein_ID columns")
        protein_ids = {r["Species"]: r["Protein_ID"] for r in id_rows if r.get("Protein_ID", "").strip()}
    tree_text = args.tree.read_text(encoding="utf-8-sig").strip()
    root = NewickParser(tree_text).parse()
    tips = list(walk(root))
    if not tips: raise SystemExit("No tree tips found")
    species_order = [tip["name"] for tip in tips]
    missing_meta = [s for s in species_order if s not in by_species]

    # Full local 13-aa alignment centered on human SF3B1 position 1066.
    # The source table reports the homologous 1051-1081 context and mapping QC.
    focus_start, focus_end = 1060, 1072
    seq_start = 1051
    # Show every callable sequence, ordered exactly as tips appear in panel b.
    tree_rank = {s: i for i, s in enumerate(species_order)}
    chosen = sorted(
        [r for r in records if r["Site_callable"] == "YES"],
        key=lambda r: tree_rank.get(r["Species"], 10**6),
    )
    aligned = []
    for r in chosen:
        seq = r["Aligned_local_context"]
        i0, i1 = focus_start - seq_start, focus_end - seq_start + 1
        sub = seq[i0:i1]
        if len(sub) != focus_end - focus_start + 1:
            continue
        aligned.append((r, sub))

    # Export exact displayed MSA strings and tree tip states for auditability.
    with (args.outdir / "Figure6_panelA_displayed_alignment.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["Species", "Protein_ID", "Group", "Human_coordinate_window", "Aligned_residues", "Focal_residue_1066", "Site_callable"])
        for r, seq in aligned: w.writerow([r["Species"], protein_ids.get(r["Species"], ""), r["Group"], f"{focus_start}-{focus_end}", seq, seq[1066-focus_start], r["Site_callable"]])
    with (args.outdir / "Figure6_panelB_tree_tip_states.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t"); w.writerow(["Species", "Group", "Residue_at_human_aligned_1066", "Callable"])
        for s in species_order:
            r = by_species.get(s, {})
            w.writerow([s, r.get("Group", "NA"), r.get("Residue", "NA"), r.get("Site_callable", "NO")])

    # Canvas and layout in SVG user units; all text and geometry remain vector.
    W, H = 1360, 1030
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="340mm" height="257.5mm" viewBox="0 0 {W} {H}">',
           '<rect width="100%" height="100%" fill="#FFFFFF"/>',
           '<style>text{font-variant-ligatures:none} .mono{font-family:Consolas,Menlo,monospace}</style>']
    out.append(svg_text(42, 35, "Figure 6 | SF3B1 L1066I: a candidate coevolutionary clue", 22, COLORS["ink"], "bold"))
    out.append(svg_text(42, 57, "Residue states are mapped to the human SF3B1 coordinate; structural interpretation is reserved for the model comparison.", 10, COLORS["muted"]))

    # Panel a: grouped, color-coded sequence alignment.
    ax, ay, aw = 42, 82, 630
    out.append(svg_text(ax, ay, "a", 17, COLORS["ink"], "bold"))
    out.append(svg_text(ax+22, ay, "Local multiple-sequence alignment", 13, COLORS["ink"], "bold"))
    out.append(svg_text(ax+22, ay+17, f"Human SF3B1 {focus_start}–{focus_end}; focal site 1066 boxed", 9, COLORS["muted"]))
    row_y = ay + 42
    label_x = ax + 6
    seq_x = ax + 120
    cell_w, row_h = 27, 16
    out.append(svg_text(label_x, row_y, "SPECIES", 8, COLORS["muted"], "bold"))
    for j, pos in enumerate(range(focus_start, focus_end+1)):
        out.append(svg_text(seq_x+j*cell_w+cell_w/2, row_y, str(pos), 7, COLORS["muted"], anchor="middle", family="Consolas, monospace"))
    id_x = seq_x + (focus_end-focus_start+1)*cell_w + 10
    if args.id_map:
        out.append(svg_text(id_x, row_y, "PROTEIN ID", 8, COLORS["muted"], "bold"))
    row_y += 11
    for r, seq in aligned:
        grp = r["Group"]
        group_color = COLORS["cestoda"] if grp == "Cestoda" else (COLORS["trematoda"] if grp == "Trematoda" else COLORS["other"])
        out.append(f'<circle cx="{label_x+3}" cy="{row_y-3.5}" r="2.5" fill="{group_color}"/>')
        out.append(svg_text(label_x+11, row_y+1, r["Species"], 8, COLORS["ink"]))
        for j, aa in enumerate(seq):
            xx = seq_x + j*cell_w
            focal = (focus_start+j == 1066)
            out.append(f'<rect x="{xx+1}" y="{row_y-10}" width="{cell_w-2}" height="12" rx="2" fill="{aa_color(aa)}" stroke="{COLORS["focal"] if focal else "#FFFFFF"}" stroke-width="{2 if focal else 0.5}"/>')
            out.append(svg_text(xx+cell_w/2, row_y+1, aa, 10, COLORS["ink"], "bold" if focal else "normal", "middle", "Consolas, Menlo, monospace"))
        if args.id_map:
            pid = protein_ids.get(r["Species"], "ID_NOT_MAPPED")
            out.append(svg_text(id_x, row_y+1, pid, 7.1, COLORS["ink"]))
        row_y += row_h
    note_y = min(row_y+5, 1000)
    c19 = sum(1 for r in records if r["Group"] == "Cestoda" and r["Residue"] == "I" and r["Site_callable"] == "YES")
    cn = sum(1 for r in records if r["Group"] == "Cestoda" and r["Site_callable"] == "YES")
    tL = sum(1 for r in records if r["Group"] == "Trematoda" and r["Residue"] == "L" and r["Site_callable"] == "YES")
    tn = sum(1 for r in records if r["Group"] == "Trematoda" and r["Site_callable"] == "YES")
    if args.id_map:
        absent_ids = sum(r["Species"] not in protein_ids for r, _ in aligned)
        if absent_ids:
            raise SystemExit(f"ID map lacks Protein_ID for {absent_ids} displayed species; refusing to export incomplete labels")
    out.append(svg_text(ax+4, note_y, f"All {len(aligned)} callable sequences follow the same tip order as panel b; dots mark taxonomic group.", 9, COLORS["muted"]))

    # Panel b: branch-length proportional tree with colored terminal residue states.
    bx, by, bw, bh = 685, 82, 635, 920
    out.append(svg_text(bx, by, "b", 17, COLORS["ink"], "bold"))
    out.append(svg_text(bx+22, by, "Residue state on the species tree", 13, COLORS["ink"], "bold"))
    out.append(svg_text(bx+22, by+17, "I is fixed among callable cestode sequences; tips with insufficient coverage are shown as unknown.", 9, COLORS["muted"]))
    tree_top, tree_bottom = by+49, by+bh-11
    n = len(tips)
    gap = (tree_bottom-tree_top)/max(n-1, 1)
    ymap = {tip["name"]: tree_top+i*gap for i, tip in enumerate(tips)}
    assign_y(root, ymap, 0)
    xmax = max(t["xdepth"] for t in tips) or 1.0
    tree_left, tree_right = bx+5, bx+415
    label_start = tree_right+28
    out.append(f'<line x1="{tree_left}" y1="{tree_top-10}" x2="{tree_right}" y2="{tree_top-10}" stroke="{COLORS["grid"]}"/>')

    def tx(node): return tree_left + (node["xdepth"]/xmax)*(tree_right-tree_left)
    def draw(node):
        if node["children"]:
            ys = [c["y"] for c in node["children"]]
            out.append(f'<line x1="{tx(node):.2f}" y1="{min(ys):.2f}" x2="{tx(node):.2f}" y2="{max(ys):.2f}" stroke="#8192A3" stroke-width="1"/>')
            for c in node["children"]:
                out.append(f'<line x1="{tx(node):.2f}" y1="{c["y"]:.2f}" x2="{tx(c):.2f}" y2="{c["y"]:.2f}" stroke="#8192A3" stroke-width="1"/>')
                draw(c)
        else:
            s = node["name"]; r = by_species.get(s, {})
            residue = r.get("Residue", "NA") if r.get("Site_callable") == "YES" else "NA"
            group = r.get("Group", "")
            color = COLORS["cestoda"] if residue == "I" else (COLORS["trematoda"] if residue == "L" and group == "Trematoda" else (COLORS["other"] if residue == "L" else COLORS["unknown"]))
            yy = node["y"]
            out.append(f'<circle cx="{tree_right+8}" cy="{yy:.2f}" r="3.3" fill="{color}" stroke="#FFFFFF" stroke-width="0.8"/>')
            out.append(svg_text(label_start, yy+2.5, s, 7.3, COLORS["ink"]))
            out.append(svg_text(label_start+50, yy+2.5, residue, 7.2, color if residue != "NA" else COLORS["muted"], "bold", anchor="middle"))
    draw(root)
    # Legend and concise scope note.
    ly = 1008
    for i, (label, color) in enumerate((("Cestoda: I", COLORS["cestoda"]), ("Trematoda: L", COLORS["trematoda"]), ("Other callable: L", COLORS["other"]), ("Not callable", COLORS["unknown"]))):
        xx = bx + i*145
        out.append(f'<circle cx="{xx+4}" cy="{ly-3}" r="4" fill="{color}"/>')
        out.append(svg_text(xx+14, ly, label, 8, COLORS["muted"]))
    out.append(svg_text(42, 1020, "Position 1066 is human-coordinate mapped; group counts follow the site-level conservation audit. No structural effect is inferred from sequence state alone.", 8, COLORS["muted"]))
    out.append('</svg>')

    svg_path = args.outdir / "Figure6_SF3B1_L1066I_panels_ab.svg"
    svg_path.write_text("\n".join(out), encoding="utf-8")
    print(f"SVG: {svg_path}")
    print(f"Displayed alignment rows: {len(aligned)}; tree tips: {len(tips)}; tips without metadata: {len(missing_meta)}")
    print(f"Callable focal counts: cestode I={c19}/{cn}; trematode L={tL}/{tn}")
    print(f"Panel A displayed data: {args.outdir / 'Figure6_panelA_displayed_alignment.tsv'}")
    print(f"Panel B displayed data: {args.outdir / 'Figure6_panelB_tree_tip_states.tsv'}")


if __name__ == "__main__":
    main()
