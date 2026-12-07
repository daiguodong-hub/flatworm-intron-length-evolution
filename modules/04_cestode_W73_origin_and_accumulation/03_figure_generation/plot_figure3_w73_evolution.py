#!/usr/bin/env python3
"""Create a vector Figure 3 for the cestode ~73-nt intron peak.

Inputs are the 12 reviewed TSV/Newick files in figure3_inputs_review/.
The script uses only the Python standard library and ReportLab (for PDF).
It writes an editable SVG, a vector PDF, and a compact source-values TSV.

Example:
  python plot_figure3_w73_evolution.py \
    --input-dir figure3_inputs_review --output-dir figures

Interpretation notes:
* Source fractions are posterior expected event contributions at focal W73 sites.
* Branch marks show expected CTMC transitions, not observed individual events.
* Entry/exit/dwell comparisons are point estimates; dwell fraction is occupancy,
  not a per-event retention probability.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path
from xml.sax.saxutils import escape

from reportlab.pdfgen import canvas as pdf_canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.pdfmetrics import stringWidth


W, H = 1800, 1280  # SVG coordinate system; PDF is scaled to 13.5 x 9.6 in.
INK = "#24313D"
MUTED = "#687783"
GRID = "#DCE3E8"
PANEL = "#FFFFFF"
BG = "#FFFFFF"
GAIN = "#2878A5"
REMODEL = "#8064A2"
W73 = "#D87532"
ENTRY = "#2B7A78"
EXIT = "#D87532"
DWELL = "#5B6770"
PALE = "#F3F6F8"
TREE_GREY = "#C8D0D6"
TREE_HIT = "#C66A32"


def read_tsv(path: Path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def first(rows, **criteria):
    for row in rows:
        if all(row.get(k) == v for k, v in criteria.items()):
            return row
    raise ValueError("No row matches " + repr(criteria))


def f(row, key):
    return float(row[key])


class Drawing:
    """Small shared vector API that emits SVG and PDF from the same geometry."""
    def __init__(self):
        self.ops = []

    def rect(self, x, y, w, h, fill="none", stroke="none", sw=1, rx=0):
        self.ops.append(("rect", x, y, w, h, fill, stroke, sw, rx))

    def line(self, x1, y1, x2, y2, color=INK, sw=1, dash=None):
        self.ops.append(("line", x1, y1, x2, y2, color, sw, dash))

    def circle(self, x, y, r, fill, stroke="none", sw=1):
        self.ops.append(("circle", x, y, r, fill, stroke, sw))

    def ribbon(self, x0, top0, bottom0, x1, top1, bottom1, fill):
        dx=x1-x0
        self.ops.append(("ribbon",x0,top0,bottom0,x1,top1,bottom1,fill,dx*0.42))

    def text(self, x, y, value, size=18, color=INK, weight="normal", anchor="start"):
        self.ops.append(("text", x, y, str(value), size, color, weight, anchor))

    def arrow(self, x1, y1, x2, y2, color, sw=2):
        self.line(x1, y1, x2, y2, color, sw)
        ang = math.atan2(y2-y1, x2-x1)
        alen, aw = 13, 6
        bx, by = x2-alen*math.cos(ang), y2-alen*math.sin(ang)
        p1 = (x2, y2)
        p2 = (bx+aw*math.sin(ang), by-aw*math.cos(ang))
        p3 = (bx-aw*math.sin(ang), by+aw*math.cos(ang))
        self.ops.append(("triangle", p1, p2, p3, color))

    def svg(self, path: Path):
        out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="13.5in" height="9.6in" viewBox="0 0 {W} {H}">']
        out.append('<rect width="100%" height="100%" fill="#FFFFFF"/>')
        for op in self.ops:
            t = op[0]
            if t == "rect":
                _, x,y,w,h,fill,stroke,sw,rx = op
                out.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" rx="{rx:.2f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.2f}"/>')
            elif t == "line":
                _,x1,y1,x2,y2,color,sw,dash=op
                da = f' stroke-dasharray="{dash}"' if dash else ""
                out.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{color}" stroke-width="{sw:.2f}" stroke-linecap="round"{da}/>')
            elif t == "circle":
                _,x,y,r,fill,stroke,sw=op
                out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r:.2f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.2f}"/>')
            elif t == "ribbon":
                _,x0,t0,b0,x1,t1,b1,fill,curve=op
                path_d=(f'M {x0:.2f} {t0:.2f} C {x0+curve:.2f} {t0:.2f}, {x1-curve:.2f} {t1:.2f}, {x1:.2f} {t1:.2f} '
                      f'L {x1:.2f} {b1:.2f} C {x1-curve:.2f} {b1:.2f}, {x0+curve:.2f} {b0:.2f}, {x0:.2f} {b0:.2f} Z')
                out.append(f'<path d="{path_d}" fill="{fill}" fill-opacity="0.78" stroke="none"/>')
            elif t == "text":
                _,x,y,s,size,color,weight,anchor=op
                out.append(f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" font-family="Arial, Helvetica, sans-serif" font-size="{size:.2f}" font-weight="{weight}" text-anchor="{anchor}">{escape(s)}</text>')
            elif t == "triangle":
                _,p1,p2,p3,color=op
                pts=" ".join(f"{x:.2f},{y:.2f}" for x,y in (p1,p2,p3))
                out.append(f'<polygon points="{pts}" fill="{color}"/>')
        out.append("</svg>")
        path.write_text("\n".join(out), encoding="utf-8")

    def pdf(self, path: Path):
        scale = 0.54
        c = pdf_canvas.Canvas(str(path), pagesize=(W*scale, H*scale), pageCompression=1)
        c.setTitle("Figure 3. Evolutionary origins and accumulation of the cestode ~73-nt intron peak")
        c.setAuthor("Comparative intron-length study")
        c.setFillColor(HexColor(BG)); c.rect(0, 0, W*scale, H*scale, fill=1, stroke=0)
        for op in self.ops:
            t=op[0]
            if t == "rect":
                _,x,y,w,h,fill,stroke,sw,rx=op
                if fill != "none": c.setFillColor(HexColor(fill))
                if stroke != "none": c.setStrokeColor(HexColor(stroke)); c.setLineWidth(sw*scale)
                c.roundRect(x*scale,(H-y-h)*scale,w*scale,h*scale,rx*scale,fill=int(fill!="none"),stroke=int(stroke!="none"))
            elif t == "line":
                _,x1,y1,x2,y2,color,sw,dash=op
                c.setStrokeColor(HexColor(color)); c.setLineWidth(sw*scale)
                c.setDash([float(v)*scale for v in dash.split(",")] if dash else [])
                c.line(x1*scale,(H-y1)*scale,x2*scale,(H-y2)*scale); c.setDash([])
            elif t == "circle":
                _,x,y,r,fill,stroke,sw=op
                if fill!="none": c.setFillColor(HexColor(fill))
                if stroke!="none": c.setStrokeColor(HexColor(stroke)); c.setLineWidth(sw*scale)
                c.circle(x*scale,(H-y)*scale,r*scale,fill=int(fill!="none"),stroke=int(stroke!="none"))
            elif t == "ribbon":
                _,x0,t0,b0,x1,t1,b1,fill,curve=op
                p=c.beginPath(); p.moveTo(x0*scale,(H-t0)*scale)
                p.curveTo((x0+curve)*scale,(H-t0)*scale,(x1-curve)*scale,(H-t1)*scale,x1*scale,(H-t1)*scale)
                p.lineTo(x1*scale,(H-b1)*scale)
                p.curveTo((x1-curve)*scale,(H-b1)*scale,(x0+curve)*scale,(H-b0)*scale,x0*scale,(H-b0)*scale)
                p.close(); c.setFillColor(HexColor(fill)); c.setFillAlpha(0.78); c.drawPath(p,fill=1,stroke=0); c.setFillAlpha(1)
            elif t == "text":
                _,x,y,s,size,color,weight,anchor=op
                font="Helvetica-Bold" if weight in ("bold","700") else "Helvetica"
                fs=size*scale; c.setFont(font,fs); c.setFillColor(HexColor(color))
                xx=x*scale; yy=(H-y)*scale-fs*0.28
                if anchor=="middle": xx-=stringWidth(s,font,fs)/2
                elif anchor=="end": xx-=stringWidth(s,font,fs)
                c.drawString(xx,yy,s)
            elif t == "triangle":
                _,p1,p2,p3,color=op
                p=c.beginPath(); p.moveTo(p1[0]*scale,(H-p1[1])*scale); p.lineTo(p2[0]*scale,(H-p2[1])*scale); p.lineTo(p3[0]*scale,(H-p3[1])*scale); p.close()
                c.setFillColor(HexColor(color)); c.drawPath(p,fill=1,stroke=0)
        c.showPage(); c.save()


def panel(d, x, y, w, h, label, title, subtitle):
    d.rect(x,y,w,h,PANEL,GRID,1.5,18)
    d.text(x+28,y+40,label,26,INK,"bold")
    d.text(x+67,y+40,title,23,INK,"bold")
    d.text(x+28,y+72,subtitle,14,MUTED)


def tokenize_newick(text):
    return re.findall(r"\(|\)|,|;|:[^(),;]+|[^():,;]+", text.strip())


def parse_newick(text):
    toks=tokenize_newick(text); idx=0
    def subtree():
        nonlocal idx
        node={"name":"","children":[]}
        if toks[idx]=="(":
            idx+=1
            while True:
                node["children"].append(subtree())
                if toks[idx]==",": idx+=1; continue
                if toks[idx]==")": idx+=1; break
                raise ValueError("Malformed Newick near token " + toks[idx])
            if idx<len(toks) and toks[idx] not in (",", ")", ";") and not toks[idx].startswith(":"):
                node["name"]=toks[idx]; idx+=1
        else:
            node["name"]=toks[idx]; idx+=1
        if idx<len(toks) and toks[idx].startswith(":"):
            try: node["length"]=float(toks[idx][1:])
            except ValueError: node["length"]=0.0
            idx+=1
        else: node["length"]=0.0
        return node
    root=subtree()
    return root


def leaves(node):
    if not node["children"]: return [node]
    out=[]
    for ch in node["children"]: out.extend(leaves(ch))
    return out


def descendant_names(node):
    return [x["name"] for x in leaves(node)]


def draw_tree(d, x, y, w, h, tree_text, cestoda_names, edge_values):
    root=parse_newick(tree_text)
    tips=leaves(root)
    if len(tips)!=50:
        raise ValueError(f"Expected 50 tips in named tree; found {len(tips)}")
    tip_step=(h-28)/(len(tips)-1)
    max_depth=0
    def depth_walk(node, depth=0):
        nonlocal max_depth
        node["depth"]=depth; max_depth=max(max_depth,depth)
        for ch in node["children"]: depth_walk(ch,depth+1)
    depth_walk(root)
    def assign_y(node):
        if not node["children"]:
            node["y"]=y+14+tips.index(node)*tip_step
        else:
            for ch in node["children"]: assign_y(ch)
            node["y"]=sum(ch["y"] for ch in node["children"])/len(node["children"])
    assign_y(root)
    max_depth=max(1,max_depth)
    def xcoord(node): return x+18+node["depth"]*(w-165)/max_depth
    maxv=max(edge_values.values()) if edge_values else 1
    def draw_edges(node):
        for ch in node["children"]:
            key=(node["name"],ch["name"])
            val=edge_values.get(key,0.0)
            if val>0:
                sw=0.9+2.2*math.sqrt(val/maxv)
                color=TREE_HIT
            else: sw=0.85; color=TREE_GREY
            # Standard rectangular phylogram topology; branch lengths intentionally not scaled.
            d.line(xcoord(node),node["y"],xcoord(node),ch["y"],color,sw)
            d.line(xcoord(node),ch["y"],xcoord(ch),ch["y"],color,sw)
            draw_edges(ch)
    draw_edges(root)
    for tip in tips:
        col=W73 if tip["name"] in cestoda_names else MUTED
        wt="bold" if tip["name"] in cestoda_names else "normal"
        d.text(xcoord(tip)+5,tip["y"]+3,tip["name"],9.2,col,wt)
    # compact event intensity key
    d.line(x+w-148,y+4,x+w-116,y+4,TREE_HIT,3.0)
    d.text(x+w-108,y+8,"expected W73 entry",10,MUTED)
    d.line(x+w-148,y+21,x+w-116,y+21,TREE_GREY,1)
    d.text(x+w-108,y+25,"outside focal Cestoda mapping",9.4,MUTED)


def draw_figure(inp: Path, outdir: Path):
    files={
      "source":"All_50_species_fine_ctmc_balanced_F3_events_full_source_summary.tsv",
      "boot":"All_50_species_fine_ctmc_balanced_F3_events_bootstrap_ci_summary.tsv",
      "branch":"All_50_species_fine_ctmc_balanced_F3_events_full_branch_source_summary.tsv",
      "tree":"All_50_species_intron_asr_named_tree.nwk",
      "nodes":"All_50_species_intron_asr_node_map.tsv",
      "balance":"All_50_species_F3_window_entry_exit_balance_summary.tsv",
      "contrasts":"All_50_species_F3_window_entry_exit_balance_lineage_contrasts.tsv",
      "decomp_boot":"All_50_species_exact_length_entry_exit_residence_focal_decomposition_bootstrap_summary.tsv",
    }
    for key,name in files.items():
        if not (inp/name).is_file(): raise FileNotFoundError(inp/name)
    src=read_tsv(inp/files["source"])
    boot=read_tsv(inp/files["boot"])
    branches=read_tsv(inp/files["branch"])
    nodes=read_tsv(inp/files["nodes"])
    balance=read_tsv(inp/files["balance"])
    contrasts=read_tsv(inp/files["contrasts"])
    dboot=read_tsv(inp/files["decomp_boot"])
    focal=[r for r in src if r["Scope"]=="FOCAL_EXACT_73_SITES" and r["Target_regime"]=="CESTODA"]
    focal.sort(key=lambda r:["A","S","34","M","L"].index(r["Source_state"]))
    n_sites=int(focal[0]["Sites_in_scope"])
    total_events=sum(f(r,"Posterior_expected_events") for r in focal)
    gain=next(r for r in focal if r["Source_state"]=="A")
    remodel=1.0-f(gain,"Event_contribution_fraction")
    cluster_gain=first(boot,Scope="FOCAL_EXACT_73_SITES",Resampling_scheme="ORTHOGROUP_CLUSTER",Metric="EVENT_CONTRIBUTION",Category="A")
    cluster_rem=first(boot,Scope="FOCAL_EXACT_73_SITES",Resampling_scheme="ORTHOGROUP_CLUSTER",Metric="EVENT_CONTRIBUTION",Category="ALL_PREEXISTING_REMODELING")
    cest=[r for r in nodes if r["Biological_label"]=="Cestoda crown ancestor"]
    cestoda_names=set(cest[0]["Descendant_species"].split("|")) if cest else set()
    if not cestoda_names: raise ValueError("Could not identify Cestoda tips from node map")

    edge_values={}
    for r in branches:
        if r["Scope"]!="FOCAL_EXACT_73_SITES" or r["Destination_state"]!="73": continue
        if r["Regime_3"]!="CESTODA": continue
        k=(r["Parent_node"],r["Child_node"])
        edge_values[k]=edge_values.get(k,0.0)+float(r["Expected_events_per_1000_sites"])

    rows73={r["Regime"]:r for r in balance if r["Window_state"]=="73"}
    cf=first(contrasts,Window_state="73")
    decomp={r["Regime_3"]:r for r in dboot if r["Named_window"]=="W73"}

    d=Drawing()
    d.rect(0,0,W,H,BG)
    d.text(64,47,"Evolutionary routes and lineage balance of the cestode ~73-nt intron peak",30,INK,"bold")
    d.text(66,72,"Posterior event reconstruction across homologous intron positions; length windows: 68-78 nt",15,MUTED)

    # Panel A: overall source proportions and the conditional remodeling breakdown.
    ax,ay,aw,ah=55,95,1690,420
    panel(d,ax,ay,aw,ah,"a","W73 origin and source composition","Posterior expected event contribution at focal W73 sites; overall-source intervals use Orthogroup-cluster bootstrap")
    by_state={r["Source_state"]:r for r in focal}
    gain_fraction=f(by_state["A"],"Event_contribution_fraction")
    remodel_fraction=1.0-gain_fraction
    short_fraction=f(by_state["S"],"Event_contribution_fraction")+f(by_state["34"],"Event_contribution_fraction")
    mid_fraction=f(by_state["M"],"Event_contribution_fraction")
    long_fraction=f(by_state["L"],"Event_contribution_fraction")
    source_labels={"A":"No intron (gain)","S":"Existing <30 nt","34":"Existing 30-39 nt","M":"Existing 40-67 nt","L":"Existing >78 nt"}
    source_colors={"A":GAIN,"S":"#C9B9D6","34":"#B7A4C9","M":"#967BAE","L":REMODEL}
    sx=ax+365; sw=850; sy=ay+155; rowgap=48; scale_max=55.0
    d.text(sx,ay+126,"Contribution to inferred W73-entry events (%)",13,MUTED)
    for tick in range(0,56,10):
        xx=sx+sw*tick/scale_max
        d.line(xx,sy-8,xx,sy+rowgap*5-9,GRID,1)
        d.text(xx,sy+rowgap*5+8,str(tick),10,MUTED,"normal","middle")
    for i,r in enumerate(focal):
        state=r["Source_state"]; yy=sy+i*rowgap
        value=f(r,"Event_contribution_percent"); color=source_colors[state]
        d.text(ax+38,yy+6,source_labels[state],13,INK,"bold" if state=="A" else "normal")
        d.rect(sx,yy-9,sw*value/scale_max,20,color,"none",0,5)
        d.text(sx+sw*value/scale_max+9,yy+6,f"{value:.2f}%",12,color,"bold")
    d.text(ax+1285,ay+232,f"Gain total: {100*gain_fraction:.1f}%",12,GAIN,"bold")
    d.text(ax+1285,ay+253,f"95% CI {f(cluster_gain,'CI_lower_percent'):.1f}-{f(cluster_gain,'CI_upper_percent'):.1f}%",10,MUTED)
    d.text(ax+1285,ay+295,f"Remodeling total: {100*remodel_fraction:.1f}%",12,REMODEL,"bold")
    d.text(ax+1285,ay+316,f"95% CI {f(cluster_rem,'CI_lower_percent'):.1f}-{f(cluster_rem,'CI_upper_percent'):.1f}%",10,MUTED)

    # Panel B: all-species topology with W73 entries mapped on cestode branches.
    cx,cy,cw,ch=55,545,820,665
    panel(d,cx,cy,cw,ch,"b","Lineage mapping of inferred W73 entries","Orange branches scale by expected entries into 68-78 nt within the cestode focal regime")
    tree_text=(inp/files["tree"]).read_text(encoding="utf-8-sig").strip()
    draw_tree(d,cx+27,cy+105,cw-55,ch-135,tree_text,cestoda_names,edge_values)
    d.text(cx+28,cy+ch-14,"Topology shown; branch lengths are not scaled. Orange marks the cestode W73-target analysis.",11,MUTED)

    # Panel C: net-flux divergence plus bar charts of component fluxes and dwell.
    dx,dy,dw,dh=925,545,820,665
    panel(d,dx,dy,dw,dh,"c","Net flux and its components","Net flux diverges around zero; entry, exit and dwell are shown below")
    entries=[("Cestoda",rows73["CESTODA"]), ("Trematoda",rows73["TREMATODA"])]
    maxflux=max(max(f(r,"Entry_flux"),f(r,"Exit_flux")) for _,r in entries)
    px0=dx+155; px1=dx+650; plotw=px1-px0; zero=px0+plotw/2
    top=dy+215; rowgap=85; extent=0.0025
    d.text((px0+px1)/2,dy+145,"Net flux into 68-78 nt window",12,MUTED,"normal","middle")
    for tick in (-0.002, -0.001, 0, 0.001, 0.002):
        xx=zero+plotw*tick/(2*extent)
        d.line(xx,dy+170,xx,dy+305,GRID if tick else "#65727C",1.5 if tick else 2)
        d.text(xx,dy+164,f"{tick:+.3f}" if tick else "0",10,MUTED,"normal","middle")
    for i,(lab,r) in enumerate(entries):
        y=top+i*rowgap
        entry=f(r,"Entry_flux"); ex=f(r,"Exit_flux"); net=f(r,"Net_flux"); dwell=f(r,"Dwell_fraction")
        d.text(dx+32,y+5,lab,15,INK,"bold")
        xnet=zero+plotw*net/(2*extent)
        d.rect(min(zero,xnet),y-15,abs(xnet-zero),30,ENTRY if net>0 else EXIT,"none",0,5)
        d.circle(xnet,y,10,ENTRY if net>0 else EXIT,"#FFFFFF",2)
        d.text(dx+32,y+5,lab,15,INK,"bold")
        side="Net influx" if net>0 else "Net efflux"
        anc="start" if net>0 else "end"
        label_x=xnet+15 if net>0 else xnet-15
        d.text(label_x,y-19,f"{side} {net:+.5f}",12,ENTRY if net>0 else EXIT,"bold",anc)
    # Grouped vertical bars for entry/exit and a separate dwell-fraction comparison.
    chart_y=dy+355; base_y=dy+548; chart_h=150
    d.text(dx+48,chart_y-12,"Entry and exit flux",13,INK,"bold")
    left_x=dx+65; left_w=350; max_component=0.045
    for tick in (0,0.01,0.02,0.03,0.04):
        yy=base_y-chart_h*tick/max_component
        d.line(left_x,yy,left_x+left_w,yy,GRID,1)
        d.text(left_x-8,yy+4,f"{tick:.2f}",9,MUTED,"normal","end")
    for i,(lab,r) in enumerate(entries):
        center=left_x+100+i*155
        for offset,key,color in [(-14,"Entry_flux",GAIN),(14,"Exit_flux",EXIT)]:
            val=f(r,key); bh=chart_h*val/max_component
            d.rect(center+offset-11,base_y-bh,22,bh,color,"none",0,3)
        d.text(center,base_y+17,lab,10,INK,"normal","middle")
        d.text(center-15,base_y-chart_h*f(r,"Entry_flux")/max_component-7,f"{f(r,'Entry_flux'):.5f}",8.5,GAIN,"normal","middle")
        d.text(center+15,base_y-chart_h*f(r,"Exit_flux")/max_component-7,f"{f(r,'Exit_flux'):.5f}",8.5,EXIT,"normal","middle")
    d.rect(dx+68,dy+580,12,12,GAIN,"none",0,2); d.text(dx+86,dy+590,"Entry",9.5,MUTED)
    d.rect(dx+145,dy+580,12,12,EXIT,"none",0,2); d.text(dx+163,dy+590,"Exit",9.5,MUTED)
    d.text(dx+470,chart_y-12,"Dwell fraction",13,INK,"bold")
    dw_x=dx+490; dw_w=275; dw_base=base_y; dw_h=chart_h; max_dwell=0.0055
    for tick in (0,0.002,0.004):
        yy=dw_base-dw_h*tick/max_dwell
        d.line(dw_x,yy,dw_x+dw_w,yy,GRID,1)
        d.text(dw_x-7,yy+4,f"{tick:.3f}",9,MUTED,"normal","end")
    for i,(lab,r) in enumerate(entries):
        center=dw_x+75+i*125; val=f(r,"Dwell_fraction"); bh=dw_h*val/max_dwell
        d.rect(center-16,dw_base-bh,32,bh,DWELL,"none",0,4)
        d.text(center,dw_base-bh-7,f"{val:.6f}",9,DWELL,"normal","middle")
        d.text(center,dw_base+17,lab,10,INK,"normal","middle")
    ratio_entry=f(cf,"Entry_flux_ratio_Cestoda_over_Trematoda")
    ratio_exit=f(cf,"Exit_flux_ratio_Cestoda_over_Trematoda")
    ratio_dwell=f(rows73["CESTODA"],"Dwell_fraction")/f(rows73["TREMATODA"],"Dwell_fraction")
    d.text(dx+475,dy+620,f"C/T ratio: entry {ratio_entry:.1f}x; exit {ratio_exit:.1f}x; dwell {ratio_dwell:.1f}x",10,MUTED)
    d.text(65,1250,"Flux and dwell values are descriptive point estimates; dwell fraction is an occupancy measure, not a retention probability.",12,MUTED)

    outdir.mkdir(parents=True,exist_ok=True)
    d.svg(outdir/"Figure3_W73_origin_remodeling_flux.svg")
    d.pdf(outdir/"Figure3_W73_origin_remodeling_flux.pdf")
    # Save compact numeric source values used in the artwork.
    source_rows=[]
    for r in focal:
        source_rows.append({"Panel":"a", "Metric":"W73_source_event_fraction", "Group":r["Source_state"], "Estimate":r["Event_contribution_fraction"], "CI_low":"", "CI_high":"", "Unit":"fraction"})
    for r,label in [(cluster_gain,"INTRON_GAIN"),(cluster_rem,"LENGTH_REMODELING")]:
        source_rows.append({"Panel":"b", "Metric":"W73_source_event_fraction_cluster_bootstrap", "Group":label, "Estimate":r["Point_estimate_fraction"], "CI_low":r["CI_lower_fraction"], "CI_high":r["CI_upper_fraction"], "Unit":"fraction"})
    for group,r in rows73.items():
        for metric in ("Entry_flux","Exit_flux","Net_flux","Dwell_fraction"):
            source_rows.append({"Panel":"d", "Metric":metric, "Group":group, "Estimate":r[metric], "CI_low":"", "CI_high":"", "Unit":"as reported"})
    with (outdir/"Figure3_source_values.tsv").open("w",encoding="utf-8",newline="") as fh:
        wr=csv.DictWriter(fh,fieldnames=["Panel","Metric","Group","Estimate","CI_low","CI_high","Unit"],delimiter="\t")
        wr.writeheader(); wr.writerows(source_rows)
    print("Wrote:")
    for name in ("Figure3_W73_origin_remodeling_flux.svg","Figure3_W73_origin_remodeling_flux.pdf","Figure3_source_values.tsv"):
        print(outdir/name)
    print(f"Focal W73 sites: {n_sites}; gain={f(gain,'Event_contribution_percent'):.2f}%; remodeling={100*remodel:.2f}%")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir",type=Path,default=Path(__file__).with_name("figure3_inputs_review"))
    parser.add_argument("--output-dir",type=Path,default=Path(__file__).with_name("figures"))
    args=parser.parse_args()
    draw_figure(args.input_dir,args.output_dir)


if __name__=="__main__":
    main()
