#!/usr/bin/env python3
"""Draw Figure 4: splice architecture and length-adjusted splicing residuals.

Inputs are the reviewed TSV files in figure4_inputs_review/. The script
creates editable SVG, vector PDF, and a TSV of the plotted estimates.

Run from this folder:
  python plot_figure4_splice_architecture.py

Panel c uses the prespecified expanded-master v2 MAIN analysis, threshold=5,
and CONTINUOUS_W9 length correction (Primary_method=YES). Branch points are
motif-based candidates (YTNAY), not experimentally mapped branch points.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
from xml.sax.saxutils import escape

from reportlab.pdfgen import canvas as pdf_canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

W, H = 1800, 1480
INK = "#22313D"
MUTED = "#647482"
GRID = "#D9E1E7"
PALE = "#F3F6F8"
BLUE = "#3478A5"
TEAL = "#32877F"
ORANGE = "#D77839"
PURPLE = "#7865A6"
GREEN = "#3D8B69"
RED = "#C46A5A"
WHITE = "#FFFFFF"


def read_tsv(path: Path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def find(rows, **criteria):
    for row in rows:
        if all(row.get(k) == v for k, v in criteria.items()):
            return row
    raise ValueError(f"No row matches {criteria}")


def num(row, key):
    return float(row[key])


class Drawing:
    def __init__(self): self.ops = []
    def rect(self,x,y,w,h,fill="none",stroke="none",sw=1,rx=0): self.ops.append(("rect",x,y,w,h,fill,stroke,sw,rx))
    def line(self,x1,y1,x2,y2,color=INK,sw=1,dash=None): self.ops.append(("line",x1,y1,x2,y2,color,sw,dash))
    def circle(self,x,y,r,fill,stroke="none",sw=1): self.ops.append(("circle",x,y,r,fill,stroke,sw))
    def text(self,x,y,s,size=18,color=INK,weight="normal",anchor="start"): self.ops.append(("text",x,y,str(s),size,color,weight,anchor))
    def arrow(self,x1,y1,x2,y2,color=INK,sw=2):
        self.line(x1,y1,x2,y2,color,sw)
        a=math.atan2(y2-y1,x2-x1); L=12; q=5
        bx=x2-L*math.cos(a); by=y2-L*math.sin(a)
        pts=((x2,y2),(bx+q*math.sin(a),by-q*math.cos(a)),(bx-q*math.sin(a),by+q*math.cos(a)))
        self.ops.append(("tri",pts,color))
    def svg(self,path):
        out=[f'<svg xmlns="http://www.w3.org/2000/svg" width="13.5in" height="11.1in" viewBox="0 0 {W} {H}">',f'<rect width="100%" height="100%" fill="{WHITE}"/>']
        for o in self.ops:
            if o[0]=="rect":
                _,x,y,w,h,fi,st,sw,rx=o; out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fi}" stroke="{st}" stroke-width="{sw}"/>')
            elif o[0]=="line":
                _,x1,y1,x2,y2,c,sw,da=o; ds=f' stroke-dasharray="{da}"' if da else ""; out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{sw}" stroke-linecap="round"{ds}/>')
            elif o[0]=="circle":
                _,x,y,r,fi,st,sw=o; out.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fi}" stroke="{st}" stroke-width="{sw}"/>')
            elif o[0]=="text":
                _,x,y,s,z,c,wt,an=o; out.append(f'<text x="{x}" y="{y}" fill="{c}" font-family="Arial,Helvetica,sans-serif" font-size="{z}" font-weight="{wt}" text-anchor="{an}">{escape(s)}</text>')
            elif o[0]=="tri":
                _,pts,c=o; out.append('<polygon points="'+' '.join(f'{x},{y}' for x,y in pts)+f'" fill="{c}"/>')
        out.append('</svg>'); path.write_text('\n'.join(out),encoding='utf-8')
    def pdf(self,path):
        scale=.54; c=pdf_canvas.Canvas(str(path),pagesize=(W*scale,H*scale),pageCompression=1)
        # Embed Arial so prime marks, Greek delta, and mathematical minus signs
        # remain legible in the vector PDF on non-Windows systems as well.
        if "Figure4Arial" not in pdfmetrics.getRegisteredFontNames():
            pdfmetrics.registerFont(TTFont("Figure4Arial",r"C:\Windows\Fonts\arial.ttf"))
            pdfmetrics.registerFont(TTFont("Figure4Arial-Bold",r"C:\Windows\Fonts\arialbd.ttf"))
        c.setTitle("Figure 4. Splice architecture and length-adjusted splicing residuals")
        c.setAuthor("Comparative intron-length study")
        c.setFillColor(HexColor(WHITE)); c.rect(0,0,W*scale,H*scale,fill=1,stroke=0)
        for o in self.ops:
            t=o[0]
            if t=="rect":
                _,x,y,w,h,fi,st,sw,rx=o
                if fi!="none": c.setFillColor(HexColor(fi))
                if st!="none": c.setStrokeColor(HexColor(st)); c.setLineWidth(sw*scale)
                c.roundRect(x*scale,(H-y-h)*scale,w*scale,h*scale,rx*scale,fill=int(fi!="none"),stroke=int(st!="none"))
            elif t=="line":
                _,x1,y1,x2,y2,col,sw,da=o; c.setStrokeColor(HexColor(col)); c.setLineWidth(sw*scale)
                c.setDash([float(v)*scale for v in da.split(",")] if da else [])
                c.line(x1*scale,(H-y1)*scale,x2*scale,(H-y2)*scale); c.setDash([])
            elif t=="circle":
                _,x,y,r,fi,st,sw=o
                if fi!="none": c.setFillColor(HexColor(fi))
                if st!="none": c.setStrokeColor(HexColor(st)); c.setLineWidth(sw*scale)
                c.circle(x*scale,(H-y)*scale,r*scale,fill=int(fi!="none"),stroke=int(st!="none"))
            elif t=="text":
                _,x,y,s,z,col,wt,an=o; font="Figure4Arial-Bold" if wt in ("bold","700") else "Figure4Arial"; fs=z*scale
                c.setFont(font,fs); c.setFillColor(HexColor(col)); xx=x*scale; yy=(H-y)*scale-fs*.28
                if an=="middle": xx-=stringWidth(s,font,fs)/2
                elif an=="end": xx-=stringWidth(s,font,fs)
                c.drawString(xx,yy,s)
            elif t=="tri":
                _,pts,col=o; p=c.beginPath(); p.moveTo(pts[0][0]*scale,(H-pts[0][1])*scale)
                for x,y in pts[1:]: p.lineTo(x*scale,(H-y)*scale)
                p.close(); c.setFillColor(HexColor(col)); c.drawPath(p,fill=1,stroke=0)
        c.showPage(); c.save()


def panel(d,x,y,w,h,label,title,subtitle):
    d.rect(x,y,w,h,WHITE,GRID,1.5,16)
    d.text(x+24,y+38,label,25,INK,"bold")
    d.text(x+63,y+38,title,21,INK,"bold")
    d.text(x+24,y+68,subtitle,13,MUTED)


def draw(inp: Path,out: Path):
    arch=read_tsv(inp/"All_50_species_exact_peak_splice_architecture_contrast_summary.tsv")
    resid=read_tsv(inp/"All_50_species_RNAseq_expanded_master_v2_peak_splicing_length_residual_main_residual_tests.tsv")
    w34=read_tsv(inp/"All_50_species_shared_homologous_W34_paired_contrasts.tsv")
    d=Drawing(); vals=[]

    # a. Architecture schematic and its quantitative contrast are combined.
    panel(d,55,40,1690,340,"a","W73 has an extended donor-to-branch-point interval","Left: conceptual splice architecture, not to scale. Right: species-balanced W73 − W34 contrasts; closest-25 candidate BP rule (n=19 species).")
    d.line(935,120,935,352,GRID,2)
    d.text(90,185,"W34",15,BLUE,"bold"); d.text(90,285,"W73",15,ORANGE,"bold")
    d.text(245,135,"5′SS",10,BLUE,"bold","middle"); d.text(420,135,"candidate BP",10,ORANGE,"bold","middle")
    d.text(580,135,"PPT",10,TEAL,"bold","middle"); d.text(755,135,"3′SS",10,PURPLE,"bold","middle")
    for yy,xBP,xPPT0,xPPT1,x3 in [(185,420,520,655,755),(285,600,690,825,885)]:
        d.line(160,yy,910,yy,INK,4); d.rect(233,yy-14,24,28,BLUE,"none",0,4)
        d.circle(xBP,yy,12,ORANGE,WHITE,2.5); d.rect(xPPT0,yy-9,xPPT1-xPPT0,18,TEAL,"none",0,8)
        d.rect(x3-12,yy-14,24,28,PURPLE,"none",0,4)
    d.arrow(258,326,585,326,ORANGE,2); d.text(420,348,"longer W73 donor-to-candidate-BP segment",10.5,ORANGE,"bold","middle")
    cd=find(arch,Peak="CEST73_VS_CEST34",BP_rule="closest25",Metric="Donor_to_BP")
    cb=find(arch,Peak="CEST73_VS_CEST34",BP_rule="closest25",Metric="BP_to_3SS")
    chart_l,chart_r,axis_y,vmax=1195,1575,329,40
    for tick in (0,10,20,30,40):
        xx=chart_l+(chart_r-chart_l)*tick/vmax; d.line(xx,174,xx,axis_y,GRID,1)
        d.text(xx,axis_y+19,str(tick),9.5,MUTED,"normal","middle")
    d.text((chart_l+chart_r)/2,axis_y+38,"W73 − W34 difference (nt)",10,MUTED,"normal","middle")
    for cy,label,r,col in [(213,"Donor-to-BP",cd,ORANGE),(278,"BP-to-3′SS",cb,PURPLE)]:
        est=num(r,"Mean_species_effect"); lo=num(r,"Bootstrap95_low"); hi=num(r,"Bootstrap95_high")
        d.text(970,cy-8,label,12,INK,"bold"); d.text(970,cy+13,f"{est:.2f} nt [{lo:.2f}, {hi:.2f}]",10.5,col)
        xx=lambda z:chart_l+(chart_r-chart_l)*z/vmax
        d.line(xx(lo),cy,xx(hi),cy,col,5); d.line(xx(lo),cy-9,xx(lo),cy+9,col,2); d.line(xx(hi),cy-9,xx(hi),cy+9,col,2); d.circle(xx(est),cy,7,col,WHITE,1.5)
        vals.append({"Panel":"a","Metric":label,"Estimate":est,"CI_low":lo,"CI_high":hi,"N_species":r["N_species"],"BP_rule":"closest25","Unit":"nt","Contrast":"W73 minus W34"})

    # b. Paired cross-lineage contrasts at shared homologous W34 sites.
    panel(d,55,405,825,425,"b","W34 architecture at shared homologous sites","Paired site-level differences (Cestoda − Trematoda); 3,117 sites across 1,691 OGs")
    bm=[("Canonical GT–AG","Canonical_GT_AG","fraction",.004),("PPT20 pyrimidine fraction","PPT20_Y_fraction","fraction",.04),
        ("PPT30 pyrimidine fraction","PPT30_Y_fraction","fraction",.04),("Candidate BP A-to-3′SS distance","Branchpoint_A_to_3SS_distance","nt",.6)]
    xL,xR,y0,rowh=465,810,493,70
    for i,(lab,key,unit,lim) in enumerate(bm):
        r=find(w34,Metric=key); est=num(r,"Mean_paired_Cestoda_minus_Trematoda"); lo=num(r,"Orthogroup_cluster_bootstrap_low95"); hi=num(r,"Orthogroup_cluster_bootstrap_high95")
        cy=y0+i*rowh; d.text(82,cy+3,lab,14,INK,"bold"); d.text(82,cy+24,f"Difference {est:+.4f} {unit}  (95% CI {lo:+.4f}, {hi:+.4f})",11.5,MUTED)
        mid=(xL+xR)/2; d.line(xL,cy+43,xR,cy+43,GRID,2); d.line(mid,cy+33,mid,cy+53,INK,1.5)
        xx=lambda z:mid+z/lim*(xR-xL)/2; col=BLUE if est<0 else TEAL
        d.line(xx(lo),cy+43,xx(hi),cy+43,col,4); d.line(xx(lo),cy+36,xx(lo),cy+50,col,2); d.line(xx(hi),cy+36,xx(hi),cy+50,col,2); d.circle(xx(est),cy+43,7,col,WHITE,1.5)
        d.text(xL,cy+59,f"n={r['Shared_sites']} paired sites",9.5,MUTED)
        vals.append({"Panel":"b","Metric":lab,"Estimate":est,"CI_low":lo,"CI_high":hi,"N_sites":r["Shared_sites"],"Unit":unit,"Contrast":"Cestoda minus Trematoda"})
    d.text(80,812,"Canonical splice-site usage is nearly identical; PPT composition and motif-based BP spacing show small shifts.",10.5,MUTED)

    # c. Positive residuals under the prespecified length-adjusted model.
    panel(d,905,405,840,425,"c","Peak classes show positive residuals vs non-peak baseline","Residual = peak evidence minus the smoothed same-length OTHER baseline; exact sign-flip P and bootstrap 95% CI")
    rr=[("Cestoda, ~34 nt","Cestoda","P34_residual_vs_zero",BLUE),("Cestoda, ~73 nt","Cestoda","P73_residual_vs_zero",ORANGE),("Trematoda, ~34 nt","Trematoda","P34_residual_vs_zero",TEAL)]
    forest=[]
    for lab,grp,test,col in rr: forest.append((lab,find(resid,Threshold="5",Method="CONTINUOUS_W9",Group=grp,Test=test,Primary_method="YES"),col))
    left,right,maxv,ystart,gap=1240,1550,.022,550,73
    for tick in (0,.005,.010,.015,.020):
        xx=left+(right-left)*tick/maxv; d.line(xx,525,xx,758,GRID,1); d.text(xx,777,f"{tick:.3f}",9,MUTED,"normal","middle")
    d.line(left,525,left,758,INK,1.5)
    for i,(lab,r,col) in enumerate(forest):
        cy=ystart+i*gap; est=num(r,"Mean_species_effect"); lo=num(r,"Bootstrap95_low"); hi=num(r,"Bootstrap95_high")
        d.text(930,cy+3,lab,12,INK,"bold"); d.text(930,cy+22,f"n={r['N_species']}; +{r['Species_positive']}/−{r['Species_negative']}",9.5,MUTED)
        xx=lambda v:left+(right-left)*v/maxv
        d.line(xx(lo),cy,xx(hi),cy,col,5); d.line(xx(lo),cy-10,xx(lo),cy+10,col,2); d.line(xx(hi),cy-10,xx(hi),cy+10,col,2); d.circle(xx(est),cy,8,col,WHITE,1.5)
        d.text(1580,cy-3,f"{est:.4f} [{lo:.4f}, {hi:.4f}]",9.2,INK)
        d.text(1580,cy+13,f"exact P={float(r['Exact_signflip_P']):.4f}",9.2,GREEN if float(r["Exact_signflip_P"])<.05 else ORANGE,"bold")
        vals.append({"Panel":"c","Group":lab,"Estimate":est,"CI_low":lo,"CI_high":hi,"Exact_signflip_P":r["Exact_signflip_P"],"N_species":r["N_species"],"Method":r["Method"],"Threshold":r["Threshold"]})
    d.text(930,812,"Cestode classes pass the exact P < 0.05 test. Trematode W34 is positive in 5/5 species, but P=0.0625 (n=5).",9.2,MUTED)

    # d. Rule robustness for the two architectural distances.
    panel(d,55,855,1690,540,"d","Branch-point rule robustness","W73 − W34 geometry contrasts; all five rules give positive estimates with 95% CIs excluding zero (n=19 species)")
    rules=["closest20","closest25","closest30","farthest3ss","nearest3ss"]
    metrics=[("Donor-to-BP","Donor_to_BP",ORANGE),("BP-to-3′SS","BP_to_3SS",PURPLE)]
    gx,gy,cw,ch=440,1040,250,145
    for j,rule in enumerate(rules): d.text(gx+j*cw+(cw-12)/2,gy-25,rule.replace("farthest3ss","farthest 3′SS").replace("nearest3ss","nearest 3′SS"),10,MUTED,"normal","middle")
    for i,(lab,metric,col) in enumerate(metrics):
        cy=gy+i*ch; d.text(155,cy+50,lab,14,INK,"bold")
        for j,rule in enumerate(rules):
            r=find(arch,Peak="CEST73_VS_CEST34",BP_rule=rule,Metric=metric); ok=r["CI_excludes_zero"]=="YES" and num(r,"Mean_species_effect")>0
            x=gx+j*cw; d.rect(x,cy,cw-12,100,"#E7F2ED" if ok else "#F8E9E6",WHITE,1,8)
            d.text(x+(cw-12)/2,cy+41,f"+{num(r,'Mean_species_effect'):.1f} nt",15,col,"bold","middle")
            d.text(x+(cw-12)/2,cy+68,"95% CI > 0" if ok else "CI overlaps 0",11,GREEN if ok else RED,"bold","middle")
            vals.append({"Panel":"d","Group":lab,"Rule":rule,"Estimate":num(r,"Mean_species_effect"),"CI_low":num(r,"Bootstrap95_low"),"CI_high":num(r,"Bootstrap95_high"),"CI_excludes_zero":r["CI_excludes_zero"],"N_species":r["N_species"]})
    d.text(155,1350,"The rule sensitivity supports a longer donor-to-BP interval and a modestly longer BP-to-3′SS interval in W73.",11,MUTED)

    d.text(60,1440,"Candidate branch points were identified by motif search and are not experimentally verified. Architecture contrasts and residuals use distinct datasets and models.",10.5,MUTED)
    out.mkdir(parents=True,exist_ok=True)
    d.svg(out/"Figure4_splice_architecture_residuals.svg")
    d.pdf(out/"Figure4_splice_architecture_residuals.pdf")
    with (out/"Figure4_source_values.tsv").open("w",encoding="utf-8",newline="") as fh:
        wr=csv.DictWriter(fh,fieldnames=sorted({k for x in vals for k in x}),delimiter="\t"); wr.writeheader(); wr.writerows(vals)
    print("Wrote:")
    for fn in ("Figure4_splice_architecture_residuals.svg","Figure4_splice_architecture_residuals.pdf","Figure4_source_values.tsv"): print(out/fn)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir",type=Path,default=Path(__file__).with_name("figure4_inputs_review"))
    ap.add_argument("--output-dir",type=Path,default=Path(__file__).with_name("figures"))
    a=ap.parse_args(); draw(a.input_dir,a.output_dir)


if __name__=="__main__": main()
