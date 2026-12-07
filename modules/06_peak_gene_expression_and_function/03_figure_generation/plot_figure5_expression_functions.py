#!/usr/bin/env python3
"""Create a vector Figure 5 for peak-associated expression and GO themes.

Inputs in figure5_inputs_review/:
  * species_contrasts.tsv: species-wise gene-length/intron-count-adjusted peak coefficients
  * species_balanced_tests.tsv: species-balanced effect, CI, P and BH q
  * annotated_robust_enriched_terms.tsv: species-stratified robust GO terms

The expression panels show one paired target-control contrast per species.
The GO dot panel is a compact, prespecified view of representative robust
terms; it does not display every enriched term. GO odds ratios/FDRs are the
species-stratified Mantel-Haenszel results, not causal functional assignments.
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
INK = "#22313D"; MUTED = "#667783"; GRID = "#DCE3E8"; WHITE = "#FFFFFF"; PALE = "#F3F6F8"
TREM = "#32877F"; C34 = "#3478A5"; C73 = "#D77839"; PURPLE = "#7865A6"; GREEN = "#3D8B69"; RED = "#C46A5A"


def read_tsv(path: Path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def getrow(rows, **criteria):
    for r in rows:
        if all(r.get(k) == v for k, v in criteria.items()): return r
    raise ValueError(f"Missing row for {criteria}")


def f(row, key): return float(row[key])


class Drawing:
    def __init__(self): self.ops=[]
    def rect(self,x,y,w,h,fill="none",stroke="none",sw=1,rx=0): self.ops.append(("rect",x,y,w,h,fill,stroke,sw,rx))
    def line(self,x1,y1,x2,y2,color=INK,sw=1,dash=None): self.ops.append(("line",x1,y1,x2,y2,color,sw,dash))
    def circle(self,x,y,r,fill,stroke="none",sw=1): self.ops.append(("circle",x,y,r,fill,stroke,sw))
    def text(self,x,y,s,size=18,color=INK,weight="normal",anchor="start"): self.ops.append(("text",x,y,str(s),size,color,weight,anchor))
    def svg(self,path):
        out=[f'<svg xmlns="http://www.w3.org/2000/svg" width="13.5in" height="11.1in" viewBox="0 0 {W} {H}">',f'<rect width="100%" height="100%" fill="{WHITE}"/>']
        for o in self.ops:
            if o[0]=="rect":
                _,x,y,w,h,fi,st,sw,rx=o; out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fi}" stroke="{st}" stroke-width="{sw}"/>')
            elif o[0]=="line":
                _,x1,y1,x2,y2,col,sw,da=o; ds=f' stroke-dasharray="{da}"' if da else ""; out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{col}" stroke-width="{sw}" stroke-linecap="round"{ds}/>')
            elif o[0]=="circle":
                _,x,y,r,fi,st,sw=o; out.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fi}" stroke="{st}" stroke-width="{sw}"/>')
            elif o[0]=="text":
                _,x,y,s,z,col,wt,an=o; out.append(f'<text x="{x}" y="{y}" fill="{col}" font-family="Arial,Helvetica,sans-serif" font-size="{z}" font-weight="{wt}" text-anchor="{an}">{escape(s)}</text>')
        out.append('</svg>'); path.write_text('\n'.join(out),encoding='utf-8')
    def pdf(self,path):
        scale=.54; c=pdf_canvas.Canvas(str(path),pagesize=(W*scale,H*scale),pageCompression=1)
        c.setTitle("Figure 5. Expression and functional enrichment of intron peak-associated genes")
        c.setAuthor("Comparative intron-length study")
        if "Fig5Arial" not in pdfmetrics.getRegisteredFontNames():
            pdfmetrics.registerFont(TTFont("Fig5Arial",r"C:\Windows\Fonts\arial.ttf")); pdfmetrics.registerFont(TTFont("Fig5Arial-Bold",r"C:\Windows\Fonts\arialbd.ttf"))
        c.setFillColor(HexColor(WHITE)); c.rect(0,0,W*scale,H*scale,fill=1,stroke=0)
        for o in self.ops:
            t=o[0]
            if t=="rect":
                _,x,y,w,h,fi,st,sw,rx=o
                if fi!="none": c.setFillColor(HexColor(fi))
                if st!="none": c.setStrokeColor(HexColor(st)); c.setLineWidth(sw*scale)
                c.roundRect(x*scale,(H-y-h)*scale,w*scale,h*scale,rx*scale,fill=int(fi!="none"),stroke=int(st!="none"))
            elif t=="line":
                _,x1,y1,x2,y2,col,sw,da=o; c.setStrokeColor(HexColor(col)); c.setLineWidth(sw*scale); c.setDash([float(v)*scale for v in da.split(",")] if da else [])
                c.line(x1*scale,(H-y1)*scale,x2*scale,(H-y2)*scale); c.setDash([])
            elif t=="circle":
                _,x,y,r,fi,st,sw=o
                if fi!="none": c.setFillColor(HexColor(fi))
                if st!="none": c.setStrokeColor(HexColor(st)); c.setLineWidth(sw*scale)
                c.circle(x*scale,(H-y)*scale,r*scale,fill=int(fi!="none"),stroke=int(st!="none"))
            elif t=="text":
                _,x,y,s,z,col,wt,an=o; font="Fig5Arial-Bold" if wt in ("bold","700") else "Fig5Arial"; fs=z*scale; c.setFont(font,fs); c.setFillColor(HexColor(col)); xx=x*scale; yy=(H-y)*scale-fs*.28
                if an=="middle": xx-=stringWidth(s,font,fs)/2
                elif an=="end": xx-=stringWidth(s,font,fs)
                c.drawString(xx,yy,s)
        c.showPage(); c.save()


def panel(d,x,y,w,h,label,title,subtitle):
    d.rect(x,y,w,h,WHITE,GRID,1.5,16); d.text(x+23,y+38,label,25,INK,"bold"); d.text(x+62,y+38,title,20,INK,"bold"); d.text(x+23,y+67,subtitle,11.5,MUTED)


def interpolate_color(v,lo=0,hi=50):
    # Light blue-grey to deep teal, v is -log10(FDR), capped for legibility.
    t=max(0,min(1,(v-lo)/(hi-lo))); a=(245,247,248); b=(37,99,125)
    rgb=tuple(round(a[i]+(b[i]-a[i])*t) for i in range(3)); return "#%02X%02X%02X"%rgb


def draw(indir: Path,outdir: Path):
    species=read_tsv(indir/"All_50_species_peak_expression_local_controls_species_contrasts.tsv")
    tests=read_tsv(indir/"All_50_species_peak_expression_local_controls_species_balanced_tests.tsv")
    go=read_tsv(indir/"All_50_species_peak_window_function_interpretation_annotated_robust_enriched_terms.tsv")
    species=[r for r in species if r["Analysis_scope"]=="MAIN" and r["Comparison"] in ("TREM_W34","CEST_W34","CEST_W73")]
    d=Drawing(); plotted=[]
    groups=[("TREM_W34","Trematode W34",TREM,"TREM_W34"),("CEST_W34","Cestode W34",C34,"CEST_W34"),("CEST_W73","Cestode W73",C73,"CEST_W73")]
    # a-c: one species-level target-minus-matched-control contrast per dot.
    pxs=[55,620,1185]; pw=535; py=40; ph=400
    for idx,(comp,title,col,_) in enumerate(groups):
        x=pxs[idx]; panel(d,x,py,pw,ph,"abc"[idx],title,"Adjusted target coefficient on log2(CPM+0.5); one point per species")
        rows=sorted([r for r in species if r["Comparison"]==comp],key=lambda z:z["Species_code"])
        n=len(rows); start=py+132+(9-n)*10; gap=23
        left,right=x+150,x+500; xmax=2.5
        for tick in (0,.5,1,1.5,2,2.5):
            xx=left+(right-left)*tick/xmax; d.line(xx,py+118,xx,py+356,GRID,1)
        d.line(left,py+118,left,py+356,INK,1.3)
        for j,r in enumerate(rows):
            yy=start+j*gap; val=f(r,"Adjusted_log2CPM_target_coefficient")
            d.text(x+25,yy+4,r["Species_code"],11,INK)
            d.line(left,yy,right,yy,"#EEF1F3",1)
            xx=left+(right-left)*val/xmax; d.circle(xx,yy,5.5,col,WHITE,1.4)
            plotted.append({"Panel":"abc"[idx],"Comparison":comp,"Species_code":r["Species_code"],"Libraries":r["Libraries"],"Adjusted_log2CPMplus0_5_coefficient":val})
        for tick in (0,.5,1,1.5,2,2.5):
            xx=left+(right-left)*tick/xmax; d.text(xx,py+378,f"{tick:g}",9.5,MUTED,"normal","middle")
        d.text((left+right)/2,py+395,"Adjusted target coefficient",10,MUTED,"normal","middle")

    # d: forest summary with exact sign-flip P and within-scope BH q.
    panel(d,55,465,790,915,"d","Species-balanced expression effects","Mean adjusted target coefficient across species; bootstrap 95% CI")
    summary=[]
    for comp,title,col,_ in groups:
        r=getrow(tests,Analysis_scope="MAIN",Comparison=comp,Outcome="Adjusted_log2CPM_target_coefficient")
        summary.append((title,col,r))
    left,right=365,675; xmax=1.9; yrows=[730,900,1070]
    for tick in (0,.5,1.0,1.5):
        xx=left+(right-left)*tick/xmax; d.line(xx,655,xx,1190,GRID,1); d.text(xx,1215,f"{tick:.1f}",10,MUTED,"normal","middle")
    d.line(left,655,left,1190,INK,1.3)
    for (title,col,r),yy in zip(summary,yrows):
        est=f(r,"Mean_species_effect"); lo=f(r,"Bootstrap95_low"); hi=f(r,"Bootstrap95_high"); xx=lambda z:left+(right-left)*z/xmax
        d.text(88,yy-16,title,15,INK,"bold")
        d.text(88,yy+10,f"n={r['N_species']} species   {r['Species_positive']}/{r['N_species']} positive",10.5,MUTED)
        d.text(88,yy+31,f"Exact P={float(r['Exact_signflip_P']):.4g}   BH q={float(r['BH_Q_within_scope_outcome']):.4g}",10.5,MUTED)
        d.line(xx(lo),yy,xx(hi),yy,col,6); d.line(xx(lo),yy-12,xx(lo),yy+12,col,2); d.line(xx(hi),yy-12,xx(hi),yy+12,col,2); d.circle(xx(est),yy,9,col,WHITE,1.5)
        d.text(695,yy+5,f"{est:.2f} [{lo:.2f}, {hi:.2f}]",10.5,INK)
        plotted.append({"Panel":"d","Comparison":r["Comparison"],"Estimate":est,"CI_low":lo,"CI_high":hi,"N_species":r["N_species"],"Exact_signflip_P":r["Exact_signflip_P"],"BH_q":r["BH_Q_within_scope_outcome"]})
    d.text((left+right)/2,1255,"Adjusted target coefficient on log2(CPM+0.5)",11,MUTED,"normal","middle")
    d.rect(82,1300,735,54,PALE,"none",0,9)
    d.text(98,1323,"All three peak classes have positive, significant adjusted expression coefficients.",11,INK,"bold")
    d.text(98,1342,"Within-library models adjust for gene length and total intron count; controls are flank-only genes.",9.5,MUTED)

    # e: representative robust GO terms, with class as columns.
    panel(d,875,465,870,915,"e","Peak-associated functional themes","Selected robust species-stratified GO enrichments; dot size = target hit fraction, colour = −log10(BH FDR)")
    terms=[("RNA processing","BP"),("RNP complex biogenesis","BP"),("Ribosome biogenesis","BP"),("Cytoplasmic translation","BP"),
           ("Vesicle tethering complex","CC"),("Phosphate ion transport","BP"),("Sulfate transmembrane transport","BP"),("Metaphase plate congression","BP")]
    term_full={"RNP complex biogenesis":"ribonucleoprotein complex biogenesis","Metaphase plate congression":"regulation of metaphase plate congression"}
    gx=[1370,1510,1650]; termx=900; y0=635; rh=67
    headers=["Trematode\nW34","Cestode\nW34","Cestode\nW73"]
    for xx,hdr in zip(gx,headers):
        for k,line in enumerate(hdr.split("\n")): d.text(xx,593+k*15,line,10.5,INK,"bold","middle")
    for i,(short,ont) in enumerate(terms):
        yy=y0+i*rh; full=term_full.get(short,short); d.text(termx,yy+4,short,11,INK)
        d.text(termx+250,yy+4,f"[{ont}]",8.5,MUTED)
        if i==4: d.line(895,yy-24,1720,yy-24,GRID,1.5)
        for xx,(comp,_,col,peak) in zip(gx,groups):
            r=next((z for z in go if z["Peak_test"]==peak and z["Database"]=="GO" and z["Term_name"].casefold()==full.casefold() and z["Ontology"]==ont and z["Robust_selection_status"]=="PASS"),None)
            if not r: continue
            fdr=max(float(r["BH_FDR"]),1e-300); mlog=min(150,-math.log10(fdr)); orv=float(r["MH_Common_OR"]); logor=math.log2(orv) if math.isfinite(orv) else 4
            frac=float(r["Target_pooled_fraction_descriptive"]); rad=max(5,min(12,4+math.sqrt(max(frac,0))*50))
            fill=interpolate_color(mlog,0,100); d.circle(xx,yy,rad,fill,col,2)
            plotted.append({"Panel":"e","Comparison":comp,"GO_term":full,"Ontology":ont,"FDR":fdr,"MH_Common_OR":orv,"Target_hit_fraction_descriptive":frac,"Species_with_term":r["Species_with_term_n"],"Species_total":r["Species_total_n"],"Direction_consistency":r["Direction_consistency_fraction"]})
    # Colour and size keys.
    d.text(905,1218,"Enrichment strength",10,INK,"bold")
    for j,v in enumerate((0,25,50,100)):
        xx=1080+j*72; d.circle(xx,1215,8,interpolate_color(v,0,100),"#80909A",1); d.text(xx,1240,str(v),8.5,MUTED,"normal","middle")
    d.text(1390,1218,"Target fraction",10,INK,"bold")
    for j,(frac,label) in enumerate(((.01,"1%"),(.05,"5%"),(.10,"10%"))):
        xx=1510+j*78; rr=max(5,min(12,4+math.sqrt(frac)*50)); d.circle(xx,1215,rr,"#CAD7DC","#6F8790",1); d.text(xx,1240,label,8.5,MUTED,"normal","middle")
    d.text(905,1290,"W34 shares RNA/translation themes; ion-transport terms mark W73, while vesicle tethering appears across classes.",10,INK,"bold")
    d.text(905,1311,"Term set is a curated display subset of robust GO enrichments, not a complete inventory.",9.5,MUTED)

    d.text(60,1440,"Expression effects are matched within species/library; functional enrichment is comparative and supports association, not a causal role of intron length.",10,MUTED)
    outdir.mkdir(parents=True,exist_ok=True)
    d.svg(outdir/"Figure5_expression_functional_themes.svg"); d.pdf(outdir/"Figure5_expression_functional_themes.pdf")
    with (outdir/"Figure5_source_values.tsv").open("w",encoding="utf-8",newline="") as fh:
        wr=csv.DictWriter(fh,fieldnames=sorted({k for r in plotted for k in r}),delimiter="\t"); wr.writeheader(); wr.writerows(plotted)
    print("Wrote:")
    for name in ("Figure5_expression_functional_themes.svg","Figure5_expression_functional_themes.pdf","Figure5_source_values.tsv"): print(outdir/name)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir",type=Path,default=Path(__file__).with_name("figure5_inputs_review"))
    ap.add_argument("--output-dir",type=Path,default=Path(__file__).with_name("figures"))
    a=ap.parse_args(); draw(a.input_dir,a.output_dir)


if __name__=="__main__": main()
