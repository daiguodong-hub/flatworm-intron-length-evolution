#!/usr/bin/env python3
"""Plot a 50-species phylogeny aligned to intron-length frequency ridgelines."""

import argparse
import csv
import gzip
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D


DISPLAY_NAME = {
    "Aper":"Anoplocephala perfoliata", "EcG6":"Echinococcus canadensis G6",
    "EgG1":"Echinococcus granulosus G1", "EgG3":"Echinococcus granulosus G3",
    "Emul":"Echinococcus multilocularis", "Eshi":"Echinococcus shiquicus",
    "Hdim":"Hymenolepis diminuta", "Htae":"Hydatigera taeniaeformis",
    "Hwel":"Hymenolepis weldensis", "Mcor":"Mesocestoides corti",
    "Rnan":"Rodentolepis nana", "Tasi":"Taenia asiatica", "Tcra":"Taenia crassiceps",
    "Thyd":"Taenia hydatigena", "Tmul":"Taenia multiceps", "Tpi":"Taenia pisiformis",
    "Tsag":"Taenia saginata", "Tsol":"Taenia solium", "Hmic":"Hymenolepis microstoma",
    "Csin":"Clonorchis sinensis", "Fhep":"Fasciola hepatica",
    "Hame":"Heterobilharzia americana", "Sbov":"Schistosoma bovis",
    "Scur":"Schistosoma curassoni", "Sgui":"Schistosoma guineensis",
    "Shae":"Schistosoma haematobium", "Sint":"Schistosoma intercalatum",
    "Sjap":"Schistosoma japonicum", "Sman":"Schistosoma mansoni",
    "Smat":"Schistosoma mattheei", "Asuu":"Ascaris suum",
    "Avas":"Angiostrongylus vasorum", "Cele":"Caenorhabditis elegans",
    "Cnas":"Cylicocyclus nassatus", "Dimm":"Dirofilaria immitis",
    "Hcon":"Haemonchus contortus", "Name":"Necator americanus",
    "Nbra":"Nippostrongylus brasiliensis", "Pexs":"Pristionchus exspectatus",
    "Ppac":"Pristionchus pacificus", "Tspi":"Trichinella spiralis",
    "Drer":"Danio rerio", "Smed":"Schmidtea mediterranea",
    "Snov":"Schmidtea nova", "Spol":"Schmidtea polychroa",
    "Pcro":"Prostheceraeus crozieri", "Mcli":"Macrostomum cliftonense",
    "Mhyx":"Macrostomum hystrix", "Gkob":"Gyrodactylus kobayashii",
    "Ofus":"Owenia fusiformis",
}
GROUP_OVERRIDE = {"Smed":"Tricladida", "Snov":"Tricladida", "Spol":"Tricladida", "Pcro":"Polycladida"}
BLUE = "#117DBB"
ORANGE = "#D95F02"
COLORS = {
    "Cestoda":"#F46D43", "Trematoda":"#84C93D", "Nematoda":"#849BC9",
    "Tricladida":"#D986B8", "Rhabditophora":"#D986B8", "Polycladida":"#B875B2",
    "Macrostomorpha":"#8E6BBE", "Monogenea":"#C74B50", "Annelida":"#C49A34",
    "Vertebrata":"#58B99F",
}


class Node:
    def __init__(self, name="", length=0.0, children=None):
        self.name, self.length, self.children = name, length, children or []
        self.x = self.y = 0.0


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--intron-table", required=True)
    p.add_argument("--tree", required=True)
    p.add_argument("--species-meta", required=True)
    p.add_argument("--output-prefix", required=True)
    p.add_argument("--expected-species", type=int, default=50)
    p.add_argument("--max-length", type=int, default=1000000)
    p.add_argument("--xmin", type=float, default=20)
    p.add_argument("--xmax", type=float, default=10000)
    p.add_argument("--bins", type=int, default=360)
    return p.parse_args()


def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if str(path).endswith(".gz") else open(path, encoding="utf-8-sig", errors="replace")


def parse_newick(text):
    tokens = [x.strip() for x in re.findall(r"\(|\)|,|:|;|[^(),:;]+", text) if x.strip()]
    pos = 0
    def subtree():
        nonlocal pos
        if tokens[pos] == "(":
            pos += 1; children = [subtree()]
            while tokens[pos] == ",": pos += 1; children.append(subtree())
            if tokens[pos] != ")": raise ValueError("Malformed Newick: missing ')'")
            pos += 1; name = ""
            if pos < len(tokens) and tokens[pos] not in [":",",",")",";"]:
                name=tokens[pos]; pos+=1
            node=Node(name=name,children=children)
        else:
            node=Node(name=tokens[pos]); pos+=1
        if pos < len(tokens) and tokens[pos] == ":":
            pos += 1
            try: node.length=float(tokens[pos])
            except ValueError: node.length=0.0
            pos += 1
        return node
    root=subtree()
    return root


def tips(node):
    if not node.children: return [node]
    out=[]
    for child in node.children: out.extend(tips(child))
    return out


def layout_tree(root):
    leafs=tips(root)
    ymap={leaf.name: len(leafs)-1-i for i,leaf in enumerate(leafs)}
    def assign(node, depth=0):
        node.x=depth
        if not node.children: node.y=ymap[node.name]
        else:
            for child in node.children: assign(child,depth+1)
            node.y=sum(c.y for c in node.children)/len(node.children)
    assign(root); return leafs


def smooth(values, sigma=2.0):
    radius=max(1,int(4*sigma)); x=np.arange(-radius,radius+1)
    kernel=np.exp(-(x*x)/(2*sigma*sigma)); kernel/=kernel.sum()
    return np.convolve(values,kernel,mode="same")


def peak_for_window(counter, lo, hi):
    x=np.arange(lo,hi+1); y=np.array([counter.get(int(v),0) for v in x],dtype=float)
    if not y.any(): return None,0.0
    ys=smooth(y,1.4); idx=int(np.argmax(ys)); return int(x[idx]),float(ys[idx])


def main():
    a=parse_args(); prefix=Path(a.output_prefix).expanduser(); prefix.parent.mkdir(parents=True,exist_ok=True)
    meta={}; meta_order=[]
    with open_text(a.species_meta) as h:
        for r in csv.DictReader(h,delimiter="\t"):
            sp=r["Species"].strip(); meta_order.append(sp); meta[sp]=GROUP_OVERRIDE.get(sp,r["Group"].strip())
    root=parse_newick(Path(a.tree).expanduser().read_text(encoding="utf-8").strip())
    leafs=layout_tree(root); tree_species=[n.name for n in leafs]
    if len(tree_species)!=a.expected_species or set(tree_species)!=set(meta):
        raise RuntimeError(f"Tree/metadata mismatch: tree={len(tree_species)}, metadata={len(meta)}, expected={a.expected_species}; tree_only={sorted(set(tree_species)-set(meta))}; metadata_only={sorted(set(meta)-set(tree_species))}")
    counts={sp:Counter() for sp in tree_species}; rows=Counter(); bad=0
    print("[1/3] Reading intron lengths",file=sys.stderr,flush=True)
    with open_text(a.intron_table) as h:
        reader=csv.DictReader(h,delimiter="\t")
        required={"Species","Intron_length"}
        if not reader.fieldnames or not required<=set(reader.fieldnames): raise RuntimeError("Intron table requires Species and Intron_length")
        for r in reader:
            sp=r["Species"].strip()
            if sp not in counts: bad+=1; continue
            try: length=int(float(r["Intron_length"]))
            except (ValueError,TypeError): bad+=1; continue
            if 1<=length<=a.max_length: counts[sp][length]+=1; rows[sp]+=1
    missing=[sp for sp in tree_species if rows[sp]==0]
    if missing: raise RuntimeError("Species without introns: "+",".join(missing))
    print("[2/3] Computing ridgelines and peak calls",file=sys.stderr,flush=True)
    edges=np.linspace(math.log10(a.xmin+1),math.log10(a.xmax+1),a.bins+1); centers=(edges[:-1]+edges[1:])/2
    ridges={}; peak_rows=[]
    for sp in tree_species:
        hist=np.zeros(a.bins)
        for length,n in counts[sp].items():
            z=math.log10(length+1)
            idx=np.searchsorted(edges,z,side="right")-1
            if 0<=idx<a.bins: hist[idx]+=n
        hist=smooth(hist,1.6); hist=hist/hist.max() if hist.max()>0 else hist
        ridges[sp]=hist
        p34,s34=peak_for_window(counts[sp],28,45); p73,s73=peak_for_window(counts[sp],62,85)
        if meta[sp]=="Cestoda": chosen=[("short_peak",p34,s34),("73_region_peak",p73,s73)]
        elif meta[sp]=="Trematoda": chosen=[("34_region_peak",p34,s34)]
        else:
            p,s=peak_for_window(counts[sp],20,200); chosen=[("primary_short_range_peak",p,s)]
        for kind,p,s in chosen:
            peak_rows.append({"Species":sp,"Scientific_name":DISPLAY_NAME.get(sp,sp),"Group":meta[sp],"Peak_type":kind,"Peak_length_bp":p,"Smoothed_exact_count":s,"Total_introns":rows[sp]})
    # Figure
    print("[3/3] Drawing figure",file=sys.stderr,flush=True)
    fig=plt.figure(figsize=(18,14.5),facecolor="white")
    gs=fig.add_gridspec(1,2,width_ratios=[1.12,1.65],wspace=.015,left=.035,right=.93,top=.93,bottom=.065)
    ax_t=fig.add_subplot(gs[0,0]); ax_r=fig.add_subplot(gs[0,1],sharey=ax_t)
    maxdepth=max(n.x for n in leafs); tip_x=maxdepth+.70
    def draw_node(node):
        if node.children:
            ys=[c.y for c in node.children]
            ax_t.plot([node.x,node.x],[min(ys),max(ys)],color="#222222",lw=.75,zorder=2)
            for c in node.children:
                ax_t.plot([node.x,c.x],[c.y,c.y],color="#222222",lw=.75,zorder=2); draw_node(c)
        else:
            ax_t.plot([node.x,tip_x],[node.y,node.y],color="#A7ADB3",lw=.55,ls=(0,(2.5,3)),zorder=1)
            ax_t.text(tip_x+.05,node.y,DISPLAY_NAME.get(node.name,node.name),fontsize=7.2,fontstyle="italic",va="center",ha="left",color="#222222")
    draw_node(root)
    ax_t.set_xlim(-.15,tip_x+3.25); ax_t.set_ylim(-.8,len(leafs)-.2); ax_t.axis("off")
    base_height=.78
    for leaf in leafs:
        sp=leaf.name; y=leaf.y; c=COLORS.get(meta[sp],"#777777"); curve=ridges[sp]
        ax_r.fill_between(centers,y,y+base_height*curve,color=c,alpha=.23,lw=0)
        ax_r.plot(centers,y+base_height*curve,color=c,lw=.82)
        ax_r.plot([centers[0],centers[-1]],[y,y],color=c,lw=.32,alpha=.60)
        chosen=[r for r in peak_rows if r["Species"]==sp]
        for pr in chosen:
            p=pr["Peak_length_bp"]
            if not p: continue
            xp=math.log10(p+1); yp=np.interp(xp,centers,curve)
            if yp<.10: continue
            ax_r.scatter([xp],[y+base_height*yp],s=8,color="#111111",zorder=5)
            ax_r.text(xp+.012,y+base_height*yp+.03,str(p),fontsize=5.7,va="bottom",ha="left",color="#111111")
    for val,c in [(34,BLUE),(73,ORANGE)]:
        ax_r.axvline(math.log10(val+1),color=c,lw=.9,ls=(0,(3,3)),alpha=.60,zorder=0)
    ticks=[20,34,50,73,100,200,500,1000,10000]
    ax_r.set_xlim(math.log10(a.xmin+1),math.log10(a.xmax+1)); ax_r.set_xticks([math.log10(x+1) for x in ticks]); ax_r.set_xticklabels([str(x) for x in ticks],fontsize=8)
    ax_r.set_ylim(-.8,len(leafs)-.2); ax_r.tick_params(axis="y",left=False,labelleft=False)
    for side in ["top", "right", "left"]:
        ax_r.spines[side].set_visible(False)
    ax_r.spines["bottom"].set_linewidth(.8); ax_r.grid(axis="x",color="#E2E6E9",lw=.55)
    ax_r.set_xlabel("Intron length (bp; log scale)",fontsize=11,fontweight="bold")
    fig.suptitle("Intron-length frequency distributions across 50 species",x=.50,y=.975,fontsize=18,fontweight="bold")
    fig.text(.035,.947,"50-species phylogeny",fontsize=11,fontweight="bold")
    fig.text(.405,.947,"Species-normalized frequency; dots denote local peak centers",fontsize=10,color="#555555")
    legend_groups=[g for g in COLORS if g in set(meta.values())]
    handles=[Line2D([0],[0],color=COLORS[g],lw=4,label=g) for g in legend_groups]
    handles += [Line2D([0],[0],color=BLUE,lw=1.5,ls="--",label="34 bp"),Line2D([0],[0],color=ORANGE,lw=1.5,ls="--",label="73 bp")]
    ax_r.legend(handles=handles,loc="center left",bbox_to_anchor=(1.005,.50),frameon=False,fontsize=8,title="Group / reference",title_fontsize=9)
    fig.text(.035,.025,"Curves are normalized within species. Peak labels are descriptive local maxima and are not independent significance tests.",fontsize=7.8,color="#666666")
    for ext in ["png","pdf","svg"]:
        fig.savefig(str(prefix)+"."+ext,dpi=300 if ext=="png" else None,bbox_inches="tight",facecolor="white")
    plt.close(fig)
    with open(str(prefix)+"_peak_summary.tsv","w",encoding="utf-8",newline="") as h:
        fields=["Species","Scientific_name","Group","Peak_type","Peak_length_bp","Smoothed_exact_count","Total_introns"]
        w=csv.DictWriter(h,fieldnames=fields,delimiter="\t",lineterminator="\n"); w.writeheader(); w.writerows(peak_rows)
    with open(str(prefix)+"_run_qc.tsv","w",encoding="utf-8",newline="") as h:
        w=csv.writer(h,delimiter="\t",lineterminator="\n"); w.writerow(["Metric","Value"])
        for row in [("Expected_species",a.expected_species),("Tree_species",len(tree_species)),("Species_with_introns",sum(rows[x]>0 for x in tree_species)),("Intron_rows_used",sum(rows.values())),("Malformed_or_unmapped_rows",bad),("Run_status","PASS")]: w.writerow(row)
    print(f"PASS: {len(tree_species)} species; {sum(rows.values()):,} introns; output={prefix}",file=sys.stderr)


if __name__ == "__main__": main()
