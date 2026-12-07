#!/usr/bin/env python3
"""Draw the SF3B1 candidate-site contacts from experimental PDB coordinates.

Outputs a vector SVG containing a local molecular view of the mapped L1066,
R1074 pocket and 9B0 modulator in 5ZYA, plus same-structure distance contrasts
for M620V and F1220L. Uses only the Python standard library.
"""
from __future__ import print_function
import math
import os
import xml.etree.ElementTree as ET

HERE=os.path.dirname(os.path.abspath(__file__))
# The manuscript bundle is a sibling of the results directory in the user's workspace.
PDB=os.path.normpath(os.path.join(HERE,'..','..','..','..','手稿','paper_core_bundle_extracted',
    'intron_analysis','peak_mechanism_50species','spliceosome_coevolution',
    'step14_sf3b1_tier1_3d_contacts','pdb','5ZYA.pdb'))
OUT=os.path.join(HERE,'Figure6_contact_site_structure.svg')
NS='http://www.w3.org/2000/svg'; ET.register_namespace('',NS)
INK='#213449'; MUTED='#65758B'; GRID='#D8E0E8'; PALE='#F5F8FA'; WHITE='#FFFFFF'
GOLD='#D8872D'; BLUE='#5678A5'; TEAL='#287E8E'; RED='#C85D50'; GREY='#8997A6'

def el(parent,name,attrs=None,value=None):
    z=ET.SubElement(parent,'{%s}%s'%(NS,name),attrs or {})
    if value is not None: z.text=str(value)
    return z
def txt(parent,x,y,value,size=16,color=INK,weight='normal',anchor='start'):
    return el(parent,'text',{'x':str(x),'y':str(y),'font-family':'Arial,Helvetica,sans-serif',
        'font-size':str(size),'fill':color,'font-weight':weight,'text-anchor':anchor},value)
def ln(parent,x1,y1,x2,y2,color=GRID,width=1.5,dash=None):
    a={'x1':str(x1),'y1':str(y1),'x2':str(x2),'y2':str(y2),'stroke':color,'stroke-width':str(width),'stroke-linecap':'round'}
    if dash:a['stroke-dasharray']=dash
    return el(parent,'line',a)
def rect(parent,x,y,w,h,fill=WHITE,stroke=GRID,rx=8,width=1.5):
    return el(parent,'rect',{'x':str(x),'y':str(y),'width':str(w),'height':str(h),'rx':str(rx),'fill':fill,'stroke':stroke,'stroke-width':str(width)})
def atom_line(line):
    if not line.startswith(('ATOM  ','HETATM')) or len(line)<78:return None
    alt=line[16:17]
    if alt not in (' ','A','1'):return None
    atom={'record':line[:6].strip(),'name':line[12:16].strip(),'resname':line[17:20].strip(),
          'chain':line[21:22].strip(),'resseq':int(line[22:26]),
          'x':float(line[30:38]),'y':float(line[38:46]),'z':float(line[46:54]),
          'element':line[76:78].strip().upper()}
    return atom if atom['element'] not in ('H','D') else None
def dist(a,b):return math.sqrt((a['x']-b['x'])**2+(a['y']-b['y'])**2+(a['z']-b['z'])**2)
def meanvec(atoms):return tuple(sum(a[k] for a in atoms)/len(atoms) for k in ('x','y','z'))
def vsub(a,b):return tuple(a[i]-b[i] for i in range(3))
def dot(a,b):return sum(a[i]*b[i] for i in range(3))
def norm(a):return math.sqrt(dot(a,a))
def unit(a):
    n=norm(a)
    return tuple(x/n for x in a) if n else (1.0,0.0,0.0)
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def coord(a):return (a['x'],a['y'],a['z'])
def minpair(a,b):return min((dist(x,y),x,y) for x in a for y in b)
def projection(groups):
    target=meanvec([a for a in groups['target'] if a['name']=='CA'])
    pocket=meanvec([a for a in groups['pocket'] if a['name']=='CA'])
    ligand=meanvec(groups['ligand'])
    u=unit(vsub(pocket,target)); vraw=vsub(ligand,target); vraw=tuple(vraw[i]-dot(vraw,u)*u[i] for i in range(3))
    if norm(vraw)<1e-6:
        q=(0.0,0.0,1.0) if abs(u[2])<.9 else (0.0,1.0,0.0); vraw=cross(u,q)
    v=unit(vraw)
    all_atoms=groups['target']+groups['pocket']+groups['ligand']+groups['backbone']
    points=[(dot(vsub(coord(a),target),u),dot(vsub(coord(a),target),v)) for a in all_atoms]
    xmin=min(p[0] for p in points); xmax=max(p[0] for p in points); ymin=min(p[1] for p in points); ymax=max(p[1] for p in points)
    return target,u,v,(xmin,xmax,ymin,ymax)
def proj(a,target,u,v):
    rel=vsub(coord(a),target); return dot(rel,u),dot(rel,v)
def bond_cutoff(a,b):
    pair={a['element'],b['element']}
    if pair=={'C'}:return 1.82
    if pair=={'S','C'}:return 1.92
    if 'C' in pair and ('N' in pair or 'O' in pair):return 1.68
    if pair=={'N','O'}:return 1.55
    return 1.5
def draw_group(g,atoms,target,u,v,box,color,scale,offset,atom_colors=True):
    x0,y0=offset; xmin,xmax,ymin,ymax=box
    px=lambda a:x0+(proj(a,target,u,v)[0]-xmin)*scale
    py=lambda a:y0+(ymax-proj(a,target,u,v)[1])*scale
    for i,a in enumerate(atoms):
        for b in atoms[i+1:]:
            d=dist(a,b)
            if d>0.3 and d<=bond_cutoff(a,b):ln(g,px(a),py(a),px(b),py(b),color,3.2)
    cols={'O':RED,'N':BLUE,'S':'#B79A38'}
    for a in atoms:
        c=cols.get(a['element'],color) if atom_colors else color
        el(g,'circle',{'cx':'%.2f'%px(a),'cy':'%.2f'%py(a),'r':'3.2' if a['element']!='C' else '2.6','fill':c,'stroke':WHITE,'stroke-width':'0.7'})
    return px,py
def build_panel():
    atoms=[atom_line(s) for s in open(PDB,encoding='ascii',errors='replace')]
    atoms=[a for a in atoms if a]
    target=[a for a in atoms if a['record']=='ATOM' and a['chain']=='C' and a['resseq']==1066]
    pocket=[a for a in atoms if a['record']=='ATOM' and a['chain']=='C' and a['resseq']==1074]
    ligand=[a for a in atoms if a['resname']=='9B0']
    backbone=[a for a in atoms if a['record']=='ATOM' and a['chain']=='C' and 1059<=a['resseq']<=1076 and a['name']=='CA']
    if not target or not pocket or not ligand:raise RuntimeError('5ZYA must contain SF3B1 L1066, R1074 and 9B0')
    groups={'target':target,'pocket':pocket,'ligand':ligand,'backbone':backbone}
    target0,u,v,box=projection(groups)
    root=ET.Element('{%s}svg'%NS,{'width':'340mm','height':'113mm','viewBox':'0 0 1800 600','version':'1.1'})
    el(root,'rect',{'x':'0','y':'0','width':'1800','height':'600','fill':WHITE})
    txt(root,35,42,'e',21,INK,'bold');txt(root,65,42,'Experimental structure view of the SF3B1 contact site',18,INK,'bold')
    txt(root,65,64,'Human SF3B1 structural homolog in 5ZYA (3.95 Å); site labels use human-coordinate numbering.',11,MUTED)
    rect(root,28,82,905,477,WHITE,GRID,10)
    # Molecular panel: 2D projection of actual deposited coordinates, cropped around L1066/R1074/9B0.
    leftbox=(75,113,855,480); xmin,xmax,ymin,ymax=box
    scalex=(leftbox[2]-leftbox[0])/(xmax-xmin); scaley=(leftbox[3]-leftbox[1])/(ymax-ymin); scale=min(scalex,scaley)
    ox=leftbox[0]+((leftbox[2]-leftbox[0])-(xmax-xmin)*scale)/2
    oy=leftbox[1]+((leftbox[3]-leftbox[1])-(ymax-ymin)*scale)/2
    # Backbone trace anchors the local contact view.
    bcoords=[proj(a,target0,u,v) for a in backbone]
    for p,q in zip(bcoords,bcoords[1:]):
        ln(root,ox+(p[0]-xmin)*scale,oy+(ymax-p[1])*scale,ox+(q[0]-xmin)*scale,oy+(ymax-q[1])*scale,'#C7D0DA',2.4)
    pxt,pyt=draw_group(root,target,target0,u,v,box,GOLD,scale,(ox,oy))
    pxp,pyp=draw_group(root,pocket,target0,u,v,box,BLUE,scale,(ox,oy))
    pxl,pyl=draw_group(root,ligand,target0,u,v,box,TEAL,scale,(ox,oy))
    d1,a1,b1=minpair(target,pocket); d2,a2,b2=minpair(target,ligand)
    for aa,bb,d,lab in [(a1,b1,d1,'3.26 Å'),(a2,b2,d2,'4.28 Å')]:
        xa,ya=pxt(aa),pyt(aa); xb,yb=(pxp if bb in pocket else pxl)(bb),(pyp if bb in pocket else pyl)(bb)
        ln(root,xa,ya,xb,yb,INK,1.7,'4,4')
        tx=(xa+xb)/2; ty=(ya+yb)/2-8
        rect(root,tx-29,ty-13,58,20,WHITE,'#C9D2DC',5,.7);txt(root,tx,ty+2,lab,10,INK,'bold','middle')
    # Leader labels placed around the projected groups.
    txy=[(pxt(a),pyt(a)) for a in target]; pxy=[(pxp(a),pyp(a)) for a in pocket]; lxy=[(pxl(a),pyl(a)) for a in ligand]
    tc=(sum(q[0] for q in txy)/len(txy),sum(q[1] for q in txy)/len(txy)); pc=(sum(q[0] for q in pxy)/len(pxy),sum(q[1] for q in pxy)/len(pxy)); lc=(sum(q[0] for q in lxy)/len(lxy),sum(q[1] for q in lxy)/len(lxy))
    for center,label,color,dx,dy in [(tc,'SF3B1 L1066',GOLD,-20,-22),(pc,'Pocket R1074',BLUE,22,-18),(lc,'Modulator 9B0',TEAL,12,18)]:
        txt(root,center[0]+dx,center[1]+dy,label,11,color,'bold')
    txt(root,54,535,'Independent pocket-contact confirmation in 5IFE: 3.23 Å.',10,MUTED)

    # Right: exact distances, all measured in the same 5ZYA structure.
    rect(root,950,82,820,477,WHITE,GRID,10)
    txt(root,980,113,'Same-structure comparison of all three candidate sites',14,INK,'bold')
    txt(root,980,136,'Minimum heavy-atom distance to pocket R1074 and modulator 9B0 (Å)',10,MUTED)
    x0,x1=1110,1665; maxd=65.0
    for tick in [0,5,10,20,30,40,50,60]:
        x=x0+tick/maxd*(x1-x0); ln(root,x,166,x,454,GRID,1,'3,4')
        txt(root,x,474,str(tick),9,MUTED,'normal','middle')
    cutoff=x0+5/maxd*(x1-x0);ln(root,cutoff,158,cutoff,455,GOLD,1.5,'5,4')
    txt(root,cutoff+4,158,'5 Å contact guide',9,GOLD,'normal')
    data=[('M620V','Cestoda',60.490,61.592),('L1066I','Cestoda',3.262,4.277),('F1220L','Trematoda',35.981,27.179)]
    for i,(variant,lineage,pocketd,modd) in enumerate(data):
        y=210+i*86
        txt(root,980,y-3,variant,13,GOLD if i<2 else TEAL,'bold')
        txt(root,980,y+15,lineage,9,MUTED)
        ln(root,x0,y,x1,y,'#E8EDF2',1)
        for val,col,shape in [(pocketd,BLUE,'circle'),(modd,TEAL,'rect')]:
            x=x0+val/maxd*(x1-x0)
            attrs={'fill':col,'stroke':WHITE,'stroke-width':'1'}
            if shape=='circle':attrs.update({'cx':str(x),'cy':str(y),'r':'5.5'})
            else:attrs.update({'x':str(x-5),'y':str(y-5),'width':'10','height':'10'})
            el(root,shape,attrs)
            if variant!='L1066I':txt(root,x+8,y-6,'%.2f'%val,9,col,'bold')
        if variant=='L1066I':
            pocket_x=x0+pocketd/maxd*(x1-x0); mod_x=x0+modd/maxd*(x1-x0)
            ln(root,pocket_x,y-2,1228,y-13,BLUE,1)
            ln(root,mod_x,y+2,1228,y+12,TEAL,1)
            txt(root,1234,y-10,'3.262 Å pocket',9,BLUE,'bold')
            txt(root,1234,y+16,'4.277 Å modulator',9,TEAL,'bold')
    # 0-8 Å inset preserves visual readability of the two direct contacts.
    rect(root,1075,493,585,49,PALE,'#E2E8EE',5,1)
    txt(root,1090,512,'L1066I close-up (0–8 Å):',9,INK,'bold')
    ix0,ix1=1260,1610
    for t in [0,2,4,5,6,8]:
        xx=ix0+t/8.0*(ix1-ix0);ln(root,xx,517,xx,535,GRID,1)
        txt(root,xx,546,str(t),8,MUTED,'normal','middle')
    for val,col in [(3.262,BLUE),(4.277,TEAL)]:
        xx=ix0+val/8.0*(ix1-ix0);el(root,'circle',{'cx':str(xx),'cy':'526','r':'5','fill':col,'stroke':WHITE,'stroke-width':'1'})
    txt(root,1690,524,'5ZYA: 3.95 Å',9,MUTED,'normal','end')
    # Legend.
    el(root,'circle',{'cx':'990','cy':'573','r':'5','fill':BLUE});txt(root,1002,577,'Pocket R1074',9,MUTED)
    el(root,'rect',{'x':'1120','y':'568','width':'10','height':'10','fill':TEAL});txt(root,1138,577,'Modulator 9B0',9,MUTED)
    txt(root,1325,577,'Direct contact classification uses <4.5 Å; distances are measured on human structural homologs.',9,MUTED)
    return root

def main():
    if not os.path.isfile(PDB):raise IOError('PDB input not found: '+PDB)
    root=build_panel();ET.ElementTree(root).write(OUT,encoding='utf-8',xml_declaration=True)
    print('Wrote '+OUT)
if __name__=='__main__':main()
