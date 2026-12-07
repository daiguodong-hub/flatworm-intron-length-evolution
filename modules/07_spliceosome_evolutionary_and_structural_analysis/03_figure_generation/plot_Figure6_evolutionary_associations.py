#!/usr/bin/env python3
"""Compose Figure 6 as an editable, vector SVG from audited local results.

The script uses only Python's standard library. It adds the multi-protein
screen and branch-rate result, then embeds the existing alignment/tree and
AlphaFold structural panels as nested SVGs.
"""
from __future__ import print_function
import csv
import copy
import os
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(HERE, 'Figure6_spliceosome_evolutionary_associations.svg')
BRANCH = os.path.join(ROOT, 'outputs', 'spliceosome_branch_transition_association_v1',
                      'primary_branch_association_tests.tsv')
AB = os.path.join(HERE, 'Figure6_SF3B1_L1066I_panels_ab.svg')
FG = os.path.join(HERE, 'Figure6_SF3B1_structure_panels_cd.svg')
CONTACT = os.path.join(HERE, 'Figure6_contact_site_structure.svg')
NS = 'http://www.w3.org/2000/svg'
ET.register_namespace('', NS)
INK, MUTED, GRID, PALE = '#213449', '#65758B', '#D8E0E8', '#F5F8FA'
TEAL, ORANGE, GREY, WHITE = '#287E8E', '#D8872D', '#AEB9C5', '#FFFFFF'

def tag(name): return '{%s}%s' % (NS, name)

def add(parent, name, attrs=None, text=None):
    node = ET.SubElement(parent, tag(name), attrs or {})
    if text is not None: node.text = str(text)
    return node

def text(parent, x, y, value, size=16, fill=INK, weight='normal', anchor='start', family='Arial,Helvetica,sans-serif'):
    return add(parent, 'text', {'x':str(x), 'y':str(y), 'font-family':family,
        'font-size':str(size), 'fill':fill, 'font-weight':weight,
        'text-anchor':anchor}, value)

def rect(parent, x, y, w, h, fill=WHITE, stroke=GRID, rx=8, sw=1.5):
    return add(parent, 'rect', {'x':str(x),'y':str(y),'width':str(w),'height':str(h),
        'rx':str(rx),'fill':fill,'stroke':stroke,'stroke-width':str(sw)})

def line(parent, x1, y1, x2, y2, color=GRID, sw=1.5, dash=None):
    a={'x1':str(x1),'y1':str(y1),'x2':str(x2),'y2':str(y2),
       'stroke':color,'stroke-width':str(sw)}
    if dash: a['stroke-dasharray']=dash
    return add(parent,'line',a)

def read_tsv(path):
    with open(path, 'r', encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def panel_header(g, x, y, letter, title):
    text(g,x,y,letter,21,INK,'bold')
    text(g,x+30,y,title,17,INK,'bold')

def render_top(root, rows):
    # A: two separate evidence routes; counts are not conflated.
    a=add(root,'g')
    panel_header(a,55,88,'a','Screening logic and evidence reduction')
    rect(a,55,108,815,263,WHITE,GRID,10)
    text(a,78,139,'BRANCH-RATE ASSOCIATION',12,TEAL,'bold')
    steps=[('26','catalogued spliceosome\ncomponents'),('4','proteins with comparable\nbranch-rate data'),('12','prespecified primary\nbranch tests'),('1','association retained\nafter FDR correction')]
    xs=[80,278,476,674]
    for i,(n,label) in enumerate(steps):
        rect(a,xs[i],158,160,102,PALE,GRID,8)
        text(a,xs[i]+80,196,n,30,TEAL if i<3 else ORANGE,'bold','middle')
        for j,s in enumerate(label.split('\n')): text(a,xs[i]+80,222+j*16,s,11,MUTED,'normal','middle')
        if i<3:
            line(a,xs[i]+163,209,xs[i+1]-8,209,GRID,2)
            add(a,'polygon',{'points':'%s,204 %s,209 %s,214'%(xs[i+1]-8,xs[i+1],xs[i+1]-8),'fill':GRID})
    text(a,80,286,'Retained result:',11,MUTED,'normal')
    text(a,166,286,'SF1 rate  ↔  cestode W73 entry  (negative association)',12,INK,'bold')
    line(a,78,303,846,303,GRID,1)
    text(a,78,326,'SITE / STRUCTURE SCREEN',12,ORANGE,'bold')
    text(a,278,326,'26 strict substitutions  →  23 supported stem changes  →  3 near curated features  →  1 direct-contact candidate',11,INK,'normal')
    text(a,78,351,'These are distinct evidence routes; neither establishes a causal mechanism.',10,MUTED,'normal')

    # B: branch-level W73 test, with no invented confidence intervals.
    b=add(root,'g')
    panel_header(b,910,88,'b','Protein-rate association with cestode W73 entry')
    rect(b,910,108,835,263,WHITE,GRID,10)
    selected=[r for r in rows if r.get('Scope')=='PRIMARY' and r.get('Group')=='Cestoda' and r.get('Window')=='W73']
    order=['SF1','SF3B1','U2AF2','SNRNP70']
    selected.sort(key=lambda r: order.index(r['Component']) if r['Component'] in order else 99)
    x0,x1=1175,1515
    for tick in [-0.6,-0.3,0,0.3,0.6]:
        x=x0+(tick+0.6)/1.2*(x1-x0)
        line(b,x,157,x,320,GRID,1,'3,4')
        text(b,x,342,'%+.1f'%tick,10,MUTED,'normal','middle')
    text(b,(x0+x1)/2,360,'Spearman correlation (ρ)',11,MUTED,'normal','middle')
    for i,r in enumerate(selected):
        y=184+i*39
        comp=r['Component']; rho=float(r['Spearman_rho']); p=float(r['Permutation_P']); q=float(r['FDR_PRIMARY_FAMILY'])
        text(b,948,y+4,comp,13,INK,'bold' if q<0.05 else 'normal')
        x=x0+(rho+0.6)/1.2*(x1-x0)
        line(b,x0,y,x1,y,'#E8EDF1',1)
        add(b,'circle',{'cx':str(x),'cy':str(y),'r':'7' if q<0.05 else '5.5',
            'fill':ORANGE if q<0.05 else TEAL,'stroke':WHITE,'stroke-width':'1.5'})
        text(b,1540,y-2,'ρ=%+.3f'%rho,10,INK,'normal')
        text(b,1540,y+12,'P=%.4f; q=%.4f'%(p,q),9,ORANGE if q<0.05 else MUTED,'bold' if q<0.05 else 'normal')
    text(b,948,350,'Only SF1 remains significant after correction; the association is negative, not causal.',10,MUTED,'normal')

def add_nested(root, path, x, y, w, h, title_prefix, label_map):
    tree=ET.parse(path); node=tree.getroot()
    node.set('x',str(x)); node.set('y',str(y)); node.set('width',str(w)); node.set('height',str(h))
    node.set('preserveAspectRatio','xMidYMid meet')
    # Retitle/relabel the already audited vector panel without rasterizing it.
    texts=node.findall('.//'+tag('text'))
    title_done=False
    for t in texts:
        val=t.text or ''
        if val.startswith('Figure 6 |') and not title_done:
            t.text=title_prefix; title_done=True
        if val in label_map and t.attrib.get('font-size')=='17': t.text=label_map[val]
    root.append(node)

def render_candidate_table(root):
    g=add(root,'g'); x,y,w,h=910,400,835,285
    panel_header(g,x+20,y+34,'e','Why L1066I was prioritized for structure review')
    rect(g,x,y+50,w,h-50,WHITE,GRID,10)
    cols=[x+24,x+188,x+380,x+565]
    heads=['Candidate change','Lineage','Functional-site check','Interpretation']
    for cx,head in zip(cols,heads): text(g,cx,y+84,head,10,MUTED,'bold')
    line(g,x+20,y+94,x+w-20,y+94,GRID,1.2)
    data=[('M620V','Cestoda','No direct contact','Not prioritized'),
          ('L1066I','Cestoda','Direct contact\n3.23 Å to pocket','Selected candidate'),
          ('F1220L','Trematoda','No direct contact','Not prioritized')]
    for i,row in enumerate(data):
        yy=y+126+i*48
        if i==1: rect(g,x+14,yy-22,w-28,43,'#FFF7EC','#F0D6B5',6,1)
        for j,val in enumerate(row):
            fill=ORANGE if i==1 and j in (0,2) else (INK if j==0 else MUTED)
            weight='bold' if j==0 or (i==1 and j==2) else 'normal'
            parts=val.split('\n')
            for k,part in enumerate(parts): text(g,cols[j],yy+4+k*12,part,10,fill,weight)
        line(g,x+20,yy+26,x+w-20,yy+26,'#EDF1F4',1)
    text(g,x+24,y+h-17,'Scope: three shortlisted substitutions; “unique” applies only to this checked set and structure panel.',9,MUTED,'normal')

def main():
    rows=read_tsv(BRANCH)
    root=ET.Element(tag('svg'),{'width':'340mm','height':'221mm','viewBox':'0 0 1800 1170','version':'1.1'})
    add(root,'rect',{'x':'0','y':'0','width':'1800','height':'1170','fill':WHITE})
    text(root,55,42,'Figure 6 | Spliceosome evolutionary associations and a candidate SF3B1 variant',24,INK,'bold')
    text(root,55,64,'Rate-based branch associations and site-specific structural evidence are shown as separate, complementary analyses.',12,MUTED)
    render_top(root,rows)
    # C-D: existing 50-species alignment and tree, retained as editable vectors.
    add_nested(root,AB,55,395,815,617,
        'SF3B1 residue 1066: alignment and phylogenetic distribution',{'a':'c','b':'d'})
    # E: coordinate-based molecular contact illustration plus same-structure
    # distance comparison for all three shortlisted substitutions.
    add_nested(root,CONTACT,910,400,835,278,
        'Experimental structural contacts at the SF3B1 candidate site',{})
    # F-G: existing AF3 structural comparison. The title preserves the model-spread caveat.
    add_nested(root,FG,910,700,835,398,
        'Predicted SF3B1 structures: local context and model variability',{'c':'f','d':'g'})
    text(root,55,1138,'SF1 shows a corrected branch-level association with W73 entry; SF3B1 L1066I remains a candidate site-level coevolution clue.',11,MUTED)
    ET.ElementTree(root).write(OUT,encoding='utf-8',xml_declaration=True)
    print('Wrote %s' % OUT)

if __name__=='__main__': main()
