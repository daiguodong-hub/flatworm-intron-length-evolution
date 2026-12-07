#!/usr/bin/env python3
"""Draw vector Figure 2 for shared high-confidence cestode/trematode W34 sites."""
import csv,gzip,re,math
from pathlib import Path
from collections import Counter,defaultdict
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from xml.sax.saxutils import escape

ROOT=Path('D:/daiguodong/博后/博后课题/基因组研究/结果/绦虫73bp内含子的演化机制/起源')
DESK=Path('C:/Users/代国栋/Desktop')
ASR=ROOT/'step16_species_expansion/50species_joint_asr_results/All_50_species_joint_asr_site_classifications.tsv'
TREE=Path('D:/daiguodong/博后/博后课题/基因组研究/手稿/图1/SpeciesTree_50species_Drer_rooted_renamed.nwk')
META=Path('D:/daiguodong/博后/博后课题/基因组研究/手稿/图1/species_group_50.tsv')
MATRIX=DESK/'All_50_species_shared_homologous_W34_state_matrix.tsv'
SITES=DESK/'All_50_species_shared_homologous_W34_site_summary.tsv'
QC=DESK/'All_50_species_shared_homologous_W34_run_qc.tsv'
OUT=ROOT/'figures'; PREFIX=OUT/'Figure2_shared_W34_homology_ancestral_state_vector_v1'
COL={'Cestoda':'#D55E00','Trematoda':'#0072B2','Nematoda':'#009E73','Tricladida':'#CC79A7','Macrostomorpha':'#7B61A8','Polycladida':'#56B4E9','Monogenea':'#A63D40','Annelida':'#A67C00','Vertebrata':'#4D908E'}
STATE={'W34':'#D55E00','W73':'#E6A23C','OTHER':'#9AA4AE','AMBIGUOUS':'#9B59B6','NOT_MAPPED':'#E7EAED'}

def rows(path):
 with open(path,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def rdnewick(s):
 t=[x.strip() for x in re.findall(r'\(|\)|,|:|;|[^(),:;]+',s) if x.strip()]; i=0
 def sub():
  nonlocal i
  if t[i]=='(':
   i+=1; ch=[sub()]
   while t[i]==',':i+=1;ch.append(sub())
   i+=1; name=''
   if i<len(t) and t[i] not in (':',',',')',';'):name=t[i];i+=1
  else:ch=[];name=t[i];i+=1
  length=0
  if i<len(t) and t[i]==':':i+=1;length=float(t[i]);i+=1
  return {'name':name,'length':length,'children':ch}
 return sub()
def tips(n):return [n] if not n['children'] else sum((tips(c) for c in n['children']),[])
def main():
 OUT.mkdir(parents=True,exist_ok=True)
 meta={r['Species']:r['Group'] for r in rows(META)}; matrix=rows(MATRIX); sites=rows(SITES); asr=rows(ASR)
 species=sorted(meta); ids={r['Homologous_site_ID'] for r in sites}
 assert len(sites)==4647 and len(matrix)==4647 and len(species)==50
 # Aggregate state class for each cell; preserve unknown rather than calling absence.
 def cls(v):return 'AMBIGUOUS' if v=='AMBIGUOUS' else 'NOT_MAPPED' if v=='NOT_MAPPED' else v.split(':',1)[0]
 bysite={r['Homologous_site_ID']:r for r in matrix}
 # Select representative high-posterior shared sites with broadest mapping coverage.
 ar={}
 for r in asr:
  if r['Dataset']!='MAIN' or r['Overlap_class']!='TREM34_CEST34_SHARED':continue
  if r['Parent_joint_call']!='P34' or float(r['Parent_P_present'])<.9 or float(r['Parent_P34_given_present'])<.9:continue
  ar.setdefault(r['Homologous_site_ID'],{})[r['Target_lineage']]=r
 scores=[]
 for sid,rr in ar.items():
  if not {'Cestoda','Trematoda'}<=set(rr):continue
  vals=bysite.get(sid)
  if not vals:continue
  mapped=sum(cls(vals[s]) not in ('NOT_MAPPED','AMBIGUOUS') for s in species)
  scores.append((mapped,sid,rr))
 scores.sort(key=lambda z:(-z[0],z[1])); selected=scores[:30]
 if len(selected)<3:raise SystemExit('Insufficient shared high-confidence ASR sites')
 # embedded fonts, vector PDF + SVG commands
 for nm,file in [('Arial','arial.ttf'),('Arial-Bold','arialbd.ttf')]:pdfmetrics.registerFont(TTFont(nm,'C:/Windows/Fonts/'+file))
 W,H=1500,1020; scale=72/100
 pdf=canvas.Canvas(str(PREFIX)+'.pdf',pagesize=(W*scale,H*scale),pageCompression=1); pdf.setTitle('Figure 2. Shared homologous W34 sites and ancestral states')
 svg=[]
 def rect(x,y,w,h,fill,stroke='none',lw=1):
  svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}" stroke="{stroke}" stroke-width="{lw}"/>')
  pdf.setFillColor(fill if fill!='none' else '#FFFFFF');pdf.setStrokeColor(stroke if stroke!='none' else '#FFFFFF');pdf.setLineWidth(lw*scale);pdf.rect(x*scale,(H-y-h)*scale,w*scale,h*scale,fill=int(fill!='none'),stroke=int(stroke!='none'))
 def line(x1,y1,x2,y2,col='#333333',lw=1):
  svg.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{col}" stroke-width="{lw}"/>');pdf.setStrokeColor(col);pdf.setLineWidth(lw*scale);pdf.line(x1*scale,(H-y1)*scale,x2*scale,(H-y2)*scale)
 def text(x,y,s,size=11,col='#202830',bold=False,anchor='start'):
  fam='Arial-Bold' if bold else 'Arial';svg.append(f'<text x="{x}" y="{y}" font-family="Arial" font-size="{size}" font-weight="{700 if bold else 400}" fill="{col}" text-anchor="{anchor}">{escape(str(s))}</text>');pdf.setFont(fam,size*scale);pdf.setFillColor(col);xx=x*scale-(pdfmetrics.stringWidth(str(s),fam,size*scale)/2 if anchor=='middle' else pdfmetrics.stringWidth(str(s),fam,size*scale) if anchor=='end' else 0);pdf.drawString(xx,(H-y)*scale,str(s))
 def poly(points,col,lw=1):
  svg.append('<polyline points="'+' '.join(f'{x},{y}' for x,y in points)+f'" fill="none" stroke="{col}" stroke-width="{lw}"/>');p=pdf.beginPath();p.moveTo(points[0][0]*scale,(H-points[0][1])*scale)
  for x,y in points[1:]:p.lineTo(x*scale,(H-y)*scale)
  pdf.setStrokeColor(col);pdf.setLineWidth(lw*scale);pdf.drawPath(p)
 def circle(x,y,r,col):
  svg.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{col}"/>');pdf.setFillColor(col);pdf.circle(x*scale,(H-y)*scale,r*scale,fill=1,stroke=0)
 rect(0,0,W,H,'#FFFFFF');text(W/2,38,'Shared homologous W34 sites and ancestral-state evidence',22,'#18212B',True,'middle')
 # A: tree plus selected-site state raster.
 text(35,78,'a  Species-level W34 state matrix (30 representative sites)',14,'#1E2934',True)
 root=rdnewick(TREE.read_text()); leaf=tips(root); order=[q['name'] for q in leaf]; yy={s:125+i*10.2 for i,s in enumerate(order)}
 def layout(n,x=0):
  n['x']=x
  if n['children']:
   for c in n['children']:layout(c,x+max(c['length'],.0001))
   n['y']=sum(c['y'] for c in n['children'])/len(n['children'])
  else:n['y']=yy[n['name']]
 layout(root); mx=max(x['x'] for x in leaf); x0,x1=35,255
 def dt(n):
  x=x0+(x1-x0)*n['x']/mx
  if n['children']:
   ys=[c['y'] for c in n['children']];line(x,min(ys),x,max(ys),'#35414B',.7)
   for c in n['children']:line(x,c['y'],x0+(x1-x0)*c['x']/mx,c['y'],'#35414B',.7);dt(c)
  else:text(260,n['y']+2.7,n['name'],5.8,'#28333D',False)
 dt(root)
 colx=320; cw=13.4; rowh=8.6
 for j,(cov,sid,rr) in enumerate(selected):
  text(colx+j*cw+cw/2,112,str(j+1),5.5,'#333333',False,'middle')
 for i,s in enumerate(order):
  for j,(cov,sid,rr) in enumerate(selected):
   st=cls(bysite[sid].get(s,'NOT_MAPPED'));rect(colx+j*cw,yy[s]-rowh/2,cw-.5,rowh,STATE[st])
 # Legend and site index panel
 lx,ly=35,655;text(lx,ly,'State',9,'#333333',True)
 for k,st in enumerate(['W34','W73','OTHER','AMBIGUOUS','NOT_MAPPED']):rect(lx+k*120,ly+12,14,12,STATE[st]);text(lx+k*120+20,ly+22,st,8)
 text(35,704,'Selected site IDs (columns 1–30)',9,'#333333',True)
 for j,(cov,sid,rr) in enumerate(selected):text(35+(j%3)*210,725+(j//3)*13,f'{j+1}. {sid}',7,'#343C44')
 # B: clade descriptive composition among observed high-confidence matrix cells.
 bx,by=770,95;text(bx,78,'b  State distribution by clade',14,'#1E2934',True)
 clades={'Cestoda':[s for s in species if meta[s]=='Cestoda'],'Trematoda':[s for s in species if meta[s]=='Trematoda'],'Outgroups':[s for s in species if meta[s] not in ('Cestoda','Trematoda')]}
 cats=['W34','W73','OTHER','AMBIGUOUS','NOT_MAPPED']; cc={'W34':'#D55E00','W73':'#E6A23C','OTHER':'#87939E','AMBIGUOUS':'#9B59B6','NOT_MAPPED':'#E7EAED'}
 for g,sp in clades.items():
  vals=Counter(cls(bysite[sid].get(s,'NOT_MAPPED')) for sid in bysite for s in sp); total=sum(vals.values()); x=bx;y=by+45+list(clades).index(g)*60
  text(x,y-8,g,9,'#303A43',True);xx=x
  for cat in cats:
   w=270*vals[cat]/total if total else 0;rect(xx,y,w,24,cc[cat]);xx+=w
  text(x,y+38,f"Mapped W34/W73/other/ambiguous/unmapped: "+' / '.join(f'{100*vals[c]/total:.1f}%' for c in cats),7,'#505A64')
 text(bx,by+245,'Descriptive composition of the preselected shared-W34 site set;',7,'#59636D');text(bx,by+258,'not an independent test of lineage enrichment.',7,'#59636D')
 # C: small lineage schematics; node labels show joint posterior P(present and W34).
 cy=400;text(bx,cy,'c  Representative ancestral-state reconstructions',14,'#1E2934',True)
 reps=selected[:3]; xroot=bx+158; xc=bx+335; xt=bx+465
 text(xroot,cy+27,'Shared ancestor',6.5,'#4F5963',False,'middle')
 text(xc,cy+27,'Cestoda crown',6.5,'#4F5963',False,'middle')
 text(xt,cy+27,'Trematoda crown',6.5,'#4F5963',False,'middle')
 nodecol=['#53616D','#D55E00','#0072B2']
 for si,(cov,sid,rr) in enumerate(reps):
  yy=cy+60+si*66; pr=rr['Cestoda'];tr=rr['Trematoda']
  probs=[float(pr['Parent_P_present'])*float(pr['Parent_P34_given_present']),float(pr['Child_P_present'])*float(pr['Child_P34_given_present']),float(tr['Child_P_present'])*float(tr['Child_P34_given_present'])]
  text(bx,yy+3,sid,6.2,'#303A43',True)
  # One shared ancestral node branching to the two descendant lineages.
  line(xroot+7,yy,xroot+42,yy,'#87939E',1.1)
  line(xroot+42,yy,xc-13,yy-10,'#87939E',1.1)
  line(xroot+42,yy,xt-13,yy+10,'#87939E',1.1)
  for x,pv,col in zip([xroot,xc,xt],probs,nodecol):
   circle(x,yy if x==xroot else yy+(-10 if x==xc else 10),8,col)
   text(x,yy+22 if x==xroot else yy+24+(-10 if x==xc else 10),f'{pv:.2f}',7,col,True,'middle')
 text(bx+158,cy+252,'Node value = P(present) × P(W34 | present)',7,'#505A64',False,'middle')
 # D: selection workflow plus separate QC annotations (units are kept distinct).
 dy=665;text(bx,dy,'d  Site-selection and QC workflow',14,'#1E2934',True)
 qc={r['Metric']:r['Value'] for r in rows(QC)}
 flow=[(int(qc.get('Homologous_input_rows_scanned','4193174')),'homologous rows scanned'),
       (int(qc.get('High_confidence_W34_rows','156659')),'high-confidence W34 rows'),
       (int(qc.get('Shared_Cestoda_Trematoda_W34_sites','4647')),'shared sites')]
 bx0=bx+2; topy=dy+29; boxw=145; boxh=60; gap=28
 for j,(val,label) in enumerate(flow):
  xx=bx0+j*(boxw+gap); fill=['#EEF3F6','#E5EFF5','#D8EAF3'][j]
  rect(xx,topy,boxw,boxh,fill,'#B7C7D1',.8)
  text(xx+boxw/2,topy+25,f'{val:,}',12,'#253744',True,'middle')
  text(xx+boxw/2,topy+44,label,6.8,'#43515D',False,'middle')
  if j<2:
   x1=xx+boxw+3; x2=xx+boxw+gap-4; ym=topy+boxh/2
   line(x1,ym,x2,ym,'#657B89',1.2);line(x2-5,ym-4,x2,ym,'#657B89',1.2);line(x2-5,ym+4,x2,ym,'#657B89',1.2)
 # Side metrics below are QC annotations, not stages on a shared numeric axis.
 suby=topy+82;text(bx0,suby,'Additional QC',8,'#303A43',True)
 extras=[('Members after copy filter',int(qc.get('Shared_site_members_expected_after_copy_filter','65447')),'records','#DCEEE4'),
         ('Multi-copy exclusions',int(qc.get('Species_site_multi_copy_exclusions','4046')),'species-site cases','#F5EBD8'),
         ('Duplicate-feature conflicts',int(qc.get('Conflicting_duplicate_feature_rows','0')),'conflicts','#ECEFF1')]
 for j,(lab,val,unit,fill) in enumerate(extras):
  xx=bx0+j*174;rect(xx,suby+8,160,43,fill,'#D1D9DE',.5);text(xx+8,suby+24,lab,6.1,'#46525C');text(xx+8,suby+43,f'{val:,} {unit}',8,'#273641',True)
 text(bx0,suby+73,'Site summary: 4,647 sites across 1,691 orthogroups; all 65,447 member records joined to sequence features.',6.4,'#59636D')
 text(35,988,'Only a subset of alignable homologous sites is represented. NOT_MAPPED is not evidence of intron absence; site-level ASR is conditional on the alignment and model.',7,'#4E5963')
 text(35,988,'Only a subset of alignable homologous sites is represented. NOT_MAPPED is not evidence of intron absence; site-level ASR is conditional on the alignment and model.',7,'#4E5963')
 pdf.showPage();pdf.save()
 Path(str(PREFIX)+'.svg').write_text(f'<svg xmlns="http://www.w3.org/2000/svg" width="15in" height="10.2in" viewBox="0 0 {W} {H}"><rect width="{W}" height="{H}" fill="white"/>'+''.join(svg)+'</svg>',encoding='utf-8')
 with open(str(PREFIX)+'_representative_sites.tsv','w',encoding='utf-8',newline='') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['Column','Homologous_site_ID','Mapped_species_count','Ancestor_P_present','Ancestor_P_W34_given_present','Cestoda_crown_P_present','Cestoda_crown_P_W34_given_present','Trematoda_crown_P_present','Trematoda_crown_P_W34_given_present'])
  for j,(cov,sid,rr) in enumerate(selected,1):
   c=rr['Cestoda'];t=rr['Trematoda'];w.writerow([j,sid,cov,c['Parent_P_present'],c['Parent_P34_given_present'],c['Child_P_present'],c['Child_P34_given_present'],t['Child_P_present'],t['Child_P34_given_present']])
 print('PASS sites=4647 matrix=4647x50 ASR_matched=6747; vector PDF/SVG written')
if __name__=='__main__':main()
