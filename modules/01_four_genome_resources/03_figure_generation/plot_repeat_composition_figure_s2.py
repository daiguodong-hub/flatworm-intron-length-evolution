from pathlib import Path
from collections import defaultdict
import csv, re, html
ROOT=Path.cwd()
DATA=ROOT/'manuscript_tables'/'te_current_fasta_reconciliation'
SUMMARY=DATA/'current_fasta_te_summary.tsv'
OUT=ROOT/'figures'/'Supplementary_Figure2_repeat_composition.svg'
CLASS_OUT=DATA/'current_fasta_repeat_class_coverage.tsv'
with SUMMARY.open(encoding='utf-8-sig',newline='') as f: summary={r['Species']:r for r in csv.DictReader(f,delimiter='\t')}
order=['EgG3','EcG6','Eshi','Emul']
names={'EgG3':'E. granulosus G3','EcG6':'E. canadensis G6','Eshi':'E. shiquicus','Emul':'E. multilocularis'}
colors={'EgG3':'#287D8E','EcG6':'#5A8F6B','Eshi':'#D48B3E','Emul':'#7A6AA6'}
canonical=['DNA','LINE','LTR','SINE','Unknown','Other']
bysp={}; classes_present=set()
def union_length(intervals):
    if not intervals:return 0
    a=sorted(intervals); start,end=a[0]; total=0
    for x,y in a[1:]:
        if x<=end+1:end=max(end,y)
        else:total+=end-start+1;start,end=x,y
    return total+end-start+1
for sp in order:
    p=DATA/'filtered_gff3'/f'{sp}.current_fasta_only.gff3'
    intervals=defaultdict(lambda:defaultdict(list)); recs=defaultdict(int)
    for line in p.open(encoding='utf-8',errors='replace'):
        if line.startswith('#') or not line.strip():continue
        f=line.rstrip().split('\t')
        if len(f)<9:continue
        m=re.search(r'(?:^|;)Class=([^;]+)',f[8]); raw=m.group(1).strip() if m else 'Unknown'
        base=raw.split('/')[0].rstrip('?')
        grp=base if base in ['DNA','LINE','LTR','SINE','Unknown'] else 'Other'
        intervals[grp][f[0]].append((int(f[3]),int(f[4])))
        recs[grp]+=1
    vals={}
    genome=int(summary[sp]['Current_FASTA_bp'])
    for grp,seqs in intervals.items():
        bp=sum(union_length(v) for v in seqs.values())
        vals[grp]=(bp,100*bp/genome,recs[grp])
        classes_present.add(grp)
    bysp[sp]=vals
# save class data
with CLASS_OUT.open('w',encoding='utf-8',newline='') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['Species','Species_name','Broad_repeat_class','Records','Class_specific_union_bp','Class_specific_union_pct_of_current_FASTA','Note'])
    for sp in order:
        for grp in canonical:
            bp,pct,n=bysp[sp].get(grp,(0,0,0))
            w.writerow([sp,names[sp],grp,n,bp,f'{pct:.6f}','Class-specific unions are calculated independently; classes may overlap and percentages are not additive.'])
# svg build
W,H=1500,1040; P=[]
def a(s):P.append(s)
def text(x,y,t,size=17,fill='#243746',weight='normal',anchor='start'):
    a(f'<text x="{x}" y="{y}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" font-weight="{weight}" fill="{fill}" text-anchor="{anchor}">{html.escape(str(t))}</text>')
def rect(x,y,w,h,fill,rx=0,stroke='none',sw=0):a(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
def line(x1,y1,x2,y2,col='#DEE6EA',sw=1):a(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{col}" stroke-width="{sw}"/>')
a(f'<svg xmlns="http://www.w3.org/2000/svg" width="15in" height="10.4in" viewBox="0 0 {W} {H}"><rect width="100%" height="100%" fill="#FFFFFF"/>')
text(64,60,'Supplementary Figure S2',30,'#17364A','bold')
text(64,98,'Repeat content in the four Echinococcus genomes',20,'#536B79')
# panel A
rect(52,128,1396,332,'#FFFFFF',14,'#DCE5EA',2)
text(82,172,'A',24,'#17364A','bold');text(122,172,'Genome-wide repeat annotation coverage',22,'#17364A','bold')
text(122,200,'Union of annotated intervals after removing GFF3 records absent from the current FASTA',15,'#667B87')
left=430; bw=700; maxv=35
for tick in [0,5,10,15,20,25,30,35]:
    x=left+bw*tick/maxv;line(x,225,x,405,'#E8EDF0',1);text(x,222,str(tick),12,'#758793','normal','middle')
for i,sp in enumerate(order):
    r=summary[sp]; y=263+i*37; pct=float(r['Unique_coverage_pct_of_current_FASTA']);bp=int(r['Retained_interval_union_bp_unique_covered'])
    text(122,y+5,names[sp],16,'#243746')
    rect(left,y-13,bw*pct/maxv,20,colors[sp],5)
    text(left+bw*pct/maxv+10,y+3,f'{pct:.2f}%  ({bp/1e6:.2f} Mb)',14,colors[sp],'bold')
text(122,430,'Emul: two current FASTA sequences have no matching GFF3 repeat records; coverage may be underestimated.',13,'#A34F47','bold')
# panel B heatmap
rect(52,485,1396,475,'#FFFFFF',14,'#DCE5EA',2)
text(82,529,'B',24,'#17364A','bold');text(122,529,'Broad repeat-class coverage by genome',22,'#17364A','bold')
text(122,557,'Each cell is the union of intervals within one broad class, expressed as % of the current FASTA.',15,'#667B87')
cols=canonical; x0=470; cellw=140; top=610; rowh=54; maxc=18
# palette gradient pale -> teal
c0=(244,248,249); c1=(40,125,142)
def mix(v):
    q=max(0,min(1,v/maxc)); return '#%02x%02x%02x'%tuple(round(c0[k]+q*(c1[k]-c0[k])) for k in range(3))
for j,grp in enumerate(cols):text(x0+j*cellw+cellw/2,603,grp,15,'#344F60','bold','middle')
for i,sp in enumerate(order):
    y=top+i*rowh
    text(122,y+27,names[sp],16,'#243746')
    for j,grp in enumerate(cols):
        bp,pct,n=bysp[sp].get(grp,(0,0,0));x=x0+j*cellw
        rect(x,y,cellw-7,38,mix(pct),5,'#D8E2E6',1)
        txtcol='white' if pct>7 else '#243746'
        text(x+(cellw-7)/2,y+25,f'{pct:.2f}%',14,txtcol,'bold','middle')
        # detail row counts beneath percentage (tiny but readable)
        text(x+(cellw-7)/2,y+53,f'n={n:,}',11,'#748590','normal','middle')
# color scale and note
text(122,856,'Color scale',13,'#526979','bold')
for val,xx in [(0,230),(4.5,350),(9,470),(13.5,590),(18,710)]:
    rect(xx,842,26,15,mix(val),2);text(xx+33,855,f'{val:g}%',12,'#667B87')
text(122,904,'Class-specific coverage values are calculated independently. Repeat classes can overlap, so these percentages are not additive.',13,'#526979')
# footer
line(64,985,1435,985,'#E2E8EC',1)
text(64,1015,'TRF annotations are excluded. GFF3 coordinates are treated as 1-based closed intervals; overlapping intervals are merged for total coverage.',12,'#71818C')
a('</svg>')
OUT.parent.mkdir(parents=True,exist_ok=True);OUT.write_text('\n'.join(P),encoding='utf-8')
print('Wrote',OUT)
print('Class table',CLASS_OUT)
for sp in order:
    vals={k:round(bysp[sp].get(k,(0,0,0))[1],3) for k in canonical}
    print(sp,'overall='+str(round(float(summary[sp]['Unique_coverage_pct_of_current_FASTA']),3))+'%',vals)

