from pathlib import Path
import csv, html

ROOT = Path.cwd()
METRICS = ROOT / 'manuscript_tables' / 'S1_merged_quality_metrics.tsv'
BUSCO = ROOT / 'manuscript_tables' / 'S1_BUSCO_four_focal_species.tsv'
OUT = ROOT / 'figures' / 'Supplementary_Figure1_four_genome_assembly_annotation.svg'

with METRICS.open(encoding='utf-8-sig', newline='') as f:
    mr = list(csv.DictReader(f, delimiter='\t'))
by = {r['Species'].strip('"'): r for r in mr}
with BUSCO.open(encoding='utf-8-sig', newline='') as f:
    br = list(csv.DictReader(f, delimiter='\t'))
busco = {r['Species_code']: r for r in br}
order = ['EgG3', 'EcG6', 'Eshi', 'Emul']
names = {'EgG3':'E. granulosus G3','EcG6':'E. canadensis G6','Eshi':'E. shiquicus','Emul':'E. multilocularis'}
colors = {'EgG3':'#287D8E','EcG6':'#5A8F6B','Eshi':'#D48B3E','Emul':'#7A6AA6'}
for code in order:
    if code not in by or code not in busco: raise SystemExit(f'Missing required row: {code}')

W,H=1600,1120
parts=[]
def add(s): parts.append(s)
def txt(x,y,s,size=18,fill='#243746',weight='normal',anchor='start',extra=''):
    add(f'<text x="{x}" y="{y}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" fill="{fill}" font-weight="{weight}" text-anchor="{anchor}" {extra}>{html.escape(str(s))}</text>')
def rect(x,y,w,h,fill,rx=0,stroke='none',sw=0):
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
def line(x1,y1,x2,y2,stroke='#D8E0E5',sw=1,dash=''):
    add(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{stroke}" stroke-width="{sw}" {f"stroke-dasharray={chr(34)+dash+chr(34)}" if dash else ""}/>')
add(f'<svg xmlns="http://www.w3.org/2000/svg" width="16in" height="11.2in" viewBox="0 0 {W} {H}">')
add('<rect width="100%" height="100%" fill="white"/>')
txt(72,64,'Supplementary Figure S1',31,'#17364A','bold')
txt(72,101,'Assembly, annotation and completeness of the four Echinococcus genomes',20,'#526979')
# panel A
rect(56,135,1488,362,'#FFFFFF',14,'#DCE5EA',2)
txt(84,177,'A',25,'#17364A','bold')
txt(122,177,'Assembly size and contiguity',23,'#17364A','bold')
txt(122,207,'Bars show assembly size and N50; right-hand values give sequence count and L50.',15,'#637786')
# headings
x1,x2=330,765
w1,w2=320,300
# scales and grid
txt(x1,244,'Assembly size (Mb)',16,'#344F60','bold')
txt(x2,244,'N50 (Mb)',16,'#344F60','bold')
for t in [0,50,100,150]:
    x=x1+w1*t/150; line(x,260,x,461,'#E7ECEF',1); txt(x,258,str(t),12,'#728491','normal','middle')
for t in [0,5,10,15,20]:
    x=x2+w2*t/20; line(x,260,x,461,'#E7ECEF',1); txt(x,258,str(t),12,'#728491','normal','middle')
txt(1170,244,'Sequences',15,'#344F60','bold','middle')
txt(1340,244,'L50',15,'#344F60','bold','middle')
for i,c in enumerate(order):
    r=by[c]; y=292+i*49
    txt(122,y+5,names[c],17,'#243746','normal')
    size=float(r['Assembly_bp'])/1e6; n50=float(r['N50_bp'])/1e6
    rect(x1,y-14,w1*size/150,20,colors[c],5)
    txt(x1+w1*size/150+10,y+2,f'{size:.1f}',14,colors[c],'bold')
    rect(x2,y-14,w2*n50/20,20,colors[c],5)
    txt(x2+w2*n50/20+9,y+2,f'{n50:.2f}',14,colors[c],'bold')
    txt(1170,y+2,r['Genome_sequence_count'],15,'#344F60','normal','middle')
    txt(1340,y+2,r['L50'],15,'#344F60','normal','middle')
# panel B annotation
rect(56,520,1488,258,'#FFFFFF',14,'#DCE5EA',2)
txt(84,562,'B',25,'#17364A','bold')
txt(122,562,'Annotation output',23,'#17364A','bold')
txt(122,591,'Numbers of annotated genes and transcripts',15,'#637786')
# grouped horizontal bars
left=430; scale=750/16000; rowy=640; step=36
for tick in [0,4000,8000,12000,16000]:
    xx=left+tick*scale; line(xx,615,xx,755,'#E7ECEF',1); txt(xx,612,f'{tick//1000}k' if tick else '0',12,'#728491','normal','middle')
for i,c in enumerate(order):
    r=by[c]; y=rowy+i*step
    txt(122,y+5,names[c],16,'#243746')
    genes=int(r['Annotation_gene_count']); tx=int(r['Transcript_count'])
    rect(left,y-12,genes*scale,10,colors[c],4)
    rect(left,y+2,tx*scale,10,'#AAB9C3',4)
    txt(left+genes*scale+8,y-3,f'{genes:,}',13,colors[c],'bold')
    txt(left+tx*scale+8,y+11,f'{tx:,}',13,'#71818C','bold')
# legends
rect(1220,652,15,12,'#287D8E',3); txt(1243,663,'Genes',14,'#344F60')
rect(1320,652,15,12,'#AAB9C3',3); txt(1343,663,'Transcripts',14,'#344F60')
# panel C BUSCO
rect(56,801,1488,275,'#FFFFFF',14,'#DCE5EA',2)
txt(84,844,'C',25,'#17364A','bold')
txt(122,844,'Protein-set BUSCO completeness',23,'#17364A','bold')
txt(122,872,'BUSCO v5.2.1; metazoa_odb10 (n = 954); proteins mode',15,'#637786')
# stacked chart at x 510..1420, species rows
bx,bw=510,900
for tick in [0,20,40,60,80,100]:
    xx=bx+bw*tick/100; line(xx,899,xx,1025,'#E7ECEF',1); txt(xx,896,str(tick),12,'#728491','normal','middle')
segcols=[('#4C9BC4','Complete, single-copy'),('#276C95','Complete, duplicated'),('#E4B64B','Fragmented'),('#D96B5F','Missing')]
for i,c in enumerate(order):
    r=busco[c]; y=929+i*27
    txt(122,y+5,names[c],16,'#243746')
    vals=[float(r['Single_copy_percent']),float(r['Duplicated_percent']),float(r['Fragmented_percent']),float(r['Missing_percent'])]
    x=bx
    for (col,label),v in zip(segcols,vals):
        ww=bw*v/100
        rect(x,y-12,ww,19,col,0)
        if v>=5: txt(x+ww/2,y+2,f'{v:.1f}',12,'white','bold','middle')
        x+=ww
    txt(1440,y+3,f"Complete {float(r['Complete_percent']):.1f}%",14,'#344F60','bold')
# BUSCO legend bottom
lx,ly=122,1035
for i,(col,label) in enumerate(segcols):
    x=lx+i*325
    rect(x,ly-10,14,14,col,2)
    txt(x+22,ly+2,label,13,'#526979')
# footer
add('<line x1="72" y1="1092" x2="1528" y2="1092" stroke="#E2E8EC"/>')
txt(72,1110,'Genome-size and annotation statistics are from the current study assemblies. BUSCO component percentages are shown as single-copy complete, duplicated complete, fragmented and missing.',12,'#71818C')
add('</svg>')
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text('\n'.join(parts),encoding='utf-8')
print('Wrote',OUT)
print('Species:', ', '.join(order))
print('BUSCO totals:', [(c, busco[c]['Complete_percent'], busco[c]['Fragmented_percent'], busco[c]['Missing_percent']) for c in order])
