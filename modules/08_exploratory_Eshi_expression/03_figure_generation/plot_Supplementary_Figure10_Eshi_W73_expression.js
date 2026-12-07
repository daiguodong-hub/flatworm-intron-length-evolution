const fs=require('fs'), path=require('path');
const root=process.cwd();
const d=path.join(root,'manuscript_tables','source_data_uploads','FigureS10');
const outDir=path.join(root,'figures'); fs.mkdirSync(outDir,{recursive:true});
function tsv(p){const s=fs.readFileSync(p,'utf8').replace(/^\uFEFF/,'').trimEnd().split(/\r?\n/);const h=s.shift().split('\t');return s.map(l=>{const a=l.split('\t'),o={};h.forEach((k,i)=>o[k]=a[i]??'');return o;});}
function esc(s){return String(s??'').replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');}
const expr=tsv(path.join(d,'Eshi_W73_gene_expression_vs_scolex.tsv'));
const ann=tsv(path.join(d,'functional_enrichment_input_v1','Eshi_W73_emapper_annotations.tsv'));
const nominalIds=new Set(fs.readFileSync(path.join(d,'nominal_p05_gene_ids.txt'),'utf8').split(/\r?\n/).map(x=>x.trim()).filter(Boolean));
const amap=new Map(); for(const a of ann){const id=(a.query||'').replace(/\.\d+$/,'');if(!amap.has(id))amap.set(id,a);}
const rows=expr.map(r=>({...r,lfc:+r.log2FoldChange_mixed_vs_scolex,p:r.pvalue==''?NaN:+r.pvalue,q:r.padj===''?NaN:+r.padj,mix:+r.Mean_mixed_tissue_normalized_count,scolex:+r.Mean_scolex_normalized_count,ann:amap.get(r.GeneID)||{}})).filter(r=>Number.isFinite(r.lfc)&&Number.isFinite(r.p));
const tested=rows.filter(r=>Number.isFinite(r.p));
const nominal=rows.filter(r=>r.p<.05).sort((a,b)=>b.lfc-a.lfc);
const p05=tested.filter(r=>r.p<.05).length, q05=tested.filter(r=>Number.isFinite(r.q)&&r.q<.05).length;
const pos=rows.filter(r=>r.lfc>0).length, neg=rows.filter(r=>r.lfc<0).length;
const median=a=>{a=[...a].sort((x,y)=>x-y);return a.length%2?a[(a.length-1)/2]:(a[a.length/2-1]+a[a.length/2])/2;};
const mean=rows.reduce((s,r)=>s+r.lfc,0)/rows.length, med=median(rows.map(r=>r.lfc));
const qc=tsv(path.join(d,'W73_gene_mapping_qc.tsv'));
function cat(r){const s=((r.ann.Description||'')+' '+(r.ann.Preferred_name||'')).toLowerCase();
 if(/transmembrane|transport|symport|ion|atpase|surface receptor|cell surface|membrane/.test(s)) return 'Surface / transport';
 if(/collagen|extracellular|basement membrane|adhesion|tetraspanin|matrix/.test(s)) return 'ECM / adhesion';
 if(/cell cycle|mitosis|replication|meiotic|dna double-strand|hippo|myoblast fusion/.test(s)) return 'Growth / cell cycle';
 if(/ribosom|rna processing|ribonucleoprotein/.test(s)) return 'RNA / translation';
 if(/dehydrogenase|synthase|metabolism|transaminase|aldolase|biosynthetic|glutamate/.test(s)) return 'Metabolism';
 return 'Other / unclear'; }
for(const r of nominal)r.theme=cat(r);
const cats=['Surface / transport','ECM / adhesion','Growth / cell cycle','RNA / translation','Metabolism','Other / unclear'];
const catCounts=cats.map(c=>({category:c,n:nominal.filter(r=>r.theme===c).length}));
const summary=[['Metric','Value'],['Genes_with_log2FC',rows.length],['Genes_tested_with_pvalue',tested.length],['Nominal_p_lt_0.05',p05],['FDR_q_lt_0.05',q05],['Positive_log2FC',pos],['Negative_log2FC',neg],['Mean_log2FC_all_genes',mean],['Median_log2FC_all_genes',med],['Nominal_gene_list_size',nominal.length],...qc.map(r=>[r.Metric||r.Key||Object.keys(r)[0],r.Value||Object.values(r)[1]||''])];
fs.writeFileSync(path.join(outDir,'S10_Eshi_W73_expression_summary.tsv'),summary.map(x=>x.join('\t')).join('\n')+'\n');
fs.writeFileSync(path.join(outDir,'S10_nominal_gene_annotation_summary.tsv'),['GeneID\tlog2FoldChange_mixed_vs_scolex\tpvalue\tpadj\tW73_intron_count\tPreferred_name\tDescription\tCOG_category\tDescriptive_theme',...nominal.map(r=>[r.GeneID,r.lfc,r.p,r.q,r.W73_intron_count,r.ann.Preferred_name||'',r.ann.Description||'',r.ann.COG_category||'',r.theme].join('\t'))].join('\n')+'\n');
fs.writeFileSync(path.join(outDir,'S10_nominal_annotation_theme_counts.tsv'),['Descriptive_annotation_theme\tGene_count',...catCounts.map(x=>x.category+'\t'+x.n)].join('\n')+'\n');
const W=1700,H=1320, ink='#203040', muted='#607080', blue='#3478A8', coral='#D56753', pale='#E9EFF3', teal='#3C8C84';
let s=[]; const add=x=>s.push(x); const text=(x,y,str,size=20,fill=ink,weight=400,anchor='start')=>add(`<text x="${x}" y="${y}" font-family="Arial,Helvetica,sans-serif" font-size="${size}" fill="${fill}" font-weight="${weight}" text-anchor="${anchor}">${esc(str)}</text>`);
add(`<?xml version="1.0" encoding="UTF-8"?><svg xmlns="http://www.w3.org/2000/svg" width="17in" height="13.2in" viewBox="0 0 ${W} ${H}"><rect width="100%" height="100%" fill="#fff"/>`);
text(70,62,'Supplementary Figure 10 | Exploratory W73 expression in E. shiquicus',31,ink,700);
text(70,100,'Mixed cyst/germinal-layer-containing samples compared with protoscoleces; gene-level DESeq2 estimates',18,muted);
// panel A scatter of mean normalized counts; log axes
const x0=155,y0=185,pw=690,ph=425; add(`<rect x="70" y="135" width="820" height="535" rx="18" fill="#FBFCFD" stroke="#DCE4E9"/>`);
text(100,172,'A  Mean expression by gene',22,ink,700);
const vals=rows.flatMap(r=>[Math.log10(Math.max(0,r.scolex)+0.5),Math.log10(Math.max(0,r.mix)+0.5)]).filter(Number.isFinite);let lo=Math.floor(Math.min(...vals)),hi=Math.ceil(Math.max(...vals));if(hi-lo<2){lo--;hi++;}
const X=v=>x0+(v-lo)/(hi-lo)*pw, Y=v=>y0+ph-(v-lo)/(hi-lo)*ph;
for(let k=lo;k<=hi;k++){add(`<line x1="${X(k)}" y1="${y0}" x2="${X(k)}" y2="${y0+ph}" stroke="#E8EDF0"/>`);add(`<line x1="${x0}" y1="${Y(k)}" x2="${x0+pw}" y2="${Y(k)}" stroke="#E8EDF0"/>`);text(X(k),y0+ph+28,String(k),14,muted,400,'middle');text(x0-18,Y(k)+5,String(k),14,muted,400,'end');}
add(`<line x1="${X(lo)}" y1="${Y(lo)}" x2="${X(hi)}" y2="${Y(hi)}" stroke="#687985" stroke-width="2" stroke-dasharray="7 7"/>`);
for(const r of rows){const xx=X(Math.log10(Math.max(0,r.scolex)+.5)), yy=Y(Math.log10(Math.max(0,r.mix)+.5)), hit=nominalIds.has(r.GeneID);add(`<circle cx="${xx.toFixed(2)}" cy="${yy.toFixed(2)}" r="${hit?4.7:2.3}" fill="${hit?coral:blue}" fill-opacity="${hit?.85:.27}"/>`);}
add(`<line x1="${x0}" y1="${y0+ph}" x2="${x0+pw}" y2="${y0+ph}" stroke="${ink}"/><line x1="${x0}" y1="${y0}" x2="${x0}" y2="${y0+ph}" stroke="${ink}"/>`);
text(x0+pw/2,y0+ph+58,'Protoscolex mean normalized count (log10[count + 0.5])',16,muted,400,'middle');
add(`<text transform="translate(102 ${y0+ph/2}) rotate(-90)" font-family="Arial,Helvetica,sans-serif" font-size="16" fill="${muted}" text-anchor="middle">Mixed-tissue mean normalized count (log10[count + 0.5])</text>`);
add(`<circle cx="115" cy="632" r="5" fill="${blue}" fill-opacity=".6"/>`);text(128,638,`${rows.length-nominal.length} other tested genes`,14,muted);add(`<circle cx="365" cy="632" r="5" fill="${coral}"/>`);text(378,638,`${nominal.length} nominal p < 0.05`,14,muted);
// summary panel
add(`<rect x="920" y="135" width="710" height="535" rx="18" fill="#FBFCFD" stroke="#DCE4E9"/>`);text(955,172,'Interpretation at a glance',22,ink,700);
text(960,230,`Median log2 fold change: ${med.toFixed(3)}`,28,teal,700);text(960,268,`Mean log2 fold change: ${mean.toFixed(3)}`,20,ink);
text(960,316,`${pos.toLocaleString()} positive / ${neg.toLocaleString()} negative estimates`,19,ink);
text(960,360,`${p05} genes with nominal p < 0.05`,20,coral,700);text(960,394,`${q05} genes with FDR-adjusted q < 0.05`,20,ink,700);
add(`<line x1="960" y1="420" x2="1585" y2="420" stroke="#DCE4E9"/>`);
text(960,458,'Direction is mixed tissue relative to protoscolex.',18,ink);
text(960,490,'A small positive aggregate tendency is descriptive;',18,ink);
text(960,522,'individual-gene evidence does not survive FDR correction.',18,ink);
text(960,570,'Not a cyst-specific or pure germinal-layer comparison.',17,coral,700);
text(960,600,'No replicate-level counts are shown in this input table.',16,muted);
// panel B nominal hits lollipop and annotation themes
add(`<rect x="70" y="700" width="1560" height="560" rx="18" fill="#FBFCFD" stroke="#DCE4E9"/>`);text(100,740,'B  Nominal gene-level signals and annotation clues',22,ink,700);
text(100,770,'25 genes (nominal p < 0.05), ordered by log2 fold change; annotations are descriptive only',16,muted);
text(100,795,'Prior W73 enrichments included extracellular structures, collagens and tetraspanin; this nominal set has surface/transport clues but no ECM/adhesion annotations.',14,muted);
const bx=410, by=820, rowH=15.5, maxAbs=Math.max(...nominal.map(r=>Math.abs(r.lfc)),1), plotW=300, zero=bx+plotW/2;
add(`<line x1="${zero}" y1="${by-15}" x2="${zero}" y2="${by+nominal.length*rowH}" stroke="#778793" stroke-width="1.5"/>`);
for(let i=0;i<nominal.length;i++){const r=nominal[i], yy=by+i*rowH, end=zero+(r.lfc/maxAbs)*(plotW/2-8), col=r.lfc>=0?teal:coral;
 text(100,yy+5,r.GeneID,12,ink,600); add(`<line x1="${zero}" y1="${yy}" x2="${end}" y2="${yy}" stroke="${col}" stroke-width="2"/><circle cx="${end}" cy="${yy}" r="3.2" fill="${col}"/>`);
 const pname=(r.ann.Preferred_name&&r.ann.Preferred_name!=='-'?r.ann.Preferred_name:''); const desc=(r.ann.Description&&r.ann.Description!=='-'?r.ann.Description:'unannotated'); const label=(pname?pname+' · ':'')+desc; text(735,yy+4,label.slice(0,88),11.5,muted,400); text(1575,yy+4,r.lfc.toFixed(2),11.5,col,700,'end');
}
text(zero,by-23,'0',12,muted,400,'middle');text(100,1242,'Annotation groups among these 25 genes',15,ink,700);
const countStart=410; let cursor=countStart; for(const c of catCounts){const color=c.category==='Surface / transport'?teal:c.category==='ECM / adhesion'?coral:blue;add(`<rect x="${cursor}" y="1226" width="12" height="12" rx="2" fill="${color}"/>`);text(cursor+18,1237,`${c.category}: ${c.n}`,12,muted);cursor+=Math.max(135,c.category.length*7+50);}
add(`<text x="70" y="1292" font-family="Arial,Helvetica,sans-serif" font-size="14" fill="${muted}">Interpretation: exploratory, descriptive comparison. The cyst/germinal-layer-containing samples are mixed tissue; expression association does not establish cyst-specific function or causality.</text></svg>`);
const svg=path.join(outDir,'Supplementary_Figure10_Eshi_W73_expression.svg'); fs.writeFileSync(svg,s.join('\n'));
const caption=`**Supplementary Figure 10. Exploratory expression comparison of W73-associated genes in *Echinococcus shiquicus*.** (A) Mean normalized counts for each gene in cyst/germinal-layer-containing mixed tissue and protoscoleces are shown on log-transformed axes. The dashed diagonal indicates equal means. Genes with nominal gene-level p < 0.05 are highlighted. (B) The 25 genes with nominal p < 0.05 are ordered by log2 fold change and annotated with available eggNOG descriptions. Earlier cross-species W73 enrichments included extracellular structures, collagens, and tetraspanin; in this 25-gene set, descriptive annotations include surface/transport terms but no ECM/adhesion terms. Functional labels are descriptive and do not represent a separate enrichment test or formal cross-study overlap test. Across ${tested.length.toLocaleString()} tested genes, ${q05} passed FDR correction. The mixed-tissue samples were not isolated germinal layer or purified cyst tissue; this exploratory contrast cannot establish cyst-specific expression or a causal role in cyst growth. A small positive aggregate tendency should therefore be interpreted cautiously.`;
fs.writeFileSync(path.join(outDir,'Supplementary_Figure10_caption.md'),caption+'\n');
console.log(JSON.stringify({svg,genes:rows.length,tested:tested.length,nominal:p05,fdr:q05,positive:pos,negative:neg,mean,median:med,nominal_categories:catCounts},null,2));





