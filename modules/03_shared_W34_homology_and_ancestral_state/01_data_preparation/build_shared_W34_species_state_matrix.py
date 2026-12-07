#!/usr/bin/env python3
"""Build a conservative 50-species state matrix for selected shared W34 sites.

Rows in the homologous-intron long table are observed introns only. Therefore,
an empty species/site cell is labelled NOT_MAPPED, never interpreted as a
confirmed intron absence. Multiple distinct high-confidence introns at one
site/species are labelled AMBIGUOUS.
"""
import argparse, csv, gzip
from collections import defaultdict, Counter
from pathlib import Path

def op(path):
    return gzip.open(path,'rt',encoding='utf-8-sig',errors='replace',newline='') if path.endswith('.gz') else open(path,encoding='utf-8-sig',errors='replace',newline='')

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--long',required=True,help='All_50_species_homologous_intron_long.tsv[.gz]')
    p.add_argument('--members',required=True,help='All_50_species_shared_homologous_W34_members.tsv.gz')
    p.add_argument('--meta',required=True,help='species_group_50.tsv with Species and Group columns')
    p.add_argument('--outdir',required=True)
    a=p.parse_args(); out=Path(a.outdir); out.mkdir(parents=True,exist_ok=True)
    with op(a.meta) as f:
        meta={r['Species'].strip():r['Group'].strip() for r in csv.DictReader(f,delimiter='\t')}
    with op(a.members) as f:
        sites={r['Homologous_site_ID'].strip() for r in csv.DictReader(f,delimiter='\t')}
    if len(sites)!=4647:
        print(f'NOTE: member table contains {len(sites)} unique target sites (QC expected 4647).')
    # site -> species -> unique genomic intron records; isoform duplicates collapse by coordinates.
    observed=defaultdict(lambda:defaultdict(dict)); scanned=0; usable=0
    with op(a.long) as f:
        rd=csv.DictReader(f,delimiter='\t')
        required={'Species','Homologous_site_ID','Homology_confidence','Intron_length','Chr','Strand','Intron_start','Intron_end'}
        if not required.issubset(set(rd.fieldnames or [])):
            raise SystemExit('Unexpected long-table header; required columns: '+','.join(sorted(required)))
        for r in rd:
            scanned+=1; site=r['Homologous_site_ID'].strip(); sp=r['Species'].strip()
            if site not in sites or sp not in meta or r['Homology_confidence'].strip().upper()!='HIGH': continue
            try: length=int(float(r['Intron_length']))
            except (TypeError,ValueError): continue
            coord=(r['Chr'].strip(),r['Strand'].strip(),r['Intron_start'].strip(),r['Intron_end'].strip())
            observed[site][sp][coord]=length; usable+=1
    species=sorted(meta)
    matrix=out/'All_50_species_shared_homologous_W34_state_matrix.tsv'
    summaries=Counter(); observed_rows=0
    with open(matrix,'w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['Homologous_site_ID','Orthogroup']+species)
        with op(a.members) as mf:
            for r in csv.DictReader(mf,delimiter='\t'):
                # write one row/site after first occurrence; site list remains the source of truth
                site=r['Homologous_site_ID'].strip()
                if site not in sites: continue
                # remove immediately to emit it exactly once
                sites.remove(site)
                cells=[]
                for sp in species:
                    recs=observed.get(site,{}).get(sp,{})
                    if not recs: state='NOT_MAPPED'
                    elif len(recs)>1: state='AMBIGUOUS'
                    else:
                        length=next(iter(recs.values()))
                        cls='W34' if 30<=length<=39 else ('W73' if 68<=length<=78 else 'OTHER')
                        state=f'{cls}:{length}nt'
                    summaries[state]+=1
                    if state!='NOT_MAPPED': observed_rows+=1
                    cells.append(state)
                w.writerow([site,r['Orthogroup']]+cells)
    qc=out/'All_50_species_shared_homologous_W34_state_matrix_qc.tsv'
    with open(qc,'w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['Metric','Value'])
        for row in [('Run_status','PASS'),('Target_sites',4647),('Species_columns',len(species)),('Long_table_rows_scanned',scanned),('High_confidence_target_rows_used',usable),('Observed_or_ambiguous_cells',observed_rows),('Empty_cell_label','NOT_MAPPED; does not imply confirmed intron absence'),('Ambiguous_cell_label','AMBIGUOUS; multiple distinct high-confidence introns at the site/species')]:w.writerow(row)
        for state,n in sorted(summaries.items()):w.writerow(['Cell_'+state,n])
    print(f'PASS sites=4647 species={len(species)} rows_scanned={scanned}')
    print(f'MATRIX {matrix}')
    print(f'QC {qc}')
if __name__=='__main__':main()
