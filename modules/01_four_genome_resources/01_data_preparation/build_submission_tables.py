from pathlib import Path
import csv, shutil, gzip
ROOT=Path.cwd(); OUT=ROOT/'submission_tables_20261118'; OUT.mkdir(exist_ok=True)

def read_tsv(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def write_tsv(p, rows, fields=None):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    if fields is None: fields=list(rows[0]) if rows else []
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n',extrasaction='ignore');w.writeheader();w.writerows(rows)
def copy(src,dst):
    src=ROOT/src;dst=OUT/dst;dst.parent.mkdir(parents=True,exist_ok=True)
    if src.exists():shutil.copy2(src,dst);return dst
    return None
# Main Table 1: current four focal assemblies
metrics={r['Species'].strip('"'):r for r in read_tsv(ROOT/'manuscript_tables/S1_merged_quality_metrics.tsv')}
busco={r['Species_code']:r for r in read_tsv(ROOT/'manuscript_tables/S1_BUSCO_four_focal_species.tsv')}
te={r['Species']:r for r in read_tsv(ROOT/'manuscript_tables/te_current_fasta_reconciliation/current_fasta_te_summary.tsv')}
meta={
'EgG3':('Echinococcus granulosus G3','LVRI_EgG3_1.0','PRJNA1297960','Sequenced, assembled and annotated in this study'),
'EcG6':('Echinococcus canadensis G6','LVRI_EgG6_1.0','PRJNA1297960','Sequenced, assembled and annotated in this study'),
'Eshi':('Echinococcus shiquicus','LVRI_EShi_1.0','PRJNA1297960','Sequenced, assembled and annotated in this study'),
'Emul':('Echinococcus multilocularis','LVRI_EMul_1.0','PRJNA1297960','Resequenced, reassembled and reannotated in this study')}
rows=[]
for code in ['EgG3','EcG6','Eshi','Emul']:
 r=metrics[code];b=busco[code];t=te[code];name,asm,bio,contrib=meta[code]
 rows.append({'Species_code':code,'Species':name,'Assembly_version':asm,'BioProject':bio,'Study_contribution':contrib,'FASTA_sequence_count':r['Genome_sequence_count'],'Genome_size_Mb':f"{int(r['Assembly_bp'])/1e6:.3f}",'N50_Mb':f"{int(r['N50_bp'])/1e6:.3f}",'L50':r['L50'],'GC_percent':f"{float(r['GC_fraction'])*100:.2f}",'Annotated_genes':r['Annotation_gene_count'],'Transcripts':r['Transcript_count'],'BUSCO_version':b['BUSCO_version'],'BUSCO_lineage':b['Lineage_dataset'],'BUSCO_mode':b['BUSCO_mode'],'BUSCO_single_copy_complete_percent':b['Single_copy_percent'],'BUSCO_duplicated_complete_percent':b['Duplicated_percent'],'BUSCO_fragmented_percent':b['Fragmented_percent'],'BUSCO_missing_percent':b['Missing_percent'],'BUSCO_total_complete_percent':b['Complete_percent'],'Repeat_union_bp_nonTRF':t['Retained_interval_union_bp_unique_covered'],'Repeat_union_percent_current_FASTA':f"{float(t['Unique_coverage_pct_of_current_FASTA']):.2f}",'Repeat_GFF_records_retained':t['Retained_records_on_current_FASTA'],'Repeat_GFF_records_dropped_absent_seqid':t['Dropped_GFF3_records_seqid_absent_from_FASTA'],'Repeat_GFF_unannotated_FASTA_sequences':t['Unannotated_FASTA_sequences']})
write_tsv(OUT/'Table1_four_genome_resources.tsv',rows)
# Main Table 2
copy('manuscript_tables/Table2_analysis_coverage_evidence.tsv','Table2_analysis_coverage_evidence.tsv')
# Supplementary source tables, grouped by data role
maps={
'TableS1_species_manifest.tsv':'manuscript_tables/TableS1_species_dataset_manifest.tsv',
'TableS2_genome_annotation_metrics_50species.tsv':'manuscript_tables/S1_merged_quality_metrics.tsv',
'TableS2_BUSCO_four_focal_species.tsv':'manuscript_tables/S1_BUSCO_four_focal_species.tsv',
'TableS3_species_peak_window_fractions.tsv':'manuscript_tables/S2_species_peak_window_fractions_v2.tsv',
'TableS3_peak_smoothing_sensitivity.tsv':'manuscript_tables/S2_smoothing_sensitivity_summary.tsv',
'TableS4_W34_shared_core868_state_matrix.tsv':'manuscript_tables/S3_shared_core868_site_state_matrix.tsv',
'TableS4_W34_ASR_sensitivity_summary.tsv':'manuscript_tables/S3_shared_W34_ASR_sensitivity_summary.tsv',
'TableS4_W34_species_mapping_coverage.tsv':'manuscript_tables/S3_species_mapping_coverage.tsv',
'TableS4_W34_ancestral_posterior_all_strict.tsv':'paper_data_bundle/W34_shared_core_ancestral_posterior_all_strict.tsv',
'TableS5_W73_source_composition.tsv':'submission_supplement_package_20261112/manuscript_tables/S4_cestode_terminal_branch_w73_source_composition.tsv',
'TableS5_W73_event_origin_bootstrap.tsv':'manuscript_tables/S4_w73_event_origin_bootstrap.tsv',
'TableS5_W73_branch_event_bootstrap.tsv':'figure3_inputs_review/All_50_species_fine_ctmc_balanced_F3_events_bootstrap_ci_summary.tsv',
'TableS5_W73_branch_source_details.tsv':'figure3_inputs_review/All_50_species_fine_ctmc_balanced_F3_events_full_branch_source_summary.tsv',
'TableS5_W73_flux_route_summary.tsv':'figure3_inputs_review/All_50_species_F3_window_posterior_flux_route_flux.tsv',
'TableS6_W34_crosslineage_architecture.tsv':'manuscript_tables/S5_shared_W34_crosslineage_paired_architecture.tsv',
'TableS6_W73_vs_W34_geometry_sensitivity.tsv':'manuscript_tables/S5_w73_vs_w34_geometry_rule_contrasts.tsv',
'TableS6_architecture_rule_sensitivity.tsv':'figure4_inputs_review/All_50_species_exact_peak_splice_architecture_bp_rule_sensitivity.tsv',
'TableS6_architecture_contrasts.tsv':'figure4_inputs_review/All_50_species_exact_peak_splice_architecture_contrast_summary.tsv',
'TableS6_splicing_residual_tests.tsv':'figure4_inputs_review/All_50_species_RNAseq_expanded_master_v2_peak_splicing_length_residual_main_residual_tests.tsv',
'TableS7_expression_coverage.tsv':'manuscript_tables/S6_expression_species_coverage.tsv',
'TableS7_expression_species_balanced_effects.tsv':'manuscript_tables/S6_species_balanced_expression_effects.tsv',
'TableS7_expression_species_primary_effects.tsv':'manuscript_tables/S6_species_primary_adjusted_effects.tsv',
'TableS7_expression_local_control_tests.tsv':'figure5_inputs_review/All_50_species_peak_expression_local_controls_species_balanced_tests.tsv',
'TableS7_expression_species_contrasts.tsv':'figure5_inputs_review/All_50_species_peak_expression_local_controls_species_contrasts.tsv',
'TableS7_robust_function_enrichment.tsv':'figure5_inputs_review/All_50_species_peak_window_function_interpretation_annotated_robust_enriched_terms.tsv',
'TableS8_SF3B1_lineage_summary.tsv':'figures/S8_SF3B1_L1066I_lineage_summary.tsv',
'TableS8_SF3B1_site_coverage.tsv':'figures/S8_SF3B1_L1066I_site_coverage.tsv',
'TableS8_SF3B1_alignment_qc.tsv':'figures/S8_SF3B1_L1066I_species_alignment_qc.tsv',
'TableS8_SF3B1_evolutionary_candidates.tsv':'manuscript_tables/source_data_uploads/Figure6/All_50_species_SF3B1_structure_ml_validation_Drer_rooted_results_integrated_candidates.tsv',
'TableS8_SF3B1_structure_candidate_summary.tsv':'manuscript_tables/source_data_uploads/Figure6/All_50_species_SF3B1_tier1_3d_contacts_candidate_summary.tsv',
'TableS9_Eshi_W73_expression_summary.tsv':'figures/S7_Eshi_W73_expression_summary.tsv',
'TableS9_Eshi_nominal_function_terms.tsv':'figures/S7_nominal_annotation_theme_counts.tsv',
'TableS9_Eshi_gene_annotation_summary.tsv':'figures/S7_nominal_gene_annotation_summary.tsv'}
manifest=[]
for dst,src in maps.items():
    result=copy(src,dst)
    manifest.append({'Table_file':dst,'Source_file':src,'Status':'COPIED' if result else 'MISSING','Notes':''})
# include latest repeat metrics as Table 1 support
for src,dst in [('manuscript_tables/te_current_fasta_reconciliation/current_fasta_te_summary.tsv','Table1_repeat_coverage_qc.tsv'),('manuscript_tables/te_current_fasta_reconciliation/current_fasta_repeat_class_coverage.tsv','Table1_repeat_class_detail.tsv')]:
    result=copy(src,dst);manifest.append({'Table_file':dst,'Source_file':src,'Status':'COPIED' if result else 'MISSING','Notes':'Non-TRF; class-specific coverage is non-additive; Emul has two FASTA sequences without repeat GFF records.'})
write_tsv(OUT/'table_file_manifest.tsv',manifest)
print('OUT',OUT)
print('Table1 rows',len(rows),'Table files copied',sum(x['Status']=='COPIED' for x in manifest),'missing',sum(x['Status']=='MISSING' for x in manifest))
for r in rows:print(r['Species_code'],r['Genome_size_Mb'],r['Annotated_genes'],r['BUSCO_total_complete_percent'],r['Repeat_union_percent_current_FASTA'])


