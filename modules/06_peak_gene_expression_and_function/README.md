# 06_peak_gene_expression_and_function

**Results subsection:** Peak-associated expression and functional enrichment
**Manuscript figures:** Main Fig. 5; Supplementary S9
**Supplementary data:** Data S7a-S7e; S8a-S8i

## Contents

### 01_data_preparation
- `build_featurecounts_gene_expression_matrix.py`
- `build_unified20_gene_expression_matrix.py`
- `prepare_rnaseq_star_references.py`
- `prepare_unified20_featurecounts_annotations.py`

### 02_statistical_analysis
- `analyze_peak_expression_local_controls.py`
- `annotate_reduce_peak_function_terms.py`
- `build_comparable_function_matrices.py`
- `make_peak_function_enrichment_workflow.py`
- `prepare_50species_peak_window_function_inputs.py`
- `prepare_50species_peak_window_function_interpretation_inputs.py`
- `test_species_stratified_function_enrichment.py`

### 03_figure_generation
- `plot_figure5_expression_functions.py`

### 04_run_commands
- `build_star_reference_indices.sh`
- `run_50species_peak_window_comparable_function_matrices.sh`
- `run_50species_peak_window_function_term_reduction.sh`
- `run_50species_peak_window_species_stratified_function_enrichment.sh`
- `run_prepare_50species_peak_window_function_inputs.sh`
- `run_prepare_unified20_featurecounts_annotations.sh`
- `run_unified20_featurecounts_gene_expression.sh`
- `run_unified20_star_two_pass_mapping.sh`
- `summarize_star_mapping_qc.py`

## Module role
RNA-seq mapping/count preparation; local-control expression models; species-stratified enrichment, GO-Slim interpretation and plots

See the parent `script_inventory.tsv` for the original local paths of each staged file.
