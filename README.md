# Modular analysis-code package

This release is organized around the Results subsections. Each module separates **data preparation**, **statistical analysis**, **figure generation**, and **run-command wrappers** where those scripts are available. `module_manifest.tsv` maps each module to its manuscript figures and Supplementary Data; `script_inventory.tsv` gives the role and original local source path for every packaged script; `checksums_sha256.tsv` records file sizes and SHA-256 hashes; and `software_versions.tsv` lists versions supported by the available records.

## Results modules

1. `01_four_genome_resources/` — focal genome metrics, BUSCO summaries, repeat coverage, Tables and Supplementary Figures 1–2; also the 50-species assembly overview in Supplementary Figure 4.
2. `02_genomewide_intron_landscape/` — intron extraction, exact-length distributions, peak detection and smoothing sensitivity; Figure 1 and Supplementary Figure 5.
3. `03_shared_W34_homology_and_ancestral_state/` — shared-W34 site construction, aligned-site mapping, ancestral-state inputs/posteriors and sensitivity; Figure 2 and Supplementary Figure 6.
4. `04_cestode_W73_origin_and_accumulation/` — six-state CTMC preparation/fitting, transition and bootstrap summaries, flux and retention; Figure 3 and Supplementary Figure 7.
5. `05_splice_architecture_and_splicing_residuals/` — splice-site and candidate branch-point architecture, RNA-seq splice evidence, length-adjusted residuals and sensitivity; Figure 4 and Supplementary Figure 8.
6. `06_peak_gene_expression_and_function/` — RNA-seq reference/count preparation, species-balanced expression comparisons, enrichment and GO-Slim interpretation; Figure 5 and Supplementary Figure 9.
7. `07_spliceosome_evolutionary_and_structural_analysis/` — branch-rate associations, candidate residue screening, SF3B1 contact and AlphaFold confidence analyses; Figure 6 and Supplementary Figure 11.
8. `08_exploratory_Eshi_expression/` — exploratory DESeq2 analysis and W73-focused expression/annotation summary; Supplementary Figure 10.

## How to use the package

Start with `module_manifest.tsv`, then read the script headers and the corresponding workflow wrapper. Scripts are copied from their project locations and grouped by their role; wrappers may contain machine-specific default paths, so set the input/output variables for the local system before running them. Data tables, raw reads, genome assemblies, BAMs, orthogroup alignments, structural models, reference databases and generated figures are not bundled. Study-generated genome and transcriptome data are available through NCBI BioProject PRJNA1297960; processed analysis inputs are listed in the manuscript's source-data tables.

The package contains analysis steps and figure code, not the external assembly programs' installation bundles.

## Scope

The package includes scripts tied to the manuscript's final results and their stated sensitivity or quality-control steps.
