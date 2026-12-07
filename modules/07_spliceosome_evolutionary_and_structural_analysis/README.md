# 07_spliceosome_evolutionary_and_structural_analysis

**Results subsection:** Spliceosome evolutionary associations and SF3B1 candidate analysis
**Manuscript figures:** Main Fig. 6; Supplementary S11
**Supplementary data:** Data S9a-S9e

## Contents

### 01_data_preparation
- `build_Figure6_protein_id_map.py`
- `map_spliceosome_candidate_domains.py`
- `prepare_50species_spliceosome_gene_trees.py`
- `prepare_sf3b1_structure_ml_inputs.py`
- `prepare_strict_spliceosome_candidate_gene_trees.py`

### 02_statistical_analysis
- `analyze_Figure6_AF3_models.py`
- `analyze_spliceosome_branch_transition_association.py`
- `audit_sf3b1_l1066i_local_conservation.py`
- `audit_sf3b1_residue_timing.py`
- `audit_sf3b1_tier1_3d_contacts.py`
- `bootstrap_spliceosome_lineage_rates.py`
- `integrate_sf3b1_l1066i_multistructure.py`
- `run_fixed_topology_protein_rates.py`
- `screen_spliceosome_lineage_residues.py`
- `summarize_fixed_topology_protein_rates.py`
- `summarize_sf3b1_structure_ml_validation.py`

### 03_figure_generation
- `plot_Figure6_contact_site_structure.py`
- `plot_Figure6_evolutionary_associations.py`
- `plot_Figure6_SF3B1_L1066I.py`

### 04_run_commands
- `run_50species_priority_spliceosome_fixed_topology_rates.sh`
- `run_50species_priority_spliceosome_gene_trees.sh`
- `run_50species_sf3b1_residue_timing.sh`
- `run_50species_sf3b1_structure_ml_validation.sh`
- `run_50species_sf3b1_tier1_3d_contacts.sh`

## Module role
Branch-rate and residue screening; SF3B1 site timing/callability; structural contacts, AlphaFold confidence and plots

See the parent `script_inventory.tsv` for the original local paths of each staged file.
