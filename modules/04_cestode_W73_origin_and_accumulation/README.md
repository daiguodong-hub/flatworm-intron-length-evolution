# 04_cestode_W73_origin_and_accumulation

**Results subsection:** W73 origin, ancestral state, gain/remodeling and lineage flux
**Manuscript figures:** Main Fig. 3; Supplementary S7
**Supplementary data:** Data S5a-S5f

## Contents

### 01_data_preparation
- `build_fine_intron_length_state_matrix.py`
- `prepare_fine_state_ctmc_inputs.py`

### 02_statistical_analysis
- `bootstrap_fine_event_contributions.py`
- `bootstrap_fine_event_subregime_contrasts.py`
- `count_fine_state_ctmc_events.py`
- `count_fine_state_ctmc_window_balance.py`
- `fit_fine_state_ctmc.py`
- `summarize_50species_joint_asr_origins.py`
- `summarize_50species_window_posterior_flux.py`

### 03_figure_generation
- `plot_50species_fine_ctmc_73bp_origin.py`
- `plot_figure3_w73_evolution.py`

### 04_run_commands
- `run_50species_build_fine_length_ctmc_inputs.sh`
- `run_50species_fine_balanced_F2_F3_wide.sh`
- `run_50species_fine_balanced_F3_events_bootstrap.sh`
- `run_50species_fine_balanced_F3_events_full.sh`
- `run_50species_window_posterior_flux.sh`

## Module role
Six-state matrix preparation and CTMC fitting; transition/posterior event counts; bootstrap, flux and retention summaries; plots

See the parent `script_inventory.tsv` for the original local paths of each staged file.
