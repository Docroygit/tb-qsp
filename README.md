# TB QSP: HPMZ vs HRZE for drug-susceptible tuberculosis

Model code for the article *Mechanistic basis of treatment shortening with the four-month rifapentine-moxifloxacin tuberculosis regimen: a multiscale quantitative systems pharmacology modeling study*.

The model compares the 4-month HPMZ regimen (isoniazid, rifapentine, moxifloxacin, pyrazinamide) with the standard 6-month HRZE regimen (isoniazid, rifampicin, pyrazinamide, ethambutol). HPZ (HPMZ without moxifloxacin) and the REMoxTB isoniazid arm are simulated as comparators.

This repository holds three things:

1. **Model code**: the model itself (`src/`), its input parameters (`data/parameters/`) and the simulations and analyses that run it (`scripts/`).
2. **Table code**: the scripts in `scripts/` that write the numbers reported in the article's tables.
3. **Figure code**: the R scripts in `analysis/` that draw the article's figures.

No simulation outputs are stored here. `scripts/run_all.sh` creates `results/` and regenerates every table and figure.

Equation numbers (Eq. S…), supplementary tables (Table S…) and supplementary figures (Fig. S…) refer to the article's supplementary material.

## Repository layout

| Folder | Contents |
|---|---|
| `src/` | Model code (Julia): pharmacokinetics, lesion penetration, drug kill, immune killing, regimens, resistance windows, synergy |
| `data/parameters/` | Input parameter tables with their sources |
| `scripts/` | Simulations and analyses (Julia), run in the order given below |
| `analysis/` | Figure scripts (R), one or more article figures each |
| `tests/` | Unit tests of the model code |

## 1. Model code

Regimens follow the trial schedules (`src/regimens.jl`): an 8-week intensive phase, then continuation.

| Regimen | Intensive (8 weeks) | Continuation | Total |
|---|---|---|---|
| HRZE (Study 31 control) | H + R + Z + E | H + R, 18 weeks | 26 weeks |
| HPMZ (Study 31) | H + P + Z + M | H + P + M, 9 weeks | 17 weeks |
| HPZ (Study 31 rifapentine arm) | H + P + Z + E | H + P, 9 weeks | 17 weeks |
| REMoxTB (isoniazid arm) | H + R + Z + M | H + R + M, 9 weeks | 17 weeks |

The model has five linked parts:

1. **Pharmacokinetics** (`src/pk/popPK_models.jl`, `src/steady_state_pk.jl`): oral first-order absorption. Isoniazid, moxifloxacin and ethambutol are two-compartment. Rifampicin and pyrazinamide are one-compartment. Rifapentine is one-compartment with dose-dependent relative bioavailability and auto-induction of clearance (Eqs. S10–S12).
2. **Lesion penetration** (`src/pk/lesion_pk.jl`): free-drug lesion concentration = plasma concentration × Kp × fu, per lesion compartment.
3. **Drug kill** (`src/bacterial_dynamics/drug_kill_rates.jl`): sigmoid Emax per drug and bacterial subpopulation. Kill rates of co-administered drugs are summed.
4. **Bacterial dynamics and immunity** (`scripts/02_calibrate_bacterial_dynamics.jl`, `src/bacterial_dynamics/immune_interaction.jl`): four-state ODE (replicating, non-replicating, intracellular, persister) with burden-dependent immune killing.
5. **Virtual population and relapse** (`scripts/07c_vpop_v9d_dormant_only.jl`): 10,000 virtual patients × 4 regimens. P_micro = 1 − exp(−p_escape · B_effective), where B_effective is the end-of-treatment dormant (NRP-2) population (Eq. S8). Each patient's dormant clearance is exp(−(k_immune_dorm·T + f_drug_dorm·I)), where I is that patient's persister kill integrated over the regimen phases (own clearance, EC50, macrophage Kp and missed doses). Patients are drawn from a maximin Latin hypercube plan (`scripts/07b_vpop_lhs_design.jl`) mapped through each marginal distribution.

Calibration of the relapse layer:

- p_escape is set so that HRZE reproduces the clinical unfavorable-outcome rate (14.6%).
- The two dormant-clearance parameters (k_immune_dorm, f_drug_dorm) are solved analytically, for the typical patient, from the HPMZ/HRZE and HPZ/HPMZ microbiological-relapse ratios of Chang et al. 2024, and written to `results/simulations/dormant_clearance_params.csv` for the downstream scripts.
- The non-microbiological unfavorable-outcome rates are fixed inputs.
- REMoxTB is not used in calibration. Its relapse ratios versus control (Gillespie et al. 2014) are used for validation only.

Supporting model code: `src/mic_mpc.jl` and `src/resistance/mpc_msw_analysis.jl` (MIC, MPC and mutant selection window), `src/synergy/` (Bliss independence, Chou-Talalay, Greco).

### Input parameters (`data/parameters/`)

| File | Contents |
|---|---|
| `pk_params.csv` | Population pharmacokinetic parameters |
| `lesion_penetration.csv` | Lesion partition coefficients (Kp) and unbound fractions (fu) |
| `kill_rate_params.csv` | Emax kill-rate parameters per drug and subpopulation, each with its source (hollow-fiber derived or assumed); reported in Table S1 |
| `mic_mpc_values.csv` | MIC and MPC values |

## Requirements

- Julia 1.12 (exact package versions are pinned in `Manifest.toml`)
- R ≥ 4.3 (tested with 4.6.1) with ggplot2, patchwork and scales (figures only)
- No GPU is required. Scripts use Julia threads when available.

```bash
bash scripts/setup.sh          # instantiate Julia packages, install R packages
```

## Reproducing the results

```bash
bash scripts/run_all.sh        # all simulations, unit tests, then all figures
```

Or run a step on its own from the repository root, for example `julia --project=. --threads=auto scripts/07c_vpop_v9d_dormant_only.jl`.

### Run order

The scripts must be run in the order below, because later steps read the outputs of earlier ones. The number in a script's name is a label that the article cites, not its position in the run order (06 runs before 03, and 08 after 12). Outputs are written to `results/simulations/` unless a `tables/` path is shown.

| Order | Script | What it does | Main outputs | Used for |
|---|---|---|---|---|
| 1 | `01_build_pk_models.jl` | Steady-state plasma pharmacokinetics of the six drugs | `pk_profiles.csv`, `tables/pk_steady_state_summary.csv` | Table 1, Fig. 1B, Fig. S1 |
| 2 | `02_calibrate_bacterial_dynamics.jl` | Four-state bacterial model: HRZE calibration, then HPMZ, HPZ and REMoxTB without refitting | `bacterial_trajectory_*.csv`, `gate_summary.csv` | Fig. 2, Figs. S3–S5 |
| 3 | `06_run_lesion_pk_analysis.jl` | Free-drug concentrations in each lesion compartment | `lesion_pk_profiles.csv`, `tables/lesion_pk_summary.csv` | Fig. S2 |
| 4 | `03_resistance_analysis.jl` | Mutant selection window analysis | `msw_analysis.csv` | Table 3, Fig. 1B |
| 5 | `03b_resistance_deep.jl` | Stochastic emergence of resistance in 1,000 virtual patients per regimen | `resistance_*.csv` | Fig. 3 |
| 6 | `04_synergy_analysis.jl` | Synergy indices, drug contributions and leave-one-out analysis | `synergy_*.csv` | Fig. 4, Table S2 |
| 7 | `04b_synergy_pkpd.jl` | PK-PD indices and target attainment | `pkpd_indices.csv`, `composite_advantage.csv` | Table 1 |
| 8 | `07b_vpop_lhs_design.jl` | Latin hypercube plan for 10,000 patients (about 1 h single-threaded; built once) | `vpop_lhs_design.csv` | Input to step 9 |
| 9 | `07c_vpop_v9d_dormant_only.jl` | Virtual population, relapse layer and REMoxTB validation | `vpop_v9d_*.csv`, `vpop_patients.csv`, `dormant_clearance_params.csv`, `regimen_persister_exposure.csv`, `remox_validation.csv` | Table 2, Fig. 7, Fig. S6 |
| 10 | `09_sensitivity_analysis.jl` | Relapse-model sensitivity: one-at-a-time Hill coefficients, Morris, Sobol | `hill_sensitivity_persister_oat.csv`, `morris_sensitivity.csv`, `sobol_first_order.csv` | Fig. S9 |
| 11 | `10_granuloma_spatial_pk.jl` | Drug coverage and kill by granuloma compartment | `granuloma_*.csv` | Fig. 5 |
| 12 | `11_metabolic_state_switching.jl` | Kill across metabolic (Wayne NRP) states | `metabolic_*.csv` | Fig. 6 |
| 13 | `12_post_antibiotic_effect.jl` | Post-antibiotic effect analysis | `pae_*.csv` | Text |
| 14 | `08_full_comparison.jl` | Head-to-head summary of all modules (needs steps 1–13) | `full_comparison.csv` | Text |
| 15 | `13_gate7_exposure_response.jl` | Exposure-response check | `gate7_exposure_response.csv`, `gate7_summary.csv` | Text |
| 16 | `14_vpop_confidence_intervals.jl` | Bootstrap confidence intervals for the virtual population | `vpop_confidence_intervals.csv`, `vpop_comparison_cis.csv` | Table 2, Fig. 7B |
| 17 | `15_parametric_uncertainty.jl` | Parametric uncertainty of the relapse predictions (500 Latin hypercube samples) | `parametric_*.csv` | Table S3, Fig. S8 |
| 18 | `16_pk_2cpt_comparison.jl` | One- versus two-compartment pharmacokinetics | `pk_2cpt_comparison.csv` | Table S4 |
| 19 | `17_gate7_sensitivity.jl` | Sensitivity of the exposure-response check | `gate7_f_drug_dorm_sensitivity.csv`, `gate7_enhanced_iiv.csv`, `gate7_combined_best.csv` | Text |
| 20 | `18_robustness_analyses.jl` | Robustness checks and balanced composite comparison | `pnm_sensitivity.csv`, `rpt_kmax_threshold.csv`, `immune_sensitivity.csv`, `balanced_composite.csv` | Table S5, Fig. S10 |
| 21 | `19_intracellular_robustness.jl` | Comparison with hollow-fiber kill ratios; intracellular potency grid | `hollow_fibre_comparison.csv`, `intracellular_robustness*.csv` | Text |
| 22 | `20_msw_basis_sensitivity.sh` (calls `20b_summarize_msw_basis.jl`) | Repeats steps 4 and 5 on total, free and hybrid concentration bases | `msw_basis/*`, `tables/msw_basis_summary.csv` | Table 3 (free-basis column) |
| 23 | `21_ode_global_sensitivity.jl` (run twice; second time with `TBQSP_GSA_KILL=1`) | Global sensitivity analysis of the full ODE model (10,000 samples each) | `ode_global_sensitivity_*.csv` | Fig. S7 |

All stochastic steps use fixed seeds. The virtual population uses one random-number stream per patient, so results do not depend on the number of threads. The concentration basis of the window analysis can be set for any run with `TBQSP_MSW_BASIS=total|free|hybrid`.

## 2. Table code

Each table is built from the output files listed. Paths are under `results/`, except the input file for Table S1.

| Table | Script | Output file |
|---|---|---|
| Table 1. Steady-state pharmacokinetics and PK-PD target attainment | `01_build_pk_models.jl`, `04b_synergy_pkpd.jl` | `tables/pk_steady_state_summary.csv`, `simulations/pkpd_indices.csv` |
| Table 2. Virtual population outcomes versus clinical reference | `07c_vpop_v9d_dormant_only.jl`, `14_vpop_confidence_intervals.jl` | `simulations/vpop_v9d_summary.csv`, `simulations/vpop_confidence_intervals.csv` |
| Table 3. Mutant selection window analysis | `03_resistance_analysis.jl`, `20_msw_basis_sensitivity.sh` | `simulations/msw_analysis.csv` (total basis), `simulations/msw_basis/free_msw_analysis.csv` (free basis) |
| Table S1. Kill-rate parameters | none (input file) | `data/parameters/kill_rate_params.csv` |
| Table S2. Drug contributions and dispensability | `04_synergy_analysis.jl` | `simulations/synergy_drug_contributions.csv`, `simulations/synergy_dispensability.csv` |
| Table S3. Partial rank correlation coefficients | `15_parametric_uncertainty.jl` | `simulations/parametric_prcc.csv` |
| Table S4. One- versus two-compartment pharmacokinetics | `16_pk_2cpt_comparison.jl` | `simulations/pk_2cpt_comparison.csv` |
| Table S5. Composite comparison | `18_robustness_analyses.jl` | `simulations/balanced_composite.csv` |

## 3. Figure code

The R scripts in `analysis/` read the simulation outputs and write each figure to `results/figures/` as PDF and PNG, named by its number in the article. `run_all.sh` runs them in this order.

| Figure | Script | Output file |
|---|---|---|
| Fig. 1A. Model schematic | `fig1a_model_schematic.R` | `Figure_1A` |
| Fig. 1B. Pharmacokinetic profiles | `pk_comparison.R` | `Figure_1B` |
| Fig. 2. Bacterial dynamics | `bacterial_dynamics.R` | `Figure_2` |
| Fig. 3. Resistance emergence | `resistance_deep.R` | `Figure_3` |
| Fig. 4. Combination drug activity and synergy | `synergy_heatmaps.R` | `Figure_4` |
| Fig. 5. Granuloma spatial pharmacokinetics | `granuloma_spatial.R` | `Figure_5` |
| Fig. 6. Metabolic state-switching dynamics | `metabolic_states.R` | `Figure_6` |
| Fig. 7. Virtual population outcomes | `vpop_outcomes.R` | `Figure_7` |
| Figs. S1–S2. Plasma and lesion pharmacokinetics | `supplementary_pk_lesion.R` | `Figure_S1`, `Figure_S2` |
| Figs. S3–S5. Bacterial trajectories by regimen | `bacterial_dynamics.R` | `Figure_S3`, `Figure_S4`, `Figure_S5` |
| Fig. S6. Virtual population distributions | `vpop_outcomes.R` | `Figure_S6` |
| Figs. S7–S10. Sensitivity, uncertainty and robustness | `robustness_figures.R` | `Figure_S7`, `Figure_S8`, `Figure_S9`, `Figure_S10` |

Figure 1 of the article places panels A and B side by side. The Figure 1A schematic is drawn directly from the model code, so every arrow matches an equation term.

## Tests

```bash
julia --project=. tests/runtests.jl
```

## License

MIT. See `LICENSE`.

## Citation

If you use this code, please cite the accompanying article (citation to be added on publication).
