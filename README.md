# TB QSP: HPMZ vs HRZE for drug-susceptible tuberculosis

Code and input parameters for a quantitative systems pharmacology (QSP) model that compares the 4-month HPMZ regimen (rifapentine, isoniazid, moxifloxacin, pyrazinamide) with the standard 6-month HRZE regimen (rifampicin, isoniazid, pyrazinamide, ethambutol). HPZ (HPMZ without moxifloxacin) and REMoxTB are simulated as comparators.

This repository accompanies the manuscript submitted to *Antimicrobial Agents and Chemotherapy*. Equation numbers below refer to its Supplementary Methods.

## Model

Regimens follow the trial schedules (`src/regimens.jl`): an 8-week intensive phase, then continuation.

| Regimen | Intensive (8 weeks) | Continuation | Total |
|---|---|---|---|
| HRZE (Study 31 control) | H + R + Z + E | H + R, 18 weeks | 26 weeks |
| HPMZ (Study 31) | H + P + Z + M | H + P + M, 9 weeks | 17 weeks |
| HPZ (Study 31 rifapentine arm) | H + P + Z + E | H + P, 9 weeks | 17 weeks |
| REMoxTB (isoniazid arm) | H + R + Z + M | H + R + M, 9 weeks | 17 weeks |

1. **Pharmacokinetics** (`src/pk/popPK_models.jl`): oral first-order absorption. Isoniazid, moxifloxacin and ethambutol are two-compartment. Rifampicin and pyrazinamide are one-compartment. Rifapentine is one-compartment with dose-dependent relative bioavailability and auto-induction of clearance (Eqs. S10–S12).
2. **Lesion penetration** (`src/pk/lesion_pk.jl`): free-drug lesion concentrations from plasma concentration × Kp × fu, per lesion compartment.
3. **Drug kill** (`src/bacterial_dynamics/drug_kill_rates.jl`): sigmoid Emax per drug and bacterial subpopulation. Kill rates of co-administered drugs are summed.
4. **Bacterial dynamics and immunity** (`scripts/02_…`, `src/bacterial_dynamics/immune_interaction.jl`): four-state ODE (replicating, non-replicating, intracellular, persister) with burden-dependent immune killing.
5. **Virtual population and relapse** (`scripts/07c_vpop_v9d_dormant_only.jl`): 10,000 virtual patients × 4 regimens. P_micro = 1 − exp(−p_escape · B_effective), where B_effective is the end-of-treatment dormant (NRP-2) population (Eq. S8). Each patient's dormant clearance is exp(−(k_immune_dorm·T + f_drug_dorm·I)), where I is that patient's persister kill integrated over the regimen phases (own clearance, EC50, macrophage Kp and missed doses). Patients are drawn from a maximin Latin hypercube plan (`07b_vpop_lhs_design.jl`) mapped through each marginal distribution. Calibration:
   - p_escape is set so that HRZE reproduces the clinical unfavourable-outcome rate (14.6%).
   - The two dormant-clearance parameters (k_immune_dorm, f_drug_dorm) are solved analytically, for the typical patient, from the HPMZ/HRZE and HPZ/HPMZ microbiological-relapse ratios of Chang et al. 2024, and written to `results/simulations/dormant_clearance_params.csv` for the downstream scripts.
   - The non-microbiological unfavourable-outcome rates are fixed inputs.
   - REMoxTB is not used in calibration; its relapse ratios versus control (Gillespie et al. 2014) are used for validation only.

Kill-rate parameter values and their sources (hollow-fibre derived or assumed) are in `data/parameters/kill_rate_params.csv`. PK parameters are in `pk_params.csv`, lesion penetration in `lesion_penetration.csv`, and MIC/MPC values in `mic_mpc_values.csv`.

## Requirements

- Julia 1.12 (the exact package versions are pinned in `Manifest.toml`)
- R ≥ 4.3 (tested with 4.6.1) with ggplot2, patchwork, scales, deSolve and xml2 (figures only)
- Graphviz `dot` on the PATH (Figure 1A only)
- No GPU is required. Scripts use Julia threads when available.

```bash
bash scripts/setup.sh          # instantiate Julia packages, install R packages
```

## Reproducing the results

```bash
bash scripts/run_all.sh        # all simulations, unit tests, then all figures
```

Or run steps individually from the repository root, e.g. `julia --project=. --threads=auto scripts/07c_vpop_v9d_dormant_only.jl`. Run order and dependencies:

| Step | Script | Produces (in `results/`) | Used in manuscript |
|---|---|---|---|
| 1 | `01_build_pk_models.jl` | `simulations/pk_profiles.csv`, `tables/pk_steady_state_summary.csv` | Table 1 |
| 2 | `02_calibrate_bacterial_dynamics.jl` | `simulations/bacterial_trajectory_*.csv` | Calibration gates, Fig. 2, Figs. S3–S5 |
| 3 | `06_run_lesion_pk_analysis.jl` | `simulations/lesion_pk_profiles.csv`, `tables/lesion_pk_summary.csv` | Lesion PK |
| 4 | `03_resistance_analysis.jl` | `simulations/msw_analysis.csv` | Table 3 |
| 5 | `03b_resistance_deep.jl` | `simulations/resistance_*.csv` | Fig. 7 |
| 6 | `04_synergy_analysis.jl`, `04b_synergy_pkpd.jl` | `simulations/synergy_*.csv`, `pkpd_indices.csv`, `composite_advantage.csv` | Fig. 3, Table S2 |
| 7a | `07b_vpop_lhs_design.jl` | `simulations/vpop_lhs_design.csv` (about 1 h single-threaded; built by `run_all.sh` if missing) | VPop design |
| 7b | `07c_vpop_v9d_dormant_only.jl` | `simulations/vpop_v9d_*.csv`, `vpop_patients.csv`, `dormant_clearance_params.csv`, `regimen_persister_exposure.csv` | Table 2, Fig. 6, Fig. S6 |
| 8 | `09_sensitivity_analysis.jl` | `simulations/morris_sensitivity.csv`, `sobol_first_order.csv` (S1 and ST with bootstrap CIs; GlobalSensitivity.jl), `hill_sensitivity_persister_oat.csv` | Sensitivity |
| 9 | `10_granuloma_spatial_pk.jl` | `simulations/granuloma_*.csv` | Fig. 4 |
| 10 | `11_metabolic_state_switching.jl` | `simulations/metabolic_*.csv` | Fig. 5 |
| 11 | `12_post_antibiotic_effect.jl` | `simulations/pae_*.csv` | Post-antibiotic effect |
| 12 | `08_full_comparison.jl` | `simulations/full_comparison.csv` | Composite comparison (needs steps 1–11) |
| 13 | `13_gate7_exposure_response.jl` | `simulations/gate7_*.csv` | Exposure–response |
| 14 | `14_vpop_confidence_intervals.jl` | `simulations/vpop_confidence_intervals.csv`, `vpop_comparison_cis.csv` | Table 2 CIs |
| 15 | `15_parametric_uncertainty.jl` | `simulations/parametric_*.csv` | Table S3 |
| 16 | `16_pk_2cpt_comparison.jl` | `simulations/pk_2cpt_comparison.csv` | Table S4 |
| 17 | `17_gate7_sensitivity.jl` | `simulations/gate7_*sensitivity*.csv`, `gate7_enhanced_iiv.csv`, `gate7_combined_best.csv` | Exposure–response sensitivity |
| 18 | `18_robustness_analyses.jl` | `simulations/*_sensitivity.csv`, `balanced_composite.csv`, `rpt_kmax_threshold.csv` | Table S5, robustness |
| 19 | `19_intracellular_robustness.jl` | `simulations/intracellular_*.csv` | Hollow-fibre comparison, intracellular potency grid |
| 20 | `20_msw_basis_sensitivity.sh` (+ `20b_summarize_msw_basis.jl`) | `simulations/msw_basis/*`, `tables/msw_basis_summary.csv` | Window analysis on total / free / hybrid concentration basis |
| 21 | `21_ode_global_sensitivity.jl` (run twice; second with `TBQSP_GSA_KILL=1`) | `simulations/ode_global_sensitivity_*.csv` | Full-model global sensitivity analysis |

All stochastic steps use fixed seeds. The VPop uses one random-number stream per patient, so results do not depend on the number of threads. No outputs are committed: `run_all.sh` creates `results/` and regenerates every table and figure. The window-analysis concentration basis can be overridden for any run with `TBQSP_MSW_BASIS=total|free|hybrid`.

### Figures (R, `analysis/`, written to `results/figures/`)

| Manuscript figure | Script | Output file |
|---|---|---|
| Fig. 1A | `sbml_model_diagram.R` (model in `models/`) | `qsp_model_diagram.*` |
| Fig. 1B | `pk_comparison.R` | `fig1_pk_comparison.*` |
| Fig. 2 | `bacterial_dynamics.R` | `fig2_bacterial_dynamics.*` |
| Fig. 3 | `synergy_heatmaps.R` | `fig3_synergy_pkpd.*` |
| Fig. 4 | `granuloma_spatial.R` | `fig5a_granuloma_spatial.*` |
| Fig. 5 | `metabolic_states.R` | `fig5b_metabolic_states.*` |
| Fig. 6 | `vpop_outcomes.R` | `fig6_vpop_outcomes.*` |
| Fig. 7 | `resistance_deep.R` | `fig2b_resistance_deep.*` |
| Figs. S1–S2 | `supplementary_pk_lesion.R` | `fig_s1_pk_profiles.*`, `fig_s2_lesion_penetration.*` |
| Figs. S3–S5 | `bacterial_dynamics.R` | `fig_s3_*`, `fig_s4_*`, `fig_s5_*` |
| Fig. S6 | `vpop_outcomes.R` | `fig_s6_vpop_distributions.*` |

`models/tb_qsp_hpmz_hrze.xml` is an SBML description of the model structure used for the Figure 1A diagram (`fig1a_from_sbml.R` cross-checks it against the Julia PK output).

## Tests

```bash
julia --project=. tests/runtests.jl
```

## Licence

MIT. See `LICENSE`.

## Citation

If you use this code, please cite the accompanying article (citation to be added on publication).
