# TB QSP: HPMZ vs HRZE for Drug-Sensitive Tuberculosis

A quantitative systems pharmacology (QSP) model comparing a novel 4-month regimen (HPMZ: rifapentine + isoniazid + moxifloxacin + pyrazinamide) against the standard 6-month regimen (HRZE: rifampicin + isoniazid + pyrazinamide + ethambutol) for drug-sensitive pulmonary TB.

## Model overview

The model links pharmacokinetics to bactericidal activity through four coupled modules:

1. **Pharmacokinetics** — One/two-compartment oral PK for each drug, including RPT dose-dependent bioavailability and auto-induction
2. **Lesion penetration** — Tissue-to-plasma partitioning (Kp) across cellular, caseum, cavity wall, and fibrotic compartments
3. **Drug kill** — Sigmoid Emax model with 24 drug-subpopulation parameter sets (4 drugs x 4 bacterial states x site-specific concentrations)
4. **Bacterial dynamics** — Four-state ODE: replicating (B_r), non-replicating (B_nr), intracellular (B_i), and persister (B_p) with immune-mediated clearance

Additional modules cover resistance emergence (MPC/MSW + stochastic branching process), combination synergy (Bliss/Chou-Talalay/Greco), granuloma spatial PK, metabolic state-switching (Wayne NRP), post-antibiotic effect, and exposure-response analysis.

## Project structure

```
src/                          Julia source modules
  pk/                         PK models (popPK, lesion penetration)
  bacterial_dynamics/         Four-state ODE, drug kill rates, immune interaction
  resistance/                 MPC/MSW analysis, stochastic mutation
  synergy/                    Bliss independence, Chou-Talalay, Greco multi-drug
  vpop/                       Virtual population (LHS sampling, plausibility filter, GPU ensemble)
  utils/                      Sensitivity analysis, visualization helpers

scripts/                      Numbered pipeline scripts (Julia)
  cloud_setup.sh              Environment setup for Linux/cloud
  01_build_pk_models.jl       PK model construction and validation
  02_calibrate_bacterial_dynamics.jl  HRZE calibration (Gates 1-3)
  03_resistance_analysis.jl   MPC/MSW resistance analysis
  03b_resistance_deep.jl      EBA-based stochastic resistance emergence
  04_synergy_analysis.jl      Bliss/Chou-Talalay synergy
  04b_synergy_pkpd.jl         PK-PD extensions (drug contribution, dispensability)
  06_run_lesion_pk_analysis.jl  Lesion penetration across compartments
  07c_vpop_v9d_dormant_only.jl  Virtual population (10,000 patients x 4 regimens)
  08_full_comparison.jl       Head-to-head comparison across all modules
  09_sensitivity_analysis.jl  Hill OAT, Morris screening, Sobol indices
  10_granuloma_spatial_pk.jl  Granuloma compartment spatial PK
  11_metabolic_state_switching.jl  Wayne NRP dormancy model
  12_post_antibiotic_effect.jl  PAE/SME optimization
  13_gate7_exposure_response.jl  AUC-outcome exposure-response
  14_vpop_confidence_intervals.jl  CIs from VPop distributions
  15_parametric_uncertainty.jl  500-sample LHS uncertainty quantification
  16_pk_2cpt_comparison.jl    1-cpt vs 2-cpt PK defense
  17_gate7_sensitivity.jl     Gate 7 f_drug_dorm sensitivity
  18_robustness_analyses.jl   Multi-dimensional robustness checks

tests/                        Unit tests (Julia)
analysis/                     Publication figure scripts (R)
data/
  parameters/                 Model parameters (kill rates, PK, MIC/MPC, Kp)
  clinical/                   Clinical reference data (Study 31, demographics)
results/
  simulations/                Simulation output CSVs
  tables/                     Summary tables
docs/                         Validation gates, parameter audit, protocol amendment
```

## Prerequisites

- **Julia 1.10+** with packages listed in `Project.toml`
- **R 4.3+** with ggplot2, dplyr, patchwork, scales (for figure generation)
- Linux/macOS recommended; tested on Ubuntu 22.04

## Getting started

```bash
# 1. Environment setup (Linux/cloud)
bash scripts/cloud_setup.sh

# 2. Install Julia dependencies
julia --project=. -e 'using Pkg; Pkg.instantiate()'

# 3. Run the pipeline
julia --project=. scripts/01_build_pk_models.jl
julia --project=. scripts/02_calibrate_bacterial_dynamics.jl
julia --project=. scripts/06_run_lesion_pk_analysis.jl
# ... continue with scripts 03, 04, 07c, 08-18 in order
```

## Validation gates

The model is validated through sequential gates (see `docs/validation_gates.md`):

| Gate | Description | Status |
|------|-------------|--------|
| 1 | PK half-lives and AUC | PASS |
| 2 | Early bactericidal activity (EBA) | PASS |
| 3 | HRZE sputum conversion and relapse | PASS |
| 4 | HPMZ forward prediction (no refitting) | PASS |
| 5-6 | Negative controls (HPZ, REMoxTB) | PARTIAL |
| 7 | Exposure-response (AUC vs outcome) | PARTIAL |

## Key results

- HPMZ achieves sputum conversion at week 3.5 vs HRZE week 6.6
- Intracellular kill rate: HPMZ 0.72/day vs HRZE 0.36/day
- At month 4: HPMZ persister burden 1 CFU vs HRZE 2,578 CFU
- VPop relapse: HPMZ 15.4% vs HRZE 14.6% (non-inferior), with HPMZ conversion rate 92.0% vs 79.6%
- Resistance emergence: HPMZ P(any) = 1.9% vs HRZE 6.2%

## License

This project is for research purposes.
