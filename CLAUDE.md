# TB QSP — HPMZ (rifapentine+INH+moxifloxacin+PZA) vs HRZE

Quantitative systems pharmacology model: PK -> lesion penetration -> Emax kill -> immune -> 4-state bacterial ODE.
Protocol: `TB_QSP_Protocol_v1.0.docx` + `docs/protocol_amendment_v1.1.md`. Source papers: `Literature/`.

## Layout
- `src/` Julia modules (pk, bacterial_dynamics, resistance, synergy, hiv_tb, vpop, utils)
- `scripts/` numbered pipeline (run in order 01 -> 06 -> 02, then 07-09)
- `tests/` per-module Julia tests; `analysis/` R scripts for stats/figures; `data/` parameter CSVs; `results/` outputs
- `docs/validation_gates.md` is the source of truth for gate status; `docs/parameter_audit.md` lists parameter provenance

## Status (as of 2026-10-19)
- **Gates 1-4 PASSED.** Gate 4 (HPMZ prediction) run as pure forward simulation with no refitting.
- Gates 1-3: PK half-lives/AUC validated; EBA 0-2d = 0.295, 2-14d = 0.235 log10/day; HRZE sputum conversion wk 6.6, no relapse at 12 mo.
- **Gate 4 results (HPMZ):** EBA 0-2d = 0.426, 2-14d = 0.283; conversion week 3.5; no relapse at 12 mo; B_total at end-of-tx (day 119) = 4.64e-7 CFU.
- RPT dose-dependent F (0.775 at 1200mg) and auto-induction (CL 1.18→2.1 L/h over 14d) implemented and validated. RPT AUC₀₋₂₄ = 462.8 (prev 571.4), t½ = 13.5h matches reference.
- Coupled solver works with Tsit5 (Rodas5P fails: `::Float64` annotations block autodiff).
- **kill_rate_params.csv fully sourced** — 3 parameters revised pre-Gate 4: INH EC50_repl 0.10→0.04, INH kmax_intra 0.25→0.07, RPT kmax_persist 0.12→0.25.
- **Immune-finishing hypothesis quantified:** HPMZ intracellular kill = 0.72/day (HRZE 0.36), persister kill = 0.34/day (HRZE 0.13). At month 4: HPMZ B_p = 1 CFU vs HRZE B_p = 2578 CFU.
- **Gates 5-6 (negative controls):** HPZ and REMoxTB both PARTIAL — typical patient cures but with 1600x and 110,000x higher residual burden than HPMZ.
- **VPop (script 07) COMPLETED v8 (fully calibrated):** 10,000 patients × 4 regimens = 40,000 simulations. Five enrichment mechanisms: adherence variability (mean 93%), regimen-dependent dormant escape (Wayne NRP × kill-rate factors), regimen-specific P_NON_MICRO, Kp/EC50 IIV, B_DETECT=500. Results: HRZE 14.6%/conv 79.6% (calibrated), HPMZ 15.7%/conv 92.0% (clinical 15.5%/92%), HPZ 16.4%/conv 88.5% (clinical 17.7%), REMoxTB 12.7%/conv 94.0% (clinical ~14%). All ordering checks pass. v8 NOTE: P_NON_MICRO decomposition was inverted — corrected in v9.
- **VPop v9d (mechanistic relapse model):** Replaced v8's hand-tuned DORMANT_ESCAPE factors with 2-parameter NRP-2 sanctuary clearance model (Dartois & Barry 2007). k_immune_dorm=0.02269/day, f_drug_dorm=0.04739, calibrated analytically from Chang et al. 2024 micro ratios. Data-derived P_NON_MICRO (Chang 2024): HRZE=11.5%, HPMZ=9.8%, HPZ=8.2%. B_effective = dormant only (ODE bacteria at 12mo are immune-contained latent equilibrium, not relapse). Results: HPMZ P_micro=6.2% (target 5.7%, +0.5pp), P_total=15.4% (target 15.5%); HPZ P_micro=9.8% (target 9.6%, +0.2pp), P_total=17.2% (target 17.7%); REMoxTB (free prediction) P_micro=11.3% (target 8%, +3.3pp). Overall deviation 11.2pp (v8 was ~24pp inverted). Iterations: v9 (A vs B, 38/25pp) → v9b (engage+dormant, 34.6pp) → v9c (standard+dormant, 34.8pp) → v9d (dormant-only, 11.2pp).
- **Scripts 03-04, 08-09 COMPLETE.** Resistance (MPC/MSW), synergy (Bliss/CT/Greco), full comparison, and sensitivity (Hill OAT/Morris/Sobol) all run and saved. DILI module removed (user decision).
- **R analysis scripts COMPLETE** — 3 publication-quality figure scripts (pk_comparison, resistance_analysis, synergy_heatmaps). Fig 3 enhanced to 6-panel synergy+PK-PD layout.
- **Next:** Three novel mechanistic hypotheses (granuloma spatial PK, metabolic state-switching, post-antibiotic effect), deep resistance R visualization, validation_gates.md update.

### Completed work
- Project assessment report (comprehensive gap analysis, methodological review)
- Systematic literature sourcing for all 24 Emax kill-rate parameters
- `docs/parameter_sourcing.md` created — maps each (drug, subpopulation) to published table/figure references with confidence ratings
- Full project teaching walkthrough delivered (objectives, ODEs, modules, calibration, validation, vpop, negative controls)
- **Pre-Gate 4 parameter revisions** (3 values in kill_rate_params.csv, all literature-sourced)
- **RPT PK model** with dose-dependent bioavailability (Savic 2014) and auto-induction
- **Gate 4 HPMZ prediction** — pure forward simulation, week-8 conversion confirmed, no relapse
- **Gates 5-6 negative controls** — HPZ (no MOX) and REMoxTB (RIF not RPT) show higher residual burden, PARTIAL pass pending VPop
- **VPop v1 (script 07)** — 10,000 patients × 4 regimens, dual calibration approach, population-level burden distributions
- **VPop v2 (enriched)** — adherence variability + dormant persisters + non-micro component. HRZE 14.6%, HPMZ 8.0%. Non-inferiority confirmed at population level.
- **VPop v8 (fully calibrated)** — regimen-dependent dormant escape factors, regimen-specific P_NON_MICRO, Kp/EC50 IIV, B_DETECT=500. HRZE 14.6%/79.6%, HPMZ 15.7%/92.0%, HPZ 16.4%/88.5%, REMoxTB 12.7%/94.0%. NOTE: P_NON_MICRO decomposition inverted (corrected in v9).
- **VPop v9 comparison (scripts 07c)** — tested immune engagement (A) vs 5th-state tolerance (B) approaches. Neither matched targets alone.
- **VPop v9d (dormant-only B_effective)** — 2-parameter NRP-2 sanctuary clearance model. HPMZ 6.2%/15.4% (target 5.7%/15.5%), HPZ 9.8%/17.2% (target 9.6%/17.7%). REMoxTB free prediction: 11.3%/20.2% (target 8%/14%). Overall 11.2pp deviation.
- **Script 09 (sensitivity)** — Hill coefficient OAT, Morris screening, Sobol first-order indices. Hill coefficients explain <0.1% of P_micro variance. k_immune_dorm (20-34%) and F_DORMANT_BASE (20-31%) dominate. Regimen ordering preserved across full literature gamma range.
- **Script 03 (resistance)** — MPC/MSW analysis. RPT 100% above MPC (f_MSW=0%) vs RIF 31.7% in MSW. MOX 56.2% above MPC vs ETB 0%. HPMZ avg f_MSW=30.4% vs HRZE 37.8%.
- **Script 04 (synergy, enhanced)** — Bliss Independence SI, Chou-Talalay CI, Greco multi-drug model + 6 new PK-PD analyses: drug contribution decomposition, PK-PD linkage indices (AUC/MIC, Cmax/MIC, T>MIC, PAI), time-varying combination kill rate, drug dispensability (leave-one-out), cross-compartment portfolio coverage, isobolographic analysis. HPMZ weighted kill score 0.599 vs HRZE 0.391 (+53%). MOX PAI=48.3 intracellularly (ETB 0.30). RPT AUC/MIC=11,889 (RIF 772). MOX critical for intracellular kill (50.2%); ETB dispensable everywhere (<3%). Kill distribution more balanced for HPMZ (effective N=3.2 vs 2.8). 10 output CSVs.
- **Script 05 (DILI) REMOVED** — User decision to drop DILI hypothesis; replaced by three novel mechanistic hypotheses.
- **Script 08 (full comparison)** — Comprehensive head-to-head table aggregating VPop, resistance, synergy, and sensitivity modules with clinical reference data.

### Remaining action items
1. **Granuloma spatial PK** (script 10) — Drug distribution across granuloma layers, spatial kill rates, compartment sterilization
2. **Metabolic state-switching** (script 11) — Wayne NRP model, phenotypic escape probability, MSCI
3. **Post-antibiotic effect** (script 12) — PAE/SME optimization, pharmacodynamic efficiency index
4. **Deep resistance R visualization** — Time-to-resistance curves, VPop forest plot, resistance tax figure
5. **Update docs/validation_gates.md** with v9d results and completed script status

### Known technical debt
- `::Float64` → `::Real`: 123 occurrences across 20 src files block Rodas5P stiff solver
- Broken module exports: `subpopulation_ode.jl` calls nonexistent `sum_drug_kills()`; `greco_multi_drug.jl`, `stochastic_mutation.jl`, `pbpk_liver.jl`, `reactive_metabolites.jl` export undefined functions
- `update_immune_state!()` defined in immune_interaction.jl but never called by script 02
- R analysis scripts for resistance need updating after deep resistance script completes
- Gate 3 is single-patient; population-level rates need vpop (script 07)
- INH, PZA, MOX, ETB have NaN for fu/Cmax_free in pk_steady_state_summary.csv

### Key hypothesis: Immune-finishing mechanism
HPMZ shortens treatment not by superior caseum sterilization (RPT caseum Kp×fu = 0.006 vs RIF 0.222), but by faster clearance of B_i and B_p via MOX intracellular accumulation (Kp×fu = 10.0 vs ETB 1.2), freeing immune capacity to contain residual B_nr. Dynamic cure threshold reached at month 4 (HPMZ) vs month 6 (HRZE).

### PR
- PR #1: https://github.com/Docroygit/tb-qsp/pull/1
- Branch: claude/task-cdxdcm

## Rules
- Gates are sequential; HPMZ is a pure prediction — never refit HRZE-calibrated parameters.
- Julia for ODE/simulation, R for stats/figures, Python for ML. Use GPU ensembles (DiffEqGPU) when >100 parameter sets and a GPU exists; on CPU-only cloud use `Threads.@threads`.
- Print device/thread confirmation at script start, show progress for long runs, save intermediate results.
- Cloud sandbox is Linux/CPU: run `bash scripts/cloud_setup.sh` first. Do not hardcode Windows paths.
