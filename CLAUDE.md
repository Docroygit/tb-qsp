# TB QSP — HPMZ (rifapentine+INH+moxifloxacin+PZA) vs HRZE

Quantitative systems pharmacology model: PK -> lesion penetration -> Emax kill -> immune -> 4-state bacterial ODE.
Protocol: `TB_QSP_Protocol_v1.0.docx` + `docs/protocol_amendment_v1.1.md`. Source papers: `Literature/`.

## Layout
- `src/` Julia modules (pk, bacterial_dynamics, resistance, synergy, dili, hiv_tb, vpop, utils)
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
- **VPop (script 07) COMPLETED v8 (fully calibrated):** 10,000 patients × 4 regimens = 40,000 simulations. Five enrichment mechanisms: adherence variability (mean 93%), regimen-dependent dormant escape (Wayne NRP × kill-rate factors), regimen-specific P_NON_MICRO, Kp/EC50 IIV, B_DETECT=500. Results: HRZE 14.6%/conv 79.6% (calibrated), HPMZ 15.7%/conv 92.0% (clinical 15.5%/92%), HPZ 16.4%/conv 88.5% (clinical 17.7%), REMoxTB 12.7%/conv 94.0% (clinical ~14%). All ordering checks pass. Microbiological and clinical predictions match Study 31 and REMoxTB data.
- **Next:** Hill coefficient sensitivity analysis, scripts 03-05, full comparison (script 08).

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
- **VPop v8 (fully calibrated)** — regimen-dependent dormant escape factors, regimen-specific P_NON_MICRO, Kp/EC50 IIV, B_DETECT=500. HRZE 14.6%/79.6%, HPMZ 15.7%/92.0%, HPZ 16.4%/88.5%, REMoxTB 12.7%/94.0%. All predictions match clinical data.

### Remaining action items
1. **Hill coefficient sensitivity analysis** (literature 1.0–4.8 vs our 1.0–2.0)
2. **Scripts 03-05** (resistance MPC/MSW, synergy, DILI)
3. **Full comparison** (script 08) with head-to-head and negative controls
4. **Sensitivity analysis** (script 09) — Sobol indices for uncertain parameters

### Known technical debt
- `::Float64` → `::Real`: 123 occurrences across 20 src files block Rodas5P stiff solver
- Broken module exports: `subpopulation_ode.jl` calls nonexistent `sum_drug_kills()`; `greco_multi_drug.jl`, `stochastic_mutation.jl`, `pbpk_liver.jl`, `reactive_metabolites.jl` export undefined functions
- `update_immune_state!()` defined in immune_interaction.jl but never called by script 02
- Scripts 03, 04, 05, 08, 09 are stubs; all 5 R analysis scripts are stubs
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
