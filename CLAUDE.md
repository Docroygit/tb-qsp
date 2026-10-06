# TB QSP — HPMZ (rifapentine+INH+moxifloxacin+PZA) vs HRZE

Quantitative systems pharmacology model: PK -> lesion penetration -> Emax kill -> immune -> 4-state bacterial ODE.
Protocol: `TB_QSP_Protocol_v1.0.docx` + `docs/protocol_amendment_v1.1.md`. Source papers: `Literature/`.

## Layout
- `src/` Julia modules (pk, bacterial_dynamics, resistance, synergy, dili, hiv_tb, vpop, utils)
- `scripts/` numbered pipeline (run in order 01 -> 06 -> 02, then 07-09)
- `tests/` per-module Julia tests; `analysis/` R scripts for stats/figures; `data/` parameter CSVs; `results/` outputs
- `docs/validation_gates.md` is the source of truth for gate status; `docs/parameter_audit.md` lists parameter provenance

## Status (as of 2026-10-06)
- Gates 1-3 PASSED (PK half-lives/AUC; EBA 0-2d = 0.282, 2-14d = 0.240 log10/day; HRZE sputum conversion wk 6.6, no relapse at 12 mo).
- Coupled solver works with Tsit5 (Rodas5P fails: `::Float64` annotations in immune_kill_rate block autodiff; same in immune_interaction.jl / drug_kill_rates.jl — would need `::Real`).
- **kill_rate_params.csv fully sourced** — all 24 drug×subpopulation Emax parameters traced to specific published references (HFS-TB, casMBC90, MALDI). See `docs/parameter_sourcing.md` for provenance map and confidence ratings.
- **Next: Gate 4** — HPMZ prediction. Build RPT+INH+MOX+PZA concentration function (17 wk), run the SAME bacterial ODE with NO refitting, check week-8 conversion and 4-month unfavorable rate.

### Completed work
- Project assessment report (comprehensive gap analysis, methodological review)
- Systematic literature sourcing for all 24 Emax kill-rate parameters
- `docs/parameter_sourcing.md` created — maps each (drug, subpopulation) to published table/figure references with confidence ratings (WELL-SOURCED: 4, WELL-JUSTIFIED: 5, PARTIALLY SOURCED: 7, ESTIMATED BUT DEFENSIBLE: 4, NEEDS REVISION: 4)
- Full project teaching walkthrough delivered (objectives, ODEs, modules, calibration, validation, vpop, negative controls)

### Pre-Gate 4 action items (in priority order)
1. **Parameter revisions needed before Gate 4:**
   - RPT persister kmax: 0.12 → 0.20–0.30 (Sarathy 2018: RPT casMBC90 4× lower than RIF)
   - INH intracellular kmax: 0.25 → 0.05–0.10 (Jayaram 2004: <0.07/day in macrophages)
   - INH replicating EC50: 0.10 → 0.03–0.05 (3–10× above in vitro MIC)
   - Hill coefficient sensitivity analysis (literature 1.0–4.8 vs our 1.0–2.0)
2. **Implement RPT dose-dependent bioavailability** (F decreases 2.5% per 100mg above 300mg; Savic 2014 — in pk_params.csv but NOT in code)
3. **Implement RPT auto-induction** (CL 1.18→2.1 L/h over 14 days — in CSV but NOT in code)
4. **Build HPMZ concentration function** in script 02 (swap RIF→RPT, ETB→MOX, 17-week duration)
5. **Run Gate 4 prediction** — no parameter refitting allowed

### Known technical debt
- `::Float64` → `::Real`: 123 occurrences across 20 src files block Rodas5P stiff solver
- Broken module exports: `subpopulation_ode.jl` calls nonexistent `sum_drug_kills()`; `greco_multi_drug.jl`, `stochastic_mutation.jl`, `pbpk_liver.jl`, `reactive_metabolites.jl` export undefined functions
- `update_immune_state!()` defined in immune_interaction.jl but never called by script 02
- Scripts 03, 04, 05, 07, 08, 09 are stubs; all 5 R analysis scripts are stubs
- Gate 3 is single-patient; population-level rates need vpop (script 07)
- RPT AUC₀₋₂₄ overestimated (571.4 vs ref 350–500) because dose-dependent F not implemented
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
