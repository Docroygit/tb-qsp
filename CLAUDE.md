# TB QSP — HPMZ (rifapentine+INH+moxifloxacin+PZA) vs HRZE

Quantitative systems pharmacology model: PK -> lesion penetration -> Emax kill -> immune -> 4-state bacterial ODE.
Protocol: `TB_QSP_Protocol_v1.0.docx` + `docs/protocol_amendment_v1.1.md`. Source papers: `Literature/`.

## Layout
- `src/` Julia modules (pk, bacterial_dynamics, resistance, synergy, dili, hiv_tb, vpop, utils)
- `scripts/` numbered pipeline (run in order 01 -> 06 -> 02, then 07-09)
- `tests/` per-module Julia tests; `analysis/` R scripts for stats/figures; `data/` parameter CSVs; `results/` outputs
- `docs/validation_gates.md` is the source of truth for gate status; `docs/parameter_audit.md` lists parameter provenance

## Status (as of 2026-09-30)
- Gates 1-3 PASSED (PK half-lives/AUC; EBA 0-2d = 0.282, 2-14d = 0.240 log10/day; HRZE sputum conversion wk 6.6, no relapse at 12 mo).
- Coupled solver works with Tsit5 (Rodas5P fails: `::Float64` annotations in immune_kill_rate block autodiff; same in immune_interaction.jl / drug_kill_rates.jl — would need `::Real`).
- **Next: Gate 4** — HPMZ prediction. Build RPT+INH+MOX+PZA concentration function (17 wk), run the SAME bacterial ODE with NO refitting, check week-8 conversion and 4-month unfavorable rate.
- Pending: kill_rate_params.csv still "estimated" — source from Gumbo 2004/2023. Gate 3 is a single patient; population rates need vpop (script 07).

## Rules
- Gates are sequential; HPMZ is a pure prediction — never refit HRZE-calibrated parameters.
- Julia for ODE/simulation, R for stats/figures, Python for ML. Use GPU ensembles (DiffEqGPU) when >100 parameter sets and a GPU exists; on CPU-only cloud use `Threads.@threads`.
- Print device/thread confirmation at script start, show progress for long runs, save intermediate results.
- Cloud sandbox is Linux/CPU: run `bash scripts/cloud_setup.sh` first. Do not hardcode Windows paths.
