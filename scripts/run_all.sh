#!/usr/bin/env bash
# Reproduce every simulation output and figure, in dependency order.
# Usage (from the repository root):  bash scripts/run_all.sh
# Optional: JULIA_THREADS=8 bash scripts/run_all.sh
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p results/simulations results/tables results/figures

THREADS="${JULIA_THREADS:-auto}"
export JULIA_NUM_THREADS="$THREADS"
JL=(julia --project=. --threads="$THREADS")

"${JL[@]}" -e 'using Pkg; Pkg.instantiate()'

run_jl() {
  echo "=== scripts/$1.jl ${2:-} ==="
  local start; start=$(date +%s)
  "${JL[@]}" "scripts/$1.jl"
  echo "=== $1 done in $(( $(date +%s) - start )) s ==="
}

for s in 01_build_pk_models 02_calibrate_bacterial_dynamics 06_run_lesion_pk_analysis \
         03_resistance_analysis 03b_resistance_deep 04_synergy_analysis 04b_synergy_pkpd
do run_jl "$s"; done

# 10,000-patient maximin Latin hypercube plan (about 1 h single-threaded); built once.
[ -f results/simulations/vpop_lhs_design.csv ] || run_jl 07b_vpop_lhs_design

for s in 07c_vpop_v9d_dormant_only 09_sensitivity_analysis 10_granuloma_spatial_pk \
         11_metabolic_state_switching 12_post_antibiotic_effect 08_full_comparison \
         13_gate7_exposure_response 14_vpop_confidence_intervals 15_parametric_uncertainty \
         16_pk_2cpt_comparison 17_gate7_sensitivity 18_robustness_analyses \
         19_intracellular_robustness
do run_jl "$s"; done

# Window-analysis concentration basis (total / free / hybrid): re-runs 03 and 03b per basis
# and restores the main (total-basis) outputs at the end.
bash scripts/20_msw_basis_sensitivity.sh

# Global sensitivity analysis of the full ODE model: bacterial and immune parameters only,
# then together with all kill-rate parameters (10,000 samples each; set TBQSP_N_GSA to change).
run_jl 21_ode_global_sensitivity
TBQSP_GSA_KILL=1 run_jl 21_ode_global_sensitivity "(combined)"

"${JL[@]}" tests/runtests.jl

# Figures, in the order they appear in the article (Figures 1-7, then S1-S10).
for r in fig1a_model_schematic pk_comparison bacterial_dynamics resistance_deep synergy_heatmaps \
         granuloma_spatial metabolic_states vpop_outcomes supplementary_pk_lesion robustness_figures
do
  echo "=== analysis/$r.R ==="
  Rscript "analysis/$r.R"
done
echo "All done. Outputs are in results/."
