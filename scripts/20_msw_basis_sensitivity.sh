#!/usr/bin/env bash
# Window-analysis concentration-basis sensitivity (free / total / hybrid).
#   free   - C_total x fu for every drug
#   total  - total plasma concentration for every drug (main analysis)
#   hybrid - free for highly protein-bound drugs (fu <= 0.20: rifampicin, rifapentine), total for the rest
# Runs scripts 03 and 03b under each basis, keeps their outputs in results/simulations/msw_basis/,
# writes the summary table results/tables/msw_basis_summary.csv, then re-runs 03 and 03b on the
# file setting so the main results are left in place.
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=results/simulations/msw_basis
mkdir -p "$OUT" results/tables
echo "Julia threads: ${JULIA_NUM_THREADS:-auto}"
for b in free total hybrid; do
  for s in 03_resistance_analysis 03b_resistance_deep; do
    echo "[$b] $s"
    TBQSP_MSW_BASIS=$b julia --project=. --threads=auto "scripts/$s.jl" > "$OUT/${b}_$s.log" 2>&1
  done
  for f in msw_analysis resistance_profiles resistance_tax; do
    cp "results/simulations/$f.csv" "$OUT/${b}_$f.csv"
  done
done
julia --project=. scripts/20b_summarize_msw_basis.jl
echo "[main] restoring file-setting results"
julia --project=. --threads=auto scripts/03_resistance_analysis.jl > /dev/null 2>&1
julia --project=. --threads=auto scripts/03b_resistance_deep.jl > /dev/null 2>&1
echo "Done: results/tables/msw_basis_summary.csv"
