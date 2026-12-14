#!/usr/bin/env bash
# One-time environment setup. Safe to re-run.
set -euo pipefail
cd "$(dirname "$0")/.."
if ! command -v julia >/dev/null; then
  echo "Julia not found. Install Julia 1.12 (https://julialang.org/downloads/ or juliaup) and re-run." >&2
  exit 1
fi
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
if command -v Rscript >/dev/null; then
  Rscript -e 'for (p in c("ggplot2","patchwork","scales","deSolve","xml2")) if (!requireNamespace(p, quietly=TRUE)) install.packages(p, repos="https://cloud.r-project.org")'
else
  echo "Rscript not found: figures (analysis/*.R) need R >= 4.3." >&2
fi
echo "Setup done."
