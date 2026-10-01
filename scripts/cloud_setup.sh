#!/usr/bin/env bash
# One-time setup for a Linux cloud sandbox (CPU only). Safe to re-run.
set -e
cd "$(dirname "$0")/.."
if ! command -v julia >/dev/null; then
  curl -fsSL https://install.julialang.org | sh -s -- -y
  export PATH="$HOME/.juliaup/bin:$PATH"
fi
# CUDA is not needed in the cloud; instantiate everything else from the Manifest
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
if command -v Rscript >/dev/null; then
  Rscript -e 'for (p in c("tidyverse","ggplot2","readr")) if (!requireNamespace(p, quietly=TRUE)) install.packages(p, repos="https://cloud.r-project.org")'
fi
echo "Setup done. Julia threads: ${JULIA_NUM_THREADS:-auto}"
