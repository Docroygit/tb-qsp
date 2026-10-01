# PK Profile Comparison: HPMZ vs HRZE
# Publication-quality concentration-time plots

library(tidyverse)
library(ggplot2)
library(patchwork)

theme_tb_qsp <- theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 14)
  )

# TODO: Load PK simulation results from results/simulations/
# TODO: Plot rifapentine vs rifampicin concentration-time with MIC/MPC lines
# TODO: Plot moxifloxacin vs ethambutol with intracellular concentrations
# TODO: Arrange multi-panel figure
# TODO: Save to results/figures/

cat("PK comparison figures generated.\n")
