# Open ontophylo.Rproj, or run Rscript ontophylo/run_prepare.R from the repository.
if (!file.exists("ontophylo.Rproj")) setwd("ontophylo")
source("scripts/01_prepare_inputs.R")
source("scripts/02_plot_inputs.R")
