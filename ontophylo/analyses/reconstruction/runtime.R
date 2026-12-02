# Project-local package on Roihu; the recorded dependency library is read only.
project_library <- "software/Rlib"
dependency_library <- Sys.getenv("SPIDER_DEPENDENCY_RLIB",
  unset = "/projappl/project_2004996/hymenoptera-node-pattern-bias/Rlib")
library_paths <- .libPaths()
if (dir.exists(dependency_library)) library_paths <- c(dependency_library, library_paths)
if (dir.exists(".Rlibrary")) library_paths <- c(normalizePath(".Rlibrary"), library_paths)
if (dir.exists(project_library)) library_paths <- c(normalizePath(project_library), library_paths)
.libPaths(library_paths)
library(ontophylo)
stopifnot(all(c("fit_models", "paramo_stm", "read_stm", "branch_rates",
                "branch_rate_pipeline", "phenomic_metrics") %in% getNamespaceExports("ontophylo")))
