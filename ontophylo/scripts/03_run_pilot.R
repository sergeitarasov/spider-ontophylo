# Technical pilot: one gap-free binary character from each dataset.
# This is not the final character selection or a dependency-aware full analysis.
if (!file.exists("ontophylo.Rproj")) setwd("ontophylo")
if (!dir.exists(".Rlibrary/ontophylo")) stop("Run scripts/00_setup.R in a fresh R session first.")
.libPaths(c(normalizePath(".Rlibrary"), .libPaths()))
library(ontophylo, lib.loc = ".Rlibrary")
required_exports <- c("fit_models", "paramo_stm", "read_stm", "branch_rates")
stopifnot(all(required_exports %in% getNamespaceExports("ontophylo")),
          normalizePath(find.package("ontophylo")) == normalizePath(".Rlibrary/ontophylo"))

# Keep the first trial small. A new run_name separates changed settings.
run_name <- "pilot_01"
models <- "ER"
root_p <- "maddfitz"
criterion <- "AICc"
nstarts <- 2L
n_stm <- 10L
workers <- 1L
seed <- 20261201L
resume <- TRUE
input_files <- c(silva_moreira = "data/processed/silva_moreira.rds",
                 savimatrix = "data/processed/savimatrix.rds")
pilot_characters <- c(silva_moreira = "CH002", savimatrix = "CH001")

for (dataset in names(input_files)) {
  prepared <- readRDS(input_files[dataset])
  # Refuse stale prepared data after a source or annotation edit.
  for (i in seq_len(nrow(prepared$input_manifest))) {
    stopifnot(prepared$input_manifest$sha256[i] == digest::digest(
      file = prepared$input_manifest$file[i], algo = "sha256"))
  }
  character_id <- unname(pilot_characters[dataset])
  character_info <- prepared$characters[prepared$characters$character_id == character_id, ]
  stopifnot(nrow(character_info) == 1, character_info$n_states == 2,
            character_info$gap == 0, ape::is.ultrametric(prepared$tree))
  data <- prepared$data[, character_id, drop = FALSE]
  outdir <- file.path("results/pilot", run_name, dataset)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  fitted <- ontophylo::fit_models(prepared$tree, data, models = models,
    root_p = root_p, criterion = criterion, nstarts = nstarts, workers = workers,
    seed = seed, outdir = file.path(outdir, "fits"), resume = resume,
    on_error = "stop", control = list(inapplicable = "error", constant = "error"))
  stopifnot(all(fitted$status$status == "ok"), all(fitted$status$reason == ""))
  saveRDS(fitted, file.path(outdir, "fitted-models.rds"))
  mapped <- ontophylo::paramo_stm(fitted, n_stm = n_stm, batch_size = 5L,
    workers = workers, seed = seed + 1L, outdir = file.path(outdir, "maps"),
    resume = resume, store = "both", on_error = "stop")
  stopifnot(all(mapped$status$status == "ok"), all(mapped$status$n_maps == n_stm))
  saveRDS(mapped, file.path(outdir, "mapped-characters.rds"))
  write.csv(fitted$status, file.path(outdir, "fit-status.csv"), row.names = FALSE)
  write.csv(mapped$status, file.path(outdir, "map-status.csv"), row.names = FALSE)
  write.csv(fitted$characters[[character_id]]$model_table,
            file.path(outdir, "model-comparison.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(outdir, "session-info.txt"))
  cat(dataset, character_id, ": pilot complete; inspect diagnostics before scaling.\n")
}
