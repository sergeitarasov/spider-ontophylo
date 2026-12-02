# Run locally to stage validated inputs; all inference runs on Roihu.
if (!file.exists("ontophylo.Rproj")) setwd("ontophylo")
arguments <- commandArgs(trailingOnly = TRUE)
dataset <- if (length(arguments)) arguments[1] else "savimatrix"
stopifnot(dataset %in% c("savimatrix", "silva_moreira"))
input_file <- if (dataset == "savimatrix") "data/processed/savimatrix.rds" else "data/processed/silva_moreira.rds"
prepared <- readRDS(input_file)
for (i in seq_len(nrow(prepared$input_manifest))) {
  stopifnot(prepared$input_manifest$sha256[i] == digest::digest(
    file = prepared$input_manifest$file[i], algo = "sha256"))
}
stopifnot(identical(rownames(prepared$data), prepared$tree$tip.label),
          ape::is.ultrametric(prepared$tree), all(prepared$tree$edge.length > 1e-5))
prepared$characters$included_for_fitting <- prepared$characters$n_states >= 2L
prepared$characters$exclusion_reason <- ""
prepared$characters$exclusion_reason[prepared$characters$n_states == 0L] <- "no_scored_states"
prepared$characters$exclusion_reason[prepared$characters$n_states == 1L] <- "one_observed_state"
prepared$settings <- list(
  models = c("ER", "SYM", "ARD"), root_p = "maddfitz", criterion = "AICc",
  nstarts = 0L, n_stm = 1000L, seed = if (dataset == "savimatrix") 20261201L else 20261202L,
  coding_mode = "independent_missing",
  coding_authorization = "User explicitly requested independent treatment of every character on 2026-12-01",
  package_commit = "d1e6e05108cc243f0b8d317edc2fc2328fcde9f9",
  primary_groups = "supplied", time_unit = "source units; calibration unit unconfirmed")
prepared$pilot_ids <- if (dataset == "savimatrix") c("CH003", "CH191", "CH201", "CH260") else character()
prepared$group_levels <- unique(prepared$characters$group)
outdir <- file.path("results/reconstruction", dataset)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
staged_file <- file.path(outdir, "inputs.rds")
if (file.exists(staged_file)) {
  previous <- readRDS(staged_file)
  # Keep the frozen input hash when only explanatory authorization text changed.
  scientific_settings <- setdiff(names(prepared$settings), "coding_authorization")
  matching <- identical(previous$tree, prepared$tree) &&
    identical(previous$data, prepared$data) &&
    identical(previous$characters, prepared$characters) &&
    identical(previous$input_manifest, prepared$input_manifest) &&
    identical(previous$settings[scientific_settings], prepared$settings[scientific_settings])
  if (!matching) stop("Existing staged analysis differs; preserve it and create a separately named analysis before changing inputs.")
  prepared <- previous
} else {
  saveRDS(prepared, staged_file)
}
write.csv(prepared$characters, file.path(outdir, "character-manifest.csv"), row.names = FALSE)
jobs <- prepared$characters[prepared$characters$included_for_fitting,
                           c("character_id", "group", "n_states", "missing", "gap")]
jobs$job_index <- seq_len(nrow(jobs))
write.csv(jobs, file.path(outdir, "fit-jobs.csv"), row.names = FALSE)
if (dataset == "savimatrix") {
  pilot <- jobs[match(prepared$pilot_ids, jobs$character_id), ]
  stopifnot(!anyNA(pilot$character_id), all(pilot$gap == 0L))
  pilot$job_index <- seq_len(nrow(pilot))
  write.csv(pilot, file.path(outdir, "pilot-jobs.csv"), row.names = FALSE)
}
cat(dataset, ": staged", nrow(jobs), "variable characters; original cells retained.\n")
