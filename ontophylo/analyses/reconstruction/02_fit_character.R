# One independent-character fit job. Run from the ontophylo project root.
# Usage: Rscript analyses/reconstruction/02_fit_character.R savimatrix CH003
source("analyses/reconstruction/runtime.R")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply dataset and character_id.")
dataset <- args[1]
character_id <- args[2]
stopifnot(dataset %in% c("savimatrix", "silva_moreira"),
          grepl("^CH[0-9]{3}$", character_id))

run_dir <- file.path("results/reconstruction", dataset)
input_file <- file.path(run_dir, "inputs.rds")
inputs <- readRDS(input_file)
settings <- inputs$settings
stopifnot(all(c("tree", "data", "characters", "settings") %in% names(inputs)),
          identical(inputs$dataset, dataset),
          all(c("character_id", "n_states", "group") %in% names(inputs$characters)),
          length(settings$models) == 3L, setequal(settings$models, c("ER", "SYM", "ARD")),
          identical(settings$root_p, "maddfitz"), identical(settings$criterion, "AICc"),
          !anyDuplicated(inputs$characters$character_id),
          character_id %in% colnames(inputs$data),
          identical(rownames(inputs$data), inputs$tree$tip.label))
annotation <- inputs$characters[inputs$characters$character_id == character_id, , drop = FALSE]
stopifnot(nrow(annotation) == 1L, annotation$n_states > 1L)
data <- inputs$data[, character_id, drop = FALSE]

# A pending protocol permits only the explicitly selected gap-free pilot.
# The full run requires the approved independent-character baseline.
pilot_ids <- c("CH003", "CH191", "CH201", "CH260")
if (identical(settings$coding_mode, "pending")) {
  stopifnot(character_id %in% pilot_ids, !any(data == "-"))
} else if (!identical(settings$coding_mode, "independent_missing")) {
  stop("Unapproved coding_mode: ", settings$coding_mode)
}
control <- list(inapplicable = "missing", constant = "error", keep_fits = TRUE)
# This signature excludes coding_mode and n_stm: an unchanged gap-free pilot
# fit can be reused after baseline approval or a change in the map count.
fit_signature <- digest::digest(list(tree = inputs$tree, data = data,
  models = settings$models, root_p = settings$root_p, criterion = settings$criterion,
  nstarts = settings$nstarts, seed = settings$seed, control = control), algo = "sha256")
output_dir <- file.path(run_dir, "fits", character_id)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
started <- Sys.time()
# Retain inference checkpoints, but never let a killed or failed new attempt
# leave an earlier aggregate fit looking like the current completed result.
for (name in c("fit.rds", "model-comparison.csv")) {
  old_output <- file.path(output_dir, name)
  if (file.exists(old_output)) unlink(old_output)
}
write.csv(data.frame(dataset = dataset, character_id = character_id, status = "running",
                    started_utc = format(started, tz = "UTC", usetz = TRUE)),
          file.path(output_dir, "status.csv"), row.names = FALSE)
fitted <- tryCatch(ontophylo::fit_models(inputs$tree, data,
  models = settings$models, root_p = settings$root_p, criterion = settings$criterion,
  nstarts = settings$nstarts, ancestral = "none", workers = 1L, seed = settings$seed,
  outdir = file.path(output_dir, "checkpoints"), resume = TRUE,
  on_error = "continue", control = control), error = function(e) e)
finished <- Sys.time()
elapsed_seconds <- as.numeric(difftime(finished, started, units = "secs"))

if (inherits(fitted, "error")) {
  status <- data.frame(dataset = dataset, character_id = character_id,
    status = "fatal_error", reason = conditionMessage(fitted),
    elapsed_seconds = elapsed_seconds,
    started_utc = format(started, tz = "UTC", usetz = TRUE),
    finished_utc = format(finished, tz = "UTC", usetz = TRUE))
  write.csv(status, file.path(output_dir, "status.csv"), row.names = FALSE)
  stop(conditionMessage(fitted))
}
stopifnot(inherits(fitted, "ontophylo_fit"),
          identical(names(fitted$characters), character_id))
result <- fitted$characters[[character_id]]
fitted$pipeline <- list(dataset = dataset, character_id = character_id,
  fit_signature = fit_signature, input_sha256 = digest::digest(file = input_file, algo = "sha256"),
  coding_mode = settings$coding_mode, elapsed_seconds = elapsed_seconds,
  started_utc = format(started, tz = "UTC", usetz = TRUE),
  finished_utc = format(finished, tz = "UTC", usetz = TRUE))
temporary_file <- tempfile(".fit-", tmpdir = output_dir)
saveRDS(fitted, temporary_file)
stopifnot(file.rename(temporary_file, file.path(output_dir, "fit.rds")))
if (!is.null(result$model_table)) {
  write.csv(result$model_table, file.path(output_dir, "model-comparison.csv"), row.names = FALSE)
}
selected_model <- if (is.null(result$selected_model)) NA_character_ else result$selected_model
convergence <- if (is.null(result$diagnostics$convergence)) NA_character_ else result$diagnostics$convergence
boundary <- if (is.null(result$diagnostics$boundary)) NA else result$diagnostics$boundary
status <- data.frame(dataset = dataset, character_id = character_id,
  status = result$status, reason = result$reason, selected_model = selected_model,
  convergence = convergence, boundary = boundary, elapsed_seconds = elapsed_seconds,
  started_utc = fitted$pipeline$started_utc, finished_utc = fitted$pipeline$finished_utc,
  fit_signature = fit_signature)
write.csv(status, file.path(output_dir, "status.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "session-info.txt"))
if (result$status != "ok") stop("Fit failed for ", character_id, ": ", result$reason)
cat(dataset, character_id, ": fit saved; collector will assess every candidate and Q-rate QC.\n")
