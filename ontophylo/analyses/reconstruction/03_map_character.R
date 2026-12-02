source("analyses/reconstruction/runtime.R")
arguments <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arguments) >= 2L)
dataset <- arguments[1]
character_id <- arguments[2]
pilot <- length(arguments) >= 3L && arguments[3] == "pilot"
stopifnot(dataset %in% c("savimatrix", "silva_moreira"), grepl("^CH[0-9]{3}$", character_id))
root <- file.path("results/reconstruction", dataset)
inputs <- readRDS(file.path(root, "inputs.rds"))
if (pilot) {
  stopifnot(character_id %in% inputs$pilot_ids)
} else {
  map_jobs <- read.csv(file.path(root, "map-jobs.csv"))
  stopifnot(character_id %in% map_jobs$character_id)
}
fitted <- readRDS(file.path(root, "fits", character_id, "fit.rds"))
stopifnot(all(fitted$status$status == "ok"))
outdir <- file.path(root, "maps", character_id)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
started <- proc.time()["elapsed"]
mapped <- ontophylo::paramo_stm(fitted, n_stm = inputs$settings$n_stm,
  batch_size = 25L, workers = 1L, seed = inputs$settings$seed + 1L,
  outdir = file.path(outdir, "checkpoints"), resume = TRUE, store = "both",
  timeout = 900, on_error = "continue")
mapped$pipeline <- list(fit_signature = fitted$pipeline$fit_signature,
  seed = inputs$settings$seed + 1L, n_stm = inputs$settings$n_stm,
  fit_file_sha256 = digest::digest(file = file.path(root, "fits", character_id, "fit.rds"), algo = "sha256"))
temporary_file <- tempfile(".mapped-", tmpdir = outdir)
saveRDS(mapped, temporary_file)
stopifnot(file.rename(temporary_file, file.path(outdir, "mapped.rds")))
write.csv(mapped$status, file.path(outdir, "status.csv"), row.names = FALSE)
writeLines(as.character(proc.time()["elapsed"] - started), file.path(outdir, "elapsed-seconds.txt"))
stopifnot(all(mapped$status$status == "ok"), all(mapped$status$n_maps == inputs$settings$n_stm))
cat(dataset, character_id, ": saved", inputs$settings$n_stm, "maps and branch counts.\n")
