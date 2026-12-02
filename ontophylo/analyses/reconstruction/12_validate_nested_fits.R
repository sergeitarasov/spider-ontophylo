# Fixed optimization sensitivity; primary fits and maps are never overwritten.
# Rscript analyses/reconstruction/12_validate_nested_fits.R plan [validation_directory]
# Rscript analyses/reconstruction/12_validate_nested_fits.R run JOB_INDEX [validation_directory]
# Rscript analyses/reconstruction/12_validate_nested_fits.R collect [validation_directory]
# Only `run` performs inference, and it is intended for a Roihu array job.

nested_likelihood_audit <- function(models, tolerance = 1e-6) {
  stopifnot(all(c("dataset", "character_id", "model", "status", "logLik") %in% names(models)),
            is.finite(tolerance), tolerance >= 0)
  comparisons <- data.frame(dataset = character(), character_id = character(),
    simpler_model = character(), richer_model = character(), simpler_logLik = numeric(),
    richer_logLik = numeric(), richer_minus_simpler = numeric(), violation = logical())
  pairs <- list(c("ER", "SYM"), c("ER", "ARD"), c("SYM", "ARD"))
  keys <- unique(paste(models$dataset, models$character_id, sep = ":"))
  for (key in keys) {
    rows <- models[paste(models$dataset, models$character_id, sep = ":") == key, ]
    rows <- rows[rows$status == "ok" & is.finite(rows$logLik), ]
    if (!nrow(rows)) next
    stopifnot(!anyDuplicated(rows$model))
    for (pair in pairs) {
      # Binary SYM is an exact ER equivalent and is not an independent fit.
      if (!all(pair %in% rows$model)) next
      simpler <- rows$logLik[rows$model == pair[1]]
      richer <- rows$logLik[rows$model == pair[2]]
      difference <- richer - simpler
      comparisons <- rbind(comparisons, data.frame(dataset = rows$dataset[1],
        character_id = rows$character_id[1], simpler_model = pair[1], richer_model = pair[2],
        simpler_logLik = simpler, richer_logLik = richer,
        richer_minus_simpler = difference, violation = difference < -tolerance))
    }
  }
  comparisons
}

plan_nested_validation <- function(validation_directory) {
  if (dir.exists(validation_directory)) stop("Validation directory already exists; the frozen plan is not overwritten.")
  datasets <- c("savimatrix", "silva_moreira")
  tolerance <- 1e-6
  nstarts <- 5L
  all_models <- data.frame()
  all_fits <- data.frame()
  input_sources <- character(length(datasets))
  names(input_sources) <- datasets
  source_records <- data.frame()
  for (dataset in datasets) {
    source_directory <- file.path("results/reconstruction", dataset)
    input_sources[dataset] <- file.path(source_directory, "inputs.rds")
    inputs <- readRDS(input_sources[dataset])
    fits_file <- file.path(source_directory, "fit-summary.csv")
    models_file <- file.path(source_directory, "model-comparison.csv")
    fits <- read.csv(fits_file, stringsAsFactors = FALSE)
    models <- read.csv(models_file, stringsAsFactors = FALSE)
    stopifnot(identical(inputs$settings$nstarts, 0L) || identical(inputs$settings$nstarts, 0),
      identical(inputs$settings$root_p, "maddfitz"), identical(inputs$settings$criterion, "AICc"),
      identical(inputs$settings$models, c("ER", "SYM", "ARD")),
      all(fits$accepted), all(fits$dataset == dataset), all(models$dataset == dataset),
      all(fits$input_sha256 == digest::digest(file = input_sources[dataset], algo = "sha256")))
    all_models <- rbind(all_models, models)
    all_fits <- rbind(all_fits, fits)
    for (path in c(input_sources[dataset], fits_file, models_file)) {
      source_records <- rbind(source_records, data.frame(dataset = dataset, source_file = path,
        sha256 = digest::digest(file = path, algo = "sha256")))
    }
  }
  comparisons <- nested_likelihood_audit(all_models, tolerance)
  flags <- comparisons[comparisons$violation, ]
  flagged_keys <- unique(paste(flags$dataset, flags$character_id, sep = ":"))
  jobs <- all_fits[paste(all_fits$dataset, all_fits$character_id, sep = ":") %in% flagged_keys,
    c("dataset", "character_id", "group", "n_states", "selected_model", "boundary", "q_outlier"), drop = FALSE]
  names(jobs)[names(jobs) == "selected_model"] <- "primary_selected_model"
  names(jobs)[names(jobs) == "boundary"] <- "primary_selected_boundary"
  jobs$job_index <- seq_len(nrow(jobs))
  jobs$nstarts <- nstarts
  jobs$tolerance <- tolerance
  stopifnot(nrow(jobs) == length(flagged_keys), !anyDuplicated(paste(jobs$dataset, jobs$character_id)))
  dir.create(file.path(validation_directory, "snapshots"), recursive = TRUE)
  snapshot_records <- data.frame()
  for (dataset in datasets) {
    target <- file.path(validation_directory, "snapshots", paste0(dataset, "-inputs.rds"))
    stopifnot(file.copy(input_sources[dataset], target, overwrite = FALSE))
    snapshot_records <- rbind(snapshot_records, data.frame(dataset = dataset,
      file = file.path("snapshots", paste0(dataset, "-inputs.rds")),
      sha256 = digest::digest(file = target, algo = "sha256")))
  }
  write.csv(jobs, file.path(validation_directory, "jobs.csv"), row.names = FALSE)
  write.csv(comparisons, file.path(validation_directory, "primary-nested-comparisons.csv"), row.names = FALSE)
  write.csv(flags, file.path(validation_directory, "primary-nested-violations.csv"), row.names = FALSE)
  write.csv(all_models, file.path(validation_directory, "primary-model-comparison.csv"), row.names = FALSE)
  write.csv(all_fits, file.path(validation_directory, "primary-fit-summary.csv"), row.names = FALSE)
  write.csv(source_records, file.path(validation_directory, "source-files.csv"), row.names = FALSE)
  frozen_files <- c("jobs.csv", "primary-model-comparison.csv", "primary-fit-summary.csv")
  frozen_hashes <- character(length(frozen_files))
  names(frozen_hashes) <- frozen_files
  for (file in frozen_files) frozen_hashes[file] <- digest::digest(file = file.path(validation_directory, file), algo = "sha256")
  plan <- list(created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE), tolerance = tolerance,
    nstarts = nstarts, models = c("ER", "SYM", "ARD"), root_p = "maddfitz", criterion = "AICc",
    jobs = jobs, snapshots = snapshot_records, frozen_hashes = frozen_hashes,
    rule = "Union of successful ER-to-SYM, ER-to-ARD and SYM-to-ARD likelihood decreases exceeding 1e-6; exact-equivalent rows excluded.")
  saveRDS(plan, file.path(validation_directory, "plan.rds"))
  writeLines(c("Fixed nested-likelihood optimization sensitivity", paste("Plan frozen:", plan$created_utc),
    plan$rule, "The trigger uses model-fit tables only; no downstream metric is used to select characters.",
    "The rule and restart count are frozen before examining validation fit outcomes.",
    "All flagged characters are included, including previously Q-excluded characters.",
    "Each character receives one fit_models call with nstarts=5 (five corHMM random restarts per distinct candidate).",
    "Models ER, SYM and ARD; binary SYM is recorded as equivalent to ER. Same tree, coding, seed, root=maddfitz, AICc and default rate bounds as primary.",
    "One attempted validation run per character; no automated reruns, repeat-until-success, or increasing the restart count.",
    "Outputs and checkpoints are separate. No validation fit replaces primary fits or maps; no automatic mapping changes.",
    "The audit is a necessary nesting check, not a proof of global optimization. Passing it does not establish convergence.",
    "Boundary estimates and the absence of backend convergence codes remain limitations for all characters, including unflagged ones."),
    file.path(validation_directory, "protocol.txt"))
  cat("Frozen", nrow(jobs), "validation jobs in", validation_directory, "\n")
  invisible(plan)
}

read_nested_validation_plan <- function(validation_directory) {
  plan <- readRDS(file.path(validation_directory, "plan.rds"))
  stopifnot(identical(plan$nstarts, 5L), identical(plan$tolerance, 1e-6),
    identical(plan$models, c("ER", "SYM", "ARD")), identical(plan$root_p, "maddfitz"),
    identical(plan$criterion, "AICc"))
  for (file in names(plan$frozen_hashes)) {
    stopifnot(plan$frozen_hashes[file] == digest::digest(file = file.path(validation_directory, file), algo = "sha256"))
  }
  for (i in seq_len(nrow(plan$snapshots))) {
    stopifnot(plan$snapshots$sha256[i] == digest::digest(file = file.path(validation_directory,
      plan$snapshots$file[i]), algo = "sha256"))
  }
  plan
}

run_nested_validation <- function(job_index, validation_directory) {
  plan <- read_nested_validation_plan(validation_directory)
  stopifnot(length(job_index) == 1L, !is.na(job_index), job_index %in% plan$jobs$job_index)
  job <- plan$jobs[plan$jobs$job_index == job_index, , drop = FALSE]
  input_row <- plan$snapshots[plan$snapshots$dataset == job$dataset, , drop = FALSE]
  inputs <- readRDS(file.path(validation_directory, input_row$file))
  output_directory <- file.path(validation_directory, "fits", job$dataset, job$character_id)
  if (dir.exists(output_directory)) stop("An attempt directory already exists; automatic repeat fitting is prohibited.")
  source("analyses/reconstruction/runtime.R", local = environment())
  dir.create(output_directory, recursive = TRUE)
  started <- Sys.time()
  attempt <- list(job = job, input_sha256 = input_row$sha256, plan_sha256 = digest::digest(
    file = file.path(validation_directory, "plan.rds"), algo = "sha256"),
    nstarts = 5L, seed = inputs$settings$seed, expected_package_commit = inputs$settings$package_commit,
    started_utc = format(started, tz = "UTC", usetz = TRUE), status = "running")
  saveRDS(attempt, file.path(output_directory, "attempt-started.rds"))
  fitted <- tryCatch(ontophylo::fit_models(inputs$tree, inputs$data[, job$character_id, drop = FALSE],
    models = plan$models, root_p = plan$root_p, criterion = plan$criterion,
    nstarts = plan$nstarts, ancestral = "none", workers = 1L, seed = inputs$settings$seed,
    outdir = file.path(output_directory, "checkpoints"), resume = FALSE, on_error = "continue",
    control = list(inapplicable = "missing", constant = "error", keep_fits = TRUE)), error = function(e) e)
  attempt$finished_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  attempt$elapsed_seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  attempt$error <- ""
  attempt$fit <- NULL
  if (inherits(fitted, "error")) {
    attempt$status <- "fatal_error"
    attempt$error <- conditionMessage(fitted)
  } else {
    attempt$fit <- fitted
    attempt$status <- fitted$characters[[job$character_id]]$status
    attempt$error <- fitted$characters[[job$character_id]]$reason
    if (!is.null(fitted$characters[[job$character_id]]$model_table)) {
      write.csv(fitted$characters[[job$character_id]]$model_table,
        file.path(output_directory, "model-comparison.csv"), row.names = FALSE)
    }
  }
  temporary_file <- tempfile("attempt-", tmpdir = output_directory)
  saveRDS(attempt, temporary_file)
  stopifnot(file.rename(temporary_file, file.path(output_directory, "attempt-result.rds")))
  writeLines(capture.output(sessionInfo()), file.path(output_directory, "session-info.txt"))
  if (attempt$status != "ok") stop("Validation attempt recorded failure: ", attempt$error)
  cat(job$dataset, job$character_id, "fixed five-restart validation recorded.\n")
  invisible(attempt)
}

collect_nested_validation <- function(validation_directory) {
  plan <- read_nested_validation_plan(validation_directory)
  primary_models <- read.csv(file.path(validation_directory, "primary-model-comparison.csv"), stringsAsFactors = FALSE)
  primary_fits <- read.csv(file.path(validation_directory, "primary-fit-summary.csv"), stringsAsFactors = FALSE)
  completion <- plan$jobs[, c("job_index", "dataset", "character_id")]
  completion$result_present <- FALSE
  attempts <- vector("list", nrow(plan$jobs))
  for (i in seq_len(nrow(plan$jobs))) {
    job <- plan$jobs[i, ]
    path <- file.path(validation_directory, "fits", job$dataset, job$character_id, "attempt-result.rds")
    completion$result_present[i] <- file.exists(path)
    if (file.exists(path)) attempts[[i]] <- readRDS(path)
  }
  write.csv(completion, file.path(validation_directory, "completion.csv"), row.names = FALSE)
  if (!all(completion$result_present)) stop("Some fixed attempts have no result yet; inspect completion.csv. No refit was started.")
  validation_models <- primary_models[FALSE, c("model", "equivalent_to", "logLik", "npar", "AIC", "AICc",
    "delta", "weight", "status", "convergence", "boundary", "warnings", "error", "dataset", "character_id")]
  comparison <- data.frame()
  for (i in seq_len(nrow(plan$jobs))) {
    job <- plan$jobs[i, ]
    attempt <- attempts[[i]]
    snapshot <- plan$snapshots[plan$snapshots$dataset == job$dataset, ]
    snapshot_inputs <- readRDS(file.path(validation_directory, snapshot$file))
    stopifnot(identical(attempt$job, job), identical(attempt$nstarts, 5L),
      identical(attempt$input_sha256, snapshot$sha256),
      identical(attempt$seed, snapshot_inputs$settings$seed),
      identical(attempt$expected_package_commit, snapshot_inputs$settings$package_commit),
      attempt$plan_sha256 == digest::digest(file = file.path(validation_directory, "plan.rds"), algo = "sha256"))
    result <- if (is.null(attempt$fit)) NULL else attempt$fit$characters[[job$character_id]]
    tab <- if (is.null(result)) NULL else result$model_table
    complete <- FALSE
    selected <- NA_character_
    boundary <- NA
    convergence <- NA_character_
    primary_row <- primary_fits[primary_fits$dataset == job$dataset &
                                 primary_fits$character_id == job$character_id, ]
    stopifnot(nrow(primary_row) == 1L)
    validation_q_rate <- NA_real_
    if (!is.null(result$Q_matrix) && is.matrix(result$Q_matrix) && all(is.finite(result$Q_matrix))) {
      validation_q_rate <- -mean(diag(result$Q_matrix))
    }
    if (!is.null(tab)) {
      tab$dataset <- job$dataset
      tab$character_id <- job$character_id
      validation_models <- rbind(validation_models, tab)
      complete <- setequal(tab$model, plan$models) && nrow(tab) == 3L && !anyDuplicated(tab$model) &&
        all(tab$status %in% c("ok", "equivalent"))
      selected <- if (is.null(result$selected_model)) NA_character_ else result$selected_model
      selected_row <- match(selected, tab$model)
      if (!is.na(selected_row)) {
        boundary <- tab$boundary[selected_row]
        convergence <- tab$convergence[selected_row]
      }
      eligible <- which(tab$status == "ok" & is.finite(tab$AICc))
      if (!length(eligible) || is.na(selected)) {
        complete <- FALSE
      } else {
        complete <- complete && selected == tab$model[eligible[which.min(tab$AICc[eligible])]]
      }
      successful <- tab$status == "ok"
      complete <- complete && all(is.finite(tab$logLik[successful])) && all(is.finite(tab$AIC[successful]))
      equivalent <- which(tab$status == "equivalent")
      if (length(equivalent)) {
        complete <- complete && job$n_states == 2L && length(equivalent) == 1L &&
          tab$model[equivalent] == "SYM" && tab$equivalent_to[equivalent] == "ER" &&
          any(tab$model == "ER" & tab$status == "ok")
      }
    }
    selected_changed <- if (is.na(selected)) NA else selected != job$primary_selected_model
    comparison <- rbind(comparison, data.frame(dataset = job$dataset, character_id = job$character_id,
      primary_selected_model = job$primary_selected_model, validation_selected_model = selected,
      selected_model_changed = selected_changed, validation_status = attempt$status,
      comparison_complete = complete, primary_q_outlier = job$q_outlier,
      primary_selected_boundary = job$primary_selected_boundary, validation_selected_boundary = boundary,
      primary_mean_Q_exit_rate = primary_row$mean_q_exit_rate,
      validation_mean_Q_exit_rate = validation_q_rate,
      mean_Q_exit_rate_relative_change = (validation_q_rate - primary_row$mean_q_exit_rate) / primary_row$mean_q_exit_rate,
      convergence = convergence, elapsed_seconds = attempt$elapsed_seconds, error = attempt$error))
  }
  residual <- nested_likelihood_audit(validation_models, plan$tolerance)
  changes <- data.frame()
  for (i in seq_len(nrow(validation_models))) {
    row <- validation_models[i, ]
    old <- primary_models[primary_models$dataset == row$dataset &
      primary_models$character_id == row$character_id & primary_models$model == row$model, ]
    stopifnot(nrow(old) == 1L)
    changes <- rbind(changes, data.frame(dataset = row$dataset, character_id = row$character_id,
      model = row$model, primary_status = old$status, validation_status = row$status,
      primary_logLik = old$logLik, validation_logLik = row$logLik, logLik_change = row$logLik - old$logLik,
      primary_AICc = old$AICc, validation_AICc = row$AICc, AICc_change = row$AICc - old$AICc))
  }
  comparison$evaluable_nested_comparisons <- rep(0L, nrow(comparison))
  comparison$residual_nesting_violations <- rep(NA_integer_, nrow(comparison))
  for (i in seq_len(nrow(comparison))) {
    rows <- residual$dataset == comparison$dataset[i] & residual$character_id == comparison$character_id[i]
    comparison$evaluable_nested_comparisons[i] <- sum(rows)
    if (any(rows)) comparison$residual_nesting_violations[i] <- sum(residual$violation[rows])
  }
  write.csv(validation_models, file.path(validation_directory, "validation-model-comparison.csv"), row.names = FALSE)
  write.csv(comparison, file.path(validation_directory, "selected-model-comparison.csv"), row.names = FALSE)
  write.csv(changes, file.path(validation_directory, "candidate-fit-changes.csv"), row.names = FALSE)
  write.csv(residual, file.path(validation_directory, "validation-nested-comparisons.csv"), row.names = FALSE)
  write.csv(residual[residual$violation, ], file.path(validation_directory, "validation-nested-violations.csv"), row.names = FALSE)
  note <- c("Fixed five-restart validation: descriptive findings", paste("Flagged characters:", nrow(plan$jobs)),
    paste("Complete three-model records:", sum(comparison$comparison_complete)),
    paste("Selected model changes:", sum(comparison$selected_model_changed, na.rm = TRUE),
      "among", sum(!is.na(comparison$selected_model_changed)), "evaluable selections"),
    paste("Residual nested-likelihood violations:", sum(residual$violation), "among", nrow(residual), "evaluable comparisons"),
    "Primary fits, maps, exclusions and reported phenomic metrics remain unchanged.",
    "Changed selection or fitted rates indicate optimization sensitivity; this audit does not automatically replace models or remap characters.",
    "Residual violations are reported without additional restarts. A passed nesting check does not demonstrate a global optimum.",
    "Backend convergence codes are not reported. Boundary estimates remain a broader limitation beyond the flagged set.")
  for (dataset in unique(primary_fits$dataset)) {
    f <- primary_fits[primary_fits$dataset == dataset, ]
    note <- c(note, paste(dataset, ": primary selected boundary fits", sum(f$boundary),
      "of", nrow(f), "; boundary fits retained past Q screening", sum(f$boundary & !f$q_outlier),
      "of", sum(!f$q_outlier)))
  }
  writeLines(note, file.path(validation_directory, "review.txt"))
  cat(paste(note, collapse = "\n"), "\n")
  invisible(list(comparison = comparison, residual = residual, candidate_changes = changes))
}

if (sys.nframe() == 0L) {
  if (!file.exists("ontophylo.Rproj") && file.exists("ontophylo/ontophylo.Rproj")) setwd("ontophylo")
  arguments <- commandArgs(trailingOnly = TRUE)
  if (!length(arguments) || !arguments[1] %in% c("plan", "run", "collect")) {
    stop("Use plan [directory], run JOB_INDEX [directory], or collect [directory].")
  }
  validation_directory <- "results/validation/nested-five-starts"
  action <- arguments[1]
  if (action == "run") {
    if (length(arguments) < 2L) stop("run requires a frozen job index.")
    if (length(arguments) >= 3L) validation_directory <- arguments[3]
    run_nested_validation(as.integer(arguments[2]), validation_directory)
  } else {
    if (length(arguments) >= 2L) validation_directory <- arguments[2]
    if (action == "plan") plan_nested_validation(validation_directory)
    if (action == "collect") collect_nested_validation(validation_directory)
  }
}
