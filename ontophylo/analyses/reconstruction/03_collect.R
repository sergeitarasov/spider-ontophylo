# Validate a complete fitting or mapping stage; never silently drop failed jobs.
# Usage: Rscript analyses/reconstruction/03_collect.R savimatrix fits
#        Rscript analyses/reconstruction/03_collect.R savimatrix maps
source("analyses/reconstruction/runtime.R")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply dataset and stage ('fits' or 'maps').")
dataset <- args[1]
stage <- args[2]
stopifnot(dataset %in% c("savimatrix", "silva_moreira"), stage %in% c("fits", "maps"))
run_dir <- file.path("results/reconstruction", dataset)
input_file <- file.path(run_dir, "inputs.rds")
inputs <- readRDS(input_file)
settings <- inputs$settings
tree <- inputs$tree
annotation <- inputs$characters
stopifnot(identical(settings$coding_mode, "independent_missing"),
          identical(inputs$dataset, dataset),
          identical(settings$criterion, "AICc"), identical(settings$root_p, "maddfitz"),
          length(settings$models) == 3L, setequal(settings$models, c("ER", "SYM", "ARD")),
          !anyDuplicated(annotation$character_id),
          !anyNA(annotation$group), all(nzchar(annotation$group)),
          all(annotation$character_id %in% colnames(inputs$data)),
          identical(rownames(inputs$data), tree$tip.label),
          all(is.finite(tree$edge.length)), all(tree$edge.length > 0))
variable_ids <- annotation$character_id[annotation$n_states > 1L]
stopifnot(length(variable_ids) > 0L)
input_sha256 <- digest::digest(file = input_file, algo = "sha256")
control <- list(inapplicable = "missing", constant = "error", keep_fits = TRUE)

if (stage == "fits") {
  # Invalidate an earlier job list until this collection passes all checks.
  if (file.exists(file.path(run_dir, "map-jobs.csv"))) unlink(file.path(run_dir, "map-jobs.csv"))
  fit_files <- file.path(run_dir, "fits", variable_ids, "fit.rds")
  completion <- data.frame(character_id = variable_ids, fit_file = fit_files,
                           present = file.exists(fit_files))
  write.csv(completion, file.path(run_dir, "fit-completion.csv"), row.names = FALSE)
  if (!all(completion$present)) {
    stop("Missing fit files for: ", paste(variable_ids[!completion$present], collapse = ", "))
  }
  fit_summary <- data.frame()
  model_comparison <- data.frame()
  for (i in seq_along(variable_ids)) {
    id <- variable_ids[i]
    info <- annotation[annotation$character_id == id, , drop = FALSE]
    fitted <- readRDS(fit_files[i])
    data <- inputs$data[, id, drop = FALSE]
    expected_signature <- digest::digest(list(tree = tree, data = data,
      models = settings$models, root_p = settings$root_p, criterion = settings$criterion,
      nstarts = settings$nstarts, seed = settings$seed, control = control), algo = "sha256")
    stopifnot(inherits(fitted, "ontophylo_fit"), identical(names(fitted$characters), id),
              identical(fitted$pipeline$fit_signature, expected_signature))
    result <- fitted$characters[[id]]
    issues <- character()
    if (result$status != "ok") issues <- c(issues, paste("character status", result$status, result$reason))
    tab <- result$model_table
    if (is.null(tab) || !setequal(tab$model, settings$models) ||
        nrow(tab) != 3L || anyDuplicated(tab$model)) {
      issues <- c(issues, "Missing or malformed three-model comparison")
      tab <- data.frame(model = settings$models, status = "missing",
        equivalent_to = NA_character_, logLik = NA_real_, npar = NA_integer_,
        AIC = NA_real_, AICc = NA_real_, delta = NA_real_, weight = NA_real_, convergence = "not_reported",
        boundary = NA, warnings = "", error = "No valid model table")
    }
    state_count <- info$n_states
    parameter_counts <- c(ER = 1L, SYM = state_count * (state_count - 1L) / 2L,
                          ARD = state_count * (state_count - 1L))
    tab$dataset <- dataset
    tab$character_id <- id
    tab$backend_status <- tab$status
    tab$expected_npar <- unname(parameter_counts[tab$model])
    tab$aicc_denominator <- length(tree$tip.label) - tab$expected_npar - 1L
    tab$theoretically_aicc_eligible <- tab$aicc_denominator > 0
    tab$assessment <- ""
    for (j in seq_len(nrow(tab))) {
      if (tab$backend_status[j] == "equivalent") {
        reference <- match(tab$equivalent_to[j], tab$model)
        equivalence_valid <- state_count == 2L && tab$model[j] == "SYM" &&
          !is.na(reference) && tab$model[reference] == "ER" &&
          tab$backend_status[reference] == "ok" && is.finite(tab$AICc[reference])
        if (equivalence_valid) {
          tab$assessment[j] <- "equivalent_to_successful_ER"
        } else {
          tab$assessment[j] <- "invalid_equivalence"
          issues <- c(issues, paste(tab$model[j], "has no successful equivalent candidate"))
        }
      } else if (tab$backend_status[j] == "ok") {
        if (!is.finite(tab$logLik[j]) || !is.finite(tab$AIC[j]) ||
            is.na(tab$npar[j]) || tab$npar[j] != tab$expected_npar[j]) {
          issues <- c(issues, paste(tab$model[j], "has invalid likelihood or parameter count"))
        }
        if (tab$theoretically_aicc_eligible[j]) {
          tab$assessment[j] <- "aicc_eligible"
          if (!is.finite(tab$AICc[j])) issues <- c(issues, paste(tab$model[j], "has unexpectedly undefined AICc"))
        } else {
          tab$assessment[j] <- "aicc_undefined_by_parameter_count"
          if (is.finite(tab$AICc[j])) issues <- c(issues, paste(tab$model[j], "reports AICc with a nonpositive denominator"))
        }
      } else if (tab$backend_status[j] == "failed" && !tab$theoretically_aicc_eligible[j]) {
        # The attempt is retained as a failure, but it cannot affect AICc choice.
        tab$status[j] <- "failed_ineligible"
        tab$assessment[j] <- "fit_failed_and_AICc_is_mathematically_undefined"
      } else {
        tab$assessment[j] <- "eligible_candidate_failed_or_missing"
        issues <- c(issues, paste(tab$model[j], "failed or is missing:", tab$error[j]))
      }
    }
    eligible <- which(tab$backend_status == "ok" & tab$theoretically_aicc_eligible & is.finite(tab$AICc))
    selected <- if (is.null(result$selected_model)) NA_character_ else result$selected_model
    if (!length(eligible)) {
      issues <- c(issues, "No successful AICc-eligible model")
    } else {
      best_model <- tab$model[eligible[which.min(tab$AICc[eligible])]]
      if (is.na(selected) || selected != best_model) issues <- c(issues, "Selected model does not minimize defined AICc")
    }
    q_rate <- NA_real_
    Q <- result$Q_matrix
    if (is.matrix(Q) && nrow(Q) == state_count && ncol(Q) == state_count &&
        all(is.finite(Q)) && all(Q[row(Q) != col(Q)] >= 0) &&
        max(abs(rowSums(Q))) < 1e-8 * max(1, max(abs(Q)))) {
      q_rate <- -mean(diag(Q))
      if (!is.finite(q_rate) || q_rate <= 0) issues <- c(issues, "Invalid mean Q exit rate")
    } else {
      issues <- c(issues, "Invalid selected Q matrix")
    }
    assessment <- "complete"
    if (any(tab$assessment == "aicc_undefined_by_parameter_count")) assessment <- "defined_AICc_candidates_complete"
    if (any(tab$status == "failed_ineligible")) assessment <- "defined_AICc_candidates_complete_failed_ineligible_recorded"
    if (length(issues)) assessment <- "incomplete"
    selected_row <- match(selected, tab$model)
    convergence <- if (is.na(selected_row)) NA_character_ else tab$convergence[selected_row]
    boundary <- if (is.na(selected_row)) NA else tab$boundary[selected_row]
    fit_summary <- rbind(fit_summary, data.frame(dataset = dataset, character_id = id,
      group = info$group, n_states = state_count, status = result$status,
      comparison_assessment = assessment, accepted = !length(issues),
      issues = paste(unique(issues), collapse = "; "), selected_model = selected,
      mean_q_exit_rate = q_rate, convergence = convergence, boundary = boundary,
      elapsed_seconds = fitted$pipeline$elapsed_seconds, fit_signature = expected_signature,
      input_sha256 = input_sha256))
    model_comparison <- rbind(model_comparison, tab)
  }
  write.csv(fit_summary, file.path(run_dir, "fit-summary.csv"), row.names = FALSE)
  write.csv(model_comparison, file.path(run_dir, "model-comparison.csv"), row.names = FALSE)
  if (!all(fit_summary$accepted)) {
    stop("Incomplete eligible comparisons: ", paste(fit_summary$character_id[!fit_summary$accepted], collapse = ", "),
         ". Inspect fit-summary.csv and model-comparison.csv; no map job list was produced.")
  }
  q_threshold <- 1000 * median(fit_summary$mean_q_exit_rate)
  fit_summary$q_outlier <- fit_summary$mean_q_exit_rate > q_threshold
  fit_summary$q_threshold <- q_threshold
  write.csv(fit_summary, file.path(run_dir, "fit-summary.csv"), row.names = FALSE)
  write.csv(fit_summary[, c("character_id", "mean_q_exit_rate", "q_threshold", "q_outlier")],
            file.path(run_dir, "q-rate-qc.csv"), row.names = FALSE)
  excluded <- annotation[annotation$n_states < 2L, c("character_id", "group", "n_states"), drop = FALSE]
  excluded$reason <- ifelse(excluded$n_states == 0L, "no_scored_states", "one_observed_state")
  q_excluded <- annotation[annotation$character_id %in% fit_summary$character_id[fit_summary$q_outlier],
                           c("character_id", "group", "n_states"), drop = FALSE]
  q_excluded$reason <- rep("mean_Q_exit_rate_above_1000_times_median", nrow(q_excluded))
  excluded <- rbind(excluded, q_excluded)
  write.csv(excluded, file.path(run_dir, "fit-exclusions.csv"), row.names = FALSE)
  retained <- fit_summary[!fit_summary$q_outlier, ]
  stopifnot(nrow(retained) > 0L)
  map_jobs <- data.frame(dataset = dataset, character_id = retained$character_id,
    group = retained$group, n_stm = settings$n_stm,
    fit_file = file.path(run_dir, "fits", retained$character_id, "fit.rds"))
  write.csv(map_jobs, file.path(run_dir, "map-jobs.csv"), row.names = FALSE)
  cat("Fit collection passed:", nrow(fit_summary), "variable characters,", sum(fit_summary$q_outlier),
      "Q-rate exclusions,", nrow(map_jobs), "mapping jobs.\n")
}

if (stage == "maps") {
  for (name in c("group_branch_rates.rds", "retained-characters.csv", "group-rate-metadata.rds")) {
    path <- file.path(run_dir, name)
    if (file.exists(path)) unlink(path)
  }
  map_jobs <- read.csv(file.path(run_dir, "map-jobs.csv"), stringsAsFactors = FALSE)
  fit_summary <- read.csv(file.path(run_dir, "fit-summary.csv"), stringsAsFactors = FALSE)
  # The Q-exclusion decision depends on every fitted character, including
  # characters absent from map-jobs.csv. Validate the complete input snapshot.
  stopifnot("input_sha256" %in% names(fit_summary),
            identical(unique(fit_summary$input_sha256), input_sha256))
  expected_ids <- fit_summary$character_id[fit_summary$accepted & !fit_summary$q_outlier]
  stopifnot(nrow(map_jobs) > 0L, !anyDuplicated(map_jobs$character_id),
            setequal(map_jobs$character_id, expected_ids),
            setequal(fit_summary$character_id, variable_ids), all(fit_summary$accepted),
            all(map_jobs$n_stm == settings$n_stm))
  map_files <- file.path(run_dir, "maps", map_jobs$character_id, "mapped.rds")
  map_status <- data.frame(character_id = map_jobs$character_id, present = file.exists(map_files),
    status = "not_checked", n_maps = NA_integer_, issue = "", warnings = "")
  counts_by_character <- list()
  map_qc <- data.frame()
  map_file_manifest <- data.frame(character_id = character(), file = character(), sha256 = character())
  map_chunk_manifest <- data.frame(character_id = character(), file = character(), sha256 = character())
  edge_keys <- paste(tree$edge[, 1], tree$edge[, 2], sep = "_")
  tree_length <- sum(tree$edge.length)
  expected_map_names <- paste0("map_", seq_len(settings$n_stm))
  for (i in seq_len(nrow(map_jobs))) {
    id <- map_jobs$character_id[i]
    if (!map_status$present[i]) {
      map_status$status[i] <- "missing"
      map_status$issue[i] <- "Missing mapped.rds"
      next
    }
    mapped <- tryCatch(readRDS(map_files[i]), error = function(e) e)
    if (inherits(mapped, "error")) {
      map_status$status[i] <- "unreadable"
      map_status$issue[i] <- conditionMessage(mapped)
      next
    }
    if (!inherits(mapped, "ontophylo_stm") || !identical(names(mapped$characters), id)) {
      map_status$status[i] <- "invalid"
      map_status$issue[i] <- "Unexpected mapping object or character IDs"
      next
    }
    data <- inputs$data[, id, drop = FALSE]
    expected_signature <- digest::digest(list(tree = tree, data = data,
      models = settings$models, root_p = settings$root_p, criterion = settings$criterion,
      nstarts = settings$nstarts, seed = settings$seed, control = control), algo = "sha256")
    fit_row <- match(id, fit_summary$character_id)
    current_fit_file <- file.path(run_dir, "fits", id, "fit.rds")
    current_fit <- tryCatch(readRDS(current_fit_file), error = function(e) e)
    if (inherits(current_fit, "error")) {
      map_status$status[i] <- "stale"
      map_status$issue[i] <- "Current fit.rds is missing or unreadable"
      next
    }
    if (!inherits(current_fit, "ontophylo_fit") || !identical(names(current_fit$characters), id) ||
        !all(current_fit$status$status == "ok")) {
      map_status$status[i] <- "stale"
      map_status$issue[i] <- "Current fit is not a successful fit for this character"
      next
    }
    if (!identical(mapped$pipeline$fit_signature, expected_signature) ||
        !identical(fit_summary$fit_signature[fit_row], expected_signature) ||
        !identical(current_fit$pipeline$fit_signature, expected_signature) ||
        !identical(mapped$pipeline$fit_file_sha256, digest::digest(file = current_fit_file, algo = "sha256"))) {
      map_status$status[i] <- "stale"
      map_status$issue[i] <- "Fit/map signature does not match the current scientific inputs"
      next
    }
    if (!identical(mapped$settings$seed, as.integer(settings$seed + 1L)) ||
        !identical(mapped$settings$store, "both") || mapped$settings$n_stm != settings$n_stm) {
      map_status$status[i] <- "stale"
      map_status$issue[i] <- "Mapping seed, storage mode or replicate count differs from the protocol"
      next
    }
    item <- mapped$characters[[id]]
    map_status$status[i] <- item$status
    map_status$n_maps[i] <- item$n_maps
    map_status$warnings[i] <- paste(unique(item$warnings), collapse = "; ")
    if (item$status != "ok" || item$n_maps != settings$n_stm || mapped$settings$n_stm != settings$n_stm) {
      map_status$issue[i] <- paste("Incomplete map count/status", item$reason)
      next
    }
    mapped_keys <- paste(mapped$tree$edge[, 1], mapped$tree$edge[, 2], sep = "_")
    order <- match(edge_keys, mapped_keys)
    same_tree <- identical(mapped$tree$tip.label, tree$tip.label) &&
      length(mapped_keys) == length(edge_keys) && !anyDuplicated(mapped_keys) && !anyNA(order)
    if (same_tree) same_tree <- max(abs(mapped$tree$edge.length[order] - tree$edge.length)) < 1e-10
    if (!same_tree) {
      map_status$issue[i] <- "Mapped tree does not match the input tree"
      next
    }
    counts <- tryCatch(ontophylo::read_stm(mapped, characters = id, type = "branch_counts")[[id]],
                       error = function(e) e)
    if (inherits(counts, "error")) {
      map_status$issue[i] <- conditionMessage(counts)
      next
    }
    valid_counts <- is.matrix(counts) && is.numeric(counts) &&
      nrow(counts) == nrow(tree$edge) && ncol(counts) == settings$n_stm &&
      identical(rownames(counts), paste0("branch_", seq_len(nrow(tree$edge)))) &&
      identical(colnames(counts), expected_map_names) && all(is.finite(counts)) &&
      all(counts >= 0) && all(counts == floor(counts))
    if (!valid_counts) {
      map_status$issue[i] <- "Invalid branch counts, dimensions or replicate IDs"
      next
    }
    # Hash the validated source files without loading their full map contents
    # again. Downstream pNHPP verifies these snapshots before reading histories.
    map_file_manifest <- rbind(map_file_manifest, data.frame(character_id = id,
      file = normalizePath(map_files[i], mustWork = TRUE),
      sha256 = digest::digest(file = map_files[i], algo = "sha256")))
    chunk_files <- item$files
    chunk_manifest <- data.frame(character_id = rep(id, length(chunk_files)),
      file = normalizePath(chunk_files, mustWork = TRUE),
      sha256 = rep(NA_character_, length(chunk_files)))
    for (j in seq_along(chunk_files)) {
      chunk_manifest$sha256[j] <- digest::digest(file = chunk_files[j], algo = "sha256")
    }
    map_chunk_manifest <- rbind(map_chunk_manifest, chunk_manifest)
    counts <- counts[order, , drop = FALSE]
    rownames(counts) <- paste0("branch_", seq_len(nrow(tree$edge)))
    counts_by_character[[id]] <- counts
    total_changes <- colSums(counts)
    map_qc <- rbind(map_qc, data.frame(character_id = id,
      group = annotation$group[match(id, annotation$character_id)],
      n_maps = ncol(counts), mean_total_changes = mean(total_changes),
      mean_tree_rate = mean(total_changes) / tree_length))
  }
  write.csv(map_status, file.path(run_dir, "map-status.csv"), row.names = FALSE)
  if (any(map_status$status != "ok") || any(nzchar(map_status$issue))) {
    stop("Mapping collection incomplete. Inspect map-status.csv; no group rates were produced.")
  }
  stopifnot(nrow(map_qc) == nrow(map_jobs))
  quartiles <- quantile(map_qc$mean_tree_rate, probs = c(0.25, 0.75), type = 7, names = FALSE)
  map_threshold <- quartiles[2] + 10 * (quartiles[2] - quartiles[1])
  map_qc$rate_outlier <- map_qc$mean_tree_rate > map_threshold
  map_qc$rate_threshold <- map_threshold
  write.csv(map_qc, file.path(run_dir, "map-rate-qc.csv"), row.names = FALSE)
  retained_ids <- map_qc$character_id[!map_qc$rate_outlier]
  retained <- annotation[match(retained_ids, annotation$character_id), , drop = FALSE]
  retained$selected_model <- fit_summary$selected_model[match(retained_ids, fit_summary$character_id)]
  retained$mean_q_exit_rate <- fit_summary$mean_q_exit_rate[match(retained_ids, fit_summary$character_id)]
  retained$mean_tree_rate <- map_qc$mean_tree_rate[match(retained_ids, map_qc$character_id)]
  groups <- unique(annotation$group)
  group_rates <- list()
  group_counts <- data.frame()
  for (group in groups) {
    ids <- retained$character_id[retained$group == group]
    rates <- matrix(0, nrow(tree$edge), settings$n_stm,
      dimnames = list(paste0("branch_", seq_len(nrow(tree$edge))), expected_map_names))
    for (id in ids) rates <- rates + counts_by_character[[id]] / tree$edge.length
    stopifnot(all(is.finite(rates)), all(rates >= 0))
    group_rates[[group]] <- rates
    group_counts <- rbind(group_counts, data.frame(group = group,
      supplied_characters = sum(annotation$group == group),
      variable_characters = sum(annotation$group == group & annotation$n_states > 1L),
      mapped_characters = sum(map_qc$group == group), retained_characters = length(ids),
      empty_group = length(ids) == 0L))
  }
  write.csv(retained, file.path(run_dir, "retained-characters.csv"), row.names = FALSE)
  write.csv(group_counts, file.path(run_dir, "group-character-counts.csv"), row.names = FALSE)
  # A region with no retained characters has no estimated trajectory. It must
  # not enter Pc or Neff+ as an apparent zero-rate region or silently reduce L.
  # Zero mapped rates from retained characters remain valid conditional draws.
  if (any(group_counts$empty_group)) {
    stop("No retained characters for group(s): ",
         paste(group_counts$group[group_counts$empty_group], collapse = ", "),
         ". Inspect group-character-counts.csv; no group-rate RDS was exported.")
  }
  # Elementary groups only. Downstream whole-phenome rates are their sum.
  temporary_file <- tempfile(".group-rates-", tmpdir = run_dir)
  saveRDS(group_rates, temporary_file)
  stopifnot(file.rename(temporary_file, file.path(run_dir, "group_branch_rates.rds")))
  group_rates_sha256 <- digest::digest(file = file.path(run_dir, "group_branch_rates.rds"), algo = "sha256")
  retained_character_sha256 <- digest::digest(file = file.path(run_dir, "retained-characters.csv"), algo = "sha256")
  metadata <- list(dataset = dataset, tree = tree, settings = settings,
    input_sha256 = input_sha256, group_counts = group_counts,
    group_rates_sha256 = group_rates_sha256, retained_character_sha256 = retained_character_sha256,
    map_file_manifest = map_file_manifest, map_chunk_manifest = map_chunk_manifest,
    retained_character_ids = retained_ids, q_threshold = unique(fit_summary$q_threshold),
    map_rate_threshold = map_threshold,
    note = "Rates are mapped changes per source time unit. Every exported group has retained characters; zero mapped rates are conditional reconstruction outcomes.")
  saveRDS(metadata, file.path(run_dir, "group-rate-metadata.rds"))
  cat("Map collection passed:", nrow(map_qc), "mapped characters,", sum(map_qc$rate_outlier),
      "map-rate exclusions,", length(retained_ids), "retained across", length(groups), "groups.\n")
}
