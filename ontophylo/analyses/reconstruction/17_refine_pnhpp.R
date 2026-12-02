# Fixed resolution / reflected-pseudodata comparison. Run inference on Roihu.
# Rscript analyses/reconstruction/17_refine_pnhpp.R savimatrix pilot
# Rscript analyses/reconstruction/17_refine_pnhpp.R silva_moreira pilot
# The full mode uses res=4000, add.psd=TRUE; launch after reviewing the pilot.
# Original fits, histories, pnhpp/, and pnhpp_kernel/ are never overwritten.

refinement_validate_manifest <- function(manifest, file_column = "file", hash_column = "sha256") {
  stopifnot(is.data.frame(manifest), all(c(file_column, hash_column) %in% names(manifest)))
  for (row in seq_len(nrow(manifest))) {
    file <- manifest[[file_column]][row]
    stopifnot(file.exists(file),
      identical(digest::digest(file = file, algo = "sha256"), manifest[[hash_column]][row]))
  }
  invisible(TRUE)
}

refinement_prepare <- function(root, outdir) {
  prepared <- read_pnhpp_selection(root, "pnhpp_refinement")
  baseline <- readRDS(file.path(root, "pnhpp_kernel", "source-metadata.rds"))$provenance
  for (field in c("input_manifest", "map_manifest", "chunk_manifest", "selection",
                  "selected_map_hashes", "groups", "retained_character_ids")) {
    stopifnot(identical(prepared$provenance[[field]], baseline[[field]]))
  }
  identity <- data.frame(character_id = names(prepared$provenance$selected_map_hashes),
    baseline_sha256 = unname(baseline$selected_map_hashes),
    refinement_sha256 = unname(prepared$provenance$selected_map_hashes), identical = TRUE)
  write.csv(identity, file.path(outdir, "selected-history-identity.csv"), row.names = FALSE)
  file <- file.path(outdir, "selection-cache.rds")
  manifest_file <- file.path(outdir, "selection-cache-metadata.rds")
  if (file.exists(file) || file.exists(manifest_file)) {
    stopifnot(file.exists(file), file.exists(manifest_file))
    metadata <- readRDS(manifest_file)
    stopifnot(identical(metadata$cache_sha256, digest::digest(file = file, algo = "sha256")),
      identical(metadata$provenance, prepared$provenance))
    return(invisible(metadata))
  }
  refinement_save(prepared, file)
  groups <- c(list(whole_phenome = names(prepared$character_maps)), prepared$groups)
  metadata <- list(cache_file = normalizePath(file),
    cache_sha256 = digest::digest(file = file, algo = "sha256"),
    provenance = prepared$provenance, groups = groups,
    source_17_sha256 = digest::digest(file = "analyses/reconstruction/17_refine_pnhpp.R", algo = "sha256"))
  refinement_save(metadata, manifest_file)
  refinement_save(prepared$provenance, file.path(outdir, "source-metadata.rds"))
  write.csv(prepared$provenance$selection, file.path(outdir, "source-selection.csv"), row.names = FALSE)
  write.csv(data.frame(task = seq_along(groups), group = names(groups), characters = lengths(groups)),
    file.path(outdir, "unit-tasks.csv"), row.names = FALSE)
  invisible(metadata)
}

refinement_read_cache <- function(outdir, group) {
  metadata <- readRDS(file.path(outdir, "selection-cache-metadata.rds"))
  stopifnot(group %in% names(metadata$groups),
    identical(metadata$cache_sha256, digest::digest(file = metadata$cache_file, algo = "sha256")))
  refinement_validate_manifest(metadata$provenance$input_manifest)
  ids <- metadata$groups[[group]]
  map_manifest <- metadata$provenance$map_manifest
  map_manifest <- map_manifest[map_manifest$character_id %in% ids, ]
  refinement_validate_manifest(map_manifest, "map_file", "map_sha256")
  refinement_validate_manifest(map_manifest, "fit_file", "fit_sha256")
  chunk_manifest <- metadata$provenance$chunk_manifest
  refinement_validate_manifest(chunk_manifest[chunk_manifest$character_id %in% ids, ])
  prepared <- readRDS(metadata$cache_file)
  stopifnot(identical(prepared$provenance, metadata$provenance))
  for (id in ids) {
    stopifnot(identical(digest::digest(prepared$character_maps[[id]], algo = "sha256"),
      unname(metadata$provenance$selected_map_hashes[id])))
  }
  prepared
}

refinement_collect <- function(outdir) {
  metadata <- readRDS(file.path(outdir, "selection-cache-metadata.rds"))
  refinement_validate_manifest(metadata$provenance$input_manifest)
  inputs <- readRDS(metadata$provenance$input_manifest$file[1])
  manifest <- data.frame()
  for (group in names(metadata$groups)) {
    composite_file <- file.path(outdir, "composites", paste0(group, "-res4000-composite.rds"))
    composite <- readRDS(composite_file)
    expected_composite_settings <- list(group = group, character_ids = metadata$groups[[group]],
      resolution = 4000L,
      selected_map_hashes = metadata$provenance$selected_map_hashes[metadata$groups[[group]]],
      sample_ids = metadata$provenance$selection$original_map_id,
      tree = inputs$tree, package_version = as.character(utils::packageVersion("ontophylo")),
      function_hash = digest::digest(body(refinement_composite), algo = "sha256"))
    expected_composite_fingerprint <- digest::digest(expected_composite_settings, algo = "sha256")
    stopifnot(identical(composite$settings, expected_composite_settings),
      identical(composite$fingerprint, expected_composite_fingerprint))
    expected_estimate_settings <- list(composite_fingerprint = expected_composite_fingerprint,
      add_psd = TRUE, bandwidth = "bw.nrd",
      bandwidth_rule = "mean terminal-path bandwidths with >3 entries",
      smoothing = "exact package degree1/GCV per-edge LOESS; retain kernel if invalid",
      function_hash = digest::digest(body(refinement_estimate), algo = "sha256"))
    file <- file.path(outdir, "res4000_psd1", paste0(group, ".rds"))
    x <- readRDS(file)
    stopifnot(identical(x$settings, expected_estimate_settings),
      identical(x$fingerprint, digest::digest(expected_estimate_settings, algo = "sha256")),
      identical(x$reference, composite$reference),
      identical(x$map_transition_counts, composite$map_transition_counts),
      identical(x$original_transition_counts, composite$original_transition_counts),
      identical(x$lambda, composite$lambda),
      identical(x$character_ids, metadata$groups[[group]]),
      identical(x$sample_ids, metadata$provenance$selection$original_map_id),
      identical(x$selected_map_hashes, metadata$provenance$selected_map_hashes[x$character_ids]),
      x$resolution == 4000L, isTRUE(x$add_psd))
    durations <- unlist(x$reference$maps, use.names = FALSE)
    kernel <- unlist(x$KDE$Maps.mean.norm, use.names = FALSE)
    intensity <- unlist(x$KDE[[x$intensity_field]], use.names = FALSE)
    gamma_mean <- (0.01 + sum(x$map_transition_counts)) / 100.01
    stopifnot(all(is.finite(kernel)), all(kernel >= 0), abs(sum(kernel * durations) - 1) < 1e-8,
      all(is.finite(intensity)), all(intensity >= 0),
      abs(sum(intensity * durations) - gamma_mean) < 1e-8 * max(1, gamma_mean),
      all(x$map_transition_counts <= x$original_transition_counts))
    row <- x$summary
    loess_row <- x$density_diagnostics[x$density_diagnostics$density == "loess", ]
    row$loess_negative_bins <- if (nrow(loess_row)) loess_row$negative_count else NA_integer_
    row$loess_nonfinite_bins <- if (nrow(loess_row)) loess_row$nonfinite_count else NA_integer_
    row$maximum_loess_plot_join_jump <- if (x$loess_valid)
      max(abs(x$endpoint_diagnostics$jumps$loess_plot_join_jump)) else NA_real_
    row$selected_history_identity <- TRUE
    row$integral_absolute_error <- abs(sum(intensity * durations) - gamma_mean)
    row$file <- normalizePath(file)
    row$sha256 <- digest::digest(file = file, algo = "sha256")
    row$composite_file <- normalizePath(composite_file)
    row$composite_sha256 <- digest::digest(file = composite_file, algo = "sha256")
    row$expected_settings_match <- TRUE
    row$collector_hash <- digest::digest(body(refinement_collect), algo = "sha256")
    manifest <- rbind(manifest, row)
  }
  write.csv(manifest, file.path(outdir, "full-manifest.csv"), row.names = FALSE)
  manifest
}

refinement_join_statistics <- function(tree, rates) {
  first <- numeric(nrow(tree$edge))
  last <- first
  for (edge in seq_along(rates)) {
    stopifnot(length(rates[[edge]]) == length(tree$maps[[edge]]),
      all(is.finite(rates[[edge]])), all(rates[[edge]] >= 0))
    first[edge] <- rates[[edge]][1]
    last[edge] <- tail(rates[[edge]], 1)
  }
  joins <- data.frame()
  for (edge in seq_len(nrow(tree$edge))) {
    parent_edge <- match(tree$edge[edge, 1], tree$edge[, 2])
    if (is.na(parent_edge)) next
    joins <- rbind(joins, data.frame(parent_edge = parent_edge, child_edge = edge,
      signed_jump = first[edge] - last[parent_edge]))
  }
  maximum_rate <- max(unlist(rates, use.names = FALSE))
  stopifnot(maximum_rate > 0)
  list(joins = joins, maximum_rate = maximum_rate,
    maximum_jump = max(abs(joins$signed_jump)),
    median_jump = stats::median(abs(joins$signed_jump)),
    jump_fraction_of_maximum_rate = max(abs(joins$signed_jump)) / maximum_rate)
}

refinement_compare <- function(root) {
  outdir <- file.path(root, "pnhpp_refinement")
  metadata <- readRDS(file.path(outdir, "selection-cache-metadata.rds"))
  manifest <- read.csv(file.path(outdir, "full-manifest.csv"), stringsAsFactors = FALSE)
  stopifnot(all(manifest$expected_settings_match),
    setequal(manifest$group, names(metadata$groups)))
  refinement_validate_manifest(metadata$provenance$input_manifest)
  comparisons <- data.frame()
  edge_comparisons <- data.frame()
  for (group in manifest$group) {
    record <- manifest[manifest$group == group, ]
    stopifnot(identical(digest::digest(file = record$file, algo = "sha256"), record$sha256))
    x <- readRDS(record$file)
    for (method in c("kernel", "loess")) {
      baseline_dir <- file.path(root, if (method == "kernel") "pnhpp_kernel" else "pnhpp")
      baseline_file <- file.path(baseline_dir, "plot-data", paste0(group, ".rds"))
      refined_field <- if (method == "kernel") "lambda.mean" else "lambda.mean.loess"
      new_stats <- old_stats <- NULL
      old_gamma <- old_count <- NA_real_
      old_result_sha <- old_plot_sha <- NA_character_
      if (!is.null(x$KDE[[refined_field]])) {
        new_stats <- refinement_join_statistics(x$reference, x$KDE[[refined_field]])
      }
      if (file.exists(baseline_file)) {
        export_manifest <- read.csv(file.path(baseline_dir, "plot-data", "plot-export-manifest.csv"),
          stringsAsFactors = FALSE)
        old_record <- export_manifest[export_manifest$group == group, ]
        stopifnot(nrow(old_record) == 1L,
          identical(digest::digest(file = baseline_file, algo = "sha256"), old_record$plot_sha256))
        old_result_sha <- old_record$source_sha256
        old_plot_sha <- old_record$plot_sha256
        old <- readRDS(baseline_file)
        old_metadata <- readRDS(file.path(baseline_dir, "run-metadata.rds"))
        old_source <- readRDS(file.path(baseline_dir, "source-metadata.rds"))$provenance
        stopifnot(identical(old$fingerprint, old_metadata$fingerprint),
          identical(old_source$selected_map_hashes,
          metadata$provenance$selected_map_hashes),
          identical(old$sample_ids, x$sample_ids), identical(old$character_ids, x$character_ids),
          identical(old$contmap$tree$edge, x$reference$edge),
          identical(old$contmap$tree$edge.length, x$reference$edge.length),
          identical(old$contmap$tree$tip.label, x$reference$tip.label))
        profiles <- as.data.frame(old$edgeplot)
        rates <- vector("list", nrow(old$contmap$tree$edge))
        for (edge in seq_along(rates)) {
          rates[[edge]] <- unname(profiles$Y[profiles$edge.type == "main" & profiles$edge.id == edge])
        }
        old_stats <- refinement_join_statistics(old$contmap$tree, rates)
        old_gamma <- old$lambda$Mean
        old_count <- mean(old$map_transition_counts)
      }
      row <- data.frame(group = group, method = method, baseline_available = !is.null(old_stats),
        refined_available = !is.null(new_stats), baseline_resolution = 500L,
        refined_resolution = 4000L, baseline_psd = FALSE, refined_psd = TRUE,
        baseline_maximum_rate = NA_real_, refined_maximum_rate = NA_real_,
        baseline_maximum_join = NA_real_, refined_maximum_join = NA_real_,
        baseline_median_join = NA_real_, refined_median_join = NA_real_,
        baseline_join_fraction_of_maximum_rate = NA_real_, refined_join_fraction_of_maximum_rate = NA_real_,
        baseline_composite_count_mean = old_count, refined_composite_count_mean = mean(x$map_transition_counts),
        baseline_gamma_mean = old_gamma, refined_gamma_mean = x$lambda$Mean,
        baseline_result_sha256 = old_result_sha, baseline_plot_sha256 = old_plot_sha,
        refined_result_sha256 = record$sha256)
      for (stage in c("baseline", "refined")) {
        statistics <- if (stage == "baseline") old_stats else new_stats
        if (is.null(statistics)) next
        row[[paste0(stage, "_maximum_rate")]] <- statistics$maximum_rate
        row[[paste0(stage, "_maximum_join")]] <- statistics$maximum_jump
        row[[paste0(stage, "_median_join")]] <- statistics$median_jump
        row[[paste0(stage, "_join_fraction_of_maximum_rate")]] <- statistics$jump_fraction_of_maximum_rate
        edge_comparisons <- rbind(edge_comparisons,
          data.frame(group = group, method = method, stage = stage, statistics$joins))
      }
      comparisons <- rbind(comparisons, row)
    }
  }
  write.csv(comparisons, file.path(outdir, "join-comparison.csv"), row.names = FALSE)
  write.csv(edge_comparisons, file.path(outdir, "join-comparison-edges.csv"), row.names = FALSE)
  invisible(comparisons)
}

refinement_save <- function(object, file) {
  temporary <- tempfile(".refinement-", tmpdir = dirname(file))
  saveRDS(object, temporary)
  stopifnot(file.rename(temporary, file))
}

refinement_composite <- function(prepared, group, ids, resolution, outdir) {
  file <- file.path(outdir, paste0(group, "-res", resolution, "-composite.rds"))
  settings <- list(group = group, character_ids = ids, resolution = resolution,
    selected_map_hashes = prepared$provenance$selected_map_hashes[ids],
    sample_ids = prepared$provenance$selection$original_map_id,
    tree = prepared$tree, package_version = as.character(utils::packageVersion("ontophylo")),
    function_hash = digest::digest(body(refinement_composite), algo = "sha256"))
  fingerprint <- digest::digest(settings, algo = "sha256")
  if (file.exists(file)) {
    cached <- readRDS(file)
    stopifnot(identical(cached$fingerprint, fingerprint))
    return(cached)
  }
  selected <- prepared$character_maps[ids]
  symbols <- c(as.character(0:9), LETTERS, letters)
  original_counts <- integer(100L)
  encoding <- data.frame()
  for (id in ids) {
    states <- character()
    for (map in selected[[id]]) {
      for (segment in map$maps) states <- union(states, names(segment))
    }
    states <- sort(states)
    stopifnot(length(states) <= length(symbols))
    tokens <- symbols[seq_along(states)]
    encoding <- rbind(encoding, data.frame(character_id = id, state = states, token = tokens))
    for (sample in seq_along(selected[[id]])) {
      map <- selected[[id]][[sample]]
      for (edge in seq_along(map$maps)) {
        original_counts[sample] <- original_counts[sample] + length(map$maps[[edge]]) - 1L
        names(map$maps[[edge]]) <- tokens[match(names(map$maps[[edge]]), states)]
      }
      colnames(map$mapped.edge) <- tokens[match(colnames(map$mapped.edge), states)]
      selected[[id]][[sample]] <- ontophylo::discr_Simmap(map, res = resolution)
    }
  }
  query <- setNames(list(ids), group)
  combined <- ontophylo::paramo(query, selected, ntrees = 100L)[[1]]
  for (map in combined) {
    stopifnot(is.list(map$maps), length(map$maps) == nrow(prepared$tree$edge))
    for (segment in map$maps) stopifnot(all(nchar(names(segment)) == length(ids)))
  }
  reference <- ontophylo::discr_Simmap(combined[[1]], res = resolution)
  merged <- ontophylo::merge_tree_cat_list(combined)
  rm(combined, selected)
  hamming <- ontophylo::path_hamming_over_trees_KDE(merged)
  path_data <- ontophylo::make_data_NHPP_KDE_Markov_kernel(hamming, add.psd = FALSE)
  counts <- integer(100L)
  for (sample in seq_along(merged)) {
    for (segment in merged[[sample]]$maps) counts[sample] <- counts[sample] + length(segment) - 1L
  }
  stopifnot(all(counts <= original_counts))
  shape <- 0.01 + sum(counts)
  rate <- 0.01 + length(counts)
  lambda <- list(Mean = shape / rate, SD = sqrt(shape / rate^2),
    Q_2.5 = stats::qgamma(0.025, shape = shape, rate = rate),
    Q_97.5 = stats::qgamma(0.975, shape = shape, rate = rate))
  result <- list(fingerprint = fingerprint, settings = settings, reference = reference,
    path_data = path_data, lambda = lambda, map_transition_counts = counts,
    original_transition_counts = original_counts, encoding = encoding)
  refinement_save(result, file)
  result
}

refinement_diagnostics <- function(reference, kde, path_data, bandwidth, lambda, group) {
  heights <- phytools::nodeHeights(reference)
  durations <- unlist(reference$maps, use.names = FALSE)
  raw <- unlist(kde$Maps.mean, use.names = FALSE)
  normalizer <- sum(raw * durations)
  evaluate <- getFromNamespace("KDE_unnormalized_scalar_Markov_kernel", "ontophylo")
  endpoints <- data.frame()
  for (edge in seq_along(reference$maps)) {
    start <- evaluate(heights[edge, 1], bandwidth, path_data[[edge]])
    end <- evaluate(heights[edge, 2], bandwidth, path_data[[edge]])
    first <- kde$Maps.mean[[edge]][1]
    last <- tail(kde$Maps.mean[[edge]], 1)
    endpoints <- rbind(endpoints, data.frame(group = group, edge = edge,
      parent = reference$edge[edge, 1], child = reference$edge[edge, 2],
      start_time = heights[edge, 1], end_time = heights[edge, 2],
      bins = length(reference$maps[[edge]]),
      kernel_start = start / normalizer * lambda$Mean,
      kernel_end = end / normalizer * lambda$Mean,
      kernel_first_bin = first / normalizer * lambda$Mean,
      kernel_last_bin = last / normalizer * lambda$Mean))
  }
  jumps <- data.frame()
  for (edge in seq_len(nrow(endpoints))) {
    parent_edge <- match(endpoints$parent[edge], endpoints$child)
    if (is.na(parent_edge)) next
    jumps <- rbind(jumps, data.frame(group = group, parent_edge = parent_edge,
      child_edge = edge, node_time = endpoints$start_time[edge],
      kernel_exact_jump = endpoints$kernel_start[edge] - endpoints$kernel_end[parent_edge],
      kernel_plot_join_jump = endpoints$kernel_first_bin[edge] - endpoints$kernel_last_bin[parent_edge]))
  }
  if (!is.null(kde$Maps.mean.loess.norm)) {
    for (edge in seq_len(nrow(endpoints))) {
      endpoints$loess_first_bin[edge] <- kde$Maps.mean.loess.norm[[edge]][1] * lambda$Mean
      endpoints$loess_last_bin[edge] <- tail(kde$Maps.mean.loess.norm[[edge]], 1) * lambda$Mean
    }
    jumps$loess_plot_join_jump <- endpoints$loess_first_bin[jumps$child_edge] -
      endpoints$loess_last_bin[jumps$parent_edge]
  }
  list(endpoints = endpoints, jumps = jumps, kernel_normalizer = normalizer)
}

refinement_estimate <- function(composite, add_psd, directory) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  group <- composite$settings$group
  file <- file.path(directory, paste0(group, ".rds"))
  settings <- list(composite_fingerprint = composite$fingerprint, add_psd = add_psd,
    bandwidth = "bw.nrd", bandwidth_rule = "mean terminal-path bandwidths with >3 entries",
    smoothing = "exact package degree1/GCV per-edge LOESS; retain kernel if invalid",
    function_hash = digest::digest(body(refinement_estimate), algo = "sha256"))
  fingerprint <- digest::digest(settings, algo = "sha256")
  if (file.exists(file)) {
    cached <- readRDS(file)
    stopifnot(identical(cached$fingerprint, fingerprint))
    return(cached$summary)
  }
  started <- proc.time()[["elapsed"]]
  reference <- composite$reference
  path_data <- composite$path_data
  if (add_psd) {
    for (edge in seq_along(path_data)) path_data[[edge]] <- c(-path_data[[edge]], path_data[[edge]])
  }
  terminal_edges <- match(seq_len(ape::Ntip(reference)), reference$edge[, 2])
  bandwidths <- data.frame(edge = terminal_edges, event_entries = 0L, bandwidth = NA_real_)
  for (i in seq_along(terminal_edges)) {
    events <- path_data[[terminal_edges[i]]]
    bandwidths$event_entries[i] <- length(events)
    if (length(events) > 3L) bandwidths$bandwidth[i] <- stats::bw.nrd(events)
  }
  eligible <- bandwidths$event_entries > 3L
  stopifnot(any(eligible), all(is.finite(bandwidths$bandwidth[eligible])),
    all(bandwidths$bandwidth[eligible] > 0))
  bandwidth <- mean(bandwidths$bandwidth[eligible])
  warnings <- character()
  kde <- withCallingHandlers(ontophylo::estimate_edge_KDE(reference, path_data, bandwidth),
    warning = function(w) { warnings <<- unique(c(warnings, conditionMessage(w))); invokeRestart("muffleWarning") })
  durations <- unlist(reference$maps, use.names = FALSE)
  kernel <- unlist(kde$Maps.mean.norm, use.names = FALSE)
  stopifnot(all(is.finite(kernel)), all(kernel >= 0), abs(sum(kernel * durations) - 1) < 1e-8)
  smooth <- tryCatch(withCallingHandlers(ontophylo::loess_smoothing_KDE(reference, kde),
    warning = function(w) { warnings <<- unique(c(warnings, conditionMessage(w))); invokeRestart("muffleWarning") }),
    error = function(e) e)
  loess_error <- ""
  loess_valid <- FALSE
  if (inherits(smooth, "error")) {
    loess_error <- conditionMessage(smooth)
  } else {
    kde$Maps.mean.loess <- smooth
    values <- unlist(smooth, use.names = FALSE)
    loess_valid <- all(is.finite(values)) && all(values >= 0) && any(values > 0)
    if (loess_valid) kde$Maps.mean.loess.norm <- ontophylo::normalize_KDE(reference, smooth)
    if (!loess_valid) loess_error <- "Nonfinite, negative, or wholly zero unconstrained LOESS density."
  }
  densities <- list(kernel = kde$Maps.mean)
  if (!inherits(smooth, "error")) densities$loess <- smooth
  density_diagnostics <- pnhpp_density_diagnostics(reference, densities, group)
  lambda <- composite$lambda
  kde$lambda.mean <- ontophylo::make_postPois_KDE(kde$Maps.mean.norm, lambda, "Mean")
  intensity_field <- "lambda.mean"
  if (loess_valid) {
    kde$lambda.mean.loess <- ontophylo::make_postPois_KDE(kde$Maps.mean.loess.norm, lambda, "Mean")
    intensity_field <- "lambda.mean.loess"
  }
  intensity <- kde[[intensity_field]]
  values <- unlist(intensity, use.names = FALSE)
  integral <- sum(values * durations)
  stopifnot(all(is.finite(values)), all(values >= 0), abs(integral - lambda$Mean) < 1e-8 * max(1, lambda$Mean))
  diagnostics <- refinement_diagnostics(reference, kde, path_data, bandwidth, lambda, group)
  root <- diagnostics$endpoints[diagnostics$endpoints$start_time == 0, ]
  summary <- data.frame(group = group, resolution = composite$settings$resolution,
    add_psd = add_psd, characters = length(composite$settings$character_ids),
    maps = 100L, bandwidth = bandwidth, minimum_bins = min(lengths(reference$maps)),
    loess_valid = loess_valid, loess_error = loess_error, intensity_field = intensity_field,
    kernel_root_min = min(root$kernel_start), kernel_root_max = max(root$kernel_start),
    maximum_exact_kernel_node_jump = max(abs(diagnostics$jumps$kernel_exact_jump)),
    maximum_kernel_plot_join_jump = max(abs(diagnostics$jumps$kernel_plot_join_jump)),
    composite_count_mean = mean(composite$map_transition_counts),
    original_count_mean = mean(composite$original_transition_counts),
    count_retention = sum(composite$map_transition_counts) / sum(composite$original_transition_counts),
    integrated_rate = integral, gamma_mean = lambda$Mean,
    kernel_integral = sum(kernel * durations), seconds = proc.time()[["elapsed"]] - started,
    warnings = paste(warnings, collapse = " | "))
  result <- list(fingerprint = fingerprint, settings = settings, group = group,
    character_ids = composite$settings$character_ids, sample_ids = composite$settings$sample_ids,
    selected_map_hashes = composite$settings$selected_map_hashes,
    resolution = composite$settings$resolution, add_psd = add_psd,
    smoothing = if (loess_valid) "paper_loess" else "kernel", loess_valid = loess_valid,
    loess_error = loess_error, intensity_field = intensity_field,
    reference = reference, KDE = kde, lambda = lambda, bandwidth = bandwidth,
    bandwidths = bandwidths, map_transition_counts = composite$map_transition_counts,
    original_transition_counts = composite$original_transition_counts,
    integrated_rate = integral, density_diagnostics = density_diagnostics,
    endpoint_diagnostics = diagnostics, summary = summary, warnings = warnings,
    contmap = ontophylo::make_contMap_KDE(reference, intensity),
    edgeplot = ontophylo::edge_profiles4plotting(reference, intensity))
  refinement_save(result, file)
  write.csv(density_diagnostics, file.path(directory, paste0(group, "-density-diagnostics.csv")), row.names = FALSE)
  write.csv(diagnostics$endpoints, file.path(directory, paste0(group, "-endpoint-diagnostics.csv")), row.names = FALSE)
  write.csv(diagnostics$jumps, file.path(directory, paste0(group, "-node-jumps.csv")), row.names = FALSE)
  write.csv(summary, file.path(directory, paste0(group, "-summary.csv")), row.names = FALSE)
  summary
}

if (sys.nframe() == 0L) {
  source("analyses/reconstruction/runtime.R")
  source("analyses/reconstruction/05_pnhpp.R")
  source("analyses/reconstruction/08_run_pnhpp.R")
  arguments <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(arguments) %in% 2:3, arguments[1] %in% c("savimatrix", "silva_moreira"),
    arguments[2] %in% c("pilot", "full", "prepare", "unit", "collect", "compare"))
  dataset <- arguments[1]
  mode <- arguments[2]
  root <- file.path("results/reconstruction", dataset)
  outdir <- file.path(root, "pnhpp_refinement")
  dir.create(file.path(outdir, "composites"), recursive = TRUE, showWarnings = FALSE)
  if (mode == "prepare") {
    refinement_prepare(root, outdir)
    quit(save = "no", status = 0L)
  }
  if (mode == "collect") {
    print(refinement_collect(outdir))
    refinement_compare(root)
    quit(save = "no", status = 0L)
  }
  if (mode == "compare") {
    refinement_compare(root)
    quit(save = "no", status = 0L)
  }
  if (mode == "unit") {
    metadata <- readRDS(file.path(outdir, "selection-cache-metadata.rds"))
    task <- if (length(arguments) == 3L) arguments[3] else Sys.getenv("SLURM_ARRAY_TASK_ID")
    if (task %in% names(metadata$groups)) {
      group <- task
    } else {
      task <- as.integer(task)
      stopifnot(length(task) == 1L, !is.na(task), task %in% seq_along(metadata$groups))
      group <- names(metadata$groups)[task]
    }
    prepared <- refinement_read_cache(outdir, group)
    composite <- refinement_composite(prepared, group, metadata$groups[[group]], 4000L,
      file.path(outdir, "composites"))
    print(refinement_estimate(composite, TRUE, file.path(outdir, "res4000_psd1")))
    quit(save = "no", status = 0L)
  }
  prepared <- read_pnhpp_selection(root, "pnhpp_refinement")
  refinement_save(prepared$provenance, file.path(outdir, "source-metadata.rds"))
  write.csv(prepared$provenance$selection, file.path(outdir, "source-selection.csv"), row.names = FALSE)
  groups <- prepared$groups
  groups$whole_phenome <- names(prepared$character_maps)
  resolutions <- 4000L
  psd_options <- TRUE
  if (mode == "pilot") {
    group <- if (dataset == "savimatrix") "abdomen" else "female_palp"
    groups <- groups[group]
    resolutions <- c(500L, 4000L)
    psd_options <- c(FALSE, TRUE)
  }
  manifest <- data.frame()
  for (group in names(groups)) {
    for (resolution in resolutions) {
      composite <- refinement_composite(prepared, group, groups[[group]], resolution,
        file.path(outdir, "composites"))
      for (add_psd in psd_options) {
        directory <- file.path(outdir, paste0("res", resolution, "_psd", as.integer(add_psd)))
        summary <- refinement_estimate(composite, add_psd, directory)
        manifest <- rbind(manifest, summary)
        write.csv(manifest, file.path(outdir, paste0(mode, "-manifest.csv")), row.names = FALSE)
      }
      rm(composite)
      gc(verbose = FALSE)
    }
  }
}
