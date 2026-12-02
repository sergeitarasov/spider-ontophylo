# Fixed resolution / reflected-pseudodata comparison. Run inference on Roihu.
# Rscript analyses/reconstruction/17_refine_pnhpp.R savimatrix pilot
# Rscript analyses/reconstruction/17_refine_pnhpp.R silva_moreira pilot
# The full mode uses res=4000, add.psd=TRUE; launch after reviewing the pilot.
# Original fits, histories, pnhpp/, and pnhpp_kernel/ are never overwritten.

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
  stopifnot(length(arguments) == 2L, arguments[1] %in% c("savimatrix", "silva_moreira"),
    arguments[2] %in% c("pilot", "full"))
  dataset <- arguments[1]
  mode <- arguments[2]
  root <- file.path("results/reconstruction", dataset)
  outdir <- file.path(root, "pnhpp_refinement")
  prepared <- read_pnhpp_selection(root, "pnhpp_refinement")
  dir.create(file.path(outdir, "composites"), recursive = TRUE, showWarnings = FALSE)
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
