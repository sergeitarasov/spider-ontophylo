# Optional continuous-rate reconstruction. Source this file on Roihu, then call
# reconstruct_pnhpp(tree, character_maps, groups, outdir).
# character_maps: named list, character -> equal-length list of full simmaps.
# groups: disjoint named list of retained character IDs; whole_phenome is added.
# Default settings reproduce the empirical Hymenoptera pNHPP stage.

pnhpp_density_diagnostics <- function(reference, densities, group) {
  durations <- unlist(reference$maps, use.names = FALSE)
  diagnostics <- data.frame()
  for (stage in names(densities)) {
    values <- unlist(densities[[stage]], use.names = FALSE)
    stopifnot(length(values) == length(durations))
    finite <- is.finite(values)
    positive <- finite & values > 0
    negative <- finite & values < 0
    positive_mass <- sum(values[positive] * durations[positive])
    negative_mass <- -sum(values[negative] * durations[negative])
    mass_ratio <- if (positive_mass > 0) negative_mass / positive_mass else NA_real_
    if (positive_mass == 0 && negative_mass > 0) mass_ratio <- Inf
    diagnostics <- rbind(diagnostics, data.frame(group = group, density = stage,
      minimum_finite = if (any(finite)) min(values[finite]) else NA_real_,
      maximum_finite = if (any(finite)) max(values[finite]) else NA_real_,
      values = length(values), nonfinite_count = sum(!finite),
      negative_count = sum(values < 0, na.rm = TRUE),
      finite_positive_mass = positive_mass, finite_negative_mass = negative_mass,
      negative_to_positive_mass = mass_ratio))
  }
  diagnostics
}

reconstruct_pnhpp <- function(tree, character_maps, groups, outdir,
                              n_samples = 100L, res = 500L,
                              b_width = "bw.nrd", resume = TRUE,
                              smoothing = c("paper_loess", "kernel")) {
  smoothing <- match.arg(smoothing)
  required <- c("discr_Simmap", "paramo", "merge_tree_cat_list",
                "path_hamming_over_trees_KDE", "make_data_NHPP_KDE_Markov_kernel",
                "estimate_edge_KDE", "loess_smoothing_KDE", "normalize_KDE",
                "make_postPois_KDE", "make_contMap_KDE", "edge_profiles4plotting")
  if (!requireNamespace("ontophylo", quietly = TRUE)) stop("OntoPhylo is not installed.")
  stopifnot(all(required %in% getNamespaceExports("ontophylo")),
            inherits(tree, "phylo"), ape::is.rooted(tree), ape::is.ultrametric(tree),
            is.list(character_maps), length(character_maps) > 0L,
            !is.null(names(character_maps)), !anyNA(names(character_maps)),
            !anyDuplicated(names(character_maps)), all(nzchar(names(character_maps))),
            is.list(groups), length(groups) > 0L, !is.null(names(groups)),
            !anyDuplicated(names(groups)), !"whole_phenome" %in% names(groups),
            all(grepl("^[A-Za-z0-9_]+$", names(groups))),
            length(n_samples) == 1L, n_samples >= 1L, n_samples == as.integer(n_samples),
            length(res) == 1L, res >= 2L, res == as.integer(res),
            identical(b_width, "bw.nrd"), is.logical(resume), length(resume) == 1L)
  ids <- names(character_maps)
  group_ids <- unlist(groups, use.names = FALSE)
  stopifnot(!anyDuplicated(group_ids), setequal(group_ids, ids))
  for (group in names(groups)) stopifnot(is.character(groups[[group]]), length(groups[[group]]) > 0L)
  n_maps <- length(character_maps[[1]])
  map_names <- names(character_maps[[1]])
  stopifnot(n_maps >= n_samples, n_maps %% n_samples == 0L)
  sample_indices <- as.integer(seq(n_maps / n_samples, n_maps, by = n_maps / n_samples))
  stopifnot(length(sample_indices) == n_samples, !anyDuplicated(sample_indices))
  selected <- vector("list", length(ids))
  names(selected) <- ids
  map_hashes <- character(length(ids))
  names(map_hashes) <- ids

  for (character_id in ids) {
    maps <- character_maps[[character_id]]
    stopifnot(length(maps) == n_maps, identical(names(maps), map_names))
    maps <- maps[sample_indices]
    for (sample in seq_along(maps)) {
      map <- maps[[sample]]
      stopifnot(inherits(map, "phylo"), identical(map$edge, tree$edge),
                identical(map$tip.label, tree$tip.label),
                isTRUE(all.equal(map$edge.length, tree$edge.length, tolerance = 1e-12)),
                length(map$maps) == nrow(tree$edge))
      for (edge in seq_len(nrow(tree$edge))) {
        segment <- map$maps[[edge]]
        stopifnot(length(segment) > 0L, all(is.finite(segment)), all(segment > 0),
                  !is.null(names(segment)), !anyNA(names(segment)), all(nzchar(names(segment))),
                  abs(sum(segment) - tree$edge.length[edge]) < 1e-8 * max(1, tree$edge.length[edge]))
      }
    }
    selected[[character_id]] <- maps
    map_hashes[character_id] <- digest::digest(maps, algo = "sha256")
  }

  settings <- list(n_maps = n_maps, n_samples = n_samples, sample_indices = sample_indices,
    sample_ids = map_names[sample_indices], smoothing = smoothing,
    resolution = res, bandwidth = b_width, package_version = as.character(utils::packageVersion("ontophylo")),
    tree = tree, groups = groups, selected_map_hashes = map_hashes,
    wrapper_hash = digest::digest(body(reconstruct_pnhpp), algo = "sha256"),
    density_diagnostic_hash = digest::digest(body(pnhpp_density_diagnostics), algo = "sha256"))
  fingerprint <- digest::digest(settings, algo = "sha256")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  metadata_file <- file.path(outdir, "run-metadata.rds")
  if (file.exists(metadata_file)) {
    previous <- readRDS(metadata_file)
    if (!resume || !identical(previous$fingerprint, fingerprint)) {
      stop("Existing pNHPP output uses different inputs/settings; use a new output directory.")
    }
  } else {
    saveRDS(list(fingerprint = fingerprint, settings = settings), metadata_file)
  }

  # PARAMO concatenates labels. Single-symbol codes retain one position per
  # character even if source/fitted states have labels such as 01, 10 or present.
  symbols <- c(as.character(0:9), LETTERS, letters)
  encoding <- data.frame(character_id = character(), state = character(), token = character())
  for (character_id in ids) {
    states <- character()
    for (map in selected[[character_id]]) {
      for (segment in map$maps) states <- union(states, names(segment))
    }
    states <- sort(states)
    if (length(states) > length(symbols)) stop("More than 62 states in ", character_id, "; specify a safe encoding.")
    tokens <- symbols[seq_along(states)]
    encoding <- rbind(encoding, data.frame(character_id = character_id, state = states, token = tokens))
    for (sample in seq_along(selected[[character_id]])) {
      map <- selected[[character_id]][[sample]]
      for (edge in seq_along(map$maps)) names(map$maps[[edge]]) <- tokens[match(names(map$maps[[edge]]), states)]
      if (!is.null(map$mapped.edge)) colnames(map$mapped.edge) <- tokens[match(colnames(map$mapped.edge), states)]
      selected[[character_id]][[sample]] <- ontophylo::discr_Simmap(map, res = res)
    }
    class(selected[[character_id]]) <- c("multiSimmap", "multiPhylo")
  }
  write.csv(encoding, file.path(outdir, "state-encoding.csv"), row.names = FALSE)
  groups$whole_phenome <- ids
  manifest <- data.frame(group = names(groups), characters = lengths(groups),
    maps = n_samples, smoothing = smoothing, bandwidth = NA_real_, seconds = NA_real_, status = "pending",
    file = paste0(names(groups), ".rds"), warning = "", error = "")

  # Work sequentially so only one composite unit and its path tables occupy RAM.
  for (group in names(groups)) {
    row <- match(group, manifest$group)
    output_file <- file.path(outdir, manifest$file[row])
    if (resume && file.exists(output_file)) {
      cached <- readRDS(output_file)
      if (!identical(cached$fingerprint, fingerprint) || !identical(cached$group, group)) {
        stop("Incompatible pNHPP checkpoint: ", output_file)
      }
      manifest$bandwidth[row] <- cached$bandwidth
      manifest$status[row] <- "reused"
      manifest$warning[row] <- paste(cached$warnings, collapse = " | ")
      rm(cached)
      write.csv(manifest, file.path(outdir, "pnhpp-manifest.csv"), row.names = FALSE)
      next
    }
    started <- proc.time()[["elapsed"]]
    warnings <- character()
    message("pNHPP: ", group, " (", length(groups[[group]]), " characters)")
    result <- tryCatch(withCallingHandlers({
      query <- setNames(list(groups[[group]]), group)
      combined <- ontophylo::paramo(query, selected[groups[[group]]], ntrees = n_samples)[[1]]
      for (sample in seq_along(combined)) {
        if (!is.list(combined[[sample]]$maps) || length(combined[[sample]]$maps) != nrow(tree$edge)) {
          stop("PARAMO simplified equal-length edge maps into a matrix; composite state labels are invalid.")
        }
        for (segment in combined[[sample]]$maps) {
          stopifnot(all(nchar(names(segment)) == length(groups[[group]])))
        }
      }
      reference <- ontophylo::discr_Simmap(combined[[1]], res = res)
      merged <- ontophylo::merge_tree_cat_list(combined)
      rm(combined)
      hamming <- ontophylo::path_hamming_over_trees_KDE(merged)
      path_data <- ontophylo::make_data_NHPP_KDE_Markov_kernel(hamming, add.psd = FALSE)

      # Retain the paper's patched bandwidth rule: use terminal paths with
      # more than three pooled event entries, then average their bw.nrd values.
      terminal_edges <- match(seq_len(ape::Ntip(tree)), tree$edge[, 2])
      bandwidths <- data.frame(edge = terminal_edges, event_entries = 0L, bandwidth = NA_real_)
      for (i in seq_along(terminal_edges)) {
        events <- path_data[[terminal_edges[i]]]
        bandwidths$event_entries[i] <- length(events)
        if (length(events) > 3L) bandwidths$bandwidth[i] <- stats::bw.nrd(events)
      }
      eligible <- bandwidths$event_entries > 3L
      if (!any(eligible) || any(!is.finite(bandwidths$bandwidth[eligible])) ||
          any(bandwidths$bandwidth[eligible] <= 0)) stop("No valid paper-rule bandwidth for ", group)
      bandwidth <- mean(bandwidths$bandwidth[eligible])
      kde <- ontophylo::estimate_edge_KDE(reference, Path.data = path_data, h = bandwidth)
      # Gamma scaling counts composite events identically in both methods.
      counts <- integer(length(merged))
      for (sample in seq_along(merged)) {
        for (segment in merged[[sample]]$maps) counts[sample] <- counts[sample] + length(segment) - 1L
      }
      shape <- 0.01 + sum(counts)
      rate <- 0.01 + length(counts)
      lambda <- list(Mean = shape / rate, SD = sqrt(shape / rate^2),
        Q_2.5 = stats::qgamma(0.025, shape = shape, rate = rate),
        Q_97.5 = stats::qgamma(0.975, shape = shape, rate = rate))
      density_diagnostics <- pnhpp_density_diagnostics(reference, list(kernel = kde$Maps.mean), group)
      diagnostic_csv <- file.path(outdir, paste0(group, "-density-diagnostics.csv"))
      write.csv(density_diagnostics, diagnostic_csv, row.names = FALSE)

      # Preserve the expensive upstream result before optional smoothing.
      presmoothing_file <- file.path(outdir, paste0(group, "-presmoothing.rds"))
      temporary_file <- tempfile(".presmoothing-", tmpdir = outdir)
      saveRDS(list(fingerprint = fingerprint, group = group, smoothing = smoothing,
        character_ids = groups[[group]], sample_indices = sample_indices,
        sample_ids = map_names[sample_indices], resolution = res,
        bandwidth = bandwidth, bandwidths = bandwidths, reference = reference,
        KDE = kde, lambda = lambda, map_transition_counts = counts,
        diagnostics = density_diagnostics, warnings = warnings), temporary_file)
      stopifnot(file.rename(temporary_file, presmoothing_file))
      raw_kernel <- unlist(kde$Maps.mean, use.names = FALSE)
      normalized_kernel <- unlist(kde$Maps.mean.norm, use.names = FALSE)
      if (any(!is.finite(raw_kernel)) || any(raw_kernel < 0) || !any(raw_kernel > 0) ||
          any(!is.finite(normalized_kernel)) || any(normalized_kernel < 0)) {
        stop("Invalid kernel density for ", group, "; inspect the pre-smoothing checkpoint. No clipping was applied.")
      }
      kernel_integral <- 0
      for (edge in seq_along(reference$maps)) {
        kernel_integral <- kernel_integral + sum(reference$maps[[edge]] * kde$Maps.mean.norm[[edge]])
      }
      stopifnot(is.finite(kernel_integral), abs(kernel_integral - 1) < 1e-8)
      kde$lambda.mean <- ontophylo::make_postPois_KDE(kde$Maps.mean.norm, lambda, lambda.post.stat = "Mean")
      intensity_field <- "lambda.mean"

      if (smoothing == "paper_loess") {
        smooth_attempt <- tryCatch(ontophylo::loess_smoothing_KDE(reference, kde), error = function(e) e)
        if (inherits(smooth_attempt, "error")) {
          saveRDS(list(fingerprint = fingerprint, group = group, smoothing = smoothing,
            error = conditionMessage(smooth_attempt), warnings = warnings,
            presmoothing_file = presmoothing_file),
            file.path(outdir, paste0(group, "-smoothing-error.rds")))
          stop(conditionMessage(smooth_attempt))
        }
        kde$Maps.mean.loess <- smooth_attempt
        smoothed <- unlist(kde$Maps.mean.loess, use.names = FALSE)
        density_diagnostics <- pnhpp_density_diagnostics(reference,
          list(kernel = kde$Maps.mean, loess = kde$Maps.mean.loess), group)
        write.csv(density_diagnostics, diagnostic_csv, row.names = FALSE)
        if (any(!is.finite(smoothed)) || any(smoothed < 0) || !any(smoothed > 0)) {
          diagnostic_file <- file.path(outdir, paste0(group, "-density-diagnostics.rds"))
          temporary_file <- tempfile(".density-", tmpdir = outdir)
          saveRDS(list(fingerprint = fingerprint, group = group, character_ids = groups[[group]],
            sample_indices = sample_indices, sample_ids = map_names[sample_indices],
            resolution = res, bandwidth = bandwidth, bandwidths = bandwidths,
            reference = reference, KDE = kde, diagnostics = density_diagnostics,
            warnings = warnings, note = "Raw kernel and unconstrained LOESS densities; no clipping or substitution."),
            temporary_file)
          stopifnot(file.rename(temporary_file, diagnostic_file))
          stop("Nonfinite, negative or wholly zero smoothed density for ", group,
            " (minimum finite value ", density_diagnostics$minimum_finite[density_diagnostics$density == "loess"],
            "); no clipping or bandwidth substitution was applied.")
        }
        kde$Maps.mean.loess.norm <- ontophylo::normalize_KDE(reference, kde$Maps.mean.loess)
        kde$lambda.mean.loess <- ontophylo::make_postPois_KDE(kde$Maps.mean.loess.norm, lambda, lambda.post.stat = "Mean")
        intensity_field <- "lambda.mean.loess"
      }
      intensity <- kde[[intensity_field]]
      values <- unlist(intensity, use.names = FALSE)
      stopifnot(all(is.finite(values)), all(values >= 0))
      integral <- 0
      for (edge in seq_along(reference$maps)) {
        integral <- integral + sum(reference$maps[[edge]] * intensity[[edge]])
      }
      stopifnot(is.finite(integral), abs(integral - lambda$Mean) < 1e-8 * max(1, lambda$Mean))
      contmap <- ontophylo::make_contMap_KDE(reference, intensity)
      edgeplot <- ontophylo::edge_profiles4plotting(reference, intensity)
      list(fingerprint = fingerprint, group = group, character_ids = groups[[group]],
        smoothing = smoothing, intensity_field = intensity_field,
        sample_indices = sample_indices, sample_ids = map_names[sample_indices],
        resolution = res, bandwidth = bandwidth,
        bandwidths = bandwidths, density_diagnostics = density_diagnostics,
        stm = merged, hamming = hamming, path_data = path_data,
        KDE = kde, lambda = lambda, map_transition_counts = counts,
        integrated_rate = integral, kernel_normalized_integral = kernel_integral,
        presmoothing_file = presmoothing_file, contmap = contmap, edgeplot = edgeplot)
    }, warning = function(w) {
      warnings <<- unique(c(warnings, conditionMessage(w)))
      invokeRestart("muffleWarning")
    }), error = function(e) e)
    manifest$seconds[row] <- proc.time()[["elapsed"]] - started
    manifest$warning[row] <- paste(warnings, collapse = " | ")
    if (inherits(result, "error")) {
      manifest$status[row] <- "failed"
      manifest$error[row] <- conditionMessage(result)
    } else {
      result$warnings <- warnings
      manifest$bandwidth[row] <- result$bandwidth
      manifest$status[row] <- "complete"
      saveRDS(result, output_file)
    }
    write.csv(manifest, file.path(outdir, "pnhpp-manifest.csv"), row.names = FALSE)
    rm(result)
    gc(verbose = FALSE)
  }
  if (any(manifest$status == "failed")) {
    stop("pNHPP failed for ", paste(manifest$group[manifest$status == "failed"], collapse = ", "),
         ". Inspect pnhpp-manifest.csv; completed units are retained.")
  }
  invisible(manifest)
}
