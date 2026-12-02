# Continuous reconstruction follows validated branch-rate QC. Source this file
# to inspect the loader without starting inference; run its CLI only on Roihu.

pnhpp_duration_guard <- function(segment, edge_length, Q) {
  terminal_state <- names(segment)[length(segment)]
  stopifnot(terminal_state %in% rownames(Q), terminal_state %in% colnames(Q))
  exit_rate <- -Q[terminal_state, terminal_state]
  stopifnot(is.finite(exit_rate), exit_rate >= 0)
  preceding_duration <- sum(segment[-length(segment)])
  epsilon <- .Machine$double.eps
  unit_roundoff <- epsilon / 2
  # P(exponential waiting time > wait_limit) = epsilon. The original draw is
  # unrecorded; this conservative envelope is not a deterministic tail bound.
  wait_limit <- if (exit_rate > 0) -log(epsilon) / exit_rate else edge_length
  operations <- 2 * length(segment) + 6
  stopifnot(operations * unit_roundoff < 1, is.finite(wait_limit))
  gamma <- operations * unit_roundoff / (1 - operations * unit_roundoff)
  # Cover both evaluations of the equivalent terminal-duration expression and
  # the duration-sum comparison, using magnitudes before cancellation.
  cancellation_guard <- gamma * (2 * wait_limit + 3 * preceding_duration + 3 * edge_length)
  relative_guard <- 1e-8 * max(1, edge_length)
  list(terminal_state = terminal_state, exit_rate = exit_rate, wait_limit = wait_limit,
    cancellation_guard = cancellation_guard, relative_guard = relative_guard,
    allowed_error = max(relative_guard, cancellation_guard))
}

write_pnhpp_duration_audit <- function(root, adjustments, summaries, input_manifest,
                                      output_subdirectory = "pnhpp") {
  stopifnot(output_subdirectory %in% c("pnhpp", "pnhpp_kernel", "pnhpp_refinement"))
  directory <- file.path(root, output_subdirectory, "diagnostics")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  adjustment_table <- data.frame(character_id = character(), original_map_id = character(),
    source_edge_index = integer(), edge_key = character(), edge_length = numeric(),
    terminal_before = numeric(), terminal_after = numeric(), adjustment = numeric(),
    segment_sum_before = numeric(), segment_sum_after = numeric(),
    mapped_sum_before = numeric(), mapped_sum_after = numeric(), terminal_state = character(),
    terminal_exit_rate = numeric(), exponential_wait_limit = numeric(),
    cancellation_guard = numeric(), relative_guard = numeric(), allowed_error = numeric())
  if (length(adjustments)) adjustment_table <- do.call(rbind, adjustments)
  paths <- file.path(directory, c("terminal-duration-adjustments.csv",
    "terminal-duration-summary.csv", "terminal-duration-metadata.rds"))
  write.csv(adjustment_table, paths[1], row.names = FALSE)
  write.csv(do.call(rbind, summaries), paths[2], row.names = FALSE)
  saveRDS(list(input_manifest = input_manifest,
    relative_guard = "abs(error) < 1e-8 * max(1, edge length)",
    cancellation_guard = "u=eps/2; W=-log(eps)/q (or L for q=0); m=2*nsegments+6; gamma=m*u/(1-m*u); bound=gamma*(2*W+3*sum(preceding)+3*L)",
    acceptance = "abs(error) < max(relative_guard, cancellation_guard); exact source state-duration sums; positive terminal remainder",
    tail_probability = .Machine$double.eps,
    tail_note = "The unrecorded exponential wait has probability eps of exceeding W. Errors beyond the resulting conservative bound stop validation.",
    guard_hash = digest::digest(body(pnhpp_duration_guard), algo = "sha256"),
    correction = "terminal duration = edge length - sum(preceding durations)",
    scope = "Derived pNHPP copies only; internal transitions, states and original files unchanged.",
    arithmetic_origin = "phytools 2.5.2 sch: dt[last] - sum(dt) + t can cancel large terminal waiting times."),
    paths[3])
  hashes <- character(length(paths))
  for (i in seq_along(paths)) hashes[i] <- digest::digest(file = paths[i], algo = "sha256")
  data.frame(file = paths, sha256 = hashes)
}

read_pnhpp_selection <- function(root, output_subdirectory = "pnhpp") {
  stopifnot(output_subdirectory %in% c("pnhpp", "pnhpp_kernel", "pnhpp_refinement"))
  files <- file.path(root, c("inputs.rds", "retained-characters.csv",
    "group_branch_rates.rds", "group-rate-metadata.rds"))
  stopifnot(all(file.exists(files)))
  hashes <- character(length(files))
  for (i in seq_along(files)) hashes[i] <- digest::digest(file = files[i], algo = "sha256")
  input_manifest <- data.frame(file = files, sha256 = hashes)
  inputs <- readRDS(files[1])
  retained <- read.csv(files[2], stringsAsFactors = FALSE)
  metadata <- readRDS(files[4])
  stopifnot(identical(metadata$input_sha256, hashes[1]),
    identical(metadata$retained_character_sha256, hashes[2]),
    identical(metadata$group_rates_sha256, hashes[3]),
    identical(metadata$tree, inputs$tree), identical(metadata$dataset, inputs$dataset),
    identical(metadata$retained_character_ids, retained$character_id),
    !anyDuplicated(retained$character_id), !anyNA(retained$character_id),
    !anyNA(retained$group), all(nzchar(retained$group)),
    inputs$settings$n_stm == 1000L)
  annotation <- inputs$characters
  retained_rows <- match(retained$character_id, annotation$character_id)
  stopifnot(!anyNA(retained_rows),
    identical(retained$group, annotation$group[retained_rows]))
  for (field in c("map_file_manifest", "map_chunk_manifest")) {
    manifest <- metadata[[field]]
    stopifnot(is.data.frame(manifest),
      all(c("character_id", "file", "sha256") %in% names(manifest)),
      !anyNA(manifest), !anyDuplicated(manifest$file))
  }
  stopifnot(!anyDuplicated(metadata$map_file_manifest$character_id))
  groups <- list()
  for (group in unique(annotation$group)) {
    groups[[group]] <- retained$character_id[retained$group == group]
    if (!length(groups[[group]])) stop("No retained characters for group: ", group)
  }
  selected <- seq(10L, 1000L, by = 10L)
  selection <- data.frame(selected_position = seq_along(selected),
    original_map_index = selected, original_map_id = paste0("map_", selected))
  tree <- inputs$tree
  edge_keys <- paste(tree$edge[, 1], tree$edge[, 2], sep = "_")
  stopifnot(!anyDuplicated(edge_keys))
  control <- list(inapplicable = "missing", constant = "error", keep_fits = TRUE)
  character_maps <- list()
  map_manifest <- data.frame()
  chunk_manifest <- data.frame()
  selected_hashes <- character(length(retained$character_id))
  names(selected_hashes) <- retained$character_id
  duration_adjustments <- list()
  duration_summaries <- list()

  for (id in retained$character_id) {
    message("pNHPP map selection: ", id)
    map_file <- file.path(root, "maps", id, "mapped.rds")
    source_row <- match(id, metadata$map_file_manifest$character_id)
    stopifnot(!is.na(source_row), file.exists(map_file))
    source <- metadata$map_file_manifest[source_row, , drop = FALSE]
    stopifnot(identical(normalizePath(source$file), normalizePath(map_file)))
    map_hash <- digest::digest(file = map_file, algo = "sha256")
    stopifnot(identical(source$sha256, map_hash))
    mapped <- readRDS(map_file)
    stopifnot(inherits(mapped, "ontophylo_stm"), identical(names(mapped$characters), id),
      identical(mapped$settings$seed, as.integer(inputs$settings$seed + 1L)),
      identical(mapped$settings$store, "both"), mapped$settings$n_stm == 1000L)
    item <- mapped$characters[[id]]
    stopifnot(identical(item$status, "ok"), item$n_maps == 1000L,
      length(item$files) > 0L, !anyDuplicated(item$files))
    fit_file <- file.path(root, "fits", id, "fit.rds")
    fit_hash <- digest::digest(file = fit_file, algo = "sha256")
    stopifnot(identical(mapped$pipeline$fit_file_sha256, fit_hash))
    fitted <- readRDS(fit_file)
    expected_signature <- digest::digest(list(tree = tree,
      data = inputs$data[, id, drop = FALSE], models = inputs$settings$models,
      root_p = inputs$settings$root_p, criterion = inputs$settings$criterion,
      nstarts = inputs$settings$nstarts, seed = inputs$settings$seed, control = control),
      algo = "sha256")
    stopifnot(inherits(fitted, "ontophylo_fit"), identical(names(fitted$characters), id),
      all(fitted$status$status == "ok"),
      identical(fitted$pipeline$fit_signature, expected_signature),
      identical(mapped$pipeline$fit_signature, expected_signature))
    fit <- fitted$characters[[id]]
    # Match the pinned devel mapping fingerprint without calling private APIs.
    expected_chunk_fingerprint <- digest::digest(list(mapped$tree, id, fit$Q_matrix,
      fit$tips_prior, fit$root_p, fit$index_matrix, mapped$settings$seed,
      mapped$settings$store, mapped$versions), algo = "sha256")
    mapped_keys <- paste(mapped$tree$edge[, 1], mapped$tree$edge[, 2], sep = "_")
    edge_order <- match(edge_keys, mapped_keys)
    stopifnot(identical(mapped$tree$tip.label, tree$tip.label),
      length(mapped_keys) == length(edge_keys), !anyDuplicated(mapped_keys), !anyNA(edge_order),
      max(abs(mapped$tree$edge.length[edge_order] - tree$edge.length)) < 1e-10)
    source_chunks <- metadata$map_chunk_manifest[metadata$map_chunk_manifest$character_id == id, ]
    stopifnot(length(item$files) == nrow(source_chunks),
      setequal(normalizePath(item$files), normalizePath(source_chunks$file)))
    maps <- vector("list", length(selected))
    names(maps) <- selection$original_map_id
    duration_summary <- data.frame(character_id = id, maps_checked = 0L, edges_adjusted = 0L,
      maximum_absolute_segment_error_before = 0, maximum_scaled_segment_error_before = 0,
      maximum_absolute_mapped_error_before = 0, maximum_absolute_segment_error_after = 0,
      maximum_scaled_segment_error_after = 0, maximum_absolute_mapped_error_after = 0,
      edges_exceeding_relative_guard = 0L, maximum_cancellation_guard = 0,
      maximum_error_to_allowed_guard = 0, source_state_summaries_match = TRUE,
      status = "complete")
    completed <- 0L
    for (file in item$files) {
      chunk_row <- match(normalizePath(file), normalizePath(source_chunks$file))
      chunk_hash <- digest::digest(file = file, algo = "sha256")
      stopifnot(identical(chunk_hash, source_chunks$sha256[chunk_row]))
      # Only one disk chunk is loaded at a time; keep just the requested maps.
      chunk <- readRDS(file)
      stopifnot(identical(chunk$fingerprint, expected_chunk_fingerprint),
        chunk$first == completed + 1L, chunk$last >= chunk$first, chunk$last <= 1000L)
      chunk_indices <- seq.int(chunk$first, chunk$last)
      chunk_ids <- paste0("map_", chunk_indices)
      stopifnot(is.list(chunk$maps), length(chunk$maps) == length(chunk_indices),
        identical(names(chunk$maps), chunk_ids), is.matrix(chunk$branch_counts),
        identical(dim(chunk$branch_counts), c(nrow(tree$edge), length(chunk_indices))),
        identical(colnames(chunk$branch_counts), chunk_ids))
      use <- selected[selected >= chunk$first & selected <= chunk$last]
      for (original_index in use) {
        position <- match(original_index, selected)
        chunk_position <- original_index - chunk$first + 1L
        map <- chunk$maps[[chunk_position]]
        stopifnot(inherits(map, "phylo"), identical(map$tip.label, tree$tip.label),
          identical(map$edge, mapped$tree$edge),
          isTRUE(all.equal(map$edge.length, mapped$tree$edge.length, tolerance = 1e-12)),
          length(map$maps) == nrow(tree$edge), is.matrix(map$mapped.edge),
          nrow(map$mapped.edge) == nrow(tree$edge))
        counts <- integer(nrow(tree$edge))
        segment_sums <- numeric(nrow(tree$edge))
        terminal_before <- numeric(nrow(tree$edge))
        terminal_remainder <- numeric(nrow(tree$edge))
        terminal_states <- character(nrow(tree$edge))
        terminal_exit_rates <- numeric(nrow(tree$edge))
        exponential_wait_limits <- numeric(nrow(tree$edge))
        cancellation_guards <- numeric(nrow(tree$edge))
        duration_tolerance <- numeric(nrow(tree$edge))
        source_state_durations <- matrix(0, nrow(map$edge), ncol(map$mapped.edge),
          dimnames = dimnames(map$mapped.edge))
        for (edge in seq_along(map$maps)) {
          segment <- map$maps[[edge]]
          labels <- names(segment)
          stopifnot(length(segment) > 0L, all(is.finite(segment)), all(segment > 0),
            !is.null(labels), !anyNA(labels), all(nzchar(labels)),
            all(labels %in% colnames(source_state_durations)),
            all(labels %in% rownames(fit$Q_matrix)))
          if (length(labels) > 1L) counts[edge] <- sum(labels[-1L] != labels[-length(labels)])
          segment_sums[edge] <- sum(segment)
          terminal_before[edge] <- segment[length(segment)]
          terminal_remainder[edge] <- map$edge.length[edge] - sum(segment[-length(segment)])
          guard <- pnhpp_duration_guard(segment, map$edge.length[edge], fit$Q_matrix)
          terminal_states[edge] <- guard$terminal_state
          terminal_exit_rates[edge] <- guard$exit_rate
          exponential_wait_limits[edge] <- guard$wait_limit
          cancellation_guards[edge] <- guard$cancellation_guard
          duration_tolerance[edge] <- guard$allowed_error
          # Match phytools smap's sequential accumulation exactly, including its
          # floating-point order, rather than a differently rounded grouped sum.
          for (j in seq_along(segment)) {
            state <- labels[j]
            source_state_durations[edge, state] <- source_state_durations[edge, state] + segment[j]
          }
        }
        mapped_sums <- rowSums(map$mapped.edge)
        mapped_error <- mapped_sums - map$edge.length
        segment_error <- segment_sums - map$edge.length
        numerical_scale <- pmax(1, map$edge.length)
        relative_tolerance <- 1e-8 * numerical_scale
        counts_match <- isTRUE(all(counts == chunk$branch_counts[, chunk_position]))
        source_states_match <- identical(unname(source_state_durations), unname(map$mapped.edge))
        durations_match <- isTRUE(all(abs(mapped_error) < duration_tolerance)) &&
          isTRUE(all(abs(segment_error) < duration_tolerance))
        positive_remainders <- isTRUE(all(is.finite(terminal_remainder) & terminal_remainder > 0))
        duration_summary$maps_checked <- duration_summary$maps_checked + 1L
        duration_summary$maximum_absolute_segment_error_before <- max(
          duration_summary$maximum_absolute_segment_error_before, abs(segment_error))
        duration_summary$maximum_scaled_segment_error_before <- max(
          duration_summary$maximum_scaled_segment_error_before, abs(segment_error) / numerical_scale)
        duration_summary$maximum_absolute_mapped_error_before <- max(
          duration_summary$maximum_absolute_mapped_error_before, abs(mapped_error))
        duration_summary$edges_exceeding_relative_guard <- duration_summary$edges_exceeding_relative_guard +
          sum(abs(segment_error) >= relative_tolerance | abs(mapped_error) >= relative_tolerance)
        duration_summary$maximum_cancellation_guard <- max(
          duration_summary$maximum_cancellation_guard, cancellation_guards)
        duration_summary$maximum_error_to_allowed_guard <- max(
          duration_summary$maximum_error_to_allowed_guard,
          abs(segment_error) / duration_tolerance, abs(mapped_error) / duration_tolerance)
        duration_summary$source_state_summaries_match <- duration_summary$source_state_summaries_match && source_states_match
        if (!counts_match || !source_states_match || !durations_match || !positive_remainders) {
          # Save the untouched map before any loader reordering. Segment totals
          # distinguish rounded histories from a stale mapped.edge summary.
          map_id <- paste0("map_", original_index)
          diagnostic_directory <- file.path(root, output_subdirectory, "diagnostics")
          dir.create(diagnostic_directory, recursive = TRUE, showWarnings = FALSE)
          prefix <- file.path(diagnostic_directory, paste0("map-validation-", id, "-", map_id))
          original_prefix <- prefix
          attempt <- 2L
          while (file.exists(paste0(prefix, ".rds"))) {
            prefix <- paste0(original_prefix, "-attempt-", attempt)
            attempt <- attempt + 1L
          }
          edge_diagnostics <- data.frame(character_id = id, original_map_id = map_id,
            source_edge_index = seq_len(nrow(map$edge)),
            edge_key = paste(map$edge[, 1], map$edge[, 2], sep = "_"),
            mapped_edge_rowname = if (is.null(rownames(map$mapped.edge))) NA_character_ else rownames(map$mapped.edge),
            input_edge_index = match(mapped_keys, edge_keys),
            edge_length = map$edge.length, mapped_sum = mapped_sums, segment_sum = segment_sums,
            mapped_error = mapped_error, segment_error = segment_error,
            relative_guard = relative_tolerance, cancellation_guard = cancellation_guards,
            allowed_error = duration_tolerance, terminal_state = terminal_states,
            terminal_exit_rate = terminal_exit_rates, exponential_wait_limit = exponential_wait_limits,
            terminal_remainder = terminal_remainder,
            counted_changes = counts, stored_changes = chunk$branch_counts[, chunk_position])
          diagnostic_file <- paste0(prefix, ".rds")
          temporary_file <- tempfile(".map-validation-", tmpdir = diagnostic_directory)
          saveRDS(list(character_id = id, original_map_index = original_index,
            original_map_id = map_id, source_chunk_file = file, source_chunk_sha256 = chunk_hash,
            source_map_file = map_file, source_map_sha256 = map_hash,
            input_manifest = input_manifest, map = map, source_tree = mapped$tree, input_tree = tree,
            input_edge_order = edge_order, edge_diagnostics = edge_diagnostics,
            state_durations_from_segments = source_state_durations,
            mapped_edge_minus_segments = map$mapped.edge - source_state_durations,
            mapped_sum_tolerance = duration_tolerance,
            tolerance_rule = "max(existing relative guard, Q- and machine-precision-based cancellation bound)",
            stage = "before_loader_edge_reordering_and_duration_correction"), temporary_file)
          stopifnot(file.rename(temporary_file, diagnostic_file))
          write.csv(edge_diagnostics, paste0(prefix, ".csv"), row.names = FALSE)
          duration_summary$status <- "failed_mapping_validation"
          duration_summaries[[id]] <- duration_summary
          write_pnhpp_duration_audit(root, duration_adjustments, duration_summaries,
            input_manifest, output_subdirectory)
          stop("Map validation failed before edge reordering: ", id, "/", map_id,
            "; maximum mapped.edge sum error = ", max(abs(mapped_error)),
            "; maximum segment sum error = ", max(abs(segment_sums - map$edge.length)),
            "; counts match = ", counts_match, "; exact source state sums = ", source_states_match,
            "; positive terminal remainders = ", positive_remainders,
            ". Saved untouched map and edge diagnostics: ", diagnostic_file)
        }
        # phytools sch() subtracts a potentially huge exponential waiting time
        # from a similar sum before adding the edge length. Use the algebraically
        # identical stable terminal remainder; every internal event stays fixed.
        segment_sums_after <- numeric(nrow(map$edge))
        rebuilt_mapped_edge <- matrix(0, nrow(map$edge), ncol(map$mapped.edge),
          dimnames = dimnames(map$mapped.edge))
        for (edge in seq_along(map$maps)) {
          original_segment <- map$maps[[edge]]
          segment <- original_segment
          stopifnot(all(is.finite(segment)), all(segment > 0),
            !is.null(names(segment)), !anyNA(names(segment)), all(nzchar(names(segment))),
            all(names(segment) %in% colnames(rebuilt_mapped_edge)))
          segment[length(segment)] <- terminal_remainder[edge]
          stopifnot(identical(names(segment), names(original_segment)),
            identical(segment[-length(segment)], original_segment[-length(original_segment)]))
          map$maps[[edge]] <- segment
          segment_sums_after[edge] <- sum(segment)
          for (j in seq_along(segment)) {
            state <- names(segment)[j]
            rebuilt_mapped_edge[edge, state] <- rebuilt_mapped_edge[edge, state] + segment[j]
          }
        }
        map$mapped.edge <- rebuilt_mapped_edge
        mapped_sums_after <- rowSums(map$mapped.edge)
        stopifnot(all(abs(segment_sums_after - map$edge.length) < relative_tolerance),
          all(abs(mapped_sums_after - map$edge.length) < relative_tolerance))
        changed <- which(terminal_remainder != terminal_before)
        if (length(changed)) {
          duration_adjustments[[length(duration_adjustments) + 1L]] <- data.frame(character_id = id,
            original_map_id = paste0("map_", original_index), source_edge_index = changed,
            edge_key = paste(map$edge[changed, 1], map$edge[changed, 2], sep = "_"),
            edge_length = map$edge.length[changed], terminal_before = terminal_before[changed],
            terminal_after = terminal_remainder[changed],
            adjustment = terminal_remainder[changed] - terminal_before[changed],
            segment_sum_before = segment_sums[changed], segment_sum_after = segment_sums_after[changed],
            mapped_sum_before = mapped_sums[changed], mapped_sum_after = mapped_sums_after[changed],
            terminal_state = terminal_states[changed], terminal_exit_rate = terminal_exit_rates[changed],
            exponential_wait_limit = exponential_wait_limits[changed],
            cancellation_guard = cancellation_guards[changed], relative_guard = relative_tolerance[changed],
            allowed_error = duration_tolerance[changed])
        }
        duration_summary$edges_adjusted <- duration_summary$edges_adjusted + length(changed)
        duration_summary$maximum_absolute_segment_error_after <- max(
          duration_summary$maximum_absolute_segment_error_after, abs(segment_sums_after - map$edge.length))
        duration_summary$maximum_scaled_segment_error_after <- max(
          duration_summary$maximum_scaled_segment_error_after,
          abs(segment_sums_after - map$edge.length) / numerical_scale)
        duration_summary$maximum_absolute_mapped_error_after <- max(
          duration_summary$maximum_absolute_mapped_error_after, abs(mapped_sums_after - map$edge.length))
        # Reorder every edge-indexed component together, preserving histories.
        map$edge <- map$edge[edge_order, , drop = FALSE]
        map$edge.length <- map$edge.length[edge_order]
        map$maps <- map$maps[edge_order]
        map$mapped.edge <- map$mapped.edge[edge_order, , drop = FALSE]
        attr(map, "order") <- attr(tree, "order")
        maps[[position]] <- map
      }
      chunk_manifest <- rbind(chunk_manifest, data.frame(character_id = id,
        file = file, sha256 = chunk_hash, first = chunk$first, last = chunk$last,
        selected_maps = length(use)))
      completed <- chunk$last
      rm(chunk)
    }
    stopifnot(completed == 1000L, all(lengths(maps) > 0L),
      identical(names(maps), selection$original_map_id))
    class(maps) <- c("multiSimmap", "multiPhylo")
    character_maps[[id]] <- maps
    selected_hashes[id] <- digest::digest(maps, algo = "sha256")
    duration_summaries[[id]] <- duration_summary
    map_manifest <- rbind(map_manifest, data.frame(character_id = id,
      map_file = map_file, map_sha256 = map_hash, fit_file = fit_file, fit_sha256 = fit_hash))
  }
  for (i in seq_along(files)) {
    stopifnot(identical(hashes[i], digest::digest(file = files[i], algo = "sha256")))
  }
  duration_audit <- write_pnhpp_duration_audit(root, duration_adjustments, duration_summaries,
    input_manifest, output_subdirectory)
  provenance <- list(dataset = inputs$dataset, input_manifest = input_manifest,
    map_manifest = map_manifest, chunk_manifest = chunk_manifest,
    selection = selection, selected_map_hashes = selected_hashes,
    groups = groups, retained_character_ids = retained$character_id,
    source_map_count = 1000L, selected_map_count = 100L,
    duration_audit = duration_audit,
    time_unit = inputs$settings$time_unit,
    loader_hash = digest::digest(body(read_pnhpp_selection), algo = "sha256"))
  list(tree = tree, character_maps = character_maps, groups = groups, provenance = provenance)
}

if (sys.nframe() == 0L) {
  source("analyses/reconstruction/runtime.R")
  source("analyses/reconstruction/05_pnhpp.R")
  arguments <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(arguments) %in% 1:2, arguments[1] %in% c("savimatrix", "silva_moreira"))
  smoothing <- if (length(arguments) == 2L) arguments[2] else "paper_loess"
  stopifnot(smoothing %in% c("paper_loess", "kernel"))
  output_subdirectory <- if (smoothing == "kernel") "pnhpp_kernel" else "pnhpp"
  root <- file.path("results/reconstruction", arguments[1])
  prepared <- read_pnhpp_selection(root, output_subdirectory)
  prepared$provenance$smoothing <- smoothing
  outdir <- file.path(root, output_subdirectory)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  fingerprint <- digest::digest(prepared$provenance, algo = "sha256")
  source_file <- file.path(outdir, "source-metadata.rds")
  if (file.exists(source_file)) {
    previous <- readRDS(source_file)
    stopifnot(identical(previous$fingerprint, fingerprint))
  } else {
    temporary_file <- tempfile(".source-", tmpdir = outdir)
    saveRDS(list(fingerprint = fingerprint, provenance = prepared$provenance), temporary_file)
    stopifnot(file.rename(temporary_file, source_file))
  }
  write.csv(prepared$provenance$selection, file.path(outdir, "source-selection.csv"), row.names = FALSE)
  # Every tenth source map was selected once; all 100 now enter the wrapper.
  reconstruct_pnhpp(prepared$tree, prepared$character_maps, prepared$groups, outdir,
    n_samples = 100L, res = 500L, b_width = "bw.nrd", resume = TRUE, smoothing = smoothing)
}
