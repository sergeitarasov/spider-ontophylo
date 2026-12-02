# Draw the separately completed resolution-4000/reflected-pseudodata refinement.
# Rscript analyses/reconstruction/19_plot_refined_pnhpp.R savimatrix [result_directory]
# This reads compact saved results only. It never fits, maps or smooths data.

read_refined_pnhpp <- function(result_directory) {
  stopifnot(requireNamespace("digest", quietly = TRUE))
  directory <- file.path(result_directory, "pnhpp_refinement")
  manifest_file <- file.path(directory, "full-manifest.csv")
  source_file <- file.path(directory, "source-metadata.rds")
  summary_file <- file.path(result_directory, "summary/reconstruction-summary.rds")
  stopifnot(all(file.exists(c(manifest_file, source_file, summary_file))))
  manifest <- read.csv(manifest_file, stringsAsFactors = FALSE,
    colClasses = c(sha256 = "character", composite_sha256 = "character"))
  provenance <- readRDS(source_file)
  summary <- readRDS(summary_file)
  groups <- c("whole_phenome", summary$groups)
  required <- c("group", "resolution", "add_psd", "characters", "maps", "loess_valid",
    "intensity_field", "selected_history_identity", "expected_settings_match", "composite_sha256", "file", "sha256")
  stopifnot(all(required %in% names(manifest)), !anyDuplicated(manifest$group),
    setequal(groups, manifest$group), all(manifest$resolution == 4000L),
    all(manifest$add_psd), all(manifest$maps == 100L), all(manifest$selected_history_identity),
    all(manifest$expected_settings_match), all(grepl("^[0-9a-f]{64}$", manifest$composite_sha256)),
    !anyNA(manifest[, required]), identical(provenance$selected_map_count, 100L),
    identical(provenance$source_map_count, 1000L),
    nrow(provenance$selection) == 100L, !anyDuplicated(provenance$selection$original_map_id),
    setequal(names(provenance$groups), summary$groups))
  inputs <- provenance$input_manifest
  expected_files <- c("inputs.rds", "retained-characters.csv", "group_branch_rates.rds", "group-rate-metadata.rds")
  stopifnot(setequal(basename(inputs$file), expected_files), !anyDuplicated(basename(inputs$file)))
  for (i in seq_len(nrow(inputs))) {
    local_file <- file.path(result_directory, basename(inputs$file[i]))
    stopifnot(identical(digest::digest(file = local_file, algo = "sha256"), inputs$sha256[i]))
  }
  for (group in summary$groups) {
    ids <- summary$character_metadata$character_id[summary$character_metadata$group == group]
    stopifnot(setequal(ids, provenance$groups[[group]]))
  }
  stopifnot(setequal(provenance$retained_character_ids, summary$character_metadata$character_id),
    setequal(names(provenance$selected_map_hashes), provenance$retained_character_ids))
  list(directory = directory, manifest = manifest, provenance = provenance, summary = summary,
    groups = groups, manifest_file = manifest_file, source_file = source_file, summary_file = summary_file,
    manifest_sha256 = digest::digest(file = manifest_file, algo = "sha256"),
    source_sha256 = digest::digest(file = source_file, algo = "sha256"),
    summary_sha256 = digest::digest(file = summary_file, algo = "sha256"))
}

check_refined_pnhpp_unit <- function(result, row, run) {
  group <- row$group
  ids <- run$provenance$groups[[group]]
  if (group == "whole_phenome") ids <- run$provenance$retained_character_ids
  expected_field <- if (isTRUE(result$loess_valid)) "lambda.mean.loess" else "lambda.mean"
  stopifnot(identical(result$fingerprint, digest::digest(result$settings, algo = "sha256")),
    identical(result$group, group), setequal(result$character_ids, ids), !anyDuplicated(result$character_ids),
    identical(result$sample_ids, run$provenance$selection$original_map_id),
    identical(result$selected_map_hashes, run$provenance$selected_map_hashes[result$character_ids]),
    identical(result$intensity_field, expected_field), identical(result$intensity_field, row$intensity_field),
    identical(result$loess_valid, row$loess_valid), result$resolution == 4000L, isTRUE(result$add_psd),
    result$resolution == row$resolution, length(result$character_ids) == row$characters,
    length(result$sample_ids) == row$maps, result$settings$bandwidth == "bw.nrd",
    identical(result$smoothing, if (result$loess_valid) "paper_loess" else "kernel"),
    length(result$map_transition_counts) == 100L, length(result$original_transition_counts) == 100L,
    all(is.finite(result$map_transition_counts)), all(result$map_transition_counts >= 0),
    all(result$map_transition_counts <= result$original_transition_counts))
  reference <- result$reference
  stopifnot(identical(reference$tip.label, run$summary$tree$tip.label),
    identical(reference$edge, run$summary$tree$edge),
    isTRUE(all.equal(reference$edge.length, run$summary$tree$edge.length, tolerance = 1e-10)))
  durations <- unlist(reference$maps, use.names = FALSE)
  kernel <- unlist(result$KDE$Maps.mean.norm, use.names = FALSE)
  intensity <- unlist(result$KDE[[expected_field]], use.names = FALSE)
  stopifnot(length(durations) == length(kernel), length(durations) == length(intensity),
    all(is.finite(durations)), all(durations > 0), all(is.finite(kernel)), all(kernel >= 0),
    all(is.finite(intensity)), all(intensity >= 0), abs(sum(durations * kernel) - 1) < 1e-8)
  gamma_mean <- (0.01 + sum(result$map_transition_counts)) / 100.01
  stopifnot(abs(sum(durations * intensity) - gamma_mean) < 1e-8 * max(1, gamma_mean),
    abs(result$lambda$Mean - gamma_mean) < 1e-8 * max(1, gamma_mean))
  # read.csv infers an entirely empty text column as logical NA.
  for (field in c("warnings", "loess_error")) {
    if (field %in% names(row) && is.na(row[[field]]) && identical(result$summary[[field]], "")) row[[field]] <- ""
  }
  for (field in names(result$summary)) {
    stopifnot(field %in% names(row), isTRUE(all.equal(result$summary[[field]], row[[field]],
      tolerance = 1e-12, check.attributes = FALSE)))
  }
  invisible(TRUE)
}

render_refined_pnhpp <- function(result_directory, dataset = basename(result_directory)) {
  source("scripts/figure_style.R", local = environment())
  source("analyses/reconstruction/11_plot_pnhpp.R", local = environment())
  run <- read_refined_pnhpp(result_directory)
  labels <- c(whole_phenome = "Whole phenome", male_palp = "Male palp",
    female_genitalia = "Female genitalia", prosoma = "Prosoma", female_palp = "Female palp",
    legs = "Legs", abdomen = "Abdomen", behaviour = "Behaviour")
  for (group in setdiff(run$groups, names(labels))) labels[group] <- tools::toTitleCase(gsub("_", " ", group))
  directory <- file.path(result_directory, "figures")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  pdf <- file.path(directory, "pnhpp-refined-trees-and-profiles.pdf")
  png <- file.path(directory, "pnhpp-refined-whole-phenome.png")
  csv <- file.path(directory, "pnhpp-refined-plot-metadata.csv")
  temp_pdf <- tempfile(".refined-", tmpdir = directory, fileext = ".pdf")
  temp_png <- tempfile(".refined-", tmpdir = directory, fileext = ".png")
  on.exit(unlink(c(temp_pdf, temp_png)), add = TRUE)
  width_mm <- 270
  height_mm <- max(235, 85 + 4 * length(run$summary$tree$tip.label))
  plotted <- data.frame()
  grDevices::cairo_pdf(temp_pdf, width = width_mm / 25.4, height = height_mm / 25.4,
    family = figure_font, pointsize = 9, onefile = TRUE)
  device <- grDevices::dev.cur()
  tryCatch({
    for (group in run$groups) {
      row <- run$manifest[run$manifest$group == group, , drop = FALSE]
      file <- file.path(run$directory, "res4000_psd1", paste0(group, ".rds"))
      stopifnot(identical(basename(row$file), basename(file)), file.exists(file),
        identical(digest::digest(file = file, algo = "sha256"), row$sha256))
      result <- readRDS(file)
      check_refined_pnhpp_unit(result, row, run)
      kernel <- !result$loess_valid
      data <- pnhpp_plot_data(result, run$summary$tree, kernel = kernel)
      # The common drawing helper names its count field sample_indices. Supply the
      # validated IDs only in this temporary drawing object; provenance stays unchanged.
      drawing <- result
      drawing$sample_indices <- result$sample_ids
      plots <- make_pnhpp_plots(data, drawing, dataset, labels[group], figure_font, kernel = kernel)
      method <- if (result$loess_valid) "valid secondary LOESS" else "kernel retained; secondary LOESS invalid"
      plots$tree <- plots$tree + ggplot2::labs(
        title = paste0(dataset, " | ", labels[group], ": refined pNHPP"),
        subtitle = paste0(length(result$character_ids), " retained characters; ", length(result$sample_ids),
          " saved map IDs | res = 4000; reflected pseudodata | ", method))
      caption <- paste("Saved sampled intensities; exact kernel root values are audited separately, not spliced into LOESS.",
        "Lineage paths are not uncertainty limits. Linear colours have a page-specific range; totals depend on character counts.", sep = "\n")
      plots$profiles <- plots$profiles + ggplot2::labs(caption = caption)
      draw_pnhpp_page(plots)
      if (group == "whole_phenome") {
        grDevices::png(temp_png, width = width_mm, height = height_mm, units = "mm", res = 180,
          type = "cairo", family = figure_font, pointsize = 9, bg = "white")
        tryCatch(draw_pnhpp_page(plots), finally = grDevices::dev.off())
        grDevices::dev.set(device)
      }
      plotted <- rbind(plotted, data.frame(group = group, retained_characters = length(result$character_ids),
        selected_maps = length(result$sample_ids), resolution = result$resolution, add_psd = result$add_psd,
        loess_valid = result$loess_valid, intensity_field = result$intensity_field,
        minimum_rate = min(data$segments$rate), maximum_rate = max(data$segments$rate),
        colour_lower = 0, colour_upper = max(data$segments$rate), colour_spacing = "linear",
        bandwidth = result$bandwidth, integrated_intensity = data$integral,
        gamma_mean = result$lambda$Mean, count_retention = row$count_retention,
        kernel_root_min = row$kernel_root_min, kernel_root_max = row$kernel_root_max,
        maximum_exact_kernel_node_jump = row$maximum_exact_kernel_node_jump,
        maximum_loess_plot_join_jump = row$maximum_loess_plot_join_jump,
        time_unit = "source time units (calendar scale unconfirmed)",
        pnhpp_mode = "resolution_4000_reflected_pseudodata", partial = FALSE,
        expected_settings_match = row$expected_settings_match, composite_sha256 = row$composite_sha256,
        result_sha256 = row$sha256, manifest_sha256 = run$manifest_sha256,
        source_metadata_sha256 = run$source_sha256, summary_sha256 = run$summary_sha256))
      stopifnot(identical(digest::digest(file = file, algo = "sha256"), row$sha256))
      rm(result, drawing, data, plots)
      gc(verbose = FALSE)
    }
  }, finally = grDevices::dev.off(device))
  stopifnot(identical(digest::digest(file = run$manifest_file, algo = "sha256"), run$manifest_sha256),
    identical(digest::digest(file = run$source_file, algo = "sha256"), run$source_sha256),
    identical(digest::digest(file = run$summary_file, algo = "sha256"), run$summary_sha256),
    file.rename(temp_pdf, pdf), file.rename(temp_png, png))
  write.csv(plotted, csv, row.names = FALSE)
  invisible(list(pdf = pdf, preview = png, metadata = csv))
}

if (sys.nframe() == 0L) {
  if (!file.exists("ontophylo.Rproj") && file.exists("ontophylo/ontophylo.Rproj")) setwd("ontophylo")
  args <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(args) %in% 1:2, args[1] %in% c("savimatrix", "silva_moreira"))
  directory <- if (length(args) == 2L) args[2] else file.path("results/reconstruction", args[1])
  output <- render_refined_pnhpp(directory, args[1])
  cat("Refined pNHPP plots saved to", output$pdf, "\n")
}
