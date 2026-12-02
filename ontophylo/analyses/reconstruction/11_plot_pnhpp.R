# Plot saved continuous pNHPP reconstructions after downloading Roihu results.
# Rscript analyses/reconstruction/11_plot_pnhpp.R savimatrix [result_directory]
# First run the same command with --extract on Roihu; download pnhpp/plot-data/.
# Add --kernel for the separately saved kernel-only adaptation in pnhpp_kernel/.
# Optional final argument --allow-partial plots completed units and labels them partial.
# Sourcing defines plotting functions only; no fitting, mapping or smoothing is run.

check_pnhpp_plot_mode <- function(metadata, manifest, kernel) {
  expected <- if (kernel) "kernel" else "paper_loess"
  smoothing <- metadata$settings$smoothing
  if ((kernel || !is.null(smoothing)) && !identical(smoothing, expected)) {
    stop("The pNHPP run's recorded smoothing does not match the requested plotting mode.")
  }
  if (kernel && !"smoothing" %in% names(manifest)) stop("The kernel manifest must explicitly identify its method.")
  if ("smoothing" %in% names(manifest) &&
      (anyNA(manifest$smoothing) || any(manifest$smoothing != expected))) {
    stop("The pNHPP manifest contains a different or unidentified smoothing method.")
  }
  invisible(NULL)
}

check_pnhpp_result_mode <- function(result, kernel) {
  smoothing <- if (kernel) "kernel" else "paper_loess"
  intensity_field <- if (kernel) "lambda.mean" else "lambda.mean.loess"
  if ((kernel || !is.null(result$smoothing)) && !identical(result$smoothing, smoothing)) {
    stop("The saved pNHPP result uses a different or unidentified smoothing method.")
  }
  if ((kernel || !is.null(result$intensity_field)) && !identical(result$intensity_field, intensity_field)) {
    stop("The saved pNHPP intensity field does not match the requested plotting mode.")
  }
  invisible(NULL)
}

extract_pnhpp_plot_data <- function(result_directory, allow_partial = FALSE, kernel = FALSE) {
  stopifnot(requireNamespace("digest", quietly = TRUE))
  run_directory <- if (kernel) "pnhpp_kernel" else "pnhpp"
  root <- file.path(result_directory, run_directory)
  outdir <- file.path(root, "plot-data")
  metadata_file <- file.path(root, "run-metadata.rds")
  manifest_file <- file.path(root, "pnhpp-manifest.csv")
  if (!file.exists(metadata_file) || !file.exists(manifest_file)) stop("No pNHPP run is available.")
  metadata <- readRDS(metadata_file)
  manifest <- read.csv(manifest_file, stringsAsFactors = FALSE)
  check_pnhpp_plot_mode(metadata, manifest, kernel)
  metadata_hash <- digest::digest(file = metadata_file, algo = "sha256")
  manifest_hash <- digest::digest(file = manifest_file, algo = "sha256")
  groups <- c(names(metadata$settings$groups), "whole_phenome")
  if (!identical(metadata$fingerprint, digest::digest(metadata$settings, algo = "sha256")) ||
      anyDuplicated(manifest$group) || !setequal(groups, manifest$group)) {
    stop("Invalid pNHPP run metadata or manifest.")
  }
  complete <- manifest$group[manifest$status %in% c("complete", "reused")]
  if (!allow_partial && length(setdiff(groups, complete))) stop("pNHPP is incomplete; extraction requires --allow-partial.")
  if (!length(complete)) stop("No completed pNHPP units are available to export.")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  export_manifest <- data.frame()
  keep <- c("fingerprint", "group", "character_ids", "sample_indices", "sample_ids", "resolution",
    "bandwidth", "bandwidths", "density_diagnostics", "lambda", "map_transition_counts",
    "integrated_rate", "contmap", "edgeplot", "warnings")
  for (group in complete) {
    file <- file.path(root, paste0(group, ".rds"))
    source_hash <- digest::digest(file = file, algo = "sha256")
    result <- readRDS(file)
    check_pnhpp_result_mode(result, kernel)
    if (!identical(result$fingerprint, metadata$fingerprint) || !identical(result$group, group) ||
        !all(keep %in% names(result))) stop("Invalid completed pNHPP result for ", group, ".")
    optional <- intersect(c("smoothing", "intensity_field", "kernel_normalized_integral", "presmoothing_file"), names(result))
    compact <- result[c(keep, optional)]
    # Composite-state mapped.edge matrices are unnecessary for drawing a contMap.
    tree <- compact$contmap$tree
    tree_fields <- c("edge", "edge.length", "tip.label", "Nnode", "node.label", "root.edge", "maps")
    compact_tree <- tree[intersect(tree_fields, names(tree))]
    class(compact_tree) <- class(tree)
    attr(compact_tree, "order") <- attr(tree, "order")
    compact$contmap$tree <- compact_tree
    compact$plot_source <- list(file = normalizePath(file, mustWork = TRUE), sha256 = source_hash,
      bytes = file.info(file)$size, run_metadata_sha256 = metadata_hash,
      manifest_sha256 = manifest_hash,
      extraction = "Exact saved fields; no refitting, remapping, smoothing or rate transformation.")
    output <- file.path(outdir, paste0(group, ".rds"))
    temporary <- tempfile(".plot-data-", tmpdir = outdir)
    saveRDS(compact, temporary)
    stopifnot(file.rename(temporary, output))
    export_manifest <- rbind(export_manifest, data.frame(group = group, file = basename(output),
      source_sha256 = source_hash, plot_sha256 = digest::digest(file = output, algo = "sha256"),
      source_bytes = file.info(file)$size, plot_bytes = file.info(output)$size))
    if (!identical(source_hash, digest::digest(file = file, algo = "sha256"))) {
      stop("A pNHPP result changed during export: ", group, ".")
    }
    rm(result, compact, tree, compact_tree)
    gc(verbose = FALSE)
  }
  if (!identical(metadata_hash, digest::digest(file = metadata_file, algo = "sha256")) ||
      !identical(manifest_hash, digest::digest(file = manifest_file, algo = "sha256"))) {
    stop("pNHPP metadata changed during extraction; rerun after the computing job has finished.")
  }
  copied <- c("run-metadata.rds", "pnhpp-manifest.csv", "source-metadata.rds", "source-selection.csv",
              "state-encoding.csv")
  for (group in groups) copied <- c(copied, paste0(group, "-density-diagnostics.csv"))
  for (file in copied) {
    if (file.exists(file.path(root, file))) {
      stopifnot(file.copy(file.path(root, file), file.path(outdir, file), overwrite = TRUE))
    }
  }
  write.csv(export_manifest, file.path(outdir, "plot-export-manifest.csv"), row.names = FALSE)
  invisible(outdir)
}

pnhpp_plot_data <- function(result, expected_tree, kernel = FALSE) {
  tree <- result$contmap$tree
  profiles <- as.data.frame(result$edgeplot)
  if (!inherits(tree, "phylo") || !inherits(result$contmap, "contMap") ||
      !all(c("edge.id", "X", "Y", "edge.type") %in% names(profiles))) {
    stop("A saved contMap and saved edge-profile table are required.")
  }
  # Saved tibble columns may carry composite-state names before tibble is loaded.
  # Coordinates and intensities are numeric values; edge.id records their identity.
  profiles$X <- unname(profiles$X)
  profiles$Y <- unname(profiles$Y)
  if (!identical(tree$tip.label, expected_tree$tip.label) ||
      !identical(tree$edge, expected_tree$edge) ||
      !isTRUE(all.equal(tree$edge.length, expected_tree$edge.length, tolerance = 1e-10))) {
    stop("The plotted tree differs from the pNHPP run metadata.")
  }
  if (any(!is.finite(tree$edge.length)) || any(tree$edge.length <= 0) ||
      length(tree$maps) != nrow(tree$edge) ||
      any(!is.finite(profiles$X)) || any(!is.finite(profiles$Y)) || any(profiles$Y < 0)) {
    stop("Invalid saved branch durations or intensity values.")
  }
  depth <- ape::node.depth.edgelength(tree)
  n_tip <- length(tree$tip.label)
  height <- max(depth[seq_len(n_tip)])
  if (diff(range(depth[seq_len(n_tip)])) > 1e-7 * max(1, height)) {
    stop("A common age axis requires an ultrametric tree.")
  }
  if (any(profiles$X < -1e-8 * max(1, height)) ||
      any(profiles$X > height + 1e-8 * max(1, height))) {
    stop("Saved profile positions fall outside the tree.")
  }

  # Tip order changes only the drawing, not the topology, durations or rates.
  ordered_tree <- ape::reorder.phylo(tree, order = "cladewise")
  tip_order <- ordered_tree$edge[ordered_tree$edge[, 2] <= n_tip, 2]
  y <- rep(NA_real_, n_tip + tree$Nnode)
  y[tip_order] <- rev(seq_len(n_tip))
  remaining <- unique(tree$edge[, 1])
  while (length(remaining)) {
    completed <- integer()
    for (node in remaining) {
      children <- tree$edge[tree$edge[, 1] == node, 2]
      if (all(is.finite(y[children]))) {
        y[node] <- mean(y[children])
        completed <- c(completed, node)
      }
    }
    if (!length(completed)) stop("Cannot determine a tree drawing order.")
    remaining <- setdiff(remaining, completed)
  }

  segments <- data.frame()
  joins <- data.frame()
  integral <- 0
  for (edge in seq_len(nrow(tree$edge))) {
    duration <- unname(tree$maps[[edge]])
    main <- profiles[profiles$edge.type == "main" & profiles$edge.id == edge, , drop = FALSE]
    expected_x <- depth[tree$edge[edge, 1]] + cumsum(duration)
    if (any(!is.finite(duration)) || any(duration <= 0) ||
        abs(sum(duration) - tree$edge.length[edge]) > 1e-8 * max(1, tree$edge.length[edge]) ||
        nrow(main) != length(duration) ||
        !isTRUE(all.equal(main$X, unname(expected_x), tolerance = 1e-10))) {
      stop("Saved tree segments and edge profiles disagree at edge ", edge, ".")
    }
    intensity_field <- if (kernel) "lambda.mean" else "lambda.mean.loess"
    if (!is.null(result$KDE[[intensity_field]]) &&
        !isTRUE(all.equal(main$Y, unname(result$KDE[[intensity_field]][[edge]]), tolerance = 1e-12))) {
      stop("Saved edge profiles differ from the saved pNHPP intensities.")
    }
    # Exact saved profile intensities avoid rounding through contMap's colour bins.
    segments <- rbind(segments, data.frame(edge = edge,
      x = expected_x - duration, xend = expected_x,
      y = y[tree$edge[edge, 2]], rate = main$Y))
    integral <- integral + sum(duration * main$Y)
  }
  for (node in unique(tree$edge[, 1])) {
    children <- tree$edge[tree$edge[, 1] == node, 2]
    joins <- rbind(joins, data.frame(x = depth[node], y = min(y[children]), yend = max(y[children])))
  }
  if (!is.finite(result$integrated_rate) || !is.finite(result$lambda$Mean) ||
      abs(integral - result$integrated_rate) > 1e-8 * max(1, integral) ||
      abs(integral - result$lambda$Mean) > 1e-8 * max(1, integral)) {
    stop("Saved intensity integral differs from its count scaling.")
  }
  if (!any(segments$rate > 0)) stop("No positive saved intensity is available.")
  tips <- data.frame(x = depth[seq_len(n_tip)], y = y[seq_len(n_tip)], label = tree$tip.label)
  list(tree = tree, segments = segments, joins = joins, tips = tips,
       profiles = profiles, height = height, integral = integral)
}

make_pnhpp_plots <- function(data, result, dataset, label, font, partial_label = NULL, kernel = FALSE) {
  palette <- c("#DEEBF7", "#9ECAE1", "#4292C6", "#2171B5", "#08306B")
  upper <- max(data$segments$rate)
  colour_scale <- ggplot2::scale_colour_gradientn(colours = palette, limits = c(0, upper),
    name = "Composite events /\nsource time unit",
    guide = ggplot2::guide_colourbar(barheight = grid::unit(32, "mm"),
                                   barwidth = grid::unit(3, "mm")))
  breaks <- pretty(c(0, data$height), n = 5)
  breaks <- breaks[breaks >= 0 & breaks <= data$height]
  axis_positions <- data$height - breaks
  time_label <- "Age before present (source time units)"
  subtitle <- paste0(length(result$character_ids), " retained characters; ",
                     length(result$sample_indices), " selected stochastic maps")
  method_title <- if (kernel) "pNHPP kernel-only adaptation" else "pNHPP intensity"
  profile_caption <- "Smoothed mean intensity; individual paths are lineages, not uncertainty limits."
  if (kernel) {
    profile_caption <- paste("Markov-kernel mean intensity; secondary LOESS omitted.",
                            "Individual paths are lineages, not uncertainty limits.")
  }
  if (!is.null(partial_label)) subtitle <- paste(subtitle, partial_label, sep = " | ")
  base_theme <- ggplot2::theme_classic(base_family = font, base_size = 10) +
    ggplot2::theme(axis.text = ggplot2::element_text(size = 9, colour = "#222222"),
      axis.title = ggplot2::element_text(size = 10),
      plot.title = ggplot2::element_text(size = 11, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 9),
      legend.title = ggplot2::element_text(size = 9),
      legend.text = ggplot2::element_text(size = 9),
      plot.caption = ggplot2::element_text(size = 9, hjust = 0),
      plot.margin = ggplot2::margin(4, 5, 3, 5, unit = "mm"))

  tree_plot <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = data$joins,
      ggplot2::aes(x = x, xend = x, y = y, yend = yend), colour = "#666666", linewidth = 0.3) +
    ggplot2::geom_segment(data = data$segments,
      ggplot2::aes(x = x, xend = xend, y = y, yend = y, colour = rate),
      linewidth = 0.65, lineend = "square") +
    ggplot2::geom_text(data = data$tips,
      ggplot2::aes(x = x + data$height * 0.015, y = y, label = label),
      hjust = 0, family = font, size = 9 / ggplot2::.pt) +
    colour_scale + base_theme +
    ggplot2::scale_x_continuous(breaks = axis_positions, labels = format(breaks, trim = TRUE)) +
    ggplot2::coord_cartesian(xlim = c(-0.005 * data$height, 1.85 * data$height),
      ylim = c(0.35, nrow(data$tips) + 0.65), expand = FALSE, clip = "off") +
    ggplot2::labs(title = paste0(dataset, " | ", label, ": ", method_title),
      subtitle = subtitle, x = time_label, y = NULL) +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_blank())

  profile_plot <- ggplot2::ggplot(data$profiles,
    ggplot2::aes(x = X, y = Y, group = edge.id, colour = Y)) +
    ggplot2::geom_path(linewidth = 0.35) + colour_scale + base_theme +
    ggplot2::scale_x_continuous(breaks = axis_positions, labels = format(breaks, trim = TRUE)) +
    ggplot2::scale_y_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::coord_cartesian(xlim = c(0, data$height), expand = FALSE) +
    ggplot2::labs(title = "Saved lineage rate profiles", x = time_label,
      y = "Composite events /\nsource time unit",
      caption = paste(profile_caption,
        "Linear colours use a page-specific range. Group totals depend on character counts.", sep = "\n")) +
    ggplot2::theme(legend.position = "none")
  list(tree = tree_plot, profiles = profile_plot)
}

draw_pnhpp_page <- function(plots) {
  grid::grid.newpage()
  print(plots$tree, newpage = FALSE,
        vp = grid::viewport(x = 0.5, y = 0.65, width = 1, height = 0.70))
  print(plots$profiles, newpage = FALSE,
        vp = grid::viewport(x = 0.5, y = 0.15, width = 1, height = 0.30))
  invisible(NULL)
}

render_pnhpp <- function(result_directory, dataset = basename(result_directory), allow_partial = FALSE, kernel = FALSE) {
  stopifnot(requireNamespace("ape", quietly = TRUE), requireNamespace("digest", quietly = TRUE))
  source("scripts/figure_style.R", local = environment())
  run_directory <- if (kernel) "pnhpp_kernel" else "pnhpp"
  pnhpp_directory <- file.path(result_directory, run_directory)
  compact_directory <- file.path(pnhpp_directory, "plot-data")
  export_manifest <- NULL
  if (file.exists(file.path(compact_directory, "plot-export-manifest.csv"))) {
    pnhpp_directory <- compact_directory
    export_manifest <- read.csv(file.path(pnhpp_directory, "plot-export-manifest.csv"), stringsAsFactors = FALSE)
    if (anyDuplicated(export_manifest$group)) stop("Duplicated group in compact plot manifest.")
  }
  metadata_file <- file.path(pnhpp_directory, "run-metadata.rds")
  manifest_file <- file.path(pnhpp_directory, "pnhpp-manifest.csv")
  if (!file.exists(metadata_file) || !file.exists(manifest_file)) stop("No completed pNHPP run is available.")
  metadata <- readRDS(metadata_file)
  manifest <- read.csv(manifest_file, stringsAsFactors = FALSE)
  check_pnhpp_plot_mode(metadata, manifest, kernel)
  if (!identical(metadata$fingerprint, digest::digest(metadata$settings, algo = "sha256")) ||
      !all(c("group", "status", "file") %in% names(manifest)) || anyDuplicated(manifest$group)) {
    stop("Invalid pNHPP run metadata or manifest.")
  }
  groups <- c("whole_phenome", names(metadata$settings$groups))
  if (anyDuplicated(groups) || !setequal(groups, manifest$group)) stop("The pNHPP manifest has unexpected groups.")
  complete <- manifest$group[manifest$status %in% c("complete", "reused")]
  missing <- setdiff(groups, complete)
  if (length(missing) && !allow_partial) {
    stop("pNHPP is incomplete for: ", paste(missing, collapse = ", "),
         ". Use --allow-partial only to inspect the completed units.")
  }
  if (!length(complete)) stop("No completed pNHPP units are available to plot.")
  partial_label <- NULL
  if (length(missing)) partial_label <- paste0("PARTIAL: ", length(complete), "/", length(groups), " units complete")
  groups <- groups[groups %in% complete]
  labels <- c(whole_phenome = "Whole phenome", male_palp = "Male palp",
    female_genitalia = "Female genitalia", prosoma = "Prosoma", female_palp = "Female palp",
    legs = "Legs", abdomen = "Abdomen", behaviour = "Behaviour")
  for (group in setdiff(groups, names(labels))) labels[group] <- tools::toTitleCase(gsub("_", " ", group))
  figure_directory <- file.path(result_directory, "figures")
  dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)
  suffix <- if (length(missing)) "-partial" else ""
  prefix <- if (kernel) "pnhpp-kernel" else "pnhpp"
  pdf <- file.path(figure_directory, paste0(prefix, "-trees-and-profiles", suffix, ".pdf"))
  preview_group <- if ("whole_phenome" %in% groups) "whole_phenome" else groups[1]
  preview <- file.path(figure_directory, paste0(prefix, "-", gsub("_", "-", preview_group), suffix, ".png"))
  temporary_pdf <- tempfile(".pnhpp-", tmpdir = figure_directory, fileext = ".pdf")
  temporary_preview <- tempfile(".pnhpp-", tmpdir = figure_directory, fileext = ".png")
  on.exit(unlink(c(temporary_pdf, temporary_preview)), add = TRUE)
  width_mm <- 270
  height_mm <- max(235, 85 + 4.0 * length(metadata$settings$tree$tip.label))
  scale_table <- data.frame()
  metadata_hash <- digest::digest(file = metadata_file, algo = "sha256")
  manifest_hash <- digest::digest(file = manifest_file, algo = "sha256")
  grDevices::cairo_pdf(temporary_pdf, width = width_mm / 25.4, height = height_mm / 25.4,
                      family = figure_font, pointsize = 9, onefile = TRUE)
  pdf_device <- grDevices::dev.cur()
  tryCatch({
    for (group in groups) {
      # Use the local copy, rather than the absolute Roihu path recorded in the manifest.
      file <- file.path(pnhpp_directory, paste0(group, ".rds"))
      if (!file.exists(file)) stop("Missing completed group result: ", file)
      result_hash <- digest::digest(file = file, algo = "sha256")
      if (!is.null(export_manifest)) {
        row <- match(group, export_manifest$group)
        if (is.na(row) || !identical(export_manifest$plot_sha256[row], result_hash)) {
          stop("Compact plot-data fingerprint mismatch for ", group, ".")
        }
      }
      result <- readRDS(file)
      check_pnhpp_result_mode(result, kernel)
      expected_ids <- metadata$settings$groups[[group]]
      if (group == "whole_phenome") expected_ids <- unlist(metadata$settings$groups, use.names = FALSE)
      if (!identical(result$fingerprint, metadata$fingerprint) || !identical(result$group, group) ||
          !setequal(result$character_ids, expected_ids) || anyDuplicated(result$character_ids) ||
          !identical(result$sample_indices, metadata$settings$sample_indices) ||
          !identical(result$sample_ids, metadata$settings$sample_ids)) {
        stop("Stale or inconsistent saved pNHPP result for ", group, ".")
      }
      original_hash <- result_hash
      if (!is.null(export_manifest)) {
        original_hash <- result$plot_source$sha256
        if (!identical(original_hash, export_manifest$source_sha256[row]) ||
            !identical(result$plot_source$run_metadata_sha256, metadata_hash) ||
            !identical(result$plot_source$manifest_sha256, manifest_hash)) {
          stop("Compact plot provenance mismatch for ", group, ".")
        }
      }
      data <- pnhpp_plot_data(result, metadata$settings$tree, kernel = kernel)
      plots <- make_pnhpp_plots(data, result, dataset, labels[group], figure_font, partial_label, kernel = kernel)
      draw_pnhpp_page(plots)
      if (group == preview_group) {
        grDevices::png(temporary_preview, width = width_mm, height = height_mm, units = "mm", res = 180,
                       type = "cairo", family = figure_font, pointsize = 9, bg = "white")
        tryCatch(draw_pnhpp_page(plots), finally = grDevices::dev.off())
        grDevices::dev.set(pdf_device)
      }
      scale_table <- rbind(scale_table, data.frame(group = group,
        retained_characters = length(result$character_ids), selected_maps = length(result$sample_indices),
        minimum_rate = min(data$segments$rate), maximum_rate = max(data$segments$rate),
        colour_lower = 0, colour_upper = max(data$segments$rate), colour_spacing = "linear",
        bandwidth = result$bandwidth, integrated_intensity = data$integral,
        time_unit = "source time units (calendar scale unconfirmed)",
        pnhpp_mode = if (kernel) "kernel_only_adaptation" else "paper_loess",
        secondary_loess = !kernel,
        smoothing = if (kernel) "kernel" else "paper_loess",
        intensity_field = if (kernel) "lambda.mean" else "lambda.mean.loess",
        partial = length(missing) > 0, result_sha256 = result_hash,
        original_result_sha256 = original_hash,
        run_metadata_sha256 = metadata_hash, manifest_sha256 = manifest_hash))
      if (!identical(result_hash, digest::digest(file = file, algo = "sha256"))) {
        stop("A pNHPP result changed while plotting: ", group, ".")
      }
      rm(result, data, plots)
      gc(verbose = FALSE)
    }
  }, finally = grDevices::dev.off(pdf_device))
  if (!identical(metadata_hash, digest::digest(file = metadata_file, algo = "sha256")) ||
      !identical(manifest_hash, digest::digest(file = manifest_file, algo = "sha256"))) {
    stop("The pNHPP manifest changed during plotting; retry with a complete snapshot.")
  }
  stopifnot(file.rename(temporary_pdf, pdf), file.rename(temporary_preview, preview))
  scales_file <- file.path(figure_directory, paste0(prefix, "-plot-metadata", suffix, ".csv"))
  write.csv(scale_table, scales_file, row.names = FALSE)
  invisible(list(pdf = pdf, preview = preview, metadata = scales_file))
}

if (sys.nframe() == 0L) {
  if (!file.exists("ontophylo.Rproj") && file.exists("ontophylo/ontophylo.Rproj")) setwd("ontophylo")
  arguments <- commandArgs(trailingOnly = TRUE)
  allow_partial <- "--allow-partial" %in% arguments
  extract <- "--extract" %in% arguments
  kernel <- "--kernel" %in% arguments
  arguments <- arguments[!arguments %in% c("--allow-partial", "--extract", "--kernel")]
  if (!length(arguments) || !arguments[1] %in% c("savimatrix", "silva_moreira")) {
    stop("Usage: Rscript analyses/reconstruction/11_plot_pnhpp.R savimatrix|silva_moreira [result_directory] [--extract] [--kernel] [--allow-partial]")
  }
  dataset <- arguments[1]
  result_directory <- file.path("results/reconstruction", dataset)
  if (length(arguments) >= 2L) result_directory <- arguments[2]
  if (extract) {
    # Supply the Roihu runtime library paths without loading inference packages.
    for (path in c(".Rlibrary", "software/Rlib")) {
      if (dir.exists(path)) .libPaths(c(normalizePath(path), .libPaths()))
    }
    dependency <- Sys.getenv("SPIDER_DEPENDENCY_RLIB", "/projappl/project_2004996/hymenoptera-node-pattern-bias/Rlib")
    if (dir.exists(dependency)) .libPaths(c(.libPaths(), dependency))
    output <- extract_pnhpp_plot_data(result_directory, allow_partial, kernel = kernel)
    cat("Compact pNHPP plotting data saved to", output, "\n")
  } else {
    output <- render_pnhpp(result_directory, dataset, allow_partial, kernel = kernel)
    cat("pNHPP trees and lineage profiles saved to", output$pdf, "\n")
  }
}
