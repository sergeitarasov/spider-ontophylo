# Local branch-tree figures after downloading completed Roihu summaries.
# Rscript analyses/reconstruction/09_plot_branch_trees.R savimatrix [result_directory]
# Sourcing defines the renderer without plotting or running inference.

branch_tree_rates <- function(result) {
  tree <- result$tree
  if (!inherits(tree, "phylo") || is.null(tree$edge.length) ||
      any(!is.finite(tree$edge.length)) || any(tree$edge.length <= 0)) {
    stop("A phylo with finite, positive branch lengths is required.")
  }
  groups <- c("whole_phenome", result$groups)
  if (anyDuplicated(groups) || anyNA(groups)) stop("Group names must be unique and complete.")
  summary <- result$branch_summary
  required <- c("group", "edge", "parent", "child", "branch_length", "mean")
  if (!all(required %in% names(summary))) stop("Incomplete branch summary.")
  edge_keys <- paste(tree$edge[, 1], tree$edge[, 2], sep = ":")
  rates <- vector("list", length(groups))
  names(rates) <- groups
  for (group in groups) {
    rows <- summary[summary$group == group, , drop = FALSE]
    keys <- paste(rows$parent, rows$child, sep = ":")
    if (nrow(rows) != nrow(tree$edge) || anyDuplicated(keys) || !setequal(keys, edge_keys)) {
      stop("Branch identities do not match the tree for ", group, ".")
    }
    # Match node pairs explicitly; summary rows need not already be sorted.
    rows <- rows[match(edge_keys, keys), , drop = FALSE]
    if (!identical(as.integer(rows$edge), seq_len(nrow(tree$edge))) ||
        !isTRUE(all.equal(rows$branch_length, tree$edge.length, tolerance = 1e-12))) {
      stop("Branch indices or lengths do not match the tree for ", group, ".")
    }
    if (any(!is.finite(rows$mean)) || any(rows$mean < 0)) stop("Invalid mean rates for ", group, ".")
    rates[[group]] <- rows$mean
  }
  if (!is.null(result$whole_phenome_branch_rates)) {
    whole <- rowMeans(result$whole_phenome_branch_rates)
    if (!isTRUE(all.equal(rates$whole_phenome, unname(whole), tolerance = 1e-10))) {
      stop("Whole-phenome means differ between branch summary and replicate array.")
    }
  }
  summed <- rep(0, nrow(tree$edge))
  for (group in result$groups) summed <- summed + rates[[group]]
  if (!isTRUE(all.equal(rates$whole_phenome, summed, tolerance = 1e-10))) {
    stop("Whole-phenome mean rates are not the sum of the elementary groups.")
  }
  rates
}

branch_tree_scale <- function(rates, colour_scale = "auto") {
  colour_scale <- match.arg(colour_scale, c("auto", "linear", "log"))
  positive <- rates[rates > 0]
  use_log <- colour_scale == "log"
  if (colour_scale == "auto" && length(positive)) {
    use_log <- max(positive) / min(positive) > 100
  }
  epsilon <- 0
  transformed <- rates
  if (use_log) {
    epsilon <- if (length(positive)) min(positive) / 10 else 1e-6
    transformed <- log10(rates + epsilon)
  }
  bounds <- range(transformed)
  palette <- grDevices::colorRampPalette(c("#A6CEE3", "#4292C6", "#08519C", "#08306B"))(256)
  constant <- diff(bounds) == 0
  if (constant) {
    colours <- rep(palette[128], length(rates))
    positions <- 0.5
    ticks <- rates[1]
  } else {
    positions <- seq(0, 1, length.out = 5)
    ticks <- bounds[1] + positions * diff(bounds)
    if (use_log) ticks <- pmax(0, 10^ticks - epsilon)
    ticks[c(1, length(ticks))] <- range(rates)
    colour_index <- 1L + floor(255 * (transformed - bounds[1]) / diff(bounds))
    colours <- palette[pmax(1L, pmin(256L, colour_index))]
  }
  list(colours = colours, palette = palette, positions = positions, ticks = ticks,
       constant = constant, transformation = if (use_log) "log10(rate + epsilon)" else "linear",
       epsilon = epsilon, minimum = min(rates), maximum = max(rates))
}

draw_branch_tree <- function(tree, rates, scale, label, n_maps, n_characters, font) {
  height <- max(ape::node.depth.edgelength(tree))
  layout(matrix(c(1, 2), nrow = 1), widths = c(0.81, 0.19))
  par(family = font, ps = 9, cex = 1, mar = c(4.5, 0.8, 2.5, 0.6),
      mgp = c(2.5, 0.7, 0), tcl = -0.25, xaxs = "i", yaxs = "i")
  # Plot the supplied tree, without ladderizing, pruning or changing lengths.
  ape::plot.phylo(tree, type = "phylogram", use.edge.length = TRUE,
    edge.color = scale$colours, edge.width = 1.8, show.tip.label = TRUE,
    show.node.label = FALSE, font = 1, cex = 1, label.offset = height * 0.015,
    x.lim = c(-0.015 * height, 1.95 * height),
    y.lim = c(0.35, length(tree$tip.label) + 0.65), no.margin = FALSE,
    root.edge = FALSE)
  age_breaks <- pretty(c(0, height), n = 5)
  age_breaks <- age_breaks[age_breaks >= 0 & age_breaks <= height]
  axis(1, at = height - age_breaks, labels = format(age_breaks, trim = TRUE), cex.axis = 1)
  mtext("Age before present (source time units)", side = 1, line = 2.5, cex = 10 / 9)
  mtext(label, side = 3, line = 0.7, adj = 0, cex = 11 / 9, font = 2)

  par(mar = c(4.5, 0.2, 2.5, 0.5), xpd = NA)
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  text(0, 1, "Mean branch rate", adj = c(0, 1), font = 2)
  text(0, 0.95, "Mapped changes /\nsource time unit", adj = c(0, 1))
  bottom <- 0.51
  top <- 0.86
  if (scale$constant) {
    rect(0.03, bottom, 0.20, top, col = scale$colours[1], border = NA)
  } else {
    boundaries <- seq(bottom, top, length.out = length(scale$palette) + 1L)
    for (i in seq_along(scale$palette)) {
      rect(0.03, boundaries[i], 0.20, boundaries[i + 1L], col = scale$palette[i], border = NA)
    }
  }
  tick_y <- bottom + scale$positions * (top - bottom)
  segments(0.20, tick_y, 0.24, tick_y, lwd = 0.6)
  text(0.29, tick_y, labels = format(signif(scale$ticks, 3), trim = TRUE), adj = c(0, 0.5))
  text(0, 0.46, "Absolute rates\nPage-specific range", adj = c(0, 1))
  transform_label <- "Linear colour spacing"
  if (scale$transformation != "linear") {
    transform_label <- paste0("Log10(rate + epsilon)\ncolour spacing\nepsilon = ",
                              format(signif(scale$epsilon, 3), trim = TRUE))
  }
  text(0, 0.37, transform_label, adj = c(0, 1))
  count_label <- if (is.na(n_characters)) "Character count unavailable" else paste(n_characters, "retained characters")
  text(0, 0.23, paste0(count_label, "\n", n_maps, " conditional maps"), adj = c(0, 1))
  text(0, 0.14, "Group totals depend\non character counts.\nUncertainty is not\nshown on branches.", adj = c(0, 1))
  invisible(NULL)
}

render_branch_trees <- function(result_directory, dataset = basename(result_directory), colour_scale = "auto") {
  stopifnot(requireNamespace("ape", quietly = TRUE))
  source("scripts/figure_style.R", local = environment())
  summary_file <- file.path(result_directory, "summary/reconstruction-summary.rds")
  result <- readRDS(summary_file)
  if (!is.null(result$input_manifest)) {
    for (i in seq_len(nrow(result$input_manifest))) {
      path <- file.path(result_directory, result$input_manifest$file[i])
      if (file.exists(path) && result$input_manifest$sha256[i] != digest::digest(file = path, algo = "sha256")) {
        stop("Input fingerprint mismatch: ", path)
      }
    }
  }
  rates <- branch_tree_rates(result)
  tree <- result$tree
  heights <- ape::node.depth.edgelength(tree)[seq_along(tree$tip.label)]
  if (diff(range(heights)) > 1e-7 * max(heights)) {
    stop("The supplied tree is not ultrametric; a common age axis would be misleading.")
  }
  groups <- names(rates)
  labels <- c(whole_phenome = "Whole phenome", male_palp = "Male palp",
              female_genitalia = "Female genitalia", prosoma = "Prosoma",
              female_palp = "Female palp", legs = "Legs", abdomen = "Abdomen",
              behaviour = "Behaviour")
  for (group in setdiff(groups, names(labels))) labels[group] <- tools::toTitleCase(gsub("_", " ", group))
  n_maps <- ncol(result$whole_phenome_branch_rates)
  if (is.null(n_maps) || n_maps < 1L) stop("The complete whole-phenome map array is required.")
  metadata <- result$character_metadata
  counts <- rep(NA_integer_, length(groups))
  names(counts) <- groups
  if (!is.null(metadata)) {
    if (!all(c("character_id", "group") %in% names(metadata)) || anyDuplicated(metadata$character_id) ||
        anyNA(metadata$group) || !setequal(unique(metadata$group), result$groups)) {
      stop("Invalid retained-character metadata.")
    }
    counts["whole_phenome"] <- nrow(metadata)
    for (group in result$groups) counts[group] <- sum(metadata$group == group)
  }
  figure_directory <- file.path(result_directory, "figures")
  dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)
  pdf <- file.path(figure_directory, "branch-rate-trees.pdf")
  png <- file.path(figure_directory, "whole-phenome-branch-rates.png")
  width_mm <- 250
  height_mm <- max(155, 44 + 3.8 * length(tree$tip.label))
  scales <- vector("list", length(groups))
  names(scales) <- groups
  scale_table <- data.frame()
  for (group in groups) {
    scales[[group]] <- branch_tree_scale(rates[[group]], colour_scale)
    scale <- scales[[group]]
    scale_table <- rbind(scale_table, data.frame(group = group, minimum = scale$minimum,
      maximum = scale$maximum, transformation = scale$transformation, epsilon = scale$epsilon,
      retained_characters = counts[group], maps = n_maps, source_time_units = TRUE))
  }
  scale_table$summary_sha256 <- digest::digest(file = summary_file, algo = "sha256")
  grDevices::cairo_pdf(pdf, width = width_mm / 25.4, height = height_mm / 25.4,
                      family = figure_font, pointsize = 9, onefile = TRUE)
  tryCatch({
    for (group in groups) {
      draw_branch_tree(tree, rates[[group]], scales[[group]], labels[group], n_maps, counts[group], figure_font)
    }
  }, finally = grDevices::dev.off())
  grDevices::png(png, width = width_mm, height = height_mm, units = "mm", res = 180,
                 type = "cairo", family = figure_font, pointsize = 9, bg = "white")
  tryCatch({
    draw_branch_tree(tree, rates$whole_phenome, scales$whole_phenome,
                     labels["whole_phenome"], n_maps, counts["whole_phenome"], figure_font)
  }, finally = grDevices::dev.off())
  scale_file <- file.path(figure_directory, "branch-tree-colour-scales.csv")
  write.csv(scale_table, scale_file, row.names = FALSE)
  invisible(list(pdf = pdf, preview = png, scales = scale_file))
}

if (sys.nframe() == 0L) {
  if (!file.exists("ontophylo.Rproj") && file.exists("ontophylo/ontophylo.Rproj")) setwd("ontophylo")
  arguments <- commandArgs(trailingOnly = TRUE)
  if (!length(arguments) || !arguments[1] %in% c("savimatrix", "silva_moreira")) {
    stop("Usage: Rscript analyses/reconstruction/09_plot_branch_trees.R savimatrix|silva_moreira [result_directory]")
  }
  dataset <- arguments[1]
  result_directory <- file.path("results/reconstruction", dataset)
  if (length(arguments) >= 2L) result_directory <- arguments[2]
  output <- render_branch_trees(result_directory, dataset)
  cat("Branch trees saved to", output$pdf, "\n")
}
