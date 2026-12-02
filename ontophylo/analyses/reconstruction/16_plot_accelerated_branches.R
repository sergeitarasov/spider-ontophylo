# Visualize the saved classifications used for Neff+ and Pc.
# Rscript analyses/reconstruction/16_plot_accelerated_branches.R savimatrix|silva_moreira
# No fitting, stochastic mapping or classification of mean rates is performed.

acceleration_cutoff_summary <- function(group, n_characters, cutoffs, constant, ties,
                                         primary, strict, example, summary_hash, rates_hash) {
  n_maps <- length(cutoffs)
  n_branches <- nrow(primary)
  q <- quantile(cutoffs, c(0, 0.025, 0.5, 0.975, 1), names = FALSE)
  n_primary <- colSums(primary)
  n_strict <- colSums(strict)
  differences <- primary != strict
  data.frame(group = group, retained_characters = n_characters,
    n_maps = n_maps, n_branches = n_branches, example_map = "map_10",
    q95_min = q[1], q95_q025 = q[2], q95_median = q[3], q95_q975 = q[4], q95_max = q[5],
    primary_accelerated_min = min(n_primary), primary_accelerated_mean = mean(n_primary),
    primary_accelerated_median = median(n_primary), primary_accelerated_max = max(n_primary),
    strict_accelerated_min = min(n_strict), strict_accelerated_mean = mean(n_strict),
    strict_accelerated_median = median(n_strict), strict_accelerated_max = max(n_strict),
    maps_with_cutoff_ties = sum(ties > 0), tied_branch_map_cases = sum(ties),
    positive_cutoff_tied_maps = sum(ties > 0 & cutoffs > 0), zero_cutoff_maps = sum(cutoffs == 0),
    nonconstant_zero_cutoff_maps = sum(cutoffs == 0 & !constant), constant_maps = sum(constant),
    classification_changed_maps = sum(colSums(differences) > 0),
    classification_changed_branch_map_cases = sum(differences),
    max_frequency_difference = max(abs(rowMeans(primary) - rowMeans(strict))),
    map_10_cutoff = cutoffs[example], map_10_primary_count = n_primary[example],
    map_10_strict_count = n_strict[example], map_10_constant = constant[example],
    rate_unit = "individual-character changes / source time unit",
    summary_sha256 = summary_hash, rates_sha256 = rates_hash)
}

read_acceleration_plot_data <- function(result_directory) {
  summary_file <- file.path(result_directory, "summary/reconstruction-summary.rds")
  rates_file <- file.path(result_directory, "group_branch_rates.rds")
  result <- readRDS(summary_file)
  rates <- readRDS(rates_file)
  for (i in seq_len(nrow(result$input_manifest))) {
    file <- file.path(result_directory, result$input_manifest$file[i])
    if (!file.exists(file) || !identical(result$input_manifest$sha256[i],
        digest::digest(file = file, algo = "sha256"))) stop("Input fingerprint mismatch: ", file)
  }
  groups <- result$groups
  tree <- result$tree
  primary <- result$metrics$primary$regimes
  strict <- result$metrics$strict_cutoff$regimes
  stopifnot(identical(groups, names(rates)), !"whole_phenome" %in% groups,
    identical(primary$groups, groups), identical(strict$groups, groups),
    identical(primary$tree, tree), identical(strict$tree, tree),
    primary$settings$upper_q == 0.95, strict$settings$upper_q == 0.95,
    primary$settings$ties == "include", strict$settings$ties == "exclude",
    primary$settings$constant == "unclassified", strict$settings$constant == "unclassified",
    length(primary$shared_characters) == 0L, inherits(tree, "phylo"),
    all(is.finite(tree$edge.length)), all(tree$edge.length > 0))
  maps <- colnames(rates[[1]])
  n_maps <- length(maps)
  n_branches <- nrow(tree$edge)
  stopifnot(n_maps == 1000L, identical(maps, paste0("map_", seq_len(n_maps))),
    identical(dimnames(primary$accelerated), dimnames(strict$accelerated)),
    identical(dimnames(primary$accelerated), list(paste0("branch_", seq_len(n_branches)), groups, maps)))
  example <- match("map_10", maps)
  stopifnot(!is.na(example))
  heights <- ape::node.depth.edgelength(tree)[seq_along(tree$tip.label)]
  stopifnot(diff(range(heights)) < 1e-7 * max(heights))
  summary_hash <- digest::digest(file = summary_file, algo = "sha256")
  rates_hash <- digest::digest(file = rates_file, algo = "sha256")
  branches <- data.frame()
  cutoff_summary <- data.frame()
  for (g in seq_along(groups)) {
    group <- groups[g]
    x <- rates[[group]]
    stopifnot(identical(dim(x), c(n_branches, n_maps)), identical(colnames(x), maps),
      identical(rownames(x), paste0("branch_", seq_len(n_branches))), all(is.finite(x)), all(x >= 0))
    ids <- result$character_metadata$character_id[result$character_metadata$group == group]
    stopifnot(length(ids) > 0L, identical(primary$memberships[[group]], ids))
    p <- matrix(primary$accelerated[, g, ], n_branches, n_maps)
    s <- matrix(strict$accelerated[, g, ], n_branches, n_maps)
    cutoffs <- numeric(n_maps)
    constant <- logical(n_maps)
    ties <- integer(n_maps)
    stored_primary <- primary$thresholds[primary$thresholds$group == group, ]
    stored_strict <- strict$thresholds[strict$thresholds$group == group, ]
    stopifnot(!anyDuplicated(stored_primary$map), !anyDuplicated(stored_strict$map),
      setequal(stored_primary$map, seq_len(n_maps)), setequal(stored_strict$map, seq_len(n_maps)))
    stored_primary <- stored_primary[match(seq_len(n_maps), stored_primary$map), ]
    stored_strict <- stored_strict[match(seq_len(n_maps), stored_strict$map), ]
    for (m in seq_len(n_maps)) {
      values <- x[, m]
      cutoffs[m] <- quantile(values, 0.95, names = FALSE, type = 7)
      constant[m] <- min(values) == max(values)
      ties[m] <- sum(values == cutoffs[m])
      expected_primary <- as.integer(values >= cutoffs[m])
      expected_strict <- as.integer(values > cutoffs[m])
      if (constant[m]) {
        expected_primary[] <- 0L
        expected_strict[] <- 0L
      }
      stopifnot(identical(as.integer(p[, m]), expected_primary),
        identical(as.integer(s[, m]), expected_strict))
    }
    stopifnot(isTRUE(all.equal(cutoffs, stored_primary$upper, tolerance = 1e-13)),
      isTRUE(all.equal(cutoffs, stored_strict$upper, tolerance = 1e-13)),
      identical(constant, stored_primary$constant), identical(constant, stored_strict$constant),
      all(colSums(p) == stored_primary$n_accelerated), all(colSums(s) == stored_strict$n_accelerated))
    frequency <- rowMeans(p)
    strict_frequency <- rowMeans(s)
    saved_frequency <- primary$branch_summary$accelerated_frequency[primary$branch_summary$group == group]
    stopifnot(max(abs(frequency - saved_frequency)) < 1e-14)
    branches <- rbind(branches, data.frame(group = group, edge = seq_len(n_branches),
      parent = tree$edge[, 1], child = tree$edge[, 2], branch_length = tree$edge.length,
      primary_frequency = frequency, strict_frequency = strict_frequency,
      map_10_rate = x[, example], map_10_primary = p[, example], map_10_strict = s[, example],
      map_10_cutoff = cutoffs[example], map_10_constant = constant[example],
      summary_sha256 = summary_hash, rates_sha256 = rates_hash))
    cutoff_summary <- rbind(cutoff_summary, acceleration_cutoff_summary(group, length(ids),
      cutoffs, constant, ties, p, s, example, summary_hash, rates_hash))
  }
  # A separate comparison only: never append the whole phenome to groups or
  # to the elementary-region masks that define Neff+ and Pc.
  whole <- result$whole_phenome_branch_rates
  summed <- rates[[1]] * 0
  for (group in groups) summed <- summed + rates[[group]]
  stopifnot(identical(whole, summed))
  whole_primary <- whole_strict <- matrix(0L, n_branches, n_maps)
  whole_cutoffs <- numeric(n_maps)
  whole_constant <- logical(n_maps)
  whole_ties <- integer(n_maps)
  for (m in seq_len(n_maps)) {
    values <- whole[, m]
    whole_cutoffs[m] <- quantile(values, 0.95, names = FALSE, type = 7)
    whole_constant[m] <- min(values) == max(values)
    whole_ties[m] <- sum(values == whole_cutoffs[m])
    if (!whole_constant[m]) {
      whole_primary[, m] <- as.integer(values >= whole_cutoffs[m])
      whole_strict[, m] <- as.integer(values > whole_cutoffs[m])
    }
  }
  whole_branches <- data.frame(group = "whole_phenome", edge = seq_len(n_branches),
    parent = tree$edge[, 1], child = tree$edge[, 2], branch_length = tree$edge.length,
    primary_frequency = rowMeans(whole_primary), strict_frequency = rowMeans(whole_strict),
    map_10_rate = whole[, example], map_10_primary = whole_primary[, example],
    map_10_strict = whole_strict[, example], map_10_cutoff = whole_cutoffs[example],
    map_10_constant = whole_constant[example], summary_sha256 = summary_hash, rates_sha256 = rates_hash,
    comparison_role = "whole-phenome comparison", included_in_pattern_dimensions = FALSE)
  whole_summary <- acceleration_cutoff_summary("whole_phenome", nrow(result$character_metadata),
    whole_cutoffs, whole_constant, whole_ties, whole_primary, whole_strict, example, summary_hash, rates_hash)
  whole_summary$comparison_role <- "whole-phenome comparison"
  whole_summary$included_in_pattern_dimensions <- FALSE
  list(tree = tree, groups = groups, branches = branches, cutoffs = cutoff_summary,
       whole_reference = list(branches = whole_branches, cutoffs = whole_summary),
       summary_sha256 = summary_hash, rates_sha256 = rates_hash)
}

acceleration_colours <- function(values, binary = FALSE) {
  if (binary) return(ifelse(values == 1, "#0072B2", "#C9CFD4"))
  palette <- grDevices::colorRampPalette(c("#D9DEE3", "#9CCBDE", "#3A91BC", "#00659C", "#003C6C"))(256)
  palette[1L + round(255 * values)]
}

draw_acceleration_tree <- function(tree, rows, cutoff, label, font, kind = "frequency", strict = FALSE,
                                   reference = FALSE) {
  binary <- kind == "example"
  values <- rows$primary_frequency
  if (strict) values <- rows$strict_frequency
  if (binary) values <- rows$map_10_primary
  if (binary && strict) values <- rows$map_10_strict
  height <- max(ape::node.depth.edgelength(tree))
  method <- if (strict) "STRICT SENSITIVITY" else "PRIMARY"
  if (reference) method <- "COMPARISON ONLY"
  operation <- if (strict) ">" else ">="
  description <- if (binary) "map_10 classification" else "across-map acceleration frequency"
  layout(matrix(c(1, 2), nrow = 1), widths = c(0.79, 0.21))
  par(family = font, ps = 9, cex = 1, mar = c(4.5, 0.8, 3.2, 0.5),
      mgp = c(2.5, 0.7, 0), tcl = -0.25, xaxs = "i", yaxs = "i")
  ape::plot.phylo(tree, type = "phylogram", use.edge.length = TRUE,
    edge.color = acceleration_colours(values, binary), edge.width = 2,
    show.tip.label = TRUE, show.node.label = FALSE, font = 1, cex = 1,
    label.offset = height * 0.015, x.lim = c(-0.015 * height, 1.95 * height),
    y.lim = c(0.35, length(tree$tip.label) + 0.65), no.margin = FALSE, root.edge = FALSE)
  breaks <- pretty(c(0, height), n = 5)
  breaks <- breaks[breaks >= 0 & breaks <= height]
  axis(1, at = height - breaks, labels = format(breaks, trim = TRUE))
  mtext("Age before present (source time units)", side = 1, line = 2.5, cex = 10 / 9)
  mtext(paste0(label, " | ", description), side = 3, line = 1.6, adj = 0, cex = 11 / 9, font = 2)
  cutoff_label <- if (reference) " whole-phenome q95 within each map" else " regional q95 within each map"
  mtext(paste0(method, ": rate ", operation, cutoff_label),
        side = 3, line = 0.35, adj = 0)
  par(mar = c(4.5, 0.3, 3.2, 0.5), xpd = NA)
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  text(0, 1, method, adj = c(0, 1), font = 2)
  if (binary) {
    text(0, 0.93, "Preselected map_10", adj = c(0, 1), font = 2)
    rect(0.01, 0.84, 0.12, 0.865, col = "#0072B2", border = NA)
    text(0.17, 0.8525, "Accelerated", adj = c(0, 0.5))
    rect(0.01, 0.77, 0.12, 0.795, col = "#C9CFD4", border = NA)
    other <- if (cutoff$map_10_constant) "Unclassified" else "Not accelerated"
    text(0.17, 0.7825, other, adj = c(0, 0.5))
    text(0, 0.68, "This map's q95:", adj = c(0, 1), font = 2)
    text(0, 0.63, format(signif(cutoff$map_10_cutoff, 7), trim = TRUE), adj = c(0, 1))
    text(0, 0.56, "Individual-character\nchanges / source time unit", adj = c(0, 1))
    text(0, 0.43, paste0(sum(values), " / ", nrow(rows), " branches\nclassified as accelerated"), adj = c(0, 1))
    text(0, 0.29, "One complete conditional\nreconstruction; this is\nnot a consensus tree.", adj = c(0, 1))
  } else {
    text(0, 0.93, paste0("Fraction of ", cutoff$n_maps, " maps"), adj = c(0, 1), font = 2)
    palette <- acceleration_colours(seq(0, 1, length.out = 256))
    limits <- seq(0.48, 0.84, length.out = 257)
    for (i in seq_len(256)) rect(0.01, limits[i], 0.16, limits[i + 1], col = palette[i], border = NA)
    ticks <- seq(0, 1, by = 0.25)
    positions <- 0.48 + 0.36 * ticks
    segments(0.16, positions, 0.20, positions, lwd = 0.6)
    text(0.25, positions, format(ticks, trim = TRUE), adj = c(0, 0.5))
    text(0, 0.40, "Each map has its own q95.\nThe rate of each branch\nis classified within that map.", adj = c(0, 1))
    text(0, 0.29, paste0("q95 median: ", format(signif(cutoff$q95_median, 4), trim = TRUE),
      "\n95% map interval:\n", format(signif(cutoff$q95_q025, 4), trim = TRUE), " to ",
      format(signif(cutoff$q95_q975, 4), trim = TRUE)), adj = c(0, 1))
    text(0, 0.17, "Individual-character\nchanges / source time unit", adj = c(0, 1))
  }
  if (reference) {
    text(0, 0.095, paste0(cutoff$retained_characters,
      " retained characters\nExcluded from Neff+/Pc\npattern dimensions."), adj = c(0, 1))
  } else {
    text(0, 0.075, paste0(cutoff$retained_characters, " retained characters\nConstant vectors: unclassified."), adj = c(0, 1))
  }
  invisible(NULL)
}

draw_acceleration_overview <- function(data, labels, font, dataset) {
  n <- length(data$groups)
  n_rows <- ceiling(n / 2)
  panels <- matrix(0, nrow = n_rows + 1L, ncol = 2)
  for (i in seq_len(n)) panels[ceiling(i / 2), 1L + (i - 1L) %% 2L] <- i
  panels[n_rows + 1L, ] <- n + 1L
  layout(panels, heights = c(rep(1, n_rows), 0.65))
  height <- max(ape::node.depth.edgelength(data$tree))
  for (group in data$groups) {
    rows <- data$branches[data$branches$group == group, ]
    par(family = font, ps = 9, cex = 1, mar = c(2.6, 1.4, 2.5, 1.3),
        mgp = c(1.7, 0.4, 0), tcl = -0.2, xaxs = "i", yaxs = "i")
    ape::plot.phylo(data$tree, edge.color = acceleration_colours(rows$primary_frequency),
      edge.width = 1.6, show.tip.label = FALSE, show.node.label = FALSE,
      use.edge.length = TRUE, root.edge = FALSE, no.margin = FALSE,
      x.lim = c(-0.01 * height, 1.01 * height))
    axis(1, at = c(0, height / 2, height), labels = format(signif(c(height, height / 2, 0), 3), trim = TRUE))
    mtext(labels[group], side = 3, line = 0.6, cex = 10 / 9, font = 2)
  }
  par(family = font, ps = 9, cex = 1, mar = c(0.3, 2, 0, 2), xpd = NA)
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  text(0.5, 0.96, paste0(dataset, " | PRIMARY acceleration frequency"), font = 2, cex = 11 / 9)
  palette <- acceleration_colours(seq(0, 1, length.out = 256))
  x <- seq(0.30, 0.70, length.out = 257)
  for (i in seq_len(256)) rect(x[i], 0.70, x[i + 1], 0.79, col = palette[i], border = NA)
  ticks <- seq(0, 1, by = 0.25)
  text(0.30 + 0.40 * ticks, 0.61, format(ticks, trim = TRUE))
  text(0.5, 0.45, "Fraction of 1,000 conditional maps; each region and map has its own q95.")
  text(0.5, 0.30, "Primary: rate >= q95; constant vectors unclassified. Axes: age in source time units.")
  text(0.5, 0.15, "Tip labels are in the full PDF. The whole phenome is not an extra region in Neff+.")
  invisible(NULL)
}

render_accelerated_branches <- function(result_directory, dataset = basename(result_directory)) {
  source("scripts/figure_style.R", local = environment())
  data <- read_acceleration_plot_data(result_directory)
  labels <- c(male_palp = "Male palp", female_genitalia = "Female genitalia", prosoma = "Prosoma",
    female_palp = "Female palp", legs = "Legs", abdomen = "Abdomen", behaviour = "Behaviour")
  stopifnot(all(data$groups %in% names(labels)))
  outdir <- file.path(result_directory, "figures")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  width <- 270 / 25.4
  height <- max(165, 44 + 3.8 * length(data$tree$tip.label)) / 25.4
  full_pdf <- file.path(outdir, "accelerated-branches-primary.pdf")
  grDevices::cairo_pdf(full_pdf, width = width, height = height, family = figure_font, pointsize = 9, onefile = TRUE)
  tryCatch({
    for (group in data$groups) {
      rows <- data$branches[data$branches$group == group, ]
      cutoff <- data$cutoffs[data$cutoffs$group == group, ]
      draw_acceleration_tree(data$tree, rows, cutoff, labels[group], figure_font)
      draw_acceleration_tree(data$tree, rows, cutoff, labels[group], figure_font, kind = "example")
    }
  }, finally = grDevices::dev.off())
  affected <- data$cutoffs$group[data$cutoffs$classification_changed_branch_map_cases > 0]
  sensitivity_pdf <- file.path(outdir, "accelerated-branches-strict-sensitivity.pdf")
  if (length(affected)) {
    grDevices::cairo_pdf(sensitivity_pdf, width = width, height = height,
                        family = figure_font, pointsize = 9, onefile = TRUE)
    tryCatch({
      for (group in affected) {
        rows <- data$branches[data$branches$group == group, ]
        cutoff <- data$cutoffs[data$cutoffs$group == group, ]
        draw_acceleration_tree(data$tree, rows, cutoff, labels[group], figure_font, strict = TRUE)
      }
    }, finally = grDevices::dev.off())
  } else if (file.exists(sensitivity_pdf)) {
    unlink(sensitivity_pdf)
  }
  overview_pdf <- file.path(outdir, "accelerated-branches-overview.pdf")
  overview_png <- file.path(outdir, "accelerated-branches-overview.png")
  overview_width <- 220
  overview_height <- 75 * ceiling(length(data$groups) / 2) + 45
  grDevices::cairo_pdf(overview_pdf, width = overview_width / 25.4, height = overview_height / 25.4,
                      family = figure_font, pointsize = 9)
  tryCatch(draw_acceleration_overview(data, labels, figure_font, dataset), finally = grDevices::dev.off())
  reference_pdf <- file.path(outdir, "accelerated-branches-whole-phenome-reference.pdf")
  reference_png <- file.path(outdir, "accelerated-branches-whole-phenome-reference.png")
  grDevices::cairo_pdf(reference_pdf, width = width, height = height,
                      family = figure_font, pointsize = 9, onefile = TRUE)
  tryCatch({
    draw_acceleration_tree(data$tree, data$whole_reference$branches, data$whole_reference$cutoffs,
      "Whole phenome comparison", figure_font, reference = TRUE)
    draw_acceleration_tree(data$tree, data$whole_reference$branches, data$whole_reference$cutoffs,
      "Whole phenome comparison", figure_font, kind = "example", reference = TRUE)
  }, finally = grDevices::dev.off())
  grDevices::png(reference_png, width = width * 25.4, height = height * 25.4, units = "mm", res = 180,
                 type = "cairo", family = figure_font, pointsize = 9, bg = "white")
  tryCatch(draw_acceleration_tree(data$tree, data$whole_reference$branches, data$whole_reference$cutoffs,
    "Whole phenome comparison", figure_font, reference = TRUE), finally = grDevices::dev.off())
  grDevices::png(overview_png, width = overview_width, height = overview_height, units = "mm", res = 180,
                 type = "cairo", family = figure_font, pointsize = 9, bg = "white")
  tryCatch(draw_acceleration_overview(data, labels, figure_font, dataset), finally = grDevices::dev.off())
  frequency_file <- file.path(outdir, "accelerated-branch-frequencies.csv")
  cutoff_file <- file.path(outdir, "acceleration-cutoff-summary.csv")
  write.csv(data$branches, frequency_file, row.names = FALSE)
  write.csv(data$cutoffs, cutoff_file, row.names = FALSE)
  write.csv(data$whole_reference$branches, file.path(outdir, "accelerated-whole-phenome-frequencies.csv"), row.names = FALSE)
  write.csv(data$whole_reference$cutoffs, file.path(outdir, "whole-phenome-cutoff-summary.csv"), row.names = FALSE)
  cat("Verified every primary and strict map-specific classification against saved masks.\n")
  invisible(list(primary = full_pdf, strict = sensitivity_pdf, overview = overview_png,
    frequencies = frequency_file, cutoffs = cutoff_file, whole_reference = reference_pdf))
}

if (sys.nframe() == 0L) {
  if (!file.exists("ontophylo.Rproj") && file.exists("ontophylo/ontophylo.Rproj")) setwd("ontophylo")
  arguments <- commandArgs(trailingOnly = TRUE)
  if (length(arguments) != 1L || !arguments[1] %in% c("savimatrix", "silva_moreira")) {
    stop("Usage: Rscript analyses/reconstruction/16_plot_accelerated_branches.R savimatrix|silva_moreira")
  }
  output <- render_accelerated_branches(file.path("results/reconstruction", arguments[1]), arguments[1])
  cat("Acceleration plots saved to", output$primary, "\n")
}
