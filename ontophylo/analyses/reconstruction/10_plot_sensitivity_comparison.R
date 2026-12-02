# Compare existing reconstruction summaries; this script performs no inference.
# Rscript analyses/reconstruction/10_plot_sensitivity_comparison.R savimatrix

render_sensitivity_comparison <- function(primary_directory, alternative_directory) {
  source("scripts/figure_style.R", local = environment())
  primary_file <- file.path(primary_directory, "summary/reconstruction-summary.rds")
  alternative_file <- file.path(alternative_directory, "summary/reconstruction-summary.rds")
  primary <- readRDS(primary_file)
  alternative <- readRDS(alternative_file)
  stopifnot(identical(primary$tree, alternative$tree),
    identical(dim(primary$whole_phenome_branch_rates), dim(alternative$whole_phenome_branch_rates)),
    identical(colnames(primary$whole_phenome_branch_rates), colnames(alternative$whole_phenome_branch_rates)),
    identical(primary$character_metadata$character_id, alternative$character_metadata$character_id),
    setequal(primary$groups, alternative$groups))
  for (directory in c(primary_directory, alternative_directory)) {
    object <- if (directory == primary_directory) primary else alternative
    if (!is.null(object$input_manifest)) {
      for (i in seq_len(nrow(object$input_manifest))) {
        path <- file.path(directory, object$input_manifest$file[i])
        if (file.exists(path)) stopifnot(object$input_manifest$sha256[i] == digest::digest(file = path, algo = "sha256"))
      }
    }
  }
  whole_difference <- max(abs(primary$whole_phenome_branch_rates - alternative$whole_phenome_branch_rates))
  stopifnot(isTRUE(all.equal(primary$whole_phenome_branch_rates,
                            alternative$whole_phenome_branch_rates, tolerance = 1e-10)))
  labels <- c(primary = "Supplied groups; inclusive cutoff", strict = "Supplied groups; strict cutoff",
              reassigned = "Reassigned groups; inclusive cutoff")
  curves <- data.frame()
  comparison <- data.frame()
  for (metric in c("Neff_plus", "Pc")) {
    baseline <- primary$metric_summary[primary$metric_summary$variant == "primary" &
                                       primary$metric_summary$metric == metric, ]
    baseline_samples <- primary$metrics$primary$samples[[metric]]
    for (scenario in names(labels)) {
      object <- primary
      variant <- "primary"
      if (scenario == "strict") variant <- "strict_cutoff"
      if (scenario == "reassigned") object <- alternative
      rows <- object$metric_summary[object$metric_summary$variant == variant &
                                    object$metric_summary$metric == metric, ]
      samples <- object$metrics[[variant]]$samples[[metric]]
      stopifnot(identical(rows$time, baseline$time), identical(dimnames(samples), dimnames(baseline_samples)))
      curves <- rbind(curves, data.frame(metric = metric, scenario = scenario, time = rows$time, mean = rows$mean))
      difference <- rows$mean - baseline$mean
      present <- which.min(rows$time)
      comparison <- rbind(comparison, data.frame(metric = metric, scenario = scenario,
        present_mean = rows$mean[present], present_difference_from_primary = difference[present],
        maximum_absolute_mean_difference = max(abs(difference)),
        changed_map_trajectories = sum(colSums(abs(samples - baseline_samples) > 1e-12) > 0),
        maps = ncol(samples)))
    }
  }
  curves$metric <- factor(curves$metric, levels = c("Neff_plus", "Pc"), labels = c("Neff+", "Pc"))
  curves$scenario <- factor(curves$scenario, levels = names(labels))
  height <- max(ape::node.depth.edgelength(primary$tree))
  age_breaks <- pretty(c(0, height), n = 5)
  age_breaks <- age_breaks[age_breaks >= 0 & age_breaks <= height]
  plot <- ggplot(curves, aes(time, mean, colour = scenario, linetype = scenario)) +
    geom_line(linewidth = 0.6) + facet_wrap(~metric, ncol = 1, scales = "free_y") +
    scale_colour_manual(values = c(primary = "#333333", strict = "#D55E00", reassigned = "#0072B2"), labels = labels) +
    scale_linetype_manual(values = c(primary = "solid", strict = "dashed", reassigned = "dotdash"), labels = labels) +
    scale_x_reverse(limits = c(height, 0), breaks = age_breaks, expand = expansion(mult = 0.01)) +
    expand_limits(y = 0) + labs(x = "Age before present (source time units)", y = "Mean across conditional maps") +
    theme_audit() + theme(legend.position = "bottom", panel.spacing = grid::unit(6, "mm")) +
    guides(colour = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1))
  figure_directory <- file.path(primary_directory, "figures")
  dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)
  figure <- file.path(figure_directory, "group-threshold-sensitivity.pdf")
  save_audit_figure(plot, figure, width_mm = 180, height_mm = 170)
  comparison_file <- file.path(primary_directory, "report-group-threshold-sensitivity.csv")
  write.csv(comparison, comparison_file, row.names = FALSE)
  source_files <- data.frame(scenario = c("primary", "reassigned"),
    summary_file = c(primary_file, alternative_file),
    sha256 = c(digest::digest(file = primary_file, algo = "sha256"),
               digest::digest(file = alternative_file, algo = "sha256")))
  write.csv(source_files, file.path(primary_directory, "report-sensitivity-source-files.csv"), row.names = FALSE)
  reassignment_file <- file.path(alternative_directory, "group-reassignments.csv")
  reassignments <- if (file.exists(reassignment_file)) read.csv(reassignment_file, stringsAsFactors = FALSE) else NULL
  primary_zero <- sum(primary$thresholds$variant == "primary" & primary$thresholds$upper == 0)
  alternative_zero <- sum(alternative$thresholds$variant == "primary" & alternative$thresholds$upper == 0)
  invisible(list(figure = figure, comparison = comparison, comparison_file = comparison_file,
    reassignments = reassignments, whole_maximum_absolute_difference = whole_difference,
    primary_zero_cutoffs = primary_zero, alternative_zero_cutoffs = alternative_zero))
}

if (sys.nframe() == 0L) {
  if (!file.exists("ontophylo.Rproj") && file.exists("ontophylo/ontophylo.Rproj")) setwd("ontophylo")
  arguments <- commandArgs(trailingOnly = TRUE)
  if (!length(arguments) || !arguments[1] %in% c("savimatrix", "silva_moreira")) {
    stop("Usage: Rscript analyses/reconstruction/10_plot_sensitivity_comparison.R savimatrix|silva_moreira [primary_directory] [alternative_directory]")
  }
  dataset <- arguments[1]
  primary_directory <- file.path("results/reconstruction", dataset)
  alternative_directory <- file.path("results/reconstruction", paste0(dataset, "_group_sensitivity"))
  if (length(arguments) >= 2L) primary_directory <- arguments[2]
  if (length(arguments) >= 3L) alternative_directory <- arguments[3]
  output <- render_sensitivity_comparison(primary_directory, alternative_directory)
  cat("Sensitivity comparison saved to", output$figure, "\n")
}
