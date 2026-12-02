# Downstream summaries of branch-rate matrices collected from complete maps.
# Run from ontophylo/: Rscript analyses/reconstruction/04_summarize.R savimatrix
# Sourcing this file defines functions only, for validation and interactive use.

summarize_samples <- function(samples) {
  stopifnot(is.matrix(samples), all(is.finite(samples)))
  out <- data.frame(mean = rowMeans(samples), median = NA_real_, sd = NA_real_,
                    lower = NA_real_, upper = NA_real_)
  for (i in seq_len(nrow(samples))) {
    out$median[i] <- median(samples[i, ])
    out$sd[i] <- sd(samples[i, ])
    bounds <- quantile(samples[i, ], c(0.025, 0.975), names = FALSE)
    out$lower[i] <- bounds[1]
    out$upper[i] <- bounds[2]
  }
  out
}

# A nominal Pearson test. Detrending controls one linear-time covariate (df=n-3).
# It does not remove temporal autocorrelation or phylogenetic dependence.
pearson_result <- function(x, y, time = NULL) {
  keep <- is.finite(x) & is.finite(y)
  if (!is.null(time)) keep <- keep & is.finite(time)
  x <- x[keep]
  y <- y[keep]
  n <- length(x)
  df <- n - 2L
  if (!is.null(time)) df <- n - 3L
  answer <- data.frame(n = n, df = df, r = NA_real_, p_nominal = NA_real_,
                       reason = "")
  if (df < 1L) {
    answer$reason <- "insufficient observations"
    return(answer)
  }
  if (!is.null(time)) {
    time <- time[keep]
    x <- residuals(lm(x ~ time))
    y <- residuals(lm(y ~ time))
  }
  # Numerically exact trends can leave floating-point residuals with no signal.
  scale_x <- max(1, max(abs(x)))
  scale_y <- max(1, max(abs(y)))
  if (sd(x) < 1e-12 * scale_x || sd(y) < 1e-12 * scale_y) {
    answer$reason <- "constant or numerically constant observations"
    return(answer)
  }
  r <- max(-1, min(1, cor(x, y)))
  statistic <- abs(r) * sqrt(df / max(0, 1 - r * r))
  answer$r <- r
  answer$p_nominal <- 2 * pt(statistic, df = df, lower.tail = FALSE)
  answer
}

# Exact empirical Hymenoptera transformation/filter order and test family.
paper_branch_correlations <- function(rate_matrix) {
  stopifnot(is.matrix(rate_matrix), ncol(rate_matrix) >= 2L,
            all(is.finite(rate_matrix)), all(rate_matrix >= 0))
  transformed <- log(rate_matrix + 1e-6)
  for (j in seq_len(ncol(transformed))) {
    s <- sd(transformed[, j])
    if (!is.finite(s) || s < 1e-12) {
      transformed[, j] <- NA_real_
      next
    }
    transformed[, j] <- (transformed[, j] - mean(transformed[, j])) / s
    limits <- quantile(transformed[, j], c(0.01, 0.99), names = FALSE)
    outside <- transformed[, j] < limits[1] | transformed[, j] > limits[2]
    transformed[outside, j] <- NA_real_
  }
  answers <- list()
  k <- 0L
  for (i in seq_len(ncol(transformed) - 1L)) {
    for (j in seq(i + 1L, ncol(transformed))) {
      k <- k + 1L
      test <- pearson_result(transformed[, i], transformed[, j])
      answers[[k]] <- data.frame(group1 = colnames(transformed)[i],
                                 group2 = colnames(transformed)[j], test)
    }
  }
  out <- do.call(rbind, answers)
  # Count all planned pairs, including undefined pairs, in the adjustment family.
  out$p_bonferroni <- p.adjust(out$p_nominal, method = "bonferroni", n = nrow(out))
  out$significant_bonferroni <- out$p_bonferroni < 0.05
  out
}

correlation_intervals <- function(samples, key_columns) {
  key <- do.call(paste, c(samples[key_columns], sep = "|"))
  keys <- unique(key)
  out <- list()
  for (i in seq_along(keys)) {
    rows <- which(key == keys[i])
    values <- samples$r[rows]
    finite <- values[is.finite(values)]
    bounds <- rep(NA_real_, 3)
    if (length(finite)) bounds <- quantile(finite, c(0.025, 0.5, 0.975), names = FALSE)
    out[[i]] <- data.frame(samples[rows[1], key_columns, drop = FALSE],
      n_maps = length(rows), n_defined = length(finite), lower_r = bounds[1],
      median_r = bounds[2], upper_r = bounds[3], row.names = NULL)
  }
  do.call(rbind, out)
}

# All bins are complete, nonoverlapping and measured in source time units.
# Averaging over the uniform plotting grid follows the paper's empirical code.
bin_trajectories <- function(time, samples, tree_height, bin_width = 20) {
  stopifnot(length(time) == nrow(samples), is.finite(bin_width), bin_width > 0)
  n_bins <- floor(tree_height / bin_width)
  if (n_bins < 1L) stop("The tree has no complete temporal bin at this width.")
  bins <- data.frame(bin = seq_len(n_bins), lower = (seq_len(n_bins) - 1) * bin_width,
                     upper = seq_len(n_bins) * bin_width)
  bins$midpoint <- (bins$lower + bins$upper) / 2
  bins$n_grid_points <- 0L
  binned <- matrix(NA_real_, n_bins, ncol(samples),
                    dimnames = list(paste0("bin_", seq_len(n_bins)), colnames(samples)))
  for (i in seq_len(n_bins)) {
    selected <- which(time >= bins$lower[i] & time < bins$upper[i])
    if (!length(selected)) stop("A complete bin has no plotting-grid samples.")
    bins$n_grid_points[i] <- length(selected)
    binned[i, ] <- colMeans(samples[selected, , drop = FALSE])
  }
  list(bins = bins, samples = binned,
       omitted_rootward_interval = c(lower = n_bins * bin_width, upper = tree_height))
}

temporal_tests <- function(whole, neff, pc, time) {
  series <- list(Neff_plus = neff, Pc = pc)
  answers <- list()
  k <- 0L
  for (metric in names(series)) {
    for (method in c("ordinary", "linear_detrended")) {
      k <- k + 1L
      trend <- if (method == "linear_detrended") time else NULL
      test <- pearson_result(series[[metric]], whole, time = trend)
      answers[[k]] <- data.frame(metric = metric, comparison = "whole_phenome_rate",
                                 method = method, test)
    }
  }
  out <- do.call(rbind, answers)
  out$p_bonferroni <- p.adjust(out$p_nominal, method = "bonferroni", n = 4L)
  out
}

summarize_reconstruction <- function(tree, region_rates, character_metadata = NULL,
                                     n_points = 1000L, bin_width = 20) {
  required_exports <- c("phenomic_metrics", "branch_rate_thru_time_Multi")
  stopifnot(requireNamespace("ontophylo", quietly = TRUE),
            all(required_exports %in% getNamespaceExports("ontophylo")),
            inherits(tree, "phylo"), ape::is.rooted(tree), ape::is.ultrametric(tree),
            is.list(region_rates), length(region_rates) >= 2L,
            !is.null(names(region_rates)), !anyDuplicated(names(region_rates)),
            !any(names(region_rates) == ""), !"whole_phenome" %in% names(region_rates))
  groups <- names(region_rates)
  n_branches <- nrow(tree$edge)
  n_maps <- ncol(region_rates[[1]])
  map_ids <- colnames(region_rates[[1]])
  stopifnot(n_maps >= 1L, !is.null(map_ids), !anyDuplicated(map_ids), !anyNA(map_ids))
  whole <- matrix(0, n_branches, n_maps,
                   dimnames = list(paste0("branch_", seq_len(n_branches)), map_ids))
  pipeline <- list(groups = list(), memberships = NULL)
  branch_tables <- list()
  marginal_tables <- list()
  marginal_samples <- list()
  mean_rates <- matrix(0, n_branches, length(groups), dimnames = list(NULL, groups))
  if (!is.null(character_metadata)) {
    stopifnot(all(c("character_id", "group") %in% names(character_metadata)),
              !anyDuplicated(character_metadata$character_id),
              !anyNA(character_metadata$character_id), !anyNA(character_metadata$group),
              all(character_metadata$group %in% groups))
    memberships <- list()
    for (group in groups) {
      memberships[[group]] <- character_metadata$character_id[character_metadata$group == group]
      if (!length(memberships[[group]])) stop("No retained mapped characters in group: ", group,
        ". An unavailable group cannot be represented by an invented zero history.")
    }
    pipeline$memberships <- memberships
  }
  for (group in groups) {
    rates <- region_rates[[group]]
    stopifnot(is.matrix(rates), is.numeric(rates),
              identical(dim(rates), c(n_branches, n_maps)),
              identical(colnames(rates), map_ids), all(is.finite(rates)), all(rates >= 0))
    pipeline$groups[[group]] <- list(tree = tree, rate_samples = rates)
    whole <- whole + rates
    mean_rates[, group] <- rowMeans(rates)
    branch_tables[[group]] <- data.frame(group = group, edge = seq_len(n_branches),
      parent = tree$edge[, 1], child = tree$edge[, 2], branch_length = tree$edge.length,
      summarize_samples(rates), row.names = NULL)
  }
  branch_tables$whole_phenome <- data.frame(group = "whole_phenome", edge = seq_len(n_branches),
    parent = tree$edge[, 1], child = tree$edge[, 2], branch_length = tree$edge.length,
    summarize_samples(whole), row.names = NULL)

  # Whole-phenome rates include all regions once; they are not another region.
  all_rates <- region_rates
  all_rates$whole_phenome <- whole
  for (group in names(all_rates)) {
    map_vectors <- vector("list", n_maps)
    for (i in seq_len(n_maps)) map_vectors[[i]] <- all_rates[[group]][, i]
    curve <- ontophylo::branch_rate_thru_time_Multi(tree, map_vectors,
      n_points = n_points, time_scale = "age", return_samples = TRUE)
    colnames(curve$samples) <- map_ids
    marginal_samples[[group]] <- curve$samples
    marginal_tables[[group]] <- data.frame(group = group, curve$summary, row.names = NULL)
  }
  time <- curve$summary$time
  tree_height <- max(ape::node.depth.edgelength(tree))

  # Keep raw correlations in exports; never replace nonsignificant r with zero.
  branch_correlation <- paper_branch_correlations(mean_rates)
  branch_map_tests <- vector("list", n_maps)
  for (i in seq_len(n_maps)) {
    one_map <- mean_rates
    for (group in groups) one_map[, group] <- region_rates[[group]][, i]
    test <- paper_branch_correlations(one_map)
    branch_map_tests[[i]] <- data.frame(map = map_ids[i], test)
  }
  branch_map_tests <- do.call(rbind, branch_map_tests)
  branch_intervals <- correlation_intervals(branch_map_tests, c("group1", "group2"))

  # Primary = inclusive empirical cutoff with no acceleration assigned to a
  # constant vector. Also retain literal old-code and strict-cutoff sensitivities.
  variants <- data.frame(variant = c("primary", "legacy_constant_include", "strict_cutoff"),
    ties = c("include", "include", "exclude"),
    constant = c("unclassified", "include", "unclassified"))
  metrics <- list()
  temporal_mean <- list()
  temporal_maps <- list()
  temporal_intervals <- list()
  threshold_tables <- list()
  metric_tables <- list()
  binned_samples <- list()
  whole_bins <- bin_trajectories(time, marginal_samples$whole_phenome, tree_height, bin_width)
  for (v in seq_len(nrow(variants))) {
    variant <- variants$variant[v]
    metric <- ontophylo::phenomic_metrics(pipeline, groups = groups, lower_q = 0.05,
      upper_q = 0.95, ties = variants$ties[v], constant = variants$constant[v], n_points = n_points)
    retained <- c("Neff_plus", "Pc", "fraction_plus", "entropy_plus")
    metric$samples <- metric$samples[retained]
    metric$summary <- metric$summary[metric$summary$metric %in% retained, ]
    metric$regimes$decelerated <- NULL
    stopifnot(isTRUE(all.equal(as.numeric(rownames(metric$samples$Pc)), as.numeric(time),
                               tolerance = 1e-12)))
    metrics[[variant]] <- metric
    metric_tables[[variant]] <- data.frame(variant = variant, metric$summary, row.names = NULL)
    threshold_tables[[variant]] <- data.frame(variant = variant, metric$regimes$thresholds)
    neff_bins <- bin_trajectories(time, metric$samples$Neff_plus, tree_height, bin_width)
    pc_bins <- bin_trajectories(time, metric$samples$Pc, tree_height, bin_width)
    binned_samples[[variant]] <- list(whole_phenome = whole_bins$samples,
      Neff_plus = neff_bins$samples, Pc = pc_bins$samples)
    test <- temporal_tests(rowMeans(whole_bins$samples), rowMeans(neff_bins$samples),
                           rowMeans(pc_bins$samples), whole_bins$bins$midpoint)
    temporal_mean[[variant]] <- data.frame(variant = variant, test)
    per_map <- vector("list", n_maps)
    for (i in seq_len(n_maps)) {
      test <- temporal_tests(whole_bins$samples[, i], neff_bins$samples[, i],
                             pc_bins$samples[, i], whole_bins$bins$midpoint)
      per_map[[i]] <- data.frame(variant = variant, map = map_ids[i], test)
    }
    per_map <- do.call(rbind, per_map)
    temporal_maps[[variant]] <- per_map
    temporal_intervals[[variant]] <- correlation_intervals(per_map, c("variant", "metric", "method"))
  }
  thresholds <- do.call(rbind, threshold_tables)
  primary_thresholds <- thresholds[thresholds$variant == "primary", ]
  diagnostic <- data.frame(item = c("groups", "branches", "maps", "plot_time_points",
    "complete_temporal_bins", "bin_width", "constant_region_map_vectors",
    "zero_upper_cutoff_region_map_vectors", "nonconstant_zero_upper_cutoff_vectors",
    "maximum_primary_accelerated_branches"),
    value = c(length(groups), n_branches, n_maps, length(time), nrow(whole_bins$bins),
      bin_width, sum(primary_thresholds$constant), sum(primary_thresholds$upper == 0),
      sum(primary_thresholds$upper == 0 & !primary_thresholds$constant),
      max(primary_thresholds$n_accelerated)))
  list(tree = tree, groups = groups, settings = list(n_points = n_points, bin_width = bin_width,
    normalization = "none", time_unit = "source units", variants = variants),
    whole_phenome_branch_rates = whole, branch_summary = do.call(rbind, branch_tables),
    marginal_samples = marginal_samples, marginal_summary = do.call(rbind, marginal_tables),
    branch_correlations = branch_correlation, branch_correlation_samples = branch_map_tests,
    branch_correlation_intervals = branch_intervals, metrics = metrics,
    metric_summary = do.call(rbind, metric_tables), thresholds = thresholds,
    bins = whole_bins$bins, omitted_rootward_interval = whole_bins$omitted_rootward_interval,
    binned_samples = binned_samples, temporal_correlations = do.call(rbind, temporal_mean),
    temporal_correlation_samples = do.call(rbind, temporal_maps),
    temporal_correlation_intervals = do.call(rbind, temporal_intervals), diagnostics = diagnostic)
}

if (sys.nframe() == 0L) {
  if (!file.exists("ontophylo.Rproj") && file.exists("ontophylo/ontophylo.Rproj")) setwd("ontophylo")
  arguments <- commandArgs(trailingOnly = TRUE)
  if (length(arguments) < 1L || !arguments[1] %in% c("savimatrix", "silva_moreira")) {
    stop("Usage: Rscript analyses/reconstruction/04_summarize.R savimatrix|silva_moreira [result_directory]")
  }
  dataset <- arguments[1]
  result_directory <- file.path("results/reconstruction", dataset)
  if (length(arguments) >= 2L) result_directory <- arguments[2]
  source("analyses/reconstruction/runtime.R")
  input_files <- file.path(result_directory, c("inputs.rds", "group_branch_rates.rds",
    "retained-characters.csv", "group-rate-metadata.rds"))
  if (!all(file.exists(input_files))) stop("Complete collected rates and provenance are required; run 03_collect.R first.")
  input_manifest <- data.frame(file = basename(input_files), sha256 = NA_character_)
  for (i in seq_along(input_files)) {
    input_manifest$sha256[i] <- digest::digest(file = input_files[i], algo = "sha256")
  }
  inputs <- readRDS(input_files[1])
  region_rates <- readRDS(input_files[2])
  membership <- read.csv(input_files[3], stringsAsFactors = FALSE)
  provenance <- readRDS(input_files[4])
  stopifnot(identical(provenance$input_sha256, input_manifest$sha256[1]),
            identical(provenance$group_rates_sha256, input_manifest$sha256[2]),
            identical(provenance$retained_character_sha256, input_manifest$sha256[3]),
            identical(provenance$tree, inputs$tree),
            identical(as.character(provenance$retained_character_ids), as.character(membership$character_id)))
  source_rows <- match(membership$character_id, inputs$characters$character_id)
  stopifnot(!anyNA(source_rows),
            identical(as.character(membership$group), as.character(inputs$characters$group[source_rows])))
  result <- summarize_reconstruction(inputs$tree, region_rates, membership)
  result$character_metadata <- membership
  result$original_character_metadata <- inputs$characters
  result$collection_provenance <- provenance
  output_directory <- file.path(result_directory, "summary")
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_along(input_files)) {
    stopifnot(input_manifest$sha256[i] == digest::digest(file = input_files[i], algo = "sha256"))
  }
  result$input_manifest <- input_manifest
  saveRDS(result, file.path(output_directory, "reconstruction-summary.rds"))
  write.csv(input_manifest, file.path(output_directory, "input-manifest.csv"), row.names = FALSE)
  tables <- c("branch_summary", "marginal_summary", "branch_correlations",
    "branch_correlation_intervals", "metric_summary", "thresholds", "bins",
    "temporal_correlations", "temporal_correlation_intervals", "diagnostics")
  for (name in tables) {
    write.csv(result[[name]], file.path(output_directory, paste0(name, ".csv")), row.names = FALSE)
  }
  writeLines(capture.output(sessionInfo()), file.path(output_directory, "session-info.txt"))
  writeLines(c(
    "Primary relative acceleration: inclusive 95th percentile, constant vectors unclassified.",
    "Legacy constant-including and strict-cutoff results are labelled sensitivities.",
    "Branch tests reproduce log(rate+1e-6), z-scores, 1-99% filtering and Bonferroni.",
    "Nominal p-values assume independent observations; maps are not independent biological replicates.",
    "Temporal tests use complete 20-source-unit bins; detrended nominal df=n-3.",
    "No AR1 significance calibration was run: these trees provide only four or five complete bins.",
    "Neff+ versus whole-phenome rate extends the paper; all quantities share underlying character histories.",
    "Intervals are conditional on fitted models, trees, sampling and character/group definitions."),
    file.path(output_directory, "interpretation.txt"))
  cat(dataset, ": reconstruction metrics and correlations summarized.\n")
}
