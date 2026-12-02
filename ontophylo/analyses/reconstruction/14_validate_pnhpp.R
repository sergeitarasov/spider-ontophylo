# Read-only numerical validation of completed inference; writes compact audits.
# Run on Roihu from the ontophylo project root after both kernel exports finish.
# Rscript --vanilla analyses/reconstruction/14_validate_pnhpp.R
source("analyses/reconstruction/runtime.R")
validation <- data.frame()
identity_checks <- data.frame()
file_manifest <- data.frame()
for (dataset in c("savimatrix", "silva_moreira")) {
  directory <- file.path("results/reconstruction", dataset)
  kernel_directory <- file.path(directory, "pnhpp_kernel")
  paper_file <- file.path(directory, "pnhpp/run-metadata.rds")
  kernel_file <- file.path(kernel_directory, "run-metadata.rds")
  paper <- readRDS(paper_file)
  kernel <- readRDS(kernel_file)
  source_file <- file.path(kernel_directory, "source-metadata.rds")
  source_metadata <- readRDS(source_file)
  stopifnot(identical(source_metadata$fingerprint,
    digest::digest(source_metadata$provenance, algo = "sha256")),
    identical(kernel$fingerprint, digest::digest(kernel$settings, algo = "sha256")))
  inputs <- source_metadata$provenance$input_manifest
  for (i in seq_len(nrow(inputs))) {
    stopifnot(identical(inputs$sha256[i], digest::digest(file = inputs$file[i], algo = "sha256")))
  }
  manifest <- read.csv(file.path(kernel_directory, "pnhpp-manifest.csv"))
  exports <- read.csv(file.path(kernel_directory, "plot-data/plot-export-manifest.csv"))
  stopifnot(all(manifest$status %in% c("complete", "reused")),
    identical(kernel$settings$smoothing, "kernel"))
  checks <- data.frame(dataset = dataset,
    identical_selected_map_hashes = identical(paper$settings$selected_map_hashes, kernel$settings$selected_map_hashes),
    identical_sample_ids = identical(paper$settings$sample_ids, kernel$settings$sample_ids),
    identical_tree = identical(paper$settings$tree, kernel$settings$tree),
    identical_groups = identical(paper$settings$groups, kernel$settings$groups),
    identical_resolution = identical(paper$settings$resolution, kernel$settings$resolution),
    identical_bandwidth_rule = identical(paper$settings$bandwidth, kernel$settings$bandwidth))
  stopifnot(all(unlist(checks[-1], use.names = FALSE)))
  identity_checks <- rbind(identity_checks, checks)
  tree <- kernel$settings$tree
  original_rates <- readRDS(file.path(directory, "group_branch_rates.rds"))
  original_map_columns <- match(kernel$settings$sample_ids, colnames(original_rates[[1]]))
  stopifnot(!anyNA(original_map_columns), length(original_map_columns) == 100L)
  groups <- c(names(kernel$settings$groups), "whole_phenome")
  for (group in groups) {
    pre_file <- file.path(kernel_directory, paste0(group, "-presmoothing.rds"))
    plot_file <- file.path(kernel_directory, "plot-data", paste0(group, ".rds"))
    pre <- readRDS(pre_file)
    plot <- readRDS(plot_file)
    export_row <- match(group, exports$group)
    stopifnot(!is.na(export_row),
      identical(exports$plot_sha256[export_row], digest::digest(file = plot_file, algo = "sha256")))
    stopifnot(identical(pre$fingerprint, kernel$fingerprint),
      identical(plot$fingerprint, kernel$fingerprint),
      identical(pre$smoothing, "kernel"), identical(plot$smoothing, "kernel"),
      identical(plot$intensity_field, "lambda.mean"),
      identical(pre$sample_ids, kernel$settings$sample_ids),
      identical(plot$sample_ids, kernel$settings$sample_ids),
      identical(pre$map_transition_counts, plot$map_transition_counts),
      identical(pre$lambda, plot$lambda), identical(pre$reference$edge, tree$edge),
      identical(pre$reference$tip.label, tree$tip.label),
      identical(plot$contmap$tree$edge, tree$edge),
      identical(plot$contmap$tree$tip.label, tree$tip.label),
      isTRUE(all.equal(pre$reference$edge.length, tree$edge.length, tolerance = 1e-12)))
    raw <- unlist(pre$KDE$Maps.mean, use.names = FALSE)
    normalized <- unlist(pre$KDE$Maps.mean.norm, use.names = FALSE)
    stopifnot(all(is.finite(raw)), all(raw >= 0), any(raw > 0),
      all(is.finite(normalized)), all(normalized >= 0))
    profiles <- as.data.frame(plot$edgeplot)
    normalized_integral <- 0
    reference_intensity_integral <- 0
    intensity_integral <- 0
    maximum_profile_error <- 0
    maximum_duration_grid_error <- 0
    depth <- ape::node.depth.edgelength(tree)
    for (edge in seq_len(nrow(tree$edge))) {
      durations <- unname(pre$reference$maps[[edge]])
      plot_durations <- unname(plot$contmap$tree$maps[[edge]])
      rates <- unname(pre$KDE$Maps.mean.norm[[edge]])
      saved <- unname(profiles$Y[profiles$edge.type == "main" & profiles$edge.id == edge])
      positions <- unname(profiles$X[profiles$edge.type == "main" & profiles$edge.id == edge])
      stopifnot(length(durations) == length(rates), length(saved) == length(rates),
        length(plot_durations) == length(durations),
        all(is.finite(durations)), all(durations > 0), all(is.finite(saved)), all(saved >= 0))
      stopifnot(all(is.finite(plot_durations)), all(plot_durations > 0),
        max(abs(plot_durations - durations)) < 1e-10 * max(1, tree$edge.length[edge]),
        max(abs(positions - depth[tree$edge[edge, 1]] - cumsum(plot_durations))) < 1e-10 * max(1, max(depth)))
      normalized_integral <- normalized_integral + sum(durations * rates)
      reference_intensity_integral <- reference_intensity_integral + sum(durations * saved)
      intensity_integral <- intensity_integral + sum(plot_durations * saved)
      maximum_profile_error <- max(maximum_profile_error, abs(saved - rates * pre$lambda$Mean))
      maximum_duration_grid_error <- max(maximum_duration_grid_error, abs(plot_durations - durations))
    }
    counts <- pre$map_transition_counts
    gamma_mean <- (0.01 + sum(counts)) / (0.01 + length(counts))
    stopifnot(abs(normalized_integral - 1) < 1e-8,
      abs(gamma_mean - pre$lambda$Mean) < 1e-12 * max(1, gamma_mean),
      abs(reference_intensity_integral - gamma_mean) < 1e-8 * max(1, gamma_mean),
      abs(intensity_integral - gamma_mean) < 1e-8 * max(1, gamma_mean),
      abs(intensity_integral - plot$integrated_rate) < 1e-8 * max(1, gamma_mean),
      maximum_profile_error < 1e-12 * max(1, gamma_mean))
    selected_rates <- matrix(0, nrow(tree$edge), length(original_map_columns))
    if (group == "whole_phenome") {
      for (region in names(original_rates)) {
        selected_rates <- selected_rates + original_rates[[region]][, original_map_columns, drop = FALSE]
      }
    } else {
      selected_rates <- original_rates[[group]][, original_map_columns, drop = FALSE]
    }
    original_changes <- colSums(selected_rates * tree$edge.length)
    stopifnot(length(original_changes) == length(counts), all(counts <= original_changes + 1e-8))
    validation <- rbind(validation, data.frame(dataset = dataset, group = group,
      maps = length(counts), density_bins = length(raw), kernel_minimum = min(raw),
      kernel_maximum = max(raw), negative_kernel_values = sum(raw < 0),
      nonfinite_kernel_values = sum(!is.finite(raw)),
      normalized_kernel_integral = normalized_integral,
      reference_grid_intensity_integral = reference_intensity_integral,
      integrated_profile_intensity = intensity_integral, gamma_mean = gamma_mean,
      absolute_integral_error = abs(intensity_integral - gamma_mean),
      maximum_profile_scaling_error = maximum_profile_error,
      maximum_duration_grid_error = maximum_duration_grid_error,
      mean_original_selected_changes = mean(original_changes),
      mean_composite_selected_events = mean(counts),
      composite_to_original_count_ratio = mean(counts) / mean(original_changes),
      minimum_event_count_difference = min(original_changes - counts),
      maximum_event_count_difference = max(original_changes - counts),
      passed = TRUE))
    for (file in c(pre_file, plot_file)) {
      file_manifest <- rbind(file_manifest, data.frame(dataset = dataset, group = group,
        file = file, sha256 = digest::digest(file = file, algo = "sha256")))
    }
    rm(pre, plot)
  }
  for (file in c(paper_file, kernel_file, source_file, file.path(directory, "group_branch_rates.rds"))) {
    file_manifest <- rbind(file_manifest, data.frame(dataset = dataset, group = "all",
      file = file, sha256 = digest::digest(file = file, algo = "sha256")))
  }
}
output <- "results/reconstruction/provenance"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
write.csv(validation, file.path(output, "pnhpp-kernel-independent-validation.csv"), row.names = FALSE)
write.csv(identity_checks, file.path(output, "pnhpp-kernel-history-identity.csv"), row.names = FALSE)
write.csv(file_manifest, file.path(output, "pnhpp-kernel-validation-files.csv"), row.names = FALSE)
writeLines(c("# Independent kernel-only pNHPP validation", "",
  paste(nrow(validation), "units passed across both datasets; no new inference was run."),
  paste("Maximum absolute normalized-kernel integral error:", format(max(abs(validation$normalized_kernel_integral - 1)), digits = 12)),
  paste("Maximum absolute profile-intensity versus Gamma-mean error:", format(max(validation$absolute_integral_error), digits = 12)),
  "Original paper and kernel-only runs have identical selected map hashes, map IDs, trees, groups, resolution and bandwidth rules.",
  "All raw kernel densities and exported profile intensities are finite and nonnegative. Every profile value equals its normalized kernel density times the saved Gamma mean.",
  "The count comparison uses the same 100 selected histories. Composite events can combine coincident character changes or omit changes below the discretization resolution. These counts therefore differ from the summed original-character transitions used by primary branch-rate/Neff+/Pc analyses.",
  "Source artifacts were read only; their SHA256 values are recorded in pnhpp-kernel-validation-files.csv."),
  file.path(output, "pnhpp-kernel-independent-validation.md"))
print(validation[, c("dataset", "group", "normalized_kernel_integral", "absolute_integral_error",
  "mean_original_selected_changes", "mean_composite_selected_events", "composite_to_original_count_ratio")], row.names = FALSE)
