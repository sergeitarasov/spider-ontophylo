# Local figures/report after downloading completed Roihu summaries.
# Rscript analyses/reconstruction/06_plot_report.R savimatrix [result_directory]
# Sourcing defines the renderer without plotting or running inference.

report_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "NA"
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

report_table <- function(x, max_rows = 30L) {
  if (!is.data.frame(x) || !nrow(x)) return("<p>No rows available.</p>")
  original_n <- nrow(x)
  x <- head(x, max_rows)
  cells <- x
  for (j in seq_len(ncol(cells))) {
    if (is.numeric(cells[[j]])) cells[[j]] <- format(signif(cells[[j]], 4), trim = TRUE)
  }
  header <- paste0("<th>", report_escape(names(cells)), "</th>", collapse = "")
  rows <- character(nrow(cells))
  for (i in seq_len(nrow(cells))) {
    values <- as.character(unlist(cells[i, ], use.names = FALSE))
    rows[i] <- paste0("<tr>", paste0("<td>", report_escape(values), "</td>", collapse = ""), "</tr>")
  }
  footnote <- ""
  if (original_n > max_rows) footnote <- paste0("<p class='small'>Showing ", max_rows, " of ", original_n, " rows; the linked CSV contains all rows.</p>")
  paste0("<div class='table-scroll'><table><thead><tr>", header,
         "</tr></thead><tbody>", paste(rows, collapse = ""), "</tbody></table></div>", footnote)
}

report_figure <- function(path, caption, preview = NULL) {
  png <- if (is.null(preview)) sub("[.]pdf$", ".png", path) else preview
  src <- paste0("data:image/png;base64,", base64enc::base64encode(png))
  link <- paste0("figures/", basename(path))
  paste0("<figure><img src='", src, "' alt='", report_escape(caption),
         "'><figcaption>", report_escape(caption), " <a href='", link,
         "'>Vector PDF</a>.</figcaption></figure>")
}

report_correlation_table <- function(table) {
  header <- paste0("<th>", report_escape(names(table)), "</th>", collapse = "")
  palette <- grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(201)
  rows <- character(nrow(table))
  for (i in seq_len(nrow(table))) {
    cells <- character(ncol(table))
    for (j in seq_len(ncol(table))) {
      value <- table[[j]][i]
      if (is.numeric(value)) value <- format(signif(value, 4), trim = TRUE)
      style <- ""
      if (names(table)[j] == "r" && is.finite(table$r[i]) && is.finite(table$p_bonferroni[i]) && table$p_bonferroni[i] < 0.05) {
        colour <- palette[1L + round(100 * (table$r[i] + 1))]
        style <- paste0(" style='background:", colour, ";color:", if (abs(table$r[i]) > 0.65) "white" else "#222222", "'")
      }
      cells[j] <- paste0("<td", style, ">", report_escape(value), "</td>")
    }
    rows[i] <- paste0("<tr>", paste(cells, collapse = ""), "</tr>")
  }
  paste0("<div class='table-scroll'><table><thead><tr>", header, "</tr></thead><tbody>",
    paste(rows, collapse = ""), "</tbody></table></div>")
}

archive_report_before_diagnostics <- function(result_directory) {
  archive <- file.path(result_directory, "archive/report-before-character-diagnostics")
  if (dir.exists(archive) || !file.exists(file.path(result_directory, "report.html"))) return(invisible(NULL))
  dir.create(file.path(archive, "figures"), recursive = TRUE)
  files <- c("report.html", "figures/body-region-correlations.pdf", "figures/body-region-correlations.png")
  records <- data.frame()
  for (file in files) {
    source <- file.path(result_directory, file)
    if (!file.exists(source)) next
    target <- file.path(archive, file)
    stopifnot(file.copy(source, target, overwrite = FALSE))
    records <- rbind(records, data.frame(file = file, sha256 = digest::digest(file = target, algo = "sha256")))
  }
  write.csv(records, file.path(archive, "archived-files.csv"), row.names = FALSE)
  writeLines("Preserved report and correlation figures before the requested significant-only colouring and per-character diagnostics. Numerical summaries remain unchanged.",
             file.path(archive, "README.txt"))
}

report_character_diagnostics <- function(result_directory) {
  if (grepl("_group_sensitivity$", basename(result_directory))) {
    primary_name <- sub("_group_sensitivity$", "", basename(result_directory))
    primary <- file.path(dirname(result_directory), primary_name)
    table_file <- file.path(primary, "character-diagnostics/characters.html")
    if (!file.exists(table_file)) return(character(0))
    original <- readRDS(file.path(primary, "group-rate-metadata.rds"))
    alternative <- readRDS(file.path(result_directory, "group-rate-metadata.rds"))
    stopifnot(identical(original$map_file_manifest, alternative$map_file_manifest),
      identical(original$map_chunk_manifest, alternative$map_chunk_manifest),
      identical(original$retained_character_ids, alternative$retained_character_ids),
      alternative$whole_phenome_max_difference < 1e-10)
    retained <- read.csv(file.path(result_directory, "retained-characters.csv"), stringsAsFactors = FALSE)
    counts <- as.data.frame(table(retained$group), stringsAsFactors = FALSE)
    names(counts) <- c("Sensitivity group", "Retained characters")
    changes <- read.csv(file.path(result_directory, "group-reassignments.csv"), stringsAsFactors = FALSE)
    return(c("<h2>Unchanged character fits and maps; alternative grouping</h2>",
      "<p>This sensitivity reuses the same fitted characters and saved stochastic histories. Per-character rates, distributions, optimizer notes and exclusion decisions are unchanged. The linked primary diagnostic table retains the supplied group labels; those labels must not be used as this sensitivity's partition. The counts and reassignment table below describe the partition used in this report.</p>",
      report_table(counts), report_table(changes),
      paste0("<p><a href='../", primary_name, "/character-diagnostics/characters.html'>Primary per-character diagnostic table (supplied group labels)</a> · ",
        "<a href='../", primary_name, "/character-diagnostics/all-characters.csv'>Primary character statistics and QC</a> · ",
        "<a href='group-reassignments.csv'>Sensitivity reassignments</a>.</p>")))
  }
  directory <- file.path(result_directory, "character-diagnostics")
  if (!all(file.exists(file.path(directory, c("all-characters.csv", "map-distributions.rds"))))) return(character(0))
  source("analyses/reconstruction/15_character_diagnostics.R", local = environment())
  output <- render_character_diagnostics(result_directory)
  table <- read.csv(output$csv, stringsAsFactors = FALSE)
  c("<h2>Character rates, exclusions and optimizer notes</h2>",
    paste0("<p>The diagnostic table includes all ", nrow(table), " supplied characters: ", sum(table$retained_for_primary),
      " retained, ", sum(table$q_outlier, na.rm = TRUE), " excluded by the preset Q-rate rule, and ",
      sum(table$rate_outlier, na.rm = TRUE), " excluded by the preset mapped-rate rule. Characters with fewer than two scored states were not fitted.</p>"),
    "<p><strong>High-rate exclusion is separate from optimizer warnings.</strong> The preset rate filters use mean Q exit rate &gt;1000 times the fitted-character median and mean mapped rate &gt;Q3+10×IQR. Boundary estimates, absent convergence codes, warnings and nested-model likelihood issues are reported independently; they do not themselves trigger these exclusions. Fitted mean Q exit rate is −mean(diag(Q)); mapped rate is total mapped character changes divided by the summed tree branch lengths.</p>",
    report_figure(output$figure, "Across-character distributions before and after each unchanged rate filter. Each character contributes one fitted Q rate or mean mapped rate. Dashed lines show the preset thresholds. Logarithmic axes omit exact zeros and count them separately; Q-excluded characters were not mapped. These panels do not show uncertainty in Q."),
    "<p>The searchable table provides descriptions where supplied, group membership, inclusion decisions, model and optimizer checks, and expandable distributions for every mapped character. Mean, median, 2.5–97.5% mapping range, SD and CV summarize total changes and mapped rate over the complete saved maps. Unmapped statistics remain undefined; no zero histories were invented.</p>",
    "<p><a href='character-diagnostics/characters.html'>Open the searchable table and individual distributions</a> · <a href='character-diagnostics/all-characters.csv'>Download all character statistics and QC</a>.</p>")
}

report_accelerated_branches <- function(result_directory, result) {
  figures <- file.path(result_directory, "figures")
  pdf <- file.path(figures, "accelerated-branches-primary.pdf")
  png <- file.path(figures, "accelerated-branches-overview.png")
  csv <- file.path(figures, "accelerated-branch-frequencies.csv")
  cutoffs <- file.path(figures, "acceleration-cutoff-summary.csv")
  if (!all(file.exists(c(pdf, png, csv, cutoffs)))) return(character(0))
  frequencies <- read.csv(csv, stringsAsFactors = FALSE)
  stopifnot(all(frequencies$summary_sha256 == digest::digest(file = file.path(result_directory,
    "summary/reconstruction-summary.rds"), algo = "sha256")),
    all(frequencies$rates_sha256 == digest::digest(file = file.path(result_directory, "group_branch_rates.rds"), algo = "sha256")))
  output <- c("<h2>Which branches meet the acceleration cutoff?</h2>",
    "<p>For each elementary character group in each complete stochastic map, q95 is the 95th percentile of that group's vector of branch rates across the tree. The primary classification is rate ≥q95; constant vectors remain unclassified. This is a relative branch-rate rule, not a cutoff on Neff+ itself or a statistical-significance claim. Neff+ then summarizes the diversity of the resulting binary group patterns across active lineages.</p>",
    report_figure(pdf, "Branch acceleration frequencies across the complete stochastic maps, with detailed labelled trees in the PDF. The PDF also shows the explicitly identified map_10 and its group-specific cutoff. Frequencies are conditional mapping frequencies, not probabilities that an evolutionary-rate-shift hypothesis is true.", preview = png),
    "<p><a href='figures/accelerated-branch-frequencies.csv'>Branch frequencies and map_10 classifications</a> · <a href='figures/acceleration-cutoff-summary.csv'>Cutoff and tie diagnostics</a>.</p>")
  strict <- "accelerated-branches-strict-sensitivity.pdf"
  if (file.exists(file.path(figures, strict))) output <- c(output, paste0("<p><a href='figures/", strict,
    "'>Strict-cutoff sensitivity trees</a> identify changed classifications without replacing the primary rule.</p>"))
  whole_pdf <- file.path(figures, "accelerated-branches-whole-phenome-reference.pdf")
  whole_png <- file.path(figures, "accelerated-branches-whole-phenome-reference.png")
  whole_csv <- file.path(figures, "accelerated-whole-phenome-frequencies.csv")
  if (all(file.exists(c(whole_pdf, whole_png, whole_csv)))) {
    whole <- read.csv(whole_csv, stringsAsFactors = FALSE)
    stopifnot(all(whole$summary_sha256 == digest::digest(file = file.path(result_directory,
      "summary/reconstruction-summary.rds"), algo = "sha256")),
      "included_in_pattern_dimensions" %in% names(whole), !anyNA(whole$included_in_pattern_dimensions),
      !any(whole$included_in_pattern_dimensions))
    output <- c(output, "<h3>Whole-phenome acceleration reference</h3>",
      report_figure(whole_pdf, "A separate q95 reference calculated from the whole-phenome branch-rate vector within each map. This aggregate classification is excluded from the elementary-group patterns used for Neff+ and Pc; it is displayed only as a comparison.", preview = whole_png),
      "<p><a href='figures/accelerated-whole-phenome-frequencies.csv'>Whole-phenome reference frequencies</a> · <a href='figures/whole-phenome-cutoff-summary.csv'>Reference cutoff diagnostics</a>.</p>")
  }
  output
}

report_optimization_validation <- function(result_directory, dataset, retained_ids) {
  if (basename(result_directory) != dataset) return(character(0))
  directory <- file.path(dirname(dirname(result_directory)), "validation/nested-five-starts")
  selection_file <- file.path(directory, "selected-model-comparison.csv")
  changes_file <- file.path(directory, "candidate-fit-changes.csv")
  if (!file.exists(selection_file) || !file.exists(changes_file)) return(character(0))
  selection <- read.csv(selection_file, stringsAsFactors = FALSE)
  selection <- selection[selection$dataset == dataset, ]
  if (!nrow(selection)) return(character(0))
  frozen_sources <- read.csv(file.path(directory, "source-files.csv"), stringsAsFactors = FALSE)
  input_row <- frozen_sources[frozen_sources$dataset == dataset & basename(frozen_sources$source_file) == "inputs.rds", ]
  stopifnot(nrow(input_row) == 1L, input_row$sha256 == digest::digest(
    file = file.path(result_directory, "inputs.rds"), algo = "sha256"))
  changes <- read.csv(changes_file, stringsAsFactors = FALSE)
  selected_changes <- data.frame()
  for (i in seq_len(nrow(selection))) {
    row <- changes[changes$dataset == dataset & changes$character_id == selection$character_id[i] &
      changes$model == selection$primary_selected_model[i], , drop = FALSE]
    selected_changes <- rbind(selected_changes, row)
  }
  likelihood_note <- ""
  if (nrow(selected_changes) && any(is.finite(selected_changes$logLik_change))) {
    likelihood_note <- paste0(" The maximum absolute log-likelihood change for the originally selected models is ",
      format(max(abs(selected_changes$logLik_change), na.rm = TRUE), digits = 3, scientific = TRUE), ".")
  }
  q_columns <- c("primary_mean_Q_exit_rate", "validation_mean_Q_exit_rate", "mean_Q_exit_rate_relative_change")
  rate_table <- character(0)
  if (all(q_columns %in% names(selection))) {
    q_change <- selection$mean_Q_exit_rate_relative_change
    finite <- is.finite(q_change)
    if (any(finite)) likelihood_note <- paste0(likelihood_note,
      " The maximum absolute relative change in the selected mean Q exit rate is ",
      format(100 * max(abs(q_change[finite])), digits = 3, scientific = TRUE), "%.")
    rate_table <- report_table(selection[, c("character_id", q_columns), drop = FALSE])
  }
  primary_fits <- read.csv(file.path(directory, "primary-fit-summary.csv"), stringsAsFactors = FALSE)
  primary_fits <- primary_fits[primary_fits$dataset == dataset, ]
  boundary_counts <- data.frame(scope = c("all variable characters", "retained after Q screening", "retained after mapped-rate screening"),
    boundary_fits = c(sum(primary_fits$boundary), sum(primary_fits$boundary & !primary_fits$q_outlier),
      sum(primary_fits$boundary & primary_fits$character_id %in% retained_ids)),
    characters = c(nrow(primary_fits), sum(!primary_fits$q_outlier), length(retained_ids)))
  residual <- read.csv(file.path(directory, "validation-nested-violations.csv"), stringsAsFactors = FALSE)
  residual <- residual[residual$dataset == dataset, ]
  output <- c("<h2>Fixed optimization validation</h2>",
    paste0("<p>A separate, frozen validation selected every character with a successful richer-model log likelihood more than 1e-6 below a nested simpler model (ER→SYM, ER→ARD or SYM→ARD; binary equivalence excluded). Each received one five-restart fit with the same root treatment and AICc criterion. In this dataset, ",
      sum(selection$comparison_complete), "/", nrow(selection), " comparisons completed; ",
      sum(selection$selected_model_changed, na.rm = TRUE), " selected models changed. There are ", nrow(residual),
      " residual nesting violations.", likelihood_note, "</p>"),
    report_table(selection[, c("character_id", "primary_selected_model", "validation_selected_model",
      "comparison_complete", "primary_q_outlier", "residual_nesting_violations"), drop = FALSE]), rate_table)
  if (nrow(residual)) output <- c(output, report_table(residual[, c("character_id", "simpler_model", "richer_model", "richer_minus_simpler")]))
  c(output, "<p>The original nstarts=0 fits, maps and metrics remain the primary analysis. No residual case was retried after the fixed validation. A passed nesting check does not demonstrate global optimization; unchanged model selection does not alone establish unchanged fitted rates. Backend convergence codes are unavailable. Boundary estimates remain a broader limitation, including unflagged characters.</p>",
    report_table(boundary_counts),
    "<p class='small'><a href='../../validation/nested-five-starts/protocol.txt'>Frozen rule and protocol</a>; <a href='../../validation/nested-five-starts/review.txt'>validation review</a>; <a href='../../validation/nested-five-starts/selected-model-comparison.csv'>selected-model comparisons</a>; <a href='../../validation/nested-five-starts/candidate-fit-changes.csv'>candidate likelihood changes</a>.</p>")
}

report_paper_pnhpp_status <- function(result_directory, result) {
  relative_file <- "pnhpp/pnhpp-manifest.csv"
  if (!file.exists(file.path(result_directory, relative_file))) {
    relative_file <- "pnhpp/plot-data/pnhpp-manifest.csv"
  }
  manifest_file <- file.path(result_directory, relative_file)
  if (!file.exists(manifest_file)) return(character(0))
  manifest <- read.csv(manifest_file, stringsAsFactors = FALSE)
  stopifnot(all(c("group", "status") %in% names(manifest)), !anyDuplicated(manifest$group),
    setequal(c("whole_phenome", result$groups), manifest$group), !anyNA(manifest$status))
  if ("smoothing" %in% names(manifest)) stopifnot(all(manifest$smoothing == "paper_loess"))
  complete <- sum(manifest$status %in% c("complete", "reused"))
  failed <- sum(manifest$status == "failed")
  pending <- sum(!manifest$status %in% c("complete", "reused", "failed"))
  columns <- intersect(c("group", "characters", "maps", "smoothing", "status", "error"), names(manifest))
  c("<h2>Paper pNHPP with secondary LOESS: recorded status</h2>",
    paste0("<p>The downloaded exact-paper pNHPP manifest records ", complete, " complete/reused, ",
      failed, " failed and ", pending, " pending/other units. The table retains failures of the secondary LOESS procedure. ",
      "These status records are separate from the primary branch-rate and phenomic analyses and from any kernel-only adaptation below.</p>"),
    report_table(manifest[, columns, drop = FALSE]),
    paste0("<p class='small'><a href='", relative_file, "'>Original paper-method manifest, including warnings and errors</a>.</p>"))
}

report_pnhpp <- function(result_directory, result, mode = c("paper_loess", "kernel_only_adaptation")) {
  mode <- match.arg(mode)
  kernel <- mode == "kernel_only_adaptation"
  prefix <- if (kernel) "pnhpp-kernel" else "pnhpp"
  source_folder <- if (kernel) "pnhpp_kernel" else "pnhpp"
  figure_directory <- file.path(result_directory, "figures")
  pdf <- file.path(figure_directory, paste0(prefix, "-trees-and-profiles.pdf"))
  png <- file.path(figure_directory, paste0(prefix, "-whole-phenome.png"))
  plot_metadata <- file.path(figure_directory, paste0(prefix, "-plot-metadata.csv"))
  if (!all(file.exists(c(pdf, png, plot_metadata)))) return(character(0))
  directory <- file.path(result_directory, source_folder)
  if (file.exists(file.path(directory, "plot-data/plot-export-manifest.csv"))) directory <- file.path(directory, "plot-data")
  metadata_file <- file.path(directory, "run-metadata.rds")
  manifest_file <- file.path(directory, "pnhpp-manifest.csv")
  stopifnot(file.exists(metadata_file), file.exists(manifest_file))
  metadata <- readRDS(metadata_file)
  manifest <- read.csv(manifest_file, stringsAsFactors = FALSE)
  plotted <- read.csv(plot_metadata, stringsAsFactors = FALSE)
  groups <- c("whole_phenome", result$groups)
  stopifnot(setequal(groups, manifest$group), !anyDuplicated(manifest$group),
    all(manifest$status %in% c("complete", "reused")), setequal(groups, plotted$group),
    !anyDuplicated(plotted$group), !anyNA(plotted$partial), !any(plotted$partial),
    all(plotted$selected_maps == metadata$settings$n_samples),
    identical(metadata$settings$tree, result$tree),
    identical(metadata$fingerprint, digest::digest(metadata$settings, algo = "sha256")),
    all(plotted$run_metadata_sha256 == digest::digest(file = metadata_file, algo = "sha256")),
    all(plotted$manifest_sha256 == digest::digest(file = manifest_file, algo = "sha256")))
  for (group in result$groups) {
    ids <- result$character_metadata$character_id[result$character_metadata$group == group]
    stopifnot(setequal(metadata$settings$groups[[group]], ids))
  }
  heading <- "<h2>Paper pNHPP reconstructions with secondary LOESS</h2>"
  adaptation <- character(0)
  caption <- "Whole-phenome pNHPP reconstruction and branch profiles; the PDF also contains each character group. This paper-style analysis summarizes composite state-change events in selected discretized maps, followed by Markov kernel estimation and secondary LOESS. Its numerical rates are not the primary summed-character branch rates used for Neff+, Pc or correlations."
  if (kernel) {
    stopifnot(identical(metadata$settings$smoothing, "kernel"), "smoothing" %in% names(manifest),
      all(manifest$smoothing == "kernel"), all(c("pnhpp_mode", "secondary_loess", "smoothing", "intensity_field") %in% names(plotted)),
      all(plotted$pnhpp_mode == "kernel_only_adaptation"), !anyNA(plotted$secondary_loess), !any(plotted$secondary_loess),
      all(plotted$smoothing == "kernel"), all(plotted$intensity_field == "lambda.mean"))
    heading <- "<h2>Kernel-only pNHPP: adaptation without secondary LOESS</h2>"
    caption <- "Whole-phenome kernel-only pNHPP reconstruction and branch profiles; the PDF also contains each character group. This is an explicitly labelled adaptation of the paper method: the Markov kernel estimate and Gamma scaling are retained, and secondary LOESS is omitted. Its numerical rates are not the primary summed-character branch rates."
    adaptation <- paste0("<p>This adaptation addresses undefined secondary LOESS fits on very short discretized branches. It retains the same character histories, PARAMO combination, discretization resolution (res = ",
      metadata$settings$resolution, "), terminal-path bw.nrd bandwidth rule, Markov kernel estimation and Gamma scaling. Only the secondary edge-wise LOESS step is omitted; the output is still kernel-smoothed. The fixed adaptation is applied to every character group and the whole phenome. It was chosen for numerical feasibility, with no correlation-significance criterion. Original paper-method failures remain recorded separately. Primary rates, Neff+, Pc and correlation tests remain unchanged.</p>")
  } else {
    if (!is.null(metadata$settings$smoothing)) stopifnot(identical(metadata$settings$smoothing, "paper_loess"))
    if ("pnhpp_mode" %in% names(plotted)) stopifnot(all(plotted$pnhpp_mode == "paper_loess"))
    if ("secondary_loess" %in% names(plotted)) stopifnot(!anyNA(plotted$secondary_loess), all(plotted$secondary_loess))
  }
  c(heading, adaptation, report_figure(pdf, caption, preview = png),
    paste0("<p>The pNHPP analysis uses ", paste(unique(plotted$selected_maps), collapse = ", "),
      " selected maps per group and a Gamma mean for composite state-change events. Discretization can merge coincident events or erase reversals; the map subset and smoothing also differ from the primary ",
      ncol(result$whole_phenome_branch_rates), "-map character-sum analysis. These quantities should not be equated numerically. All required pNHPP units are recorded as complete or reused in the checked manifest.</p>"),
    paste0("<p class='small'><a href='figures/", basename(plot_metadata), "'>pNHPP plot metadata and provenance</a>.</p>"))
}

report_refined_pnhpp <- function(result_directory, result) {
  if (grepl("_group_sensitivity$", basename(result_directory))) return(character(0))
  figures <- file.path(result_directory, "figures")
  pdf <- file.path(figures, "pnhpp-refined-trees-and-profiles.pdf")
  png <- file.path(figures, "pnhpp-refined-whole-phenome.png")
  csv <- file.path(figures, "pnhpp-refined-plot-metadata.csv")
  if (!all(file.exists(c(pdf, png, csv)))) return(character(0))
  source("analyses/reconstruction/19_plot_refined_pnhpp.R", local = environment())
  run <- read_refined_pnhpp(result_directory)
  plotted <- read.csv(csv, stringsAsFactors = FALSE, colClasses = c(composite_sha256 = "character"))
  manifest <- run$manifest
  stopifnot(setequal(plotted$group, run$groups), !anyDuplicated(plotted$group),
    all(plotted$resolution == 4000L), all(plotted$add_psd), all(plotted$selected_maps == 100L),
    !anyNA(plotted$partial), !any(plotted$partial),
    "expected_settings_match" %in% names(plotted), !anyNA(plotted$expected_settings_match),
    all(plotted$expected_settings_match),
    all(plotted$pnhpp_mode == "resolution_4000_reflected_pseudodata"),
    all(plotted$manifest_sha256 == run$manifest_sha256),
    all(plotted$source_metadata_sha256 == run$source_sha256),
    all(plotted$summary_sha256 == run$summary_sha256), identical(result$tree, run$summary$tree))
  for (i in seq_len(nrow(plotted))) {
    row <- manifest[manifest$group == plotted$group[i], , drop = FALSE]
    stopifnot(identical(plotted$result_sha256[i], row$sha256),
      identical(plotted$composite_sha256[i], row$composite_sha256),
      identical(plotted$intensity_field[i], row$intensity_field),
      identical(plotted$loess_valid[i], row$loess_valid), plotted$retained_characters[i] == row$characters)
  }
  diagnostic_columns <- c("group", "minimum_bins", "loess_valid", "count_retention",
    "kernel_root_min", "kernel_root_max", "maximum_exact_kernel_node_jump", "maximum_loess_plot_join_jump")
  diagnostics <- manifest[, diagnostic_columns, drop = FALSE]
  names(diagnostics) <- c("Group", "Minimum bins per edge", "LOESS valid", "Composite/original events",
    "Kernel root minimum", "Kernel root maximum", "Maximum exact kernel node jump", "Maximum sampled LOESS join difference")
  joins <- character(0)
  join_file <- file.path(result_directory, "pnhpp_refinement/join-comparison.csv")
  if (file.exists(join_file)) {
    comparison <- read.csv(join_file, stringsAsFactors = FALSE)
    required <- c("group", "method", "baseline_available", "refined_available", "refined_result_sha256",
      "baseline_result_sha256", "baseline_plot_sha256",
      "baseline_resolution", "refined_resolution", "baseline_psd", "refined_psd",
      "baseline_maximum_join", "refined_maximum_join", "baseline_join_fraction_of_maximum_rate",
      "refined_join_fraction_of_maximum_rate")
    stopifnot(all(required %in% names(comparison)), setequal(comparison$group, run$groups),
      nrow(comparison) == 2L * length(run$groups), all(comparison$method %in% c("kernel", "loess")),
      !anyDuplicated(paste(comparison$group, comparison$method)),
      all(comparison$baseline_resolution == 500L), all(comparison$refined_resolution == 4000L),
      !anyNA(comparison$baseline_psd), !any(comparison$baseline_psd), all(comparison$refined_psd))
    for (i in seq_len(nrow(comparison))) {
      row <- manifest[manifest$group == comparison$group[i], , drop = FALSE]
      stopifnot(identical(comparison$refined_result_sha256[i], row$sha256))
      expected <- if (comparison$method[i] == "kernel") TRUE else row$loess_valid
      stopifnot(identical(comparison$refined_available[i], expected))
      if (isTRUE(comparison$baseline_available[i])) {
        folder <- if (comparison$method[i] == "kernel") "pnhpp_kernel" else "pnhpp"
        baseline_file <- file.path(result_directory, folder, "plot-data", paste0(comparison$group[i], ".rds"))
        stopifnot(file.exists(baseline_file),
          identical(digest::digest(file = baseline_file, algo = "sha256"), comparison$baseline_plot_sha256[i]))
        baseline <- readRDS(baseline_file)
        stopifnot(identical(baseline$plot_source$sha256, comparison$baseline_result_sha256[i]))
      }
    }
    shown <- comparison[, c("group", "method", "baseline_available", "baseline_maximum_join",
      "refined_maximum_join", "baseline_join_fraction_of_maximum_rate", "refined_join_fraction_of_maximum_rate")]
    names(shown) <- c("Group", "Density", "Earlier result available", "Earlier maximum join",
      "Refined maximum join", "Earlier join / maximum rate", "Refined join / maximum rate")
    kernel_rows <- comparison[comparison$method == "kernel" & comparison$baseline_available & comparison$refined_available, ]
    smaller <- kernel_rows$refined_join_fraction_of_maximum_rate < kernel_rows$baseline_join_fraction_of_maximum_rate
    larger <- kernel_rows$refined_join_fraction_of_maximum_rate > kernel_rows$baseline_join_fraction_of_maximum_rate
    kernel_note <- paste0("<p>For the kernel comparison, the maximum sampled join divided by maximum intensity decreases in ",
      sum(smaller), " of ", nrow(kernel_rows), " units and increases in ", sum(larger), ".")
    for (i in which(larger)) {
      row <- kernel_rows[i, ]
      kernel_note <- paste0(kernel_note, " ", report_escape(tools::toTitleCase(gsub("_", " ", row$group))),
        " is an exception: its maximum kernel join changes from ", format(signif(row$baseline_maximum_join, 4), trim = TRUE),
        " to ", format(signif(row$refined_maximum_join, 4), trim = TRUE), " composite events per source time unit (",
        format(signif(100 * row$baseline_join_fraction_of_maximum_rate, 4), trim = TRUE), "% to ",
        format(signif(100 * row$refined_join_fraction_of_maximum_rate, 4), trim = TRUE), "% of maximum intensity).")
    }
    kernel_note <- paste0(kernel_note, " Remaining joins have not been removed or forced to zero; these statements concern kernel estimates, not an earlier unavailable LOESS curve.</p>")
    whole_notes <- character(0)
    whole_rows <- comparison[comparison$group == "whole_phenome" & comparison$baseline_available & comparison$refined_available, ]
    for (i in seq_len(nrow(whole_rows))) {
      row <- whole_rows[i, ]
      method_label <- if (row$method == "loess") "secondary LOESS" else "kernel"
      whole_notes <- c(whole_notes, paste0("<p>For the whole phenome, the maximum sampled ", method_label,
        " join changes from ", format(signif(row$baseline_maximum_join, 4), trim = TRUE), " to ",
        format(signif(row$refined_maximum_join, 4), trim = TRUE), " composite events per source time unit (",
        format(signif(100 * row$baseline_join_fraction_of_maximum_rate, 4), trim = TRUE), "% to ",
        format(signif(100 * row$refined_join_fraction_of_maximum_rate, 4), trim = TRUE), "% of maximum intensity).</p>"))
    }
    joins <- c("<h3>Do the sampled branch joins become smaller?</h3>",
      "<p>Kernel and secondary-LOESS comparisons are kept separate. Each join is the absolute difference between the last parent bin and first child bin; the table gives the largest join and its ratio to the largest intensity in that same reconstruction. The comparison jointly changes grid resolution and pseudodata, and Gamma scaling can change as more composite events are recovered. It is a numerical comparison, not a test of biological discontinuities. Unavailable earlier LOESS values remain undefined.</p>",
      kernel_note, whole_notes, report_table(shown, max_rows = nrow(shown)),
      "<p><a href='pnhpp_refinement/join-comparison.csv'>Full kernel/LOESS comparison, including median joins, counts, Gamma scaling and source hashes</a> · <a href='pnhpp_refinement/join-comparison-edges.csv'>Individual branch joins</a>.</p>")
  }
  c("<h2>Refined pNHPP: finer grid and reflected pseudodata</h2>",
    paste0("<p>This separate reconstruction uses res = 4000 and reflected pseudodata with the same 100 selected original map IDs and character histories. Exact package secondary LOESS is valid for ",
      sum(manifest$loess_valid), " of ", nrow(manifest),
      " units; any invalid unit retains its separately validated kernel intensity and is labelled accordingly. The fixed numerical acceptance rule requires finite, nonnegative intensity and the correct Gamma count integral. Numerical LOESS warnings remain recorded in the complete manifest. No span tuning, clipping or choice by correlation significance was used.</p>"),
    report_figure(pdf, "Refined whole-phenome pNHPP and saved lineage intensity profiles; all character groups appear in the vector PDF. Labels identify resolution 4000, reflected pseudodata and the validity of secondary LOESS. Curves are reconstructed mean intensities, not uncertainty intervals. Exact kernel root endpoints are diagnosed separately and are not extrapolated into the LOESS curve.", preview = png),
    "<p>Reflection supplies negative-time pseudodata for kernel boundary estimation; these are not counted as evolutionary events. The finer grid changes which original changes survive composite-state discretization. Composite/original event ratios below one quantify this loss on the same histories. The Gamma-scaled composite intensities remain different from the primary sum of original character changes over 1000 maps used for correlations, Neff+ and Pc; those primary results are unchanged.</p>",
    report_table(diagnostics),
    "<p>Kernel root values and exact kernel node jumps are evaluated from the kernel itself. The plotted connectors compare the last parent bin with the first child bin, which occur at different times; independent edge-wise LOESS can also change these values. A visible join is not evidence for an instantaneous biological rate shift. The table does not claim that reflection guarantees continuity or estimate an extrapolated LOESS root value.</p>",
    "<p><a href='pnhpp_refinement/full-manifest.csv'>Complete refinement diagnostics and source hashes</a> · <a href='figures/pnhpp-refined-plot-metadata.csv'>Plot metadata and intensity fields</a>.</p>", joins)
}

report_earlier_pnhpp <- function(result_directory, result) {
  if (grepl("_group_sensitivity$", basename(result_directory))) return(character(0))
  earlier <- c(report_paper_pnhpp_status(result_directory, result), report_pnhpp(result_directory, result),
    report_pnhpp(result_directory, result, mode = "kernel_only_adaptation"))
  if (!length(earlier)) return(character(0))
  c("<details><summary>Earlier resolution-500 pNHPP runs: original LOESS status and kernel-only adaptation</summary>",
    earlier, "</details>")
}

render_reconstruction_report <- function(result_directory, dataset = basename(result_directory)) {
  stopifnot(requireNamespace("base64enc", quietly = TRUE))
  archive_report_before_diagnostics(result_directory)
  source("scripts/figure_style.R", local = environment())
  summary_file <- file.path(result_directory, "summary/reconstruction-summary.rds")
  result <- readRDS(summary_file)
  if (!is.null(result$input_manifest)) {
    for (i in seq_len(nrow(result$input_manifest))) {
      path <- file.path(result_directory, result$input_manifest$file[i])
      if (file.exists(path)) stopifnot(result$input_manifest$sha256[i] == digest::digest(file = path, algo = "sha256"))
    }
  }
  # A compact download may contain the RDS without its redundant CSV exports.
  for (name in c("diagnostics", "thresholds", "temporal_correlations", "branch_correlations")) {
    path <- file.path(result_directory, "summary", paste0(name, ".csv"))
    if (!file.exists(path)) write.csv(result[[name]], path, row.names = FALSE)
  }
  groups <- result$groups
  group_term <- if ("behaviour" %in% groups) "Character-group" else "Body-region"
  group_labels <- c(male_palp = "Male palp", female_genitalia = "Female genitalia",
    prosoma = "Prosoma", female_palp = "Female palp", legs = "Legs", abdomen = "Abdomen",
    behaviour = "Behaviour", whole_phenome = "Whole phenome")
  for (group in setdiff(groups, names(group_labels))) {
    group_labels[group] <- tools::toTitleCase(gsub("_", " ", group))
  }
  group_palette <- c(male_palp = "#0072B2", female_genitalia = "#CC79A7",
    prosoma = "#D55E00", female_palp = "#009E73", legs = "#E69F00", abdomen = "#56B4E9",
    behaviour = "#7A5195", whole_phenome = "#333333")
  extra_groups <- setdiff(groups, names(group_palette))
  if (length(extra_groups)) group_palette[extra_groups] <- grDevices::hcl.colors(length(extra_groups), "Dark 3")
  metric_palette <- c(whole_phenome_rate = "#333333", Neff_plus = "#009E73", Pc = "#CC79A7")
  metric_labels <- c(whole_phenome_rate = "Whole-phenome rate", Neff_plus = "Neff+", Pc = "Pc")
  dataset_label <- c(savimatrix = "Savimatrix", silva_moreira = "Silva-Moreira")[dataset]
  if (is.na(dataset_label)) dataset_label <- tools::toTitleCase(gsub("_", " ", dataset))
  if (grepl("_group_sensitivity$", basename(result_directory))) {
    dataset_label <- paste0(dataset_label, " — group reassignment sensitivity")
  }
  height <- max(ape::node.depth.edgelength(result$tree))
  n_maps <- ncol(result$whole_phenome_branch_rates)
  age_breaks <- pretty(c(0, height), n = 5)
  age_breaks <- age_breaks[age_breaks >= 0 & age_breaks <= height]
  figure_directory <- file.path(result_directory, "figures")
  dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)
  figure_paths <- file.path(figure_directory, c("body-region-rates.pdf", "phenome-neff-pc.pdf",
                                               "body-region-correlations.pdf", "temporal-correlations.pdf"))

  # Separate vertical scales retain absolute mapped rates for every region.
  rates <- result$marginal_summary
  rates$group <- factor(rates$group, levels = c("whole_phenome", groups))
  rate_plot <- ggplot(rates, aes(x = time, y = mean, colour = group, fill = group)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.18, linewidth = 0, colour = NA) +
    geom_line(linewidth = 0.5) +
    facet_wrap(~group, ncol = 2, scales = "free_y", labeller = as_labeller(group_labels)) +
    scale_colour_manual(values = group_palette) + scale_fill_manual(values = group_palette) +
    scale_x_reverse(limits = c(height, 0), breaks = age_breaks, expand = expansion(mult = 0.01)) +
    expand_limits(y = 0) +
    labs(x = "Age before present (source time units)", y = "Mapped changes / time unit") +
    theme_audit() + theme(legend.position = "none", strip.background = element_blank(),
      panel.spacing = grid::unit(6, "mm"))
  save_audit_figure(rate_plot, figure_paths[1], width_mm = 195,
                   height_mm = 25 + 47 * ceiling((length(groups) + 1) / 2))

  # Independent axes distinguish a rate from the two dimensionless metrics.
  whole <- result$marginal_summary[result$marginal_summary$group == "whole_phenome", ]
  primary <- result$metric_summary[result$metric_summary$variant == "primary" &
                                     result$metric_summary$metric %in% c("Neff_plus", "Pc"), ]
  comparison <- data.frame(metric = "whole_phenome_rate", whole[, c("time", "mean", "lower", "upper")])
  comparison <- rbind(comparison, primary[, c("metric", "time", "mean", "lower", "upper")])
  comparison$metric <- factor(comparison$metric, levels = names(metric_labels))
  comparison_plot <- ggplot(comparison, aes(time, mean, colour = metric, fill = metric)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), colour = NA, alpha = 0.2, linewidth = 0) +
    geom_line(linewidth = 0.55) +
    facet_wrap(~metric, ncol = 1, scales = "free_y", labeller = as_labeller(metric_labels)) +
    scale_colour_manual(values = metric_palette) + scale_fill_manual(values = metric_palette) +
    scale_x_reverse(limits = c(height, 0), breaks = age_breaks, expand = expansion(mult = 0.01)) +
    expand_limits(y = 0) + labs(x = "Age before present (source time units)", y = NULL) +
    theme_audit() + theme(legend.position = "none", panel.spacing = grid::unit(6, "mm"))
  save_audit_figure(comparison_plot, figure_paths[2], width_mm = 180, height_mm = 190)

  # All signed r estimates remain visible; asterisks flag nominal Bonferroni p<.05.
  correlations <- result$branch_correlations
  heat <- expand.grid(group1 = groups, group2 = groups, stringsAsFactors = FALSE)
  heat$r <- NA_real_
  heat$p_bonferroni <- NA_real_
  for (i in seq_len(nrow(correlations))) {
    selected <- (heat$group1 == correlations$group1[i] & heat$group2 == correlations$group2[i]) |
      (heat$group1 == correlations$group2[i] & heat$group2 == correlations$group1[i])
    heat$r[selected] <- correlations$r[i]
    heat$p_bonferroni[selected] <- correlations$p_bonferroni[i]
  }
  heat$label <- "NA"
  finite <- is.finite(heat$r)
  heat$label[finite] <- sprintf("%.2f", heat$r[finite])
  significant <- is.finite(heat$p_bonferroni) & heat$p_bonferroni < 0.05
  heat$label[significant] <- paste0(heat$label[significant], "*")
  heat$label[heat$group1 == heat$group2] <- "—"
  heat$label_colour <- "#222222"
  heat$label_colour[significant & abs(heat$r) > 0.65] <- "white"
  heat$display_r <- NA_real_
  heat$display_r[significant] <- heat$r[significant]
  heat$group1 <- factor(heat$group1, levels = groups)
  heat$group2 <- factor(heat$group2, levels = rev(groups))
  heat_plot <- ggplot(heat, aes(group1, group2)) +
    geom_tile(aes(fill = display_r), colour = "white", linewidth = 0.35) +
    geom_text(aes(label = label, colour = label_colour), family = figure_font, size = figure_text_mm) +
    scale_colour_identity() +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
      limits = c(-1, 1), na.value = "#EEEEEE", name = "Significant Pearson r") +
    scale_x_discrete(labels = group_labels) + scale_y_discrete(labels = group_labels) +
    coord_fixed() + labs(x = NULL, y = NULL) + theme_audit() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 9),
      legend.position = "bottom", legend.title = element_text(size = 9)) +
    guides(fill = guide_colourbar(title.position = "top", barwidth = grid::unit(40, "mm"),
                                  barheight = grid::unit(3, "mm")))
  save_audit_figure(heat_plot, figure_paths[3], width_mm = 195, height_mm = 185)

  # Histories are paired across derived metrics and whole-phenome rates.
  temporal <- result$temporal_correlation_samples
  temporal <- temporal[temporal$variant == "primary", ]
  temporal$metric_label <- factor(temporal$metric, levels = c("Neff_plus", "Pc"),
                                  labels = c("Neff+", "Pc"))
  temporal$method_label <- factor(temporal$method,
    levels = c("ordinary", "linear_detrended"), labels = c("Ordinary", "Detrended"))
  means <- result$temporal_correlations[result$temporal_correlations$variant == "primary", ]
  means$metric_label <- factor(means$metric, levels = c("Neff_plus", "Pc"), labels = c("Neff+", "Pc"))
  means$method_label <- factor(means$method,
    levels = c("ordinary", "linear_detrended"), labels = c("Ordinary", "Detrended"))
  annotations <- means[, c("metric_label", "method_label")]
  annotations$label <- ""
  for (i in seq_len(nrow(annotations))) {
    rows <- temporal$metric_label == annotations$metric_label[i] & temporal$method_label == annotations$method_label[i]
    annotations$label[i] <- paste0("Defined: ", sum(is.finite(temporal$r[rows])), "/", sum(rows))
  }
  histogram_data <- temporal[is.finite(temporal$r), ]
  count_breaks <- function(limits) unique(round(pretty(limits, n = 4)))
  temporal_plot <- ggplot(histogram_data, aes(r, fill = metric)) +
    geom_histogram(breaks = seq(-1, 1, length.out = 41), colour = "white", linewidth = 0.15,
                   show.legend = FALSE, alpha = 0.85) +
    geom_blank(data = annotations, aes(x = 0, y = 0), inherit.aes = FALSE) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "#777777") +
    geom_vline(data = means[is.finite(means$r), ], aes(xintercept = r, linetype = "Mean-curve correlation"),
               inherit.aes = FALSE, colour = "#222222", linewidth = 0.6,
               show.legend = any(is.finite(means$r))) +
    geom_label(data = annotations, aes(x = -0.98, y = Inf, label = label), inherit.aes = FALSE,
               hjust = 0, vjust = 1.1, family = figure_font, size = figure_text_mm,
               fill = "white", colour = "#222222", linewidth = 0,
               label.padding = grid::unit(0.7, "mm"), show.legend = FALSE) +
    facet_grid(method_label ~ metric_label, drop = FALSE, scales = "free_y") +
    scale_fill_manual(values = metric_palette, limits = c("Neff_plus", "Pc"), drop = FALSE) +
    scale_linetype_manual(values = c("Mean-curve correlation" = "solid"),
                          limits = "Mean-curve correlation", drop = FALSE, name = NULL) +
    scale_x_continuous(limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1), expand = expansion(mult = 0)) +
    scale_y_continuous(breaks = count_breaks, expand = expansion(mult = c(0, 0.2))) +
    labs(x = "Pearson r with whole-phenome rate", y = "Conditional map count") + guides(fill = "none") +
    theme_audit() + theme(legend.position = "bottom", strip.text.y = element_text(angle = 0, size = 9),
                           panel.spacing = grid::unit(5, "mm"), panel.spacing.x = grid::unit(10, "mm"))
  save_audit_figure(temporal_plot, figure_paths[4], width_mm = 210, height_mm = 150)

  # Read provenance/QC when present; absence is reported rather than inferred clean.
  inputs <- NULL
  if (file.exists(file.path(result_directory, "inputs.rds"))) inputs <- readRDS(file.path(result_directory, "inputs.rds"))
  character_metadata <- result$original_character_metadata
  if (is.null(character_metadata) && !is.null(inputs)) character_metadata <- inputs$characters
  retained <- result$character_metadata
  retained_file <- file.path(result_directory, "retained-characters.csv")
  if (file.exists(retained_file)) retained <- read.csv(retained_file, stringsAsFactors = FALSE)
  manifest_file <- file.path(result_directory, "character-manifest.csv")
  if (file.exists(manifest_file)) character_metadata <- read.csv(manifest_file, stringsAsFactors = FALSE)
  qc_names <- c("fit-summary.csv", "fit-exclusions.csv", "model-comparison.csv",
    "q-rate-qc.csv", "map-status.csv", "map-rate-qc.csv", "group-character-counts.csv",
    "map-qc.csv", "map-summary.csv")
  qc <- list()
  for (name in qc_names) {
    path <- file.path(result_directory, name)
    if (file.exists(path)) qc[[name]] <- read.csv(path, stringsAsFactors = FALSE)
  }
  settings <- if (!is.null(inputs)) inputs$settings else NULL
  settings_table <- data.frame(setting = c("dataset", "tips", "groups", "maps", "plot_time_points",
    "complete_temporal_bins", "bin_width", "root_height"),
    value = c(dataset_label, length(result$tree$tip.label), length(groups), n_maps,
      result$settings$n_points, nrow(result$bins), result$settings$bin_width, format(height, digits = 9)))
  if (!is.null(settings)) {
    for (name in intersect(c("models", "root_p", "criterion", "nstarts", "coding_mode", "package_commit"), names(settings))) {
      settings_table <- rbind(settings_table, data.frame(setting = name, value = paste(settings[[name]], collapse = ", ")))
    }
  }
  exclusion_table <- data.frame()
  if (!is.null(character_metadata) && "exclusion_reason" %in% names(character_metadata)) {
    reasons <- character_metadata$exclusion_reason
    reasons[is.na(reasons) | !nzchar(reasons)] <- "eligible for fitting"
    exclusion_table <- as.data.frame(table(reasons), stringsAsFactors = FALSE)
    names(exclusion_table) <- c("staging category", "characters")
  }
  final_exclusions <- data.frame()
  if (!is.null(retained)) {
    settings_table <- rbind(settings_table, data.frame(setting = "characters retained after collection", value = nrow(retained)))
    if (!is.null(character_metadata)) {
      omitted <- !character_metadata$character_id %in% retained$character_id
      final_exclusions <- character_metadata[omitted, c("character_id", "group"), drop = FALSE]
      final_exclusions$reason <- rep("not retained; inspect collection QC", nrow(final_exclusions))
      if ("exclusion_reason" %in% names(character_metadata)) {
        reason <- character_metadata$exclusion_reason[omitted]
        known <- !is.na(reason) & nzchar(reason)
        final_exclusions$reason[known] <- reason[known]
      }
      if ("fit-exclusions.csv" %in% names(qc)) {
        fit_exclusions <- qc[["fit-exclusions.csv"]]
        if (all(c("character_id", "reason") %in% names(fit_exclusions))) {
          ids <- match(final_exclusions$character_id, fit_exclusions$character_id)
          known <- !is.na(ids)
          final_exclusions$reason[known] <- fit_exclusions$reason[ids[known]]
        }
      }
      if ("map-rate-qc.csv" %in% names(qc)) {
        map_qc <- qc[["map-rate-qc.csv"]]
        if (all(c("character_id", "rate_outlier") %in% names(map_qc))) {
          outliers <- map_qc$character_id[!is.na(map_qc$rate_outlier) & map_qc$rate_outlier]
          final_exclusions$reason[final_exclusions$character_id %in% outliers] <- "mapped_rate_above_Q3_plus_10_IQR"
        }
      }
      write.csv(final_exclusions, file.path(result_directory, "report-excluded-characters.csv"), row.names = FALSE)
    }
  }
  branch_table <- correlations[, c("group1", "group2", "n", "r", "p_nominal", "p_bonferroni")]
  intervals <- result$branch_correlation_intervals
  ids <- match(paste(branch_table$group1, branch_table$group2), paste(intervals$group1, intervals$group2))
  branch_table$map_r_lower <- intervals$lower_r[ids]
  branch_table$map_r_upper <- intervals$upper_r[ids]
  temporal_table <- means[, c("metric", "method", "n", "df", "r", "p_nominal", "p_bonferroni", "reason")]
  sensitivity <- result$temporal_correlations[, c("variant", "metric", "method", "n", "r", "p_nominal")]
  primary_thresholds <- result$thresholds[result$thresholds$variant == "primary", ]
  n_constant <- sum(primary_thresholds$constant)
  n_zero_cutoff <- sum(primary_thresholds$upper == 0)
  strict_thresholds <- result$thresholds[result$thresholds$variant == "strict_cutoff", ]
  threshold_keys <- paste(primary_thresholds$group, primary_thresholds$map, sep = ":")
  strict_keys <- paste(strict_thresholds$group, strict_thresholds$map, sep = ":")
  stopifnot(!anyDuplicated(threshold_keys), !anyDuplicated(strict_keys), setequal(threshold_keys, strict_keys))
  strict_thresholds <- strict_thresholds[match(threshold_keys, strict_keys), ]
  extra_accelerated <- primary_thresholds$n_accelerated - strict_thresholds$n_accelerated
  zero_cutoff_table <- data.frame()
  for (group in groups) {
    selected <- primary_thresholds$group == group
    zero_cutoff_table <- rbind(zero_cutoff_table, data.frame(group = group, maps = sum(selected),
      constant_vectors = sum(primary_thresholds$constant[selected]),
      zero_upper_cutoffs = sum(primary_thresholds$upper[selected] == 0),
      zero_upper_cutoff_percent = 100 * mean(primary_thresholds$upper[selected] == 0),
      vectors_changed_by_strict_cutoff = sum(extra_accelerated[selected] > 0)))
  }
  write.csv(zero_cutoff_table, file.path(result_directory, "report-zero-cutoffs.csv"), row.names = FALSE)
  threshold_effects <- data.frame()
  for (metric in c("Neff_plus", "Pc")) {
    primary_rows <- result$metric_summary[result$metric_summary$variant == "primary" &
                                          result$metric_summary$metric == metric, ]
    strict_rows <- result$metric_summary[result$metric_summary$variant == "strict_cutoff" &
                                         result$metric_summary$metric == metric, ]
    stopifnot(identical(primary_rows$time, strict_rows$time))
    difference <- primary_rows$mean - strict_rows$mean
    present <- which.min(primary_rows$time)
    sample_difference <- result$metrics$primary$samples[[metric]] -
      result$metrics$strict_cutoff$samples[[metric]]
    percent_change <- NA_real_
    if (primary_rows$mean[present] > 0) percent_change <- 100 * difference[present] / primary_rows$mean[present]
    threshold_effects <- rbind(threshold_effects, data.frame(metric = metric,
      present_primary_mean = primary_rows$mean[present], present_strict_mean = strict_rows$mean[present],
      present_reduction_percent = percent_change, minimum_mean_difference = min(difference),
      maximum_mean_difference = max(difference), maximum_absolute_mean_difference = max(abs(difference)),
      changed_map_trajectories = sum(colSums(abs(sample_difference) > 1e-12) > 0), maps = n_maps))
  }
  write.csv(threshold_effects, file.path(result_directory, "report-threshold-sensitivity.csv"), row.names = FALSE)
  threshold_curves <- result$metric_summary[result$metric_summary$variant %in% c("primary", "strict_cutoff") &
                                            result$metric_summary$metric %in% c("Neff_plus", "Pc"), ]
  threshold_curves$metric <- factor(threshold_curves$metric, levels = c("Neff_plus", "Pc"), labels = c("Neff+", "Pc"))
  threshold_curves$variant <- factor(threshold_curves$variant, levels = c("primary", "strict_cutoff"))
  threshold_labels <- c(primary = "Primary: inclusive cutoff", strict_cutoff = "Strict cutoff")
  threshold_plot <- ggplot(threshold_curves, aes(time, mean, colour = variant, linetype = variant)) +
    geom_line(linewidth = 0.6) + facet_wrap(~metric, ncol = 1, scales = "free_y") +
    scale_colour_manual(values = c(primary = "#333333", strict_cutoff = "#D55E00"), labels = threshold_labels) +
    scale_linetype_manual(values = c(primary = "solid", strict_cutoff = "dashed"), labels = threshold_labels) +
    scale_x_reverse(limits = c(height, 0), breaks = age_breaks, expand = expansion(mult = 0.01)) +
    expand_limits(y = 0) + labs(x = "Age before present (source time units)", y = "Mean across conditional maps") +
    theme_audit() + theme(legend.position = "bottom", panel.spacing = grid::unit(6, "mm"))
  threshold_figure <- file.path(figure_directory, "threshold-sensitivity.pdf")
  save_audit_figure(threshold_plot, threshold_figure, width_mm = 180, height_mm = 155)
  threshold_note <- paste0("<p>The inclusive rule retains ", sum(extra_accelerated),
    " more accelerated branch–group–map cases than the strict rule. Of these, ",
    sum(extra_accelerated[primary_thresholds$upper == 0]), " come from zero upper cutoffs and ",
    sum(extra_accelerated[primary_thresholds$upper > 0]), " from positive cutoff ties. For a nonconstant rate vector, a zero 95th percentile makes every branch meet the inclusive acceleration criterion, including branches with no mapped changes. Constant vectors remain unclassified in both primary and strict analyses. The strict comparison removes both zero and positive cutoff ties; it does not change branch rates or the body-region correlation tests.</p>")
  legacy_identical <- TRUE
  for (metric in c("Neff_plus", "Pc")) {
    legacy_identical <- legacy_identical && identical(result$metrics$primary$samples[[metric]],
      result$metrics$legacy_constant_include$samples[[metric]])
  }
  if (legacy_identical) threshold_note <- paste0(threshold_note,
    "<p>The legacy constant-including and primary metric trajectories are identical for this dataset.</p>")
  group_sensitivity_section <- character(0)
  alternative_directory <- file.path(dirname(result_directory), paste0(dataset, "_group_sensitivity"))
  if (basename(result_directory) == dataset &&
      file.exists(file.path(alternative_directory, "summary/reconstruction-summary.rds"))) {
    source("analyses/reconstruction/10_plot_sensitivity_comparison.R", local = environment())
    group_comparison <- render_sensitivity_comparison(result_directory, alternative_directory)
    group_sensitivity_section <- c("<h3>Group assignments and cutoff choice</h3>",
      report_figure(group_comparison$figure,
        "Mean Neff+ and Pc for the supplied groups with inclusive or strict cutoffs, and for reassigned groups with inclusive cutoffs. The same complete character histories are reused. Only means are displayed; this figure separates the descriptive effects of cutoff choice and group assignment from the supplied-group baseline."),
      paste0("<p>The whole-phenome rates are invariant to group reassignment within numerical precision (maximum absolute branch/map difference ",
        format(group_comparison$whole_maximum_absolute_difference, digits = 3, scientific = TRUE),
        "). The number of region/map vectors with a zero upper cutoff changes from ", group_comparison$primary_zero_cutoffs,
        " to ", group_comparison$alternative_zero_cutoffs,
        ". Thus, changes in Neff+ or Pc can arise from group definitions and their interaction with the acceleration threshold even when the underlying whole-phenome history is unchanged.</p>"),
      report_table(group_comparison$reassignments), report_table(group_comparison$comparison),
      "<p class='small'>Differences in this table are scenario minus the supplied-group inclusive baseline. <a href='report-group-threshold-sensitivity.csv'>Comparison values</a>; <a href='report-sensitivity-source-files.csv'>source summary fingerprints</a>.</p>")
  }

  parts <- c("<!doctype html><html lang='en'><head><meta charset='utf-8'>",
    paste0("<title>", report_escape(dataset_label), " reconstruction</title>"),
    "<style>body{font-family:Arial,sans-serif;color:#222;max-width:1180px;margin:36px auto;padding:0 24px;font-size:17px;line-height:1.55}h1{font-size:30px;font-weight:600}h2{font-size:23px;margin-top:2em}h3{font-size:19px}figure{margin:28px 0}img{width:100%;height:auto}figcaption,.small{font-size:14px;color:#444}table{border-collapse:collapse;font-size:14px;width:100%}th,td{text-align:left;padding:7px 10px;border-bottom:1px solid #ddd;vertical-align:top}th{background:#f3f5f6;white-space:nowrap}td{overflow-wrap:anywhere}.table-scroll{overflow:auto}a{color:#00679a}.note{border-left:4px solid #0072b2;background:#f3f7fa;padding:14px 18px}code{font-size:0.9em}li{margin:0.3em 0}</style></head><body>",
    paste0("<h1>", report_escape(dataset_label), ": ", tolower(group_term), " and phenome evolution</h1>"),
    paste0("<p class='small'>Generated ", report_escape(format(Sys.time(), tz = "Europe/Helsinki", format = "%Y-%m-%d %H:%M %Z")), ".</p>"),
    "<p>Reconstructed branch rates, character-group associations, and phenomic metrics are summarized below. Lines are means across conditional stochastic histories; ribbons are pointwise 2.5–97.5% mapping intervals.</p>",
    report_table(settings_table),
    "<div class='note'>These intervals condition on the selected models, fitted rate matrices, tree, taxon sample and character/group definitions. They do not include uncertainty in those inputs.</div>")
  if (!is.null(settings) && identical(settings$coding_mode, "independent_missing")) {
    group_statement <- "Supplied group assignments define the primary partition."
    if (grepl("_group_sensitivity$", basename(result_directory))) {
      group_statement <- "This directory reuses the fitted character histories with alternative group assignments; it is a group reassignment sensitivity analysis."
    }
    parts <- c(parts, paste0("<p><strong>Independent-character analysis requested by the user:</strong> each character is fitted independently; inapplicable scores are treated as unknown. This differs from the dependency-aware coding used for some Hymenoptera characters. ", group_statement, "</p>"))
  }
  if ("behaviour" %in% groups) parts <- c(parts, paste0("<p>The ", length(groups),
    " supplied character groups include behaviour. Behaviour contributes to the whole phenome and enters Neff+ patterns as one group; Pc uses all ",
    length(groups), " groups in its denominator.</p>"))
  parts <- c(parts, "<h2>Characters and computational checks</h2>", report_table(exclusion_table))
  if (!is.null(retained) && !is.null(character_metadata)) {
    parts <- c(parts, paste0("<p>", nrow(final_exclusions), " supplied characters are absent from the final reconstructed phenome. Unscored and single-state characters have no invented zero-change histories. <a href='report-excluded-characters.csv'>Final exclusion CSV</a>.</p>"))
    if (nrow(final_exclusions)) {
      parts <- c(parts, paste0("<details><summary>Show ", nrow(final_exclusions), " excluded characters and reasons</summary>"),
                 report_table(final_exclusions, max_rows = nrow(final_exclusions)), "</details>")
    }
  }
  missing_qc <- setdiff(c("fit-summary.csv", "map-status.csv", "map-rate-qc.csv"), names(qc))
  if (length(missing_qc)) parts <- c(parts, paste0("<p class='small'>Not available in this local report folder: ", report_escape(paste(missing_qc, collapse = ", ")), ".</p>"))
  if (!length(qc)) {
    parts <- c(parts, "<p>Fit/map QC tables were not present when this report was generated. Successful summary generation alone does not establish fit completeness or model adequacy.</p>")
  } else {
    for (name in names(qc)) {
      table <- qc[[name]]
      parts <- c(parts, paste0("<h3>", report_escape(name), "</h3><p><a href='", name, "'>Complete CSV</a> (", nrow(table), " rows).</p>"))
      summary_columns <- intersect(c("status", "selected_model", "accepted", "comparison_assessment", "q_outlier", "rate_outlier", "reason", "qc_status"), names(table))
      if (length(summary_columns)) {
        counts <- data.frame()
        for (column in summary_columns) {
          tab <- as.data.frame(base::table(table[[column]], useNA = "ifany"), stringsAsFactors = FALSE)
          names(tab) <- c("value", "count")
          counts <- rbind(counts, data.frame(field = column, tab))
        }
        parts <- c(parts, report_table(counts))
      }
      parts <- c(parts, report_table(table[, seq_len(min(ncol(table), 10)), drop = FALSE], max_rows = 12))
    }
  }
  parts <- c(parts, report_character_diagnostics(result_directory),
    report_optimization_validation(result_directory, dataset, retained$character_id))
  branch_pdf <- file.path(figure_directory, "branch-rate-trees.pdf")
  branch_preview <- file.path(figure_directory, "whole-phenome-branch-rates.png")
  if (file.exists(branch_pdf)) {
    parts <- c(parts, "<h2>Rates on the supplied tree</h2>")
    if (file.exists(branch_preview)) {
      parts <- c(parts, report_figure(branch_pdf,
        "Whole-phenome mean branch rates across conditional maps. The vector PDF begins with this tree, followed by one page per body region. Branch lengths and topology are preserved. Each page has its own absolute-rate colour range; rates sum retained characters and therefore depend on group size. Legend ticks show actual rates even when colour spacing is logarithmic. Mapping uncertainty is not shown on branches.",
        preview = branch_preview))
    } else {
      parts <- c(parts, "<p><a href='figures/branch-rate-trees.pdf'>Branch-rate trees: vector PDF</a>. Whole phenome followed by each body region, using page-specific absolute-rate colour scales.</p>")
    }
    scale_file <- file.path(figure_directory, "branch-tree-colour-scales.csv")
    if (file.exists(scale_file)) parts <- c(parts, "<p class='small'><a href='figures/branch-tree-colour-scales.csv'>Colour scales and character counts</a>.</p>")
  }
  parts <- c(parts, "<h2>Evolutionary rates through time</h2>", report_figure(figure_paths[1],
    "Absolute marginal rates for the whole phenome and each supplied group. Each panel has its own vertical scale. Rates sum modeled character changes per branch duration, then average across lineages at each time slice. Bands show conditional mapping intervals."),
    "<h2>Neff+, Pc and the whole phenome</h2>", report_figure(figure_paths[2],
    "Whole-phenome rate, accelerated-pattern diversity Neff+, and phenomic coordination Pc on separate vertical scales. Neff+ is the fraction of lineages with acceleration multiplied by the effective diversity of nonzero group patterns. Pc is the mean fraction of accelerated groups across all active lineages."),
    paste0("<p>Within each elementary group and map, q95 is calculated from that group's branch-rate vector across the tree. Rates ≥q95 meet the primary acceleration rule; constant vectors remain unclassified. This is neither a threshold on Neff+ nor a significance test. There are ", n_constant,
      " constant region/map vectors and ", n_zero_cutoff, " zero-valued upper cutoffs. The saved summaries also contain literal legacy constant-including and strict-cutoff sensitivities.</p>"),
    paste0("<h2>", group_term, " correlations</h2>"), report_figure(figure_paths[3],
    "Signed Pearson correlations of mean branch rates after log(rate + 1e-6), z-scoring and per-region 1–99% filtering. Only nominal Bonferroni-adjusted p < 0.05 cells receive diverging colour and asterisks. All numerical coefficients remain visible; nonsignificant estimates are not set to zero. NA denotes an undefined test."),
    report_correlation_table(branch_table),
    "<p class='small'>Map-r bounds summarize correlations calculated from complete individual histories; they are not confidence limits for the correlation of mean branch rates. Branches may be phylogenetically dependent, so the displayed significance tests retain the paper's nominal assumptions.</p>",
    "<h2>Temporal comparisons with the whole phenome</h2>",
    paste0("<p>Tests use ", nrow(result$bins), " complete, nonoverlapping ", result$settings$bin_width,
      "-unit bins. The older partial interval from ", signif(result$omitted_rootward_interval[1], 6), " to ",
      signif(result$omitted_rootward_interval[2], 6), " source units is excluded from testing. The ", result$settings$n_points, " plotting points are not treated as independent observations.</p>"),
    report_table(result$bins), report_table(temporal_table),
    report_figure(figure_paths[4],
      "Distributions of temporal r from corresponding complete map histories. The dashed line marks zero; the solid line marks the correlation of mean binned curves. Undefined histories are counted explicitly. These two correlation estimands can differ."),
    "<p>Detrended tests regress both variables on bin midpoint and use nominal degrees of freedom n−3. Detrending is not a correction for temporal autocorrelation. With so few bins, inference is weak; no AR1 significance calibration is presented. Map-wise p-values are not averaged into an integrated test or interpreted as hypothesis probabilities.</p>",
    "<h3>Threshold sensitivity</h3>", report_table(zero_cutoff_table), threshold_note,
    report_figure(threshold_figure, "Mean Neff+ and Pc under the inclusive primary cutoff and strict sensitivity cutoff. This comparison shows changes in metric magnitude; it displays no uncertainty bands. The primary mapping intervals are shown above. Both curves use the same maps, tree and character partition."),
    report_table(threshold_effects),
    "<p class='small'>Present-day reduction is 100 × (primary − strict) / primary. Differences are primary minus strict across the plotting grid; changed trajectories count complete maps with a metric difference anywhere on that grid. These are descriptive sensitivity summaries, not additional tests. <a href='report-zero-cutoffs.csv'>Cutoff counts</a>; <a href='report-threshold-sensitivity.csv'>metric sensitivity values</a>.</p>",
    report_table(sensitivity, max_rows = 20), group_sensitivity_section, report_accelerated_branches(result_directory, result),
    report_refined_pnhpp(result_directory, result), report_earlier_pnhpp(result_directory, result),
    "<h2>Methods and interpretation</h2>",
    "<p>The workflow follows the Hymenoptera branch-rate analyses: candidate Mk fitting and stochastic mapping precede summation of mapped changes within disjoint character groups. The whole phenome is the unique union of retained characters. Elementary groups alone define acceleration patterns; the whole-phenome aggregate is not an extra pattern dimension. Neff+ = f+ exp(H+), using natural-log Shannon entropy of nonzero patterns. Pc averages the accelerated-group fraction over all active branches, including branches without acceleration.</p>",
    "<ul><li>Neff+ versus whole-phenome rate is an extension of the paper's metric comparisons. Both are derived from the same character histories and are not independent evidence for a mechanism.</li><li>Region size, missingness, character selection, supplied group definitions and incomplete taxon sampling affect interpretation. Gap-free observations do not by themselves establish character independence.</li><li>Time is shown in source units. Absolute calibration units must be confirmed before labelling the axis in Ma.</li><li>These figures use the project's readable typography and vector exports; they have not been claimed as final journal submission artwork.</li></ul>",
    "<p>Reproducible values and complete trajectories are in <a href='summary/reconstruction-summary.rds'>reconstruction-summary.rds</a>. See also <a href='summary/diagnostics.csv'>diagnostics</a>, <a href='summary/thresholds.csv'>thresholds</a>, <a href='summary/temporal_correlations.csv'>temporal tests</a> and <a href='summary/branch_correlations.csv'>branch tests</a>.</p>",
    "</body></html>")
  report_file <- file.path(result_directory, "report.html")
  writeLines(parts, report_file, useBytes = TRUE)
  invisible(list(figures = figure_paths, report = report_file))
}

if (sys.nframe() == 0L) {
  if (!file.exists("ontophylo.Rproj") && file.exists("ontophylo/ontophylo.Rproj")) setwd("ontophylo")
  arguments <- commandArgs(trailingOnly = TRUE)
  if (!length(arguments) || !arguments[1] %in% c("savimatrix", "silva_moreira")) {
    stop("Usage: Rscript analyses/reconstruction/06_plot_report.R savimatrix|silva_moreira [result_directory]")
  }
  dataset <- arguments[1]
  result_directory <- file.path("results/reconstruction", dataset)
  if (length(arguments) >= 2L) result_directory <- arguments[2]
  output <- render_reconstruction_report(result_directory, dataset)
  cat("Figures and report saved to", output$report, "\n")
}
