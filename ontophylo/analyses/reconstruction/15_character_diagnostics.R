# Existing-fit/map diagnostics only: no fitting, remapping or changed exclusions.
# On Roihu: Rscript analyses/reconstruction/15_character_diagnostics.R extract DATASET
# Locally:  Rscript analyses/reconstruction/15_character_diagnostics.R render DATASET
# Optional third argument is a result directory. Sources define functions only.

character_distribution_stats <- function(values) {
  stopifnot(is.numeric(values), length(values) > 1L, all(is.finite(values)), all(values >= 0))
  average <- mean(values)
  deviation <- stats::sd(values)
  c(mean = average, median = stats::median(values), lower_025 = unname(stats::quantile(values, 0.025)),
    upper_975 = unname(stats::quantile(values, 0.975)), sd = deviation,
    cv = if (average > 0) deviation / average else NA_real_,
    minimum = min(values), maximum = max(values), zero_maps = sum(values == 0))
}

character_diagnostics_table <- function(result_directory, distributions) {
  manifest <- read.csv(file.path(result_directory, "character-manifest.csv"), stringsAsFactors = FALSE)
  fits <- read.csv(file.path(result_directory, "fit-summary.csv"), stringsAsFactors = FALSE)
  candidates <- read.csv(file.path(result_directory, "model-comparison.csv"), stringsAsFactors = FALSE)
  maps <- read.csv(file.path(result_directory, "map-rate-qc.csv"), stringsAsFactors = FALSE)
  status <- read.csv(file.path(result_directory, "map-status.csv"), stringsAsFactors = FALSE)
  retained <- read.csv(file.path(result_directory, "retained-characters.csv"), stringsAsFactors = FALSE)
  all <- manifest
  for (table in list(manifest, fits, maps, status, retained)) stopifnot(!anyDuplicated(table$character_id))
  fit_rows <- match(all$character_id, fits$character_id)
  for (column in c("selected_model", "mean_q_exit_rate", "q_threshold", "q_outlier", "boundary", "convergence", "comparison_assessment", "accepted")) {
    all[[column]] <- fits[[column]][fit_rows]
  }
  names(all)[names(all) == "boundary"] <- "selected_model_boundary"
  map_rows <- match(all$character_id, maps$character_id)
  for (column in c("n_maps", "mean_total_changes", "mean_tree_rate", "rate_outlier", "rate_threshold")) all[[column]] <- maps[[column]][map_rows]
  all$mapping_status <- status$status[match(all$character_id, status$character_id)]
  all$mapping_warnings <- status$warnings[match(all$character_id, status$character_id)]
  all$retained_for_primary <- all$character_id %in% retained$character_id
  all$analysis_status <- "Not estimated"
  all$exclusion_category <- ""
  all$analysis_status[all$n_states == 0] <- "Not fitted: no scored states"
  all$exclusion_category[all$n_states == 0] <- "no_scored_states"
  all$analysis_status[all$n_states == 1] <- "Not fitted: one observed state"
  all$exclusion_category[all$n_states == 1] <- "one_observed_state"
  q_excluded <- !is.na(all$q_outlier) & all$q_outlier
  map_excluded <- !is.na(all$rate_outlier) & all$rate_outlier
  all$analysis_status[q_excluded] <- "Excluded: high fitted Q rate; not mapped"
  all$exclusion_category[q_excluded] <- "Q_rate_above_1000_times_median"
  all$analysis_status[map_excluded] <- "Excluded: high mean mapped rate"
  all$exclusion_category[map_excluded] <- "mapped_rate_above_Q3_plus_10_IQR"
  all$analysis_status[all$retained_for_primary] <- "Retained"
  all$map_statistics_status <- ifelse(all$character_id %in% names(distributions$total_changes),
    "Estimated from saved maps", "Not mapped; statistics undefined")
  all$candidate_boundary_models <- NA_character_
  all$candidate_warning_text <- NA_character_
  for (model in c("ER", "SYM", "ARD")) {
    rows <- candidates[candidates$model == model, ]
    for (field in c("status", "logLik", "AICc", "weight", "boundary")) {
      all[[paste0(model, "_", field)]] <- rows[[field]][match(all$character_id, rows$character_id)]
    }
  }
  for (i in seq_len(nrow(all))) {
    rows <- candidates[candidates$character_id == all$character_id[i], ]
    if (!nrow(rows)) next
    all$candidate_boundary_models[i] <- paste(rows$model[!is.na(rows$boundary) & rows$boundary], collapse = "; ")
    warnings <- !is.na(rows$warnings) & nzchar(rows$warnings)
    all$candidate_warning_text[i] <- paste(paste0(rows$model[warnings], ": ", rows$warnings[warnings]), collapse = "; ")
  }
  validation_directory <- file.path(dirname(dirname(result_directory)), "validation/nested-five-starts")
  all$primary_nesting_violation <- NA
  all$validation_selected_model <- NA_character_
  all$validation_model_changed <- NA
  all$validation_residual_nesting_violations <- NA_integer_
  all$validation_mean_Q_relative_change <- NA_real_
  audit_file <- file.path(validation_directory, "primary-nested-comparisons.csv")
  if (file.exists(audit_file)) {
    audit <- read.csv(audit_file, stringsAsFactors = FALSE)
    audit <- audit[audit$dataset == unique(all$dataset), ]
    for (i in which(!is.na(fit_rows))) {
      rows <- audit[audit$character_id == all$character_id[i], ]
      if (nrow(rows)) all$primary_nesting_violation[i] <- any(rows$violation)
    }
  }
  validation_file <- file.path(validation_directory, "selected-model-comparison.csv")
  if (file.exists(validation_file)) {
    validation <- read.csv(validation_file, stringsAsFactors = FALSE)
    validation <- validation[validation$dataset == unique(all$dataset), ]
    ids <- match(all$character_id, validation$character_id)
    all$validation_selected_model <- validation$validation_selected_model[ids]
    all$validation_model_changed <- validation$selected_model_changed[ids]
    all$validation_residual_nesting_violations <- validation$residual_nesting_violations[ids]
    all$validation_mean_Q_relative_change <- validation$mean_Q_exit_rate_relative_change[ids]
  }
  all$optimizer_notes <- "Not fitted"
  for (i in which(!is.na(fit_rows))) {
    notes <- "Convergence code not reported"
    if (isTRUE(all$selected_model_boundary[i])) notes <- paste(notes, "selected-model boundary estimate", sep = "; ")
    if (isTRUE(all$primary_nesting_violation[i])) notes <- paste(notes, "nested likelihood violation in primary candidates", sep = "; ")
    if (!is.na(all$candidate_warning_text[i]) && nzchar(all$candidate_warning_text[i])) notes <- paste(notes, all$candidate_warning_text[i], sep = "; ")
    all$optimizer_notes[i] <- notes
  }
  for (quantity in c("total_changes", "mapped_rate")) {
    for (statistic in names(character_distribution_stats(c(0, 1)))) all[[paste0(quantity, "_", statistic)]] <- NA_real_
    for (id in names(distributions[[quantity]])) {
      row <- match(id, all$character_id)
      statistics <- character_distribution_stats(distributions[[quantity]][[id]])
      for (statistic in names(statistics)) all[row, paste0(quantity, "_", statistic)] <- statistics[statistic]
    }
  }
  stopifnot(setequal(all$character_id[!is.na(all$mapped_rate_mean)], maps$character_id),
    isTRUE(all.equal(all$mapped_rate_mean[match(maps$character_id, all$character_id)], maps$mean_tree_rate, tolerance = 1e-10)))
  all
}

extract_character_diagnostics <- function(result_directory) {
  source("analyses/reconstruction/runtime.R", local = environment())
  input_file <- file.path(result_directory, "inputs.rds")
  metadata_file <- file.path(result_directory, "group-rate-metadata.rds")
  inputs <- readRDS(input_file)
  metadata <- readRDS(metadata_file)
  maps <- read.csv(file.path(result_directory, "map-rate-qc.csv"), stringsAsFactors = FALSE)
  fits <- read.csv(file.path(result_directory, "fit-summary.csv"), stringsAsFactors = FALSE)
  stopifnot(identical(metadata$tree, inputs$tree), metadata$input_sha256 == digest::digest(file = input_file, algo = "sha256"),
    all(fits$input_sha256 == metadata$input_sha256),
    metadata$retained_character_sha256 == digest::digest(file = file.path(result_directory, "retained-characters.csv"), algo = "sha256"),
    setequal(maps$character_id, metadata$map_file_manifest$character_id))
  output_directory <- file.path(result_directory, "character-diagnostics")
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  distributions <- list(total_changes = list(), mapped_rate = list(), tree_length = sum(inputs$tree$edge.length),
    n_maps = inputs$settings$n_stm, map_ids = paste0("map_", seq_len(inputs$settings$n_stm)))
  sources <- data.frame()
  for (file in c("inputs.rds", "character-manifest.csv", "fit-summary.csv", "model-comparison.csv", "map-rate-qc.csv",
                 "map-status.csv", "retained-characters.csv", "group-rate-metadata.rds")) {
    path <- file.path(result_directory, file)
    sources <- rbind(sources, data.frame(file = file, sha256 = digest::digest(file = path, algo = "sha256")))
  }
  for (id in maps$character_id) {
    file_record <- metadata$map_file_manifest[metadata$map_file_manifest$character_id == id, ]
    chunk_records <- metadata$map_chunk_manifest[metadata$map_chunk_manifest$character_id == id, ]
    stopifnot(nrow(file_record) == 1L, file_record$sha256 == digest::digest(file = file_record$file, algo = "sha256"))
    mapped <- readRDS(file_record$file)
    item <- mapped$characters[[id]]
    stopifnot(inherits(mapped, "ontophylo_stm"), identical(names(mapped$characters), id), item$status == "ok",
      item$n_maps == inputs$settings$n_stm, mapped$pipeline$fit_signature == fits$fit_signature[match(id, fits$character_id)],
      setequal(item$files, chunk_records$file))
    counts <- NULL
    previous <- 0L
    for (file in item$files) {
      row <- match(file, chunk_records$file)
      stopifnot(chunk_records$sha256[row] == digest::digest(file = file, algo = "sha256"))
      chunk <- readRDS(file)
      stopifnot(chunk$first == previous + 1L, is.matrix(chunk$branch_counts))
      counts <- cbind(counts, chunk$branch_counts)
      previous <- chunk$last
      rm(chunk)
    }
    stopifnot(previous == inputs$settings$n_stm, nrow(counts) == nrow(inputs$tree$edge),
      ncol(counts) == inputs$settings$n_stm, identical(colnames(counts), distributions$map_ids),
      all(is.finite(counts)), all(counts >= 0), all(counts == floor(counts)))
    total <- colSums(counts)
    stopifnot(abs(mean(total) - maps$mean_total_changes[match(id, maps$character_id)]) < 1e-8 * max(1, mean(total)))
    distributions$total_changes[[id]] <- total
    distributions$mapped_rate[[id]] <- total / distributions$tree_length
    rm(mapped, counts)
    message("Extracted existing map counts: ", id)
  }
  table <- character_diagnostics_table(result_directory, distributions)
  saveRDS(distributions, file.path(output_directory, "map-distributions.rds"))
  write.csv(table, file.path(output_directory, "all-characters.csv"), row.names = FALSE, na = "NA")
  for (i in seq_len(nrow(sources))) stopifnot(sources$sha256[i] == digest::digest(file = file.path(result_directory, sources$file[i]), algo = "sha256"))
  write.csv(sources, file.path(output_directory, "source-provenance.csv"), row.names = FALSE)
  writeLines(c("Character diagnostics extracted from immutable saved branch counts; no fitting or mapping performed.",
    "Fitted mean Q exit rate = -mean(diag(Q)); one fitted value per character, not a map distribution.",
    "Mapped total changes = sum of branch counts per map; mapped tree rate = total changes / sum(tree edge lengths).",
    "Map intervals are empirical 2.5–97.5% conditional mapping ranges. SD and CV summarize the complete map distribution.",
    "Unmapped characters have undefined map statistics (NA), never invented zero histories. CV is undefined when its mean is zero.",
    "Preset exclusions: Q mean exit rate >1000 times the fitted-character median; mean mapped tree rate >Q3+10*IQR.",
    "Boundary estimates, unavailable convergence codes, nested likelihood violations and optimizer warnings are separate from rate-based exclusion decisions."),
    file.path(output_directory, "methods.txt"))
  invisible(output_directory)
}

# Rendering is intentionally independent of ontophylo and its full mapping files.
diagnostic_escape <- function(value) {
  value <- as.character(value)
  value[is.na(value)] <- "Not supplied"
  value <- gsub("&", "&amp;", value, fixed = TRUE)
  value <- gsub("<", "&lt;", value, fixed = TRUE)
  value <- gsub(">", "&gt;", value, fixed = TRUE)
  gsub('"', "&quot;", value, fixed = TRUE)
}

diagnostic_number <- function(value) {
  if (!length(value) || is.na(value)) return("Not estimated")
  format(signif(value, 4), trim = TRUE)
}

diagnostic_histogram_svg <- function(values, label) {
  if (!length(values)) return("<p>Not mapped: distribution undefined.</p>")
  if (length(unique(values)) == 1L) {
    return(paste0("<p>", diagnostic_escape(label), ": all ", length(values), " maps equal ", diagnostic_number(values[1]), ".</p>"))
  }
  histogram <- hist(values, breaks = 20, plot = FALSE)
  left <- min(histogram$breaks)
  width <- diff(range(histogram$breaks))
  rectangles <- character(length(histogram$counts))
  for (i in seq_along(histogram$counts)) {
    x <- 10 + 340 * (histogram$breaks[i] - left) / width
    w <- 340 * (histogram$breaks[i + 1L] - histogram$breaks[i]) / width
    h <- 75 * histogram$counts[i] / max(histogram$counts)
    rectangles[i] <- sprintf("<rect x='%.2f' y='%.2f' width='%.2f' height='%.2f' fill='#0072B2'/>", x, 90 - h, max(0, w - 0.6), h)
  }
  paste0("<svg viewBox='0 0 360 125' width='360' role='img' aria-label='", diagnostic_escape(label),
    " histogram'><text x='10' y='12' font-size='12'>", diagnostic_escape(label), " (linear axis)</text>",
    paste(rectangles, collapse = ""), "<text x='10' y='108' font-size='12'>", diagnostic_number(left),
    "</text><text x='350' y='108' text-anchor='end' font-size='12'>", diagnostic_number(max(histogram$breaks)),
    "</text><text x='180' y='123' text-anchor='middle' font-size='11'>Count across conditional maps; includes zeros</text></svg>")
}

render_character_diagnostics <- function(result_directory) {
  source("scripts/figure_style.R", local = environment())
  directory <- file.path(result_directory, "character-diagnostics")
  table_file <- file.path(directory, "all-characters.csv")
  distributions_file <- file.path(directory, "map-distributions.rds")
  table <- read.csv(table_file, stringsAsFactors = FALSE)
  distributions <- readRDS(distributions_file)
  sources <- read.csv(file.path(directory, "source-provenance.csv"), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(sources))) {
    stopifnot(sources$sha256[i] == digest::digest(file = file.path(result_directory, sources$file[i]), algo = "sha256"))
  }
  for (id in names(distributions$total_changes)) {
    row <- match(id, table$character_id)
    for (quantity in c("total_changes", "mapped_rate")) {
      statistics <- character_distribution_stats(distributions[[quantity]][[id]])
      for (statistic in names(statistics)) {
        stopifnot(isTRUE(all.equal(unname(statistics[statistic]), table[row, paste0(quantity, "_", statistic)], tolerance = 1e-10)))
      }
    }
  }
  figure_directory <- file.path(result_directory, "figures")
  dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)
  histograms <- data.frame()
  annotations <- data.frame()
  thresholds <- data.frame()
  levels <- character()
  for (quantity in c("Q", "mapped")) {
    if (quantity == "Q") {
      values <- table$mean_q_exit_rate
      excluded <- table$q_outlier
      threshold <- unique(table$q_threshold[is.finite(table$q_threshold)])
      title <- "Fitted mean Q exit rate"
    } else {
      values <- table$mapped_rate_mean
      excluded <- table$rate_outlier
      threshold <- unique(table$rate_threshold[is.finite(table$rate_threshold)])
      title <- "Mean mapped changes / tree length"
    }
    stopifnot(length(threshold) == 1L, threshold > 0)
    positive <- values[is.finite(values) & values > 0]
    bounds <- range(log10(c(positive, threshold)))
    if (diff(bounds) == 0) bounds <- bounds + c(-0.5, 0.5)
    breaks <- seq(floor(bounds[1]), ceiling(bounds[2]), length.out = 26L)
    for (stage in c("Before rate filter", "After rate filter")) {
      keep <- is.finite(values)
      if (stage == "After rate filter") keep <- keep & !is.na(excluded) & !excluded
      selected <- values[keep]
      panel <- paste(title, stage, sep = "\n")
      levels <- c(levels, panel)
      positive_values <- selected[selected > 0]
      histogram <- hist(log10(positive_values), breaks = breaks, plot = FALSE, include.lowest = TRUE)
      histograms <- rbind(histograms, data.frame(panel = panel, stage = stage,
        lower = head(breaks, -1), upper = tail(breaks, -1), count = histogram$counts))
      annotations <- rbind(annotations, data.frame(panel = panel,
        text = paste0("Characters: ", length(selected), "\nZeros: ", sum(selected == 0))))
      thresholds <- rbind(thresholds, data.frame(panel = panel, value = log10(threshold)))
    }
  }
  histograms$panel <- factor(histograms$panel, levels = levels)
  annotations$panel <- factor(annotations$panel, levels = levels)
  thresholds$panel <- factor(thresholds$panel, levels = levels)
  rate_labels <- function(values) format(signif(10^values, 2), trim = TRUE, scientific = TRUE)
  distribution_plot <- ggplot(histograms) +
    geom_rect(aes(xmin = lower, xmax = upper, ymin = 0, ymax = count, fill = stage), colour = "white", linewidth = 0.15) +
    geom_vline(data = thresholds, aes(xintercept = value), linetype = "dashed", colour = "#222222", linewidth = 0.45) +
    geom_label(data = annotations, aes(x = Inf, y = Inf, label = text), hjust = 1.05, vjust = 1.1,
      family = figure_font, size = figure_text_mm, fill = "white", linewidth = 0, label.padding = grid::unit(0.7, "mm")) +
    facet_wrap(~panel, ncol = 2, scales = "free") +
    scale_fill_manual(values = c("Before rate filter" = "#777777", "After rate filter" = "#0072B2")) +
    scale_x_continuous(labels = rate_labels) + scale_y_continuous(expand = expansion(mult = c(0, 0.28))) +
    labs(x = "Rate (log10 spacing; exact zeros counted separately)", y = "Number of characters") +
    theme_audit() + theme(legend.position = "none", strip.text = element_text(size = 9),
                         panel.spacing = grid::unit(8, "mm"))
  figure <- file.path(figure_directory, "character-rate-distributions.pdf")
  save_audit_figure(distribution_plot, figure, width_mm = 210, height_mm = 175)
  png <- sub("[.]pdf$", ".png", figure)
  rows <- character(nrow(table))
  for (i in seq_len(nrow(table))) {
    row <- table[i, ]
    id <- row$character_id
    name <- if (is.na(row$description) || !nzchar(row$description)) "Description not supplied" else row$description
    group <- gsub("_", " ", row$group)
    mapped <- id %in% names(distributions$total_changes)
    details <- "<p>Map statistics are undefined because this character was not mapped.</p>"
    if (mapped) {
      details <- "<table class='stats'><tr><th>Quantity</th><th>Mean</th><th>Median</th><th>2.5–97.5% maps</th><th>SD</th><th>CV</th><th>Zero maps</th></tr>"
      for (quantity in c("total_changes", "mapped_rate")) {
        range <- paste(diagnostic_number(row[[paste0(quantity, "_lower_025")]]), diagnostic_number(row[[paste0(quantity, "_upper_975")]]), sep = " – ")
        values <- c(gsub("_", " ", quantity), diagnostic_number(row[[paste0(quantity, "_mean")]]),
          diagnostic_number(row[[paste0(quantity, "_median")]]), range, diagnostic_number(row[[paste0(quantity, "_sd")]]),
          diagnostic_number(row[[paste0(quantity, "_cv")]]), diagnostic_number(row[[paste0(quantity, "_zero_maps")]]))
        details <- paste0(details, "<tr><td>", paste(diagnostic_escape(values), collapse = "</td><td>"), "</td></tr>")
      }
      details <- paste0(details, "</table>", diagnostic_histogram_svg(distributions$total_changes[[id]], "Total mapped changes"),
        diagnostic_histogram_svg(distributions$mapped_rate[[id]], "Mapped changes / tree length"))
    }
    details <- paste0(details, "<p>State labels: ", diagnostic_escape(row$state_labels),
      "; scored tips: ", row$scored, "; missing: ", row$missing, "; inapplicable: ", row$gap,
      ". Candidate boundary models: ", diagnostic_escape(row$candidate_boundary_models), "</p>")
    category <- if (row$retained_for_primary) "retained" else if (grepl("^Excluded", row$analysis_status)) "rate_excluded" else "not_fitted"
    cells <- c(paste0("<strong>", id, "</strong>"), paste0(diagnostic_escape(name), "<br><span class='muted'>", diagnostic_escape(group), "</span>"),
      diagnostic_escape(row$analysis_status), paste0(diagnostic_escape(row$selected_model), "<br><span class='muted'>", diagnostic_escape(row$optimizer_notes), "</span>"),
      diagnostic_number(row$mean_q_exit_rate), diagnostic_number(row$mapped_rate_mean),
      if (mapped) paste(diagnostic_number(row$mapped_rate_lower_025), diagnostic_number(row$mapped_rate_upper_975), sep = " – ") else "Not mapped",
      paste0("<details><summary>", if (mapped) paste0(row$n_maps, " maps: statistics and distributions") else "Character details", "</summary>", details, "</details>"))
    rows[i] <- paste0("<tr data-category='", category, "'><td>", paste(cells, collapse = "</td><td>"), "</td></tr>")
  }
  title <- paste0(unique(table$dataset), ": every supplied character")
  html <- c("<!doctype html><html lang='en'><head><meta charset='utf-8'>",
    paste0("<title>", diagnostic_escape(title), "</title>"),
    "<style>body{font-family:Arial,sans-serif;color:#222;margin:28px;line-height:1.45}h1{font-size:26px}p{max-width:1100px}.figure{max-width:1050px;width:100%}.scroll{overflow:auto}table{border-collapse:collapse;font-size:14px;width:100%}th,td{text-align:left;padding:9px;border-bottom:1px solid #ddd;vertical-align:top}th{position:sticky;top:0;background:#f1f3f5}td:nth-child(2){min-width:220px}td:nth-child(4){min-width:180px}.stats{min-width:650px}.muted{color:#555;font-size:12px}summary{cursor:pointer;min-width:190px}input,select{font:inherit;padding:8px;margin:6px}svg{margin:8px}a{color:#00679a}</style></head><body>",
    paste0("<h1>", diagnostic_escape(title), "</h1>"),
    "<p><strong>Rate exclusions and optimizer warnings are different.</strong> High-rate exclusions use the two fixed rules shown below. Boundary estimates, absent convergence codes, warnings and nested-model likelihood violations do not themselves exclude a character. The table preserves all supplied characters, including those never fitted or mapped.</p>",
    "<p>The fitted Q value is the mean exit rate −mean(diag(Q)). The mapped rate is total mapped character changes divided by the summed branch lengths of the tree. Each mapped character retains its complete conditional-map distribution. Missing map statistics mean not estimated, never zero; CV is undefined when the mean is zero.</p>",
    paste0("<p>Preset Q threshold: ", diagnostic_number(unique(na.omit(table$q_threshold))),
      " (1000 × median fitted Q rate). Preset mapped-rate threshold: ", diagnostic_number(unique(na.omit(table$rate_threshold))),
      " (Q3 + 10 × IQR of character mean mapped rates). Both tests use strict greater-than. Thresholds and original inclusion decisions are unchanged.</p>"),
    paste0("<img class='figure' src='data:image/png;base64,", base64enc::base64encode(png), "' alt='Character rate distributions before and after each preset rate filter'>"),
    "<p>The dashed lines mark the preset exclusion thresholds. Histograms use one mean value per character; zero values are counted separately from the logarithmic axes. Characters excluded at the Q stage were not mapped and cannot enter the mapped-rate panels. Per-character details below use linear axes and include zero-change maps. The 95% ranges describe conditional mapping variation, not uncertainty in fitted Q or model choice.</p>",
    "<p><a href='all-characters.csv'>Download complete character statistics and QC CSV</a> · <a href='../figures/character-rate-distributions.pdf'>Vector figure PDF</a> · <a href='methods.txt'>Definitions</a></p>",
    "<label>Search <input id='search' type='search' placeholder='Character ID, description, group or warning'></label><label>Show <select id='category'><option value='all'>All characters</option><option value='retained'>Retained</option><option value='rate_excluded'>Excluded by rate rule</option><option value='not_fitted'>Not fitted / not estimated</option></select></label><span id='count'></span>",
    "<div class='scroll'><table id='characters'><thead><tr><th>Character</th><th>Description / group</th><th>Inclusion decision</th><th>Selected model / optimizer notes</th><th>Mean Q exit rate</th><th>Mean mapped rate</th><th>95% mapped-rate range</th><th>Complete map distributions</th></tr></thead><tbody>",
    paste(rows, collapse = "\n"), "</tbody></table></div>",
    "<script>const rows=[...document.querySelectorAll('#characters>tbody>tr')];function filter(){const q=document.getElementById('search').value.toLowerCase(),c=document.getElementById('category').value;let n=0;rows.forEach(r=>{const show=r.textContent.toLowerCase().includes(q)&&(c==='all'||r.dataset.category===c);r.hidden=!show;if(show)n++;});document.getElementById('count').textContent=n+' of '+rows.length+' characters';}document.getElementById('search').addEventListener('input',filter);document.getElementById('category').addEventListener('change',filter);filter();</script></body></html>")
  html_file <- file.path(directory, "characters.html")
  writeLines(html, html_file, useBytes = TRUE)
  plot_metadata <- data.frame(all_characters_sha256 = digest::digest(file = table_file, algo = "sha256"),
    map_distributions_sha256 = digest::digest(file = distributions_file, algo = "sha256"),
    supplied_characters = nrow(table), mapped_characters = length(distributions$total_changes), retained_characters = sum(table$retained_for_primary))
  write.csv(plot_metadata, file.path(directory, "plot-metadata.csv"), row.names = FALSE)
  invisible(list(figure = figure, html = html_file, csv = table_file, metadata = plot_metadata))
}

if (sys.nframe() == 0L) {
  if (!file.exists("ontophylo.Rproj") && file.exists("ontophylo/ontophylo.Rproj")) setwd("ontophylo")
  arguments <- commandArgs(trailingOnly = TRUE)
  if (length(arguments) < 2L || !arguments[1] %in% c("extract", "render") ||
      !arguments[2] %in% c("savimatrix", "silva_moreira")) stop("Use extract|render savimatrix|silva_moreira [result_directory].")
  directory <- file.path("results/reconstruction", arguments[2])
  if (length(arguments) >= 3L) directory <- arguments[3]
  if (arguments[1] == "extract") extract_character_diagnostics(directory)
  if (arguments[1] == "render") render_character_diagnostics(directory)
}
