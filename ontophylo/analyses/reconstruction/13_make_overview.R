# Combine completed dataset reports; no fitting or stochastic mapping occurs here.
if (!file.exists("ontophylo.Rproj")) setwd("ontophylo")
datasets <- c("savimatrix", "silva_moreira")
labels <- c(savimatrix = "Savimatrix", silva_moreira = "Silva-Moreira")
root <- "results/reconstruction"

escape_html <- function(x) {
  x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}
html_table <- function(x) {
  lines <- paste0("<table><thead><tr><th>", paste(escape_html(names(x)), collapse = "</th><th>"),
                  "</th></tr></thead><tbody>")
  for (i in seq_len(nrow(x))) {
    values <- character(ncol(x))
    for (j in seq_len(ncol(x))) {
      value <- x[i, j]
      if (is.numeric(value)) value <- format(signif(value, 4), trim = TRUE)
      values[j] <- escape_html(value)
    }
    lines <- c(lines, paste0("<tr><td>", paste(values, collapse = "</td><td>"), "</td></tr>"))
  }
  paste(c(lines, "</tbody></table>"), collapse = "\n")
}

overview_figure <- function(file, caption) {
  stopifnot(file.exists(file), requireNamespace("base64enc", quietly = TRUE))
  paste0('<figure><img alt="', escape_html(caption), '" src="data:image/png;base64,',
    base64enc::base64encode(file), '"><figcaption>', escape_html(caption), '</figcaption></figure>')
}

overview <- data.frame()
group_counts <- data.frame()
significant_pairs <- data.frame()
temporal <- data.frame()
rate_filters <- data.frame()
character_diagnostics <- character()
acceleration_plots <- character()
refinement_sections <- character()
refinement_joins <- data.frame()
links <- character()
for (dataset in datasets) {
  directory <- file.path(root, dataset)
  required_reports <- c("report.html", "character-diagnostics/characters.html",
    "character-diagnostics/all-characters.csv", "figures/character-rate-distributions.png",
    "figures/accelerated-branches-primary.pdf", "figures/accelerated-branches-overview.png",
    "figures/accelerated-branches-whole-phenome-reference.pdf", "pnhpp_refinement/full-manifest.csv",
    "pnhpp_refinement/join-comparison.csv",
    "figures/pnhpp-refined-whole-phenome.png", "figures/pnhpp-refined-trees-and-profiles.pdf",
    "figures/pnhpp-refined-plot-metadata.csv")
  stopifnot(all(file.exists(file.path(directory, required_reports))))
  input <- readRDS(file.path(directory, "inputs.rds"))
  retained <- read.csv(file.path(directory, "retained-characters.csv"))
  q_qc <- read.csv(file.path(directory, "q-rate-qc.csv"))
  map_qc <- read.csv(file.path(directory, "map-rate-qc.csv"))
  groups <- read.csv(file.path(directory, "group-character-counts.csv"))
  correlations <- read.csv(file.path(directory, "summary/branch_correlations.csv"))
  tests <- read.csv(file.path(directory, "summary/temporal_correlations.csv"))
  stopifnot(file.exists(file.path(directory, "report.html")), all(q_qc$character_id %in% input$characters$character_id))
  significant <- correlations[!is.na(correlations$p_bonferroni) & correlations$p_bonferroni < 0.05, ]
  overview <- rbind(overview, data.frame(dataset = labels[dataset], taxa = length(input$tree$tip.label),
    original_characters = ncol(input$data), variable_characters = nrow(q_qc),
    Q_excluded = sum(q_qc$q_outlier), mapped_characters = nrow(map_qc),
    retained_characters = nrow(retained), character_groups = nrow(groups),
    significant_region_pairs = nrow(significant), row.names = NULL))
  group_counts <- rbind(group_counts, data.frame(dataset = labels[dataset], groups, row.names = NULL))
  if (nrow(significant)) significant_pairs <- rbind(significant_pairs,
    data.frame(dataset = labels[dataset], significant[c("group1", "group2", "n", "r", "p_bonferroni")], row.names = NULL))
  tests <- tests[tests$variant == "primary", c("metric", "method", "n", "r", "p_nominal", "p_bonferroni")]
  temporal <- rbind(temporal, data.frame(dataset = labels[dataset], tests, row.names = NULL))
  rate_filters <- rbind(rate_filters, data.frame(dataset = labels[dataset],
    fitted_Q_cutoff = unique(q_qc$q_threshold), Q_excluded = sum(q_qc$q_outlier),
    mapped_rate_cutoff = unique(map_qc$rate_threshold), mapped_rate_excluded = sum(map_qc$rate_outlier),
    row.names = NULL))
  character_plot <- file.path(directory, "figures/character-rate-distributions.png")
  if (file.exists(character_plot)) {
    character_diagnostics <- c(character_diagnostics, paste0('<h3>', labels[dataset], '</h3>'),
      overview_figure(character_plot, paste0(labels[dataset],
        ': distributions across characters. Fitted-Q and mapped rates have different definitions; rate-filter thresholds are marked.')),
      paste0('<p><a href="', dataset, '/character-diagnostics/characters.html">Searchable character table</a> · ',
        '<a href="', dataset, '/character-diagnostics/all-characters.csv">Complete character statistics CSV</a> · ',
        '<a href="', dataset, '/figures/character-rate-distributions.pdf">Figure PDF</a></p>'))
  }
  acceleration_plot <- file.path(directory, "figures/accelerated-branches-overview.png")
  if (file.exists(acceleration_plot)) {
    acceleration_plots <- c(acceleration_plots, paste0('<h3>', labels[dataset], '</h3>'),
      overview_figure(acceleration_plot, paste0(labels[dataset],
        ': frequency of branch acceleration across 1,000 maps, using the inclusive region/map-specific q95 rule.')),
      paste0('<p><a href="', dataset, '/figures/accelerated-branches-primary.pdf">Taxon-labelled trees: all regions and example map 10</a> · ',
        '<a href="', dataset, '/figures/accelerated-branches-strict-sensitivity.pdf">Strict-cutoff sensitivity</a> · ',
        '<a href="', dataset, '/figures/accelerated-branches-whole-phenome-reference.pdf">Separate whole-phenome comparison</a> · ',
        '<a href="', dataset, '/figures/acceleration-cutoff-summary.csv">Numeric cutoff statistics</a> · ',
        '<a href="', dataset, '/figures/accelerated-branch-frequencies.csv">Per-branch frequencies</a></p>'))
  }
  refinement_manifest <- file.path(directory, "pnhpp_refinement/full-manifest.csv")
  refinement_plot <- file.path(directory, "figures/pnhpp-refined-whole-phenome.png")
  if (file.exists(refinement_manifest) && file.exists(refinement_plot)) {
    refined <- read.csv(refinement_manifest, stringsAsFactors = FALSE)
    plotted <- read.csv(file.path(directory, "figures/pnhpp-refined-plot-metadata.csv"), stringsAsFactors = FALSE)
    joins <- read.csv(file.path(directory, "pnhpp_refinement/join-comparison.csv"), stringsAsFactors = FALSE)
    whole_joins <- joins[joins$group == "whole_phenome", ]
    whole_refined <- refined[refined$group == "whole_phenome", ]
    refinement_joins <- rbind(refinement_joins, data.frame(dataset = labels[dataset],
      method = whole_joins$method,
      before_join_percent_of_maximum = 100 * whole_joins$baseline_join_fraction_of_maximum_rate,
      refined_join_percent_of_maximum = 100 * whole_joins$refined_join_fraction_of_maximum_rate,
      before_event_retention_percent = 100 * whole_joins$baseline_composite_count_mean / whole_refined$original_count_mean,
      refined_event_retention_percent = 100 * whole_joins$refined_composite_count_mean / whole_refined$original_count_mean,
      row.names = NULL))
    stopifnot(nrow(refined) == nrow(groups) + 1L, !anyDuplicated(refined$group),
      all(refined$resolution == 4000), all(refined$add_psd), all(refined$maps == 100),
      all(refined$expected_settings_match), all(refined$selected_history_identity),
      setequal(plotted$group, refined$group),
      all(plotted$manifest_sha256 == digest::digest(file = refinement_manifest, algo = "sha256")),
      all(abs(refined$integrated_rate - refined$gamma_mean) < 1e-8 * pmax(1, refined$gamma_mean)))
    refinement_sections <- c(refinement_sections, paste0('<h3>', labels[dataset], '</h3>'),
      paste0('<p>Validated continuous reconstructions: ', nrow(refined), '. Valid exact-package LOESS: ',
        sum(refined$loess_valid), '/', nrow(refined),
        '. Any unit without valid LOESS is identified separately as a kernel estimate. No negative density is clipped.</p>'),
      overview_figure(refinement_plot, paste0(labels[dataset],
        ': whole-phenome continuous reconstruction at resolution 4,000 with reflected pseudodata. The PDF contains every group.')),
      paste0('<p><a href="', dataset, '/figures/pnhpp-refined-trees-and-profiles.pdf">All refined trees and profiles</a> · ',
        '<a href="', dataset, '/pnhpp_refinement/full-manifest.csv">Per-unit validation and numerical diagnostics</a> · ',
        '<a href="', dataset, '/pnhpp_refinement/join-comparison.csv">Before/after branch-join comparison</a> · ',
        '<a href="', dataset, '/pnhpp_refinement/pilot-manifest.csv">Fixed 2 × 2 pilot</a></p>'))
  }
  links <- c(links, paste0('<li><a href="', dataset, '/report.html">', labels[dataset],
    ' full report</a> · <a href="', dataset, '/figures/branch-rate-trees.pdf">All character-group and whole-phenome trees</a></li>'))
}
write.csv(overview, file.path(root, "dataset-summary.csv"), row.names = FALSE)
write.csv(temporal, file.path(root, "whole-phenome-comparisons.csv"), row.names = FALSE)
write.csv(significant_pairs, file.path(root, "significant-region-pairs.csv"), row.names = FALSE)
write.csv(rate_filters, file.path(root, "character-rate-filters.csv"), row.names = FALSE)
write.csv(refinement_joins, file.path(root, "whole-phenome-refinement-comparison.csv"), row.names = FALSE)
if (file.exists(file.path(root, "report-summary.pdf"))) {
  stopifnot(file.exists(file.path(root, "report-summary-source-checksums.csv")))
  links <- c('<li><a href="report-summary.pdf">Expanded PDF report: branch rates, marginal rates, Neff+, Pc and diagnostics</a> · <a href="report-summary-source-checksums.csv">PDF source checksums</a></li>', links)
  if (file.exists(file.path(root, "report-summary-contents.csv"))) {
    links <- c(links, '<li><a href="report-summary-contents.csv">PDF contents and source-page index</a></li>')
  }
}

optimization_text <- ""
validation_file <- "results/validation/nested-five-starts/selected-model-comparison.csv"
if (file.exists(validation_file)) {
  validation <- read.csv(validation_file)
  maximum_rate_change <- max(abs(validation$mean_Q_exit_rate_relative_change)) * 100
  optimization_text <- paste0('<p>A fixed five-restart validation covered all ', nrow(validation),
    ' characters flagged by nested-model likelihood inconsistencies. Selected model changes: ',
    sum(validation$selected_model_changed), '; largest selected mean-Q exit-rate change: ',
    format(signif(maximum_rate_change, 3), trim = TRUE),
    '%. Residual nested-likelihood violations: ', sum(validation$residual_nesting_violations),
    '; no further restarts were performed. Of these nine flagged characters, six remain in the analysis, two failed the fitted-Q rate screen and one failed the mapped-rate screen. The optimization warning itself was not an exclusion rule. ',
    '<a href="../validation/nested-five-starts/selected-model-comparison.csv">Validation comparison</a>.</p>')
}

html <- c('<!doctype html><html lang="en"><head><meta charset="utf-8">',
  '<meta name="viewport" content="width=device-width, initial-scale=1"><title>Spider independent-character reconstructions</title>',
  '<style>body{font:16px/1.5 Arial,sans-serif;max-width:1180px;margin:40px auto;padding:0 24px;color:#222}h1,h2{line-height:1.2}table{border-collapse:collapse;font-size:14px;display:block;overflow:auto;margin:20px 0}th,td{border-bottom:1px solid #ddd;padding:8px 10px;text-align:left}th{background:#edf3f7}a{color:#17547d}.note{border-left:4px solid #648ca6;padding:10px 18px;background:#f3f7f9}img{max-width:100%;height:auto}</style></head><body>',
  '<h1>Spider independent-character reconstructions</h1>',
  '<p><strong>Updated 2 December 2026.</strong> Character-rate diagnostics, acceleration maps and continuous-rate reconstruction checks are included below and in the two matrix reports.</p>',
  '<p>Both matrices were analysed on Roihu with the OntoPhylo devel build d1e6e05. Every variable character was fitted independently: ER, SYM and ARD models, FitzJohn root treatment, AICc selection, and 1,000 conditional stochastic maps per mapped character. Inapplicable scores were treated as unknown. Raw inputs were preserved.</p>',
  '<ul>', links, '<li><a href="savimatrix_group_sensitivity/report.html">Savimatrix group-reassignment sensitivity</a></li></ul>',
  '<h2>Data retained after the paper’s two rate filters</h2>', html_table(overview),
  '<p>Unscored and single-state characters cannot support the requested independent Mk estimation. Every exclusion is recorded in the individual reports. Whole-phenome rates sum retained character changes per branch duration, without division by character count.</p>',
  html_table(group_counts),
  '<h2>Which suspicious characters were excluded?</h2>',
  '<p>High-rate outliers and optimization warnings are different diagnostics. The fitted-Q filter excluded 13 Savimatrix and 8 Silva-Moreira characters before mapping. A second filter excluded 4 and 7 characters, respectively, because their mean mapped rates were unusually high. A boundary estimate or likelihood warning alone did not remove a character. The final analyses retain 17 Savimatrix and 24 Silva-Moreira characters with selected-model boundary flags.</p>',
  '<p>The first filter uses the unweighted mean of the state exit rates, −mean(diag(Q)), and excludes values greater than 1,000 times the matrix-specific median. The second uses each character’s mean total mapped changes divided by the summed branch durations, and excludes values greater than Q3 + 10 IQR. These rates are different estimands; both are reported per source time unit.</p>',
  html_table(rate_filters),
  '<p>The complete character tables include every supplied character, its retained/excluded status, selected model, candidate AICc values, fitted-Q rate, optimization flags and mapped-rate summaries. Unmapped characters have undefined mapped statistics, not artificial zero rates. The central 95% mapping intervals condition on the fitted model and supplied tree.</p>',
  character_diagnostics,
  optimization_text,
  '<h2>Character-group correlations</h2>',
  '<p>The following pairs meet the paper’s Bonferroni-adjusted criterion. Tests use mean branch rates, log(rate + 10<sup>−6</sup>), column z-scores and 1st–99th-percentile filtering. These nominal tests do not correct phylogenetic dependence among branches. Full coefficients and map-level uncertainty are in each report.</p>',
  html_table(significant_pairs),
  '<h2>Neff+ and Pc compared with whole-phenome rates</h2>',
  '<p><strong>The cutoff is the 95th percentile of branch rates, calculated separately within each body region in each stochastic map.</strong> A nonconstant region/map vector classifies branches with rate ≥ q95 as accelerated. Constant vectors are left unclassified. This is a relative operational definition of acceleration, not a significance test and not a cutoff applied to Neff+ itself. Each map supplies its own acceleration patterns; Neff+ and Pc are then calculated from those patterns. The whole phenome is a comparison trajectory, not an additional region.</p>',
  '<p>Neff+ = f+ × exp(H+), where f+ is the fraction of active lineages with at least one accelerated region and H+ is the entropy of the nonzero acceleration patterns. Pc is the mean fraction of accelerated regions across all active lineages. Tree colours show how often each branch meets the rule across 1,000 maps. Separate binary trees show the preselected map 10, with its unit-specific numeric cutoff. Mapping frequencies are conditional stability summaries, not hypothesis-test probabilities.</p>',
  acceleration_plots,
  '<p>These are correlations of mean trajectories in complete 20-unit bins. Each dataset supplies only four or five bins. Detrended tests use n−3 degrees of freedom; neither detrending nor the map intervals correct temporal autocorrelation.</p>',
  html_table(temporal),
  '<p class="note">Savimatrix’s phenomic metric magnitudes depend appreciably on the acceleration cutoff and the small abdomen group. With the supplied groups, 97 of 1,000 abdomen histories have a zero 95th-percentile cutoff despite being nonconstant. The inclusive rule then marks zero-rate branches as accelerated. A strict-cutoff sensitivity and the flagged group reassignments are shown explicitly; reassignment reduces these cases to two while preserving the whole-phenome rates.</p>',
  '<p><a href="savimatrix/figures/group-threshold-sensitivity.pdf">Cutoff and grouping sensitivity figure</a></p>',
  '<h2>Continuous rates: resolution and the root boundary</h2>',
  '<p>The previous no-pseudodata reconstruction forced the exact root density to zero: its one-sided Markov kernels cannot contribute before their positive event times. Reflected event times supply boundary support, as in the authors’ tutorial and the package default. They affect density estimation and bandwidth selection but are not counted as additional evolutionary changes in the Gamma scaling. Positive root estimates depend on this boundary treatment; they are not observations of events before the root.</p>',
  '<p>A fixed pilot compared resolution 500 versus 4,000, each with and without reflection, on the two previously failing groups. With resolution 4,000 and reflection, both produced nonnegative exact-package LOESS estimates. The shortest branches increased from 3 to 17 bins in Savimatrix and from 2 to 9 in Silva-Moreira. Maximum sampled raw-kernel branch joins fell from about 0.00945 to 0.000280 and from 0.0357 to 0.00233, respectively. These pilot values are diagnostic comparisons, not biological effect sizes.</p>',
  '<p>The refined reconstructions use the same 100 selected stochastic histories per retained character. A finer grid can retain more composite events and therefore alter the total pNHPP intensity. Primary summed-character rates, regional correlations, Neff+ and Pc remain based on their original 1,000-map calculations. Independent branch smoothing and path-specific reflection can leave residual node differences; a plotted connector is not evidence of an instantaneous biological rate shift.</p>',
  '<p>The table compares the largest sampled parent-to-child join as a percentage of the maximum rate within the same unit and reconstruction. Event retention compares composite transitions with the sum of original character transitions on exactly the same histories. NA means that the earlier LOESS result was unavailable; it does not mean a zero jump.</p>',
  html_table(refinement_joins),
  '<p>For the Savimatrix whole phenome, the largest sampled LOESS join decreases from 83.4% to 0.69% of the maximum rate. All 15 refined units pass the finite, nonnegative LOESS and integral checks; no kernel-only fallback is needed in this refinement.</p>',
  '<p>All 15 units still record GCV or near-singularity warnings from individual edge fits. Passing the saved-density and integral checks does not remove those numerical warnings or establish that every local smoother is well identified. The complete warnings are retained in the per-unit manifests.</p>',
  '<p class="note">Improvement is not universal. In Silva-Moreira behaviour, the largest kernel join increases from 0.002151 to 0.003046, or from 4.57% to 8.69% of the maximum rate. The other seven Silva-Moreira units improve in this kernel comparison. Earlier Silva-Moreira LOESS curves were unavailable. The reports preserve this exception rather than forcing all branch joins to zero.</p>',
  refinement_sections,
  '<p><a href="../../analyses/reconstruction/pnhpp-refinement-protocol.md">Boundary, resolution and numerical-validation protocol</a> · <a href="https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/2041-210X.14283">Porto et al. (2024)</a> · <a href="https://github.com/diegosasso/ontophylo_tutorials/blob/main/ontophylo_tutorial3_app1_nhpp_rates.Rmd">Authors’ pNHPP tutorial</a></p>',
  '<h2>Interpretation and reproducibility</h2>',
  '<p>The original resolution-500 outputs, their recorded LOESS failures and the earlier kernel-only adaptation are preserved as comparisons in the individual reports. Continuous pNHPP composite-event intensities have a different definition from the primary sums of individual-character changes.</p>',
  '<p>The datasets differ in taxon sampling, character definitions, group composition and retained character counts. Silva-Moreira includes behaviour as a functional group. Compare each set of phenomic metrics with its own whole phenome; absolute rate and Neff+ differences between datasets are not controlled biological contrasts.</p>',
  '<p>Intervals describe conditional mapping uncertainty on the supplied tree and fitted model. The paper-matching primary optimization uses nstarts = 0 and does not guarantee a global optimum. Candidate and boundary diagnostics are retained. Character dependencies are omitted as explicitly requested.</p>',
  '<p>Age axes use source time units because the calibration units were not supplied. Savimatrix uses a documented terminal rounding correction of at most 0.000002 units. The standalone tree files, rather than the obsolete embedded NEXUS tree, define the analyses.</p>',
  '<p><a href="../../analyses/reconstruction/README.md">Workflow and reproduction instructions</a> · <a href="provenance/report-refinement-jobs.csv">Report-refinement jobs</a> · <a href="provenance/pnhpp-refinement-validation.csv">Validation of all 15 refined units</a> · <a href="provenance/report-refinement-primary-preservation.csv">Unchanged primary-artifact checks</a> · <a href="provenance/jobs.csv">Original Slurm job history</a> · <a href="provenance/final-job-status.csv">Original reconstruction job states</a> · <a href="provenance/pnhpp-kernel-independent-validation.md">Original kernel validation</a></p>',
  '</body></html>')
writeLines(html, file.path(root, "report.html"))
cat("Combined report saved to", file.path(root, "report.html"), "\n")
