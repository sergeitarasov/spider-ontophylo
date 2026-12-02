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

overview <- data.frame()
group_counts <- data.frame()
significant_pairs <- data.frame()
temporal <- data.frame()
links <- character()
for (dataset in datasets) {
  directory <- file.path(root, dataset)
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
  links <- c(links, paste0('<li><a href="', dataset, '/report.html">', labels[dataset],
    ' full report</a> · <a href="', dataset, '/figures/branch-rate-trees.pdf">All character-group and whole-phenome trees</a></li>'))
  partial_figure <- file.path(directory, "figures/pnhpp-trees-and-profiles-partial.pdf")
  if (file.exists(partial_figure)) links <- c(links, paste0('<li><a href="', dataset,
    '/figures/pnhpp-trees-and-profiles-partial.pdf">', labels[dataset],
    ' original LOESS reconstruction: successful units only, explicitly partial</a></li>'))
}
write.csv(overview, file.path(root, "dataset-summary.csv"), row.names = FALSE)
write.csv(temporal, file.path(root, "whole-phenome-comparisons.csv"), row.names = FALSE)
write.csv(significant_pairs, file.path(root, "significant-region-pairs.csv"), row.names = FALSE)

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
    '; no further restarts were performed. ',
    '<a href="../validation/nested-five-starts/selected-model-comparison.csv">Validation comparison</a>.</p>')
}

html <- c('<!doctype html><html lang="en"><head><meta charset="utf-8">',
  '<meta name="viewport" content="width=device-width, initial-scale=1"><title>Spider independent-character reconstructions</title>',
  '<style>body{font:16px/1.5 Arial,sans-serif;max-width:1180px;margin:40px auto;padding:0 24px;color:#222}h1,h2{line-height:1.2}table{border-collapse:collapse;font-size:14px;display:block;overflow:auto;margin:20px 0}th,td{border-bottom:1px solid #ddd;padding:8px 10px;text-align:left}th{background:#edf3f7}a{color:#17547d}.note{border-left:4px solid #648ca6;padding:10px 18px;background:#f3f7f9}img{max-width:100%;height:auto}</style></head><body>',
  '<h1>Spider independent-character reconstructions</h1>',
  '<p>Both matrices were analysed on Roihu with the OntoPhylo devel build d1e6e05. Every variable character was fitted independently: ER, SYM and ARD models, FitzJohn root treatment, AICc selection, and 1,000 conditional stochastic maps per mapped character. Inapplicable scores were treated as unknown. Raw inputs were preserved.</p>',
  '<ul>', links, '<li><a href="savimatrix_group_sensitivity/report.html">Savimatrix group-reassignment sensitivity</a></li></ul>',
  '<h2>Data retained after the paper’s two rate filters</h2>', html_table(overview),
  '<p>Unscored and single-state characters cannot support the requested independent Mk estimation. Every exclusion is recorded in the individual reports. Whole-phenome rates sum retained character changes per branch duration, without division by character count.</p>',
  html_table(group_counts),
  '<h2>Character-group correlations</h2>',
  '<p>The following pairs meet the paper’s Bonferroni-adjusted criterion. Tests use mean branch rates, log(rate + 10<sup>−6</sup>), column z-scores and 1st–99th-percentile filtering. These nominal tests do not correct phylogenetic dependence among branches. Full coefficients and map-level uncertainty are in each report.</p>',
  html_table(significant_pairs),
  '<h2>Neff+ and Pc compared with whole-phenome rates</h2>',
  '<p>These are correlations of mean trajectories in complete 20-unit bins. Each dataset supplies only four or five bins. Detrended tests use n−3 degrees of freedom; neither detrending nor the map intervals correct temporal autocorrelation.</p>',
  html_table(temporal),
  '<p class="note">Savimatrix’s phenomic metric magnitudes depend appreciably on the acceleration cutoff and the small abdomen group. With the supplied groups, 97 of 1,000 abdomen histories have a zero 95th-percentile cutoff despite being nonconstant. The inclusive rule then marks zero-rate branches as accelerated. A strict-cutoff sensitivity and the flagged group reassignments are shown explicitly; reassignment reduces these cases to two while preserving the whole-phenome rates.</p>',
  '<p><a href="savimatrix/figures/group-threshold-sensitivity.pdf">Cutoff and grouping sensitivity figure</a></p>',
  '<h2>Interpretation and reproducibility</h2>',
  '<p>The complementary continuous-rate reconstruction retains the paper’s PARAMO, resolution 500, bandwidth rule, Markov kernel and Gamma scaling. Its extra LOESS step is unavailable for Silva-Moreira’s shortest branches and gives negative densities for Savimatrix abdomen. Separate, labelled kernel-only figures omit that secondary step and retain all groups. Original-method outputs and failures are preserved. These composite-event intensities have a different definition from the primary sums of individual character changes.</p>',
  '<p>The datasets differ in taxon sampling, character definitions, group composition and retained character counts. Silva-Moreira includes behaviour as a functional group. Compare each set of phenomic metrics with its own whole phenome; absolute rate and Neff+ differences between datasets are not controlled biological contrasts.</p>',
  '<p>Intervals describe conditional mapping uncertainty on the supplied tree and fitted model. The paper-matching primary optimization uses nstarts = 0 and does not guarantee a global optimum. Candidate and boundary diagnostics are retained. Character dependencies are omitted as explicitly requested.</p>',
  optimization_text,
  '<p>Age axes use source time units because the calibration units were not supplied. Savimatrix uses a documented terminal rounding correction of at most 0.000002 units. The standalone tree files, rather than the obsolete embedded NEXUS tree, define the analyses.</p>',
  '<p><a href="../../analyses/reconstruction/README.md">Workflow and reproduction instructions</a> · <a href="provenance/jobs.csv">Slurm job history</a> · <a href="provenance/final-job-status.csv">Final job states</a> · <a href="provenance/pnhpp-kernel-independent-validation.md">Independent continuous-rate validation</a></p>',
  '</body></html>')
writeLines(html, file.path(root, "report.html"))
cat("Combined report saved to", file.path(root, "report.html"), "\n")
