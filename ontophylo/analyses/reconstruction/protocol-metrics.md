# Hymenoptera metrics protocol for the spider reconstructions

Audited 1 December 2026. Reference inputs were read only.

Source abbreviations:

- `HYM`: `/Users/taravser/GitHub/Hymenoptera_paper`.
- `PKG`: `/Users/taravser/GitHub/ontophylo`, devel commit `d1e6e05108cc243f0b8d317edc2fc2328fcde9f9`.
- `MS`: `/Users/taravser/Library/CloudStorage/OneDrive-UniversityofHelsinki/My_papers/Hymenoptera-Onto-Phylo/revision-2026/MS/Hymenoptera_paper_NatEvoEvo/main-NEW-DSP-ST.tex`.

## Reconstruction quantities

The empirical paper uses 1,000 stochastic-map replicates for constant branch rates and marginal trajectories, on 1,000 evenly spaced time points (`MS:521–524,615`). Its separate NHPP reconstruction uses 100 maps for continuously varying rate visualizations. The correlations and metrics below use the constant branch rates, not NHPP estimates.

For each character and map replicate, count branch changes and divide by branch duration. Sum across selected characters for each body region, preserving replicate position. The whole phenome is the unique union of modeled characters. These are total changes per source time unit, without dividing by the number of characters. Evidence: `HYM/R/utils-branch-ama.R:23–25,60–82`; `HYM/make-branch-specific-rates.Rmd:50–88`.

Current package interface:

```r
rates <- ontophylo::branch_rate_pipeline(
  mapped, groups = groups_with_whole_phenome,
  normalize = "none", n_points = 1000, time_scale = "age")
metrics <- ontophylo::phenomic_metrics(
  rates, groups = elementary_group_names,
  lower_q = 0.05, upper_q = 0.95,
  ties = "include", constant = "unclassified", n_points = 1000,
  time_scale = "age")
```

This shows the constant-safe primary setting; the implementation also retains literal legacy and strict-cutoff sensitivities. These are interface examples; the parent analysis must construct the named group list from validated character IDs. Exclude `whole_phenome` from `elementary_group_names`. Otherwise its characters are counted again as another anatomical dimension. Package evidence: `PKG/R/branch_rate_pipeline.R:6–38,49–54,125–173`; `PKG/R/branch_rates.R:290–340`.

The returned `rates$groups[[group]]$rate_samples` is branches × maps; `marginal_samples` is times × maps. `metrics$samples$Neff_plus` and `$Pc` are times × maps. Keep these full matrices, not just mean trajectories. Marginal rates average branch rates equally across lineages intersecting each time slice. Their 2.5–97.5% intervals are conditional mapping intervals, not uncertainty in tree, Q, taxon sampling, character definition or group membership.

## Acceleration, Neff+ and Pc

Hym empirical code classifies a branch as accelerated when its rate is **at least** the region/map-specific 95th percentile, although manuscript wording says “above”. Quantiles use all branches with equal weight, separately within each region and replicate. Evidence: `HYM/make-Neff-plus.Rmd:94–98`, `HYM/make-Pc.Rmd:97–102`, `HYM/R/utils-ST.R:354–363`; contrast `MS:557`.

To reproduce literal empirical code, use `ties="include", constant="include"`. Package defaults use `constant="unclassified"` as a deliberate improvement. With the old rule, a region with all-zero rates in one replicate is spuriously classed as accelerated on every branch (0 >= its 95th percentile of 0). On these smaller datasets, record the number of constant region/map vectors and all threshold ties, and calculate an explicitly labelled `constant="unclassified"` sensitivity. A strict `ties="exclude"` sensitivity matches the manuscript's literal “above” language. Do not silently mix these variants. If no constant vectors or cutoff ties occur, these variants agree. Evidence: `PKG/R/phenomic_metrics.R:15–26,47–60,149–168`.

At a time slice, represent each active branch by the binary acceleration pattern across the elementary groups. Let N be all active branches and N+ those with a nonzero pattern. Then f+ = N+/N, H+ is natural-log Shannon entropy of the frequencies of nonzero whole-pattern strings among the N+ branches, and Neff+ = f+ exp(H+). Set Neff+ = 0 when N+ = 0. Pc is the mean fraction of accelerated groups across **all** active branches, including branches with no acceleration. Evidence: `MS:565–615`; `PKG/R/phenomic_metrics.R:234–238,301–320,360–380`.

Neff+ concerns diversity of complete binary patterns; it is not the number of accelerated regions. Pc is descriptive co-occurrence extent, not a hypothesis test of dependence. Quantiles of relative rates do not establish that Q changed along branches. The package records acceleration frequencies, not probabilities of an evolutionary-rate-shift hypothesis.

The paper's sensitivity script also uses upper cutoffs 0.925 and 0.975 (`HYM/make-Neff-plus-sensitivity.Rmd`; 0.975 at lines 97–101). These can be added after the primary result without refitting Mk models.

## Time convention

Current package code uses half-open branch intervals: descendants replace the ancestor at a node; terminal branches represent the present. Returned time is age before present (`PKG/R/branch_rates.R:480–519`). Older paper helpers include both ancestor and descendants at exact node times, replace the last root-distance sample by height minus 1e-4, and return `rev(times)` as the age column (`HYM/R/utils-ST.R:588–635,1332–1359`). Use the current package boundary convention and record this numerical correction. It changes no continuously sampled interior interval and avoids double-counting at nodes. Keep 1,000 points for plots; they are not 1,000 independent observations for testing.

Source tree age units have not yet been confirmed; label plots in source time units until then.

## Body-region correlations

The paper's primary tests use **mean branch rates over stochastic maps**, not correlations of time curves or pooled branch × map observations. Apply log(rate + 1e-6), z-score each region, replace entries outside that region's 1st–99th percentiles by NA, and test each pair using complete branches and Pearson's r. Apply Bonferroni to the family of unique pairwise p-values. Preserve n retained branches for every pair and return undefined tests for constant vectors. Evidence: `MS:538–540`; `HYM/pairwise-corr.Rmd:63–85`; `HYM/R/utils-ST.R:1175–1242`.

Retain unfiltered r values alongside p-values; do not make a nonsignificant r numerically zero in data exports. The old plotting helper zeroes nonsignificant values, but those zeros are display values, not estimates. For uncertainty, repeat the same calculation on each complete map replicate and retain the distribution of r. Such map intervals do not account for phylogenetic dependence of branches or fitted-model uncertainty; primary Pearson/Bonferroni p-values remain nominal under their assumptions.

Region-versus-whole-phenome comparisons have part–whole coupling because the region is a component of the whole. If added, label them as such; an additional region-versus-remainder comparison distinguishes this arithmetic contribution. Do not combine whole phenome with elementary regions when calculating Neff+ or Pc.

## Neff+ and Pc versus whole-phenome evolution

The paper directly compares Pc with the adult phenome marginal rate and compares Neff+ primarily with diversification. Neff+ versus whole-phenome rate is a requested extension for the spider study. Both metrics and whole-phenome rates arise from the same mappings; their association is not independent confirmation of mechanism.

For faithful temporal resolution, average trajectories in nonoverlapping 20-unit age bins, then calculate ordinary Pearson r and linearly detrended r. Paper evidence: `MS:635–639`; `HYM/corr-rates-and-metrics.Rmd:67–147,320–340`. The paper discards the oldest partial bin (265–260), leaving complete bins. Thus the current spider crowns permit only four complete 20-unit bins for Savimatrix (0–80) and five for Silva-Moreira (0–100), with rootward partial bins shown descriptively. Report these low sample sizes prominently; do not substitute the 1,000 plot samples as independent test observations.

Retain the paper-matching correlation of mean binned curves plus distributions obtained from corresponding complete map replicates, preserving shared draw identity for metric versus whole-phenome comparisons. Never independently resample individual time bins. If an alternative temporal resolution is needed, label it a sensitivity analysis chosen before inspecting significance.

The old code calls `cor.test()` on detrended residuals and therefore uses n-2 degrees of freedom. Controlling one shared linear-time covariate requires n-3 for a nominal partial-correlation test; report that correction explicitly. Detrending and first differences do not by themselves resolve temporal autocorrelation. With n=4 or 5 bins, formal autocorrelation model inference is weak; uncertainty and descriptive comparisons are more informative than a small p-value.

## Spider-specific interpretation

Current variable-character counts by supplied group are:

| Group | Savimatrix | Silva-Moreira |
| --- | ---: | ---: |
| male palp | 158 | 109 |
| female genitalia | 20 | 25 |
| prosoma | 37 | 28 |
| female palp | 10 | 6 |
| legs | 18 | 21 |
| abdomen | 5 | 14 |
| behaviour | absent | 5 |

These counts come from `results/input-checks/characters.csv` and precede dependency coding or exclusions. Silva-Moreira includes behaviour as a supplied group; call the seven groups “character groups” if all are included. A separate six-anatomical-group sensitivity is possible, but the behaviour characters must remain in the full sampled phenome unless deliberately excluded. Different group counts, sampling, definitions and crown ages limit raw Neff+ comparisons between datasets. The requested within-dataset comparison with its own whole phenome is clearer.

The user subsequently requested treating all characters independently, resolving the analysis choice for this run. The report describes this independent-character analysis and its difference from dependency-aware Hymenoptera coding. The supplied anatomical grouping remains primary; corrected-group sensitivity can reuse the same character mappings. No audit here changes raw files.

## Fixed optimization validation

The primary analyses retain their original `nstarts = 0` fits. A separate audit compares every successful nested pair: ER→SYM, ER→ARD and SYM→ARD. A richer model's fitted log likelihood lower than that of the simpler model by **more than 1e-6** flags the character. All three comparisons are required: an underfitted SYM model could otherwise hide an ARD fit below ER. Binary SYM is exactly equivalent to ER and is not treated as an independent optimizer result.

This criterion identified the following union of nine characters in the frozen primary tables. Every flagged character is included, regardless of selected model or later exclusion.

| Dataset | Character | Violating comparison | Richer minus simpler log likelihood | Already Q-excluded |
| --- | --- | --- | ---: | --- |
| Savimatrix | CH039 | ER→ARD | −0.302513 | no |
| Savimatrix | CH074 | ER→ARD | −0.168895 | yes |
| Savimatrix | CH130 | ER→ARD | −0.037713 | no |
| Savimatrix | CH223 | ER→SYM | −0.020588 | no |
| Savimatrix | CH265 | ER→ARD | −0.093563 | no |
| Silva-Moreira | CH052 | SYM→ARD | −0.488808 | yes |
| Silva-Moreira | CH143 | SYM→ARD | −0.056727 | no |
| Silva-Moreira | CH195 | SYM→ARD | −0.654297 | no |
| Silva-Moreira | CH210 | ER→ARD | −0.085933 | no |

The plan was frozen on **2026-12-01 at 17:09:59 UTC**, before inspecting validation fit outcomes. The trigger uses model-fit tables only; downstream metric values do not determine inclusion. `12_validate_nested_fits.R` makes one `fit_models()` call per flagged character with **`nstarts = 5`**, the package's five corHMM random restarts per distinct candidate. It fits ER, SYM and ARD again with the same tree, observations, seed, Maddison–FitzJohn root treatment, AICc criterion, coding and default rate bounds as the primary fit. Binary SYM remains recorded as an ER equivalent. No adaptive restart count or repeat-until-success procedure is allowed.

All inputs and primary tables are frozen with SHA256 fingerprints under `results/validation/nested-five-starts/`. Validation fits, checkpoints, model comparisons and failure records stay there. An existing attempt directory prevents an automatic repeat. `selected-model-comparison.csv` reports selected-model changes and complete/incomplete comparisons; `candidate-fit-changes.csv` records likelihood and AICc changes; `validation-nested-violations.csv` records residual failures of the same criterion. Missing, failed and unevaluable cases are distinct from a passed check. Primary models, mappings, exclusions and phenomic metrics are not replaced automatically.

An optimizer status of `ok` here means a finite fit was returned, not that the global optimum was demonstrated. A passed nesting check is necessary but insufficient for reliable maximum likelihood. Conversely, a nesting violation demonstrates an optimization problem in at least one candidate comparison; it does not by itself establish that the currently selected model or reconstructed rates will change. Both changed selection and changed fitted rates are relevant sensitivity findings. All nine flagged characters initially select ER, so the existing primary maps use those ER fits while the candidate validation is evaluated separately.

Boundary estimates remain a broader limitation. The primary selected models include 21 boundary fits among 248 Savimatrix variable characters and 26 among 208 Silva-Moreira characters; 17/235 and 24/200, respectively, remain after Q screening, before mapped-rate screening. These are not all included in the targeted restart experiment unless they also meet the frozen nesting criterion. Neither the primary nor validation wrapper obtains backend convergence codes. Thus passing the nine-character check cannot validate all boundary estimates or all unflagged fits. The collector reports residual limitations without initiating extra fits or changing the primary analysis.

All nine fixed validation attempts subsequently completed, and every selected model remained ER. The maximum absolute selected-model log-likelihood change was 8.25 × 10⁻⁸. Selected mean Q exit rates changed by at most 0.0211% for the five Savimatrix cases and 0.0289% for the four Silva-Moreira cases. Thus the selected ER fits were stable in this targeted check, although richer-candidate likelihoods improved in several cases. ARD still underfit ER for Savimatrix CH039 (difference −0.302513) and CH265 (−0.093563); these two residual optimizer limitations were retained without more restarts. After the final mapped-rate exclusions, 17/231 Savimatrix and 24/193 Silva-Moreira characters have selected boundary fits. The validation supports stability of these nine selected ER estimates; it does not establish global optimization or adequacy of the remaining fitted models. Exact values are in the separate validation CSVs linked by each dataset report.

## Implemented downstream entry point

`04_summarize.R` defines `summarize_reconstruction(tree, region_rates, character_metadata = NULL, n_points = 1000L, bin_width = 20)` when sourced. `region_rates` is a named list of elementary-group numeric matrices, with rows in `tree$edge` order and identical named replicate columns (for example `map_0001`). Do not supply a whole-phenome member. Every empirical group must have retained mapped characters. An empty retained membership stops the analysis because an unavailable region is not an estimated zero trajectory; excluded constant characters must not be assigned invented zero histories. Zero mapped rates from retained characters remain valid conditional draws.

The command-line entry requires `results/reconstruction/<dataset>/inputs.rds` (`tree`, `characters`), `group_branch_rates.rds`, `retained-characters.csv` and `group-rate-metadata.rds`, and writes `summary/` in that directory. It validates collector checksums for the inputs, rates and retained CSV, exact tree identity, retained character IDs and membership against the source metadata. It sources the shared runtime to locate the Roihu package installation. A second argument overrides the directory, allowing corrected-group sensitivity outputs without overwriting the baseline:

```sh
Rscript analyses/reconstruction/04_summarize.R savimatrix
Rscript analyses/reconstruction/04_summarize.R savimatrix results/reconstruction/savimatrix_corrected_groups
```

For group corrections, only reaggregate the same mapped character rates into the alternative groups and supply matching `inputs.rds$characters`; no Mk refit is required. The whole-phenome sum must remain unchanged. Output RDS preserves complete trajectories and per-map correlation samples; CSV files contain readable summaries, complete bins, thresholds, diagnostics and nominal tests. Input checksums are recorded and rechecked after calculation.

Small synthetic tests passed for the whole-phenome sum, exact paper branch correlation transformations and nominal p-values, detrended degrees of freedom, metric bounds, constant-region legacy sensitivity, non-round tree heights, half-open node boundaries, root-to-present age orientation, independently computed present-slice Neff+/Pc, and whole-phenome invariance after group reassignment. No full spider inference was run locally by this implementation task.
