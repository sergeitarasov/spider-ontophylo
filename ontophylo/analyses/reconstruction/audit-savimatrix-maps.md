# Independent Savimatrix mapping and grouping audit

Audited on 1 December 2026 using the completed local copies of `results/reconstruction/savimatrix/` and `results/reconstruction/savimatrix_group_sensitivity/`. These checks used saved counts, rate arrays and summaries; they did not refit models, remap characters or change the supplied data. The analysis is the approved provisional independent-Mk baseline, with `-` treated as unknown and the supplied character groups as primary.

## Mapping quality control

All 235 characters admitted after fitted-Q screening had 1,000 successful stochastic maps. The independently recalculated mapping-rate threshold was **0.1684401903837024 changes per source time unit**, using Q3 + 10 IQR. Four characters exceeded it:

| Character | Supplied group | Mean changes per map | Mean whole-tree rate |
|---|---|---:|---:|
| CH010 | male palp | 598.304 | 0.875003 |
| CH015 | male palp | 535.270 | 0.782817 |
| CH037 | male palp | 272.211 | 0.398101 |
| CH203 | prosoma | 571.125 | 0.835254 |

This leaves **231 retained characters**. All six regions remain represented. Primary retained counts are male palp 147, female genitalia 19, prosoma 33, female palp 9, legs 18 and abdomen 5. The supplied tree's time units have not been independently confirmed; these rates must not be labelled per Ma.

For both groupings, hashes of the group-rate arrays and retained-character tables match their saved metadata. Summing the elementary regions reproduces the saved whole-phenome array exactly. Multiplying primary branch rates by branch lengths recovers integer transition counts to a maximum floating-point residual of 1.71e-13. Integrating retained group rates over the tree reproduces the sums of individual-character mapping-QC rates to 4.44e-16.

## Group reassignment sensitivity

The sensitivity changes retained CH223 from prosoma to abdomen and retained CH225 from prosoma to legs. CH224 is also annotated as abdomen in the sensitivity inputs, but was excluded as **one observed state before fitting**; it was not excluded by mapping QC and contributes no reconstructed rates.

The reassigned CH223 and CH225 contributions contain nonnegative integer counts after multiplication by branch length, with mean totals of **3.200** and **1.067** changes per map, respectively. These equal their saved individual-character QC totals. Prosoma loses exactly these two contributions. Male palp, female genitalia and female palp arrays are unchanged. Sensitivity retained counts are 147, 19, 31, 9, 19 and 6, in the same region order as above. The whole-phenome difference is only floating-point roundoff: maximum 8.88e-16 across all branches and maps, and likewise for the saved temporal marginal rates.

## Body-region correlations

Independent base-R Pearson calculations reproduced all 15 saved body-region correlations and Bonferroni corrections (maximum discrepancies 3.77e-15 for r and 3.54e-14 for adjusted P). The inputs are mean rates over the 1,000 maps, transformed as log(rate + 1e-6), standardized within region, then trimmed outside each region's 1st–99th percentiles and compared using complete pairs. These are branch-level associations; the ordinary Pearson tests do not account for phylogenetic dependence among branches.

The same four pairs pass Bonferroni correction in both groupings:

| Region pair | Primary r | Sensitivity r | Primary adjusted P | Sensitivity adjusted P |
|---|---:|---:|---:|---:|
| Male palp–prosoma | 0.361162 | 0.370280 | 0.0235541 | 0.0174765 |
| Male palp–female palp | -0.355022 | -0.355022 | 0.0266325 | 0.0266325 |
| Male palp–legs | -0.416234 | -0.418013 | 0.00305784 | 0.00285290 |
| Female palp–legs | 0.550736 | 0.554932 | 0.00000381232 | 0.00000295644 |

The legs–abdomen association changes from r = 0.283444 to 0.314109, but remains below the Bonferroni significance threshold (adjusted P = 0.196431 and 0.0858383).

## Neff+ and phenomic coordination

The grouping sensitivity is **material for the coordination summaries**, despite the unchanged whole phenome. Under the primary inclusive 95th-percentile acceleration rule (`rate >= cutoff`), 97 of the 6,000 region-by-map vectors are nonconstant but have a zero cutoff; all 97 belong to abdomen. The inclusive comparison consequently classifies all 78 branches as accelerated for those abdomen reconstructions. Adding CH223 to abdomen reduces this count from **97 to 2**. There are no constant region-by-map vectors in either grouping. The separately saved strict-cutoff sensitivity therefore matters to interpretation.

Independent calculations recreated every inclusive acceleration mask, then calculated Pc as the mean fraction of accelerated regions on active branches and Neff+ as the fraction of active branches with a nonzero pattern multiplied by the exponential Shannon entropy of those nonzero patterns. Across all 1,000 maps and all 1,000 time points, these matched the saved metrics to at most 1.39e-16 for Pc and 1.33e-15 for Neff+ in the primary grouping; sensitivity residuals were 8.33e-17 and 8.88e-16.

| Summary of mean trajectories | Primary | Group sensitivity |
|---|---:|---:|
| Neff+ range through time | 0.236–1.022364 | 0.079–0.957333 |
| Pc range through time | 0.036100–0.099611 | 0.013417–0.073611 |
| Present Neff+ | 1.022364 | 0.957333 |
| Root Neff+ | 0.236 | 0.079 |
| Present Pc | 0.058404 | 0.043933 |
| Root Pc | 0.039667 | 0.013417 |

The maximum absolute change in a mean trajectory is 0.257375 for Neff+ and 0.026250 for Pc; mean absolute changes across the grid are 0.188729 and 0.022810. The revised groups should therefore be reported as a substantive sensitivity analysis, not described as negligible.

## Comparison with whole-phenome temporal rates

There are only four complete 20-source-unit bins (0–20, 20–40, 40–60 and 60–80). The root is at 82.19058 source units; the incomplete oldest interval is omitted. Consequently ordinary tests have two residual degrees of freedom, and detrended tests only one. No temporal comparison is significant after the implemented Bonferroni correction in either grouping.

| Metric and comparison | Primary r | Sensitivity r |
|---|---:|---:|
| Neff+, ordinary | 0.684017 | 0.869416 |
| Neff+, detrended | -0.023870 | 0.623411 |
| Pc, ordinary | -0.590453 | -0.469855 |
| Pc, detrended | -0.307634 | -0.272748 |

Intervals across stochastic reconstructions are broad. For example, the primary ordinary Neff+ correlation has median 0.3440 and 2.5–97.5% quantiles -0.8598 to 0.9709. These describe conditional reconstruction uncertainty, not independent biological replicates or a posterior probability of the correlation hypothesis. The four-bin comparison cannot establish absence of association.

These are checks of the branch-count analysis. The separate continuous pNHPP stage has its own saved estimates and numerical checks and is not validated by this note.
