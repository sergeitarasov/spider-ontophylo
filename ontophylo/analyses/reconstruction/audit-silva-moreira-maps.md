# Independent Silva-Moreira mapping and summary audit

Audited on 1 December 2026 from the completed compact outputs under `results/reconstruction/silva_moreira/`. These checks used saved counts, rate arrays and summaries. No models were fitted and no histories were reconstructed locally.

All **200,000 stochastic maps** are accounted for: 200 characters, each with 1,000 successful maps. The 200 admitted characters follow exclusion of eight fitted-Q outliers from 208 variable characters. The independently recalculated mapping-rate cutoff is **0.0755317384368472 changes per source time unit** (Q3 + 10 IQR). Seven mapping-rate outliers are excluded:

| Character | Supplied group | Mean changes per map | Mean whole-tree rate |
|---|---|---:|---:|
| CH036 | male palp | 2345.813 | 1.670202 |
| CH039 | male palp | 4375.225 | 3.115128 |
| CH048 | male palp | 250.159 | 0.178111 |
| CH122 | male palp | 1686.586 | 1.200837 |
| CH131 | female genitalia | 204.314 | 0.145470 |
| CH210 | legs | 254.033 | 0.180870 |
| CH213 | legs | 173.849 | 0.123779 |

This leaves **193 characters in seven nonempty groups**:

| Group | Supplied | Variable | Mapped | Retained |
|---|---:|---:|---:|---:|
| Male palp | 127 | 109 | 104 | 100 |
| Female genitalia | 31 | 25 | 25 | 24 |
| Prosoma | 34 | 28 | 28 | 28 |
| Female palp | 7 | 6 | 6 | 6 |
| Legs | 27 | 21 | 20 | 18 |
| Abdomen | 24 | 14 | 12 | 12 |
| Behaviour | 6 | 5 | 5 | 5 |

The saved input, group-rate and retained-character hashes match the local files, and the summary's four-file input manifest also matches. Tree, settings, character memberships and selected-model annotations agree across files. The metadata records 200 distinct map files and 8,000 distinct chunks, with 40 chunks per character and well-formed SHA256 hashes. Original map files remain on Roihu; their content hashes were checked by the remote collector and were not independently recomputed from this local compact copy.

Each group array has 54 branches and 1,000 consistently named replicates, with finite, nonnegative rates. Multiplying group rates by branch lengths recovers integer transition counts to a maximum residual of 7.82e-14. Group integrals reproduce the sums of individual-character QC rates within 2.23e-16. The sum of the seven regions reproduces the saved whole-phenome branch array **exactly**.

Independent calculations from branch rates reproduce the saved branch means within 1.56e-14 and all regional and whole-phenome marginal samples within 6.67e-16. All inclusive 95th-percentile acceleration masks agree exactly. Neff+ was independently calculated from frequencies of nonzero binary region patterns, including the fraction of lineages with such patterns; Pc was calculated as the average fraction of accelerated regions on active branches. Across 1,000 maps and 1,000 times (27 distinct branch sets), discrepancies from saved Neff+ and Pc are at most 6.67e-16 and 2.78e-17.

There are **no constant region-by-map vectors and no zero 95th-percentile cutoffs** among the 7,000 vectors. Positive-value ties still cause small differences between inclusive and strict-cutoff summaries: maximum changes in the mean Neff+ and Pc trajectories are 0.013193 and 0.000551, respectively. The primary mean Neff+ trajectory ranges from 0.103 to 1.068359; mean Pc ranges from 0.014429 to 0.044816.

Independent base-R Pearson calculations reproduce all 21 body-region correlations and Bonferroni adjustments, with maximum errors of 5.53e-15 for r and 2.17e-14 for adjusted P. Two pairs pass correction:

| Region pair | r | Bonferroni-adjusted P |
|---|---:|---:|
| Prosoma–legs | -0.452216 | 0.0181407 |
| Legs–abdomen | 0.549416 | 0.000754717 |

These tests follow the requested log(rate + 1e-6), standardization and 1st–99th-percentile trimming protocol. They describe branch-rate associations; their nominal P values do not account for phylogenetic dependence among branches.

Temporal comparisons use five complete 20-source-unit bins, from 0–20 through 80–100. The interval from 100 to the root at 112.903279 source units is omitted. No primary temporal comparison passes Bonferroni correction:

| Metric versus whole-phenome rate | Method | r | Adjusted P |
|---|---|---:|---:|
| Neff+ | Ordinary | -0.747645 | 0.585125 |
| Neff+ | Linear detrending | 0.774262 | 0.902952 |
| Pc | Ordinary | 0.751706 | 0.571436 |
| Pc | Linear detrending | 0.845228 | 0.619087 |

Five bins provide only three residual degrees of freedom for ordinary tests and two after detrending. These results do not establish absence of association. Calendar calibration units remain unconfirmed, so plot axes and rates must retain source-time-unit labels. The continuous pNHPP stage has separate outputs and numerical requirements and is not validated by this branch-count audit.
