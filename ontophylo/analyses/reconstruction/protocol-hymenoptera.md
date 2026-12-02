# Hymenoptera protocol for the spider reconstructions

Source audit: 1 December 2026. Reference repositories were read only.

The reference manuscript is
`Hymenoptera-Onto-Phylo/revision-2026/MS/Hymenoptera_paper_NatEvoEvo/`;
the reference code is `GitHub/Hymenoptera_paper/`. File and line references below
refer to these checked local sources. The implementation uses
`sergeitarasov/ontophylo` devel commit
`d1e6e05108cc243f0b8d317edc2fc2328fcde9f9`.

## Baseline settings

| Step | Setting | Evidence |
| --- | --- | --- |
| Independent character models | ER, SYM, ARD; one observed-state rate category | `supplementary.tex:167`; `R/helpers.R:225–234` |
| Root treatment | `maddfitz` in fitting, equivalent FitzJohn treatment in mapping | `ontophylo_base_analyses.Rmd:149,218–219`; `R/helpers.R:156–197` |
| Model selection | AICc; choose maximum AICc weight, breaking ties in candidate order | `R/helpers.R:239–243` |
| Initial optimizer starts | `nstarts = 0` for exact code replication | No override at `R/helpers.R:218,234`; installed corHMM 2.8 default verified as 0 |
| Bounds and ascertainment | corHMM defaults: lower 1e-9, upper 100, Lewis ascertainment correction FALSE | Live corHMM 2.8 formals; original wrapper leaves these unspecified |
| Character histories | 1,000 maps per final fitted character | `ontophylo_base_analyses.Rmd:110–112`; `supplementary.tex:167` |
| Branch rates | Sum character transition counts per branch and replicate, divided by branch duration | `R/utils-branch-ama.R:60–82` |
| Whole-phenome rates | Sum over disjoint regions, not the mean regional rate | `R/utils-ST.R:1365–1375` |
| Time trajectories | 1,000 time points; calculate each map's trajectory first | `main-NEW-DSP-ST.tex:523–524,615` |
| Mapping intervals | Mean and empirical 2.5th–97.5th percentiles over map trajectories | `R/utils-ST.R:1380–1388` |
| pNHPP visual reconstruction | 100 evenly spaced maps, discretization 500, bandwidth `bw.nrd` | `ontophylo_core_analyses.Rmd:46–69,249–253,278–282`; `supplementary.tex:194–198` |

SYM means **symmetrical**, not asymmetrical. ARD already allows directional
asymmetry. The manuscript says “Akaike Information Criterion”; AICc is the exact
criterion implemented in its empirical code. Undefined AICc must stay undefined,
not silently become AIC. Binary ER and SYM are equivalent; a modern implementation
can avoid fitting that same model twice while recording the equivalence.

A fixed five-restart refit may be used as an explicitly labelled robustness
check for problematic candidates, selected using diagnostics fixed before
looking at downstream correlations. It is not the original empirical setting.
Never refit until a desired rate or correlation is obtained.

## Character preparation and exclusions

The paper removes characters uninformative for its sampled taxa before fitting
(`supplementary.tex:106–108`). It does not treat all-missing or constant observed
characters as known zero-change histories. Spider exclusions must be recorded
using spider character IDs; the Hymenoptera exclusion lists are not transferable.

The paper explicitly models developmental dependencies (`supplementary.tex:112–130`):

- G1: independently modelled characters.
- G2: binary controller plus one dependent character, combined under ED-ql.
- G3: binary controller plus two binary dependents; first combine the dependents
  using a structured independent model, then combine with the controller.
- G4: difficult controllers removed because the resulting models were too large
  or lacked the required implementation.
- G5: dependents released from the removed G4 controllers; only then convert
  inapplicable `-` to unknown `?` and fit independent models.
- G6: a complex hierarchical dependency group removed.

Body-region membership does not supply these dependencies. Applying independent
Mk to all variable spider columns with `-` treated as unknown is a simplified
baseline and must be described as such. It cannot be described as the paper's
complete dependency-aware reconstruction. Savimatrix definitions support further
curation; Silva-Moreira definitions are not currently supplied. Keep the original
scores and all exclusion/recoding decisions. Keep spider sex-specific groups;
the original paper's male-character exclusions were dataset-specific.

Use the supplied body-region memberships as the primary partition until decisions
are explicitly made for CH223, CH224 and CH225. Any corrected-group result should
be recorded separately. Silva-Moreira's behaviour group is functional rather than
strictly anatomical; identify it accordingly.

## Fitting and map quality control

The empirical adult pipeline applies two dataset-relative filters:

1. Define each character's Q rate as `-mean(diag(Q))`. Exclude above 1,000 times
   the median across fitted characters (`ontophylo_base_analyses.Rmd:344–358`).
   Do not copy Hymenoptera's resulting numerical cutoff 0.72.
2. For each remaining character and map, divide total mapped transitions by
   total tree length. Average over maps. Exclude characters exceeding
   **Q3 + 10 × IQR** across character means (`ontophylo_base_analyses.Rmd:377–411`).

The second formula is the actual code. Supplement prose saying “10× the upper
limit” is ambiguous and should not be implemented as `10 * Q3`.

Retain raw estimates, candidate failures, boundary-rate diagnostics, exclusion
reasons, thresholds, and before/after character counts. Do not silently drop
mapping timeouts: the old `R/helpers.R:435–465` did that, but it is an implementation
hazard rather than a scientific requirement. The optional old fitting-QC helper
also retries until rates decrease; do not reproduce that selection behaviour.

## Region correlations

The primary comparison uses branch rates averaged over maps. Apply
`log(rate + 1e-6)`, Z-transform each column, replace values outside each column's
1st–99th percentiles with NA, then calculate pairwise-complete Pearson tests.
Bonferroni-adjust across all unique region pairs. Preserve signed coefficients,
raw p-values and sample sizes, not just a significance-filtered heatmap.

Evidence: `main-NEW-DSP-ST.tex:540`, `pairwise-corr.Rmd:39–41,80–85`,
`R/utils-ST.R:1174–1248`. These ordinary tests do not themselves account for
phylogenetic dependence among branches or mapping uncertainty. Per-map
correlation distributions are a separate uncertainty analysis; their quantiles
must not be confused with a test based on mean rates.

## Neff+ and phenomic coordination Pc

Calculate each region's 95th percentile across branches separately for each map
replicate. The empirical code uses **rate >= q95** for acceleration, whereas
`main-NEW-DSP-ST.tex:557` says “above”. Follow inclusive ties for the empirical-code
baseline and retain a strict `>` sensitivity. Guard all-constant rate vectors;
inclusive ties must not label every zero-rate branch accelerated.

Evidence: `make-Neff-plus.Rmd:94–102`, `make-Pc.Rmd:97–105`,
`R/utils-ST.R:342–363`. Do not pool all maps before calculating thresholds.

At each time slice and for each map, form a binary region-acceleration vector
for each active branch. Let N be all active branches and N+ those with at least
one accelerated region. Let p_i be frequencies of distinct nonzero patterns
among the N+ branches. Then:

`f+ = N+ / N`; `H+ = -sum(p_i * log(p_i))`; `Neff+ = f+ * exp(H+)`.

Set Neff+ = 0 if no nonzero pattern occurs. Pc is the mean across all active
branches of the fraction of regions accelerated on each branch. Calculate
complete per-map trajectories before averaging or taking interval quantiles.
The whole-phenome aggregate must not be added as another region in these vectors.

Evidence: `main-NEW-DSP-ST.tex:567,598–615`; `R/utils-ST.R:551–572`.

## Comparing metrics with the whole phenome

The paper compares Pc with whole-phenome marginal rate using Pearson correlation
on 20-Myr bin means, both directly and after regressing each series against
time. Neff+ versus whole-phenome rate is a requested spider extension. The
paper's bin width was imposed by the external PyRate series, not by OntoPhylo.

Evidence: `main-NEW-DSP-ST.tex:635–639`;
`corr-rates-and-metrics.Rmd:69–146,320–340`.

Do not treat 1,000 interpolated times as independent observations. With crown
heights about 82.19 and 112.90, 20-source-unit bins yield only four and five
complete bins, respectively. Absolute units still require confirmation. Report
low power and any alternate binning as a declared adaptation. Detrending is not
an autocorrelation correction. Ordinary p-values are nominal; empirical map
intervals describe conditional reconstruction uncertainty. Correlations against
whole-phenome rate share underlying character histories and are not independent
evidence of a causal biological mechanism.

## Optional continuous pNHPP stage

`05_pnhpp.R` defines `reconstruct_pnhpp()` for a Roihu collector. It accepts a
tree, named full stochastic-map lists, and a disjoint body-region partition;
it adds the whole phenome and saves each unit separately. It does not run upon
being sourced. Its defaults match the paper: 100 evenly spaced histories,
resolution 500, and `bw.nrd`.

The current package exports the component functions, but `pnhpp_rates()` itself
is only a paper-local wrapper. That wrapper has an accidental global
`stm_amalg` reference (`R/helpers.R:484`); the spider wrapper uses its actual
argument. The paper's patched bandwidth estimator omits terminal paths with at
most three pooled event entries (`R/helpers.R:717–743`); this rule is retained.
Each character's states are represented by single-symbol tokens before stacking
so Hamming distances count character differences rather than digits in labels.

The pNHPP map subsample, encoding table, merged histories, path data, bandwidths,
KDE, profiles, and warnings are retained. The Gamma total-event scaling matches
`ontophylo::posterior_lambda_KDE` (shape 0.01 + summed map counts, rate 0.01 +
number of maps), evaluated from counts directly to avoid constructing huge
transition matrices for composite states. Negative/nonfinite smoothed rates or
an unavailable bandwidth are explicit failures, not silently repaired.

At resolution 500, the current Savimatrix tree has 4,220 discretized edge bins
and Silva-Moreira 6,258. Numeric durations alone for 100 maps across every raw
column would occupy about 856 and 1,222 MiB, respectively, before strings,
metadata, full original maps, Hamming paths and copies. Run units sequentially
and profile on Roihu; 32–64 GiB is a sensible initial allocation, not a measured
peak-memory guarantee. No biological pNHPP analysis was run locally.

A tiny deterministic four-tip validation reached all exported pNHPP components
and verified checkpoint resumption. It also exposed two package hazards that
the wrapper reports explicitly: equal discretized edge-bin counts can cause
PARAMO's internal `mapply` to simplify edge lists into a matrix, and LOESS can
produce negative estimates. The actual spider trees have unequal edge-bin
counts. Continuous pNHPP output therefore needs a separate Roihu screening;
its success is not a prerequisite for the branch-rate, Neff+ or Pc analyses.
The tiny validation also checked a two-character composite with multi-symbol
source state labels, confirmed Hamming strings have one position per character,
and reproduced `posterior_lambda_KDE` statistics from direct transition counts.

## Numerical closure of histories used by pNHPP

The 1 December 2026 Roihu audit found cancellation in phytools 2.5.2's internal
`sch()` function. Its final calculation is `last_wait - sum(durations) + L`.
An exponential waiting time can be very large when the fitted terminal-state
exit rate is near the fitting bound of 1e-9; subtraction loses precision even
though all internal event times are valid. For example, Savimatrix CH088/map_400
had a 4.7382e-7 excess duration on a branch of length 29.296091. Its original
`mapped.edge` agreed exactly with state durations accumulated from the segments.

`08_run_pnhpp.R` verifies the fitted Q through fit-file hashes and mapping
fingerprints, and uses the following conservative forward-error envelope. With
`eps = .Machine$double.eps`, `u = eps/2`, terminal exit rate q, n segments,
preceding-duration sum S, and branch duration L, define
`W = -log(eps)/q`, `m = 2*n + 6`, `gamma = m*u/(1-m*u)`, and
`B = gamma*(2*W + 3*S + 3*L)`. For q=0 use W=L because no exponential is drawn.
The sum/subtraction/addition expressions and their comparison are covered using
magnitudes before cancellation. The allowed discrepancy is the larger of B and
the existing `1e-8*max(1,L)` guard. W is an exponential-tail envelope with
unconditional tail probability eps, not a deterministic bound on the unrecorded
draw; anything beyond the envelope still stops validation.

Accepted working copies use the algebraically equivalent terminal remainder
`L - S`, then rebuild `mapped.edge`. Source state-duration tables must match
exactly in phytools' accumulation order, every segment and the new remainder
must be positive, and state labels, internal durations and transition counts
must remain unchanged. The original maps and checkpoints are immutable. The
correction changes only redundant numerical closure at the known branch end;
primary branch-count analyses are unaffected. Previous failed diagnostics are
preserved under `pnhpp/diagnostics/`.

Both complete selected-history audits passed:

| Audit quantity | Savimatrix | Silva-Moreira |
| --- | ---: | ---: |
| Retained characters / selected histories | 231 / 23,100 | 193 / 19,300 |
| Nonzero terminal adjustments, including machine-epsilon changes | 101,360 | 91,748 |
| Edge histories exceeding the original relative guard | 252 | 366 |
| Maximum absolute duration error before closure | 4.76769e-7 | 9.30064e-7 |
| Maximum error divided by `max(1,L)` before closure | 3.29766e-7 | 4.11546e-7 |
| Maximum error / allowed envelope | 0.00595715 | 0.0116210 |
| Maximum segment or state-table duration residual after closure | 1.42109e-14 | 1.42109e-14 |

The exact records are `terminal-duration-adjustments.csv`,
`terminal-duration-summary.csv`, and `terminal-duration-metadata.rds` in each
dataset's `pnhpp/diagnostics/` directory. They contain input hashes, rate-based
bounds, all nonzero changes and before/after maxima. This numerical validation
does not establish that the subsequent KDE/LOESS reconstruction is valid.

## What the continuous pNHPP intensity measures

The paper merges adjacent composite states before Gamma scaling
(`R/helpers.R:484–509`). Its `posterior_lambda_KDE(stm_merg)` uses
`countSimmap(stm_merg)$N` for each history; the devel implementation is
`R/nhpp_functions.R:752–764`. Accordingly, the spider pNHPP intensity integrates
to `(0.01 + sum(composite transition counts))/(0.01 + 100)`. The spatial and
temporal density shape comes from the paper's Hamming-path KDE and smoothing.

Primary branch rates instead sum original changes across individual characters,
using 1,000 histories. pNHPP uses 100 selected histories at resolution 500;
discretization can combine character changes into one composite transition and
remove short-lived changes. Its composite event count, subsample and smoothing
therefore need not reproduce the primary branch-rate sums. This is the paper's
continuous reconstruction estimand. Neff+, Pc and their reported comparisons
continue to use the original per-character branch-count sums.

## Separately labelled kernel-only adaptation

The original paper-style Roihu runs are retained in `pnhpp/`. Silva-Moreira's
eight units all failed during the extra per-edge LOESS step: edge 12 has duration
0.237823 and only two discretized observations at resolution 500, while
`fANCOVA::loess.as()` explicitly requires at least three. In Savimatrix, the
abdomen LOESS generated eight negative bins (minimum -0.05905598; integrated
negative/positive density mass 1.73085e-5), which the validation correctly
rejected. Savimatrix's other six units, including the whole phenome, completed
successfully. No negative values were clipped and no failed units were removed.

An explicitly separate `smoothing="kernel"` option retains the same selected
histories, PARAMO amalgamation, resolution 500, `bw.nrd` bandwidth rule, Markov
KDE, normalization and Gamma event-count scaling. It omits only the additional
per-edge LOESS operation. This is a declared departure from the paper's final
smoother, applied consistently to both spider datasets. `08_run_pnhpp.R` accepts
`kernel` as its second CLI argument and writes the adaptation, including its
own provenance and numerical audit, to `pnhpp_kernel/`.

Kernel densities and final intensities must be finite and nonnegative. The
normalized kernel must integrate to one, and its scaled intensity must
integrate to the same Gamma mean event count. No clipping, bandwidth tuning,
character exclusions or changes to primary Neff+/Pc analyses accompany this
adaptation. Per-unit pre-smoothing checkpoints retain the raw KDE, reference,
Gamma parameters and sample IDs for inspection without repeating amalgamation.
The original paper method remains the default `smoothing="paper_loess"`.

Exact pre-adaptation 05 and 08 source snapshots and their verified SHA256 values
are retained in `results/reconstruction/provenance/source-snapshots/`, linked to
the original Roihu jobs. Successful original outputs and all failure diagnostics
remain available alongside the consistently labelled kernel reconstruction.

All 15 kernel-only units subsequently passed independent saved-output validation
with `14_validate_pnhpp.R`. History hashes, sample IDs, trees, groups, resolution
and bandwidth rules matched the original paper runs exactly. Kernel integrals
deviated from one by at most 5.55112e-16; exported intensity integrals differed
from their Gamma means by at most 2.27374e-13 on Roihu. Saved profile values
equalled normalized KDE times Gamma mean exactly. For the whole phenome, mean
composite/original-character event counts on the same 100 histories were
1461.25/1861.53 for Savimatrix and 1466.21/1702.92 for Silva-Moreira. These
differences quantify the distinct composite/discretization estimand. The compact
validation tables, artifact hashes and note are in `results/reconstruction/provenance/`.
