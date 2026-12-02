# Spider reconstruction on Roihu

Analyses: reconstruct Savimatrix first, then Silva-Moreira; estimate body-region
and whole-phenome rates, regional correlations, Neff+ and phenomic coordination Pc.

The user explicitly requested that every character be analyzed independently on
1 December 2026. Inapplicable `-` is treated as unknown during fitting; raw cells
remain unchanged. No dependency-based merging or exclusions are performed. This
is the requested adaptation of the Hymenoptera dependency-aware workflow.
See `protocol-inputs.md` for conflicting parent/child codes and sparse sampling,
`protocol-hymenoptera.md` for manuscript/code discrepancies, and
`protocol-metrics.md` for downstream definitions.

## Fixed primary protocol

- ER, SYM and ARD; `maddfitz` root; AICc selection, matching the empirical code.
- `nstarts = 0`, matching the original empirical wrapper's corHMM default.
- Fit every variable character. Record unscored/single-state characters as
  excluded; do not generate zero-change histories for them.
- Record mathematically undefined AICc values as ineligible. Eligible candidate
  failures stop collection until reviewed; no silent model substitution.
- Q outlier threshold: mean Q exit rate greater than 1,000 times the median
  across fitted characters. Mapping outlier threshold: Q3 + 10 IQR of character
  mean mapped changes per total tree length. Retain all exclusion records.
- 1,000 stochastic maps per retained character, matched replicate indices and
  deterministic seeds; save full maps and per-branch transition counts.
- Primary supplied anatomical groups. Reaggregate the same maps with the three
  flagged assignments changed as a sensitivity analysis.
- Region branch rates are summed mapped changes / branch duration. Whole-phenome
  rates sum the disjoint regions; no per-character normalization.
- Primary Neff+/Pc: inclusive region/map-specific q95, constant rate profiles
  unclassified. Also report the literal legacy constant rule and strict-cutoff
  sensitivity. The whole-phenome aggregate is not an extra region in Neff+/Pc.
- Preserve complete trajectories. Follow the paper's branch correlation test
  and 20-source-unit temporal bins, with explicit sample sizes and nominal
  p-value limitations. Absolute dating units are not supplied.

## Compute layout

Roihu working directory: `/scratch/project_2004996/spider-ontophylo`.
Account: `project_2004996`; module: `r-env/461`.
OntoPhylo source: `sergeitarasov/ontophylo` devel commit
`d1e6e05108cc243f0b8d317edc2fc2328fcde9f9`.
Install the exact source into `software/Rlib`; reuse the existing dependency
library read-only. Package versions and Slurm logs are retained.

Stage inputs locally with `Rscript analyses/reconstruction/01_stage_inputs.R savimatrix`.
Submit `slurm/setup.slurm`, then the four-character `slurm/fit.slurm savimatrix pilot`
array. The full fitting run uses 16 batches in `fit-batches.csv`, processed by
`slurm/fit-batch.slurm`; the four valid Savimatrix pilot fits are reused. Silva-Moreira
uses the same 16-batch layout for all 208 variable characters. Collection
(`slurm/collect.slurm <dataset> fits`) creates mapping jobs only after fitting
diagnostics and Q filtering. The mapping jobs are partitioned into 16 batches in
`map-batches.csv` and run by `slurm/map-batch.slurm`. Summarize only complete,
validated map sets with `slurm/collect.slurm <dataset> maps`. This also calculates
the Savimatrix group reassignment sensitivity from the same mappings.

`slurm/pnhpp.slurm <dataset>` runs the continuous-rate visualization from 100
selected histories per retained character. It independently validates the maps
and provenance before calculation. The primary metrics and tests use all 1,000
character-history draws.

The exact paper LOESS step fails on Silva-Moreira branches with only two grid
bins and gives negative densities for Savimatrix abdomen. The original runs and
the six successful Savimatrix units are retained in `pnhpp/`. The separately
labelled adaptation runs with `slurm/pnhpp.slurm <dataset> kernel`, saves to
`pnhpp_kernel/`, and retains PARAMO, resolution 500, the bandwidth rule, Markov
KDE and Gamma scaling while omitting only the secondary LOESS step. No negative
density is clipped. These composite-event intensities differ from primary
individual-character change rates; see `protocol-hymenoptera.md`.

After completion, `slurm/pnhpp-export.slurm <dataset> --kernel` extracts compact
plot data. Download `pnhpp_kernel/plot-data/`, then run
`Rscript analyses/reconstruction/11_plot_pnhpp.R <dataset> --kernel` locally.
The original successful Savimatrix units can be exported and plotted separately
with `--allow-partial` instead of `--kernel`.

For local figures after downloading compact outputs, run `09_plot_branch_trees.R`
and `06_plot_report.R` with the dataset argument. A second argument can specify
`results/reconstruction/savimatrix_group_sensitivity`. Reports and plots do not
refit models or resimulate histories. See `results/reconstruction/provenance/jobs.csv`
for the actual Slurm jobs, including diagnostic failures and the cancelled
Q-excluded pilot.

`12_validate_nested_fits.R` defines the frozen five-restart validation for all
nine characters with a nested-model likelihood violation greater than 1e-6.
Its separate outputs in `results/validation/nested-five-starts/` preserve the
primary analysis. All nine selected models were unchanged; two unselected ARD
candidates retain nesting violations. Selected mean-Q rates differed by at most
0.029%. This checks stability, without establishing global likelihood optima.

`13_make_overview.R` generates the combined results report from completed local
summaries. The input staging script preserves existing matching snapshots and
refuses to overwrite a scientifically different staged analysis.

`14_validate_pnhpp.R` independently verifies all 15 kernel reconstructions from
saved artifacts: history identity, finite nonnegative densities, normalization,
Gamma scaling and integrated intensity. It also distinguishes composite events
from summed original character changes on the same histories. Results are in
`results/reconstruction/provenance/pnhpp-kernel-independent-validation.md` and
the accompanying CSVs. This validation performs no new fitting or mapping.

Full maps and computation checkpoints stay on Roihu. Local copies contain code,
provenance, compact summaries and final figures. No Hymenoptera source is edited.

## Report refinement, 2 December 2026

`15_character_diagnostics.R extract <dataset>` reads the original saved branch
counts on Roihu, verifies their collection fingerprints, and records rates for
all mapped characters, including those subsequently excluded. Its `render`
mode produces rate-distribution figures and a searchable table for every
supplied character. Unmapped statistics remain undefined. Optimization warnings
are distinguished from the two explicit high-rate exclusion rules.

`16_plot_accelerated_branches.R <dataset>` verifies classifications against the
saved primary and strict regime arrays, then plots regional acceleration
frequencies across 1,000 maps and the preselected map 10. Separate whole-phenome
reference trees use the same cutoff definition but never add a dimension to
Neff+ or Pc. Numeric per-unit cutoffs and per-branch frequencies accompany the
plots. The main and sensitivity reports color only Bonferroni-significant
regional correlations, retaining all other coefficients as neutral numbers.

`17_refine_pnhpp.R` implements the fixed resolution/pseudodata pilot and the
subsequent refinement. The pilot crosses resolution 500/4000 with reflected
pseudodata off/on on the two known failing groups. Production uses resolution
4000 and reflected pseudodata, with the same 100 selected histories and exact
package LOESS. `prepare` writes a verified immutable history cache; `unit`
processes one group; `collect` validates all units. The cache and composite
checkpoints remain on Roihu. Original reconstruction directories are preserved.
See `pnhpp-refinement-protocol.md` for the paper and tutorial references, exact
boundary treatment, screening results and Slurm jobs. Every unit's validity,
event-count retention and residual node differences are reported explicitly.

`19_plot_refined_pnhpp.R` renders the compact refined results. The new figures
appear before the archived resolution-500 comparisons in each primary report.
Neither the refinement nor the report updates refit Mk models, resample
histories or change the primary Neff+/Pc and correlation calculations.

`20_make_share_pdf.py` builds the expanded PDF from these saved results. It
uses a Python environment containing ReportLab, pypdf and Pillow. The PDF
includes the whole-phenome and phenomic-unit branch trees, marginal rate
trajectories and mapping intervals, Neff+/Pc trajectories, correlation figures
and tables, cutoff/grouping sensitivities, detailed acceleration trees and
the refined pNHPP reconstructions. Existing vector figure pages retain their
readable dimensions. Contents, bookmarks and source checksums identify the
included results. The earlier 11-page reading copy is archived separately.
`report-summary-contents.csv` maps every included source page to its final PDF
page; the source-checksum manifest includes both input and output fingerprints.

After rendering the individual reports, `13_make_overview.R` rebuilds the
combined report. `python3 analyses/reconstruction/18_package_report.py` packages
the overview, linked reports, figures, tables and methods for offline sharing.
It checks every internal HTML link and ZIP integrity, excludes full R archives,
and writes the ZIP under `results/sharing/`. Extract it and open `index.html`.
Packaging does not send the report to anyone.
