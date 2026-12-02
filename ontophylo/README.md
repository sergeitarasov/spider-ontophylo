# Spider OntoPhylo analyses

Open `ontophylo.Rproj`. All analysis work lives in this directory. The accepted
delivery contains two separate datasets:

| Dataset | Taxa in matrix and tree | Characters |
| --- | ---: | ---: |
| Savimatrix | 40 | 266 |
| Silva-Moreira | 28 | 256 |

The current [reconstruction workflow](analyses/reconstruction/README.md) runs on
Roihu, starting with Savimatrix. It fits ER, SYM and ARD with FitzJohn root
treatment and reconstructs body regions, the whole phenome, Neff+ and Pc. The
user requested independent treatment of every character; `-` is treated as
unknown for this analysis.

The [combined results report](results/reconstruction/report.html) links the
reconstructed trees, rates, Neff+, Pc and correlation tests for both datasets.
The primary analyses retain 231 Savimatrix and 193 Silva-Moreira characters
after the recorded exclusions. Savimatrix also includes cutoff and anatomical
grouping sensitivities. Full stochastic histories remain on Roihu; compact
results and figures are available here.

The 2 December report update adds all-character rate statistics, distribution
plots, significant-only correlation colours, and accelerated-branch trees.
All 15 continuous reconstructions now pass the package LOESS checks at resolution
4000 with reflected pseudodata. The original resolution-500 comparisons and
remaining numerical warnings are retained. The [expanded PDF report](results/reconstruction/report-summary.pdf)
includes the phenomic-unit and whole-phenome branch rates, marginal trajectories,
Neff+, Pc, correlations, sensitivity analyses and reconstruction diagnostics;
the [offline sharing ZIP](results/sharing/spider-ontophylo-report-2026-12-02.zip)
contains the reports, figures and tables. Extract the ZIP and open `index.html`.

## Run

In a fresh R session, install the project-local OntoPhylo build once:

```r
source("scripts/00_setup.R")
```

The setup uses [sergeitarasov/ontophylo, devel](https://github.com/sergeitarasov/ontophylo/tree/devel),
pinned to commit `d1e6e05108cc243f0b8d317edc2fc2328fcde9f9` (remote head verified on
1 December 2026). It checks that the source checkout is clean and at that commit,
installs into ignored `.Rlibrary/`, and verifies `fit_models`, `paramo_stm`,
`read_stm` and `branch_rates`. Global R packages are unchanged. The version number
is 0.3.0; the commit identifies this development build more precisely.

The default source is the sibling `GitHub/ontophylo` checkout. On another machine,
clone the repository and check out the pinned commit, then set its location:

```r
Sys.setenv(ONTOPHYLO_SOURCE = "/path/to/ontophylo")
source("scripts/00_setup.R")
```

Dependencies must already be installed; setup names any missing packages.
Recorded versions and source-file hashes are in `results/environment/`.
Restart R after switching from a previously loaded global OntoPhylo version.

Prepare the datasets and plot their trees:

```r
source("run_prepare.R")
```

This command runs without any previous reports or audit objects. From the
repository root, the equivalent command is `Rscript ontophylo/run_prepare.R`.

When ready for a small technical pilot:

```r
source("scripts/03_run_pilot.R")
```

The pilot fits ER and generates ten stochastic maps for one gap-free binary
character per dataset: Savimatrix CH001 and Silva-Moreira CH002. Settings are
explicit at the top of the script. It retains full maps and branch counts,
records failures, and supports checkpoint resumption. Use a new `run_name` when
changing settings. This trial checks computation; it does not establish the
final character selection, dependencies or model adequacy. No full analysis is
started by setup or preparation.

## Files

```text
ontophylo/
  ontophylo.Rproj
  run_prepare.R
  data/
    raw/                 accepted matrices, standalone trees, character groups
    metadata/            group assignments requiring review
    processed/           regenerated tree–matrix objects
  scripts/               setup, preparation, plotting, pilot
  analyses/
    reconstruction/      independent Mk fits, maps, rates, Neff+, Pc and Slurm jobs
  results/
    environment/         package versions and source provenance
    input-checks/        current checks and tree figures
    pilot/               created when a pilot runs; ignored by Git
    reconstruction/      per-dataset reports, figures, tables and provenance
    sharing/             portable report ZIP and checksum
```

The superseded input audits, candidate taxon crosswalk and their scripts have
been removed. Current preparation has no dependency on earlier deliveries.

## Prepared inputs

The raw files are unchanged. Preparation reads the character matrices and the
**standalone** `savimatrix_trimmed_tree.tre` and `SilvaMoreira_trimmed_tree.tre`.
The Savimatrix NEXUS contains an obsolete embedded tree; it is deliberately not
imported as the analysis tree.

`data/processed/savimatrix.rds` and `silva_moreira.rds` each contain:

- `tree`: the tree for the pipeline;
- `tree_original`: the unmodified standalone source tree;
- `data`: all character columns, with matrix rows in tree-tip order;
- `characters`: IDs, supplied groups, available definitions, state counts and
  preparation flags;
- `input_manifest`: source checksums, checked again before the pilot.

Missing `?` and inapplicable `-` remain distinct. Alphabetic states retain their
source case. No character is removed, merged, or recoded during preparation.

Savimatrix requires a tiny rounding correction for downstream functions that
use the default ultrametricity test. Preparation extends terminal branches to
the deepest tip, by at most **0.000002 source time units**; internal branches
and topology are unchanged. Silva-Moreira needs no adjustment. The script
refuses larger discrepancies. Every tip adjustment is recorded in
[tip-rounding-adjustments.csv](results/input-checks/tip-rounding-adjustments.csv).
Absolute time units still need confirmation before using Ma labels.

See [summary.csv](results/input-checks/summary.csv) and
[characters.csv](results/input-checks/characters.csv) for current checks.
Tree plots: [Savimatrix](results/input-checks/figures/savimatrix_paired_tree.pdf)
and [Silva-Moreira](results/input-checks/figures/silva_moreira_paired_tree.pdf).

## Character interpretation

The supplied group ranges cover every character. `DataS1` is treated as
Savimatrix, matching its 266 columns. Three assignments remain pending in
[group_review.csv](data/metadata/group_review.csv): CH223 and CH224 are suggested
for abdomen, and CH225 for legs. Supplied groups remain in use until a row's
`decision` is changed to `approved`; then rerun preparation.

Silva-Moreira character definitions are still unavailable. This limits character
interpretation; the requested independent-character analysis proceeds without
dependency-based merging or exclusions. Dependency-aware models would require
separate annotation work.
Savimatrix has one unscored and 17 single-state characters; Silva-Moreira has four
unscored and 44 single-state characters. These remain in the prepared objects
with flags. The full workflow compares ER, SYM and ARD using AICc and records
models for which AICc is mathematically undefined as ineligible. Every exclusion
and the two rate-QC filters are recorded in the reconstruction outputs.

The requested independent-character analyses proceed with the supplied groups.
Savimatrix additionally has a labelled group-reassignment sensitivity; it uses
the same character histories and leaves the primary supplied assignments intact.
