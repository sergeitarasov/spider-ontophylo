# pNHPP boundary and resolution audit

This refinement is separate from the original Hymenoptera-matched reconstruction
and the kernel-only rescue. It changes neither fitted Mk models nor original
stochastic histories. The same 100 original map IDs (`10,20,...,1000`) are used.

## Primary sources and exact settings

The requested [Porto et al. paper](https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/2041-210X.14283),
section 2.1.2, describes rate variation within and between branches and assumes
a smooth rate function. It uses a Markov kernel applied to stochastic-map
events. A plotted jump is therefore not, by itself, evidence of an instantaneous
biological rate shift.

The authors' actual [PARAMO tutorial](https://github.com/diegosasso/ontophylo_tutorials/blob/main/ontophylo_tutorial2_paramo.Rmd)
sets `res=500` at line 53. Their [pNHPP tutorial](https://github.com/diegosasso/ontophylo_tutorials/blob/main/ontophylo_tutorial3_app1_nhpp_rates.Rmd)
calls `make_data_NHPP_KDE_Markov_kernel()` with its default pseudodata setting
(lines 110–120), averages terminal-path `bw.nrd` bandwidths, and applies
`loess_smoothing_KDE()` followed by normalization (lines 186–198).
The explicit second reflection line is commented out because reflection is
already the function's default. Resolution 4000 is shown repeatedly in the
pinned package's API examples; it is not the resolution used by Tutorial 2.

The package source is pinned to devel commit
`d1e6e05108cc243f0b8d317edc2fc2328fcde9f9`. The relevant
[source file](https://github.com/sergeitarasov/ontophylo/blob/d1e6e05108cc243f0b8d317edc2fc2328fcde9f9/R/nhpp_functions.R)
contains these mechanisms:

* Lines 241–254: `add.psd=TRUE` replaces every edge's root-to-edge event vector
  by its reflection plus the original events, `c(-x,x)`.
* Lines 274–280: time-zero entries are removed from event data.
* Lines 487–535: densities are evaluated at the right endpoints of grid bins.
* Lines 544–550: each event contributes a truncated normal kernel supported
  only at times at or after that event.
* Lines 587–620: each edge is independently smoothed using degree-one LOESS,
  GCV-selected span, and `surface='direct'`.
* Lines 1085–1150: the plotted `joint` segments connect the final parent bin
  with the first child bin; these endpoints occur at different times.

The authors' two Rmd files were retrieved on 2026-12-02 and saved unchanged
under `results/reconstruction/provenance/source-snapshots/`. Their SHA256 values
are recorded alongside this audit's launch evidence. No upstream repository
was edited. The only change to the shared loader was permitting a new output
directory named `pnhpp_refinement`; its prior source is preserved as
`08_run_pnhpp-before-refinement.R`, SHA256
`7d717a3d8867d17160b44847c4ab69f887b7f410aac3c30b5b26bfe4e45bd074`.

Tutorial 2 SHA256:
`5386a24d057921671bd6f20e0b67bf11608f0425a85afd25552f2751eed8cf15`.
Tutorial 3 SHA256:
`8e4318c381d907cc1e1b7069653f290a0280b1002e0b53d3b76385a43d79f3a2`.

## Why the earlier root was zero and why curves can jump

With no reflected events, all retained event times are positive and every
Markov kernel is zero at time zero. Thus the exact root density is forced to
zero regardless of the character's ancestral evolutionary rate. This is a
boundary effect of the reconstruction, not an estimated absence of evolution.
The documented reflection provides negative event times whose kernels reach
the root. These pseudodata change density estimation and its selected
bandwidth; they are never added to the Gamma event-count total.

Coarse discretization can combine multiple original events into one composite
transition and can leave too few evaluation points on short edges. At
resolution 500, the shortest Silva edge has two bins, so the package LOESS
cannot fit it. The shortest Savi edge has three bins; the original abdomen
LOESS produced eight negative values, minimum -0.0590559782 and integrated
negative/positive mass ratio 1.73084727e-5. A higher resolution addresses the
grid limitation but cannot guarantee positivity for unconstrained LOESS.

Three distinct differences must be measured: the exact raw-kernel limits at
a node; changes from the node to the first child grid point; and differences
introduced by independent per-edge smoothing. The package's plotting connector
does not estimate a transition between these values. Global density
normalization multiplies all edge values by the same positive constant; it
cannot create an isolated node jump. Path-specific reflected events can affect
child and parent boundary estimates differently, so reflection is not assumed
to guarantee node continuity.

There is an additional discretization mechanism in
`R/paramo_functions.R:162–180`: each entire bin receives the state at its right
endpoint. A transition inside the first bin of a child edge can consequently
be represented as a difference from the parent's ending state at the node.
The path constructor (`R/nhpp_functions.R:106–153`) then treats that difference
as a time-localized event. A one-sided kernel has a finite jump at an event,
so small exact node discrepancies can remain even before plotting or LOESS.
Finer bins reduce this timing displacement; they do not justify identifying
the remaining value jump as instantaneous biological evolution.

## Fixed screening and numerical acceptance

`17_refine_pnhpp.R` runs a prespecified 2 by 2 comparison: resolution 500 or
4000, crossed with reflected pseudodata off or on. The screening units are
Savi abdomen and Silva female palp, chosen because they expose the two known
LOESS failures. Resolution-specific amalgamations are checkpointed once and
shared between pseudodata settings. Exact package LOESS is attempted in every
case. Its values are retained even if invalid; no clipping or hand-tuned span
is used. A valid normalized kernel remains available separately when LOESS
fails. No fit or stochastic map is resampled.

All curves must be finite and nonnegative. Every normalized density must
integrate to one against the actual bin durations; the resulting intensity
must integrate to the saved Gamma posterior mean. Counts are recomputed from
composite histories at each resolution. The baseline uses 100 selected
histories, Gamma shape `0.01+sum(composite_counts)`, and rate `0.01+100`.
The number of composite events is compared with the sum of original character
events for exactly those histories. Finer grids can change composite counts
and therefore total intensity; this is reported, not normalized away.

The output contains exact kernel densities at both endpoints of every edge,
the sampled first/last-bin densities, root values on both root edges, exact
kernel node jumps, plotted first-bin joins, density negativity diagnostics,
and count retention. Actual root endpoint values are evaluated directly from
the same kernel; no zero-valued root point is added for display.

Pilot jobs: Savi `3635955`; Silva `3635956`. Each requests one CPU, 64 GB, and
12 hours on Roihu. Logs are `logs/spider-refine-pnhpp-<job>.out/.err`.
The launcher's full mode is available but its use follows evaluation of the
fixed screening results.

## Screening outcome and production launch

Both pilot jobs completed: Savi in 5 minutes 41 seconds (peak 2,043,028 KB),
Silva in 4 minutes 43 seconds (peak 2,171,356 KB). The resolution-500,
no-pseudodata reconstructed kernel arrays, selected bandwidth, and all 100
composite event counts were **identical** to the earlier saved kernel baseline.
Thus the new driver reproduced the original estimator before testing changes.

| Pilot | Minimum bins, 500 → 4000 | Retained fraction of original events, 500 → 4000 | Root kernel values, 4000 + reflection | Largest sampled kernel join, baseline → refinement |
|---|---:|---:|---:|---:|
| Savi abdomen | 3 → 17 | 0.993988 → 0.998998 | 0.007731, 0.022885 | 0.009454 → 0.000280 |
| Silva female palp | 2 → 9 | 0.986439 → 0.997194 | 0.013489, 0.047029 | 0.035675 → 0.002328 |

Both resolution-4000/reflection-TRUE reconstructions had zero negative and
zero nonfinite raw-kernel and LOESS bins (33,335 and 49,797 bins respectively).
Normalized kernel integrals were one and selected LOESS intensity integrals
matched their Gamma means (9.969103 and 42.645835). The largest sampled LOESS
joins were 0.000619 and 0.002180. Exact raw-kernel node discrepancies remained
0.000316 and 0.002347, respectively, and are explicitly retained in diagnostics.
These are not forced to disappear by modifying the inferred curves.

Higher resolution without reflection still produced negative LOESS values in
both pilots. Reflection at resolution 500 fixed Savi's negative values but
could not fix Silva's two-point short edge. The combined setting therefore
addresses both observed failure mechanisms. GCV/pseudoinverse warnings remain
in some edge fits even when the predicted curves pass all density checks;
they are saved rather than equated with proof of numerical robustness.

Production uses resolution 4000, reflection TRUE, the same bandwidth selector,
and the exact package LOESS. No span selection was manually altered. If an
individual unit's unconstrained LOESS is invalid, its full failed predictions
and diagnostics are retained and its valid raw kernel is explicitly marked as
the available fallback; it is not mislabelled as successful LOESS.

To run independently with bounded concurrency, `17_refine_pnhpp.R` now supports
`prepare`, `unit`, and `collect` modes. Preparation checks every selected-map
hash against the completed baseline and stores an immutable hashed selection
cache on Roihu. Each unit revalidates current input metadata and its relevant
fitted-model, mapping-job, and mapping-chunk file hashes, then checks the
selected histories against the cache manifest. Every unit writes distinct
files. The collector alone creates `full-manifest.csv` after checking all
unit histories, fingerprints, density integrals, and Gamma scaling.

Production jobs: Savi preparation `3636212`, array `3636213` (tasks 1–7),
collection `3636214`; Silva preparation `3636215`, array `3636216` (tasks 1–8),
collection `3636217`. Each array is capped at four concurrent tasks and begins
with the whole phenome. Unit resources are one CPU, 64 GB, 12 hours. Preparation
uses one CPU, 64 GB, one hour; collection uses one CPU, 8 GB, 20 minutes.
All original reconstruction directories remain unchanged.

A read-only independent review identified that the first collector version
only recomputed each result's self-declared fingerprint. Before either final
collector started, the collector was strengthened to compare against the
expected current estimator settings and the independently verified composite
cache settings, input tree, function hashes, reference grid, event counts, and
Gamma summary. Original production source bytes were archived before this
collector-only change. Assertions confirmed that composite reconstruction,
KDE/LOESS estimation, and endpoint diagnostic function bodies were unchanged.
An artifact-based test accepted the actual pilot and rejected deliberately
altered but self-consistently rehashed estimator and composite settings. Final
manifest rows include `expected_settings_match`, the composite SHA256, and
the collector function hash.

## Completed reconstructions and direct abruptness comparison

All 15 units completed with valid exact package LOESS; none needed the
kernel-only fallback. Every LOESS bin was finite and nonnegative. Every
normalized kernel integrated to one, and the largest discrepancy between a
saved intensity integral and its Gamma mean was `2.27373675443232e-13`.
The original selected-map hashes matched for all 231 Savi and 193 Silva
characters. Local downloaded unit hashes also matched the validated manifests.

The whole-phenome tasks took 14:01 (Savi, peak 25,468,664 KB) and 11:02
(Silva, peak 24,813,276 KB). Final collectors `3636214` and `3636217` completed
successfully. The additional saved-profile comparison for Silva ran directly
on Roihu after its collector had completed, with no new inference or Slurm job.

The following comparisons concern the largest absolute difference from a
parent's last sampled value to a child's first sampled value. Values in
parentheses divide that difference by the maximum rate in the same unit and
method; this separates abruptness from changes in total event-count scaling.

| Whole phenome | Original resolution 500, no reflection | Resolution 4000, reflection |
|---|---:|---:|
| Savi, kernel | 0.300870 (8.027%) | 0.032908 (0.712%) |
| Savi, LOESS | 3.132347 (83.364%) | 0.032055 (0.693%) |
| Silva, kernel | 0.118358 (7.284%) | 0.008502 (0.470%) |
| Silva, LOESS | Unavailable: original fitting failed | 0.009079 |

All six Savi units with valid original LOESS show smaller sampled joins after
refinement. Kernel joins decrease in 14 of 15 units. The exception is Silva
behaviour: its largest kernel join increases from 0.002151 to 0.003046, or
4.571% to 8.693% of its maximum rate. The refinement therefore does not justify
a claim that all between-edge contrasts disappear. The full before/after
table retains this exception and keeps kernel and LOESS estimates separate.

Whole-phenome composite event counts per selected history increase from
1461.25 to 1803.38 in Savi and from 1466.21 to 1670.71 in Silva. Compared with
the corresponding sums of original character events (1861.53 and 1702.92),
event retention rises from 78.497% to 96.876% and from 86.100% to 98.109%.
This is the effect of finer discretization on the composite-event estimand;
reflected pseudodata are not counted as additional evolutionary events.

Exact whole-phenome kernel densities at the two root edges are 2.318874 and
2.534525 for Savi, and 0.956022 and 1.605406 for Silva, in events per source
tree time unit. These are path-specific boundary-corrected kernel values,
not an imposed shared ancestral rate and not LOESS extrapolations. The saved
LOESS curves have positive first-bin values on all root edges. All 15 units
retain at least one GCV or near-singularity warning from individual edge fits;
passing positivity and integral checks does not make those warnings disappear.

Each dataset contains `full-manifest.csv`, `join-comparison.csv`, and detailed
per-edge `join-comparison-edges.csv` under `pnhpp_refinement/`. The `compare`
mode of `17_refine_pnhpp.R` regenerates the comparisons solely from saved
profiles, checking their export hashes and matching selected histories.
The combined 15-unit validation and 30-row method comparison are also saved
under `results/reconstruction/provenance/pnhpp-refinement-validation.csv`
and `pnhpp-refinement-join-comparison.csv`. Comparisons include source result
hashes, absolute joins, joins divided by maximum rate, composite counts, and
Gamma scales. Original figures and reconstruction files remain available.
