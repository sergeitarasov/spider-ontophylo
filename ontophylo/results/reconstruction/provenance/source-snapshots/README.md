# Original paper-style pNHPP source snapshots

These are the exact sources used by Roihu jobs 3621715 (Savimatrix) and
3621716 (Silva-Moreira), before the separately labelled kernel-only adaptation.
They preserve the original method's provenance and are not another runnable
analysis directory. The active scripts remain in `analyses/reconstruction/`.

The 05 snapshot was retrieved directly from Roihu on 1 December 2026. The 08
snapshot was copied before its CLI was extended. Both file SHA256 values were
verified against the Roihu source files before the next upload:

| File | SHA256 |
| --- | --- |
| `05_pnhpp-paper-loess-before-kernel.R` | `3c58e0aa4eeeac352414a2ee700226dcb8334a5cc8e4b099f3d4dd00872f3c6a` |
| `08_run_pnhpp-paper-loess-before-kernel.R` | `ad9a124ad1e588fd614c54963e15104b51d57b7fb41fd326067db28bcc422e00` |

Original outputs and failures stay in each dataset's `pnhpp/`; the adaptation
writes to `pnhpp_kernel/`. The source text retains the validated duration-closure
audit and the paper's unchanged bandwidth, discretization, LOESS and Gamma
scaling. Later additions to diagnostics can change function-body fingerprints
without changing the original algorithm; these snapshots retain the executed
versions exactly.
