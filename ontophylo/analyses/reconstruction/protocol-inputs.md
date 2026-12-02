# Spider reconstruction input audit

Audit date: 1 December 2026. This note uses the current accepted raw inputs and
prepared RDS objects. No character cells, group assignments, or source files were
changed. The earlier acceptance established tree–matrix matching; it did not
validate character applicability or dependency semantics.

## Computational readiness

Savimatrix has 40 taxa and 266 characters, paired with a 40-tip standalone tree.
Silva-Moreira has 28 taxa and 256 characters, paired with a 28-tip standalone tree.
Prepared matrices have exactly the corresponding tip order. Both prepared trees
are rooted, binary, positive, and pass default `ape::is.ultrametric`. Savimatrix's
recorded terminal-edge rounding correction is at most 0.000002 source units;
original trees remain in each RDS. Use the standalone-tree-derived objects,
never the legacy tree embedded in the Savimatrix NEXUS.

The absolute time unit has not been supplied. Computation can use the provided
scale; plots and rates must remain in source units until calibration units are
confirmed.

## Supplied groups and current state counts

Ranges from `data/raw/Character_groups.txt` cover all columns exactly once.
`DataS1` is the supplied heading interpreted as Savimatrix. Counts below retain
the supplied groups and exclude `?` and `-` when counting observed states.

| Dataset | Group | Characters | No scored state | One observed state | Variable | Variable without gaps | Variable with gaps |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Savimatrix | Male palp (1–170) | 170 | 1 | 11 | 158 | 68 | 90 |
| Savimatrix | Female genitalia (171–192) | 22 | 0 | 2 | 20 | 10 | 10 |
| Savimatrix | Prosoma (193–232) | 40 | 0 | 3 | 37 | 35 | 2 |
| Savimatrix | Female palp (233–243) | 11 | 0 | 1 | 10 | 10 | 0 |
| Savimatrix | Legs (244–261) | 18 | 0 | 0 | 18 | 18 | 0 |
| Savimatrix | Abdomen (262–266) | 5 | 0 | 0 | 5 | 5 | 0 |
| Silva-Moreira | Male palp (1–127) | 127 | 1 | 17 | 109 | 66 | 43 |
| Silva-Moreira | Female genitalia (128–158) | 31 | 1 | 5 | 25 | 19 | 6 |
| Silva-Moreira | Prosoma (159–188, 196–199) | 34 | 0 | 6 | 28 | 25 | 3 |
| Silva-Moreira | Female palp (189–195) | 7 | 0 | 1 | 6 | 6 | 0 |
| Silva-Moreira | Legs (200–226) | 27 | 0 | 6 | 21 | 20 | 1 |
| Silva-Moreira | Abdomen (227–250) | 24 | 2 | 8 | 14 | 13 | 1 |
| Silva-Moreira | Behaviour (251–256) | 6 | 0 | 1 | 5 | 5 | 0 |

Totals: Savimatrix 248 variable, 17 one-state, one unscored (CH156), 16.1560%
`-`, 4.0508% `?`; Silva-Moreira 208 variable, 44 one-state, four unscored
(CH016, CH148, CH234, CH237), 11.9280% `-`, 4.8410% `?`.

The three existing group proposals remain pending: Savimatrix CH223 booklung
covers and CH224 abdominal scutum from prosoma to abdomen, and CH225 tibia I
bristles from prosoma to legs. Recommended primary aggregation: supplied groups.
A separate aggregation sensitivity can move these three characters without
refitting the character models. CH224 has one observed state and contributes no
estimated map under a variable-character analysis. Do not silently overwrite the
raw grouping document.

## AICc and large state spaces

For the installed devel implementation, `AICc` uses the full tree tip count and
is eligible only if `n - k - 1 > 0`, where `k` is the number of free rate
parameters (`R/fit_models.R:331–341`). This convention does not reduce `n` for
unknown tips, and should be stated with the high missingness noted below.

| Dataset | Character | Observed states | Scored taxa | SYM rates | ARD rates | Undefined AICc candidates |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Savimatrix | CH085 iSTA form | 11 | 25 | 55 | 110 | SYM, ARD |
| Savimatrix | CH089 dSTA form | 12 | 38 | 66 | 132 | SYM, ARD |
| Savimatrix | CH133 ventral radical process form | 9 | 27 | 36 | 72 | ARD |
| Silva-Moreira | CH059, definition absent | 7 | 27 | 21 | 42 | ARD |
| Silva-Moreira | CH156, definition absent | 6 | 28 | 15 | 30 | ARD |

Retain the requested ER/SYM/ARD candidate record, including failed fits and
undefined AICc. Do not select an undefined/negative-denominator AICc or silently
switch those characters to AIC. Binary ER and SYM are equivalent; the current
package avoids duplicate optimization and records that equivalence. Constant
and entirely unscored characters cannot support the requested empirical-state
Mk fitting and should be explicitly listed as not fitted, not assigned
zero-change histories.

## Applicability and candidate dependency blocks

The Hymenoptera code manually classifies dependencies, combines selected
controlling/dependent characters, and removes or releases others before fitting:
`ontophylo_base_analyses.Rmd:50–101`. Its ordinary-character recoder then treats
`-` as unknown (`R/helpers.R:26–48`). This is not a general justification for
classifying all spider characters as independent. Silva-Moreira has no supplied
character definitions, so biological dependencies cannot be reconstructed from
its state matrix alone.

For Savimatrix, the following are **candidate** controlling/dependent relations
inferred from labels and applicability patterns, not a complete or approved
annotation. Except where identified below, the representative child tested had
no scored cell under a parent coded absent and no gap under a parent coded
present (known parent states only).

| Candidate parent | Candidate children | Basis / complication |
| --- | --- | --- |
| CH001 macroseta presence | CH002 strength | State-label/applicability conflict described below |
| CH008 prolateral sclerotised band | CH009–010 width/expansion | Two parent-absent taxa match the child gaps |
| CH007 pTA | CH012–024 pTA attributes | Five parent-absent taxa; representative CH014 gaps match |
| CH028 rTA | CH031–033 rTA attributes | Dicymbium exception below |
| CH036 thickenings/lobes/sacs | CH037–043 | Several components and subordinate CH038→CH039–040; complex block |
| CH047 ventral process | CH048 form | 36 absent/gap taxa |
| CH049 thin protuberance | CH050 dimension | 19 absent/gap taxa |
| CH063 paracymbium ventral process | CH064 form | Label-supported pair; not fully checked here |
| CH072 protegulum | CH073–074 | 13 absent/gap taxa for CH073 |
| CH075 tegular sac | CH076 length | 35 absent/gap taxa |
| CH078 mSTA | CH079–080 | Three absent/gap taxa for CH079 |
| CH082 oSTA | CH083 tip shape | 23 absent/gap taxa |
| CH084 iSTA | CH085–087 | 14 absent/gap taxa; CH085 is high-dimensional |
| CH089 dSTA form | CH090–092 form-specific attributes | Nonbinary controller; not a simple presence/absence pair |
| CH108 curved embolus | CH109 form | 32 absent/gap taxa |
| CH110 lamella-like embolus | CH111–113 | Nested/conformation-specific applicability requires review |
| CH115 transparent outgrowth | CH116 length | 37 absent/gap taxa |
| CH120 velum | CH121 extension | 27 absent/gap taxa |
| CH128 ventral radical process | CH129–136 | 13 absent/gap taxa; CH133 high-dimensional |
| CH137 dorsal radical process | CH138–149 | 26 absent/gap taxa for CH138; nested CH141/145/148 conditions |
| CH150 central radical process | CH151–152 | 36 absent/gap taxa for CH151 |
| CH155 prolateral radical process | CH156 form | 39 absent/gap taxa, other tip unknown; child unscored |
| CH158 radical tail piece | CH159–169 | Mixed broad and conditional attributes; representative CH159 matches two absences |
| CH176 bisected epigyne | CH177–185, CH187–188 | Nested/partial applicability patterns require review |
| CH202 PME lobe | CH203 form | 19 absent/gap taxa |
| CH212 dark spot/stripe | CH213 pores | Hemistajus exception below |

Presence/absence must follow the actual labelled state order, not an assumption
that every `0` means absence. For example CH001 explicitly has `0=present,
1=absent`, while most listed controllers use the opposite ordering.

## Exact cells requiring biological clarification

These are potential inconsistencies **conditional on the parent/child relation
suggested by the supplied labels**. They are not corrected here.

### CH001 and CH002

Raw NEXUS lines 19–20 label CH001 as macroseta `present absent`, and CH002 as its
strength `_weak_to_moderate very_strong`. The full contingency is:

| CH001 | CH002 `-` | CH002 `?` | CH002 `0` | CH002 `1` |
| --- | ---: | ---: | ---: | ---: |
| `?` | 0 | 1 | 0 | 0 |
| `0` (labelled present) | 21 | 0 | 2 | 0 |
| `1` (labelled absent) | 1 | 0 | 14 | 1 |

The 15 scored-strength cells under CH001=`1` are:

| Taxon | CH001 | CH002 |
| --- | --- | --- |
| ASP230054_Araeoncus_victorianyanzae | 1 | 0 |
| ASP230017_Diplocephalus_permixtus | 1 | 0 |
| ASP230003_Diplocephalus_cristatus | 1 | 0 |
| ASP230006_Diplocephalus_alpinus | 1 | 0 |
| ASP230005_Savignia_frontata | 1 | 0 |
| ASP230049_Savignia_birostra | 1 | 0 |
| Savignia_mirabilis | 1 | 0 |
| Chocorua_picina | 1 | 0 |
| Chocorua_subrostrata | 1 | 0 |
| L4032_Janetschekia_monodon | 1 | 0 |
| ASP230009_Entelecara_erythropus | 1 | 0 |
| Entelecara_acuminata | 1 | 0 |
| BSUIO520_Hilaira_excisa | 1 | 0 |
| Tenuiphantes_tenuis_DRR297458 | 1 | 1 |
| Linyphia_triangularis_SRR12432497 | 1 | 0 |

A state-label reversal would explain most, but not all, applicability: both
ASP230016_Diplocephalus_guidoi and Hemistajus_barbiger are `CH001=0, CH002=0`;
Mesogeocephalus_graecus is `CH001=1, CH002=-`. Thus do not simply reverse labels
and assume a consistent dependency model. Independent Mk rate estimates are
invariant to relabelling a character's states, but joint dependency encoding is
not.

### Other observed exceptions

- `Dicymbium_libidinosum`: CH028=`0` (rTA absent), CH031=`0`, CH032=`1`,
  CH033=`0` (all scored rTA attributes). The other 33 CH028=`0` tips have gaps
  for these three children. Raw labels are at NEXUS lines 46, 49–51.
- `Hemistajus_barbiger`: CH212=`0` (spot/stripe absent), CH213=`0` (pores absent).
  The other known-parent-absent tips have 34 gaps and one unknown child. Raw
  labels are at NEXUS lines 230–231. This could reflect absence coding rather
  than missing applicability; a curator must decide.

## Regional interpretation and redundancy

Savimatrix abdomen has only five characters: CH262–CH265 each have 23/40 unknown
cells; CH266 has 24/40. CH262–CH265 have exactly identical full tip vectors,
including missingness, although their biological definitions differ. Across all
variable characters, Savimatrix has 248 characters but 216 distinct full tip
vectors; Silva-Moreira has 208 characters but 196 distinct full vectors. Some
matching profiles cross body regions. These are not grounds for automatically
deduplicating distinct anatomical traits, but they limit claims that regional
correlations independently confirm biological coordination.

Region sizes are very unequal (Savimatrix male palp 170 columns versus abdomen
five). Whole-phenome rates formed by summing character changes inherit this
sampling imbalance. Report retained fitted-character counts per region, and
separate a region–whole correlation from a region–rest-of-phenome comparison
because the former includes the region in both variables. The six-unit and
seven-unit datasets should be analyzed separately; raw Neff+ values do not have
identical attainable scales across those different partitions.

## Implemented independent-character analysis

1. Proceed with a technical pilot on the four gap-free low-state characters
   below, using ER/SYM/ARD and FitzJohn root treatment. This needs no disputed
   applicability recoding or group reassignment.
2. The user explicitly requested independent treatment of every character. Fit the 248 and
   208 variable characters with explicit `-`→unknown treatment in a derived
   analysis object. Retain all raw data and list constant/unscored exclusions.
   Label the result a conditional independent-character baseline, not a full
   reconstruction of the paper's curated dependency workflow.
3. Retain supplied groups for primary summaries; independently calculate the
   three-character group-reassignment sensitivity using the same fitted maps.
4. A future dependency-aware extension would need a reviewed spider dependency
   annotation and the missing Silva-Moreira definitions. Savimatrix's named
   exceptions above must be resolved before constructing their joint models.
   This extension is outside the requested independent-character analysis;
   dependency annotation is not a prerequisite for the current results.

### Savimatrix technical pilot

| Character | Region | States and scored counts | Unknown | Gaps |
| --- | --- | --- | ---: | ---: |
| CH003 palpal patella dorsal length | Male palp | 0:17, 1:18, 2:3 | 2 | 0 |
| CH191 spermathecae shape | Female genitalia | 0:23, 1:14 | 3 | 0 |
| CH201 cephalic AME position | Prosoma | 0:21, 1:12, 2:7 | 0 | 0 |
| CH260 metatarsus IV trichobothrium | Legs | 0:31, 1:7 | 2 | 0 |

These avoid CH001 and the three disputed group assignments. The two three-state
characters exercise distinct ER, SYM and ARD models, rather than only the
binary ER/SYM equivalence. Their selection is a computation check, not a
scientific screening threshold or final character inclusion criterion.

## Independent review of completed Savimatrix fits

The completed Roihu fit tables were independently checked locally on 1 December
2026; no inference was run during this check. All 248 variable characters have
accepted results and three candidate records each (744 rows). There are 524
actual successful optimizations: 248 ER, 248 ARD and 28 SYM; the other 220 SYM
rows correctly record binary equivalence to ER. There are no failed candidate
fits in this completed run.

Every selected model minimizes the defined candidate AICc. Recomputed AIC and
AICc differ from the saved values by at most 3.98e-13 and 2.96e-12 respectively;
candidate weight sums differ from one by at most 1.11e-15. The five undefined
AICc values are exactly the predicted CH085 SYM/ARD, CH089 SYM/ARD and CH133 ARD
cases, and none enters model selection. Selected models before Q-rate QC are
ER 214, ARD 30 and SYM 4.

The median selected Q exit rate is 0.0052305611111404, giving the prescribed
1000-times-median exclusion threshold of 5.2305611111404 source-time units^-1.
Exactly 13 characters exceed it: CH020, CH048, CH063, CH068, CH074, CH109, CH116,
CH149, CH191, CH210, CH211, CH213 and CH243. Together with one unscored and 17
single-state characters, all 31 exclusions are explicitly recorded. The 235
mapping jobs contain ER 202, ARD 30 and SYM 3 characters. Region retention before
map-rate QC is male palp 150, female genitalia 19, prosoma 34, female palp 9,
legs 18 and abdomen 5; no region is empty. The fit-summary input checksum matches
the staged input RDS, and the map-job list exactly matches the retained Q-QC set.

Twenty-one selected fits carry the package's combined boundary flag; four are
removed by Q-QC. All 17 retained flagged fits are lower-bound cases: their total
Q exit-rate sums are at most 0.0894262, which makes the upper-bound flag cutoff
of 99 impossible for any nonnegative individual transition rate. They comprise
14 ARD and three SYM fits. Among the four excluded flagged fits, CH048 and CH109
have three-state ER exit rates of 200 and CH063 has a binary ER exit rate of 100,
so their free ER rate is exactly the upper bound 100. CH243's SYM boundary type
cannot be separated from the summary tables alone; its selected Q is needed.

Convergence is `not_reported` throughout the backend tables. Thus the numerical
checks validate candidate accounting, AICc selection, exclusions and job
construction, not convergence to global likelihood optima. The protocol's
`nstarts=0` is retained; no refitting or filtering based merely on boundary flags
was performed during this review. The earlier dependency and sparse-abdomen
limitations remain relevant when interpreting this requested independent-Mk analysis.
