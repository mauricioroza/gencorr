# Mendelian randomization (`--methods mr`)

Two-sample Mendelian randomization (MR) with summary statistics: the causal effect
of an **exposure** on an **outcome**, using genetic variants associated with the
exposure as instruments. MR answers a different question from genetic correlation:
rg is symmetric and says how much two traits share genetically; MR is directional
and asks whether changing the exposure changes the outcome, under the instrumental
variable assumptions. That is why MR has its own results table instead of the rg
columns.

Design choices follow the MR guidelines of Burgess et al. (2023 update,
[doi:10.12688/wellcomeopenres.15555.3](https://doi.org/10.12688/wellcomeopenres.15555.3))
and the reporting items of STROBE-MR
([doi:10.1001/jama.2021.18236](https://doi.org/10.1001/jama.2021.18236)).

```bash
nextflow run mauricioroza/gencorr -profile docker \
    --input samplesheet.csv --outdir results \
    --methods ldsc,mr \
    --mr_clump_ref /refs/g1000_eur          # PLINK .bed/.bim/.fam prefix
```

Running LDSC in the same run is recommended: its cross-trait intercepts show
sample overlap between the exposure and outcome GWAS (see
[Sample overlap](#sample-overlap)).

## What runs

| step            | what                                                                                                       | tool                                   |
| --------------- | ---------------------------------------------------------------------------------------------------------- | -------------------------------------- |
| EXPORT_MR_CLUMP | variants of the exposure with P < `--mr_pval`                                                              | `bin/export_sumstats.py`               |
| MR_CLUMP        | independent index variants: r² < `--mr_clump_r2` within `--mr_clump_kb`, reference of the trait's ancestry | PLINK 1.9 `--clump`                    |
| EXPORT_MR       | BETA/SE of every trait at the union of all instruments (see [Effect sizes](#effect-sizes))                 | `bin/export_sumstats.py`               |
| MR_RUN          | each exposure against all its outcomes: alignment, Steiger, estimators                                     | `bin/run_mr.R`, MendelianRandomization |
| MR_SUMMARISE    | one table, LDSC sampling correlation, Bonferroni / FDR per estimator                                       | `bin/summarise_mr.py`                  |

Pairs: the same pairs as every other method (`--pair_mode`). By default each pair
is analysed **in both directions** (`--mr_direction both`); with `forward` only
trait1 → trait2 (in `--pair_mode target`, the target is the exposure; with
`--pairs` the order of the CSV). Like LDSC and LAVA, MR needs both traits from
one ancestry (LD reference and allele frequencies must match): cross-ancestry
pairs are reported with status `cross_ancestry`, pairs with a `MULTI` trait with
`multi_ancestry`.

## Defaults and why

| option                         | default                                                                   | reason                                                                                                                                                          |
| ------------------------------ | ------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--mr_pval`                    | `5e-8`                                                                    | genome-wide significance in the exposure GWAS (guidelines §3)                                                                                                   |
| `--mr_clump_r2`, `_kb`         | `0.001`, `10000`                                                          | independent instruments; the TwoSampleMR / OpenGWAS defaults                                                                                                    |
| `--mr_estimators`              | `ivw,egger,weighted_median,weighted_mode,conmix`                          | IVW is the primary analysis; the robust methods rely on different assumptions (InSIDE, majority valid, plurality valid), as the guidelines recommend (§5–6)     |
| IVW model                      | multiplicative random effects; fixed effect with fewer than 4 instruments | guidelines §5 ("unless there are very few variants"); MendelianRandomization's `model = "default"`                                                              |
| MR-Egger                       | t distribution, n − 2 df                                                  | more conservative with few instruments; same as TwoSampleMR                                                                                                     |
| `--mr_palindromic`             | `infer`, `--mr_eaf_tolerance 0.08`                                        | A/T and C/G variants are kept only when both EAFs are known and clearly away from 0.5 (guidelines §4; TwoSampleMR `harmonise_data(action = 2)`)                 |
| `--mr_steiger_filter`          | `false`                                                                   | the Steiger direction test is always reported; filtering removes variants after looking at the outcome, which the guidelines warn can give false agreement (§6) |
| `--mr_exclude_mhc`             | `false`                                                                   | MHC instruments are counted (`n_mhc_instruments`); exclude them when long-range LD or pleiotropy there is a concern                                             |
| `--mr_seed`, `--mr_iterations` | `20201231`, `10000`                                                       | bootstrap SEs of the weighted median and mode; seeded per (exposure, outcome, estimator), so results do not depend on scheduling                                |

Minimum instruments: IVW 2, the other estimators 3. With exactly one instrument a
**Wald ratio** row is added (β_outcome / β_exposure, SE β_outcome SE / |β_exposure|).

## Effect sizes

MR needs per-allele effects (BETA, SE) of both traits on one scale. The `mr`
export decides this per trait (`bin/export_sumstats.py`, `derive_mr_effects`):

| the harmonized file has            | gencorr uses                                                                                                                                    | `extra.*_scale`                 |
| ---------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------- |
| BETA (≥ 99% of variants), SE       | as given                                                                                                                                        | `log_odds` or `beta`, see below |
| BETA without SE (e.g. OR + P only) | SE = \|BETA / Z\| (Z from P); `SE_FROM_Z` in the export                                                                                         | as above                        |
| no BETA, EAF (≥ 99%)               | per-SD effect: BETA = Z / √(2f(1−f)(N+Z²)), SE = 1 / √(2f(1−f)(N+Z²)) (Zhu et al. 2016, [doi:10.1038/ng.3538](https://doi.org/10.1038/ng.3538)) | `sd`                            |
| neither                            | no MR: status `no_effect_sizes`                                                                                                                 |                                 |

When SE is derived from a P value reported with few digits (e.g. `0.67`), it is as
imprecise as that P value.

`log_odds` or `beta` depends on the model that produced the file's BETA, which the
file itself does not say. The samplesheet column `effect_scale` gives it:

| `effect_scale`  | label                                                                                          | use for                                                                                                                                        |
| --------------- | ---------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------- |
| `log_odds`      | `log_odds`                                                                                     | logistic regression, odds ratios (incl. binary files given with an effective N and no case counts)                                             |
| `linear`        | `beta`                                                                                         | linear models: continuous traits, and binary traits analysed as 0/1 (Neale UKB round 2, BOLT-LMM); for a 0/1 trait `beta` is a risk difference |
| empty (default) | `log_odds` when the trait is binary (`n_cases`/`n_controls` or `samp_prev` given), else `beta` |                                                                                                                                                |

Only the label in `extra.exposure_scale`/`outcome_scale` changes, not the estimate.
A trait counts as binary (`extra.steiger_binary_approx`) when it has case counts,
`samp_prev` or `effect_scale` `log_odds`.

**Units of the estimate**: outcome units per unit of the exposure, i.e.

- continuous → continuous: outcome units per exposure unit (per SD if the GWAS
  were standardized);
- continuous → binary: log odds ratio of the outcome per exposure unit
  (exp(estimate) is the OR);
- binary exposure: per unit increase in the **log odds** of the exposure.
  Multiply by ln 2 = 0.693 for the effect per doubling of the odds of the
  exposure. A binary exposure is usually a dichotomized liability; the estimate
  then reflects the underlying continuous risk factor (Burgess & Labrecque 2018,
  [doi:10.1007/s10654-018-0424-6](https://doi.org/10.1007/s10654-018-0424-6)).

## Results: `mr/gencorr_mr_results.tsv`

One row per (exposure, outcome, estimator); rows about the whole pair have
estimator `NA`.

| column                   | meaning                                                                    |
| ------------------------ | -------------------------------------------------------------------------- |
| `method`                 | `mr`                                                                       |
| `estimator`              | `ivw`, `egger`, `weighted_median`, `weighted_mode`, `conmix`, `wald_ratio` |
| `exposure`, `outcome`    | trait IDs                                                                  |
| `n_snps`                 | instruments used                                                           |
| `estimate`, `se`         | causal effect (units above); `se` is NA for `conmix` (CI only)             |
| `ci_low`, `ci_high`, `p` | 95% CI and p-value as reported by MendelianRandomization                   |
| `status`                 | `ok` or why there is no estimate (below)                                   |
| `extra`                  | JSON, keys below                                                           |

`extra` keys repeated in every row of a pair (so a filtered table keeps them):

| key                                                                                                       | meaning                                                                                                                                                                                          |
| --------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `ancestry`, `exposure_scale`, `outcome_scale`                                                             | see [Effect sizes](#effect-sizes)                                                                                                                                                                |
| `n_clumped`, `n_in_outcome`, `n_missing_in_outcome`                                                       | instruments after clumping (and MHC), found in the outcome, missing there (no proxies are used)                                                                                                  |
| `n_allele_mismatch`, `n_palindromic_dropped`, `n_palindromic_flipped`, `n_steiger_removed`, `n_snps_used` | alignment and filtering counts                                                                                                                                                                   |
| `n_mhc_instruments`, `mhc_excluded`, `clump_top_missing_in_ref`                                           | instruments in the MHC; index variants PLINK could not find in the reference                                                                                                                     |
| `mean_f`, `min_f`                                                                                         | instrument strength, F = (β/SE)² per instrument; F < 10 means weak instruments                                                                                                                   |
| `r2_exposure`                                                                                             | variance of the exposure explained, Σ z²/(z² + N − 2)                                                                                                                                            |
| `q`, `q_df`, `q_p`, `i2`                                                                                  | Cochran's Q of the IVW fit and I² = (Q − df)/Q: heterogeneity between instruments                                                                                                                |
| `ivw_model`                                                                                               | `random` or `fixed` (fewer than 4 instruments)                                                                                                                                                   |
| `steiger_r2_exposure`, `steiger_r2_outcome`, `steiger_correct_direction`, `steiger_p`                     | MR Steiger (Hemani et al. 2017, [doi:10.1371/journal.pgen.1007081](https://doi.org/10.1371/journal.pgen.1007081)): do the instruments explain more variance in the exposure than in the outcome? |
| `steiger_binary_approx`                                                                                   | `true` when a trait is binary: r² on the observed scale is then only approximate                                                                                                                 |
| `ldsc_sampling_corr`                                                                                      | LDSC sampling correlation of the pair (only when LDSC ran)                                                                                                                                       |
| `p_bonferroni`, `q_fdr`, `n_tests`                                                                        | per estimator over all its `ok` rows of the run                                                                                                                                                  |

Estimator-specific keys: `egger` — `intercept`, `intercept_se`, `intercept_p`
(directional pleiotropy test), `i2_gx` (Bowden et al. 2016,
[doi:10.1093/ije/dyw220](https://doi.org/10.1093/ije/dyw220): below 0.9 the Egger
estimate is diluted towards zero), `egger_q`, `egger_q_p`; `weighted_median` /
`weighted_mode` — `iterations`, `seed` (mode also `phi`); `conmix` — `psi`,
`ci_step`, `ci_intervals` (the contamination mixture CI can be a union of
intervals), `n_valid`; `ivw` — `rse`.

### `status` values

| status                             | meaning                                                                       |
| ---------------------------------- | ----------------------------------------------------------------------------- |
| `ok`                               | estimated                                                                     |
| `too_few_instruments`              | fewer instruments than the estimator needs (`extra.min_snps`)                 |
| `estimator_error`                  | MendelianRandomization failed (`extra.error`)                                 |
| `no_instruments`                   | the exposure has no variant below `--mr_pval` in the reference (estimator NA) |
| `no_instruments_in_outcome`        | none of the instruments is in the outcome GWAS (estimator NA)                 |
| `no_instruments_after_alignment`   | all instruments dropped by allele checks / Steiger filtering (estimator NA)   |
| `no_effect_sizes`                  | a trait has neither BETA nor EAF (estimator NA)                               |
| `cross_ancestry`, `multi_ancestry` | not analysed, as for the other same-ancestry methods (estimator NA)           |

## Other outputs

- `mr/instruments/<exposure>.mr_instruments.tsv`: one row per (outcome, instrument):
  effects of both traits on the exposure's effect allele, EAFs, palindromic flag,
  `used` and `drop_reason`, Wald ratio and SE, F, Steiger r² for both traits, and
  the **leave-one-out** IVW estimate without that instrument (3+ instruments).
  Everything needed for scatter, forest, funnel and leave-one-out plots
  (guidelines §9).
- `mr/clumping/<exposure>.clumped` / `.clump.log`: PLINK's index variants and log.

## Reading the results

A credible causal claim usually needs all of these:

1. **IVW** significant (after multiple testing: `q_fdr`, `p_bonferroni`).
2. **Robust estimators agree** in direction and roughly in size (weighted median,
   weighted mode, contamination mixture). Disagreement does not disprove an
   effect, but it weakens the claim (guidelines §6).
3. **Egger intercept** not significant (no directional pleiotropy), with
   `i2_gx` ≥ 0.9 so the Egger estimate is interpretable.
4. **Heterogeneity**: a large Q / I² means instruments disagree; check the
   instruments file for outliers and the leave-one-out estimates.
5. **Steiger** direction correct; if the reverse direction is also run
   (`--mr_direction both`), compare both.
6. **Strong instruments** (`min_f` ≥ 10) and enough of them.

### Sample overlap

Two-sample MR assumes the exposure and outcome GWAS do not share participants.
With overlap, weak-instrument bias moves towards the observational association
and type I error rises, roughly in proportion to the overlap (Burgess et al. 2016,
[doi:10.1002/gepi.21998](https://doi.org/10.1002/gepi.21998)). When LDSC runs in
the same pipeline, `extra.ldsc_sampling_corr` is the pair's LDSC cross-trait
intercept scaled by the h2 intercepts (the matrix LAVA uses): values clearly away
from 0 point to overlapping samples. With strong instruments (high F) the bias
is small; gencorr reports this, it does not correct it.

### Winner's curse

Instruments are selected and their effects estimated in the same exposure GWAS,
so their effects are overestimated, which biases two-sample estimates towards
the null (guidelines §3). A third, independent GWAS for selection avoids this; it
is not implemented.

## Not implemented (yet)

Proxy SNPs for instruments missing in the outcome, MR-PRESSO, MR-RAPS, MR-cML,
multivariable MR, sample-overlap–corrected MR (e.g. MRlap), cross-ancestry MR,
plots. See [extending.md](extending.md).

## Validation

See [validation.md](validation.md#mendelian-randomization): the estimators are
identical to MendelianRandomization called directly, alignment matches an
independent implementation, and a cross-check against TwoSampleMR agrees on
instruments, alignment, IVW and MR-Egger to all printed digits.
