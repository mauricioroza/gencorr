# Outputs

```
results/
├── gencorr_results.tsv            all methods, one standard table (below)
├── harmonized/
│   ├── <id>.qc.json               harmonization report per trait
│   └── <id>.harmonized.tsv.gz     only with --save_harmonized
├── ldsc/
│   ├── gencorr.ldsc.tsv           LDSC rows of the standard table
│   ├── gencorr.ldsc_h2.tsv        per-trait h2 (observed + liability), intercept, ratio, lambda GC, coverage, status
│   ├── gencorr.sample_overlap.txt sampling-correlation matrix given to LAVA (reported in MR rows)
│   ├── logs/                      raw LDSC logs: <id>.h2.log, <id>.h2_liab.log, <trait1>__bN.rg.log;
│   │                              <id>.coverage.log (share of the LD score reference covered)
│   └── munged/                    munge logs (+ .sumstats.gz with --save_intermediates)
├── lava/
│   ├── gencorr.lava.tsv           LAVA rows of the standard table (adjusted p, MHC flag in extra)
│   ├── gencorr.lava_univ.tsv      local univariate h2 and p per locus and trait
│   └── chunks/                    per-chunk tables, only with --save_intermediates
├── sumher/
│   ├── gencorr.sumher.tsv         SumHer rows of the standard table
│   └── logs/                      LDAK output per pair: <trait1>__<trait2>.cors and .log
├── popcorn/
│   ├── gencorr.popcorn.tsv        Popcorn rows (cross-ancestry pairs)
│   ├── scores/                    score files computed by POPCORN_COMPUTE (when not given)
│   └── logs/                      Popcorn output per pair: <pair>.popcorn, .popcorn.o.log, .popcorn.e.log
├── mr/                            Mendelian randomization (own table, see docs/mr.md)
│   ├── gencorr_mr_results.tsv     one row per (exposure, outcome, estimator)
│   ├── instruments/               <exposure>.mr_instruments.tsv: per-instrument effects, alignment, leave-one-out
│   └── clumping/                  PLINK index variants and logs per exposure
└── pipeline_info/
    ├── gencorr_software_versions.yml   exact tool versions used by every process
    ├── execution_{report,timeline,trace}_*.html/txt, pipeline_dag_*.html, params_*.json
    └── run_inputs_<timestamp>/         what defined each launch (--save_run_inputs, default on)
        ├── samplesheet.csv             the samplesheet as read (+ pairs.*, popcorn_cfiles.* when given)
        ├── config/NN_<name>            every config file Nextflow read, in order; secrets redacted
        └── run.txt                     command line, profile, pipeline commit, Nextflow version, paths
```

Mendelian randomization estimates a directional causal effect, not a
correlation, so it is not in `gencorr_results.tsv`: its table, columns and
status values are described in [mr.md](mr.md#results-mrgencorr_mr_resultstsv).

Each launch, including each `-resume`, writes its own `run_inputs_<timestamp>/`
with the same timestamp as its execution report. `params_*.json` alone records
the samplesheet's path and the parameters, not the samplesheet itself nor the
settings that come from `-c` config files; `run_inputs_*` keeps both, so a run
can be repeated from its output folder. Files that the pipeline's own config
includes (`conf/*.config`) are not copied: the commit in `run.txt` fixes them.
When the pipeline is run from a local checkout (`nextflow run /path/main.nf`),
`run.txt` gives that checkout's commit and says if it had uncommitted changes.
Config lines that set a secret, token, password or access key are copied with the
value replaced by `'<redacted>'`; use `--save_run_inputs false` to keep no
configs with the results.

## The standard results table

Defined once in `bin/gencorr_common.py` (`RESULT_COLUMNS`) and enforced by
`merge_results.py`. A table that does not follow it stops the pipeline.

| column                          | LDSC                                                                                                                                                                                                                                               | LAVA                                                                                                                                                                                                                                                      | SumHer                                                                                                                                                                                                                                                   |
| ------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `method`                        | `ldsc`                                                                                                                                                                                                                                             | `lava`                                                                                                                                                                                                                                                    | `sumher`                                                                                                                                                                                                                                                 |
| `scope`                         | `global`                                                                                                                                                                                                                                           | `local`                                                                                                                                                                                                                                                   | `global`                                                                                                                                                                                                                                                 |
| `trait1`, `trait2`              | IDs from the samplesheet (pairs are unordered; rg is symmetric)                                                                                                                                                                                    | same                                                                                                                                                                                                                                                      | same                                                                                                                                                                                                                                                     |
| `locus`, `chr`, `start`, `stop` | NA                                                                                                                                                                                                                                                 | locus ID and coordinates from the locus file                                                                                                                                                                                                              | NA                                                                                                                                                                                                                                                       |
| `n_snps`                        | SNPs in the rg regression ("SNPs with valid alleles")                                                                                                                                                                                              | SNPs in the locus after alignment                                                                                                                                                                                                                         | NA (LDAK does not report the shared count; per-trait counts in `extra`)                                                                                                                                                                                  |
| `rg`                            | genetic correlation                                                                                                                                                                                                                                | local rho                                                                                                                                                                                                                                                 | `Cor_All`                                                                                                                                                                                                                                                |
| `rg_se`                         | LDSC SE                                                                                                                                                                                                                                            | NA (LAVA reports CIs, not SEs)                                                                                                                                                                                                                            | LDAK jackknife SE                                                                                                                                                                                                                                        |
| `rg_ci_low`, `rg_ci_high`       | rg ± 1.96·SE (computed here)                                                                                                                                                                                                                       | LAVA 95% simulation CI                                                                                                                                                                                                                                    | rg ± 1.96·SE (computed here)                                                                                                                                                                                                                             |
| `z`                             | LDSC Z                                                                                                                                                                                                                                             | NA                                                                                                                                                                                                                                                        | rg / SE (computed here)                                                                                                                                                                                                                                  |
| `p`                             | LDSC p                                                                                                                                                                                                                                             | LAVA simulation p (bivariate)                                                                                                                                                                                                                             | two-sided normal p from z (computed here; LDAK gives none)                                                                                                                                                                                               |
| `h2_1`, `h2_2`                  | observed-scale SNP-h2 of each trait from its own `--h2` run                                                                                                                                                                                        | local observed h2 (`run.univ`)                                                                                                                                                                                                                            | `Her1_All`, `Her2_All`                                                                                                                                                                                                                                   |
| `h2_1_se`, `h2_2_se`            | LDSC SE                                                                                                                                                                                                                                            | NA                                                                                                                                                                                                                                                        | LDAK SE                                                                                                                                                                                                                                                  |
| `confidence`                    | trust tier, see below                                                                                                                                                                                                                              | NA (local rows are not tiered)                                                                                                                                                                                                                            | trust tier, see below                                                                                                                                                                                                                                    |
| `status`                        | see below                                                                                                                                                                                                                                          | see below                                                                                                                                                                                                                                                 | see below                                                                                                                                                                                                                                                |
| `extra`                         | JSON: `gcov_int`, `gcov_int_se`, `overlap_suspected` (\|gcov_int\| > 0.025), `mean_chi2_1/2`, `intercept_1/2`, `snp_fraction_1/2` and `block_coverage_1/2` of each trait's h2 run, pair-specific h2/intercept of trait2, LDSC error text, log name | JSON: `univ_p_1/2`, `h2_latent_1/2`, `r2` and its CI, `K` (#PCs), `univ_thresh`, `seed`, `snp_set` (`all` or the `--lava_snp_list` file name), `in_mhc` (locus overlaps `--lava_mhc_region`); on `ok` rows `p_bonferroni`, `q_fdr`, `n_tests` (see below) | JSON: `coher`/`coher_se` (coheritability), `overlap`/`overlap_se`, `scaling_1/2` (+SE, with genomic control), `n_snps_1/2` (tagging predictors found per trait), `snp_fraction_1/2` (as a share of the tagging file), `p_method`, LDAK `error`, log name |

Read it in R with `read.delim("gencorr_results.tsv", quote = "")` or in Python
with `pandas.read_csv(..., sep="\t", quoting=3)`. Parse `extra` with
`jsonlite::fromJSON` / `json.loads`.

**`confidence` (global rows with status `ok`).** `ok` only means the tool
returned a number. `confidence` says whether that number can be read, from
published rules of thumb (constants in `bin/gencorr_common.py`):

| tier                | rule                                                                                                                                                |
| ------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------- |
| `not_interpretable` | h2 z (h2 / SE) ≤ 2 for either trait, or \|rg\| > 1, or rg SE ≥ 0.3, or `snp_fraction` < 0.5 for either trait                                        |
| `low`               | h2 z ≤ 4 for either trait, or mean χ² ≤ 1.02 for either trait (LDSC, from `extra.mean_chi2_1/2`), or `block_coverage` < 0.9 for either trait (LDSC) |
| `trusted`           | otherwise                                                                                                                                           |

Sources: h2 z > 4 is the Neale lab's threshold for following up rg; the mean
χ² limit of 1.02 is from the LDSC FAQ (less signal than that is too little for
rg); PGC MDD (Meng et al. 2024) did not report Popcorn estimates with SE ≥ 0.3.
The two coverage rules are gencorr's own, not published thresholds. Both are
measured against the method's own reference, so they do not depend on its size:

- `snp_fraction` (`extra.snp_fraction_1/2`): share of the reference SNPs the
  trait has. LDSC: LD score SNPs, restricted to the `--ldsc_merge_alleles` list
  when one is used (`bin/ldsc_coverage.py`); SumHer: predictors of the tagging
  file. Genome-wide GWAS reach ~0.75–0.95; a targeted array, exome-imputed or
  truncated file far less (in a 19-trait run, an exome-imputed HbA1c GWAS had
  0.13 and gave h2 0.38).
- `block_coverage` (`extra.block_coverage_1/2`, LDSC only): the reference is cut
  into blocks of ~1,000 consecutive SNPs per chromosome, and this is the share
  of blocks in which the trait has at least a quarter of the SNPs. It catches
  files with whole regions or chromosomes missing whose overall fraction looks
  acceptable; an evenly thinned file keeps it near 1.

Popcorn reports neither, so these rules do not apply to its rows.
The tier is NA for local rows, for rows that are not `ok`, and when h2, an SE,
rg or its SE is missing. Non-European GWAS of a few thousand cases often land
in `low` or `not_interpretable`: report their estimates with SEs, not as null
results.

**Overlap.** LDSC's rg is unbiased under sample overlap (the cross-trait
intercept absorbs it), so overlap does not change the tier;
`extra.overlap_suspected` marks pairs with \|gcov_int\| > 0.025 (the rule of
PGC MDD2025) for sensitivity analyses.

**LAVA multiple testing.** `p` is the raw bivariate p-value. A genome-wide
run tests many (pair, locus) combinations, so judge significance on the
corrected values in `extra` instead: `p_bonferroni` = min(1, p × `n_tests`)
(the correction used in the LAVA paper) and `q_fdr` (Benjamini–Hochberg, as
R's `p.adjust(p, "BH")`). `n_tests` counts the `ok` rows of the run, i.e. every
bivariate test actually performed across all pairs and loci; rows not tested
(`univ_filtered`, `no_snps_in_locus`, ...) are not counted. The family is the
whole run: for a per-pair correction, recompute from `p` within each pair.

### `status` values

| status                   | method                | meaning                                                                                                                                                                                                                         |
| ------------------------ | --------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `ok`                     | all                   | estimate available                                                                                                                                                                                                              |
| `rg_not_estimable`       | ldsc, sumher, popcorn | the tool returned no usable rg or SE (usually h2 ≤ 0 for one trait)                                                                                                                                                             |
| `ldsc_error`             | ldsc                  | LDSC raised an error for this pair; message in `extra.error` (e.g. incompatible alleles without `--ldsc_merge_alleles`)                                                                                                         |
| `univ_filtered`          | lava                  | one or both traits have local univariate p ≥ `--lava_univ_thresh`; not tested (LAVA's standard practice)                                                                                                                        |
| `estimate_out_of_bounds` | lava                  | LAVA set the estimate to NA because it exceeded `--lava_param_lim`                                                                                                                                                              |
| `trait_dropped_in_locus` | lava                  | LAVA dropped a trait in this locus (invalid local estimates)                                                                                                                                                                    |
| `no_snps_in_locus`       | lava                  | no SNP shared by the traits and the reference falls in the locus; skipped without calling LAVA (fast)                                                                                                                           |
| `locus_not_processed`    | lava                  | LAVA could not process the locus (e.g. too few SNPs or PCs)                                                                                                                                                                     |
| `excluded_mhc`           | lava                  | the locus overlaps `--lava_mhc_region` and `--lava_exclude_mhc` is set; not analysed, not counted in `n_tests`                                                                                                                  |
| `bivar_error`            | lava                  | `run.bivar` raised an error (message in the task log)                                                                                                                                                                           |
| `sumher_error`           | sumher                | LDAK stopped for this pair (e.g. no shared predictors with the tagging file); its message is in `extra.error`                                                                                                                   |
| `popcorn_error`          | popcorn               | Popcorn stopped for this pair; the last error line is in `extra.error`                                                                                                                                                          |
| `same_ancestry`          | popcorn               | both traits have the same ancestry; Popcorn is only run on cross-ancestry pairs (the other methods estimate this pair)                                                                                                          |
| `admixed_ancestry`       | popcorn               | one trait has `ancestry = AMR`; Popcorn assumes non-admixed samples, so the pair is not run                                                                                                                                     |
| `multi_ancestry`         | all                   | one trait has `ancestry = MULTI` (multi-ancestry meta-analysis): no LD reference matches it, so no method estimates the pair. `extra` holds `ancestry_1` / `ancestry_2`                                                         |
| `cross_ancestry`         | ldsc, lava, sumher    | the two traits have different `ancestry` in the samplesheet; these methods assume one population, so the pair is not estimated (Popcorn estimates it). One row per method (locus NA); `extra` holds `ancestry_1` / `ancestry_2` |

**Popcorn** (`method = popcorn`, `scope = global`, cross-ancestry pairs; trait1
is from the score file's first population): `n_snps` = SNPs used after merging
with the score file; `rg` = `pgi` (genetic impact) or `pge` (genetic effect)
with Popcorn's jackknife SE; `rg_ci_*` = rg ± 1.96·SE; `z`, `p` test **rg ≠ 0**
(computed here); `h2_1`, `h2_2` = observed-scale h2 of each trait in its
population. `extra`: `correlation` (genetic_impact/genetic_effect), `fit`
(regression/mle), **`z_pg_lt_1`, `p_pg_lt_1` (Popcorn's own test of rg < 1)**,
`h2_1_liab`/`h2_2_liab` (binary traits with prevalences), `popcorn_version`,
`error`, log name.

## `ldsc/gencorr.ldsc_h2.tsv`

One row per trait that is in at least one same-ancestry pair: `n_snps`,
`h2_obs`/`h2_obs_se`, `h2_liab`/`h2_liab_se` with `samp_prev`/`pop_prev`
(binary traits with `pop_prev`), `intercept`/`intercept_se`, `lambda_gc`,
`mean_chi2`, `ratio`/`ratio_se`, `snp_fraction`/`block_coverage` (coverage of
the LD score reference, see `confidence` above), and `status`: `ok`, `h2_error` (the LDSC log
holds an error; message in the `LDSC_SUMMARISE` task log) or
`h2_not_estimable` (LDSC printed no h2 value).

## `lava/gencorr.lava_univ.tsv`

One row per (locus, trait) that LAVA processed:

| column                          | meaning                                                                                                     |
| ------------------------------- | ----------------------------------------------------------------------------------------------------------- |
| `locus`, `chr`, `start`, `stop` | locus ID and coordinates                                                                                    |
| `phenotype`                     | trait ID                                                                                                    |
| `h2_obs`                        | local observed-scale h2 (`run.univ`)                                                                        |
| `h2_latent`                     | local liability-scale h2; only for binary traits with `pop_prev` (else NA)                                  |
| `p`                             | univariate p-value (compared with `--lava_univ_thresh`)                                                     |
| `n_snps`, `K`                   | SNPs in the locus and number of PCs LAVA kept                                                               |
| `loaded_traits`                 | traits loaded together in that LAVA call (`;`-separated): the pair with `pairwise`, all traits with `joint` |

## Precision

- LDSC values are copied from LDSC's logs, which print 4 decimals. That is
  the precision of all LDSC numbers here.
- LAVA values are written with 10 significant digits in the results tables
  (15 in `gencorr.lava_univ.tsv`). CIs and
  p-values are Monte Carlo estimates (1e4 to 1e6 draws). They are exactly
  reproducible for a given `--lava_seed`, but a different seed gives slightly
  different values.
- SumHer and Popcorn values are the tools' own printed numbers (LDAK prints
  6 decimals).

## `harmonized/<id>.qc.json`

`rows_in`, `rows_out`, the detected `column_mapping`, `z_source_counts` (how
many Z-scores came from a Z column / P / BETA-SE), `removed` (per filter),
`p_recomputed_from_z`, `p_floored_at_1e-300`, `beta_from_or` (BETA = ln OR),
`n_source` (N column or samplesheet), `lambda_gc`, `mean_chi2`, `median_n`, the QC
`thresholds` used (`min_info`, `min_maf`), where MAF came from (`maf_source`),
how many variants without INFO/MAF were kept (`info_missing_kept`,
`maf_missing_kept`), and warnings such as `warning_effective_n`,
`warning_min_info`, `warning_min_maf` (column absent, or present with every value
missing, so the threshold was not applied), `warning_non_rsid` (most SNP IDs are
not rsIDs and no rsID map was given). Variants removed by the thresholds are
counted in `removed` as `info_le_<t>` / `maf_le_<t>`. With an rsID map,
`rsid_mapping` gives the map file, the build, `rows_without_rsid`, `mapped`,
`unmatched` and how variants were matched, and `removed.no_rsid_after_mapping`
counts the variants dropped because no rsID was found. For a study given as a
GWAS Catalog accession, `source` records where the file came from (`accession`,
`url`, `file`, `md5`, `md5_checked`, `genome_assembly`, `file_type`,
`date_metadata_last_modified`, `trait`, `samples`, `n`, `warnings`), and
`n_source` is `gwas_catalog_metadata` when N came from the study's metadata.
Look at these first when a trait behaves unexpectedly.
