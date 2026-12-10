# mauricioroza/gencorr: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.1.0dev - unreleased

Initial version.

### Added

- Harmonization of GWAS summary statistics from common layouts into one format, with per-trait QC reports.
- LDSC (CBIIT/ldsc Python 3 port of LDSC 1.0.1): munge, observed + liability h2, batched cross-trait rg, sample-overlap matrix.
- LAVA 0.1.5 (`e729a24`): univariate + bivariate local rg, loci split into chunks, per-(locus, pair) seeds, `pairwise`/`joint` SNP sets, LDSC-based sample-overlap correction.
- One standard results table for all methods, validated on merge; explicit `status` for missing estimates.
- Pair modes `all`, `target`, `pairs`.
- `--min_info` / `--min_maf`: optional variant QC in harmonization, applied to all methods (LDSC munge rule: remove value <= threshold; missing kept; warning when the column is absent).
- `--lava_snp_list`: restrict LAVA to a SNP-ID list (e.g. `w_hm3.snplist`); recorded in `extra.snp_set`.
- LAVA: loci without shared SNPs are skipped up front (`no_snps_in_locus`), and each analysed locus logs a progress line with timing; results unchanged.
- GWAS Catalog studies by accession: samplesheet `sumstats` may be an accession such as `GCST90000016`. Module `GWASCATALOG_FETCH` (`bin/fetch_gwascatalog.py`) downloads the study's harmonised file (newer `<accession>.h.tsv.gz` when there are two; exact match in `harmonised_list.txt` as fallback), checks the md5 from its metadata, and records provenance under `source` in the QC report. N comes from the study's metadata when the samplesheet gives none and the study lists one sample group, of the trait's ancestry; otherwise (several ancestries or groups) `n` is required. Older harmonised files use their `hm_` columns together. `--gwascatalog_cache` keeps downloads across runs; `--gwascatalog_base` for mirrors.
- Popcorn cross-ancestry genetic correlation, `--methods popcorn`: runs on the EUR × EAS pairs (the other methods take same-ancestry pairs; Popcorn reports those as `same_ancestry`). Modules `POPCORN_FIT` and `POPCORN_SUMMARISE` (`bin/parse_popcorn.py`), subworkflow `METHOD_POPCORN`, `popcorn` export format; `--popcorn_cfile`, `--popcorn_cfile_ancestries`, `--popcorn_gen_effect`, `--popcorn_use_mle`; liability-scale h2 for binary traits. The `p` column tests rg ≠ 0; Popcorn's own rg < 1 test is kept in `extra`. Image `containers/gencorr-popcorn` (Python 3.11, pinned deps incl. numpy 1.23.5 and six, Popcorn commit 20a29e8; GPL-3.0). Failed runs kept as `popcorn_error`.
- SumHer (LDAK 6.1) global genetic correlation, `--methods sumher`: modules `SUMHER_RG` (`ldak6 --sum-cors`, one run per same-ancestry pair) and `SUMHER_SUMMARISE` (`bin/parse_sumher.py`), subworkflow `METHOD_SUMHER`, `sumher` export format. Tagging file per ancestry (`--sumher_tagfile`, `--sumher_tagfile_eas`), `--sumher_snp_positions` to name variants `CHR:BP` for tagging files with `CHR:BP` names (older LDAK releases; current pre-computed files use rsIDs), options `--sumher_cutoff` (default 0.01) and `--sumher_genomic_control` (default false). LDAK image `containers/gencorr-ldak` (GPL-3.0, publishable). Failed LDAK runs are kept as `sumher_error`. Included in `-profile test` with a small tagging file (`tests/data/sumher`).
- Per-trait ancestry: samplesheet column `ancestry` (`EUR` default, `EAS`) with `--ldsc_ld_eas`, `--ldsc_w_ld_eas`, `--lava_ref_eas`. Same-ancestry pairs run LDSC/LAVA with their ancestry's references (joint LAVA groups per ancestry); cross-ancestry pairs are kept with status `cross_ancestry`. References are required only for ancestries that have same-ancestry pairs.
- Harmonization reads rsIDs with appended alleles (`rs79565750:T:A`, GIANT/UKB Pulit 2018; `rs123_A_G`) as the rsID; QC report key `snp_id_suffix_removed`. Before, such files matched no reference SNP.
- Harmonization reads more public releases as downloaded: PGC `.vcf.tsv` files (leading `##` metadata lines skipped), Neale lab UKB round 2 files (layout `neale`: CHR/BP/alleles split from `variant`, A1 = alt, EAF from `minor_allele`/`minor_AF`, `low_confidence_variant` removed and counted; rsIDs via `--rsid_map_grch37`), and FinnGen files without `colmap` (`rsids`, `sebeta`, `af_alt`; lists of rsIDs such as `rs1,rs2` cut to the first). Per-variant N from 2 × `NEFFDIV2` or from case + control count columns (`NCAS`+`NCON`, `Nca`+`Nco`) when there is no N column; `warning_effective_n` now also says to leave `n_cases`/`n_controls` empty for effective-N files. rsID mapping builds its match keys one chromosome at a time and reads the map's CHR/allele columns as shared strings (same output, lower peak memory on files that need mapping for every row).
- Popcorn for any ancestry pair: one score file per ancestry pair, from `--popcorn_cfiles` (CSV `ancestry_1,ancestry_2,cfile`), `--popcorn_cfile`, or computed by the new module `POPCORN_COMPUTE` from PLINK references (`--popcorn_ref`, `--popcorn_ref_eas/afr/sas`; `--popcorn_extract` default `--ldsc_merge_alleles`, `--popcorn_maf`, `--popcorn_cache`; published to `popcorn/scores/`, file name records the model). Module test against the shipped `tests/data/popcorn` scores (same SNPs, frequencies and within-population scores; Popcorn's cross-population score varies slightly by CPU and BLAS threads, so it is checked with a tolerance and documented in usage.md). Pairs with an AMR trait get `admixed_ancestry`. `POPCORN_FIT` now takes the score file per pair.
- Ancestries `AFR`, `SAS`, `AMR` (references `--ldsc_ld_<x>`, `--ldsc_w_ld_<x>`, `--lava_ref_<x>`, `--sumher_tagfile_<x>`; `--ldsc_ld_prefix_<x>` / `--ldsc_ld_split_by_chr_<x>` for whole-genome Pan-UKB LD scores, also for EAS) and `MULTI` for multi-ancestry meta-analyses: harmonized, but every method reports its pairs as `multi_ancestry`. Start-up warning for admixed AMR pairs. GWAS Catalog N fallback knows the African, South Asian and Hispanic/Latin American categories.
- Results column `confidence` (`trusted` / `low` / `not_interpretable`) for global `ok` rows, computed in one place (`gencorr_common.assign_confidence`) from h2 z (> 4 trusted, ≤ 2 not interpretable), |rg| ≤ 1, rg SE < 0.3 and LDSC mean χ² > 1.02. LDSC `extra` gains `mean_chi2_1/2`, `intercept_1/2` and `overlap_suspected` (|gcov_int| > 0.025).
- rsID mapping for summary statistics without rsIDs (e.g. GRCh38 `chr:pos:ref:alt` IDs, or no SNP column): samplesheet column `build` (`GRCh37`/`GRCh38`) and `--rsid_map_grch37` / `--rsid_map_grch38` (PLINK `.bim` or CHR/BP/SNP/A1/A2 table); matched by chromosome, position and alleles, no liftover needed. Without a map, the QC report warns when most IDs are not rsIDs.
- LDSC runs from the CBIIT/ldsc Python 3 port (branch `ldsc313`, commit `128f996`, Python 3.13, numpy 2.4 / pandas 2.3) instead of LDSC 1.0.1 (Python 2.7, BioContainers). Image `containers/gencorr-ldsc` (GPL-3.0); the port's own unit tests run with pytest when the image is built (`run_upstream_tests.sh`). Container only (no conda package). Before the switch both were compared on the BigaGWAS comparison data: identical estimates, BigaGWAS job 972 reproduced exactly (`docs/ldsc.md`; `tests/bigagwas/compare_ldsc_impl.py` compares two runs output by output).
- `bin/compare_results.py` for comparison with other tools or runs.
- Changes after the first genome-wide run (MDD vs 19 traits) and its external review:
  - `--min_info` / `--min_maf` warn (`warning_min_info` / `warning_min_maf`) when the INFO or MAF/EAF column is present but every value is missing; before, such a filter was silently not applied (GWAS Catalog files with an all-NA EAF column).
  - `confidence` gains two coverage rules, relative to each method's reference: `snp_fraction` < 0.5 → `not_interpretable` (LDSC and SumHer), `block_coverage` < 0.9 → `low` (LDSC). `LDSC_H2` writes `<id>.coverage.log` (`bin/ldsc_coverage.py`); `ldsc_h2.tsv` and the `extra` of LDSC/SumHer rows carry the values. Catches targeted-array, exome-imputed, regional or truncated GWAS.
  - LAVA: `extra.in_mhc` on every row (`--lava_mhc_region`, default `6:25000000-34000000`, GRCh37); `--lava_exclude_mhc` skips those loci (status `excluded_mhc`).
  - Samplesheet column `samp_prev` (sample case proportion) for liability-scale h2 in LDSC and Popcorn, e.g. `0.5` for an effective N; `pop_prev` now needs `samp_prev` or `n_cases`/`n_controls`.
- `--save_run_inputs` (default on): each launch copies its samplesheet (and `--pairs` / `--popcorn_cfiles` tables), every config file Nextflow read (secrets redacted) and a `run.txt` (command line, profile, pipeline commit, also for local checkouts) to `pipeline_info/run_inputs_<timestamp>/`. Before, the output folder recorded only the samplesheet path and parameters, not the settings from `-c` configs.
- BigaGWAS comparison kit (`tests/bigagwas/`, `docs/bigagwas_comparison.md`); LDSC and LAVA reproduce BigaGWAS jobs 966, 967, 971 and 972.
- Tests: Python unit + oracle tests against LDSC and LAVA; nf-test module tests for all 13 local modules (real-data + stub), function and pipeline tests.

### Changed

- `parse_ldsc.py`: when the rg summary table prints p in fixed-point notation (current pandas prints 4 decimals, so p < 5e-5 became 0.0000), p is taken from the pair's own `P:` line instead. LDSC 1.0.1 logs print p in scientific notation and are parsed as before.
- Each method now exports (and LDSC munges) only the traits in the pairs it analyses. Traits that are only in cross-ancestry pairs, or in no pair at all (`--pair_mode pairs`), are still harmonized and get a QC report, but no longer appear in `gencorr.ldsc_h2.tsv`.
- `gencorr.ldsc_h2.tsv` has a `status` column (`ok`, `h2_error`, `h2_not_estimable`); a trait without h2 is also named in the `LDSC_SUMMARISE` task log.
- `--popcorn_cfile_ancestries` is checked at start-up: two different ancestries, matching every cross-ancestry pair.
- docs/usage.md: the cluster section is a generic SLURM example.
- Local modules follow the nf-core module specification: `task.ext.args` in every module, a `versions_<tool>` topic output for every tool used, `meta.yml` in the current nf-core format, test tags for modules run in `setup`. `nf-core modules lint` and `nf-core pipelines lint` report no failures.
- The pipeline test snapshots `pipeline_info/gencorr_software_versions.yml`.
- Module conda environments pin `python=3.12.3`, the Python the `gencorr-tools` image ships (was 3.12.8), so conda and container runs report the same versions.

### Fixed

- MR unit labels (`extra.exposure_scale`/`outcome_scale`) were guessed from case counts alone: binary traits from linear models (Neale UKB round 2) were labelled `log_odds`, and binary files given with an effective N only were labelled `beta`. New samplesheet column `effect_scale` (`log_odds` | `linear`) states the model; when empty, `samp_prev` now also marks a trait as binary. Estimates are unchanged.

- `HARMONIZE_SUMSTATS` overwrote its input when the input file was already named `<id>.harmonized.tsv.gz` (e.g. gencorr's own output fed back in): the input was staged under that name, which is also the output's, so the output was written through the input's symlink into the original file. A task stopped mid-write left the original truncated. The input is now staged in its own folder (`input/`); module test feeds a harmonized file back in.

- LAVA sample-overlap matrix: a trait without a usable LDSC h2 intercept now gets 0 (no correction) for all its pairs, as the warning says; before, its cross-trait intercepts were still used, scaled with a diagonal of 1.

- LDSC munge took hours on genome-wide files (a 9.3M-row file had not finished after 2 h; now 24 s). munge filters 5M-row chunks with `isin`, and the LDSC 1.0.1 container's pandas 0.20.3 switches `isin` above 1M rows to `np.in1d`, which compares every rsID with every `--merge-alleles` SNP. `LDSC_MUNGE` now passes `--chunksize 500000`; the output is byte-identical. (Kept with the Python 3 port, whose pandas does not have this problem; it also bounds memory.)
- Harmonization ran out of memory on large files (a 9.5M-row, 24-column GWAS Catalog file needed > 6.5 GB and was killed). `harmonize_sumstats.py` now reads only the mapped columns, parses numbers while reading, shares repeated CHR/allele strings and copies the table once instead of once per filter: 4.4 GB peak, byte-identical output (new test `test_load_input_matches_plain_read`).

- True/false options given as `--option false` on the command line were treated as true with Nextflow's default (v2) syntax parser, which passes the text `"false"`: `--sumher_genomic_control`, `--drop_ambiguous`, `--save_harmonized`, `--save_intermediates`, `--popcorn_gen_effect`, `--popcorn_use_mle`, `--ldsc_ld_split_by_chr`. Leaving the option out always worked. Regression test `tests/python/test_cli_options.py` (nf-test runs with the v1 parser and cannot see this).

- SumHer: when no SNP of a trait is in the tagging file, `extra.n_snps_1/2` is 0 for that trait and empty for a trait LDAK never checked (was the number of SNPs in the tagging file). Docs: current LDAK pre-computed tagging files use rsIDs, so `--sumher_snp_positions` is only for older `CHR:BP`-named files.

- `tests/data/` (test LD scores, samplesheet, loci) was never committed because `.gitignore` ignored every `data/` folder; `-profile test` and the nf-tests failed on a fresh clone. The rule now ignores only a top-level `/data/`.

- `gencorr.ldsc_h2.tsv`: `samp_prev` / `pop_prev` of binary traits were NA when a trait's `.h2_liab.log` happened to be read before its `.h2.log` (file order is not guaranteed).
