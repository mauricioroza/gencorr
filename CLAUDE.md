# gencorr — notes for Claude

Nextflow (nf-core template) pipeline for global and local genetic correlation (LDSC, LAVA, SumHer,
Popcorn) and Mendelian randomization. Repository `mauricioroza/gencorr`; work happens on `dev`,
releases on `master` (`TEMPLATE` is the nf-core template branch).

This file is public and holds project knowledge only. Machine-specific notes, status and plans go in
`CLAUDE.local.md` (gitignored; Claude Code loads it too).

Goals: reproducible, testable, well documented; results checkable against the original tools;
new methods easy to add. The statistics run inside the original tools; gencorr matches variants by
rsID and avoids slow rsID mapping where it can.

Docs/code framing: BigaGWAS (BIGA) is mentioned ONLY in the acknowledgement (README Credits,
CITATIONS "Related work") and where its results were used to compare/test gencorr
(docs/bigagwas_comparison.md incl. its "Known differences in defaults" table, docs/validation.md
comparison sections, tests/bigagwas/, compare_results.py `bigagwas_ldsc` format). Don't describe gencorr
as replacing or following it anywhere else (docs, help texts, code comments). The notes below
mention it only as a comparison reference.

## Nextflow pitfalls

- Keep code Nextflow strict-syntax clean (`nextflow lint` = 0 errors on 25.10 and 26.x):
  no implicit `it`, no `switch`/`for` in workflow code, unused closure params prefixed `_`; strict
  config forbids `if` blocks.
- Boolean params: with the default (v2) parser `--x false` on the CLI arrives as the String "false"
  (truthy); under NXF_SYNTAX_PARSER=v1 (nf-test) it is a real Boolean. Always test
  `params.x.toString() == 'true'`, never `params.x ? ...`. Guarded by tests/python/test_cli_options.py
  (`GENCORR_NEXTFLOW_TESTS=1`). Same for numbers: `--min_info 0.9` arrives as the String "0.9"; cast
  before comparing (`(params.x as double) > 0`). `--mr_pval` is a string param on purpose.
- nf-test on Nextflow ≥ 26 needs `NXF_SYNTAX_PARSER=v1` (nf-test only; the pipeline doesn't), e.g.
  `NXF_SYNTAX_PARSER=v1 nf-test test --tag modules_local --profile +docker`.
  nf-test's `-c` is the nf-test config, not a Nextflow config.
- Scripts in `bin/` must stay executable (exit 126 otherwise); some editors drop the bit.

## Architecture (see docs/design.md, docs/extending.md)

- Harmonized input contract `HARMONIZED_COLUMNS`: SNP CHR BP A1 A2 Z BETA SE P N EAF INFO. Methods read only this.
- Results table `RESULT_COLUMNS`: one row per (method, trait1, trait2, locus), explicit `status`,
  method-specific values in JSON `extra` column. `MERGE_RESULTS` validates schema, rejects duplicates.
  Column `confidence` (trusted/low/not_interpretable) for global ok rows, computed in
  gencorr_common.validate_results (h2 z 4/2, |rg|<=1, SE<0.3, LDSC mean chi2 1.02; snp_fraction <0.5
  not_interpretable, LDSC block_coverage <0.9 low; thresholds are gencorr's own).
- `methodRegistry()` records each method's required references, conda support (`conda_ok`),
  `cross_ancestry` and separate result tables (`results: 'mr'`).
- Each method = one `METHOD_<NAME>` subworkflow (`take: ch_harmonized, ch_pairs, refs` / `emit: results`).
  Candidates (HDL, HDL-L) and the merge checklist are in docs/extending.md.
- `bin/harmonize_sumstats.py`: column synonyms (STAT never auto-mapped), Z from z → p → beta/se,
  OR → ln OR, N from column → `--n` → cases+controls; drops non-SNVs, A1==A2, missing Z/N, all copies of
  duplicates, optionally ambiguous; per-trait QC JSON (incl. lambda_gc). Reads releases as
  downloaded: PGC vcf.tsv (`##` lines skipped), Neale round 2 (layout `neale`, split `variant`, needs
  `--rsid_map_grch37`), FinnGen (`rsids`), SAIGE/PLINK 2/REGENIE/BOLT layouts (`detect_layout`), N from
  2*NEFFDIV2 or Nca+Nco columns. rsID mapping builds keys per chromosome (full Neale file ~10.8 GB peak,
  HARMONIZE has 12 GB). Byte-reproducible output (gzip mtime 0, `%.8g`) — preserve this. Memory:
  load_input reads only mapped columns (numerics parsed while reading, CHR/alleles shared strings),
  filters use one keep mask; 9.5M rows ~4.4 GB.
- QC: `--min_info` / `--min_maf` (0 = off; drop when value ≤ threshold, keep missing, warn if column absent
  or all missing).
- Pair modes: all, target, pairs (self-pairs rejected, reversed duplicates removed). Samplesheet id
  forbids `__`/trailing `_`; colmap forbids `'`.
- Genome builds: all methods match variants by rsID and take positions from their references, so
  sumstats need rsIDs, not a particular build. Files without rsIDs get them from an rsID map
  (samplesheet `build`, `--rsid_map_grch37/38`; `.bim` or CHR/BP/SNP/A1/A2 table). No liftover.
- Ancestry: samplesheet `ancestry` EUR (default), EAS, AFR, SAS, AMR, MULTI (supportedAncestries in utils);
  refs `--<ref>` for EUR, `--<ref>_<x>` otherwise (ancestryParam; ldsc_ld_prefix/split_by_chr per ancestry
  via ancestrySetting). Same-ancestry pairs go to LDSC/LAVA/SumHer; cross-ancestry pairs become
  `cross_ancestry` rows (gencorr.nf notEstimatedRow) and go to Popcorn; MULTI is harmonized only, its
  pairs are `multi_ancestry` for every method.
- GWAS Catalog accessions in samplesheet `sumstats` (GCST\d+ -> meta.gwas_catalog, resolveSumstats in utils):
  GWASCATALOG_FETCH (bin/fetch_gwascatalog.py, stdlib only incl. a small reader for the Catalog's
  -meta.yaml) -> HARMONIZE_SUMSTATS 4th input source_info JSON (provenance in qc.json `source`; N fallback
  only when the metadata lists ONE sample group of the samplesheet ancestry; real studies list the same
  sample twice (GCST90002409) or 'NR' ancestry (GCST004131), so sums are never used). Old hm_ files: hm_
  alleles+effects used together. `--gwascatalog_cache` (storeDir), `--gwascatalog_base` (mirror/local
  folder; tests use synthetic tests/data/gwascatalog).

### Methods

- LDSC = CBIIT/ldsc Python 3 port (branch ldsc313 @128f996, logs "Version 3.0.1"; same estimates as 1.0.1,
  docs/ldsc.md), container only. munge with merge-alleles (`--signed-sumstats Z,0`, `--chunksize 500000`),
  h2 (observed + liability when n_cases/n_controls or samp_prev, and pop_prev given), batched `--rg`
  (`ldsc_rg_batch_size=50`). The summary step builds the sample-overlap matrix from intercepts (used by
  LAVA, reported in MR) and checks it is positive definite. New pandas rounds the summary-table p to 4
  decimals, so parse_ldsc.py reads each pair's `P:` line. bin/ldsc_coverage.py runs in LDSC_H2.
- LAVA 0.1.5 pinned at commit e729a24 (BigaGWAS uses 0.1.0 — known difference). `bin/run_lava.R`:
  loci chunked (`lava_loci_per_chunk=250`); per-(locus,trait1,trait2) seeds so results are chunk-invariant;
  adaptive Monte Carlo (1e4→1e5→1e6); `--lava_snp_set pairwise|joint`; `--lava_overlap ldsc`;
  `--lava_snp_list` (e.g. HapMap3 w_hm3.snplist); `--lava_exclude_mhc` (`extra.in_mhc`); `extra` has
  p_bonferroni/q_fdr/n_tests (merge_results.py --adjust-p, only in METHOD_LAVA's merge). Statuses: ok,
  univ_filtered, trait_dropped_in_locus, estimate_out_of_bounds, bivar_error, locus_not_processed,
  no_snps_in_locus, excluded_mhc. `--lava_univ_thresh` default 0.05 (LAVA's); docs recommend 0.05/n_loci
  for genome-wide screens.
- SumHer (LDAK 6.1, `--methods sumher`): LDAK 6 writes `SE` not `SD`, can't read gzipped tagging files
  (module gunzips), defaults to the multiplicative-inflation model (we pass `--genomic-control NO`).
  LDAK's current pre-computed tagging files use rsIDs; older ones use GRCh37 CHR:BP ->
  `--sumher_snp_positions` only for those. `--calc-tagging` needs ~9 GB RAM by default (`--bit-size 400`
  lowers it).
- Popcorn (`--methods popcorn`, cross-ancestry pairs only): needs numpy<1.24 (np.bool) and six
  (pysnptools). Popcorn's p tests rg<1 -> kept in extra; `p` = rg!=0. Score file per ancestry pair
  (popcornScoreSources): --popcorn_cfiles CSV, --popcorn_cfile, or POPCORN_COMPUTE from
  --popcorn_ref[_<x>]; AMR pairs -> `admixed_ancestry`. POPCORN_COMPUTE/FIT export
  OPENBLAS_NUM_THREADS=1 and (x86_64) OPENBLAS_CORETYPE=Prescott: numpy's OpenBLAS otherwise picks
  kernels by CPU, and Popcorn's sign(c) bias correction turns rounding into steps in the score file.
  With the pin, files are byte-identical on x86_64 and tests require identical files (docs/validation.md).
- MR (`--methods mr`, docs/mr.md): own table `mr/gencorr_mr_results.tsv` (`MR_RESULT_COLUMNS`, one row per
  exposure/outcome/estimator; kept out of the rg table, own cross/multi-ancestry status rows). Pairs
  expanded per `--mr_direction` (`both` default) by `mrOrderedPairs`; `makePairs` unchanged. Flow:
  EXPORT_MR_CLUMP (`--max-p`) -> MR_CLUMP (PLINK 1.9 per ancestry ref `--mr_clump_ref[_x]`) -> EXPORT_MR
  (format `mr`, union of instruments; SE=|BETA/Z| when missing, per-SD effects from Z/EAF/N without BETA,
  `# scale=` header line) -> MR_RUN per exposure (`bin/run_mr.R`, MendelianRandomization 0.10.0: IVW
  default model, Egger t-dist, weighted median, MBE, conmix with 10,000-step grid; seeds per
  exposure/outcome/estimator like run_lava.R; palindromes TwoSampleMR action 2) -> MR_SUMMARISE (LDSC
  sampling corr, FDR per estimator). Unit labels (extra.exposure/outcome_scale) come from samplesheet
  `effect_scale` (log_odds | linear; empty = log_odds when n_cases/samp_prev given); Neale UKB binary
  traits need `linear`. TwoSampleMR 0.7.14 cross-check: instruments/alignment/IVW/Egger identical;
  weighted median differs by design (weights).

### Containers (containers/, one Dockerfile each; its `docker build -t ghcr.io/...` line sets the tag)

- Public on ghcr.io: gencorr-tools:1.0.0 (Python helpers, MIT), gencorr-ldsc:3.0.1-128f996,
  gencorr-ldak:6.1, gencorr-popcorn:1.0.0-20a29e8, gencorr-mr:0.10.0-1.90b6.21 (GPL-3.0; amd64).
- gencorr-lava:0.1.5-e729a24 (LAVA_RUN only) is built locally and in CI, never pushed (see Rules).
  LAVA is installed from the commit's source archive, not install_github (anonymous GitHub API limit).
- conda only for SumHer and MR; LDSC, LAVA and Popcorn are container only.

## Testing / validation (docs/validation.md, docs/bigagwas_comparison.md)

- Principle: oracle tests — the reference is always the original tool run directly.
- Python unit + oracle tests: `pytest tests/python` with a venv first on PATH (scripts are called as
  `python3`); oracle tests skip unless the tools are on PATH; MR oracle tests run inside the MR image.
  nf-test: module, function and pipeline tests (`--profile +docker`).
- nf-core tools: `nf-core pipelines lint`, `nf-core modules lint --all --local` (from the repo root).
  Module warnings about the private container, custom meta keys, underscores in names and
  `process_single`+`process_long` are expected.
- CI: nf-test (7 shards × Nextflow 25.10.4 and latest) builds every image from containers/ into the
  Actions cache (`.github/actions/build-images`) and runs docker only; linting runs on PRs and pushes to
  dev/master. The nf-core "download" check fails while gencorr-lava is unpublished.
  pre-commit excludes `tests/python/fixtures/` (raw tool outputs).
- Pipeline tests download test data from raw.githubusercontent.com; GitHub can throttle it, which makes
  Nextflow hang on staging. Check speed with curl first.
- nf-test snapshots must contain only machine-independent values (identical under pandas 2.2.3 and 3.0.5).
- `tests/data/` is committed (`.gitignore` ignores only top-level `/data/`). `.git/info/exclude` may hide
  samplesheet_*.csv: add test samplesheets with `git add -f`.
- BigaGWAS comparison kit: `tests/bigagwas/`. Jobs 966/967/971/972 agree (differences explained:
  SNP set, LAVA version, Monte Carlo noise, OR==1 sign handling in LAVA's own reader). SumHer vs job 974
  (LDAK 5.2, CHR:BP tagging file, --genomic-control YES): gencorr (LDAK 6.1, rsID tagging file) identical
  to all 6 printed decimals. Its example data (ieu-a-25 T2D, ieu-a-9 CHD) is Metabochip, not genome-wide:
  plumbing tests only, LDSC not valid on it. Its own LAVA scripts are not public, so its settings are
  partly unknown.

## Rules

- Never commit user data: `biga_*` dirs, `results*`, `*.tar`, `test_out/`, `work/`, `.nextflow.log*`.
- LAVA is "All rights reserved" (repo, paper and lab page have no licence): the image
  `ghcr.io/mauricioroza/gencorr-lava:0.1.5-e729a24` (LAVA_RUN only) must never be pushed; never add LAVA
  to another image.
- Commits authored as `Mauricio Roza <113365401+mauricioroza@users.noreply.github.com>`.
- Keep this file free of machine-specific paths and personal notes: they go in `CLAUDE.local.md`.
