# gencorr — notes for Claude

Nextflow (nf-core template) pipeline for global and local genetic correlation (LDSC + LAVA)
for the Genis group. Owner: GitHub `mauricioroza`,
repo `mauricioroza/gencorr` (public; this file is published with it), working branch `dev`
(also `master`, `TEMPLATE`).

Goals: reproducible, testable, well documented; results checkable against the original tools;
new methods easy to add. A Rust rewrite was considered and rejected (stats run inside LDSC/LAVA;
the slow part of such platforms is rsID mapping, which this pipeline avoids by design).

Docs/code framing: BigaGWAS (BIGA) is mentioned ONLY in the acknowledgement (README Credits,
CITATIONS "Related work") and where its results were used to compare/test gencorr
(docs/bigagwas_comparison.md incl. its "Known differences in defaults" table, docs/validation.md
comparison sections, tests/bigagwas/, compare_results.py `bigagwas_ldsc` format). Don't describe gencorr
as replacing or following it anywhere else (docs, help texts, code comments). The notes below
mention it only as a comparison reference.

## Environment (WSL)

- Repo lives in WSL Ubuntu: `/home/rozam/gencorr` (Windows: `\\wsl.localhost\Ubuntu\home\rozam\gencorr`).
- Run git, nextflow, nf-test, docker, python **inside WSL** (`wsl.exe -d Ubuntu -- bash script.sh`).
  Windows-side git fails with "dubious ownership". Quoting through PowerShell → wsl breaks easily;
  write a small script and run it with bash instead.
- Editing files through the Windows `\\wsl.localhost\...` path drops the executable bit: after editing
  anything in `bin/`, run `chmod +x bin/<script>` in WSL (otherwise tasks fail with exit 126).
- nf-test's `-c` is the nf-test config, not a Nextflow config; it cannot take `local.config`.
- WSL has ~7.5 GB RAM: always run with `-c local.config` (resourceLimits cpus 4, memory 6.GB, time 4.h).
- nf-test on Nextflow ≥ 26 needs `NXF_SYNTAX_PARSER=v1` (nf-test wrappers only; pipeline doesn't), e.g.
  `NXF_SYNTAX_PARSER=v1 nf-test test --tag modules_local --profile +docker`.
- Boolean params: with the default (v2) parser `--x false` on the CLI arrives as the String "false"
  (truthy); under NXF_SYNTAX_PARSER=v1 (nf-test) it is a real Boolean. Always test
  `params.x.toString() == 'true'`, never `params.x ? ...`. Guarded by tests/python/test_cli_options.py
  (`GENCORR_NEXTFLOW_TESTS=1`). Template's monochrome_logs still has this (cosmetic).
  Same for numbers: `--min_info 0.9` arrives as the String "0.9"; cast before comparing
  (`(params.x as double) > 0`). The first real VM run failed on this (2026-11-25).
- Keep code Nextflow strict-syntax clean (`nextflow lint` = 0 errors; runs on 25.10 and 26.10.5):
  no implicit `it`, no `switch`/`for` in workflow code, unused closure params prefixed `_`.

## Architecture (see docs/design.md, docs/extending.md)

- Harmonized input contract `HARMONIZED_COLUMNS`: SNP CHR BP A1 A2 Z BETA SE P N EAF INFO. Methods read only this.
- Results table `RESULT_COLUMNS`: one row per (method, trait1, trait2, locus), explicit `status`,
  method-specific values in JSON `extra` column. `MERGE_RESULTS` validates schema, rejects duplicates.
- `methodRegistry()` records each method's required references and conda support.
- Each method = one `METHOD_<NAME>` subworkflow (`take: ch_harmonized, ch_pairs, refs` / `emit: results`).
  Candidates (HDL, SumHer, Popcorn, HDL-L) and the merge checklist are in docs/extending.md.
- `bin/harmonize_sumstats.py`: column synonyms (STAT never auto-mapped), Z from z → p → beta/se,
  OR → ln OR, N from column → `--n` → cases+controls; drops non-SNVs, A1==A2, missing Z/N, all copies of
  duplicates, optionally ambiguous; per-trait QC JSON (incl. lambda_gc). Reads releases as
  downloaded (2026-12-02): PGC vcf.tsv (`##` lines skipped), Neale round 2 (layout `neale`, split
  `variant`, needs `--rsid_map_grch37`), FinnGen (`rsids`), N from 2*NEFFDIV2 or Nca+Nco columns;
  rsID mapping builds keys per chromosome (full Neale file ~10.8 GB peak, HARMONIZE has 12 GB). Byte-reproducible output
  (gzip mtime 0, `%.8g`) — preserve this. Memory: load_input reads only mapped columns (numerics
  parsed while reading, CHR/alleles shared strings), filters use one keep mask; 9.5M rows ~4.4 GB.
- LDSC = CBIIT/ldsc Python 3 port (branch ldsc313 @128f996, logs "Version 3.0.1"; BigaGWAS uses 1.0.1,
  same estimates, docs/ldsc.md), image `ghcr.io/mauricioroza/gencorr-ldsc:3.0.1-128f996`, container only
  (registry conda_ok false). munge with merge-alleles (`--signed-sumstats Z,0`,
  `--chunksize 500000`, kept from 1.0.1 whose pandas 0.20.3 `isin` was O(n*m) on >1M rows), h2
  (observed + liability when n_cases/n_controls/pop_prev given), batched `--rg` (`ldsc_rg_batch_size=50`),
  summary step also builds the sample-overlap matrix from intercepts (used by LAVA).
- LAVA 0.1.5 pinned at commit e729a24 (BigaGWAS uses 0.1.0 — known difference). `bin/run_lava.R`:
  loci chunked (`lava_loci_per_chunk=250`); per-(locus,trait1,trait2) seeds so results are chunk-invariant;
  adaptive Monte Carlo (1e4→1e5→1e6); `--lava_snp_set pairwise|joint`; `--lava_overlap ldsc`;
  `--lava_snp_list` (e.g. HapMap3 w_hm3.snplist, matches BigaGWAS); loci with no shared SNPs skipped as
  `no_snps_in_locus`. Statuses: ok, univ_filtered, trait_dropped_in_locus, estimate_out_of_bounds,
  bivar_error, locus_not_processed, no_snps_in_locus.
- MR (`--methods mr`, branch `mr`, 2026-12-08; docs/mr.md): own table `mr/gencorr_mr_results.tsv`
  (`MR_RESULT_COLUMNS`, one row per exposure/outcome/estimator; registry `results: 'mr'` keeps it out of
  the rg table and makes its own cross/multi-ancestry status rows). Pairs expanded per `--mr_direction`
  (`both` default) by `mrOrderedPairs`; `makePairs` unchanged. Flow: EXPORT_MR_CLUMP (`--max-p`) ->
  MR_CLUMP (PLINK 1.9 per ancestry ref `--mr_clump_ref[_x]`) -> EXPORT_MR (format `mr`, union of
  instruments; SE=|BETA/Z| when missing, per-SD effects from Z/EAF/N without BETA, `# scale=` header
  line) -> MR_RUN per exposure (`bin/run_mr.R`, MendelianRandomization 0.10.0: IVW default model,
  Egger t-dist, weighted median, MBE, conmix with 10,000-step grid; seeds per exposure/outcome/estimator
  like run_lava.R; palindromes TwoSampleMR action 2) -> MR_SUMMARISE (LDSC sampling corr, FDR per
  estimator). Image `ghcr.io/mauricioroza/gencorr-mr:0.10.0-1.90b6.21` (GPL, public OK, amd64 only;
  pushed to ghcr.io 2026-12-08, digest sha256:7c8d2f89…; public since 2026-12-08).
  Unit labels (extra.exposure/outcome_scale) come from samplesheet `effect_scale` (log_odds | linear;
  empty = log_odds when n_cases/samp_prev given); Neale UKB binary traits need `linear` (2026-12-10).
  `--mr_pval` is a string param (CLI `5e-8` stays text, schema rejects it
  as number). Oracle tests run inside the MR image (no R locally). TwoSampleMR 0.7.14 cross-check:
  instruments/alignment/IVW/Egger identical; weighted median differs by design (weights).
- QC: `--min_info` / `--min_maf` (0 = off; drop when value ≤ threshold, keep missing, warn if column absent).
- Pair modes: all, target, pairs (self-pairs rejected, reversed duplicates removed).

## Testing / validation (docs/validation.md, docs/bigagwas_comparison.md)

- Principle: oracle tests — the reference is always the original tool run directly.
- Python unit + oracle: 99 tests (`tests/python`; the oracle tests skip unless LDSC/LAVA are on PATH).
  Run with the venv active: `source ~/venvs/gencorr/bin/activate && pytest tests/python` (scripts are
  called as `python3`, so the venv must be first on PATH). nf-test: module (34), function (9),
  pipeline (6).
- nf-core tools 4.2.1 is in `~/venvs/gencorr`: `nf-core pipelines lint`, `nf-core modules lint --all --local`
  (run from the repo root). Module warnings about the private container, custom meta keys, underscores in
  names and `process_single`+`process_long` are expected for this private pipeline.
- Test data is downloaded from raw.githubusercontent.com on every pipeline test; GitHub can throttle it
  (seen 2026-11-07, ~150 KB/s), which makes Nextflow hang on staging. Check speed with curl first.
- nf-test snapshots must contain only machine-independent values (identical under pandas 2.2.3 and 3.0.5).
- SumHer vs BigaGWAS job 974 (2traits SumHer on job 971's T2D x CHD, LDAK 5.2, CHR:BP tagging file,
  --genomic-control YES): gencorr (LDAK 6.1, rsID tagging file) identical to all 6 printed decimals.
- BigaGWAS comparison kit: `tests/bigagwas/`. Jobs 966/967/971/972 agree (differences explained:
  SNP set, LAVA version, Monte Carlo noise, OR==1 sign handling in LAVA's own reader).
- BigaGWAS example data (ieu-a-25 T2D, ieu-a-9 CHD) is Metabochip, not genome-wide: plumbing tests only,
  LDSC not valid on it.

## Rules

- Never commit user data: `biga_*` dirs, `results*`, `*.tar`, `test_out/`, `work/`, `.nextflow.log*`.
- LAVA is "All rights reserved" (repo, paper and lab page checked 2026-12-11: no licence): the image
  `ghcr.io/mauricioroza/gencorr-lava:0.1.5-e729a24` (LAVA_RUN only) must never be pushed; never add LAVA
  to another image. `gencorr-tools:1.0.0` (Python helpers only, since 2026-12-11) is public.
- Commits authored as `Mauricio Roza <113365401+mauricioroza@users.noreply.github.com>`.

## Status (as of 2026-11-08)

- On dev and pushed: module nf-tests; parse_ldsc log-order fix (samp_prev/pop_prev were NA when the
  .h2_liab.log was read first); local modules aligned with nf-core specs ($args, full version reporting,
  nf-core-format meta.yml, dependency tags). `nf-core modules lint`: 0 failures.
- Full suite passes locally in Docker (nf-test 0.9.5, Nextflow 26.10.5): 31 module, 6 function,
  5 pipeline tests; pytest 60 passed / 6 skipped. CI still pins NFT_VER 0.9.4.
- Popcorn (`--methods popcorn`, cross-ancestry pairs only; registry `cross_ancestry: true`): image
  `ghcr.io/mauricioroza/gencorr-popcorn:1.0.0-20a29e8` (GPL-3.0; pushed to ghcr.io 2026-11-09). Needs
  numpy<1.24 (np.bool) and six (pysnptools). Popcorn's p tests rg<1 -> kept in extra; `p` = rg!=0.
  Container-only (conda_ok false). Test data: Popcorn repo test files at the pinned commit + score file
  tests/data/popcorn. `.git/info/exclude` hides samplesheet_*.csv: add test samplesheets with `git add -f`.
- SumHer (LDAK 6.1, `--methods sumher`): image `ghcr.io/mauricioroza/gencorr-ldak:6.1`
  from containers/gencorr-ldak (GPL-3.0; pushed to ghcr.io 2026-11-09). LDAK 6 writes `SE` not `SD`,
  can't read gzipped tagging files (module gunzips), defaults to multiplicative-inflation model (we pass
  `--genomic-control NO` like BigaGWAS). LDAK's current pre-computed tagging files (downloaded 2026-11-09)
  use rsIDs; older ones (BigaGWAS) use GRCh37 CHR:BP -> `--sumher_snp_positions` only for those. `--calc-tagging` needs ~9 GB RAM by default: use `--bit-size 400` in WSL.
- Ancestry: samplesheet `ancestry` EUR (default), EAS, AFR, SAS, AMR, MULTI (supportedAncestries in utils);
  refs `--<ref>` for EUR, `--<ref>_<x>` otherwise (ancestryParam; ldsc_ld_prefix/split_by_chr per ancestry
  via ancestrySetting, for whole-genome Pan-UKB files). Same-ancestry pairs go to LDSC/LAVA/SumHer;
  cross-ancestry pairs become `cross_ancestry` rows (gencorr.nf notEstimatedRow) and go to Popcorn; MULTI
  (multi-ancestry meta-analysis) is harmonized only, its pairs are `multi_ancestry` for every method.
- Popcorn score file per ancestry pair (popcornScoreSources): --popcorn_cfiles CSV, --popcorn_cfile, or
  POPCORN_COMPUTE from --popcorn_ref[_<x>]. AMR pairs -> `admixed_ancestry`. Raw popcorn compute
  depends on numpy's OpenBLAS kernel (chosen by CPU) and thread count; Popcorn's sign(c) bias correction
  turns rounding into steps in col 10 (Haswell/Zen kernels max 0.052; one AWS-hosted CI runner 7.8 and
  even within-pop scores off). Since 2026-12-11 POPCORN_COMPUTE/FIT export OPENBLAS_NUM_THREADS=1 and
  (x86_64) OPENBLAS_CORETYPE=Prescott: byte-identical on x86_64 and ~7x faster; tests/data/popcorn was
  recomputed so (pgi 0.5195128) and tests require identical files. The laptop CPU is reported as
  Prescott by OpenBLAS 0.3.20 anyway (unknown model). Details: docs/validation.md.
- Results column `confidence` (trusted/low/not_interpretable) for global ok rows, computed in
  gencorr_common.validate_results (h2 z 4/2, |rg|<=1, SE<0.3, LDSC mean chi2 1.02). Design came from the
  research report `reports/MDD cross ancestry genetic correlation.md` (local only, not committed).
- Genome builds: all methods match variants by rsID and take positions from their references, so
  sumstats need rsIDs, not a particular build. Files without rsIDs get them from an rsID map
  (samplesheet `build`, `--rsid_map_grch37/38`; `.bim` or CHR/BP/SNP/A1/A2 table). No liftover.
- GWAS Catalog accessions in samplesheet `sumstats` (GCST\d+ -> meta.gwas_catalog, resolveSumstats in utils):
  GWASCATALOG_FETCH (bin/fetch_gwascatalog.py, stdlib only incl. a small reader for the Catalog's
  -meta.yaml) -> HARMONIZE_SUMSTATS 4th input source_info JSON (provenance in qc.json `source`; N fallback
  only when the metadata lists ONE sample group of the samplesheet ancestry; real studies list the same
  sample twice (GCST90002409) or 'NR' ancestry (GCST004131), so sums are never used). Old hm_ files: hm_ alleles+effects
  used together. `--gwascatalog_cache` (storeDir), `--gwascatalog_base` (mirror/local folder; tests use
  synthetic tests/data/gwascatalog). BigaGWAS's OpenGWAS route is dead (old URLs 404, API needs JWT
  since 2024-05); its Neale/FinnGen/PGC sources are server-local copies.
- `tests/data/` is committed (`.gitignore` ignores only top-level `/data/`); it was missing on
  GitHub before 2026-11-09.
- Remaining nf-core gaps (warnings only): no meta.yml/tests for subworkflows method_ldsc/method_lava;
  nf-core utils subworkflows have updates; template TODOs; manifest.diagram; ro-crate.
- Images on ghcr.io (2026-11-09): gencorr-ldak:6.1 (47 MB compressed) and gencorr-popcorn:1.0.0-20a29e8
  (225 MB); both public since 2026-12-08 (GPL-3.0; gencorr-mr too).
  Since 2026-12-11 LAVA is in its own image gencorr-lava:0.1.5-e729a24 (never pushed; installed from the
  commit's archive, not install_github, which hits the anonymous GitHub API limit) and gencorr-tools:1.0.0
  is Python only (python:3.12.3-slim, all deps pinned, same versions as the old 0.1.0) and public.
  Pushing needs `gh auth refresh -s write:packages` + `gh auth token | docker login ghcr.io -u mauricioroza
--password-stdin`, run by the user in the Ubuntu terminal (not sudo, not PowerShell).
- Branch `ldsc-py3` (2026-11-16): LDSC 1.0.1 removed; the CBIIT Python 3 port (Python 3.13, numpy 2.4.3,
  pandas 2.3.3, `containers/gencorr-ldsc`, GPL-3.0) is the only LDSC. Image pushed to ghcr.io 2026-12-08 (digest sha256:1ca680cb…, public).
  Commit f307c1d still had both (`--ldsc_impl original|py3`, conditional includeConfig: strict config
  forbids `if` blocks). Upstream tests run at image build (`run_upstream_tests.sh`: 164 passed,
  3 deselected). Identical to 1.0.1 on BigaGWAS data (job 972 exact) except p printing: new pandas rounds the
  summary-table p to 4 decimals, so parse_ldsc.py reads the pair's `P:` line. Details: docs/ldsc.md.
- CI (2026-11-17): nf-test and linting also run on pushes to dev/master (README badges). nf-test builds
  the four images from containers/ into the Actions cache (`.github/actions/build-images`, never pushed:
  LAVA licence) and runs docker only. pre-commit excludes `tests/python/fixtures/` (raw tool outputs).
  No real genome-wide run yet.
- External audit (2026-11-17, ARM VM): reproduced the test snapshot exactly. Fixed on dev
  2026-11-18 (uncommitted at time of writing): SAIGE/PLINK 2/REGENIE/BOLT allele layouts
  (`detect_layout`, tests/python/test_input_layouts.py; `r2` no longer INFO); samplesheet id
  forbids `__`/trailing `_`, colmap forbids `'`; LAVA `extra` gets p_bonferroni/q_fdr/n_tests
  (merge_results.py --adjust-p, only in METHOD_LAVA's merge); overlap matrix PD check
  (parse_ldsc warns, run_lava.R stops); Popcorn Dockerfile compiles on arm64; README ARM note.
  test_cli_options.py: save_* checks run with ldsc,lava only; the SumHer check skips without
  the LDAK image.
- After the first real run's external review (2026-11-26, on dev): all-missing
  INFO/EAF column now warns; `confidence` coverage rules (snp_fraction <0.5 not_interpretable,
  LDSC block_coverage <0.9 low; bin/ldsc_coverage.py in LDSC_H2; thresholds are gencorr's own);
  LAVA `extra.in_mhc` + `--lava_exclude_mhc` (status excluded_mhc); samplesheet `samp_prev`
  (LDSC/Popcorn liability; LAVA still needs n_cases/n_controls). `--lava_univ_thresh` default kept at 0.05
  (LAVA default), docs recommend 0.05/n_loci for genome-wide screens.
- BigaGWAS's own LAVA scripts (specific_lava.R, 2traits.R, lava_pgc.R) are not public, so its settings are
  partly unknown.

## Possible next steps (only with the user's go-ahead)

1. First real genome-wide pair (e.g. MDD × another trait). Expect ~1.5–3.5 CPU-hours per pair for LAVA.
   Remote compute is still to be found (Pelle/UPPMAX was the user's old SU job: no longer available;
   docs/usage.md §5 is a generic SLURM example).
2. Ask the LAVA authors (contact: Christiaan de Leeuw, per the lab's LAVA page) for an open licence, so
   gencorr-lava could be public (and the nf-core "download" CI test could pass).
3. `lava/gencorr.lava_native.tsv` output in LAVA/BigaGWAS column layout.
4. Option to skip FRQ in LDSC munge; LAVA 0.1.0 container variant (exact BigaGWAS reproduction).
5. Another method (HDL or HDL-L) via docs/extending.md.
