# Validation and tests

The question the tests answer is _"does the pipeline compute what LDSC and LAVA
compute?"_. The trusted reference is always the original tool, run directly.
You don't need to read the pipeline code to trust it: the comparisons are
short, readable scripts.

## Test layers

| layer                | command                                                                 | what it proves                                                                                                                                                                                                                                                                                                                                               | runtime |
| -------------------- | ----------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | ------- |
| unit (Python)        | `pytest tests/python -k "not oracle"`                                   | harmonizer rules (column detection, Z derivation, filters, N fallback, rsID mapping, byte-identical reruns); GWAS Catalog lookup and metadata; LDSC, SumHer and Popcorn output parsing matches the numbers in real tool output; schema checks; comparison tool                                                                                               | 20 s    |
| **LDSC oracle**      | `pytest tests/python/test_ldsc_oracle.py`                               | raw file → `munge_sumstats.py` → `ldsc --rg` (what you do by hand) gives **identical** rg/se/z/p/intercepts to the pipeline route; batching pairs into one `--rg` call changes nothing                                                                                                                                                                       | 2 min   |
| **LAVA oracle**      | `pytest tests/python/test_lava_oracle.py`                               | `bin/run_lava.R` gives **identical** rho, CIs, p and local h2 to LAVA called as in its vignette (`tests/oracle/lava_native.R`); splitting loci into chunks changes nothing; harmonized input vs LAVA reading raw files: same SNPs/statuses, rg within 1e-4 (explained below)                                                                                 | 15 min  |
| **MR oracle**        | `pytest tests/python/test_mr_oracle.py` (in the `gencorr-mr` image)     | `bin/run_mr.R` gives **identical** estimates, SEs, CIs, p, Egger intercept and Q to MendelianRandomization called directly (`tests/oracle/mr_native.R`); allele alignment equals an independent Python implementation; Steiger equals scipy; results do not depend on which other outcomes are analysed; instruments are pairwise independent (plink `--r2`) | 1 min   |
| module (nf-test)     | `nf-test test --tag modules_local`                                      | each of the 17 local modules on its own, with small real inputs: output layout, the numbers the tool reports (LDSC summary lines; LAVA status, n SNPs, K and rho per locus), error paths (duplicated estimates rejected), and the `stub:` block                                                                                                              | 10 min  |
| function (nf-test)   | `nf-test test subworkflows/local/utils_nfcore_gencorr_pipeline/tests/`  | pair construction for all/target/pairs modes, samplesheet checks (e.g. `pop_prev` needs a sample prevalence), per-ancestry references, Popcorn score-file sources, error cases                                                                                                                                                                               | 40 s    |
| pipeline (nf-test)   | `nf-test test tests/default.nf.test tests/mr.nf.test --profile +docker` | full test profile succeeds (MR in `tests/mr.nf.test`); row counts; snapshot of every (method, pair, locus, status, rg to 3 decimals) and of the software versions; `-stub` wiring; mixed-ancestry routing (same-ancestry pairs estimated, cross-ancestry pairs `cross_ancestry`, joint LAVA groups per ancestry); target + joint mode                        | 20 min  |
| command-line options | `GENCORR_NEXTFLOW_TESTS=1 pytest tests/python/test_cli_options.py`      | `--option false` / `true` typed on the command line reach the tools as false / true, under Nextflow's default syntax parser (nf-test needs `NXF_SYNTAX_PARSER=v1`, which hides this case); runs `-profile test,docker -stub` twice                                                                                                                           | 3 min   |
| nf-core lint         | `nf-core pipelines lint` and `nf-core modules lint --all --local`       | template conformance; every module's `meta.yml` matches its channels (official schema)                                                                                                                                                                                                                                                                       | 1 min   |

### Running the Python tests

The scripts in `bin/` are started as `python3 …`, so the environment with
pandas/numpy/scipy must be **first on `PATH`**, not only the one running pytest.
Use a virtual environment with the container's pins:

```bash
python3 -m venv ~/venvs/gencorr
~/venvs/gencorr/bin/pip install pandas==2.2.3 numpy==2.2.2 scipy==1.15.1 pytest nf-core
source ~/venvs/gencorr/bin/activate      # every new shell
pytest tests/python                      # oracle tests skip unless LDSC / LAVA are on PATH
```

**Module tests** live next to each module (`modules/local/<name>/tests/main.nf.test`
and `.snap`), as in nf-core/modules. Their inputs are the LAVA vignette files
(pinned commit, `params.lava_test_data` in `tests/nextflow.config`),
`tests/data/` and the LDSC log fixtures in `tests/python/fixtures/ldsc`.
Modules that need upstream output build it in a `setup` block (for example
`LDSC_RG` runs harmonize → export → munge first). Run a single module with
its tag:

```bash
NXF_SYNTAX_PARSER=v1 nf-test test --tag ldsc/rg --profile +docker
```

Snapshots hold only values that are deterministic across machines: md5 of our
own outputs (nf-test hashes `.gz` files on their uncompressed content), LDSC's
printed summary lines, and LAVA rho rounded to 3 decimals. Module snapshots
record only the tool's own version (`ldsc 3.0.1`, `lava 0.1.5`), so they hold
with conda, Docker or tools on `PATH`. The **pipeline** snapshot also records
`pipeline_info/gencorr_software_versions.yml` (nf-core template), which includes
the Python and R builds; it holds for Docker/Apptainer and for conda because the
`environment.yml` files pin exactly what the image ships (Python 3.12.3,
pandas 2.2.3, numpy 2.2.2, scipy 1.15.1, R 4.4.2), but not with arbitrary tools
on `PATH`. The LAVA module test runs without sample overlap, so its rho values
differ from the pipeline snapshot, which uses the LDSC overlap matrix.

**Nextflow ≥ 26 and nf-test:** the pipeline itself is written in Nextflow's
strict syntax (`nextflow lint .` reports no errors) and runs on 26.x as is. nf-test
(checked with 0.9.3–0.9.5), however, generates wrapper scripts with syntax the
strict parser rejects. Run nf-test with the legacy parser:

```bash
NXF_SYNTAX_PARSER=v1 nf-test test tests/default.nf.test --profile +docker
```

nf-test's own `-c` option is the _nf-test_ config file, not a Nextflow config,
so it cannot pass `local.config`; the test config (`tests/nextflow.config`) is
used instead.

**Test data download:** the test profile fetches the LAVA vignette files from
`raw.githubusercontent.com` on every run. When GitHub throttles anonymous
downloads, Nextflow waits indefinitely while staging them and the test appears
to hang. Check the speed first, e.g.
`curl -o /dev/null -w '%{speed_download}\n' <one of the URLs in tests/data/samplesheet.csv>`.

Oracle tests need `ldsc.py`/`munge_sumstats.py` and R with LAVA on `PATH`, and
are skipped otherwise. The LDSC image contains pytest, so the LDSC oracle tests
run inside it ([ldsc.md](ldsc.md#tests-inside-the-image)). **The
`gencorr-tools` image does not contain pytest** yet, so the LAVA oracle tests
need it added to `containers/gencorr-tools/Dockerfile` at the next image
version, or a machine with LAVA installed.

## Popcorn score files: BLAS and reproducibility

`popcorn compute` sums products of standardized genotypes with numpy, whose
bundled OpenBLAS (0.3.20 in `gencorr-popcorn:1.0.0-20a29e8`) picks a kernel
by CPU and splits work over all visible cores. Different kernels or thread
counts round differently (about 1e-13 in the LD scores). Popcorn's bias
correction for the cross-population score, `c - sign(c)·(1-|c|)/√((N1-2)(N2-2))`,
amplifies that: when a product `c` is zero or near zero, its sign can change
with rounding. On the test panels (N = 500 per population) this shows up as
steps of 1/498 or 2/498 per flip. Measured on Popcorn's test panels
(43,898 SNPs) against one reference run (Intel Core Ultra 7 255HX, which
OpenBLAS 0.3.20 does not recognise and runs with the Prescott kernel,
20 threads):

| OpenBLAS kernel, threads                | within-pop. scores, max diff | cross-pop. score: SNPs differing, max diff | time    |
| --------------------------------------- | ---------------------------- | ------------------------------------------ | ------- |
| Prescott, 20 (reference)                | 0                            | 0                                          | 74 s    |
| Prescott, 1                             | 1.6e-13                      | 444, 0.016                                 | 10 s    |
| Prescott, 2 / 4                         | 1.4e-13                      | 455 / 468, 0.016                           | 8 s     |
| Haswell or Zen, 1 or 20 (= OCI EPYC VM) | 5e-13                        | 3,595, 0.052                               | 10–77 s |
| Sandybridge / Nehalem / Core2, 20       | 9e-14                        | 3, 0.004                                   | 90 s    |
| unknown (GitHub runner on AWS, 4 CPUs)  | 0.11                         | 7.8 max (mean 0.0056)                      |         |

rg on the test data moves in the 6th decimal between such files (0.5195109,
0.5195128, 0.5195093). The last row is the one CI job, out of 14, that failed
the module test's tolerances (2026-12-11, the only one hosted on AWS; the
Azure-hosted ones passed). It differed already in the within-population
scores, which have no `sign()` step, so its BLAS kernel computed different
numbers, not only a different rounding; a GitHub runner also gave rg 0.5204
instead of 0.5195 in the pipeline test earlier. `popcorn fit` alone moves only
by about 1e-15 between kernels.

gencorr therefore runs `POPCORN_COMPUTE` and `POPCORN_FIT` with
`OPENBLAS_NUM_THREADS=1` and, on x86_64, `OPENBLAS_CORETYPE=Prescott`:

- the same bytes on every run (checked: repeated runs, and numpy's own
  AVX/AVX2 code switched off with `NPY_DISABLE_CPU_FEATURES`, give the same md5);
- the same bytes on every x86_64 CPU: Prescott is plain SSE3 code that every
  x86_64 CPU runs. In OpenBLAS 0.3.20 the only cache-dependent setting of that
  kernel is the row block size (`dgemm_p`, from the L2 size), which does not
  change the order in which each product is summed (`dgemm_q` is a constant);
- faster: one thread took 10 s instead of 74 s here, because the work is
  many small vector products, where threads cost more than they save; the
  module requests one CPU anyway (`process_single`).

`tests/data/popcorn/EUR_EAS.test.cscore.gz` is made with the same settings
(`tests/data/make_test_data.sh`). The POPCORN_COMPUTE module test requires
identical output, and the pipeline test requires the computed file to equal it.
Popcorn run directly on its raw test files with this score file gives pgi
0.5195128 (SE 0.153961). On arm64, OpenBLAS uses other kernels, so score files
there can differ from x86_64 ones in the same small steps.

## Status of the test suite

**v0.1.0, 2026-12-11:**

- Python (WSL2 Ubuntu, venv as above): **191 pass, 24 skipped** (215 collected;
  skipped = oracle tests without LDSC/LAVA/MendelianRandomization on `PATH`)
- CI on the release candidate (GitHub Actions, Docker, images built from
  `containers/`): nf-test module, function and pipeline tests, Python tests and
  nf-core lint pass
- `nf-core pipelines lint --release`: 284 passed, 0 failed
- MR: oracle tests in the `gencorr-mr` image and the TwoSampleMR cross-check
  ([below](#mendelian-randomization)), 2026-12-08

**2026-11-26, in Docker**, Nextflow 26.10.5, nf-test 0.9.5, WSL2 Ubuntu, after
the coverage, MHC and `samp_prev` changes:

- Python: **162 pass, 12 skipped** (174 collected; skipped = oracle tests
  without LDSC/LAVA on `PATH`)
- nf-test: pipeline tests **8/8**, function tests **16/16**, module tests of
  every changed module pass (harmonize, LDSC h2 and summarise, LAVA run);
  snapshots updated where the change was intended (new `ldsc_h2.tsv` columns,
  published `<id>.coverage.log`)
- `nf-core modules lint --all --local`: 659 passed, 0 failed
- BigaGWAS job 972 (LDSC) re-run: still identical at zero tolerance
- Genome-wide: a 20-trait run (LDSC, SumHer, LAVA on 2,495 loci) completed on
  a 10-vCPU VM; an external review recomputed its tables from the raw outputs
  without finding arithmetic errors

**2026-11-09, in Docker** (`--profile +docker`, `gencorr-tools:0.1.0` + LDSC
biocontainer), Nextflow 26.10.5, nf-test 0.9.5, WSL2 Ubuntu:

- nf-test module tests: **31/31 pass** (incl. rsID mapping of a GRCh38-style
  file, SumHer with LDAK 6.1, Popcorn); function tests **6/6**; pipeline tests
  **5/5** (`-profile test` with LDSC + LAVA + SumHer, `-stub`, mixed EUR + EAS
  ancestry, Popcorn on a EUR × EAS pair, target + joint), all with `--ci`
- Python: **60 pass, 6 skipped** (oracle tests: LDSC/LAVA not on `PATH`); the
  SumHer and Popcorn parsers are tested on real tool output
- Same numbers as the tools run by hand: SumHer bmi × depression rg -0.093256
  (SE 0.057574); Popcorn on its own EUR/EAS test data pgi 0.5195109 (SE 0.153961)
  through gencorr's harmonize + export vs Popcorn on the raw files (agree to 9 digits)
- `nf-core pipelines lint`: 248 passed, 0 failed; `nf-core modules lint`: 590 passed, 0 failed
  (remaining lint warnings are expected for a private pipeline: private
  container registry, custom meta keys, underscores in local module names)

**Earlier (first build), tools on `PATH`** (`-profile test,local_tools`),
Nextflow 25.10.6, nf-test 0.9.3, LDSC 1.0.1 (bioconda, Python 2.7.15),
LAVA 0.1.5 (`e729a24`) on R 4.3.3:

- Python: **41/41 pass** including both oracle layers (the 2 tests added since
  are unit tests)
- nf-test module, function and pipeline tests pass on Nextflow 25.10 and 26.10.5;
  module snapshots identical with pandas 2.2.3 and 3.0.5
- `-profile test` on 25.10 and 26.10.5: identical results at zero tolerance (66/66 rows)

Not yet run: Apptainer/Singularity (`-profile test,apptainer`) and the `conda`
profile (SumHer and MR only). Since 2026-11-17, CI runs nf-test with every image
built from `containers/` in the GitHub Actions cache (never pushed).

## Known, explained differences

| comparison                                                     | difference                                                                                                        | cause                                                                                                                                                                                  |
| -------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| LAVA on harmonized vs raw files                                | rg differs in the 5th decimal, local h2 by ~1e-4 relative, for traits given only as OR/LogOR                      | variants with OR exactly 1 (435 in the vignette depression file): LAVA's reader gives them sign −1 (`ifelse(OR > 1, 1, -1)`); the harmonizer gives Z = 0 because there is no direction |
| LDSC global rg vs BigaGWAS                                     | identical on job 972 (re-checked 2026-11-26); 4th-decimal difference on job 966                                   | same LDSC version and options; BigaGWAS' own harmonization can drop a few SNPs (966: 4)                                                                                                |
| LDSC 1.0.1 vs CBIIT/ldsc Python 3 port (used since 2026-11-16) | munged files, rg, se, z, h2, intercepts identical; p printed with 4 instead of 5 significant digits when p ≥ 5e-5 | the port's summary table rounds p to 4 decimals with current pandas; the parser reads the pair's `P:` line instead. See [ldsc.md](ldsc.md)                                             |
| LAVA vs BigaGWAS                                               | rho within 1e-7 to 1e-5 with `--lava_snp_list w_hm3.snplist`; p/CIs differ by Monte Carlo noise                   | see [bigagwas_comparison.md](bigagwas_comparison.md#6-results-on-the-test-jobs)                                                                                                        |
| MR weighted median vs TwoSampleMR                              | estimate differs (e.g. neuro → rheuma 1.946 vs 1.281); SE differs                                                 | different weights: MendelianRandomization (gencorr) uses first-order weights (β_X / SE_Y)², TwoSampleMR second-order weights; TwoSampleMR's bootstrap is not seeded                    |
| MR weighted mode vs TwoSampleMR                                | estimate identical; SE and p differ                                                                               | bootstrap SE (gencorr seeded, TwoSampleMR not) and p distribution (TwoSampleMR uses t with n − 1 df)                                                                                   |
| MR Steiger vs TwoSampleMR                                      | same direction in all pairs; p differs                                                                            | gencorr takes r² from BETA/SE (z² / (z² + N − 2)); TwoSampleMR from the reported P values, which are rounded in many files                                                             |

## Mendelian randomization

Two references, run on the LAVA vignette traits (bmi, neuro: continuous;
depression, rheuma: binary), instruments from PLINK clumping against LAVA's
`g1000_test` reference (p < 5e-8, r² 0.001, 10 Mb):

1. **MendelianRandomization itself** (automated, `tests/python/test_mr_oracle.py`):
   the same instruments passed to `mr_ivw`, `mr_egger`, `mr_median`, `mr_mbe`
   and `mr_conmix` by `tests/oracle/mr_native.R` give the pipeline's numbers to
   rel. 1e-8 (bootstrap estimators with the seeds in `extra`). The tests need R,
   MendelianRandomization and PLINK; run them in the image (it has no Python, so
   add it for the run):

   ```bash
   docker run --rm -v $PWD:/repo -w /repo ghcr.io/mauricioroza/gencorr-mr:0.10.0-1.90b6.21 bash -c \
     'apt-get update -qq && apt-get install -y -qq python3-pandas python3-scipy python3-pytest >/dev/null &&
      python3 -m pytest -p no:cacheprovider tests/python/test_mr_oracle.py tests/python/test_mr.py'
   ```

2. **TwoSampleMR 0.7.14** (one-off, 2026-12-08, `tests/oracle/mr_twosamplemr_crosscheck.R`;
   TwoSampleMR from r-universe in a throwaway container), exposures bmi and neuro
   against the three other traits (6 ordered pairs):

   | compared                                               | result                                                                                         |
   | ------------------------------------------------------ | ---------------------------------------------------------------------------------------------- |
   | instruments kept after `harmonise_data(action = 2)`    | identical sets in all 6 pairs (incl. palindromes dropped for missing EAF)                      |
   | aligned outcome effects                                | max \|difference\| 0                                                                           |
   | IVW estimate, SE, p                                    | identical to all printed digits (e.g. neuro → depression 1.094516, SE 0.135236, p 5.80258e-16) |
   | MR-Egger estimate, SE, p; Egger intercept; Cochran's Q | identical to all printed digits                                                                |
   | weighted mode estimate                                 | identical (SE/p differ, see the table above)                                                   |
   | weighted median                                        | differs by design (weights, see the table above)                                               |
   | Steiger direction                                      | same in all 6 pairs (p differs, see the table above)                                           |

## Comparing with BigaGWAS

`bin/compare_results.py` matches pairs order-insensitively, applies
per-column tolerances, and exits non-zero on failure (usable in CI).

### LDSC

1. Download the CSV of a BigaGWAS LDSC job (`Trait1, Trait2, rg, se, z, p_value, ...`).
2. Run gencorr on the same traits with `--pair_mode target --targets <trait1>`
   and the same LD scores (`--ldsc_ld`, `--ldsc_merge_alleles w_hm3.snplist`).
3. Map BigaGWAS names to your IDs (`biga_names.csv`: `reference_name,gencorr_id`) and compare:

```bash
bin/compare_results.py --test results/gencorr_results.tsv --method ldsc \
    --reference biga_ldsc.csv --reference-format bigagwas_ldsc \
    --trait-map biga_names.csv --report ldsc_vs_biga
```

Default tolerances: rg/se 2e-4 (two 4-decimal roundings), p 0.01 on the log10 scale.

### LAVA

Set the same parameters BigaGWAS used: `--lava_univ_thresh`,
`--lava_param_lim`, CIs/p on, the same LD reference and loci. From the job logs
of the test jobs (967, 971), BigaGWAS' **2-trait** LAVA form:

- restricts LAVA to a HapMap3-based SNP list → use `--lava_snp_list w_hm3.snplist`
- treats **all traits as continuous** ("All phenotypes treated as CONTINUOUS")
  → leave `n_cases`/`n_controls` empty in the samplesheet
- uses sample overlap 0 unless set in the job → `--lava_overlap none`
- runs LAVA 0.1.0 (gencorr: 0.1.5; no visible effect for continuous traits)

Still unknown, because the scripts are not in BigaGWAS' public code
(`specific_lava.R`, `2traits.R`, `lava_pgc.R`): the settings of its group
("massive") LAVA jobs, e.g. whether all group traits are loaded together
(`--lava_snp_set joint`).

```bash
bin/compare_results.py --test results/gencorr_results.tsv --method lava --only-ok \
    --reference biga_lava.tsv --reference-format custom \
    --colmap trait1=phen1,trait2=phen2,locus=locus,rg=rho,p=p \
    --tol rg=1e-3,p=0.2 --allow-missing --report lava_vs_biga
```

BigaGWAS writes `<job>_out_bivar.txt` as **comma**-separated; convert it to
tabs first (`sed 's/,/\t/g'`) and map its trait names with `--trait-map`.

With a different seed, LAVA's Monte Carlo p-values and CIs differ slightly
between any two runs, so compare p on the log scale with a loose tolerance.
`rg` (rho) is not simulated and should agree closely when settings match.

## Regenerating test data

`tests/data/ldsc/` (LD scores + allele list for the test reference) is built by
`tests/data/make_test_data.sh` (needs ldsc and plink2). Everything else in the
test profile is downloaded from the pinned LAVA commit at run time.
