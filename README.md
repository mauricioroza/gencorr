# mauricioroza/gencorr

[![GitHub Actions CI Status](https://github.com/mauricioroza/gencorr/actions/workflows/nf-test.yml/badge.svg)](https://github.com/mauricioroza/gencorr/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/mauricioroza/gencorr/actions/workflows/linting.yml/badge.svg)](https://github.com/mauricioroza/gencorr/actions/workflows/linting.yml)
[![Python tests](https://github.com/mauricioroza/gencorr/actions/workflows/python-tests.yml/badge.svg)](https://github.com/mauricioroza/gencorr/actions/workflows/python-tests.yml)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25107302.svg)](https://doi.org/10.5281/zenodo.25107302)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.1-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.1)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with apptainer](https://img.shields.io/badge/run%20with-apptainer-1d355c.svg?labelColor=000000)](https://apptainer.org/)

Global, local and cross-ancestry **genetic correlation**, and Mendelian
randomization, from GWAS summary statistics: a reproducible Nextflow pipeline
(nf-core template) that runs LDSC, SumHer, LAVA, Popcorn and
MendelianRandomization on any set of traits and returns tidy results tables.

```
   __ _  ___ _ __   ___ ___  _ __ _ __
  / _` |/ _ \ '_ \ / __/ _ \| '__| '__|
 | (_| |  __/ | | | (_| (_) | |  | |
  \__, |\___|_| |_|\___\___/|_|  |_|
  |___/   genetic correlation + Mendelian randomization
```

|                    | method                                  | tool                                                                                                                                       | what you get                                                                                                      |
| ------------------ | --------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------ | ----------------------------------------------------------------------------------------------------------------- |
| **global**         | genome-wide rg                          | [LDSC](https://github.com/bulik/ldsc) (Python 3 port [CBIIT/ldsc](https://github.com/CBIIT/ldsc), [docs/ldsc.md](docs/ldsc.md))            | rg, SE, p per trait pair; observed- and liability-scale h2 per trait                                              |
| **global**         | genome-wide rg, LDAK heritability model | [SumHer](https://dougspeed.com/genetic-correlations/) (LDAK 6.1)                                                                           | rg, SE, p per trait pair; h2 and coheritability                                                                   |
| **cross-ancestry** | rg between GWAS of two ancestries       | [Popcorn](https://github.com/brielin/popcorn) (commit `20a29e8`)                                                                           | rg (genetic impact or effect), SE, p; h2 in each population                                                       |
| **local**          | rg per genomic locus                    | [LAVA](https://github.com/josefin-werme/LAVA) 0.1.5 (commit `e729a24`)                                                                     | local rho, 95% CI, p per pair and locus; local h2 per trait                                                       |
| **causal**         | two-sample Mendelian randomization      | [MendelianRandomization](https://cran.r-project.org/package=MendelianRandomization) 0.10.0 + PLINK 1.9 clumping ([docs/mr.md](docs/mr.md)) | causal effect per direction: IVW, MR-Egger, weighted median/mode, contamination mixture; Q, Steiger, F; own table |

- **Checked against the original tools.** Oracle tests run LDSC and LAVA
  directly and require the same numbers from the pipeline
  ([validation](docs/validation.md)).
- **Fast.** Variants are matched by the rsIDs already in the files (no dbSNP
  lookup or liftover), LAVA loci run in parallel chunks and empty loci are
  skipped.
- **Reproducible.** Every tool version is pinned, LAVA's Monte Carlo steps are
  seeded per (locus, pair), and result files are byte-identical on re-runs
  (only tool logs differ, by their timestamps).
- **Nothing disappears.** Pairs and loci that could not be estimated stay in
  the table with a `status` explaining why.
- **Says how far to trust an estimate.** Every global rg gets a `confidence`
  tier from its h2 z-scores, SE and how much of the genome the GWAS covers, so
  a targeted-array or exome-only file does not pass as a genome-wide result.
- **Extensible.** Every method reads the same harmonized input and writes the
  same table, so adding another method (e.g. HDL or HDL-L) is one subworkflow
  ([docs/extending.md](docs/extending.md)).

## How it works

![gencorr metro map: GWAS summary statistics (files, URLs or GWAS Catalog accessions, with an optional rsID map) are harmonized, then same-ancestry pairs run through LDSC and SumHer (global rg) and LAVA (local rg, corrected with LDSC's sample-overlap matrix), cross-ancestry pairs through Popcorn (cross-ancestry rg), and everything is merged into gencorr_results.tsv with a confidence tier per global estimate; Mendelian randomization (clumped instruments, five estimators) runs on same-ancestry pairs in both directions, reports LDSC's sample-overlap estimate per pair, and writes its own gencorr_mr_results.tsv](docs/images/gencorr_metro_map.svg)

1. **Harmonize** each GWAS once (downloading it first when given as a GWAS
   Catalog accession): column names are detected automatically
   (SNP/rsid/MarkerName, A1/effect_allele, BETA/OR/LogOR, SE, P, Z, N, …),
   OR becomes ln OR, a signed Z is derived, and duplicates, non-SNVs and
   unusable rows are removed, plus optional INFO/MAF filters. A QC report per
   trait records every decision, including filters that could not be applied.
2. **LDSC** munges, estimates h2 per trait (and how much of its LD score
   reference the trait covers) and rg for every pair, and builds the
   sample-overlap matrix from its intercepts.
3. **SumHer** (optional) estimates global rg with LDAK's heritability model,
   and **Popcorn** (optional) estimates rg for cross-ancestry pairs (any two of
   EUR, EAS, AFR, SAS), from given score files or ones it computes from PLINK
   references.
4. **LAVA** tests every pair in each of LAVA's 2,495 GRCh37 loci, corrected for
   sample overlap by default. Bonferroni and FDR-adjusted p-values cover every
   test of the run, and loci in the extended MHC are flagged (or skipped with
   `--lava_exclude_mhc`).

   _Sample overlap_ means the original GWAS shared participants (e.g. UK Biobank
   in both). Their estimation errors are then correlated, which inflates rg.
   LDSC's cross-trait intercepts measure this from the summary statistics alone
   (no individual-level data needed); LDSC corrects itself, and gencorr passes
   the intercepts to LAVA as its overlap matrix (`--lava_overlap ldsc`; `none`
   to switch off).

5. **Merge** checks every table against one schema, rates every global
   estimate (`confidence`) and writes `gencorr_results.tsv`.
6. **Mendelian randomization** (optional, `--methods mr`) clumps each exposure's
   genome-wide significant variants, aligns them in the outcome and estimates
   the causal effect with several methods that rest on different assumptions,
   in both directions of each same-ancestry pair. MR is directional, so it has
   its own table, `mr/gencorr_mr_results.tsv` ([docs/mr.md](docs/mr.md)).

## Quick start

**1. Requirements:** [Nextflow](https://www.nextflow.io/) ≥ 25.10.4 and Docker,
Apptainer or Singularity.

**2. For LAVA, build its image once.** LAVA's licence (_All rights reserved_)
does not allow a public image, so `ghcr.io/mauricioroza/gencorr-lava:0.1.5-e729a24`
is not published: build it locally from
[containers/gencorr-lava](containers/gencorr-lava/Dockerfile) under that name
(only needed with `--methods lava`, which is in the default):

```bash
docker build -t ghcr.io/mauricioroza/gencorr-lava:0.1.5-e729a24 containers/gencorr-lava
```

All other images are published on ghcr.io and pulled automatically: the helper
scripts' runtime `ghcr.io/mauricioroza/gencorr-tools:1.0.0` (Python, MIT) and the
LDSC, SumHer, Popcorn and Mendelian randomization images
(`ghcr.io/mauricioroza/gencorr-ldsc:3.0.1-128f996`,
`ghcr.io/mauricioroza/gencorr-ldak:6.1`,
`ghcr.io/mauricioroza/gencorr-popcorn:1.0.0-20a29e8`,
`ghcr.io/mauricioroza/gencorr-mr:0.10.0-1.90b6.21`, all GPL). Their recipes are
in [containers/](containers/). If a pull fails (`denied` / `unauthorized`),
build all of them locally under the same names:

```bash
for d in tools:1.0.0 ldsc:3.0.1-128f996 ldak:6.1 popcorn:1.0.0-20a29e8 mr:0.10.0-1.90b6.21 lava:0.1.5-e729a24; do
  docker build -t ghcr.io/mauricioroza/gencorr-$d containers/gencorr-${d%%:*}
done
```

**ARM64 (Apple Silicon, Graviton, Ampere):** LDSC, LAVA and Popcorn build and
run natively. LDAK (SumHer) is only distributed for x86_64, so either leave
`sumher` out of `--methods` or build and run that image with
`--platform linux/amd64` (emulated, slower). The same holds for PLINK 1.9 in
the MR image, which is built for `linux/amd64`.

**3. Check your setup** on the bundled test data (4 traits, 6 pairs, a few minutes):

```bash
nextflow run mauricioroza/gencorr -profile test,docker --outdir test_out
```

**4. Real run** (use `-profile apptainer` on a cluster):

```bash
nextflow run mauricioroza/gencorr -profile docker \
    --input samplesheet.csv --outdir results \
    --ldsc_ld /refs/eur_w_ld_chr --ldsc_merge_alleles /refs/w_hm3.snplist \
    --lava_ref /refs/lava-ukb/lava-ukb-v1.1 \
    --min_maf 0.01 --min_info 0.9
```

Where to download the LD scores, SNP list and LAVA reference:
[docs/usage.md § Reference data](docs/usage.md#3-reference-data).

### Samplesheet

One row per trait; only `id` and `sumstats` are required:

```csv
id,sumstats,n,n_cases,n_controls,pop_prev,samp_prev,colmap,build,ancestry,label
bmi,/data/bmi.txt.gz,,,,,,,,,Body mass index
mdd,/data/mdd.tsv.gz,,,,0.15,0.5,,GRCh37,EUR,Major depression (effective N)
scz,/data/scz.txt,,53386,77258,0.01,,"Z=STAT",GRCh38,EUR,Schizophrenia
t2d,GCST000028,,,,,,,,,Type 2 diabetes (GWAS Catalog)
```

- `sumstats` is a path, a URL, or a **GWAS Catalog accession** (`GCST…`): the
  study's harmonised file is downloaded and md5-checked, and its sample size
  is used when `n` is empty and the study has one sample group, of the trait's ancestry
  ([details](docs/usage.md#gwas-catalog-studies)).
- `n` is used only when the file has no N column.
- `n_cases`/`n_controls` mark a binary trait (LAVA case/control model, N fallback);
  with `pop_prev` you also get liability-scale h2. When the file's N is an
  _effective_ N (as in PGC files), give `samp_prev` `0.5` instead of the counts,
  as for `mdd` above.
- `colmap` overrides column detection, e.g. `Z=STAT`. `STAT` is never mapped
  automatically, because it is not always a Z-score.
- `build` (`GRCh37` default, or `GRCh38`) and `ancestry` (`EUR` default, `EAS`,
  `AFR`, `SAS`, `AMR`, or `MULTI` for multi-ancestry meta-analyses) are optional per-trait columns, so one samplesheet can mix builds and
  ancestries (see [Good to know](#good-to-know)). `build` matters only for files
  without rsIDs: here `scz` would use `--rsid_map_grch38` and the others
  `--rsid_map_grch37`.

### Common options

| option                    | default     |                                                                                                                                                    |
| ------------------------- | ----------- | -------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--methods`               | `ldsc,lava` | any of `ldsc`, `lava`, `sumher`, `popcorn`, `mr`. With `lava` but not `ldsc`, also set `--lava_overlap none` (the default overlap comes from LDSC) |
| `--pair_mode`             | `all`       | `all` pairs; `target --targets mdd,scz` = each target vs all others (one vs group); `pairs --pairs pairs.csv` = listed pairs only                  |
| `--min_maf`, `--min_info` | off         | variant QC for all methods; `0.01` / `0.9` recommended                                                                                             |
| `--lava_snp_list`         | all SNPs    | e.g. `w_hm3.snplist` (HapMap3 SNPs only)                                                                                                           |
| `--lava_univ_thresh`      | `0.05`      | local h2 p-value both traits must pass before a pair is tested; for genome-wide screens use 0.05/number of loci (e.g. 2e-5)                        |
| `--lava_exclude_mhc`      | `false`     | skip loci overlapping `--lava_mhc_region` (extended MHC, default `6:25000000-34000000`, GRCh37); always flagged as `extra.in_mhc`                  |

All parameters: [docs/usage.md](docs/usage.md) or
`nextflow run mauricioroza/gencorr --help --show_hidden`.

## Outputs

```
results/
├── gencorr_results.tsv     all methods, one row per (method, trait pair, locus)
├── harmonized/             QC report per trait
├── ldsc/                   per-trait h2 and coverage, sample-overlap matrix, LDSC logs
├── lava/                   LAVA rows (with adjusted p), local h2 per locus and trait
├── sumher/, popcorn/       SumHer and Popcorn rows and logs (when run)
├── mr/                     Mendelian randomization table, instruments, clumping (when run)
└── pipeline_info/          exact software versions, parameters, run reports
```

`gencorr_results.tsv`, main columns (all columns: [docs/output.md](docs/output.md)):

| method | scope  | trait1 | trait2 | locus | rg   | rg_se | rg_ci_low | rg_ci_high | p      | confidence | status        | extra           |
| ------ | ------ | ------ | ------ | ----- | ---- | ----- | --------- | ---------- | ------ | ---------- | ------------- | --------------- |
| ldsc   | global | bmi    | mdd    | NA    | 0.11 | 0.07  | …         | …          | 0.11   | trusted    | ok            | {"gcov_int": …} |
| lava   | local  | bmi    | mdd    | 464   | 0.51 | NA    | 0.27      | 0.81       | 1.1e-4 | NA         | ok            | {"r2": …}       |
| lava   | local  | bmi    | mdd    | 100   | NA   | NA    | NA        | NA         | NA     | NA         | univ_filtered | …               |

`status` is `ok` when there is an estimate; otherwise it says why not
(`univ_filtered`, `no_snps_in_locus`, `ldsc_error`, `estimate_out_of_bounds`, …).
For global estimates, `confidence` (`trusted`, `low`, `not_interpretable`) says
whether the estimate can be read: it checks the h2 z-scores, the SE, LDSC's
mean χ² and the share of the method's reference SNPs (and, for LDSC, of the
genome) each GWAS covers ([rules](docs/output.md#the-standard-results-table)).
For LAVA, judge significance on `extra.q_fdr` or `extra.p_bonferroni`, not the
raw `p`.
Read the file in R with `read.delim("gencorr_results.tsv", quote = "")` and the
JSON `extra` column with `jsonlite::fromJSON`.

## Good to know

- **Genome build:** variants are matched by rsID, so summary statistics on
  GRCh37 or GRCh38 work without liftover if they have rsIDs. Files without
  rsIDs (`1:12345:A:G`-style IDs) get them from an rsID map for their build.
  The build is set per trait in the samplesheet `build` column (empty means
  GRCh37). `--rsid_map_grch37` and `--rsid_map_grch38` give one map per build,
  and each trait uses the map for its own build, so GRCh37 and GRCh38 files can
  be mixed in one run. Give only the maps your files need
  ([details](docs/usage.md#genome-build-and-rsids)).
- **Ancestry:** set `ancestry` (`EUR` default, `EAS`, `AFR`, `SAS`, `AMR`) per
  trait in the samplesheet. Each same-ancestry pair runs with that ancestry's
  references (`--ldsc_ld`/`--lava_ref` for EUR, `--ldsc_ld_<x>`/`--lava_ref_<x>`
  otherwise, e.g. `--ldsc_ld_afr`); cross-ancestry pairs are estimated by
  Popcorn (`--methods popcorn`) and reported by the other methods with status
  `cross_ancestry`. A multi-ancestry meta-analysis (`MULTI`) is harmonized but
  not analysed, because no LD reference matches it
  ([details](docs/usage.md#ancestry)). For European data the LAVA authors
  recommend their UK Biobank reference over 1000 Genomes.
- **conda:** LDSC (the Python 3 port), LAVA and Popcorn have no conda package,
  so `-profile conda` is accepted only for `--methods sumher` and/or `mr` (not
  yet tested). Use Docker, Apptainer or Singularity for the others.
- **Clusters:** see [docs/usage.md § SLURM](docs/usage.md#5-running-on-a-slurm-cluster)
  for a SLURM config. `-resume` works as usual; changing a LAVA option re-runs
  only LAVA.
- **Cloud VM:** [docs/cloud_oci.md](docs/cloud_oci.md) sets up one Oracle Cloud
  VM (scripts in `cloud/oci/`).
- **Status:** v0.1.0, the first release (see [CHANGELOG.md](CHANGELOG.md)). Validated on the LAVA vignette and
  other example data. A first full genome-wide run (20 traits, 19 pairs; LDSC,
  SumHer and LAVA on all 2,495 loci) completed in about 6 hours on a 10-vCPU
  cloud VM (59 CPU-hours, almost all LAVA).

## Testing

215 Python tests, 44 nf-test module tests, 20 function tests and 11 pipeline
tests, including _oracle_ tests that run LDSC, LAVA and MendelianRandomization
directly and check that the pipeline gives the same numbers. `nf-core pipelines lint` and
`nf-core modules lint` report no failures. How to run them:
[docs/validation.md](docs/validation.md).

## Documentation

|                                                       |                                                                         |
| ----------------------------------------------------- | ----------------------------------------------------------------------- |
| [usage.md](docs/usage.md)                             | samplesheet, all parameters, reference data, running on a SLURM cluster |
| [cloud_oci.md](docs/cloud_oci.md)                     | running on an Oracle Cloud VM: setup step by step, with reasons         |
| [output.md](docs/output.md)                           | every output file and column, status values                             |
| [mr.md](docs/mr.md)                                   | Mendelian randomization: steps, defaults, effect units, results         |
| [ldsc.md](docs/ldsc.md)                               | the LDSC Python 3 port: version, image, comparison with LDSC 1.0.1      |
| [design.md](docs/design.md)                           | design decisions and their reasons                                      |
| [validation.md](docs/validation.md)                   | test layers and how to run them                                         |
| [bigagwas_comparison.md](docs/bigagwas_comparison.md) | comparison with BIGA results, used to test the pipeline                 |
| [extending.md](docs/extending.md)                     | adding a new method, step by step                                       |
| [CONTRIBUTING.md](docs/CONTRIBUTING.md)               | conventions and checks before a pull request                            |

## Credits and citation

Written by MR (Genis).

We thank the developers of [BIGA](https://bigagwas.org) (Li et al. 2023,
[10.1101/2023.04.28.538585](https://doi.org/10.1101/2023.04.28.538585)): its
results were used to compare and test gencorr's results
([docs/bigagwas_comparison.md](docs/bigagwas_comparison.md)).

If you use gencorr, please cite it with the version you ran: every release is
archived on Zenodo, [10.5281/zenodo.25107302](https://doi.org/10.5281/zenodo.25107302)
(all versions; the record lists each version's own DOI, v0.1.0 is
[10.5281/zenodo.25107303](https://doi.org/10.5281/zenodo.25107303)). Also cite the tools it runs: LDSC
(Bulik-Sullivan et al. 2015, [10.1038/ng.3211](https://doi.org/10.1038/ng.3211);
[10.1038/ng.3406](https://doi.org/10.1038/ng.3406)), LAVA (Werme et al. 2022,
[10.1038/s41588-022-01017-y](https://doi.org/10.1038/s41588-022-01017-y)),
SumHer (Speed & Balding 2019,
[10.1038/s41588-018-0279-5](https://doi.org/10.1038/s41588-018-0279-5)),
Popcorn (Brown et al. 2016,
[10.1016/j.ajhg.2016.05.001](https://doi.org/10.1016/j.ajhg.2016.05.001)),
MendelianRandomization (Yavorska & Burgess 2017,
[10.1093/ije/dyx034](https://doi.org/10.1093/ije/dyx034)), PLINK 1.9 (Chang et
al. 2015, [10.1186/s13742-015-0047-8](https://doi.org/10.1186/s13742-015-0047-8)),
Nextflow and nf-core. Full list: [CITATIONS.md](CITATIONS.md).
