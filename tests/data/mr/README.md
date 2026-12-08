# MR test fixtures

- `bmi.clumped`: the 19 index variants of PLINK 1.9 clumping of the LAVA vignette
  bmi GWAS (pinned LAVA commit, see `conf/test.config`) against LAVA's `g1000_test`
  reference with the pipeline defaults (p < 5e-8, r2 0.001, 10,000 kb). Only CHR,
  SNP and BP (1000 Genomes GRCh37 positions) are kept; no summary statistics.
- `bmi.instruments.snplist`: the same SNP IDs, the `--snp-list` for the
  `EXPORT_SUMSTATS` format `mr` in the `MR_RUN` module test.

Regenerate with the `MR_CLUMP` module (or `nextflow run . -profile test,docker
--methods mr --mr_clump_ref <LAVA g1000_test URL>`, file `mr/clumping/bmi.clumped`).
