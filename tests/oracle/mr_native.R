#!/usr/bin/env Rscript
# Oracle for bin/run_mr.R: MendelianRandomization called directly, as in its
# documentation, on the instruments run_mr.R used (its .mr_instruments.tsv,
# rows with used = TRUE). Settings are the ones docs/mr.md lists; the seeds and
# the conmix grid step are read from run_mr.R's extra so the bootstrap draws
# are the same.
#
#   mr_native.R <instruments.tsv> <outcome> <seed_median> <seed_mode> <conmix_step> <out.tsv>
library(MendelianRandomization)
a <- commandArgs(trailingOnly = TRUE)
d <- read.delim(a[1], colClasses = c(SNP = "character"))
d <- d[d$outcome == a[2] & d$used, ]
inp <- mr_input(bx = d$beta_exposure, bxse = d$se_exposure, by = d$beta_outcome, byse = d$se_outcome)
ivw <- mr_ivw(inp)                                  # model "default"
egg <- mr_egger(inp, distribution = "t-dist")
med <- mr_median(inp, weighting = "weighted", iterations = 10000, seed = as.integer(a[3]))
mbe <- mr_mbe(inp, weighting = "weighted", stderror = "delta", iterations = 10000, seed = as.integer(a[4]))
cmx <- mr_conmix(inp, CIStep = as.numeric(a[5]))
out <- data.frame(
    estimator = c("ivw", "egger", "weighted_median", "weighted_mode", "conmix"),
    estimate  = c(ivw@Estimate, egg@Estimate, med@Estimate, mbe@Estimate, cmx@Estimate),
    se        = c(ivw@StdError, egg@StdError.Est, med@StdError, mbe@StdError, NA),
    p         = c(ivw@Pvalue, egg@Pvalue.Est, med@Pvalue, mbe@Pvalue, cmx@Pvalue),
    ci_low    = c(ivw@CILower, egg@CILower.Est, med@CILower, mbe@CILower, min(cmx@CILower)),
    ci_high   = c(ivw@CIUpper, egg@CIUpper.Est, med@CIUpper, mbe@CIUpper, max(cmx@CIUpper)),
    intercept = c(NA, egg@Intercept, NA, NA, NA),
    q         = c(ivw@Heter.Stat[1], NA, NA, NA, NA))
write.table(out, a[6], sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
