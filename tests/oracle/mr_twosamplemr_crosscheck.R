#!/usr/bin/env Rscript
# One-off cross-check of gencorr's MR (bin/run_mr.R) against TwoSampleMR
# (MRCIEU), the most used MR package, on the same exports and instruments.
# Not part of the automated suite (TwoSampleMR is not packaged for CRAN/conda);
# the results are recorded in docs/validation.md.
#
#   mr_twosamplemr_crosscheck.R <dir> <exposure> <outcome> [<outcome> ...]
#
# <dir> holds <trait>.mr.tsv (export_sumstats.py format 'mr'), <exposure>.clumped
# and <exposure>.mr_results.tsv / .mr_instruments.tsv from run_mr.R.
#
# Compared
#   * harmonise_data(action = 2) vs run_mr.R's alignment: same SNPs kept, same
#     signs (TwoSampleMR's default palindrome tolerance 0.08 = --mr_eaf_tolerance)
#   * mr(): IVW (TwoSampleMR's mr_ivw is always multiplicative random effects,
#     as run_mr.R with 4+ SNPs), MR-Egger (t distribution in both), weighted
#     median (different weights: TwoSampleMR second-order, MendelianRandomization
#     first-order) and weighted mode (TwoSampleMR's own bootstrap, no seed)
suppressPackageStartupMessages(library(TwoSampleMR))
a <- commandArgs(trailingOnly = TRUE)
dir <- a[1]; exposure <- a[2]; outcomes <- a[-(1:2)]
rd <- function(t) read.delim(file.path(dir, paste0(t, ".mr.tsv")), comment.char = "#",
                             colClasses = c(SNP = "character"))
cl <- read.table(file.path(dir, paste0(exposure, ".clumped")), header = TRUE)
x <- rd(exposure); x <- x[x$SNP %in% cl$SNP, ]
if (!"EAF" %in% names(x)) x$EAF <- NA
exp_dat <- format_data(x, type = "exposure", snp_col = "SNP", beta_col = "BETA", se_col = "SE",
                       effect_allele_col = "A1", other_allele_col = "A2", eaf_col = "EAF",
                       pval_col = "P", samplesize_col = "N")
exp_dat$exposure <- exposure; exp_dat$id.exposure <- exposure
ours <- read.delim(file.path(dir, paste0(exposure, ".mr_results.tsv")), quote = "")   # extra is JSON
inst <- read.delim(file.path(dir, paste0(exposure, ".mr_instruments.tsv")))
set.seed(1)
for (o in outcomes) {
    y <- rd(o)
    if (!"EAF" %in% names(y)) y$EAF <- NA
    out_dat <- format_data(y[y$SNP %in% x$SNP, ], type = "outcome", snp_col = "SNP", beta_col = "BETA",
                           se_col = "SE", effect_allele_col = "A1", other_allele_col = "A2",
                           eaf_col = "EAF", pval_col = "P", samplesize_col = "N")
    out_dat$outcome <- o; out_dat$id.outcome <- o
    h <- harmonise_data(exp_dat, out_dat, action = 2)
    keep_tsmr <- sort(h$SNP[h$mr_keep])
    mine <- inst[inst$outcome == o, ]
    keep_ours <- sort(mine$SNP[mine$used])
    cat("\n=====", exposure, "->", o, "\n")
    cat("instruments kept: TwoSampleMR", length(keep_tsmr), " gencorr", length(keep_ours),
        " identical:", identical(keep_tsmr, keep_ours), "\n")
    both <- intersect(keep_tsmr, keep_ours)
    hb <- h[match(both, h$SNP), ]; mb <- mine[match(both, mine$SNP), ]
    cat("max |beta.outcome difference| after alignment:",
        max(abs(hb$beta.outcome - mb$beta_outcome)), "\n")
    r <- mr(h, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode"))
    map <- c("Inverse variance weighted" = "ivw", "MR Egger" = "egger",
             "Weighted median" = "weighted_median", "Weighted mode" = "weighted_mode")
    r$estimator <- map[r$method]
    g <- ours[ours$outcome == o, c("estimator", "estimate", "se", "p")]
    cmp <- merge(r[, c("estimator", "b", "se", "pval")], g, by = "estimator")
    names(cmp) <- c("estimator", "b_TwoSampleMR", "se_TwoSampleMR", "p_TwoSampleMR",
                    "b_gencorr", "se_gencorr", "p_gencorr")
    print(format(cmp, digits = 6), row.names = FALSE)
    eg <- mr_pleiotropy_test(h)
    cat("Egger intercept: TwoSampleMR", signif(eg$egger_intercept, 6), " gencorr",
        signif(jsonlite::fromJSON(ours$extra[ours$outcome == o & ours$estimator == "egger"])$intercept, 6), "\n")
    het <- mr_heterogeneity(h, method_list = "mr_ivw")
    cat("IVW Q: TwoSampleMR", signif(het$Q, 6), " gencorr",
        signif(jsonlite::fromJSON(ours$extra[ours$outcome == o & ours$estimator == "ivw"])$q, 6), "\n")
    st <- directionality_test(h)
    cat("Steiger: TwoSampleMR correct =", st$correct_causal_direction, " p =", signif(st$steiger_pval, 4),
        "| gencorr correct =", jsonlite::fromJSON(ours$extra[ours$outcome == o & ours$estimator == "ivw"])$steiger_correct_direction,
        " p =", signif(jsonlite::fromJSON(ours$extra[ours$outcome == o & ours$estimator == "ivw"])$steiger_p, 4), "\n")
}
cat("\nTwoSampleMR", as.character(packageVersion("TwoSampleMR")),
    "| MendelianRandomization", as.character(packageVersion("MendelianRandomization")), "\n")
