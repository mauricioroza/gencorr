#!/usr/bin/env Rscript
# =============================================================================
# run_mr.R - two-sample Mendelian randomization for one exposure against one
#            or more outcomes (gencorr method 'mr', docs/mr.md)
#
# Usage:
#   run_mr.R --exposure bmi --exposure-file bmi.mr.tsv --exposure-binary FALSE
#            [--exposure-effect-scale auto|log_odds|linear]
#            --clumped bmi.clumped [--clump-log bmi.clump.log]
#            --outcomes outcomes.tsv --out bmi
#            [--ancestry EUR] [--estimators ivw,egger,weighted_median,weighted_mode,conmix]
#            [--palindromic infer] [--eaf-tolerance 0.08] [--steiger-filter FALSE]
#            [--exclude-mhc FALSE] [--mhc-region 6:25000000-34000000]
#            [--seed 20201231] [--iterations 10000]
#
#   --exposure-file / outcome files: export_sumstats.py format 'mr' (first line
#     "# gencorr mr export: scale=beta|standardized|none", then SNP A1 A2 BETA SE
#     Z P N SE_FROM_Z SCALE [EAF]).
#   --clumped: plink --clump output (.clumped); empty when the exposure has no
#     variant below the instrument threshold (or none in the LD reference).
#   --outcomes: TSV with columns id, file, binary [, effect_scale].
#   binary: the trait is binary (Steiger r2 on the observed scale is approximate).
#   effect_scale: the model behind the file's BETA, for the unit label
#     extra.exposure_scale / outcome_scale: log_odds (logistic; label log_odds),
#     linear (linear model, also binary traits analysed as 0/1 such as Neale
#     UKB; label beta), auto (default: log_odds when binary, else beta). Effects
#     derived from Z (export scale 'standardized') are labelled sd either way.
#
# Writes
#   <out>.mr_results.tsv      MR results (gencorr_common.MR_RESULT_COLUMNS)
#   <out>.mr_instruments.tsv  one row per (outcome, instrument): effects, alignment,
#                             Wald ratio, Steiger r2, leave-one-out IVW
#
# Steps for each exposure -> outcome pair
#   1. Instruments = clumped index SNPs (minus the MHC with --exclude-mhc TRUE).
#   2. Alignment to the exposure's effect allele: same alleles, swapped alleles
#      (sign flip), opposite strand (complement); anything else is dropped.
#      Palindromic SNPs (A/T, C/G): --palindromic drop removes them; 'infer'
#      (default) keeps them when both EAFs are known and more than
#      --eaf-tolerance away from 0.5, flipping when the EAFs are on opposite
#      sides of 0.5 (the rule of TwoSampleMR harmonise_data action = 2).
#   3. Steiger: per-SNP r2 = z^2 / (z^2 + N - 2) for exposure and outcome
#      (Hemani et al. 2017). With --steiger-filter TRUE, SNPs that explain more
#      variance in the outcome than in the exposure are removed. The direction
#      test (sum of r2, Fisher z) is always reported. For binary traits r2 on
#      the observed scale is an approximation (extra.steiger_binary_approx).
#   4. Estimators (MendelianRandomization 0.10.0):
#        ivw              mr_ivw(model = "default"): multiplicative random
#                         effects, fixed effect with < 4 SNPs (Burgess et al.
#                         2023 guidelines); 2+ SNPs
#        egger            mr_egger(distribution = "t-dist"); 3+ SNPs
#        weighted_median  mr_median(weighting = "weighted"); 3+ SNPs
#        weighted_mode    mr_mbe(weighting = "weighted", stderror = "delta"); 3+ SNPs
#        conmix           mr_conmix(), CI grid of 10,000 steps over the package's
#                         default range; reports a CI, no SE; 3+ SNPs
#        wald_ratio       by/bx, SE byse/|bx|: only when exactly 1 SNP is left
#      The bootstrap estimators are seeded per (exposure, outcome, estimator) from
#      --seed, so results do not depend on which task or order ran them.
# =============================================================================

suppressPackageStartupMessages(library(MendelianRandomization))

# ---------------------------------------------------------------- arguments --
parse_args <- function(argv) {
    if (length(argv) %% 2 != 0) stop("arguments must be --key value pairs")
    keys <- sub("^--", "", argv[c(TRUE, FALSE)])
    vals <- argv[c(FALSE, TRUE)]
    as.list(setNames(vals, keys))
}
opt <- parse_args(commandArgs(trailingOnly = TRUE))
get_opt <- function(key, default = NULL, required = FALSE) {
    if (!is.null(opt[[key]])) return(opt[[key]])
    if (required) stop("missing required argument --", key)
    default
}
as_flag <- function(x) toupper(x) %in% c("TRUE", "T", "1", "YES")

exposure        <- get_opt("exposure", required = TRUE)
exposure_file   <- get_opt("exposure-file", required = TRUE)
exposure_binary <- as_flag(get_opt("exposure-binary", "FALSE"))
exposure_effect_scale <- get_opt("exposure-effect-scale", "auto")
clumped_file    <- get_opt("clumped", required = TRUE)
clump_log       <- get_opt("clump-log", "")
outcomes_file   <- get_opt("outcomes", required = TRUE)
out_prefix      <- get_opt("out", required = TRUE)
ancestry        <- get_opt("ancestry", "EUR")
estimators      <- strsplit(get_opt("estimators", "ivw,egger,weighted_median,weighted_mode,conmix"), ",")[[1]]
palindromic     <- get_opt("palindromic", "infer")
eaf_tol         <- as.numeric(get_opt("eaf-tolerance", "0.08"))
steiger_filter  <- as_flag(get_opt("steiger-filter", "FALSE"))
exclude_mhc     <- as_flag(get_opt("exclude-mhc", "FALSE"))
mhc_region      <- get_opt("mhc-region", "6:25000000-34000000")
base_seed       <- as.numeric(get_opt("seed", "20201231"))
iterations      <- as.integer(get_opt("iterations", "10000"))

known_estimators <- c("ivw", "egger", "weighted_median", "weighted_mode", "conmix")
bad <- setdiff(estimators, known_estimators)
if (length(bad)) stop("unknown --estimators: ", paste(bad, collapse = ", "),
                      " (known: ", paste(known_estimators, collapse = ", "), ")")
if (!palindromic %in% c("infer", "drop")) stop("--palindromic must be infer or drop")
EFFECT_SCALES <- c("auto", "log_odds", "linear")
if (!exposure_effect_scale %in% EFFECT_SCALES)
    stop("--exposure-effect-scale must be auto, log_odds or linear, got ", exposure_effect_scale)
mhc <- regmatches(mhc_region, regexec("^(?:chr)?([0-9XYxy]+):([0-9]+)-([0-9]+)$", mhc_region, perl = TRUE))[[1]]
if (length(mhc) != 4) stop("--mhc-region must look like 6:25000000-34000000, got ", mhc_region)
mhc <- list(chr = toupper(mhc[2]), start = as.numeric(mhc[3]), stop = as.numeric(mhc[4]))

MIN_SNPS <- c(ivw = 2, egger = 3, weighted_median = 3, weighted_mode = 3, conmix = 3)
MR_COLUMNS <- c("method", "estimator", "exposure", "outcome", "n_snps", "estimate", "se",
                "ci_low", "ci_high", "p", "status", "extra")

# ------------------------------------------------------------------ helpers --
# Deterministic, platform-independent seed (same scheme as run_lava.R).
seed_for <- function(base, ...) {
    h <- 0
    for (code in utf8ToInt(paste(..., sep = "|"))) h <- (h * 31 + code) %% 2147483647
    as.integer((base + h) %% 2147483647)
}

json_value <- function(x) {
    if (is.null(x) || length(x) == 0) return("null")
    if (length(x) > 1) return(paste0("[", paste(vapply(x, json_value, ""), collapse = ","), "]"))
    if (is.na(x)) return("null")
    if (is.numeric(x) && !is.finite(x)) return("null")
    if (is.numeric(x) && x == round(x) && abs(x) < 1e15) return(format(x, scientific = FALSE, trim = TRUE))
    if (is.numeric(x)) return(format(signif(x, 10), digits = 10, scientific = TRUE, trim = TRUE))
    if (is.logical(x)) return(tolower(as.character(x)))
    paste0("\"", gsub("[\"\\\\\t\n]", "", as.character(x)), "\"")
}
to_json <- function(lst) {
    lst <- lst[!vapply(lst, is.null, logical(1))]
    paste0("{", paste0("\"", names(lst), "\":", vapply(lst, json_value, ""), collapse = ","), "}")
}

# export_sumstats.py 'mr' file -> list(scale, data)
read_mr_export <- function(path) {
    first <- readLines(path, n = 1)
    scale <- if (length(first) && grepl("^# gencorr mr export: scale=", first))
        sub("^# gencorr mr export: scale=", "", first) else NA_character_
    d <- read.delim(path, comment.char = "#", colClasses = c(SNP = "character", A1 = "character",
                    A2 = "character", SCALE = "character"), na.strings = "NA")
    if (!"EAF" %in% names(d)) d$EAF <- rep(NA_real_, nrow(d))
    list(scale = scale, data = d)
}

# plink .clumped -> data.frame(SNP, CHR, BP, P); whitespace-aligned, blank tail
read_clumped <- function(path) {
    if (!file.exists(path) || file.info(path)$size == 0)
        return(data.frame(SNP = character(), CHR = character(), BP = numeric()))
    d <- read.table(path, header = TRUE, stringsAsFactors = FALSE, colClasses = c(SNP = "character", CHR = "character"))
    data.frame(SNP = d$SNP, CHR = d$CHR, BP = as.numeric(d$BP), stringsAsFactors = FALSE)
}

# unit label of a trait's effects: export scale (beta | standardized | none) plus the
# samplesheet's effect_scale (auto | log_odds | linear); see the header
scale_label <- function(scale, binary, effect_scale = "auto") {
    if (is.na(scale) || scale == "none") return(NA_character_)
    if (scale == "standardized") return("sd")
    if (is.na(effect_scale) || effect_scale == "auto") return(if (binary) "log_odds" else "beta")
    if (effect_scale == "log_odds") "log_odds" else "beta"
}

COMP <- c(A = "T", T = "A", C = "G", G = "C")

# Align outcome rows to the exposure effect allele. Returns a data.frame with
# sign (+1/-1, NA = drop), palindromic flag and drop reason per instrument.
align <- function(e1, e2, o1, o2, fx, fy) {
    n <- length(e1)
    sign <- rep(NA_real_, n)
    reason <- rep(NA_character_, n)
    pal <- unname(COMP[e1] == e2)
    same <- o1 == e1 & o2 == e2
    swap <- o1 == e2 & o2 == e1
    strand_same <- o1 == COMP[e1] & o2 == COMP[e2]
    strand_swap <- o1 == COMP[e2] & o2 == COMP[e1]
    np <- !pal
    sign[np & (same | strand_same)] <- 1
    sign[np & (swap | strand_swap)] <- -1
    reason[np & is.na(sign)] <- "allele_mismatch"
    flipped_pal <- rep(FALSE, n)
    for (i in which(pal)) {
        if (!(same[i] || swap[i])) { reason[i] <- "allele_mismatch"; next }
        if (palindromic == "drop") { reason[i] <- "palindromic"; next }
        s <- if (same[i]) 1 else -1
        fyi <- if (s == 1) fy[i] else 1 - fy[i]
        if (is.na(fx[i]) || is.na(fyi)) { reason[i] <- "palindromic_no_eaf"; next }
        if (abs(fx[i] - 0.5) <= eaf_tol || abs(fyi - 0.5) <= eaf_tol) { reason[i] <- "palindromic_ambiguous"; next }
        if ((fx[i] < 0.5) != (fyi < 0.5)) { s <- -s; flipped_pal[i] <- TRUE }
        sign[i] <- s
    }
    data.frame(sign = sign, palindromic = pal, palindromic_flipped = flipped_pal,
               drop_reason = reason, stringsAsFactors = FALSE)
}

r2_from <- function(b, se, n) {
    z2 <- (b / se)^2
    z2 / (z2 + n - 2)
}

steiger_test <- function(r2x, r2y, nx, ny) {
    rx <- sqrt(sum(r2x)); ry <- sqrt(sum(r2y))
    n1 <- mean(nx); n2 <- mean(ny)
    z <- (atanh(rx) - atanh(ry)) / sqrt(1 / (n1 - 3) + 1 / (n2 - 3))
    list(steiger_r2_exposure = sum(r2x), steiger_r2_outcome = sum(r2y),
         steiger_correct_direction = rx > ry, steiger_p = 2 * pnorm(-abs(z)))
}

ivw_fit <- function(bx, bxse, by, byse) {
    mr_ivw(mr_input(bx = bx, bxse = bxse, by = by, byse = byse), model = "default")
}

# Default CI range of mr_conmix (mr_conmix-methods.R), split into 10,000 steps:
# the package default step of 0.01 is too coarse for effects measured per SD.
conmix_step <- function(bx, by, byse) {
    lo <- min((by - 2 * byse) / bx); hi <- max((by + 2 * byse) / bx)
    signif((hi - lo) / 10000, 6)
}

estimate_one <- function(est, inp, n, ids, bx, bxse, by, byse) {
    seed <- seed_for(base_seed, exposure, ids$outcome, est)
    res <- switch(est,
        ivw = {
            f <- mr_ivw(inp, model = "default")
            list(estimate = f@Estimate, se = f@StdError, ci_low = f@CILower, ci_high = f@CIUpper,
                 p = f@Pvalue, extra = list(rse = f@RSE))
        },
        egger = {
            f <- mr_egger(inp, distribution = "t-dist")
            list(estimate = f@Estimate, se = f@StdError.Est, ci_low = f@CILower.Est,
                 ci_high = f@CIUpper.Est, p = f@Pvalue.Est,
                 extra = list(distribution = "t-dist", intercept = f@Intercept,
                              intercept_se = f@StdError.Int, intercept_p = f@Pvalue.Int,
                              i2_gx = f@I.sq, egger_q = f@Heter.Stat[1], egger_q_p = f@Heter.Stat[2]))
        },
        weighted_median = {
            f <- mr_median(inp, weighting = "weighted", iterations = iterations, seed = seed)
            list(estimate = f@Estimate, se = f@StdError, ci_low = f@CILower, ci_high = f@CIUpper,
                 p = f@Pvalue, extra = list(iterations = iterations, seed = seed))
        },
        weighted_mode = {
            f <- mr_mbe(inp, weighting = "weighted", stderror = "delta", phi = 1,
                        iterations = iterations, seed = seed)
            list(estimate = f@Estimate, se = f@StdError, ci_low = f@CILower, ci_high = f@CIUpper,
                 p = f@Pvalue, extra = list(phi = 1, iterations = iterations, seed = seed))
        },
        conmix = {
            step <- conmix_step(bx, by, byse)
            f <- mr_conmix(inp, CIStep = step)
            intervals <- as.vector(rbind(f@CILower, f@CIUpper))
            list(estimate = f@Estimate, se = NA_real_, ci_low = min(f@CILower), ci_high = max(f@CIUpper),
                 p = f@Pvalue, extra = list(psi = f@Psi, ci_step = step, ci_intervals = intervals,
                                            n_valid = length(f@ValidSNPs)))
        })
    res
}

# ------------------------------------------------------------------- inputs --
exp_in  <- read_mr_export(exposure_file)
clumped <- read_clumped(clumped_file)
outcomes <- read.delim(outcomes_file, colClasses = "character")
if (!"effect_scale" %in% names(outcomes)) outcomes$effect_scale <- rep("auto", nrow(outcomes))
outcomes$effect_scale[is.na(outcomes$effect_scale) | outcomes$effect_scale == ""] <- "auto"
bad <- setdiff(outcomes$effect_scale, EFFECT_SCALES)
if (length(bad)) stop("--outcomes: effect_scale must be auto, log_odds or linear, got ", paste(bad, collapse = ", "))
n_top_missing_ref <- if (nzchar(clump_log) && file.exists(clump_log))
    sum(grepl("is missing from the main dataset, and is a top variant", readLines(clump_log))) else NA

in_mhc <- toupper(sub("^chr", "", clumped$CHR)) == mhc$chr & clumped$BP >= mhc$start & clumped$BP <= mhc$stop
n_mhc <- sum(in_mhc)
if (exclude_mhc) clumped <- clumped[!in_mhc, , drop = FALSE]

exp_d <- exp_in$data
inst <- merge(clumped, exp_d, by = "SNP", sort = TRUE)   # instruments with exposure effects
inst <- inst[order(inst$SNP), , drop = FALSE]

rows <- list()
inst_rows <- list()
add_row <- function(outcome, estimator, status, extra, n = NA, estimate = NA, se = NA,
                    ci_low = NA, ci_high = NA, p = NA) {
    rows[[length(rows) + 1]] <<- data.frame(method = "mr", estimator = estimator, exposure = exposure,
        outcome = outcome, n_snps = n, estimate = estimate, se = se, ci_low = ci_low,
        ci_high = ci_high, p = p, status = status, extra = to_json(extra), stringsAsFactors = FALSE)
}

for (k in seq_len(nrow(outcomes))) {
    outcome   <- outcomes$id[k]
    o_binary  <- as_flag(outcomes$binary[k])
    out_in    <- read_mr_export(outcomes$file[k])
    pair <- list(ancestry = ancestry,
                 exposure_scale = scale_label(exp_in$scale, exposure_binary, exposure_effect_scale),
                 outcome_scale = scale_label(out_in$scale, o_binary, outcomes$effect_scale[k]),
                 palindromic_mode = palindromic, eaf_tolerance = eaf_tol,
                 steiger_filter = steiger_filter, mhc_excluded = exclude_mhc, n_mhc_instruments = n_mhc,
                 clump_top_missing_in_ref = n_top_missing_ref, n_clumped = nrow(clumped))
    cat("==", exposure, "->", outcome, "\n")

    # pair-level reasons for no estimate
    status <- NA_character_
    if (identical(exp_in$scale, "none") || identical(out_in$scale, "none")) {
        status <- "no_effect_sizes"
        pair$no_effect_sizes <- c(if (identical(exp_in$scale, "none")) exposure,
                                  if (identical(out_in$scale, "none")) outcome)
    } else if (nrow(inst) == 0) {
        status <- "no_instruments"
    }
    if (!is.na(status)) {
        add_row(outcome, NA, status, pair)
        next
    }

    o <- out_in$data
    m <- merge(inst, o, by = "SNP", suffixes = c(".x", ".y"), sort = TRUE)
    m <- m[order(m$SNP), , drop = FALSE]
    pair$n_in_outcome <- nrow(m)
    pair$n_missing_in_outcome <- nrow(inst) - nrow(m)
    if (nrow(m) == 0) {
        add_row(outcome, NA, "no_instruments_in_outcome", pair)
        next
    }
    al <- align(m$A1.x, m$A2.x, m$A1.y, m$A2.y, m$EAF.x, m$EAF.y)
    by_aligned <- m$BETA.y * al$sign
    eafy_aligned <- ifelse(al$sign == 1, m$EAF.y, 1 - m$EAF.y)
    r2x <- r2_from(m$BETA.x, m$SE.x, m$N.x)
    r2y <- r2_from(m$BETA.y, m$SE.y, m$N.y)
    steiger_ok <- r2x > r2y
    keep <- !is.na(al$sign)
    drop_reason <- al$drop_reason
    if (steiger_filter) {
        sf <- keep & !steiger_ok
        drop_reason[sf] <- "steiger"
        keep <- keep & steiger_ok
        pair$n_steiger_removed <- sum(sf)
    }
    pair$n_allele_mismatch     <- sum(drop_reason %in% "allele_mismatch")
    pair$n_palindromic_dropped <- sum(drop_reason %in% c("palindromic", "palindromic_no_eaf", "palindromic_ambiguous"))
    pair$n_palindromic_flipped <- sum(al$palindromic_flipped)
    pair$n_snps_used <- sum(keep)

    bx <- m$BETA.x[keep]; bxse <- m$SE.x[keep]
    by <- by_aligned[keep]; byse <- m$SE.y[keep]
    n <- length(bx)

    inst_tab <- data.frame(exposure = exposure, outcome = outcome, SNP = m$SNP, chr = m$CHR,
        bp = m$BP, effect_allele = m$A1.x, other_allele = m$A2.x,
        beta_exposure = m$BETA.x, se_exposure = m$SE.x, p_exposure = m$P.x, eaf_exposure = m$EAF.x,
        beta_outcome = by_aligned, se_outcome = m$SE.y, p_outcome = m$P.y, eaf_outcome = eafy_aligned,
        palindromic = al$palindromic, palindromic_flipped = al$palindromic_flipped,
        used = keep, drop_reason = drop_reason,
        wald_ratio = by_aligned / m$BETA.x, wald_ratio_se = m$SE.y / abs(m$BETA.x),
        f_stat = (m$BETA.x / m$SE.x)^2, r2_exposure = r2x, r2_outcome = r2y,
        steiger_correct = steiger_ok, loo_ivw = NA_real_, loo_ivw_se = NA_real_,
        stringsAsFactors = FALSE)

    if (n == 0) {
        add_row(outcome, NA, "no_instruments_after_alignment", pair)
        inst_rows[[length(inst_rows) + 1]] <- inst_tab
        next
    }

    # pair-level diagnostics
    fstat <- (bx / bxse)^2
    pair$mean_f <- mean(fstat); pair$min_f <- min(fstat)
    pair$r2_exposure <- sum(r2x[keep])
    pair <- c(pair, steiger_test(r2x[keep], r2y[keep], m$N.x[keep], m$N.y[keep]))
    pair$steiger_binary_approx <- exposure_binary || o_binary
    if (n >= 2) {
        q <- ivw_fit(bx, bxse, by, byse)
        pair$q <- q@Heter.Stat[1]; pair$q_df <- n - 1; pair$q_p <- q@Heter.Stat[2]
        pair$i2 <- max(0, (pair$q - pair$q_df) / pair$q)
        pair$ivw_model <- q@Model
    }
    # leave-one-out IVW (same model rule as the main IVW), for 3+ SNPs
    if (n >= 3) {
        idx_used <- which(keep)
        for (j in seq_along(idx_used)) {
            f <- ivw_fit(bx[-j], bxse[-j], by[-j], byse[-j])
            inst_tab$loo_ivw[idx_used[j]] <- f@Estimate
            inst_tab$loo_ivw_se[idx_used[j]] <- f@StdError
        }
    }
    inst_rows[[length(inst_rows) + 1]] <- inst_tab

    if (n == 1) {
        est <- by / bx; se <- byse / abs(bx)
        add_row(outcome, "wald_ratio", "ok", pair, n = 1, estimate = est, se = se,
                ci_low = est - qnorm(0.975) * se, ci_high = est + qnorm(0.975) * se,
                p = 2 * pnorm(-abs(est / se)))
    }
    inp <- mr_input(bx = bx, bxse = bxse, by = by, byse = byse, snps = m$SNP[keep],
                    exposure = exposure, outcome = outcome)
    for (est in estimators) {
        if (n < MIN_SNPS[[est]]) {
            add_row(outcome, est, "too_few_instruments", c(pair, list(min_snps = MIN_SNPS[[est]])), n = n)
            next
        }
        res <- tryCatch(estimate_one(est, inp, n, list(outcome = outcome), bx, bxse, by, byse),
                        error = function(e) conditionMessage(e))
        if (is.character(res) || is.null(res) || length(res$estimate) == 0 || !is.finite(res$estimate)) {
            msg <- if (is.character(res)) res else "no estimate returned"
            cat("  ", est, "failed:", msg, "\n")
            add_row(outcome, est, "estimator_error", c(pair, list(error = msg)), n = n)
            next
        }
        add_row(outcome, est, "ok", c(pair, res$extra), n = n, estimate = res$estimate, se = res$se,
                ci_low = res$ci_low, ci_high = res$ci_high, p = res$p)
    }
}

# ------------------------------------------------------------------- output --
num_fmt <- function(d) {
    for (col in names(d)) if (is.numeric(d[[col]])) d[[col]] <- signif(d[[col]], 10)
    d
}
res <- if (length(rows)) do.call(rbind, rows) else
    setNames(data.frame(matrix(nrow = 0, ncol = length(MR_COLUMNS))), MR_COLUMNS)
write.table(num_fmt(res[, MR_COLUMNS]), paste0(out_prefix, ".mr_results.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "NA")
inst_out <- if (length(inst_rows)) do.call(rbind, inst_rows) else data.frame(exposure = character())
write.table(num_fmt(inst_out), paste0(out_prefix, ".mr_instruments.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "NA")
cat("wrote", nrow(res), "rows for", nrow(outcomes), "outcome(s)\n")
