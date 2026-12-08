"""
Shared definitions for the gencorr helper scripts.

Everything that more than one script must agree on lives here:

* HARMONIZED_COLUMNS  - the column contract of a harmonized summary statistics
                        file (output of harmonize_sumstats.py, input of every
                        method's export step).
* RESULT_COLUMNS      - the column contract of the standard results table that
                        every method must produce. merge_results.py refuses
                        tables that do not follow it.

* MR_RESULT_COLUMNS   - the column contract of the Mendelian randomization table
                        (mr/gencorr_mr_results.tsv). MR estimates a causal effect
                        of an exposure on an outcome, not a correlation, so it
                        has its own table instead of the rg columns.

If you add a method, you only need RESULT_COLUMNS (and optionally an entry in
export_sumstats.FORMATS). See docs/extending.md.
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import sys
from pathlib import Path

import pandas as pd

# --------------------------------------------------------------------------- #
# Harmonized summary statistics
# --------------------------------------------------------------------------- #
# A1 is ALWAYS the effect allele; Z, BETA and EAF refer to A1.
# CHR/BP/BETA/SE/EAF/INFO may be NA when the source file does not have them.
HARMONIZED_COLUMNS = [
    "SNP",   # variant ID as given in the source (usually rsID), lower-cased "rs"
    "CHR",   # chromosome, string without "chr" prefix ("1".."22","X")
    "BP",    # base-pair position (build declared in the samplesheet)
    "A1",    # effect allele, upper case, one of A/C/G/T
    "A2",    # other allele,  upper case, one of A/C/G/T
    "Z",     # signed Z-score for A1
    "BETA",  # effect size for A1 (log-odds for binary traits), may be NA
    "SE",    # standard error of BETA, may be NA
    "P",     # two-sided p-value, recomputed from Z when missing or zero
    "N",     # per-variant total sample size
    "EAF",   # frequency of A1, may be NA
    "INFO",  # imputation quality, may be NA
]

# --------------------------------------------------------------------------- #
# Standard results table
# --------------------------------------------------------------------------- #
# One row per (method, trait pair, locus). For global methods locus/chr/start/
# stop are NA. Columns a method cannot fill are NA; method-specific values go
# into `extra` as a JSON object so the table stays rectangular.
RESULT_COLUMNS = [
    "method",      # e.g. "ldsc", "lava"
    "scope",       # "global" or "local"
    "trait1",
    "trait2",
    "locus",       # locus ID (local methods only)
    "chr",
    "start",
    "stop",
    "n_snps",      # SNPs used for this estimate, when the tool reports it
    "rg",          # genetic correlation estimate
    "rg_se",       # standard error (NA for LAVA, which reports CIs)
    "rg_ci_low",
    "rg_ci_high",
    "z",
    "p",
    "h2_1",        # heritability of trait1 (global h2 or local h2, observed scale)
    "h2_1_se",
    "h2_2",
    "h2_2_se",
    "confidence",  # global status-ok rows: trusted / low / not_interpretable (assign_confidence)
    "status",      # "ok" or a short reason the estimate is missing
    "extra",       # JSON object with method-specific fields
]

VALID_SCOPES = {"global", "local"}

# --------------------------------------------------------------------------- #
# Confidence tiers for global estimates (see docs/output.md)
# --------------------------------------------------------------------------- #
# Rules of thumb from the literature, combined into tiers:
#   h2 z > 4: Neale lab threshold for following up rg (nealelab.is, 2019)
#   mean chi2 > 1.02: LDSC FAQ (below that, too little signal for rg)
#   rg_se >= 0.3: PGC MDD (Meng et al. 2024) did not report Popcorn estimates with SE >= 0.3
# Coverage rules (gencorr's own, relative to the method's reference so they do not
# depend on its size; values reported per trait in extra):
#   snp_fraction < 0.5: the trait has fewer than half of the reference SNPs
#     (LDSC: LD score SNPs within the merge-alleles list, bin/ldsc_coverage.py;
#     SumHer: tagging-file predictors). Genome-wide GWAS cover ~0.75-0.95; a
#     targeted array, exome-imputed or truncated file far less (first real run:
#     exome-imputed HbA1c 0.13 and leptin 0.014, both had been rated "trusted").
#   block_coverage < 0.9 (LDSC only): fewer than 90% of ~1,000-SNP reference blocks
#     hold at least a quarter of their SNPs, i.e. SNPs are missing from whole
#     regions (exome-only, regional or missing-chromosome files) even if the
#     overall fraction is acceptable.
CONFIDENCE_H2_Z_TRUSTED = 4.0
CONFIDENCE_H2_Z_MIN = 2.0
CONFIDENCE_MEAN_CHI2_MIN = 1.02
CONFIDENCE_RG_SE_MAX = 0.3
CONFIDENCE_SNP_FRACTION_MIN = 0.5
CONFIDENCE_BLOCK_COVERAGE_TRUSTED = 0.9
CONFIDENCE_LEVELS = ("trusted", "low", "not_interpretable")


def _num(value) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def row_confidence(row) -> str | None:
    """Confidence tier of one results row (None = not assessed).

    Only global rows with status 'ok' are assessed. A row is
      not_interpretable: either trait's h2 z <= 2, |rg| > 1, rg_se >= 0.3, or
                         a trait's snp_fraction < 0.5;
      low:               either trait's h2 z <= 4, a trait's mean chi2 <= 1.02,
                         or a trait's block_coverage < 0.9;
      trusted:           otherwise.
    mean_chi2_1/2, snp_fraction_1/2 and block_coverage_1/2 are read from extra;
    a rule is skipped for values the method does not report.
    None when h2, its SE, rg or rg_se is missing.
    """
    if row.get("scope") != "global" or row.get("status") != "ok":
        return None
    h2 = [_num(row.get("h2_1")), _num(row.get("h2_2"))]
    se = [_num(row.get("h2_1_se")), _num(row.get("h2_2_se"))]
    rg, rg_se = _num(row.get("rg")), _num(row.get("rg_se"))
    values = h2 + se + [rg, rg_se]
    if any(v != v for v in values) or min(se) <= 0:   # NaN or unusable SE
        return None
    try:
        extra = json.loads(row.get("extra") or "{}")
    except (TypeError, json.JSONDecodeError):
        extra = {}
    if not isinstance(extra, dict):
        extra = {}
    def per_trait(key):
        return [v for v in (_num(extra.get(f"{key}_1")), _num(extra.get(f"{key}_2"))) if v == v]
    h2_z = min(h2[0] / se[0], h2[1] / se[1])
    if (h2_z <= CONFIDENCE_H2_Z_MIN or abs(rg) > 1 or rg_se >= CONFIDENCE_RG_SE_MAX
            or any(f < CONFIDENCE_SNP_FRACTION_MIN for f in per_trait("snp_fraction"))):
        return "not_interpretable"
    if (h2_z <= CONFIDENCE_H2_Z_TRUSTED
            or any(c <= CONFIDENCE_MEAN_CHI2_MIN for c in per_trait("mean_chi2"))
            or any(c < CONFIDENCE_BLOCK_COVERAGE_TRUSTED for c in per_trait("block_coverage"))):
        return "low"
    return "trusted"


def assign_confidence(df: pd.DataFrame) -> pd.DataFrame:
    """Return df with the 'confidence' column (re)computed for every row."""
    df = df.copy()
    df["confidence"] = [row_confidence(r) for r in df.to_dict("records")] if len(df) else []
    return df

NA_VALUES = ["NA", "na", "NaN", "nan", "", ".", "None", "null", "NULL"]


def open_text(path: str | Path):
    """Open plain or gzip-compressed text transparently (by magic bytes)."""
    path = Path(path)
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8")
    return open(path, encoding="utf-8")


def empty_results() -> pd.DataFrame:
    return pd.DataFrame(columns=RESULT_COLUMNS)


def validate_results(df: pd.DataFrame, source: str = "<table>") -> pd.DataFrame:
    """Check a results table against the contract; return it with ordered columns.

    The 'confidence' column is derived, not reported by a method: it is
    (re)computed here (assign_confidence), so method parsers may leave it out.
    """
    df = assign_confidence(df)
    missing = [c for c in RESULT_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"{source}: missing result columns {missing}")
    extra_cols = [c for c in df.columns if c not in RESULT_COLUMNS]
    if extra_cols:
        raise ValueError(
            f"{source}: unexpected columns {extra_cols}; put method-specific "
            "values in the JSON 'extra' column"
        )
    bad_scope = set(df["scope"].dropna()) - VALID_SCOPES
    if bad_scope:
        raise ValueError(f"{source}: invalid scope values {sorted(bad_scope)}")
    if df["method"].isna().any() or df["trait1"].isna().any() or df["trait2"].isna().any():
        raise ValueError(f"{source}: method/trait1/trait2 must never be NA")
    for value in df["extra"].dropna():
        try:
            json.loads(value)
        except (TypeError, json.JSONDecodeError) as err:
            raise ValueError(f"{source}: 'extra' is not valid JSON: {value!r}") from err
    return df[RESULT_COLUMNS]


# --------------------------------------------------------------------------- #
# Mendelian randomization results table (docs/mr.md)
# --------------------------------------------------------------------------- #
# One row per (exposure, outcome, estimator). Rows that concern the whole pair
# (e.g. cross_ancestry, no_instruments) have estimator NA. Pair-level
# diagnostics (Q, I2, F, Steiger, alignment counts) are repeated in every row's
# extra so a filtered table keeps them.
MR_RESULT_COLUMNS = [
    "method",      # always "mr"
    "estimator",   # one of MR_ESTIMATORS, NA for pair-level status rows
    "exposure",
    "outcome",
    "n_snps",      # instruments used by this estimator
    "estimate",    # causal effect of the exposure on the outcome (units: docs/mr.md)
    "se",          # NA for the contamination mixture (it reports a CI only)
    "ci_low",
    "ci_high",
    "p",
    "status",      # "ok" or a short reason the estimate is missing
    "extra",       # JSON object with estimator- and pair-level fields
]

MR_ESTIMATORS = ("ivw", "egger", "weighted_median", "weighted_mode", "conmix", "wald_ratio")


def validate_mr_results(df: pd.DataFrame, source: str = "<table>") -> pd.DataFrame:
    """Check an MR results table against MR_RESULT_COLUMNS; return it ordered."""
    missing = [c for c in MR_RESULT_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"{source}: missing MR result columns {missing}")
    extra_cols = [c for c in df.columns if c not in MR_RESULT_COLUMNS]
    if extra_cols:
        raise ValueError(f"{source}: unexpected columns {extra_cols}; put "
                         "estimator-specific values in the JSON 'extra' column")
    if df["exposure"].isna().any() or df["outcome"].isna().any() or df["status"].isna().any():
        raise ValueError(f"{source}: exposure/outcome/status must never be NA")
    if (df["method"] != "mr").any():
        raise ValueError(f"{source}: method must be 'mr'")
    bad = set(df["estimator"].dropna()) - set(MR_ESTIMATORS)
    if bad:
        raise ValueError(f"{source}: unknown estimators {sorted(bad)}")
    if (df["estimator"].isna() & (df["status"] == "ok")).any():
        raise ValueError(f"{source}: rows with status 'ok' need an estimator")
    if ((df["exposure"] == df["outcome"])).any():
        raise ValueError(f"{source}: exposure and outcome must differ")
    key = df[["exposure", "outcome", "estimator"]].astype(str).agg("\t".join, axis=1)
    if key.duplicated().any():
        raise ValueError(f"{source}: duplicated (exposure, outcome, estimator) rows: "
                         f"{sorted(set(key[key.duplicated()]))[:5]}")
    for value in df["extra"].dropna():
        try:
            json.loads(value)
        except (TypeError, json.JSONDecodeError) as err:
            raise ValueError(f"{source}: 'extra' is not valid JSON: {value!r}") from err
    return df[MR_RESULT_COLUMNS]


def write_tsv(df: pd.DataFrame, path: str | Path) -> None:
    """Write a TSV with 'NA' for missing values and no quoting.

    Quoting is disabled so the JSON 'extra' column is written as-is (JSON never
    contains tabs or newlines here). Read these files back with read_tsv().
    """
    df.to_csv(path, sep="\t", index=False, na_rep="NA", float_format="%.10g",
              quoting=csv.QUOTE_NONE, quotechar="\x1f")


def read_tsv(path: str | Path) -> pd.DataFrame:
    """Read a gencorr TSV (results or tables) written by write_tsv() or R."""
    return pd.read_csv(path, sep="\t", na_values=NA_VALUES, keep_default_na=False,
                       quoting=csv.QUOTE_NONE, dtype={"trait1": str, "trait2": str,
                                                      "exposure": str, "outcome": str,
                                                      "locus": str, "chr": str})


def die(message: str, code: int = 1) -> None:
    print(f"ERROR: {message}", file=sys.stderr)
    sys.exit(code)
