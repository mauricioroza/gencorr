#!/usr/bin/env python3
"""
harmonize_sumstats.py - turn one GWAS summary statistics file, in any of the
common layouts, into the gencorr harmonized format (see gencorr_common.py).

What it does, in order (every step is counted in the QC report):

 1. Skip leading '##' metadata lines (PGC '.vcf.tsv' releases), detect the
    delimiter (tab, comma or whitespace) and read the header.
 2. Map source columns to standard names using a synonym table
    (COLUMN_SYNONYMS below); --colmap overrides any automatic choice. SAIGE
    (effect = Allele2) and PLINK 2 --glm (A1 may be REF) allele columns are
    recognised by detect_layout(); Neale lab UKB round 2 files (alleles only
    inside 'variant' = chr:pos:ref:alt) by is_neale(). Only the mapped columns
    are then read (IDs and alleles as text, the rest as numbers).
 3. Normalise IDs and alleles: upper-case alleles, "rs" IDs lower-cased,
    rsIDs with appended alleles ("rs123:A:G", "rs123_A_G", e.g. GIANT/UKB
    files) cut to the rsID (the alleles come from the allele columns), lists
    of rsIDs ("rs1,rs2", FinnGen) cut to the first, "chr" prefix stripped from
    chromosomes.
 3b. Optional rsID mapping (--rsid-map): rows whose SNP ID is not an rsID
    (e.g. "1:12345:A:G", or no SNP column at all) get the rsID of the variant
    at the same CHR + BP with the same two alleles (either order, or the
    complementary strand) in the map. The map must be on the build of the
    file's positions; no liftover is needed because every method matches
    variants by rsID and takes positions from its own reference. Rows that
    still have no rsID are dropped (counted as "no_rsid_after_mapping").
    Without a map, the QC report warns when most IDs are not rsIDs.
 4. Derive BETA from OR (BETA = ln OR) when only OR is given.
 5. Choose the signed Z-score per variant, by priority (default --z-priority):
       z        an explicit Z column
       p        |Z| from the two-sided P, sign from BETA/OR
       beta_se  BETA / SE
    Using P first mirrors what LDSC munge_sumstats.py and LAVA do internally,
    so the Z passed to every method is the same Z the original tools would use.
 6. Resolve the per-variant N: N column > 2 * NEFFDIV2 column > case + control
    count columns (NCAS+NCON, Nca+Nco) > samplesheet --n > cases + controls >
    the study's N from GWAS Catalog metadata (--source-info).
 7. Drop variants that cannot be used: Neale's low_confidence_variant,
    missing SNP/alleles/Z/N, non-SNV or
    multi-character alleles, A1 == A2, and (optionally) strand-ambiguous A/T
    and C/G pairs.
 8. Optional QC thresholds (--min-info, --min-maf; off by default). Same rule
    as LDSC munge: a variant is removed when its value is <= the threshold.
    Variants with a missing INFO/MAF value are kept (genotyped SNPs often have
    no INFO). MAF comes from a MAF column if present, else min(EAF, 1 - EAF).
    If the file has neither column, the threshold cannot be applied and the
    QC report says so (no variant is removed for it).
 8b. Drop every copy of an SNP ID that is still duplicated after 7 and 8 (so a
    bad copy removed there does not take the good one with it).
 9. Recompute P from Z where P is missing or 0, and write the harmonized table
    plus a JSON QC report with counts and the median-chi2 lambda (lambda_GC).

It does NOT lift over genome builds (not needed, see 3b) or impute missing
columns from a reference panel. Without --min-info/--min-maf, thresholds are left to each method (LDSC
applies its own INFO > 0.9 / MAF > 0.01) so results stay comparable with
running the tools directly.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gencorr_common import HARMONIZED_COLUMNS, NA_VALUES, die, open_text  # noqa: E402

# Synonyms are matched case-insensitively against the source header, in the
# order listed: the first header present wins. Keep the most specific names
# first. "STAT" is deliberately absent: depending on the GWAS software it is a
# Z, a t or a chi-square statistic, so map it explicitly (--colmap Z=STAT) if
# you know it is a Z.
COLUMN_SYNONYMS: dict[str, list[str]] = {
    # rsids: FinnGen (may list several, "rs1,rs2": the first is used)
    "SNP": ["snp", "rsid", "rs_id", "hm_rsid", "variant_id", "markername",
            "snpid", "snpid_ukb", "rsid_ukb", "id", "marker", "markerid", "rsids"],
    "CHR": ["chr", "chrom", "chromosome", "hm_chrom", "#chrom", "#chr"],
    # genpos last: in REGENIE it is the base-pair position, in BOLT-LMM (which
    # also has BP) a genetic position in cM
    "BP": ["bp", "pos", "position", "base_pair_location", "hm_pos", "bp_hg19", "genpos"],
    # allele1/allele2 follow METAL (Allele1 = effect). SAIGE (effect = Allele2)
    # and PLINK 2 (A1 may equal REF) are recognised by detect_layout().
    "A1": ["a1", "effect_allele", "hm_effect_allele", "ea", "alt", "allele1",
           "tested_allele"],
    "A2": ["a2", "other_allele", "hm_other_allele", "nea", "ref", "allele2",
           "allele0", "non_effect_allele"],
    # ALT: never auto-mapped; with A2=REF it gives the other allele on rows
    # where the effect allele A1 is the REF allele (PLINK 2 --glm)
    "ALT": [],
    "Z": ["z", "zscore", "z_score", "z-score", "z_stat"],
    "BETA": ["beta", "hm_beta", "b", "effect", "logor", "log_or", "log_odds"],
    "OR": ["or", "odds_ratio", "hm_odds_ratio"],
    "SE": ["se", "standard_error", "stderr", "stderrlogor", "se_beta", "log_or_se", "sebeta"],
    "P": ["p", "pval", "p_value", "pvalue", "p-value", "p_val", "p.value",
          "p_bolt_lmm", "p_bolt_lmm_inf"],
    # -log10(P) (REGENIE LOG10P, PLINK 2 LOG10_P): used only when there is no P
    "LOG10P": ["log10p", "log10_p", "neg_log10_p", "mlog10p"],
    "N": ["n", "n_total", "nmiss", "n_analyzed", "obs_ct", "n_samples",
          "sample_size", "neff", "n_eff", "n_complete_samples"],
    # Used only when there is no N column (see resolve_n_columns): half the
    # effective N (PGC vcf.tsv), and per-variant case and control counts, whose
    # sum is the total N (Ricopili daner Nca/Nco, PGC NCAS/NCON)
    "NEFFDIV2": ["neffdiv2"],
    "NCASES": ["ncas", "nca", "n_cas", "ncases", "n_cases"],
    "NCONTROLS": ["ncon", "nco", "n_con", "ncontrols", "n_controls"],
    # af_alt: FinnGen (effect allele = alt)
    "EAF": ["eaf", "effect_allele_frequency", "hm_effect_allele_frequency",
            "a1freq", "a1_freq", "freq", "frq", "freq1", "af", "af_alt"],
    # no "r2": in some formats it is the model R2 or an LD r2, not imputation INFO
    "INFO": ["info", "info_ukb", "imputation_info", "impinfo", "imputationinfo"],
    # MAF is read only for --min-maf; it is not written to the harmonized file
    # (it has no allele orientation, unlike EAF)
    "MAF": ["maf", "minor_allele_frequency"],
}

EFFECTIVE_N_NAMES = {"neff", "n_eff"}
AUX_N_COLUMNS = ("NEFFDIV2", "NCASES", "NCONTROLS")   # N sources used only without an N column
VALID_ALLELES = set("ACGT")
AMBIGUOUS_PAIRS = {frozenset("AT"), frozenset("CG")}
RS_PATTERN = re.compile(r"^rs\d+$", re.IGNORECASE)
# rsID followed by appended fields, e.g. "rs79565750:T:A" (GIANT/UKB) or "rs123_A_G",
# or a list of rsIDs for one variant, e.g. "rs123,rs456" (FinnGen): the first rsID is kept
RS_WITH_SUFFIX = re.compile(r"^(rs\d+)[:_,;]", re.IGNORECASE)
COMPLEMENT = str.maketrans("ACGT", "TGCA")
NON_RSID_WARN_FRACTION = 0.5   # warn when fewer than this share of IDs are rsIDs
CHISQ_MEDIAN_1DF = stats.chi2.ppf(0.5, 1)  # 0.4549...
MIN_P = 1e-300  # floor so very strong signals are not lost to underflow


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="summary statistics (plain or .gz)")
    p.add_argument("--id", required=True, help="trait ID used for output names")
    p.add_argument("--out", required=True, help="output prefix")
    p.add_argument("--n", type=float, help="total N if the file has no N column")
    p.add_argument("--n-cases", type=float, help="number of cases (binary traits)")
    p.add_argument("--n-controls", type=float, help="number of controls (binary traits)")
    p.add_argument("--colmap", default="",
                   help="comma-separated STANDARD=source overrides, e.g. 'Z=STAT,N=NMISS'")
    p.add_argument("--z-priority", default="z,p,beta_se",
                   help="order in which Z sources are tried (default: z,p,beta_se)")
    p.add_argument("--drop-ambiguous", action="store_true",
                   help="drop strand-ambiguous A/T and C/G SNPs")
    p.add_argument("--min-info", type=float, default=None,
                   help="remove variants with INFO <= this value (default: off)")
    p.add_argument("--min-maf", type=float, default=None,
                   help="remove variants with MAF <= this value (default: off)")
    p.add_argument("--rsid-map", default=None,
                   help="CHR/BP/allele -> rsID table on the build of the file's positions: "
                        "a PLINK .bim, or a table with CHR, BP, SNP (and A1, A2) columns")
    p.add_argument("--build", default=None,
                   help="genome build of the file's positions (only used in messages)")
    p.add_argument("--source-info", default=None,
                   help="JSON from fetch_gwascatalog.py: provenance for the QC report, and "
                        "the study's N when there is no N column, n or n_cases+n_controls")
    return p.parse_args(argv)


# Older GWAS Catalog harmonised files keep the submitted columns (effect_allele,
# beta, ...) next to the harmonised ones (hm_effect_allele, hm_beta, ...).
# The hm_ set is used as a whole, so alleles and effects always come from the
# same orientation; it is used only when it has alleles and an effect.
GWAS_CATALOG_HM = {"A1": "hm_effect_allele", "A2": "hm_other_allele", "BETA": "hm_beta",
                   "OR": "hm_odds_ratio", "EAF": "hm_effect_allele_frequency",
                   "SNP": "hm_rsid", "CHR": "hm_chrom", "BP": "hm_pos"}


def gwas_catalog_overrides(header: list[str]) -> dict[str, str]:
    present = {c.strip().lower(): c for c in header}
    hm = {std: present[col] for std, col in GWAS_CATALOG_HM.items() if col in present}
    if {"A1", "A2"} <= set(hm) and ({"BETA", "OR"} & set(hm)):
        return hm
    return {}


# --------------------------------------------------------------------------- #
# Reading and column mapping
# --------------------------------------------------------------------------- #
def compression_of(path: Path) -> str:
    """pandas compression for a file, from its first bytes. pandas' "infer"
    only looks at the extension, and downloads often have none (e.g. the
    figshare URL .../files/52419704 is a gzip file)."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return "gzip" if magic == b"\x1f\x8b" else "infer"   # same test as open_text()


def count_meta_lines(path: Path) -> int:
    """Number of leading '##' metadata lines (VCF-style headers, e.g. the PGC
    '.vcf.tsv' releases: ~70 '##' lines before the '#CHROM ...' header)."""
    n = 0
    with open_text(path) as fh:
        for line in fh:
            if not line.startswith("##"):
                break
            n += 1
    return n


def detect_separator(path: Path, skip: int | None = None) -> str:
    skip = count_meta_lines(path) if skip is None else skip
    with open_text(path) as fh:
        for _ in range(skip):
            fh.readline()
        header = fh.readline()
    if "\t" in header:
        return "\t"
    if "," in header:
        return ","
    return r"\s+"


def read_table(path: Path, usecols=None, numeric=(), shared=(), chunksize=None,
               transform=None) -> pd.DataFrame:
    """Read a table as strings. usecols limits the columns read; columns in
    numeric are parsed with to_num chunk by chunk, and equal values in the
    low-cardinality columns in shared (CHR, alleles) become one string object,
    so a large file (e.g. a GWAS Catalog file: ~10M rows, 24 columns) never
    holds every value as its own Python string. Values are unchanged. Leading
    '##' metadata lines are skipped. transform(chunk) -> chunk, if given, runs
    on every chunk (e.g. split_neale_variant)."""
    skip = count_meta_lines(path)
    sep = detect_separator(path, skip)
    opts = dict(sep=sep, dtype=str, na_values=NA_VALUES, keep_default_na=False, skiprows=skip,
                engine="python" if sep == r"\s+" else "c", compression=compression_of(path))
    if usecols is None and not chunksize:
        return pd.read_csv(path, **opts)
    # numeric columns: let the parser read floats directly (no string per value;
    # to_num then only handles columns that did not parse cleanly); shared
    # columns: parsed as categories, then expanded to one string object per value
    opts["dtype"] = {**{c: str for c in (usecols or [])}, **{c: "category" for c in shared}}
    for c in numeric:
        opts["dtype"].pop(c, None)
    opts["float_precision"] = "round_trip" if opts["engine"] == "c" else None
    chunks = []
    pools = {c: {} for c in shared}
    for chunk in pd.read_csv(path, usecols=usecols, chunksize=chunksize or 1_000_000, **opts):
        for c in numeric:
            chunk[c] = to_num(chunk[c])
        for c, pool in pools.items():
            cats = np.array([pool.setdefault(v, v) for v in chunk[c].cat.categories], dtype=object)
            codes = chunk[c].cat.codes.to_numpy()
            values = np.full(len(codes), np.nan, dtype=object)
            values[codes >= 0] = cats[codes[codes >= 0]]
            chunk[c] = pd.Series(values, index=chunk.index, dtype=object)
        chunks.append(transform(chunk) if transform else chunk)
    return pd.concat(chunks, ignore_index=True) if chunks else pd.read_csv(path, usecols=usecols, **opts)


def read_header(path: Path) -> list[str]:
    """Column names exactly as read_table would name them."""
    skip = count_meta_lines(path)
    sep = detect_separator(path, skip)
    return list(pd.read_csv(path, sep=sep, nrows=0, skiprows=skip,
                            engine="python" if sep == r"\s+" else "c",
                            compression=compression_of(path)).columns)


STRING_COLUMNS = {"SNP", "CHR", "A1", "A2", "ALT"}   # every other mapped column goes through to_num


def _lower_to_source(header: list[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    for col in header:
        out.setdefault(col.strip().lower(), col)
    return out


def detect_layout(header: list[str]) -> tuple[str | None, dict[str, str]]:
    """Recognise GWAS software whose allele columns the synonym table would get
    wrong, and return (layout name, allele column mapping):

    - SAIGE: Allele1 is the reference allele and BETA refers to Allele2
      (recognised by AF_Allele2 / AC_Allele2), so A1 = Allele2, A2 = Allele1.
    - PLINK 2 --glm: A1 is the tested allele and may be REF or ALT. A2 is the
      OMITTED column when present, otherwise REF, replaced by ALT on rows where
      A1 is the REF allele (see ALT in harmonize()).
    """
    present = _lower_to_source(header)
    if {"allele1", "allele2"} <= set(present) and {"af_allele2", "ac_allele2"} & set(present):
        out = {"A1": present["allele2"], "A2": present["allele1"]}
        if "af_allele2" in present:
            out["EAF"] = present["af_allele2"]
        return "saige", out
    if {"a1", "ref", "alt"} <= set(present):
        if "omitted" in present:
            return "plink2", {"A1": present["a1"], "A2": present["omitted"]}
        return "plink2", {"A1": present["a1"], "A2": present["ref"], "ALT": present["alt"]}
    return None, {}


# Neale lab UK Biobank round 2 (*.gwas.imputed_v3.*.tsv.bgz): the alleles exist
# only inside 'variant' = chr:pos:ref:alt (GRCh37). Hail regresses on the alt
# allele dosage, so beta is the effect of alt.
NEALE_REQUIRED = ("variant", "minor_allele", "minor_af", "low_confidence_variant", "n_complete_samples")
NEALE_DERIVED = {"CHR": "_neale_chr", "BP": "_neale_bp", "A1": "_neale_alt", "A2": "_neale_ref",
                 "EAF": "_neale_eaf"}
NEALE_LOW_CONFIDENCE = "_neale_low_confidence"


def is_neale(header: list[str]) -> bool:
    return set(NEALE_REQUIRED) <= set(_lower_to_source(header))


def split_neale_variant(chunk: pd.DataFrame, src: dict[str, str]) -> pd.DataFrame:
    """Add CHR, BP, A1 (= alt, the effect allele), A2 (= ref), EAF (alt
    frequency, from minor_allele/minor_AF) and the low-confidence flag from a
    chunk of a Neale round 2 file; drop the helper columns used for them."""
    parts = chunk[src["variant"]].str.split(":", n=3, expand=True).reindex(columns=range(4))

    def shared(s):   # one string object per distinct value (memory)
        return s.astype("category").astype(object)

    chunk[NEALE_DERIVED["CHR"]] = shared(parts[0])
    chunk[NEALE_DERIVED["BP"]] = pd.to_numeric(parts[1], errors="coerce").astype(float)
    chunk[NEALE_DERIVED["A2"]] = shared(parts[2])
    chunk[NEALE_DERIVED["A1"]] = shared(parts[3])
    maf = chunk[src["minor_af"]].astype(float)
    minor = chunk[src["minor_allele"]]
    eaf = maf.where(minor == parts[3], 1.0 - maf)
    chunk[NEALE_DERIVED["EAF"]] = eaf.where(minor.notna())
    chunk[NEALE_LOW_CONFIDENCE] = chunk[src["low_confidence_variant"]].astype(str).str.lower().eq("true")
    return chunk.drop(columns=[src["minor_af"], src["minor_allele"], src["low_confidence_variant"]])


def map_columns(header: list[str], overrides: dict[str, str]) -> dict[str, str]:
    """Return {standard_name: source_column}. A layout from detect_layout() is
    used unless --colmap (or the GWAS Catalog hm_ set) names A1 or A2."""
    lower_to_source = _lower_to_source(header)
    if not {"A1", "A2"} & set(overrides):
        overrides = {**detect_layout(header)[1], **overrides}
    mapping: dict[str, str] = {}
    for standard, synonyms in COLUMN_SYNONYMS.items():
        if standard in overrides:
            continue
        for syn in synonyms:
            if syn in lower_to_source:
                mapping[standard] = lower_to_source[syn]
                break
    for standard, source in overrides.items():
        if standard not in COLUMN_SYNONYMS:
            die(f"--colmap: unknown standard column '{standard}' "
                f"(valid: {', '.join(COLUMN_SYNONYMS)})")
        if source not in header:
            die(f"--colmap: column '{source}' not found in header {header}")
        mapping[standard] = source
    # N sources by priority: N column > 2 * NEFFDIV2 > cases + controls. Lower
    # ones are not read when a higher one exists (unless named in --colmap).
    auto = [s for s in AUX_N_COLUMNS if s in mapping and s not in overrides]
    drop = set()
    if "N" in mapping:
        drop |= set(auto)
    elif "NEFFDIV2" in mapping:
        drop |= {"NCASES", "NCONTROLS"} & set(auto)
    if ("NCASES" in mapping) != ("NCONTROLS" in mapping):
        drop |= {"NCASES", "NCONTROLS"} & set(auto)
    for s in drop:
        mapping.pop(s, None)
    # One source column must not feed two standard columns (e.g. 'b' as BETA and SE)
    used = {}
    for standard, source in mapping.items():
        if source in used:
            die(f"column '{source}' matched both {used[source]} and {standard}; "
                "use --colmap to disambiguate")
        used[source] = standard
    return mapping


def parse_overrides(text: str) -> dict[str, str]:
    out = {}
    for item in filter(None, (x.strip() for x in text.split(","))):
        if "=" not in item:
            die(f"--colmap entry '{item}' must look like STANDARD=source")
        key, value = item.split("=", 1)
        out[key.strip().upper()] = value.strip()
    return out


def read_rsid_map(path: Path) -> pd.DataFrame:
    """Load a CHR/BP(/A1/A2) -> rsID table. A PLINK .bim (CHR SNP cM BP A1 A2, no
    header) is recognised by its extension; anything else needs a header with
    CHR, BP and SNP columns (same synonyms as the summary statistics, so e.g.
    '#CHROM POS ID REF ALT' works) and optionally A1/A2. Only rsID rows are kept."""
    name = path.name.lower()
    if name.endswith((".bim", ".bim.gz")):
        # CHR and alleles as categories: one string object per distinct value (memory)
        df = pd.read_csv(path, sep=r"\s+", header=None, compression=compression_of(path),
                         names=["CHR", "SNP", "CM", "BP", "A1", "A2"],
                         usecols=["CHR", "SNP", "BP", "A1", "A2"],
                         dtype={"CHR": "category", "SNP": str, "BP": str,
                                "A1": "category", "A2": "category"})
    else:
        raw = read_table(path)
        lower = {c.strip().lower(): c for c in raw.columns}
        pick = {}
        for std in ("CHR", "BP", "SNP", "A1", "A2"):
            for syn in COLUMN_SYNONYMS[std]:
                if syn in lower:
                    pick[std] = lower[syn]
                    break
        missing = [c for c in ("CHR", "BP", "SNP") if c not in pick]
        if missing:
            die(f"rsID map {path.name}: no {'/'.join(missing)} column (header: {list(raw.columns)})")
        if ("A1" in pick) != ("A2" in pick):
            pick.pop("A1", None)
            pick.pop("A2", None)
        df = pd.DataFrame({std: raw[src] for std, src in pick.items()})
    df["CHR"] = _per_value(df["CHR"], lambda v: re.sub(r"^chr", "", v.strip(), flags=re.IGNORECASE))
    df["BP"] = pd.to_numeric(df["BP"], errors="coerce")
    df["SNP"] = df["SNP"].str.strip().str.lower()
    df = df[df["SNP"].str.match(RS_PATTERN, na=False) & df["BP"].notna()].copy()
    df["BP"] = df["BP"].astype("int64")
    for allele in ("A1", "A2"):
        if allele in df.columns:
            df[allele] = _per_value(df[allele], lambda v: v.strip().upper())
    if df.empty:
        die(f"rsID map {path.name}: no rows with an rsID and a position")
    return df.reset_index(drop=True)


def _per_value(series: pd.Series, fn) -> pd.Series:
    """fn applied once per distinct value of a low-cardinality column (CHR,
    alleles); equal results share one string object instead of one per row."""
    if isinstance(series.dtype, pd.CategoricalDtype):
        series = series.astype(object)
    return series.map({v: fn(v) for v in pd.unique(series.dropna())})


def _allele_pair(a1: pd.Series, a2: pd.Series) -> pd.Series:
    """Order-independent allele pair, e.g. (G, A) and (A, G) -> 'A/G'."""
    a1, a2 = a1.fillna(""), a2.fillna("")
    return a1.where(a1 < a2, a2) + "/" + a2.where(a1 < a2, a1)


def assign_rsids(out: pd.DataFrame, rsid_map: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Give rows without an rsID the rsID at the same CHR + BP with the same
    alleles (either order, or the complementary strand). If the map has no
    alleles, match on position only, skipping positions with several rsIDs.
    Keys are built one chromosome at a time, so only one chromosome's key
    strings exist at once (a 14M-row file against a 10M-row map)."""
    need = ~out["SNP"].str.match(RS_PATTERN, na=False)
    info = {"rows_without_rsid": int(need.sum()), "mapped": 0}
    q = out.loc[need & out["CHR"].notna() & out["BP"].notna(), ["CHR", "BP", "A1", "A2"]]
    with_alleles = {"A1", "A2"} <= set(rsid_map.columns)
    if not q.empty:
        info["matched_by"] = (
            "chr, position and alleles (either order or strand)" if with_alleles else
            "chr and position (map has no alleles; positions with several rsIDs skipped)")
    hits = []
    map_rows = rsid_map.groupby(rsid_map["CHR"].astype(str), sort=False).indices
    for chrom, rows in q.groupby(q["CHR"].astype(str), sort=False).indices.items():
        if chrom not in map_rows:
            continue
        qq = q.iloc[rows]
        m = rsid_map.iloc[map_rows[chrom]]
        pos = qq["BP"].astype("int64").astype(str)
        mpos = m["BP"].astype(str)
        if with_alleles:
            mkey = mpos + ":" + _allele_pair(m["A1"], m["A2"])
            lut = pd.Series(m["SNP"].to_numpy(), index=mkey.to_numpy())
            lut = lut[~lut.index.duplicated(keep="first")]
            fwd = pos + ":" + _allele_pair(qq["A1"], qq["A2"])
            rev = pos + ":" + _allele_pair(qq["A1"].str.translate(COMPLEMENT),
                                           qq["A2"].str.translate(COMPLEMENT))
            hit = fwd.map(lut).combine_first(rev.map(lut))
        else:
            unique = ~mpos.duplicated(keep=False)
            lut = pd.Series(m.loc[unique, "SNP"].to_numpy(), index=mpos[unique].to_numpy())
            hit = pos.map(lut)
        hits.append(hit.dropna())
    if hits:
        hit = pd.concat(hits)
        out.loc[hit.index, "SNP"] = hit
        info["mapped"] = int(len(hit))
    info["unmatched"] = info["rows_without_rsid"] - info["mapped"]
    return out, info


def to_num(series: pd.Series | None) -> pd.Series | None:
    """Numeric parse; always float so later NaN/float assignments are safe even
    when a column happens to contain only whole numbers (e.g. P = 0)."""
    if series is None:
        return None
    return pd.to_numeric(series, errors="coerce").astype(float)


# --------------------------------------------------------------------------- #
# Core harmonization (pure function, unit-tested in tests/python)
# --------------------------------------------------------------------------- #
def harmonize(raw: pd.DataFrame, mapping: dict[str, str], *, n=None, n_cases=None,
              n_controls=None, z_priority=("z", "p", "beta_se"),
              drop_ambiguous=False, min_info=None,
              min_maf=None, rsid_map=None, rsid_map_name=None,
              build=None, source_n=None, source_n_reason=None) -> tuple[pd.DataFrame, dict]:
    qc: dict = {"rows_in": int(len(raw)), "column_mapping": mapping, "removed": {}}

    def col(name):
        return raw[mapping[name]] if name in mapping else None

    for required in ("A1", "A2"):
        if required not in mapping:
            die(f"no {required} column found (header: {raw.attrs.get('header', list(raw.columns))}); use --colmap")
    if "SNP" not in mapping and (rsid_map is None or "CHR" not in mapping or "BP" not in mapping):
        die(f"no SNP column found (header: {raw.attrs.get('header', list(raw.columns))}). Give an rsID column "
            "(--colmap SNP=<column>), or CHR and BP columns plus an rsID map for the "
            "file's build (--rsid_map_grch37 / --rsid_map_grch38)")

    out = pd.DataFrame(index=raw.index)
    out["SNP"] = (col("SNP").str.strip() if "SNP" in mapping
                  else pd.Series(pd.NA, index=raw.index, dtype="object"))
    # "rs123:A:G" -> "rs123": the alleles are read from the allele columns
    suffixed = out["SNP"].str.match(RS_WITH_SUFFIX, na=False)
    if suffixed.any():
        out.loc[suffixed, "SNP"] = out.loc[suffixed, "SNP"].str.extract(RS_WITH_SUFFIX, expand=False)
        qc["snp_id_suffix_removed"] = int(suffixed.sum())
    del suffixed
    is_rs = out["SNP"].str.match(RS_PATTERN, na=False)
    upper_rs = is_rs & ~out["SNP"].str.startswith("rs", na=False)   # lowercase only where needed (memory)
    out.loc[upper_rs, "SNP"] = out.loc[upper_rs, "SNP"].str.lower()

    def by_value(series: pd.Series, fn) -> pd.Series:
        """fn applied once per distinct value (CHR, alleles: few distinct values),
        so equal results share one string object instead of one per row."""
        return series.map({v: fn(v) for v in pd.unique(series.dropna())})

    chrom = col("CHR")
    out["CHR"] = (by_value(chrom, lambda v: re.sub(r"^chr", "", v.strip(), flags=re.IGNORECASE))
                  if chrom is not None else np.nan)
    out["BP"] = to_num(col("BP")).round().astype("Int64") if "BP" in mapping else pd.NA

    out["A1"] = by_value(col("A1"), lambda v: v.strip().upper())
    out["A2"] = by_value(col("A2"), lambda v: v.strip().upper())
    if "ALT" in mapping:
        # A2 is REF; where the effect allele is the REF allele, the other one is ALT
        alt = by_value(col("ALT"), lambda v: v.strip().upper())
        a1_is_ref = (out["A1"] == out["A2"]).fillna(False)
        out.loc[a1_is_ref, "A2"] = alt[a1_is_ref]
        qc["a2_from_alt"] = int(a1_is_ref.sum())
        del alt, a1_is_ref

    header = raw.attrs.get("header", list(raw.columns))
    layout, layout_cols = detect_layout(header)
    if raw.attrs.get("layout"):                       # set by the reader (load_neale)
        qc["layout"] = raw.attrs["layout"]
    elif layout and all(mapping.get(k) == v for k, v in layout_cols.items()):
        qc["layout"] = layout
    elif (mapping["A1"].strip().lower() == "allele1" and mapping["A2"].strip().lower() == "allele2"
          and "markername" not in _lower_to_source(header)):
        qc["warning_allele_orientation"] = (
            f"effect allele taken from '{mapping['A1']}' (METAL convention: Allele1 = effect). "
            "Some software (e.g. SAIGE, effect = Allele2) uses the opposite: check which "
            "allele BETA/Z refers to, and set colmap (A1=..., A2=...) if needed.")

    # ---- rsIDs: every method matches variants by rsID ---------------------- #
    share_rs = float(is_rs.mean()) if len(out) else 1.0
    if rsid_map is not None:
        out, mapping_info = assign_rsids(out, rsid_map)
        qc["rsid_mapping"] = {"map": rsid_map_name, "build": build, **mapping_info}
    elif share_rs < NON_RSID_WARN_FRACTION:
        qc["warning_non_rsid"] = (
            f"only {share_rs:.0%} of SNP IDs are rsIDs. Every method matches variants by "
            "rsID, so the others will not be analysed. Provide an rsID map for this "
            f"file's build ({build or 'GRCh37'}): --rsid_map_grch37 or --rsid_map_grch38")

    beta = to_num(col("BETA"))
    odds = to_num(col("OR"))
    if beta is None and odds is not None:
        with np.errstate(divide="ignore", invalid="ignore"):
            beta = np.log(odds.where(odds > 0))
        qc["beta_from_or"] = True
    se = to_num(col("SE"))
    pval = to_num(col("P"))
    if pval is None and "LOG10P" in mapping:
        pval = 10.0 ** -to_num(col("LOG10P"))   # underflow -> 0 -> next Z source, P from Z
        qc["p_from_log10p"] = True
    zcol = to_num(col("Z"))

    # ---- choose Z per variant according to priority ---------------------- #
    z = pd.Series(np.nan, index=raw.index)
    source = pd.Series(pd.NA, index=raw.index, dtype="object")
    sign = np.sign(beta) if beta is not None else None
    for kind in z_priority:
        todo = z.isna()
        if kind == "z" and zcol is not None:
            cand = zcol
        elif kind == "p" and pval is not None and sign is not None:
            valid_p = pval.where((pval > 0) & (pval <= 1))
            cand = sign * stats.norm.isf(valid_p / 2)
            # a beta of exactly 0 gives sign 0 -> Z 0, which is what the data says
        elif kind == "beta_se" and beta is not None and se is not None:
            cand = beta / se.where(se > 0)
        elif kind not in {"z", "p", "beta_se"}:
            die(f"--z-priority: unknown source '{kind}'")
        else:
            continue
        cand = pd.Series(cand, index=raw.index).replace([np.inf, -np.inf], np.nan)
        take = todo & cand.notna()
        z[take] = cand[take]
        source[take] = kind
    qc["z_source_counts"] = {str(k): int(v) for k, v in source.value_counts().items()}
    out["Z"] = z
    out["BETA"] = beta if beta is not None else np.nan
    out["SE"] = se if se is not None else np.nan

    # ---- N --------------------------------------------------------------- #
    # per-variant N: N column > 2 * NEFFDIV2 > cases + controls columns
    # (map_columns keeps only the highest of these that the file has)
    ncol, n_label, effective = to_num(col("N")), mapping.get("N"), False
    if ncol is not None:
        effective = mapping["N"].lower() in EFFECTIVE_N_NAMES
    elif "NEFFDIV2" in mapping:
        ncol, n_label, effective = 2 * to_num(col("NEFFDIV2")), f"2*{mapping['NEFFDIV2']}", True
    elif "NCASES" in mapping and "NCONTROLS" in mapping:
        ncol = to_num(col("NCASES")) + to_num(col("NCONTROLS"))
        n_label = f"{mapping['NCASES']}+{mapping['NCONTROLS']}"
    if effective:
        qc["warning_effective_n"] = (
            f"N taken from '{n_label}' (effective sample size). LDSC liability-scale h2 "
            "then needs samp_prev 0.5, and n_cases/n_controls should be left empty "
            "(they would give LAVA and LDSC the wrong case proportion).")
    fallback_n = n
    if fallback_n is None and n_cases is not None and n_controls is not None:
        fallback_n = n_cases + n_controls
    if ncol is not None:
        out["N"] = ncol
        if fallback_n is not None:
            out["N"] = out["N"].fillna(fallback_n)
        qc["n_source"] = f"column:{n_label}"
    elif fallback_n is not None:
        out["N"] = float(fallback_n)
        qc["n_source"] = "samplesheet"
    elif source_n is not None:
        out["N"] = float(source_n)
        qc["n_source"] = "gwas_catalog_metadata"
    elif source_n_reason:
        die(f"no N column and no n / n_cases+n_controls in the samplesheet, and the GWAS "
            f"Catalog N cannot be used: {source_n_reason}")
    else:
        die("no N column and no n / n_cases+n_controls in the samplesheet")

    out["EAF"] = to_num(col("EAF")) if "EAF" in mapping else np.nan
    out["INFO"] = to_num(col("INFO")) if "INFO" in mapping else np.nan
    out["P"] = pval if pval is not None else np.nan

    # MAF only for --min-maf: MAF column, else derived from EAF; folded to <= 0.5
    maf = to_num(col("MAF")) if "MAF" in mapping else (
        out["EAF"] if "EAF" in mapping else None)
    out["_MAF"] = np.minimum(maf, 1 - maf) if maf is not None else np.nan
    qc["maf_source"] = (f"column:{mapping['MAF']}" if "MAF" in mapping else
                        f"EAF:{mapping['EAF']}" if "EAF" in mapping else None)
    del beta, odds, se, pval, zcol, z, source, sign, ncol, maf   # all in out now (memory)

    # ---- filters, each counted on the rows the earlier ones kept --------- #
    # (one keep mask and a single subset at the end: copying the table once per
    # filter needed several GB for a ~10M-row file)
    keep = pd.Series(True, index=out.index)

    def drop(mask: pd.Series, reason: str):
        nonlocal keep
        mask = mask.fillna(False).astype(bool).reindex(out.index, fill_value=False) & keep
        qc["removed"][reason] = int(mask.sum())
        keep &= ~mask

    low_conf = raw.attrs.get("low_confidence")
    if low_conf in raw:
        # Neale's flag (minor AF < 0.001, or expected case minor allele count < 25);
        # Neale's own LDSC files leave these variants out too
        drop(raw[low_conf], "low_confidence_variant")
    if rsid_map is not None:
        drop(~out["SNP"].str.match(RS_PATTERN, na=False), "no_rsid_after_mapping")
    drop(out["SNP"].isna() | (out["SNP"] == ""), "missing_snp")
    drop(~out["A1"].isin(VALID_ALLELES) | ~out["A2"].isin(VALID_ALLELES),
         "non_snv_or_missing_allele")
    drop(out["A1"] == out["A2"], "a1_equals_a2")
    drop(out["Z"].isna(), "missing_z")
    drop(out["N"].isna() | (out["N"] <= 0), "missing_or_nonpositive_n")
    if drop_ambiguous:
        kept = out.loc[keep]
        pair = [frozenset(x) for x in zip(kept["A1"], kept["A2"])]
        drop(pd.Series([p in AMBIGUOUS_PAIRS for p in pair], index=kept.index, dtype=bool),
             "strand_ambiguous")
        del kept
    # ---- optional QC thresholds (LDSC munge convention: remove value <= t) - #
    qc["thresholds"] = {"min_info": min_info, "min_maf": min_maf}
    # A column whose values are all missing filters nothing (missing values are
    # kept), so it gets the same "not applied" warning as an absent column.
    if min_info is not None:
        if "INFO" in mapping:
            qc["info_missing_kept"] = int((out["INFO"].isna() & keep).sum())
            if qc["info_missing_kept"] and qc["info_missing_kept"] == int(keep.sum()):
                qc["warning_min_info"] = (f"--min-info requested but every value of the INFO column "
                                          f"({mapping['INFO']}) is missing; not applied")
            drop(out["INFO"] <= min_info, f"info_le_{min_info:g}")
        else:
            qc["warning_min_info"] = "--min-info requested but the file has no INFO column; not applied"
    if min_maf is not None:
        if qc["maf_source"] is not None:
            qc["maf_missing_kept"] = int((out["_MAF"].isna() & keep).sum())
            if qc["maf_missing_kept"] and qc["maf_missing_kept"] == int(keep.sum()):
                qc["warning_min_maf"] = (f"--min-maf requested but every value of the MAF source "
                                         f"({qc['maf_source']}) is missing; not applied")
            drop(out["_MAF"] <= min_maf, f"maf_le_{min_maf:g}")
        else:
            qc["warning_min_maf"] = "--min-maf requested but the file has no MAF or EAF column; not applied"

    drop(out.loc[keep, "SNP"].duplicated(keep=False), "duplicated_snp_all_copies")
    # subset column by column, releasing each old column as it goes (memory)
    keep_np = keep.to_numpy()
    out = pd.DataFrame({c: out.pop(c).values[keep_np] for c in HARMONIZED_COLUMNS})

    # ---- P from Z where unusable ----------------------------------------- #
    # (on arrays: .loc assignment would first copy every float column)
    p = out["P"].to_numpy(dtype=float, copy=True)
    zv = out["Z"].to_numpy(dtype=float)
    with np.errstate(invalid="ignore"):
        need_p = np.isnan(p) | (p <= 0) | (p > 1)
    qc["p_recomputed_from_z"] = int(need_p.sum())
    p[need_p] = 2 * stats.norm.sf(np.abs(zv[need_p]))
    with np.errstate(invalid="ignore"):
        floored = p < MIN_P
    qc["p_floored_at_1e-300"] = int(floored.sum())
    p[floored] = MIN_P
    out["P"] = p

    chi2 = out["Z"] ** 2
    qc["rows_out"] = int(len(out))
    qc["lambda_gc"] = float(np.median(chi2) / CHISQ_MEDIAN_1DF) if len(out) else None
    qc["mean_chi2"] = float(chi2.mean()) if len(out) else None
    qc["median_n"] = float(out["N"].median()) if len(out) else None
    return out, qc


def load_input(path: Path, overrides: dict[str, str], gwas_catalog=False,
               chunksize=None) -> tuple[pd.DataFrame, dict[str, str]]:
    """Map the header, then read only the mapped columns (numeric ones parsed
    while reading, CHR/alleles as shared strings): a ~10M-row file then fits in
    a few GB. harmonize() gives the same result as on a plain read_table()."""
    header = read_header(path)
    if gwas_catalog:
        overrides = {**gwas_catalog_overrides(header), **overrides}   # --colmap wins
    mapping = map_columns(header, overrides)
    if is_neale(header) and not {"SNP", "CHR", "BP", "A1", "A2", "EAF"} & set(overrides):
        return load_neale(path, header, mapping, chunksize)
    usecols = list(dict.fromkeys(mapping.values()))
    numeric = [c for c in usecols
               if not any(std in STRING_COLUMNS for std, src in mapping.items() if src == c)]
    shared = [mapping[s] for s in ("CHR", "A1", "A2", "ALT") if s in mapping and mapping[s] not in numeric]
    raw = read_table(path, usecols=usecols, numeric=numeric, shared=shared, chunksize=chunksize)
    raw.attrs["header"] = header
    return raw, mapping


def load_neale(path: Path, header: list[str], mapping: dict[str, str],
               chunksize=None) -> tuple[pd.DataFrame, dict[str, str]]:
    """load_input() for a Neale round 2 file: N, BETA, SE, P as mapped; SNP =
    variant (chr:pos:ref:alt, to be mapped to rsIDs with --rsid-map); CHR, BP,
    alleles and EAF from split_neale_variant()."""
    src = _lower_to_source(header)
    mapping = {k: v for k, v in mapping.items() if k not in {"SNP", "ALT", "MAF", *NEALE_DERIVED}}
    helpers = [src["minor_af"], src["minor_allele"], src["low_confidence_variant"]]
    numeric = list(dict.fromkeys([*mapping.values(), src["minor_af"]]))
    usecols = list(dict.fromkeys([src["variant"], *numeric, *helpers]))
    raw = read_table(path, usecols=usecols, numeric=numeric,
                     shared=[src["minor_allele"], src["low_confidence_variant"]], chunksize=chunksize,
                     transform=lambda chunk: split_neale_variant(chunk, src))
    mapping = {"SNP": src["variant"], **NEALE_DERIVED, **mapping}
    raw.attrs.update(header=header, layout="neale", low_confidence=NEALE_LOW_CONFIDENCE)
    return raw, mapping


def main(argv=None):
    args = parse_args(argv)
    source = json.loads(Path(args.source_info).read_text()) if args.source_info else None
    raw, mapping = load_input(Path(args.input), parse_overrides(args.colmap),
                              gwas_catalog=bool(source and source.get("source") == "gwas_catalog"))
    rsid_map = read_rsid_map(Path(args.rsid_map)) if args.rsid_map else None
    harmonized, qc = harmonize(
        raw, mapping, n=args.n, n_cases=args.n_cases, n_controls=args.n_controls,
        z_priority=tuple(x.strip() for x in args.z_priority.split(",") if x.strip()),
        drop_ambiguous=args.drop_ambiguous, min_info=args.min_info,
        min_maf=args.min_maf, rsid_map=rsid_map,
        rsid_map_name=Path(args.rsid_map).name if args.rsid_map else None,
        build=args.build,
        source_n=source.get("n") if source else None,
        source_n_reason=source.get("n_reason") if source else None)
    if source:
        qc["source"] = {k: source.get(k) for k in (
            "source", "accession", "url", "file", "md5", "md5_checked", "genome_assembly",
            "file_type", "date_metadata_last_modified", "trait", "samples", "n", "warnings")}
        for w in source.get("warnings") or []:
            print(f"WARNING ({args.id}, {source.get('accession')}): {w}", file=sys.stderr)
    for key in ("warning_min_info", "warning_min_maf", "warning_effective_n", "warning_non_rsid",
                "warning_allele_orientation"):
        if key in qc:
            print(f"WARNING ({args.id}): {qc[key]}", file=sys.stderr)
    if "rsid_mapping" in qc:
        m = qc["rsid_mapping"]
        print(f"{args.id}: rsIDs assigned to {m['mapped']} of {m['rows_without_rsid']} variants "
              f"without one ({m['map']}, {m['build']}); {m['unmatched']} dropped", file=sys.stderr)
    qc = {"id": args.id, "input": Path(args.input).name, **qc}
    if qc["rows_out"] == 0:
        die(f"{args.id}: no variants left after harmonization; see QC: {json.dumps(qc)}")
    harmonized.to_csv(f"{args.out}.harmonized.tsv.gz", sep="\t", index=False,
                      na_rep="NA", float_format="%.8g",
                      compression={"method": "gzip", "mtime": 0})  # mtime 0: byte-identical reruns
    with open(f"{args.out}.qc.json", "w") as fh:
        json.dump(qc, fh, indent=2)
    print(json.dumps(qc, indent=2))


if __name__ == "__main__":
    main()
