#!/usr/bin/env python3
"""
export_sumstats.py - write a harmonized summary statistics file in the column
layout a specific method expects.

Each method declares its layout in FORMATS. To support a new method, add one
entry (see docs/extending.md); no other code needs to change.

A format entry has:
  columns   ordered list of (output_name, harmonized_column)
  optional  harmonized columns that are written only when they are non-missing
            for at least `min_coverage` of the variants. LDSC drops every row
            with a missing INFO/FRQ, so a half-empty optional column would
            silently discard variants; skipping it instead keeps them.
  sep       field separator
  compress  gzip the output or not

  derive    optional function(df) -> df run on the whole file before --snp-list
            and --max-p (format 'mr' fills BETA/SE, see derive_mr_effects)

--snp-list restricts the export to the SNP IDs in a list (first column of a
whitespace-separated file, header optional, plain or gzipped), e.g. LDSC's
w_hm3.snplist. Only IDs are matched, not alleles: allele alignment is done by
each method (LAVA aligns to its LD reference).

--max-p keeps only variants with P below a threshold (MR instrument candidates).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gencorr_common import HARMONIZED_COLUMNS, NA_VALUES, die, open_text  # noqa: E402

HEADER_TOKENS = {"snp", "rsid", "rs_id", "id", "snpid", "marker", "variant_id"}

FORMATS = {
    # Input for ldsc munge_sumstats.py. munge recomputes Z from P and takes the
    # sign from Z (--signed-sumstats Z,0).
    "ldsc": {
        "columns": [("SNP", "SNP"), ("A1", "A1"), ("A2", "A2"), ("Z", "Z"),
                    ("P", "P"), ("N", "N")],
        "optional": [("INFO", "INFO"), ("FRQ", "EAF")],
        "min_coverage": 0.99,
        "sep": "\t",
        "compress": True,
    },
    # Input for LAVA process.input(): SNP, A1, A2, N and a Z statistic ("Z").
    "lava": {
        "columns": [("SNP", "SNP"), ("A1", "A1"), ("A2", "A2"), ("Z", "Z"),
                    ("N", "N")],
        "optional": [],
        "min_coverage": 1.0,
        "sep": "\t",
        "compress": False,  # LAVA reads with data.table::fread; plain is fastest
    },
    # Input for LDAK/SumHer --summary: Predictor A1 A2 n Z (space-separated).
    # Predictor names must match the tagging file: rsIDs by default, or chr:bp
    # (GRCh37) with --predictor-positions, for older LDAK tagging files (the
    # current pre-computed ones use rsIDs).
    "sumher": {
        "columns": [("Predictor", "SNP"), ("A1", "A1"), ("A2", "A2"), ("n", "N"),
                    ("Z", "Z")],
        "optional": [],
        "min_coverage": 1.0,
        "sep": " ",
        "compress": False,  # LDAK reads plain text
    },
    # Input for Popcorn fit --sfile1/--sfile2: rsid a1 a2 N Z (tab-separated).
    # Only Z is given (no beta/SE), so Popcorn uses the harmonized Z like every
    # other method (it would recompute Z from beta/SE otherwise).
    "popcorn": {
        "columns": [("rsid", "SNP"), ("a1", "A1"), ("a2", "A2"), ("N", "N"), ("Z", "Z")],
        "optional": [],
        "min_coverage": 1.0,
        "sep": "\t",
        "compress": False,
    },
}

# Share of variants that must have a value for a column to be used for MR
MR_MIN_COVERAGE = 0.99


def derive_mr_effects(df: pd.DataFrame) -> pd.DataFrame:
    """Effect sizes for Mendelian randomization (format 'mr').

    MR needs BETA and SE on one scale for the whole trait:
      * BETA reported for >= 99% of variants (scale 'beta': per-allele effect,
        log-odds for binary traits; rows without BETA dropped). A missing SE is
        derived as |BETA / Z| (SE_FROM_Z = 1): Z itself came from the reported
        P or BETA/SE (e.g. an OR + P file has no SE).
      * otherwise, EAF given for >= 99% of variants (scale 'standardized'): the
        effect per SD of the trait from Z, EAF and N (Zhu et al. 2016, Nat Genet
        48:481): BETA = Z / sqrt(2f(1-f)(N + Z^2)), SE = 1 / sqrt(2f(1-f)(N + Z^2)).
        Rows without EAF dropped.
      * otherwise the trait cannot be used for MR: no rows are written and
        run_mr.R reports its pairs with status no_effect_sizes.
    Rows whose BETA or SE cannot be computed, or with SE <= 0, are dropped.
    """
    df = df.copy()
    n = len(df)
    beta_cov = df["BETA"].notna().mean() if n else 0.0
    eaf_cov = df["EAF"].notna().mean() if n else 0.0
    z = df["Z"].astype(float)
    if beta_cov >= MR_MIN_COVERAGE:
        scale = "beta"
        se_missing = df["SE"].isna() & df["BETA"].notna()
        with np.errstate(divide="ignore", invalid="ignore"):
            se_from_z = (df["BETA"] / z).abs()
        df.loc[se_missing, "SE"] = se_from_z[se_missing]
        df["SE_FROM_Z"] = se_missing.astype(int)
        print(f"mr: scale 'beta'; SE derived from BETA/Z for {int(se_missing.sum())} of {n} variants")
    elif eaf_cov >= MR_MIN_COVERAGE:
        scale = "standardized"
        f = df["EAF"].astype(float)
        with np.errstate(divide="ignore", invalid="ignore"):
            denom = np.sqrt(2 * f * (1 - f) * (df["N"].astype(float) + z ** 2))
            df["BETA"] = z / denom
            df["SE"] = 1 / denom
        df["SE_FROM_Z"] = 1
        print(f"WARNING: mr: BETA is missing for {100 * (1 - beta_cov):.1f}% of variants; "
              "using standardized effects (per SD of the trait) from Z, EAF and N")
    else:
        print(f"WARNING: mr: BETA is missing for {100 * (1 - beta_cov):.1f}% and EAF for "
              f"{100 * (1 - eaf_cov):.1f}% of variants: no effect sizes for MR, the trait's "
              "MR pairs get status no_effect_sizes")
        out = df.iloc[0:0].copy()
        out["SE_FROM_Z"] = pd.Series(dtype=int)
        out["SCALE"] = pd.Series(dtype=str)
        out.attrs["header_comment"] = "# gencorr mr export: scale=none"
        return out
    usable = (np.isfinite(df["BETA"].astype(float)) & np.isfinite(df["SE"].astype(float))
              & (df["SE"].astype(float) > 0))
    if (~usable).any():
        print(f"mr: dropped {int((~usable).sum())} variants without a usable BETA/SE")
    df = df.loc[usable].copy()
    df["SCALE"] = scale
    df.attrs["header_comment"] = f"# gencorr mr export: scale={scale}"
    return df


FORMATS.update({
    # Instrument candidates for clumping (plink --clump): SNP and P only;
    # export with --max-p <threshold> (task.ext.args of EXPORT_MR_CLUMP).
    "mr_clump": {
        "columns": [("SNP", "SNP"), ("P", "P")],
        "optional": [],
        "min_coverage": 1.0,
        "sep": "\t",
        "compress": False,
    },
    # Effect sizes for run_mr.R (Mendelian randomization), restricted with
    # --snp-list to the union of all exposures' instruments. SCALE says what
    # BETA is ('beta' or 'standardized'), SE_FROM_Z whether SE was derived.
    "mr": {
        "columns": [("SNP", "SNP"), ("A1", "A1"), ("A2", "A2"), ("BETA", "BETA"), ("SE", "SE"),
                    ("Z", "Z"), ("P", "P"), ("N", "N"), ("SE_FROM_Z", "SE_FROM_Z"),
                    ("SCALE", "SCALE")],
        "optional": [("EAF", "EAF")],
        "min_coverage": 0.0,   # EAF is written whenever present (NA allowed): used for palindromes
        "sep": "\t",
        "compress": False,
        "derive": derive_mr_effects,
    },
})


def export(df: pd.DataFrame, fmt: str) -> pd.DataFrame:
    if fmt not in FORMATS:
        die(f"unknown format '{fmt}' (known: {', '.join(FORMATS)})")
    spec = FORMATS[fmt]
    missing = [c for c in HARMONIZED_COLUMNS if c not in df.columns]
    if missing:
        die(f"input is not a harmonized file, missing {missing}")
    out = pd.DataFrame({name: df[src] for name, src in spec["columns"]})
    for name, src in spec["optional"]:
        coverage = df[src].notna().mean() if len(df) else 0.0
        if coverage >= spec["min_coverage"]:
            out[name] = df[src]
    # Required columns must be complete; harmonize_sumstats guarantees this,
    # this check protects against hand-made inputs.
    required = [name for name, _ in spec["columns"]]
    bad = out[required].isna().any(axis=1)
    if bad.any():
        out = out.loc[~bad]
        print(f"WARNING: dropped {int(bad.sum())} rows with missing required "
              f"values for format '{fmt}'", file=sys.stderr)
    return out


def read_snp_list(path: str, allow_empty: bool = False) -> set[str]:
    """IDs from the first column; a header line is skipped; rsIDs lower-cased
    (the harmonizer lower-cases rsIDs too, so 'RS123' and 'rs123' match)."""
    ids = set()
    with open_text(path) as fh:
        for i, line in enumerate(fh):
            fields = line.split()
            if not fields:
                continue
            first = fields[0]
            if i == 0 and first.lower() in HEADER_TOKENS:
                continue
            ids.add(first.lower() if first[:2].lower() == "rs" else first)
    if not ids and not allow_empty:
        die(f"--snp-list {path} contains no SNP IDs")
    return ids


def restrict(df: pd.DataFrame, ids: set[str]) -> pd.DataFrame:
    keep = df["SNP"].isin(ids)
    print(f"snp-list: kept {int(keep.sum())} of {len(df)} variants "
          f"({len(ids)} IDs in list)")
    return df.loc[keep]


def to_positions(df: pd.DataFrame, path: str) -> pd.DataFrame:
    """Rename SNP IDs to 'CHR:BP' using an rsID -> position table (PLINK .bim or a
    CHR/BP/SNP table; read like an rsID map). Variants without a position, and
    rsIDs or positions that occur more than once in the table, are dropped."""
    from harmonize_sumstats import read_rsid_map  # same bin/ directory
    table = read_rsid_map(Path(path))
    table = table.drop_duplicates(subset=["SNP", "CHR", "BP"])
    table = table[~table["SNP"].duplicated(keep=False)]
    pos = table["CHR"].astype(str) + ":" + table["BP"].astype(str)
    table = table[~pos.duplicated(keep=False)]
    lookup = pd.Series((table["CHR"].astype(str) + ":" + table["BP"].astype(str)).to_numpy(),
                       index=table["SNP"].to_numpy())
    new_ids = df["SNP"].map(lookup)
    keep = new_ids.notna()
    print(f"predictor-positions: {int(keep.sum())} of {len(df)} variants have a unique "
          f"position in {Path(path).name}; the rest are dropped")
    out = df.loc[keep].copy()
    out["SNP"] = new_ids[keep]
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="*.harmonized.tsv.gz")
    p.add_argument("--format", required=True, choices=sorted(FORMATS))
    p.add_argument("--out", required=True,
                   help="output file name ('.gz' is appended for compressed formats)")
    p.add_argument("--snp-list", help="keep only SNP IDs in this list (e.g. w_hm3.snplist)")
    p.add_argument("--predictor-positions",
                   help="name variants CHR:BP using this rsID -> position table (PLINK .bim or "
                        "CHR/BP/SNP table), for LDAK tagging files with CHR:BP names (older releases)")
    p.add_argument("--max-p", type=float,
                   help="keep only variants with P < this value (e.g. 5e-8 for MR instruments)")
    args = p.parse_args(argv)

    df = pd.read_csv(args.input, sep="\t", na_values=NA_VALUES, keep_default_na=False,
                     dtype={"SNP": str, "CHR": str, "A1": str, "A2": str})
    derive = FORMATS[args.format].get("derive")
    header_comment = None
    if derive:
        df = derive(df)    # on the whole file: the scale is decided per trait
        # first line of the output (e.g. the MR scale, which an empty file must keep too)
        header_comment = df.attrs.get("header_comment")
    if args.max_p is not None:
        keep = df["P"] < args.max_p
        print(f"max-p: kept {int(keep.sum())} of {len(df)} variants with P < {args.max_p:g}")
        df = df.loc[keep]
    if args.snp_list:
        # MR exports may legitimately be empty (no instruments anywhere, or none
        # of them in this trait): run_mr.R reports that per pair
        df = restrict(df, read_snp_list(args.snp_list, allow_empty=bool(derive)))
        if df.empty and not derive:
            die("no variants left after --snp-list: check the list uses the same "
                "IDs (rsIDs) as the summary statistics")
    if args.predictor_positions:
        df = to_positions(df, args.predictor_positions)
        if df.empty:
            die("no variants left after --predictor-positions: check the table has the "
                "summary statistics' rsIDs")
    out = export(df, args.format)
    spec = FORMATS[args.format]
    path = args.out
    if spec["compress"] and not path.endswith(".gz"):
        path += ".gz"   # the format decides compression; the name always says so
    if header_comment:
        if spec["compress"]:
            die("header comments are only supported for uncompressed formats")
        with open(path, "w", encoding="utf-8", newline="") as fh:
            fh.write(header_comment + "\n")
            out.to_csv(fh, sep=spec["sep"], index=False, na_rep="NA", float_format="%.8g")
    else:
        out.to_csv(path, sep=spec["sep"], index=False, na_rep="NA",
                   float_format="%.8g", compression={"method": "gzip", "mtime": 0} if spec["compress"] else None)
    print(f"{args.format}: wrote {len(out)} variants to {path}, columns {list(out.columns)}")


if __name__ == "__main__":
    main()
