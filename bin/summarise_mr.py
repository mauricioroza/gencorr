#!/usr/bin/env python3
"""
summarise_mr.py - merge the per-exposure Mendelian randomization tables
(run_mr.R) and the pair-level status rows into mr/gencorr_mr_results.tsv.

  * every input is checked against MR_RESULT_COLUMNS (gencorr_common.py) and the
    merged table may not contain a (exposure, outcome, estimator) twice
  * --overlap: LDSC's sampling-correlation matrix (parse_ldsc.py,
    gencorr.sample_overlap.txt, built from the cross-trait intercepts). Its
    value for the pair is added to extra as `ldsc_sampling_corr`: clearly
    non-zero values point to overlapping samples, which bias two-sample MR
    towards the observational association when instruments are weak
    (Burgess et al. 2016, Genet Epidemiol 40:597). Reported only, nothing is
    corrected.
  * multiple testing, per estimator over all its status-ok rows in the run:
    `p_bonferroni`, `q_fdr` (Benjamini-Hochberg) and `n_tests` in extra
    (same keys as the LAVA table, merge_results.py --adjust-p).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gencorr_common import (MR_ESTIMATORS, MR_RESULT_COLUMNS, die, read_tsv,  # noqa: E402
                            validate_mr_results, write_tsv)
from merge_results import _add_keys, bh_qvalues  # noqa: E402

KEY = ["exposure", "outcome", "estimator"]


def merge(paths: list[Path]) -> pd.DataFrame:
    tables = [validate_mr_results(read_tsv(p), str(p)) for p in paths]
    tables = [t for t in tables if len(t)]
    if not tables:
        return pd.DataFrame(columns=MR_RESULT_COLUMNS)
    merged = pd.concat(tables, ignore_index=True)
    dup = merged.astype({"estimator": str}).duplicated(KEY, keep=False)
    if dup.any():
        die("duplicated MR rows for (exposure, outcome, estimator):\n"
            + merged.loc[dup, KEY].head(20).to_string(index=False))
    order = {e: i for i, e in enumerate(MR_ESTIMATORS)}
    merged["_est"] = merged["estimator"].map(order).fillna(-1)
    merged = merged.sort_values(["exposure", "outcome", "_est"], kind="mergesort")
    return merged.drop(columns="_est")[MR_RESULT_COLUMNS].reset_index(drop=True)


def read_overlap(path: str) -> pd.DataFrame:
    """parse_ldsc.write_overlap format: header = trait names, rows = name + values."""
    with open(path, encoding="utf-8") as fh:
        names = fh.readline().split()
        rows = [line.split() for line in fh if line.strip()]
    return pd.DataFrame([[float(v) for v in r[1:]] for r in rows],
                        index=[r[0] for r in rows], columns=names)


def add_overlap(df: pd.DataFrame, mat: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    values = []
    for exp, out, extra in zip(df["exposure"], df["outcome"], df["extra"]):
        if exp in mat.index and out in mat.columns:
            values.append(_add_keys(extra, {"ldsc_sampling_corr": float(mat.loc[exp, out])}))
        else:
            values.append(extra)
    df["extra"] = values
    return df


def adjust_p(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    tested = (df["status"] == "ok") & np.isfinite(pd.to_numeric(df["p"], errors="coerce"))
    for _est, idx in df[tested].groupby("estimator").groups.items():
        p = df.loc[idx, "p"].astype(float).to_numpy()
        m = len(p)
        bonf = np.minimum(p * m, 1.0)
        q = bh_qvalues(p)
        df.loc[idx, "extra"] = [
            _add_keys(e, {"p_bonferroni": float(b), "q_fdr": float(qq), "n_tests": m})
            for e, b, qq in zip(df.loc[idx, "extra"], bonf, q)]
    return df


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, help="output TSV")
    p.add_argument("--overlap", help="LDSC sampling-correlation matrix (gencorr.sample_overlap.txt)")
    p.add_argument("inputs", nargs="*", help="MR tables (run_mr.R *.mr.tsv, status rows)")
    args = p.parse_args(argv)
    merged = merge([Path(x) for x in args.inputs])
    if args.overlap and len(merged):
        merged = add_overlap(merged, read_overlap(args.overlap))
    if len(merged):
        merged = adjust_p(merged)
    write_tsv(merged, args.out)
    counts = merged.groupby(["estimator", "status"], dropna=False).size().to_dict() if len(merged) else {}
    print(f"merged {len(args.inputs)} tables -> {len(merged)} rows; (estimator, status): {counts}")


if __name__ == "__main__":
    main()
