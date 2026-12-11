"""
Unit tests for the Python side of Mendelian randomization (docs/mr.md):
export_sumstats.py formats 'mr' / 'mr_clump', the MR results contract
(gencorr_common.validate_mr_results) and summarise_mr.py.
"""

import json

import numpy as np
import pandas as pd
import pytest

from conftest import BIN, run
from export_sumstats import derive_mr_effects, export
from gencorr_common import MR_RESULT_COLUMNS, read_tsv, validate_mr_results
from summarise_mr import adjust_p, add_overlap, merge


def harmonized(**cols):
    n = len(cols["Z"])
    base = {"SNP": [f"rs{i}" for i in range(1, n + 1)], "CHR": ["1"] * n,
            "BP": list(range(1000, 1000 + n)), "A1": ["A"] * n, "A2": ["G"] * n,
            "BETA": [np.nan] * n, "SE": [np.nan] * n, "P": [0.01] * n, "N": [10000.0] * n,
            "EAF": [np.nan] * n, "INFO": [np.nan] * n}
    base.update(cols)
    return pd.DataFrame(base)


# ------------------------------------------------------------ derive_mr_effects --
def test_reported_beta_and_se_are_kept():
    df = harmonized(Z=[2.0, -4.0], BETA=[0.1, -0.2], SE=[0.05, 0.05])
    out = derive_mr_effects(df)
    assert out["SCALE"].tolist() == ["beta", "beta"]
    assert out["SE_FROM_Z"].tolist() == [0, 0]
    assert out["SE"].tolist() == [0.05, 0.05]
    assert out.attrs["header_comment"] == "# gencorr mr export: scale=beta"


def test_missing_se_is_derived_from_beta_and_z():
    # e.g. an OR + P file: BETA = ln OR, Z from P, no SE
    df = harmonized(Z=[2.0, -4.0], BETA=[0.1, -0.2], SE=[np.nan, 0.05])
    out = derive_mr_effects(df)
    assert out["SE"].tolist() == pytest.approx([0.05, 0.05])
    assert out["SE_FROM_Z"].tolist() == [1, 0]


def test_z_zero_without_se_is_dropped():
    # SE = |BETA / 0| is infinite: no usable effect size
    df = harmonized(Z=[0.0, 3.0], BETA=[0.0, 0.3], SE=[np.nan, np.nan])
    out = derive_mr_effects(df)
    assert out["SNP"].tolist() == ["rs2"]


def test_standardized_effects_from_z_eaf_n():
    z, f, n = 5.0, 0.3, 10000.0
    df = harmonized(Z=[z], EAF=[f], N=[n])
    out = derive_mr_effects(df)
    denom = np.sqrt(2 * f * (1 - f) * (n + z ** 2))
    assert out["SCALE"].tolist() == ["standardized"]
    assert out["BETA"].iloc[0] == pytest.approx(z / denom)
    assert out["SE"].iloc[0] == pytest.approx(1 / denom)


def test_no_beta_and_no_eaf_gives_no_rows_and_scale_none():
    df = harmonized(Z=[2.0, 3.0])
    out = derive_mr_effects(df)
    assert out.empty
    assert out.attrs["header_comment"] == "# gencorr mr export: scale=none"


def test_scale_is_decided_for_the_whole_trait():
    # 1 of 200 variants without BETA (99.5% coverage): scale beta, that row dropped
    z = [2.0] * 200
    beta = [0.1] * 199 + [np.nan]
    out = derive_mr_effects(harmonized(Z=z, BETA=beta, SE=[0.05] * 200))
    assert set(out["SCALE"]) == {"beta"} and len(out) == 199


def test_mr_format_columns():
    df = derive_mr_effects(harmonized(Z=[2.0], BETA=[0.1], SE=[0.05], EAF=[0.3]))
    out = export(df, "mr")
    assert list(out.columns) == ["SNP", "A1", "A2", "BETA", "SE", "Z", "P", "N",
                                 "SE_FROM_Z", "SCALE", "EAF"]


# ---------------------------------------------------------- export_sumstats CLI --
def write_harmonized(path, df):
    df.to_csv(path, sep="\t", index=False, na_rep="NA", compression="gzip")


def test_cli_mr_clump_max_p(tmp_path):
    df = harmonized(Z=[6.0, 2.0, -7.0], P=[1e-9, 0.04, 2e-12])
    write_harmonized(tmp_path / "t.harmonized.tsv.gz", df)
    run(["python3", BIN / "export_sumstats.py", "--input", tmp_path / "t.harmonized.tsv.gz",
         "--format", "mr_clump", "--out", tmp_path / "t.mr_clump.tsv", "--max-p", "5e-8"])
    out = pd.read_csv(tmp_path / "t.mr_clump.tsv", sep="\t")
    assert out["SNP"].tolist() == ["rs1", "rs3"] and list(out.columns) == ["SNP", "P"]


def test_cli_mr_header_comment_and_snp_list(tmp_path):
    df = harmonized(Z=[6.0, 2.0, -7.0], BETA=[0.6, 0.2, -0.7], SE=[0.1, 0.1, 0.1])
    write_harmonized(tmp_path / "t.harmonized.tsv.gz", df)
    (tmp_path / "list").write_text("SNP\nrs3\nrs9\n")
    run(["python3", BIN / "export_sumstats.py", "--input", tmp_path / "t.harmonized.tsv.gz",
         "--format", "mr", "--out", tmp_path / "t.mr.tsv", "--snp-list", tmp_path / "list"])
    lines = (tmp_path / "t.mr.tsv").read_text().splitlines()
    assert lines[0] == "# gencorr mr export: scale=beta"
    out = pd.read_csv(tmp_path / "t.mr.tsv", sep="\t", comment="#")
    assert out["SNP"].tolist() == ["rs3"]


def test_cli_mr_empty_list_and_no_effect_sizes_do_not_fail(tmp_path):
    # Z only, no EAF: no effect sizes; empty instrument list: still a valid file
    write_harmonized(tmp_path / "t.harmonized.tsv.gz", harmonized(Z=[6.0, 2.0]))
    (tmp_path / "list").write_text("SNP\n")
    run(["python3", BIN / "export_sumstats.py", "--input", tmp_path / "t.harmonized.tsv.gz",
         "--format", "mr", "--out", tmp_path / "t.mr.tsv", "--snp-list", tmp_path / "list"])
    lines = (tmp_path / "t.mr.tsv").read_text().splitlines()
    assert lines[0] == "# gencorr mr export: scale=none"
    assert lines[1].startswith("SNP\tA1\tA2\tBETA") and len(lines) == 2


# ------------------------------------------------------------- results contract --
def mr_row(**kw):
    row = {"method": "mr", "estimator": "ivw", "exposure": "a", "outcome": "b", "n_snps": 10,
           "estimate": 0.1, "se": 0.05, "ci_low": 0.0, "ci_high": 0.2, "p": 0.04,
           "status": "ok", "extra": "{}"}
    row.update(kw)
    return row


def test_validate_mr_results_accepts_status_rows_without_estimator():
    df = pd.DataFrame([mr_row(), mr_row(estimator=None, status="cross_ancestry", estimate=None)])
    assert list(validate_mr_results(df).columns) == MR_RESULT_COLUMNS


@pytest.mark.parametrize("bad, message", [
    (mr_row(estimator="foo"), "unknown estimators"),
    (mr_row(estimator=None), "need an estimator"),
    (mr_row(outcome="a"), "must differ"),
    (mr_row(method="ldsc"), "method must be 'mr'"),
    (mr_row(extra="{not json"), "not valid JSON"),
])
def test_validate_mr_results_rejects(bad, message):
    with pytest.raises(ValueError, match=message):
        validate_mr_results(pd.DataFrame([bad]))


def test_validate_mr_results_rejects_duplicates():
    with pytest.raises(ValueError, match="duplicated"):
        validate_mr_results(pd.DataFrame([mr_row(), mr_row()]))


# ------------------------------------------------------------------ summarise --
def write_mr(path, rows):
    pd.DataFrame(rows, columns=MR_RESULT_COLUMNS).to_csv(path, sep="\t", index=False, na_rep="NA")
    return path


def test_merge_sorts_and_rejects_duplicates_across_tables(tmp_path):
    a = write_mr(tmp_path / "a.tsv", [mr_row(exposure="b", outcome="a", estimator="egger"),
                                      mr_row(exposure="b", outcome="a", estimator="ivw")])
    b = write_mr(tmp_path / "b.tsv", [mr_row(estimator=None, status="cross_ancestry")])
    merged = merge([a, b])
    assert merged[["exposure", "estimator"]].fillna("NA").values.tolist() == [
        ["a", "NA"], ["b", "ivw"], ["b", "egger"]]
    c = write_mr(tmp_path / "c.tsv", [mr_row(exposure="b", outcome="a", estimator="ivw")])
    with pytest.raises(SystemExit):
        merge([a, c])


def test_overlap_and_fdr_are_added_to_extra():
    df = pd.DataFrame([mr_row(p=0.01, extra='{"q":1}'),
                       mr_row(exposure="b", outcome="a", p=0.04),
                       mr_row(estimator="egger", p=0.5),
                       mr_row(estimator="egger", exposure="b", outcome="a", status="too_few_instruments", p=None)])
    mat = pd.DataFrame([[1.0, 0.05], [0.05, 1.0]], index=["a", "b"], columns=["a", "b"])
    out = adjust_p(add_overlap(df, mat))
    e = [json.loads(x) for x in out["extra"]]
    assert e[0]["q"] == 1 and e[0]["ldsc_sampling_corr"] == 0.05
    assert e[0]["n_tests"] == 2 and e[0]["p_bonferroni"] == pytest.approx(0.02)
    assert e[1]["q_fdr"] == pytest.approx(0.04)          # BH: max over (0.02, 0.04)
    assert e[2]["n_tests"] == 1                           # per estimator
    assert "n_tests" not in e[3]                          # not tested


def test_summarise_cli_writes_validated_table(tmp_path):
    a = write_mr(tmp_path / "a.mr_results.tsv", [mr_row()])
    run(["python3", BIN / "summarise_mr.py", "--out", tmp_path / "out.tsv", a])
    out = read_tsv(tmp_path / "out.tsv")
    assert list(out.columns) == MR_RESULT_COLUMNS and len(out) == 1
