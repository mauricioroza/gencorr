"""
Oracle tests: gencorr's MR runner (bin/run_mr.R) on the LAVA vignette traits.

1. Estimates: MendelianRandomization called directly (tests/oracle/mr_native.R)
   on the instruments run_mr.R used gives IDENTICAL estimates, SEs, CIs, p-values,
   Egger intercept and Q (same seeds, so the same bootstrap draws).
2. Alignment: an independent Python implementation of the allele rules (same
   alleles, swapped, opposite strand, palindromes via EAF, TwoSampleMR action 2)
   on the harmonized files gives the same instruments, signs and drop reasons.
3. Steiger: r2 = z^2/(z^2 + N - 2) and the Fisher-z direction test recomputed
   in Python (scipy) match extra.
4. Invariance: an outcome analysed alone or together with others (in either
   order) gives identical rows (per-pair seeds).
5. Clumping: PLINK's index variants are the instruments: every used SNP is a
   clumped SNP below the threshold, and no two used SNPs are within the window
   with r2 above the threshold (checked with plink --r2 on the reference).

Needs Rscript + MendelianRandomization + plink (e.g. the gencorr-mr image).
"""

import json

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from conftest import BIN, REPO, requires_mr, run

pytestmark = requires_mr

EXPOSURE = "bmi"                       # continuous, BETA/SE, no EAF
OUTCOMES = ["neuro", "depression"]     # continuous with EAF; binary LogOR with Freq
CASES = {"depression": (170756, 329443)}
SEED = 20201231
P_THR = 5e-8
ORACLE = REPO / "tests" / "oracle" / "mr_native.R"
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


@pytest.fixture(scope="module")
def mr_run(vignette, tmp_path_factory):
    d = tmp_path_factory.mktemp("mr")
    for t in [EXPOSURE] + OUTCOMES:
        extra = []
        if t in CASES:
            extra = ["--n-cases", CASES[t][0], "--n-controls", CASES[t][1]]
        run(["python3", BIN / "harmonize_sumstats.py", "--input", vignette / f"{t}.sumstats.txt",
             "--id", t, "--out", d / t] + extra)
    run(["python3", BIN / "export_sumstats.py", "--input", d / f"{EXPOSURE}.harmonized.tsv.gz",
         "--format", "mr_clump", "--out", d / "cand.tsv", "--max-p", P_THR])
    run(["plink", "--bfile", vignette / "g1000_test", "--clump", d / "cand.tsv",
         "--clump-snp-field", "SNP", "--clump-field", "P", "--clump-p1", P_THR, "--clump-p2", P_THR,
         "--clump-r2", "0.001", "--clump-kb", "10000", "--out", d / "clump"])
    clumped = pd.read_csv(d / "clump.clumped", sep=r"\s+")
    (d / "union").write_text("SNP\n" + "\n".join(clumped["SNP"]) + "\n")
    for t in [EXPOSURE] + OUTCOMES:
        run(["python3", BIN / "export_sumstats.py", "--input", d / f"{t}.harmonized.tsv.gz",
             "--format", "mr", "--out", d / f"{t}.mr.tsv", "--snp-list", d / "union"])

    def runner(outcomes, out, effect_scales=None, exposure_effect_scale=None):
        # effect_scales: {outcome: auto|log_odds|linear} adds the manifest's optional column
        header = "id\tfile\tbinary" + ("\teffect_scale" if effect_scales is not None else "")
        rows = [header] + [f"{o}\t{d / (o + '.mr.tsv')}\t{'TRUE' if o in CASES else 'FALSE'}"
                           + (f"\t{effect_scales.get(o, 'auto')}" if effect_scales is not None else "")
                           for o in outcomes]
        (d / f"{out}.outcomes.tsv").write_text("\n".join(rows) + "\n")
        extra = ["--exposure-effect-scale", exposure_effect_scale] if exposure_effect_scale else []
        run(["Rscript", BIN / "run_mr.R", "--exposure", EXPOSURE, "--exposure-file", d / f"{EXPOSURE}.mr.tsv",
             "--exposure-binary", "FALSE", "--clumped", d / "clump.clumped", "--clump-log", d / "clump.log",
             "--outcomes", d / f"{out}.outcomes.tsv", "--out", d / out, "--seed", SEED] + extra)
        res = pd.read_csv(d / f"{out}.mr_results.tsv", sep="\t", dtype={"estimator": str})
        inst = pd.read_csv(d / f"{out}.mr_instruments.tsv", sep="\t")
        return res, inst

    res, inst = runner(OUTCOMES, "all")
    return {"dir": d, "res": res, "inst": inst, "runner": runner, "clumped": clumped,
            "ref": vignette / "g1000_test"}


@pytest.mark.parametrize("outcome", OUTCOMES)
def test_estimates_identical_to_mendelianrandomization(mr_run, outcome):
    res = mr_run["res"].set_index(["outcome", "estimator"]).loc[outcome]
    ex = {e: json.loads(res.loc[e, "extra"]) for e in res.index}
    out = mr_run["dir"] / f"native_{outcome}.tsv"
    run(["Rscript", ORACLE, mr_run["dir"] / "all.mr_instruments.tsv", outcome,
         ex["weighted_median"]["seed"], ex["weighted_mode"]["seed"], ex["conmix"]["ci_step"], out])
    native = pd.read_csv(out, sep="\t").set_index("estimator")
    assert (res["status"] == "ok").all()
    for est in native.index:
        for col in ["estimate", "se", "p", "ci_low", "ci_high"]:
            a, b = res.loc[est, col], native.loc[est, col]
            if pd.isna(b):
                assert pd.isna(a), (est, col)
            else:
                assert a == pytest.approx(b, rel=1e-8), (est, col)
    assert ex["egger"]["intercept"] == pytest.approx(native.loc["egger", "intercept"], rel=1e-8)
    assert ex["ivw"]["q"] == pytest.approx(native.loc["ivw", "q"], rel=1e-8)


def read_export(path):
    return pd.read_csv(path, sep="\t", comment="#", dtype={"SNP": str}).set_index("SNP")


@pytest.mark.parametrize("outcome", OUTCOMES)
def test_alignment_matches_independent_implementation(mr_run, outcome):
    d = mr_run["dir"]
    x = read_export(d / f"{EXPOSURE}.mr.tsv")
    y = read_export(d / f"{outcome}.mr.tsv")
    inst = mr_run["inst"][mr_run["inst"]["outcome"] == outcome].set_index("SNP")
    snps = sorted(set(mr_run["clumped"]["SNP"]) & set(x.index) & set(y.index))
    assert sorted(inst.index) == snps
    for s in snps:
        e1, e2, o1, o2 = x.at[s, "A1"], x.at[s, "A2"], y.at[s, "A1"], y.at[s, "A2"]
        fx, fy = x.at[s, "EAF"], y.at[s, "EAF"]
        if COMP[e1] == e2:                                   # palindromic
            sign = 1 if o1 == e1 else -1
            fya = fy if sign == 1 else 1 - fy
            if pd.isna(fx) or pd.isna(fya):
                expected = (None, "palindromic_no_eaf")
            elif abs(fx - 0.5) <= 0.08 or abs(fya - 0.5) <= 0.08:
                expected = (None, "palindromic_ambiguous")
            else:
                expected = (sign if (fx < 0.5) == (fya < 0.5) else -sign, None)
        elif (o1, o2) in [(e1, e2), (COMP[e1], COMP[e2])]:
            expected = (1, None)
        elif (o1, o2) in [(e2, e1), (COMP[e2], COMP[e1])]:
            expected = (-1, None)
        else:
            expected = (None, "allele_mismatch")
        sign, reason = expected
        assert bool(inst.at[s, "used"]) == (sign is not None), s
        if sign is None:
            assert inst.at[s, "drop_reason"] == reason, s
        else:
            assert inst.at[s, "beta_outcome"] == pytest.approx(sign * y.at[s, "BETA"], rel=1e-9), s


@pytest.mark.parametrize("outcome", OUTCOMES)
def test_steiger_matches_scipy(mr_run, outcome):
    d = mr_run["dir"]
    x = read_export(d / f"{EXPOSURE}.mr.tsv")
    y = read_export(d / f"{outcome}.mr.tsv")
    inst = mr_run["inst"][(mr_run["inst"]["outcome"] == outcome) & mr_run["inst"]["used"]]
    zx = (x.loc[inst["SNP"], "BETA"] / x.loc[inst["SNP"], "SE"]).to_numpy()
    zy = (y.loc[inst["SNP"], "BETA"] / y.loc[inst["SNP"], "SE"]).to_numpy()
    nx = x.loc[inst["SNP"], "N"].to_numpy()
    ny = y.loc[inst["SNP"], "N"].to_numpy()
    r2x, r2y = zx ** 2 / (zx ** 2 + nx - 2), zy ** 2 / (zy ** 2 + ny - 2)
    z = (np.arctanh(np.sqrt(r2x.sum())) - np.arctanh(np.sqrt(r2y.sum()))) / \
        np.sqrt(1 / (nx.mean() - 3) + 1 / (ny.mean() - 3))
    ex = json.loads(mr_run["res"].query("outcome == @outcome and estimator == 'ivw'")["extra"].iloc[0])
    assert ex["steiger_r2_exposure"] == pytest.approx(r2x.sum(), rel=1e-8)
    assert ex["steiger_r2_outcome"] == pytest.approx(r2y.sum(), rel=1e-8)
    assert ex["steiger_p"] == pytest.approx(2 * stats.norm.sf(abs(z)), rel=1e-6)
    assert ex["steiger_correct_direction"] == bool(r2x.sum() > r2y.sum())
    assert ex["steiger_binary_approx"] == (outcome in CASES)


def test_results_do_not_depend_on_other_outcomes(mr_run):
    alone, _ = mr_run["runner"](["depression"], "alone")
    reordered, _ = mr_run["runner"](["depression", "neuro"], "reordered")
    together = mr_run["res"]
    for other in (alone, reordered):
        a = other[other["outcome"] == "depression"].reset_index(drop=True)
        b = together[together["outcome"] == "depression"].reset_index(drop=True)
        pd.testing.assert_frame_equal(a, b)


def scale_labels(res, outcome):
    ex = json.loads(res.query("outcome == @outcome and estimator == 'ivw'")["extra"].iloc[0])
    return ex["exposure_scale"], ex["outcome_scale"]


def test_effect_scale_labels(mr_run):
    # without effect_scale (old 3-column manifest): log_odds for binary traits, beta otherwise
    assert scale_labels(mr_run["res"], "depression") == ("beta", "log_odds")
    assert scale_labels(mr_run["res"], "neuro") == ("beta", "beta")
    # samplesheet effect_scale overrides: a binary trait from a linear model (e.g. Neale UKB)
    # is labelled beta; an exposure declared log_odds is labelled log_odds although not binary
    res, _ = mr_run["runner"](OUTCOMES, "scales", effect_scales={"depression": "linear"},
                              exposure_effect_scale="log_odds")
    assert scale_labels(res, "depression") == ("log_odds", "beta")
    assert scale_labels(res, "neuro") == ("log_odds", "beta")
    # only the labels change
    cols = ["outcome", "estimator", "n_snps", "estimate", "se", "ci_low", "ci_high", "p", "status"]
    pd.testing.assert_frame_equal(res[cols], mr_run["res"][cols])


def test_effect_scale_rejects_unknown_value(mr_run):
    with pytest.raises(Exception):
        mr_run["runner"](OUTCOMES, "bad", effect_scales={"depression": "logit"})


def test_instruments_are_independent_index_variants(mr_run):
    d = mr_run["dir"]
    used = sorted(set(mr_run["inst"].loc[mr_run["inst"]["used"], "SNP"]))
    clumped = mr_run["clumped"]
    assert set(used) <= set(clumped["SNP"])
    assert (clumped.set_index("SNP").loc[used, "P"] < P_THR).all()
    (d / "used.txt").write_text("\n".join(used) + "\n")
    run(["plink", "--bfile", mr_run["ref"], "--extract", d / "used.txt", "--r2",
         "--ld-window-kb", "10000", "--ld-window", "99999", "--ld-window-r2", "0.001",
         "--out", d / "used_ld"])
    ld = pd.read_csv(d / "used_ld.ld", sep=r"\s+")
    assert ld.empty, f"instrument pairs in LD (r2 > 0.001 within 10 Mb):\n{ld}"
