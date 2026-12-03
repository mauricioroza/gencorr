"""Allele orientation and column detection for the output layouts of common
GWAS software (bin/harmonize_sumstats.py: COLUMN_SYNONYMS, detect_layout).

Each test writes a few rows in the software's own header layout and reads them
through load_input(), as the pipeline does."""

import numpy as np
import pytest
from scipy import stats

import harmonize_sumstats as hs


def harmonize_file(tmp_path, lines, overrides=None, **kw):
    src = tmp_path / "in.txt"
    src.write_text("\n".join("\t".join(r.split()) for r in lines) + "\n")
    raw, mapping = hs.load_input(src, overrides or {})
    out, qc = hs.harmonize(raw, mapping, **kw)
    return out.set_index("SNP"), qc


SAIGE = [
    "CHR POS MarkerID Allele1 Allele2 AC_Allele2 AF_Allele2 imputationInfo N BETA SE Tstat var p.value",
    "1 100 rs1 A G 500 0.25 0.95 1000 0.2 0.08 31.2 156 0.0124",
    "1 200 rs2 C T 300 0.15 0.90 1000 -0.1 0.05 -40 400 0.0455",
]


def test_saige_effect_allele_is_allele2(tmp_path):
    out, qc = harmonize_file(tmp_path, SAIGE)
    assert qc["layout"] == "saige"
    assert (out.loc["rs1", "A1"], out.loc["rs1", "A2"]) == ("G", "A")
    assert (out.loc["rs2", "A1"], out.loc["rs2", "A2"]) == ("T", "C")
    assert out.loc["rs1", "Z"] > 0 and out.loc["rs2", "Z"] < 0      # sign follows BETA of Allele2
    assert out.loc["rs1", "EAF"] == 0.25                              # AF_Allele2, same orientation
    assert out.loc["rs1", "INFO"] == 0.95
    assert "warning_allele_orientation" not in qc


def test_colmap_alleles_switch_layout_off(tmp_path):
    out, qc = harmonize_file(tmp_path, SAIGE, overrides={"A1": "Allele1", "A2": "Allele2"})
    assert "layout" not in qc
    assert out.loc["rs1", "A1"] == "A"


PLINK2_HEADER = "#CHROM POS ID REF ALT A1 A1_FREQ OBS_CT BETA SE T_STAT P"
PLINK2_ROWS = [
    "1 100 rs1 A G G 0.3 1000 0.2 0.05 4 6.3e-05",    # ALT tested
    "1 200 rs2 C T C 0.6 1000 -0.1 0.05 -2 0.0455",   # REF tested
    "1 300 rs3 G A A 0.2 1000 0.05 0.05 1 0.317",
]


def test_plink2_a1_equal_to_ref_keeps_variant(tmp_path):
    out, qc = harmonize_file(tmp_path, [PLINK2_HEADER] + PLINK2_ROWS)
    assert qc["layout"] == "plink2" and qc["a2_from_alt"] == 1
    assert qc["removed"]["a1_equals_a2"] == 0 and qc["rows_out"] == 3
    assert [tuple(out.loc[s, ["A1", "A2"]]) for s in ("rs1", "rs2", "rs3")] == [
        ("G", "A"), ("C", "T"), ("A", "G")]
    assert out.loc["rs2", "Z"] < 0
    assert out.loc["rs2", "EAF"] == 0.6                               # A1_FREQ


def test_plink2_omitted_column_is_a2(tmp_path):
    header = PLINK2_HEADER.replace("A1 A1_FREQ", "A1 OMITTED A1_FREQ")
    rows = [r.split() for r in PLINK2_ROWS]
    omitted = ["A", "T", "G"]
    lines = [header] + [" ".join(r[:6] + [o] + r[6:]) for r, o in zip(rows, omitted)]
    out, qc = harmonize_file(tmp_path, lines)
    assert qc["layout"] == "plink2" and "a2_from_alt" not in qc
    assert list(out["A2"]) == omitted


def test_plink2_log10_p(tmp_path):
    lines = [PLINK2_HEADER.rsplit(" ", 1)[0] + " LOG10_P"] + [
        " ".join(r.split()[:-1] + [str(-np.log10(float(r.split()[-1])))]) for r in PLINK2_ROWS]
    out, qc = harmonize_file(tmp_path, lines)
    assert qc["p_from_log10p"] is True
    assert out.loc["rs2", "P"] == pytest.approx(0.0455)


def test_regenie(tmp_path):
    lines = [
        "CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ LOG10P",
        f"1 12345 rs1 A G 0.3 0.97 5000 ADD 0.1 0.05 4 {-np.log10(0.05)}",
    ]
    out, qc = harmonize_file(tmp_path, lines)
    assert (out.loc["rs1", "A1"], out.loc["rs1", "A2"]) == ("G", "A")
    assert out.loc["rs1", "BP"] == 12345
    assert qc["z_source_counts"] == {"p": 1}
    assert out.loc["rs1", "Z"] == pytest.approx(stats.norm.isf(0.025))
    assert "warning_allele_orientation" not in qc


def test_bolt_lmm(tmp_path):
    lines = [
        "SNP CHR BP GENPOS ALLELE1 ALLELE0 A1FREQ F_MISS BETA SE P_BOLT_LMM_INF P_BOLT_LMM",
        "rs1 1 12345 0.5 G A 0.3 0.01 -0.1 0.05 0.04 0.05",
    ]
    out, qc = harmonize_file(tmp_path, lines, n=1000)
    assert out.loc["rs1", "BP"] == 12345                               # BP, not genetic GENPOS
    assert (out.loc["rs1", "A1"], out.loc["rs1", "A2"]) == ("G", "A")
    assert qc["column_mapping"]["P"] == "P_BOLT_LMM"
    assert out.loc["rs1", "Z"] == pytest.approx(-stats.norm.isf(0.025))


def test_metal_allele1_is_effect_without_warning(tmp_path):
    lines = ["MarkerName Allele1 Allele2 Freq1 Effect StdErr P-value TotalSampleSize",
             "rs1 a g 0.3 0.1 0.05 0.05 1000"]
    out, qc = harmonize_file(tmp_path, lines, n=1000)
    assert out.loc["rs1", "A1"] == "A" and out.loc["rs1", "Z"] > 0
    assert "warning_allele_orientation" not in qc and "layout" not in qc


def test_unknown_allele1_allele2_layout_is_flagged(tmp_path):
    lines = ["SNP Allele1 Allele2 BETA SE P N", "rs1 A G 0.1 0.05 0.05 1000"]
    _, qc = harmonize_file(tmp_path, lines)
    assert "warning_allele_orientation" in qc


def test_r2_is_not_taken_as_info():
    assert "INFO" not in hs.map_columns(["SNP", "A1", "A2", "Z", "R2"], {})


# --------------------------------------------------------------------------- #
# Release formats (headers copied from the real files)
# --------------------------------------------------------------------------- #
PGC_META = ['##fileFormat=PGCsumstatsVCFv1.0', '##genomeReference="GRCh37"',
            '##INFO=<ID=NEFFDIV2,Number=1,Type=Float,Description="half_effective_sample_size">']


def test_pgc_vcf_tsv_meta_lines_and_neffdiv2(tmp_path):
    """PGC bipolar 2021 (pgc-bip2021-all.vcf.tsv.gz): '##' lines, '#CHROM', N = 2 * NEFFDIV2."""
    lines = PGC_META + [
        "#CHROM POS ID A1 A2 BETA SE PVAL NGT FCAS FCON IMPINFO NEFFDIV2 NCAS NCON DIRE",
        "10 34258488 rs11009607 A G 0.0094 0.0119 0.4278 25 0.797 0.798 0.941 50981.48 41917 371549 +-",
        "10 34258500 rs2 C T -0.05 0.0119 0.001 25 0.2 0.21 0.95 40000 41917 371549 +-",
    ]
    out, qc = harmonize_file(tmp_path, lines)
    assert hs.count_meta_lines(tmp_path / "in.txt") == 3
    assert qc["rows_out"] == 2
    assert qc["column_mapping"]["CHR"] == "#CHROM" and qc["column_mapping"]["INFO"] == "IMPINFO"
    assert "NCASES" not in qc["column_mapping"]                       # NEFFDIV2 wins
    assert qc["n_source"] == "column:2*NEFFDIV2" and "warning_effective_n" in qc
    assert out.loc["rs11009607", "N"] == pytest.approx(101962.96)
    assert out.loc["rs2", "N"] == 80000
    assert out.loc["rs2", "Z"] < 0 and out.loc["rs11009607", "BP"] == 34258488


def test_pgc_vcf_tsv_with_neff(tmp_path):
    """PGC schizophrenia 2022 (PGC3_SCZ_wave3.european...vcf.tsv.gz): 'CHROM' without '#', NEFF."""
    lines = PGC_META + [
        "CHROM ID POS A1 A2 FCAS FCON IMPINFO BETA SE PVAL NCAS NCON NEFF",
        "8 rs62513865 101592213 C T 0.93 0.927 0.963 0.012 0.0171 0.4847 53386 77258 58749.13",
    ]
    out, qc = harmonize_file(tmp_path, lines)
    assert qc["n_source"] == "column:NEFF" and out.loc["rs62513865", "N"] == pytest.approx(58749.13)
    assert out.loc["rs62513865", "A1"] == "C" and out.loc["rs62513865", "CHR"] == "8"


def test_pgc_vcf_tsv_ref_alt(tmp_path):
    """PGC anorexia 2019 (pgcAN2.2019-07.vcf.tsv.gz): REF/ALT, '##INFO' says BETA is of ALT."""
    lines = PGC_META + [
        "CHROM POS ID REF ALT BETA SE PVAL NGT IMPINFO NEFFDIV2 NCAS NCON DIRE",
        "8 101592213 rs62513865 T C 0.0092 0.0265 0.7276 0 0.955 23160.95 16992 55525 -+",
    ]
    out, qc = harmonize_file(tmp_path, lines)
    assert (out.loc["rs62513865", "A1"], out.loc["rs62513865", "A2"]) == ("C", "T")
    assert out.loc["rs62513865", "Z"] > 0 and out.loc["rs62513865", "N"] == pytest.approx(46321.9)


def test_daner_case_control_columns_give_n(tmp_path):
    """ADHD 2022 (ADHD2022_iPSYCH_deCODE_PGC.meta.gz): no N column, per-variant Nca + Nco."""
    lines = [
        "CHR SNP BP A1 A2 FRQ_A_38691 FRQ_U_186843 INFO OR SE P Direction Nca Nco",
        "8 rs62513865 101592213 C T 0.925 0.937 0.981 0.99631 0.0175 0.8325 +---+++0-++-+ 38691 186843",
        "8 rs2 101592300 A G 0.5 0.5 0.99 1.05 0.0175 0.005 +---+++0-++-+ 38691 275986",
    ]
    out, qc = harmonize_file(tmp_path, lines, n_cases=38691, n_controls=186843)
    assert qc["n_source"] == "column:Nca+Nco" and "warning_effective_n" not in qc
    assert out.loc["rs62513865", "N"] == 225534 and out.loc["rs2", "N"] == 314677


def test_neff_column_wins_over_case_control_columns(tmp_path):
    """PGC-PTSD freeze 2 (pts_eur_freeze2_overall.results.gz): Neff and Nca/Nco."""
    lines = [
        "CHR SNP BP A1 A2 FRQ_A_23212 FRQ_U_151447 INFO OR SE P ngt Direction HetISqt HetDf HetPVa Nca Nco Neff",
        "6 rs34517852 157789333 A T 0.3560 0.3342 0.869874 1.11572 0.0185 3.164e-09 0 ++- 14.2 39 0.2206 12080 33446 30273.8",
    ]
    out, qc = harmonize_file(tmp_path, lines)
    assert qc["n_source"] == "column:Neff" and "warning_effective_n" in qc
    assert not {"NCASES", "NCONTROLS"} & set(qc["column_mapping"])
    assert out.loc["rs34517852", "N"] == pytest.approx(30273.8)


def test_finngen_without_colmap(tmp_path):
    """FinnGen R9 (finngen_R9_<pheno>.gz): rsids (may list several), sebeta, af_alt; effect = alt."""
    lines = [
        "#chrom pos ref alt rsids nearest_genes pval mlogp beta sebeta af_alt af_alt_cases af_alt_controls",
        "1 13668 G A rs2691328 OR4F5 0.257 0.590 0.10059 0.0887 0.0058 0.0060 0.0058",
        "1 14000 C T rs111,rs222 OR4F5 0.01 2 -0.2 0.08 0.2 0.19 0.2",
        "1 15000 G C NA OR4F5 0.5 0.3 0.01 0.08 0.3 0.3 0.3",
    ]
    out, qc = harmonize_file(tmp_path, lines, n_cases=48085, n_controls=329192)
    m = qc["column_mapping"]
    assert (m["SNP"], m["SE"], m["EAF"], m["A1"], m["A2"]) == ("rsids", "sebeta", "af_alt", "alt", "ref")
    assert qc["snp_id_suffix_removed"] == 1 and qc["removed"]["missing_snp"] == 1
    assert out.loc["rs111", "Z"] < 0 and out.loc["rs111", "EAF"] == 0.2
    assert out.loc["rs2691328", "N"] == 377277


NEALE = [
    "variant minor_allele minor_AF expected_case_minor_AC low_confidence_variant n_complete_samples AC ytx beta se tstat pval",
    "1:15791:C:T T 5.4e-09 1.0e-03 true 361141 3.9e-03 0 -58.0 108.4 -0.535 0.5926",
    "1:100:A:G G 0.20 500 false 361141 1000 100 0.010 0.002 5 1e-06",       # minor = alt
    "1:200:C:T C 0.30 500 false 360000 1000 100 -0.010 0.002 -5 1e-06",     # minor = ref
    "1:300:G:GA GA 0.10 500 false 361141 1000 100 0.010 0.002 5 1e-06",     # indel
]


def test_neale_round2_layout(tmp_path):
    """Neale lab UKB round 2 (<pheno>.gwas.imputed_v3.both_sexes.tsv.bgz)."""
    out, qc = harmonize_file(tmp_path, NEALE)
    assert qc["layout"] == "neale"
    assert qc["removed"]["low_confidence_variant"] == 1
    assert qc["removed"]["non_snv_or_missing_allele"] == 1
    assert qc["n_source"] == "column:n_complete_samples" and "warning_non_rsid" in qc
    a = out.loc["1:100:A:G"]
    assert (a["CHR"], a["BP"], a["A1"], a["A2"]) == ("1", 100, "G", "A")   # effect allele = alt
    assert a["Z"] > 0 and a["EAF"] == pytest.approx(0.20)
    b = out.loc["1:200:C:T"]
    assert b["A1"] == "T" and b["Z"] < 0 and b["EAF"] == pytest.approx(0.70) and b["N"] == 360000


def test_neale_rsid_mapping(tmp_path):
    rsid_map = hs.pd.DataFrame({"CHR": ["1", "1"], "BP": [100, 200], "SNP": ["rs100", "rs200"],
                                "A1": ["G", "C"], "A2": ["A", "T"]})
    out, qc = harmonize_file(tmp_path, NEALE, rsid_map=rsid_map, build="GRCh37")
    assert sorted(out.index) == ["rs100", "rs200"]
    assert qc["rsid_mapping"]["mapped"] == 2 and out.loc["rs200", "A1"] == "T"


def test_neale_layout_off_when_colmap_names_alleles(tmp_path):
    src = tmp_path / "in.txt"
    src.write_text("\n".join("\t".join(r.split()) for r in NEALE) + "\n")
    raw, mapping = hs.load_input(src, {"A1": "minor_allele"})
    assert "layout" not in raw.attrs and mapping["A1"] == "minor_allele"
    assert hs.NEALE_LOW_CONFIDENCE not in raw.columns
