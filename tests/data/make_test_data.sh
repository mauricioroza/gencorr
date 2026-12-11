#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# Regenerates the small LDSC LD-score reference committed under tests/data/ldsc/.
#
# Provenance
#   Genotypes: LAVA vignette reference (1000 Genomes EUR subset, GRCh37),
#              josefin-werme/LAVA @ e729a245f7b6923967a96804fbf5246eadf2d6c6
#              vignettes/data/g1000_test.{bed,bim,fam}
#   Software : plink2 (bioconda), ldsc 1.0.1 (bioconda, python 2.7)
#
# Only the derived LD scores are committed. The genotype and summary statistic
# files are fetched at test time straight from the pinned LAVA commit
# (see conf/test.config), so nothing from the LAVA repository is redistributed.
#
# These LD scores cover ~350k SNPs in 42 small regions. They are only for
# exercising the pipeline. Never use them for real analyses: use the
# published LD scores for your ancestry (e.g. eur_w_ld_chr, UKBB/Pan-UKB).
#
# Usage: bash tests/data/make_test_data.sh <ldsc_env_bin> <plink2_bin>
# -----------------------------------------------------------------------------
set -euo pipefail

LDSC_BIN=${1:?path to directory containing ldsc.py}
PLINK2=${2:?path to plink2 binary}
COMMIT=e729a245f7b6923967a96804fbf5246eadf2d6c6
BASE=https://raw.githubusercontent.com/josefin-werme/LAVA/${COMMIT}/vignettes/data
HERE=$(cd "$(dirname "$0")" && pwd)
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

for ext in bed bim fam; do
    curl -sSfL -o "$TMP/g1000_test.$ext" "$BASE/g1000_test.$ext"
done

mkdir -p "$HERE/ldsc"
for chr in $(cut -f1 "$TMP/g1000_test.bim" | sort -un); do
    "$PLINK2" --bfile "$TMP/g1000_test" --chr "$chr" --make-bed \
        --out "$TMP/chr$chr" --silent
    # 1 Mb window (the test bim has no cM positions). --yes-really is needed because
    # each chromosome here is a few small regions, which ldsc mistakes for a
    # whole-chromosome window; it is cheap at this size.
    "$LDSC_BIN/python" "$LDSC_BIN/ldsc.py" --bfile "$TMP/chr$chr" --l2 \
        --ld-wind-kb 1000 --yes-really --out "$HERE/ldsc/$chr" > /dev/null
    rm -f "$HERE/ldsc/$chr.log"
done
# The test data covers 14 chromosomes, but --ref-ld-chr expects all of 1-22,
# so merge everything into one LD-score set used with --ref-ld (no -chr).
# This also exercises the pipeline's ldsc_ld_split_by_chr = false code path.
{
    zcat "$HERE"/ldsc/[0-9]*.l2.ldscore.gz | head -1
    for f in $(ls "$HERE"/ldsc/[0-9]*.l2.ldscore.gz | sort -V); do zcat "$f" | tail -n +2; done
} | gzip -n > "$HERE/ldsc/all.l2.ldscore.gz"
for m in M M_5_50; do
    cat "$HERE"/ldsc/[0-9]*.l2.$m | awk '{s+=$1} END{print s}' > "$HERE/ldsc/all.l2.$m"
done
rm -f "$HERE"/ldsc/[0-9]*.l2.*
echo "LD scores written to $HERE/ldsc (prefix: all)"

# -----------------------------------------------------------------------------
# SumHer test tagging file: tests/data/sumher/ldak.thin.test.tagging.gz
# LDAK-Thin model (dougspeed.com, "Calculate Taggings"), restricted to the SNPs
# of the 10 test loci so the file stays small (~90k predictors, 1.5 MB gz).
# Needs the LDAK image: docker build -t ghcr.io/mauricioroza/gencorr-ldak:6.1 containers/gencorr-ldak
# (~6 GB RAM with the default bit size; add --bit-size 400 on smaller machines).
# -----------------------------------------------------------------------------
LDAK=(docker run --rm -u "$(id -u):$(id -g)" -v "$TMP:/w" -w /w ghcr.io/mauricioroza/gencorr-ldak:6.1 ldak6)
awk 'NR==FNR { if (FNR>1) { c[FNR]=$2; s[FNR]=$3; e[FNR]=$4; n=FNR } next }
     { for (i=2;i<=n;i++) if ($1==c[i] && $4>=s[i] && $4<=e[i]) { print $2; break } }' \
     "$HERE/test_10.loci" "$TMP/g1000_test.bim" > "$TMP/loci_snps.txt"
"${LDAK[@]}" --thin thin --bfile g1000_test --window-prune .98 --window-kb 100 > /dev/null
awk '{print $1, 1}' "$TMP/thin.in" > "$TMP/weights.thin"
# 1 Mb window: the test bim has no cM positions
"${LDAK[@]}" --calc-tagging ldak.thin.test --bfile g1000_test --extract loci_snps.txt \
    --weights weights.thin --power -.25 --window-kb 1000 --save-matrix NO > /dev/null
mkdir -p "$HERE/sumher"
gzip -n -c "$TMP/ldak.thin.test.tagging" > "$HERE/sumher/ldak.thin.test.tagging.gz"
echo "SumHer tagging file written to $HERE/sumher/ldak.thin.test.tagging.gz"

# -----------------------------------------------------------------------------
# Popcorn test score file: tests/data/popcorn/EUR_EAS.test.cscore.gz
# From Popcorn's own small EUR and EAS reference panels (test/EUR_ref, EAS_ref)
# at the pinned commit; genetic impact scores (no --gen_effect). BLAS settings as
# in POPCORN_COMPUTE (one thread, Prescott kernel), so the file is the same on
# every x86_64 machine and the module test can require identical output.
# Needs: docker build -t ghcr.io/mauricioroza/gencorr-popcorn:1.0.0-20a29e8 containers/gencorr-popcorn
# -----------------------------------------------------------------------------
POP_BASE=https://raw.githubusercontent.com/brielin/popcorn/20a29e8cb9c43fe88de8e903537eb874d52f38b3/test
for pop in EUR EAS; do
    for ext in bed bim fam; do curl -sSfL -o "$TMP/${pop}_ref.$ext" "$POP_BASE/${pop}_ref.$ext"; done
done
docker run --rm -u "$(id -u):$(id -g)" -v "$TMP:/w" -w /w \
    -e OPENBLAS_NUM_THREADS=1 -e OPENBLAS_CORETYPE=Prescott \
    ghcr.io/mauricioroza/gencorr-popcorn:1.0.0-20a29e8 \
    popcorn compute -v 1 --bfile1 EUR_ref --bfile2 EAS_ref EUR_EAS.test.cscore > /dev/null
mkdir -p "$HERE/popcorn"
gzip -n -c "$TMP/EUR_EAS.test.cscore" > "$HERE/popcorn/EUR_EAS.test.cscore.gz"
echo "Popcorn score file written to $HERE/popcorn/EUR_EAS.test.cscore.gz"

# -----------------------------------------------------------------------------
# Synthetic GWAS Catalog mirror: tests/data/gwascatalog (GWASCATALOG_FETCH test)
# Made-up data laid out like the GWAS Catalog FTP; needs only gzip and md5sum.
# -----------------------------------------------------------------------------
R="$HERE/gwascatalog"
rm -rf $R; mkdir -p $R/GCST90000001-GCST90001000/GCST90000999/harmonised
D=$R/GCST90000001-GCST90001000/GCST90000999/harmonised
printf 'chromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\tstandard_error\teffect_allele_frequency\tp_value\tvariant_id\trsid\n1\t1000\tA\tG\t0.1\t0.05\t0.3\t0.045\t1_1000_G_A\trs1\n1\t2000\tC\tT\t-0.2\t0.05\t0.4\t0.0001\t1_2000_T_C\trs2\n1\t3000\tA\tC\t0.05\t0.05\t0.2\t0.32\t1_3000_C_A\trs3\n' \
    | gzip -n > $D/GCST90000999.h.tsv.gz
MD5=$(md5sum $D/GCST90000999.h.tsv.gz | cut -d' ' -f1)
cat > $D/GCST90000999.h.tsv.gz-meta.yaml <<EOF
# Study meta-data
gwas_id: GCST90000999
date_metadata_last_modified: 2026-11-10

# Trait Information
trait_description:
  - Synthetic test trait

# Genotyping Information
genome_assembly: GRCh38
coordinate_system: 1-based

# Sample Information
samples:
  - sample_ancestry_category:
      - European
    sample_size: 5000
    case_control_study: false

# Summary Statistic information
data_file_name: GCST90000999.h.tsv.gz
file_type: GWAS-SSF v1.0
data_file_md5sum: $MD5
EOF
cat > $R/README.md <<'EOF'
# Synthetic GWAS Catalog mirror

A folder laid out like the GWAS Catalog FTP
(`<range>/<accession>/harmonised/<accession>.h.tsv.gz` and `-meta.yaml`), used
by the `GWASCATALOG_FETCH` module test with `--base tests/data/gwascatalog`.
GCST90000999 here is **not** the real study of that accession: three made-up
variants and a made-up sample size. Regenerate with the recipe in
`tests/data/make_test_data.sh`.
EOF
echo "GWAS Catalog test mirror written to $R"
