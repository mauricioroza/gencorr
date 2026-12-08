# =============================================================================
# gencorr-mr: Mendelian randomization for the mauricioroza/gencorr pipeline
#
#   * R 4.4.2 + MendelianRandomization 0.10.0 (CRAN)  -> bin/run_mr.R
#   * PLINK 1.90b6.21                                  -> instrument clumping
#
# Every version is pinned so an image built today and in two years contains the
# same software:
#   - rocker/r-ver:4.4.2 pins R and points CRAN at a dated Posit Package Manager
#     snapshot, so MendelianRandomization and its dependencies are frozen; the
#     build stops if the snapshot does not give MendelianRandomization 0.10.0.
#   - PLINK 1.9 is the official 2020-10-19 build (= v1.90b6.21, the version on
#     bioconda that modules/local/mr/*/environment.yml pins).
#
# Licences: MendelianRandomization GPL-2 | GPL-3, PLINK 1.9 GPL-3, R GPL-2 | GPL-3.
# Unlike gencorr-tools (LAVA), this image can be public.
#
# Build and push (from the repository root):
#   docker build -t ghcr.io/mauricioroza/gencorr-mr:0.10.0-1.90b6.21 containers/gencorr-mr
#   docker push ghcr.io/mauricioroza/gencorr-mr:0.10.0-1.90b6.21
#
# PLINK 1.9 is distributed for x86_64 only: on ARM hosts run the image under
# emulation (docker --platform linux/amd64) or use -profile conda.
# =============================================================================
FROM --platform=linux/amd64 rocker/r-ver:4.4.2

LABEL org.opencontainers.image.title="gencorr-mr" \
      org.opencontainers.image.description="R/MendelianRandomization + PLINK 1.9 for the mauricioroza/gencorr pipeline" \
      org.opencontainers.image.source="https://github.com/mauricioroza/gencorr" \
      org.opencontainers.image.licenses="GPL-3.0"

ARG MR_VERSION=0.10.0
ARG PLINK_ZIP=plink_linux_x86_64_20201019.zip
ARG PLINK_SHA256=fa8825c4329ccb1f80acdd3eb9b03a62a4e79573b1d9cdb810cac61db1c4a9d4

# procps: Nextflow needs `ps` for task metrics
RUN apt-get update \
 && apt-get install -y --no-install-recommends procps unzip curl ca-certificates \
 && rm -rf /var/lib/apt/lists/*

RUN curl -fsSL -o /tmp/plink.zip "https://s3.amazonaws.com/plink1-assets/${PLINK_ZIP}" \
 && echo "${PLINK_SHA256}  /tmp/plink.zip" | sha256sum -c - \
 && unzip -o /tmp/plink.zip plink -d /usr/local/bin \
 && rm /tmp/plink.zip \
 && plink --version | grep -q 'v1.90b6.21'

# CRAN packages come from the snapshot rocker configured for R 4.4.2
RUN Rscript -e 'install.packages("MendelianRandomization")' \
 && Rscript -e 'stopifnot(as.character(packageVersion("MendelianRandomization")) == Sys.getenv("MR_VERSION")); library(MendelianRandomization)'

RUN { Rscript -e 'cat("R", as.character(getRversion()), "\n"); for (p in c("MendelianRandomization","robustbase","quantreg","Matrix")) cat(p, as.character(packageVersion(p)), "\n")'; \
      plink --version; } > /opt/gencorr-mr.versions
