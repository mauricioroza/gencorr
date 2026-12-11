# =============================================================================
# gencorr-lava: R + LAVA for the LAVA_RUN module (bin/run_lava.R).
#
# Build (from the repository root):
#   docker build -t ghcr.io/mauricioroza/gencorr-lava:0.1.5-e729a24 containers/gencorr-lava
# Apptainer on a cluster without Docker (convert the local Docker image once):
#   apptainer build gencorr-lava_0.1.5-e729a24.sif docker-daemon://ghcr.io/mauricioroza/gencorr-lava:0.1.5-e729a24
#
# LICENCE NOTE: LAVA's DESCRIPTION says "All rights reserved" and the repository
# has no licence (checked 2026-12-11, also the paper and the lab's LAVA page).
# Do NOT push this image to a registry: build it locally. Every other gencorr
# image, including the helper image gencorr-tools, is public.
#
# Every version is pinned so an image built today and in two years contains the
# same software:
#   - rocker/r-ver:4.4.2 pins R and points CRAN at a dated Posit Package Manager
#     snapshot, so data.table / matrixsampling / cpp11 versions are frozen.
#   - LAVA is installed from an exact Git commit (it is not on CRAN/conda).
# =============================================================================
FROM rocker/r-ver:4.4.2

LABEL org.opencontainers.image.title="gencorr-lava" \
      org.opencontainers.image.description="R + LAVA (pinned commit) for the mauricioroza/gencorr pipeline; not for redistribution" \
      org.opencontainers.image.source="https://github.com/mauricioroza/gencorr"

ARG LAVA_COMMIT=e729a245f7b6923967a96804fbf5246eadf2d6c6

# procps: Nextflow needs `ps` for task metrics
RUN apt-get update \
 && apt-get install -y --no-install-recommends procps \
 && rm -rf /var/lib/apt/lists/*

# CRAN packages come from the snapshot rocker configured for R 4.4.2. LAVA is
# installed from the commit's source archive (not remotes::install_github,
# which calls the GitHub API and fails once its anonymous rate limit is used up).
RUN Rscript -e 'install.packages(c("data.table", "matrixsampling", "cpp11"))' \
 && Rscript -e 'install.packages(sprintf("https://github.com/josefin-werme/LAVA/archive/%s.tar.gz", Sys.getenv("LAVA_COMMIT")), repos = NULL, type = "source")' \
 && Rscript -e 'stopifnot(packageVersion("LAVA") == "0.1.5"); library(LAVA)'

# Record exact versions inside the image
RUN { Rscript -e 'cat("R", as.character(getRversion()), "\n"); for (p in c("LAVA","data.table","matrixsampling")) cat(p, as.character(packageVersion(p)), "\n")'; \
      echo "LAVA_commit ${LAVA_COMMIT}"; } > /opt/gencorr-lava.versions
