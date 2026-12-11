# =============================================================================
# gencorr-tools: runtime of the Python helper scripts in bin/ (harmonize,
# GWAS Catalog fetch, export, the *_summarise parsers, merge). Public image.
#
# Build and push (from the repository root):
#   docker build -t ghcr.io/mauricioroza/gencorr-tools:1.0.0 containers/gencorr-tools
#   docker push ghcr.io/mauricioroza/gencorr-tools:1.0.0
# Apptainer on a cluster:
#   apptainer build gencorr-tools_1.0.0.sif docker://ghcr.io/mauricioroza/gencorr-tools:1.0.0
#
# The tools each method runs have their own images (containers/gencorr-ldsc,
# -ldak, -popcorn, -mr, and -lava, which is built locally only: LAVA's licence).
# Until 1.0.0 this image also contained R + LAVA (tag 0.1.0, never published).
#
# Every version is pinned, including the packages pandas pulls in, so the
# environment is the same as in gencorr-tools:0.1.0 (Python 3.12.3, pandas
# 2.2.3, numpy 2.2.2, scipy 1.15.1). The modules' environment.yml files pin the
# same python=3.12.3, so conda and container runs report identical versions.
# =============================================================================
FROM python:3.12.3-slim-bookworm

LABEL org.opencontainers.image.title="gencorr-tools" \
      org.opencontainers.image.description="Python runtime of the mauricioroza/gencorr helper scripts" \
      org.opencontainers.image.source="https://github.com/mauricioroza/gencorr" \
      org.opencontainers.image.licenses="MIT"

# procps: Nextflow needs `ps` for task metrics
RUN apt-get update \
 && apt-get install -y --no-install-recommends procps \
 && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir \
        pandas==2.2.3 numpy==2.2.2 scipy==1.15.1 \
        python-dateutil==4.0.0 pytz==2026.6 tzdata==2026.6 \
 && python -c 'import pandas, numpy, scipy'

# Record exact versions inside the image
RUN python -c 'import platform, pandas, numpy, scipy; print("python", platform.python_version()); print("pandas", pandas.__version__); print("numpy", numpy.__version__); print("scipy", scipy.__version__)' \
      > /opt/gencorr-tools.versions
