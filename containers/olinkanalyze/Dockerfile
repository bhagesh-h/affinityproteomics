#
# Image for the OlinkAnalyze modules (modules/local/olinkanalyze).
#
# OlinkAnalyze 5.1.0 is on CRAN, conda-forge stops at 4.5.0, so this image cannot
# be built from an environment.yml. The packages come from a dated CRAN snapshot.
# OlinkAnalyze (AGPL-3.0-or-later) is installed unmodified.
# Build from the repository root:
#   docker build -t bhagesh/affinityproteomics-olinkanalyze:5.1.0 containers/olinkanalyze
# After a change: push it under a new tag and write its digest into modules/local/olinkanalyze/*/main.nf
#
FROM rocker/r-ver:4.5.3@sha256:f5a72ffeea7ed592b2a5990f87101beef8ef3cae0e4ff7327088e80368f0aef9

ARG CRAN_SNAPSHOT=2026-12-20
ARG OLINKANALYZE_VERSION=5.1.0

RUN echo "options(repos = c(CRAN = 'https://p3m.dev/cran/__linux__/noble/${CRAN_SNAPSHOT}'))" >> "${R_HOME}/etc/Rprofile.site" \
 && apt-get update \
 && apt-get install --yes --no-install-recommends procps \
 && rm -rf /var/lib/apt/lists/* \
 && Rscript -e 'install.packages(c("OlinkAnalyze", "arrow", "readxl", "jsonlite"), Ncpus = 4)' \
 && Rscript -e 'v <- commandArgs(TRUE); stopifnot(as.character(packageVersion("OlinkAnalyze")) == v)' "${OLINKANALYZE_VERSION}" \
 && Rscript -e 'write.table(installed.packages()[, c("Package", "Version", "License")], "/opt/r-packages.tsv", sep = "\t", quote = FALSE, row.names = FALSE)' \
 && rm -rf /tmp/downloaded_packages

# One thread per default; the modules set threads to task.cpus
ENV OMP_NUM_THREADS=1 \
    OPENBLAS_NUM_THREADS=1 \
    ARROW_NUM_THREADS=1

# Fail the build if a package cannot be loaded or Parquet is missing in arrow
RUN Rscript -e 'for (p in c("OlinkAnalyze", "arrow", "readxl", "jsonlite")) suppressPackageStartupMessages(library(p, character.only = TRUE)); stopifnot(arrow::arrow_with_parquet(), arrow::codec_is_available("zstd"))'

LABEL org.opencontainers.image.source="https://github.com/bhagesh-h/affinityproteomics" \
      org.opencontainers.image.description="OlinkAnalyze 5.1.0 (AGPL-3.0-or-later, unmodified from CRAN), arrow and readxl on R 4.5.3" \
      org.opencontainers.image.licenses="AGPL-3.0-or-later"
