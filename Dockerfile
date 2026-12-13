# MERIDIAN — containerised analysis/reporting layer.
#
# Packages run_pipeline.R -> R/NN_*.R stage modules -> Quarto HTML report as a
# single version-tagged image. Upstream classification tools (basecalling,
# wf-metagenomics, Kraken2/Bracken, ABRicate, Re-centrifuge) are NOT included:
# the pipeline consumes their pre-computed CSV/text outputs. See README
# "Running in a container".
#
# Build:  docker build -t meridian:v1.4.1 .
# Run:    docker run --rm -e MERIDIAN_PROJECT_ROOT=/data \
#           -v /host/study_dir:/data meridian:v1.4.1 projects/chicken_batch1/config.yaml

# Base pinned by digest (multi-arch index) so rebuilds are reproducible; the tag
# is kept for humans. To bump: look up the new RELEASE_3_xx digest and update both.
# bioconductor/bioconductor_docker:RELEASE_3_22
FROM bioconductor/bioconductor_docker@sha256:e34177896c1579f66d48b756e4229b58237499183a089da084af72d7aba1d40a

# 1. Quarto CLI (pinned) — not in the Bioc base; run_pipeline.R shells out to
#    `quarto render` via system2() (the CLI, not the quarto R package).
#    The .deb is verified against the sha256 published in the release's
#    quarto-<ver>-checksums.txt; update QUARTO_SHA256 together with the version.
ARG QUARTO_VERSION=1.5.57
ARG QUARTO_SHA256=eeab8c89064488acd8d659e4c29cbcf2d95a4f36cfcbacd30773a2d63507b305
RUN curl -fsSL https://github.com/quarto-dev/quarto-cli/releases/download/v${QUARTO_VERSION}/quarto-${QUARTO_VERSION}-linux-amd64.deb \
      -o /tmp/quarto.deb \
    && echo "${QUARTO_SHA256}  /tmp/quarto.deb" | sha256sum -c - \
    && dpkg -i /tmp/quarto.deb && rm /tmp/quarto.deb

# 2. renv restore. Copy .Rprofile + the renv bootstrap files FIRST so that
#    starting R auto-activates the project (via renv/activate.R) and restore
#    installs into the project library (renv/library) that the pipeline uses at
#    runtime. Without .Rprofile here, restore runs un-activated and the runtime
#    library ends up empty. Copying only these before the full source keeps this
#    expensive ~283-package layer cached until renv.lock changes.
#
#    CACHE DISABLED ON PURPOSE: by default renv symlinks the project library into
#    a global cache under $HOME. In a read-only Apptainer/Singularity container
#    those symlinks break at run time (rootfs read-only + $HOME differs from build),
#    so renv thinks packages "need reinstalling" and fails writing to the read-only
#    library. Disabling the cache makes restore copy real package files into the
#    library, so the image is self-contained and load() never writes.
ENV RENV_CONFIG_CACHE_ENABLED=FALSE \
    RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
WORKDIR /opt/meridian
COPY .Rprofile renv.lock ./
COPY renv/activate.R renv/settings.json ./renv/
RUN R -e "renv::restore(prompt = FALSE)"

# 2b. TEST-ONLY layer: testthat, so CI (and users) can run tests/testthat inside the
#     image (.github/workflows/container.yml). It is deliberately NOT in renv.lock:
#     the lockfile describes what the analysis needs, and hand-adding testthat plus
#     its ~8 missing dependencies (callr, processx, ps, pkgload, waldo, ...) would
#     mean writing lock records by hand. renv::install() adds only what is missing
#     and keeps every package restored above at its locked version (the version
#     requirements of testthat 3.3.x are already met by the lock). Pinned for
#     reproducibility; placed before the source COPY so code edits do not rebuild it.
ARG TESTTHAT_VERSION=3.3.2
RUN R -e "renv::install('testthat@${TESTTHAT_VERSION}', prompt = FALSE)" && \
    Rscript -e "library(testthat); cat('testthat', as.character(packageVersion('testthat')), 'OK\n')"

# 3. Copy the rest of the repo (code edits invalidate only from here down).
COPY . /opt/meridian

# 4. Build-time smoke check: Quarto CLI on PATH + keystone renv package loads
#    through the activated project library. Run via Rscript to mirror the
#    ENTRYPOINT exactly. The pipeline uses the quarto CLI, not the quarto R
#    package, so we deliberately do not library(quarto).
RUN quarto --version && \
    Rscript -e "cat('libPaths:', .libPaths(), sep='\n'); stopifnot(nzchar(Sys.which('quarto'))); library(ALDEx2); cat('smoke check OK\n')"

# 5. The image reference, recorded in manifest.json (pipeline.image). Set by CI
#    (container.yml: ghcr.io/<owner>/meridian:<version>); empty for local builds.
#    Last, so a change only rebuilds this layer.
ARG MERIDIAN_IMAGE=""
ENV MERIDIAN_IMAGE=${MERIDIAN_IMAGE}

ENTRYPOINT ["Rscript", "run_pipeline.R"]
