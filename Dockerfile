# Haritica Cloud GPL-Extras Image
#
# This image contains the GPL-3 licensed bioinformatics tools required by
# stage-1 GPL prep jobs in the AWS Batch pipeline:
#   - HISAT2 v2.2.1 (GPL-3) — RNA-seq aligner
#   - subread/featureCounts v2.0.6 (GPL-3) — gene-level read counting
#   - leidenalg / louvain / igraph (GPL-3) — single-cell community detection
#
# RUNTIME POLICY: NO closed-source Haritica server code lives in this image.
# Only the thin GPL-3 wrapper script (entrypoint.sh) and standard
# scientific Python libraries (numpy, pandas, anndata, scanpy) needed to run
# the wrapper are present. Communication with stage-2 (the closed-source
# main image, haritica-{env}-api) happens exclusively via S3 — FSF "mere
# aggregation". See docs/LICENSING-CLOUD.md for the full architecture.
#
# This Dockerfile is published to the public GPL-3 source repo at
# github.com/ThomasXielt/haritica-cloud-gpl-extras (FSF mere-aggregation
# pattern; see WRITTEN_OFFER.txt). It is buildable standalone from this
# repo root (flat layout). The main Haritica repo carries an identical
# Dockerfile at gpl-extras/Dockerfile whose COPY lines are prefixed with
# `gpl-extras/` because its build context is the main-repo root. The CI
# build job for this image is colocated with the main cloud-deploy workflow
# but produces an independently-tagged ECR artifact (haritica-{env}-gpl-extras).

FROM python:3.11-slim

# ---------------------------------------------------------------------------
# Stage 1: System tooling (apt) — needed for HISAT2/subread builds + samtools
# ---------------------------------------------------------------------------
RUN apt-get update && apt-get install -y --no-install-recommends \
    curl \
    ca-certificates \
    unzip \
    bzip2 \
    samtools \
    awscli \
    libgomp1 \
    && rm -rf /var/lib/apt/lists/*

# ---------------------------------------------------------------------------
# HISAT2 v2.2.1 (GPL-3) — RNA-seq aligner
#
# Source: mirrored into this project's own GitHub release
# (github.com/ThomasXielt/haritica-cloud-gpl-extras, hisat2-v2.2.1 release).
# Upstream HISAT2 is distributed via a cloud.biohpc.swmed.edu Nextcloud
# file-share (genome-idx.s3.amazonaws.com 404s on Linux x86_64); mirroring
# it onto a GitHub release removes that fragile build-time dependency.
# ---------------------------------------------------------------------------
# Binary integrity: SHA256 pinned in binaries/CHECKSUMS.cloud.txt (main repo).
# A tampered mirror artifact fails `sha256sum -c -` and aborts the build.
RUN curl -fsSL "https://github.com/ThomasXielt/haritica-cloud-gpl-extras/releases/download/hisat2-v2.2.1/hisat2-2.2.1-Linux_x86_64.zip" \
      -o /tmp/hisat2.zip \
    && echo "ae53af930729787a126944f7db34d4065c06f589c4fb05f4cfa9a348cacd5cb4  /tmp/hisat2.zip" | sha256sum -c - \
    && unzip -q /tmp/hisat2.zip -d /opt/ \
    && ln -sf /opt/hisat2-2.2.1/hisat2 /usr/local/bin/hisat2 \
    && ln -sf /opt/hisat2-2.2.1/hisat2-align-s /usr/local/bin/hisat2-align-s \
    && ln -sf /opt/hisat2-2.2.1/hisat2-align-l /usr/local/bin/hisat2-align-l \
    && ln -sf /opt/hisat2-2.2.1/hisat2-build /usr/local/bin/hisat2-build \
    && ln -sf /opt/hisat2-2.2.1/hisat2-inspect /usr/local/bin/hisat2-inspect \
    && rm /tmp/hisat2.zip

# ---------------------------------------------------------------------------
# subread v2.0.6 (GPL-3) — provides featureCounts for gene-level counting
# ---------------------------------------------------------------------------
# Binary integrity: SHA256 pinned in binaries/CHECKSUMS.cloud.txt. The
# SourceForge /download URL redirects to a CDN mirror; the digest is of the
# final extracted tar.gz (confirmed to extract subread-2.0.6-Linux-x86_64/).
RUN curl -fsSL https://sourceforge.net/projects/subread/files/subread-2.0.6/subread-2.0.6-Linux-x86_64.tar.gz/download \
      -o /tmp/subread.tar.gz \
    && echo "3d64f33b9c72dbb2e8a368c5b2401ce12232e84bd6a677a257549dd52d6cbd14  /tmp/subread.tar.gz" | sha256sum -c - \
    && tar xzf /tmp/subread.tar.gz -C /opt/ \
    && ln -s /opt/subread-2.0.6-Linux-x86_64/bin/featureCounts /usr/local/bin/featureCounts \
    && ln -s /opt/subread-2.0.6-Linux-x86_64/bin/subjunc /usr/local/bin/subjunc \
    && ln -s /opt/subread-2.0.6-Linux-x86_64/bin/subread-align /usr/local/bin/subread-align \
    && rm /tmp/subread.tar.gz

# ---------------------------------------------------------------------------
# Stage 2: Python deps — leidenalg/louvain/igraph + the SciPy stack the
# wrapper uses for h5ad I/O and AnnData operations.
# ---------------------------------------------------------------------------
RUN pip install --no-cache-dir \
      'numpy<2.0' \
      'pandas>=2.0,<3.0' \
      'scipy>=1.10' \
      'anndata>=0.12,<0.13' \
      'h5py>=3.0' \
      'scanpy>=1.10,<2.0' \
      'leidenalg>=0.10,<0.11' \
      'louvain>=0.8,<0.9' \
      'igraph>=0.11,<0.12' \
      'boto3>=1.28'

# ---------------------------------------------------------------------------
# Stage 3: Wrapper + license artifacts
# ---------------------------------------------------------------------------
# NOTE: This standalone public repo builds with its own repo root as context,
# so the COPY paths name the files directly. The main Haritica repo builds the
# same Dockerfile from its own root, where these files live under `gpl-extras/`,
# with the COPY paths prefixed accordingly; everything else is identical.
COPY entrypoint.sh /entrypoint.sh
COPY run_alignment.py /opt/gpl-wrapper/run_alignment.py
COPY run_clustering.py /opt/gpl-wrapper/run_clustering.py
COPY run_genome_build.py /opt/gpl-wrapper/run_genome_build.py
COPY LICENSE /usr/share/haritica/LICENSE.notes
COPY WRITTEN_OFFER.txt /usr/share/haritica/WRITTEN_OFFER.txt
# Bake the canonical GPL-3.0 text into the repo (LICENSE.gpl-3.0.txt)
# instead of curl-ing it at build time. The CI runner's network can be flaky
# reaching www.gnu.org (observed: 133s timeouts in build-gpl-extras job).
# The committed text matches https://www.gnu.org/licenses/gpl-3.0.txt verbatim
# (35149 bytes, 674 lines, fetched 2026-05-03).
COPY LICENSE.gpl-3.0.txt /usr/share/haritica/LICENSE
RUN chmod +x /entrypoint.sh

# ---------------------------------------------------------------------------
# Non-root runtime user (mirrors server/Dockerfile.cloud's `haritica` user).
#
# The entrypoint only (a) reads S3 inputs, (b) runs the GPL tools
# (hisat2 / featureCounts / leidenalg / louvain) as subprocesses, and
# (c) writes outputs to $HARITICA_WORK_DIR + S3 — none of which needs root:
#   * $HARITICA_WORK_DIR is the host NVMe scratch mount, which the BatchStack
#     launch template formats and `chmod 1777`s (sticky world-writable, like
#     /tmp), so a non-root container user can write to it. See
#     infra/lib/stacks/batch-stack.ts (GP3_SCRATCH_SCRIPT / nvme mount).
#   * The wrappers chdir/mkdir only under $HARITICA_WORK_DIR (run_alignment.py /
#     run_clustering.py / run_genome_build.py); they touch no system paths.
# The tool dirs the wrapper resolves (/opt/gpl-wrapper, /opt/hisat2-2.2.1,
# /opt/subread-2.0.6-Linux-x86_64) live under /opt, so hand /opt to the user.
RUN useradd -m -s /bin/bash haritica \
    && chown -R haritica:haritica /opt
USER haritica

# Default working dir matches what the BatchStack mounts via the `nvme` volume
# (sourcePath /mnt/nvme on the EC2 host). The job definition sets
# HARITICA_WORK_DIR=/mnt/nvme but we make /work the in-image default for
# easier local docker testing.
ENV HARITICA_WORK_DIR=/mnt/nvme
WORKDIR /tmp

# Default command (overridden by the job def's `command: ["/entrypoint.sh"]`).
CMD ["/entrypoint.sh"]
