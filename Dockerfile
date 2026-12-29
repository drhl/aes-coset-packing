# syntax=docker/dockerfile:1
#
# Reproducible environment for the aes-coset-packing artifact.
#
# Build from the committed tree, so the image holds exactly the files listed in
# SHA256SUMS (code/verify_all.py rejects any extra file):
#
#   git archive --format=tar HEAD | docker build -t aes-coset-packing -
#
# Run:
#   docker run --rm aes-coset-packing                  # all CPU checks
#   docker run --rm aes-coset-packing --full           # adds the slow seven-round checks
#   docker run --rm -it --entrypoint bash aes-coset-packing
#
# Optional targets (pass the same tar context):
#   ... | docker build --target paper -t aes-coset-packing-paper -
#   docker run --rm -v "$PWD/out:/out" aes-coset-packing-paper    # writes out/aes-7r-128.pdf
#   ... | docker build --target gpu -t aes-coset-packing-gpu -
#   docker run --rm --gpus all aes-coset-packing-gpu              # NVIDIA Container Toolkit
#
# Base images are pinned by digest. Python packages are pinned to the versions
# the checks were run with; GCC 14 matches the archived measurement runs.

ARG PYTHON_IMAGE=python:3.11-slim-trixie@sha256:7032841967d07aa3353905945dc186901c89b6b319c61425f4439f677a4a8a34
ARG CUDA_IMAGE=nvidia/cuda:12.8.1-devel-ubuntu24.04@sha256:520292dbb4f755fd360766059e62956e9379485d9e073bbd2f6e3c20c270ed66
ARG PY_PACKAGES="numpy==2.4.6 z3-solver==5.5.0.0"

# ---------------------------------------------------------------- CPU checks
FROM ${PYTHON_IMAGE} AS base
ARG PY_PACKAGES
RUN apt-get update \
 && apt-get install -y --no-install-recommends gcc libc6-dev \
 && rm -rf /var/lib/apt/lists/*
RUN pip install --no-cache-dir ${PY_PACKAGES}
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUTF8=1 LC_ALL=C.UTF-8 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 PIP_ROOT_USER_ACTION=ignore
WORKDIR /artifact
COPY . .
# Fail at build time if the context is not a byte-exact copy of the release.
RUN sha256sum --quiet --check SHA256SUMS

# ----------------------------------------------------- manuscript (optional)
FROM base AS paper
RUN apt-get update \
 && apt-get install -y --no-install-recommends \
      texlive-latex-base texlive-latex-recommended texlive-latex-extra \
      texlive-fonts-recommended \
 && rm -rf /var/lib/apt/lists/*
ENV OUT=/out
ENTRYPOINT ["bash", "code/reproduce_all.sh", "--paper"]

# ------------------------------------------------------- GPU checks (optional)
FROM ${CUDA_IMAGE} AS gpu
ARG PY_PACKAGES
ARG CUDA_ARCH=sm_120
RUN apt-get update \
 && apt-get install -y --no-install-recommends gcc g++ libc6-dev python3 python3-venv \
 && rm -rf /var/lib/apt/lists/*
RUN python3 -m venv /opt/venv && /opt/venv/bin/pip install --no-cache-dir ${PY_PACKAGES}
ENV PATH=/opt/venv/bin:$PATH PYTHON=python CUDA_ARCH=${CUDA_ARCH} \
    PYTHONDONTWRITEBYTECODE=1 PYTHONUTF8=1 LC_ALL=C.UTF-8
WORKDIR /artifact
COPY . .
RUN sha256sum --quiet --check SHA256SUMS
ENTRYPOINT ["bash", "code/reproduce_all.sh", "--gpu"]

# ------------------------------------------------------ default: CPU checks
FROM base AS artifact
ENTRYPOINT ["bash", "code/reproduce_all.sh"]
