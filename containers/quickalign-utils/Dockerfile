# quickalign bin/ scripts only (stdlib Python). Tools live in their own BioContainers.
FROM python:3.12.12-slim@sha256:f3fa41d74a768c2fce8016b98c191ae8c1bacd8f1152870a3f9f87d350920b7c
# procps: Nextflow polls `ps` for task metrics.
RUN apt-get update && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*
# pytest: the unit suite runs inside this image, so nothing is installed on the host.
RUN pip install --no-cache-dir pytest==8.4.2
ENV HOME=/tmp PYTHONDONTWRITEBYTECODE=1
LABEL org.opencontainers.image.title="quickalign-utils" org.opencontainers.image.version="0.1.0"
CMD ["/bin/bash"]
