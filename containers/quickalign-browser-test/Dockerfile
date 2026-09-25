# Tests only (never used by the pipeline): JBrowse Web 4.3.0 served from /opt/jbrowse, driven by
# Playwright 1.55 headless Chromium. Build: docker build -t localhost/quickalign-browser-test:4.3.0 containers/quickalign-browser-test
FROM mcr.microsoft.com/playwright:v1.55.0-noble@sha256:b27e719ecbfef153e13fd24e8341736733bf2658b229677eb21ff57ff5d7fb29
USER root
RUN npm install --global --no-audit --no-fund playwright@1.55.0 @jbrowse/cli@4.3.0 \
    && jbrowse create /opt/jbrowse --tag v4.3.0 --force
ENV NODE_PATH=/usr/local/lib/node_modules:/usr/lib/node_modules
WORKDIR /work
