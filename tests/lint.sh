#!/usr/bin/env bash
# Strict-syntax gate: every .nf and .config must lint clean under the default (v2) parser.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO"
"${NEXTFLOW_BIN:-nextflow}" lint .
