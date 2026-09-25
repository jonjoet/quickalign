#!/usr/bin/env bash
# Thin wrapper: ./run.sh [-profile <profiles>] <params.yaml> [extra nextflow args...]
# Default profile: docker. Launch from a scratch directory; Nextflow writes work/ into the cwd.
set -euo pipefail
PROFILE="docker"
if [[ "${1:-}" == "-profile" ]]; then PROFILE="${2:?-profile needs a value}"; shift 2; fi
PARAMS="${1:?usage: ./run.sh [-profile <profiles>] <params.yaml> [extra nextflow args]}"
shift
[[ -r "$PARAMS" ]] || { echo "ERROR: params file not found/readable: $PARAMS" >&2; exit 1; }
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
set -x
exec "${NEXTFLOW:-nextflow}" run "$HERE/main.nf" -profile "$PROFILE" -params-file "$PARAMS" "$@"
