#!/usr/bin/env bash
# Run -profile test,docker with --save_intermediates under a preserved RUN.txt directory,
# then one output check in the utility image. Usage: tests/run_stage.sh SLUG CHECK.py [nextflow args]
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
slug=$1; check=$2; shift 2
RUN="$(qa_start_run "capstone stage: $slug" "$slug")"
cd "$RUN"
"${NEXTFLOW_BIN:-nextflow}" run "$REPO/main.nf" -profile test,docker --outdir "$RUN/results" \
    --save_intermediates true "$@" 2>&1 | tee "$RUN/nextflow.log"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/$check" "$RUN/results" | tee "$RUN/check.log"
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
