#!/usr/bin/env bash
# Extreme-depth acceptance (issue #2), a few minutes (about 3 on 20 cores): a synthetic 12,447 bp plasmid with
# 2 x EXTREME_PAIRS records of 2x150 reads through the real pipeline with the default display policy. Then pinned
# JBrowse Web 4.3.0 must render the default view and the densest window, and the full BAM alone there must fail.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
PAIRS="${EXTREME_PAIRS:-4000000}"
RUN="$(qa_start_run "acceptance: extreme-depth plasmid, ${PAIRS} pairs, pipeline + JBrowse Web 4.3.0" extreme)"
cd "$RUN"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_extreme.py" "$RUN/input" --pairs "$PAIRS" | tee make_extreme.log
"$NF" run "$REPO/main.nf" -profile docker --input "$RUN/input/reads.csv" --fasta "$RUN/input/plasmid.fasta" \
    --outdir "$RUN/results" --max_cpus "${EXTREME_CPUS:-8}" --max_memory "${EXTREME_MEMORY:-12.GB}" --max_time 4.h \
    2>&1 | tee nextflow.log
BUNDLE="$RUN/results/jbrowse/plasmid.jbrowse"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_extreme.py" "$BUNDLE" "$PAIRS" | tee check_extreme.log
qa_in_browser "$BUNDLE" "$RUN/browser" --densest --expect-full-failure | tee browser.log
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
