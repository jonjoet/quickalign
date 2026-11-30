#!/usr/bin/env bash
# Extreme-depth acceptance (issue #2), a few minutes (about 3 on 20 cores): a synthetic 12,447 bp plasmid with
# 2 x EXTREME_PAIRS records of 2x150 reads through the real pipeline with the default display policy. Then pinned
# JBrowse Web 4.3.0 must render the default view and the densest window, and the full BAM alone there must fail.
# With `--skip_display_tracks true` the same data is run without sampled display BAMs: the bundle keeps the full
# BAM and coverage, its default view (reference and coverage) must still render, and the full BAM must still fail.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
PAIRS="${EXTREME_PAIRS:-4000000}"
SKIP=false
while [[ $# -gt 0 ]]; do
    case $1 in
        --skip_display_tracks) SKIP=${2:-}; shift 2 ;;
        *) echo "extreme.sh: unknown argument: $1" >&2; exit 1 ;;
    esac
done
[[ $SKIP == true || $SKIP == false ]] || { echo "extreme.sh: --skip_display_tracks must be true or false" >&2; exit 1; }
RUN="$(qa_start_run "acceptance: extreme-depth plasmid, ${PAIRS} pairs, skip_display_tracks=${SKIP}, pipeline + JBrowse Web 4.3.0" extreme)"
echo "Artifacts: $RUN"
qa_snapshot_source "$RUN"
cd "$RUN"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_extreme.py" "$RUN/input" --pairs "$PAIRS" | tee make_extreme.log
"$NF" run "$REPO/main.nf" -profile docker --input "$RUN/input/reads.csv" --fasta "$RUN/input/plasmid.fasta" \
    --outdir "$RUN/results" --trace_report_suffix extreme --skip_display_tracks "$SKIP" \
    --max_cpus "${EXTREME_CPUS:-8}" --max_memory "${EXTREME_MEMORY:-12.GB}" --max_time 4.h \
    2>&1 | tee nextflow.log
BUNDLE="$RUN/results/jbrowse/plasmid.jbrowse"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_extreme.py" "$RUN/results" "$PAIRS" "$SKIP" | tee check_extreme.log
qa_in_browser "$BUNDLE" "$RUN/browser" --densest --expect-full-failure | tee browser.log
qa_check_source "$RUN"
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
qa_drop_large "$RUN"
echo "Artifacts: $RUN"
