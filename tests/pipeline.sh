#!/usr/bin/env bash
# Capstone: multi-reference test profile (3 references, explicit assignment, one unannotated),
# a -resume re-run with one assignment removed into the same outdir, a second -resume that changes
# only --display_targets, a third that only adds --skip_display_tracks, the single-reference profile, and every
# acceptance check. One RUN.txt directory.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
RUN="$(qa_start_run 'capstone: multi + single reference, -resume rerun, acceptance checks' capstone)"
cd "$RUN"
"$NF" run "$REPO/main.nf" -profile test,docker --outdir "$RUN/multi" --save_intermediates true 2>&1 | tee "$RUN/multi.log"

# A bare -resume resumes the most recent session launched from this directory, so the re-run
# must come straight after `multi`, before any other run is launched here.
cp -a "$RUN/multi" "$RUN/rerun"
"$NF" run "$REPO/main.nf" -profile test,docker --outdir "$RUN/rerun" --trace_report_suffix rerun \
    --input "$REPO/tests/fixtures/reads-reduced.csv" -resume 2>&1 | tee "$RUN/rerun.log"

# A second -resume straight after `rerun`: only --display_targets changes (1,2 -> 1).
cp -a "$RUN/rerun" "$RUN/retarget"
"$NF" run "$REPO/main.nf" -profile test,docker --outdir "$RUN/retarget" --trace_report_suffix retarget \
    --input "$REPO/tests/fixtures/reads-reduced.csv" --display_targets 1 -resume 2>&1 | tee "$RUN/retarget.log"

# A third -resume straight after `retarget`: only --skip_display_tracks changes. The outdir starts as a copy of
# the sampled run, so its display BAMs must be gone afterwards.
cp -a "$RUN/retarget" "$RUN/skip"
"$NF" run "$REPO/main.nf" -profile test,docker --outdir "$RUN/skip" --trace_report_suffix skip \
    --input "$REPO/tests/fixtures/reads-reduced.csv" --display_targets 1 --skip_display_tracks true -resume 2>&1 | tee "$RUN/skip.log"

"$NF" run "$REPO/main.nf" -profile test_single_reference,docker --outdir "$RUN/single" 2>&1 | tee "$RUN/single.log"

qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_bundles.py" "$RUN" | tee "$RUN/check_bundles.log"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_rerun.py" "$RUN/rerun" | tee "$RUN/check_rerun.log"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_retarget.py" "$RUN/retarget" | tee "$RUN/check_retarget.log"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_skip.py" "$RUN/skip" | tee "$RUN/check_skip.log"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_display.py" "$RUN/multi" | tee "$RUN/check_display.log"
# Cross-check the unstranded BigWigs against samtools depth on this fixture.
mkdir -p "$RUN/coverage"
for bw in "$RUN"/multi/intermediates/display/*/*.bw; do
    ref=$(basename "$(dirname "$bw")"); track=$(basename "$bw" .bw)
    qa_in_image "$QA_BIGWIGTOBEDGRAPH_IMAGE" "$REPO" "$RUN" bigWigToBedGraph "$bw" "$RUN/coverage/$ref.$track.bedgraph"
    qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" sh -c \
        "samtools depth -aa -s '$RUN/multi/intermediates/alignments/$ref/$track.bam' > '$RUN/coverage/$ref.$track.depth'"
done
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_coverage.py" "$RUN/coverage" | tee "$RUN/check_coverage.log"

for bundle in "$RUN"/multi/jbrowse/*.jbrowse "$RUN"/skip/jbrowse/*.jbrowse "$RUN"/single/jbrowse/*.jbrowse; do
    run_name=$(basename "$(dirname "$(dirname "$bundle")")")
    qa_in_browser "$bundle" "$RUN/browser/$run_name-$(basename "$bundle" .jbrowse)" | tee -a "$RUN/browser.log"
done

printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
