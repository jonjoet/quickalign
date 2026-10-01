#!/usr/bin/env bash
# WINDOW_COUNTS' one-pass window counts equal samtools view -c (pinned samtools 1.22.1) for every window of a
# synthetic BAM with every flag class, placed unmapped mates and a long CIGAR. Takes a few seconds.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
RUN="$(qa_start_run 'window counts: one-pass counter vs samtools view -c per window' window-counts)"
echo "Artifacts: $RUN"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_window_counts.py" make "$RUN"
# One BED line per window (never a region string, so ':' and braces in contig names are safe).
qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" sh -c '
    set -eu
    samtools sort -o reads.bam reads.sam
    samtools index reads.bam
    samtools view -c reads.bam > total.txt
    while IFS= read -r window; do
        printf "%s\n" "$window" > one.bed
        printf "%s\t%s\n" "$window" "$(samtools view -c -L one.bed reads.bam)"
    done < windows.bed > expected.tsv'
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_window_counts.py" check "$RUN" \
    | tee "$RUN/check_window_counts.log"
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
