#!/usr/bin/env bash
# Sampling semantics (issue #2): seeded samtools view --subsample in the pinned samtools 1.22.1 image keeps
# every record of a kept template (primary, secondary, supplementary) and nests levels sampled with one seed.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
RUN="$(qa_start_run 'unit: samtools --subsample template and nesting semantics' sampling)"
cd "$RUN"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_sampling_sam.py" > source.sam
qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -c '
    set -euo pipefail
    samtools sort -o source.bam source.sam
    samtools view source.bam | cut -f1,2 > source.tsv
    for p in 0.10 0.20 0.40; do
        samtools view --subsample-seed 42 --subsample "$p" -b -o "p$p.bam" source.bam
        samtools view "p$p.bam" | cut -f1,2 > "p$p.tsv"
    done'
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_sampling.py" "$RUN" | tee check_sampling.log
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
