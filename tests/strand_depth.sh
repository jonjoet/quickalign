#!/usr/bin/env bash
# Run the actual Nextflow strand engine against independent split-BAM mosdepth.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
source "$REPO/tests/lib/strand_oracle.sh"
source "$REPO/tests/lib/strand_fixtures.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
case "${1:-}" in
    --benchmark|--benchmark-full)
        [[ $# == 1 ]]
        source "$REPO/tests/lib/benchmark_strand.sh"
        RUN="$(qa_start_run "benchmark: strand depth $1" strand-benchmark)"
        echo "Artifacts: $RUN"
        qa_snapshot_source "$RUN"
        cd "$RUN"
        if [[ "$1" == --benchmark ]]; then
            benchmark_scans 2>&1 | tee scan.log
            benchmark_merge pilot 2>&1 | tee merge.log
            cat scan.log merge.log > RESULTS.txt
        else
            benchmark_merge full 2>&1 | tee merge.log
            cp merge.log RESULTS.txt
        fi
        qa_check_source "$RUN"
        qa_drop_large "$RUN"
        echo "Artifacts: $RUN"
        exit 0
        ;;
    '') ;;
    *) echo "Usage: tests/strand_depth.sh [--benchmark|--benchmark-full]" >&2; exit 2 ;;
esac
RUN="$(qa_start_run 'unit: stranded mosdepth and independent split-BAM oracle' strand-depth)"
echo "Artifacts: $RUN"
qa_snapshot_source "$RUN"
cd "$RUN"
mkdir panel
cp "$REPO"/tests/lib/strand-fixtures/*.sam panel/
printf 'x2\tpaired\nschematic\tinterleaved\nsingle\tsingle\nzero\tpaired\nassumptions\tpaired\n' > panel/layouts.tsv
qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -euc '
    cd panel
    for sam in *.sam; do
        id=${sam%.sam}
        samtools view -b -o "$id.bam" "$sam"
        samtools index "$id.bam"
        awk -F "\t" "/^@SQ/{print substr(\$2,4) \"\t\" substr(\$3,4)}" "$sam" > "$id.fai"
    done
'
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_extreme.py" "$RUN/panel/mapped" --pairs 25000
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_strand_singletons.py" panel/mapped/plasmid.fasta panel/singletons
printf 'mapped\nsingletons\n' > panel/align.tsv
qa_strand_align "$RUN/panel"
qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" samtools view -F 4 panel/singletons.bam > panel/singletons.sam
qa_strand_depth_run "$RUN/panel" forward
# The writer must still choose the active ID when an earlier readable recipe comes first.
mkdir readable-recipes
cp "$REPO"/bin/{qa_strand_depth,qa_common}.py readable-recipes/
qa_in_utils "$REPO" "$RUN" python3 -c '
import json, sys
from pathlib import Path
methods = json.loads(Path(sys.argv[1]).read_text())
print(json.dumps({"legacy-paired": methods["mosdepth-subtraction-v1"], **methods}))
' "$REPO/bin/qa_strand_methods.json" > readable-recipes/qa_strand_methods.json
qa_strand_depth_run "$RUN/panel" reverse "$RUN/readable-recipes/qa_strand_methods.json"
while IFS=$'\t' read -r id layout; do
    qa_strand_oracle "$RUN/panel/$id.bam" "$layout" "$RUN/oracle/$id"
done < panel/layouts.tsv
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_strand_depth.py" "$REPO" "$RUN" | tee check.log
qa_check_source "$RUN"
printf 'PASS %s\n' "$(date -Iseconds)" > RESULTS.txt
echo "Artifacts: $RUN"
