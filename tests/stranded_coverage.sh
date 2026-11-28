#!/usr/bin/env bash
# Run the public options, cache flips, signed bundle and published BAM/BigWig oracle.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
source "$REPO/tests/lib/strand_oracle.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
RUN="$(qa_start_run 'capstone: stranded coverage publication, cache, split-BAM oracle and browser' stranded-coverage)"
echo "Artifacts: $RUN"
qa_snapshot_source "$RUN"
cd "$RUN"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_stranded_coverage.py" input
# Pin the actual stored floats around the binary32 integer precision boundary.
mkdir coverage-precision
converter=$(sed -n "s/^ *container '\([^']*\)'.*/\1/p" "$REPO/modules/local/ucsc/bedgraphtobigwig/main.nf")
qa_in_image "$converter" "$REPO" "$RUN" bash -euc '
    cd coverage-precision
    printf "c\t3\n" > chrom.sizes
    printf "c\t0\t1\t16777215\nc\t1\t2\t16777216\nc\t2\t3\t16777218\n" > raw.bg
    printf "c\t0\t1\t16777214\nc\t1\t2\t16777215\nc\t2\t3\t16777217\n" > plus.bg
    printf "c\t0\t1\t-1\nc\t1\t2\t-1\nc\t2\t3\t-1\n" > minus.bg
    for role in raw plus minus; do
        bedGraphToBigWig "$role.bg" chrom.sizes "$role.bw"
    done
'
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_strand_depth.py" --precision \
    "$RUN/coverage-precision" | tee precision.log

run_mode() {
    local name=$1 direction=$2 mode=$3
    shift 3
    "$NF" run "$REPO/main.nf" -profile docker --max_cpus 4 --max_memory 6.GB --max_time 2.h \
        --input "$RUN/input/reads.csv" --references "$RUN/input/references.csv" --outdir "$RUN/$name" \
        --strandedness "$direction" --stranded_coverage "$mode" --zip true --save_intermediates true \
        --trace_report_suffix "$name" "$@" > "$RUN/$name.log" 2>&1 \
        || { cat "$RUN/$name.log" >&2; return 1; }
}
previous=
for name in none-off forward-off forward-add reverse-add reverse-replace reverse-off; do
    args=()
    if [[ -n "$previous" ]]; then
        cp -a "$RUN/$previous" "$RUN/$name"
        args=(-resume)
    fi
    run_mode "$name" "${name%-*}" "${name#*-}" "${args[@]}"
    previous=$name
done
run_mode bwa-forward-add forward add --illumina_aligner bwa-mem2 -resume

for name in forward-add reverse-add reverse-replace bwa-forward-add; do
    bundle="$RUN/$name/jbrowse/mixed.jbrowse"
    display="$RUN/$name/intermediates/display/mixed"
    output="$RUN/readback/$name"
    mkdir -p "$output"
    qa_in_image "$QA_BIGWIGTOBEDGRAPH_IMAGE" "$REPO" "$RUN" bash -euc '
        for track in rep rep.plus interleaved; do
            for sign in plus minus; do
                bigWigToBedGraph "$1/coverage/$sign/$track.bw" "$3/$track.$sign.bg"
                bigWigToBedGraph "$2/$sign/$track.bw" "$3/$track.$sign.intermediate.bg"
            done
        done
    ' _ "$bundle" "$display" "$output"
    for item in 'rep single' 'rep.plus paired' 'interleaved interleaved'; do
        read -r track layout <<< "$item"
        qa_strand_oracle "$bundle/alignments/$track.bam" "$layout" "$output/oracle/$track"
    done
done
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_stranded_coverage.py" "$RUN" | tee bundle.log
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_rerun.py" --stranded "$RUN" | tee rerun.log
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_strand_depth.py" --published "$RUN" | tee oracle.log
qa_in_browser "$RUN/forward-add/jbrowse/mixed.jbrowse" "$RUN/browser" --stranded | tee browser.log
qa_check_source "$RUN"
printf 'PASS %s\n' "$(date -Iseconds)" > RESULTS.txt
echo "Artifacts: $RUN"
