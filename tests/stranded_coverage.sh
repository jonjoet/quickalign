#!/usr/bin/env bash
# Run the public options, cache flips, signed bundle and published BAM/BigWig oracle.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
source "$REPO/tests/lib/strand_oracle.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
RUN="$(qa_start_run 'capstone: stranded and scaled coverage publication, cache, oracles and browser' stranded-coverage)"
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

mkdir scaled-cache
cd scaled-cache
previous=
for state in forward-off-off forward-off-add forward-off-replace forward-add-off forward-add-add \
    forward-replace-replace forward-replace-add forward-replace-off forward-add-replace reverse-add-replace; do
    name="scaled-$state"
    IFS=- read -r direction mode scale <<< "$state"
    args=()
    if [[ -n "$previous" ]]; then
        cp -a "$RUN/$previous" "$RUN/$name"
        args=(-resume)
    fi
    run_mode "$name" "$direction" "$mode" --scaled_coverage "$scale" "${args[@]}"
    previous=$name
done
cd "$RUN"
run_mode bwa-forward-add-add forward add --scaled_coverage add --illumina_aligner bwa-mem2 -resume

mkdir collisions-launch long-labels-launch multi-launch
(
    cd collisions-launch
    "$NF" run "$REPO/main.nf" -profile docker --max_cpus 4 --max_memory 6.GB \
        --input "$RUN/input/collisions.csv" --fasta "$RUN/input/plasmid.fasta" --outdir "$RUN/collisions" \
        --strandedness forward --stranded_coverage add --scaled_coverage add > "$RUN/collisions.log" 2>&1
)
(
    cd long-labels-launch
    "$NF" run "$REPO/main.nf" -profile docker --max_cpus 4 --max_memory 6.GB \
        --input "$RUN/input/long-labels.csv" --fasta "$RUN/input/plasmid.fasta" --outdir "$RUN/long-labels" \
        --strandedness forward --stranded_coverage add --scaled_coverage add > "$RUN/long-labels.log" 2>&1
)
(
    cd multi-launch
    "$NF" run "$REPO/main.nf" -profile docker --max_cpus 4 --max_memory 6.GB \
        --input "$REPO/tests/fixtures/reads.csv" --references "$REPO/tests/fixtures/references.csv" \
        --outdir "$RUN/scaled-multi" --scaled_coverage add > "$RUN/scaled-multi.log" 2>&1
)
mkdir -p readback/scaled-multi
qa_in_image "$QA_BIGWIGTOBEDGRAPH_IMAGE" "$REPO" "$RUN" bash -euc '
    for ref in refA refC; do
        bigWigToBedGraph "scaled-multi/jbrowse/$ref.jbrowse/coverage/scaled/interleaved-reads.bw" \
            "readback/scaled-multi/$ref.interleaved-reads.bg"
    done
'

run_variant() {
    local name=$1
    shift
    local resume=()
    if [[ -n "$previous" ]]; then
        cp -a "$RUN/$previous" "$RUN/$name"
        resume=(-resume)
    fi
    "$NF" run "$REPO/main.nf" -profile docker --max_cpus 4 --max_memory 6.GB --max_time 2.h \
        --input "$RUN/input/reads.csv" --references "$RUN/input/references.csv" --outdir "$RUN/$name" \
        --zip true --trace_report_suffix "$name" "${resume[@]}" "$@" > "$RUN/$name.log" 2>&1 \
        || { cat "$RUN/$name.log" >&2; return 1; }
    previous=$name
}

mkdir grouped-launch wide-launch factors-launch
(
    cd grouped-launch
    previous=
    explicit=(--strandedness forward --stranded_coverage replace --scaled_coverage replace)
    preset=(--rnaseq true --strandedness forward)
    group='Biological replicates under the same experimental treatment'
    sheet="$RUN/input/groups.csv"
    printf 'overlay,group,label\nReplicates,%s,rep\nReplicates,%s,rep.plus\nComparison,%s,rep\nComparison,Nanopore,ont\n' \
        "$group" "$group" "$group" > "$sheet"
    cp "$sheet" "$RUN/input/groups-initial.csv"
    run_variant group-explicit "${explicit[@]}"
    run_variant group-preset "${preset[@]}"
    run_variant group-sheet "${preset[@]}" --groups "$sheet"
    run_variant group-sheet-explicit "${explicit[@]}" --groups "$sheet"
    printf 'Replicates,%s,interleaved\n' "$group" >> "$sheet"
    cp "$sheet" "$RUN/input/groups-added.csv"
    run_variant group-edit "${preset[@]}" --groups "$sheet"
    sed '/,ont$/d' "$RUN/input/groups-added.csv" > "$sheet"
    run_variant group-illumina "${preset[@]}" --groups "$sheet"
    run_variant group-removed "${preset[@]}"
)
(
    cd wide-launch
    "$NF" run "$REPO/main.nf" -profile docker --max_cpus 4 --max_memory 6.GB \
        --input "$RUN/input/wide-reads.csv" --fasta "$RUN/input/plasmid.fasta" --outdir "$RUN/group-wide" \
        --rnaseq true --strandedness forward --groups "$RUN/input/wide-groups.csv" --zip true \
        > "$RUN/group-wide.log" 2>&1 || { cat "$RUN/group-wide.log" >&2; exit 1; }
)
(
    cd factors-launch
    previous=
    preset=(--rnaseq true --strandedness forward --scaled_coverage add)
    printf 'label,scale_factor\nrep,0.0412\nrep.plus,1.25\ninterleaved,2.5\nont,0.125\nabsent,3\n' > label.csv
    printf 'label,scale_factor\nrep,4.12e-2\nrep.plus,1.250\ninterleaved,25e-1\nont,1.25E-1\nabsent,4\n' > respelled.csv
    sed 's/^rep,.*/rep,0.05/' respelled.csv > edit.csv
    {
        printf 'reference,label,scale_factor\n'
        sed -e '1d' -e '/^absent,/d' -e 's/^/mixed,/' edit.csv
        printf 'ont-only,ont,0.25\n'
    } > reference.csv
    run_variant factor-none "${preset[@]}"
    for state in label respelled edit reference; do
        run_variant "factor-$state" "${preset[@]}" --scale_factors "$state.csv"
    done
    run_variant factor-removed "${preset[@]}"
)

for name in forward-add reverse-add reverse-replace bwa-forward-add scaled-forward-add-add bwa-forward-add-add; do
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
for name in scaled-forward-add-add bwa-forward-add-add; do
    qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -euc '
        for bundle in "$1"/jbrowse/*.jbrowse; do
            for bam in "$bundle"/alignments/*.bam; do
                printf "%s\t%s\t" "$(basename "$bundle" .jbrowse)" "$(basename "$bam" .bam)"
                samtools view -c -F 3844 "$bam"
            done
        done
    ' _ "$RUN/$name" > "$RUN/readback/$name/qualifying.tsv"
    qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" samtools view "$RUN/$name/jbrowse/mixed.jbrowse/alignments/ont.bam" \
        > "$RUN/readback/$name/ont.sam"
done
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_stranded_coverage.py" "$RUN" | tee bundle.log
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_rerun.py" --stranded "$RUN" | tee rerun.log
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_rerun.py" --grouped "$RUN" | tee rerun-grouped.log
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_rerun.py" --factors "$RUN" | tee rerun-factors.log
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_strand_depth.py" --published "$RUN" | tee oracle.log
qa_in_browser "$RUN/forward-add/jbrowse/mixed.jbrowse" "$RUN/browser" --stranded | tee browser.log
qa_in_browser "$RUN/scaled-forward-add-add/jbrowse/mixed.jbrowse" "$RUN/browser-scaled" --scaled | tee browser-scaled.log
for width in 1366 1600; do
    qa_in_browser "$RUN/long-labels/jbrowse/plasmid.jbrowse" "$RUN/browser-long-labels-$width" \
        --long-labels --width "$width" | tee "browser-long-labels-$width.log"
done
for ref in mixed ont-only; do
    qa_in_browser "$RUN/group-edit/jbrowse/$ref.jbrowse" "$RUN/browser-grouped-$ref" \
        --grouped --width 1366 | tee "browser-grouped-$ref.log"
done
qa_in_browser "$RUN/group-wide/jbrowse/plasmid.jbrowse" "$RUN/browser-grouped-wide" \
    --grouped --width 1366 | tee browser-grouped-wide.log
qa_check_source "$RUN"
printf 'PASS %s\n' "$(date -Iseconds)" > RESULTS.txt
echo "Artifacts: $RUN"
