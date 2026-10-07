#!/usr/bin/env bash
# Full production composition chain, independent integer truth and numeric BigWigs.
# --dense-input consumes I0's preserved canonical BAM/reference; never realigns it.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
DENSE_INPUT=''
if [[ $# -gt 0 ]]; then
    [[ $# -eq 2 && $1 == --dense-input ]] || { echo 'usage: tests/composition.sh [--dense-input /absolute/dense-input.json]' >&2; exit 2; }
    DENSE_INPUT=$2
    [[ $DENSE_INPUT == /* && -f $DENSE_INPUT ]] || { echo 'dense manifest must be an existing absolute path' >&2; exit 2; }
fi
RUN="$(qa_start_run 'composition: pinned full-depth production chain and numeric acceptance' composition)"
echo "Artifacts: $RUN"
# Bind every dirty gate to a complete tracked/untracked source snapshot, before tools run.
git -C "$REPO" diff --binary HEAD > "$RUN/source.diff"
git -C "$REPO" ls-files -z | tar -C "$REPO" --null -T - -cf "$RUN/tracked.tar"
git -C "$REPO" ls-files --others --exclude-standard -z | tar -C "$REPO" --null -T - -cf "$RUN/untracked.tar"
sha256sum "$RUN/source.diff" "$RUN/tracked.tar" "$RUN/untracked.tar" > "$RUN/SNAPSHOT.sha256"
printf 'snapshot: %s\nsnapshot_sha256: %s\n' "$RUN/SNAPSHOT.sha256" "$(sha256sum "$RUN/SNAPSHOT.sha256" | cut -d' ' -f1)" >> "$RUN/RUN.txt"
HTSLIB_IMAGE='quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293'
UCSC_IMAGE='quay.io/biocontainers/ucsc-bedgraphtobigwig:482--hdc0a859_0@sha256:40ace9b457123ecd48fc58497b3bf1a1e7c39938f36752bcc8d4bf7a488ec31a'
case "$(uname -m)" in
    x86_64) expected_arch=amd64 ;;
    aarch64) expected_arch=arm64 ;;
    *) echo 'unsupported host architecture for pinned composition gate' >&2; exit 1 ;;
esac
for image in "$QA_SAMTOOLS_IMAGE" "$HTSLIB_IMAGE" "$UCSC_IMAGE" "$QA_BIGWIGTOBEDGRAPH_IMAGE" localhost/quickalign-utils:0.1.0; do
    test "$(docker image inspect "$image" --format '{{.Os}}/{{.Architecture}}')" = "linux/$expected_arch"
    docker image inspect "$image" --format '{{.Os}}/{{.Architecture}} {{.Id}} {{json .RepoDigests}}' >> "$RUN/image-inspect.log"
done
qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -euo pipefail -c '
    test -x /bin/bash; command -v ps; command -v sed; command -v samtools; command -v gzip
    uname -m; samtools --version; gzip --help
    printf "pinned gzip -1n policy probe\n" | gzip -1n > gzip-policy-probe.gz
    gzip -t gzip-policy-probe.gz
    test "$(samtools --version | sed -n "1s/.* //p")" = 1.22.1' 2>&1 | tee "$RUN/preflight-samtools.log"
qa_in_image "$HTSLIB_IMAGE" "$REPO" "$RUN" bash -euo pipefail -c '
    test -x /bin/bash; command -v ps; command -v sed; command -v awk; command -v basename; command -v bgzip; command -v tabix
    uname -m; bgzip --version; tabix --version
    test "$(bgzip --version | sed -n "1s/.* //p")" = 1.22.1
    test "$(tabix --version | sed -n "1s/.* //p")" = 1.22.1' 2>&1 | tee "$RUN/preflight-htslib.log"
qa_in_image "$UCSC_IMAGE" "$REPO" "$RUN" bash -euo pipefail -c '
    test -x /bin/bash; command -v ps; command -v cut; command -v env; command -v sort; command -v bedGraphToBigWig; uname -m' 2>&1 | tee "$RUN/preflight-ucsc.log"
qa_in_image "$QA_BIGWIGTOBEDGRAPH_IMAGE" "$REPO" "$RUN" bash -euo pipefail -c '
    test -x /bin/bash; command -v ps; command -v bigWigToBedGraph; uname -m' 2>&1 | tee "$RUN/preflight-plot-check.log"
qa_in_utils "$REPO" "$RUN" bash -euo pipefail -c '
    test -x /bin/bash; command -v ps; command -v python3; uname -m; python3 --version' 2>&1 | tee "$RUN/preflight-utils.log"
SOURCE_ROOT=''
if [[ -n $DENSE_INPUT ]]; then
    cp "$DENSE_INPUT" "$RUN/dense-input.json"
    SOURCE_ROOT="$(qa_in_utils "$REPO" "$RUN" python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["source_run"])' "$RUN/dense-input.json")"
    [[ $SOURCE_ROOT == /* && -d $SOURCE_ROOT ]] || { echo 'dense source must be an absolute retained evidence directory' >&2; exit 1; }
    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
        -v "$REPO:$REPO:ro" -v "$SOURCE_ROOT:$SOURCE_ROOT:ro" -v "$RUN:$RUN" -w "$RUN" localhost/quickalign-utils:0.1.0 \
        python3 "$REPO/tests/lib/make_composition.py" "$RUN/input" --dense-input "$RUN/dense-input.json" 2>&1 | tee "$RUN/dense-validation.log"
    printf 'source_manifest: %s\nsource_run: %s (read-only)\n' "$DENSE_INPUT" "$SOURCE_ROOT" >> "$RUN/RUN.txt"
    validate_dense_after() {
        cmp -s "$DENSE_INPUT" "$RUN/dense-input.json"
        docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
            -v "$REPO:$REPO:ro" -v "$SOURCE_ROOT:$SOURCE_ROOT:ro" -v "$RUN:$RUN" -w "$RUN" localhost/quickalign-utils:0.1.0 \
            python3 "$REPO/tests/lib/make_composition.py" "$RUN/source-after" --dense-input "$RUN/dense-input.json" 2>&1 | tee "$RUN/source-after.log"
    }
    # A failed consumer must still prove its immutable source files were not changed.
    trap 'status=$?; set +e; validate_dense_after; post_status=$?; printf "consumer_exit: %s\nsource_after_exit: %s\n" "$status" "$post_status" > "$RUN/source-after-exit.txt"; (( post_status == 0 )) || status=1; exit "$status"' EXIT
    cases=(dense)
else
    qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_composition.py" "$RUN/input" 2>&1 | tee "$RUN/fixture.log"
    qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -euo pipefail -c '
        samtools faidx input/assembly.fasta
        for track in mixture zero empty unmapped q9; do
            samtools sort -o "input/$track.bam" "input/$track.sam"
            samtools index "input/$track.bam"
        done' 2>&1 | tee "$RUN/fixture-samtools.log"
    cases=(default q9 q10)
fi
for mode in "${cases[@]}"; do
    CASE_RUN="$RUN/$mode"
    mkdir -p "$CASE_RUN"
    cp "$RUN/RUN.txt" "$CASE_RUN/RUN.txt"
    printf 'subrun: %s composition production chain\n' "$mode" >> "$CASE_RUN/RUN.txt"
    mkdir -p "$CASE_RUN/expanded"
    input=inputs.json
    bq=20
    if [[ $mode == q9 || $mode == q10 ]]; then input=q9-inputs.json; bq=${mode#q}; fi
    source_args=()
    if [[ -n $SOURCE_ROOT ]]; then source_args=(--source_root "$SOURCE_ROOT"); fi
    (
        cd "$CASE_RUN"
        "$NF" -C "$REPO/tests/nf/composition.config" -log "$CASE_RUN/nextflow.log" run "$REPO/tests/nf/composition.nf" \
            --inputs "$RUN/input/$input" --outdir "$CASE_RUN/results" --min_base_quality "$bq" --repo_root "$REPO" "${source_args[@]}" \
            2>&1 | tee "$CASE_RUN/console.log"
    )
    # Input FAI is used as a BED query, preserving colon-containing names without region strings.
    if [[ $mode == dense ]]; then
        FAI="$(qa_in_utils "$REPO" "$RUN" python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["fai"]["path"])' "$RUN/dense-input.json")"
        cp "$FAI" "$CASE_RUN/assembly.fasta.fai"
    else
        cp "$RUN/input/assembly.fasta.fai" "$CASE_RUN/assembly.fasta.fai"
    fi
    qa_in_image "$HTSLIB_IMAGE" "$REPO" "$RUN" bash -euo pipefail -c '
        case_run=$1
        awk -F "\t" -v OFS="\t" "{print \$1,0,\$2}" "$case_run/assembly.fasta.fai" > "$case_run/regions.bed"
        for product in "$case_run"/results/*/*.composition; do
            prefix=$(basename "$(dirname "$product")").$(basename "$product" .composition)
            tabix -R "$case_run/regions.bed" "$product/counts.tsv.gz" > "$case_run/expanded/$prefix.indexed.tsv"
        done' bash "$CASE_RUN" 2>&1 | tee "$CASE_RUN/index-check.log"
    qa_in_image "$QA_BIGWIGTOBEDGRAPH_IMAGE" "$REPO" "$RUN" bash -euo pipefail -c '
        case_run=$1
        for product in "$case_run"/results/*/*.composition; do
            prefix=$(basename "$(dirname "$product")").$(basename "$product" .composition)
            for bw in "$product"/*.bw; do
                bigWigToBedGraph "$bw" "$case_run/expanded/$prefix.$(basename "$bw" .bw).bedgraph"
            done
        done' bash "$CASE_RUN" 2>&1 | tee "$CASE_RUN/plot-expansion.log"
    if [[ $mode == dense ]]; then
        docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
            -v "$REPO:$REPO:ro" -v "$SOURCE_ROOT:$SOURCE_ROOT:ro" -v "$RUN:$RUN" -w "$RUN" localhost/quickalign-utils:0.1.0 \
            python3 "$REPO/tests/integration/check_composition.py" "$CASE_RUN" "$RUN/input" --mode "$mode" 2>&1 | tee "$CASE_RUN/check.log"
    else
        qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_composition.py" "$CASE_RUN" "$RUN/input" --mode "$mode" 2>&1 | tee "$CASE_RUN/check.log"
    fi
    printf 'PASS %s\n' "$(date -Iseconds)" > "$CASE_RUN/RESULTS.txt"
done
if [[ -z $DENSE_INPUT ]]; then
    # Guards must fail specifically before any tool task has actually executed.
    for negative in conflicting_args bad_policy caller_key; do
        NEG_RUN="$RUN/negative-$negative"
        mkdir -p "$NEG_RUN"
        cp "$RUN/RUN.txt" "$NEG_RUN/RUN.txt"
        printf 'subrun: negative %s fail-closed composition guard\n' "$negative" >> "$NEG_RUN/RUN.txt"
        set +e
        (
            cd "$NEG_RUN"
            "$NF" -C "$REPO/tests/nf/composition.config" -log "$NEG_RUN/nextflow.log" run "$REPO/tests/nf/composition.nf" \
                --inputs "$RUN/input/q9-inputs.json" --outdir "$NEG_RUN/results" --repo_root "$REPO" --negative "$negative" \
                2>&1 | tee "$NEG_RUN/console.log"
        )
        negative_exit=$?
        set -e
        printf 'nextflow_exit: %s\n' "$negative_exit" > "$NEG_RUN/exit.txt"
        [[ $negative_exit -ne 0 ]] || { echo "negative unexpectedly succeeded: $negative" >&2; exit 1; }
        qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_composition.py" "$NEG_RUN" "$RUN/input" --negative "$negative" \
            2>&1 | tee "$NEG_RUN/check.log"
        printf 'PASS expected rejection %s\n' "$(date -Iseconds)" > "$NEG_RUN/RESULTS.txt"
    done
fi
if [[ -n $DENSE_INPUT ]]; then
    validate_dense_after
    trap - EXIT
    printf 'consumer_exit: 0\nsource_after_exit: 0\n' > "$RUN/source-after-exit.txt"
fi
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
