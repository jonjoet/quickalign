#!/usr/bin/env bash
# Build quickalign 0.1.0 from d9cea0f, run both tools on the same inputs, compare bundles,
# and validate the NEW bundle with the OLD tool's validator.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
JT="${JT_DOCKERFILES:-$HOME/qbk-code/jt-dockerfiles}"
OLD_COMMIT=d9cea0f2d2741fdca91176823a65fe3d83091c08
OLD_IMAGE="quickalign:parity-${OLD_COMMIT:0:7}"
RUN="$(qa_start_run "parity: quickalign 0.1.0 @ ${OLD_COMMIT:0:7} vs Nextflow pipeline" parity)"
cd "$RUN"

if ! docker image inspect "$OLD_IMAGE" >/dev/null 2>&1; then
    mkdir -p old-src
    git -C "$JT" archive "$OLD_COMMIT" CLI_tools/quickalign | tar -x -C old-src
    docker build -t "$OLD_IMAGE" old-src/CLI_tools/quickalign > old-build.log 2>&1
fi
docker image inspect --format '{{.Id}} {{json .Config.Labels}}' "$OLD_IMAGE" > old-image.txt

mkdir -p old/outputs old/work
docker run --rm --init --user "$(id -u):$(id -g)" \
    --mount "type=bind,source=$REPO/tests/fixtures,target=/inputs,readonly" \
    --mount "type=bind,source=$RUN/old/outputs,target=/outputs" \
    --mount "type=bind,source=$RUN/old/work,target=/work" \
    "$OLD_IMAGE" build /inputs/refA.fasta /inputs/refA.gff3 \
    --outdir /outputs/job --workdir /work --reads-manifest /inputs/read-groups.tsv --threads 4 \
    > old-run.log 2>&1

# max_cpus 4 gives the same aligner/sort split as the old --threads 4.
"$NF" run "$REPO/main.nf" -profile test_single_reference,docker --outdir "$RUN/new" 2>&1 | tee new-run.log

OLD_BUNDLE="$RUN/old/outputs/job/refa.jbrowse"
NEW_BUNDLE="$RUN/new/jbrowse/refa.jbrowse"
# SAM text for the comparison, from the pinned samtools BioContainer (one container per tool).
qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -c '
    set -euo pipefail
    for side in old new; do
        root=$([[ $side == old ]] && echo "$1" || echo "$2")
        for bam in "$root"/alignments/*.bam; do
            out="$3/$side/alignments/$(basename "$bam")"
            mkdir -p "$(dirname "$out")"
            samtools view -H "$bam" > "$out.header.sam"
            samtools view "$bam" > "$out.records.sam"
        done
    done' _ "$OLD_BUNDLE" "$NEW_BUNDLE" "$RUN/dumps"

qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/compare_bundles.py" \
    "$OLD_BUNDLE" "$NEW_BUNDLE" "$RUN/dumps" "$RUN/parity.json"

docker run --rm -u "$(id -u):$(id -g)" -v "$RUN/new:/new:ro" --entrypoint /usr/local/bin/_entrypoint.sh \
    "$OLD_IMAGE" python -c 'import sys; from quickalign.bundle import validate_bundle; validate_bundle(sys.argv[1]); print("old validator: OK")' \
    /new/jbrowse/refa.jbrowse | tee old-validator.log

printf 'PASS %s\n' "$(date -Iseconds)" > RESULTS.txt
echo "Artifacts: $RUN"
