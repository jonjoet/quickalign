#!/usr/bin/env bash
# Focused actual caller chain. Dense mode consumes polly's shared immutable input, never realigns it.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
DENSE_INPUT=''
if [[ $# -gt 0 ]]; then
    [[ $# -eq 2 && $1 == --dense-input && $2 == /* ]] || { echo 'usage: mixed_caller.sh [--dense-input /absolute/manifest.json]' >&2; exit 2; }
    DENSE_INPUT=$2
fi
RUN="$(qa_start_run 'caller: pinned images and complete uncapped production chain' mixed-caller)"
echo "Artifacts: $RUN"
trap 'code=$?; printf "%s\n" "$code" > "$RUN/gate.exitcode"; echo "Artifacts: $RUN"' EXIT
git -C "$REPO" diff --binary HEAD > "$RUN/source.diff"
(cd "$REPO"; git ls-files --others --exclude-standard -z | tar --null -T - -cf "$RUN/source.untracked.tar")
(cd "$REPO"; git ls-files --others --exclude-standard -z | while IFS= read -r -d '' path; do sha256sum "$path"; done) > "$RUN/source.untracked.sha256"
sha256sum "$RUN/source.diff" "$RUN/source.untracked.sha256" > "$RUN/source.snapshot.sha256"
printf 'snapshot: %s\nsnapshot_sha256: %s\n' "$RUN/source.snapshot.sha256" "$(sha256sum "$RUN/source.snapshot.sha256" | cut -d' ' -f1)" >> "$RUN/RUN.txt"
FREEBAYES_IMAGE='quay.io/biocontainers/freebayes:1.3.10--h3752d28_1@sha256:212b2e7182fec427e0d6956ac8e9636e87de9a19c92cb7a20326a9ce8f99a9c6'
HTSLIB_IMAGE='quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293'
for image in "$QA_SAMTOOLS_IMAGE" "$FREEBAYES_IMAGE" "$HTSLIB_IMAGE"; do
    name=$(basename "${image%%@*}" | cut -d: -f1)
    qa_in_image "$image" "$REPO" "$RUN" bash -euo pipefail -c '
        uname -m; id
        for tool in bash ps awk sed grep head cat mkdir; do command -v "$tool"; done
        case "$1" in
            samtools) command -v samtools; samtools --version;;
            freebayes) command -v freebayes; freebayes --version;;
            htslib) command -v bgzip; command -v tabix; bgzip --version; tabix --version;;
            *) exit 1;;
        esac' probe "$name" 2>&1 | tee "$RUN/preflight-$name.log"
    docker image inspect "$image" --format '{{json .}}' > "$RUN/image-$name.json"
done
if [[ -n "$DENSE_INPUT" ]]; then
    # Read only the explicitly supplied manifest; no directory search or automatic source selection.
    SOURCE_RUN=$(python3 - "$DENSE_INPUT" <<'PY'
import json, pathlib, sys
data = json.loads(pathlib.Path(sys.argv[1]).read_text())
path = pathlib.Path(data['source_run'])
if not path.is_absolute() or not (path / 'RUN.txt').is_file():
    raise SystemExit('shared dense source RUN inaccessible')
print(path)
PY
)
    cp "$DENSE_INPUT" "$RUN/dense-input.json"
    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
        -v "$REPO:$REPO:ro" -v "$SOURCE_RUN:$SOURCE_RUN:ro" -v "$RUN:$RUN" -w "$RUN" \
        localhost/quickalign-utils:0.1.0 python3 "$REPO/tests/lib/make_mixed_caller.py" "$RUN" --dense-input "$RUN/dense-input.json" \
        2>&1 | tee "$RUN/make.log"
else
    qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_mixed_caller.py" "$RUN" 2>&1 | tee "$RUN/make.log"
    qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -euo pipefail -c '
        samtools faidx assembly.fasta
        for sam in *.sam; do
            track=${sam%.sam}
            samtools sort --no-PG -o "$track.bam" "$sam"
            samtools index "$track.bam"
            samtools view -H "$track.bam" > "$track.canonical.header.sam"
            sha256sum "$track.bam" > "$track.before.sha256"
        done' 2>&1 | tee "$RUN/prepare.log"
fi
cd "$RUN"
start=$(date +%s)
"${NEXTFLOW_BIN:-nextflow}" -log "$RUN/nextflow.log" -C "$REPO/tests/nf/mixed_caller.config" \
    run "$REPO/tests/nf/mixed_caller.nf" --repo "$REPO" --inputs "$RUN/inputs.json" --outdir "$RUN/results" \
    2>&1 | tee "$RUN/nextflow.stdout.log"
printf '%s\n' "$(( $(date +%s) - start ))" > "$RUN/elapsed.seconds"
if [[ -z "$DENSE_INPUT" ]]; then
    for kind in header foreign missing; do
        set +e
        "${NEXTFLOW_BIN:-nextflow}" -log "$RUN/negative-$kind.nextflow.log" -C "$REPO/tests/nf/mixed_caller.config" \
            run "$REPO/tests/nf/mixed_caller.nf" --repo "$REPO" --inputs "$RUN/negative-$kind.json" --outdir "$RUN/negative-$kind-results" \
            > "$RUN/negative-$kind.stdout.log" 2>&1
        code=$?
        set -e
        printf '%s\n' "$code" > "$RUN/negative-$kind.exitcode"
        [[ $code -ne 0 ]] || { echo "invalid $kind BAM unexpectedly succeeded" >&2; exit 1; }
        if [[ $kind == header ]]; then
            grep -q 'canonical BAM must have exactly one expected RG ID/PL' "$RUN/negative-$kind.stdout.log"
        else
            grep -q 'retained records have foreign or missing RG tags' "$RUN/negative-$kind.stdout.log"
        fi
    done
    qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -euo pipefail -c '
        for bam in results/filtered/*/filtered.bam; do
            id=$(basename "$(dirname "$bam")")
            samtools view -H "$bam" > "results/filtered/$id/header.sam"
            samtools view -c "$bam" > "results/filtered/$id/count.txt"
            samtools view -c -f 2048 "$bam" > "results/filtered/$id/supplementary.txt"
        done
        for hash in *.before.sha256; do sha256sum -c "$hash"; done' 2>&1 | tee "$RUN/safe-input.log"
fi
qa_in_image "$HTSLIB_IMAGE" "$REPO" "$RUN" bash -euo pipefail -c '
    mkdir index-queries
    for vcf in results/products/*/*.caller/accepted.vcf.gz; do
        track=$(basename "$(dirname "$vcf")" .caller)
        tabix -H "$vcf" > "index-queries/$track.header.txt"
        tabix -l "$vcf" > "index-queries/$track.contigs.txt"
    done' 2>&1 | tee "$RUN/index-query.log"
if [[ -n "$DENSE_INPUT" ]]; then
    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
        -v "$REPO:$REPO:ro" -v "$SOURCE_RUN:$SOURCE_RUN:ro" -v "$RUN:$RUN" -w "$RUN" \
        localhost/quickalign-utils:0.1.0 python3 "$REPO/tests/integration/check_mixed_caller.py" "$RUN" \
        2>&1 | tee "$RUN/check.log"
else
    qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_mixed_caller.py" "$RUN" 2>&1 | tee "$RUN/check.log"
fi
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
