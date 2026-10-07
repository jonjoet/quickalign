#!/usr/bin/env bash
# Focused actual caller chain. Dense mode consumes polly's shared immutable input, never realigns it.
# --iupac-probe is a mandatory separate gate; the default focused run does not include it.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
DENSE_INPUT=''
SOURCE_RUN=''
IUPAC_PROBE=false
if [[ $# -gt 0 ]]; then
    if [[ $# -eq 2 && $1 == --dense-input && $2 == /* ]]; then DENSE_INPUT=$2
    elif [[ $# -eq 1 && $1 == --iupac-probe ]]; then IUPAC_PROBE=true
    else echo 'usage: mixed_caller.sh [--dense-input /absolute/manifest.json | --iupac-probe]' >&2; exit 2
    fi
fi
RUN="$(qa_start_run 'caller: pinned images and complete uncapped production chain' mixed-caller)"
echo "Artifacts: $RUN"
GATE_RUN=$RUN
trap 'code=$?; printf "%s\n" "$code" > "$GATE_RUN/gate.exitcode"; if [[ $RUN != "$GATE_RUN" ]]; then printf "%s\n" "$code" > "$RUN/gate.exitcode"; fi; echo "Artifacts: $GATE_RUN"; echo "Artifacts: $RUN"' EXIT
snapshot_source() {
    local files=(subworkflows/local/call_mixed_variants.nf modules/local/samtools/calling_input/main.nf
        modules/local/freebayes/call/main.nf modules/local/freebayes_summary/main.nf
        modules/local/htslib/called_variants/main.nf modules/local/freebayes_products/main.nf
        bin/qa_freebayes.py tests/unit/test_freebayes.py tests/mixed_caller.sh tests/nf/mixed_caller.nf
        tests/nf/mixed_caller.config tests/lib/make_mixed_caller.py tests/integration/check_mixed_caller.py)
    (cd "$REPO"; sha256sum "${files[@]}") > "$RUN/source.scoped.sha256"
    (cd "$REPO"; stat -c '%a %n' "${files[@]}") > "$RUN/source.scoped.modes"
    tar -C "$REPO" -cf "$RUN/source.scoped.tar" "${files[@]}"
    git -C "$REPO" diff --binary HEAD > "$RUN/source.diff"
    (cd "$REPO"; git ls-files --others --exclude-standard -z | tar --null -T - -cf "$RUN/source.untracked.tar")
    (cd "$REPO"; git ls-files --others --exclude-standard -z | while IFS= read -r -d '' path; do sha256sum "$path"; done) > "$RUN/source.untracked.sha256"
    (cd "$REPO"; git diff --name-only HEAD -z | while IFS= read -r -d '' path; do sha256sum "$path"; done) > "$RUN/source.changed.sha256"
    sha256sum "$RUN/source.diff" "$RUN/source.untracked.sha256" "$RUN/source.changed.sha256" "$RUN/source.scoped.sha256" "$RUN/source.scoped.modes" > "$RUN/source.snapshot.sha256"
    printf 'snapshot: %s\nsnapshot_sha256: %s\n' "$RUN/source.snapshot.sha256" "$(sha256sum "$RUN/source.snapshot.sha256" | cut -d' ' -f1)" >> "$RUN/RUN.txt"
}
snapshot_source
FREEBAYES_IMAGE='quay.io/biocontainers/freebayes:1.3.10--h3752d28_1@sha256:212b2e7182fec427e0d6956ac8e9636e87de9a19c92cb7a20326a9ce8f99a9c6'
HTSLIB_IMAGE='quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293'
for image in "$QA_SAMTOOLS_IMAGE" "$FREEBAYES_IMAGE" "$HTSLIB_IMAGE"; do
    name=$(basename "${image%%@*}" | cut -d: -f1)
    qa_in_image "$image" "$REPO" "$RUN" bash -euo pipefail -c '
        uname -m; id
        for tool in bash ps awk sed grep head cat mkdir rm; do command -v "$tool"; done
        case "$1" in
            samtools) command -v samtools; samtools --version;;
            freebayes) command -v freebayes; freebayes --version;;
            htslib) command -v bgzip; command -v tabix; bgzip --version; tabix --version;;
            *) exit 1;;
        esac' probe "$name" 2>&1 | tee "$RUN/preflight-$name.log"
    docker image inspect "$image" --format '{{json .}}' > "$RUN/image-$name.json"
done
in_utils() {
    if [[ -n "$SOURCE_RUN" ]]; then
        docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
            -v "$REPO:$REPO:ro" -v "$SOURCE_RUN:$SOURCE_RUN:ro" -v "$RUN:$RUN" -w "$RUN" \
            localhost/quickalign-utils:0.1.0 "$@"
    else qa_in_utils "$REPO" "$RUN" "$@"
    fi
}
run_nextflow() {
    "${NEXTFLOW_BIN:-nextflow}" -log "$RUN/nextflow.log" -C "$REPO/tests/nf/mixed_caller.config" \
        run "$REPO/tests/nf/mixed_caller.nf" --repo "$REPO" --inputs "$RUN/inputs.json" --outdir "$RUN/results" "$@"
}
in_samtools() {
    if [[ -n "$SOURCE_RUN" ]]; then
        docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
            -v "$REPO:$REPO:ro" -v "$SOURCE_RUN:$SOURCE_RUN:ro" -v "$RUN:$RUN" -w "$RUN" \
            "$QA_SAMTOOLS_IMAGE" "$@"
    else qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" "$@"
    fi
}
verify_chain() {
    if [[ -z "$DENSE_INPUT" ]]; then
        in_samtools bash -euo pipefail -c '
            for bam in results/filtered/*/filtered.bam; do
                id=$(basename "$(dirname "$bam")")
                samtools view --no-PG -H "$bam" > "results/filtered/$id/header.sam"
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
            if [[ -f query.bed ]]; then tabix -R query.bed "$vcf" > "index-queries/$track.region.txt"; fi
        done' 2>&1 | tee "$RUN/index-query.log"
    in_utils python3 "$REPO/tests/integration/check_mixed_caller.py" "$RUN" "$@" 2>&1 | tee "$RUN/check.log"
}
if [[ -n "$DENSE_INPUT" ]]; then
    # Manifest discovery uses only the utility image; no host Python dependency.
    MANIFEST_DIR=$(dirname "$DENSE_INPUT")
    SOURCE_RUN=$(docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
        -v "$MANIFEST_DIR:$MANIFEST_DIR:ro" -v "$RUN:$RUN" -w "$RUN" \
        localhost/quickalign-utils:0.1.0 python3 -c '
import json, pathlib, sys
path = pathlib.Path(json.loads(pathlib.Path(sys.argv[1]).read_text())["source_run"])
if not path.is_absolute() or not (path / "RUN.txt").is_file():
    raise SystemExit("shared dense source RUN inaccessible")
print(path)' "$DENSE_INPUT")
    cp "$DENSE_INPUT" "$RUN/dense-input.json"
    sha256sum "$DENSE_INPUT" > "$RUN/dense-input.manifest.sha256"
    in_utils python3 "$REPO/tests/lib/make_mixed_caller.py" "$RUN" --dense-input "$RUN/dense-input.json" 2>&1 | tee "$RUN/make.log"
    printf 'source_run: %s\nsource_manifest: %s\n' "$SOURCE_RUN" "$DENSE_INPUT" >> "$RUN/RUN.txt"
elif [[ $IUPAC_PROBE == true ]]; then
    in_utils python3 "$REPO/tests/lib/make_mixed_caller.py" "$RUN" --iupac-probe 2>&1 | tee "$RUN/make.log"
    qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -euo pipefail -c '
        for sam in probe-*/reads.sam; do
            directory=${sam%/reads.sam}
            samtools faidx "$directory/assembly.fasta"
            samtools sort --no-PG -o "$directory/reads.bam" "$directory/reads.sam"
            samtools index "$directory/reads.bam"
        done' 2>&1 | tee "$RUN/prepare.log"
else
    in_utils python3 "$REPO/tests/lib/make_mixed_caller.py" "$RUN" 2>&1 | tee "$RUN/make.log"
    qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -euo pipefail -c '
        samtools faidx assembly.fasta
        for sam in *.sam; do
            track=${sam%.sam}
            samtools sort --no-PG -o "$track.bam" "$sam"
            samtools index "$track.bam"
            samtools view --no-PG -H "$track.bam" > "$track.canonical.header.sam"
            sha256sum "$track.bam" > "$track.before.sha256"
        done' 2>&1 | tee "$RUN/prepare.log"
fi
cd "$RUN"
start=$(date +%s)
if [[ $IUPAC_PROBE == true ]]; then
    PROBE_SOURCE=$RUN
    for track in probe-r-up0 probe-r-up1 probe-a-up1 probe-n-up0 probe-n-up1; do
        RUN="$(qa_start_run "caller ambiguity: isolated $track" "mixed-caller-$track")"
        echo "Artifacts: $RUN"
        snapshot_source
        printf 'fixture_source_run: %s\n' "$PROBE_SOURCE" >> "$RUN/RUN.txt"
        cp "$PROBE_SOURCE/$track/inputs.json" "$PROBE_SOURCE/$track/probe-truth.json" "$RUN/"
        SOURCE_RUN=$PROBE_SOURCE
        cd "$RUN"
        set +e
        run_nextflow > "$RUN/nextflow.stdout.log" 2>&1
        code=$?
        set -e
        printf '%s\n' "$code" > "$RUN/probe.exitcode"
        in_utils python3 "$REPO/tests/integration/check_mixed_caller.py" "$RUN" --iupac-probe 2>&1 | tee "$RUN/probe-report.log"
        # Collection is written before assertions. These success markers require every fact.
        printf 'PASS isolated ambiguity case %s\n' "$track" > "$RUN/RESULTS.txt"
        printf '0\n' > "$RUN/gate.exitcode"
        printf '%s\t%s\n' "$track" "$RUN" >> "$PROBE_SOURCE/case-runs.tsv"
    done
    RUN=$PROBE_SOURCE
    printf 'PASS five isolated native ambiguity cases (two expected failures, three complete products)\n' > "$RUN/RESULTS.txt"
    exit 0
fi
run_nextflow 2>&1 | tee "$RUN/nextflow.stdout.log"
printf '%s\n' "$(( $(date +%s) - start ))" > "$RUN/elapsed.seconds"
verify_chain
if [[ -z "$DENSE_INPUT" ]]; then
    for kind in header foreign missing call_cap call_reorder filter_mask index_bed numeric_string boolean missing_key extra_key fraction_trailing fraction_gstring policy_cap; do
        inputs="$RUN/inputs.json"
        extra=()
        case "$kind" in
            header|foreign|missing) inputs="$RUN/negative-$kind.json";;
            call_cap|call_reorder|filter_mask|index_bed) extra=(--ext_case "$kind");;
            *) extra=(--policy_case "$kind");;
        esac
        set +e
        "${NEXTFLOW_BIN:-nextflow}" -log "$RUN/negative-$kind.nextflow.log" -C "$REPO/tests/nf/mixed_caller.config" \
            run "$REPO/tests/nf/mixed_caller.nf" --repo "$REPO" --inputs "$inputs" --outdir "$RUN/negative-$kind-results" "${extra[@]}" \
            > "$RUN/negative-$kind.stdout.log" 2>&1
        code=$?
        set -e
        printf '%s\n' "$code" > "$RUN/negative-$kind.exitcode"
        in_utils python3 "$REPO/tests/integration/check_mixed_caller.py" "$RUN" --negative "$kind" 2>&1 | tee "$RUN/negative-$kind.check.log"
    done
    printf 'PASS baseline/default and 14 negatives; strand chain pending %s\n' "$(date -Iseconds)" > "$RUN/BASELINE_RESULTS.txt"
    BASE_RUN=$RUN
    RUN="$(qa_start_run 'caller: actual strand rejection chain' mixed-caller-strand)"
    echo "Artifacts: $RUN"
    snapshot_source
    printf 'fixture_source_run: %s\n' "$BASE_RUN" >> "$RUN/RUN.txt"
    cp "$BASE_RUN"/inputs.json "$BASE_RUN"/truth.json "$BASE_RUN"/query.bed "$RUN/"
    cp "$BASE_RUN"/*.sam "$BASE_RUN"/*.before.sha256 "$RUN/"
    for bam in "$BASE_RUN"/*.bam; do ln -s "$bam" "$RUN/$(basename "$bam")"; done
    # Fixture canonical inputs live in this immutable baseline subrun, mounted read-only.
    SOURCE_RUN=$BASE_RUN
    cd "$RUN"
    start=$(date +%s)
    run_nextflow --strand 1 2>&1 | tee "$RUN/nextflow.stdout.log"
    printf '%s\n' "$(( $(date +%s) - start ))" > "$RUN/elapsed.seconds"
    # Baseline canonical BAMs are mounted read-only by in_utils; local SAM/header/hash
    # copies support the independent oracle and derivative checks in this new run.
    verify_chain --strand 1
    printf 'PASS baseline and strand acceptance; strand_artifacts: %s\n' "$RUN" > "$BASE_RUN/RESULTS.txt"
fi
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
