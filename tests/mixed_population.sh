#!/usr/bin/env bash
# Real pipeline four-state, independent cache matrix, product/index and relocated Web acceptance.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
MODE=full
if [[ ${1:-} == --focused ]]; then MODE=focused; shift; fi
[[ $# == 0 ]] || { echo 'Usage: bash tests/mixed_population.sh [--focused]' >&2; exit 1; }
RUN="$(qa_start_run "mixed population: $MODE four-state/cache/render integration" mixed-population)"
echo "Artifacts: $RUN"
cd "$REPO"
git diff --binary --full-index --no-ext-diff --no-textconv HEAD > "$RUN/source.diff"
git ls-files -co --exclude-standard -z | sort -zu > "$RUN/source-files.list"
tar --null -T "$RUN/source-files.list" -cf "$RUN/source.tar"
xargs -0 sha256sum < "$RUN/source-files.list" > "$RUN/source.sha256"
printf 'snapshot: %s sha256 %s\n' "$RUN/source.sha256" "$(sha256sum "$RUN/source.sha256" | cut -d' ' -f1)" >> "$RUN/RUN.txt"
cd "$RUN"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_mixed_population.py" "$RUN/input"
cat > gate.config <<'EOF'
process.resourceLimits = [cpus: 4, memory: 12.GB, time: 4.h]
process.errorStrategy = 'finish'
process.maxRetries = 0
trace.fields = 'task_id,hash,name,status,exit,realtime,peak_rss,workdir'
trace.raw = true
EOF
BASE=(--input "$RUN/input/reads.csv" --references "$RUN/input/references.csv" --zip true --save_intermediates false
      --display_targets 40 --display_ceiling 200 --display_seed 42 --max_cpus 4 --max_memory 12.GB --max_time 4.h)
PREVIOUS=
run_state() {
    local name=$1; shift
    local dest="$RUN/$name"
    mkdir "$dest"
    cp "$RUN/RUN.txt" "$dest/RUN.txt"
    printf 'case: %s\n' "$name" >> "$dest/RUN.txt"
    # Copy publication before resume to exercise stale-file replacement, including ZIP content.
    if [[ -n $PREVIOUS && $name != publication ]]; then cp -a "$RUN/$PREVIOUS/results" "$dest/results"; fi
    local resume=()
    if [[ -n $PREVIOUS ]]; then resume=(-resume); fi # strictly adjacent invocations in this RUN only
    "$NF" -log "$dest/nextflow.log" run "$REPO/main.nf" -profile docker -c "$RUN/gate.config" \
        "${BASE[@]}" "${resume[@]}" --outdir "$dest/results" --trace_report_suffix "$name" "$@" \
        > "$dest/console.log" 2>&1 || { tail -70 "$dest/console.log"; return 1; }
    qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_mixed_population.py" state "$RUN" "$name" \
        > "$dest/check.log" 2>&1 || { cat "$dest/check.log"; return 1; }
    if [[ -n $PREVIOUS && $name != publication ]]; then
        qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_mixed_population.py" cache "$RUN" "$PREVIOUS" "$name" \
            > "$dest/cache.log" 2>&1 || { cat "$dest/cache.log"; return 1; }
    fi
    printf 'PASS\n' > "$dest/RESULTS.txt"
    PREVIOUS=$name
    echo "ok $name"
}
run_state default
run_state explicit-false --mixed_population false --skip_display_tracks false
run_state enabled --mixed_population true
run_state skip --mixed_population true --skip_display_tracks true
run_state skip-only --mixed_population false --skip_display_tracks true
run_state off --mixed_population false --skip_display_tracks false
if [[ $MODE == full ]]; then
    run_state reenabled --mixed_population true
    run_state seed --mixed_population true --display_seed 43
    run_state seed-reset --mixed_population true
    run_state targets --mixed_population true --display_targets 30,40
    run_state targets-reset --mixed_population true
    run_state ceiling --mixed_population true --display_ceiling 250
    run_state ceiling-reset --mixed_population true
    run_state fraction --mixed_population true --mixed_min_alt_fraction 0.3
    run_state fraction-reset --mixed_population true
    run_state count --mixed_population true --mixed_min_alt_count 31
    run_state count-reset --mixed_population true
    run_state depth --mixed_population true --mixed_min_depth 101
    run_state depth-reset --mixed_population true
    run_state strand --mixed_population true --mixed_min_alt_strand 1
    run_state strand-reset --mixed_population true
    run_state skip-again --mixed_population true --skip_display_tracks true
    run_state skip-seed --mixed_population true --skip_display_tracks true --display_seed 43
    run_state skip-targets --mixed_population true --skip_display_tracks true --display_seed 43 --display_targets 30,40
    run_state skip-ceiling --mixed_population true --skip_display_tracks true --display_seed 43 --display_targets 30,40 --display_ceiling 250
    run_state restored --mixed_population true
    run_state reduced --mixed_population true --input "$RUN/input/reduced.csv"
fi
run_state publication --mixed_population true --save_intermediates true
# Query the actual indexes and decode every numeric BigWig with pinned tools.
printf 'chr1\t499\t500\n' > "$RUN/query.bed"
for bundle in "$RUN/enabled/results/jbrowse/"*.jbrowse; do
    ref=$(basename "$bundle" .jbrowse)
    for product in "$bundle/mixed/"*/composition; do
        track=$(basename "$(dirname "$product")")
        dest="$RUN/index/$ref/$track"; mkdir -p "$dest"
        qa_in_image 'quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293' \
            "$REPO" "$RUN" tabix -R "$RUN/query.bed" "$product/counts.tsv.gz" > "$dest/counts.query.tsv"
        qa_in_image 'quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293' \
            "$REPO" "$RUN" tabix -R "$RUN/query.bed" "${product%composition}caller/accepted.vcf.gz" > "$dest/variants.query.vcf"
        for bw in "$product/"*.bw; do
            qa_in_image "$QA_BIGWIGTOBEDGRAPH_IMAGE" "$REPO" "$RUN" bigWigToBedGraph "$bw" "$dest/$(basename "$bw" .bw).bedgraph"
        done
    done
done
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_mixed_population.py" numeric "$RUN" > "$RUN/numeric.log"
# Every enabled group and all three tracks, plus the explicitly named skip-only state.
for state in enabled skip skip-only; do
    qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_mixed_population.py" relocate "$RUN" "$state" > "$RUN/$state/relocation.log"
    for ref in alpha beta; do
        BUNDLE="$RUN/$state/moved dir \$'\"&/$ref.jbrowse"
        qa_in_browser "$BUNDLE" "$RUN/$state/browser/$ref" --mixed > "$RUN/$state/browser-$ref.log" 2>&1 \
            || { cat "$RUN/$state/browser-$ref.log"; exit 1; }
    done
done
(cd "$REPO" && sha256sum -c "$RUN/source.sha256") > "$RUN/source-after.log"
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
