#!/usr/bin/env bash
# Frozen-source dense baseline and explicit same-head resumed mixed/skip acceptance.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
PAIRS="${EXTREME_PAIRS:-4000000}"
SOURCE=; MIXED=false; SKIP=false
while [[ $# -gt 0 ]]; do
    case $1 in
        --reuse-source-run) SOURCE=$2; shift 2 ;;
        --mixed_population) MIXED=$2; shift 2 ;;
        --skip_display_tracks) SKIP=$2; shift 2 ;;
        *) echo "Unknown extreme argument: $1" >&2; exit 1 ;;
    esac
done
[[ $MIXED =~ ^(true|false)$ && $SKIP =~ ^(true|false)$ ]] || { echo 'Flags must be true or false' >&2; exit 1; }
[[ -n $SOURCE || ( $MIXED == false && $SKIP == false ) ]] || { echo 'Mixed extreme requires --reuse-source-run from this snapshot baseline' >&2; exit 1; }
RUN="$(qa_start_run "acceptance: extreme ${PAIRS} pairs mixed=$MIXED skip=$SKIP" extreme)"
echo "Artifacts: $RUN"
cd "$REPO"
git diff --binary --full-index --no-ext-diff --no-textconv HEAD > "$RUN/source.diff"
git ls-files -co --exclude-standard -z | sort -zu > "$RUN/source-files.list"
tar --null -T "$RUN/source-files.list" -cf "$RUN/source.tar"
xargs -0 sha256sum < "$RUN/source-files.list" > "$RUN/source.sha256"
printf 'snapshot: %s sha256 %s\n' "$RUN/source.sha256" "$(sha256sum "$RUN/source.sha256" | cut -d' ' -f1)" >> "$RUN/RUN.txt"
cd "$RUN"
cat > gate.config <<'EOF'
trace.fields = 'task_id,hash,name,status,exit,realtime,peak_rss,workdir'
trace.raw = true
EOF
RESUME=(); LAUNCH=$RUN; INPUT="$RUN/input"; WORK="$RUN/work"
if [[ -n $SOURCE ]]; then
    [[ $SOURCE == /* ]] || { echo 'Source RUN must be absolute' >&2; exit 1; }
    # Only this explicitly supplied baseline is an eligible cache owner. No old wave-2 source attribution.
    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
        -v "$REPO:$REPO:ro" -v "$RUN:$RUN" -v "$SOURCE:$SOURCE:ro" \
        "${QUICKALIGN_UTILS_IMAGE:-localhost/quickalign-utils:0.1.0}" python3 "$REPO/tests/integration/check_extreme.py" reuse "$SOURCE" "$RUN" "$PAIRS" > reuse-check.log
    # Source lives outside this RUN, so mount it read-only for validation and normally for NF cache ownership below.
    LAUNCH=$SOURCE; INPUT="$SOURCE/input"; WORK="$SOURCE/work"
    SESSION=$(cat "$RUN/source-session.txt")
    SOURCE_CACHE=$(cat "$RUN/source-cache.txt")
    [[ -d "$SOURCE_CACHE/cache/$SESSION/db" && -f "$SOURCE_CACHE/history" ]] || {
        echo 'Source Nextflow cache/session missing; refusing possible dense realignment' >&2; exit 1;
    }
    RESUME=(-resume "$SESSION")
else
    qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_extreme.py" "$INPUT" --pairs "$PAIRS" | tee make_extreme.log
fi
CACHE="${NXF_CACHE_DIR:-$LAUNCH/.nextflow}"
if [[ -n $SOURCE ]]; then CACHE=$(cat "$RUN/source-cache.txt"); fi
printf '%s\n' "$CACHE" > "$RUN/cache-path.txt"
# The baseline launcher directory/cache stays in place. New trace/log/outdir belong to the new RUN.
(cd "$LAUNCH" && NXF_CACHE_DIR="$CACHE" "$NF" -log "$RUN/nextflow.log" run "$REPO/main.nf" -profile docker \
    -c "$RUN/gate.config" -work-dir "$WORK" "${RESUME[@]}" --input "$INPUT/reads.csv" --fasta "$INPUT/plasmid.fasta" \
    --outdir "$RUN/results" --trace_report_suffix extreme --mixed_population "$MIXED" --skip_display_tracks "$SKIP" \
    --max_cpus "${EXTREME_CPUS:-8}" --max_memory "${EXTREME_MEMORY:-12.GB}" --max_time 4.h) 2>&1 | tee console.log
BUNDLE="$RUN/results/jbrowse/plasmid.jbrowse"
SOURCE_MOUNT=()
if [[ -n $SOURCE ]]; then SOURCE_MOUNT=(-v "$SOURCE:$SOURCE:ro"); fi
# Explicit evidence mounts contain the source input/cache/work links under resume; source files are preserved.
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
    -v "$REPO:$REPO:ro" -v "$RUN:$RUN" "${SOURCE_MOUNT[@]}" -v "$CACHE:$CACHE:ro" \
    "${QUICKALIGN_UTILS_IMAGE:-localhost/quickalign-utils:0.1.0}" \
    python3 "$REPO/tests/integration/check_extreme.py" finish "$RUN" "$PAIRS" "$MIXED" "$SKIP" "$LAUNCH" "$CACHE" | tee check_extreme.log
qa_in_browser "$BUNDLE" "$RUN/browser" --densest --mixed --expect-full-failure | tee browser.log
(cd "$REPO" && sha256sum -c "$RUN/source.sha256") > source-after.log
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
