#!/usr/bin/env bash
# Source me. Shared helpers for quickalign test scripts.

# qa_start_run PURPOSE SLUG -> prints a new preserved run directory whose RUN.txt
# is written before anything else happens in it.
qa_start_run() {
    local purpose=$1 slug=$2 repo base dir dirty=no
    repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
    base="${QUICKALIGN_RUN_BASE:-$HOME/qbk-code/tmp/quickalign}"
    dir="$base/$(date -u +%Y%m%dT%H%M%SZ)-${slug}-$$"
    mkdir -p "$dir"
    [[ -n "$(git -C "$repo" status --porcelain 2>/dev/null)" ]] && dirty=yes
    printf 'commit:  %s   dirty: %s\nstarted: %s\npurpose: %s\n' \
        "$(git -C "$repo" rev-parse HEAD 2>/dev/null || echo none)" "$dirty" \
        "$(date -Iseconds)" "$purpose" > "$dir/RUN.txt"
    printf '%s\n' "$dir"
}

# qa_in_image IMAGE REPO RUN CMD... -> run CMD in IMAGE as the caller, with REPO
# (read-only) and RUN mounted at their host paths so absolute paths line up.
qa_in_image() {
    local image=$1 repo=$2 run=$3
    shift 3
    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
        -v "$repo:$repo:ro" -v "$run:$run" -w "$run" "$image" "$@"
}

# qa_in_utils REPO RUN CMD... -> the Python-only utility image (check scripts).
qa_in_utils() { qa_in_image "${QUICKALIGN_UTILS_IMAGE:-localhost/quickalign-utils:0.1.0}" "$@"; }

# Pinned single-tool image used by test scripts that need samtools output.
QA_SAMTOOLS_IMAGE='quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'
QA_BIGWIGTOBEDGRAPH_IMAGE='quay.io/biocontainers/ucsc-bigwigtobedgraph:482--h0b57e2e_0@sha256:e9f8df6c78f78f2958175fff4368bdce34fc42de7ba0977c1eb41ab31e9c4464'

# qa_in_browser BUNDLE ARTIFACTS [render_bundle.mjs flags] -> render BUNDLE in pinned JBrowse Web 4.3.0
# (localhost/quickalign-browser-test:4.3.0; build it from containers/quickalign-browser-test).
qa_in_browser() {
    local bundle=$1 artifacts=$2 repo
    shift 2
    repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
    mkdir -p "$artifacts"
    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp \
        -v "$repo:$repo:ro" -v "$bundle:/bundle:ro" -v "$artifacts:/artifacts" -w "$repo/tests/browser" \
        "${QUICKALIGN_BROWSER_IMAGE:-localhost/quickalign-browser-test:4.3.0}" \
        node render_bundle.mjs --bundle /bundle --artifacts /artifacts "$@"
}
