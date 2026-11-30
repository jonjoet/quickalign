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

# qa_snapshot_source RUN -> record exactly which source RUN tests, beyond RUN.txt's commit and dirty flag:
# source.diff (against HEAD), source.tar (every tracked and untracked file) and source.sha256, whose own hash
# is appended to RUN.txt. qa_check_source RUN then fails if a file was added, removed or changed while the run
# was going.
# Every tracked and untracked (not ignored) file that exists in the checkout, NUL-separated and sorted.
qa_source_files() {
    git -C "$1" ls-files -co --exclude-standard -z | while IFS= read -r -d '' file; do
        if [[ -e "$1/$file" ]]; then printf '%s\0' "$file"; fi
    done | sort -zu
}

qa_snapshot_source() {
    local run=$1 repo
    repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
    (
        cd "$repo"
        git diff --binary --full-index --no-ext-diff --no-textconv HEAD > "$run/source.diff"
        qa_source_files "$repo" > "$run/source-files.list"
        tar --null -T "$run/source-files.list" -cf "$run/source.tar"
        xargs -0 sha256sum < "$run/source-files.list" > "$run/source.sha256"
    )
    printf 'snapshot: %s sha256 %s\n' "$run/source.sha256" "$(sha256sum "$run/source.sha256" | cut -d' ' -f1)" >> "$run/RUN.txt"
}

qa_check_source() {
    local run=$1 repo
    repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
    # The same file set (nothing added or removed) with the same contents.
    { qa_source_files "$repo" | cmp - "$run/source-files.list" && (cd "$repo" && sha256sum --quiet -c "$run/source.sha256"); } \
        > "$run/source-after.log" 2>&1 \
        || { echo "quickalign tests: the checkout changed during this run (see $run/source-after.log)" >&2; return 1; }
}

# qa_drop_large RUN -> after every check passed, delete RUN's files over 5 MiB (synthetic reads and what was made
# from them) and list them in dropped-large-files.tsv. QA_KEEP_LARGE=1 keeps them. Only for the extreme and
# benchmark runs, which can recreate them.
qa_drop_large() {
    [[ "${QA_KEEP_LARGE:-}" != 1 ]] || return 0
    printf 'note:    files over 5 MiB deleted after the run passed (dropped-large-files.tsv)\n' >> "$1/RUN.txt"
    find "$1" -xdev -type f -size +5M ! -name geometry.tsv.gz ! -name source.tar \
        -fprintf "$1/dropped-large-files.tsv" '%s\t%P\n' -delete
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
