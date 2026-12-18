#!/usr/bin/env bash
# Produce the shared dense BAM once, keeping wrapper and baseline provenance separate.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
source "$REPO/tests/lib/common.sh"
fail() { echo "mixed_dense_source: $*" >&2; exit 1; }
BASE_REPO= EXPECTED_COMMIT=
while (($#)); do
    case "$1" in
        --base-repo)
            [[ $# -ge 2 && -z "$BASE_REPO" ]] || fail '--base-repo requires one value, once'
            BASE_REPO=$2; shift 2 ;;
        --expected-commit)
            [[ $# -ge 2 && -z "$EXPECTED_COMMIT" ]] || fail '--expected-commit requires one value, once'
            EXPECTED_COMMIT=$2; shift 2 ;;
        *) fail "unknown argument: $1" ;;
    esac
done
[[ -n "$BASE_REPO" && "$EXPECTED_COMMIT" =~ ^[0-9a-f]{40}$ ]] ||
    fail 'usage: bash tests/mixed_dense_source.sh --base-repo PATH --expected-commit FULL_SHA'
BASE_REPO="$(cd "$BASE_REPO" && pwd -P)"
[[ "$(git -C "$BASE_REPO" rev-parse --show-toplevel)" == "$BASE_REPO" ]] || fail 'base must be a checkout root'
[[ "$BASE_REPO" != "$REPO" ]] || fail 'base must be a separate checkout'

# Refuse fixture/resource/image overrides rather than silently running a different gate.
[[ "${EXTREME_PAIRS:-4000000}" == 4000000 && "${EXTREME_CPUS:-8}" == 8 &&
   "${EXTREME_MEMORY:-12.GB}" == 12.GB ]] || fail 'requires default 4000000 pairs, 8 CPUs and 12.GB'
[[ "${QUICKALIGN_UTILS_IMAGE:-localhost/quickalign-utils:0.1.0}" == localhost/quickalign-utils:0.1.0 &&
   "${QUICKALIGN_BROWSER_IMAGE:-localhost/quickalign-browser-test:4.3.0}" == localhost/quickalign-browser-test:4.3.0 ]] ||
    fail 'requires the established utility and browser images'
QUICKALIGN_RUN_BASE="$(realpath -m -- "${QUICKALIGN_RUN_BASE:-$HOME/quickalign-runs}")"
export QUICKALIGN_RUN_BASE
[[ "$QUICKALIGN_RUN_BASE" != / ]] || fail 'choose a dedicated evidence directory'
case "$QUICKALIGN_RUN_BASE/" in
    "$BASE_REPO/"*|"$REPO/"*) fail 'evidence must be outside both checkouts' ;;
esac
RUN="$(qa_start_run 'shared dense source: baseline extreme, 4000000 pairs' mixed-dense-source)"
[[ "$(realpath -- "$RUN")" == "$QUICKALIGN_RUN_BASE/"* ]] || fail 'run directory escaped QUICKALIGN_RUN_BASE'
finish() {
    local status=$?
    printf '%s\n' "$status" > "$RUN/exit-code.txt"
    echo "Artifacts: $RUN"
}
trap finish EXIT
exec > >(tee "$RUN/wrapper.log") 2>&1
printf 'wrapper_repo: %s\nsource_repo: %s\nexpected_source_commit: %s\n' \
    "$REPO" "$BASE_REPO" "$EXPECTED_COMMIT" >> "$RUN/RUN.txt"

# Capture staged + unstaged changes against HEAD and every untracked file before gates.
# The saved payloads and hashes allow exact equivalence to a later clean commit.
snapshot() {
    local destination=$1
    mkdir -p "$destination"
    git -C "$REPO" rev-parse HEAD > "$destination/HEAD"
    git -C "$REPO" status --porcelain=v1 --untracked-files=all > "$destination/status.txt"
    git -C "$REPO" diff --binary HEAD > "$destination/tracked.diff"
    git -C "$REPO" ls-files --others --exclude-standard -z > "$destination/untracked.paths"
    tar -C "$REPO" --null -T "$destination/untracked.paths" -cf "$destination/untracked.tar"
    (cd "$destination" && sha256sum HEAD status.txt tracked.diff untracked.paths untracked.tar) > "$destination/SHA256SUMS"
}
snapshot "$RUN/snapshot-before"
printf 'snapshot: %s\nsnapshot_sha256: %s\n' "$RUN/snapshot-before" \
    "$(sha256sum "$RUN/snapshot-before/SHA256SUMS" | cut -d ' ' -f 1)" >> "$RUN/RUN.txt"
cp "$REPO/tests/mixed_dense_source.sh" "$RUN/wrapper-source.sh"

check_source() {
    [[ "$(git -C "$BASE_REPO" rev-parse HEAD)" == "$EXPECTED_COMMIT" ]] || fail 'source HEAD does not match expected commit'
    [[ -z "$(git -C "$BASE_REPO" status --porcelain=v1 --untracked-files=all)" ]] || fail 'source checkout is dirty'
    git -C "$BASE_REPO" ls-files --error-unmatch tests/extreme.sh >/dev/null
    git -C "$BASE_REPO" show "$EXPECTED_COMMIT:tests/extreme.sh" | cmp - "$BASE_REPO/tests/extreme.sh"
}
check_source
git -C "$BASE_REPO" status --porcelain=v1 --untracked-files=all > "$RUN/source-status-before.txt"
sha256sum "$BASE_REPO/tests/extreme.sh" > "$RUN/source-script.sha256"
cp "$BASE_REPO/tests/extreme.sh" "$RUN/baseline-extreme.sh"
docker image inspect localhost/quickalign-utils:0.1.0 localhost/quickalign-browser-test:4.3.0 > "$RUN/images.json"
{ date -Iseconds; free -b; df -B1 "$RUN"; } > "$RUN/resources-before.txt"
mkdir "$RUN/source"
printf 'env -u EXTREME_PAIRS -u EXTREME_CPUS -u EXTREME_MEMORY QUICKALIGN_RUN_BASE=%q bash %q\n' \
    "$RUN/source" "$BASE_REPO/tests/extreme.sh" > "$RUN/source-command.txt"
START_SECONDS=$SECONDS
set +e
(
    cd "$RUN"
    env -u EXTREME_PAIRS -u EXTREME_CPUS -u EXTREME_MEMORY \
        QUICKALIGN_RUN_BASE="$RUN/source" bash "$BASE_REPO/tests/extreme.sh"
) 2>&1 | tee "$RUN/source.log"
SOURCE_EXIT=${PIPESTATUS[0]}
set -e
printf '%s\n' "$SOURCE_EXIT" > "$RUN/source-exit-code.txt"
printf '%s\n' "$((SECONDS - START_SECONDS))" > "$RUN/source-elapsed-seconds.txt"
{ date -Iseconds; free -b; df -B1 "$RUN"; } > "$RUN/resources-after.txt"
git -C "$BASE_REPO" status --porcelain=v1 --untracked-files=all > "$RUN/source-status-after.txt"
check_source
snapshot "$RUN/snapshot-after"
cmp "$RUN/snapshot-before/SHA256SUMS" "$RUN/snapshot-after/SHA256SUMS" || fail 'wrapper checkout changed during gate'
shopt -s nullglob
SOURCE_RUNS=("$RUN"/source/*/RUN.txt)
[[ ${#SOURCE_RUNS[@]} == 1 ]] || fail 'expected exactly one baseline producer RUN'
SOURCE_RUN="${SOURCE_RUNS[0]%/RUN.txt}"
printf 'source_run: %s\n' "$SOURCE_RUN" >> "$RUN/RUN.txt"
printf '%s\n' "$SOURCE_RUN" > "$RUN/source-run.txt"
echo "Source artifacts: $SOURCE_RUN"
[[ "$SOURCE_EXIT" == 0 ]] || fail "baseline extreme failed (exit $SOURCE_EXIT); no retry or manifest"
[[ -f "$SOURCE_RUN/RESULTS.txt" ]] || fail 'baseline PASS record missing'

# Run validation/hash collection in the utility container, importing the baseline
# validator. Paths are evidence-only; nothing is added to the portable bundle.
cat > "$RUN/write_manifest.py" <<'PY'
import hashlib
import json
import re
import sys
from pathlib import Path

base, run, source, commit = sys.argv[1:]
run, source = Path(run), Path(source)
sys.path.insert(0, str(Path(base) / "bin"))
from qa_bundle import validate_bundle

def require(condition, message):
    if not condition:
        raise ValueError(message)

require(re.fullmatch(r"commit:\s+" + commit + r"\s+dirty: no",
                     (source / "RUN.txt").read_text().splitlines()[0]), "wrong baseline RUN identity")
require((source / "RESULTS.txt").read_text().startswith("PASS "), "baseline did not pass")
require("4000000 pairs" in (source / "RUN.txt").read_text(), "wrong fixture size")
bundles = list((source / "results" / "jbrowse").glob("*.jbrowse"))
require(len(bundles) == 1, "expected exactly one source bundle")
bundle = bundles[0]
manifest = validate_bundle(bundle)
(group,) = manifest["read_groups"]
inventory = {item["path"]: item for item in manifest["files"]}

def select(paths, suffix):
    matches = [p for p in paths if p.endswith(suffix) and not p.startswith("alignments/display/")]
    require(len(matches) == 1, f"expected one canonical {suffix} file")
    return matches[0]

def record(relative):
    path = bundle / relative
    require(not path.is_symlink() and path.is_file(), f"not a regular file: {path}")
    path = path.resolve(strict=True)
    require(path.is_relative_to(bundle.resolve()), "file escaped bundle")
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    size = path.stat().st_size
    require(size == inventory[relative]["size"] and digest == inventory[relative]["sha256"],
            f"bundle inventory mismatch: {relative}")
    return {"path": str(path), "size": size, "sha256": digest}

exchange = {
    "schema": "quickalign-dense-input", "schema_version": 1,
    "source_commit": commit, "source_run": str(source),
    "reference_id": manifest["reference"]["id"], "track_id": group["track_id"],
    "technology": group["technology"], "layout": group["layout"],
    "bam": record(select(group["files"], ".bam")),
    "bai": record(select(group["files"], ".bam.bai")),
    "fasta": record(select(manifest["reference"]["files"], ".fasta")),
    "fai": record(select(manifest["reference"]["files"], ".fasta.fai")),
}
(run / "dense-input.json").write_text(json.dumps(exchange, indent=2, sort_keys=True) + "\n")
print(json.dumps(exchange, indent=2, sort_keys=True))
PY
qa_in_utils "$BASE_REPO" "$RUN" python3 "$RUN/write_manifest.py" \
    "$BASE_REPO" "$RUN" "$SOURCE_RUN" "$EXPECTED_COMMIT" | tee "$RUN/manifest-validation.log"
check_source
sha256sum "$RUN/dense-input.json" > "$RUN/dense-input.sha256"
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Dense input: $RUN/dense-input.json"
