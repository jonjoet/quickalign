#!/usr/bin/env bash
# Run the pytest suite inside the utility image as the caller (no host installs).
# Output, pytest's tmp_path trees and the log are kept in a RUN.txt directory.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$REPO/tests/lib/common.sh"
targets=(tests/unit)
[[ $# -gt 0 ]] && targets=("$@")
RUN="$(qa_start_run "unit: pytest ${targets[*]}" unit)"
echo "Artifacts: $RUN"
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
    -v "$REPO:/work" -v "$RUN:$RUN" -w /work "${QUICKALIGN_UTILS_IMAGE:-localhost/quickalign-utils:0.1.0}" \
    python3 -m pytest -q -p no:cacheprovider --basetemp "$RUN/pytest" "${targets[@]}" 2>&1 | tee "$RUN/pytest.log"
