#!/usr/bin/env bash
# Runs the mosdepth invocations extracted from the production tasks, in the pinned image.
set -euo pipefail
commands=$1 timing=$2 bam=$3 track=$4
cd "$5"
exec 3>> "$timing"
IFS= read -r total < "$commands"
mapfile -t scans < <(tail -n +2 "$commands")
measure() {
    local round=$1 scenario=$2 command=$3 prefix elapsed rss
    local -a args
    read -ra args <<< "$command"
    prefix=${args[-2]}
    ln -sf "$bam" "$track.bam"
    ln -sf "$bam.bai" "$track.bam.bai"
    /usr/bin/time -f '%e %M' -o usage.txt "${args[@]}"
    read -r elapsed rss < usage.txt
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$round" "$scenario" "$prefix" "$elapsed" "$rss" \
        "$(stat -c %s "$prefix.per-base.bed.gz")" >&3
}
serial() {
    local n=$1 command
    measure "$n" serial "$total"
    for command in "${scans[@]}"; do
        measure "$n" serial "$command"
    done
}
if [[ $# == 7 ]]; then
    for command in "${scans[@]}"; do measure "$6" "$7" "$command"; done
else
    for n in 0 1 2 3; do
        mkdir "$n"; cd "$n"
        if (( n % 2 )); then
            serial "$n"
            measure "$n" baseline "$total"
        else
            measure "$n" baseline "$total"
            serial "$n"
        fi
        cd ..
    done
fi
