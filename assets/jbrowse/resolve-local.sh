#!/usr/bin/env bash
set -euo pipefail
shopt -u patsub_replacement 2>/dev/null || true
root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)
bundle_name=${root##*/}
sample=${bundle_name%.jbrowse}
template="$root/local.template.jbrowse"
out="$root/$sample.local.jbrowse"
tmp="$out.tmp.$$"
trap 'rm -f "$tmp"' EXIT HUP INT TERM
escaped=$root
escaped=${escaped//\\/\\\\}
escaped=${escaped//\"/\\\"}
escaped=${escaped//$'\t'/\\t}
escaped=${escaped//$'\r'/\\r}
escaped=${escaped//$'\n'/\\n}
for ((code=1; code<32; code++)); do
  printf -v character '%b' "\\$(printf '%03o' "$code")"
  printf -v replacement '\\u%04x' "$code"
  escaped=${escaped//"$character"/$replacement}
done
while IFS= read -r line || [[ -n "$line" ]]; do
  printf '%s\n' "${line//__QUICKALIGN_BUNDLE_ROOT__/$escaped}"
done < "$template" > "$tmp"
mv -f -- "$tmp" "$out"
trap - EXIT HUP INT TERM
printf '%s\n' "$out"
