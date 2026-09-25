#!/usr/bin/env python3
"""Merge Nextflow versions.yml fragments; flatten them to tool -> version."""
from __future__ import annotations

import argparse
from pathlib import Path

from qa_common import run_cli


def parse_versions(text: str) -> dict[str, dict[str, str]]:
    merged: dict[str, dict[str, str]] = {}
    current: str | None = None
    for raw in text.splitlines():
        if not raw.strip():
            continue
        if not raw[0].isspace():
            current = raw.strip().rstrip(":").strip('"')
            merged.setdefault(current, {})
        elif current is not None:
            key, _, value = raw.strip().partition(":")
            merged[current][key.strip()] = value.strip().strip('"')
    return merged


def tool_versions(merged: dict[str, dict[str, str]]) -> dict[str, str]:
    seen: dict[str, set[str]] = {}
    for tools in merged.values():
        for tool, version in tools.items():
            seen.setdefault(tool, set()).add(version)
    return {tool: ", ".join(sorted(versions)) for tool, versions in sorted(seen.items())}


def render(merged: dict[str, dict[str, str]]) -> str:
    lines = []
    for process in sorted(merged):
        lines.append(f'"{process}":')
        lines.extend(f"    {tool}: {version}" for tool, version in sorted(merged[process].items()))
    return "\n".join(lines) + "\n"


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workflow-version", required=True)
    parser.add_argument("--nextflow-version", required=True)
    parser.add_argument("inputs", type=Path, nargs="+")
    args = parser.parse_args(argv)
    merged: dict[str, dict[str, str]] = {}
    for path in args.inputs:
        for process, tools in parse_versions(path.read_text(encoding="utf-8")).items():
            merged.setdefault(process, {}).update(tools)
    merged["Workflow"] = {"quickalign": args.workflow_version, "Nextflow": args.nextflow_version}
    args.out.write_text(render(merged), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
