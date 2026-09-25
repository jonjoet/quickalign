#!/usr/bin/env python3
"""Write one bundle's portable config.json (before JBROWSE_TEXT_INDEX adds the text-search adapter)."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from qa_bundle import _write_json, check_inputs, config_from_inputs, levels_from_dir, load_contigs
from qa_common import run_cli


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--contigs", type=Path, required=True)
    parser.add_argument("--levels", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    inputs = json.loads(args.inputs.read_text(encoding="utf-8"))
    check_inputs(inputs)
    _write_json(args.out, config_from_inputs(inputs, load_contigs(args.contigs), levels_from_dir(args.levels, inputs)))
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
