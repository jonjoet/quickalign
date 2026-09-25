#!/usr/bin/env python3
"""ZIP a completed bundle: entries rooted at the bundle name, .local.jbrowse excluded, CRC-verified."""
from __future__ import annotations

import os
import sys
import zipfile
from pathlib import Path

from qa_common import ValidationError, run_cli


def zip_bundle(bundle: Path, archive: Path) -> None:
    root = bundle.resolve(strict=True)  # the staged bundle itself may be a symlink
    partial = archive.with_name(archive.name + ".partial")
    with zipfile.ZipFile(partial, "w", compression=zipfile.ZIP_DEFLATED, allowZip64=True) as output:
        for path in sorted(root.rglob("*")):
            if path.is_symlink():
                raise ValidationError(f"Bundle contains a symlink: {path.relative_to(root)}")
            if path.is_file() and not path.name.endswith(".local.jbrowse"):
                output.write(path, arcname=str(Path(bundle.name) / path.relative_to(root)))
    with zipfile.ZipFile(partial) as check:
        bad = check.testzip()
        if bad:
            raise ValidationError(f"ZIP verification failed: {bad}")
    os.replace(partial, archive)


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        raise ValidationError("usage: qa_zip_bundle.py BUNDLE_DIR ARCHIVE.zip")
    zip_bundle(Path(argv[0]), Path(argv[1]))
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
