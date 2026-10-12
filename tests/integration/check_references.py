#!/usr/bin/env python3
"""Check PREPARE_REFERENCES intermediates (published with --save_intermediates)."""
import gzip
import json
import sys
from pathlib import Path

from fixture_expectations import ANNOTATED, BWA_INDEX_FILES, ILLUMINA_REFS, REFERENCES, illumina_aligner


def main(outdir):
    root = Path(outdir) / "intermediates" / "references"
    # A BWA-MEM2 index exists only with --illumina_aligner bwa-mem2, and then only where Illumina reads go.
    needs_bwa = ILLUMINA_REFS if illumina_aligner(outdir) == "bwa-mem2" else set()
    assert sorted(p.name for p in root.iterdir()) == sorted(REFERENCES), list(root.iterdir())
    for ref, source in REFERENCES.items():
        d = root / ref
        assert (d / "assembly.fasta").read_bytes() == source.read_bytes(), ref
        contigs = json.loads((d / "contigs.json").read_text())
        fai = [line.split("\t")[:2] for line in (d / "assembly.fasta.fai").read_text().splitlines()]
        assert [[name, str(length)] for name, length in contigs] == fai, ref
        assert (d / "bwamem2").is_dir() == (ref in needs_bwa), f"{ref}: BWA index only for BWA-MEM2 Illumina alignment"
        if ref in needs_bwa:
            assert sorted(p.name for p in (d / "bwamem2").iterdir()) == BWA_INDEX_FILES, ref
        if ref not in ANNOTATED:
            assert not any(p.name.startswith("features") for p in d.iterdir()), f"{ref}: no GFF, no annotation files"
            continue
        with gzip.open(d / "features.gff3.gz", "rt") as handle:
            text = handle.read()
        assert "##FASTA" not in text
        rows = [line.split("\t") for line in text.splitlines() if line and not line.startswith("#")]
        order = {name: i for i, (name, _) in enumerate(contigs)}
        keys = [(order[r[0]], int(r[3]), int(r[4])) for r in rows]
        assert rows and keys == sorted(keys), ref
        assert (d / "features.gff3.gz.tbi").stat().st_size > 0
    print(f"check_references: OK (BWA-MEM2 indexes: {sorted(needs_bwa) or 'none'})")


if __name__ == "__main__":
    main(sys.argv[1])
