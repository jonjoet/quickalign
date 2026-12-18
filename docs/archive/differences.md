# Differences from quickalign 0.1.0

| Old tool | This pipeline |
|---|---|
| `quickalign build REF GFF --reads-manifest reads.tsv` (or `--illumina-*`/`--nanopore` flags) | `nextflow run main.nf -profile docker --input reads.csv --fasta REF [--gff GFF]` or `--references references.csv` |
| One reference per job; GFF required | 1..N references, one bundle each; the samplesheet assigns reads to references; GFF optional |
| `--name` (default: reference stem) | `--sample_name` (optional prefix). Without it, the bundle is named by reference id, and in single-reference mode that id is the FASTA stem. `safe_id` lowercases it, so `refA.fasta` gives `refa.jbrowse`, the same name the old default produced |
| `--threads N` split in-process | `task.cpus` (labels + `--max_cpus`), same split formula |
| `--sort-memory` | `--sort_memory` (same meaning: `samtools sort -m`, per worker) |
| `--zip` | `--zip` (ZIP_BUNDLE process; same archive rules) |
| `--keep-work`, job.json, reservation, reconcile | Nextflow `work/`, `-resume`, `pipeline_info/` reports |
| Streamlit UI, uploads/downloads | **Removed** |
| Truncated unpaired FASTQ recovered with warnings | **Fail closed**: any truncated or corrupt FASTQ fails the run (`CHECK_READS`). The manifest `warnings` list is always `[]` |
| Direct CLI read flags (`--illumina-single` …) | Samplesheet only (`.csv`/`.tsv`; the old 5-column `.tsv` still works with one reference) |
| A label slugging to `annotation` got track ID `annotation`, duplicating the annotation track (invalid bundle) | `annotation` is reserved; such a label gets `annotation-2` (label unchanged) |
| One BAM track per read group, the full data | Full BAM, display BAMs sampled below `--display_ceiling`, a coverage BigWig, and an all-read-group overlay (issue #2) |
| Bundle contract fixed (manifest schema 1) | Manifest schema 5 with raw and scaled coverage products, signed Illumina coverage and optional grouped overlays |
| Illumina reads aligned with BWA-MEM2 | minimap2 `-x sr -B4` by default (0.4.0); BWA-MEM2 with `--illumina_aligner bwa-mem2` |
