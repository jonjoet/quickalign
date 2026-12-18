# quickalign archive

These records describe earlier versions and the decisions behind the current pipeline.
For current behavior, see the [usage reference](../usage.md). [Issue #1](https://github.com/jonjoet/quickalign/issues/1)
tracks the outstanding items from the [original review](DEFERRED.md).

- [Differences from quickalign 0.1.0](differences.md)
- [Stranded coverage method and worked example](../research/2026-11-28-stranded-coverage-method.md)

## Design history

- [2026-09-24-quickalign-nextflow.md](plans/2026-09-24-quickalign-nextflow.md) holds the design ("Design (the spec)") and the user's
  settled decisions: one bundle per reference, explicit `reference` column in long format, fail-closed FASTQ,
  optional GFF (schema 2 bundle), new repo. Do not edit the plan.
- [2026-09-25-display-density.md](plans/2026-09-25-display-density.md) holds issue #2's design (display tracks, coverage,
  manifest schema 3, #1 M1/M2) and the evidence behind its thresholds. It supersedes the 2026-09-24 plan's bundle
  contract. Do not edit it either.
- [2026-10-01-window-counts.md](plans/2026-10-01-window-counts.md) holds issue #12's design: one-pass window counts
  (`WINDOW_COUNTS`, `DISPLAY_LEVEL`, `bin/qa_window_counts.py`) replace `samtools bedcov`. It supersedes the
  2026-09-25 plan's counting method and rule (placed unmapped records now count).
- [2026-10-12-mapper-and-display-skip.md](plans/2026-10-12-mapper-and-display-skip.md) holds the 0.4.0 design: minimap2 `-x sr -B4` as
  the Illumina default, `--illumina_aligner bwa-mem2`, and `--skip_display_tracks`, with the scope table of what
  was taken from PR17 (mixed-population analysis was not; it is preserved on
  `preserve/pr17-mixed-population-for-schav`). It supersedes the earlier plans' "Illumina -> BWA-MEM2".

- [2026-11-28-rnaseq-phase1-stranded-coverage.md](plans/2026-11-28-rnaseq-phase1-stranded-coverage.md) and the amendment in
  [2026-11-26-rnaseq-coverage.md](plans/2026-11-26-rnaseq-coverage.md) define stranded coverage, schema 5 and its verification gates. Preserve both plans.
- [2026-11-28-rnaseq-phase2-scaled-coverage.md](plans/2026-11-28-rnaseq-phase2-scaled-coverage.md) and its header amendments define scale
  modes, per-reference denominators, product routing and the acceptance gates. Preserve the plan.
- [2026-11-29-rnaseq-phase3-groups-and-preset.md](plans/2026-11-29-rnaseq-phase3-groups-and-preset.md) and its binding header amendments define
  groups-sheet projection, the RNA-seq preset, grouped legends and the 0.5.0 acceptance gates. Preserve the plan.
- [2026-11-29-scale-factors.md](plans/2026-11-29-scale-factors.md) defines supplied scale factors,
  GFF strand colours and the 0.5.1 acceptance gates. Preserve the plan.
