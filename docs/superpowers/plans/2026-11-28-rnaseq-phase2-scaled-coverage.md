<!--
Approved phase 2 plan (revision r2), copied verbatim from the planner's run directory below.
Planner: Focused Astra Planner (gpt-6.2-astra). Plan review: Opus reviewer (claude-opus-5-5), r1 "approve with changes",
r2 "approve, with four small text changes". Planned against a7d18a1 on feature/rnaseq-coverage.
Source: ~/qbk-code/tmp/quickalign/20261128-205533-phase2-plan-1502826/plan-phase2-scaled-coverage.md
Reviews: ~/qbk-code/tmp/quickalign/20261128-205533-phase2-plan-1502826/review-opus/review-r{1,2}.md

Binding amendments from review r2 (coordinator: take all of them; they override the plan text where they differ):
- R1 (step 4): for the `reads.csv` run read scores with the pinned `bigWigToBedGraph` (expected scores 0 and 500000 fit
  its six digits). `strand_bigwig.py` stays one-contig: it asserts `chrom == 0` and rejects the refA/refC BigWigs.
- R2 (step 4): keep the phase 1 runs and their checks, updating only converter names/tags and the extended fixture. Run
  the scaled chain from its own launch directory with no `-resume` on its first run. Run the add/add aligner,
  `plus`/`minus` and `reads.csv` runs from other launch directories or after it.
- R3 (step 3): group scaler versions per track with a size equal to its scaled products, and join them only when scaling
  is on. Otherwise use an empty list. They enter the bundle's staged versions and the run-wide collation.
- R4 (step 4): put the `plus` and `minus` groups in a separate two-group samplesheet and one add/add run.
- Unit tamper cases: `coverage_scaling` missing when scaling is on, and present when it is off.
- Copy the chimeric/unmapped ONT read construction into `tests/lib/make_stranded_coverage.py`; do not cite tmp/ paths
  from code or tests.
-->

# Phase 2 implementation plan r2 — scaled coverage

Add `--scaled_coverage off|add|replace` for both technologies and every selected coverage form.  
Use the existing flagstat to count qualifying mapped read records per reference and read group. Scale each integer bedGraph independently before BigWig conversion.  
Extend schema 5 in place. Groups, `--rnaseq`, external normalization, spliced alignment, gene/BED tracks, serving, upstream mosdepth and the release bump are outside this phase.  
Verified on `feature/rnaseq-coverage` at `a7d18a1858f2fc66de79ac6b5da20890f22f892c`.

## 1. Evidence and decisions

### Verified facts

Evidence paths are relative to `/home/qbk/qbk-code/tmp/quickalign/20261128-205533-phase2-plan-1502826/`. Each cited probe has a matching `RUN.txt`.

- All eight fixture BAM checks matched `samtools view -c -F 3844`, covering minimap2 single, paired, interleaved and Nanopore, and BWA-MEM2 Illumina. No BAM had duplicate or QC-fail flags. Paired, single, empty and QC-fail examples of the pinned `primary mapped` line are `10 + 0`, `3 + 0`, `0 + 0` and `2 + 2` respectively. See `scratch/pipeline/` and the complete reports and ambiguity fixture in `scratch/flagstat/`.
- The review’s ONT fixture has 4 records, 3 primary, 3 mapped and 2 primary mapped. The supplementary alignment starts at `plasmid:4001` and contributes depth 1 there. See `review-opus/chimera/`.
- UCSC 482 reproduced the binary64-to-binary32 cast for all 3,015 tested scores. The revised `repr` stream processed 10 million gzip rows in 15.16 s on one core, at 660,000 rows/s and 11.7 MiB peak RSS. See `review-opus/cast/`, `review-opus/bound/` and `scratch/streaming-r2/`.
- With track ID `plus`, a work-root output truncated the staged merge input and all toy tasks still succeeded. Staging inputs under `input/` preserved scores, and all ten retained tasks were cached on the tested add-to-replace transition. See `review-opus/nf/unstaged/` and `review-opus/nf/staged/`.
- JBrowse Web 4.3.0 rendered fractional signed scores and scientific notation. A plain quantitative track showed the full unit in its title and a numeric hover score. See `scratch/browser/stranded.json` and `scratch/browser/single-artifacts/single.json`.

### Inferences and choices

| Choice | Reason |
|---|---|
| Read flagstat in each scaler task | A second BAM scan is unnecessary on these FASTQ routes. `mapped` includes supplementary records. Duplicate marginals can leave the qualifying count ambiguous. |
| One task per physical bedGraph | A whole-track task would rescale the total when the strand selection changes. At the measured rate, 3.1 billion one-base rows project to 1.31 worker-hours per stream, 3.92 for three, before UCSC sorting and conversion. |
| Write the Python quotient with `repr` | This round-trips binary64 through the pinned converter and gives a directly testable storage contract. Scaling a raw BigWig would already have rounded the input depth. |
| Use existing display types | The scaled title supplies the unit. Adding it to every series lengthens legends, and a one-series multiline display changes the individual unstranded plot. |

## 2. Files, tracks and defaults

`U` and `S` denote raw unstranded and mirrored tracks. `u` and `s` denote their scaled counterparts (new). `t` denotes the allocated track ID.

| Form | Key in `coverage` and `coverage_overlay_track_ids` | Path below `coverage/` | Track ID / overlay ID |
|---|---|---|---|
| U | `unstranded` | `<t>.bw` | `<t>:coverage` / `overlay:coverage` |
| S | `stranded` | `{plus,minus}/<t>.bw` | `<t>:coverage-stranded` / `overlay:coverage-stranded` |
| u (new) | `unstranded_scaled` | `scaled/<t>.bw` | `<t>:coverage-scaled` / `overlay:coverage-scaled` |
| s (new) | `stranded_scaled` | `scaled/{plus,minus}/<t>.bw` | `<t>:coverage-stranded-scaled` / `overlay:coverage-stranded-scaled` |

| Strand mode | Scale mode | Illumina | Nanopore | Mixed or Illumina-only overlays (default bold) | Nanopore-only overlays |
|---|---|---|---|---|---|
| off | off | U | U | **U** | **U** |
| off | add | U,u | U,u | **U**,u | **U**,u |
| off | replace | u | u | **u** | **u** |
| add | off | U,S | U | **U**,S | **U** |
| add | add | U,S,u,s | U,u | **U**,S,u,s | **U**,u |
| add | replace | u,s | u | **u**,s | **u** |
| replace | off | S | U | **S** | **U** |
| replace | add | S,s | U,u | **S**,s | **U**,u |
| replace | replace | s | u | **s** | **u** |

Both allocators (`trackIds` and `qa_common.track_ids`) reserve `overlay` and sanitize colons. Product directories keep dotted IDs such as `rep.plus` distinct from signs and units.

## 3. Ordered implementation commits

### 1. Implement the scaler

Add stdlib `bin/qa_scale_coverage.py` (new). Put the shared denominator parser here so parser edits leave `MERGE_STRAND_DEPTH`’s staged sources alone. Parse exactly one anchored `primary mapped (...)` and `primary duplicates` line, each with unsigned QC-passed and QC-failed columns.

| Input or error | Result |
|---|---|
| Scaling off | Skip the new parser. Preserve the legacy mapping-summary counts. |
| QC-passed `primary duplicates` > 0 | Fail closed with `ValidationError`, the track and the count. |
| Missing, malformed or repeated required line | `ValidationError` and exit 1. |
| QC-passed `primary duplicates` = 0 | `N` is the QC-passed `primary mapped` column. Nonzero QC-failed counts are allowed and excluded. |
| `N=0` or integer depth is zero | Write canonical `0`. At `N=0` every selected scaled track is all zero, including supplementary-only depth. |
| Otherwise | Write `repr(depth * 1000000 / N)`, preserving interval coordinates and the minus sign. |
| Invalid depth row or unreadable/truncated gzip | Exit 1 without publishing partial output. |

Stream gzip/BGZF input to level-1 gzip output. Share a gzip writer with `mtime=0` in `bin/qa_common.py` for the scaler and both merge outputs, retaining the merge’s existing compression level and integer arithmetic.

**Check** — `bash tests/unit/run_unit.sh`. Cover the table, signed fractions, small and large scores, empty input and timestamp bytes in new `tests/unit/test_scale_coverage.py` and existing `tests/unit/test_strand_depth.py`.

### 2. Extend the schema-5 contract

Use one ordered form list (`U,S,u,s`) in `CoverageProducts` and one `series(track, form)` helper (new) for all-samples overlays and individual signed tracks. Inside the helper, a signed form expands to two Illumina series or one explicitly unstranded Nanopore series at the same unit. Preserve samplesheet order and the phase 1 raw track JSON in every mode.

Give scaled individual unstranded tracks the existing `QuantitativeTrack` display. Include `depth per million mapped reads` in every scaled title, including overlay titles. Keep series names and the linear mirrored display used by phase 1.

| Source | Canonical manifest destination |
|---|---|
| Validated option | Required `run.scaled_coverage` (new) in schema 5. Missing or invalid values fail validation. |
| Flagstat on a scaled group | Set `BundleTrack.n` (new) in `qa_build_bundle.build` alongside `mapped` and `total`. Rebuild it in `tracks_from_manifest`. Keep `CoverageProducts` independent of measured counts for `_check_run` and `JBROWSE_CONFIG`. |
| `BundleTrack.n` | New read-group sibling `coverage_scaling`, present exactly when scaling is active. Its four keys are `n` (strict nonnegative integer), `factor` (`1000000 / n` or `null` at zero), `unit` (`depth per million mapped reads`) and `method`. |
| `method` | State that `N` counts primary mapped QC-passing nonduplicate **read records** in this reference’s BAM for this read group (exclude `3844`). A pair with both ends qualifying contributes two. Depth excludes `1796` and can include supplementaries. |
| `method`, continued | One denominator serves all signs and the total. The recorded factor is informational, and zero qualifying records produce zero scaled depth. Include “This scaling does not correct for rRNA or other composition effects.” |

Use this exact precision text for scaled scores in the manifest and README.

> Each stored score is depth x 10^6 / N, rounded to binary64 and then to the binary32 BigWig stores. For N < 2^29 reads this is the binary32 nearest the exact quotient. Scaled plus, minus and unstranded scores are rounded independently, so plus + |minus| matches unstranded only to binary32 precision.

Split `BIGWIG_PRECISION` out of `COVERAGE_SEMANTICS` so the latter contains only the current mosdepth counting description, including overlap, supplementary and deletion behavior. Every selected form records `tool` as `mosdepth` and `flag_filter` as `1796`. Use the following text in each form’s `semantics` and emit the applicable statements once in the generated bundle README, labeling raw and scaled precision separately.

| Form | Counting and precision text | Additional record fields |
|---|---|---|
| U | Counting-only `COVERAGE_SEMANTICS` + `BIGWIG_PRECISION` | `track_id`, `file` |
| S | Counting-only `COVERAGE_SEMANTICS` + `BIGWIG_PRECISION` + `STRANDED_DEPTH_EQUALITY` | `track_id`, `plus_file`, `minus_file`, `strand_method`, `strand_recipe` |
| u | Counting-only `COVERAGE_SEMANTICS` + exact scaled text above | As U |
| s | Counting-only `COVERAGE_SEMANTICS` + integer-seam sentence of `STRANDED_DEPTH_EQUALITY` + exact scaled text above | As S |

In `tracks_from_manifest` take `strand_method` from `stranded_scaled` when `stranded` is absent. In `validate_bundle` rederive `n` from the contained, inventoried `alignments/<t>.flagstat.txt`, require `type(n) is int`, and compare the canonical scaling record, including the recomputed factor. Preserve exact inventory, config reconstruction and localized-template checks.

**Check** — `bash tests/unit/run_unit.sh tests/unit/test_build_bundle.py`. Pin the matrix, off config and paths, raw track JSON in mixed modes, scaled-only manifest/README semantics, and rejection of missing run option, inconsistent recipes, wrong products, and coordinated `n`/`factor` edits against the shipped report.

### 3. Route and publish each product

Add `--scaled_coverage off|add|replace` (new, default `off`) in `nextflow.config` and `tests/nf/nextflow.config`. Extend `strandedCoveragePolicy()` using `coverageEnum` and update the exact policy-map assertion in `tests/integration/check_functions.py`. The option only routes products and enters `inputs.run`.

In `subworkflows/local/display_tracks.nf`, attach the FAI by reference as today and strictly join total depth, track flagstat and the resulting track context one-to-one by `tmeta`. On the eligible branch call `STRAND_DEPTH` with its current inputs, then strictly join its paired depth output to that branch’s single track tuple. Only then `flatMap` each track to selected streams carrying FAI and flagstat.

Add `SCALE_COVERAGE` (new, `modules/local/scale_coverage/main.nf`, `process_single`, `localhost/quickalign-utils:0.1.0`). Specify `path(bedgraph, stageAs: 'input/*')` and `path(flagstat, stageAs: 'input/*')` and write `<t>.bedgraph.gz` in the work root. Stage `qa_scale_coverage.py` and `qa_common.py` under `scripts/` as cache inputs.

Consolidate all conversions in `UCSC_BEDGRAPHTOBIGWIG`, retaining its commands, zero-fill and output basename. For scaler and converter carry `val(product)` (new) outside `val(meta)`. Its value is the subdirectory below `coverage/`, one of `''`, `plus`, `minus`, `scaled`, `scaled/plus` or `scaled/minus`.

Raw total keeps the `meta.id` tag, and other tags are `<meta.id>:<product>`.

Join products and versions on `by: [0,1]` (track, product), with `failOnMismatch: true` and `failOnDuplicate: true`. Use `groupKey` sized per track, check the exact product set, order it deterministically, and strictly join grouped products back to the expected tracks. Carry method/versions with their track through `subworkflows/local/build_bundles.nf` and stage each product under `inputs/coverage/` in `modules/local/jbrowse_bundle/main.nf`, retaining per-reference completion and run-wide version collation.

In `conf/modules.config` use one product-aware publish selector for scaler and converter, with `overwrite: true`. Under `--save_intermediates true` publish `intermediates/display/<reference>/<product>/<t>.bw` and the scaler’s `<t>.bedgraph.gz` alongside its scaled BigWig. Exclude `versions.yml` and keep the root path for the empty product key.

**Check** — `bash tests/lint.sh && bash tests/functions.sh && bash tests/negatives.sh`. Exercise standalone scaling, valid CLI/quoted YAML, invalid/bare/non-string values and stable meta keys. Fix the `tag_collision` assertion with `LC_ALL=C sort`.

### 4. Verify publication and cache transitions

Extend `tests/stranded_coverage.sh`. Run real `add/add` Illumina groups named `plus` and `minus` using the existing asymmetric single-end reads. At plasmid base 430 assert raw scores `2` and `-1` and both expected scaled scores (`N=3`) for each group, catching input truncation even when the converter successfully fills the missing strand with zeros.

Extend `tests/lib/make_stranded_coverage.py` with the chimeric and unmapped ONT reads from `review-opus/chimera/mk.py`. On the real pipeline BAM assert total/primary/mapped/primary-mapped = `4/3/3/2`, `n=2`, and raw/scaled depth `1/500000` at the supplementary block. Compare manifest `n` with `samtools view -c -F 3844` in `add/add` for both Illumina aligners and Nanopore.

Run `tests/fixtures/reads.csv` with `tests/fixtures/references.csv` under scaling to check two denominators for `interleaved-reads` assigned to `refA` and `refC`, including all-zero readback and a null factor on `refC`.

In `add/add` use the split-BAM-checked raw BigWig of each role as its oracle (fixture depths are exactly representable). Decode primary scores via `tests/integration/strand_bigwig.py` and compare every scaled interval to `struct.unpack('<f', struct.pack('<f', depth * 1000000 / n))[0]`, or zero at `n=0`.

For the other states compare scaled file bytes with `add/add` at the same direction. On reversal check that plus equals the negated forward minus and minus equals the negated forward plus, including the overwritten intermediates.

Use one `-resume` chain in `tests/integration/check_rerun.py` to assert exact `(stage, tag)`, status and absent products. Order below is `(stranded_coverage, scaled_coverage)` at `forward` until the last row. A newly executed scaled form includes its scaler and conversion.

| Transition | Newly executed coverage work | Requested coverage reused from cache |
|---|---|---|
| cold → off/off | Total depth and U | None |
| off/off → off/add | u | U |
| off/add → off/replace | None | u |
| off/replace → add/off | Illumina strand passes, merge, S | U |
| add/off → add/add | s | U, S, u, strand seam |
| add/add → replace/replace | None | s, Nanopore u, strand seam |
| replace/replace → replace/add | None | S, s, Nanopore U/u, strand seam |
| replace/add → replace/off | None | S, Nanopore U, strand seam |
| replace/off → add/replace | None | u, s, strand seam |
| forward add/replace → reverse add/replace | Signed merge and s | Strand passes, u |

On every warm row require reference prep, checks, alignment, flagstat, density/display and total mosdepth to be `CACHED`. Assert bundle-stage work for changed provenance, per-reference staged versions, exact files/overlays/defaults, ZIP, relocation and legacy summary parity.

**Check** — `bash tests/stranded_coverage.sh` with `tests/integration/check_stranded_coverage.py` and the extended trace checker.

### 5. Document and accept the option

Extend the existing plateau case in `tests/browser/render_bundle.mjs` to check fractional block scores, scaled titles, existing series names, both signs, linear autoscaling and same-unit Nanopore in the mixed overlay. Exercise the individual unstranded quantitative display.

Update `README.md` (including converter/image and resource tables at base lines 56 and 534), `_coverage_readme`, `assets/params.example.yaml`, `tests/README.md` and coverage notes in `CLAUDE.md`. Document the exact precision text, per-record method, zero convention, composition limit, files and defaults. `nextflow.config` is the parameter declaration in this checkout.

**Check** — run the `CLAUDE.md` Verify chain and its acceptance benchmark. Once at acceptance compare scaling-off configs/tracks and BigWig bytes against the same inputs and strand options on `git archive a7d18a1858f2fc66de79ac6b5da20890f22f892c` in a provenance-marked directory. Retain that comparison, traces, score checks and browser artifacts with the tested SHA.

## 4. Open questions

1. None remain after the coordinator’s rulings. I recommend independent r2 sign-off.
