# Illumina mapper correction, optional BWA-MEM2, and display skipping

Prepared 2026-10-12 by Claude Opus 5.5 (`claude-opus-5-5`). Branch `improve/pr17-mapper-and-display`, from main
`a2863b5`. Source handoff: `docs/handoffs/2026-10-12-pr17-improvements.md` on
`docs/sequence-analysis-scope-2026-10-12` (`7e66592`). PR17 (`426a4fd`) stays whole on
`origin/preserve/pr17-mixed-population-for-schav`; this branch is written on main, not subtracted from PR17.

## Settled scope (user, 2026-10-12)

- Illumina maps with minimap2 `-x sr -B4` by default. ONT keeps `-x map-ont`.
- BWA-MEM2 is **kept as an option**, not removed (user's amendment to the handoff).
- `--skip_display_tracks` is retained: no sampled display BAMs; full BAMs and coverage are still produced.
- Independent PR17 improvements are ported. Mixed analysis and circular-reference support are excluded.
  Some alignment artifacts at a circular reference's origin are accepted for quick visualization.

## Scope table

| PR17 change | Decision | Why |
| --- | --- | --- |
| `--skip_display_tracks`: `DISPLAY_SKIPPED`, `bin/qa_display_skipped.py`, the `display_tracks.nf` branch, `displayPolicy()`, param validation | Port | Explicitly retained. |
| `skipped` level status in `bin/qa_bundle.py`: track name, default view, bundle README, "no display files" check | Port, rewritten | PR17's version is tied to the schema 4 mixed/skip state matrix. |
| Duplicate JSON-field rejection in `_read_json` | Port | `json.loads` keeps the last duplicate key, so a manifest or config could carry a value the validator never saw. |
| Strict `int` types and `fullmatch` in level/window checks; safe `reference.id` and track IDs; ceiling/seed checks in bundle inputs; staged levels must agree with the bundle policy | Port, each with a test | Small fail-closed checks with no mixed dependency. `SAFE_TOKEN.match` accepts a trailing newline (`$`), `fullmatch` does not. |
| `failOnMismatch`/`failOnDuplicate` on the `JBROWSE_CONFIG` join | Port | Repo convention for per-reference joins. |
| `render_bundle.mjs`: an empty track state is not "rendered" | Port | `[].every()` is true. Matters when the default view has no alignment track. |
| Source snapshot in `tests/extreme.sh` (diff, file list, tar, hashes, post-run check) | Port as `qa_snapshot_source` in `tests/lib/common.sh` | Makes a dirty-tree acceptance run attributable. Used by `extreme.sh` and the new `mapper.sh`. |
| `extreme.sh --skip_display_tracks`, skip cases in `negatives.sh`, `functions.sh`, `test_display_skipped.py`, `test_build_bundle.py` | Port | Skip on and off, without mixed outputs. |
| Version `0.4.0`; README note that the bwa-mem2 2.3 image self-reports 2.2.1 | Port | New default mapper and new params. The note matters because BWA-MEM2 stays selectable. |
| `extreme.sh --reuse-source-run`, `dense-source.json`, `gate.config`, `tests/mixed_dense_source.sh` | Exclude | Exists to share one dense BAM across mixed variants. The skip run realigns (minutes). The default trace already has name and status. |
| FreeBayes calling, `--mixed_*` params, `mixedPolicy()`, composition machinery, schema 4, mixed product validation, variant/composition tracks and labels, `process_mixed`, mixed tests and docs | Exclude | Mixed analysis; preserved for SCHAV. |
| Circular mapping | Exclude | Not in PR17; out of scope. |

## Design

### 1. Aligner routing

- New param `illumina_aligner`, `'minimap2'` (default) or `'bwa-mem2'`; `validateParams()` rejects anything else.
- `MINIMAP2_ALIGN` serves both technologies. The route is part of the module, as `map-ont` is today:
  - nanopore: `minimap2 -ax map-ont ...`, `PL:ONT` — the minimap2 command line is the same as on main. (Nextflow
    hashes the process script source, so ONT tasks from a 0.3.0 work directory still re-run once after this
    upgrade.)
  - illumina: `minimap2 -ax sr -B4 ...`, `PL:ILLUMINA`; declared `single` adds `--frag=no` after the preset, so
    adjacent reads with the same name are not inferred to be a fragment. `paired` passes two files;
    `interleaved` passes one file and relies on `sr`'s fragment mode (`CHECK_READS` has already required mate
    names to agree).
  - minimap2 groups a fragment by name, in two-file mode too: consecutive pairs that share a template name
    become one multi-segment fragment with wrong mate flags (probe below). So `CHECK_READS` rejects consecutive
    pairs with the same template name for `paired` and `interleaved` input, and `MINIMAP2_ALIGN` fails a
    `paired`/`interleaved` BAM in which any record is unpaired or is neither exactly read 1 nor read 2.
  - `ext.args` / `ext.args2` are unchanged (`-m ${params.sort_memory}` for `samtools sort`).
- `BWAMEM2_INDEX` and `BWAMEM2_MEM` are unchanged and receive input only with `--illumina_aligner bwa-mem2`.
  `ALIGN_READS` takes the aligner as a value and branches `bwa` / `minimap2`. `planRun()` sets
  `needs_bwa = illumina reads assigned && illumina_aligner == 'bwa-mem2'`, so the index, its publication and its
  version cardinality in `PREPARE_REFERENCES` follow from the existing `bwa_references` list.
- The aligner is not in any process meta. Switching `--illumina_aligner` under `-resume` re-runs Illumina
  alignments and what depends on them; reference preparation, read checks and ONT alignments stay cached.
- Provenance: bundle inputs carry `run.illumina_aligner`. Each read group's manifest `preset` is
  `minimap2 sr -B4`, `bwa-mem2 mem` or `minimap2 map-ont`. `BundleTrack` gains `preset`; `validate_bundle`
  requires a preset legal for the technology and one Illumina preset per bundle.
- Docs state the BWA-MEM2 limitation plainly: the pinned build can place a read that starts within a few bases
  of a contig's start at position 1 (reproduced below), which is why it is no longer the default.

### 2. Display skipping

- `skip_display_tracks` (`true`/`false`, default `false`) joins `displayPolicy()`.
- `DISPLAY_TRACKS` takes the policy. When skipping, `DISPLAY_SKIPPED` (utility image, PR17's module and script)
  turns each track's window counts into one `status: skipped` level file per target; `SAMTOOLS_DISPLAY` and
  `DISPLAY_LEVEL` are not called. `WINDOW_COUNTS`, `MOSDEPTH` and `UCSC_BEDGRAPHTOBIGWIG` always run. Skip never
  enters a process meta, so toggling it leaves alignments, counts and coverage cached.
- Bundle contract, **manifest schema stays 3**:
  - A level may be `built`, `not_needed` or `skipped`. A bundle's levels are all skipped or none are.
  - `display_policy.skip_display_tracks` (bool) is always written and must equal the levels' state.
    `run.skip_display_tracks` is written beside the other display params.
  - A skipped bundle holds no `alignments/display/` files, in staging, in the manifest or on disk.
  - Default view: the first read group's full BAM opens only if its densest window is at or below the first
    target, i.e. only where a normal run would also have opened the full BAM. Otherwise the view opens with
    reference, annotation and coverage, and `default_track_id` is `null`. (PR17 used the ceiling; the first
    target is the stricter reading of "do not silently load a huge full BAM as the replacement".)
  - An over-ceiling full track is named `… · full — dense regions will not render; sampled display tracks
    disabled; use coverage`. The bundle README says sampled display tracks were disabled.
- Schema 3 is kept because nothing here needs mixed-analysis structure. The cost is stated: a 0.3.0 validator
  rejects 0.4.0 bundles (new `preset` value, new policy field). The validator ships with the pipeline, and
  no other manifest consumer exists.

### 3. Tests

| Entry point | Change |
| --- | --- |
| `tests/unit` | `test_display_skipped.py` (PR17). `test_check_reads.py`: consecutive pairs with one template name are rejected for paired and interleaved input, and accepted for single. `test_build_bundle.py`: skip on/off, default-view rule, skipped bundle with a display file, mixed skipped/non-skipped levels, duplicate JSON keys in manifest and config, non-integer level values, unsafe `reference.id`, bad input ceiling/seed, preset per aligner, illegal or mixed Illumina presets. |
| `tests/functions.sh` | `displayPolicy()` carries `skip_display_tracks`; `needs_bwa` is false by default and true with `--illumina_aligner bwa-mem2`. |
| `tests/negatives.sh` | Repeated pair names (paired and interleaved) fail in `CHECK_READS`. Bad `--illumina_aligner`, bad `--skip_display_tracks` (CLI and YAML), empty targets with skip on and off. The Nanopore-only "no BWA index" positive is kept and gains a default Illumina run that must not index either. |
| `tests/mapper.sh` (new) | Raw-alignment truth panel on the 12,447 bp test plasmid: exact reads at starts 1–30, interior and the right edge, both strands, as `single` (with adjacent duplicate names), `paired`, `interleaved`, plus one ONT group. Run 1, default: each BAM holds exactly the panel's records, all primary and mapped, each at its true position; flags match the layout (no `0x1` for single; `0x1` with `0x40`/`0x80` for the others); the header's only `@RG` is `ID:<track>`, `SM:<label>`, `PL:ILLUMINA` (`PL:ONT` for the ONT group) and every record carries that `RG` tag; `@PG` shows `-ax sr -B4`, with `--frag=no` only for single; the ONT `@PG` shows `-ax map-ont`; BAMs are sorted and indexed; the bundle validates and renders. Run 2, `-resume --illumina_aligner bwa-mem2`: `BWAMEM2_INDEX` and `BWAMEM2_MEM` run, reference preparation, read checks and the ONT alignment are `CACHED`, presets say `bwa-mem2 mem`, and the panel still shows the known misplacement (a sensitivity check that the panel can detect the defect). |
| `tests/pipeline.sh` | Expectations move to the minimap2 default (process counts, tool lists, no BWA index). Adds a `-resume --skip_display_tracks true` run into a copy of the previous outdir: no `SAMTOOLS_DISPLAY`/`DISPLAY_LEVEL` tasks, one `DISPLAY_SKIPPED` per track, alignments/counts/coverage cached, every level skipped, no stale display files, bundles validate and render. |
| `tests/extreme.sh` | Source snapshot. `--skip_display_tracks true` variant: skipped level, no display files, full BAM absent from the default view, default view renders, full BAM at the densest window still fails. |

Any fixture expectation that changes because the mapper changed (for example which fixture reads map) is
changed to the newly observed truth with the reason recorded in the commit, never loosened.

### 4. Documentation

`README.md` (mapper, `illumina_aligner`, containers and resources tables, skip section, accepted circular-origin
limitation, BWA-MEM2 caveat), `tests/README.md`, `CLAUDE.md`, `assets/params.example.yaml`. `DEFERRED.md` only
where a statement becomes false.

## Evidence so far

Probe, not acceptance: `/home/qbk/qbk-code/tmp/quickalign/20261012T172130Z-probe-linear-edge-3793723`
(`RUN.txt`: commit `a2863b5`, clean). 34 exact 150-base loci on the 12,447 bp plasmid, both strands, 68 single
reads. Pinned bwa-mem2 placed forward reads from starts 2–11 at `POS 1`, `150M`, `MAPQ 60`, `NM` 109–123
(10 of 68 wrong). Pinned minimap2 2.31 `-ax sr -B4 --frag=no` placed all 68 correctly.

Pair-name probe: `/home/qbk/qbk-code/tmp/quickalign/20261012T172808Z-probe-minimap2-pair-names-3799536`. Two
consecutive pairs named `x/1`,`x/2` came out as one four-segment fragment (flags 97, 17, 33, 145) from both
two-file and interleaved input. Mates written `x/1` + `x`, or with `1:N:0` / `2:N:0` comments, paired normally.

## Plan review

GPT-6 Astra reviewed `4a1c943` read-only on 2026-10-12: no scope misclassification, decisions on schema 3, the
default-view rule, the BWA-MEM2 sensitivity check and leaving out `--reuse-source-run` accepted. Three findings,
all taken: the repeated-pair-name policy above (blocking), full read-group and record-count checks in
`tests/mapper.sh`, and the corrected ONT cache statement.

## Implementation review

GPT-6 Astra reviewed `0ccf004` read-only on 2026-10-12 and found routing, version cardinalities, skip
construction, scope and the ONT route sound. Three findings, all taken:

- (blocking) The manifest's `run` record was not tied to what it produced: a preset or `run.skip_display_tracks`
  could contradict it and still validate. `validate_bundle` now requires each preset to follow from
  `run.illumina_aligner` and `run`'s display fields to equal `display_policy`.
- The paired-BAM guard compared samtools' masked mate bits (64 and 128), so a record with both set passed. The
  filter is now `!flag.paired || (!flag.read1 == !flag.read2)`, and `tests/mapper.sh` checks it on synthetic
  flags (probe: `/home/qbk/qbk-code/tmp/quickalign/20261012T174914Z-probe-mate-flag-expr-3980698`).
- The source snapshot check compared hashes of the original file list only; it now also fails when a file is
  added or removed.

Two departures from the design above, made during implementation: `display_policy.skip_display_tracks`,
`run.illumina_aligner` and `run.skip_display_tracks` are written in every manifest rather than only when set,
and PR17's integer check on density windows was not ported because main already rejects those values.

## Order of work

1. Aligner routing, param, provenance, unit and function tests.
2. Display skipping and the ported hardening, unit tests.
3. `mapper.sh`, capstone and extreme changes, negatives.
4. Docs, version `0.4.0`.
5. Full verify list from `CLAUDE.md` plus `mapper.sh` and the extreme skip variant.
