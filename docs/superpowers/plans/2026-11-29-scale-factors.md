# Supplied scale factors (`--scale_factors`)

Design settled with the user on 2026-11-29. Planned against `main` at `cf616cf` (0.5.0). Plan: Claude Opus 5.5.
This supersedes "no scale-factor tables" in `2026-11-26-rnaseq-coverage.md`. That file stays as written.

## Design

**Why.** `10^6 / N` scaling corrects for library size only. When a few genes take over a library, every other gene
looks lower. A user with TMM, spike-in or other factors needs to apply them.

**What.** An optional table of per-read-group multipliers. Scaled depth = raw depth x `scale_factor`. The factor
*replaces* `10^6 / N`. It is not applied on top of it. quickalign never computes or checks the factors, and knows
nothing about the method behind them.

**Table** (`--scale_factors`, new; `.csv` or `.tsv`, read with `readSheet`). The header is exactly one of:

```text
label,scale_factor
reference,label,scale_factor
```

- `label` matches a read-group label from `--input` exactly, as in `--groups`. `reference` is a reference ID.
- With the two-column header, a factor applies to its label on every reference the label is assigned to.
- Every (read group, reference) assignment in the run needs a factor, Nanopore groups included.
- Rows for labels or references that are not in the run are ignored, so one table can serve subset runs. They must
  still be well formed.
- A factor is a plain or scientific decimal from `1e-12` to `1e12` inclusive. The bounds keep every score inside the
  normal binary32 range that BigWig stores.

**Interaction.** Needs resolved `scaled_coverage` `add` or `replace` (the `--rnaseq` preset sets `replace`). Forms,
file names, track IDs and overlays do not change. Without the option, outputs do not change, apart from the version.

**Approaches considered.** Factor on top of `10^6 / N`: rejected, because a TMM factor belongs to its count matrix's
library size, not to `N`. An `effective_library_size` column: rejected by the user as specific to one method.
Generic complete multiplier: chosen. Its direction cannot be checked, so the README states it plainly.

**Non-goals.** Computing TMM or any factor, count matrices, per-contig or per-strand factors, a factor recorded for
raw coverage.

**Version 0.5.1. Manifest schema stays 5:** the change is additive, and bundles made without a table keep their
records.

## Eager errors (all from `parseScaleFactors`, new, called by `planRun()`)

| Case | Message contains |
|---|---|
| Blank or non-string path | `ERROR: --scale_factors must be a nonblank table path` |
| Resolved `scaled_coverage` is `off` | `ERROR: --scale_factors requires --scaled_coverage add or replace` |
| Wrong header, empty, missing file, extra cells | the existing `readSheet` messages |
| Blank label | `ERROR: <sheet> row <n>: label must not be empty` |
| Blank reference (three-column header) | `ERROR: <sheet> row <n>: reference must not be empty` |
| Bad or out-of-range factor: blank, `NA`, `inf`, `NaN`, `0`, `-1`, `0x10`, `1d`, `1e400`, `1e-400` | `ERROR: <sheet> row <n>: scale_factor '<text>' must be a number from 1e-12 to 1e12` |
| Repeated label, or repeated (reference, label) | `ERROR: <sheet> row <n>: duplicate scale_factor for read group '<label>'`, then ` on reference '<id>'` with three columns |
| Run assignment without a factor | `ERROR: <sheet>: no scale_factor for read group(s) 'a', 'b'`, or `'a' on reference 'refA'` with three columns |

`scale_factor` and `reference` cells are trimmed. `label` cells are not (as in `parseGroupedOverlays`), except to
test for blank. Check the decimal with a regular expression before converting to `Double`, because Java accepts
forms such as `1d` and hex floats.

## Steps

Commit after each step.

### 1. Scaler
`bin/qa_scale_coverage.py`: `--flagstat` and `--factor` (new) are mutually exclusive, and one is required. With
`--factor`, the score is `repr(depth * factor)` for nonzero depth and `0` for zero depth. Keep the flagstat path's
arithmetic and bytes exactly as they are. Add one shared checker (new) for the number and its bounds, also used by
`qa_bundle.py`. Booleans and non-finite numbers fail.

`modules/local/scale_coverage/main.nf`: add `val(factor)` to the input tuple, `''` when there is no table. With a
factor, pass `--factor` and stage no flagstat (`[]`). Without one, the command line stays as it is now.

Test in `tests/unit/test_scale_coverage.py`: signed rows, zero depth, a factor that is inexact in binary
(`0.0412`), both bounds, each bad number, both and neither option.

### 2. Planning and routing
- `nextflow.config`, `tests/nf/nextflow.config`: `scale_factors = null`.
- `parseScaleFactors` (new) returns `null` without a table, otherwise `[reference id: [track_id: Double]]` for
  assigned pairs only. `planRun()` returns it as `scale_factors`. Update the `planRun` comment.
- `DISPLAY_TRACKS` and `BUILD_BUNDLES` take the map. It routes a factor to `SCALE_COVERAGE` and sets `scale_factor`
  (Double or null) on each entry of the bundle inputs' `tracks` through `orderedTracks`.
- No process meta gains a key. Equal numbers with different spellings (`0.1`, `1e-1`) must hash equally.

Tests: `tests/functions.sh` and `check_functions.py` cover both headers, TSV, BOM and CRLF, quoted labels that hold a
comma, ignored extra rows, a label on several references, and every error in the table above. Also cover
`--rnaseq true` with no explicit `scaled_coverage`, which passes, and with explicit `'off'`, which fails. Put two
representative cases in `tests/negatives.sh`.

### 3. Bundle contract (`bin/qa_bundle.py`, `bin/qa_build_bundle.py`)
Put `scale_factor: float | None` (new) on `CoverageProducts`. It is an input and not a measurement, so it belongs
with the forms. `_coverage_products` validates it.

| Rule | Where |
|---|---|
| Scaling off: no track has a factor. Scaling on: all tracks in a bundle have one, or none do | `check_inputs` and `tracks_from_manifest` |
| With a factor, `n` stays `None`, and the flagstat denominator is not read (so primary duplicates are no error) | `build`, `tracks_from_manifest`, `validate_bundle` |
| `coverage_scaling` with a factor is exactly `{"source": "supplied", "factor", "unit", "method"}` | `_read_group_record`, `validate_bundle` |
| `coverage_scaling` without a table keeps its four keys and its text exactly | pinned by the existing tests |

The manifest factor is an int or float, never a boolean, within the bounds. `tracks_from_manifest` picks the route
from `source`. A record that has `source` and `n`, or an unknown `source`, fails.

| Text with a factor | Value |
|---|---|
| Unit, in scaled titles in place of `depth per million mapped reads` | `depth × supplied scale factor` |
| Method | `Each raw depth is multiplied by a scale factor that the user supplied for this read group and reference. It replaces depth-per-million scaling. quickalign does not derive or check it. One factor serves the total and both signs.` |
| Precision, in `semantics` in place of `SCALED_PRECISION` | `Each stored score is depth x the supplied factor, rounded to binary64 and then to the binary32 BigWig stores. Scaled plus, minus and unstranded scores are rounded independently, so plus + \|minus\| matches unstranded only to binary32 precision.` (write a plain `|`) |
| Bundle README `coverage_scaling` line | `The coverage_scaling record in manifest.json gives each read group's supplied factor.` |

Every title that carries the unit (all-samples, grouped, individual) and the generated README must use the right
text. Tests in `tests/unit/test_build_bundle.py`: the form matrix with factors, grouped titles, README text,
the absence of every `10^6`, `N` and "per million" statement from README, semantics and titles, mixed and missing
factors, tampering (factor, source, extra or missing keys, boolean, out of range, title), and a flagstat with primary
duplicates.

### 4. End to end (`tests/stranded_coverage.sh` and its checkers)
Add one chain in its own launch directory with `--rnaseq true --strandedness forward --scaled_coverage add`, the
two-reference `input/reads.csv`, and `-resume` after the first run. Use the copy-the-previous-outdir pattern there.

| State | Table | Expect |
|---|---|---|
| `factor-none` | none | baseline |
| `factor-label` | two columns, four labels with distinct factors, one row for an absent label | every `SCALE_COVERAGE` and scaled converter re-runs. Raw converters and everything upstream are `CACHED` |
| `factor-respelled` | the same numbers respelled, the absent row changed | everything is `CACHED`, both bundles included |
| `factor-edit` | `rep` changed | only `mixed.rep` scaled streams and the `mixed` bundle stage re-run |
| `factor-reference` | three columns, same values, except `ont` on `ont-only` | only `ont-only.ont` scaled streams and the `ont-only` bundle stage re-run |
| `factor-removed` | none | all scaling and conversion `CACHED` |

`MAPPING_SUMMARY` and `DUMP_SOFTWARE_VERSIONS` stay outside these checks, as in the existing ones. For `factor-label`
and `factor-reference`, compare every interval of every scaled BigWig with binary32(raw integer depth x factor), for
all signs and both references, and check the manifest factor, unit and titles.

### 5. Docs and version
- `manifest.version` `0.5.1`, and the pinned `0.5.0` in `tests/unit/test_build_bundle.py`,
  `tests/integration/check_bundles.py` and `tests/README.md`.
- `README.md`: a "Supplied scale factors" section, the parameter row, launch-relative path list, scaled titles,
  manifest fields, resume behaviour and the version sentence. State: depth is multiplied; it replaces `10^6 / N`;
  quickalign cannot detect an inverted table; only the ratios between samples matter for comparing them, the overall
  size just sets the axis; Nanopore groups need factors too. Give conversions: edgeR TMM
  `1e6 / (lib.size * norm.factors)`, DESeq2 `1 / sizeFactor`, and note that those sizes must come from the same
  count matrix.
- `assets/samplesheets/scale_factors.csv` (new example, labels as in `groups.csv`), `assets/params.example.yaml`,
  `tests/README.md`.
- `CLAUDE.md`: this plan in the design list, the bundle contract, the planner function list and the cache paragraph.
  Keep it short.

### 6. Verify
Run the full chain from `CLAUDE.md`, apart from the two `strand_depth.sh` benchmarks: nothing here touches the strand
merge. Rebuild no shared image. Handoff: final SHA, commands, exact `Artifacts:` paths, and anything skipped.

## Addition (user, 2026-11-29)

Version 0.5.1 always colours GFF features by strand, with plus in red, minus in blue and unstranded in grey.
The renderer sets `color1` and uses JBrowse's default UTR colour.
This changes annotated `config.json` even without a scale-factor table and retains manifest schema 5.
