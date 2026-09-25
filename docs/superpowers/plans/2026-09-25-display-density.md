# quickalign display density, coverage and per-reference versions: Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Stop JBrowse 4.3.0 from failing on extreme-depth tracks (jonjoet/quickalign#2, a port of
jonjoet/jt-dockerfiles#10). Every read group gets:

- a full-data coverage BigWig;
- deterministic, count-capped **display** BAMs at user-chosen density levels.

Every bundle also gets a coverage overlay. As part of the same change:

- **#1 M1:** each bundle records only the tools that touched its reference.
- **#1 M2:** each bundle depends only on its own reference's tasks.

**Architecture:** The aligner output stays the canonical full BAM, unchanged. A new `DISPLAY_TRACKS` subworkflow
sits between `ALIGN_READS` and `BUILD_BUNDLES`. For each track it:

1. counts records per window with `samtools bedcov`;
2. samples one display BAM per target with seeded `samtools view --subsample`, skipping any target the track
   is already below;
3. computes coverage with `mosdepth`;
4. converts the coverage to a BigWig with `bedGraphToBigWig`.

The bundle contract becomes manifest **schema 3**, and schemas 1 and 2 are removed. Versions files travel with
the data they describe: through the per-track tuples, and through per-reference `groupKey` groups for the
reference-preparation versions. The run-wide `collectFile().first()` barrier is gone.

**Tech Stack:**
- Nextflow 26.04 (strict v2 syntax) and Docker.
- BioContainers: samtools 1.22.1 (existing pin), mosdepth 0.3.14, ucsc-bedgraphtobigwig 482, and
  ucsc-bigwigtobedgraph 482 (tests only).
- The Python-only utility image `localhost/quickalign-utils:0.1.0`.
- A new browser test image, `localhost/quickalign-browser-test:4.3.0`: Playwright 1.55 plus JBrowse Web 4.3.0.

**Spec:** The **Design (the spec)** section below. It records the user's decisions of 2026-09-25. The evidence
behind the numbers is listed under *Evidence*. Where the Design differs from jt-dockerfiles#10 or from the text of
quickalign#2, the Design wins: both were written before the tests below.

## Execution (decided by the user, 2026-09-25)

- **Native execution**, following superpowers:executing-plans. One implementer runs every task in one session,
  and one fresh reviewer checks the whole branch at the end. Start from a **cleared context**.
- **Pause after Task 5** (or earlier, if context use passes about 50%). Report context use and the `Artifacts:`
  paths so far, and wait for the user before starting Task 6.
- The branch `feature/display-density` already exists. It holds this plan's commit; implement on it.
- No agmsg role check is needed for this run (user, 2026-09-25).
- Issues filed: #3 (optional CRAM output) and #4 (coordinate-deduplicated view).

## Evidence (read before changing any threshold)

| What | Where | Provenance |
|---|---|---|
| Real-data rendering threshold: BAM on the 12,447 bp plasmid fails between 3.15M and 3.22M records; 2.45M and 2.80M render | `~/qbk-code/tmp/JT_quickalign_uploads/jbrowse-extreme-depth-findings.md` | Written by the other agent on the real data, JBrowse Web 4.3.0 |
| Synthetic spike: record count (not depth) decides failure; CRAM fails at ≈2.5M; BAM with a BAI index fails at every zoom on a dense short contig; BAI failure is a recoverable track error; `bedcov -c -g 0x704` equals `view -c`; mosdepth works | `~/qbk-code/tmp/quickalign/20260925T155953Z-spike-display-density-1858646/FINDINGS.md` (sections 1–11) | `RUN.txt`: commit `3eceee4`, clean |
| JBrowse **Desktop** 4.3.0 (Mac and Windows), run by the user: full BAM with BAI never crashed the window; CSI crashed the Mac window on the whole dense contig; display BAM at 2.45M renders | `~/qbk-code/tmp/JT_quickalign_uploads/{mac,windows}-checklist-filled.txt`, summarized in FINDINGS.md §11 | Bundle `desktop/quickalign-desktop-depth-test.zip` in the spike run |
| Real-data sampling: seed-42 levels exactly nested; every supplementary record of a kept template is kept; no secondary records in that BAM | `/mnt/storage/shared/quickalign-jbrowse-depth-test-results.md` and `.../quickalign-jbrowse-depth-test-results/` | Its `RUN.txt`: commit `3eceee4`, clean |
| Plan probes: `path(..., arity: '0..*')` outputs, `groupKey`/`groupTuple`, `join(failOnMismatch:, failOnDuplicate:)` lint and run; mosdepth equals `samtools depth -a -s` (deletions not counted, mate overlap counted once) | `~/qbk-code/tmp/quickalign/20260925T192006Z-plan-probe-2955838/` | `RUN.txt`: commit `3eceee4`, clean |

## Global Constraints

- Build and test **inside Docker**; no host package installs. Test output goes to
  `~/qbk-code/tmp/quickalign/<stamp>-<slug>-<pid>/` via `qa_start_run`, with `RUN.txt` first. Never use `/tmp`,
  and never delete test output.
- `bash tests/lint.sh` (`nextflow lint .`) must be clean after every task.
- Strict syntax: no `for`/`while` in Groovy, no top-level `def` in config, no `import`, `channel.` not `Channel.`,
  and no calling a closure variable like a function.
- **One container per tool**, each pinned by tag and digest:
  - samtools `quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2`
  - mosdepth `quay.io/biocontainers/mosdepth:0.3.14--h87be163_2@sha256:63f50e21185f5ce50fb0b6c6d3b3d4b7e50ab19356096f1045ca2538b739793c`
  - bedGraphToBigWig `quay.io/biocontainers/ucsc-bedgraphtobigwig:482--hdc0a859_0@sha256:40ace9b457123ecd48fc58497b3bf1a1e7c39938f36752bcc8d4bf7a488ec31a`
  - bigWigToBedGraph, tests only: `quay.io/biocontainers/ucsc-bigwigtobedgraph:482--h0b57e2e_0@sha256:e9f8df6c78f78f2958175fff4368bdce34fc42de7ba0977c1eb41ab31e9c4464`
- The utility image stays Python-only: `tests/unit/test_image.py` must keep passing. Nothing that reads alignments
  or computes coverage goes into `bin/`.
- **BAM throughout; no CRAM.** Every BAM keeps a `.bai` index (not CSI): see Evidence, Desktop.
- Params are compared as strings (`params.x.toString()`), since command-line values arrive as strings in 26.04.
- Process meta maps hold only facts that determine the result:
  - gmeta `{id, track_id, label, technology, layout, read_names}`
  - rmeta `{id, fasta_name, gff_name, has_gff}`
  - tmeta = gmeta + `{id: "<ref>.<track>", reference}`
  - lmeta = tmeta + `{target, tag}`, used only by `SAMTOOLS_DISPLAY`

  The display seed and ceiling reach tasks through `task.ext`, never through meta.
- Joins between per-track or per-reference channels use `failOnMismatch: true, failOnDuplicate: true`, so a
  planning bug fails the run instead of silently dropping a bundle.
- Every new or changed process that feeds a manifest emits `tuple val(meta), path('versions.yml'), emit: versions`.
- Commit messages name the model, e.g. `feat: ... (Claude Opus 5.5)`. End each commit with the attribution lines
  from the session's system reminder, if there are any.
- Do not edit `docs/superpowers/plans/2026-09-24-quickalign-nextflow.md`, which is the historical record.

## Review Focus

These are the five inputs and conditions this design implies but no happy-path test would exercise. Each has a
test in the task named here.

1. **Contig names containing `:`, `{`, `}` or other region-syntax characters,** for example `chr1:alt`. Any
   `samtools view REGION` string would misparse them. Counting uses a BED file with `samtools bedcov`, so there is
   no region string anywhere. Tested by the `colon_contig` edge positive in `tests/negatives.sh` (Task 4).
2. **Contig lengths at the window boundaries** (99,999 / 100,000 / 100,001 / 110,000 / 110,001 / 200,000 bp).
   Every 100 kb view must lie inside one window, and no window may run past the contig. Tested by unit tests of
   `qa_windows.windows()` (Task 4).
3. **Changing `--display_targets` under `-resume`.** Alignments, density scans and coverage stay `CACHED`, only
   display tasks for new targets run, and bundles rebuild. Tested by the `retarget` run and `check_retarget.py`
   (Task 7).
4. **A display level that keeps very few or zero records** (a tiny `p` on a small track). It must still produce
   a valid, indexed, possibly empty BAM that validates and renders. Tested by capstone assertions in
   `check_display.py` (Task 4) and `check_bundles.py` (Task 7). Their targets `1,2` sample 2–4 record tracks at
   p = 0.25–0.5.
5. **The Desktop bundle's `LocalPathLocation`s inside `MultiWiggleAdapter.subadapters`.** They are new nested
   locations that no Web test can see. Tested by `check_relocation` visiting every nested location (Task 7) and
   the user-run Desktop acceptance (Task 11).

---

## Design (the spec)

### What changes

- **Parity with quickalign 0.1.0 (`d9cea0f`) ends.**
  - The bundle contract is manifest `schema_version: 3`, the only schema written or validated.
  - The `# ---- PORTED ----` block of `bin/qa_bundle.py`, `_validate_bundle_v1` and `_validate_bundle_v2` are
    removed.
  - `tests/parity.sh` and `tests/integration/compare_bundles.py` are deleted.
  - The resolvers in `assets/jbrowse/` are **not** changed: they substitute the bundle root into every
    `LocalPathLocation`, which covers the new files.
- **The full BAM is the aligner output, unchanged** (`alignments/<track>.bam` and `.bai`). A test proves that
  the bundle copy is byte-identical to the intermediate.
- **New per-track products:** a density scan, zero or more display BAMs, and a coverage BigWig.
- **New per-bundle product:** the `overlay:coverage` track.
- **M1 and M2:** see *Versions travel with the data*.
- **Deferred to new issues,** to be filed when this plan is approved: optional CRAM output, and a
  coordinate-deduplicated view (jt-dockerfiles#10 §4).

### Parameters

| Param | Default | Rule |
|---|---|---|
| `display_targets` | `'1000000'` | One or more positive integers: a comma-separated string on the CLI or in config, or a YAML list in `-params-file`. Distinct. Every value must be **below** `display_ceiling`. The first value is the default-view level. |
| `display_ceiling` | `2500000` | Positive integer. No display BAM may have more records than this in any window; the run fails if sampling overshoots. A full BAM whose densest window is above it is named as too dense. |
| `display_seed` | `42` | Non-negative integer, passed as `samtools view --subsample-seed`. |

`validateParams()` checks all three before any task runs:

```
ERROR: --display_targets must be one or more positive integers, comma-separated (e.g. 1000000 or 500000,1000000)
ERROR: --display_targets must not repeat a value
ERROR: every --display_targets value must be below --display_ceiling (<ceiling>): <values>
ERROR: --display_ceiling must be a positive integer (records per window)
ERROR: --display_seed must be a non-negative integer
```

### Level tags

`levelTag(target)` in Groovy and `qa_common.level_tag(target)` in Python must agree; `tests/functions.sh`
checks this.

| Target | Tag |
|---|---|
| a multiple of 1,000,000 | `NM` (`1000000` → `1M`) |
| ≥ 1,000,000 and a multiple of 100,000 | `N.NM` (`2500000` → `2.5M`) |
| a multiple of 1,000 | `Nk` (`500000` → `500k`) |
| anything else | the number (`40` → `40`) |

The mapping is one-to-one, so distinct targets give distinct tags.

### Density windows and counts

- `bin/qa_windows.py` writes one BED of windows per reference from `contigs.json`, in the `DISPLAY_WINDOWS`
  process on the utility image.
  - A contig of at most `WINDOW_BP` = 100,000 bp is **one window**, the whole contig.
  - A longer contig gets windows of `WINDOW_BP + WINDOW_STEP_BP` = 110,000 bp starting every
    `WINDOW_STEP_BP` = 10,000 bp, from 0 up to `length - 100,000`, each clipped at the contig end. Every 100 kb
    view `[x, x + 100 kb)` then lies inside the window starting at `⌊x / 10 kb⌋ × 10 kb`, so the densest window
    never undercounts a view.
- `SAMTOOLS_DENSITY` runs `samtools bedcov -c -g 0x704 windows.bed <bam>` and keeps columns 1–3 and 5 (contig,
  start, end, count).
  - `-g 0x704` removes UNMAP, SECONDARY, QCFAIL and DUP from bedcov's default filter, so it counts **every
    record overlapping the window**. That's what `samtools view -c` counts and what JBrowse decodes (Evidence,
    spike §6).
  - There are no region strings, so any contig name works.
- The densest window is the first row with the largest count, in BED order, so ties break deterministically.

### Display levels

`SAMTOOLS_DISPLAY` runs once per (track × target), with lmeta = tmeta + `[target, tag]`.

- If `densest ≤ target`, it writes a `not_needed` level record and no BAM.
- Otherwise:
  1. `p = target / densest`, formatted with `%.10f`.
  2. `samtools view --subsample-seed <seed> --subsample <p> -b` into `display/<track>.<tag>.bam`, then
     `samtools index`. Selection hashes the read name, so every record of a template is kept or dropped
     together, and one seed gives nested levels (Evidence).
  3. Recount every window on the display BAM with the same `bedcov` command.
  4. If the display's densest count is above the ceiling, fail with
     `quickalign: display level <tag> of <track> (reference <ref>) has <n> records in <contig>:<start>-<end>, above --display_ceiling <c>; lower --display_targets`.
  5. Write a `built` level record.
- The level record, `<track>.<tag>.level.tsv`, is `key<TAB>value` lines:
  - always: `track_id`, `status`, `target`, `ceiling`, `seed`, `source_contig`, `source_start`,
    `source_end`, `source_count`;
  - built levels only: `probability`, `display_records`, `display_contig`, `display_start`, `display_end`,
    `display_count`.

  Contig names can't contain tabs or newlines, so this format needs no escaping.

### Coverage

- `MOSDEPTH` runs `mosdepth --flag 1796 --threads N <track> <bam>` and writes `<track>.per-base.bed.gz`.
- `UCSC_BEDGRAPHTOBIGWIG` sorts that with `LC_ALL=C sort -k1,1 -k2,2n` and writes `<track>.bw` against
  `chrom.sizes` from the reference `.fai`.
- **Semantics**, recorded verbatim in the manifest: per-base depth over the full BAM. It excludes unmapped,
  secondary, QC-fail and duplicate records (flag 1796). It counts supplementary records, counts overlapping
  mates of a pair once, and does not count deletions. This equals `samtools depth -a -s` (Evidence, plan
  probe).

### Bundle layout (schema 3)

```
<prefix>.jbrowse/
  config.json  local.template.jbrowse  manifest.json  README.txt  README.html
  resolve-local.sh  resolve-local.ps1  resolve-local.cmd
  reference/assembly.fasta  reference/assembly.fasta.fai
  annotation/features.gff3.gz  annotation/features.gff3.gz.tbi       # only with a GFF
  trix/assembly.ix  trix/assembly.ixx  trix/assembly_meta.json        # only with a GFF
  alignments/<track>.bam  alignments/<track>.bam.bai  alignments/<track>.flagstat.txt
  alignments/display/<track>.<tag>.bam  alignments/display/<track>.<tag>.bam.bai   # built levels only
  coverage/<track>.bw
```

### JBrowse config

Tracks appear in this order:

1. the annotation (if any);
2. `overlay:coverage`;
3. then, for each read group in samplesheet order: the full track, its built display tracks in target order,
   and its coverage track.

| trackId | type | name | category |
|---|---|---|---|
| `annotation` | FeatureTrack | GFF display name (unchanged) | none |
| `overlay:coverage` | MultiQuantitativeTrack, MultiWiggleAdapter with one `BigWigAdapter` subadapter per read group (`name` = `<label> (<layout>)`), display `MultiLinearWiggleDisplay` with `defaultRendering: "multiline"` (linear scale) | `Coverage (all read groups)` | `["Coverage"]` |
| `<track>` | AlignmentsTrack, BamAdapter, BAI | `<label> (<layout>) · full`, plus ` — dense regions will not render; use a display track` when the densest window is above the ceiling | `["Alignments", <Technology>, <label>]` |
| `<track>:display-<tag>` | AlignmentsTrack, BamAdapter, BAI (built levels only) | `<label> (<layout>) · display ≤<tag>/100 kb` | same |
| `<track>:coverage` | QuantitativeTrack, BigWigAdapter | `<label> (<layout>) · coverage (all reads)` | same |

- A read group's **default track** is `<track>:display-<first target's tag>` if that level was built. Otherwise
  it is the full `<track>`, whose densest window is then already at or below the first target.
- **Default view:** `LinearGenomeView` at `<first contig>:1..min(length, 100000)`, showing the reference, the
  annotation if any, `overlay:coverage`, and the first read group's default track.
- Generated track IDs never contain `:`, so these IDs can't collide with a label. `annotation` stays reserved.

### Manifest (schema 3)

```jsonc
{
  "schema": "quickalign-bundle", "schema_version": 3,
  "application": {"name": "quickalign", "version": "<pipeline version>", "engine": "nextflow"},
  "sample_name": "<prefix>",
  "reference": {"id": "...", "display_name": "...", "files": ["reference/assembly.fasta", "reference/assembly.fasta.fai"],
                "contigs": [{"name": "...", "length": 0}]},
  "annotation": {"display_name": "...", "track_id": "annotation", "files": [...]} | null,
  "display_policy": {"targets": [1000000], "ceiling": 2500000, "seed": 42, "window_bp": 100000,
                     "window_step_bp": 10000, "long_contig_window_bp": 110000,
                     "count": "records overlapping the window, every flag (samtools bedcov -c -g 0x704)",
                     "method": "<SAMPLING_METHOD>"},
  "coverage_overlay_track_id": "overlay:coverage",
  "read_groups": [{
      "label": "...", "technology": "...", "layout": "...", "track_id": "...",
      "input_display_names": ["..."], "preset": "bwa-mem2 mem" | "minimap2 map-ont",
      "counts": {"mapped": 0, "total": 0},
      "files": ["alignments/<t>.bam", "alignments/<t>.bam.bai", "alignments/<t>.flagstat.txt", "coverage/<t>.bw",
                "alignments/display/<t>.<tag>.bam", "alignments/display/<t>.<tag>.bam.bai", ...],
      "full": {"track_id": "<t>", "densest_window": {"contig": "...", "start": 0, "end": 0, "count": 0}, "over_ceiling": false},
      "coverage": {"track_id": "<t>:coverage", "file": "coverage/<t>.bw", "tool": "mosdepth", "flag_filter": 1796,
                   "semantics": "<COVERAGE_SEMANTICS>"},
      "display_levels": [
        {"target": 1000000, "tag": "1M", "status": "built", "track_id": "<t>:display-1M",
         "files": ["alignments/display/<t>.1M.bam", "alignments/display/<t>.1M.bam.bai"],
         "probability": 0.1428571429, "records": 999054, "densest_window": {...}},
        {"target": 5000000, "tag": "5M", "status": "not_needed"}],
      "default_track_id": "<t>:display-1M"}],
  "warnings": [], "tool_versions": {"<tool>": "<version>"}, "run": {...},
  "jbrowse": {"cli_version": "4.3.0" | "not used", "compatibility": "JBrowse 2 Desktop 4.3.0",
              "annotation_track_id": "annotation" | null, "text_index_attributes": [...]},
  "files": [{"path": "...", "size": 0, "sha256": "..."}]
}
```

- `run` = `{engine, pipeline_version, nextflow_version, sort_memory_per_worker, display_targets,
  display_ceiling, display_seed}`.
- `tool_versions` lists only the tools that touched this reference.
- `validate_bundle` rebuilds the read groups from the manifest. It checks every level's internal consistency,
  then requires `config.json` (minus the Trix search adapter) to **equal** `make_config()` of that manifest. It
  also checks the inventory (sizes, hashes, no symlinks), the annotation and Trix files present exactly when
  annotated, that every config URI is in the inventory, and that `local.template.jbrowse` equals the localized
  config.

### Versions travel with the data (M1, M2)

- **Per reference:** `PREPARE_REFERENCE`, `SAMTOOLS_FAIDX`, `TABIX_BGZIPTABIX` (annotated only),
  `BWAMEM2_INDEX` (Illumina references only) and `DISPLAY_WINDOWS` each emit `[rmeta, versions.yml]`. They are
  grouped with `groupKey(rmeta.id, 3 + has_gff + needs_bwa)` and joined into the reference assets tuple.
- **Per track:** `CHECK_READS` (fanned out to each assigned reference), the aligner, `SAMTOOLS_FLAGSTAT`,
  `SAMTOOLS_DENSITY`, one `SAMTOOLS_DISPLAY` per target, `MOSDEPTH` and `UCSC_BEDGRAPHTOBIGWIG` are joined into the
  track tuple as a list.
- **Per bundle:** `BUILD_BUNDLES` concatenates the reference list, its tracks' lists, and `JBROWSE_TEXT_INDEX`'s
  file (annotated only), then stages them as `inputs/versions/v*.yml`.
- `DUMP_SOFTWARE_VERSIONS` still collates every file run-wide for `pipeline_info/software_versions.yml`, and
  nothing waits on it.

### Dataflow

```
planRun ─┬─ PREPARE_REFERENCES ── assets [rmeta, fasta, fai, gff|[], tbi|[], contigs, [v]] ─────────────┐
         │        └─ DISPLAY_WINDOWS [rmeta, windows.bed] ──┐                                          │
         └─ ALIGN_READS ── [tmeta, bam, bai, flagstat, [v]] ─┴─ DISPLAY_TRACKS ──────────────────────┐ │
               [tmeta, bam, bai, flagstat, [level.tsv], [display bam/bai], bigwig, [v]]               │ │
                                                                        BUILD_BUNDLES ◄───────────────┴─┘
             groupTuple(groupKey(ref, n_tracks)) → JBROWSE_CONFIG → (JBROWSE_TEXT_INDEX) → JBROWSE_BUNDLE → ZIP_BUNDLE
```

### Tests (what each proves)

- **Unit tests:**
  - `level_tag`, `windows`, `parse_level`/`load_levels`;
  - config and manifest shape, the default-track and too-dense naming rules;
  - validator tamper detection;
  - versions merging.
- **`tests/functions.sh`:** display param parsing and validation, and Groovy/Python `levelTag` parity.
- **`tests/sampling.sh`** (new): on a synthetic BAM with secondary and supplementary records, seeded
  `--subsample` gives nested levels and keeps every record of a kept template.
- **`tests/pipeline.sh`:**
  - the capstone with `display_targets '1,2'`: display, coverage and bundle checks;
  - the full BAM is byte-identical to the aligner's output;
  - `-resume` after an assignment edit leaves other references' `JBROWSE_BUNDLE`/`ZIP_BUNDLE` `CACHED` (M2),
    and manifests list only their own tools (M1);
  - `-resume` after a targets edit;
  - Web render of every capstone bundle's default view.
- **`tests/extreme.sh`** (new, about 15–30 min): a synthetic 12,447 bp plasmid with 8M records of 2×150 pairs
  through the real pipeline, then:
  - the full track is over the ceiling;
  - the 1M display level is built and under the ceiling;
  - the default view renders at the densest window in JBrowse Web 4.3.0;
  - the full BAM at that window fails in the browser, which proves the fixture reproduces the failure.
- **Task 11 (manual):** the user opens the extreme bundle in JBrowse Desktop 4.3.0.

---

## File Structure

| File | Status | Responsibility |
|---|---|---|
| `nextflow.config` | modify | `display_targets`, `display_ceiling`, `display_seed` params |
| `conf/test.config` | modify | capstone display params (`display_targets '1,2'`) |
| `conf/modules.config` | modify | `ext.seed`/`ext.ceiling` for `SAMTOOLS_DISPLAY`; intermediates publishing for the new modules |
| `subworkflows/local/utils_quickalign/main.nf` | modify | `displayTargets()`, `displayPolicy()`, `levelTag()`, param validation |
| `subworkflows/local/prepare_references.nf` | modify | `DISPLAY_WINDOWS`; versions grouped per reference; `windows` emit |
| `subworkflows/local/align_reads.nf` | modify | versions carried per track |
| `subworkflows/local/display_tracks.nf` | create | density, display levels, coverage per track |
| `subworkflows/local/build_bundles.nf` | modify | stage levels/displays/bigwigs/versions; no run-wide barrier |
| `workflows/quickalign.nf` | modify | wire `DISPLAY_TRACKS`; pass the display policy |
| `modules/local/display_windows/main.nf` | create | `DISPLAY_WINDOWS` (utility image, `qa_windows.py`) |
| `modules/local/samtools/density/main.nf` | create | `SAMTOOLS_DENSITY` (`bedcov` window counts) |
| `modules/local/samtools/display/main.nf` | create | `SAMTOOLS_DISPLAY` (one level) |
| `modules/local/mosdepth/main.nf` | create | `MOSDEPTH` |
| `modules/local/ucsc/bedgraphtobigwig/main.nf` | create | `UCSC_BEDGRAPHTOBIGWIG` |
| `modules/local/{prepare_reference,samtools/faidx,tabix/bgziptabix,bwamem2/index,check_reads,bwamem2/mem,minimap2/align,samtools/flagstat,jbrowse/text_index}/main.nf` | modify | versions emit becomes `tuple val(meta), path('versions.yml')` |
| `modules/local/jbrowse_config/main.nf`, `modules/local/jbrowse_bundle/main.nf` | modify | new staged inputs |
| `bin/qa_common.py` | modify | `level_tag()` |
| `bin/qa_windows.py` | create | window BED from `contigs.json` |
| `bin/qa_bundle.py` | rewrite | schema 3: levels, config, manifest, README, validator |
| `bin/qa_bundle_config.py`, `bin/qa_build_bundle.py` | modify | read levels, displays, coverage, versions |
| `bin/qa_versions.py` | modify | `merge_versions()` |
| `tests/unit/test_common.py`, `test_windows.py` (new), `test_build_bundle.py` (rewrite), `test_versions.py` | modify/create | unit coverage |
| `tests/nf/functions.nf`, `tests/integration/check_functions.py`, `tests/functions.sh` | modify | display params, tag parity |
| `tests/sampling.sh`, `tests/integration/check_sampling.py`, `tests/lib/make_sampling_sam.py` | create | sampling semantics gate |
| `tests/integration/check_display.py` | create | intermediates: windows, levels, BigWigs |
| `tests/integration/check_bundles.py`, `check_rerun.py`, `check_alignments.py`, `check_retarget.py` (new) | modify/create | capstone acceptance |
| `tests/pipeline.sh`, `tests/negatives.sh` | modify | display runs, retarget run, browser step, new negatives |
| `containers/quickalign-browser-test/Dockerfile` | create | JBrowse Web 4.3.0 + Playwright 1.55 |
| `tests/browser/render_bundle.mjs`, `tests/browser/server.mjs` | create | render and assertion driver |
| `tests/lib/make_extreme.py`, `tests/extreme.sh`, `tests/integration/check_extreme.py` | create | extreme-depth acceptance |
| `tests/lib/common.sh` | modify | `qa_in_browser`, image constants |
| `tests/parity.sh`, `tests/integration/compare_bundles.py` | delete | parity retired |
| `README.md`, `tests/README.md`, `CLAUDE.md`, `assets/params.example.yaml` | modify | documentation |

## Tasks

Work on the existing branch `feature/display-density`, created from `main` at `3eceee4` with this plan's commit. The utility image
must exist first (`docker build -t localhost/quickalign-utils:0.1.0 containers/quickalign-utils`).

**Pipeline state between tasks.** Tasks 1–5 keep `tests/pipeline.sh` green. Task 6 rewrites the bundle library,
so the pipeline cannot build bundles again until Task 7 wires the new inputs; between those two tasks, run only
the unit tests. Every task ends with `bash tests/lint.sh` clean.

### Task 1: Display parameters, level tags and their validation

**Files:**
- Modify: `nextflow.config` (params block)
- Modify: `subworkflows/local/utils_quickalign/main.nf` (`validateParams`, new `displayTargets`, `displayPolicy`, `levelTag`)
- Modify: `bin/qa_common.py` (new `level_tag`, `WINDOW_BP`, `WINDOW_STEP_BP`)
- Modify: `tests/unit/test_common.py`
- Modify: `tests/nf/nextflow.config`, `tests/nf/functions.nf`, `tests/functions.sh`, `tests/integration/check_functions.py`
- Modify: `tests/negatives.sh`

**Interfaces:**
- Produces (Groovy, `utils_quickalign`): `displayTargets()` → `List<String>`; `displayPolicy()` →
  `[targets: List<Long>, ceiling: Long, seed: Long]`; `levelTag(Long target)` → `String`.
- Produces (Python, `qa_common`): `level_tag(target: int) -> str`; `WINDOW_BP = 100_000`; `WINDOW_STEP_BP = 10_000`.

- [ ] **Step 1: Write the failing Python tests** (append to `tests/unit/test_common.py`)

```python
import pytest

from qa_common import WINDOW_BP, WINDOW_STEP_BP, level_tag


@pytest.mark.parametrize("target, tag", [
    (1, "1"), (40, "40"), (999, "999"), (1000, "1k"), (1500, "1500"), (500_000, "500k"),
    (1_000_000, "1M"), (1_100_000, "1.1M"), (2_500_000, "2.5M"), (12_300_000, "12.3M"),
    (1_250_000, "1250k"), (999_999_999_999, "999999999999"),
])
def test_level_tag(target, tag):
    assert level_tag(target) == tag


def test_level_tags_are_one_to_one():
    targets = list(range(1, 3000)) + [n * 1000 for n in range(1, 5000)] + [n * 100_000 for n in range(1, 500)]
    tags = [level_tag(t) for t in set(targets)]
    assert len(tags) == len(set(tags))


def test_window_constants():
    assert (WINDOW_BP, WINDOW_STEP_BP) == (100_000, 10_000)
```

- [ ] **Step 2: Run them to see them fail**

Run: `bash tests/unit/run_unit.sh tests/unit/test_common.py`
Expected: FAIL with `ImportError: cannot import name 'WINDOW_BP'`.

- [ ] **Step 3: Implement in `bin/qa_common.py`** (after `RESERVED_TRACK_IDS`)

```python
# Density windows for display sampling (bin/qa_windows.py, bin/qa_bundle.py): a contig of at most WINDOW_BP is
# one window; longer contigs get WINDOW_BP + WINDOW_STEP_BP windows every WINDOW_STEP_BP, so every WINDOW_BP view
# lies inside one window. WINDOW_BP is also the default view's maximum span.
WINDOW_BP = 100_000
WINDOW_STEP_BP = 10_000


def level_tag(target: int) -> str:
    """Display level tag for file names and track IDs (1000000 -> 1M, 2500000 -> 2.5M, 500000 -> 500k, 40 -> 40).

    subworkflows/local/utils_quickalign levelTag() must agree; tests/functions.sh checks it.
    """
    if target % 1_000_000 == 0:
        return f"{target // 1_000_000}M"
    if target >= 1_000_000 and target % 100_000 == 0:
        tenths = target // 100_000
        return f"{tenths // 10}.{tenths % 10}M"
    if target % 1000 == 0:
        return f"{target // 1000}k"
    return str(target)
```

- [ ] **Step 4: Run the unit tests to see them pass**

Run: `bash tests/unit/run_unit.sh tests/unit/test_common.py`
Expected: PASS.

- [ ] **Step 5: Add the params** (`nextflow.config`, after the `sort_memory` block)

```groovy
    // ---- Display tracks (README "Display tracks and coverage") ----
    display_targets = '1000000'   // records overlapping a 100 kb window; comma-separated for several levels (first = default view)
    display_ceiling = 2500000     // no display BAM may exceed this in any window; every target must be below it
    display_seed    = 42          // samtools view --subsample-seed
```

Add the same three lines to `tests/nf/nextflow.config`'s `params` block, plus `tag_targets = null`.

- [ ] **Step 6: Add the Groovy helpers and validation** (`subworkflows/local/utils_quickalign/main.nf`)

Append to `validateParams()`, before its closing brace:

```groovy
    if (!(params.display_ceiling.toString() ==~ /^[1-9][0-9]{0,11}$/)) {
        error("ERROR: --display_ceiling must be a positive integer (records per window)")
    }
    if (!(params.display_seed.toString() ==~ /^[0-9]{1,9}$/)) {
        error("ERROR: --display_seed must be a non-negative integer")
    }
    def targets = displayTargets()
    if (!targets || targets.any { target -> !(target ==~ /^[1-9][0-9]{0,11}$/) }) {
        error("ERROR: --display_targets must be one or more positive integers, comma-separated (e.g. 1000000 or 500000,1000000)")
    }
    if (targets.toSet().size() != targets.size()) {
        error("ERROR: --display_targets must not repeat a value")
    }
    def ceiling = params.display_ceiling.toString() as Long
    def tooHigh = targets.findAll { target -> (target as Long) >= ceiling }
    if (tooHigh) {
        error("ERROR: every --display_targets value must be below --display_ceiling (${ceiling}): ${tooHigh.join(', ')}")
    }
```

Add after `validateParams()`:

```groovy
// --display_targets: a comma-separated string (command line or config) or a list (-params-file YAML).
def displayTargets() {
    def raw = params.display_targets
    def items = raw instanceof List ? raw : raw.toString().split(',').toList()
    return items.collect { item -> item.toString().trim() }
}

// The validated display policy. The targets keep the user's order: the first is the default-view level.
def displayPolicy() {
    return [
        targets: displayTargets().collect { target -> target as Long },
        ceiling: params.display_ceiling.toString() as Long,
        seed   : params.display_seed.toString() as Long,
    ]
}

// Display level tag for file names and track IDs; qa_common.level_tag must agree (tests/functions.sh).
def levelTag(Long target) {
    if (target % 1000000 == 0) {
        return "${target.intdiv(1000000)}M".toString()
    }
    if (target >= 1000000 && target % 100000 == 0) {
        def tenths = target.intdiv(100000)
        return "${tenths.intdiv(10)}.${tenths % 10}M".toString()
    }
    if (target % 1000 == 0) {
        return "${target.intdiv(1000)}k".toString()
    }
    return target.toString()
}
```

- [ ] **Step 7: Report tags and the policy from the functions harness** (`tests/nf/functions.nf`)

Change the include line to
`include { planRun; trackIds; orderedTracks; checkOutdir; displayPolicy; levelTag } from '../../subworkflows/local/utils_quickalign'`
and add before the final `file(params.out...)` line:

```groovy
    if (params.tag_targets) {
        report.level_tags = params.tag_targets.toString().split(',').collect { target -> levelTag(target.trim() as Long) }
    }
    report.display = displayPolicy()
```

- [ ] **Step 8: Drive it from `tests/functions.sh`** (after the `nogff` run)

```bash
TAGS=1,40,999,1000,1500,500000,1000000,1100000,2500000,12300000,1250000,999999999999
fn --tag_targets "$TAGS" --display_targets 500000,1000000 --out tags.json > tags.log 2>&1
printf 'display_targets:\n  - 2000000\n  - 1000000\ndisplay_ceiling: 3000000\ndisplay_seed: 7\n' > display.yaml
fn -params-file display.yaml --out display_yaml.json > display_yaml.log 2>&1
```

Append to `tests/integration/check_functions.py`'s `main()`, before the final print:

```python
    from qa_common import level_tag  # noqa: E402
    tags = load(run, "tags")
    targets = [1, 40, 999, 1000, 1500, 500000, 1000000, 1100000, 2500000, 12300000, 1250000, 999999999999]
    assert tags["level_tags"] == [level_tag(t) for t in targets], tags["level_tags"]
    assert tags["display"] == {"targets": [500000, 1000000], "ceiling": 2500000, "seed": 42}, tags["display"]
    assert load(run, "display_yaml")["display"] == {"targets": [2000000, 1000000], "ceiling": 3000000, "seed": 7}
```

- [ ] **Step 9: Add the parameter negatives** (`tests/negatives.sh`, after `publish_mode`)

```bash
expect_fail targets_value   "ERROR: --display_targets must be one or more positive integers" --input "$FIX/read-groups.tsv" "${REF[@]}" --display_targets 1M
expect_fail targets_repeat  "ERROR: --display_targets must not repeat a value" --input "$FIX/read-groups.tsv" "${REF[@]}" --display_targets 1000,1000
expect_fail targets_ceiling "ERROR: every --display_targets value must be below --display_ceiling (2500000): 2500000" --input "$FIX/read-groups.tsv" "${REF[@]}" --display_targets 1000000,2500000
expect_fail targets_bare    "ERROR: --display_targets must be one or more positive integers" --input "$FIX/read-groups.tsv" "${REF[@]}" --display_targets
expect_fail ceiling_value   "ERROR: --display_ceiling must be a positive integer" --input "$FIX/read-groups.tsv" "${REF[@]}" --display_ceiling 0
expect_fail seed_value      "ERROR: --display_seed must be a non-negative integer" --input "$FIX/read-groups.tsv" "${REF[@]}" --display_seed x
```

- [ ] **Step 10: Run the gates**

Run: `bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh && bash tests/negatives.sh`
Expected: lint clean. Unit PASS. `check_functions: OK`. Every `ok   <name>` line, including the six new
negatives, then `Artifacts: ...` and `RESULTS.txt` = `PASS`.

- [ ] **Step 11: Commit**

```bash
git add nextflow.config subworkflows/local/utils_quickalign/main.nf bin/qa_common.py tests/unit/test_common.py \
    tests/nf tests/functions.sh tests/integration/check_functions.py tests/negatives.sh
git commit -m "feat: display_targets/ceiling/seed params and level tags (Claude Opus 5.5)"
```

### Task 2: Versions travel with the data (#1 M1 and M2)

Fix M1 and M2 on today's bundle before anything else changes it, so the rerun test can prove it on its own.

**Files:**
- Modify (versions emit only): `modules/local/prepare_reference/main.nf`, `modules/local/samtools/faidx/main.nf`,
  `modules/local/tabix/bgziptabix/main.nf`, `modules/local/bwamem2/index/main.nf`, `modules/local/check_reads/main.nf`,
  `modules/local/bwamem2/mem/main.nf`, `modules/local/minimap2/align/main.nf`, `modules/local/samtools/flagstat/main.nf`,
  `modules/local/jbrowse/text_index/main.nf`
- Modify: `subworkflows/local/prepare_references.nf`, `subworkflows/local/align_reads.nf`,
  `subworkflows/local/build_bundles.nf`, `workflows/quickalign.nf`, `modules/local/jbrowse_bundle/main.nf`
- Modify: `bin/qa_versions.py`, `bin/qa_build_bundle.py`
- Modify: `tests/unit/test_versions.py`, `tests/unit/test_build_bundle.py` (staging only)
- Modify: `tests/integration/check_rerun.py`, `tests/integration/check_bundles.py`

**Interfaces:**
- Produces: `PREPARE_REFERENCES.out.assets` = `[rmeta, fasta, fai, gff|[], tbi|[], contigs.json, List<versions.yml>]`.
  `ALIGN_READS.out.tracks` = `[tmeta, bam, bai, flagstat, List<versions.yml>]`. Both subworkflows keep a flat
  `versions` emit of files for `DUMP_SOFTWARE_VERSIONS`.
- Produces: `qa_versions.merge_versions(texts: Iterable[str]) -> dict[str, dict[str, str]]`.
- `JBROWSE_BUNDLE` stages versions at `inputs/versions/v*.yml`; `inputs/upstream_versions.yml` no longer exists.

- [ ] **Step 1: Write the failing unit test** (`tests/unit/test_versions.py`)

```python
from qa_versions import merge_versions, tool_versions


def test_merge_versions_combines_processes_across_files():
    merged = merge_versions([
        '"A":\n    samtools: 1.22.1\n',
        '"B":\n    samtools: 1.23.1\n    minimap2: 2.31\n',
        '"A":\n    samtools: 1.22.1\n',
    ])
    assert tool_versions(merged) == {"minimap2": "2.31", "samtools": "1.22.1, 1.23.1"}
```

Run: `bash tests/unit/run_unit.sh tests/unit/test_versions.py`
Expected: FAIL, `ImportError: cannot import name 'merge_versions'`.

- [ ] **Step 2: Implement `merge_versions`** (`bin/qa_versions.py`), and use it in `main()`

```python
def merge_versions(texts: Iterable[str]) -> dict[str, dict[str, str]]:
    """Merge versions.yml texts: one entry per process, tools unioned."""
    merged: dict[str, dict[str, str]] = {}
    for text in texts:
        for process, tools in parse_versions(text).items():
            merged.setdefault(process, {}).update(tools)
    return merged
```

Add `from collections.abc import Iterable`. In `main()` replace the loop that builds `merged` with
`merged = merge_versions(path.read_text(encoding="utf-8") for path in args.inputs)`.

- [ ] **Step 3: Read versions from `inputs/versions/` in the builder** (`bin/qa_build_bundle.py`)

Replace
`versions = tool_versions(parse_versions((staged / "upstream_versions.yml").read_text(encoding="utf-8")))` with:

```python
    version_files = sorted((staged / "versions").glob("*.yml"))
    if not version_files:
        raise ValidationError("No versions.yml files were staged for this bundle")
    versions = tool_versions(merge_versions(path.read_text(encoding="utf-8") for path in version_files))
```

Import `merge_versions` instead of `parse_versions`.

In `tests/unit/test_build_bundle.py`'s `stage()`, rename the staged file `upstream_versions.yml` to
`versions/v1.yml`, and write the annotated case's `JBROWSE_TEXT_INDEX` entry as a second file, `versions/v2.yml`,
instead of appending it. Add this test:

```python
def test_manifest_tool_versions_merge_every_staged_file(tmp_path):
    out, _ = build(tmp_path)
    assert validate_bundle(out)["tool_versions"] == {"bwa-mem2": "2.2.1", "jbrowse": "4.3.0", "samtools": "1.22.1"}
```

Run: `bash tests/unit/run_unit.sh`
Expected: PASS.

- [ ] **Step 4: Emit versions with their meta** (the nine modules listed under Files)

In each file, replace the output line that ends `emit: versions` (currently `path 'versions.yml', ... emit: versions`)
with:

```groovy
    tuple val(meta), path('versions.yml'), emit: versions
```

keeping the column alignment of the neighbouring output lines. No other line in these modules changes.

- [ ] **Step 5: Group reference-preparation versions per reference** (`subworkflows/local/prepare_references.nf`)

Replace everything from `ch_assets = ...` to the end of the `emit:` block with:

```groovy
    // Each reference's preparation versions, as one list: PREPARE_REFERENCE and SAMTOOLS_FAIDX always,
    // TABIX_BGZIPTABIX when annotated, BWAMEM2_INDEX when it receives Illumina reads. A wrong count
    // would drop the group, and the failOnMismatch join below turns that into a failed run.
    ch_ref_versions = PREPARE_REFERENCE.out.versions
        .mix(SAMTOOLS_FAIDX.out.versions, TABIX_BGZIPTABIX.out.versions, BWAMEM2_INDEX.out.versions)
        .map { meta, versions ->
            [groupKey(meta.id, 2 + (meta.has_gff ? 1 : 0) + (meta.id in bwa_references ? 1 : 0)), versions]
        }
        .groupTuple()
        .map { key, versions -> [key.toString(), versions] }

    ch_assets = PREPARE_REFERENCE.out.fasta
        .join(SAMTOOLS_FAIDX.out.fai)
        .join(ch_annotation)
        .join(PREPARE_REFERENCE.out.contigs)
        .map { meta, fasta, fai, gff, tbi, contigs -> [meta.id, meta, fasta, fai, gff, tbi, contigs] }
        .join(ch_ref_versions, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, meta, fasta, fai, gff, tbi, contigs, versions -> [meta, fasta, fai, gff, tbi, contigs, versions] }

    ch_versions = PREPARE_REFERENCE.out.versions
        .mix(SAMTOOLS_FAIDX.out.versions, TABIX_BGZIPTABIX.out.versions, BWAMEM2_INDEX.out.versions)
        .map { _meta, versions -> versions }

    emit:
    fasta     = PREPARE_REFERENCE.out.fasta   // [rmeta, assembly.fasta]
    fai       = SAMTOOLS_FAIDX.out.fai        // [rmeta, assembly.fasta.fai]
    bwa_index = BWAMEM2_INDEX.out.index       // [rmeta, bwamem2/]
    assets    = ch_assets                     // [rmeta, fasta, fai, gff.gz|[], tbi|[], contigs.json, [versions.yml]]
    versions  = ch_versions                   // versions.yml files (run-wide collation only)
```

- [ ] **Step 6: Carry versions per track** (`subworkflows/local/align_reads.nf`)

Replace the body from `CHECK_READS(ch_read_groups)` to the end of `emit:` with:

```groovy
    CHECK_READS(ch_read_groups)
    ch_checked = ch_read_groups
        .join(CHECK_READS.out.report, failOnMismatch: true, failOnDuplicate: true)
        .join(CHECK_READS.out.versions, failOnMismatch: true, failOnDuplicate: true)
        .map { gmeta, reads, _report, versions -> [gmeta.track_id, gmeta, reads, versions] }

    // One element per (read group, assigned reference). A read group's check versions go with each of its tracks.
    ch_pairs = ch_assignments
        .combine(ch_checked, by: 0)
        .map { _trackId, refId, gmeta, reads, versions -> [refId, gmeta, reads, versions] }
        .combine(ch_fasta.map { rmeta, fasta -> [rmeta.id, fasta] }, by: 0)
        .map { refId, gmeta, reads, versions, fasta ->
            [gmeta + [id: "${refId}.${gmeta.track_id}".toString(), reference: refId], reads, fasta, versions]
        }
    ch_check_versions = ch_pairs.map { tmeta, _reads, _fasta, versions -> [tmeta.id, versions] }
    ch_branched = ch_pairs
        .map { tmeta, reads, fasta, _versions -> [tmeta, reads, fasta] }
        .branch { tmeta, _reads, _fasta ->
            illumina: tmeta.technology == 'illumina'
            nanopore: true
        }

    ch_bwa_input = ch_branched.illumina
        .map { tmeta, reads, _fasta -> [tmeta.reference, tmeta, reads] }
        .combine(ch_bwa_index.map { rmeta, index -> [rmeta.id, index] }, by: 0)
        .map { _refId, tmeta, reads, index -> [tmeta, reads, index] }
    BWAMEM2_MEM(ch_bwa_input)
    MINIMAP2_ALIGN(ch_branched.nanopore)

    ch_bam = BWAMEM2_MEM.out.bam.mix(MINIMAP2_ALIGN.out.bam)
    SAMTOOLS_FLAGSTAT(ch_bam)
    ch_aligner_versions = BWAMEM2_MEM.out.versions.mix(MINIMAP2_ALIGN.out.versions)

    ch_tracks = ch_bam
        .map { tmeta, bam, bai -> [tmeta.id, tmeta, bam, bai] }
        .join(SAMTOOLS_FLAGSTAT.out.flagstat.map { tmeta, flagstat -> [tmeta.id, flagstat] }, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_check_versions, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_aligner_versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .join(SAMTOOLS_FLAGSTAT.out.versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, tmeta, bam, bai, flagstat, checkVersions, alignVersions, flagstatVersions ->
            [tmeta, bam, bai, flagstat, [checkVersions, alignVersions, flagstatVersions]]
        }

    ch_versions = CHECK_READS.out.versions
        .mix(BWAMEM2_MEM.out.versions, MINIMAP2_ALIGN.out.versions, SAMTOOLS_FLAGSTAT.out.versions)
        .map { _meta, versions -> versions }

    emit:
    tracks   = ch_tracks     // [tmeta, bam, bai, flagstat, [versions.yml]]
    versions = ch_versions   // versions.yml files (run-wide collation only)
```

- [ ] **Step 7: Bundles use their own reference's versions** (`subworkflows/local/build_bundles.nf`)

- In `take:`, drop `ch_versions_in`.
- Document `ch_assets` as `[rmeta, fasta, fai, gff.gz|[], tbi|[], contigs.json, [versions.yml]]` and `ch_tracks`
  as `[tmeta, bam, bai, flagstat, [versions.yml]]`.
- Replace the code from `ch_grouped = ...` down to, but not including, `ch_zip = channel.empty()` with:

```groovy
    ch_grouped = ch_tracks
        .map { tmeta, bam, bai, flagstat, versions ->
            [groupKey(tmeta.reference, bundleMeta[tmeta.reference].n_tracks),
             tmeta + [order: track_order[tmeta.track_id]], bam, bai, flagstat, versions]
        }
        .groupTuple()
        .map { key, tmetas, bams, bais, flagstats, versions ->
            [key.toString(), tmetas, bams, bais, flagstats, versions.flatten()]
        }

    // [bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats, versions]; `inputs` is the bundle inputs JSON.
    ch_bundle = ch_assets
        .map { rmeta, fasta, fai, gff, tbi, contigs, versions ->
            [rmeta.id, bundleMeta[rmeta.id], fasta, fai, gff, tbi, contigs, versions]
        }
        .join(ch_grouped, by: 0, failOnMismatch: true, failOnDuplicate: true)
        .map { _refId, bmeta, fasta, fai, gff, tbi, contigs, refVersions, tmetas, bams, bais, flagstats, trackVersions ->
            def inputs = [
                prefix    : bmeta.prefix,
                reference : [id: bmeta.id, display_name: bmeta.fasta_name, order: bmeta.order],
                annotation: bmeta.has_gff ? [display_name: bmeta.gff_name] : null,
                tracks    : orderedTracks(tmetas),
                run       : run,
            ]
            [bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats, refVersions + trackVersions]
        }

    JBROWSE_CONFIG(ch_bundle.map { bmeta, inputs, _fasta, _fai, _gff, _tbi, contigs, _bams, _bais, _flagstats, _versions ->
        [bmeta, inputs, contigs]
    })

    ch_config = JBROWSE_CONFIG.out.config
        .join(ch_bundle.map { bmeta, _inputs, _fasta, _fai, gff, tbi, _contigs, _bams, _bais, _flagstats, _versions -> [bmeta, gff, tbi] })
        .branch { bmeta, _config, _gff, _tbi ->
            annotated: bmeta.has_gff
            unannotated: true
        }
    JBROWSE_TEXT_INDEX(ch_config.annotated)
    ch_indexed = JBROWSE_TEXT_INDEX.out.index
        .mix(ch_config.unannotated.map { bmeta, config, _gff, _tbi -> [bmeta, config, []] })
    // The JBrowse CLI's version belongs only to annotated bundles, whose text index it built.
    ch_index_versions = JBROWSE_TEXT_INDEX.out.versions
        .map { bmeta, versions -> [bmeta, [versions]] }
        .mix(ch_config.unannotated.map { bmeta, _config, _gff, _tbi -> [bmeta, []] })

    JBROWSE_BUNDLE(
        ch_bundle
            .join(ch_indexed, failOnMismatch: true, failOnDuplicate: true)
            .join(ch_index_versions, failOnMismatch: true, failOnDuplicate: true)
            .map { bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats, versions, config, trix, indexVersions ->
                [bmeta, inputs, fasta, fai, gff, tbi, contigs, config, trix, bams, bais, flagstats, versions + indexVersions]
            },
        jbrowse_assets
    )
```

Change `ch_versions = JBROWSE_CONFIG.out.versions.mix(JBROWSE_TEXT_INDEX.out.versions, JBROWSE_BUNDLE.out.versions)`
to map the tuple emit to files:
`ch_versions = JBROWSE_CONFIG.out.versions.mix(JBROWSE_TEXT_INDEX.out.versions.map { _meta, versions -> versions }, JBROWSE_BUNDLE.out.versions)`.
Update the header comment: the old wording says bundles record run-wide upstream versions. Replace it with
"each bundle records the versions of the tasks that produced its own reference and tracks (#1 M1), and waits
only for them (#1 M2)".

- [ ] **Step 8: Stage the list in `JBROWSE_BUNDLE`** (`modules/local/jbrowse_bundle/main.nf`)

Remove the separate input `path(upstream_versions, stageAs: 'inputs/upstream_versions.yml')`, and append to the
end of the tuple, after `flagstats`:

```groovy
          path(flagstats, stageAs: 'inputs/alignments/*'),
          path(versions,  stageAs: 'inputs/versions/v*.yml')
    path(assets,            stageAs: 'inputs/jbrowse_assets')
```

- [ ] **Step 9: Rewire the workflow** (`workflows/quickalign.nf`)

Replace `ch_upstream_versions = ...` and the `BUILD_BUNDLES(...)` call with:

```groovy
    BUILD_BUNDLES(
        PREPARE_REFERENCES.out.assets,
        ALIGN_READS.out.tracks,
        file("${projectDir}/assets/jbrowse", glob: false),
        plan.bundles,
        plan.track_order
    )
```

and give `DUMP_SOFTWARE_VERSIONS`
`PREPARE_REFERENCES.out.versions.mix(ALIGN_READS.out.versions, BUILD_BUNDLES.out.versions, MAPPING_SUMMARY.out.versions)`
before `.collectFile(...)`.

- [ ] **Step 10: Extend the rerun check (M2)** (`tests/integration/check_rerun.py`)

After the `configs` assertion, add:

```python
    # M2: each bundle depends only on its own reference, so refB's and refC's bundles and ZIPs are reused.
    for process in ("JBROWSE_BUNDLE", "ZIP_BUNDLE"):
        statuses = {name.split(" (")[1].rstrip(")"): status for proc, name, status in rows if proc == process}
        assert statuses == {"refA": "COMPLETED", "refB": "CACHED", "refC": "CACHED"}, (process, statuses)
```

- [ ] **Step 11: Assert per-reference tool versions (M1)** (`tests/integration/check_bundles.py`)

Add at module level:

```python
# M1: a bundle lists only tools that touched its reference (refB is Nanopore-only; refC is Illumina-only and unannotated).
MUST_LIST = {"refA": {"bwa-mem2", "minimap2", "jbrowse"}, "refB": {"minimap2", "jbrowse"}, "refC": {"bwa-mem2"}}
MUST_NOT_LIST = {"refA": set(), "refB": {"bwa-mem2"}, "refC": {"minimap2", "jbrowse"}}
```

In `main()`, inside the `for ref, tracks in REF_TRACKS.items():` loop, after `check_bundle(...)`, capture the
manifest (`manifest = check_bundle(...)`) and add:

```python
        tools = set(manifest["tool_versions"])
        assert MUST_LIST[ref] <= tools and not (MUST_NOT_LIST[ref] & tools), (ref, sorted(tools))
        if ref == "refC":
            assert manifest["jbrowse"]["cli_version"] == "not used", manifest["jbrowse"]
            assert manifest["tool_versions"]["samtools"] == "1.22.1", manifest["tool_versions"]
```

- [ ] **Step 12: Run the gates**

Run: `bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/pipeline.sh`
Expected: lint clean; unit PASS; `check_bundles: OK`, `check_rerun: OK`, `RESULTS.txt` = `PASS`. Cite the
`Artifacts:` path in the commit's handoff note.

- [ ] **Step 13: Commit**

```bash
git add modules subworkflows workflows bin/qa_versions.py bin/qa_build_bundle.py tests/unit tests/integration
git commit -m "fix: bundles record and wait for only their own reference's tasks (#1 M1, M2) (Claude Opus 5.5)"
```

### Task 3: Sampling-semantics gate (`tests/sampling.sh`)

The real-data check (Evidence, D3) covered supplementary records but had no secondary ones, and minimap2 emits
secondary alignments. This gate proves the assumption the display design rests on: the samtools 1.22.1 image
selects **templates**, whatever the record type, and levels sampled with one seed are nested.

**Files:**
- Create: `tests/lib/make_sampling_sam.py`, `tests/integration/check_sampling.py`, `tests/sampling.sh`
- Modify: `tests/README.md` (add the entry; the text is in Task 10, Step 4)

**Interfaces:** none consumed or produced by other tasks.

- [ ] **Step 1: The generator** (`tests/lib/make_sampling_sam.py`)

```python
#!/usr/bin/env python3
"""Synthetic SAM for tests/sampling.sh: 20,000 paired templates on one 50 kb contig. One in five has a
supplementary record and one in five has two secondary records, so sampling can be checked per record class."""
import random
import sys

LENGTH = 50_000
rng = random.Random(20260925)
ref = "".join(rng.choice("ACGT") for _ in range(LENGTH))
out = sys.stdout
out.write(f"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:syn\tLN:{LENGTH}\n")


def record(name, flag, pos, mate_pos, tlen, length=100):
    seq = ref[pos - 1:pos - 1 + length]
    out.write(f"{name}\t{flag}\tsyn\t{pos}\t60\t{length}M\t=\t{mate_pos}\t{tlen}\t{seq}\t{'F' * length}\n")


for n in range(20_000):
    name = f"t{n}"
    start = rng.randrange(1, LENGTH - 600)
    mate = start + 250
    record(name, 99, start, mate, 350)
    record(name, 147, mate, start, -350)
    if n % 5 == 1:
        record(name, 2048 | 65, rng.randrange(1, LENGTH - 200), mate, 0, 50)
    if n % 5 == 2:
        for _ in range(2):
            record(name, 256 | 67, rng.randrange(1, LENGTH - 200), mate, 0)
```

- [ ] **Step 2: The check** (`tests/integration/check_sampling.py`)

```python
#!/usr/bin/env python3
"""tests/sampling.sh: seeded samtools --subsample keeps whole templates (every record class) and nests levels.
Input: DIR holding source.tsv and p<fraction>.tsv files of `QNAME<TAB>FLAG` lines (samtools view | cut -f1,2)."""
import sys
from collections import Counter, defaultdict
from pathlib import Path

FRACTIONS = ("0.10", "0.20", "0.40")


def classes(path: Path) -> dict[str, Counter]:
    by_name: dict[str, Counter] = defaultdict(Counter)
    for line in path.read_text().splitlines():
        name, flag = line.split("\t")
        flag = int(flag)
        kind = "supplementary" if flag & 0x800 else "secondary" if flag & 0x100 else "primary"
        by_name[name][kind] += 1
    return by_name


def main(run_dir: str) -> None:
    run = Path(run_dir)
    source = classes(run / "source.tsv")
    totals = Counter()
    for counts in source.values():
        totals.update(counts)
    assert totals["secondary"] > 0 and totals["supplementary"] > 0, totals
    samples = {f: classes(run / f"p{f}.tsv") for f in FRACTIONS}
    for fraction, sample in samples.items():
        broken = [name for name, counts in sample.items() if counts != source[name]]
        assert not broken, (fraction, len(broken), broken[:5])
        print(f"p={fraction}: {len(sample)} templates, all complete")
    names = [set(samples[f]) for f in FRACTIONS]
    assert names[0] <= names[1] <= names[2], "levels sampled with one seed must be nested"
    print(f"check_sampling: OK (source {dict(totals)})")


if __name__ == "__main__":
    main(sys.argv[1])
```

- [ ] **Step 3: The script** (`tests/sampling.sh`)

```bash
#!/usr/bin/env bash
# Sampling semantics (issue #2): seeded samtools view --subsample in the pinned samtools 1.22.1 image keeps
# every record of a kept template (primary, secondary, supplementary) and nests levels sampled with one seed.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
RUN="$(qa_start_run 'unit: samtools --subsample template and nesting semantics' sampling)"
cd "$RUN"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_sampling_sam.py" > source.sam
qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -c '
    set -euo pipefail
    samtools sort -o source.bam source.sam
    samtools view source.bam | cut -f1,2 > source.tsv
    for p in 0.10 0.20 0.40; do
        samtools view --subsample-seed 42 --subsample "$p" -b -o "p$p.bam" source.bam
        samtools view "p$p.bam" | cut -f1,2 > "p$p.tsv"
    done'
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_sampling.py" "$RUN" | tee check_sampling.log
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
```

- [ ] **Step 4: Run it**

Run: `bash tests/sampling.sh`
Expected: three `p=... all complete` lines, then `check_sampling: OK (source {...'secondary': 8000...})`, and
`RESULTS.txt` = `PASS`. If the check fails, **stop and report**: the display design assumes this behaviour, and
the fix is a design decision, not a code change.

- [ ] **Step 5: Commit**

```bash
git add tests/lib/make_sampling_sam.py tests/integration/check_sampling.py tests/sampling.sh
git commit -m "test: samtools --subsample keeps whole templates and nests levels (Claude Opus 5.5)"
```

### Task 4: Density windows and display levels (`DISPLAY_WINDOWS`, `SAMTOOLS_DENSITY`, `SAMTOOLS_DISPLAY`)

**Files:**
- Create: `bin/qa_windows.py`, `tests/unit/test_windows.py`
- Create: `modules/local/display_windows/main.nf`, `modules/local/samtools/density/main.nf`, `modules/local/samtools/display/main.nf`
- Create: `subworkflows/local/display_tracks.nf`
- Create: `tests/integration/check_display.py`
- Modify: `subworkflows/local/prepare_references.nf`, `workflows/quickalign.nf`, `conf/modules.config`, `conf/test.config`
- Modify: `tests/pipeline.sh`, `tests/integration/check_rerun.py`, `tests/negatives.sh`

**Interfaces:**
- Consumes: `levelTag`, `displayPolicy` (Task 1); `ALIGN_READS.out.tracks`, `PREPARE_REFERENCES` (Task 2).
- Produces:
  - `qa_windows.windows(contigs: list[tuple[str, int]]) -> list[tuple[str, int, int]]`
  - `PREPARE_REFERENCES.out.windows` = `[rmeta, <ref>.windows.bed]`
  - `DISPLAY_TRACKS(ch_tracks, ch_windows, targets)` (Task 5 adds `ch_fai` as the third input) → `tracks` =
    `[tmeta, bam, bai, flagstat, List<level.tsv>, List<display bam/bai>, List<versions.yml>]` (Task 5 inserts the
    BigWig after the display list), plus a flat `versions` emit
  - level records `<track>.<tag>.level.tsv` in the format in *Design, Display levels*
  - intermediates under `intermediates/display/<ref>/`: `<track>.windows.tsv`, `<track>.<tag>.level.tsv`, and
    `display/<track>.<tag>.bam(.bai)`

- [ ] **Step 1: Failing window tests** (`tests/unit/test_windows.py`)

```python
import pytest

from qa_common import ValidationError
from qa_windows import windows


def test_contigs_up_to_one_window_are_whole():
    assert windows([("a", 1), ("b", 99_999), ("c", 100_000)]) == [("a", 0, 1), ("b", 0, 99_999), ("c", 0, 100_000)]


def test_just_over_one_window():
    assert windows([("c", 100_001)]) == [("c", 0, 100_001)]


@pytest.mark.parametrize("length", [100_001, 109_999, 110_000, 110_001, 200_000, 234_567])
def test_every_100_kb_view_lies_inside_one_window(length):
    rows = windows([("x", length)])
    assert all(name == "x" and 0 <= start < end <= length for name, start, end in rows)
    views = list(range(0, length - 100_000 + 1, 997)) + [length - 100_000]
    for x in views:
        assert any(start <= x and x + 100_000 <= end for _, start, end in rows), (length, x)


def test_windows_follow_contig_order_and_names_are_untouched():
    rows = windows([("chr1:alt{1}", 50), ("b", 20)])
    assert [name for name, _, _ in rows] == ["chr1:alt{1}", "b"]


def test_rejects_an_empty_contig():
    with pytest.raises(ValidationError, match="has no bases"):
        windows([("z", 0)])
```

Run: `bash tests/unit/run_unit.sh tests/unit/test_windows.py`
Expected: FAIL, `ModuleNotFoundError: No module named 'qa_windows'`.

- [ ] **Step 2: Implement `bin/qa_windows.py`** (and `chmod +x` it)

```python
#!/usr/bin/env python3
"""Write one reference's density windows as BED (0-based, half-open), in contig order.

A contig of at most WINDOW_BP is one window. A longer contig gets WINDOW_BP + WINDOW_STEP_BP windows every
WINDOW_STEP_BP, clipped at its end, so every WINDOW_BP view lies inside one window and a window's count never
undercounts a view. SAMTOOLS_DENSITY and SAMTOOLS_DISPLAY count records over these windows.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from qa_common import WINDOW_BP, WINDOW_STEP_BP, ValidationError, run_cli


def windows(contigs: list[tuple[str, int]]) -> list[tuple[str, int, int]]:
    rows: list[tuple[str, int, int]] = []
    for name, length in contigs:
        if length < 1:
            raise ValidationError(f"Contig {name!r} has no bases")
        if length <= WINDOW_BP:
            rows.append((name, 0, length))
            continue
        for start in range(0, length - WINDOW_BP + 1, WINDOW_STEP_BP):
            rows.append((name, start, min(start + WINDOW_BP + WINDOW_STEP_BP, length)))
    return rows


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contigs", type=Path, required=True, help="contigs.json from PREPARE_REFERENCE")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    contigs = [(str(name), int(length)) for name, length in json.loads(args.contigs.read_text(encoding="utf-8"))]
    args.out.write_text("".join(f"{name}\t{start}\t{end}\n" for name, start, end in windows(contigs)), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
```

Run: `bash tests/unit/run_unit.sh tests/unit/test_windows.py`
Expected: PASS.

- [ ] **Step 3: `DISPLAY_WINDOWS`** (`modules/local/display_windows/main.nf`)

```groovy
process DISPLAY_WINDOWS {
    tag "${meta.id}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    tuple val(meta), path(contigs, stageAs: 'input/contigs.json')

    output:
    tuple val(meta), path("${meta.id}.windows.bed"), emit: windows
    tuple val(meta), path('versions.yml'),          emit: versions

    script:
    """
    qa_windows.py --contigs input/contigs.json --out '${meta.id}.windows.bed'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
```

- [ ] **Step 4: `SAMTOOLS_DENSITY`** (`modules/local/samtools/density/main.nf`)

```groovy
process SAMTOOLS_DENSITY {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'

    input:
    tuple val(meta), path(bam), path(bai), path(windows, stageAs: 'input/windows.bed')

    output:
    tuple val(meta), path("${meta.track_id}.windows.tsv"), emit: windows
    tuple val(meta), path('versions.yml'),                 emit: versions

    script:
    """
    set -euo pipefail
    # Every record overlapping each window, whatever its flags: -g 0x704 clears bedcov's default
    # UNMAP/SECONDARY/QCFAIL/DUP filter, so the count equals samtools view -c, the records JBrowse
    # decodes. A BED (no region strings) keeps any contig name safe. Columns: contig, start, end, count.
    samtools bedcov -c -g 0x704 input/windows.bed ${bam} | cut -f1-3,5 > ${meta.track_id}.windows.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}
```

- [ ] **Step 5: `SAMTOOLS_DISPLAY`** (`modules/local/samtools/display/main.nf`)

```groovy
process SAMTOOLS_DISPLAY {
    tag "${meta.id}:${meta.tag}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'

    input:
    // meta = tmeta + [target: Long, tag: levelTag(target)]; the seed and ceiling come from task.ext.
    tuple val(meta), path(bam), path(bai), path(windows, stageAs: 'input/windows.bed'), path(counts, stageAs: 'input/windows.tsv')

    output:
    tuple val(meta), path("${meta.track_id}.${meta.tag}.level.tsv"), path('display/*', arity: '0..*'), emit: level
    tuple val(meta), path('versions.yml'),                                                              emit: versions

    script:
    def threads = Math.max(0, (task.cpus as int) - 1)
    def prefix = "${meta.track_id}.${meta.tag}"
    """
    set -euo pipefail
    mkdir display
    # The first row with the largest count, so ties break in BED order and the result is deterministic.
    densest() { awk -F'\\t' 'NR == 1 || \$4 > max { max = \$4; row = \$0 } END { print row }' "\$1"; }
    IFS=\$'\\t' read -r src_contig src_start src_end src_count <<< "\$(densest input/windows.tsv)"
    {
        printf 'track_id\\t%s\\ntarget\\t%s\\nceiling\\t%s\\nseed\\t%s\\n' '${meta.track_id}' '${meta.target}' '${task.ext.ceiling}' '${task.ext.seed}'
        printf 'source_contig\\t%s\\nsource_start\\t%s\\nsource_end\\t%s\\nsource_count\\t%s\\n' \\
            "\$src_contig" "\$src_start" "\$src_end" "\$src_count"
    } > level.tmp
    if [ "\$src_count" -le ${meta.target} ]; then
        printf 'status\\tnot_needed\\n' >> level.tmp
    else
        p=\$(awk -v t=${meta.target} -v d="\$src_count" 'BEGIN { printf "%.10f", t / d }')
        out=display/${prefix}.bam
        # Selection hashes the read name: a template's records are kept or dropped together, and
        # levels sampled with one seed are nested (tests/sampling.sh).
        samtools view -@ ${threads} --subsample-seed ${task.ext.seed} --subsample "\$p" -b -o "\$out" ${bam}
        samtools index "\$out" "\$out.bai"
        samtools bedcov -c -g 0x704 input/windows.bed "\$out" | cut -f1-3,5 > display.windows.tsv
        IFS=\$'\\t' read -r d_contig d_start d_end d_count <<< "\$(densest display.windows.tsv)"
        if [ "\$d_count" -gt ${task.ext.ceiling} ]; then
            echo "quickalign: display level ${meta.tag} of ${meta.track_id} (reference ${meta.reference}) has \$d_count records in \$d_contig:\$((d_start + 1))-\$d_end, above --display_ceiling ${task.ext.ceiling}; lower --display_targets" >&2
            exit 1
        fi
        {
            printf 'status\\tbuilt\\nprobability\\t%s\\ndisplay_records\\t%s\\n' "\$p" "\$(samtools view -c "\$out")"
            printf 'display_contig\\t%s\\ndisplay_start\\t%s\\ndisplay_end\\t%s\\ndisplay_count\\t%s\\n' \\
                "\$d_contig" "\$d_start" "\$d_end" "\$d_count"
        } >> level.tmp
    fi
    mv level.tmp ${prefix}.level.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}
```

- [ ] **Step 6: Windows per reference** (`subworkflows/local/prepare_references.nf`)

- Include `DISPLAY_WINDOWS` from `'../../modules/local/display_windows/main'`.
- After `BWAMEM2_INDEX(...)`, add `DISPLAY_WINDOWS(PREPARE_REFERENCE.out.contigs)`.
- Add `DISPLAY_WINDOWS.out.versions` to **both** `.mix(...)` lists (`ch_ref_versions` and `ch_versions`).
- Change the group size to `3 + (meta.has_gff ? 1 : 0) + (meta.id in bwa_references ? 1 : 0)`, and change the
  comment above it to list `DISPLAY_WINDOWS` among the always-present steps.
- Add the emit `windows = DISPLAY_WINDOWS.out.windows   // [rmeta, <ref>.windows.bed]`.

- [ ] **Step 7: The subworkflow** (`subworkflows/local/display_tracks.nf`)

```groovy
/*
 * Per track: count records per density window (SAMTOOLS_DENSITY), then sample one display BAM per
 * --display_targets value that the track exceeds (SAMTOOLS_DISPLAY; a target the track is already
 * below yields a `not_needed` level record and no BAM). Each track's versions files travel with it
 * (#1 M1/M2). README "Display tracks and coverage" describes the policy.
 */
include { levelTag         } from './utils_quickalign'
include { SAMTOOLS_DENSITY } from '../../modules/local/samtools/density/main'
include { SAMTOOLS_DISPLAY } from '../../modules/local/samtools/display/main'

workflow DISPLAY_TRACKS {
    take:
    ch_tracks   // [tmeta, bam, bai, flagstat, [versions.yml]]
    ch_windows  // [rmeta, <ref>.windows.bed]
    targets     // List<Long>: --display_targets in the user's order

    main:
    ch_bam = ch_tracks
        .map { tmeta, bam, bai, _flagstat, _versions -> [tmeta.reference, tmeta, bam, bai] }
        .combine(ch_windows.map { rmeta, bed -> [rmeta.id, bed] }, by: 0)
        .map { _refId, tmeta, bam, bai, bed -> [tmeta, bam, bai, bed] }
    SAMTOOLS_DENSITY(ch_bam)

    SAMTOOLS_DISPLAY(
        ch_bam
            .join(SAMTOOLS_DENSITY.out.windows, failOnMismatch: true, failOnDuplicate: true)
            .combine(channel.fromList(targets))
            .map { tmeta, bam, bai, bed, counts, target ->
                [tmeta + [target: target, tag: levelTag(target)], bam, bai, bed, counts]
            }
    )

    // Regroup each track's levels: exactly one per target.
    def nTargets = targets.size()
    ch_levels = SAMTOOLS_DISPLAY.out.level
        .map { lmeta, tsv, files -> [groupKey(lmeta.id, nTargets), tsv, files] }
        .groupTuple()
        .map { key, tsvs, files -> [key.toString(), tsvs, files.flatten()] }
    ch_level_versions = SAMTOOLS_DISPLAY.out.versions
        .map { lmeta, versions -> [groupKey(lmeta.id, nTargets), versions] }
        .groupTuple()
        .map { key, versions -> [key.toString(), versions] }

    ch_out = ch_tracks
        .map { tmeta, bam, bai, flagstat, versions -> [tmeta.id, tmeta, bam, bai, flagstat, versions] }
        .join(SAMTOOLS_DENSITY.out.versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_levels, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_level_versions, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, tmeta, bam, bai, flagstat, versions, densityVersions, levels, displays, levelVersions ->
            [tmeta, bam, bai, flagstat, levels, displays, versions + [densityVersions] + levelVersions]
        }

    ch_versions = SAMTOOLS_DENSITY.out.versions
        .mix(SAMTOOLS_DISPLAY.out.versions)
        .map { _meta, versions -> versions }

    emit:
    tracks   = ch_out        // [tmeta, bam, bai, flagstat, [level.tsv], [display bam/bai], [versions.yml]]
    versions = ch_versions   // versions.yml files (run-wide collation only)
}
```

- [ ] **Step 8: Wire it** (`workflows/quickalign.nf`)

- Include `displayPolicy` alongside `planRun; checkOutdir`.
- Include `DISPLAY_TRACKS` from `'../subworkflows/local/display_tracks'`.
- After `ALIGN_READS(...)`, add:

```groovy
    def display = displayPolicy()
    DISPLAY_TRACKS(ALIGN_READS.out.tracks, PREPARE_REFERENCES.out.windows, display.targets)
```

- Pass `BUILD_BUNDLES` this second argument **for now**; Task 7 replaces it:
  `DISPLAY_TRACKS.out.tracks.map { tmeta, bam, bai, flagstat, _levels, _displays, versions -> [tmeta, bam, bai, flagstat, versions] }`.
- Add `DISPLAY_TRACKS.out.versions` to the `DUMP_SOFTWARE_VERSIONS` mix.

- [ ] **Step 9: Config** (`conf/modules.config`, `conf/test.config`)

In `modules.config`:
- add `DISPLAY_WINDOWS` to the `withName: 'PREPARE_REFERENCE|SAMTOOLS_FAIDX|TABIX_BGZIPTABIX|BWAMEM2_INDEX'`
  selector;
- then add:

```groovy
    withName: 'SAMTOOLS_DISPLAY' {
        // Custom ext keys (not ext.args), because the module records both values in its level file.
        ext.seed    = { params.display_seed }
        ext.ceiling = { params.display_ceiling }
    }
    withName: 'SAMTOOLS_DENSITY|SAMTOOLS_DISPLAY|MOSDEPTH|UCSC_BEDGRAPHTOBIGWIG' {
        publishDir = [
            path: { "${params.outdir}/intermediates/display/${meta.reference}" },
            mode: params.publish_dir_mode,
            enabled: params.save_intermediates.toString() == 'true',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
```

In `conf/test.config`'s `params`, add these. The fixture tracks hold 2–4 records, so targets of 1 and 2 build
some levels and skip others.

```groovy
    display_targets = '1,2'
    display_ceiling = 1000
```

- [ ] **Step 10: Intermediates check** (`tests/integration/check_display.py`)

```python
#!/usr/bin/env python3
"""Check DISPLAY_TRACKS intermediates of the capstone (--save_intermediates, display_targets 1,2, ceiling 1000):
windows, densest counts, which levels are built, sampling facts, and the display BAMs."""
import sys
from pathlib import Path

from fixture_expectations import REF_TRACKS, REPO, ZERO_MAPPED, bam_header

sys.path.insert(0, str(REPO / "bin"))
from qa_common import level_tag  # noqa: E402

TARGETS = [1, 2]
CEILING = 1000


def read_level(path: Path) -> dict[str, str]:
    return dict(line.split("\t", 1) for line in path.read_text().splitlines())


def main(outdir):
    out = Path(outdir)
    built = 0
    for ref, tracks in REF_TRACKS.items():
        bed = [line.split("\t") for line in (out / "intermediates" / "references" / ref / f"{ref}.windows.bed").read_text().splitlines()]
        root = out / "intermediates" / "display" / ref
        for track in tracks:
            rows = [line.split("\t") for line in (root / f"{track}.windows.tsv").read_text().splitlines()]
            assert [row[:3] for row in rows] == bed, (ref, track)
            densest = max(int(row[3]) for row in rows)
            assert (densest == 0) == (track in ZERO_MAPPED[ref]), (ref, track, densest)
            for target in TARGETS:
                tag = level_tag(target)
                level = read_level(root / f"{track}.{tag}.level.tsv")
                assert int(level["source_count"]) == densest and int(level["target"]) == target, level
                assert (int(level["ceiling"]), int(level["seed"])) == (CEILING, 42), level
                bam = root / "display" / f"{track}.{tag}.bam"
                if densest > target:
                    built += 1
                    assert level["status"] == "built", (ref, track, target, level)
                    assert abs(float(level["probability"]) - target / densest) < 1e-9, level
                    assert int(level["display_count"]) <= CEILING and int(level["display_records"]) >= 0, level
                    assert bam.is_file() and bam.with_name(bam.name + ".bai").is_file(), bam
                    assert f"@RG\tID:{track}" in bam_header(bam), bam
                else:
                    assert level["status"] == "not_needed" and not bam.exists(), (ref, track, target, level)
    assert built > 0, "the capstone must build at least one display level"
    print(f"check_display: OK ({built} display levels built)")


if __name__ == "__main__":
    main(sys.argv[1])
```

- [ ] **Step 11: Run the check from the capstone and update the cache expectations**

`tests/pipeline.sh`:
- add `--save_intermediates true` to the `multi` run;
- after the other checks, add
  `qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_display.py" "$RUN/multi" | tee "$RUN/check_display.log"`.

`tests/integration/check_rerun.py`: add `"DISPLAY_WINDOWS": 3, "SAMTOOLS_DENSITY": 7, "SAMTOOLS_DISPLAY": 14` to
`CACHED`.

- [ ] **Step 12: Review Focus 1: contig names with region-syntax characters** (`tests/negatives.sh`, after `ontonly`)

```bash
# ---- edge positive: contig names with ':' and braces never reach a region string (bedcov over a BED) ----
mkdir -p "$RUN/in/colon"
sed 's/^>chr1$/>chr1:alt{1}/' "$FIX/refA.fasta" > "$RUN/in/colon/colon.fasta"
grep -q '^>chr1:alt{1}$' "$RUN/in/colon/colon.fasta" || { echo "FAIL colon_contig: fixture rename" >&2; exit 1; }
run_nf colon_contig --input "$RUN/in/ontonly/reads.csv" --fasta "$RUN/in/colon/colon.fasta" --display_targets 1 \
    --save_intermediates true || { echo "FAIL colon_contig (see $RUN/colon_contig.log)" >&2; exit 1; }
awk -F'\t' '$1 == "chr1:alt{1}" && $4 > 0 { ok = 1 } END { exit !ok }' \
    "$RUN/colon_contig-out/intermediates/display/colon/long-reads.windows.tsv" \
    || { echo "FAIL colon_contig: no records counted on chr1:alt{1}" >&2; exit 1; }
echo "ok   colon_contig"
```

(`refA.fasta`'s first contig is `chr1`, where the Nanopore read maps. The `ontonly` sheet's label `Long reads`
gives track `long-reads`, and the FASTA stem `colon` gives reference `colon`.)

- [ ] **Step 13: Run the gates**

Run: `bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/pipeline.sh && bash tests/negatives.sh`
Expected: lint clean; unit PASS; `check_display: OK (<n> display levels built)`, `check_rerun: OK`, capstone
`PASS`; `ok   colon_contig` among the negatives.

- [ ] **Step 14: Commit**

```bash
git add bin/qa_windows.py tests/unit/test_windows.py modules/local/display_windows modules/local/samtools/density \
    modules/local/samtools/display subworkflows workflows conf tests/integration/check_display.py \
    tests/integration/check_rerun.py tests/pipeline.sh tests/negatives.sh
git commit -m "feat: per-track density windows and seeded display levels (Claude Opus 5.5)"
```

### Task 5: Full-data coverage (`MOSDEPTH`, `UCSC_BEDGRAPHTOBIGWIG`)

**Files:**
- Create: `modules/local/mosdepth/main.nf`, `modules/local/ucsc/bedgraphtobigwig/main.nf`,
  `tests/integration/check_coverage.py`
- Modify: `subworkflows/local/display_tracks.nf`, `workflows/quickalign.nf`, `tests/integration/check_display.py`,
  `tests/integration/check_rerun.py`, `tests/pipeline.sh`, `tests/lib/common.sh`

**Interfaces:**
- Produces: `DISPLAY_TRACKS.out.tracks` =
  `[tmeta, bam, bai, flagstat, List<level.tsv>, List<display bam/bai>, <track>.bw, List<versions.yml>]`.

- [ ] **Step 1: `MOSDEPTH`** (`modules/local/mosdepth/main.nf`)

```groovy
process MOSDEPTH {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mosdepth:0.3.14--h87be163_2@sha256:63f50e21185f5ce50fb0b6c6d3b3d4b7e50ab19356096f1045ca2538b739793c'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.track_id}.per-base.bed.gz"), emit: bedgraph
    tuple val(meta), path("${meta.track_id}.mosdepth.summary.txt"), emit: summary
    tuple val(meta), path('versions.yml'),                          emit: versions

    script:
    // --flag 1796 (unmapped, secondary, QC-fail, duplicate) is the coverage contract that
    // qa_bundle.COVERAGE_FLAG_FILTER and COVERAGE_SEMANTICS state in every manifest: keep them in step.
    """
    mosdepth --flag 1796 --threads ${Math.max(0, (task.cpus as int) - 1)} ${meta.track_id} ${bam}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mosdepth: \$(mosdepth --version 2>&1 | sed 's/mosdepth //')
    END_VERSIONS
    """
}
```

- [ ] **Step 2: `UCSC_BEDGRAPHTOBIGWIG`** (`modules/local/ucsc/bedgraphtobigwig/main.nf`)

```groovy
process UCSC_BEDGRAPHTOBIGWIG {
    tag "${meta.id}"
    label 'process_single'
    container 'quay.io/biocontainers/ucsc-bedgraphtobigwig:482--hdc0a859_0@sha256:40ace9b457123ecd48fc58497b3bf1a1e7c39938f36752bcc8d4bf7a488ec31a'

    input:
    tuple val(meta), path(bedgraph), path(fai, stageAs: 'input/assembly.fasta.fai')

    output:
    tuple val(meta), path("${meta.track_id}.bw"), emit: bigwig
    tuple val(meta), path('versions.yml'),        emit: versions

    script:
    """
    set -euo pipefail
    cut -f1,2 input/assembly.fasta.fai > chrom.sizes
    zcat ${bedgraph} | LC_ALL=C sort -k1,1 -k2,2n > sorted.bedgraph
    bedGraphToBigWig sorted.bedgraph chrom.sizes ${meta.track_id}.bw

    # bedGraphToBigWig has no --version option; 482 is the pinned package version (the container tag).
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ucsc-bedgraphtobigwig: 482
    END_VERSIONS
    """
}
```

- [ ] **Step 3: Coverage in `DISPLAY_TRACKS`**

- Add the input `ch_fai      // [rmeta, assembly.fasta.fai]` to `take:` after `ch_windows`. In
  `workflows/quickalign.nf`, pass `PREPARE_REFERENCES.out.fai` as the third argument:
  `DISPLAY_TRACKS(ALIGN_READS.out.tracks, PREPARE_REFERENCES.out.windows, PREPARE_REFERENCES.out.fai, display.targets)`.
- Include both modules.
- After `SAMTOOLS_DENSITY(ch_bam)`, add:

```groovy
    MOSDEPTH(ch_bam.map { tmeta, bam, bai, _bed -> [tmeta, bam, bai] })
    UCSC_BEDGRAPHTOBIGWIG(
        MOSDEPTH.out.bedgraph
            .map { tmeta, bedgraph -> [tmeta.reference, tmeta, bedgraph] }
            .combine(ch_fai.map { rmeta, fai -> [rmeta.id, fai] }, by: 0)
            .map { _refId, tmeta, bedgraph, fai -> [tmeta, bedgraph, fai] }
    )
```

- Extend `ch_out`:

```groovy
    ch_out = ch_tracks
        .map { tmeta, bam, bai, flagstat, versions -> [tmeta.id, tmeta, bam, bai, flagstat, versions] }
        .join(SAMTOOLS_DENSITY.out.versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_levels, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_level_versions, failOnMismatch: true, failOnDuplicate: true)
        .join(UCSC_BEDGRAPHTOBIGWIG.out.bigwig.map { tmeta, bigwig -> [tmeta.id, bigwig] }, failOnMismatch: true, failOnDuplicate: true)
        .join(MOSDEPTH.out.versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .join(UCSC_BEDGRAPHTOBIGWIG.out.versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, tmeta, bam, bai, flagstat, versions, densityVersions, levels, displays, levelVersions, bigwig, mosdepthVersions, bigwigVersions ->
            [tmeta, bam, bai, flagstat, levels, displays, bigwig,
             versions + [densityVersions] + levelVersions + [mosdepthVersions, bigwigVersions]]
        }
```

- Add `MOSDEPTH.out.versions` and `UCSC_BEDGRAPHTOBIGWIG.out.versions` to `ch_versions`.
- Update the `tracks` emit comment and the header comment: "... and full-data coverage (MOSDEPTH →
  UCSC_BEDGRAPHTOBIGWIG)".
- In `workflows/quickalign.nf`, add `_bigwig` to the temporary `BUILD_BUNDLES` map:
  `{ tmeta, bam, bai, flagstat, _levels, _displays, _bigwig, versions -> [tmeta, bam, bai, flagstat, versions] }`.

- [ ] **Step 4: Coverage check** (`tests/integration/check_coverage.py`)

```python
#!/usr/bin/env python3
"""The coverage BigWig holds exactly `samtools depth -aa -s` of the full BAM: mosdepth --flag 1796 semantics
(no deletions, overlapping mates counted once). Input: DIR of <stem>.bedgraph (bigWigToBedGraph of the BigWig)
and <stem>.depth (samtools depth -aa -s of the BAM) pairs."""
import sys
from pathlib import Path


def expand(bedgraph: Path) -> dict[tuple[str, int], int]:
    depth = {}
    for line in bedgraph.read_text().splitlines():
        contig, start, end, value = line.split("\t")
        for position in range(int(start) + 1, int(end) + 1):
            depth[(contig, position)] = int(float(value))
    return depth


def main(directory):
    root = Path(directory)
    stems = sorted(path.stem for path in root.glob("*.depth"))
    assert stems, f"no coverage pairs in {root}"
    for stem in stems:
        bigwig = expand(root / f"{stem}.bedgraph")
        mismatches = []
        for line in (root / f"{stem}.depth").read_text().splitlines():
            contig, position, value = line.split("\t")
            if bigwig.get((contig, int(position)), 0) != int(value):
                mismatches.append((contig, position, value, bigwig.get((contig, int(position)), 0)))
        assert not mismatches, (stem, len(mismatches), mismatches[:5])
    print(f"check_coverage: OK ({len(stems)} tracks)")


if __name__ == "__main__":
    main(sys.argv[1])
```

- [ ] **Step 5: Run the checks from the capstone**

`tests/lib/common.sh`: add below `QA_SAMTOOLS_IMAGE`:

```bash
QA_BIGWIGTOBEDGRAPH_IMAGE='quay.io/biocontainers/ucsc-bigwigtobedgraph:482--h0b57e2e_0@sha256:e9f8df6c78f78f2958175fff4368bdce34fc42de7ba0977c1eb41ab31e9c4464'
```

`tests/pipeline.sh`, after `check_display`:

```bash
mkdir -p "$RUN/coverage"
for bw in "$RUN"/multi/intermediates/display/*/*.bw; do
    ref=$(basename "$(dirname "$bw")"); track=$(basename "$bw" .bw)
    qa_in_image "$QA_BIGWIGTOBEDGRAPH_IMAGE" "$REPO" "$RUN" bigWigToBedGraph "$bw" "$RUN/coverage/$ref.$track.bedgraph"
    qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" sh -c \
        "samtools depth -aa -s '$RUN/multi/intermediates/alignments/$ref/$track.bam' > '$RUN/coverage/$ref.$track.depth'"
done
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_coverage.py" "$RUN/coverage" | tee "$RUN/check_coverage.log"
```

`check_display.py`: inside the track loop, add

```python
            bigwig = root / f"{track}.bw"
            assert bigwig.read_bytes()[:4] == bytes.fromhex("26fc8f88"), bigwig  # BigWig magic 0x888FFC26, little-endian
```

`check_rerun.py`: add `"MOSDEPTH": 7, "UCSC_BEDGRAPHTOBIGWIG": 7` to `CACHED`.

- [ ] **Step 6: Run the gates**

Run: `bash tests/lint.sh && bash tests/pipeline.sh`
Expected: `check_coverage: OK (8 tracks)`: `multi` has refA 4 + refB 1 + refC 3 tracks, so 8 BigWigs under
`multi/intermediates/display/`. Also expect `check_display: OK`, `check_rerun: OK`, and `RESULTS.txt` = `PASS`.

- [ ] **Step 7: Commit**

```bash
git add modules/local/mosdepth modules/local/ucsc subworkflows/local/display_tracks.nf workflows/quickalign.nf \
    tests/integration/check_coverage.py tests/integration/check_display.py tests/integration/check_rerun.py \
    tests/pipeline.sh tests/lib/common.sh
git commit -m "feat: full-data coverage BigWig per track (mosdepth, bedGraphToBigWig) (Claude Opus 5.5)"
```

### Task 6: Bundle library, schema 3 (`bin/qa_bundle.py`, builder and config CLIs)

After this task, `tests/pipeline.sh` fails until Task 7 stages the new inputs. Run only the unit tests.

**Files:**
- Rewrite: `bin/qa_bundle.py`
- Modify: `bin/qa_bundle_config.py`, `bin/qa_build_bundle.py`
- Rewrite: `tests/unit/test_build_bundle.py`

**Interfaces:**
- Consumes: `qa_common.level_tag`, `WINDOW_BP`, `WINDOW_STEP_BP`, `SAFE_TOKEN`, `ValidationError`;
  `qa_versions.merge_versions`, `tool_versions`.
- Produces (`qa_bundle`):
  - constants: `SCHEMA_VERSION = 3`, `ANNOTATION_TRACK_ID`, `OVERLAY_TRACK_ID = "overlay:coverage"`,
    `REFERENCE_FILES`, `ANNOTATION_FILES`, `TRIX_FILES`, `RESOLVERS`, `COVERAGE_FLAG_FILTER = 1796`
  - `Window`, `DisplayLevel`, `BundleTrack` (frozen dataclasses)
  - `parse_level(text) -> DisplayLevel`
  - `load_levels(texts, track_ids, targets) -> dict[str, tuple[DisplayLevel, ...]]`
  - `levels_from_dir(directory, inputs)`
  - `tracks_from_inputs(inputs, levels) -> tuple[BundleTrack, ...]`
  - `config_from_inputs(inputs, contigs, levels) -> dict`
  - `make_config(contigs, annotation_display, tracks)`, `make_manifest(...)`
  - `write_readmes(root, sample, *, annotated)`
  - `validate_bundle(path) -> dict`
  - `check_inputs(inputs)`, `load_contigs(path)`, `parse_flagstat(text)`
  - the private helpers `_json_bytes`, `_write_json`, `_localize_config` (still imported by the builder)
- CLI: `qa_bundle_config.py --inputs F --contigs F --levels DIR --out F`.
  `qa_build_bundle.py` reads `<staged>/{levels,display,coverage,versions}/`.

- [ ] **Step 1: Write the new unit tests** (`tests/unit/test_build_bundle.py`, whole file)

```python
import hashlib
import json
import shutil
import stat
import subprocess
from pathlib import Path

import pytest

import qa_build_bundle
import qa_bundle_config
from qa_bundle import (ANNOTATION_TRACK_ID, OVERLAY_TRACK_ID, config_from_inputs, levels_from_dir, load_levels,
                       parse_level, validate_bundle)
from qa_common import RESERVED_TRACK_IDS, ValidationError, level_tag

BIN = Path(__file__).resolve().parents[2] / "bin"
ASSETS = BIN.parent / "assets" / "jbrowse"
RESOLVERS = ("resolve-local.sh", "resolve-local.ps1", "resolve-local.cmd")
CONTIGS = {"ctg": 4}
TRACKS = [
    {"track_id": "reads-one", "label": "reads one", "technology": "illumina", "layout": "paired",
     "read_names": ["R 1.fastq.gz", "R 2.fastq.gz"], "order": 0},
    {"track_id": "long-reads-ont", "label": "Long reads, ONT", "technology": "nanopore", "layout": "single",
     "read_names": ["ont.fq"], "order": 1},
]
FLAGSTAT = ("4 + 0 in total (QC-passed reads + QC-failed reads)\n"
            "3 + 0 primary mapped (75.00% : N/A)\n3 + 0 mapped (75.00% : N/A)\n")
RUN = {"engine": "nextflow", "pipeline_version": "0.3.0", "nextflow_version": "26.04.6",
       "sort_memory_per_worker": "256M", "display_targets": [1000, 5000], "display_ceiling": 2_500_000,
       "display_seed": 42}
INPUTS = {
    "prefix": "sample_refA",
    "reference": {"id": "refA", "display_name": "ref original.fa", "order": 0},
    "annotation": {"display_name": "genes original.gff3"},
    "tracks": TRACKS,
    "run": RUN,
}
UNANNOTATED = {**INPUTS, "prefix": "sample_refC", "annotation": None}
# Densest-window counts: reads-one is above the 1000 target (level 1k built), long-reads-ont below both.
DENSEST = {"reads-one": 3000, "long-reads-ont": 500}
TRIX_ADAPTER = {
    "type": "TrixTextSearchAdapter", "textSearchAdapterId": "assembly-index",
    "ixFilePath": {"locationType": "UriLocation", "uri": "trix/assembly.ix"},
    "ixxFilePath": {"locationType": "UriLocation", "uri": "trix/assembly.ixx"},
    "metaFilePath": {"locationType": "UriLocation", "uri": "trix/assembly_meta.json"},
    "assemblyNames": ["assembly"],
}


def level_text(track_id, target, densest, *, ceiling=2_500_000, seed=42):
    """A level record exactly as SAMTOOLS_DISPLAY writes it; a built level keeps `target` records."""
    lines = [f"track_id\t{track_id}", f"target\t{target}", f"ceiling\t{ceiling}", f"seed\t{seed}",
             "source_contig\tctg", "source_start\t0", "source_end\t4", f"source_count\t{densest}"]
    if densest <= target:
        lines.append("status\tnot_needed")
    else:
        lines += ["status\tbuilt", f"probability\t{target / densest:.10f}", f"display_records\t{target}",
                  "display_contig\tctg", "display_start\t0", "display_end\t4", f"display_count\t{target}"]
    return "\n".join(lines) + "\n"


def stage(tmp_path: Path, inputs=INPUTS, densest=DENSEST, symlinks=False) -> Path:
    """Lay out exactly what JBROWSE_BUNDLE stages under inputs/."""
    real = tmp_path / "real"
    staged = tmp_path / "inputs"
    annotated = inputs["annotation"] is not None
    run = inputs["run"]
    ids = [track["track_id"] for track in inputs["tracks"]]
    levels = {
        f"levels/{track_id}.{level_tag(target)}.level.tsv":
            level_text(track_id, target, densest[track_id], ceiling=run["display_ceiling"], seed=run["display_seed"])
        for track_id in ids for target in run["display_targets"]
    }
    parsed = load_levels(list(levels.values()), ids, run["display_targets"])
    config = config_from_inputs(inputs, CONTIGS, parsed)
    files = {
        "reference/assembly.fasta": ">ctg\nACGT\n",
        "reference/assembly.fasta.fai": "ctg\t4\t5\t4\t5\n",
        "contigs.json": json.dumps([[name, length] for name, length in CONTIGS.items()]),
        "versions/v1.yml": '"Q:BWAMEM2_MEM":\n    bwa-mem2: 2.3\n    samtools: 1.22.1\n',
        "versions/v2.yml": '"Q:MOSDEPTH":\n    mosdepth: 0.3.14\n',
        **levels,
    }
    if annotated:
        files["annotation/features.gff3.gz"] = "gff"
        files["annotation/features.gff3.gz.tbi"] = "tbi"
        files["trix/assembly.ix"] = "index\n"
        files["trix/assembly.ixx"] = "offset\n"
        files["trix/assembly_meta.json"] = "{}\n"
        files["versions/v3.yml"] = '"Q:JBROWSE_TEXT_INDEX":\n    jbrowse: 4.3.0\n'
        config = {**config, "aggregateTextSearchAdapters": [TRIX_ADAPTER]}
    files["config.json"] = json.dumps(config)
    for track_id in ids:
        for suffix, text in ((".bam", "bam"), (".bam.bai", "bai"), (".flagstat.txt", FLAGSTAT)):
            files[f"alignments/{track_id}{suffix}"] = text
        files[f"coverage/{track_id}.bw"] = "bigwig"
        for level in parsed[track_id]:
            if level.status == "built":
                files[f"display/{track_id}.{level.tag}.bam"] = "display bam"
                files[f"display/{track_id}.{level.tag}.bam.bai"] = "display bai"
    for name in RESOLVERS:
        files[f"jbrowse_assets/{name}"] = (ASSETS / name).read_bytes().decode()
    for relative, text in files.items():
        target = staged / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        if symlinks:
            source = real / relative
            source.parent.mkdir(parents=True, exist_ok=True)
            source.write_bytes(text.encode())
            target.symlink_to(source)
        else:
            target.write_bytes(text.encode())
    return staged


def build(tmp_path, inputs=INPUTS, **kwargs):
    staged = stage(tmp_path, inputs, **kwargs)
    out = tmp_path / f"{inputs['prefix']}.jbrowse"
    return out, qa_build_bundle.build(inputs, staged, out)


def config_of(out: Path) -> dict:
    return json.loads((out / "config.json").read_text())


def edit_json(path: Path, change) -> None:
    value = json.loads(path.read_text())
    change(value)
    path.write_text(json.dumps(value))


def edit_tracked(out: Path, relative: str, change) -> None:
    """Edit an inventoried JSON file and re-record its size and hash, so only the content checks can fire."""
    edit_json(out / relative, change)
    data = (out / relative).read_bytes()
    edit_json(out / "manifest.json", lambda m: next(r for r in m["files"] if r["path"] == relative).update(
        size=len(data), sha256=hashlib.sha256(data).hexdigest()))


# ---- level records ----

def test_level_records_parse():
    level = parse_level(level_text("reads-one", 1000, 3000))
    assert (level.status, level.tag, level.display_track_id) == ("built", "1k", "reads-one:display-1k")
    assert level.files == ("alignments/display/reads-one.1k.bam", "alignments/display/reads-one.1k.bam.bai")
    assert level.probability == pytest.approx(1 / 3)
    assert parse_level(level_text("long-reads-ont", 1000, 500)).status == "not_needed"


@pytest.mark.parametrize("edit, message", [
    (lambda text: text.replace("status\tnot_needed", "status\tbuilt"), "do not match status"),
    (lambda text: text + "extra\t1\n", "do not match status"),
    (lambda text: text.replace("source_count\t500", "source_count\tlots"), "non-numeric"),
    (lambda text: text.replace("ceiling\t2500000", "ceiling\t400"), "target, ceiling or seed"),
    (lambda text: text.replace("source_count\t500", "source_count\t5000"), "marked not needed"),
    (lambda text: text.replace("track_id\tlong-reads-ont", "track_id\t../x"), "Unsafe track ID"),
])
def test_rejects_malformed_not_needed_levels(edit, message):
    with pytest.raises(ValidationError, match=message):
        parse_level(edit(level_text("long-reads-ont", 1000, 500)))


def test_rejects_built_levels_that_break_the_policy():
    base = level_text("reads-one", 1000, 3000)
    with pytest.raises(ValidationError, match="exceeds the ceiling"):
        parse_level(base.replace("display_count\t1000", "display_count\t2600000"))
    with pytest.raises(ValidationError, match="expected target / densest"):
        parse_level(base.replace("probability\t0.3333333333", "probability\t0.5000000000"))
    with pytest.raises(ValidationError, match="not above the target"):
        parse_level(base.replace("source_count\t3000", "source_count\t900"))


def test_load_levels_needs_one_level_per_track_and_target():
    with pytest.raises(ValidationError, match="do not match tracks"):
        load_levels([level_text("reads-one", 1000, 3000)], ["reads-one"], [1000, 5000])
    with pytest.raises(ValidationError, match="more than once"):
        load_levels([level_text("reads-one", 1000, 3000)] * 2, ["reads-one"], [1000])


# ---- config and bundle ----

def test_config_cli_writes_the_expected_portable_config(tmp_path):
    staged = stage(tmp_path)
    (tmp_path / "inputs.json").write_text(json.dumps(INPUTS))
    assert qa_bundle_config.main(["--inputs", str(tmp_path / "inputs.json"), "--contigs", str(staged / "contigs.json"),
                                  "--levels", str(staged / "levels"), "--out", str(tmp_path / "config.json")]) == 0
    expected = config_from_inputs(INPUTS, CONTIGS, levels_from_dir(staged / "levels", INPUTS))
    assert json.loads((tmp_path / "config.json").read_text()) == expected


def test_builds_a_valid_schema_3_bundle(tmp_path):
    out, counts = build(tmp_path)
    manifest = validate_bundle(out)
    assert manifest["schema_version"] == 3
    config = config_of(out)
    assert [track["trackId"] for track in config["tracks"]] == [
        ANNOTATION_TRACK_ID, OVERLAY_TRACK_ID,
        "reads-one", "reads-one:display-1k", "reads-one:coverage",
        "long-reads-ont", "long-reads-ont:coverage",
    ]
    overlay = config["tracks"][1]
    assert [s["bigWigLocation"]["uri"] for s in overlay["adapter"]["subadapters"]] == [
        "coverage/reads-one.bw", "coverage/long-reads-ont.bw"]
    assert [s["name"] for s in overlay["adapter"]["subadapters"]] == ["reads one (paired)", "Long reads, ONT (single)"]
    assert overlay["displays"][0]["defaultRendering"] == "multiline"
    assert config["defaultSession"]["views"][0]["init"] == {
        "assembly": "assembly", "loc": "ctg:1..4",
        "tracks": ["assembly-ReferenceSequenceTrack", ANNOTATION_TRACK_ID, OVERLAY_TRACK_ID, "reads-one:display-1k"],
    }
    by_id = {track["trackId"]: track for track in config["tracks"]}
    assert by_id["reads-one"]["name"] == "reads one (paired) · full"
    assert by_id["reads-one"]["category"] == ["Alignments", "Illumina", "reads one"]
    assert by_id["reads-one:display-1k"]["name"] == "reads one (paired) · display ≤1k/100 kb"
    assert by_id["reads-one:display-1k"]["adapter"]["bamLocation"]["uri"] == "alignments/display/reads-one.1k.bam"
    assert by_id["long-reads-ont:coverage"]["adapter"]["bigWigLocation"]["uri"] == "coverage/long-reads-ont.bw"
    first, second = manifest["read_groups"]
    assert [level["status"] for level in first["display_levels"]] == ["built", "not_needed"]
    assert first["full"] == {"track_id": "reads-one", "over_ceiling": False,
                             "densest_window": {"contig": "ctg", "start": 0, "end": 4, "count": 3000}}
    assert first["default_track_id"] == "reads-one:display-1k"
    assert second["default_track_id"] == "long-reads-ont"
    assert manifest["display_policy"]["targets"] == [1000, 5000]
    assert manifest["tool_versions"] == {"bwa-mem2": "2.3", "jbrowse": "4.3.0", "mosdepth": "0.3.14", "samtools": "1.22.1"}
    assert sorted(p.relative_to(out).as_posix() for p in (out / "alignments").rglob("*") if p.is_file()) == [
        "alignments/display/reads-one.1k.bam", "alignments/display/reads-one.1k.bam.bai",
        "alignments/long-reads-ont.bam", "alignments/long-reads-ont.bam.bai", "alignments/long-reads-ont.flagstat.txt",
        "alignments/reads-one.bam", "alignments/reads-one.bam.bai", "alignments/reads-one.flagstat.txt",
    ]
    assert sorted(p.name for p in (out / "coverage").iterdir()) == ["long-reads-ont.bw", "reads-one.bw"]
    assert [(g["track_id"], g["mapped"], g["total"]) for g in counts["read_groups"]] == [
        ("reads-one", 3, 4), ("long-reads-ont", 3, 4)]


def test_default_track_is_full_when_the_first_target_is_not_needed(tmp_path):
    inputs = {**INPUTS, "run": {**RUN, "display_targets": [5000, 1000]}}
    out, _ = build(tmp_path, inputs)
    config = config_of(out)
    assert config["defaultSession"]["views"][0]["init"]["tracks"][-1] == "reads-one"
    assert "reads-one:display-1k" in {track["trackId"] for track in config["tracks"]}
    validate_bundle(out)


def test_full_track_over_the_ceiling_says_so(tmp_path):
    inputs = {**INPUTS, "run": {**RUN, "display_targets": [1000], "display_ceiling": 2000}}
    out, _ = build(tmp_path, inputs)
    assert validate_bundle(out)["read_groups"][0]["full"]["over_ceiling"] is True
    names = {track["trackId"]: track["name"] for track in config_of(out)["tracks"]}
    assert names["reads-one"] == "reads one (paired) · full — dense regions will not render; use a display track"
    assert names["long-reads-ont"] == "Long reads, ONT (single) · full"


def test_unannotated_bundle_has_no_annotation_trix_or_jbrowse_version(tmp_path):
    out, _ = build(tmp_path, UNANNOTATED)
    manifest = validate_bundle(out)
    assert manifest["annotation"] is None and manifest["jbrowse"]["cli_version"] == "not used"
    assert not (out / "annotation").exists() and not (out / "trix").exists()
    config = config_of(out)
    assert "aggregateTextSearchAdapters" not in config
    assert config["defaultSession"]["views"][0]["init"]["tracks"][:2] == ["assembly-ReferenceSequenceTrack", OVERLAY_TRACK_ID]


def test_staged_symlinks_become_regular_files(tmp_path):
    out, _ = build(tmp_path, symlinks=True)
    assert not any(path.is_symlink() for path in out.rglob("*"))
    validate_bundle(out)


def test_resolvers_are_byte_copies_and_shell_resolver_is_executable(tmp_path):
    out, _ = build(tmp_path)
    for name in RESOLVERS:
        assert (out / name).read_bytes() == (ASSETS / name).read_bytes()
    assert (out / "resolve-local.sh").stat().st_mode & stat.S_IXUSR


def test_shell_resolver_localizes_every_nested_location(tmp_path):
    out, _ = build(tmp_path)
    moved = tmp_path / "moved dir $'\"&" / out.name
    shutil.copytree(out, moved)
    stdout = subprocess.run(["bash", str(moved / "resolve-local.sh")], check=True, capture_output=True, text=True).stdout
    local = json.loads(Path(stdout.strip().splitlines()[-1]).read_text())
    found, uris = [], []

    def visit(value, sink, key):
        if isinstance(value, dict):
            if key in value:
                sink.append(value[key])
            for item in value.values():
                visit(item, sink, key)
        elif isinstance(value, list):
            for item in value:
                visit(item, sink, key)

    visit(local, found, "localPath")
    visit(config_of(out), uris, "uri")
    assert len(found) == len(uris) and all(Path(path).is_file() for path in found), found
    overlay = next(track for track in local["tracks"] if track["trackId"] == OVERLAY_TRACK_ID)
    assert all(Path(s["bigWigLocation"]["localPath"]).is_file() for s in overlay["adapter"]["subadapters"])


# ---- builder refusals ----

def test_rejects_unsorted_tracks(tmp_path):
    with pytest.raises(ValidationError, match="sorted by samplesheet order"):
        build(tmp_path, {**INPUTS, "tracks": list(reversed(TRACKS))})


def test_reserved_ids_match_the_bundle_contract():
    assert ANNOTATION_TRACK_ID in RESERVED_TRACK_IDS


def test_rejects_reserved_annotation_track_id(tmp_path):
    tracks = [{**TRACKS[0], "track_id": "annotation"}, TRACKS[1]]
    with pytest.raises(ValidationError, match="reserved"):
        build(tmp_path, {**INPUTS, "tracks": tracks}, densest={"annotation": 3000, "long-reads-ont": 500})


def test_rejects_existing_outdir(tmp_path):
    staged = stage(tmp_path)
    (tmp_path / "out.jbrowse").mkdir()
    with pytest.raises(ValidationError, match="already exists"):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "out.jbrowse")


@pytest.mark.parametrize("damage, message", [
    (lambda s: (s / "alignments" / "long-reads-ont.bam").unlink(), "do not match tracks"),
    (lambda s: (s / "levels" / "long-reads-ont.5k.level.tsv").unlink(), "Display levels do not match"),
    (lambda s: (s / "display" / "long-reads-ont.1k.bam").write_text("stray"), "do not match built levels"),
    (lambda s: (s / "coverage" / "long-reads-ont.bw").unlink(), "Staged coverage"),
    (lambda s: edit_json(s / "config.json", lambda c: c["tracks"][2].update(name="renamed")), "does not match these bundle inputs"),
    (lambda s: [p.unlink() for p in (s / "versions").iterdir()], "No versions.yml"),
])
def test_rejects_staging_that_does_not_match_the_inputs(tmp_path, damage, message):
    staged = stage(tmp_path)
    damage(staged)
    with pytest.raises(ValidationError, match=message):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "out.jbrowse")


def test_annotation_and_trix_must_agree_with_inputs(tmp_path):
    staged = stage(tmp_path)  # annotated staging
    with pytest.raises(ValidationError, match="annotation files were staged"):
        qa_build_bundle.build(UNANNOTATED, staged, tmp_path / "out.jbrowse")


# ---- validator ----

@pytest.mark.parametrize("tamper, message", [
    (lambda out: edit_tracked(out, "config.json", lambda c: c["tracks"][2].update(name="renamed")),
     "config.json does not match the manifest"),
    (lambda out: edit_json(out / "config.json", lambda c: c["tracks"][2].update(name="renamed")),
     "Size mismatch for config.json"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["read_groups"][0]["display_levels"][0].update(probability=0.5)),
     "expected target / densest"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["read_groups"][0].update(default_track_id="reads-one")),
     "inconsistent"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m.update(schema_version=1)), "schema_version 3"),
    (lambda out: (out / "alignments" / "display" / "reads-one.1k.bam").unlink(), "Missing file"),
    (lambda out: (out / "coverage" / "reads-one.bw").write_text("longer bigwig"), "Size mismatch"),
    (lambda out: edit_tracked(out, "local.template.jbrowse", lambda c: c["tracks"].pop()), "Local template"),
])
def test_validator_detects_tampering(tmp_path, tamper, message):
    out, _ = build(tmp_path)
    tamper(out)
    with pytest.raises(ValidationError, match=message):
        validate_bundle(out)
```

Run: `bash tests/unit/run_unit.sh tests/unit/test_build_bundle.py`
Expected: FAIL at import (`cannot import name 'OVERLAY_TRACK_ID'`).

- [ ] **Step 2: Rewrite `bin/qa_bundle.py`**

Keep these helpers **byte-for-byte** from the current file: `_json_bytes`, `_write_json`, `_location`,
`_localize_config`, `_iter_inventory_files`, `_file_record`, `_sha256`, `_safe_relative`,
`_contained_regular_file`, `_config_uris`, `_read_json`, `parse_flagstat` and `load_contigs`. Delete everything
else, including the `# ---- PORTED` markers, `_write_readmes`, `_validate_config_contract`, `_validate_bundle_v1`,
`_validate_bundle_v2`, `UNANNOTATED_SCHEMA_VERSION`, `REQUIRED_FILES` and `REQUIRED_FILES_UNANNOTATED`. Then
assemble the module in this order:

1. the module docstring, imports and constants below;
2. the kept helpers;
3. the rest of the code below.

```python
#!/usr/bin/env python3
"""quickalign bundle contract, manifest schema 3 (standard library only).

A bundle holds one reference and, per read group, the full BAM, a full-data coverage BigWig and zero or more
sampled display BAMs (README.md, "Outputs" and "Display tracks and coverage"). This module writes config.json,
manifest.json and the READMEs, and validates a finished bundle. Schemas 1 and 2 (quickalign 0.1.0 parity) were
retired in issue #2.
"""
from __future__ import annotations

import hashlib
import json
import re
import stat
from collections.abc import Iterable
from dataclasses import dataclass, replace
from pathlib import Path, PurePosixPath
from typing import Any
from urllib.parse import urlsplit

from qa_common import SAFE_TOKEN, WINDOW_BP, WINDOW_STEP_BP, ValidationError, level_tag

SCHEMA_VERSION = 3
MAX_MANIFEST_BYTES = 2 * 1024 * 1024
MAX_CONFIG_BYTES = 16 * 1024 * 1024
ASSEMBLY = "assembly"
REFERENCE_TRACK_ID = "assembly-ReferenceSequenceTrack"
ANNOTATION_TRACK_ID = "annotation"
OVERLAY_TRACK_ID = "overlay:coverage"   # ':' never occurs in a generated track ID, so no label can collide
LOCAL_ROOT_TOKEN = "__QUICKALIGN_BUNDLE_ROOT__"
TEXT_ATTRIBUTES = "Name,ID,gene,gene_name,locus_tag,Alias"
REFERENCE_FILES = ("reference/assembly.fasta", "reference/assembly.fasta.fai")
ANNOTATION_FILES = ("annotation/features.gff3.gz", "annotation/features.gff3.gz.tbi")
TRIX_FILES = ("trix/assembly.ix", "trix/assembly.ixx", "trix/assembly_meta.json")
RESOLVERS = ("resolve-local.sh", "resolve-local.ps1", "resolve-local.cmd")
BASE_FILES = ("config.json", "README.html", "README.txt", "local.template.jbrowse", *RESOLVERS, *REFERENCE_FILES)
COVERAGE_FLAG_FILTER = 1796   # mosdepth --flag in modules/local/mosdepth/main.nf
COVERAGE_SEMANTICS = (
    "per-base depth from mosdepth over the full BAM: excludes unmapped, secondary, QC-fail and duplicate records "
    "(flag 1796); counts supplementary records; counts overlapping mates of a pair once; does not count deletions "
    "(equals samtools depth -a -s)"
)
DENSITY_COUNT = "records overlapping the window, every flag (samtools bedcov -c -g 0x704)"
SAMPLING_METHOD = (
    "samtools view --subsample-seed SEED --subsample P, with P = target / densest window count: selection hashes the "
    "read name, so every record of a template is kept or dropped together, and levels sampled with one seed are nested"
)
TOO_DENSE = " — dense regions will not render; use a display track"
LEVEL_FIELDS = ("track_id", "status", "target", "ceiling", "seed",
                "source_contig", "source_start", "source_end", "source_count")
BUILT_FIELDS = ("probability", "display_records", "display_contig", "display_start", "display_end", "display_count")
```

```python
@dataclass(frozen=True)
class Window:
    contig: str
    start: int
    end: int
    count: int

    def as_dict(self) -> dict[str, Any]:
        return {"contig": self.contig, "start": self.start, "end": self.end, "count": self.count}


@dataclass(frozen=True)
class DisplayLevel:
    """One --display_targets value for one track, as SAMTOOLS_DISPLAY recorded it."""
    track_id: str
    target: int
    status: str                      # "built" or "not_needed"
    ceiling: int
    seed: int
    source: Window                   # densest window of the full BAM
    probability: float | None = None
    records: int | None = None       # records in the display BAM
    display: Window | None = None    # densest window of the display BAM

    @property
    def tag(self) -> str:
        return level_tag(self.target)

    @property
    def display_track_id(self) -> str:
        return f"{self.track_id}:display-{self.tag}"

    @property
    def files(self) -> tuple[str, str]:
        bam = f"alignments/display/{self.track_id}.{self.tag}.bam"
        return bam, f"{bam}.bai"


@dataclass(frozen=True)
class BundleTrack:
    track_id: str
    label: str
    technology: str
    layout: str
    read1: str
    read2: str | None
    levels: tuple[DisplayLevel, ...]
    mapped: int = 0
    total: int = 0

    @property
    def name(self) -> str:
        return f"{self.label} ({self.layout})"

    @property
    def densest(self) -> Window:
        return self.levels[0].source

    @property
    def over_ceiling(self) -> bool:
        return self.densest.count > self.levels[0].ceiling

    @property
    def built(self) -> tuple[DisplayLevel, ...]:
        return tuple(level for level in self.levels if level.status == "built")

    @property
    def default_track_id(self) -> str:
        first = self.levels[0]
        return first.display_track_id if first.status == "built" else self.track_id

    @property
    def coverage_track_id(self) -> str:
        return f"{self.track_id}:coverage"

    @property
    def coverage_file(self) -> str:
        return f"coverage/{self.track_id}.bw"

    @property
    def full_files(self) -> tuple[str, str, str]:
        return (f"alignments/{self.track_id}.bam", f"alignments/{self.track_id}.bam.bai",
                f"alignments/{self.track_id}.flagstat.txt")

    @property
    def files(self) -> tuple[str, ...]:
        return (*self.full_files, self.coverage_file, *(name for level in self.built for name in level.files))


def _check_window(window: Window, where: str) -> None:
    if not isinstance(window.contig, str) or not window.contig or window.start < 0 or window.end <= window.start \
            or window.count < 0:
        raise ValidationError(f"Invalid density window in {where}")


def _check_level(level: DisplayLevel) -> None:
    if not SAFE_TOKEN.match(level.track_id):
        raise ValidationError(f"Unsafe track ID in display level: {level.track_id!r}")
    where = f"display level {level.tag} of {level.track_id}"
    if level.target < 1 or level.ceiling <= level.target or level.seed < 0:
        raise ValidationError(f"Invalid target, ceiling or seed in {where}")
    _check_window(level.source, where)
    if level.status == "not_needed":
        if level.source.count > level.target:
            raise ValidationError(f"{where} is marked not needed but its densest window is above the target")
        if (level.probability, level.records, level.display) != (None, None, None):
            raise ValidationError(f"{where} is marked not needed but has sampling results")
        return
    if level.status != "built" or level.probability is None or level.records is None or level.display is None:
        raise ValidationError(f"Invalid status in {where}")
    if level.source.count <= level.target:
        raise ValidationError(f"{where} was built but its densest window is not above the target")
    if not 0 < level.probability < 1 or abs(level.probability - level.target / level.source.count) > 1e-9:
        raise ValidationError(f"{where} has probability {level.probability}, expected target / densest")
    _check_window(level.display, where)
    if level.display.count > level.ceiling:
        raise ValidationError(f"{where} exceeds the ceiling ({level.display.count} > {level.ceiling})")
    if level.records < level.display.count:
        raise ValidationError(f"{where} has more records in one window than in the file")


def parse_level(text: str) -> DisplayLevel:
    """Parse a SAMTOOLS_DISPLAY level record (key<TAB>value lines)."""
    fields: dict[str, str] = {}
    for line in text.splitlines():
        key, sep, value = line.partition("\t")
        if not sep or key in fields:
            raise ValidationError(f"Malformed display level line: {line!r}")
        fields[key] = value
    expected = set(LEVEL_FIELDS) | (set(BUILT_FIELDS) if fields.get("status") == "built" else set())
    if set(fields) != expected:
        raise ValidationError(f"Display level fields {sorted(fields)} do not match status {fields.get('status')!r}")
    try:
        level = DisplayLevel(
            track_id=fields["track_id"], target=int(fields["target"]), status=fields["status"],
            ceiling=int(fields["ceiling"]), seed=int(fields["seed"]),
            source=Window(fields["source_contig"], int(fields["source_start"]), int(fields["source_end"]),
                          int(fields["source_count"])),
        )
        if level.status == "built":
            level = replace(
                level, probability=float(fields["probability"]), records=int(fields["display_records"]),
                display=Window(fields["display_contig"], int(fields["display_start"]), int(fields["display_end"]),
                               int(fields["display_count"])),
            )
    except ValueError as exc:
        raise ValidationError(f"Display level has a non-numeric value: {exc}") from exc
    _check_level(level)
    return level


def load_levels(texts: Iterable[str], track_ids: list[str], targets: list[int]) -> dict[str, tuple[DisplayLevel, ...]]:
    """Exactly one level per (track, target); each track's levels in target order, sharing one density scan."""
    found: dict[tuple[str, int], DisplayLevel] = {}
    for text in texts:
        level = parse_level(text)
        key = (level.track_id, level.target)
        if key in found:
            raise ValidationError(f"Display level {level.tag} of {level.track_id} appears more than once")
        found[key] = level
    expected = {(track_id, target) for track_id in track_ids for target in targets}
    if set(found) != expected:
        raise ValidationError(f"Display levels do not match tracks x targets: missing {sorted(expected - set(found))}, "
                              f"unexpected {sorted(set(found) - expected)}")
    result = {track_id: tuple(found[(track_id, target)] for target in targets) for track_id in track_ids}
    for track_id, levels in result.items():
        if len({(level.source, level.ceiling, level.seed) for level in levels}) != 1:
            raise ValidationError(f"Display levels of {track_id} disagree on the density scan, ceiling or seed")
    return result


def levels_from_dir(directory: Path, inputs: dict) -> dict[str, tuple[DisplayLevel, ...]]:
    texts = [path.read_text(encoding="utf-8") for path in sorted(Path(directory).glob("*.level.tsv"))]
    return load_levels(texts, [item["track_id"] for item in inputs["tracks"]], inputs["run"]["display_targets"])


def _alignments_track(track_id: str, name: str, category: list[str], metadata: dict[str, Any], bam: str) -> dict[str, Any]:
    return {
        "type": "AlignmentsTrack", "trackId": track_id, "name": name, "assemblyNames": [ASSEMBLY],
        "category": category, "metadata": metadata,
        "adapter": {"type": "BamAdapter", "bamLocation": _location(bam),
                    "index": {"indexType": "BAI", "location": _location(f"{bam}.bai")}},
    }


def make_config(contigs: dict[str, int], annotation_display: str | None,
                tracks: tuple[BundleTrack, ...]) -> dict[str, Any]:
    """Portable config.json (before JBROWSE_TEXT_INDEX adds text search for annotated bundles)."""
    if not contigs:
        raise ValidationError("The reference has no contigs")
    if not tracks:
        raise ValidationError("A bundle needs at least one track")
    annotated = annotation_display is not None
    jbrowse_tracks: list[dict[str, Any]] = []
    if annotated:
        jbrowse_tracks.append({
            "type": "FeatureTrack", "trackId": ANNOTATION_TRACK_ID, "name": annotation_display,
            "assemblyNames": [ASSEMBLY],
            "adapter": {
                "type": "Gff3TabixAdapter",
                "gffGzLocation": _location(ANNOTATION_FILES[0]),
                "index": {"indexType": "TBI", "location": _location(ANNOTATION_FILES[1])},
            },
        })
    jbrowse_tracks.append({
        "type": "MultiQuantitativeTrack", "trackId": OVERLAY_TRACK_ID, "name": "Coverage (all read groups)",
        "assemblyNames": [ASSEMBLY], "category": ["Coverage"],
        "adapter": {"type": "MultiWiggleAdapter", "subadapters": [
            {"type": "BigWigAdapter", "name": track.name, "bigWigLocation": _location(track.coverage_file)}
            for track in tracks
        ]},
        "displays": [{"type": "MultiLinearWiggleDisplay", "displayId": f"{OVERLAY_TRACK_ID}-MultiLinearWiggleDisplay",
                      "defaultRendering": "multiline"}],
    })
    for track in tracks:
        category = ["Alignments", track.technology.title(), track.label]
        metadata = {"technology": track.technology, "layout": track.layout, "read1": track.read1,
                    "read2": track.read2, "readGroupId": track.track_id}
        jbrowse_tracks.append(_alignments_track(
            track.track_id, f"{track.name} · full" + (TOO_DENSE if track.over_ceiling else ""), category, metadata,
            track.full_files[0]))
        for level in track.built:
            jbrowse_tracks.append(_alignments_track(
                level.display_track_id, f"{track.name} · display ≤{level.tag}/100 kb", category,
                {**metadata, "displayTarget": level.target, "samplingProbability": level.probability,
                 "samplingSeed": level.seed},
                level.files[0]))
        jbrowse_tracks.append({
            "type": "QuantitativeTrack", "trackId": track.coverage_track_id,
            "name": f"{track.name} · coverage (all reads)", "assemblyNames": [ASSEMBLY], "category": category,
            "adapter": {"type": "BigWigAdapter", "bigWigLocation": _location(track.coverage_file)},
        })
    first_contig, first_length = next(iter(contigs.items()))
    visible = [REFERENCE_TRACK_ID, *([ANNOTATION_TRACK_ID] if annotated else []), OVERLAY_TRACK_ID,
               tracks[0].default_track_id]
    return {
        "assemblies": [{
            "name": ASSEMBLY,
            "sequence": {
                "type": "ReferenceSequenceTrack", "trackId": REFERENCE_TRACK_ID,
                "adapter": {"type": "IndexedFastaAdapter", "fastaLocation": _location(REFERENCE_FILES[0]),
                            "faiLocation": _location(REFERENCE_FILES[1])},
            },
        }],
        "configuration": {"disableAnalytics": True},
        "tracks": jbrowse_tracks,
        "defaultSession": {
            "name": "quickalign default",
            "views": [{
                "id": "linearGenomeView", "type": "LinearGenomeView",
                "init": {"assembly": ASSEMBLY, "loc": f"{first_contig}:1..{min(first_length, WINDOW_BP)}",
                         "tracks": visible},
            }],
        },
    }


def _policy_record(targets: list[int], ceiling: int, seed: int) -> dict[str, Any]:
    return {"targets": targets, "ceiling": ceiling, "seed": seed, "window_bp": WINDOW_BP,
            "window_step_bp": WINDOW_STEP_BP, "long_contig_window_bp": WINDOW_BP + WINDOW_STEP_BP,
            "count": DENSITY_COUNT, "method": SAMPLING_METHOD}


def _level_record(level: DisplayLevel) -> dict[str, Any]:
    record: dict[str, Any] = {"target": level.target, "tag": level.tag, "status": level.status}
    if level.status == "built":
        record.update(track_id=level.display_track_id, files=list(level.files), probability=level.probability,
                      records=level.records, densest_window=level.display.as_dict())
    return record


def _read_group_record(track: BundleTrack) -> dict[str, Any]:
    return {
        "label": track.label, "technology": track.technology, "layout": track.layout, "track_id": track.track_id,
        "input_display_names": [track.read1, *([track.read2] if track.read2 else [])],
        "preset": "bwa-mem2 mem" if track.technology == "illumina" else "minimap2 map-ont",
        "counts": {"mapped": track.mapped, "total": track.total},
        "files": list(track.files),
        "full": {"track_id": track.track_id, "densest_window": track.densest.as_dict(),
                 "over_ceiling": track.over_ceiling},
        "coverage": {"track_id": track.coverage_track_id, "file": track.coverage_file, "tool": "mosdepth",
                     "flag_filter": COVERAGE_FLAG_FILTER, "semantics": COVERAGE_SEMANTICS},
        "display_levels": [_level_record(level) for level in track.levels],
        "default_track_id": track.default_track_id,
    }


def _shared_policy(tracks: tuple[BundleTrack, ...]) -> tuple[list[int], int, int]:
    first = tracks[0].levels[0]
    targets = [level.target for level in tracks[0].levels]
    for track in tracks:
        if [level.target for level in track.levels] != targets or any(
                (level.ceiling, level.seed) != (first.ceiling, first.seed) for level in track.levels):
            raise ValidationError(f"Track {track.track_id} was sampled with a different display policy")
    return targets, first.ceiling, first.seed


def make_manifest(
    root: Path, *, sample_name: str, reference_id: str, reference_display: str, annotation_display: str | None,
    contigs: dict[str, int], tracks: tuple[BundleTrack, ...], tool_versions: dict[str, str], run: dict[str, Any],
) -> dict[str, Any]:
    annotated = annotation_display is not None
    return {
        "schema": "quickalign-bundle",
        "schema_version": SCHEMA_VERSION,
        "application": {"name": "quickalign", "version": run.get("pipeline_version", "unknown"), "engine": "nextflow"},
        "sample_name": sample_name,
        "reference": {"id": reference_id, "display_name": reference_display, "files": list(REFERENCE_FILES),
                      "contigs": [{"name": name, "length": length} for name, length in contigs.items()]},
        "annotation": {"display_name": annotation_display, "track_id": ANNOTATION_TRACK_ID,
                       "files": list(ANNOTATION_FILES)} if annotated else None,
        "display_policy": _policy_record(*_shared_policy(tracks)),
        "coverage_overlay_track_id": OVERLAY_TRACK_ID,
        "read_groups": [_read_group_record(track) for track in tracks],
        "warnings": [],
        "tool_versions": dict(sorted(tool_versions.items())),
        "run": dict(sorted(run.items())),
        "jbrowse": {
            "cli_version": tool_versions.get("jbrowse", "not used"),
            "compatibility": "JBrowse 2 Desktop 4.3.0",
            "annotation_track_id": ANNOTATION_TRACK_ID if annotated else None,
            "text_index_attributes": TEXT_ATTRIBUTES.split(",") if annotated else [],
        },
        "files": [_file_record(root, path) for path in _iter_inventory_files(root)],
    }


README_TEMPLATE = """quickalign JBrowse Desktop bundle: {sample}

Opening the bundle
1. Keep this entire directory together.
2. On Linux/macOS, run bash resolve-local.sh from a terminal (Bash required; no Python needed).
3. On Windows, double-click resolve-local.cmd (prefers PowerShell 7/pwsh, falls back to Windows PowerShell),
   or run resolve-local.ps1 in PowerShell.
4. Open the generated {sample}.local.jbrowse file in JBrowse Desktop 4.3.0.
   If the folder was renamed, the generated filename uses its current name.

The initial view shows the reference{annotation}, the coverage overlay and the first read group's default
alignment track at the first contig (up to 100,000 bases). Every other track is in the track selector.

The tracks
- "Coverage (all read groups)": every read group's full-data coverage, one line each (coverage/<track>.bw).
  Switch it to a log scale with the track menu: Score > Scale type > Log scale.
- "<label> (<layout>) · display <=N/100 kb": a sampled copy of the alignments with at most about N records in
  any 100 kb window, so JBrowse can draw it. A sampled read's mate and other alignments are always kept.
  manifest.json records the sampling probability and seed.
- "<label> (<layout>) · full": every alignment (alignments/<track>.bam). When its name says dense regions will
  not render, JBrowse cannot draw it in those regions at any zoom; use the display and coverage tracks there.
  The full BAM stays complete for downloads and command-line tools.
- "<label> (<layout>) · coverage (all reads)": one read group's coverage on its own.
- "Max layout height reached" on a deep alignment track is normal: JBrowse draws the rows that fit.

config.json stays portable and unchanged; local.template.jbrowse uses a bundle-root token.
The generated local file contains paths for the bundle's current location. Run the resolver
again after moving the directory. Browser-downloaded archives may be blocked by Windows
Mark-of-the-Web; unblock the archive or scripts in Windows Properties if necessary.
"""


def write_readmes(root: Path, sample: str, *, annotated: bool) -> None:
    text = README_TEMPLATE.format(sample=sample, annotation=", the annotation" if annotated else "")
    (root / "README.txt").write_text(text, encoding="utf-8", newline="\n")
    escaped = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    (root / "README.html").write_text(
        f"<!doctype html><meta charset=\"utf-8\"><title>quickalign bundle</title><pre>{escaped}</pre>\n",
        encoding="utf-8", newline="\n",
    )


def _inventory(root: Path, records: Any) -> set[str]:
    if not isinstance(records, list):
        raise ValidationError("Manifest file inventory must be a list")
    seen: set[str] = set()
    for record in records:
        if not isinstance(record, dict):
            raise ValidationError("Invalid manifest file record")
        relative = _safe_relative(record.get("path"), context="manifest inventory")
        name = relative.as_posix()
        if name in seen or name == "manifest.json" or relative.name.endswith(".local.jbrowse"):
            raise ValidationError(f"Invalid manifest inventory entry: {name}")
        seen.add(name)
        candidate = _contained_regular_file(root, relative, context="manifest inventory")
        if type(record.get("size")) is not int or record["size"] < 0 or record["size"] != candidate.stat().st_size:
            raise ValidationError(f"Size mismatch for {name}")
        if not isinstance(record.get("sha256"), str) or not re.fullmatch(r"[0-9a-f]{64}", record["sha256"]):
            raise ValidationError(f"Invalid SHA-256 provenance for {name}")
    return seen


def _window(value: Any) -> Window:
    if not isinstance(value, dict) or set(value) != {"contig", "start", "end", "count"} or not all(
            type(value[key]) is int for key in ("start", "end", "count")):
        raise ValidationError("Invalid densest_window in manifest")
    return Window(value["contig"], value["start"], value["end"], value["count"])


def tracks_from_manifest(manifest: dict[str, Any]) -> tuple[BundleTrack, ...]:
    """Rebuild the tracks from a manifest; validate_bundle then requires the manifest to equal their records."""
    try:
        policy = manifest["display_policy"]
        tracks = []
        for group in manifest["read_groups"]:
            source = _window(group["full"]["densest_window"])
            levels = []
            for record in group["display_levels"]:
                level = DisplayLevel(group["track_id"], record["target"], record["status"], policy["ceiling"],
                                     policy["seed"], source)
                if record["status"] == "built":
                    level = replace(level, probability=record["probability"], records=record["records"],
                                    display=_window(record["densest_window"]))
                _check_level(level)
                levels.append(level)
            names = group["input_display_names"]
            tracks.append(BundleTrack(group["track_id"], group["label"], group["technology"], group["layout"],
                                      names[0], names[1] if len(names) > 1 else None, tuple(levels),
                                      group["counts"]["mapped"], group["counts"]["total"]))
    except (KeyError, TypeError, IndexError, AttributeError) as exc:
        raise ValidationError(f"Manifest read groups are malformed: {exc!r}") from exc
    if not tracks or len({track.track_id for track in tracks}) != len(tracks) or any(not track.levels for track in tracks):
        raise ValidationError("Manifest needs read groups with unique track IDs and display levels")
    return tuple(tracks)


def _check_trix(search: Any) -> None:
    def uri(value: Any) -> Any:
        return value.get("uri") if isinstance(value, dict) else None

    if not isinstance(search, list) or len(search) != 1 or not isinstance(search[0], dict) \
            or search[0].get("type") != "TrixTextSearchAdapter":
        raise ValidationError("config.json is missing its Trix text-search adapter")
    adapter = search[0]
    if (uri(adapter.get("ixFilePath")), uri(adapter.get("ixxFilePath")), uri(adapter.get("metaFilePath"))) != TRIX_FILES:
        raise ValidationError("config.json Trix paths do not match the bundle contract")


def validate_bundle(path: Path) -> dict[str, Any]:
    """Check a finished bundle: inventory safety and sizes, the schema-3 manifest, and that config.json and
    local.template.jbrowse are exactly what the manifest implies. Hashes are creation provenance; payloads are
    not re-read, and untracked additions are tolerated."""
    root = Path(path)
    if not root.is_dir() or root.is_symlink():
        raise ValidationError("Bundle path must be a non-symlink directory")
    try:
        root = root.resolve(strict=True)
    except OSError as exc:
        raise ValidationError(f"Could not resolve bundle path: {exc}") from exc
    manifest = _read_json(_contained_regular_file(root, PurePosixPath("manifest.json"), context="manifest"),
                          label="manifest.json", maximum=MAX_MANIFEST_BYTES)
    if not isinstance(manifest, dict) or manifest.get("schema") != "quickalign-bundle" \
            or manifest.get("schema_version") != SCHEMA_VERSION:
        raise ValidationError("Unsupported quickalign bundle manifest (expected schema_version 3)")
    seen = _inventory(root, manifest.get("files"))
    annotation = manifest.get("annotation")
    annotated = annotation is not None
    required = set(BASE_FILES) | (set(ANNOTATION_FILES) | set(TRIX_FILES) if annotated else set())
    if not required <= seen:
        raise ValidationError(f"Required assets missing from manifest: {sorted(required - seen)}")
    if not annotated and any(name.startswith(("annotation/", "trix/")) for name in seen):
        raise ValidationError("Unannotated bundles must not contain annotation or Trix files")
    try:
        reference = manifest["reference"]
        contigs = {contig["name"]: contig["length"] for contig in reference["contigs"]}
        annotation_display = annotation["display_name"] if annotated else None
        if reference["files"] != list(REFERENCE_FILES) or (annotated and annotation != {
                "display_name": annotation_display, "track_id": ANNOTATION_TRACK_ID, "files": list(ANNOTATION_FILES)}):
            raise ValidationError("Manifest reference or annotation files do not match the bundle contract")
    except (KeyError, TypeError) as exc:
        raise ValidationError("Manifest reference or annotation is malformed") from exc
    if not contigs or not all(isinstance(name, str) and type(length) is int and length > 0
                              for name, length in contigs.items()):
        raise ValidationError("Manifest reference contigs are invalid")
    tracks = tracks_from_manifest(manifest)
    for group, track in zip(manifest["read_groups"], tracks, strict=True):
        if group != _read_group_record(track):
            raise ValidationError(f"Manifest read group {track.track_id} is inconsistent")
        if not set(track.files) <= seen:
            raise ValidationError(f"Track files missing from manifest: {track.track_id}")
    if manifest.get("display_policy") != _policy_record(*_shared_policy(tracks)):
        raise ValidationError("Manifest display_policy is inconsistent with its read groups")
    if manifest.get("coverage_overlay_track_id") != OVERLAY_TRACK_ID:
        raise ValidationError("Manifest coverage_overlay_track_id is wrong")

    config = _read_json(root / "config.json", label="config.json", maximum=MAX_CONFIG_BYTES)
    if not isinstance(config, dict):
        raise ValidationError("config.json must contain an object")
    portable = dict(config)
    search = portable.pop("aggregateTextSearchAdapters", None)
    if portable != make_config(contigs, annotation_display, tracks):
        raise ValidationError("config.json does not match the manifest")
    if annotated:
        _check_trix(search)
    elif search is not None:
        raise ValidationError("Unannotated bundles must not configure text search")
    for uri in _config_uris(config):
        if _safe_relative(uri, context="config.json").as_posix() not in seen:
            raise ValidationError(f"Config asset missing from manifest: {uri}")
    template = _read_json(root / "local.template.jbrowse", label="local.template.jbrowse", maximum=MAX_CONFIG_BYTES)
    if template != _localize_config(config):
        raise ValidationError("Local template does not match localized portable config")
    return manifest


def check_inputs(inputs: dict) -> None:
    """Shared by both bundle CLIs: safe prefix, unique IDs, tracks in samplesheet order, a display policy."""
    if not SAFE_TOKEN.match(inputs["prefix"]):
        raise ValidationError(f"Unsafe bundle prefix: {inputs['prefix']!r}")
    ids = [item["track_id"] for item in inputs["tracks"]]
    orders = [item["order"] for item in inputs["tracks"]]
    if not ids or len(set(ids)) != len(ids):
        raise ValidationError("A bundle needs at least one track and unique track IDs")
    if ANNOTATION_TRACK_ID in ids:
        raise ValidationError(f"Track ID {ANNOTATION_TRACK_ID!r} is reserved for the annotation track")
    if orders != sorted(set(orders)):
        raise ValidationError("Tracks must arrive sorted by samplesheet order")
    targets = inputs["run"].get("display_targets")
    if not isinstance(targets, list) or not targets or len(set(targets)) != len(targets) or any(
            type(target) is not int or target < 1 for target in targets):
        raise ValidationError("Bundle inputs need distinct positive integer run.display_targets")


def tracks_from_inputs(inputs: dict, levels: dict[str, tuple[DisplayLevel, ...]]) -> tuple[BundleTrack, ...]:
    return tuple(
        BundleTrack(item["track_id"], item["label"], item["technology"], item["layout"], item["read_names"][0],
                    item["read_names"][1] if len(item["read_names"]) > 1 else None, levels[item["track_id"]])
        for item in inputs["tracks"]
    )


def config_from_inputs(inputs: dict, contigs: dict[str, int], levels: dict[str, tuple[DisplayLevel, ...]]) -> dict[str, Any]:
    """The portable config (without text search) implied by one bundle's inputs and display levels."""
    annotation = inputs["annotation"]
    return make_config(contigs, annotation["display_name"] if annotation else None, tracks_from_inputs(inputs, levels))
```

- [ ] **Step 3: The config CLI** (`bin/qa_bundle_config.py`)

Add `parser.add_argument("--levels", type=Path, required=True)`, import `levels_from_dir`, and write:

```python
    _write_json(args.out, config_from_inputs(inputs, load_contigs(args.contigs), levels_from_dir(args.levels, inputs)))
```

- [ ] **Step 4: The builder** (`bin/qa_build_bundle.py`)

Import from `qa_bundle`: `ANNOTATION_FILES, RESOLVERS, TRIX_FILES, _json_bytes, _localize_config, _write_json,
check_inputs, config_from_inputs, levels_from_dir, load_contigs, make_manifest, parse_flagstat, tracks_from_inputs,
validate_bundle, write_readmes`. Add `from dataclasses import replace`, `from pathlib import PurePosixPath` and
`from qa_versions import merge_versions, tool_versions`, and delete the module's own `RESOLVERS`,
`ANNOTATION_FILES` and `TRIX_FILES`. Replace `build()` with:

```python
def build(inputs: dict, staged: Path, outdir: Path) -> dict:
    check_inputs(inputs)
    if outdir.exists():
        raise ValidationError(f"Bundle directory already exists: {outdir}")
    items = inputs["tracks"]
    ids = [item["track_id"] for item in items]
    staged_ids = sorted(path.name[: -len(".bam")] for path in (staged / "alignments").glob("*.bam"))
    if staged_ids != sorted(ids):
        raise ValidationError(f"Staged BAMs {staged_ids} do not match tracks {sorted(ids)}")
    contigs = load_contigs(staged / "contigs.json")
    levels = levels_from_dir(staged / "levels", inputs)
    tracks = tracks_from_inputs(inputs, levels)
    built = {PurePosixPath(name).name for track in tracks for level in track.built for name in level.files}
    display_dir = staged / "display"
    staged_display = {path.name for path in display_dir.iterdir()} if display_dir.is_dir() else set()
    if staged_display != built:
        raise ValidationError(f"Staged display files {sorted(staged_display)} do not match built levels {sorted(built)}")
    staged_coverage = sorted(path.name for path in (staged / "coverage").glob("*.bw"))
    if staged_coverage != sorted(f"{track_id}.bw" for track_id in ids):
        raise ValidationError(f"Staged coverage {staged_coverage} does not match tracks {sorted(ids)}")
    annotation = inputs["annotation"]
    annotated = annotation is not None
    has_annotation = [(staged / name).is_file() for name in ANNOTATION_FILES]
    if annotated and not all(has_annotation):
        raise ValidationError("Inputs name an annotation but the annotation files are missing from staging")
    if not annotated and any(has_annotation):
        raise ValidationError("Inputs have no annotation but annotation files were staged")
    has_trix = [(staged / name).is_file() for name in TRIX_FILES]
    if annotated and not all(has_trix):
        raise ValidationError("Annotated bundle needs the Trix index staged from JBROWSE_TEXT_INDEX")
    if not annotated and any(has_trix):
        raise ValidationError("Unannotated bundle must not have a Trix index")

    # The staged config came from JBROWSE_CONFIG (+ JBROWSE_TEXT_INDEX). Text-index only adds the
    # aggregate search adapter, so everything else must equal what these inputs produce.
    config = json.loads((staged / "config.json").read_text(encoding="utf-8"))
    search = config.pop("aggregateTextSearchAdapters", None)
    if config != config_from_inputs(inputs, contigs, levels):
        raise ValidationError("Staged config.json does not match these bundle inputs")
    if (search is not None) != annotated:
        raise ValidationError("config.json must have a text-search adapter exactly when annotated")
    if search is not None:
        config["aggregateTextSearchAdapters"] = search
    version_files = sorted((staged / "versions").glob("*.yml"))
    if not version_files:
        raise ValidationError("No versions.yml files were staged for this bundle")

    outdir.mkdir(parents=True)
    copied = REFERENCE_COPIES + ((*ANNOTATION_FILES, *TRIX_FILES) if annotated else ())
    for relative in copied:
        _copy(staged / relative, outdir / relative)
    final = []
    for track in tracks:
        for name in track.full_files:
            _copy(staged / "alignments" / PurePosixPath(name).name, outdir / name)
        _copy(staged / "coverage" / f"{track.track_id}.bw", outdir / track.coverage_file)
        for level in track.built:
            for name in level.files:
                _copy(staged / "display" / PurePosixPath(name).name, outdir / name)
        mapped, total = parse_flagstat((outdir / track.full_files[2]).read_text(encoding="utf-8"))
        final.append(replace(track, mapped=mapped, total=total))
    final_tracks = tuple(final)

    _write_json(outdir / "config.json", config)
    (outdir / "local.template.jbrowse").write_bytes(_json_bytes(_localize_config(config)))
    for name in RESOLVERS:
        shutil.copyfile(staged / "jbrowse_assets" / name, outdir / name)
    os.chmod(outdir / "resolve-local.sh", 0o755)
    write_readmes(outdir, inputs["prefix"], annotated=annotated)
    versions = tool_versions(merge_versions(path.read_text(encoding="utf-8") for path in version_files))
    _write_json(outdir / "manifest.json", make_manifest(
        outdir, sample_name=inputs["prefix"], reference_id=inputs["reference"]["id"],
        reference_display=inputs["reference"]["display_name"],
        annotation_display=annotation["display_name"] if annotated else None,
        contigs=contigs, tracks=final_tracks, tool_versions=versions, run=inputs["run"],
    ))
    validate_bundle(outdir)
    return {
        "reference": inputs["reference"]["id"],
        "reference_order": inputs["reference"]["order"],
        "bundle": outdir.name,
        "read_groups": [
            {"track_id": t.track_id, "label": t.label, "technology": t.technology, "layout": t.layout,
             "order": item["order"], "mapped": t.mapped, "total": t.total}
            for t, item in zip(final_tracks, items, strict=True)
        ],
    }
```

with `REFERENCE_COPIES = ("reference/assembly.fasta", "reference/assembly.fasta.fai")` at module level.

- [ ] **Step 5: Run the unit tests**

Run: `bash tests/unit/run_unit.sh`
Expected: all PASS. The new `test_build_bundle.py` passes, and `test_image.py`, `test_windows.py`,
`test_common.py` and `test_versions.py` are unchanged.

- [ ] **Step 6: Commit**

```bash
git add bin/qa_bundle.py bin/qa_bundle_config.py bin/qa_build_bundle.py tests/unit/test_build_bundle.py
git commit -m "feat: bundle manifest schema 3 with display levels, coverage and overlay; retire schemas 1-2 (Claude Opus 5.5)"
```

### Task 7: Wire the bundle stage to schema 3; capstone acceptance

**Files:**
- Rewrite: `subworkflows/local/build_bundles.nf`
- Modify: `modules/local/jbrowse_config/main.nf`, `modules/local/jbrowse_bundle/main.nf`, `workflows/quickalign.nf`
- Rewrite: `tests/integration/check_bundles.py`
- Create: `tests/integration/check_retarget.py`
- Modify: `tests/integration/check_rerun.py`, `tests/pipeline.sh`, `tests/negatives.sh` (the `reserved` check)

**Interfaces:**
- Consumes: `DISPLAY_TRACKS.out.tracks` (Task 5); `PREPARE_REFERENCES.out.assets` (Task 2); `displayPolicy()`
  (Task 1); the `qa_bundle` CLIs (Task 6).
- Produces: `BUILD_BUNDLES(ch_assets, ch_tracks, jbrowse_assets, bundles, track_order, display)`.

- [ ] **Step 1: `BUILD_BUNDLES`** (`subworkflows/local/build_bundles.nf`, whole file)

```groovy
/*
 * Regroup each reference's tracks and build one bundle per reference, one tool per step:
 * JBROWSE_CONFIG (python) -> JBROWSE_TEXT_INDEX (jbrowse2; annotated references only) ->
 * JBROWSE_BUNDLE (python). References receive different numbers of read groups, so each group's size
 * comes from groupKey(reference, bmeta.n_tracks); tracks are re-sorted into samplesheet order
 * (track_order) because groupTuple collects in completion order. From here on the meta is bmeta, which
 * carries the assignment-dependent fields: these tasks re-run when the assignment changes. Each bundle
 * stages the versions of the tasks that produced its own reference and tracks (#1 M1) and waits only
 * for them (#1 M2).
 */
include { orderedTracks      } from './utils_quickalign'
include { JBROWSE_CONFIG     } from '../../modules/local/jbrowse_config/main'
include { JBROWSE_TEXT_INDEX } from '../../modules/local/jbrowse/text_index/main'
include { JBROWSE_BUNDLE     } from '../../modules/local/jbrowse_bundle/main'
include { ZIP_BUNDLE         } from '../../modules/local/zip_bundle/main'

workflow BUILD_BUNDLES {
    take:
    ch_assets       // [rmeta, fasta, fai, gff.gz|[], tbi|[], contigs.json, [versions.yml]]
    ch_tracks       // [tmeta, bam, bai, flagstat, [level.tsv], [display bam/bai], bigwig, [versions.yml]]
    jbrowse_assets  // Path: assets/jbrowse
    bundles         // List<Map>: planRun().bundles, bmeta per reference
    track_order     // Map: track_id -> samplesheet order
    display         // Map: displayPolicy() [targets: List<Long>, ceiling: Long, seed: Long]

    main:
    def bundleMeta = bundles.collectEntries { bmeta -> [bmeta.id, bmeta] }
    def run = [engine: 'nextflow', pipeline_version: workflow.manifest.version,
               nextflow_version: workflow.nextflow.version.toString(),
               sort_memory_per_worker: params.sort_memory.toString(),
               display_targets: display.targets, display_ceiling: display.ceiling, display_seed: display.seed]

    ch_grouped = ch_tracks
        .map { tmeta, bam, bai, flagstat, levels, displays, bigwig, versions ->
            [groupKey(tmeta.reference, bundleMeta[tmeta.reference].n_tracks),
             tmeta + [order: track_order[tmeta.track_id]], bam, bai, flagstat, levels, displays, bigwig, versions]
        }
        .groupTuple()
        .map { key, tmetas, bams, bais, flagstats, levels, displays, bigwigs, versions ->
            [key.toString(), tmetas, bams, bais, flagstats, levels.flatten(), displays.flatten(), bigwigs, versions.flatten()]
        }

    // [bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats, levels, displays, bigwigs, versions]
    ch_bundle = ch_assets
        .map { rmeta, fasta, fai, gff, tbi, contigs, versions ->
            [rmeta.id, bundleMeta[rmeta.id], fasta, fai, gff, tbi, contigs, versions]
        }
        .join(ch_grouped, by: 0, failOnMismatch: true, failOnDuplicate: true)
        .map { _refId, bmeta, fasta, fai, gff, tbi, contigs, refVersions, tmetas, bams, bais, flagstats, levels, displays, bigwigs, trackVersions ->
            def inputs = [
                prefix    : bmeta.prefix,
                reference : [id: bmeta.id, display_name: bmeta.fasta_name, order: bmeta.order],
                annotation: bmeta.has_gff ? [display_name: bmeta.gff_name] : null,
                tracks    : orderedTracks(tmetas),
                run       : run,
            ]
            [bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats, levels, displays, bigwigs, refVersions + trackVersions]
        }

    JBROWSE_CONFIG(ch_bundle.map { bmeta, inputs, _fasta, _fai, _gff, _tbi, contigs, _bams, _bais, _flagstats, levels, _displays, _bigwigs, _versions ->
        [bmeta, inputs, contigs, levels]
    })

    ch_config = JBROWSE_CONFIG.out.config
        .join(ch_bundle.map { bmeta, _inputs, _fasta, _fai, gff, tbi, _contigs, _bams, _bais, _flagstats, _levels, _displays, _bigwigs, _versions ->
            [bmeta, gff, tbi]
        })
        .branch { bmeta, _config, _gff, _tbi ->
            annotated: bmeta.has_gff
            unannotated: true
        }
    JBROWSE_TEXT_INDEX(ch_config.annotated)
    ch_indexed = JBROWSE_TEXT_INDEX.out.index
        .mix(ch_config.unannotated.map { bmeta, config, _gff, _tbi -> [bmeta, config, []] })
    // The JBrowse CLI's version belongs only to annotated bundles, whose text index it built.
    ch_index_versions = JBROWSE_TEXT_INDEX.out.versions
        .map { bmeta, versions -> [bmeta, [versions]] }
        .mix(ch_config.unannotated.map { bmeta, _config, _gff, _tbi -> [bmeta, []] })

    JBROWSE_BUNDLE(
        ch_bundle
            .join(ch_indexed, failOnMismatch: true, failOnDuplicate: true)
            .join(ch_index_versions, failOnMismatch: true, failOnDuplicate: true)
            .map { bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats, levels, displays, bigwigs, versions, config, trix, indexVersions ->
                [bmeta, inputs, fasta, fai, gff, tbi, contigs, config, trix, bams, bais, flagstats, levels, displays, bigwigs,
                 versions + indexVersions]
            },
        jbrowse_assets
    )

    ch_zip = channel.empty()
    ch_versions = JBROWSE_CONFIG.out.versions
        .mix(JBROWSE_TEXT_INDEX.out.versions.map { _meta, versions -> versions }, JBROWSE_BUNDLE.out.versions)
    if (params.zip.toString() == 'true') {
        ZIP_BUNDLE(JBROWSE_BUNDLE.out.bundle)
        ch_zip = ZIP_BUNDLE.out.zip
        ch_versions = ch_versions.mix(ZIP_BUNDLE.out.versions)
    }

    emit:
    bundle   = JBROWSE_BUNDLE.out.bundle
    counts   = JBROWSE_BUNDLE.out.counts
    zip      = ch_zip
    versions = ch_versions
}
```

- [ ] **Step 2: The two bundle modules**

`modules/local/jbrowse_config/main.nf`: the input becomes
`tuple val(meta), val(inputs), path(contigs, stageAs: 'input/contigs.json'), path(levels, stageAs: 'input/levels/*')`,
and the command becomes
`qa_bundle_config.py --inputs bundle-inputs.json --contigs input/contigs.json --levels input/levels --out config.json`.

`modules/local/jbrowse_bundle/main.nf`: the input block becomes

```groovy
    input:
    tuple val(meta), val(inputs),
          path(fasta,     stageAs: 'inputs/reference/*'),
          path(fai,       stageAs: 'inputs/reference/*'),
          path(gff,       stageAs: 'inputs/annotation/*'),     // [] when unannotated
          path(tbi,       stageAs: 'inputs/annotation/*'),     // [] when unannotated
          path(contigs,   stageAs: 'inputs/contigs.json'),
          path(config,    stageAs: 'inputs/config.json'),      // indexed when annotated
          path(trix,      stageAs: 'inputs/trix'),             // [] when unannotated
          path(bams,      stageAs: 'inputs/alignments/*'),
          path(bais,      stageAs: 'inputs/alignments/*'),
          path(flagstats, stageAs: 'inputs/alignments/*'),
          path(levels,    stageAs: 'inputs/levels/*'),
          path(displays,  stageAs: 'inputs/display/*'),        // [] when no level was built
          path(bigwigs,   stageAs: 'inputs/coverage/*'),
          path(versions,  stageAs: 'inputs/versions/v*.yml')
    path(assets, stageAs: 'inputs/jbrowse_assets')
```

- [ ] **Step 3: The workflow**

In `workflows/quickalign.nf`, `BUILD_BUNDLES` now takes `DISPLAY_TRACKS.out.tracks` directly (drop the
temporary `.map`) and `display` as its last argument:

```groovy
    BUILD_BUNDLES(
        PREPARE_REFERENCES.out.assets,
        DISPLAY_TRACKS.out.tracks,
        file("${projectDir}/assets/jbrowse", glob: false),
        plan.bundles,
        plan.track_order,
        display
    )
```

- [ ] **Step 4: Capstone bundle checks** (`tests/integration/check_bundles.py`, whole file)

```python
#!/usr/bin/env python3
"""Acceptance checks for tests/pipeline.sh: the multi-reference run (display_targets 1,2) and the single-reference
run (default targets), schema-3 bundles, per-reference tool lists (#1 M1), full-BAM identity, relocation."""
import csv
import hashlib
import json
import shutil
import stat
import subprocess
import sys
import zipfile
from pathlib import Path

from fixture_expectations import ANNOTATED, REF_TRACKS, REPO, TRACKS, ZERO_MAPPED, bam_header

sys.path.insert(0, str(REPO / "bin"))
from qa_bundle import OVERLAY_TRACK_ID, validate_bundle  # noqa: E402

BIGWIG_MAGIC = bytes.fromhex("26fc8f88")  # 0x888FFC26, little-endian
# M1: a bundle lists only tools that touched its reference (refB is Nanopore-only; refC is Illumina-only and unannotated).
MUST_LIST = {"refA": {"bwa-mem2", "minimap2", "jbrowse", "mosdepth", "ucsc-bedgraphtobigwig"},
             "refB": {"minimap2", "jbrowse", "mosdepth"}, "refC": {"bwa-mem2", "mosdepth"}}
MUST_NOT_LIST = {"refA": set(), "refB": {"bwa-mem2"}, "refC": {"minimap2", "jbrowse"}}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def collect(value, key, sink):
    if isinstance(value, dict):
        if key in value:
            sink.append(value[key])
        for item in value.values():
            collect(item, key, sink)
    elif isinstance(value, list):
        for item in value:
            collect(item, key, sink)


def check_bundle(bundle: Path, prefix: str, reference_id: str, tracks: list[str], annotated: bool, zero: set[str],
                 targets: list[int], intermediates: Path | None = None) -> dict:
    manifest = validate_bundle(bundle)
    assert manifest["sample_name"] == prefix and manifest["reference"]["id"] == reference_id
    assert manifest["schema_version"] == 3 and manifest["display_policy"]["targets"] == targets, bundle
    groups = manifest["read_groups"]
    assert [g["track_id"] for g in groups] == tracks, bundle
    config = json.loads((bundle / "config.json").read_text())
    head = ["annotation"] if annotated else []
    expected = [*head, OVERLAY_TRACK_ID]
    for g in groups:
        expected += [g["track_id"], *(level["track_id"] for level in g["display_levels"] if level["status"] == "built"),
                     f"{g['track_id']}:coverage"]
    assert [t["trackId"] for t in config["tracks"]] == expected, bundle
    assert config["defaultSession"]["views"][0]["init"]["tracks"] == [
        "assembly-ReferenceSequenceTrack", *head, OVERLAY_TRACK_ID, groups[0]["default_track_id"]], bundle
    assert (bundle / "trix").is_dir() == annotated and (bundle / "annotation").is_dir() == annotated
    assert (bundle / "resolve-local.sh").stat().st_mode & stat.S_IXUSR, "resolve-local.sh lost its executable bit"
    assert not any(p.is_symlink() for p in bundle.rglob("*"))
    for g in groups:
        track = g["track_id"]
        densest = g["full"]["densest_window"]["count"]
        assert [level["status"] for level in g["display_levels"]] == [
            "built" if densest > target else "not_needed" for target in targets], (bundle, track)
        assert (g["counts"]["mapped"] == 0) == (track in zero) and (densest == 0) == (track in zero), (bundle, track)
        assert (bundle / g["coverage"]["file"]).read_bytes()[:4] == BIGWIG_MAGIC, (bundle, track)
        bams = [bundle / "alignments" / f"{track}.bam"] + [
            bundle / level["files"][0] for level in g["display_levels"] if level["status"] == "built"]
        for bam in bams:
            header = bam_header(bam)
            for leak in (str(REPO), str(bundle.parents[2]), "/home/"):
                assert leak not in header, (bam, leak)
        if intermediates is not None:
            source = intermediates / "alignments" / reference_id / f"{track}.bam"
            assert sha256(bundle / "alignments" / f"{track}.bam") == sha256(source), \
                f"{bundle.name}/{track}: the full BAM must be the aligner's output, byte for byte"
    return manifest


def check_zip(bundle: Path) -> None:
    with zipfile.ZipFile(bundle.with_name(bundle.name + ".zip")) as z:
        assert z.testzip() is None
        names = set(z.namelist())
    expected = {f"{bundle.name}/{p.relative_to(bundle).as_posix()}" for p in bundle.rglob("*")
                if p.is_file() and not p.name.endswith(".local.jbrowse")}
    assert names == expected, names ^ expected


def check_relocation(bundle: Path, scratch: Path) -> None:
    """Review Focus 5: every location, including the overlay's nested BigWig subadapters, resolves after a move."""
    moved = scratch / "moved dir $'\"&" / bundle.name
    shutil.copytree(bundle, moved)
    stdout = subprocess.run(["bash", str(moved / "resolve-local.sh")], check=True,
                            capture_output=True, text=True).stdout
    local = json.loads(Path(stdout.strip().splitlines()[-1]).read_text())
    paths, uris = [], []
    collect(local, "localPath", paths)
    collect(json.loads((bundle / "config.json").read_text()), "uri", uris)
    assert paths and len(paths) == len(uris), (len(paths), len(uris))
    assert all(Path(p).is_file() and Path(p).is_relative_to(moved) for p in paths), paths


def main(run_dir):
    run = Path(run_dir)
    jb = run / "multi" / "jbrowse"
    assert sorted(p.name for p in jb.iterdir()) == sorted(
        f"fixture_{ref}.jbrowse{suffix}" for ref in REF_TRACKS for suffix in ("", ".zip"))
    for ref, tracks in REF_TRACKS.items():
        bundle = jb / f"fixture_{ref}.jbrowse"
        manifest = check_bundle(bundle, f"fixture_{ref}", ref, tracks, ref in ANNOTATED, ZERO_MAPPED[ref], [1, 2],
                                run / "multi" / "intermediates")
        tools = set(manifest["tool_versions"])
        assert MUST_LIST[ref] <= tools and not (MUST_NOT_LIST[ref] & tools), (ref, sorted(tools))
        if ref == "refC":
            assert manifest["jbrowse"]["cli_version"] == "not used", manifest["jbrowse"]
            assert manifest["tool_versions"]["samtools"] == "1.22.1", manifest["tool_versions"]
        check_zip(bundle)
    with (run / "multi" / "summary" / "mapping_summary.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(r["reference"], r["track_id"]) for r in rows] == [
        (ref, t) for ref, tracks in REF_TRACKS.items() for t in tracks]
    versions = (run / "multi" / "pipeline_info" / "software_versions.yml").read_text()
    for tool in ("bwa-mem2:", "minimap2:", "samtools:", "bgzip:", "jbrowse:", "mosdepth:", "ucsc-bedgraphtobigwig:",
                 "Nextflow:"):
        assert tool in versions, tool

    single = run / "single" / "jbrowse"
    assert sorted(p.name for p in single.iterdir()) == ["refa.jbrowse"]
    manifest = check_bundle(single / "refa.jbrowse", "refa", "refa", TRACKS, True, ZERO_MAPPED["refA"], [1_000_000])
    assert all(g["default_track_id"] == g["track_id"] for g in manifest["read_groups"]), \
        "the fixture's tracks are far below the default 1M target, so the full BAM is the default track"
    check_relocation(single / "refa.jbrowse", run / "relocation")
    check_relocation(jb / "fixture_refC.jbrowse", run / "relocation-unannotated")
    print("check_bundles: OK")


if __name__ == "__main__":
    main(sys.argv[1])
```

- [ ] **Step 5: Rerun check for the new layout** (`tests/integration/check_rerun.py`)

The bundle's `alignments/` directory now has a `display/` subdirectory. Replace the `names = ...` assertion and
the `zipped = ...` set with:

```python
        names = sorted(p.name for p in (bundle / "alignments").iterdir() if p.is_file())
        assert names == sorted(f"{t}{s}" for t in kept for s in (".bam", ".bam.bai", ".flagstat.txt")), names
        with zipfile.ZipFile(bundle.with_name(bundle.name + ".zip")) as z:
            zipped = {name.split("/")[2].split(".")[0] for name in z.namelist()
                      if "/alignments/" in name and "/display/" not in name}
```

- [ ] **Step 6: Review Focus 3: a targets edit under `-resume`** (`tests/integration/check_retarget.py`)

```python
#!/usr/bin/env python3
"""After a -resume that changes only --display_targets (1,2 -> 1): every preparation, alignment, density scan,
coverage and target-1 display task is CACHED, every bundle is rebuilt with the new policy, and no target-2 file
remains anywhere in the bundles or ZIPs."""
import csv
import sys
import zipfile
from collections import Counter
from pathlib import Path

from fixture_expectations import REDUCED_REF_TRACKS, REPO

sys.path.insert(0, str(REPO / "bin"))
from qa_bundle import validate_bundle  # noqa: E402

CACHED = {"PREPARE_REFERENCE": 3, "SAMTOOLS_FAIDX": 3, "TABIX_BGZIPTABIX": 2, "BWAMEM2_INDEX": 2, "DISPLAY_WINDOWS": 3,
          "CHECK_READS": 4, "BWAMEM2_MEM": 6, "MINIMAP2_ALIGN": 1, "SAMTOOLS_FLAGSTAT": 7,
          "SAMTOOLS_DENSITY": 7, "SAMTOOLS_DISPLAY": 7, "MOSDEPTH": 7, "UCSC_BEDGRAPHTOBIGWIG": 7}


def main(outdir):
    out = Path(outdir)
    for ref, kept in REDUCED_REF_TRACKS.items():
        bundle = out / "jbrowse" / f"fixture_{ref}.jbrowse"
        manifest = validate_bundle(bundle)
        assert manifest["display_policy"]["targets"] == [1], (ref, manifest["display_policy"])
        assert [g["track_id"] for g in manifest["read_groups"]] == kept, ref
        stale = [p.name for p in bundle.rglob("*.2.bam*")]
        assert not stale, (ref, stale)
        with zipfile.ZipFile(bundle.with_name(bundle.name + ".zip")) as z:
            assert not [name for name in z.namelist() if ".2.bam" in name], ref
    trace = out / "pipeline_info" / "execution_trace_retarget.txt"
    with trace.open(newline="") as handle:
        rows = [(row["name"].split(" (")[0].rsplit(":", 1)[-1], row["name"], row["status"])
                for row in csv.DictReader(handle, delimiter="\t")]
    cached = Counter(process for process, _, status in rows if process in CACHED and status == "CACHED")
    recomputed = [name for process, name, status in rows if process in CACHED and status != "CACHED"]
    assert not recomputed and cached == Counter(CACHED), (recomputed, cached)
    for process in ("JBROWSE_CONFIG", "JBROWSE_BUNDLE", "ZIP_BUNDLE"):
        statuses = {name.split(" (")[1].rstrip(")"): status for proc, name, status in rows if proc == process}
        assert statuses == {"refA": "COMPLETED", "refB": "COMPLETED", "refC": "COMPLETED"}, (process, statuses)
    print("check_retarget: OK")


if __name__ == "__main__":
    main(sys.argv[1])
```

- [ ] **Step 7: The capstone runs the retarget and the new checks** (`tests/pipeline.sh`)

After the `rerun` block and **before** `single`, so that the bare `-resume` resumes `rerun`'s session:

```bash
# A second -resume straight after `rerun`: only --display_targets changes (1,2 -> 1).
cp -a "$RUN/rerun" "$RUN/retarget"
"$NF" run "$REPO/main.nf" -profile test,docker --outdir "$RUN/retarget" --trace_report_suffix retarget \
    --input "$REPO/tests/fixtures/reads-reduced.csv" --display_targets 1 -resume 2>&1 | tee "$RUN/retarget.log"
```

After `check_rerun`, add
`qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_retarget.py" "$RUN/retarget" | tee "$RUN/check_retarget.log"`.
Update the header comment to list the retarget run.

- [ ] **Step 8: The `reserved` edge positive reads only the full alignment tracks** (`tests/negatives.sh`)

Replace the inline Python in the `reserved` case with:

```bash
qa_in_utils "$REPO" "$RUN" python3 -c '
import json, sys
tracks = json.load(open(sys.argv[1]))["tracks"]
ids = [t["trackId"] for t in tracks if t["type"] == "FeatureTrack" or (t["type"] == "AlignmentsTrack" and ":" not in t["trackId"])]
assert ids == ["annotation", "annotation-2", "annotation-2-2"], ids
' "$RUN/reserved-out/jbrowse/refa.jbrowse/config.json" || { echo "FAIL reserved: track IDs" >&2; exit 1; }
```

- [ ] **Step 9: Run the gates**

Run: `bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh && bash tests/pipeline.sh && bash tests/negatives.sh`
Expected: lint clean. The capstone prints `check_bundles: OK`, `check_rerun: OK`, `check_retarget: OK`,
`check_display: OK (...)` and `check_coverage: OK (8 tracks)`, then `PASS`. The negatives all show `ok`.

- [ ] **Step 10: Commit**

```bash
git add subworkflows/local/build_bundles.nf modules/local/jbrowse_config modules/local/jbrowse_bundle \
    workflows/quickalign.nf tests/integration tests/pipeline.sh tests/negatives.sh
git commit -m "feat: bundles carry display levels, coverage BigWigs and the overlay; retarget -resume test (Claude Opus 5.5)"
```

### Task 8: Browser acceptance in pinned JBrowse Web 4.3.0

**Files:**
- Create: `containers/quickalign-browser-test/Dockerfile`, `tests/browser/server.mjs`, `tests/browser/render_bundle.mjs`
- Modify: `tests/lib/common.sh` (`qa_in_browser`), `tests/pipeline.sh`

**Interfaces:**
- Produces: `qa_in_browser BUNDLE ARTIFACTS [--densest] [--expect-full-failure]`. It runs `render_bundle.mjs` in
  `localhost/quickalign-browser-test:4.3.0` and exits nonzero on any unmet expectation. Each case writes
  `<case>.json` and `<case>.png` to ARTIFACTS: `default`, and optionally `densest` and `full-at-densest`.

- [ ] **Step 1: The image** (`containers/quickalign-browser-test/Dockerfile`)

```dockerfile
# Tests only (never used by the pipeline): JBrowse Web 4.3.0 served from /opt/jbrowse, driven by
# Playwright 1.55 headless Chromium. Build: docker build -t localhost/quickalign-browser-test:4.3.0 containers/quickalign-browser-test
FROM mcr.microsoft.com/playwright:v1.55.0-noble@sha256:b27e719ecbfef153e13fd24e8341736733bf2658b229677eb21ff57ff5d7fb29
USER root
RUN npm install --global --no-audit --no-fund playwright@1.55.0 @jbrowse/cli@4.3.0 \
    && jbrowse create /opt/jbrowse --tag v4.3.0 --force
ENV NODE_PATH=/usr/local/lib/node_modules:/usr/lib/node_modules
WORKDIR /work
```

Run: `docker build -t localhost/quickalign-browser-test:4.3.0 containers/quickalign-browser-test`
Expected: the image builds, and `docker run --rm localhost/quickalign-browser-test:4.3.0 ls /opt/jbrowse/index.html`
prints the path.

- [ ] **Step 2: The static server** (`tests/browser/server.mjs`)

```js
/** Range-capable static server for render_bundle.mjs: JBrowse Web at /, the bundle at /bundle/, configs from memory. */
import { createReadStream, existsSync, statSync } from 'node:fs';
import { createServer } from 'node:http';
import { extname, resolve, sep } from 'node:path';

const WEB_ROOT = '/opt/jbrowse';
const MIME = {
  '.html': 'text/html', '.js': 'text/javascript', '.json': 'application/json', '.css': 'text/css',
  '.wasm': 'application/wasm', '.svg': 'image/svg+xml', '.png': 'image/png',
};

export async function serve(bundle, configs) {
  const roots = [['/bundle/', resolve(bundle)], ['/', WEB_ROOT]];
  const server = createServer((req, res) => {
    try {
      const pathname = decodeURIComponent(new URL(req.url, 'http://localhost').pathname);
      if (configs.has(pathname)) {
        res.setHeader('Content-Type', 'application/json');
        res.end(JSON.stringify(configs.get(pathname)));
        return;
      }
      const [prefix, root] = roots.find(([p]) => pathname.startsWith(p));
      const path = resolve(root, pathname.slice(prefix.length) || 'index.html');
      if (!(path === root || path.startsWith(root + sep)) || !existsSync(path) || !statSync(path).isFile()) {
        res.writeHead(404);
        res.end();
        return;
      }
      const { size } = statSync(path);
      res.setHeader('Content-Type', MIME[extname(path)] || 'application/octet-stream');
      res.setHeader('Accept-Ranges', 'bytes');
      const range = /^bytes=(\d+)-(\d*)$/.exec(req.headers.range || '');
      if (range && size) {
        const start = Number(range[1]);
        const end = range[2] ? Math.min(Number(range[2]), size - 1) : size - 1;
        if (start > end) { res.writeHead(416); res.end(); return; }
        res.writeHead(206, { 'Content-Range': `bytes ${start}-${end}/${size}`, 'Content-Length': end - start + 1 });
        createReadStream(path, { start, end }).pipe(res);
      } else {
        res.writeHead(200, { 'Content-Length': size });
        createReadStream(path).pipe(res);
      }
    } catch (error) {
      res.writeHead(500);
      res.end(String(error));
    }
  });
  await new Promise(done => server.listen(0, '127.0.0.1', done));
  return { url: `http://127.0.0.1:${server.address().port}`, close: () => new Promise(done => server.close(done)) };
}
```

- [ ] **Step 3: The driver** (`tests/browser/render_bundle.mjs`)

The probe logic is the one validated in the spike (`browser/render.mjs` there): per-block `filled`/`error` on
the pileup and SNP-coverage subdisplays, a 20-second probe timeout that classifies a frozen renderer as a hang,
and the `crash` event.

```js
#!/usr/bin/env node
/**
 * Render a quickalign bundle in pinned JBrowse Web 4.3.0 (tests only).
 *   node render_bundle.mjs --bundle DIR --artifacts DIR [--densest] [--expect-full-failure]
 * Always: the default view must render every track (reference excepted) with no error.
 * --densest: the default view moved to the first read group's densest window must render.
 * --expect-full-failure: that read group's full BAM alone at that window must fail (track error, page crash or
 *   hang), which proves a fixture is dense enough to need the display track.
 * Writes <case>.json and <case>.png per case to --artifacts; exits 1 on any unmet expectation.
 */
import { readFileSync, writeFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { serve } from './server.mjs';

const { chromium } = createRequire(import.meta.url)('playwright');
const REFERENCE_TRACK = 'assembly-ReferenceSequenceTrack';
const TIMEOUT_MS = Number(process.env.RENDER_TIMEOUT_MS || 300000);

function parseArgs(argv) {
  const args = { densest: false, expectFullFailure: false };
  for (let i = 0; i < argv.length; i += 1) {
    const key = argv[i];
    if (key === '--densest') args.densest = true;
    else if (key === '--expect-full-failure') args.expectFullFailure = true;
    else if (key === '--bundle' || key === '--artifacts') args[key.slice(2)] = argv[++i];
    else throw new Error(`unknown argument ${key}`);
  }
  if (!args.bundle || !args.artifacts) throw new Error('--bundle and --artifacts are required');
  return args;
}

// The bundle is served under /bundle/: prefix every relative location.
function served(value) {
  if (Array.isArray(value)) return value.map(served);
  if (value && typeof value === 'object') {
    const out = Object.fromEntries(Object.entries(value).map(([key, item]) => [key, served(item)]));
    if (typeof value.uri === 'string') out.uri = `/bundle/${value.uri}`;
    return out;
  }
  return value;
}

function withView(config, loc, tracks) {
  const copy = structuredClone(config);
  const init = copy.defaultSession.views[0].init;
  init.loc = loc;
  if (tracks) init.tracks = tracks;
  return copy;
}

async function render(browser, url, name, artifacts) {
  const page = await browser.newPage({ viewport: { width: 1600, height: 1000 } });
  const pageErrors = [];
  let crashed = false;
  page.on('crash', () => { crashed = true; });
  page.on('pageerror', error => pageErrors.push(error.message.slice(0, 200)));
  const started = Date.now();
  const result = { case: name, outcome: 'timeout', forceLoad: false, hangs: 0 };
  await page.goto(`${url}/?config=/cfg/${name}.json`);
  const probe = () => page.evaluate(reference => {
    const view = window.JBrowseSession?.views?.[0];
    if (!view || !view.tracks.length) return null;
    const parts = [];
    for (const track of view.tracks) {
      const id = track.configuration.trackId;
      if (id === reference) continue;
      const display = track.displays[0];
      for (const part of display.PileupDisplay ? [display.PileupDisplay, display.SNPCoverageDisplay] : [display]) {
        const blocks = [...(part.blockState?.values() || [])];
        parts.push({
          id, type: part.type, tooLarge: Boolean(part.regionTooLarge),
          error: part.error ? String(part.error).slice(0, 200) : null,
          blockError: blocks.map(block => block.error && String(block.error).slice(0, 200)).find(Boolean) || null,
          filled: blocks.length > 0 && blocks.every(block => block.filled && !block.isRenderingPending),
        });
      }
    }
    return parts;
  }, REFERENCE_TRACK);
  while (Date.now() - started < TIMEOUT_MS) {
    await page.waitForTimeout(2000);
    if (crashed) { result.outcome = 'page-crash'; break; }
    let state;
    try {
      state = await Promise.race([probe(), new Promise((_, reject) => setTimeout(() => reject(new Error('unresponsive')), 20000))]);
    } catch {
      if (crashed) { result.outcome = 'page-crash'; break; }
      result.hangs += 1;
      if (result.hangs >= 3) { result.outcome = 'hang'; break; }
      continue;
    }
    if (!state) continue;
    result.state = state;
    if (state.some(part => part.tooLarge)) {
      // JBrowse's byte-size guard: click through, as a user would, and record that it appeared.
      const button = page.getByRole('button', { name: /force load/i }).first();
      if (await button.count()) { await button.click().catch(() => {}); result.forceLoad = true; }
      continue;
    }
    const failed = state.filter(part => part.error || part.blockError);
    if (failed.length) { result.outcome = 'error'; result.errors = failed; break; }
    if (state.every(part => part.filled)) { result.outcome = 'rendered'; break; }
  }
  result.seconds = Math.round((Date.now() - started) / 1000);
  result.pageErrors = pageErrors.slice(0, 10);
  if (!crashed && result.outcome !== 'hang') {
    await Promise.race([page.screenshot({ path: `${artifacts}/${name}.png` }).catch(() => {}),
      new Promise(done => setTimeout(done, 15000))]);
  }
  writeFileSync(`${artifacts}/${name}.json`, JSON.stringify(result, null, 1));
  await Promise.race([page.close().catch(() => {}), new Promise(done => setTimeout(done, 10000))]);
  return result;
}

const args = parseArgs(process.argv.slice(2));
const manifest = JSON.parse(readFileSync(`${args.bundle}/manifest.json`, 'utf8'));
const config = served(JSON.parse(readFileSync(`${args.bundle}/config.json`, 'utf8')));
const first = manifest.read_groups[0];
const densestWindow = first.full.densest_window;
const densestLoc = `${densestWindow.contig}:${densestWindow.start + 1}..${Math.min(densestWindow.end, densestWindow.start + 100000)}`;
// The failure case goes last: a crashed renderer must not affect the cases that have to render.
const cases = [['default', config, 'rendered']];
if (args.densest) cases.push(['densest', withView(config, densestLoc, null), 'rendered']);
if (args.expectFullFailure) cases.push(['full-at-densest', withView(config, densestLoc, [REFERENCE_TRACK, first.track_id]), 'failure']);

const server = await serve(args.bundle, new Map(cases.map(([name, cfg]) => [`/cfg/${name}.json`, cfg])));
const browser = await chromium.launch();
let ok = true;
for (const [name, , expected] of cases) {
  const result = await render(browser, server.url, name, args.artifacts);
  const met = expected === 'rendered' ? result.outcome === 'rendered' : ['error', 'page-crash', 'hang'].includes(result.outcome);
  ok = ok && met;
  console.log(`${met ? 'ok  ' : 'FAIL'} ${name}: ${result.outcome} (expected ${expected}; ${result.seconds}s${result.forceLoad ? ', force-load clicked' : ''})`);
}
await Promise.race([browser.close(), new Promise(done => setTimeout(done, 10000))]);
await server.close();
process.exit(ok ? 0 : 1);
```

- [ ] **Step 4: The helper** (`tests/lib/common.sh`, at the end)

```bash
# qa_in_browser BUNDLE ARTIFACTS [render_bundle.mjs flags] -> render BUNDLE in pinned JBrowse Web 4.3.0
# (localhost/quickalign-browser-test:4.3.0; build it from containers/quickalign-browser-test).
qa_in_browser() {
    local bundle=$1 artifacts=$2 repo
    shift 2
    repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
    mkdir -p "$artifacts"
    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp \
        -v "$repo:$repo:ro" -v "$bundle:/bundle:ro" -v "$artifacts:/artifacts" -w "$repo/tests/browser" \
        "${QUICKALIGN_BROWSER_IMAGE:-localhost/quickalign-browser-test:4.3.0}" \
        node render_bundle.mjs --bundle /bundle --artifacts /artifacts "$@"
}
```

- [ ] **Step 5: Render every capstone bundle** (`tests/pipeline.sh`, after the Python checks)

```bash
for bundle in "$RUN"/multi/jbrowse/*.jbrowse "$RUN"/single/jbrowse/*.jbrowse; do
    run_name=$(basename "$(dirname "$(dirname "$bundle")")")
    qa_in_browser "$bundle" "$RUN/browser/$run_name-$(basename "$bundle" .jbrowse)" | tee -a "$RUN/browser.log"
done
```

- [ ] **Step 6: Run it**

Run: `bash tests/pipeline.sh`
Expected: four `ok   default: rendered (...)` lines in `browser.log`, one per bundle, and `PASS`. Open one
screenshot, `browser/multi-fixture_refA/default.png`, and check by eye that it shows the reference, the
annotation, the coverage overlay with one line per read group, and the first track's display alignments.

- [ ] **Step 7: Commit**

```bash
git add containers/quickalign-browser-test tests/browser tests/lib/common.sh tests/pipeline.sh
git commit -m "test: render every capstone bundle's default view in pinned JBrowse Web 4.3.0 (Claude Opus 5.5)"
```

### Task 9: Extreme-depth acceptance (`tests/extreme.sh`)

This covers jt-dockerfiles#10's verification items 1, 2, 6 and 7 through the real pipeline: a synthetic fixture
that reproduces the failure, the canonical data kept whole, the display under the ceiling, and a render of the
densest region.

**Files:**
- Create: `tests/lib/make_extreme.py`, `tests/integration/check_extreme.py`, `tests/extreme.sh`

**Interfaces:**
- Consumes: `qa_in_browser` (Task 8), `validate_bundle` (Task 6).

- [ ] **Step 1: The generator** (`tests/lib/make_extreme.py`)

```python
#!/usr/bin/env python3
"""Synthetic extreme-depth input for tests/extreme.sh (issue #2): a 12,447 bp plasmid (the real case's length) and
PAIRS pairs of 2x150 Illumina reads with fragment length N(350, 50) and 0.5% substitutions. Writes plasmid.fasta,
reads_R1.fastq.gz, reads_R2.fastq.gz and reads.csv into OUTDIR. Standard library only; deterministic per seed."""
import argparse
import gzip
import random
from pathlib import Path

LENGTH = 12_447
READ = 150
COMPLEMENT = str.maketrans("ACGT", "TGCA")
SUBSTITUTE = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--pairs", type=int, default=4_000_000)
    parser.add_argument("--seed", type=int, default=20260925)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    ref = "".join(rng.choice("ACGT") for _ in range(LENGTH))
    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "plasmid.fasta").write_text(
        ">plasmid\n" + "\n".join(ref[i:i + 60] for i in range(0, LENGTH, 60)) + "\n")
    # A pool of substitution patterns keeps the per-read cost low enough for millions of reads.
    patterns = [sorted(i for i in range(READ) if rng.random() < 0.005) for _ in range(4096)]
    quality = "F" * READ

    def mutate(seq: str) -> str:
        subs = patterns[rng.randrange(len(patterns))]
        if not subs:
            return seq
        chars = list(seq)
        for i in subs:
            chars[i] = SUBSTITUTE[chars[i]][i % 3]
        return "".join(chars)

    with gzip.open(args.outdir / "reads_R1.fastq.gz", "wt", compresslevel=1) as r1, \
            gzip.open(args.outdir / "reads_R2.fastq.gz", "wt", compresslevel=1) as r2:
        for n in range(args.pairs):
            fragment = max(READ + 20, min(600, int(rng.gauss(350, 50))))
            start = rng.randrange(0, LENGTH - fragment + 1)
            forward = mutate(ref[start:start + READ])
            reverse = mutate(ref[start + fragment - READ:start + fragment].translate(COMPLEMENT)[::-1])
            r1.write(f"@x{n}/1\n{forward}\n+\n{quality}\n")
            r2.write(f"@x{n}/2\n{reverse}\n+\n{quality}\n")
    (args.outdir / "reads.csv").write_text(
        "label,technology,layout,read1,read2\nPlasmid reads,illumina,paired,reads_R1.fastq.gz,reads_R2.fastq.gz\n")
    print(f"make_extreme: {args.pairs} pairs on a {LENGTH} bp plasmid in {args.outdir}")


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: The bundle check** (`tests/integration/check_extreme.py`)

```python
#!/usr/bin/env python3
"""tests/extreme.sh: the synthetic plasmid's bundle validates, its full track is over the ceiling, and the 1M
display level is built at about 1M records per window, under the ceiling, as the default alignment track."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from qa_bundle import validate_bundle  # noqa: E402


def main(bundle: str, pairs: str) -> None:
    records = 2 * int(pairs)
    assert records > 2_500_000, "tests/extreme.sh needs EXTREME_PAIRS > 1,250,000 to exceed the default ceiling"
    manifest = validate_bundle(Path(bundle))
    (group,) = manifest["read_groups"]
    assert group["counts"]["total"] >= records, group["counts"]
    full = group["full"]
    assert full["over_ceiling"] and full["densest_window"]["count"] >= 0.99 * records, full
    (level,) = group["display_levels"]
    assert level["status"] == "built" and level["tag"] == "1M", level
    count = level["densest_window"]["count"]
    assert 950_000 <= count <= 1_050_000 and count <= manifest["display_policy"]["ceiling"], level
    assert group["default_track_id"] == f"{group['track_id']}:display-1M", group["default_track_id"]
    print(f"check_extreme: OK (densest {full['densest_window']['count']} records; display {count}, "
          f"p={level['probability']:.4f})")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
```

- [ ] **Step 3: The script** (`tests/extreme.sh`)

```bash
#!/usr/bin/env bash
# Extreme-depth acceptance (issue #2), about 15-30 minutes: a synthetic 12,447 bp plasmid with 2 x EXTREME_PAIRS
# records of 2x150 reads through the real pipeline with the default display policy. Then pinned JBrowse Web
# 4.3.0 must render the default view and the densest window, and the full BAM alone there must fail.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
PAIRS="${EXTREME_PAIRS:-4000000}"
RUN="$(qa_start_run "acceptance: extreme-depth plasmid, ${PAIRS} pairs, pipeline + JBrowse Web 4.3.0" extreme)"
cd "$RUN"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_extreme.py" "$RUN/input" --pairs "$PAIRS" | tee make_extreme.log
"$NF" run "$REPO/main.nf" -profile docker --input "$RUN/input/reads.csv" --fasta "$RUN/input/plasmid.fasta" \
    --outdir "$RUN/results" --max_cpus "${EXTREME_CPUS:-8}" --max_memory "${EXTREME_MEMORY:-12.GB}" --max_time 4.h \
    2>&1 | tee nextflow.log
BUNDLE="$RUN/results/jbrowse/plasmid.jbrowse"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_extreme.py" "$BUNDLE" "$PAIRS" | tee check_extreme.log
qa_in_browser "$BUNDLE" "$RUN/browser" --densest --expect-full-failure | tee browser.log
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
```

- [ ] **Step 4: Run it**

Run: `bash tests/extreme.sh`
Expected:
- `check_extreme: OK (densest ≈8000000 records; display ≈1000000, p≈0.125)`;
- `ok   default: rendered`, `ok   densest: rendered`, and `ok   full-at-densest: error` (or `page-crash`);
- `PASS`.

Look at `browser/default.png` to confirm the display track and the overlay are drawn. If `full-at-densest`
**renders**, the fixture no longer reproduces the failure: stop and report, don't lower the bar.

- [ ] **Step 5: Commit**

```bash
git add tests/lib/make_extreme.py tests/integration/check_extreme.py tests/extreme.sh
git commit -m "test: extreme-depth plasmid acceptance through the pipeline and JBrowse Web 4.3.0 (Claude Opus 5.5)"
```

### Task 10: Retire parity; documentation; version 0.3.0

**Files:**
- Delete: `tests/parity.sh`, `tests/integration/compare_bundles.py`
- Modify: `README.md`, `tests/README.md`, `CLAUDE.md`, `assets/params.example.yaml`, `nextflow.config`
  (`manifest.version`), `tests/fixtures/make_fixtures.py` (docstring only)

Before editing each document, follow the workspace rule for project-memory files: run
`git status --short -- <file>` and `git diff -- <file>`, then re-read the file, and make targeted edits.

- [ ] **Step 1: Delete the parity gate**

```bash
git rm tests/parity.sh tests/integration/compare_bundles.py
```

In `tests/fixtures/make_fixtures.py`, change the docstring phrase "so the parity gate can compare bundles" to
"(the quickalign 0.1.0 fixture; the parity gate that compared bundles was retired in issue #2)". The committed
fixture files do not change, so `test_fixtures.py` still passes.

- [ ] **Step 2: `nextflow.config` and the example params**

- Set `manifest.version = '0.3.0'`. The bundle contract changed.
- Append to `assets/params.example.yaml`:

```yaml

# Display tracks (README "Display tracks and coverage"). Targets are records overlapping a 100 kb window;
# the first is the default view's level. Every target must be below the ceiling.
display_targets: 1000000           # or a list, e.g. [500000, 1000000, 2000000]
display_ceiling: 2500000
display_seed: 42
```

- [ ] **Step 3: `README.md`**

1. **Overview.** Replace the bundle bullet with:

   > - Each reference gets a relocatable bundle, `<outdir>/jbrowse/<prefix>.jbrowse`. It holds:
   >   - the reference and its annotation (when a GFF was given);
   >   - per assigned read group: the full BAM, a full-data coverage BigWig, and sampled **display** BAMs that
   >     JBrowse can draw however deep the data is;
   >   - a coverage overlay of all read groups;
   >   - resolver scripts for JBrowse Desktop.

   Replace "It has no UI. Annotated bundles keep the 0.1.0 bundle contract; see ..." with "It has no UI. Since
   0.3.0 the bundle contract (manifest schema 3) is this pipeline's own; see
   [Differences from quickalign 0.1.0](#differences-from-quickalign-010)."
2. **Images table.**
   - Add rows:
     - `quay.io/biocontainers/mosdepth:0.3.14--h87be163_2` | mosdepth 0.3.14 | `MOSDEPTH`
     - `quay.io/biocontainers/ucsc-bedgraphtobigwig:482--hdc0a859_0` | bedGraphToBigWig 482 | `UCSC_BEDGRAPHTOBIGWIG`
   - Add `SAMTOOLS_DENSITY` and `SAMTOOLS_DISPLAY` to the samtools row, and `DISPLAY_WINDOWS` to the utility
     image row.
   - Replace the paragraph "No mulled image pairs minimap2 2.31 with samtools 1.22.1 ... when both were used."
     with:

   > No mulled image pairs minimap2 2.31 with samtools 1.22.1, so Nanopore BAMs are sorted by samtools 1.23.1, and
   > every other samtools step uses 1.22.1. A bundle's manifest lists the versions of only the tools that touched
   > its reference. A bundle with Nanopore tracks records `"samtools": "1.22.1, 1.23.1"`; an Illumina-only bundle
   > records `"1.22.1"`.

3. **New section, `## Display tracks and coverage`,** placed before `## Outputs`:

   > JBrowse 4.3.0 cannot draw an alignment track when too many records fall in view. Its decoder aborts with
   > `RuntimeError: unreachable`, or the window runs out of memory. In tests on a 12,447 bp plasmid, a BAM failed
   > at about 3.2–4 million records in view, whatever the zoom. So each read group gets three kinds of track.
   >
   > - **Full** (`<label> (<layout>) · full`) is every alignment, exactly as the aligner wrote it
   >   (`alignments/<track>.bam`). Where a window holds more than `--display_ceiling` records, its name adds
   >   "dense regions will not render; use a display track". JBrowse shows an error panel in those regions at
   >   any zoom, and the track's circular-arrow retry icon restores it after you move elsewhere. Other regions
   >   of the same track work normally. The file stays complete for downloads and command-line tools.
   > - **Display** (`<label> (<layout>) · display ≤1M/100 kb`) is a sampled copy that JBrowse can draw. Every
   >   reference is cut into windows: a contig of up to 100 kb is one window, and longer contigs get 110 kb
   >   windows every 10 kb. The pipeline counts every record overlapping each window. For each value of
   >   `--display_targets` that the track's densest window exceeds, it keeps each read with probability
   >   `target / densest` (`samtools view --subsample-seed`), so the densest window holds about `target` records.
   >   - Selection hashes the read name, so a kept read keeps its mate and its other alignments.
   >   - The same seed always selects the same reads.
   >   - Levels are nested: every read in the 500k track is also in the 1M track.
   >   - A target the track is already below produces no display track. The run fails if a sampled track still
   >     exceeds `--display_ceiling` in any window.
   > - **Coverage** (`<label> (<layout>) · coverage (all reads)`) is `coverage/<track>.bw` from mosdepth over the
   >   full BAM. It is per-base depth excluding unmapped, secondary, QC-fail and duplicate records; it counts
   >   overlapping mates once and does not count deletions (the same as `samtools depth -a -s`). One probability
   >   applies to a whole track, so a display track keeps its relative depths. To compare depth *between* read
   >   groups, use the coverage tracks.
   >
   > **Coverage (all read groups)** overlays every read group's coverage as one line each, on a linear scale that
   > rescales to the view. When a very deep contig and ordinary contigs share the view, switch it to a log scale
   > from the track menu: **Score → Scale type → Log scale**.
   >
   > **Default view:** the reference, the annotation, the coverage overlay, and the first read group's default
   > alignment track, at the first contig (up to 100 kb). The default track is the first `--display_targets`
   > level if it was built, otherwise the full BAM, which is then already below that target. "Max layout height
   > reached" on a deep alignment track is normal: JBrowse draws the rows that fit.
   >
   > | Param | Default | Meaning |
   > |---|---|---|
   > | `display_targets` | `1000000` | Records per 100 kb window for each display level; comma-separated (or a YAML list) for several levels, e.g. `500000,1000000,2000000`. The first is the default view's level. |
   > | `display_ceiling` | `2500000` | No display track may exceed this in any window; every target must be below it. Tested safe in JBrowse Web and Desktop 4.3.0. |
   > | `display_seed` | `42` | Sampling seed. |
   >
   > Changing only these params under `-resume` re-runs the sampling for new targets and rebuilds the bundles.
   > Alignments, window counts and coverage are reused.

4. **Outputs.** Replace the paragraphs from "An **annotated** bundle has the old layout unchanged ..." through
   "... resolver scripts are byte-identical to quickalign 0.1.0's." with the *Bundle layout (schema 3)* tree from
   this plan's Design, followed by:

   > `manifest.json` (`schema_version: 3`) records:
   > - the reference;
   > - the annotation, or `null`;
   > - the display policy: targets, ceiling, seed and window rules;
   > - for each read group, its files, its densest window, whether the full track is over the ceiling, the
   >   coverage semantics, and each display level: `built` (with its probability, record count and densest
   >   window) or `not_needed`;
   > - the default track;
   > - the versions of the tools that touched this reference;
   > - an inventory of every file with its size and SHA-256.
   >
   > Every bundle is validated before it is published: `config.json` must be exactly what the manifest implies.
   > A reference without a GFF has no `annotation/` or `trix/` files, no annotation track and no text search.

   Add to the `--save_intermediates` sentence:

   > `intermediates/display/<reference id>/` holds `<track>.windows.tsv`, `<track>.<tag>.level.tsv`,
   > `display/<track>.<tag>.bam(.bai)`, the mosdepth outputs and `<track>.bw`.
   > `intermediates/references/<reference id>/<reference id>.windows.bed` holds the windows.

5. **Parameters table.** Add the three `display_*` rows (the same text as above), and add their launch errors to
   the list of parameter errors.
6. **Multiple references, "Optional GFF".** Replace the bullet with:

   > **Optional GFF.** A reference with a GFF gets the annotation track and feature-name search. A reference with
   > a blank `gff` (`plasmid` above) gets a bundle without them: no `annotation/` files, no `annotation` track, no
   > Trix index, and `"annotation": null` in the manifest.

7. **Open a bundle.** Replace "The initial view shows the reference, annotation, and first BAM ... Additional BAM
   tracks remain available in the track selector." with "The initial view is described under
   [Display tracks and coverage](#display-tracks-and-coverage); every other track is in the track selector."
   Delete the paragraph "For an unannotated (`schema_version: 2`) bundle ...".
8. **Differences table.** Add rows:
   - `One BAM track per read group, the full data` | `Full BAM, display BAMs sampled below --display_ceiling, a coverage BigWig, and an all-read-group overlay (issue #2)`
   - `Bundle contract fixed (manifest schema 1)` | `Manifest schema 3; schemas 1 and 2 are no longer written or validated`

- [ ] **Step 4: `tests/README.md`**

- Remove the parity requirement line, the `JT_DOCKERFILES` row, the `### tests/parity.sh` section and "and the
  parity gate" in *Fixtures*.
- Add a `QUICKALIGN_BROWSER_IMAGE` row (default `localhost/quickalign-browser-test:4.3.0`, "the JBrowse Web 4.3.0
  render image"), and add its build command to *Before you start*.
- Replace the command chain with:

```bash
bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh && bash tests/sampling.sh && \
bash tests/pipeline.sh && bash tests/negatives.sh && bash tests/extreme.sh
```

- Update the unit-test description (count and files: `test_windows.py`; the schema-3 builder and validator), the
  functions description (display params and `levelTag` parity), the pipeline section (`multi` with
  `--save_intermediates true`; the `retarget` run; `check_display.py`, `check_coverage.py`, `check_retarget.py`;
  M1 tool lists and M2 `CACHED` bundles; the browser render; the new artifact directories `retarget/`,
  `coverage/`, `browser/`), and the negatives count (25 cases: 21 must fail with their message; 4 edge positives, the three existing plus
  `colon_contig`).
- Add these sections:

> ### `tests/sampling.sh`
>
> Samples a synthetic 20,000-template BAM that includes secondary and supplementary records, with
> `samtools view --subsample-seed 42` at 0.10, 0.20 and 0.40, in the pinned samtools 1.22.1 image. **Proves**
> (`check_sampling.py`) that every sampled template keeps all of its records of every class, and that the three
> levels are nested. This is the behaviour the display tracks rely on.
> **Artifacts:** `<stamp>-sampling-<pid>/` with `RUN.txt`, `source.sam`, `source.bam`, `p*.bam`, `*.tsv`,
> `check_sampling.log` and `RESULTS.txt`.
>
> ### `tests/extreme.sh`
>
> About 15–30 minutes. It generates a 12,447 bp plasmid with `EXTREME_PAIRS` (default 4,000,000) 2×150 read pairs
> (`tests/lib/make_extreme.py`) and runs the pipeline with the default display policy. `EXTREME_CPUS` and
> `EXTREME_MEMORY` set the resource ceilings. **Proves:**
> - `check_extreme.py`: the bundle validates, the full track is over the ceiling, and the 1M display level is
>   built at about 1M records per window, under the ceiling, as the default track;
> - in pinned JBrowse Web 4.3.0, the default view and the densest window render, and the full BAM alone at the
>   densest window fails, which shows the fixture reproduces the original failure.
>
> **Artifacts:** `<stamp>-extreme-<pid>/` with `RUN.txt`, `input/`, `results/`, `work/`, `nextflow.log`,
> `check_extreme.log`, `browser/` (`<case>.json`, `<case>.png`) and `RESULTS.txt`.

- [ ] **Step 5: `CLAUDE.md`**

Replace the section `## The bundle contract is frozen` (all four bullets) with:

```markdown
## Bundle contract (manifest schema 3)
- `bin/qa_bundle.py` owns the contract: `make_config`, `make_manifest`, `validate_bundle`. Schema 3 is the only
  schema written or validated. The 0.1.0 parity contract (schemas 1/2, `tests/parity.sh`) was retired in issue #2.
- `validate_bundle` rebuilds the tracks from the manifest and requires `config.json` (minus the Trix adapter) to
  equal `make_config()` of them. Change config and manifest together, never one alone.
- Each read group has a full BAM (`alignments/<track>.bam`, byte-identical to the aligner output), a coverage
  BigWig (`coverage/<track>.bw`), and display BAMs (`alignments/display/<track>.<tag>.bam`) for the
  `--display_targets` its densest window exceeds. `overlay:coverage` overlays the BigWigs. IDs with `:` are
  generated, so they can never collide with a label. `annotation` stays reserved in both allocators.
- Display thresholds are evidence-based (plan `2026-09-25-display-density.md`, Evidence). BAM, not CRAM: CRAM
  display files failed at about 2.5M records. `.bai`, not CSI: CSI crashed the Desktop window on dense contigs.
- The resolvers in `assets/jbrowse/` rewrite every `LocalPathLocation`, including nested ones; new file types
  need no resolver change. `check_relocation` proves it.
```

In `## One container per tool`, replace "every other samtools step is 1.22.1; `tests/parity.sh` shows records and
`@HD/@SQ/@RG` still match 0.1.0 exactly." with "every other samtools step is 1.22.1." Replace "e.g. the samtools
dumps in `tests/parity.sh`" with "e.g. the samtools and bigWigToBedGraph steps in `tests/pipeline.sh`".

In `## Cache-stable meta maps`, add lmeta:

```markdown
  tmeta = gmeta + `{id: "<ref>.<track>", reference}`, lmeta = tmeta + `{target, tag}` (SAMTOOLS_DISPLAY only).
  The display seed and ceiling reach tasks through `task.ext`, never meta.
```

Add a section:

```markdown
## Versions travel with the data
- Every process that feeds a manifest emits `tuple val(meta), path('versions.yml'), emit: versions`. Subworkflows
  carry the files in the per-track and per-reference tuples, and `BUILD_BUNDLES` stages only the bundle's own
  (#1 M1). There is no run-wide barrier (#1 M2). `DUMP_SOFTWARE_VERSIONS` alone collates run-wide.
- Joins between per-track/per-reference channels use `failOnMismatch: true, failOnDuplicate: true`.
```

Update `## Verify` to the new chain (Step 4), plus
`docker build -t localhost/quickalign-browser-test:4.3.0 containers/quickalign-browser-test`.

- [ ] **Step 6: Lint and unit tests; commit**

Run: `bash tests/lint.sh && bash tests/unit/run_unit.sh`
Expected: clean, then PASS.

```bash
git add -A README.md tests/README.md CLAUDE.md assets/params.example.yaml nextflow.config tests/fixtures/make_fixtures.py
git commit -m "docs: display tracks, coverage and schema 3; retire the 0.1.0 parity gate; version 0.3.0 (Claude Opus 5.5)"
```

### Task 11: Final verification, Desktop acceptance, handoff

- [ ] **Step 1: The whole chain on a clean tree**

`git status` must be clean. Build both images, then run:

```bash
bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh && bash tests/sampling.sh && \
bash tests/pipeline.sh && bash tests/negatives.sh && bash tests/extreme.sh
```

Expected: every script ends `PASS`, and every `RUN.txt` shows the branch HEAD with `dirty: no`. Record each
`Artifacts:` path.

- [ ] **Step 2: Desktop acceptance (the user, manually)**

1. Zip `<extreme run>/results/jbrowse/plasmid.jbrowse` and hand it to the user with this checklist:
   - resolve with `resolve-local.cmd` (Windows) or `bash resolve-local.sh` (macOS), then open the
     `.local.jbrowse` in JBrowse **Desktop** 4.3.0;
   - the default view renders the overlay and `Plasmid reads (paired) · display ≤1M/100 kb` without an error;
   - the overlay and the per-track coverage render (Review Focus 5: nested local paths);
   - Score → Scale type → Log scale works on the overlay;
   - opening `… · full — dense regions will not render …` shows an error panel, not a window crash.
2. Record the user's result in the handoff. Any failure is a blocker that goes back to the design, not a code
   tweak.

- [ ] **Step 3: Handoff message**

List the branch HEAD SHA, every `Artifacts:` path from Step 1, and the Desktop result. Then, with the user's OK,
open the PR, and when it merges:
- comment on #1 that M1 and M2 are fixed, citing the PR, and that M8's last item was dropped by decision;
- close #2 with the PR link.

## GitHub issues filed with this plan (#3, #4; text as filed)

**Optional CRAM output.** Title: "Optional CRAM output for full and display alignments". Body: quickalign#2 kept
BAM throughout. In JBrowse Web 4.3.0, synthetic CRAM display files crashed the page at about 2.5M records in
view, against about 3.5–4M for BAM (spike FINDINGS.md §2). CRAM's per-slice index did let the *full* track render
zoomed in on a dense contig (§3). A CRAM option needs:
- its own lower ceiling, validated in Desktop;
- CRAI plus `CramAdapter` config and the reference as `sequenceAdapter`;
- relocation for the new locations;
- a samtools conversion module that checks record counts.

**Coordinate-deduplicated view.** Title: "Optional coordinate-deduplicated display track". Body: jt-dockerfiles#10
§4, deferred from quickalign#2. `samtools collate` → `fixmate -m` → `sort` → `markdup`, labelled
*coordinate-deduplicated* and never replacing the canonical data. On short or high-copy references independent
molecules share coordinates, so this is a visualization choice. A deduplicated plasmid can still exceed the
ceiling, so it needs its own display levels. The other agent's real-data run showed a deduplicated CRAM with about
805k records rendered in Web 4.3.0.

## Self-review notes

- **Spec coverage:**
  - params → Task 1; M1/M2 → Task 2; sampling semantics → Task 3; windows/density/levels → Task 4;
  - coverage → Task 5; schema 3 → Task 6; wiring, retarget and relocation → Task 7;
  - Web render → Task 8; extreme fixture → Task 9; parity retirement and docs → Task 10;
  - Desktop and GitHub → Task 11.
  - jt-dockerfiles#10 verification items 1, 2, 4, 5, 6, 7, 9, 10 and 11 are covered. Item 3 (coverage values)
    is `check_coverage.py`. Item 8 (dedup) is deferred.
- **Deliberate differences from #10 and #2:**
  - BAM instead of CRAM;
  - no 2M "high-detail" default: the list param covers it;
  - one probability per track;
  - 110 kb stepped windows instead of fixed 100 kb tiles;
  - the full track stays selectable, with a warning;
  - the overlay default is linear.

  Each follows a user decision or the Evidence.
- **Type consistency:** `levelTag`/`level_tag` (Tasks 1, 4, 6); the level record keys (Task 4 module, Task 6
  `LEVEL_FIELDS`/`BUILT_FIELDS`); the `DISPLAY_TRACKS.out.tracks` tuple (Tasks 4, 5, 7); the `JBROWSE_BUNDLE`
  staging directories (Task 7 module, Task 6 builder).
