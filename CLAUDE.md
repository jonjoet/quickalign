# quickalign — developer notes for Claude

Nextflow DSL2 pipeline: align Illumina and Oxford Nanopore read groups to explicitly assigned references and
publish one portable JBrowse 2 Desktop bundle per reference. Replaces the quickalign 0.1.0 CLI + Streamlit tool
(`jt-dockerfiles/CLI_tools/quickalign` @ `d9cea0f`); there is no UI.

## Authoritative design
- `README.md` is the public interface (inputs, params, outputs, resources). `tests/README.md` lists every test
  entry point, what it proves and where its artifacts go.
- `docs/superpowers/plans/2026-09-24-quickalign-nextflow.md` holds the design ("Design (the spec)") and the user's
  settled decisions: one bundle per reference, explicit `reference` column in long format, fail-closed FASTQ,
  optional GFF (schema 2 bundle), new repo. Do not edit the plan.
- `docs/superpowers/plans/2026-09-25-display-density.md` holds issue #2's design (display tracks, coverage,
  manifest schema 3, #1 M1/M2) and the evidence behind its thresholds. It supersedes the 2026-09-24 plan's bundle
  contract. Do not edit it either.
- `docs/superpowers/plans/2026-10-01-window-counts.md` holds issue #12's design: one-pass window counts
  (`WINDOW_COUNTS`, `DISPLAY_LEVEL`, `bin/qa_window_counts.py`) replace `samtools bedcov`. It supersedes the
  2026-09-25 plan's counting method and rule (placed unmapped records now count).
- `docs/superpowers/plans/2026-10-12-mapper-and-display-skip.md` holds the 0.4.0 design: minimap2 `-x sr -B4` as
  the Illumina default, `--illumina_aligner bwa-mem2`, and `--skip_display_tracks`, with the scope table of what
  was taken from PR17 (mixed-population analysis was not; it is preserved on
  `preserve/pr17-mixed-population-for-schav`). It supersedes the earlier plans' "Illumina -> BWA-MEM2".

- `docs/superpowers/plans/2026-11-28-rnaseq-phase1-stranded-coverage.md` and the amendment in
  `2026-11-26-rnaseq-coverage.md` define stranded coverage, schema 5 and its verification gates. Preserve both plans.
  `docs/research/2026-11-28-stranded-coverage-method.md` explains why the subtraction method is correct, with a
  measured worked example and the decision history.
- `docs/superpowers/plans/2026-11-28-rnaseq-phase2-scaled-coverage.md` and its header amendments define scale
  modes, per-reference denominators, product routing and the acceptance gates. Preserve the plan.
- `docs/superpowers/plans/2026-11-29-rnaseq-phase3-groups-and-preset.md` and its binding header amendments define
  groups-sheet projection, the RNA-seq preset, grouped legends and the 0.5.0 acceptance gates. Preserve the plan.
- `docs/superpowers/plans/2026-11-29-scale-factors.md` defines supplied scale factors,
  GFF strand colours and the 0.5.1 acceptance gates. Preserve the plan.

## Conventions (nf-core shape, as in cc_gcev)
- One process per `modules/local/<tool>/main.nf` (UPPER_SNAKE_CASE). `subworkflows/local/{prepare_references,
  align_reads,display_tracks,build_bundles}.nf` compose them; `workflows/quickalign.nf` composes the subworkflows; `main.nf`
  runs `validateParams()` then `QUICKALIGN()`. Tool-specific variants can nest under the tool, as in
  `modules/local/mosdepth/strand_passes/main.nf` beside `modules/local/mosdepth/main.nf` and
  `modules/local/samtools/display/main.nf`.
- **meta maps** everywhere: `tuple val(meta), path(...)`, `tag "${meta.id}"`. `[]` stands for "no file" on an
  optional path input (no GFF).
- Every process emits `versions.yml`, collated into `pipeline_info/software_versions.yml` and the bundle manifests.
- Tool arguments go through `task.ext.args` / `task.ext.args2` (the aligners' `-m ${params.sort_memory}` for
  `samtools sort` is `ext.args2`).
- **All** `publishDir` routing and `ext` settings live in `conf/modules.config`; the default is
  `publishDir = [ enabled: false ]`. Resource labels and `resourceLimits` are in `conf/base.config`.
- `bin/` Python scripts are stdlib-only and auto-added to PATH; **progress → stderr, data → files**. Invalid input
  raises `qa_common.ValidationError`: one line on stderr, exit 1.

## Aligners
- `MINIMAP2_ALIGN` aligns both technologies and picks the route inside the module from `meta.technology` and
  `meta.layout`: `-ax map-ont` (`PL:ONT`) for Nanopore, `-ax sr -B4` (`PL:ILLUMINA`) for Illumina, plus `--frag=no`
  for a declared single-end group. Keep the Nanopore command line as it is.
- minimap2 pairs reads by name. `CHECK_READS` rejects consecutive pairs with one read name, and the module fails
  a paired BAM holding any record that lacks the paired flag or exactly one mate flag. BWA-MEM2 applies the
  same post-sort guard to paired and interleaved groups. The guard runs in every coverage mode.
- `BWAMEM2_INDEX` and `BWAMEM2_MEM` run only with `--illumina_aligner bwa-mem2` (`planRun()`'s `needs_bwa`, the
  `bwa` branch in `ALIGN_READS`). The pinned build misplaces reads at contig starts (README "Illumina aligner");
  `tests/mapper.sh` pins both the defect and the default aligner's correct placements.
- No circular-reference handling: references are linear, and origin artifacts are accepted.

## One container per tool
- Each module runs one tool from its own pinned BioContainer (tag + digest in its `container` line), except the
  `bin/` script modules, which use the locally built utility image (tag only; see below).
- Mulled images are only for aligner → `samtools sort` pipes: `BWAMEM2_MEM` (bwa-mem2 2.3 + samtools 1.22.1) and
  `MINIMAP2_ALIGN` (minimap2 2.31 + samtools 1.23.1; no 2.31 + 1.22.1 build exists). Every other samtools step is
  1.22.1. The bwa-mem2 2.3 build prints `2.2.1` as its version, and that is what the manifests record.
- `localhost/quickalign-utils:0.1.0` (`containers/quickalign-utils/`) is Python-only and runs only `bin/` scripts.
  `tests/unit/test_image.py` fails if a tool (samtools, bgzip, tabix, minimap2, bwa-mem2, jbrowse, node) is
  added to it. Keep the `localhost/` prefix: an unqualified tag makes Docker pull `docker.io/...` when the image
  is missing.
- A step that needs a second tool becomes a second module, e.g. `JBROWSE_CONFIG` (python) →
  `JBROWSE_TEXT_INDEX` (jbrowse2) → `JBROWSE_BUNDLE` (python).
- Test scripts that need tool output get it from the same pinned images through `qa_in_image`
  (`tests/lib/common.sh`), e.g. the samtools and bigWigToBedGraph steps in `tests/pipeline.sh`. The check scripts themselves run in
  the utility image (`qa_in_utils`).

## Bundle contract (manifest schema 5)
- `bin/qa_bundle.py` owns the contract: `make_config`, `make_manifest`, `validate_bundle`. Schema 5 is the only
  schema written or validated. The 0.1.0 parity contract (schemas 1/2, `tests/parity.sh`) was retired in issue #2.
- `validate_bundle` rebuilds the tracks from the manifest and requires `config.json` (minus the Trix adapter) to
  equal `make_config()` of them. Change config and manifest together, never one alone.
- The GFF annotation display colours plus-strand features red, minus-strand features blue and unstranded features grey.
- Each read group has a full BAM (`alignments/<track>.bam`, byte-identical to the aligner output), one or more coverage
  BigWigs and display BAMs (`alignments/display/<track>.<tag>.bam`) for the
  `--display_targets` its densest window exceeds. With `--skip_display_tracks`, `DISPLAY_SKIPPED` replaces
  `SAMTOOLS_DISPLAY` and `DISPLAY_LEVEL`: every level is `skipped`, a bundle's levels are all skipped or none
  are, and no display file may exist. The full BAM is then the default track only when its densest window is at
  or below the first target; otherwise `default_track_id` is `null` and no alignment track opens.
- A read group's `preset` (`ILLUMINA_PRESETS`, `NANOPORE_PRESET`) comes from `run.illumina_aligner` in the bundle
  inputs. The validator ties the manifest's `run` record to what was built from it (`_check_run`): every preset
  must follow from its technology and `run.illumina_aligner`, and `run`'s display fields must equal
  `display_policy`.
- `CoverageProducts` derives the available forms from technology and run options, and validates the method
  ID against `bin/qa_strand_methods.json`. The selected BigWig paths must agree with the inventory, config and
  coverage tree. Separate `plus/`, `minus/` and `scaled/` directories allow dotted IDs to coexist.
- `STRAND_DEPTH` consumes the original BAM/BAI, existing mosdepth total U and FAI. It emits signed bedGraphs,
  a method ID and the tool versions. Keep masks, the interval merge and the split-BAM oracle behind this seam.
  Only the signed merge receives library direction. The seam selects its writer IDs eagerly. The merge
  stages the descriptor and its Python sources as inputs so recipe and code edits invalidate cached results.
- `SCALE_COVERAGE` streams one selected integer bedGraph at a time and stages its scripts for cache invalidation.
  It uses a supplied factor when present and the shared flagstat denominator parser otherwise. BedGraph and
  flagstat inputs stage under `input/` so a group named `plus` or `minus` can write its output in the work root.
  `JBROWSE_BUNDLE` records supplied factors with `source: "supplied"`. The config repeats each supplied factor
  as `metadata.scaleFactor` on individual scaled tracks. The validator rederives denominator-based records
  from the inventoried flagstat.
- Coverage conversion uses one `UCSC_BEDGRAPHTOBIGWIG` process keyed by track and product directory.
  The all-samples fallback opens the first available form in order, raw unstranded, raw signed, scaled
  unstranded, scaled signed. Each Nanopore line in a signed overlay uses that overlay's unit.
- Schema 5 requires `grouped_overlays`. It stores ordered overlay names and members with `track_id`, `group`
  and `color`. Each projected overlay uses the last available form for its own members from the same form
  order. It opens in place of the all-samples fallback. The config retains the all-samples selector entries
  and applies the same default alignment and locus rules.
- Grouped track IDs are `overlay:group:<name>`. The display height fits 12 px per subadapter plus padding,
  with a 200 px minimum. Signed legends prefix `+`, `−` or fallback `±`. The shared name helper pads text
  measured by JBrowse 4.3.0. Grouped legends use original labels and group names, and both signs share the
  member's colour.
- `_read_json` rejects duplicate fields in the manifest, config and local template. Generated IDs use `:`.
  `annotation` and `overlay` stay reserved in both allocators.
- Display thresholds are evidence-based (plan `2026-09-25-display-density.md`, Evidence). BAM, not CRAM: CRAM
  display files failed at about 2.5M records. `.bai`, not CSI: CSI crashed the Desktop window on dense contigs.
- The resolvers in `assets/jbrowse/` rewrite every `LocalPathLocation`, including nested ones; new file types
  need no resolver change. `check_relocation` proves it.

## Versions travel with the data
- Every process that feeds a manifest emits `tuple val(meta), path('versions.yml'), emit: versions`. Subworkflows
  carry the files in the per-track and per-reference tuples, and `BUILD_BUNDLES` stages only the bundle's own
  (#1 M1). There is no run-wide barrier (#1 M2). `DUMP_SOFTWARE_VERSIONS` alone collates run-wide.
- Joins between per-track/per-reference channels use `failOnMismatch: true, failOnDuplicate: true`.

## Strict syntax
- `bash tests/lint.sh` (`nextflow lint .`, default v2 parser) must be clean for every `.nf` and `.config`.
- No `for`/`while` loops (iterate with `each`/`eachWithIndex`/`collect`/`find`), no top-level `def` in config,
  no `import`, `channel.` not `Channel.`. A closure variable cannot be called like a function, so helpers such as
  `shellQuote` are module-level functions.

## Samplesheet errors
- Raised only from the eager functions in `subworkflows/local/utils_quickalign/main.nf` (`validateParams`,
  `parseReferences`, `parseReadGroups`, `parseGroupedOverlays`, `parseScaleFactors`, `planRun`, `checkOutdir`).
  These run before any channel exists. Never raise samplesheet errors from inside a channel-operator closure,
  where `error()` can be swallowed. Collection closures inside those functions are fine.
- Content errors (FASTA, GFF, FASTQ) come from the `bin/` scripts inside `PREPARE_REFERENCE` and `CHECK_READS`.

## Cache-stable meta maps
- A process's `val(meta)` holds only facts that determine its result (Nextflow hashes every input value):
  gmeta `{id, track_id, label, technology, layout, read_names}`, rmeta `{id, fasta_name, gff_name, has_gff}`,
  tmeta = gmeta + `{id: "<ref>.<track>", reference}`, lmeta = tmeta + `{target, tag}` (SAMTOOLS_DISPLAY and DISPLAY_LEVEL only).
  The display seed and ceiling reach tasks through `task.ext`, never meta. `--illumina_aligner` and
  `--skip_display_tracks` only route (`illuminaAligner()`, `displayPolicy()`) and reach the bundle through
  `inputs.run`. Coverage policy also stays out of the process meta maps. The coverage modes route products
  and the library direction goes to the signed merge. Scaler and converter take `val(product)` beside meta.
  The scaler takes a factor as a separate value, and each bundle receives only its assigned factors alongside
  the tracks' `strand_method` values. `tests/stranded_coverage.sh` verifies those transitions under `-resume`.
- Assignment-wide data (track counts, samplesheet order, bundle prefix, a read group's other references, the BWA
  decision) lives in `planRun()`'s `assignments` / `bundles` / `track_order`. Only routing and the bundle stage
  (`JBROWSE_CONFIG` onward, meta = bmeta) read it.
- `parseGroupedOverlays` uses the literal eight-hue, four-shade palette. First appearances of groups and their
  labels across the whole sheet set the row and column before reference filtering. `planRun()` carries only
  projected groups for each reference to `BUILD_BUNDLES`, which stages that list from `JBROWSE_CONFIG` onward.
- `tests/integration/check_functions.py` pins the key sets; `tests/integration/check_rerun.py` asserts `CACHED`
  statuses after an assignment edit under `-resume`.

## Boolean params
- Command-line values are strings in Nextflow 26.04: `--zip` arrives as `'true'`, and `--zip false` as the
  string `'false'`, which Groovy treats as true. Test flags with `params.<name>.toString() == 'true'`, never
  with Groovy truth or `instanceof Boolean`. `validateParams()` accepts only `true`/`false`.
- `strandedCoveragePolicy()` is the sole reader of `rnaseq` and the three coverage enums. Null enums resolve to
  the ordinary or preset defaults. An explicit string enum wins, including `'off'` in an older params file.
  The preset requires an explicit library direction and assumes unspliced transcripts. The resolved fields
  alone reach routing and `run`, so equivalent settings share cache hashes.
  `validateParams()` rejects bare enum flags and non-string YAML values. Quote `'off'` in YAML.
- Params set in a profile's `params {}` block are not visible to `process.resourceLimits`, so `conf/test*.config`
  also set `process.resourceLimits` directly.

## Host rules (inherited from the workspace CLAUDE.md)
- Build and test **inside Docker**; no host package installs. Nextflow itself is the per-user pixi install.
- Test output goes to `~/qbk-code/tmp/quickalign/<stamp>-<slug>-<pid>/` with `RUN.txt` written first
  (`qa_start_run`). Never use `/tmp`. Never delete test outputs; cite the exact `Artifacts:` path.
  One exception to this and the workspace rule: passing `tests/extreme.sh` and `tests/strand_depth.sh --benchmark[-full]`
  runs delete their own files over 5 MiB (`qa_drop_large`; `QA_KEEP_LARGE=1` keeps them).
- Launch pipeline runs from a scratch directory under `~/qbk-code/tmp`: `work/` lands in the cwd, and a bare
  `-resume` resumes the most recent session launched there.
- Commit messages name the model that did the work, e.g. `docs: ... (Claude Opus 5.5)`.

## Verify
`bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh && bash tests/sampling.sh &&
bash tests/window_counts.sh && bash tests/mapper.sh && bash tests/pipeline.sh && bash tests/negatives.sh &&
bash tests/extreme.sh && bash tests/extreme.sh --skip_display_tracks true &&
bash tests/strand_depth.sh && bash tests/strand_depth.sh --benchmark && bash tests/stranded_coverage.sh`.
At acceptance also run `bash tests/strand_depth.sh --benchmark-full` for the 500-million-row case.
Build the images first: `docker build -t localhost/quickalign-utils:0.1.0 containers/quickalign-utils` and
`docker build -t localhost/quickalign-browser-test:4.3.0 containers/quickalign-browser-test`.
