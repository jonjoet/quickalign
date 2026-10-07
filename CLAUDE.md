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

## Conventions (nf-core shape, as in cc_gcev)
- One process per `modules/local/<tool>/main.nf` (UPPER_SNAKE_CASE). `subworkflows/local/{prepare_references,
  align_reads,display_tracks,build_bundles,mixed_population,call_mixed_variants,count_composition}.nf` compose them; `workflows/quickalign.nf` composes the subworkflows; `main.nf`
  runs `validateParams()` then `QUICKALIGN()`.
- **meta maps** everywhere: `tuple val(meta), path(...)`, `tag "${meta.id}"`. `[]` stands for "no file" on an
  optional path input (no GFF).
- Every process emits `versions.yml`, collated into `pipeline_info/software_versions.yml` and the bundle manifests.
- Tool arguments go through `task.ext.args` / `task.ext.args2` (the aligners' `-m ${params.sort_memory}` for
  `samtools sort` is `ext.args2`).
- **All** `publishDir` routing and `ext` settings live in `conf/modules.config`; the default is
  `publishDir = [ enabled: false ]`. Resource labels and `resourceLimits` are in `conf/base.config`.
- `bin/` Python scripts are stdlib-only and auto-added to PATH; **progress → stderr, data → files**. Invalid input
  raises `qa_common.ValidationError`: one line on stderr, exit 1.

## One container per tool
- Each module runs one tool from its own pinned BioContainer (tag + digest in its `container` line), except the
  `bin/` script modules, which use the locally built utility image (tag only; see below).
- Mulled images are only for aligner → `samtools sort` pipes: `BWAMEM2_MEM` (bwa-mem2 2.3 + samtools 1.22.1) and
  `MINIMAP2_ALIGN` (minimap2 2.31 + samtools 1.23.1; no 2.31 + 1.22.1 build exists). Every other samtools step is
  1.22.1.
- `localhost/quickalign-utils:0.1.0` (`containers/quickalign-utils/`) is Python-only and runs only `bin/` scripts.
  `tests/unit/test_image.py` fails if a tool (samtools, bgzip, tabix, minimap2, bwa-mem2, jbrowse, node) is
  added to it. Keep the `localhost/` prefix: an unqualified tag makes Docker pull `docker.io/...` when the image
  is missing.
- A step that needs a second tool becomes a second module, e.g. `JBROWSE_CONFIG` (python) →
  `JBROWSE_TEXT_INDEX` (jbrowse2) → `JBROWSE_BUNDLE` (python).
- Test scripts that need tool output get it from the same pinned images through `qa_in_image`
  (`tests/lib/common.sh`), e.g. the samtools and bigWigToBedGraph steps in `tests/pipeline.sh`. The check scripts themselves run in
  the utility image (`qa_in_utils`).

## Bundle contract (manifest schemas 3/4)
- `bin/qa_bundle.py` owns the contract: `make_config`, `make_manifest`, `validate_bundle`. Both flags false writes schema 3; mixed_population or skip_display_tracks writes schema 4.
  Both schemas are validated; schemas 1/2 remain retired. The 0.1.0 parity contract (schemas 1/2, `tests/parity.sh`) was retired in issue #2.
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
  `parseReferences`, `parseReadGroups`, `planRun`, `checkOutdir`), which run before any channel exists — never
  from inside a channel-operator closure, where `error()` can be swallowed. Collection closures inside those
  functions are fine.
- Content errors (FASTA, GFF, FASTQ) come from the `bin/` scripts inside `PREPARE_REFERENCE` and `CHECK_READS`.

## Cache-stable meta maps
- A process's `val(meta)` holds only facts that determine its result (Nextflow hashes every input value):
  gmeta `{id, track_id, label, technology, layout, read_names}`, rmeta `{id, fasta_name, gff_name, has_gff}`,
  tmeta = gmeta + `{id: "<ref>.<track>", reference}`, lmeta = tmeta + `{target, tag}` (SAMTOOLS_DISPLAY and DISPLAY_LEVEL only).
  The display seed and ceiling reach tasks through `task.ext`, never meta.
- Assignment-wide data (track counts, samplesheet order, bundle prefix, a read group's other references, the BWA
  decision) lives in `planRun()`'s `assignments` / `bundles` / `track_order`. Only routing and the bundle stage
  (`JBROWSE_CONFIG` onward, meta = bmeta) read it.
- `tests/integration/check_functions.py` pins the key sets; `tests/integration/check_rerun.py` asserts `CACHED`
  statuses after an assignment edit under `-resume`.

## Boolean params
- Command-line values are strings in Nextflow 26.04: `--zip` arrives as `'true'`, and `--zip false` as the
  string `'false'`, which Groovy treats as true. Test flags with `params.<name>.toString() == 'true'`, never
  with Groovy truth or `instanceof Boolean`. `validateParams()` accepts only `true`/`false`.
- Params set in a profile's `params {}` block are not visible to `process.resourceLimits`, so `conf/test*.config`
  also set `process.resourceLimits` directly.

## Host rules (inherited from the workspace CLAUDE.md)
- Build and test **inside Docker**; no host package installs. Nextflow itself is the per-user pixi install.
- Test output goes to `~/qbk-code/tmp/quickalign/<stamp>-<slug>-<pid>/` with `RUN.txt` written first
  (`qa_start_run`). Never use `/tmp`. Never delete test outputs; cite the exact `Artifacts:` path.
- Launch pipeline runs from a scratch directory under `~/qbk-code/tmp`: `work/` lands in the cwd, and a bare
  `-resume` resumes the most recent session launched there.
- Commit messages name the model that did the work, e.g. `docs: ... (Claude Opus 5.5)`.

## Mixed observations (0.4.0)
- Read `docs/plans/2026-10-06-mixed-population.md` and its dated factual erratum; do not edit it.
- `mixedPolicy()` normalizes the complete caller/composition policies eagerly, independently of enable state.
  Mixed tasks consume canonical ALIGN_READS BAMs, never DISPLAY_TRACKS. Preserve exact tmeta keys.
- `MIXED_POPULATION` anchors both producer results on expected assignment IDs. BUILD_BUNDLES joins per track
  before per-reference grouping. No global collect of analysis outputs; disabled directory inputs are [].
- Mask1796 retains supplementary segments. Counts are observations, not molecules or clone frequencies.
  Composition uses full-depth samtools with proper-pair overlap adjustment, BQ>=1, BAQ off, no configured cap.
- Caller-native REF must exactly match prepared FASTA. FreeBayes internally converts R and other non-ACGTN
  symbols to N; an emitted mismatch fails the reference bundle, including composition. No rewrite/drop/skip.
  Literal-N observations can pass without establishing mutation/mixture. Both converters require DNA-IUPAC;
  baseline reference validation is broader. README records the late-failure and untested native-X caveats.
- `DISPLAY_SKIPPED` consumes counts+ordered targets only; seed/ceiling are task.ext keys. It replaces both
  sampling processes only when skip=true and emits one skipped level per target. Counts/coverage stay active.
- All production args/resources/publication are centralized in conf/*.config. New heavy tasks use
  process_mixed (one CPU, 12 GB/16 h initially, clamped); converters use process_single.
- Current SUP depth/chemistry/calibration and whole-bacterial-genome throughput remain unknown. Synthetic
  software gates establish neither rare detection nor accuracy. Desktop acceptance is a separate release blocker.

## Verify
`bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh && bash tests/sampling.sh &&
bash tests/window_counts.sh && bash tests/pipeline.sh && bash tests/negatives.sh && bash tests/extreme.sh &&
bash tests/mixed_caller.sh && bash tests/mixed_caller.sh --iupac-probe && bash tests/composition.sh &&
bash tests/mixed_population.sh`.
The mandatory ambiguity probe is separate; default mixed_caller does not include it. Then run serially from
that frozen feature snapshot, with DENSE_SOURCE_RUN explicitly set to the preceding fresh extreme Artifacts path:
`bash tests/extreme.sh --reuse-source-run "$DENSE_SOURCE_RUN" --mixed_population true` and
`bash tests/extreme.sh --reuse-source-run "$DENSE_SOURCE_RUN" --mixed_population true --skip_display_tracks true`.
No old-base dense RUN is an eligible final resume destination. Preserve outputs and cache in place.
Build the images first: `docker build -t localhost/quickalign-utils:0.1.0 containers/quickalign-utils` and
`docker build -t localhost/quickalign-browser-test:4.3.0 containers/quickalign-browser-test`.
