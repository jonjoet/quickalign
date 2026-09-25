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

## Conventions (nf-core shape, as in cc_gcev)
- One process per `modules/local/<tool>/main.nf` (UPPER_SNAKE_CASE). `subworkflows/local/{prepare_references,
  align_reads,build_bundles}.nf` compose them; `workflows/quickalign.nf` composes the subworkflows; `main.nf`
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
  1.22.1; `tests/parity.sh` shows records and `@HD/@SQ/@RG` still match 0.1.0 exactly.
- `localhost/quickalign-utils:0.1.0` (`containers/quickalign-utils/`) is Python-only and runs only `bin/` scripts.
  `tests/unit/test_image.py` fails if a tool (samtools, bgzip, tabix, minimap2, bwa-mem2, jbrowse, node) is
  added to it. Keep the `localhost/` prefix: an unqualified tag makes Docker pull `docker.io/...` when the image
  is missing.
- A step that needs a second tool becomes a second module, e.g. `JBROWSE_CONFIG` (python) →
  `JBROWSE_TEXT_INDEX` (jbrowse2) → `JBROWSE_BUNDLE` (python).
- Test scripts that need tool output get it from the same pinned images through `qa_in_image`
  (`tests/lib/common.sh`), e.g. the samtools dumps in `tests/parity.sh`. The check scripts themselves run in
  the utility image (`qa_in_utils`).

## The bundle contract is frozen
- The `# ---- PORTED (verbatim) ----` … `# ---- END PORTED ----` block of `bin/qa_bundle.py` and
  `assets/jbrowse/*` (the resolvers) are copied from `d9cea0f` and must not change without a parity decision.
  The only deliberate edit in the block is the rename `validate_bundle` → `_validate_bundle_v1`.
- Annotated bundles are manifest `schema_version: 1`, the unchanged 0.1.0 contract, and must pass d9cea0f's own
  validator (`tests/parity.sh`). Unannotated bundles are `schema_version: 2`: the same minus annotation files,
  the `annotation` track and the Trix index; `"annotation": null`. `validate_bundle` dispatches on the version.
- The track ID `annotation` is reserved in both allocators (`qa_common.track_ids`, Groovy `trackIds`).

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
  tmeta = gmeta + `{id: "<ref>.<track>", reference}`.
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

## Verify
`bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh && bash tests/pipeline.sh &&
bash tests/negatives.sh && bash tests/parity.sh`. Build the utility image first:
`docker build -t localhost/quickalign-utils:0.1.0 containers/quickalign-utils`.
