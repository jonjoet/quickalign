# quickalign (Nextflow) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the quickalign Python CLI + Streamlit UI (`jt-dockerfiles/CLI_tools/quickalign`) with a
Nextflow DSL2 pipeline in `~/qbk-code/quickalign`. It accepts the same read-group inputs and publishes the same
relocatable JBrowse 2 Desktop bundle, now **one bundle per reference** for any number of references. The
samplesheet states which read groups go to which reference.

**Architecture:** nf-core-style layout as practised in `cc_gcev`, `cc_asat` and `reannot`: `main.nf` validates
params and calls `workflows/quickalign.nf`, which composes three local subworkflows (`PREPARE_REFERENCES`,
`ALIGN_READS`, `BUILD_BUNDLES`) built from one-process-per-file modules under `modules/local/`. A `reference`
column in the read-group samplesheet assigns each read group to one reference. The long format follows
nf-core/nanoseq's per-row reference: repeat a row to align the same reads to more references. Per-reference
tracks are regrouped with `groupTuple` using a per-reference `groupKey` size and passed to a Python bundle
builder (`bin/qa_build_bundle.py`). The builder is ported from the old tool's `bundle.py`. Annotated bundles
keep the old contract byte-for-byte. Annotation is optional, and a reference without a GFF gets a documented
`schema_version: 2` bundle.

**Tech Stack:** Nextflow 26.04 (strict v2 syntax, the default parser), Docker. **One container per tool**, as in
`cc_asat`/`cc_gcev`/`reannot`:

- Pinned BioContainers: samtools 1.22.1, htslib 1.22.1, bwa-mem2 2.3 and jbrowse2 4.3.0.
- BioContainers *mulled* images, only for the two aligner→`samtools sort` pipes: bwa-mem2 2.3 + samtools 1.22.1, and minimap2 2.31 + samtools 1.23.1. gcev uses the same pattern for its minimap2 step.
- `quickalign/utils:0.1.0` (`python:3.12.12-slim` + `procps` + `pytest`), which contains **no bioinformatics tools** and runs only the pipeline's own stdlib-only `bin/` scripts. This matches `cc_gcev/utils`.

**Spec:** There is no separate spec document. The **Design** section below is the spec. It is derived from
`~/qbk-code/jt-dockerfiles/CLI_tools/quickalign` at commit `d9cea0f2d2741fdca91176823a65fe3d83091c08` (README,
`src/quickalign/*.py`, `tests/`). It is also shaped by the user's decisions of 2026-09-24:

- one bundle per reference
- explicit read-group→reference assignment
- fail-closed FASTQ
- optional GFF
- a new repo

Implementers should read both the Design section and that source.

## Pre-execution verification status (2026-09-24, read before starting)

The plan text was executed as a probe before any implementation, so some gates are known-good and others have never run.
**Nothing is implemented yet.** `~/qbk-code/quickalign` is a git repo (initialized at `4692aaf` with this plan and a
`.gitignore`); Task 1 Step 1 only verifies that.

**Review round (2026-09-24, Codex review of `4692aaf`).** Codex's review, reproductions and provenance are in
`~/qbk-code/tmp/quickalign-plan-review-20260924T231106Z/` (`review.md`, `probe.py`, `probe-results.json`, `RUN.txt`).
This revision makes these changes:

1. **The track ID `annotation` is reserved** in both allocators (`qa_common.track_ids`, Groovy `trackIds`), and
   `check_inputs` rejects it. Previously the label `Annotation` got the ID `annotation`, which duplicates the built-in
   annotation track, and schema-1 validation rejected the bundle. quickalign 0.1.0 had the same defect. This is the
   one deliberate change to its slug rule (Design, Inputs).
2. **Process meta maps hold only per-task facts** (Global Constraints). Before, `CHECK_READS`, `PREPARE_REFERENCE`,
   `BWAMEM2_INDEX` and the aligners received `references`, `n_tracks`, `prefix` and `order`. Any assignment change
   therefore invalidated their cache. `planRun()` now returns the assignment-dependent data separately
   (`assignments`, `bundles`, `track_order`). `tests/pipeline.sh` now asserts `CACHED` statuses from the re-run's
   trace.
3. **Every FASTQ header is checked for conflicting mate designators**, single-end input included, as `d9cea0f` did.
4. **The unit runner keeps its output:** a `RUN.txt` directory with `pytest.log` and `--basetemp`.

Verifying these changes found three more bugs, also fixed here:

5. **`tests/pipeline.sh` never tested `-resume`.** A bare `-resume` resumes the most recent session launched from the
   directory, and the single-reference run came between `multi` and `rerun`. The probe's re-run trace shows 0 of 50
   tasks `CACHED`. The re-run now comes straight after `multi`.
6. **Command-line booleans are strings in Nextflow 26.04.** A bare `--zip` arrives as `'true'`, and `--zip false`
   arrives as the string `'false'`, which Groovy treats as true. The old `instanceof Boolean` gate therefore rejected
   `--zip` and `--save_intermediates` given on the command line, and `tests/run_stage.sh` failed at launch. Both
   flags are now compared with `.toString() == 'true'` everywhere. `tests/negatives.sh` covers this (`zip_value`,
   `cli_flags`).
7. **`tests/functions.sh` expected `'refA'` in the `dup` message.** Single-reference mode lowercases the id to `refa`.

**Verified for this revision:** evidence is in `~/qbk-code/tmp/quickalign-review-fixes-20260924T231857Z/`, whose
`RUN.txt` pins plan commit `4692aaf` + these edits. `pipe/` is the earlier probe's assembled pipeline with every code
block changed here applied. `port_blocks.py` wrote the whole-file blocks back into this plan from `pipe/`, after
asserting that each replaced block equalled the earlier probed file. Every stage below passed on `pipe/`; the run
directories are under `runs/`:
- `nextflow lint .`: 27 files, no errors and no warnings.
- `tests/unit/run_unit.sh`: 75 passed (`runs/20260924T232714Z-unit-2045347`).
- `tests/functions.sh`: `check_functions: OK` and all 17 negatives (`runs/20260924T232714Z-functions-2045547`).
- `tests/run_stage.sh`: `check_references: OK` (`runs/20260924T232758Z-references-2052290`) and `check_alignments: OK`
  (`runs/20260924T232818Z-alignments-2066025`). This was their first run.
- `tests/negatives.sh`: all 17 cases (`runs/20260924T232840Z-negatives-2079823`). This was its first run.
- `tests/pipeline.sh`: `check_bundles: OK`, `check_rerun: OK` (`runs/20260924T232945Z-capstone-2102069`). The re-run
  trace shows all 28 preparation, check and alignment tasks `CACHED`. Only refA's `JBROWSE_CONFIG` and
  `JBROWSE_TEXT_INDEX` re-ran, plus the per-run bundle, zip and summary steps.

`runs/` also holds earlier runs from before findings 5–7 were fixed: `functions-1974452` failed on `dup`, and
`references-2039531`/`alignments-2039787` failed on `--save_intermediates`. They are records of those bugs, not evidence
for this revision.

**Earlier probe (superseded where the code changed).** Evidence: `~/qbk-code/tmp/quickalign-plan-probe-20260924T222717Z/`. It is not a git checkout, so its `RUN.txt` says `commit: none`; treat it as a reference, not as evidence for the implemented tree.
- `nextflow lint` is clean for all 27 `.nf`/`.config` files as written here (`lintall/`, `pipe/`).
- The Task 4 planner (`planRun`) gives the expected results on the fixture, and its negative messages reach the console (`repo/`, `multi.json`, `neg/`).
- All 69 unit tests pass in the plan's `quickalign/utils` image (`py/`), with `bin/qa_bundle.py` assembled exactly as Task 7 Step 5 instructs from `d9cea0f`.
- `tests/pipeline.sh` (the Task 8 capstone) passed on the pipeline assembled from this plan (`runs/20260924T225001Z-capstone-1796733/`):
  - `check_bundles: OK` and `check_rerun: OK`, so neither Task 8 Step 7 fallback is needed
  - the mapping summary matches `fixture_expectations.py`
  - each process ran in exactly the image listed in Global Constraints (audited from `work/*/.command.run`)
- `jbrowse text-index` in the jbrowse2 BioContainer only adds `aggregateTextSearchAdapters` to `config.json`, and it works without the BAMs present (`ti/`).

**Never run yet:**
- **`tests/parity.sh` (Task 10)**, the key gate. Open question: whether samtools 1.23.1 in the minimap2 mulled image changes the nanopore BAM's sorted records or `@HD/@SQ/@RG` relative to the old tool (samtools 1.22.1). If it does, report it to the user; do not loosen the comparison.

**Probe side effect:** a local Docker tag `quickalign/utils:0.1.0` exists, built from this plan's Dockerfile. Task 1 rebuilds it from the same file.

**Execution:** subagent-driven execution is recommended, but the user has not yet chosen a method or said "go". Ask before starting Task 1.

## Global Constraints

- Nextflow `>= 26.04.0` (`manifest.nextflowVersion = '!>=26.04.0'`). All `.nf`/`.config` files must pass `nextflow lint .` under the default (v2) parser. Do not use `NXF_SYNTAX_PARSER=v1`, top-level `def` in config, `import` statements, `for`/`while` loops (iterate with `each`/`collect`/`find`; verified 2026-09-24 that the v2 parser rejects loops), or `Channel.` (use `channel.`).
- **Container rule: one container per tool, and each module does one tool's job.** A module runs exactly one tool from exactly one image. The only multi-package images are the BioContainers mulled images for an aligner whose SAM stream is piped straight into `samtools sort`: writing uncompressed SAM to disk instead is not viable for real data, and this is gcev's `MINIMAP2_ALIGN_READS` pattern. The pipeline's own Python scripts run in `quickalign/utils`, which has no bioinformatics tools; `test_image.py` asserts that samtools, minimap2, bwa-mem2 and jbrowse are *absent*. A step that needs two unrelated tools becomes two modules, as the JBrowse bundle does (config → text index → assembly).
- Tool versions are pinned:
  - bwa-mem2 bioconda package `2.3`; the program reports `2.2.1`. `BWAMEM2_INDEX` (single-tool image) and `BWAMEM2_MEM` (mulled image) contain the **same** bioconda build `bwa-mem2-2.3-he70b90d_0` (verified 2026-09-24 from each image's `conda-meta`), so the index format always matches.
  - minimap2 `2.31`.
  - samtools `1.22.1` everywhere except the minimap2 mulled image, which carries `1.23.1`. No mulled image pairs minimap2 2.31 with samtools 1.22.1 (checked 2026-09-24). minimap2's version decides the alignments; Task 10's parity gate checks that sorted records and `@HD/@SQ/@RG` are unchanged.
  - htslib `1.22.1`, JBrowse CLI `4.3.0`, Python `3.12.12`.
- Pinned images (all pulled and inspected 2026-09-24; every one has `bash` and `ps`, except the Python base, which gets `procps` in the Dockerfile):
  - `quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2`: `SAMTOOLS_FAIDX`, `SAMTOOLS_FLAGSTAT`
  - `quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293`: `TABIX_BGZIPTABIX`
  - `quay.io/biocontainers/bwa-mem2:2.3--he70b90d_0@sha256:374f4b910b4b04d32772fccd4cab1cdcd0758356856a960cfa8b1edebfd38c9f`: `BWAMEM2_INDEX`
  - `quay.io/biocontainers/mulled-v2-e5d375990341c5aef3c9aff74f96f66f65375ef6:8f3ad900103a4eb7fde71bb8b4841b1f18683f3f-0@sha256:745d77cb2b44de57e403357b1eb96e9c845a43c3ec9e83ed2a8c62a21bd2a8c5` (bwa-mem2 2.3 + samtools 1.22.1): `BWAMEM2_MEM`
  - `quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:b411340b52d82a9c276d87c7a3dcffc880be762f-0@sha256:966a1318a02cc3cda1785ccf62a4db2390e88dd48f303befa6c4a0a89a241a49` (minimap2 2.31 + samtools 1.23.1): `MINIMAP2_ALIGN`
  - `quay.io/biocontainers/jbrowse2:4.3.0--hdfd78af_0@sha256:80f091a08e1735ae1f50f79ec9061b1299ab685abafb8002524517fa46bfd5ae`: `JBROWSE_TEXT_INDEX`
  - `quickalign/utils:0.1.0` from `containers/quickalign-utils/`, base `python:3.12.12-slim@sha256:f3fa41d74a768c2fce8016b98c191ae8c1bacd8f1152870a3f9f87d350920b7c`. Used by every `bin/` script module: `PREPARE_REFERENCE`, `CHECK_READS`, `JBROWSE_CONFIG`, `JBROWSE_BUNDLE`, `ZIP_BUNDLE`, `MAPPING_SUMMARY`, `DUMP_SOFTWARE_VERSIONS`.
- Bundle contract:
  - An **annotated** bundle is frozen at `d9cea0f`. It has manifest `schema: quickalign-bundle` with `schema_version: 1`, the same file layout, the root token `__QUICKALIGN_BUNDLE_ROOT__`, and resolver scripts byte-identical to `d9cea0f`. It must pass **d9cea0f's own** `quickalign.bundle.validate_bundle` (Task 10).
  - An **unannotated** bundle is `schema_version: 2`, which is the same contract minus:
    - the annotation files
    - the `annotation` track
    - the Trix text index and `aggregateTextSearchAdapters`

    Its manifest has `"annotation": null`, and its default view shows `[reference, first BAM]`.
- One bundle per reference, published as `<outdir>/jbrowse/<prefix>.jbrowse`. `prefix` is `<sample_name>_<reference id>` when `--sample_name` is set and `<reference id>` otherwise. A reference that no read group is assigned to is an error.
- The read-group samplesheet has columns `label,technology,layout,read1,read2,reference` (`.csv`, or `.tsv` for tab-separated). The old 5-column format without `reference` is accepted only when exactly one reference is defined.
- The reference samplesheet has columns exactly `id,fasta,gff`, and `gff` may be blank.
- Relative paths resolve against the samplesheet's own directory, as in the old tool.
- At least 2 CPUs per alignment task. The thread split matches the old `allocate_threads`: for `total == 2` it is aligner 1 / sort 0; otherwise sort = `max(1, total // 3)` and aligner = `max(1, total - 1 - sort)`.
- Pipelines run in Docker with `docker.runOptions = '-u $(id -u):$(id -g)'`. Every test runs in Docker or in Nextflow on the host, with no host package installs. Test output goes to `~/qbk-code/tmp/quickalign/<UTC stamp>-<slug>-<pid>/` with `RUN.txt` written before the first command. Never use `/tmp`. Test outputs are not deleted.
- Commit messages name the model that actually did the work, e.g. `feat: ... (Claude Opus 5.5)`. The model name in this plan's commit commands is a placeholder, so substitute your own. End each message with the `Co-Authored-By` trailer your harness supplies, if any.
- **A process's `val(meta)` holds only facts that determine that task's result.** Nextflow hashes every input value,
  so a meta map carrying assignment-wide data (a reference's track count, samplesheet order, the bundle prefix,
  the other references a read group goes to) makes every assignment edit re-run reference preparation, indexing,
  read checks and alignments under `-resume`. `planRun()` keeps that data in `assignments`, `bundles` and
  `track_order`, which only routing and the bundle stage (`JBROWSE_CONFIG` onward, where it *is* an input) read.
  `check_functions.py` pins the allowed meta keys, and `check_rerun.py` asserts the `CACHED` statuses.
- Out of scope: the Streamlit UI, the job reservation/status lifecycle, and upload/download limits.

## Review Focus

These five inputs are implied by the Design but no happy-path test would exercise them. Each is pinned by a test
in the task that owns the code.

1. **Excel/Windows-edited samplesheets (CRLF line endings, UTF-8 BOM, trailing blank lines).** A reasonable user expects these to parse like a clean file. Test: `tests/functions.sh` case `crlf` (Task 4).
2. **Tasks finishing out of order, and a read group assigned to only some references.** `groupTuple` collects BAMs in completion order. Users expect each bundle's tracks in samplesheet order, with the first read group *assigned to that reference* shown by default. Tests:
   - the `orderedTracks` shuffle case in `tests/functions.sh` (Task 4)
   - the builder's order guard, `test_build_bundle.py::test_rejects_unsorted_tracks` (Task 7)
   - the per-reference track lists for refA/refB/refC in `check_bundles.py` (Task 8)
3. **Labels and filenames with shell metacharacters** (`'`, `$`, spaces, parentheses, commas). Users expect them to reach JBrowse and `@RG SM:` unchanged, with no shell breakage. The fixture uses the label `Paired 'lane' $1 (O'Brien)`, the file `short read's (lane 1).fastq` and the CSV-quoted label `Long reads, ONT`. `check_alignments.py` (Task 6) and `check_bundles.py` (Task 8) assert them.
4. **Re-running into the same `--outdir` with `-resume` and a changed assignment.** With `-resume`, Nextflow defaults `publishDir` to `overwrite: false`, which could silently keep an old bundle that still contains the removed track. The user also expects the expensive work that the edit did not touch to stay cached: reference preparation, BWA indexing, read checks and the other alignments. Tests: the `rerun` stage of `tests/pipeline.sh` plus `check_rerun.py` (Task 8), which checks both the published files and the trace's `CACHED` statuses; the invariance case (`reduced`) in `check_functions.py` (Task 4); and the foreign-bundle refusal case in `tests/functions.sh` (Task 4).
5. **Staging-name collisions.** Examples: R1 and R2 with the same basename in different directories (`mates1/pair.fastq`, `mates2/pair.fastq`), or a reference FASTA literally named `assembly.fasta`, which is also the name of the prepared output. Both are in the committed fixture. `check_references.py` (Task 5) and `check_alignments.py` (Task 6) assert both.

---

## Design (the spec)

### Prior art checked (2026-09-24): no nf-core pipeline to subset

All 157 pipelines in the nf-core catalogue (`https://nf-co.re/pipelines.json`) were searched for alignment,
long-read, genome-browser and multi-reference pipelines. None aligns mixed Illumina + ONT read groups to
references and emits JBrowse bundles. The two closest:

- **nf-core/nanoseq 3.1.0.** Its samplesheet gives each row its own `fasta` and an optional `gtf`, the per-row assignment the user asked for. It is ONT-only and is built around demultiplexing, QC, transcript quantification and bigWig/bigBed output. Subsetting it would mean deleting most of it and bolting on Illumina.
- **nf-core/eager (dev/3.0).** It has a reference sheet (`--fasta_sheet`, `reference_name,fasta,...` with optional columns) for multiple references. It aligns **every** sample to **every** reference, which is the cross product the user rejected. It is also Illumina/aDNA-specific.

What this plan borrows from them:

- nanoseq's per-row reference assignment, expressed as a reference **id** column pointing into an eager-style reference sheet, so paths are not repeated per row.
- eager's optional columns in the reference sheet (here: blank `gff`).
- nf-core's practice of mulled containers for aligner→samtools pipes. The BioContainers mulled bwa-mem2 + samtools image has exactly our pins, so the Seqera Wave copy is not needed.

The nf-core/modules **code** is not vendored, for three reasons:

- The reference repos use `modules/local` throughout.
- The nf-core `bwamem2/mem` and `minimap2/align` modules stage reads by basename, so same-named R1/R2 would collide. They would also need local patches for label-safe `-R` quoting.
- The nf-core `minimap2/align` module pins minimap2 2.30 and samtools 1.23.1, which would break the parity gate.

### What changes relative to quickalign 0.1.0 (`d9cea0f`)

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

### Inputs

`--references` is the reference samplesheet (`.csv`, or `.tsv`):

```text
id,fasta,gff
refA,refA.fasta,refA.gff3
refB,refB/assembly.fasta,refB/annotation.gff3.gz
refC,refC.fasta,
```

- `id` must match `^[A-Za-z0-9][A-Za-z0-9_.-]*$` and be unique.
- `fasta` must be plain (not `.gz`).
- `gff` is **optional**. When given it must end in `.gff`, `.gff3`, `.gff.gz` or `.gff3.gz`.
- `--fasta` with an optional `--gff` is the single-reference shortcut, mutually exclusive with `--references`. Its id is `safe_id(FASTA stem, default "sample")`.

`--input` is the read-group samplesheet. It uses the same columns as the old `reads.tsv`, plus `reference`. `.tsv`
is parsed tab-separated and anything else as CSV, with `"` quoting. It is in *long* format: one row per (read
group, reference). To align the same reads to several references, repeat the row with a different `reference`.

```text
label,technology,layout,read1,read2,reference
Short reads,illumina,single,single.fastq.gz,,refA
Short reads,illumina,single,single.fastq.gz,,refC
Paired reads,illumina,paired,R1.fastq.gz,R2.fastq.gz,refA
Long reads,nanopore,single,nanopore.fastq.gz,,refB
```

- `technology/layout` must be one of `illumina/single`, `illumina/paired`, `illumina/interleaved` or `nanopore/single`. `read2` is required exactly when the layout is `paired`.
- A **read group** is identified by its `label`. Labels must be non-blank and may contain any characters.
- Every row with the same label must have identical `technology`, `layout`, `read1` and `read2`, because they are the same reads. A (label, reference) pair may appear only once.
- `reference` must name an id from the reference sheet. It may be blank, or the column absent (the old 5-column format), only when exactly one reference is defined. Every reference must receive at least one read group.
- Track IDs are computed once per read group, in order of the label's first appearance, using the old `track_ids()` slug rule:
  - lowercase everything
  - runs outside `[A-Za-z0-9_.-]` become `-`
  - `-._` are stripped at the ends
  - an empty result becomes `track`
  - collisions get `-2`, `-3`, and so on
  - `annotation` is **reserved** for the bundle's annotation track, so a label such as `Annotation` gets
    `annotation-2`. This is the one deliberate change to the old rule. quickalign 0.1.0 allocated `annotation` and
    wrote a config with two `annotation` tracks, which its own validator rejects. It applies to unannotated bundles
    too, so that IDs do not depend on the reference.

  A read group therefore has the same track ID and BAM name in every bundle.
- Within a bundle, tracks follow the same first-appearance order, restricted to that reference's read groups.
- Each read group's FASTQ is checked once (`CHECK_READS`), however many references it goes to.
- FASTQ suffixes are `.fastq`, `.fq`, `.fastq.gz` or `.fq.gz`. The two mates must not be the same file.
- A UTF-8 BOM, CRLF line endings and blank lines are tolerated.

Content validation is ported from `inputs.py`/`annotation.py` and runs in tasks:

- FASTA: no empty, duplicate or headerless records, no empty sequences, and every contig `<= 2^29` bp.
- GFF (when given): exactly 9 columns, seqid present in the FASTA, `1 <= start <= end <= contig length`, and valid score/strand/phase. Directives before the first feature are kept, `##FASTA` and everything after it is dropped, and rows are stably sorted by (FASTA contig order, start, end, input order).
- FASTQ: every record is well formed (`@` header with a non-empty id, `+` separator, equal sequence and quality lengths); blank lines are allowed only at EOF; truncated input is fatal. Every header, single-end included, must pass the old `normalize_mate_name` rule, so `@r/1 2:N:0:1` (conflicting mate designators) is rejected as `d9cea0f` did. Paired and interleaved inputs must also have equal record counts and compatible mate names.

### Outputs

```text
<outdir>/
  jbrowse/<prefix>.jbrowse/          # one per reference
  jbrowse/<prefix>.jbrowse.zip       # with --zip
  summary/mapping_summary.tsv        # one row per (reference, assigned read group): mapped/total
  pipeline_info/execution_{report,timeline,trace}_<stamp>.*, pipeline_dag_<stamp>.html, software_versions.yml
  intermediates/...                  # only with --save_intermediates (prepared references, BWA index, BAMs, read checks)
```

An **annotated** bundle has the old layout unchanged: `config.json`, `local.template.jbrowse`, `manifest.json`,
`README.{txt,html}`, `resolve-local.{sh,ps1,cmd}`, `reference/assembly.fasta{,.fai}`,
`annotation/features.gff3.gz{,.tbi}`, `alignments/<track>.bam{,.bai}`, `alignments/<track>.flagstat.txt` and
`trix/assembly.{ix,ixx}` plus `trix/assembly_meta.json`. The manifest's `schema`, `schema_version` (1),
`reference.files`, `annotation`, `read_groups`, `jbrowse` and `files` blocks keep their old meaning. Three things
change:

- `application` is `{"name": "quickalign", "version": <pipeline version>, "engine": "nextflow"}`.
- `reference` gains `"id"`.
- `run` holds `{engine, nextflow_version, pipeline_version, sort_memory_per_worker}` instead of thread and cgroup data. `tool_versions` comes from the upstream processes' `versions.yml`, including `JBROWSE_TEXT_INDEX` for the JBrowse CLI version.

Nothing in the old `validate_bundle` reads these fields.

An **unannotated** bundle is written with `schema_version: 2` and differs in these ways:

- There is no `annotation/` directory and no `trix/` directory.
- `config.json` has no `annotation` track and no `aggregateTextSearchAdapters`.
- The manifest has `"annotation": null`.
- The default view shows `[assembly-ReferenceSequenceTrack, <first BAM>]`.
- README says "the reference and first BAM" instead of "the reference, annotation and first BAM".

The pipeline's `validate_bundle` dispatches on `schema_version`: 1 uses the verbatim `d9cea0f` validator and 2 uses
its annotation-free counterpart. Resolvers are unchanged and work for both versions.

An existing `<outdir>/jbrowse` that holds any entry this run would not produce is an error. This preserves the
old tool's "don't mix jobs" rule without blocking a same-configuration re-run.

### Dataflow

```text
planRun(): parseReferences() + parseReadGroups(--input, ref ids)      (eager, before any channel)
   references  [rmeta{id,fasta_name,gff_name,has_gff}, fasta, gff|[]]              process inputs: per-task facts only
   groups      [gmeta{id=track_id,track_id,label,technology,layout,read_names}, reads]
   assignments [track_id, reference id]                                             routing
   bundles     [bmeta = rmeta + {prefix,order,n_tracks,needs_bwa}]                   bundle stage
   track_order {track_id: samplesheet order}                                        bundle stage

references ─► PREPARE_REFERENCE ─► SAMTOOLS_FAIDX
                          ─► TABIX_BGZIPTABIX (only has_gff)      ─► assets [rmeta, fasta, fai, gz|[], tbi|[], contigs]
                          ─► BWAMEM2_INDEX    (only ids with bmeta.needs_bwa)
groups ─► CHECK_READS (once per read group) ─► combine(by: track_id) with assignments ─► combine(by: reference id) with fasta
       ─► tmeta = gmeta + {id: "<ref>.<track>", reference}
       ─► branch: illumina ─► BWAMEM2_MEM (+ that reference's index) | nanopore ─► MINIMAP2_ALIGN
       ─► SAMTOOLS_FLAGSTAT ─► [tmeta, bam, bai, flagstat]
       ─► groupTuple on groupKey(reference, bmeta.n_tracks), order from track_order ─► join assets, switch to bmeta
       ─► JBROWSE_CONFIG (python) ─► JBROWSE_TEXT_INDEX (jbrowse2; only has_gff) ─► JBROWSE_BUNDLE (python; per reference)
       ─► ZIP_BUNDLE (--zip), MAPPING_SUMMARY (all), DUMP_SOFTWARE_VERSIONS
```

### Why these choices

- **One bundle per reference, not a multi-assembly bundle** (user decision). This keeps the frozen single-assembly contract, the validator and the resolvers untouched, and lets each reference be opened on its own.
- **Long-format `reference` column in the read sheet** (user decision; nanoseq pattern). Each row states its reference explicitly. Repeated rows express many-to-many without list syntax inside a cell. The reference id keeps FASTA/GFF paths in one place.
- **Optional GFF as a separate schema version** (user decision). Annotated bundles stay provably identical to the old tool's, so the parity gate keeps its meaning. The new shape is announced by `schema_version: 2` rather than silently relaxing version 1.
- **One container per tool (user requirement, matching asat/gcev/reannot).** Every tool runs from its own pinned BioContainer. Mulled images are allowed only for aligner→`samtools sort` pipes. The utility image is Python-only and runs only `bin/` scripts. The old tool ran `jbrowse text-index` from inside its Python bundle builder; here that is its own `JBROWSE_TEXT_INDEX` module between two Python modules. There is no Singularity profile, because the utility image is not in a registry. The BioContainers have depot.galaxyproject.org Singularity twins if one is added later.
- **Eager samplesheet parsing in plain functions.** This follows reannot's finding that `error()` raised inside channel-operator closures can be swallowed. It also makes each reference's track count, which `groupKey` needs, and its BWA need known before launch.
- **No `nf-schema` plugin or `nf-test`.** Neither is used by the reference repos, and both would need extra runtime downloads. Validation is explicit in `utils_quickalign/main.nf`. Tests are bash + Docker scripts with `RUN.txt` provenance, as in `cc_gcev` and `reannot`.

### Decisions (settled by the user, 2026-09-24)

1. One bundle per reference. **Accepted.**
2. Read groups are assigned to references explicitly in the samplesheet (`reference` column, long format). **Replaces the cross product.**
3. Truncated FASTQ recovery is dropped; such input fails closed. **Accepted.**
4. GFF is optional per reference (unannotated bundles are `schema_version: 2`). **Changed from required.**
5. New repository `~/qbk-code/quickalign`; the old tool stays in `jt-dockerfiles` until this pipeline passes Task 10. **Accepted.**

---

## File Structure

```text
quickalign/
├── main.nf                                   # entry: validateParams(); QUICKALIGN(); onComplete summary
├── nextflow.config                           # params, profiles, reports, manifest
├── conf/base.config                          # label resources + resourceLimits (nf-core shape)
├── conf/modules.config                       # ext.args + ALL publishDir routing
├── conf/test.config                          # 3 references (one without GFF), 4 read groups, explicit assignment, --zip
├── conf/test_single_reference.config         # --fasta/--gff + old-format read-groups.tsv (parity)
├── workflows/quickalign.nf                   # QUICKALIGN: parse sheets, compose subworkflows
├── subworkflows/local/utils_quickalign/main.nf  # pure functions: validateParams, parse*, trackIds, ...
├── subworkflows/local/prepare_references.nf
├── subworkflows/local/align_reads.nf
├── subworkflows/local/build_bundles.nf
├── modules/local/prepare_reference/main.nf   # qa_prepare_reference.py (utils)
├── modules/local/samtools/faidx/main.nf      # BioContainers samtools
├── modules/local/samtools/flagstat/main.nf   # BioContainers samtools
├── modules/local/tabix/bgziptabix/main.nf    # BioContainers htslib
├── modules/local/bwamem2/index/main.nf       # BioContainers bwa-mem2
├── modules/local/bwamem2/mem/main.nf         # utils (bwa-mem2 | samtools sort)
├── modules/local/minimap2/align/main.nf      # utils (minimap2 | samtools sort)
├── modules/local/check_reads/main.nf         # qa_check_reads.py (utils)
├── modules/local/jbrowse_config/main.nf      # qa_bundle_config.py -> portable config.json (utils)
├── modules/local/jbrowse/text_index/main.nf  # jbrowse text-index (BioContainers jbrowse2)
├── modules/local/jbrowse_bundle/main.nf      # qa_build_bundle.py: assemble + validate bundle (utils)
├── modules/local/zip_bundle/main.nf          # qa_zip_bundle.py (utils)
├── modules/local/mapping_summary/main.nf     # qa_mapping_summary.py (utils)
├── modules/local/dump_software_versions/main.nf  # qa_versions.py (utils)
├── bin/qa_common.py                          # ValidationError, safe_id, track_ids, open_text, run_cli
├── bin/qa_prepare_reference.py
├── bin/qa_check_reads.py
├── bin/qa_bundle.py                          # ported bundle library (config, localize, manifest, validator)
├── bin/qa_bundle_config.py                   # CLI: bundle inputs + contigs -> config.json
├── bin/qa_build_bundle.py                    # CLI: staged inputs (incl. indexed config/trix) -> <prefix>.jbrowse
├── bin/qa_versions.py
├── bin/qa_zip_bundle.py
├── bin/qa_mapping_summary.py
├── assets/jbrowse/resolve-local.{sh,ps1,cmd} # byte-identical to d9cea0f
├── assets/samplesheets/{reads.csv,references.csv}
├── assets/params.example.yaml
├── containers/quickalign-utils/Dockerfile     # python:3.12.12-slim + procps + pytest; no bioinformatics tools
├── run.sh
├── tests/lib/common.sh                       # qa_start_run (RUN.txt), qa_in_utils
├── tests/lint.sh  tests/functions.sh  tests/run_stage.sh  tests/pipeline.sh  tests/negatives.sh  tests/parity.sh
├── tests/nf/{nextflow.config,functions.nf}
├── tests/unit/{conftest.py,run_unit.sh,test_*.py}
├── tests/integration/{fixture_expectations.py,check_*.py,compare_bundles.py}
├── tests/fixtures/make_fixtures.py + committed generated fixtures
├── README.md  CLAUDE.md  tests/README.md  .gitignore  .gitattributes
```

---

### Task 1: Repository scaffold, utility image, config skeleton, lint and param gates

**Files:**
- Keep: `.gitignore` (committed at `4692aaf`; do not replace it)
- Create: `.gitattributes`, `nextflow.config`, `conf/base.config`, `conf/modules.config`, `main.nf`, `workflows/quickalign.nf`, `subworkflows/local/utils_quickalign/main.nf`
- Create: `containers/quickalign-utils/Dockerfile`
- Create: `tests/lib/common.sh`, `tests/lint.sh`, `tests/unit/run_unit.sh`, `tests/unit/conftest.py`
- Test: `tests/unit/test_image.py`

**Interfaces:**
- Produces: the `validateParams()` function (Groovy, no args), and the params `input, references, fasta, gff, sample_name, outdir, publish_dir_mode, zip, save_intermediates, sort_memory, max_cpus, max_memory, max_time, trace_report_suffix`
- Produces:
  - the image `quickalign/utils:0.1.0` (Python only)
  - the shell functions `qa_start_run PURPOSE SLUG` (prints the run dir), `qa_in_image IMAGE REPO RUN CMD...` and `qa_in_utils REPO RUN CMD...`
  - the shell variable `QA_SAMTOOLS_IMAGE`

- [ ] **Step 1: Confirm the repo and ignore rules**

The repo already exists: `4692aaf` holds this plan and a `.gitignore`. Do not re-run `git init` and do not overwrite
`.gitignore`. It already covers everything this pipeline creates (`work/`, `.nextflow/`, `.nextflow.log*`,
`results/`, `__pycache__/`, `*.pyc`, `.pytest_cache/`, `.playwright-mcp/`) plus the agents' local directories.
If a later step needs another pattern, append it.
```bash
cd ~/qbk-code/quickalign
git status --short   # expect a clean tree (or only this plan's own revisions)
for p in work/ .nextflow/ '.nextflow.log*' results/ __pycache__/ '*.pyc' .pytest_cache/ .playwright-mcp/; do
    grep -qxF -- "$p" .gitignore || echo "missing from .gitignore: $p"
done
```
Expected: no `missing` lines.

- [ ] **Step 2: Write repository hygiene files**

`.gitattributes` (`resolve-local.cmd` must keep its CRLF bytes):
```text
* text=auto eol=lf
assets/jbrowse/resolve-local.cmd -text
*.gz binary
```

- [ ] **Step 3: Write the utility image**

`containers/quickalign-utils/Dockerfile`. This is the same shape as `cc_gcev/containers/gcev-utils`: Python only, no
bioinformatics tools, for the pipeline's own `bin/` scripts and the pytest suite.
```dockerfile
# quickalign bin/ scripts only (stdlib Python). Tools live in their own BioContainers.
FROM python:3.12.12-slim@sha256:f3fa41d74a768c2fce8016b98c191ae8c1bacd8f1152870a3f9f87d350920b7c
# procps: Nextflow polls `ps` for task metrics.
RUN apt-get update && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*
# pytest: the unit suite runs inside this image, so nothing is installed on the host.
RUN pip install --no-cache-dir pytest==8.4.2
ENV HOME=/tmp PYTHONDONTWRITEBYTECODE=1
LABEL org.opencontainers.image.title="quickalign-utils" org.opencontainers.image.version="0.1.0"
CMD ["/bin/bash"]
```

- [ ] **Step 4: Write the test helpers**

`tests/lib/common.sh`:
```bash
#!/usr/bin/env bash
# Source me. Shared helpers for quickalign test scripts.

# qa_start_run PURPOSE SLUG -> prints a new preserved run directory whose RUN.txt
# is written before anything else happens in it.
qa_start_run() {
    local purpose=$1 slug=$2 repo base dir dirty=no
    repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
    base="${QUICKALIGN_RUN_BASE:-$HOME/qbk-code/tmp/quickalign}"
    dir="$base/$(date -u +%Y%m%dT%H%M%SZ)-${slug}-$$"
    mkdir -p "$dir"
    [[ -n "$(git -C "$repo" status --porcelain 2>/dev/null)" ]] && dirty=yes
    printf 'commit:  %s   dirty: %s\nstarted: %s\npurpose: %s\n' \
        "$(git -C "$repo" rev-parse HEAD 2>/dev/null || echo none)" "$dirty" \
        "$(date -Iseconds)" "$purpose" > "$dir/RUN.txt"
    printf '%s\n' "$dir"
}

# qa_in_image IMAGE REPO RUN CMD... -> run CMD in IMAGE as the caller, with REPO
# (read-only) and RUN mounted at their host paths so absolute paths line up.
qa_in_image() {
    local image=$1 repo=$2 run=$3
    shift 3
    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
        -v "$repo:$repo:ro" -v "$run:$run" -w "$run" "$image" "$@"
}

# qa_in_utils REPO RUN CMD... -> the Python-only utility image (check scripts).
qa_in_utils() { qa_in_image "${QUICKALIGN_UTILS_IMAGE:-quickalign/utils:0.1.0}" "$@"; }

# Pinned single-tool image used by test scripts that need samtools output.
QA_SAMTOOLS_IMAGE='quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'
```

`tests/lint.sh`:
```bash
#!/usr/bin/env bash
# Strict-syntax gate: every .nf and .config must lint clean under the default (v2) parser.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO"
"${NEXTFLOW_BIN:-nextflow}" lint .
```

`tests/unit/run_unit.sh`:
```bash
#!/usr/bin/env bash
# Run the pytest suite inside the utility image as the caller (no host installs).
# Output, pytest's tmp_path trees and the log are kept in a RUN.txt directory.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$REPO/tests/lib/common.sh"
targets=(tests/unit)
[[ $# -gt 0 ]] && targets=("$@")
RUN="$(qa_start_run "unit: pytest ${targets[*]}" unit)"
echo "Artifacts: $RUN"
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
    -v "$REPO:/work" -v "$RUN:$RUN" -w /work "${QUICKALIGN_UTILS_IMAGE:-quickalign/utils:0.1.0}" \
    python3 -m pytest -q -p no:cacheprovider --basetemp "$RUN/pytest" "${targets[@]}" 2>&1 | tee "$RUN/pytest.log"
```

`tests/unit/conftest.py`:
```python
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
```

- [ ] **Step 5: Write the failing image test**

`tests/unit/test_image.py`:
```python
import shutil
import subprocess


def test_utility_image_is_python_only():
    version = subprocess.run(["python3", "--version"], check=True, capture_output=True, text=True).stdout.strip()
    assert version == "Python 3.12.12"
    for tool in ("ps", "bash"):
        assert shutil.which(tool), f"{tool} is required by Nextflow"
    # One container per tool: bioinformatics tools live in their own BioContainers, never here.
    for tool in ("samtools", "bgzip", "tabix", "minimap2", "bwa-mem2", "jbrowse", "node"):
        assert shutil.which(tool) is None, f"{tool} must not be in the utility image"
```

- [ ] **Step 6: Run it to verify it fails**

Run: `bash tests/unit/run_unit.sh tests/unit/test_image.py`
Expected: FAIL, because Docker reports `Unable to find image 'quickalign/utils:0.1.0'`. The first line printed is
`Artifacts: <run dir>`; every unit run leaves `RUN.txt`, `pytest.log` and pytest's `tmp_path` trees (`pytest/`) there.

- [ ] **Step 7: Build the image and re-run**

Run: `docker build -t quickalign/utils:0.1.0 containers/quickalign-utils && bash tests/unit/run_unit.sh tests/unit/test_image.py`
Expected: `1 passed`

- [ ] **Step 8: Write the config skeleton**

`nextflow.config`:
```groovy
/*
 * quickalign — align Illumina and Oxford Nanopore read groups to one or more
 * references and publish one portable JBrowse 2 Desktop bundle per reference.
 */

params {
    // ---- Inputs ----
    input      = null   // read-group samplesheet (.csv/.tsv): label,technology,layout,read1,read2,reference
    references = null   // reference samplesheet (.csv/.tsv): id,fasta,gff (gff may be blank)
    fasta      = null   // single-reference shortcut: plain FASTA (mutually exclusive with references)
    gff        = null   // optional GFF/GFF3 (optionally .gz) for --fasta

    // ---- Outputs ----
    sample_name        = null     // optional bundle prefix: <sample_name>_<reference id>.jbrowse
    outdir             = 'results'
    publish_dir_mode   = 'copy'
    zip                = false    // also publish <bundle>.zip
    save_intermediates = false    // publish prepared references, BWA index, BAMs and read checks

    // ---- Alignment ----
    sort_memory = '256M'          // samtools sort -m, per sort worker thread

    // ---- Resource ceilings (process.resourceLimits) ----
    max_cpus   = 8
    max_memory = '32.GB'
    max_time   = '72.h'

    // ---- Execution reports ----
    trace_report_suffix = new java.util.Date().format('yyyy-MM-dd_HH-mm-ss')
}

includeConfig 'conf/base.config'
includeConfig 'conf/modules.config'

profiles {
    docker {
        docker.enabled    = true
        docker.runOptions = '-u $(id -u):$(id -g)'
    }
    test {
        includeConfig 'conf/test.config'
    }
    test_single_reference {
        includeConfig 'conf/test_single_reference.config'
    }
}

timeline {
    enabled = true
    file    = "${params.outdir}/pipeline_info/execution_timeline_${params.trace_report_suffix}.html"
}
report {
    enabled = true
    file    = "${params.outdir}/pipeline_info/execution_report_${params.trace_report_suffix}.html"
}
trace {
    enabled = true
    file    = "${params.outdir}/pipeline_info/execution_trace_${params.trace_report_suffix}.txt"
}
dag {
    enabled = true
    file    = "${params.outdir}/pipeline_info/pipeline_dag_${params.trace_report_suffix}.html"
}

manifest {
    name            = 'quickalign'
    author          = 'Jonathan Turner'
    description     = 'Align read groups to one or more references and build portable JBrowse 2 Desktop bundles.'
    mainScript      = 'main.nf'
    nextflowVersion = '!>=26.04.0'
    version         = '0.2.0'
}
```

`conf/base.config`:
```groovy
/*
 * Default resources by label (nf-core base.config shape). process.resourceLimits
 * clamps every request to --max_cpus / --max_memory / --max_time.
 */
process {
    cpus   = { 1 * task.attempt }
    memory = { 6.GB * task.attempt }
    time   = { 4.h * task.attempt }

    errorStrategy = { task.exitStatus in ((130..145) + 104 + 175) ? 'retry' : 'finish' }
    maxRetries    = 1
    maxErrors     = '-1'

    resourceLimits = [
        cpus:   params.max_cpus as int,
        memory: params.max_memory as nextflow.util.MemoryUnit,
        time:   params.max_time as nextflow.util.Duration
    ]

    withLabel: 'process_single' {
        cpus   = 1
        memory = { 6.GB * task.attempt }
        time   = { 4.h * task.attempt }
    }
    withLabel: 'process_low' {
        cpus   = { 2 * task.attempt }
        memory = { 12.GB * task.attempt }
        time   = { 4.h * task.attempt }
    }
    withLabel: 'process_high' {
        cpus   = { 12 * task.attempt }
        memory = { 72.GB * task.attempt }
        time   = { 16.h * task.attempt }
    }
}
```

`conf/modules.config` (it grows in later tasks):
```groovy
/*
 * All publishDir routing and per-process ext settings. Nothing is published
 * unless routed here.
 */
process {
    publishDir = [ enabled: false ]
}
```

`subworkflows/local/utils_quickalign/main.nf`:
```groovy
/*
 * Pure helpers for quickalign. Samplesheets are parsed eagerly (before any
 * channel exists). Every failure calls error() from these eager functions
 * (collection closures are fine), never from inside a channel-operator closure, so the message
 * reaches the console (see reannot's input_references.nf note).
 */

def validateParams() {
    if (!(params.input instanceof CharSequence) || !params.input.toString().trim()) {
        error("ERROR: --input is required (read-group samplesheet, .csv or .tsv)")
    }
    def hasSheet = params.references as boolean
    def hasSingle = (params.fasta as boolean) || (params.gff as boolean)
    if (hasSheet && hasSingle) {
        error("ERROR: --references and --fasta/--gff are mutually exclusive")
    }
    if (!hasSheet && !params.fasta) {
        error("ERROR: provide --references <csv>, or --fasta (with optional --gff)")
    }
    if (params.sample_name != null && !(params.sample_name.toString() ==~ /^[A-Za-z0-9][A-Za-z0-9_.-]*$/)) {
        error("ERROR: --sample_name must start with a letter or digit and contain only letters, digits, '.', '_' or '-'")
    }
    if (!(params.sort_memory.toString() ==~ /^[1-9][0-9]*[KMG]?$/)) {
        error("ERROR: --sort_memory must be a samtools size such as 256M, 2G or 1048576")
    }
    if (!(params.max_cpus.toString() ==~ /^[0-9]+$/) || (params.max_cpus as int) < 2) {
        error("ERROR: --max_cpus must be an integer >= 2 (each aligner runs concurrently with samtools sort)")
    }
    // Command-line values arrive as strings (`--zip`, `--zip true`, `--zip false`); config and
    // -params-file give booleans. Every use compares `.toString() == 'true'`, never Groovy truth,
    // because the string 'false' is truthy.
    if (!(params.zip.toString() in ['true', 'false'])) {
        error("ERROR: --zip must be true or false")
    }
    if (!(params.save_intermediates.toString() in ['true', 'false'])) {
        error("ERROR: --save_intermediates must be true or false")
    }
}
```

`workflows/quickalign.nf`:
```groovy
/*
 * QUICKALIGN — compose reference preparation, alignment and bundle building.
 */
workflow QUICKALIGN {
    main:
    log.info("quickalign: parameters validated")
}
```

`main.nf`:
```groovy
#!/usr/bin/env nextflow
/*
 * quickalign — align Illumina and Oxford Nanopore read groups to one or more
 * references and publish one portable JBrowse 2 Desktop bundle per reference.
 */

include { QUICKALIGN     } from './workflows/quickalign'
include { validateParams } from './subworkflows/local/utils_quickalign'

workflow {
    main:
    validateParams()
    QUICKALIGN()

    onComplete:
    if (workflow.success) {
        log.info("quickalign complete. Bundles: ${params.outdir}/jbrowse")
    } else {
        log.info("quickalign FAILED. Read the failing task's .command.err in the work directory named above.")
    }
}
```

- [ ] **Step 9: Run the lint and param gates**

```bash
bash tests/lint.sh
source tests/lib/common.sh
RUN="$(qa_start_run 'probe: Task 1 param gate' task1-params)"; cd "$RUN"
nextflow run ~/qbk-code/quickalign/main.nf -profile docker 2>&1 | tee missing-input.log
nextflow run ~/qbk-code/quickalign/main.nf -profile docker --input x.csv --max_cpus 1 --fasta a --gff b 2>&1 | tee cpus.log
cd ~/qbk-code/quickalign
```
Expected: lint reports `✅ ... had no errors`. `missing-input.log` contains `ERROR: --input is required`. `cpus.log`
contains `ERROR: --max_cpus must be an integer >= 2`.

`--gff` given without `--fasta` fails the `!params.fasta` check with
`provide --references <csv>, or --fasta (with optional --gff)`. Task 9 tests this case.

- [ ] **Step 10: Commit**

```bash
git add .gitattributes nextflow.config conf main.nf workflows subworkflows containers tests
git commit -m "feat: scaffold quickalign Nextflow pipeline and utility image (Claude Opus 5.5)"
```

---

### Task 2: Shared Python helpers and reference preparation script

**Files:**
- Create: `bin/qa_common.py`, `bin/qa_prepare_reference.py` (both `chmod +x`)
- Test: `tests/unit/test_common.py`, `tests/unit/test_prepare_reference.py`

**Interfaces:**
- Produces (`qa_common`):
  - `ValidationError(Exception)`
  - `SAFE_TOKEN: re.Pattern`
  - `MAX_CONTIG_LENGTH = 1 << 29`
  - `safe_id(value: str, *, default="track") -> str`
  - `RESERVED_TRACK_IDS = frozenset({"annotation"})`, which must equal `{qa_bundle.ANNOTATION_TRACK_ID}` (asserted in Task 7's `test_build_bundle.py`, once `qa_bundle` exists)
  - `track_ids(labels: list[str]) -> list[str]`, which never allocates a reserved ID
  - `open_text(path: Path)`
  - `validate_gff_fields(fields: list[str], line_number: int) -> None`
  - `run_cli(main: Callable[[list[str]], int]) -> int`
- Produces (`qa_prepare_reference`):
  - `read_contigs(path: Path) -> dict[str, int]`
  - `normalize_annotation(source: Path, destination: Path, contigs: dict[str, int]) -> None`
  - CLI `qa_prepare_reference.py --fasta F [--gff G]`, which writes `assembly.fasta` (a byte copy) and `contigs.json` (`[[name, length], ...]` in FASTA order) into the cwd, plus `features.sorted.gff3` only when `--gff` is given

- [ ] **Step 1: Write the failing tests**

`tests/unit/test_common.py`:
```python
import pytest

from qa_common import safe_id, track_ids


@pytest.mark.parametrize("label, expected", [
    ("Short reads", "short-reads"),
    ("Paired 'lane' $1 (O'Brien)", "paired-lane-1-o-brien"),
    ("Long reads, ONT", "long-reads-ont"),
    ("  ..--  ", "track"),
    (" Ünïcode reads", "n-code-reads"),
])
def test_safe_id_matches_old_slug_rule(label, expected):
    assert safe_id(label) == expected


def test_track_ids_suffix_collisions_in_input_order():
    assert track_ids(["A b", "a-b", "A_b", "a b"]) == ["a-b", "a-b-2", "a_b", "a-b-3"]


def test_track_ids_never_allocate_the_annotation_track_id():
    # quickalign 0.1.0 gave "Annotation" the ID "annotation", duplicating the annotation track.
    assert track_ids(["Annotation", "Annotation-2", "annotation"]) == ["annotation-2", "annotation-2-2", "annotation-3"]
```

`tests/unit/test_prepare_reference.py`:
```python
import gzip
import json
import subprocess
from pathlib import Path

import pytest

import qa_prepare_reference as prep
from qa_common import ValidationError

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "qa_prepare_reference.py"


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def test_read_contigs_keeps_fasta_order_and_lengths(tmp_path):
    fasta = _write(tmp_path / "r.fa", ">b desc\nACGT\nAC\n\n>a\nAAAA\n")
    assert list(prep.read_contigs(fasta).items()) == [("b", 6), ("a", 4)]


@pytest.mark.parametrize("text, message", [
    (">a\nAC\n>a\nGT\n", "duplicate sequence identifier"),
    ("ACGT\n>a\nAC\n", "sequence before its first header"),
    (">\nACGT\n", "empty identifier"),
    (">a\n>b\nAC\n", "sequence 'a' is empty"),
    ("", "contains no sequences"),
])
def test_read_contigs_rejects_malformed(tmp_path, text, message):
    with pytest.raises(ValidationError, match=message):
        prep.read_contigs(_write(tmp_path / "r.fa", text))


def test_read_contigs_rejects_overlong_contig(tmp_path, monkeypatch):
    monkeypatch.setattr(prep, "MAX_CONTIG_LENGTH", 5)
    with pytest.raises(ValidationError, match="longer than the supported 5 bases"):
        prep.read_contigs(_write(tmp_path / "r.fa", ">a\nACG\nTAC\n"))


def test_annotation_sorted_directives_kept_fasta_dropped(tmp_path):
    source = _write(tmp_path / "a.gff3", (
        "##gff-version 3\n"
        "chr2\tsrc\tgene\t5\t9\t.\t+\t.\tID=b\n"
        "#late comment\n"
        "chr1\tsrc\tgene\t7\t8\t.\t-\t.\tID=c\n"
        "chr1\tsrc\tgene\t2\t8\t.\t?\t.\tID=a;Note=x%3By\n"
        "##FASTA\n>chr1\nACGT\n"
    ))
    out = tmp_path / "out.gff3"
    prep.normalize_annotation(source, out, {"chr1": 10, "chr2": 10})
    assert out.read_text().splitlines() == [
        "##gff-version 3",
        "chr1\tsrc\tgene\t2\t8\t.\t?\t.\tID=a;Note=x%3By",
        "chr1\tsrc\tgene\t7\t8\t.\t-\t.\tID=c",
        "chr2\tsrc\tgene\t5\t9\t.\t+\t.\tID=b",
    ]


def test_annotation_accepts_gzip(tmp_path):
    source = tmp_path / "a.gff3.gz"
    source.write_bytes(gzip.compress(b"chr1\ts\tgene\t1\t4\t.\t+\t.\tID=a\n"))
    out = tmp_path / "out.gff3"
    prep.normalize_annotation(source, out, {"chr1": 4})
    assert out.read_text() == "chr1\ts\tgene\t1\t4\t.\t+\t.\tID=a\n"


@pytest.mark.parametrize("row, message", [
    ("chrX\ts\tgene\t1\t4\t.\t+\t.\tID=a", "unknown reference sequence 'chrX'"),
    ("chr1\ts\tgene\t0\t4\t.\t+\t.\tID=a", "outside chr1"),
    ("chr1\ts\tgene\t3\t2\t.\t+\t.\tID=a", "outside chr1"),
    ("chr1\ts\tgene\t1\t99\t.\t+\t.\tID=a", "outside chr1"),
    ("chr1\ts\tgene\ta\t4\t.\t+\t.\tID=a", "invalid coordinates"),
    ("chr1\ts\tgene\t1\t4\t.\t+", "exactly nine columns"),
    ("chr1\ts\tgene\t1\t4\tnan\t+\t.\tID=a", "invalid score"),
    ("chr1\ts\tgene\t1\t4\t.\tx\t.\tID=a", "invalid strand"),
    ("chr1\ts\tgene\t1\t4\t.\t+\t3\tID=a", "invalid phase"),
])
def test_annotation_rejects_bad_rows(tmp_path, row, message):
    source = _write(tmp_path / "a.gff3", row + "\n")
    with pytest.raises(ValidationError, match=message):
        prep.normalize_annotation(source, tmp_path / "o.gff3", {"chr1": 10})


def test_annotation_without_features_is_rejected(tmp_path):
    source = _write(tmp_path / "a.gff3", "##gff-version 3\n##FASTA\n>chr1\nAC\n")
    with pytest.raises(ValidationError, match="no feature rows"):
        prep.normalize_annotation(source, tmp_path / "o.gff3", {"chr1": 2})


def test_cli_writes_outputs_even_when_input_is_named_assembly_fasta(tmp_path):
    fasta = _write(tmp_path / "input" / "assembly.fasta", ">c1\nACGTACGT\n>c2\nAC\n")
    gff = _write(tmp_path / "input" / "g.gff3", "c1\ts\tgene\t1\t8\t.\t+\t.\tID=a\n")
    subprocess.run(["python3", str(SCRIPT), "--fasta", str(fasta), "--gff", str(gff)], cwd=tmp_path, check=True)
    assert (tmp_path / "assembly.fasta").read_bytes() == fasta.read_bytes()
    assert not (tmp_path / "assembly.fasta").is_symlink()
    assert json.loads((tmp_path / "contigs.json").read_text()) == [["c1", 8], ["c2", 2]]
    assert (tmp_path / "features.sorted.gff3").read_text().startswith("c1\ts\tgene")


def test_cli_without_gff_writes_no_annotation(tmp_path):
    fasta = _write(tmp_path / "input" / "r.fa", ">c1\nACGT\n")
    subprocess.run(["python3", str(SCRIPT), "--fasta", str(fasta)], cwd=tmp_path, check=True)
    assert (tmp_path / "assembly.fasta").is_file()
    assert json.loads((tmp_path / "contigs.json").read_text()) == [["c1", 4]]
    assert not (tmp_path / "features.sorted.gff3").exists()


def test_cli_reports_validation_errors_on_one_line(tmp_path):
    fasta = _write(tmp_path / "input" / "r.fa", ">c1\nAC\n>c1\nAC\n")
    gff = _write(tmp_path / "input" / "g.gff3", "c1\ts\tgene\t1\t2\t.\t+\t.\tID=a\n")
    result = subprocess.run(["python3", str(SCRIPT), "--fasta", str(fasta), "--gff", str(gff)],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 1
    assert result.stderr.strip() == "quickalign: Reference FASTA has duplicate sequence identifier: c1"
```

- [ ] **Step 2: Run to verify failure**

Run: `bash tests/unit/run_unit.sh tests/unit/test_common.py tests/unit/test_prepare_reference.py`
Expected: FAIL with `ModuleNotFoundError: No module named 'qa_common'`

- [ ] **Step 3: Implement `bin/qa_common.py`**

```python
"""Shared helpers for quickalign bin/ scripts (standard library only)."""
from __future__ import annotations

import gzip
import math
import re
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

MAX_CONTIG_LENGTH = 1 << 29
SAFE_TOKEN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
# The bundle's built-in annotation track (qa_bundle.ANNOTATION_TRACK_ID). quickalign 0.1.0 did not
# reserve it, so a label such as "Annotation" produced a duplicate trackId that its own validator rejects.
RESERVED_TRACK_IDS = frozenset({"annotation"})


class ValidationError(Exception):
    """Invalid input; reported as one line on stderr with exit status 1."""


def safe_id(value: str, *, default: str = "track") -> str:
    """Stable identifier for read groups and filenames (quickalign 0.1.0 rule)."""
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "-", value.strip()).strip("-._").lower()
    return cleaned or default


def track_ids(labels: list[str]) -> list[str]:
    """Deterministic, collision-free IDs in input order; RESERVED_TRACK_IDS are never allocated."""
    used: set[str] = set(RESERVED_TRACK_IDS)
    result: list[str] = []
    for label in labels:
        base = safe_id(label)
        candidate, suffix = base, 2
        while candidate in used:
            candidate = f"{base}-{suffix}"
            suffix += 1
        used.add(candidate)
        result.append(candidate)
    return result


def open_text(path: Path):
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("rt", encoding="utf-8", newline="")


def validate_gff_fields(fields: list[str], line_number: int) -> None:
    """Validate GFF score, strand, and phase without changing attributes."""
    score = fields[5]
    if score != ".":
        try:
            if not math.isfinite(float(score)):
                raise ValueError
        except ValueError as exc:
            raise ValidationError(f"Annotation line {line_number} has an invalid score") from exc
    if fields[6] not in {"+", "-", ".", "?"}:
        raise ValidationError(f"Annotation line {line_number} has an invalid strand")
    if fields[7] not in {"0", "1", "2", "."}:
        raise ValidationError(f"Annotation line {line_number} has an invalid phase")


def run_cli(main: Callable[[list[str]], int]) -> int:
    """Run main(argv); report expected failures as `quickalign: <message>`."""
    try:
        return main(sys.argv[1:])
    except ValidationError as exc:
        print(f"quickalign: {exc}", file=sys.stderr)
        return 1
    except subprocess.CalledProcessError as exc:
        print(f"quickalign: command failed ({exc.returncode}): {' '.join(map(str, exc.cmd))}", file=sys.stderr)
        return 1
```

- [ ] **Step 4: Implement `bin/qa_prepare_reference.py`**

Ported from `d9cea0f` `inputs.py::_validate_reference/_store_contig` and `annotation.py::normalize_annotation`:
```python
#!/usr/bin/env python3
"""Validate one reference FASTA + GFF; write assembly.fasta, features.sorted.gff3 and contigs.json."""
from __future__ import annotations

import argparse
import gzip
import json
import shutil
from pathlib import Path

from qa_common import MAX_CONTIG_LENGTH, ValidationError, open_text, run_cli, validate_gff_fields


def _store_contig(contigs: dict[str, int], name: str, length: int) -> None:
    if length == 0:
        raise ValidationError(f"Reference FASTA sequence {name!r} is empty")
    if name in contigs:
        raise ValidationError(f"Reference FASTA has duplicate sequence identifier: {name}")
    if length > MAX_CONTIG_LENGTH:
        raise ValidationError(f"Reference contig {name!r} is longer than the supported {MAX_CONTIG_LENGTH} bases")
    contigs[name] = length


def read_contigs(path: Path) -> dict[str, int]:
    contigs: dict[str, int] = {}
    current: str | None = None
    length = 0
    try:
        with path.open("rt", encoding="utf-8", newline=None) as handle:
            for line_number, line in enumerate(handle, 1):
                line = line.rstrip("\r\n")
                if line.startswith(">"):
                    if current is not None:
                        _store_contig(contigs, current, length)
                    current = line[1:].split(None, 1)[0] if line[1:].strip() else ""
                    if not current:
                        raise ValidationError(f"Reference FASTA has an empty identifier at line {line_number}")
                    if current in contigs:
                        raise ValidationError(f"Reference FASTA has duplicate sequence identifier: {current}")
                    length = 0
                elif not line:
                    continue
                elif current is None:
                    raise ValidationError("Reference FASTA contains sequence before its first header")
                else:
                    length += len(line)
                    if length > MAX_CONTIG_LENGTH:
                        raise ValidationError(
                            f"Reference contig {current!r} is longer than the supported {MAX_CONTIG_LENGTH} bases"
                        )
            if current is not None:
                _store_contig(contigs, current, length)
    except (OSError, UnicodeError) as exc:
        raise ValidationError(f"Could not read reference FASTA: {path.name}: {exc}") from exc
    if not contigs:
        raise ValidationError("Reference FASTA contains no sequences")
    return contigs


def normalize_annotation(source: Path, destination: Path, contigs: dict[str, int]) -> None:
    """Write directives followed by stably coordinate-sorted feature rows."""
    directives: list[str] = []
    features: list[tuple[int, int, int, int, str]] = []
    saw_feature = False
    order = {name: index for index, name in enumerate(contigs)}
    try:
        with open_text(source) as handle:
            for input_index, line in enumerate(handle):
                if line.startswith("##FASTA"):
                    break
                if not line.strip():
                    continue
                if line.startswith("#"):
                    if not saw_feature:
                        directives.append(line.rstrip("\r\n"))
                    continue
                saw_feature = True
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) != 9:
                    raise ValidationError(f"Annotation line {input_index + 1} must have exactly nine columns")
                seqid = fields[0]
                if seqid not in contigs:
                    raise ValidationError(f"Annotation uses unknown reference sequence {seqid!r}")
                try:
                    start, end = int(fields[3]), int(fields[4])
                except ValueError as exc:
                    raise ValidationError(f"Annotation line {input_index + 1} has invalid coordinates") from exc
                if start < 1 or end < start or end > contigs[seqid]:
                    raise ValidationError(f"Annotation coordinates {start}-{end} are outside {seqid}")
                validate_gff_fields(fields, input_index + 1)
                features.append((order[seqid], start, end, input_index, "\t".join(fields)))
    except ValidationError:
        raise
    except (OSError, UnicodeError, EOFError, gzip.BadGzipFile) as exc:
        raise ValidationError(f"Could not normalize annotation {source.name}: {exc}") from exc
    if not features:
        raise ValidationError("Annotation contains no feature rows before ##FASTA")
    features.sort(key=lambda row: row[:4])
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("wt", encoding="utf-8", newline="\n") as output:
        for directive in directives:
            output.write(directive + "\n")
        for *_, line in features:
            output.write(line + "\n")


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--gff", type=Path, help="optional; without it no features.sorted.gff3 is written")
    args = parser.parse_args(argv)
    contigs = read_contigs(args.fasta)
    if args.gff is not None:
        normalize_annotation(args.gff, Path("features.sorted.gff3"), contigs)
    shutil.copyfile(args.fasta, "assembly.fasta")
    Path("contigs.json").write_text(json.dumps([[name, length] for name, length in contigs.items()]) + "\n",
                                    encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
```

- [ ] **Step 5: Run the tests to verify they pass**

Run: `chmod +x bin/*.py && bash tests/unit/run_unit.sh tests/unit/test_common.py tests/unit/test_prepare_reference.py`
Expected: all pass.

- [ ] **Step 6: Commit**

```bash
git add bin/qa_common.py bin/qa_prepare_reference.py tests/unit/test_common.py tests/unit/test_prepare_reference.py
git commit -m "feat: port reference/annotation validation to bin scripts (Claude Opus 5.5)"
```

---

### Task 3: Fail-closed FASTQ and mate-pairing check

**Files:**
- Create: `bin/qa_check_reads.py` (`chmod +x`)
- Test: `tests/unit/test_check_reads.py`

**Interfaces:**
- Consumes: `qa_common.ValidationError`, `run_cli`
- Produces:
  - `iter_headers(path: Path) -> Iterator[bytes]`, which applies `normalize_mate_name` to every header, so conflicting mate designators fail in all three layouts
  - `normalize_mate_name(header: bytes) -> tuple[bytes, int | None]`
  - `check_single(path) -> dict`
  - `check_paired(read1, read2, name) -> dict`
  - `check_interleaved(read1, name) -> dict`
  - CLI `qa_check_reads.py --layout {single,paired,interleaved} --name TRACK_ID --read1 F [--read2 F] --out JSON`, which writes `{"records": n}` or `{"records": n, "pairs": m}`

- [ ] **Step 1: Write the failing tests**

`tests/unit/test_check_reads.py`:
```python
import gzip
import json
import subprocess
from pathlib import Path

import pytest

import qa_check_reads as reads
from qa_common import ValidationError

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "qa_check_reads.py"


def rec(name, seq="ACGT"):
    return f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n"


def write(path: Path, text: str, gz=False) -> Path:
    path.write_bytes(gzip.compress(text.encode(), mtime=0) if gz else text.encode())
    return path


def test_single_counts_records_including_zero_length_and_trailing_blanks(tmp_path):
    fq = write(tmp_path / "r.fq", rec("a") + rec("b", "") + "\n\n")
    assert reads.check_single(fq) == {"records": 2}


def test_single_accepts_consistent_mate_designators(tmp_path):
    assert reads.check_single(write(tmp_path / "r.fq", rec("r/1 1:N:0:1") + rec("s 2:N:0:1"))) == {"records": 2}


def test_gzip_single_is_read(tmp_path):
    assert reads.check_single(write(tmp_path / "r.fq.gz", rec("a"), gz=True)) == {"records": 1}


@pytest.mark.parametrize("text, message", [
    (rec("a") + "\n" + rec("b"), "blank lines between records"),
    (rec("a") + "@b\nAC\n", "ends inside a record"),
    ("@a\nACGT\n-\nIIII\n", "separator does not begin with '\\+'"),
    ("@a\nACGT\n+\nIII\n", "lengths differ"),
    ("a\nACGT\n+\nIIII\n", "header does not begin with '@'"),
    ("@\nACGT\n+\nIIII\n", "empty read identifier"),
    ("", "has no reads"),
    ("@r/1 2:N:0:1\nACGT\n+\nIIII\n", "line 1: FASTQ header has conflicting mate designators"),
])
def test_single_rejects_malformed(tmp_path, text, message):
    with pytest.raises(ValidationError, match=message):
        reads.check_single(write(tmp_path / "r.fq", text))


def test_truncated_gzip_is_fatal(tmp_path):
    whole = gzip.compress((rec("a") * 50).encode(), mtime=0)
    fq = tmp_path / "r.fq.gz"
    fq.write_bytes(whole[: len(whole) // 2])
    with pytest.raises(ValidationError, match="Could not read FASTQ r.fq.gz"):
        reads.check_single(fq)


@pytest.mark.parametrize("h1, h2", [("p/1", "p/2"), ("p 1:N:0:1", "p 2:N:0:1"), ("p", "p")])
def test_paired_accepts_compatible_mate_names(tmp_path, h1, h2):
    r1 = write(tmp_path / "a.fq", rec(h1))
    r2 = write(tmp_path / "b.fq", rec(h2))
    assert reads.check_paired(r1, r2, "grp") == {"records": 2, "pairs": 1}


@pytest.mark.parametrize("r1, r2, message", [
    (rec("p/1") + rec("q/1"), rec("p/2"), "unequal record counts"),
    (rec("p/1"), rec("q/2"), "incompatible mate identifiers"),
    (rec("p/2"), rec("p/1"), "incompatible mate identifiers"),
    (rec("p/1 2:N:0"), rec("p/2"), "conflicting mate designators"),
])
def test_paired_rejects_mismatches(tmp_path, r1, r2, message):
    with pytest.raises(ValidationError, match=message):
        reads.check_paired(write(tmp_path / "a.fq", r1), write(tmp_path / "b.fq", r2), "grp")


def test_interleaved_counts_pairs_and_rejects_odd(tmp_path):
    ok = write(tmp_path / "i.fq", rec("p/1") + rec("p/2"))
    assert reads.check_interleaved(ok, "grp") == {"records": 2, "pairs": 1}
    odd = write(tmp_path / "o.fq", rec("p/1") + rec("p/2") + rec("q/1"))
    with pytest.raises(ValidationError, match="odd record count"):
        reads.check_interleaved(odd, "grp")


def test_cli_writes_report_and_fails_with_one_line(tmp_path):
    fq = write(tmp_path / "short read's (lane 1).fastq", rec("a"))
    out = tmp_path / "t.reads.json"
    subprocess.run(["python3", str(SCRIPT), "--layout", "single", "--name", "t", "--read1", str(fq),
                    "--out", str(out)], check=True)
    assert json.loads(out.read_text()) == {"records": 1}
    bad = subprocess.run(["python3", str(SCRIPT), "--layout", "paired", "--name", "t", "--read1", str(fq),
                          "--out", str(out)], capture_output=True, text=True)
    assert bad.returncode == 1
    assert bad.stderr.strip() == "quickalign: layout 'paired' requires --read2"
```

- [ ] **Step 2: Run to verify failure**

Run: `bash tests/unit/run_unit.sh tests/unit/test_check_reads.py`
Expected: FAIL with `ModuleNotFoundError: No module named 'qa_check_reads'`

- [ ] **Step 3: Implement `bin/qa_check_reads.py`**

```python
#!/usr/bin/env python3
"""Fail-closed FASTQ structure and mate-pairing check for one read group."""
from __future__ import annotations

import argparse
import gzip
import itertools
import json
import zlib
from collections.abc import Iterator
from pathlib import Path

from qa_common import ValidationError, run_cli


def _open_binary(path: Path):
    return gzip.open(path, "rb") if path.name.lower().endswith(".gz") else path.open("rb")


def _check_record(path: Path, lines: list[bytes], last_line: int) -> bytes:
    header, sequence, separator, quality = lines
    if not header.startswith(b"@"):
        raise ValidationError(f"FASTQ {path.name} line {last_line - 3}: header does not begin with '@'")
    if not header[1:].split(None, 1):
        raise ValidationError(f"FASTQ {path.name} line {last_line - 3}: empty read identifier")
    try:
        normalize_mate_name(header)  # every record, single-end too, as quickalign 0.1.0 _validated_record did
    except ValidationError as exc:
        raise ValidationError(f"FASTQ {path.name} line {last_line - 3}: {exc}") from exc
    if not separator.startswith(b"+"):
        raise ValidationError(f"FASTQ {path.name} line {last_line - 1}: separator does not begin with '+'")
    if len(sequence) != len(quality):
        raise ValidationError(f"FASTQ {path.name} line {last_line}: sequence and quality lengths differ")
    return header


def iter_headers(path: Path) -> Iterator[bytes]:
    """Yield each record's header; raise on malformed, truncated or corrupt input."""
    try:
        with _open_binary(path) as handle:
            record: list[bytes] = []
            saw_blank = False
            for line_number, raw in enumerate(handle, 1):
                line = raw.rstrip(b"\r\n")
                if not record and not line:
                    saw_blank = True
                    continue
                if saw_blank:
                    raise ValidationError(f"FASTQ {path.name} line {line_number}: blank lines between records")
                record.append(line)
                if len(record) == 4:
                    yield _check_record(path, record, line_number)
                    record = []
            if record:
                raise ValidationError(f"FASTQ {path.name} ends inside a record (truncated input?)")
    except ValidationError:
        raise
    except (OSError, EOFError, zlib.error) as exc:
        raise ValidationError(f"Could not read FASTQ {path.name}: {exc}") from exc


def normalize_mate_name(header: bytes) -> tuple[bytes, int | None]:
    """Return the conservative template name and optional mate number (quickalign 0.1.0 rule)."""
    parts = header[1:].rstrip(b"\r\n").split(None, 1)
    name = parts[0]
    mate: int | None = None
    if name.endswith((b"/1", b"/2")):
        mate = int(chr(name[-1]))
        name = name[:-2]
    if len(parts) == 2:
        field = parts[1].split(b":", 1)[0]
        if field in (b"1", b"2"):
            whitespace_mate = int(field)
            if mate is not None and mate != whitespace_mate:
                raise ValidationError("FASTQ header has conflicting mate designators")
            mate = whitespace_mate
    return name, mate


def _require_mates(h1: bytes, h2: bytes, name: str, pair_number: int) -> None:
    name1, mate1 = normalize_mate_name(h1)
    name2, mate2 = normalize_mate_name(h2)
    if name1 != name2 or (mate1 is not None and mate1 != 1) or (mate2 is not None and mate2 != 2):
        raise ValidationError(f"Read pair {pair_number} in {name} has incompatible mate identifiers")


def check_single(path: Path) -> dict:
    count = sum(1 for _ in iter_headers(path))
    if count == 0:
        raise ValidationError(f"FASTQ {path.name} has no reads")
    return {"records": count}


def check_paired(read1: Path, read2: Path, name: str) -> dict:
    pairs = 0
    for h1, h2 in itertools.zip_longest(iter_headers(read1), iter_headers(read2)):
        if h1 is None or h2 is None:
            raise ValidationError(f"Paired FASTQ files for {name} have unequal record counts")
        pairs += 1
        _require_mates(h1, h2, name, pairs)
    if pairs == 0:
        raise ValidationError(f"Paired input for {name} has no reads")
    return {"records": 2 * pairs, "pairs": pairs}


def check_interleaved(read1: Path, name: str) -> dict:
    headers = iter_headers(read1)
    pairs = 0
    for h1 in headers:
        h2 = next(headers, None)
        if h2 is None:
            raise ValidationError(f"Interleaved FASTQ for {name} has an odd record count")
        pairs += 1
        _require_mates(h1, h2, name, pairs)
    if pairs == 0:
        raise ValidationError(f"Interleaved input for {name} has no reads")
    return {"records": 2 * pairs, "pairs": pairs}


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layout", choices=("single", "paired", "interleaved"), required=True)
    parser.add_argument("--name", required=True)
    parser.add_argument("--read1", type=Path, required=True)
    parser.add_argument("--read2", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    if (args.layout == "paired") != (args.read2 is not None):
        raise ValidationError(f"layout {args.layout!r} requires --read2" if args.layout == "paired"
                              else f"layout {args.layout!r} does not take --read2")
    if args.layout == "single":
        report = check_single(args.read1)
    elif args.layout == "paired":
        report = check_paired(args.read1, args.read2, args.name)
    else:
        report = check_interleaved(args.read1, args.name)
    args.out.write_text(json.dumps(report, sort_keys=True) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
```

- [ ] **Step 4: Run to verify pass**

Run: `chmod +x bin/qa_check_reads.py && bash tests/unit/run_unit.sh tests/unit/test_check_reads.py`
Expected: all pass.

- [ ] **Step 5: Commit**

```bash
git add bin/qa_check_reads.py tests/unit/test_check_reads.py
git commit -m "feat: fail-closed FASTQ and mate-pairing check (Claude Opus 5.5)"
```

---

### Task 4: Samplesheet parsing, read-group→reference assignment, and the committed fixture

**Files:**
- Modify: `subworkflows/local/utils_quickalign/main.nf` (append functions)
- Create: `tests/fixtures/make_fixtures.py` and its generated files (committed)
- Create: `tests/nf/nextflow.config`, `tests/nf/functions.nf`, `tests/functions.sh`, `tests/integration/check_functions.py`
- Test: `tests/unit/test_fixtures.py`

**Interfaces:**
- Consumes: `validateParams()` (Task 1); `qa_common.track_ids` (Task 2) for parity
- Produces (Groovy, all in `utils_quickalign/main.nf`):
  - `safeId(String value, String fallback) -> String`
  - `trackIds(List labels) -> List<String>`
  - `readSheet(String location, List allowedHeaders) -> [Path sheet, List<Map> rows, List header]`
  - `resolveInput(String value, sheet /*Path or null*/, String what) -> Path`
  - `parseReferences() -> List<[Map rmeta, Path fasta, Path|[] gff]>`, where rmeta has `id, fasta_name, gff_name (null when absent), has_gff`
  - `parseReadGroups(String location, List referenceIds) -> List<[Map, List<Path> reads]>`, one entry per read group (unique label), with keys `id, track_id, label, technology, layout, order, read_names, references` (reference ids in row order). Only `planRun` reads this directly.
  - `planRun()`, the only entry point QUICKALIGN uses. Process inputs get only per-task facts (see Global Constraints). It returns:
    - `references: List<[rmeta, fasta, gff|[]]>`
    - `groups: List<[gmeta{id, track_id, label, technology, layout, read_names}, reads]>`
    - `assignments: List<[track_id, reference id]>`
    - `bundles: List<bmeta>`, where bmeta = rmeta + `{prefix, order, n_tracks, needs_bwa}`, in reference-sheet order
    - `track_order: Map track_id -> samplesheet order`
  - `orderedTracks(List metas) -> List<Map>`, sorted by `order` (callers add it from `track_order`), with keys `track_id, label, technology, layout, read_names, order`
  - `checkOutdir(List prefixes) -> void`
- Produces (fixture, relative to `tests/fixtures/`):

  | File | Contents |
  |---|---|
  | `refA.fasta` + `refA.gff3` | annotated, plain GFF |
  | `refB/assembly.fasta` + `refB/annotation.gff3.gz` | annotated, gzip GFF; the FASTA is deliberately named like the prepared output |
  | `refC.fasta` | no GFF |
  | `short read's (lane 1).fastq`, `mates1/pair.fastq`, `mates2/pair.fastq`, `interleaved.fastq.gz`, `nanopore.fastq` | the reads |
  | `reads.csv` | 6-column long format |
  | `reads-reduced.csv` | `reads.csv` minus the (Long reads, refA) row |
  | `read-groups.tsv` | old 5-column format |
  | `references.csv` | refA, refB, refC |

  Assignments in `reads.csv`:

  | Reference | Read groups, in bundle order | Notes |
  |---|---|---|
  | refA | Short, Paired, Interleaved, Long | all mapped |
  | refB | Long | Nanopore-only, so no BWA index |
  | refC | Short, Paired, Interleaved | unannotated; Interleaved maps to nothing |

- [ ] **Step 1: Write the fixture generator and its determinism test**

`tests/fixtures/make_fixtures.py`:
```python
#!/usr/bin/env python3
"""Deterministic three-reference, four-read-group fixture (standard library only).

refA reproduces jt-dockerfiles quickalign's tests/fixtures/make_fixture.py
sequences exactly (seed 4917) so the parity gate can compare bundles.
refB = chr1[2500:6000] + random contig: only the nanopore read maps to it.
refC = chr1[0:1800] + random contig, no GFF: short and paired reads map, the
interleaved pair (chr1 2000-2450) does not.
"""
import csv
import gzip
import random
import sys
from pathlib import Path

SINGLE_FILE = "short read's (lane 1).fastq"
PAIRED_LABEL = "Paired 'lane' $1 (O'Brien)"
LONG_LABEL = "Long reads, ONT"
LEGACY_HEADER = ("label", "technology", "layout", "read1", "read2")
HEADER = LEGACY_HEADER + ("reference",)
SHORT = ("Short reads", "illumina", "single", SINGLE_FILE, "")
PAIRED = (PAIRED_LABEL, "illumina", "paired", "mates1/pair.fastq", "mates2/pair.fastq")
INTERLEAVED = ("Interleaved reads", "illumina", "interleaved", "interleaved.fastq.gz", "")
LONG = (LONG_LABEL, "nanopore", "single", "nanopore.fastq", "")
ASSIGNED = [
    SHORT + ("refA",), PAIRED + ("refA",), INTERLEAVED + ("refA",), LONG + ("refA",),
    LONG + ("refB",),
    SHORT + ("refC",), PAIRED + ("refC",), INTERLEAVED + ("refC",),
]
REF_A_GFF = ("##gff-version 3\nchr2\tfixture\tgene\t101\t600\t.\t+\t.\tID=gene2;Name=beta\n"
             "chr1\tfixture\tgene\t101\t900\t.\t+\t.\tID=gene1;Name=alpha\n##FASTA\n>chr1\nACGT\n")
REF_B_GFF = "##gff-version 3\nctgB1\tfixture\tgene\t501\t1000\t.\t-\t.\tID=geneB1;Name=gamma\n"


def _fasta(sequences):
    return "".join(f">{name}\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n"
                   for name, seq in sequences.items())


def _record(name, seq):
    return f"@{name}\n{seq}\n+\n" + "I" * len(seq) + "\n"


def _rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _write_table(path, header, rows, delimiter=","):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter=delimiter, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def make_fixtures(destination):
    root = Path(destination)
    for sub in ("refB", "mates1", "mates2"):
        (root / sub).mkdir(parents=True, exist_ok=True)
    rng = random.Random(4917)
    ref_a = {name: "".join(rng.choices("ACGT", k=length)) for name, length in [("chr1", 12000), ("chr2", 7000)]}
    ref_b = {"ctgB1": ref_a["chr1"][2500:6000], "ctgB2": "".join(random.Random(8123).choices("ACGT", k=3000))}
    ref_c = {"ctgC1": ref_a["chr1"][0:1800], "ctgC2": "".join(random.Random(5531).choices("ACGT", k=1000))}
    (root / "refA.fasta").write_text(_fasta(ref_a))
    (root / "refA.gff3").write_text(REF_A_GFF)
    (root / "refB" / "assembly.fasta").write_text(_fasta(ref_b))
    (root / "refB" / "annotation.gff3.gz").write_bytes(gzip.compress(REF_B_GFF.encode(), mtime=0))
    (root / "refC.fasta").write_text(_fasta(ref_c))
    seq = ref_a["chr1"]
    (root / SINGLE_FILE).write_text(_record("single-map", seq[100:250]) + _record("single-unmapped", "N" * 150))
    (root / "mates1" / "pair.fastq").write_text(_record("pair/1", seq[1000:1150]) + _record("unmapped/1", "N" * 150))
    (root / "mates2" / "pair.fastq").write_text(_record("pair/2", _rc(seq[1300:1450])) + _record("unmapped/2", "N" * 150))
    (root / "interleaved.fastq.gz").write_bytes(gzip.compress(
        (_record("inter/1", seq[2000:2150]) + _record("inter/2", _rc(seq[2300:2450]))).encode(), mtime=0))
    (root / "nanopore.fastq").write_text(_record("ont-map", seq[3000:4500]) + _record("ont-unmapped", "N" * 1500))
    _write_table(root / "read-groups.tsv", LEGACY_HEADER, [SHORT, PAIRED, INTERLEAVED, LONG], delimiter="\t")
    _write_table(root / "reads.csv", HEADER, ASSIGNED)
    _write_table(root / "reads-reduced.csv", HEADER, [row for row in ASSIGNED if row != LONG + ("refA",)])
    (root / "references.csv").write_text(
        "id,fasta,gff\nrefA,refA.fasta,refA.gff3\nrefB,refB/assembly.fasta,refB/annotation.gff3.gz\nrefC,refC.fasta,\n")
    return root


if __name__ == "__main__":
    make_fixtures(sys.argv[1])
```

`tests/unit/test_fixtures.py`:
```python
import importlib.util
from pathlib import Path

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures"


def _generator():
    spec = importlib.util.spec_from_file_location("make_fixtures", FIXTURES / "make_fixtures.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_committed_fixture_matches_generator(tmp_path):
    generated = _generator().make_fixtures(tmp_path / "f")
    names = sorted(p.relative_to(generated).as_posix() for p in generated.rglob("*") if p.is_file())
    committed = sorted(p.relative_to(FIXTURES).as_posix() for p in FIXTURES.rglob("*")
                       if p.is_file() and p.name != "make_fixtures.py")
    assert names == committed
    for name in names:
        assert (generated / name).read_bytes() == (FIXTURES / name).read_bytes(), name


def test_legacy_tsv_is_tab_separated_with_empty_read2():
    lines = (FIXTURES / "read-groups.tsv").read_text().splitlines()
    assert lines[0] == "label\ttechnology\tlayout\tread1\tread2"
    assert lines[1] == "Short reads\tillumina\tsingle\tshort read's (lane 1).fastq\t"
```

- [ ] **Step 2: Run to verify failure, then generate and re-run**

Run: `bash tests/unit/run_unit.sh tests/unit/test_fixtures.py`
Expected: FAIL (the committed file list is empty).

Run: `docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/work" -w /work quickalign/utils:0.1.0 python3 tests/fixtures/make_fixtures.py tests/fixtures && bash tests/unit/run_unit.sh tests/unit/test_fixtures.py`
Expected: `2 passed`

- [ ] **Step 3: Write the failing functions harness**

`tests/nf/nextflow.config` (the harness runs without the pipeline config; it declares its own params):
```groovy
params {
    input       = null
    references  = null
    fasta       = null
    gff         = null
    sample_name = null
    outdir      = 'results'
    zip         = false
    labels_file = null
    shuffle     = false
    out         = 'functions.json'
}
```

`tests/nf/functions.nf`:
```groovy
include { planRun; trackIds; orderedTracks; checkOutdir } from '../../subworkflows/local/utils_quickalign'

workflow {
    main:
    def report = [:]
    if (params.input) {
        def plan = planRun()
        report.references = plan.references.collect { ref ->
            ref[0] + [fasta: ref[1].toString(), gff: ref[2] ? ref[2].toString() : null]
        }
        report.groups = plan.groups.collect { group -> group[0] + [reads: group[1].collect { path -> path.toString() }] }
        report.assignments = plan.assignments
        report.bundles = plan.bundles
        report.track_order = plan.track_order
        def metas = plan.groups.collect { group -> group[0] + [order: plan.track_order[group[0].track_id]] }
        report.ordered = orderedTracks(params.shuffle ? metas.reverse() : metas).collect { track -> track.track_id }
        checkOutdir(plan.bundles.collect { bmeta -> bmeta.prefix })
    }
    if (params.labels_file) {
        report.track_ids = trackIds(file(params.labels_file.toString()).readLines())
    }
    file(params.out.toString()).setText(groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(report)))
}
```

`tests/integration/check_functions.py`:
```python
#!/usr/bin/env python3
"""Compare the Groovy planner's output with the rules it must implement."""
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "bin"))
from qa_common import track_ids  # noqa: E402

FIX = REPO / "tests" / "fixtures"
IDS = ["short-reads", "paired-lane-1-o-brien", "interleaved-reads", "long-reads-ont"]
GROUP_KEYS = {"id", "track_id", "label", "technology", "layout", "read_names", "reads"}
REFERENCE_KEYS = {"id", "fasta_name", "gff_name", "has_gff", "fasta", "gff"}


def load(run, name):
    return json.loads((run / f"{name}.json").read_text())


def main(run_dir):
    run = Path(run_dir)
    labels = (run / "labels.txt").read_text(encoding="utf-8").splitlines()
    parity = load(run, "parity")
    assert parity["track_ids"] == track_ids(labels), (parity["track_ids"], track_ids(labels))

    multi = load(run, "multi")
    assert [g["track_id"] for g in multi["groups"]] == IDS
    # Process inputs carry only per-task facts, so assignment changes do not invalidate cached tasks.
    assert all(set(g) == GROUP_KEYS for g in multi["groups"]), [sorted(g) for g in multi["groups"]]
    assert all(set(r) == REFERENCE_KEYS for r in multi["references"]), [sorted(r) for r in multi["references"]]
    assert multi["track_order"] == {tid: i for i, tid in enumerate(IDS)}
    assert multi["assignments"] == [[IDS[0], "refA"], [IDS[0], "refC"], [IDS[1], "refA"], [IDS[1], "refC"],
                                    [IDS[2], "refA"], [IDS[2], "refC"], [IDS[3], "refA"], [IDS[3], "refB"]]
    paired = multi["groups"][1]
    assert paired["label"] == "Paired 'lane' $1 (O'Brien)"
    assert paired["reads"] == [str(FIX / "mates1/pair.fastq"), str(FIX / "mates2/pair.fastq")]
    assert paired["read_names"] == ["pair.fastq", "pair.fastq"]
    assert multi["groups"][3]["label"] == "Long reads, ONT"
    assert multi["ordered"] == IDS, "orderedTracks must restore samplesheet order from shuffled input"
    refs = [(r["id"], r["fasta_name"], r["has_gff"], r["gff"] is not None) for r in multi["references"]]
    assert refs == [("refA", "refA.fasta", True, True), ("refB", "assembly.fasta", True, True),
                    ("refC", "refC.fasta", False, False)], refs
    assert multi["references"][2]["gff_name"] is None
    bundles = [(b["id"], b["prefix"], b["order"], b["has_gff"], b["needs_bwa"], b["n_tracks"]) for b in multi["bundles"]]
    assert bundles == [
        ("refA", "fixture_refA", 0, True, True, 4),
        ("refB", "fixture_refB", 1, True, False, 1),
        ("refC", "fixture_refC", 2, False, True, 3),
    ], bundles

    # reads-reduced.csv drops (Long reads, refA) and the run is renamed: only bundle metadata may change.
    reduced = load(run, "reduced")
    assert reduced["references"] == multi["references"]
    assert reduced["groups"] == multi["groups"]
    assert [(b["prefix"], b["n_tracks"]) for b in reduced["bundles"]] == [("other_refA", 3), ("other_refB", 1), ("other_refC", 3)]
    assert [IDS[3], "refA"] not in reduced["assignments"]

    single = load(run, "single")
    assert [(r["id"], r["has_gff"]) for r in single["references"]] == [("refa", True)]
    assert [(b["prefix"], b["n_tracks"]) for b in single["bundles"]] == [("refa", 4)]
    assert [g["track_id"] for g in single["groups"]] == IDS
    assert single["assignments"] == [[tid, "refa"] for tid in IDS]

    nogff = load(run, "nogff")
    assert [(r["id"], r["has_gff"], r["gff"]) for r in nogff["references"]] == [("refc", False, None)]

    crlf = load(run, "crlf")
    assert [g["label"] for g in crlf["groups"]] == ["Short reads", "Long reads"]
    assert crlf["groups"][0]["reads"][0].endswith("r[1].fastq")
    print("check_functions: OK")


if __name__ == "__main__":
    main(sys.argv[1])
```

`tests/functions.sh`:
```bash
#!/usr/bin/env bash
# Samplesheet planning: positive cases, Python parity, and fail-closed console messages.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
FIX="$REPO/tests/fixtures"
RUN="$(qa_start_run 'unit: samplesheet planning functions' functions)"
cd "$RUN"
fn() { "$NF" run "$REPO/tests/nf/functions.nf" "$@"; }
SINGLE=(--fasta "$FIX/refA.fasta")

printf '%s\n' "Short reads" "Paired 'lane' \$1 (O'Brien)" "A b" "a-b" "A_b" "  ..--  " "Ünïcode" "x/y\\z" \
    "Annotation" "Annotation-2" "annotation" > labels.txt
fn --labels_file labels.txt --out parity.json > parity.log 2>&1
fn --input "$FIX/reads.csv" --references "$FIX/references.csv" --sample_name fixture --shuffle true \
   --outdir "$RUN/fresh" --out multi.json > multi.log 2>&1
fn --input "$FIX/reads-reduced.csv" --references "$FIX/references.csv" --sample_name other \
   --outdir "$RUN/fresh" --out reduced.json > reduced.log 2>&1
fn --input "$FIX/read-groups.tsv" --fasta "$FIX/refA.fasta" --gff "$FIX/refA.gff3" --out single.json > single.log 2>&1
fn --input "$FIX/read-groups.tsv" --fasta "$FIX/refC.fasta" --out nogff.json > nogff.log 2>&1

# Excel-style sheet: BOM + CRLF + trailing blank line; path with glob characters.
mkdir -p crlf && cp "$FIX/nanopore.fastq" "crlf/r[1].fastq"
printf '\xef\xbb\xbflabel,technology,layout,read1,read2\r\nShort reads,illumina,single,r[1].fastq,\r\nLong reads,nanopore,single,r[1].fastq,\r\n\r\n' > crlf/reads.csv
fn --input crlf/reads.csv "${SINGLE[@]}" --out crlf.json > crlf.log 2>&1

qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_functions.py" "$RUN"

expect_fail() {  # expect_fail NAME MESSAGE -- ARGS...
    local name=$1 message=$2; shift 3
    if fn "$@" --out "$name.json" > "$name.log" 2>&1; then echo "FAIL $name: succeeded" >&2; exit 1; fi
    grep -qF -- "$message" "$name.log" || { echo "FAIL $name: missing '$message' (see $RUN/$name.log)" >&2; exit 1; }
    echo "ok   $name"
}
# sheet DIR BODY [HEADER]: DIR/reads.csv (legacy 5-column header by default) plus DIR/n.fastq and DIR/m.fastq
sheet() {
    mkdir -p "$1"
    printf '%s\n' "${3:-label,technology,layout,read1,read2}" > "$1/reads.csv"
    printf "$2" >> "$1/reads.csv"
    cp "$FIX/nanopore.fastq" "$1/n.fastq"; cp "$FIX/nanopore.fastq" "$1/m.fastq"
}
H6='label,technology,layout,read1,read2,reference'

# ---- read samplesheet ----
sheet hdr 'x,nanopore,single,n.fastq,\n' 'name,technology,layout,read1,read2'
expect_fail hdr "header must be exactly" -- --input hdr/reads.csv "${SINGLE[@]}"
sheet dup 'x,nanopore,single,n.fastq,\nx,nanopore,single,n.fastq,\n'
expect_fail dup "read group 'x' is assigned to reference 'refa' more than once" -- --input dup/reads.csv "${SINGLE[@]}"
sheet relabel "x,nanopore,single,n.fastq,,refA\nx,nanopore,single,m.fastq,,refB\n" "$H6"
expect_fail relabel "label 'x' is used for different reads" -- --input relabel/reads.csv --references "$FIX/references.csv"
sheet pr2 'x,illumina,paired,n.fastq,\n'
expect_fail pr2 "read2 is required for layout 'paired'" -- --input pr2/reads.csv "${SINGLE[@]}"
sheet tech 'x,pacbio,single,n.fastq,\n'
expect_fail tech "unsupported technology/layout 'pacbio/single'" -- --input tech/reads.csv "${SINGLE[@]}"
sheet miss 'x,nanopore,single,absent.fastq,\n'
expect_fail miss "relative paths resolve against" -- --input miss/reads.csv "${SINGLE[@]}"
sheet same 'x,illumina,paired,n.fastq,./n.fastq\n'
expect_fail same "uses the same file for both mates" -- --input same/reads.csv "${SINGLE[@]}"
sheet sfx 'x,nanopore,single,n.txt,\n'; cp sfx/n.fastq sfx/n.txt
expect_fail sfx "unsupported FASTQ suffix" -- --input sfx/reads.csv "${SINGLE[@]}"

# ---- assignment rules ----
sheet noref 'x,nanopore,single,n.fastq,\n'
expect_fail noref "has no 'reference' column" -- --input noref/reads.csv --references "$FIX/references.csv"
sheet blankref 'x,nanopore,single,n.fastq,,\n' "$H6"
expect_fail blankref "reference is required when more than one reference is defined" -- --input blankref/reads.csv --references "$FIX/references.csv"
sheet unknownref 'x,nanopore,single,n.fastq,,refX\n' "$H6"
expect_fail unknownref "unknown reference 'refX' (known: refA, refB, refC)" -- --input unknownref/reads.csv --references "$FIX/references.csv"
sheet unused 'x,nanopore,single,n.fastq,,refA\n' "$H6"
expect_fail unused "no read groups are assigned to reference(s) refB, refC" -- --input unused/reads.csv --references "$FIX/references.csv"

# ---- reference samplesheet ----
mkdir -p refs && gzip -c "$FIX/refA.fasta" > refs/refA.fasta.gz
printf 'id,fasta,gff\nrefA,refA.fasta.gz,%s\n' "$FIX/refA.gff3" > refs/gz.csv
expect_fail gzref "compressed FASTA is not supported" -- --input "$FIX/read-groups.tsv" --references refs/gz.csv
printf 'id,fasta,gff\nrefA,%s,\nrefA,%s,\n' "$FIX/refA.fasta" "$FIX/refA.fasta" > refs/dup.csv
expect_fail dupref "duplicate reference id 'refA'" -- --input "$FIX/read-groups.tsv" --references refs/dup.csv
printf 'id,fasta,gff\nref A,%s,\n' "$FIX/refA.fasta" > refs/badid.csv
expect_fail badid "reference id 'ref A' must start with" -- --input "$FIX/read-groups.tsv" --references refs/badid.csv
cp "$FIX/refA.gff3" refs/genes.txt
printf 'id,fasta,gff\nrefA,%s,genes.txt\n' "$FIX/refA.fasta" > refs/badgff.csv
expect_fail badgff "annotation must end in .gff" -- --input "$FIX/read-groups.tsv" --references refs/badgff.csv

# ---- output directory guard ----
mkdir -p foreign/jbrowse/other.jbrowse
expect_fail foreign "already holds outputs this run would not produce: other.jbrowse" -- \
    --input "$FIX/reads.csv" --references "$FIX/references.csv" --outdir foreign
printf 'PASS %s\n' "$(date -Iseconds)" > RESULTS.txt
echo "Artifacts: $RUN"
```

- [ ] **Step 4: Run to verify failure**

Run: `bash tests/functions.sh`
Expected: FAIL. `parity.log` shows that `planRun`/`trackIds` is not defined in the included module.

- [ ] **Step 5: Implement the functions (append to `subworkflows/local/utils_quickalign/main.nf`)**

```groovy
// Strict syntax has no for/while loops: iterate with each/eachWithIndex/collect/find.

def safeId(String value, String fallback) {
    def cleaned = value.trim().replaceAll(/[^A-Za-z0-9_.-]+/, '-').replaceAll(/^[-._]+|[-._]+$/, '').toLowerCase()
    return cleaned ?: fallback
}

def trackIds(List labels) {
    // 'annotation' is the bundle's built-in annotation track (qa_common.RESERVED_TRACK_IDS).
    def used = ['annotation'] as Set
    return labels.collect { label ->
        def base = safeId(label.toString(), 'track')
        // At most used.size() earlier IDs can collide, so a free suffix exists in this range.
        def candidate = !(base in used) ? base
            : (2..(used.size() + 2)).collect { n -> "${base}-${n}".toString() }.find { name -> !(name in used) }
        used << candidate
        candidate
    }
}

def readSheet(String location, List allowedHeaders) {
    def sheet = file(location, glob: false)
    if (!sheet.exists() || sheet.isDirectory()) {
        error("ERROR: samplesheet not found or not a file: ${location}")
    }
    def sep = sheet.name.toLowerCase().endsWith('.tsv') ? '\t' : ','
    def rows = sheet.splitCsv(header: false, sep: sep, quote: '"')
        .collect { row -> row.collect { cell -> cell == null ? '' : cell.toString().replaceAll(/\r$/, '') } }
        .findAll { cells -> cells.any { cell -> cell.trim() } }
    if (!rows) {
        error("ERROR: ${sheet.name} is empty")
    }
    def header = rows[0].collect { cell -> cell.replaceFirst(/^﻿/, '').trim() }
    if (!(header in allowedHeaders)) {
        def expected = allowedHeaders.collect { h -> h.join(',') }.join(' or ')
        error("ERROR: ${sheet.name} header must be exactly: ${expected} (found: ${header.join(',')})")
    }
    def body = rows.drop(1)
    if (!body) {
        error("ERROR: ${sheet.name} has a header but no rows")
    }
    def records = []
    body.eachWithIndex { cells, index ->
        if (cells.size() > header.size()) {
            error("ERROR: ${sheet.name} row ${index + 1} has ${cells.size()} fields; expected ${header.size()}")
        }
        def padded = cells + [''] * (header.size() - cells.size())
        records << [header, padded].transpose().collectEntries()
    }
    return [sheet, records, header]
}

def resolveInput(String value, sheet, String what) {
    def text = value.trim()
    def absolute = text.startsWith('/') || text.contains('://')
    def target = (absolute || sheet == null) ? file(text, glob: false) : sheet.parent.resolve(text)
    if (!target.exists() || target.isDirectory()) {
        def hint = (sheet != null && !absolute) ? " (relative paths resolve against ${sheet.parent})" : ''
        error("ERROR: ${what} not found or not a regular file: ${text}${hint}")
    }
    return target
}

def parseReferences() {
    def rows = []
    if (params.references) {
        def parsed = readSheet(params.references.toString(), [['id', 'fasta', 'gff']])
        def sheet = parsed[0]
        def seen = [] as Set
        parsed[1].eachWithIndex { row, index ->
            def where = "${sheet.name} row ${index + 1}"
            def id = row.id.trim()
            if (!(id ==~ /^[A-Za-z0-9][A-Za-z0-9_.-]*$/)) {
                error("ERROR: ${where}: reference id '${row.id}' must start with a letter or digit and contain only letters, digits, '.', '_' or '-'")
            }
            if (id in seen) {
                error("ERROR: ${where}: duplicate reference id '${id}'")
            }
            seen << id
            if (!row.fasta.trim()) {
                error("ERROR: ${where}: fasta is required")
            }
            def gff = row.gff.trim() ? resolveInput(row.gff, sheet, "gff for reference '${id}'") : null
            rows << [id, resolveInput(row.fasta, sheet, "fasta for reference '${id}'"), gff]
        }
    } else {
        def fasta = resolveInput(params.fasta.toString(), null, '--fasta')
        def gff = params.gff ? resolveInput(params.gff.toString(), null, '--gff') : null
        def stem = fasta.name.contains('.') ? fasta.name.substring(0, fasta.name.lastIndexOf('.')) : fasta.name
        rows << [safeId(stem, 'sample'), fasta, gff]
    }
    def references = []
    rows.each { row ->
        def id = row[0]
        def fasta = row[1]
        def gff = row[2]
        if (fasta.name.toLowerCase().endsWith('.gz')) {
            error("ERROR: reference '${id}': compressed FASTA is not supported (${fasta.name})")
        }
        if (gff != null && !(gff.name.toLowerCase() ==~ /.+\.(gff|gff3)(\.gz)?$/)) {
            error("ERROR: reference '${id}': annotation must end in .gff, .gff3, .gff.gz or .gff3.gz (${gff.name})")
        }
        // Only facts about this reference row: planRun() adds the assignment-dependent ones to `bundles`.
        def meta = [id: id, fasta_name: fasta.name, gff_name: gff?.name, has_gff: gff != null]
        // [] is the nf-core idiom for "no file" on an optional path input.
        references << [meta, fasta, gff ?: []]
    }
    return references
}

def parseReadGroups(String location, List referenceIds) {
    def modern = ['label', 'technology', 'layout', 'read1', 'read2', 'reference']
    def legacy = ['label', 'technology', 'layout', 'read1', 'read2']
    def parsed = readSheet(location, [modern, legacy])
    def sheet = parsed[0]
    def known = referenceIds.join(', ')
    if (parsed[2] == legacy && referenceIds.size() != 1) {
        error("ERROR: ${sheet.name} has no 'reference' column; add one when more than one reference is defined (${known})")
    }
    def valid = [['illumina', 'single'], ['illumina', 'paired'], ['illumina', 'interleaved'], ['nanopore', 'single']]
    def groupsByLabel = [:]   // insertion-ordered: first appearance defines track order
    def assigned = [] as Set
    parsed[1].eachWithIndex { row, index ->
        def where = "${sheet.name} row ${index + 1}"
        if (!row.label.trim()) {
            error("ERROR: ${where}: label must not be empty")
        }
        if (!([row.technology, row.layout] in valid)) {
            error("ERROR: ${where}: unsupported technology/layout '${row.technology}/${row.layout}' (use illumina single|paired|interleaved or nanopore single)")
        }
        if (!row.read1.trim()) {
            error("ERROR: ${where}: read1 is empty")
        }
        if ((row.layout == 'paired') != (row.read2.trim() as boolean)) {
            error("ERROR: ${where}: read2 is required for layout 'paired' and must be empty otherwise")
        }
        def refId = (row.reference ?: '').trim() ?: (referenceIds.size() == 1 ? referenceIds[0] : '')
        if (!refId) {
            error("ERROR: ${where}: reference is required when more than one reference is defined (${known})")
        }
        if (!(refId in referenceIds)) {
            error("ERROR: ${where}: unknown reference '${refId}' (known: ${known})")
        }
        def pairKey = "${row.label}\u0000${refId}".toString()
        if (pairKey in assigned) {
            error("ERROR: ${where}: read group '${row.label}' is assigned to reference '${refId}' more than once")
        }
        assigned << pairKey
        def reads = [resolveInput(row.read1, sheet, "read1 for '${row.label}'")]
        if (row.read2.trim()) {
            reads << resolveInput(row.read2, sheet, "read2 for '${row.label}'")
        }
        def badSuffix = reads.find { read -> !(read.name.toLowerCase() ==~ /.+\.(fastq|fq)(\.gz)?$/) }
        if (badSuffix) {
            error("ERROR: unsupported FASTQ suffix for '${row.label}': ${badSuffix.name} (use .fastq, .fq, .fastq.gz or .fq.gz)")
        }
        if (reads.size() == 2 && reads[0].toRealPath() == reads[1].toRealPath()) {
            error("ERROR: read group '${row.label}' uses the same file for both mates")
        }
        def readKey = reads.collect { read -> read.toRealPath().toString() }
        def existing = groupsByLabel[row.label]
        if (existing == null) {
            groupsByLabel[row.label] = [technology: row.technology, layout: row.layout, reads: reads,
                                        readKey: readKey, references: [refId]]
        } else if (existing.technology != row.technology || existing.layout != row.layout || existing.readKey != readKey) {
            error("ERROR: ${where}: label '${row.label}' is used for different reads or technology/layout than its first row")
        } else {
            existing.references << refId
        }
    }
    def unused = referenceIds.findAll { id -> !groupsByLabel.values().any { group -> id in group.references } }
    if (unused) {
        error("ERROR: ${sheet.name}: no read groups are assigned to reference(s) ${unused.join(', ')}")
    }
    def labels = groupsByLabel.keySet() as List
    def ids = trackIds(labels)
    return labels.withIndex().collect { label, index ->
        def group = groupsByLabel[label]
        def meta = [
            id: ids[index], track_id: ids[index], label: label,
            technology: group.technology, layout: group.layout, order: index,
            read_names: group.reads.collect { read -> read.name }, references: group.references
        ]
        [meta, group.reads]
    }
}

/*
 * Nextflow hashes every val() input, so a meta map handed to a process must hold only what
 * determines that task's result. Anything that depends on the assignment as a whole (track
 * counts, samplesheet order, bundle names, the BWA decision) lives in `assignments`, `bundles`
 * and `track_order`, which only routing and the bundle stage read. Changing an assignment or
 * --sample_name then leaves reference preparation, indexing, read checks and every unchanged
 * alignment CACHED under -resume.
 *
 *   references  [[rmeta{id, fasta_name, gff_name, has_gff}, fasta, gff | []]]          process inputs
 *   groups      [[gmeta{id, track_id, label, technology, layout, read_names}, reads]]   process inputs
 *   assignments [[track_id, reference id]]                                              routing
 *   bundles     [bmeta{rmeta + prefix, order, n_tracks, needs_bwa}]                      bundle stage
 *   track_order [track_id: samplesheet order]                                           bundle stage
 */
def planRun() {
    def references = parseReferences()
    def parsed = parseReadGroups(params.input.toString(), references.collect { ref -> ref[0].id })
    def groups = parsed.collect { group ->
        [group[0].subMap(['id', 'track_id', 'label', 'technology', 'layout', 'read_names']), group[1]]
    }
    def assignments = parsed.collectMany { group -> group[0].references.collect { refId -> [group[0].track_id, refId] } }
    def bundles = references.withIndex().collect { ref, index ->
        def id = ref[0].id
        def mine = parsed.findAll { group -> id in group[0].references }
        ref[0] + [prefix: params.sample_name ? "${params.sample_name}_${id}".toString() : id, order: index,
                  n_tracks: mine.size(), needs_bwa: mine.any { group -> group[0].technology == 'illumina' }]
    }
    def trackOrder = parsed.collectEntries { group -> [group[0].track_id, group[0].order] }
    return [references: references, groups: groups, assignments: assignments, bundles: bundles, track_order: trackOrder]
}

def orderedTracks(List metas) {
    return metas.sort(false) { meta -> meta.order }.collect { meta ->
        [track_id: meta.track_id, label: meta.label, technology: meta.technology,
         layout: meta.layout, read_names: meta.read_names, order: meta.order]
    }
}

def checkOutdir(List prefixes) {
    def dir = file("${params.outdir}/jbrowse", glob: false)
    if (!dir.exists()) {
        return
    }
    def allowed = prefixes.collect { prefix -> "${prefix}.jbrowse".toString() }
    if (params.zip.toString() == 'true') {
        allowed += prefixes.collect { prefix -> "${prefix}.jbrowse.zip".toString() }
    }
    def unexpected = dir.listFiles().collect { entry -> entry.name }.findAll { name -> !(name in allowed) }.sort()
    if (unexpected) {
        error("ERROR: ${dir} already holds outputs this run would not produce: ${unexpected.join(', ')}. Use a new --outdir or remove them.")
    }
}
```

- [ ] **Step 6: Run to verify pass**

Run: `bash tests/lint.sh && bash tests/functions.sh`
Expected: lint is clean, `check_functions: OK`, and each negative prints `ok   <name>`, then `Artifacts: ...`.
Strict syntax has no `for`/`while` loops, so the functions iterate with `each`, `eachWithIndex`, `collect` and
`find`. A 2026-09-24 probe confirmed that `error()` raised from these closures, inside a plain function, prints
its message on the console. If a negative's message appears only in `.nextflow.log` (the reannot-style swallowed
error), the check has ended up inside a *channel operator* closure. Move it back into the eager function and
re-run.

- [ ] **Step 7: Commit**

```bash
git add subworkflows tests/fixtures tests/nf tests/functions.sh tests/integration/check_functions.py tests/unit/test_fixtures.py
git commit -m "feat: samplesheet planning with explicit read-group-to-reference assignment (Claude Opus 5.5)"
```

---

### Task 5: Reference preparation modules and subworkflow

**Files:**
- Create: `modules/local/prepare_reference/main.nf`, `modules/local/samtools/faidx/main.nf`, `modules/local/tabix/bgziptabix/main.nf`, `modules/local/bwamem2/index/main.nf`
- Create: `subworkflows/local/prepare_references.nf`, `tests/run_stage.sh`, `tests/integration/check_references.py`, `tests/integration/fixture_expectations.py`
- Modify: `workflows/quickalign.nf`, `conf/modules.config`, create `conf/test.config`

**Interfaces:**
- Consumes: `planRun`, `checkOutdir` (Task 4); `qa_prepare_reference.py` (Task 2)
- Produces: `PREPARE_REFERENCES(ch_references /*[rmeta{id,fasta_name,gff_name,has_gff}, fasta, gff|[]]*/, bwa_references /*List<String> ids*/)`, which emits:
  - `fasta`: `[rmeta, assembly.fasta]`
  - `bwa_index`: `[rmeta, bwamem2/]`, containing `bwamem2/reference.*`, only for the ids in `bwa_references`
  - `assets`: `[rmeta, assembly.fasta, assembly.fasta.fai, features.gff3.gz|[], features.gff3.gz.tbi|[], contigs.json]` (the `[]` entries are for refs without a GFF)
  - `versions`: `path versions.yml`

- [ ] **Step 1: Write the test profile, stage runner and failing check**

`conf/test.config`. `resourceLimits` is repeated literally because base.config evaluates `params.max_*` before
profile params exist. This is the same reason nf-core test profiles set it directly. CLI and `-params-file`
values are visible, so for real runs the params are enough.
```groovy
params {
    input       = "${projectDir}/tests/fixtures/reads.csv"
    references  = "${projectDir}/tests/fixtures/references.csv"
    sample_name = 'fixture'
    zip         = true
    max_cpus    = 4
    max_memory  = '6.GB'
    max_time    = '2.h'
}
process {
    resourceLimits = [ cpus: 4, memory: 6.GB, time: 2.h ]
}
```

`tests/run_stage.sh`:
```bash
#!/usr/bin/env bash
# Run -profile test,docker with --save_intermediates under a preserved RUN.txt directory,
# then one output check in the utility image. Usage: tests/run_stage.sh SLUG CHECK.py [nextflow args]
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
slug=$1; check=$2; shift 2
RUN="$(qa_start_run "capstone stage: $slug" "$slug")"
cd "$RUN"
"${NEXTFLOW_BIN:-nextflow}" run "$REPO/main.nf" -profile test,docker --outdir "$RUN/results" \
    --save_intermediates true "$@" 2>&1 | tee "$RUN/nextflow.log"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/$check" "$RUN/results" | tee "$RUN/check.log"
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
```

`tests/integration/fixture_expectations.py`:
```python
"""Facts about tests/fixtures shared by the integration checks, plus a samtools-free BAM header reader."""
import gzip
from pathlib import Path


def bam_header(path: Path) -> str:
    """SAM header text of a BAM. BAM is BGZF (concatenated gzip members), so stdlib gzip reads it;
    the check scripts run in the Python-only utility image, which has no samtools."""
    with gzip.open(path, "rb") as handle:
        if handle.read(4) != b"BAM\1":
            raise AssertionError(f"{path} is not a BAM file")
        length = int.from_bytes(handle.read(4), "little")
        return handle.read(length).decode("utf-8").rstrip("\0")

REPO = Path(__file__).resolve().parents[2]
FIXTURES = REPO / "tests" / "fixtures"
REFERENCES = {"refA": FIXTURES / "refA.fasta", "refB": FIXTURES / "refB" / "assembly.fasta",
              "refC": FIXTURES / "refC.fasta"}
ANNOTATED = {"refA", "refB"}          # refC has no GFF -> schema_version 2 bundle
NEEDS_BWA = {"refA", "refC"}          # refB only receives Nanopore reads
TRACKS = ["short-reads", "paired-lane-1-o-brien", "interleaved-reads", "long-reads-ont"]
REF_TRACKS = {"refA": TRACKS, "refB": ["long-reads-ont"], "refC": TRACKS[:3]}          # reads.csv
REDUCED_REF_TRACKS = {"refA": TRACKS[:3], "refB": ["long-reads-ont"], "refC": TRACKS[:3]}  # reads-reduced.csv
LABELS = {
    "short-reads": "Short reads",
    "paired-lane-1-o-brien": "Paired 'lane' $1 (O'Brien)",
    "interleaved-reads": "Interleaved reads",
    "long-reads-ont": "Long reads, ONT",
}
PLATFORMS = {"short-reads": "ILLUMINA", "paired-lane-1-o-brien": "ILLUMINA",
             "interleaved-reads": "ILLUMINA", "long-reads-ont": "ONT"}
READ_REPORTS = {"short-reads": {"records": 2}, "paired-lane-1-o-brien": {"records": 4, "pairs": 2},
                "interleaved-reads": {"records": 2, "pairs": 1}, "long-reads-ont": {"records": 2}}
ZERO_MAPPED = {"refA": set(), "refB": set(), "refC": {"interleaved-reads"}}
BWA_INDEX_FILES = ["reference.0123", "reference.amb", "reference.ann", "reference.bwt.2bit.64", "reference.pac"]
```

`tests/integration/check_references.py`:
```python
#!/usr/bin/env python3
"""Check PREPARE_REFERENCES intermediates (published with --save_intermediates)."""
import gzip
import json
import sys
from pathlib import Path

from fixture_expectations import ANNOTATED, BWA_INDEX_FILES, NEEDS_BWA, REFERENCES


def main(outdir):
    root = Path(outdir) / "intermediates" / "references"
    assert sorted(p.name for p in root.iterdir()) == sorted(REFERENCES), list(root.iterdir())
    for ref, source in REFERENCES.items():
        d = root / ref
        assert (d / "assembly.fasta").read_bytes() == source.read_bytes(), ref
        contigs = json.loads((d / "contigs.json").read_text())
        fai = [line.split("\t")[:2] for line in (d / "assembly.fasta.fai").read_text().splitlines()]
        assert [[name, str(length)] for name, length in contigs] == fai, ref
        assert (d / "bwamem2").is_dir() == (ref in NEEDS_BWA), f"{ref}: BWA index only when Illumina reads are assigned"
        if ref in NEEDS_BWA:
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
    print("check_references: OK")


if __name__ == "__main__":
    main(sys.argv[1])
```

- [ ] **Step 2: Run to verify failure**

Run: `bash tests/run_stage.sh references check_references.py`
Expected: FAIL in `check_references.py` with `FileNotFoundError: .../results/intermediates/references`
(nothing is wired yet).

- [ ] **Step 3: Write the four modules**

`modules/local/prepare_reference/main.nf`:
```groovy
// Single-quote a value for bash (embedded ' becomes '\''). A module-level function,
// because strict syntax cannot call a closure variable like a function.
def shellQuote(Object value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}

process PREPARE_REFERENCE {
    tag "${meta.id}"
    label 'process_single'
    container 'quickalign/utils:0.1.0'

    input:
    // Staged under input/ so a FASTA named assembly.fasta cannot collide with the output.
    // gff is [] (nothing staged) for a reference without annotation.
    tuple val(meta), path(fasta, stageAs: 'input/*'), path(gff, stageAs: 'input/*')

    output:
    tuple val(meta), path('assembly.fasta'),       emit: fasta
    tuple val(meta), path('features.sorted.gff3'), emit: gff, optional: true
    tuple val(meta), path('contigs.json'),         emit: contigs
    path 'versions.yml',                           emit: versions

    script:
    def gffArg = gff ? "--gff ${shellQuote(gff)}" : ''
    """
    qa_prepare_reference.py --fasta ${shellQuote(fasta)} ${gffArg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
```

`modules/local/samtools/faidx/main.nf`:
```groovy
process SAMTOOLS_FAIDX {
    tag "${meta.id}"
    label 'process_single'
    container 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${fasta}.fai"), emit: fai
    path 'versions.yml',                   emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    samtools faidx ${args} ${fasta}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}
```

`modules/local/tabix/bgziptabix/main.nf`:
```groovy
process TABIX_BGZIPTABIX {
    tag "${meta.id}"
    label 'process_single'
    container 'quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293'

    input:
    tuple val(meta), path(gff)

    output:
    tuple val(meta), path('features.gff3.gz'), path('features.gff3.gz.tbi'), emit: gz_tbi
    path 'versions.yml',                                                     emit: versions

    script:
    """
    bgzip -c ${gff} > features.gff3.gz
    tabix -f -p gff features.gff3.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bgzip: \$(bgzip --version | head -n1 | sed 's/^bgzip (htslib) //')
        tabix: \$(tabix --version | head -n1 | sed 's/^tabix (htslib) //')
    END_VERSIONS
    """
}
```

`modules/local/bwamem2/index/main.nf`:
```groovy
process BWAMEM2_INDEX {
    tag "${meta.id}"
    label 'process_high'
    // Single-tool BioContainer; BWAMEM2_MEM's mulled image carries the same bioconda build (bwa-mem2-2.3-he70b90d_0).
    container 'quay.io/biocontainers/bwa-mem2:2.3--he70b90d_0@sha256:374f4b910b4b04d32772fccd4cab1cdcd0758356856a960cfa8b1edebfd38c9f'

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path('bwamem2'), emit: index
    path 'versions.yml',              emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    mkdir bwamem2
    bwa-mem2 index ${args} -p bwamem2/reference ${fasta}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa-mem2: \$(bwa-mem2 version 2>/dev/null | tail -n1)
    END_VERSIONS
    """
}
```

- [ ] **Step 4: Write the subworkflow, wire it, route intermediates**

`subworkflows/local/prepare_references.nf`:
```groovy
/*
 * Validate and index every reference once. Annotation is prepared only for
 * references with a GFF (meta.has_gff); BWA-MEM2 indexing only for the references
 * in bwa_references (those that receive Illumina read groups). Both are decided
 * before launch. rmeta holds only facts about the reference itself, so assignment
 * changes leave these tasks cached.
 */
include { PREPARE_REFERENCE } from '../../modules/local/prepare_reference/main'
include { SAMTOOLS_FAIDX    } from '../../modules/local/samtools/faidx/main'
include { TABIX_BGZIPTABIX  } from '../../modules/local/tabix/bgziptabix/main'
include { BWAMEM2_INDEX     } from '../../modules/local/bwamem2/index/main'

workflow PREPARE_REFERENCES {
    take:
    ch_references   // [rmeta{id, fasta_name, gff_name, has_gff}, fasta, gff | []]
    bwa_references  // List<String>: reference ids that need a BWA-MEM2 index

    main:
    PREPARE_REFERENCE(ch_references)
    SAMTOOLS_FAIDX(PREPARE_REFERENCE.out.fasta)
    TABIX_BGZIPTABIX(PREPARE_REFERENCE.out.gff)
    BWAMEM2_INDEX(PREPARE_REFERENCE.out.fasta.filter { meta, _fasta -> meta.id in bwa_references })

    // Every reference gets exactly one annotation entry: real files, or [] placeholders.
    ch_annotation = TABIX_BGZIPTABIX.out.gz_tbi.mix(
        PREPARE_REFERENCE.out.fasta
            .filter { meta, _fasta -> !meta.has_gff }
            .map { meta, _fasta -> [meta, [], []] }
    )

    ch_assets = PREPARE_REFERENCE.out.fasta
        .join(SAMTOOLS_FAIDX.out.fai)
        .join(ch_annotation)
        .join(PREPARE_REFERENCE.out.contigs)

    ch_versions = PREPARE_REFERENCE.out.versions
        .mix(SAMTOOLS_FAIDX.out.versions, TABIX_BGZIPTABIX.out.versions, BWAMEM2_INDEX.out.versions)

    emit:
    fasta     = PREPARE_REFERENCE.out.fasta   // [rmeta, assembly.fasta]
    bwa_index = BWAMEM2_INDEX.out.index       // [rmeta, bwamem2/]
    assets    = ch_assets                     // [rmeta, fasta, fai, gff.gz|[], tbi|[], contigs.json]
    versions  = ch_versions
}
```

Replace `workflows/quickalign.nf` with:
```groovy
/*
 * QUICKALIGN — plan the run eagerly from the samplesheets, then prepare
 * references, align each read group to its assigned references, and build one
 * bundle per reference.
 */
include { planRun; checkOutdir } from '../subworkflows/local/utils_quickalign'
include { PREPARE_REFERENCES } from '../subworkflows/local/prepare_references'

workflow QUICKALIGN {
    main:
    def plan = planRun()
    checkOutdir(plan.bundles.collect { bmeta -> bmeta.prefix })

    PREPARE_REFERENCES(
        channel.fromList(plan.references),
        plan.bundles.findAll { bmeta -> bmeta.needs_bwa }.collect { bmeta -> bmeta.id }
    )
}
```

Replace `conf/modules.config` with:
```groovy
/*
 * All publishDir routing and per-process ext settings. Nothing is published
 * unless routed here. Intermediates are published only with --save_intermediates.
 */
process {
    publishDir = [ enabled: false ]

    withName: 'PREPARE_REFERENCE|SAMTOOLS_FAIDX|TABIX_BGZIPTABIX|BWAMEM2_INDEX' {
        publishDir = [
            path: { "${params.outdir}/intermediates/references/${meta.id}" },
            mode: params.publish_dir_mode,
            enabled: params.save_intermediates.toString() == 'true',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
}
```

- [ ] **Step 5: Run to verify pass**

Run: `bash tests/lint.sh && bash tests/run_stage.sh references check_references.py`
Expected: `check_references: OK` and `Artifacts: ...`. This also shows three things:

- `refB/assembly.fasta` did not collide with the prepared `assembly.fasta` (Review Focus 5).
- refC, with no GFF, produced no annotation files.
- refB, which receives Nanopore reads only, got no BWA index.

- [ ] **Step 6: Commit**

```bash
git add modules subworkflows/local/prepare_references.nf workflows conf tests/run_stage.sh tests/integration
git commit -m "feat: reference preparation subworkflow (Claude Opus 5.5)"
```

---

### Task 6: Read checks, aligners, flagstat and the ALIGN_READS subworkflow

**Files:**
- Create: `modules/local/check_reads/main.nf`, `modules/local/bwamem2/mem/main.nf`, `modules/local/minimap2/align/main.nf`, `modules/local/samtools/flagstat/main.nf`
- Create: `subworkflows/local/align_reads.nf`, `tests/integration/check_alignments.py`
- Modify: `workflows/quickalign.nf`, `conf/modules.config`

**Interfaces:**
- Consumes:
  - `PREPARE_REFERENCES.out.fasta`: `[rmeta, fasta]`
  - `PREPARE_REFERENCES.out.bwa_index`: `[rmeta, bwamem2/]`
  - the read groups, `plan.groups`: `[gmeta, [reads]]`, and the routing, `plan.assignments`: `[track_id, ref id]`
- Produces: `ALIGN_READS(ch_read_groups, ch_assignments, ch_fasta, ch_bwa_index)`, which aligns each read group to **its assigned references only** and emits:
  - `tracks`: `[tmeta, <track>.bam, <track>.bam.bai, <track>.flagstat.txt]`. `tmeta` is gmeta plus `id: "<ref>.<track>"` and `reference: <ref id>`, and nothing assignment-wide, so an unchanged (read group, reference) pair stays cached
  - `versions`
- Produces: the `ext.args` (aligner) and `ext.args2` (`samtools sort`, default `-m ${params.sort_memory}`) hooks on both aligners

- [ ] **Step 1: Write the failing check**

`tests/integration/check_alignments.py`:
```python
#!/usr/bin/env python3
"""Check ALIGN_READS intermediates: BAM headers, read groups, counts, no host paths."""
import json
import sys
from pathlib import Path

from fixture_expectations import LABELS, PLATFORMS, READ_REPORTS, REF_TRACKS, REPO, ZERO_MAPPED, bam_header


def mapped_count(flagstat: Path) -> int:
    for line in flagstat.read_text().splitlines():
        count, _, rest = line.partition(" + ")
        if rest.split(" ", 1)[1].startswith("mapped ("):
            return int(count) + int(rest.split(" ", 1)[0])
    raise AssertionError(f"no mapped line in {flagstat}")


def main(outdir):
    out = Path(outdir)
    run = out.parent
    for ref, tracks in REF_TRACKS.items():
        root = out / "intermediates" / "alignments" / ref
        bams = sorted(p.name[: -len(".bam")] for p in root.glob("*.bam"))
        assert bams == sorted(tracks), f"{ref}: only assigned read groups may be aligned: {bams}"
        for tid in tracks:
            bam = root / f"{tid}.bam"
            assert bam.is_file() and (root / f"{tid}.bam.bai").is_file(), bam
            header = bam_header(bam)
            lines = header.splitlines()
            hd = next(line for line in lines if line.startswith("@HD"))
            assert "SO:coordinate" in hd.split("\t"), (ref, tid, hd)
            rg = [line for line in lines if line.startswith("@RG")]
            assert rg == [f"@RG\tID:{tid}\tSM:{LABELS[tid]}\tPL:{PLATFORMS[tid]}"], (ref, tid, rg)
            for leak in (str(REPO), str(run), "/home/"):
                assert leak not in header, (ref, tid, leak)
            mapped = mapped_count(root / f"{tid}.flagstat.txt")
            assert (mapped == 0) == (tid in ZERO_MAPPED[ref]), (ref, tid, mapped)
    checks = out / "intermediates" / "read_checks"
    for tid, expected in READ_REPORTS.items():
        assert json.loads((checks / f"{tid}.reads.json").read_text()) == expected, tid
    print("check_alignments: OK")


if __name__ == "__main__":
    main(sys.argv[1])
```

- [ ] **Step 2: Run to verify failure**

Run: `bash tests/run_stage.sh alignments check_alignments.py`
Expected: FAIL with `AssertionError: refA: only assigned read groups may be aligned: []`.

- [ ] **Step 3: Write the modules**

`modules/local/check_reads/main.nf`:
```groovy
// Single-quote a value for bash (embedded ' becomes '\''). A module-level function,
// because strict syntax cannot call a closure variable like a function.
def shellQuote(Object value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}

process CHECK_READS {
    tag "${meta.id}"
    label 'process_single'
    container 'quickalign/utils:0.1.0'

    input:
    // input1/, input2/ keep same-basename mates apart.
    tuple val(meta), path(reads, stageAs: 'input?/*')

    output:
    tuple val(meta), path("${meta.track_id}.reads.json"), emit: report
    path 'versions.yml',                                  emit: versions

    script:
    def files = reads instanceof List ? reads : [reads]
    def read2 = files.size() > 1 ? "--read2 ${shellQuote(files[1])}" : ''
    """
    qa_check_reads.py --layout ${meta.layout} --name ${meta.track_id} \\
        --read1 ${shellQuote(files[0])} ${read2} --out ${meta.track_id}.reads.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
```

`modules/local/bwamem2/mem/main.nf`:
```groovy
// Single-quote a value for bash (embedded ' becomes '\''). A module-level function,
// because strict syntax cannot call a closure variable like a function.
def shellQuote(Object value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}

process BWAMEM2_MEM {
    tag "${meta.id}"
    label 'process_high'
    // Mulled BioContainer (bwa-mem2 2.3 + samtools 1.22.1): the aligner's SAM stream is piped into samtools sort.
    container 'quay.io/biocontainers/mulled-v2-e5d375990341c5aef3c9aff74f96f66f65375ef6:8f3ad900103a4eb7fde71bb8b4841b1f18683f3f-0@sha256:745d77cb2b44de57e403357b1eb96e9c845a43c3ec9e83ed2a8c62a21bd2a8c5'

    input:
    tuple val(meta), path(reads, stageAs: 'input?/*'), path(index, stageAs: 'bwamem2')

    output:
    tuple val(meta), path("${meta.track_id}.bam"), path("${meta.track_id}.bam.bai"), emit: bam
    path 'versions.yml',                                                             emit: versions

    script:
    def args  = task.ext.args  ?: ''
    def args2 = task.ext.args2 ?: ''
    // Same split as quickalign 0.1.0 allocate_threads(): sort main thread + workers + aligner.
    def total = task.cpus as int
    def sortThreads = total <= 2 ? 0 : Math.max(1, total.intdiv(3))
    def alignThreads = total <= 2 ? 1 : Math.max(1, total - 1 - sortThreads)
    def sample = meta.label.collect { ch -> def code = ch.charAt(0) as int; (ch == '\\' || code < 32 || code == 127) ? ' ' : ch }.join('')
    def rg = "@RG\\tID:${meta.track_id}\\tSM:${sample}\\tPL:ILLUMINA"
    def interleaved = meta.layout == 'interleaved' ? '-p' : ''
    def readArgs = (reads instanceof List ? reads : [reads]).collect { read -> shellQuote(read) }.join(' ')
    def bam = "${meta.track_id}.bam"
    """
    set -euo pipefail
    bwa-mem2 mem -t ${alignThreads} -R ${shellQuote(rg)} ${interleaved} ${args} bwamem2/reference ${readArgs} \\
        | samtools sort -@ ${sortThreads} ${args2} -T sort_tmp -o ${bam} -
    samtools index -b ${bam} ${bam}.bai
    samtools quickcheck -v ${bam}
    samtools view -H ${bam} > header.sam
    awk -F'\\t' '\$1 == "@HD" { for (i = 2; i <= NF; i++) if (\$i == "SO:coordinate") ok = 1 } END { exit !ok }' header.sam \\
        || { echo "quickalign: ${bam} is not coordinate sorted" >&2; exit 1; }
    awk -F'\\t' '\$1 == "@RG" && \$2 == "ID:${meta.track_id}" { ok = 1 } END { exit !ok }' header.sam \\
        || { echo "quickalign: ${bam} lacks its @RG ID:${meta.track_id} header" >&2; exit 1; }

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa-mem2: \$(bwa-mem2 version 2>/dev/null | tail -n1)
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}
```

`modules/local/minimap2/align/main.nf`:
```groovy
// Single-quote a value for bash (embedded ' becomes '\''). A module-level function,
// because strict syntax cannot call a closure variable like a function.
def shellQuote(Object value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}

process MINIMAP2_ALIGN {
    tag "${meta.id}"
    label 'process_high'
    // Mulled BioContainer (minimap2 2.31 + samtools 1.23.1), the cc_gcev MINIMAP2_ALIGN_READS pattern:
    // the aligner's SAM stream is piped into samtools sort. No 2.31 + 1.22.1 mulled build exists (2026-09-24).
    container 'quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:b411340b52d82a9c276d87c7a3dcffc880be762f-0@sha256:966a1318a02cc3cda1785ccf62a4db2390e88dd48f303befa6c4a0a89a241a49'

    input:
    tuple val(meta), path(reads, stageAs: 'input?/*'), path(fasta, stageAs: 'reference/*')

    output:
    tuple val(meta), path("${meta.track_id}.bam"), path("${meta.track_id}.bam.bai"), emit: bam
    path 'versions.yml',                                                             emit: versions

    script:
    def args  = task.ext.args  ?: ''
    def args2 = task.ext.args2 ?: ''
    def total = task.cpus as int
    def sortThreads = total <= 2 ? 0 : Math.max(1, total.intdiv(3))
    def alignThreads = total <= 2 ? 1 : Math.max(1, total - 1 - sortThreads)
    def sample = meta.label.collect { ch -> def code = ch.charAt(0) as int; (ch == '\\' || code < 32 || code == 127) ? ' ' : ch }.join('')
    def rg = "@RG\\tID:${meta.track_id}\\tSM:${sample}\\tPL:ONT"
    def readArgs = (reads instanceof List ? reads : [reads]).collect { read -> shellQuote(read) }.join(' ')
    def bam = "${meta.track_id}.bam"
    """
    set -euo pipefail
    minimap2 -ax map-ont -t ${alignThreads} -R ${shellQuote(rg)} ${args} ${shellQuote(fasta)} ${readArgs} \\
        | samtools sort -@ ${sortThreads} ${args2} -T sort_tmp -o ${bam} -
    samtools index -b ${bam} ${bam}.bai
    samtools quickcheck -v ${bam}
    samtools view -H ${bam} > header.sam
    awk -F'\\t' '\$1 == "@HD" { for (i = 2; i <= NF; i++) if (\$i == "SO:coordinate") ok = 1 } END { exit !ok }' header.sam \\
        || { echo "quickalign: ${bam} is not coordinate sorted" >&2; exit 1; }
    awk -F'\\t' '\$1 == "@RG" && \$2 == "ID:${meta.track_id}" { ok = 1 } END { exit !ok }' header.sam \\
        || { echo "quickalign: ${bam} lacks its @RG ID:${meta.track_id} header" >&2; exit 1; }

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version 2>&1)
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}
```

`modules/local/samtools/flagstat/main.nf`:
```groovy
process SAMTOOLS_FLAGSTAT {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.track_id}.flagstat.txt"), emit: flagstat
    path 'versions.yml',                                    emit: versions

    script:
    """
    samtools flagstat -@ ${Math.max(0, (task.cpus as int) - 1)} ${bam} > ${meta.track_id}.flagstat.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}
```

- [ ] **Step 4: Write the subworkflow and wire it**

`subworkflows/local/align_reads.nf`:
```groovy
/*
 * Check each read group once, then align it to each reference that
 * ch_assignments pairs it with (the samplesheet's explicit assignment).
 * Illumina -> BWA-MEM2, Nanopore -> minimap2 map-ont; both coordinate-sort and index.
 * tmeta is gmeta plus the reference id only, so adding or removing another
 * assignment leaves every existing alignment cached.
 */
include { CHECK_READS       } from '../../modules/local/check_reads/main'
include { BWAMEM2_MEM       } from '../../modules/local/bwamem2/mem/main'
include { MINIMAP2_ALIGN    } from '../../modules/local/minimap2/align/main'
include { SAMTOOLS_FLAGSTAT } from '../../modules/local/samtools/flagstat/main'

workflow ALIGN_READS {
    take:
    ch_read_groups  // [gmeta{id, track_id, label, technology, layout, read_names}, [reads]]
    ch_assignments  // [track_id, reference id]
    ch_fasta        // [rmeta, assembly.fasta]
    ch_bwa_index    // [rmeta, bwamem2/]  (only references that receive Illumina reads)

    main:
    CHECK_READS(ch_read_groups)
    ch_checked = ch_read_groups
        .join(CHECK_READS.out.report)
        .map { gmeta, reads, _report -> [gmeta.track_id, gmeta, reads] }

    // One element per (read group, assigned reference).
    ch_pairs = ch_assignments
        .combine(ch_checked, by: 0)
        .map { _trackId, refId, gmeta, reads -> [refId, gmeta, reads] }
        .combine(ch_fasta.map { rmeta, fasta -> [rmeta.id, fasta] }, by: 0)
        .map { refId, gmeta, reads, fasta ->
            [gmeta + [id: "${refId}.${gmeta.track_id}".toString(), reference: refId], reads, fasta]
        }
        .branch { tmeta, _reads, _fasta ->
            illumina: tmeta.technology == 'illumina'
            nanopore: true
        }

    ch_bwa_input = ch_pairs.illumina
        .map { tmeta, reads, _fasta -> [tmeta.reference, tmeta, reads] }
        .combine(ch_bwa_index.map { rmeta, index -> [rmeta.id, index] }, by: 0)
        .map { _refId, tmeta, reads, index -> [tmeta, reads, index] }
    BWAMEM2_MEM(ch_bwa_input)
    MINIMAP2_ALIGN(ch_pairs.nanopore)

    ch_bam = BWAMEM2_MEM.out.bam.mix(MINIMAP2_ALIGN.out.bam)
    SAMTOOLS_FLAGSTAT(ch_bam)

    ch_versions = CHECK_READS.out.versions
        .mix(BWAMEM2_MEM.out.versions, MINIMAP2_ALIGN.out.versions, SAMTOOLS_FLAGSTAT.out.versions)

    emit:
    tracks   = ch_bam.join(SAMTOOLS_FLAGSTAT.out.flagstat)   // [tmeta, bam, bai, flagstat]
    versions = ch_versions
}
```

In `workflows/quickalign.nf`, add the include and the call after `PREPARE_REFERENCES(...)`:
```groovy
include { ALIGN_READS        } from '../subworkflows/local/align_reads'
```
```groovy
    ALIGN_READS(
        channel.fromList(plan.groups),
        channel.fromList(plan.assignments),
        PREPARE_REFERENCES.out.fasta,
        PREPARE_REFERENCES.out.bwa_index
    )
```

Append inside `process { }` in `conf/modules.config`:
```groovy
    withName: 'BWAMEM2_MEM|MINIMAP2_ALIGN' {
        ext.args  = { '' }
        ext.args2 = { "-m ${params.sort_memory}" }
    }
    withName: 'BWAMEM2_MEM|MINIMAP2_ALIGN|SAMTOOLS_FLAGSTAT' {
        publishDir = [
            path: { "${params.outdir}/intermediates/alignments/${meta.reference}" },
            mode: params.publish_dir_mode,
            enabled: params.save_intermediates.toString() == 'true',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: 'CHECK_READS' {
        publishDir = [
            path: { "${params.outdir}/intermediates/read_checks" },
            mode: params.publish_dir_mode,
            enabled: params.save_intermediates.toString() == 'true',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
```

- [ ] **Step 5: Run to verify pass**

Run: `bash tests/lint.sh && bash tests/run_stage.sh alignments check_alignments.py`
Expected: `check_alignments: OK`. This shows:

- The labels with `'`/`$`, the file `short read's (lane 1).fastq` and the same-basename mates all flowed through (Review Focus 3 and 5).
- Each reference holds exactly its assigned read groups: refA 4, refB 1, refC 3.
- Each read group was checked once: four `*.reads.json` reports, not eight.

- [ ] **Step 6: Commit**

```bash
git add modules subworkflows/local/align_reads.nf workflows conf tests/integration/check_alignments.py
git commit -m "feat: read checks and per-assignment alignment subworkflow (Claude Opus 5.5)"
```

---

### Task 7: Bundle library, builder CLI, versions helper and resolver assets

**Files:**
- Create: `bin/qa_bundle.py` (ported library), `bin/qa_bundle_config.py`, `bin/qa_build_bundle.py`, `bin/qa_versions.py` (`chmod +x` the CLIs)
- Create: `assets/jbrowse/resolve-local.sh`, `assets/jbrowse/resolve-local.ps1`, `assets/jbrowse/resolve-local.cmd` (extracted verbatim)
- Test: `tests/unit/test_build_bundle.py`, `tests/unit/test_versions.py`

**Interfaces:**
- Consumes: `qa_common` (Task 2)
- Produces (`qa_bundle`): these have the same names and behaviour as `d9cea0f` `bundle.py` (the PORTED block, verbatim):
  - constants: `SCHEMA_VERSION` (= 1), `ANNOTATION_TRACK_ID`, `TEXT_ATTRIBUTES`, `LOCAL_ROOT_TOKEN`, `REQUIRED_FILES`
  - functions: `_json_bytes`, `_write_json`, `_localize_config`, `_write_readmes`, `_validate_config_contract`

  The old `validate_bundle` is ported verbatim but renamed `_validate_bundle_v1`. The module then adds:
  - `UNANNOTATED_SCHEMA_VERSION = 2`
  - `BundleTrack` (a dataclass)
  - `parse_flagstat(text) -> (mapped, total)`
  - `make_config(contigs, annotation_display: str | None, tracks) -> dict`
  - `make_manifest(root, *, sample_name, reference_id, reference_display, annotation_display: str | None, contigs, tracks, tool_versions, run) -> dict`. It uses schema 1 when `annotation_display` is set, and schema 2 with `"annotation": null` otherwise.
  - `write_readmes(root, sample, *, annotated: bool) -> None`
  - `validate_bundle(path) -> dict`, which dispatches on `schema_version`: 1 goes to `_validate_bundle_v1`, 2 to `_validate_bundle_v2`
  - `check_inputs(inputs) -> None`
  - `load_contigs(path) -> dict[str, int]`
  - `config_from_inputs(inputs, contigs) -> dict`: the portable config, without text search
- Bundle **inputs JSON**, shared by both CLIs: `{prefix, reference:{id, display_name, order}, annotation:{display_name} | null, tracks:[{track_id,label,technology,layout,read_names,order}], run:{...}}`
- Produces (`qa_bundle_config`): CLI `qa_bundle_config.py --inputs JSON --contigs contigs.json --out config.json` (run by `JBROWSE_CONFIG`)
- Produces (`qa_build_bundle`): no external tools; the text index comes from `JBROWSE_TEXT_INDEX`.
  - `build(inputs: dict, staged: Path, outdir: Path) -> dict` (the counts document)
  - CLI `qa_build_bundle.py --inputs JSON --staged DIR --outdir <prefix>.jbrowse --counts <prefix>.counts.json`
  - `staged` layout:
    - `reference/assembly.fasta{,.fai}`
    - `config.json`: from `JBROWSE_CONFIG`, **indexed** by `JBROWSE_TEXT_INDEX` when annotated
    - `trix/assembly.{ix,ixx}` + `trix/assembly_meta.json` (annotated only)
    - `annotation/features.gff3.gz{,.tbi}` (annotated only)
    - `alignments/<track>.{bam,bam.bai,flagstat.txt}`
    - `contigs.json`
    - `upstream_versions.yml`, which includes `JBROWSE_TEXT_INDEX`'s `jbrowse:` version
    - `jbrowse_assets/resolve-local.*`
- Produces (`qa_versions`):
  - `parse_versions(text) -> dict[str, dict[str, str]]`
  - `tool_versions(merged) -> dict[str, str]`
  - `render(merged) -> str`
  - CLI `qa_versions.py --out FILE --workflow-version V --nextflow-version V INPUT...`

- [ ] **Step 1: Extract the resolvers verbatim from `d9cea0f`**

```bash
cd ~/qbk-code/quickalign
SCRATCH="$(source tests/lib/common.sh; qa_start_run 'probe: extract d9cea0f bundle.py for porting' port-bundle)"
git -C ~/qbk-code/jt-dockerfiles show d9cea0f:CLI_tools/quickalign/src/quickalign/bundle.py > "$SCRATCH/old_bundle.py"
mkdir -p assets/jbrowse
python3 - "$SCRATCH/old_bundle.py" <<'EOF'
import ast, sys
from pathlib import Path
tree = ast.parse(Path(sys.argv[1]).read_text())
values = {node.targets[0].id: ast.literal_eval(node.value) for node in tree.body
          if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", "") in
          {"_SH_RESOLVER", "_PS1_RESOLVER", "_CMD_RESOLVER"}}
out = Path("assets/jbrowse")
# Old code: write_text(newline="\n") for sh/ps1, write_text(newline="\r\n") for cmd.
out.joinpath("resolve-local.sh").write_bytes(values["_SH_RESOLVER"].encode())
out.joinpath("resolve-local.ps1").write_bytes(values["_PS1_RESOLVER"].encode())
out.joinpath("resolve-local.cmd").write_bytes(values["_CMD_RESOLVER"].replace("\n", "\r\n").encode())
EOF
chmod 755 assets/jbrowse/resolve-local.sh
echo "$SCRATCH"
```
Expected: three files. `file assets/jbrowse/resolve-local.cmd` reports `CRLF line terminators`.

- [ ] **Step 2: Write the failing tests**

`tests/unit/test_versions.py`:
```python
import qa_versions

TEXT = '''"QUICKALIGN:ALIGN_READS:BWAMEM2_MEM":
    bwa-mem2: 2.2.1
    samtools: 1.22.1

"QUICKALIGN:PREPARE_REFERENCES:TABIX_BGZIPTABIX":
    bgzip: 1.22.1
    tabix: 1.22.1
"QUICKALIGN:ALIGN_READS:BWAMEM2_MEM":
    bwa-mem2: 2.2.1
    samtools: 1.22.1
'''


def test_parse_merges_repeated_process_blocks():
    merged = qa_versions.parse_versions(TEXT)
    assert merged == {
        "QUICKALIGN:ALIGN_READS:BWAMEM2_MEM": {"bwa-mem2": "2.2.1", "samtools": "1.22.1"},
        "QUICKALIGN:PREPARE_REFERENCES:TABIX_BGZIPTABIX": {"bgzip": "1.22.1", "tabix": "1.22.1"},
    }


def test_tool_versions_flatten_and_report_conflicts():
    merged = qa_versions.parse_versions(TEXT + '"X":\n    samtools: 1.20\n')
    tools = qa_versions.tool_versions(merged)
    assert tools["bwa-mem2"] == "2.2.1"
    assert tools["samtools"] == "1.20, 1.22.1"


def test_render_is_deterministic_and_reparseable():
    merged = qa_versions.parse_versions(TEXT)
    text = qa_versions.render(merged)
    assert qa_versions.parse_versions(text) == merged
    assert text.index("BWAMEM2_MEM") < text.index("TABIX_BGZIPTABIX")
```

`tests/unit/test_build_bundle.py` (pure Python, like everything in the utility image). The real `jbrowse text-index`
runs only in `JBROWSE_TEXT_INDEX`, which the capstone (Task 8) and parity gate (Task 10) exercise. Here its output
is simulated with `fake_text_index`, the same shape as d9cea0f's `FakeRunner`. The simulation's premise, that
text-index only adds `aggregateTextSearchAdapters`, was verified against the real jbrowse2 4.3.0 container on
2026-09-24:
```python
import json
import shutil
import stat
import subprocess
from pathlib import Path

import pytest

import qa_build_bundle
from qa_bundle import ANNOTATION_TRACK_ID, _localize_config, config_from_inputs, validate_bundle
from qa_common import RESERVED_TRACK_IDS, ValidationError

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
INPUTS = {
    "prefix": "sample_refA",
    "reference": {"id": "refA", "display_name": "ref original.fa", "order": 0},
    "annotation": {"display_name": "genes original.gff3"},
    "tracks": TRACKS,
    "run": {"engine": "nextflow", "pipeline_version": "0.2.0", "nextflow_version": "26.04.6",
            "sort_memory_per_worker": "256M"},
}
UNANNOTATED = {**INPUTS, "prefix": "sample_refC", "annotation": None}
TRIX_ADAPTER = {
    "type": "TrixTextSearchAdapter", "textSearchAdapterId": "assembly-index",
    "ixFilePath": {"locationType": "UriLocation", "uri": "trix/assembly.ix"},
    "ixxFilePath": {"locationType": "UriLocation", "uri": "trix/assembly.ixx"},
    "metaFilePath": {"locationType": "UriLocation", "uri": "trix/assembly_meta.json"},
    "assemblyNames": ["assembly"],
}


def fake_text_index(config: dict) -> tuple[dict, dict[str, str]]:
    """Stand-in for JBROWSE_TEXT_INDEX: the indexed config plus the trix/ files it writes."""
    indexed = {**config, "aggregateTextSearchAdapters": [TRIX_ADAPTER]}
    return indexed, {"trix/assembly.ix": "index\n", "trix/assembly.ixx": "offset\n", "trix/assembly_meta.json": "{}\n"}


def stage(tmp_path: Path, inputs=INPUTS, symlinks=False) -> Path:
    """Lay out exactly what JBROWSE_BUNDLE stages under inputs/."""
    real = tmp_path / "real"
    staged = tmp_path / "inputs"
    annotated = inputs["annotation"] is not None
    config = config_from_inputs(inputs, CONTIGS)
    versions = '"Q:BWAMEM2_MEM":\n    bwa-mem2: 2.2.1\n    samtools: 1.22.1\n'
    files = {
        "reference/assembly.fasta": ">ctg\nACGT\n",
        "reference/assembly.fasta.fai": "ctg\t4\t5\t4\t5\n",
        "contigs.json": json.dumps([[name, length] for name, length in CONTIGS.items()]),
    }
    if annotated:
        files["annotation/features.gff3.gz"] = "gff"
        files["annotation/features.gff3.gz.tbi"] = "tbi"
        config, trix = fake_text_index(config)
        files.update(trix)
        versions += '"Q:JBROWSE_TEXT_INDEX":\n    jbrowse: 4.3.0\n'
    files["config.json"] = json.dumps(config)
    files["upstream_versions.yml"] = versions
    for track in inputs["tracks"]:
        for suffix, text in ((".bam", "bam"), (".bam.bai", "bai"), (".flagstat.txt", FLAGSTAT)):
            files[f"alignments/{track['track_id']}{suffix}"] = text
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


def test_config_cli_writes_the_expected_portable_config(tmp_path):
    (tmp_path / "inputs.json").write_text(json.dumps(INPUTS))
    (tmp_path / "contigs.json").write_text(json.dumps([["ctg", 4]]))
    subprocess.run(["python3", str(BIN / "qa_bundle_config.py"), "--inputs", "inputs.json",
                    "--contigs", "contigs.json", "--out", "config.json"], cwd=tmp_path, check=True)
    config = json.loads((tmp_path / "config.json").read_text())
    assert config == config_from_inputs(INPUTS, CONTIGS)
    assert [t["trackId"] for t in config["tracks"]] == ["annotation", "reads-one", "long-reads-ont"]
    assert "aggregateTextSearchAdapters" not in config  # added later by JBROWSE_TEXT_INDEX


def test_builds_valid_bundle_in_samplesheet_order(tmp_path):
    out, counts = build(tmp_path)
    manifest = validate_bundle(out)
    config = json.loads((out / "config.json").read_text())
    assert [t["trackId"] for t in config["tracks"]] == ["annotation", "reads-one", "long-reads-ont"]
    assert config["tracks"][0]["name"] == "genes original.gff3"
    assert config["tracks"][1]["name"] == "reads one (paired)"
    assert config["tracks"][1]["metadata"]["read2"] == "R 2.fastq.gz"
    assert config["tracks"][2]["category"] == ["Alignments", "Nanopore"]
    assert config["aggregateTextSearchAdapters"] == [TRIX_ADAPTER]
    assert config["defaultSession"]["views"][0]["init"] == {
        "assembly": "assembly", "loc": "ctg:1..4",
        "tracks": ["assembly-ReferenceSequenceTrack", "annotation", "reads-one"]}
    assert _localize_config(config) == json.loads((out / "local.template.jbrowse").read_text())
    assert manifest["schema_version"] == 1
    assert manifest["sample_name"] == "sample_refA"
    assert manifest["reference"]["id"] == "refA"
    assert manifest["reference"]["display_name"] == "ref original.fa"
    assert manifest["warnings"] == []
    assert manifest["read_groups"][0]["counts"] == {"mapped": 3, "total": 4}
    assert manifest["read_groups"][0]["input_display_names"] == ["R 1.fastq.gz", "R 2.fastq.gz"]
    assert manifest["read_groups"][1]["preset"] == "minimap2 map-ont"
    assert manifest["tool_versions"]["jbrowse"] == "4.3.0"
    assert manifest["jbrowse"]["cli_version"] == "4.3.0"
    assert manifest["tool_versions"]["bwa-mem2"] == "2.2.1"
    assert manifest["application"] == {"name": "quickalign", "version": "0.2.0", "engine": "nextflow"}
    assert "the reference, annotation and first BAM" in (out / "README.txt").read_text()
    assert counts["read_groups"][1] == {"track_id": "long-reads-ont", "label": "Long reads, ONT",
                                        "technology": "nanopore", "layout": "single", "order": 1,
                                        "mapped": 3, "total": 4}
    assert counts["bundle"] == "sample_refA.jbrowse" and counts["reference_order"] == 0
    serialized = b"".join(p.read_bytes() for p in out.rglob("*") if p.is_file())
    assert str(tmp_path).encode() not in serialized


def test_unannotated_bundle_is_schema_2_without_annotation_or_trix(tmp_path):
    out, _ = build(tmp_path, UNANNOTATED)
    manifest = validate_bundle(out)
    assert manifest["schema_version"] == 2 and manifest["annotation"] is None
    assert manifest["jbrowse"]["cli_version"] == "not used"
    assert not (out / "annotation").exists() and not (out / "trix").exists()
    config = json.loads((out / "config.json").read_text())
    assert [t["trackId"] for t in config["tracks"]] == ["reads-one", "long-reads-ont"]
    assert "aggregateTextSearchAdapters" not in config
    assert config["defaultSession"]["views"][0]["init"]["tracks"] == ["assembly-ReferenceSequenceTrack", "reads-one"]
    readme = (out / "README.txt").read_text()
    assert "the reference and first BAM" in readme and "annotation" not in readme
    assert _localize_config(config) == json.loads((out / "local.template.jbrowse").read_text())


def test_staged_symlinks_become_regular_files(tmp_path):
    out, _ = build(tmp_path, symlinks=True)
    assert not any(p.is_symlink() for p in out.rglob("*"))
    validate_bundle(out)


def test_resolvers_are_byte_copies_and_shell_resolver_is_executable(tmp_path):
    out, _ = build(tmp_path)
    for name in RESOLVERS:
        assert (out / name).read_bytes() == (ASSETS / name).read_bytes()
    assert (out / "resolve-local.sh").stat().st_mode & stat.S_IXUSR
    assert b"\r\n" in (out / "resolve-local.cmd").read_bytes()


def test_shell_resolver_survives_relocation(tmp_path):
    out, _ = build(tmp_path)
    moved = tmp_path / "moved $'\"&[](); unicode-é" / "renamed sample.jbrowse"
    moved.parent.mkdir()
    out.rename(moved)
    stdout = subprocess.run(["/bin/bash", str(moved / "resolve-local.sh")], check=True,
                            capture_output=True, text=True).stdout
    local = json.loads(Path(stdout.strip().splitlines()[-1]).read_text())
    paths = []

    def visit(value):
        if isinstance(value, dict):
            if value.get("locationType") == "LocalPathLocation":
                paths.append(Path(value["localPath"]))
            for item in value.values():
                visit(item)
        elif isinstance(value, list):
            for item in value:
                visit(item)

    visit(local)
    assert paths and all(p.is_file() and p.is_relative_to(moved) for p in paths)
    assert validate_bundle(moved)["sample_name"] == "sample_refA"


def test_rejects_unsorted_tracks(tmp_path):
    staged = stage(tmp_path)
    shuffled = {**INPUTS, "tracks": list(reversed(TRACKS))}
    with pytest.raises(ValidationError, match="sorted by samplesheet order"):
        qa_build_bundle.build(shuffled, staged, tmp_path / "x.jbrowse")


def test_label_annotation_gets_a_distinct_track_id_and_validates(tmp_path):
    tracks = [{**TRACKS[0], "track_id": "annotation-2", "label": "Annotation", "order": 0},
              {**TRACKS[1], "track_id": "annotation-2-2", "label": "Annotation-2", "order": 1}]
    out, _ = build(tmp_path, {**INPUTS, "tracks": tracks})
    manifest = validate_bundle(out)
    config = json.loads((out / "config.json").read_text())
    assert [t["trackId"] for t in config["tracks"]] == ["annotation", "annotation-2", "annotation-2-2"]
    assert [g["label"] for g in manifest["read_groups"]] == ["Annotation", "Annotation-2"]


def test_reserved_ids_match_the_bundle_contract():
    # qa_common (Task 2) reserves the ID; qa_bundle (Task 7) owns the annotation track that needs it.
    assert RESERVED_TRACK_IDS == {ANNOTATION_TRACK_ID}


def test_rejects_reserved_annotation_track_id(tmp_path):
    staged = stage(tmp_path)
    reserved = {**INPUTS, "tracks": [{**TRACKS[0], "track_id": "annotation"}]}
    with pytest.raises(ValidationError, match="reserved for the annotation track"):
        qa_build_bundle.build(reserved, staged, tmp_path / "x.jbrowse")


def test_rejects_staged_bam_mismatch(tmp_path):
    staged = stage(tmp_path)
    (staged / "alignments" / "stray.bam").write_bytes(b"bam")
    with pytest.raises(ValidationError, match="do not match tracks"):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "x.jbrowse")


def test_rejects_existing_outdir(tmp_path):
    staged = stage(tmp_path)
    (tmp_path / "x.jbrowse").mkdir()
    with pytest.raises(ValidationError, match="already exists"):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "x.jbrowse")


def test_annotation_and_trix_must_agree_with_inputs(tmp_path):
    staged = stage(tmp_path / "a")                      # annotated staging, unannotated inputs
    with pytest.raises(ValidationError, match="annotation files were staged"):
        qa_build_bundle.build(UNANNOTATED, staged, tmp_path / "a.jbrowse")
    staged = stage(tmp_path / "b")
    shutil.rmtree(staged / "trix")                      # text index missing for an annotated bundle
    with pytest.raises(ValidationError, match="Trix index"):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "b.jbrowse")


def test_rejects_staged_config_that_does_not_match_inputs(tmp_path):
    staged = stage(tmp_path)
    config = json.loads((staged / "config.json").read_text())
    config["tracks"][1]["name"] = "tampered"
    (staged / "config.json").write_text(json.dumps(config))
    with pytest.raises(ValidationError, match="does not match these bundle inputs"):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "x.jbrowse")


def test_validator_detects_tampering(tmp_path):
    out, _ = build(tmp_path)
    (out / "annotation" / "features.gff3.gz").write_bytes(b"changed")
    with pytest.raises(ValidationError, match="(Size|SHA-256) mismatch"):
        validate_bundle(out)


def _rewrite_json(bundle: Path, name: str, value) -> None:
    """Replace a JSON file and refresh its manifest inventory record."""
    import hashlib
    payload = (json.dumps(value, indent=2, sort_keys=True) + "\n").encode()
    (bundle / name).write_bytes(payload)
    manifest = json.loads((bundle / "manifest.json").read_text())
    for record in manifest["files"]:
        if record["path"] == name:
            record.update(size=len(payload), sha256=hashlib.sha256(payload).hexdigest())
    (bundle / "manifest.json").write_text(json.dumps(manifest))


def test_schema_2_validator_rejects_annotation_remnants(tmp_path):
    out, _ = build(tmp_path, UNANNOTATED)
    config = json.loads((out / "config.json").read_text())
    config["tracks"].insert(0, {"type": "FeatureTrack", "trackId": "annotation", "adapter": {"type": "Gff3TabixAdapter"}})
    _rewrite_json(out, "config.json", config)
    with pytest.raises(ValidationError, match="only BAM tracks"):
        validate_bundle(out)
```

- [ ] **Step 3: Run to verify failure**

Run: `bash tests/unit/run_unit.sh tests/unit/test_versions.py tests/unit/test_build_bundle.py`
Expected: FAIL with `ModuleNotFoundError: No module named 'qa_versions'` (and `qa_build_bundle`).

- [ ] **Step 4: Implement `bin/qa_versions.py`**

```python
#!/usr/bin/env python3
"""Merge Nextflow versions.yml fragments; flatten them to tool -> version."""
from __future__ import annotations

import argparse
from pathlib import Path

from qa_common import run_cli


def parse_versions(text: str) -> dict[str, dict[str, str]]:
    merged: dict[str, dict[str, str]] = {}
    current: str | None = None
    for raw in text.splitlines():
        if not raw.strip():
            continue
        if not raw[0].isspace():
            current = raw.strip().rstrip(":").strip('"')
            merged.setdefault(current, {})
        elif current is not None:
            key, _, value = raw.strip().partition(":")
            merged[current][key.strip()] = value.strip().strip('"')
    return merged


def tool_versions(merged: dict[str, dict[str, str]]) -> dict[str, str]:
    seen: dict[str, set[str]] = {}
    for tools in merged.values():
        for tool, version in tools.items():
            seen.setdefault(tool, set()).add(version)
    return {tool: ", ".join(sorted(versions)) for tool, versions in sorted(seen.items())}


def render(merged: dict[str, dict[str, str]]) -> str:
    lines = []
    for process in sorted(merged):
        lines.append(f'"{process}":')
        lines.extend(f"    {tool}: {version}" for tool, version in sorted(merged[process].items()))
    return "\n".join(lines) + "\n"


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workflow-version", required=True)
    parser.add_argument("--nextflow-version", required=True)
    parser.add_argument("inputs", type=Path, nargs="+")
    args = parser.parse_args(argv)
    merged: dict[str, dict[str, str]] = {}
    for path in args.inputs:
        for process, tools in parse_versions(path.read_text(encoding="utf-8")).items():
            merged.setdefault(process, {}).update(tools)
    merged["Workflow"] = {"quickalign": args.workflow_version, "Nextflow": args.nextflow_version}
    args.out.write_text(render(merged), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
```

- [ ] **Step 5: Assemble `bin/qa_bundle.py` from new code plus verbatim `d9cea0f` ranges**

Write the header:
```bash
cat > bin/qa_bundle.py <<'EOF'
"""Build and validate relocatable JBrowse Desktop bundles.

Ported from jt-dockerfiles CLI_tools/quickalign/src/quickalign/bundle.py @ d9cea0f.
Everything between the PORTED markers is verbatim; do not edit it without
also changing the frozen bundle contract.
"""

from __future__ import annotations

import hashlib
import json
import re
import stat
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Any, Iterable
from urllib.parse import urlsplit

from qa_common import SAFE_TOKEN, ValidationError


@dataclass(frozen=True)
class InputWarning:
    """Shape kept for _write_readmes; the pipeline fails closed, so always empty."""
    group_id: str
    group_label: str
    input_name: str
    code: str
    message: str


# ---- PORTED (verbatim) ----
EOF
```

Append the verbatim ranges, using `$SCRATCH/old_bundle.py` from Step 1 (line numbers are for `d9cea0f`). In a new
shell, first re-create the file with the same `git show` command. The ranges are only valid for that exact blob:
```bash
OLD="$SCRATCH/old_bundle.py"
{
  sed -n '20,39p'   "$OLD"; printf '\n\n'   # SCHEMA_VERSION ... REQUIRED_FILES
  sed -n '41,51p'   "$OLD"; printf '\n'     # _json_bytes, _write_json, _location
  sed -n '149,164p' "$OLD"; printf '\n\n'   # _localize_config
  sed -n '229,294p' "$OLD"; printf '\n\n'   # _warnings_text, _write_readmes, _iter_inventory_files, _file_record, _sha256
  # _safe_relative ... validate_bundle; the one edit: validate_bundle -> _validate_bundle_v1 (schema 1 only)
  sed -n '428,669p' "$OLD" | sed 's/^def validate_bundle(/def _validate_bundle_v1(/'; printf '\n\n'
  printf '# ---- END PORTED ----\n'
} >> bin/qa_bundle.py
```

Append the new code:
```python


@dataclass(frozen=True)
class BundleTrack:
    track_id: str
    label: str
    technology: str
    layout: str
    read1: str
    read2: str | None
    mapped: int = 0
    total: int = 0


def parse_flagstat(text: str) -> tuple[int, int]:
    """Return (mapped, total) from samtools flagstat text (quickalign 0.1.0 rule)."""
    total = mapped = 0
    for line in text.splitlines():
        match = re.match(r"^(\d+) \+ (\d+) (.*)$", line)
        if not match:
            continue
        count = int(match.group(1)) + int(match.group(2))
        description = match.group(3)
        if description.startswith("in total "):
            total = count
        elif description.startswith("mapped ("):
            mapped = count
    return mapped, total


def make_config(contigs: dict[str, int], annotation_display: str | None,
                tracks: tuple[BundleTrack, ...]) -> dict[str, Any]:
    """Portable config.json; same structure as quickalign 0.1.0 _config() when annotated.

    Without an annotation (annotation_display is None) the annotation track is omitted
    and the default view shows the reference and the first BAM.
    """
    if not contigs:
        raise ValidationError("The reference has no contigs")
    assembly_name = "assembly"
    ref_track_id = "assembly-ReferenceSequenceTrack"
    jbrowse_tracks: list[dict[str, Any]] = []
    if annotation_display is not None:
        jbrowse_tracks.append({
            "type": "FeatureTrack",
            "trackId": ANNOTATION_TRACK_ID,
            "name": annotation_display,
            "assemblyNames": [assembly_name],
            "adapter": {
                "type": "Gff3TabixAdapter",
                "gffGzLocation": _location("annotation/features.gff3.gz"),
                "index": {"indexType": "TBI", "location": _location("annotation/features.gff3.gz.tbi")},
            },
        })
    for track in tracks:
        jbrowse_tracks.append({
            "type": "AlignmentsTrack",
            "trackId": track.track_id,
            "name": f"{track.label} ({track.layout})",
            "assemblyNames": [assembly_name],
            "category": ["Alignments", track.technology.title()],
            "metadata": {
                "technology": track.technology,
                "layout": track.layout,
                "read1": track.read1,
                "read2": track.read2,
                "readGroupId": track.track_id,
            },
            "adapter": {
                "type": "BamAdapter",
                "bamLocation": _location(f"alignments/{track.track_id}.bam"),
                "index": {"indexType": "BAI", "location": _location(f"alignments/{track.track_id}.bam.bai")},
            },
        })
    first_contig, first_length = next(iter(contigs.items()))
    visible = [ref_track_id] + ([ANNOTATION_TRACK_ID] if annotation_display is not None else [])
    if tracks:
        visible.append(tracks[0].track_id)
    return {
        "assemblies": [{
            "name": assembly_name,
            "sequence": {
                "type": "ReferenceSequenceTrack",
                "trackId": ref_track_id,
                "adapter": {
                    "type": "IndexedFastaAdapter",
                    "fastaLocation": _location("reference/assembly.fasta"),
                    "faiLocation": _location("reference/assembly.fasta.fai"),
                },
            },
        }],
        "configuration": {"disableAnalytics": True},
        "tracks": jbrowse_tracks,
        "defaultSession": {
            "name": "quickalign default",
            "views": [{
                "id": "linearGenomeView",
                "type": "LinearGenomeView",
                "init": {
                    "assembly": assembly_name,
                    "loc": f"{first_contig}:1..{min(first_length, 100_000)}",
                    "tracks": visible,
                },
            }],
        },
    }


def make_manifest(
    root: Path, *, sample_name: str, reference_id: str, reference_display: str, annotation_display: str | None,
    contigs: dict[str, int], tracks: tuple[BundleTrack, ...], tool_versions: dict[str, str], run: dict[str, Any],
) -> dict[str, Any]:
    """manifest.json with Nextflow run provenance: schema 1 when annotated, schema 2 (annotation null) otherwise."""
    annotated = annotation_display is not None
    return {
        "schema": "quickalign-bundle",
        "schema_version": SCHEMA_VERSION if annotated else UNANNOTATED_SCHEMA_VERSION,
        "application": {"name": "quickalign", "version": run.get("pipeline_version", "unknown"), "engine": "nextflow"},
        "sample_name": sample_name,
        "reference": {
            "id": reference_id,
            "display_name": reference_display,
            "files": ["reference/assembly.fasta", "reference/assembly.fasta.fai"],
            "contigs": [{"name": name, "length": length} for name, length in contigs.items()],
        },
        "annotation": {
            "display_name": annotation_display,
            "track_id": ANNOTATION_TRACK_ID,
            "files": ["annotation/features.gff3.gz", "annotation/features.gff3.gz.tbi"],
        } if annotated else None,
        "read_groups": [
            {
                "label": track.label,
                "technology": track.technology,
                "layout": track.layout,
                "track_id": track.track_id,
                "input_display_names": [track.read1, *([track.read2] if track.read2 else [])],
                "files": [
                    f"alignments/{track.track_id}.bam",
                    f"alignments/{track.track_id}.bam.bai",
                    f"alignments/{track.track_id}.flagstat.txt",
                ],
                "counts": {"mapped": track.mapped, "total": track.total},
                "preset": "bwa-mem2 mem" if track.technology == "illumina" else "minimap2 map-ont",
            }
            for track in tracks
        ],
        "warnings": [],
        "tool_versions": dict(sorted(tool_versions.items())),
        "run": dict(sorted(run.items())),
        "jbrowse": {
            "cli_version": tool_versions.get("jbrowse", "unknown" if annotated else "not used"),
            "compatibility": "JBrowse 2 Desktop",
            "annotation_track_id": ANNOTATION_TRACK_ID if annotated else None,
            "text_index_attributes": TEXT_ATTRIBUTES.split(",") if annotated else [],
        },
        "files": [_file_record(root, path) for path in _iter_inventory_files(root)],
    }


UNANNOTATED_SCHEMA_VERSION = 2
REQUIRED_FILES_UNANNOTATED = tuple(name for name in REQUIRED_FILES if not name.startswith("annotation/"))


def write_readmes(root: Path, sample: str, *, annotated: bool) -> None:
    """The d9cea0f README verbatim when annotated; one sentence adjusted when not."""
    _write_readmes(root, sample, ())
    if annotated:
        return
    for name in ("README.txt", "README.html"):
        path = root / name
        text = path.read_text(encoding="utf-8")
        adjusted = text.replace("the reference, annotation and first BAM", "the reference and first BAM")
        if adjusted == text:
            raise ValidationError("README template changed; update write_readmes")
        path.write_text(adjusted, encoding="utf-8", newline="\n")


def validate_bundle(path: Path) -> dict[str, Any]:
    """Dispatch on schema_version: 1 = annotated (verbatim d9cea0f contract), 2 = unannotated."""
    root = Path(path)
    if not root.is_dir() or root.is_symlink():
        raise ValidationError("Bundle path must be a non-symlink directory")
    manifest = _read_json(
        _contained_regular_file(root.resolve(strict=True), PurePosixPath("manifest.json"), context="manifest"),
        label="manifest.json", maximum=MAX_MANIFEST_BYTES,
    )
    if isinstance(manifest, dict) and manifest.get("schema_version") == UNANNOTATED_SCHEMA_VERSION:
        return _validate_bundle_v2(root.resolve(strict=True), manifest)
    return _validate_bundle_v1(root)


def _validate_bundle_v2(root: Path, manifest: dict[str, Any]) -> dict[str, Any]:
    """Schema 2: the schema 1 contract minus annotation track/files and the Trix index."""
    if manifest.get("schema") != "quickalign-bundle" or manifest.get("annotation") is not None:
        raise ValidationError("Unsupported quickalign bundle manifest")
    records = manifest.get("files")
    if not isinstance(records, list):
        raise ValidationError("Manifest file inventory must be a list")
    seen: set[str] = set()
    for record in records:  # same inventory rules as schema 1
        if not isinstance(record, dict):
            raise ValidationError("Invalid manifest file record")
        relative = _safe_relative(record.get("path"), context="manifest inventory")
        name = relative.as_posix()
        if name in seen or name == "manifest.json" or relative.name.endswith(".local.jbrowse"):
            raise ValidationError(f"Invalid manifest inventory entry: {name}")
        seen.add(name)
        candidate = _contained_regular_file(root, relative, context="manifest inventory")
        if type(record.get("size")) is not int or record["size"] != candidate.stat().st_size:
            raise ValidationError(f"Size mismatch for {name}")
        if not isinstance(record.get("sha256"), str) or not re.fullmatch(r"[0-9a-f]{64}", record["sha256"]):
            raise ValidationError(f"Invalid SHA-256 provenance for {name}")
    if not set(REQUIRED_FILES_UNANNOTATED).issubset(seen):
        raise ValidationError(f"Required assets missing from manifest: {sorted(set(REQUIRED_FILES_UNANNOTATED) - seen)}")
    if any(name.startswith(("annotation/", "trix/")) for name in seen):
        raise ValidationError("Unannotated bundles must not contain annotation or Trix files")

    config = _read_json(root / "config.json", label="config.json", maximum=MAX_CONFIG_BYTES)
    if not isinstance(config, dict):
        raise ValidationError("config.json must contain an object")
    if "aggregateTextSearchAdapters" in config:
        raise ValidationError("Unannotated bundles must not configure text search")
    assemblies = config.get("assemblies")
    if not isinstance(assemblies, list) or len(assemblies) != 1 or not isinstance(assemblies[0], dict):
        raise ValidationError("config.json must contain one assembly")
    sequence = assemblies[0].get("sequence")
    adapter = sequence.get("adapter") if isinstance(sequence, dict) else None
    if (not isinstance(adapter, dict) or adapter.get("type") != "IndexedFastaAdapter"
            or (adapter.get("fastaLocation") or {}).get("uri") != "reference/assembly.fasta"
            or (adapter.get("faiLocation") or {}).get("uri") != "reference/assembly.fasta.fai"):
        raise ValidationError("config.json reference adapter paths do not match the bundle contract")

    tracks = config.get("tracks")
    groups = manifest.get("read_groups")
    if not isinstance(tracks, list) or not all(isinstance(t, dict) for t in tracks):
        raise ValidationError("config.json tracks must be a list of objects")
    if not isinstance(groups, list) or not groups or not all(isinstance(g, dict) for g in groups):
        raise ValidationError("Manifest read_groups must be a non-empty list of objects")
    if any((t.get("adapter") or {}).get("type") != "BamAdapter" for t in tracks):
        raise ValidationError("Unannotated bundles may contain only BAM tracks")
    track_ids = [t.get("trackId") for t in tracks]
    group_ids = [g.get("track_id") for g in groups]
    if track_ids != group_ids or len(set(track_ids)) != len(track_ids):
        raise ValidationError("config.json alignment tracks do not match manifest read groups")
    for track, group in zip(tracks, groups):
        track_id = group["track_id"]
        expected = [f"alignments/{track_id}.bam", f"alignments/{track_id}.bam.bai", f"alignments/{track_id}.flagstat.txt"]
        if group.get("files") != expected or not set(expected).issubset(seen):
            raise ValidationError(f"Manifest files do not match track {track_id}")
        bam_adapter = track["adapter"]
        if ((bam_adapter.get("bamLocation") or {}).get("uri") != expected[0]
                or ((bam_adapter.get("index") or {}).get("location") or {}).get("uri") != expected[1]):
            raise ValidationError(f"config.json BAM paths do not match track {track_id}")

    views = (config.get("defaultSession") or {}).get("views")
    contigs = (manifest.get("reference") or {}).get("contigs")
    if not isinstance(views, list) or len(views) != 1 or not isinstance(contigs, list) or not contigs:
        raise ValidationError("config.json must initialize one defaultSession.views entry")
    init = views[0].get("init") if isinstance(views[0], dict) else None
    first = contigs[0]
    if (not isinstance(init, dict) or init.get("assembly") != assemblies[0].get("name")
            or init.get("loc") != f"{first['name']}:1..{min(first['length'], 100_000)}"
            or init.get("tracks") != [sequence.get("trackId"), group_ids[0]]):
        raise ValidationError("config.json default view must initialize the bounded locus and visible track IDs")

    for uri in _config_uris(config):
        if _safe_relative(uri, context="config.json").as_posix() not in seen:
            raise ValidationError(f"Config asset missing from manifest: {uri}")
    template = _read_json(root / "local.template.jbrowse", label="local.template.jbrowse", maximum=MAX_CONFIG_BYTES)
    if template != _localize_config(config):
        raise ValidationError("Local template does not match localized portable config")
    return manifest


def check_inputs(inputs: dict) -> None:
    """Shared by both bundle CLIs: safe prefix, unique IDs, tracks in samplesheet order."""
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


def load_contigs(path: Path) -> dict[str, int]:
    return {name: int(length) for name, length in json.loads(path.read_text(encoding="utf-8"))}


def config_from_inputs(inputs: dict, contigs: dict[str, int]) -> dict[str, Any]:
    """The portable config (without text search) implied by one bundle's inputs."""
    annotation = inputs["annotation"]
    tracks = tuple(
        BundleTrack(item["track_id"], item["label"], item["technology"], item["layout"],
                    item["read_names"][0], item["read_names"][1] if len(item["read_names"]) > 1 else None)
        for item in inputs["tracks"]
    )
    return make_config(contigs, annotation["display_name"] if annotation else None, tracks)
```

Check that the port is complete, meaning no leftover relative imports and no references to the old job types:
```bash
! grep -nE '^from \.|ReservedJob|PreparedInputs|TrackResult|RunSpec' bin/qa_bundle.py
```
Expected: no output.

- [ ] **Step 6: Implement `bin/qa_bundle_config.py` and `bin/qa_build_bundle.py`**

These are two single-purpose CLIs around the library. `JBROWSE_CONFIG` runs the first. `JBROWSE_TEXT_INDEX`
(jbrowse2 BioContainer, Task 8) indexes its output for annotated references. `JBROWSE_BUNDLE` runs the second on
the result.

`bin/qa_bundle_config.py`:
```python
#!/usr/bin/env python3
"""Write one bundle's portable config.json (before JBROWSE_TEXT_INDEX adds the text-search adapter)."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from qa_bundle import _write_json, check_inputs, config_from_inputs, load_contigs
from qa_common import run_cli


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--contigs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    inputs = json.loads(args.inputs.read_text(encoding="utf-8"))
    check_inputs(inputs)
    _write_json(args.out, config_from_inputs(inputs, load_contigs(args.contigs)))
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
```

`bin/qa_build_bundle.py`:
```python
#!/usr/bin/env python3
"""Assemble one relocatable JBrowse Desktop bundle from staged Nextflow inputs.

No external tools run here: the text index was already built by JBROWSE_TEXT_INDEX.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
from pathlib import Path

from qa_bundle import (
    BundleTrack, _json_bytes, _localize_config, _write_json, check_inputs, config_from_inputs,
    load_contigs, make_manifest, parse_flagstat, validate_bundle, write_readmes,
)
from qa_common import ValidationError, run_cli
from qa_versions import parse_versions, tool_versions

RESOLVERS = ("resolve-local.sh", "resolve-local.ps1", "resolve-local.cmd")
ANNOTATION_FILES = ("annotation/features.gff3.gz", "annotation/features.gff3.gz.tbi")
TRIX_FILES = ("trix/assembly.ix", "trix/assembly.ixx", "trix/assembly_meta.json")


def _copy(source: Path, destination: Path) -> None:
    if not source.is_file():
        raise ValidationError(f"Staged input is missing: {source}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, destination)  # follows Nextflow's staging symlinks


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
    if config != config_from_inputs(inputs, contigs):
        raise ValidationError("Staged config.json does not match these bundle inputs")
    if (search is not None) != annotated:
        raise ValidationError("config.json must have a text-search adapter exactly when annotated")
    if search is not None:
        config["aggregateTextSearchAdapters"] = search

    outdir.mkdir(parents=True)
    copied = ("reference/assembly.fasta", "reference/assembly.fasta.fai")
    if annotated:
        copied += ANNOTATION_FILES + TRIX_FILES
    for relative in copied:
        _copy(staged / relative, outdir / relative)
    tracks = []
    for item in items:
        track_id = item["track_id"]
        for suffix in (".bam", ".bam.bai", ".flagstat.txt"):
            _copy(staged / "alignments" / f"{track_id}{suffix}", outdir / "alignments" / f"{track_id}{suffix}")
        mapped, total = parse_flagstat((outdir / "alignments" / f"{track_id}.flagstat.txt").read_text(encoding="utf-8"))
        names = item["read_names"]
        tracks.append(BundleTrack(track_id, item["label"], item["technology"], item["layout"],
                                  names[0], names[1] if len(names) > 1 else None, mapped, total))
    tracks_tuple = tuple(tracks)

    _write_json(outdir / "config.json", config)  # canonical bytes, as d9cea0f rewrote after text-index
    (outdir / "local.template.jbrowse").write_bytes(_json_bytes(_localize_config(config)))
    for name in RESOLVERS:
        shutil.copyfile(staged / "jbrowse_assets" / name, outdir / name)
    os.chmod(outdir / "resolve-local.sh", 0o755)
    write_readmes(outdir, inputs["prefix"], annotated=annotated)
    versions = tool_versions(parse_versions((staged / "upstream_versions.yml").read_text(encoding="utf-8")))
    _write_json(outdir / "manifest.json", make_manifest(
        outdir, sample_name=inputs["prefix"], reference_id=inputs["reference"]["id"],
        reference_display=inputs["reference"]["display_name"],
        annotation_display=annotation["display_name"] if annotated else None,
        contigs=contigs, tracks=tracks_tuple, tool_versions=versions, run=inputs["run"],
    ))
    validate_bundle(outdir)
    return {
        "reference": inputs["reference"]["id"],
        "reference_order": inputs["reference"]["order"],
        "bundle": outdir.name,
        "read_groups": [
            {"track_id": t.track_id, "label": t.label, "technology": t.technology, "layout": t.layout,
             "order": item["order"], "mapped": t.mapped, "total": t.total}
            for t, item in zip(tracks_tuple, items, strict=True)
        ],
    }


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--staged", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--counts", type=Path, required=True)
    args = parser.parse_args(argv)
    inputs = json.loads(args.inputs.read_text(encoding="utf-8"))
    counts = build(inputs, args.staged, args.outdir)
    args.counts.write_text(json.dumps(counts, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
```

- [ ] **Step 7: Run to verify pass**

Run: `chmod +x bin/qa_bundle_config.py bin/qa_build_bundle.py bin/qa_versions.py && bash tests/unit/run_unit.sh`
Expected: the whole unit suite passes. The real `jbrowse text-index` and real BAMs are exercised by the Task 8 capstone
and the Task 10 parity gate, because the utility image deliberately contains no tools.

- [ ] **Step 8: Commit**

```bash
git add bin assets/jbrowse tests/unit/test_build_bundle.py tests/unit/test_versions.py
git commit -m "feat: port bundle contract, builder CLI and resolvers from quickalign 0.1.0 (Claude Opus 5.5)"
```

---

### Task 8: Bundle, ZIP, summary and versions processes; full wiring; capstone test

**Files:**
- Create: `modules/local/jbrowse_config/main.nf`, `modules/local/jbrowse/text_index/main.nf`, `modules/local/jbrowse_bundle/main.nf`, `modules/local/zip_bundle/main.nf`, `modules/local/mapping_summary/main.nf`, `modules/local/dump_software_versions/main.nf`
- Create: `bin/qa_zip_bundle.py`, `bin/qa_mapping_summary.py`, `subworkflows/local/build_bundles.nf`, `conf/test_single_reference.config`
- Create: `tests/pipeline.sh`, `tests/integration/check_bundles.py`, `tests/integration/check_rerun.py`
- Modify: `workflows/quickalign.nf`, `conf/modules.config`
- Test: `tests/unit/test_zip_and_summary.py`

**Interfaces:**
- Consumes:
  - `PREPARE_REFERENCES.out.assets`: `[rmeta, fasta, fai, gff.gz|[], tbi|[], contigs]`
  - `ALIGN_READS.out.tracks`: `[tmeta{…, reference}, bam, bai, flagstat]`
  - `plan.bundles` and `plan.track_order` (Task 4)
  - `orderedTracks` (Task 4) and `qa_build_bundle.py` (Task 7)
- Produces:
  - `BUILD_BUNDLES(ch_assets, ch_tracks, ch_versions_in /*versions.yml queue*/, jbrowse_assets /*Path*/, bundles /*List<bmeta>*/, track_order /*Map*/)`, which runs `JBROWSE_CONFIG` → `JBROWSE_TEXT_INDEX` (annotated only) → `JBROWSE_BUNDLE` and emits `bundle: [bmeta, <prefix>.jbrowse]`, `counts: [bmeta, <prefix>.counts.json]`, `zip` and `versions`. From `JBROWSE_CONFIG` on, the meta is bmeta: these tasks depend on the assignment and must re-run when it changes
  - `qa_zip_bundle.zip_bundle(bundle: Path, archive: Path)`
  - `qa_mapping_summary.summarize(documents: list[dict]) -> list[list[str]]` and `HEADER`

- [ ] **Step 1: Write the failing unit tests for ZIP and summary**

`tests/unit/test_zip_and_summary.py`:
```python
import zipfile

import pytest

import qa_mapping_summary
import qa_zip_bundle
from qa_common import ValidationError


def test_zip_roots_entries_and_skips_local_config(tmp_path):
    bundle = tmp_path / "s_refA.jbrowse"
    (bundle / "alignments").mkdir(parents=True)
    (bundle / "config.json").write_text("{}")
    (bundle / "alignments" / "a.bam").write_bytes(b"bam")
    (bundle / "s_refA.local.jbrowse").write_text("{}")
    archive = tmp_path / "s_refA.jbrowse.zip"
    qa_zip_bundle.zip_bundle(bundle, archive)
    with zipfile.ZipFile(archive) as z:
        assert sorted(z.namelist()) == ["s_refA.jbrowse/alignments/a.bam", "s_refA.jbrowse/config.json"]
        assert z.testzip() is None
    assert not (tmp_path / "s_refA.jbrowse.zip.partial").exists()


def test_zip_rejects_symlinks_inside_bundle(tmp_path):
    bundle = tmp_path / "b.jbrowse"
    bundle.mkdir()
    (tmp_path / "x").write_text("x")
    (bundle / "link").symlink_to(tmp_path / "x")
    with pytest.raises(ValidationError, match="symlink"):
        qa_zip_bundle.zip_bundle(bundle, tmp_path / "b.jbrowse.zip")


def test_summary_orders_by_reference_then_samplesheet():
    docs = [
        {"reference": "refB", "reference_order": 1, "bundle": "f_refB.jbrowse", "read_groups": [
            {"track_id": "t2", "label": "L2", "technology": "nanopore", "layout": "single", "order": 1, "mapped": 0, "total": 0},
            {"track_id": "t1", "label": "L, 1", "technology": "illumina", "layout": "paired", "order": 0, "mapped": 1, "total": 4}]},
        {"reference": "refA", "reference_order": 0, "bundle": "f_refA.jbrowse", "read_groups": [
            {"track_id": "t1", "label": "L, 1", "technology": "illumina", "layout": "paired", "order": 0, "mapped": 3, "total": 4}]},
    ]
    rows = qa_mapping_summary.summarize(docs)
    assert [(r[0], r[2], r[8]) for r in rows] == [("refA", "t1", "75.00"), ("refB", "t1", "25.00"), ("refB", "t2", "NA")]
    assert qa_mapping_summary.HEADER[-1] == "mapped_percent"
```

- [ ] **Step 2: Run to verify failure**

Run: `bash tests/unit/run_unit.sh tests/unit/test_zip_and_summary.py`
Expected: FAIL with `ModuleNotFoundError: No module named 'qa_mapping_summary'`

- [ ] **Step 3: Implement the two scripts**

`bin/qa_zip_bundle.py` (the export rules of `d9cea0f` `jobs.export_zip`):
```python
#!/usr/bin/env python3
"""ZIP a completed bundle: entries rooted at the bundle name, .local.jbrowse excluded, CRC-verified."""
from __future__ import annotations

import os
import sys
import zipfile
from pathlib import Path

from qa_common import ValidationError, run_cli


def zip_bundle(bundle: Path, archive: Path) -> None:
    root = bundle.resolve(strict=True)  # the staged bundle itself may be a symlink
    partial = archive.with_name(archive.name + ".partial")
    with zipfile.ZipFile(partial, "w", compression=zipfile.ZIP_DEFLATED, allowZip64=True) as output:
        for path in sorted(root.rglob("*")):
            if path.is_symlink():
                raise ValidationError(f"Bundle contains a symlink: {path.relative_to(root)}")
            if path.is_file() and not path.name.endswith(".local.jbrowse"):
                output.write(path, arcname=str(Path(bundle.name) / path.relative_to(root)))
    with zipfile.ZipFile(partial) as check:
        bad = check.testzip()
        if bad:
            raise ValidationError(f"ZIP verification failed: {bad}")
    os.replace(partial, archive)


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        raise ValidationError("usage: qa_zip_bundle.py BUNDLE_DIR ARCHIVE.zip")
    zip_bundle(Path(argv[0]), Path(argv[1]))
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
```

`bin/qa_mapping_summary.py`:
```python
#!/usr/bin/env python3
"""One TSV row per reference x read group from the bundle builder's counts documents."""
from __future__ import annotations

import csv
import json
from pathlib import Path

from qa_common import ValidationError, run_cli

HEADER = ["reference", "bundle", "track_id", "label", "technology", "layout", "mapped", "total", "mapped_percent"]


def summarize(documents: list[dict]) -> list[list[str]]:
    rows = []
    for doc in sorted(documents, key=lambda d: d["reference_order"]):
        for group in sorted(doc["read_groups"], key=lambda g: g["order"]):
            mapped, total = group["mapped"], group["total"]
            percent = f"{100 * mapped / total:.2f}" if total else "NA"
            rows.append([doc["reference"], doc["bundle"], group["track_id"], group["label"], group["technology"],
                         group["layout"], str(mapped), str(total), percent])
    return rows


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        raise ValidationError("usage: qa_mapping_summary.py OUT.tsv COUNTS.json...")
    documents = [json.loads(Path(p).read_text(encoding="utf-8")) for p in argv[1:]]
    with open(argv[0], "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(summarize(documents))
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
```

Run: `chmod +x bin/qa_zip_bundle.py bin/qa_mapping_summary.py && bash tests/unit/run_unit.sh tests/unit/test_zip_and_summary.py`
Expected: `3 passed`

- [ ] **Step 4: Write the capstone checks and runner (failing)**

`conf/test_single_reference.config`:
```groovy
params {
    input      = "${projectDir}/tests/fixtures/read-groups.tsv"
    fasta      = "${projectDir}/tests/fixtures/refA.fasta"
    gff        = "${projectDir}/tests/fixtures/refA.gff3"
    max_cpus   = 4
    max_memory = '6.GB'
    max_time   = '2.h'
}
process {
    resourceLimits = [ cpus: 4, memory: 6.GB, time: 2.h ]
}
```

`tests/integration/check_bundles.py`:
```python
#!/usr/bin/env python3
"""Acceptance checks for tests/pipeline.sh: multi-reference and single-reference runs."""
import csv
import json
import shutil
import stat
import subprocess
import sys
import zipfile
from pathlib import Path

from fixture_expectations import ANNOTATED, REF_TRACKS, REPO, TRACKS, ZERO_MAPPED, bam_header

sys.path.insert(0, str(REPO / "bin"))
from qa_bundle import validate_bundle  # noqa: E402


def check_bundle(bundle: Path, prefix: str, reference_id: str, tracks: list[str], annotated: bool,
                 zero: set[str]) -> dict:
    manifest = validate_bundle(bundle)
    assert manifest["sample_name"] == prefix and manifest["reference"]["id"] == reference_id
    assert manifest["schema_version"] == (1 if annotated else 2), (bundle, manifest["schema_version"])
    config = json.loads((bundle / "config.json").read_text())
    head = ["annotation"] if annotated else []
    assert [t["trackId"] for t in config["tracks"]] == [*head, *tracks], bundle
    assert config["defaultSession"]["views"][0]["init"]["tracks"] == ["assembly-ReferenceSequenceTrack", *head, tracks[0]]
    assert (bundle / "trix").is_dir() == annotated and (bundle / "annotation").is_dir() == annotated
    assert sorted(p.name[: -len(".bam")] for p in (bundle / "alignments").glob("*.bam")) == sorted(tracks)
    assert (bundle / "resolve-local.sh").stat().st_mode & stat.S_IXUSR, "resolve-local.sh lost its executable bit"
    assert not any(p.is_symlink() for p in bundle.rglob("*"))
    for track in tracks:
        header = bam_header(bundle / "alignments" / f"{track}.bam")
        for leak in (str(REPO), str(bundle.parents[2]), "/home/"):
            assert leak not in header, (bundle, track, leak)
    zero_mapped = {g["track_id"] for g in manifest["read_groups"] if g["counts"]["mapped"] == 0}
    assert zero_mapped == zero, (reference_id, zero_mapped)
    return manifest


def check_zip(bundle: Path) -> None:
    with zipfile.ZipFile(bundle.with_name(bundle.name + ".zip")) as z:
        assert z.testzip() is None
        names = set(z.namelist())
    expected = {f"{bundle.name}/{p.relative_to(bundle).as_posix()}" for p in bundle.rglob("*")
                if p.is_file() and not p.name.endswith(".local.jbrowse")}
    assert names == expected, names ^ expected


def check_relocation(bundle: Path, scratch: Path) -> None:
    moved = scratch / "moved dir $'\"&" / bundle.name
    shutil.copytree(bundle, moved)
    stdout = subprocess.run(["bash", str(moved / "resolve-local.sh")], check=True,
                            capture_output=True, text=True).stdout
    local = json.loads(Path(stdout.strip().splitlines()[-1]).read_text())
    paths = []

    def visit(value):
        if isinstance(value, dict):
            if value.get("locationType") == "LocalPathLocation":
                paths.append(Path(value["localPath"]))
            for item in value.values():
                visit(item)
        elif isinstance(value, list):
            for item in value:
                visit(item)

    visit(local)
    assert paths and all(p.is_file() and p.is_relative_to(moved) for p in paths), paths


def main(run_dir):
    run = Path(run_dir)
    jb = run / "multi" / "jbrowse"
    assert sorted(p.name for p in jb.iterdir()) == sorted(
        f"fixture_{ref}.jbrowse{suffix}" for ref in REF_TRACKS for suffix in ("", ".zip"))
    for ref, tracks in REF_TRACKS.items():
        bundle = jb / f"fixture_{ref}.jbrowse"
        check_bundle(bundle, f"fixture_{ref}", ref, tracks, ref in ANNOTATED, ZERO_MAPPED[ref])
        check_zip(bundle)
    with (run / "multi" / "summary" / "mapping_summary.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(r["reference"], r["track_id"]) for r in rows] == [
        (ref, t) for ref, tracks in REF_TRACKS.items() for t in tracks]
    versions = (run / "multi" / "pipeline_info" / "software_versions.yml").read_text()
    for tool in ("bwa-mem2:", "minimap2:", "samtools:", "bgzip:", "jbrowse:", "Nextflow:"):
        assert tool in versions, tool

    single = run / "single" / "jbrowse"
    # Single-reference id = safe_id(FASTA stem), lowercased exactly like quickalign 0.1.0's default name.
    assert sorted(p.name for p in single.iterdir()) == ["refa.jbrowse"]
    check_bundle(single / "refa.jbrowse", "refa", "refa", TRACKS, True, ZERO_MAPPED["refA"])
    check_relocation(single / "refa.jbrowse", run / "relocation")
    check_relocation(jb / "fixture_refC.jbrowse", run / "relocation-unannotated")
    print("check_bundles: OK")


if __name__ == "__main__":
    main(sys.argv[1])
```

`tests/integration/check_rerun.py`:
```python
#!/usr/bin/env python3
"""After a -resume re-run that unassigns (Long reads, refA) into the same outdir: nothing stale may
remain, every task whose own inputs did not change must be CACHED, and only refA's bundle is rebuilt."""
import csv
import sys
import zipfile
from collections import Counter
from pathlib import Path

from fixture_expectations import REDUCED_REF_TRACKS, REPO

sys.path.insert(0, str(REPO / "bin"))
from qa_bundle import validate_bundle  # noqa: E402

# Every preparation, check and alignment task of the reduced run, all unchanged by the edit.
CACHED = {"PREPARE_REFERENCE": 3, "SAMTOOLS_FAIDX": 3, "TABIX_BGZIPTABIX": 2, "BWAMEM2_INDEX": 2,
          "CHECK_READS": 4, "BWAMEM2_MEM": 6, "MINIMAP2_ALIGN": 1, "SAMTOOLS_FLAGSTAT": 7}


def main(outdir):
    for ref, kept in REDUCED_REF_TRACKS.items():
        bundle = Path(outdir) / "jbrowse" / f"fixture_{ref}.jbrowse"
        manifest = validate_bundle(bundle)
        assert [g["track_id"] for g in manifest["read_groups"]] == kept, ref
        names = sorted(p.name for p in (bundle / "alignments").iterdir())
        assert names == sorted(f"{t}{s}" for t in kept for s in (".bam", ".bam.bai", ".flagstat.txt")), names
        with zipfile.ZipFile(bundle.with_name(bundle.name + ".zip")) as z:
            zipped = {name.split("/")[2].split(".")[0] for name in z.namelist() if "/alignments/" in name}
        assert zipped == set(kept), (ref, zipped)

    trace = Path(outdir) / "pipeline_info" / "execution_trace_rerun.txt"
    with trace.open(newline="") as handle:
        rows = [(row["name"].split(" (")[0].rsplit(":", 1)[-1], row["name"], row["status"])
                for row in csv.DictReader(handle, delimiter="\t")]
    cached = Counter(process for process, _, status in rows if process in CACHED and status == "CACHED")
    recomputed = [name for process, name, status in rows if process in CACHED and status != "CACHED"]
    assert not recomputed and cached == Counter(CACHED), (recomputed, cached)
    configs = {name.split(" (")[1].rstrip(")"): status for process, name, status in rows if process == "JBROWSE_CONFIG"}
    assert configs == {"refA": "COMPLETED", "refB": "CACHED", "refC": "CACHED"}, configs
    print("check_rerun: OK")


if __name__ == "__main__":
    main(sys.argv[1])
```

`tests/pipeline.sh`:
```bash
#!/usr/bin/env bash
# Capstone: multi-reference test profile (3 references, explicit assignment, one unannotated),
# a -resume re-run with one assignment removed into the same outdir, the single-reference
# profile, and every acceptance check. One RUN.txt directory.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
RUN="$(qa_start_run 'capstone: multi + single reference, -resume rerun, acceptance checks' capstone)"
cd "$RUN"
"$NF" run "$REPO/main.nf" -profile test,docker --outdir "$RUN/multi" 2>&1 | tee "$RUN/multi.log"

# A bare -resume resumes the most recent session launched from this directory, so the re-run
# must come straight after `multi`, before any other run is launched here.
cp -a "$RUN/multi" "$RUN/rerun"
"$NF" run "$REPO/main.nf" -profile test,docker --outdir "$RUN/rerun" --trace_report_suffix rerun \
    --input "$REPO/tests/fixtures/reads-reduced.csv" -resume 2>&1 | tee "$RUN/rerun.log"

"$NF" run "$REPO/main.nf" -profile test_single_reference,docker --outdir "$RUN/single" 2>&1 | tee "$RUN/single.log"

qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_bundles.py" "$RUN" | tee "$RUN/check_bundles.log"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_rerun.py" "$RUN/rerun" | tee "$RUN/check_rerun.log"

printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
```

Run: `bash tests/pipeline.sh`
Expected: FAIL. `check_bundles.py` raises `FileNotFoundError: .../multi/jbrowse`.

- [ ] **Step 5: Write the six modules (one tool each)**

`modules/local/jbrowse_config/main.nf`:
```groovy
process JBROWSE_CONFIG {
    tag "${meta.id}"
    label 'process_single'
    container 'quickalign/utils:0.1.0'

    input:
    tuple val(meta), val(inputs), path(contigs, stageAs: 'input/contigs.json')

    output:
    tuple val(meta), path('config.json'), emit: config
    path 'versions.yml',                  emit: versions

    script:
    def payload64 = groovy.json.JsonOutput.toJson(inputs).getBytes('UTF-8').encodeBase64().toString()
    """
    set -euo pipefail
    printf '%s' '${payload64}' | base64 -d > bundle-inputs.json
    qa_bundle_config.py --inputs bundle-inputs.json --contigs input/contigs.json --out config.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
```

`modules/local/jbrowse/text_index/main.nf`. This runs only for references with a GFF. The `--tracks`/`--attributes`
values are part of the bundle contract (they must equal `qa_bundle.TEXT_ATTRIBUTES` and `ANNOTATION_TRACK_ID`), so
they are fixed here; `ext.args` is only for extra flags:
```groovy
process JBROWSE_TEXT_INDEX {
    tag "${meta.id}"
    label 'process_single'
    container 'quay.io/biocontainers/jbrowse2:4.3.0--hdfd78af_0@sha256:80f091a08e1735ae1f50f79ec9061b1299ab685abafb8002524517fa46bfd5ae'

    input:
    tuple val(meta), path(config, stageAs: 'input/config.json'),
          path(gff, stageAs: 'input/annotation/*'), path(tbi, stageAs: 'input/annotation/*')

    output:
    tuple val(meta), path('indexed/config.json'), path('indexed/trix'), emit: index
    path 'versions.yml',                                                emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    set -euo pipefail
    # text-index edits its target in place: copy the config rather than write through the
    # staged symlink, and expose the annotation at the relative path the config names.
    mkdir indexed
    cp input/config.json indexed/config.json
    ln -s ../input/annotation indexed/annotation
    jbrowse text-index --target indexed/config.json --tracks annotation \\
        --attributes Name,ID,gene,gene_name,locus_tag,Alias --force --quiet ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        jbrowse: \$(jbrowse --version 2>&1 | awk 'END { print \$NF }')
    END_VERSIONS
    """
}
```

`modules/local/jbrowse_bundle/main.nf`:
```groovy
process JBROWSE_BUNDLE {
    tag "${meta.id}"
    label 'process_low'
    container 'quickalign/utils:0.1.0'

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
          path(flagstats, stageAs: 'inputs/alignments/*')
    path(upstream_versions, stageAs: 'inputs/upstream_versions.yml')
    path(assets,            stageAs: 'inputs/jbrowse_assets')

    output:
    tuple val(meta), path("${meta.prefix}.jbrowse"),     emit: bundle
    tuple val(meta), path("${meta.prefix}.counts.json"), emit: counts
    path 'versions.yml',                                 emit: versions

    script:
    def payload64 = groovy.json.JsonOutput.toJson(inputs).getBytes('UTF-8').encodeBase64().toString()
    """
    set -euo pipefail
    printf '%s' '${payload64}' | base64 -d > bundle-inputs.json
    qa_build_bundle.py --inputs bundle-inputs.json --staged inputs \\
        --outdir '${meta.prefix}.jbrowse' --counts '${meta.prefix}.counts.json'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
```

`modules/local/zip_bundle/main.nf`:
```groovy
process ZIP_BUNDLE {
    tag "${meta.id}"
    label 'process_single'
    container 'quickalign/utils:0.1.0'

    input:
    tuple val(meta), path(bundle)

    output:
    tuple val(meta), path("${meta.prefix}.jbrowse.zip"), emit: zip
    path 'versions.yml',                                 emit: versions

    script:
    """
    qa_zip_bundle.py '${bundle}' '${meta.prefix}.jbrowse.zip'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
```

`modules/local/mapping_summary/main.nf`:
```groovy
process MAPPING_SUMMARY {
    label 'process_single'
    container 'quickalign/utils:0.1.0'

    input:
    path(counts, stageAs: 'counts/*')

    output:
    path 'mapping_summary.tsv', emit: tsv
    path 'versions.yml',        emit: versions

    script:
    """
    qa_mapping_summary.py mapping_summary.tsv counts/*.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
```

`modules/local/dump_software_versions/main.nf`:
```groovy
process DUMP_SOFTWARE_VERSIONS {
    label 'process_single'
    container 'quickalign/utils:0.1.0'

    input:
    path(versions, stageAs: 'collated_versions.yml')

    output:
    path 'software_versions.yml', emit: yml

    script:
    """
    qa_versions.py --out software_versions.yml \\
        --workflow-version '${workflow.manifest.version}' \\
        --nextflow-version '${workflow.nextflow.version}' collated_versions.yml
    """
}
```

- [ ] **Step 6: Write the subworkflow and final wiring**

`subworkflows/local/build_bundles.nf`:
```groovy
/*
 * Regroup each reference's tracks and build one bundle per reference, one tool
 * per step: JBROWSE_CONFIG (python) -> JBROWSE_TEXT_INDEX (jbrowse2; annotated
 * references only) -> JBROWSE_BUNDLE (python). References receive different
 * numbers of read groups, so each group's size comes from
 * groupKey(reference, bmeta.n_tracks). Tracks are re-sorted into samplesheet
 * order (track_order) because groupTuple collects in completion order. From
 * here on the meta is bmeta, which carries the assignment-dependent fields:
 * these tasks must re-run when the assignment changes.
 */
include { orderedTracks      } from './utils_quickalign'
include { JBROWSE_CONFIG     } from '../../modules/local/jbrowse_config/main'
include { JBROWSE_TEXT_INDEX } from '../../modules/local/jbrowse/text_index/main'
include { JBROWSE_BUNDLE     } from '../../modules/local/jbrowse_bundle/main'
include { ZIP_BUNDLE         } from '../../modules/local/zip_bundle/main'

workflow BUILD_BUNDLES {
    take:
    ch_assets       // [rmeta, fasta, fai, gff.gz|[], tbi|[], contigs.json]
    ch_tracks       // [tmeta, bam, bai, flagstat]
    ch_versions_in  // versions.yml files from PREPARE_REFERENCES and ALIGN_READS
    jbrowse_assets  // Path: assets/jbrowse
    bundles         // List<Map>: planRun().bundles, bmeta per reference
    track_order     // Map: track_id -> samplesheet order

    main:
    def bundleMeta = bundles.collectEntries { bmeta -> [bmeta.id, bmeta] }
    def run = [engine: 'nextflow', pipeline_version: workflow.manifest.version,
               nextflow_version: workflow.nextflow.version.toString(),
               sort_memory_per_worker: params.sort_memory.toString()]

    ch_grouped = ch_tracks
        .map { tmeta, bam, bai, flagstat ->
            [groupKey(tmeta.reference, bundleMeta[tmeta.reference].n_tracks),
             tmeta + [order: track_order[tmeta.track_id]], bam, bai, flagstat]
        }
        .groupTuple()
        .map { _key, tmetas, bams, bais, flagstats -> [tmetas[0].reference, tmetas, bams, bais, flagstats] }

    // [bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats]; `inputs` is the bundle inputs JSON.
    ch_bundle = ch_assets
        .map { rmeta, fasta, fai, gff, tbi, contigs -> [rmeta.id, bundleMeta[rmeta.id], fasta, fai, gff, tbi, contigs] }
        .join(ch_grouped, by: 0)
        .map { _refId, bmeta, fasta, fai, gff, tbi, contigs, tmetas, bams, bais, flagstats ->
            def inputs = [
                prefix    : bmeta.prefix,
                reference : [id: bmeta.id, display_name: bmeta.fasta_name, order: bmeta.order],
                annotation: bmeta.has_gff ? [display_name: bmeta.gff_name] : null,
                tracks    : orderedTracks(tmetas),
                run       : run,
            ]
            [bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats]
        }

    JBROWSE_CONFIG(ch_bundle.map { bmeta, inputs, _fasta, _fai, _gff, _tbi, contigs, _bams, _bais, _flagstats ->
        [bmeta, inputs, contigs]
    })

    ch_config = JBROWSE_CONFIG.out.config
        .join(ch_bundle.map { bmeta, _inputs, _fasta, _fai, gff, tbi, _contigs, _bams, _bais, _flagstats -> [bmeta, gff, tbi] })
        .branch { bmeta, _config, _gff, _tbi ->
            annotated: bmeta.has_gff
            unannotated: true
        }
    JBROWSE_TEXT_INDEX(ch_config.annotated)
    ch_indexed = JBROWSE_TEXT_INDEX.out.index
        .mix(ch_config.unannotated.map { bmeta, config, _gff, _tbi -> [bmeta, config, []] })

    // Bundles record upstream tool versions, including the JBrowse CLI that built the index.
    ch_bundle_versions = ch_versions_in
        .mix(JBROWSE_TEXT_INDEX.out.versions)
        .collectFile(name: 'upstream_versions.yml', newLine: true, sort: true)
        .first()

    JBROWSE_BUNDLE(
        ch_bundle.join(ch_indexed).map { bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats, config, trix ->
            [bmeta, inputs, fasta, fai, gff, tbi, contigs, config, trix, bams, bais, flagstats]
        },
        ch_bundle_versions,
        jbrowse_assets
    )

    ch_zip = channel.empty()
    ch_versions = JBROWSE_CONFIG.out.versions.mix(JBROWSE_TEXT_INDEX.out.versions, JBROWSE_BUNDLE.out.versions)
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

Replace `workflows/quickalign.nf` with the final version:
```groovy
/*
 * QUICKALIGN — plan the run eagerly from the samplesheets, then prepare
 * references, align each read group to its assigned references, and build one
 * bundle per reference.
 */
include { planRun; checkOutdir } from '../subworkflows/local/utils_quickalign'
include { PREPARE_REFERENCES     } from '../subworkflows/local/prepare_references'
include { ALIGN_READS            } from '../subworkflows/local/align_reads'
include { BUILD_BUNDLES          } from '../subworkflows/local/build_bundles'
include { MAPPING_SUMMARY        } from '../modules/local/mapping_summary/main'
include { DUMP_SOFTWARE_VERSIONS } from '../modules/local/dump_software_versions/main'

workflow QUICKALIGN {
    main:
    def plan = planRun()
    checkOutdir(plan.bundles.collect { bmeta -> bmeta.prefix })

    PREPARE_REFERENCES(
        channel.fromList(plan.references),
        plan.bundles.findAll { bmeta -> bmeta.needs_bwa }.collect { bmeta -> bmeta.id }
    )
    ALIGN_READS(
        channel.fromList(plan.groups),
        channel.fromList(plan.assignments),
        PREPARE_REFERENCES.out.fasta,
        PREPARE_REFERENCES.out.bwa_index
    )

    // Bundles record upstream tool versions only (their own would be circular).
    ch_upstream_versions = PREPARE_REFERENCES.out.versions.mix(ALIGN_READS.out.versions)

    BUILD_BUNDLES(
        PREPARE_REFERENCES.out.assets,
        ALIGN_READS.out.tracks,
        ch_upstream_versions,
        file("${projectDir}/assets/jbrowse", glob: false),
        plan.bundles,
        plan.track_order
    )
    MAPPING_SUMMARY(BUILD_BUNDLES.out.counts.map { _bmeta, counts -> counts }.collect())

    DUMP_SOFTWARE_VERSIONS(
        ch_upstream_versions
            .mix(BUILD_BUNDLES.out.versions, MAPPING_SUMMARY.out.versions)
            .collectFile(name: 'collated_versions.yml', newLine: true, sort: true)
    )
}
```

Append inside `process { }` in `conf/modules.config`. `overwrite: true` is explicit because `-resume` otherwise
defaults it to false (Review Focus 4):
```groovy
    withName: 'JBROWSE_BUNDLE' {
        publishDir = [
            path: { "${params.outdir}/jbrowse" },
            mode: params.publish_dir_mode,
            overwrite: true,
            saveAs: { filename -> filename.endsWith('.jbrowse') ? filename : null }
        ]
    }
    withName: 'ZIP_BUNDLE' {
        publishDir = [
            path: { "${params.outdir}/jbrowse" },
            mode: params.publish_dir_mode,
            overwrite: true,
            saveAs: { filename -> filename.endsWith('.zip') ? filename : null }
        ]
    }
    withName: 'MAPPING_SUMMARY' {
        publishDir = [
            path: { "${params.outdir}/summary" },
            mode: params.publish_dir_mode,
            overwrite: true,
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: 'DUMP_SOFTWARE_VERSIONS' {
        publishDir = [ path: { "${params.outdir}/pipeline_info" }, mode: params.publish_dir_mode, overwrite: true ]
    }
```

- [ ] **Step 7: Run to verify pass**

Run: `bash tests/lint.sh && bash tests/pipeline.sh`
Expected: `check_bundles: OK`, `check_rerun: OK`, `Artifacts: ...`.

Three fallbacks apply if the run does not pass:

- **`check_rerun` lists recomputed tasks** (not `CACHED`): a process's `val(meta)` picked up assignment-wide data again.
  Do not loosen the assertion. Re-run both stages with `-dump-hashes` and compare the named task's hash entries to find
  the input that changed, then move that key back into `bundles`/`track_order`.

- **`check_rerun` fails** because stale `long-reads-ont.*` files remain: Nextflow merged the directory instead of replacing it. Extend `checkOutdir` to reject an existing same-prefix `.jbrowse` too, with the same error text. Replace the `rerun` stage in `tests/pipeline.sh` with an `expect_fail`-style assertion on that message. Re-run.
- **`check_bundles` fails only on the executable bit:** add `onComplete:` logic in `main.nf` that runs `chmod 755` on `${params.outdir}/jbrowse/*.jbrowse/resolve-local.sh`, then re-run.

- [ ] **Step 8: Commit**

```bash
git add modules bin subworkflows workflows conf tests
git commit -m "feat: per-reference bundles, zip, mapping summary, capstone test (Claude Opus 5.5)"
```

---

### Task 9: Fail-closed negatives and edge positives

**Files:**
- Create: `tests/negatives.sh`

**Interfaces:**
- Consumes: the whole pipeline (Task 8), plus the error texts from Tasks 1–4 and the bin scripts

- [ ] **Step 1: Write the script**

`tests/negatives.sh`:
```bash
#!/usr/bin/env bash
# Every invalid input must fail with its specific console message; edge positives must pass.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
FIX="$REPO/tests/fixtures"
RUN="$(qa_start_run 'negatives: invalid parameters, samplesheets and inputs; edge positives' negatives)"
cd "$RUN"
# Single-reference cases use the legacy 5-column sheet; reads.csv assigns rows to refA/refB/refC.
REF=(--fasta "$FIX/refA.fasta" --gff "$FIX/refA.gff3")
LIMITS=(--max_cpus 4 --max_memory 6.GB --max_time 1.h)

run_nf() { local name=$1; shift; "$NF" run "$REPO/main.nf" -profile docker "${LIMITS[@]}" --outdir "$RUN/$name-out" "$@" > "$RUN/$name.log" 2>&1; }
expect_fail() {  # expect_fail NAME MESSAGE ARGS...
    local name=$1 message=$2; shift 2
    if run_nf "$name" "$@"; then echo "FAIL $name: pipeline succeeded" >&2; exit 1; fi
    grep -qF -- "$message" "$RUN/$name.log" || { echo "FAIL $name: missing '$message' (see $RUN/$name.log)" >&2; exit 1; }
    echo "ok   $name"
}
sheet() {  # sheet DIR CSV-BODY  -> DIR/reads.csv with the standard header
    mkdir -p "$RUN/in/$1"
    printf 'label,technology,layout,read1,read2\n%b' "$2" > "$RUN/in/$1/reads.csv"
}

# ---- parameter gates (main.nf) ----
expect_fail no_input      "ERROR: --input is required" --references "$FIX/references.csv"
expect_fail both_modes    "mutually exclusive" --input "$FIX/reads.csv" --references "$FIX/references.csv" "${REF[@]}"
expect_fail gff_only      "provide --references <csv>, or --fasta (with optional --gff)" --input "$FIX/read-groups.tsv" --gff "$FIX/refA.gff3"
expect_fail sample_name   "--sample_name must start" --input "$FIX/read-groups.tsv" "${REF[@]}" --sample_name 'a b'
expect_fail sort_memory   "--sort_memory must be" --input "$FIX/read-groups.tsv" "${REF[@]}" --sort_memory lots
expect_fail max_cpus      "--max_cpus must be an integer >= 2" --input "$FIX/read-groups.tsv" "${REF[@]}" --max_cpus 1
expect_fail zip_value     "--zip must be true or false" --input "$FIX/read-groups.tsv" "${REF[@]}" --zip yes

# ---- content validation inside tasks ----
mkdir -p "$RUN/in/seqid" && printf 'chrX\tt\tgene\t1\t10\t.\t+\t.\tID=x\n' > "$RUN/in/seqid/bad.gff3"
expect_fail unknown_seqid "unknown reference sequence 'chrX'" --input "$FIX/read-groups.tsv" --fasta "$FIX/refA.fasta" --gff "$RUN/in/seqid/bad.gff3"
mkdir -p "$RUN/in/dupctg" && printf '>chr1\nACGT\n>chr1\nACGT\n' > "$RUN/in/dupctg/dup.fasta"
printf 'chr1\tt\tgene\t1\t4\t.\t+\t.\tID=x\n' > "$RUN/in/dupctg/ok.gff3"
expect_fail dup_contig "duplicate sequence identifier: chr1" --input "$FIX/read-groups.tsv" --fasta "$RUN/in/dupctg/dup.fasta" --gff "$RUN/in/dupctg/ok.gff3"

sheet unequal "pairs,illumina,paired,r1.fastq,r2.fastq\n"
cp "$FIX/mates1/pair.fastq" "$RUN/in/unequal/r1.fastq"; head -n 4 "$FIX/mates2/pair.fastq" > "$RUN/in/unequal/r2.fastq"
expect_fail unequal_pairs "unequal record counts" --input "$RUN/in/unequal/reads.csv" "${REF[@]}"

sheet mates "pairs,illumina,paired,r1.fastq,r2.fastq\n"
cp "$FIX/mates1/pair.fastq" "$RUN/in/mates/r1.fastq"; sed 's/^@pair\/2/@other\/2/' "$FIX/mates2/pair.fastq" > "$RUN/in/mates/r2.fastq"
expect_fail bad_mates "incompatible mate identifiers" --input "$RUN/in/mates/reads.csv" "${REF[@]}"

sheet conflict "single,illumina,single,conflict.fastq,\n"
printf '@r/1 2:N:0:1\nACGT\n+\nIIII\n' > "$RUN/in/conflict/conflict.fastq"
expect_fail conflict_mates "conflicting mate designators" --input "$RUN/in/conflict/reads.csv" "${REF[@]}"

sheet trunc "cut,illumina,single,cut.fastq.gz,\n"
head -c 60 "$FIX/interleaved.fastq.gz" > "$RUN/in/trunc/cut.fastq.gz"
expect_fail truncated_gz "Could not read FASTQ cut.fastq.gz" --input "$RUN/in/trunc/reads.csv" "${REF[@]}"

# ---- output directory guard (run_nf writes to $RUN/<name>-out) ----
mkdir -p "$RUN/foreign_outdir-out/jbrowse/other.jbrowse"
expect_fail foreign_outdir "already holds outputs this run would not produce: other.jbrowse" --input "$FIX/read-groups.tsv" "${REF[@]}"

# ---- edge positive: Nanopore-only run must not build a BWA index ----
sheet ontonly "Long reads,nanopore,single,$FIX/nanopore.fastq,\n"
run_nf ontonly --input "$RUN/in/ontonly/reads.csv" "${REF[@]}" || { echo "FAIL ontonly (see $RUN/ontonly.log)" >&2; exit 1; }
if grep -q 'BWAMEM2_INDEX' "$RUN"/ontonly-out/pipeline_info/execution_trace_*.txt; then
    echo "FAIL ontonly: BWAMEM2_INDEX ran for a Nanopore-only run" >&2; exit 1
fi
[[ -d "$RUN/ontonly-out/jbrowse/refa.jbrowse" ]] || { echo "FAIL ontonly: no bundle" >&2; exit 1; }
echo "ok   ontonly"

# ---- edge positive: command-line booleans arrive as strings; 'false' must mean false ----
run_nf cli_flags --input "$RUN/in/ontonly/reads.csv" "${REF[@]}" --zip --save_intermediates false \
    || { echo "FAIL cli_flags (see $RUN/cli_flags.log)" >&2; exit 1; }
[[ -f "$RUN/cli_flags-out/jbrowse/refa.jbrowse.zip" && ! -e "$RUN/cli_flags-out/intermediates" ]] \
    || { echo "FAIL cli_flags: --zip must zip and --save_intermediates false must not publish" >&2; exit 1; }
echo "ok   cli_flags"

# ---- edge positive: labels that slug to the reserved annotation track ID ----
sheet reserved "Annotation,nanopore,single,$FIX/nanopore.fastq,\nAnnotation-2,nanopore,single,$FIX/nanopore.fastq,\n"
run_nf reserved --input "$RUN/in/reserved/reads.csv" "${REF[@]}" || { echo "FAIL reserved (see $RUN/reserved.log)" >&2; exit 1; }
qa_in_utils "$REPO" "$RUN" python3 -c '
import json, sys
ids = [t["trackId"] for t in json.load(open(sys.argv[1]))["tracks"]]
assert ids == ["annotation", "annotation-2", "annotation-2-2"], ids
' "$RUN/reserved-out/jbrowse/refa.jbrowse/config.json" || { echo "FAIL reserved: track IDs" >&2; exit 1; }
echo "ok   reserved"

printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
```

- [ ] **Step 2: Run it**

Run: `bash tests/negatives.sh`
Expected: every case prints `ok   <name>`, then `Artifacts: ...`. If a message is missing, the named log shows
what Nextflow printed. Fix the message at its source (keep the test's text, which is the documented contract)
and re-run.

- [ ] **Step 3: Commit**

```bash
git add tests/negatives.sh
git commit -m "test: fail-closed negatives and Nanopore-only edge run (Claude Opus 5.5)"
```

---

### Task 10: Parity gate against quickalign 0.1.0 (`d9cea0f`)

**Files:**
- Create: `tests/parity.sh`, `tests/integration/compare_bundles.py`

**Interfaces:**
- Consumes:
  - `-profile test_single_reference` (Task 8)
  - the old source at `~/qbk-code/jt-dockerfiles` commit `d9cea0f`
- Produces: `$RUN/parity.json`, a machine-readable comparison report

- [ ] **Step 1: Write the comparison**

`tests/integration/compare_bundles.py`:
```python
#!/usr/bin/env python3
"""Compare a quickalign 0.1.0 bundle (OLD) with this pipeline's bundle (NEW) for the same inputs.

Must match exactly: file inventory, config.json, local.template.jbrowse, README.*,
resolve-local.*, reference/*, flagstat files, trix .ix/.ixx; decompressed GFF; BAM
records and @HD/@SQ/@RG header lines; manifest minus provenance fields.
Reported only: byte equality of the .gz/.tbi/.bam/.bai files (@PG lines differ by design).

Runs in the Python-only utility image. SAM text comes from DUMPS, which tests/parity.sh
writes with the pinned samtools BioContainer (one container per tool):
DUMPS/{old,new}/<bam path>.header.sam and .records.sam.
"""
import gzip
import json
import sys
from pathlib import Path

EXACT = ["config.json", "local.template.jbrowse", "README.txt", "README.html", "resolve-local.sh",
         "resolve-local.ps1", "resolve-local.cmd", "reference/assembly.fasta", "reference/assembly.fasta.fai",
         "trix/assembly.ix", "trix/assembly.ixx"]
PROVENANCE = ("application", "tool_versions", "run", "files")


def inventory(root):
    return sorted(p.relative_to(root).as_posix() for p in root.rglob("*")
                  if p.is_file() and not p.name.endswith(".local.jbrowse"))


def dump(dumps, side, bam, kind):
    return (Path(dumps) / side / f"{bam}.{kind}.sam").read_text()


def comparable_manifest(path):
    manifest = json.loads(path.read_text())
    for key in PROVENANCE:
        manifest.pop(key, None)
    manifest["reference"].pop("id", None)
    manifest["jbrowse"].pop("cli_version", None)
    return manifest


def main(old, new, dumps, report_path):
    old, new = Path(old), Path(new)
    report = {"exact": {}, "bytes_equal_informational": {}}
    assert inventory(old) == inventory(new), sorted(set(inventory(old)) ^ set(inventory(new)))
    for name in EXACT + [p for p in inventory(old) if p.endswith(".flagstat.txt")]:
        report["exact"][name] = (old / name).read_bytes() == (new / name).read_bytes()
    meta_old = json.loads((old / "trix/assembly_meta.json").read_text())
    meta_new = json.loads((new / "trix/assembly_meta.json").read_text())
    for meta in (meta_old, meta_new):
        meta.pop("dateCreated", None)  # the only field allowed to differ
    report["exact"]["trix/assembly_meta.json (minus dateCreated)"] = meta_old == meta_new
    with gzip.open(old / "annotation/features.gff3.gz", "rb") as a, gzip.open(new / "annotation/features.gff3.gz", "rb") as b:
        report["exact"]["annotation/features.gff3.gz (decompressed)"] = a.read() == b.read()
    for bam in [p for p in inventory(old) if p.endswith(".bam")]:
        keep = ("@HD", "@SQ", "@RG")
        head_old = [l for l in dump(dumps, "old", bam, "header").splitlines() if l.startswith(keep)]
        head_new = [l for l in dump(dumps, "new", bam, "header").splitlines() if l.startswith(keep)]
        report["exact"][f"{bam} (@HD/@SQ/@RG)"] = head_old == head_new
        report["exact"][f"{bam} (records)"] = dump(dumps, "old", bam, "records") == dump(dumps, "new", bam, "records")
    report["exact"]["manifest.json (minus provenance)"] = comparable_manifest(old / "manifest.json") == comparable_manifest(new / "manifest.json")
    for name in inventory(old):
        if name.endswith((".gz", ".tbi", ".bam", ".bai")):
            report["bytes_equal_informational"][name] = (old / name).read_bytes() == (new / name).read_bytes()
    Path(report_path).write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    failures = [name for name, ok in report["exact"].items() if not ok]
    assert not failures, failures
    print("compare_bundles: OK")


if __name__ == "__main__":
    main(*sys.argv[1:5])
```

`tests/parity.sh`:
```bash
#!/usr/bin/env bash
# Build quickalign 0.1.0 from d9cea0f, run both tools on the same inputs, compare bundles,
# and validate the NEW bundle with the OLD tool's validator.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
JT="${JT_DOCKERFILES:-$HOME/qbk-code/jt-dockerfiles}"
OLD_COMMIT=d9cea0f2d2741fdca91176823a65fe3d83091c08
OLD_IMAGE="quickalign:parity-${OLD_COMMIT:0:7}"
RUN="$(qa_start_run "parity: quickalign 0.1.0 @ ${OLD_COMMIT:0:7} vs Nextflow pipeline" parity)"
cd "$RUN"

if ! docker image inspect "$OLD_IMAGE" >/dev/null 2>&1; then
    mkdir -p old-src
    git -C "$JT" archive "$OLD_COMMIT" CLI_tools/quickalign | tar -x -C old-src
    docker build -t "$OLD_IMAGE" old-src/CLI_tools/quickalign > old-build.log 2>&1
fi
docker image inspect --format '{{.Id}} {{json .Config.Labels}}' "$OLD_IMAGE" > old-image.txt

mkdir -p old/outputs old/work
docker run --rm --init --user "$(id -u):$(id -g)" \
    --mount "type=bind,source=$REPO/tests/fixtures,target=/inputs,readonly" \
    --mount "type=bind,source=$RUN/old/outputs,target=/outputs" \
    --mount "type=bind,source=$RUN/old/work,target=/work" \
    "$OLD_IMAGE" build /inputs/refA.fasta /inputs/refA.gff3 \
    --outdir /outputs/job --workdir /work --reads-manifest /inputs/read-groups.tsv --threads 4 \
    > old-run.log 2>&1

# max_cpus 4 gives the same aligner/sort split as the old --threads 4.
"$NF" run "$REPO/main.nf" -profile test_single_reference,docker --outdir "$RUN/new" 2>&1 | tee new-run.log

OLD_BUNDLE="$RUN/old/outputs/job/refa.jbrowse"
NEW_BUNDLE="$RUN/new/jbrowse/refa.jbrowse"
# SAM text for the comparison, from the pinned samtools BioContainer (one container per tool).
qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -c '
    set -euo pipefail
    for side in old new; do
        root=$([[ $side == old ]] && echo "$1" || echo "$2")
        for bam in "$root"/alignments/*.bam; do
            out="$3/$side/alignments/$(basename "$bam")"
            mkdir -p "$(dirname "$out")"
            samtools view -H "$bam" > "$out.header.sam"
            samtools view "$bam" > "$out.records.sam"
        done
    done' _ "$OLD_BUNDLE" "$NEW_BUNDLE" "$RUN/dumps"

qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/compare_bundles.py" \
    "$OLD_BUNDLE" "$NEW_BUNDLE" "$RUN/dumps" "$RUN/parity.json"

docker run --rm -u "$(id -u):$(id -g)" -v "$RUN/new:/new:ro" --entrypoint /usr/local/bin/_entrypoint.sh \
    "$OLD_IMAGE" python -c 'import sys; from quickalign.bundle import validate_bundle; validate_bundle(sys.argv[1]); print("old validator: OK")' \
    /new/jbrowse/refa.jbrowse | tee old-validator.log

printf 'PASS %s\n' "$(date -Iseconds)" > RESULTS.txt
echo "Artifacts: $RUN"
```

- [ ] **Step 2: Run it**

Run: `bash tests/parity.sh`
Expected: `compare_bundles: OK`, `old validator: OK`, `Artifacts: ...`. `parity.json` records the
informational byte-equality results.

If a check in `EXACT` fails, it is a real contract difference. Fix the pipeline; do not loosen the comparison.
The one exception is a field that is demonstrably a timestamp in a tool-generated file: pop it in
`compare_bundles.py` with a comment naming the field, then record that decision in the commit message.

- [ ] **Step 3: Commit**

```bash
git add tests/parity.sh tests/integration/compare_bundles.py
git commit -m "test: parity gate against quickalign 0.1.0 bundles and validator (Claude Opus 5.5)"
```

---

### Task 11: Documentation, examples and launcher

**Files:**
- Create: `README.md`, `CLAUDE.md`, `tests/README.md`, `run.sh`, `assets/params.example.yaml`, `assets/samplesheets/reads.csv`, `assets/samplesheets/references.csv`

**Interfaces:**
- Consumes: all params and outputs above
- Produces: user-facing documentation

- [ ] **Step 1: Write the launcher and examples**

`run.sh`:
```bash
#!/usr/bin/env bash
# Thin wrapper: ./run.sh [-profile <profiles>] <params.yaml> [extra nextflow args...]
# Default profile: docker. Launch from a scratch directory; Nextflow writes work/ into the cwd.
set -euo pipefail
PROFILE="docker"
if [[ "${1:-}" == "-profile" ]]; then PROFILE="${2:?-profile needs a value}"; shift 2; fi
PARAMS="${1:?usage: ./run.sh [-profile <profiles>] <params.yaml> [extra nextflow args]}"
shift
[[ -r "$PARAMS" ]] || { echo "ERROR: params file not found/readable: $PARAMS" >&2; exit 1; }
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
set -x
exec "${NEXTFLOW:-nextflow}" run "$HERE/main.nf" -profile "$PROFILE" -params-file "$PARAMS" "$@"
```

`assets/params.example.yaml`:
```yaml
# quickalign run parameters. Copy, edit, then:  ./run.sh my_run.yaml
# Relative paths inside the samplesheets resolve against each samplesheet's directory.

input: data/reads.csv              # label,technology,layout,read1,read2,reference (one row per read group x reference)
references: data/references.csv    # id,fasta,gff (gff may be blank) -- one bundle per row
# Single reference instead of `references` (then `reference` may be omitted from the read sheet):
# fasta: data/genome.fasta
# gff: data/genome.gff3            # optional

sample_name: experiment1           # bundles: experiment1_<reference id>.jbrowse
outdir: results/experiment1
zip: true

sort_memory: 512M                  # samtools sort -m, per sort worker
max_cpus: 16                       # per-task ceiling (>= 2)
max_memory: 64.GB                  # raise for BWA-MEM2 indexing of large genomes
max_time: 72.h
```

`assets/samplesheets/reads.csv`:
```text
label,technology,layout,read1,read2,reference
group1,illumina,paired,group1_R1.fastq.gz,group1_R2.fastq.gz,strainA
group1,illumina,paired,group1_R1.fastq.gz,group1_R2.fastq.gz,plasmid
group2,illumina,paired,group2_R1.fastq.gz,group2_R2.fastq.gz,strainB
ont,nanopore,single,ont.fastq.gz,,strainA
```

`assets/samplesheets/references.csv`:
```text
id,fasta,gff
strainA,strainA.fasta,strainA.gff3
strainB,strainB.fasta,strainB.gff3.gz
plasmid,plasmid.fasta,
```

- [ ] **Step 2: Write `README.md`**

Use exactly these sections:

1. **Overview.** What the pipeline does, and one bundle per reference.
2. **Requirements.** Nextflow >= 26.04 and Docker. Build the Python-only utility image with `docker build -t quickalign/utils:0.1.0 containers/quickalign-utils`. Every tool image is a pinned public BioContainer that Nextflow pulls itself; list them, with the step each one serves, from Global Constraints.
3. **Quick start.** `./run.sh assets/params.example.yaml` and the direct `nextflow run main.nf -profile docker --input ... --references ...` form.
4. **Inputs.** Copy both samplesheet specifications from the Design section, including the relative-path rule and CSV quoting.
5. **Multiple references.** Cover these points:
   - the `reference` column in long format, with repeated rows for many-to-many
   - the legacy 5-column sheet with one reference
   - bundle naming
   - optional GFF and what a schema-2 bundle lacks
   - `summary/mapping_summary.tsv`
6. **Outputs.** Copy the tree from the Design section.
7. **Parameters.** A table of every param in `nextflow.config`, with its default and meaning.
8. **Resources.** Labels, `resourceLimits`, the thread split and `--sort_memory`. BWA-MEM2 indexing memory (several times the genome size) needs a higher `--max_memory` for large genomes.
9. **Open a bundle in JBrowse Desktop.** Copy the old README section "Open a bundle in JBrowse Desktop" from `jt-dockerfiles/CLI_tools/quickalign/README.md` @ `d9cea0f`. Replace `NAME` with `<prefix>`.
10. **Differences from quickalign 0.1.0.** Copy the table from the Design section.
11. **Testing.** Link to `tests/README.md`.

- [ ] **Step 3: Write `tests/README.md` and `CLAUDE.md`**

`tests/README.md` lists each command, what it proves and where its artifacts go:

- `tests/lint.sh`
- `tests/unit/run_unit.sh`
- `tests/functions.sh`
- `tests/run_stage.sh references check_references.py`
- `tests/run_stage.sh alignments check_alignments.py`
- `tests/pipeline.sh`
- `tests/negatives.sh`
- `tests/parity.sh`

For artifacts, give `~/qbk-code/tmp/quickalign/<stamp>-<slug>-<pid>/` with `RUN.txt`, and `RESULTS.txt` on
success. Also state that a handoff must cite the exact `Artifacts:` path each script prints.

`CLAUDE.md` holds developer notes in the style of `cc_gcev/CLAUDE.md`:

- **Conventions:** one process per `modules/local/<tool>/main.nf`; meta maps; `versions.yml`; `ext.args`/`ext.args2`; all routing in `conf/modules.config`; progress on stderr and data in files.
- **One container per tool:**
  - Each module runs one tool from its own pinned BioContainer.
  - Mulled images are only for aligner→`samtools sort` pipes.
  - `quickalign/utils` is Python-only and runs only `bin/` scripts. `test_image.py` fails if a tool is added to it.
  - A step that needs a second tool becomes a second module, e.g. `JBROWSE_CONFIG` → `JBROWSE_TEXT_INDEX` → `JBROWSE_BUNDLE`.
  - Test scripts that need tool output get it from the same pinned images through `qa_in_image`, e.g. the samtools dumps in `tests/parity.sh`.
- **Frozen bundle contract:** the `PORTED` block of `bin/qa_bundle.py` and `assets/jbrowse/*` must not change without a parity decision.
- **Strict syntax:** the `nextflow lint .` gate applies.
- **Samplesheet errors** are raised only from the eager functions in `utils_quickalign/main.nf`, never inside channel operators. There are no `for`/`while` loops under strict syntax.
- **Cache-stable meta maps:** a process's `val(meta)` holds only facts that determine its result. Assignment-wide data (track counts, order, bundle prefix, a read group's other references) lives in `planRun()`'s `assignments`/`bundles`/`track_order`, and only routing and the bundle stage read it. `check_functions.py` pins the key sets, and `check_rerun.py` asserts `CACHED` after an assignment edit.
- **Boolean params:** command-line values are strings in Nextflow 26.04 (`--zip` arrives as `'true'`, and `--zip false` as the truthy string `'false'`). Test flags with `params.<name>.toString() == 'true'`, never with Groovy truth.
- **Host rules:** use Docker, write test output to `~/qbk-code/tmp` with `RUN.txt`, and never use `/tmp`.

- [ ] **Step 4: Verify every documented command and param**

```bash
bash tests/lint.sh
for p in $(sed -n '/^params {/,/^}/p' nextflow.config | grep -oE '^\s+[a-z_]+\s+=' | tr -d ' ='); do
    grep -q -- "$p" README.md || echo "README missing param: $p"
done
```
Expected: lint is clean, and the loop prints nothing.

- [ ] **Step 5: Final full verification**

```bash
bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh && \
bash tests/pipeline.sh && bash tests/negatives.sh && bash tests/parity.sh
```
Expected: every script ends with `Artifacts: <path>` or pytest's `passed`. Record the five artifact paths in
the handoff.

- [ ] **Step 6: Commit**

```bash
git add README.md CLAUDE.md tests/README.md run.sh assets
git commit -m "docs: README, developer notes, examples and launcher (Claude Opus 5.5)"
```

---

## Self-review notes (revised 2026-09-24 after the user's decisions)

- **Spec coverage.** Each Design element maps to a task:
  - Inputs, validation and read-group→reference assignment: Tasks 2–4
  - Reference prep, including optional GFF and per-reference BWA need: Task 5
  - Alignment of each read group to its assigned references only, thread split and RG: Task 6
  - Bundle contract (schema 1 annotated, schema 2 unannotated): Task 7
  - Per-reference bundles with per-reference `groupKey` sizes, ZIP, summary, versions and outdir guard: Tasks 4 and 8
  - Fail-closed behaviour: Tasks 3, 4 and 9
  - Parity with the old tool: Task 10
  - Documentation: Task 11
- **Fixture covers the new behaviour.**
  - **Many-to-many:** Short, Paired and Interleaved go to refA and refC; Long goes to refA and refB.
  - **Per-reference BWA need:** refB is Nanopore-only.
  - **Unannotated schema-2 bundle:** refC.
  - **Zero-mapped track on one reference only:** Interleaved on refC.
  - **Legacy 5-column sheet with one reference:** `read-groups.tsv`. This same sheet feeds the parity gate.
- **Container audit (user requirement: one container per tool).** Every module maps to exactly one image:
  - `PREPARE_REFERENCE`, `CHECK_READS`, `JBROWSE_CONFIG`, `JBROWSE_BUNDLE`, `ZIP_BUNDLE`, `MAPPING_SUMMARY` and `DUMP_SOFTWARE_VERSIONS`: utils (Python only)
  - `SAMTOOLS_FAIDX` and `SAMTOOLS_FLAGSTAT`: samtools
  - `TABIX_BGZIPTABIX`: htslib
  - `BWAMEM2_INDEX`: bwa-mem2
  - `BWAMEM2_MEM`: mulled bwa-mem2+samtools
  - `MINIMAP2_ALIGN`: mulled minimap2+samtools
  - `JBROWSE_TEXT_INDEX`: jbrowse2

  All seven images were pulled and inspected on 2026-09-24.
- **Deliberately not built:**
  - multi-assembly bundles
  - truncated-FASTQ recovery
  - a Singularity profile
  - `nf-schema` / `nextflow_schema.json`
  - `nf-test`
  - vendored nf-core/modules code (see "Prior art checked")
  - retiring `jt-dockerfiles/CLI_tools/quickalign`, which is the user's call once Task 10 passes
- **Placeholder scan.** Every code step contains its code. Ported code is specified as exact line ranges of a pinned commit, followed by a grep check. The one deliberate edit to that block is the `validate_bundle` → `_validate_bundle_v1` rename.
- **Type and name consistency:**
  - These meta keys are used identically in `planRun`/`parseReadGroups`/`parseReferences` (Task 4), `PREPARE_REFERENCES` (Task 5), `ALIGN_READS` (Task 6), `BUILD_BUNDLES`/`JBROWSE_BUNDLE` (Task 8) and `qa_build_bundle.build` (Task 7):
    - gmeta (process input): `id`, `track_id`, `label`, `technology`, `layout`, `read_names`
    - tmeta (process input): gmeta + `id` (`<ref>.<track>`), `reference`
    - rmeta (process input): `id`, `fasta_name`, `gff_name`, `has_gff`
    - bmeta (bundle stage only): rmeta + `prefix`, `order`, `n_tracks`, `needs_bwa`; track `order` comes from `track_order`
  - `check_functions.py` pins the gmeta and rmeta key sets, so a new key cannot drift into a cached process input unnoticed.
  - `annotation: null` in the builder inputs corresponds to `has_gff == false` and to the absence of `inputs/annotation/*`, and the builder rejects any mismatch.
  - Staged names (`inputs/reference/assembly.fasta`, `inputs/alignments/<track>.*`, `inputs/contigs.json`, `inputs/upstream_versions.yml`, `inputs/jbrowse_assets/`) match between `JBROWSE_BUNDLE` (Task 8) and the builder tests (Task 7).
- **Review Focus.** All five items have tests in their owning tasks (see the section at the top).
