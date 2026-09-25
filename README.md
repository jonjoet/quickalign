# quickalign

## Overview

quickalign is a Nextflow DSL2 pipeline. It aligns Illumina and Oxford Nanopore read groups to explicitly
assigned references and publishes **one portable JBrowse 2 Desktop bundle per reference**.

- A read-group samplesheet (`--input`) lists the reads. Its `reference` column assigns each read group to a
  reference, and a read group can be assigned to several references.
- A reference samplesheet (`--references`) lists the references, each with an optional GFF. The single-reference
  shortcut `--fasta` (with an optional `--gff`) replaces it.
- Illumina read groups are aligned with BWA-MEM2 and Nanopore read groups with minimap2 (`map-ont`). Both are
  coordinate-sorted and indexed with samtools. Each read group is aligned only to the references it is assigned to.
- Each reference gets a relocatable bundle, `<outdir>/jbrowse/<prefix>.jbrowse`, holding the reference, its
  annotation (when a GFF was given), one BAM track per assigned read group, and resolver scripts for JBrowse Desktop.
- Every FASTQ, FASTA and GFF is validated before it is aligned or bundled, and any invalid, truncated or corrupt
  input fails the run.

It replaces the quickalign 0.1.0 CLI and Streamlit tool (`jt-dockerfiles/CLI_tools/quickalign` at `d9cea0f`).
It has no UI. Annotated bundles keep the 0.1.0 bundle contract; see
[Differences from quickalign 0.1.0](#differences-from-quickalign-010).

## Requirements

- Nextflow `>= 26.04` (`manifest.nextflowVersion = '!>=26.04.0'`).
- Docker. The `docker` profile runs every container as the invoking user (`-u $(id -u):$(id -g)`), so outputs are
  not root-owned.
- The Python-only utility image, built once from this repository:

  ```bash
  docker build -t localhost/quickalign-utils:0.1.0 containers/quickalign-utils
  ```

  It is `python:3.12.12-slim` with `procps` and `pytest`, contains no bioinformatics tools, and runs only the
  pipeline's own `bin/` scripts. The `localhost/` prefix is deliberate: if the image has not been built, Docker
  fails to find it instead of pulling a same-named image from Docker Hub, as an unqualified tag would.

Every tool image is a pinned public BioContainer (tag plus digest) that Nextflow pulls itself. The one exception is
the utility image, which is built locally and so has a tag but no digest:

| Image | Tools | Steps |
|---|---|---|
| `quay.io/biocontainers/samtools:1.22.1--h96c455f_0` | samtools 1.22.1 | `SAMTOOLS_FAIDX`, `SAMTOOLS_FLAGSTAT` |
| `quay.io/biocontainers/htslib:1.22.1--h566b1c6_0` | bgzip, tabix 1.22.1 | `TABIX_BGZIPTABIX` |
| `quay.io/biocontainers/bwa-mem2:2.3--he70b90d_0` | bwa-mem2 2.3 | `BWAMEM2_INDEX` |
| `quay.io/biocontainers/mulled-v2-e5d375990341c5aef3c9aff74f96f66f65375ef6:8f3ad900103a4eb7fde71bb8b4841b1f18683f3f-0` | bwa-mem2 2.3 + samtools 1.22.1 | `BWAMEM2_MEM` (bwa-mem2 piped into `samtools sort`) |
| `quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:b411340b52d82a9c276d87c7a3dcffc880be762f-0` | minimap2 2.31 + samtools 1.23.1 | `MINIMAP2_ALIGN` (minimap2 piped into `samtools sort`) |
| `quay.io/biocontainers/jbrowse2:4.3.0--hdfd78af_0` | JBrowse CLI 4.3.0 | `JBROWSE_TEXT_INDEX` |
| `localhost/quickalign-utils:0.1.0` (local build) | Python 3.12.12 | `PREPARE_REFERENCE`, `CHECK_READS`, `JBROWSE_CONFIG`, `JBROWSE_BUNDLE`, `ZIP_BUNDLE`, `MAPPING_SUMMARY`, `DUMP_SOFTWARE_VERSIONS` |

The digests of the BioContainers are in each module's `container` line under `modules/local/`. Each module runs one
tool from one image. Mulled images are used only where an aligner's SAM stream is piped straight into
`samtools sort`. `BWAMEM2_INDEX` and `BWAMEM2_MEM` carry the same bwa-mem2 build, so the index format always
matches.

No mulled image pairs minimap2 2.31 with samtools 1.22.1, so Nanopore BAMs are sorted by samtools 1.23.1 while every
other samtools step uses 1.22.1. `tests/parity.sh` confirms that the sorted records and the `@HD`/`@SQ`/`@RG`
header lines still match quickalign 0.1.0 exactly. A bundle's manifest records both versions
(`"samtools": "1.22.1, 1.23.1"`) when both were used.

## Quick start

Nextflow creates `work/`, `.nextflow/` and `.nextflow.log` in the **current directory**, and `work/` grows with
every run. Launch each run from its own scratch directory, not from this repository.

With a parameters file and the launcher:

```bash
cp /path/to/quickalign/assets/params.example.yaml my_run.yaml   # then edit the paths
/path/to/quickalign/run.sh my_run.yaml
```

The template can also run unchanged, as `/path/to/quickalign/run.sh /path/to/quickalign/assets/params.example.yaml`,
from a scratch directory that holds the `data/reads.csv` and `data/references.csv` it names: those paths resolve
against the launch directory.

`run.sh` is a thin wrapper around
`nextflow run <repo>/main.nf -profile docker -params-file <params.yaml> [extra args]`:

- `./run.sh -profile <profiles> <params.yaml> ...` replaces the default `docker` profile.
- Arguments after the parameters file are passed to Nextflow, for example `-resume`.
- `NEXTFLOW=/path/to/nextflow` selects the Nextflow binary.

The same run without the launcher:

```bash
nextflow run /path/to/quickalign/main.nf -profile docker \
    --input reads.csv --references references.csv --sample_name experiment1 --outdir results/experiment1
```

Single reference:

```bash
nextflow run /path/to/quickalign/main.nf -profile docker \
    --input reads.tsv --fasta genome.fasta --gff genome.gff3 --outdir results
```

Paths given as parameters (`--input`, `--references`, `--fasta`, `--gff`, `--outdir`) resolve against the launch
directory. Paths inside a samplesheet resolve against that samplesheet's directory.

The built-in test data runs with `-profile test,docker` (three references) or `-profile test_single_reference,docker`.

**Resuming.** A bare `-resume` resumes the most recent session launched from the current directory. That is
another reason to give each run its own directory: a run launched in between becomes the one that `-resume` picks
up. Under `-resume`, reference preparation, BWA indexing, read checks and every alignment whose inputs did not
change stay cached, even when read-group assignments change. They also stay cached when `--sample_name` changes,
but only with a new `--outdir`: a new prefix renames every bundle, and in the same outdir the old bundles count as
outputs this run would not produce, so the run stops (see [Existing output directories](#outputs)).

**Boolean parameters.** On the command line, Nextflow 26 passes values as strings. quickalign compares `--zip` and
`--save_intermediates` with the text `true`, so all of these work as expected:

| Command line | Meaning |
|---|---|
| `--zip` or `--zip true` | on |
| `--zip false`, or omitted | off |
| `--zip yes` | error: `--zip must be true or false` |

In a parameters file, use YAML booleans (`zip: true`, `save_intermediates: false`).

## Inputs

### Reference samplesheet (`--references`)

`--references` is the reference samplesheet (`.csv`, or `.tsv`):

```text
id,fasta,gff
refA,refA.fasta,refA.gff3
refB,refB/assembly.fasta,refB/annotation.gff3.gz
refC,refC.fasta,
```

- The header must be exactly `id,fasta,gff`.
- `id` must match `^[A-Za-z0-9][A-Za-z0-9_.-]*$` and be unique.
- `fasta` must be plain (not `.gz`).
- `gff` is **optional**. When given it must end in `.gff`, `.gff3`, `.gff.gz` or `.gff3.gz`.
- `--fasta` with an optional `--gff` is the single-reference shortcut, mutually exclusive with `--references`. Its
  id is `safe_id(FASTA stem, default "sample")`: the stem is lowercased and runs of characters outside
  `[A-Za-z0-9_.-]` become `-`, so `refA.fasta` gets the id `refa`.

### Read-group samplesheet (`--input`)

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

- The header must be exactly `label,technology,layout,read1,read2,reference`, or the old 5-column
  `label,technology,layout,read1,read2` (see [Multiple references](#multiple-references)).
- `technology/layout` must be one of `illumina/single`, `illumina/paired`, `illumina/interleaved` or
  `nanopore/single`. `read2` is required exactly when the layout is `paired`.
- A **read group** is identified by its `label`. Labels must be non-blank and may contain any characters.
- Every row with the same label must have identical `technology`, `layout`, `read1` and `read2`, because they are
  the same reads. A (label, reference) pair may appear only once.
- `reference` must name an id from the reference sheet. It may be blank, or the column absent (the old 5-column
  format), only when exactly one reference is defined. Every reference must receive at least one read group.
- Track IDs are computed once per read group, in order of the label's first appearance, using the old
  `track_ids()` slug rule:
  - lowercase everything
  - runs outside `[A-Za-z0-9_.-]` become `-`
  - `-._` are stripped at the ends
  - an empty result becomes `track`
  - collisions get `-2`, `-3`, and so on
  - `annotation` is **reserved** for the bundle's annotation track, so a label such as `Annotation` gets
    `annotation-2`. This is the one deliberate change to the old rule. quickalign 0.1.0 allocated `annotation` and
    wrote a config with two `annotation` tracks, which its own validator rejects. It applies to unannotated
    bundles too, so that IDs do not depend on the reference.

  A read group therefore has the same track ID and BAM name in every bundle.
- Within a bundle, tracks follow the same first-appearance order, restricted to that reference's read groups.
- Each read group's FASTQ is checked once (`CHECK_READS`), however many references it goes to.
- FASTQ suffixes are `.fastq`, `.fq`, `.fastq.gz` or `.fq.gz`. The two mates must not be the same file.
- A UTF-8 BOM, CRLF line endings and blank lines are tolerated.

### Paths and quoting

- **Relative paths** in either samplesheet resolve against **that samplesheet's own directory**, as in the old
  tool, not against the launch directory. Absolute paths and URLs (anything containing `://`) are used as given.
  A missing file fails with `ERROR: ... not found or not a regular file: <path> (relative paths resolve against
  <samplesheet directory>)`.
- **CSV quoting.** In a `.csv` sheet, quote a field that contains a comma with `"`, for example
  `"Long reads, ONT",nanopore,single,nanopore.fastq,,refA`. A `.tsv` sheet needs no quoting for commas.
- Labels and file names may contain spaces, quotes, `$`, commas and parentheses. Labels reach JBrowse unchanged,
  and the BAM's `@RG SM:` unchanged except that backslashes and control characters become spaces.

### Content validation

Content validation is ported from quickalign 0.1.0 and runs in tasks:

- FASTA: no empty, duplicate or headerless records, no empty sequences, and every contig `<= 2^29` bp.
- GFF (when given): exactly 9 columns, seqid present in the FASTA, `1 <= start <= end <= contig length`, and valid
  score/strand/phase. Directives before the first feature are kept, `##FASTA` and everything after it is dropped,
  and rows are stably sorted by (FASTA contig order, start, end, input order).
- FASTQ: every record is well formed (`@` header with a non-empty id, `+` separator, equal sequence and quality
  lengths); blank lines are allowed only at EOF; truncated input is fatal. Every header, single-end included, must
  pass the old `normalize_mate_name` rule, so `@r/1 2:N:0:1` (conflicting mate designators) is rejected as 0.1.0
  did. Paired and interleaved inputs must also have equal record counts and compatible mate names.

Samplesheet errors are reported before any task starts, as one `ERROR: ...` line that names the sheet and, for a
row-level problem, the row. Content errors fail the task that found them (`PREPARE_REFERENCE` or `CHECK_READS`).

## Multiple references

`assets/samplesheets/reads.csv` and `assets/samplesheets/references.csv` are a worked example:

```text
id,fasta,gff
strainA,strainA.fasta,strainA.gff3
strainB,strainB.fasta,strainB.gff3.gz
plasmid,plasmid.fasta,
```

```text
label,technology,layout,read1,read2,reference
group1,illumina,paired,group1_R1.fastq.gz,group1_R2.fastq.gz,strainA
group1,illumina,paired,group1_R1.fastq.gz,group1_R2.fastq.gz,plasmid
group2,illumina,paired,group2_R1.fastq.gz,group2_R2.fastq.gz,strainB
ont,nanopore,single,ont.fastq.gz,,strainA
```

- **Long format, many-to-many.** Each row pairs one read group with one reference. `group1` is repeated to align
  it to both `strainA` and `plasmid`, and `strainA` receives both `group1` and `ont`. There is no cross product:
  a read group is aligned only to the references its rows name. A reference that receives no read group is an
  error (`no read groups are assigned to reference(s) ...`). BWA-MEM2 indexes only references that receive at
  least one Illumina read group, so a Nanopore-only reference is never BWA-indexed.
- **Legacy 5-column sheet.** A sheet without the `reference` column (the old `label,technology,layout,read1,read2`
  `reads.tsv`) is accepted only when exactly one reference is defined, by `--fasta` or by a one-row
  `--references` sheet. Every row then goes to that reference. With more references it fails with
  `has no 'reference' column; add one when more than one reference is defined`. In the 6-column format a blank
  `reference` is likewise allowed only with one reference.
- **Bundle naming.** Each reference's bundle is `<outdir>/jbrowse/<prefix>.jbrowse`, where `<prefix>` is
  `<sample_name>_<reference id>` when `--sample_name` is set and `<reference id>` otherwise. The example above with
  `--sample_name experiment1` gives `experiment1_strainA.jbrowse`, `experiment1_strainB.jbrowse` and
  `experiment1_plasmid.jbrowse`. In single-reference mode the id is the lowercased FASTA stem, so
  `--fasta refA.fasta` without `--sample_name` gives `refa.jbrowse`, the name quickalign 0.1.0 produced by default.
- **Optional GFF.** A reference with a GFF gets an annotated bundle: manifest `schema_version: 1`, the unchanged
  quickalign 0.1.0 contract. A reference with a blank `gff` (`plasmid` above) gets a `schema_version: 2` bundle,
  which is the same contract minus:
  - the `annotation/` files (`features.gff3.gz` and its `.tbi`)
  - the `annotation` track in `config.json`
  - the Trix text index (`trix/`) and `aggregateTextSearchAdapters`, so there is no feature-name search

  Its manifest has `"annotation": null`, its default view shows the reference and the first BAM, and its README
  says "the reference and first BAM".
- **Mapping summary.** `<outdir>/summary/mapping_summary.tsv` has one row per (reference, assigned read group),
  references in reference-sheet order and read groups in samplesheet order. Its columns are `reference`, `bundle`,
  `track_id`, `label`, `technology`, `layout`, `mapped`, `total` and `mapped_percent` (two decimals, or `NA` when
  `total` is 0). Counts come from `samtools flagstat` with the quickalign 0.1.0 rule, the same numbers the bundle
  manifest records.

## Outputs

```text
<outdir>/
  jbrowse/<prefix>.jbrowse/          # one per reference
  jbrowse/<prefix>.jbrowse.zip       # with --zip
  summary/mapping_summary.tsv        # one row per (reference, assigned read group): mapped/total
  pipeline_info/execution_{report,timeline,trace}_<stamp>.*, pipeline_dag_<stamp>.html, software_versions.yml
  intermediates/...                  # only with --save_intermediates (prepared references, BWA index, BAMs, read checks)
```

`<stamp>` is `--trace_report_suffix`, by default the launch time. With `--save_intermediates true`, the
intermediates are published as `intermediates/references/<reference id>/` (prepared FASTA, `.fai`,
`contigs.json`, sorted GFF, bgzipped GFF and `.tbi`, and `bwamem2/`), `intermediates/alignments/<reference id>/`
(`<track>.bam`, `.bam.bai` and `.flagstat.txt`) and `intermediates/read_checks/<track>.reads.json`.

An **annotated** bundle has the old layout unchanged: `config.json`, `local.template.jbrowse`, `manifest.json`,
`README.{txt,html}`, `resolve-local.{sh,ps1,cmd}`, `reference/assembly.fasta{,.fai}`,
`annotation/features.gff3.gz{,.tbi}`, `alignments/<track>.bam{,.bai}`, `alignments/<track>.flagstat.txt` and
`trix/assembly.{ix,ixx}` plus `trix/assembly_meta.json`. The manifest's `schema` (`quickalign-bundle`),
`schema_version` (1), `reference.files`, `annotation`, `read_groups`, `jbrowse` and `files` blocks keep their old
meaning. Three things change:

- `application` is `{"name": "quickalign", "version": <pipeline version>, "engine": "nextflow"}`.
- `reference` gains `"id"`.
- `run` holds `{engine, nextflow_version, pipeline_version, sort_memory_per_worker}` instead of thread and cgroup
  data. `tool_versions` comes from the upstream processes' `versions.yml`, including `JBROWSE_TEXT_INDEX` for the
  JBrowse CLI version.

The manifest `warnings` list is always `[]`, because any input problem fails the run. An **unannotated** bundle is
the `schema_version: 2` variant described under [Multiple references](#multiple-references). Every bundle is
validated before it is published, and its resolver scripts are byte-identical to quickalign 0.1.0's.

**Existing output directories.** If `<outdir>/jbrowse` already holds any entry this run would not produce, the run
stops before any task starts with `ERROR: <outdir>/jbrowse already holds outputs this run would not produce: ...
Use a new --outdir or remove them.` The check does **not** keep different jobs apart. Any bundle (and ZIP) whose
name this run would produce is replaced, whichever run made it. Two experiments that share an outdir and produce
the same prefix (for example the default `--outdir results`, no `--sample_name`, and the same reference id)
therefore overwrite each other's bundles without warning. This is what lets a re-run of the same configuration
(for example with `-resume` after an assignment edit) update its own bundles. Give each experiment its own
`--outdir`, or a distinct `--sample_name`.

## Parameters

Every parameter defined in `nextflow.config`:

| Parameter | Default | Meaning |
|---|---|---|
| `input` | `null` (required) | Read-group samplesheet (`.csv`, or `.tsv` for tab-separated): `label,technology,layout,read1,read2,reference`. |
| `references` | `null` | Reference samplesheet (`.csv`/`.tsv`): `id,fasta,gff`, `gff` may be blank. One bundle per row. Mutually exclusive with `fasta`/`gff`. |
| `fasta` | `null` | Single-reference shortcut: a plain (uncompressed) FASTA. Required when `references` is not given. |
| `gff` | `null` | Optional GFF/GFF3, optionally `.gz`, for `fasta`. |
| `sample_name` | `null` | Optional bundle prefix: bundles are named `<sample_name>_<reference id>.jbrowse`. Must match `^[A-Za-z0-9][A-Za-z0-9_.-]*$`. |
| `outdir` | `results` | Output directory. |
| `publish_dir_mode` | `copy` | Nextflow `publishDir` mode for every published file. Must be `copy`: `move` takes away outputs that later tasks still read, and the link modes publish links into `work/`, so bundles would not be relocatable. |
| `zip` | `false` | Also publish `<prefix>.jbrowse.zip` for each bundle. Must be `true` or `false`. |
| `save_intermediates` | `false` | Publish prepared references, BWA indexes, BAMs and read checks under `intermediates/`. Must be `true` or `false`. |
| `sort_memory` | `256M` | `samtools sort -m`, memory per sort worker thread. A samtools size: a positive integer with an optional `K`, `M` or `G`. |
| `max_cpus` | `8` | Ceiling on any task's CPUs (`process.resourceLimits`). An integer `>= 2`. |
| `max_memory` | `32.GB` | Ceiling on any task's memory (`process.resourceLimits`). |
| `max_time` | `72.h` | Ceiling on any task's time (`process.resourceLimits`). |
| `trace_report_suffix` | launch time, `yyyy-MM-dd_HH-mm-ss` | Suffix of the `pipeline_info/` execution report, timeline, trace and DAG files. |

Parameter errors are reported before any task starts, for example `ERROR: --input is required (read-group
samplesheet, .csv or .tsv)`, `ERROR: --references and --fasta/--gff are mutually exclusive` or
`ERROR: --max_cpus must be an integer >= 2 (each aligner runs concurrently with samtools sort)`. `--max_memory` and
`--max_time` are the exception, because the config parses them before any check runs. A malformed value such as
`--max_time 72` stops the launch with only `ERROR ~ Unable to parse config file: '.../nextflow.config'`, and the
cause is in `.nextflow.log`. A `--max_memory` without a unit, such as `32`, is read as bytes and leaves the tasks
with no memory limit, so always give a unit (`32.GB`).

## Resources

Each process has a resource label (`conf/base.config`, nf-core shape). The table shows first-attempt requests;
memory and time, and CPUs except for `process_single`, are multiplied by the attempt number:

| Label | CPUs | Memory | Time | Processes |
|---|---|---|---|---|
| `process_single` | 1 | 6 GB | 4 h | `PREPARE_REFERENCE`, `SAMTOOLS_FAIDX`, `TABIX_BGZIPTABIX`, `CHECK_READS`, `JBROWSE_CONFIG`, `JBROWSE_TEXT_INDEX`, `ZIP_BUNDLE`, `MAPPING_SUMMARY`, `DUMP_SOFTWARE_VERSIONS` |
| `process_low` | 2 | 12 GB | 4 h | `SAMTOOLS_FLAGSTAT`, `JBROWSE_BUNDLE` |
| `process_high` | 12 | 72 GB | 16 h | `BWAMEM2_INDEX`, `BWAMEM2_MEM`, `MINIMAP2_ALIGN` |

- **`resourceLimits`.** Every request is clamped to `--max_cpus`, `--max_memory` and `--max_time`. With the defaults
  (8 CPUs, 32 GB) an alignment task therefore gets 8 CPUs and 32 GB. Set the ceilings to what one task may use on
  your machine.
- **Retries.** A task killed with exit status 130-145, 104 or 175 (typically out of memory or time) is retried
  once with doubled requests (see the table), still clamped by the ceilings. Other failures stop the run after the running tasks
  finish.
- **Thread split.** Each aligner runs concurrently with `samtools sort` inside one task, so an alignment task needs
  at least 2 CPUs (hence `--max_cpus >= 2`). The split is quickalign 0.1.0's `allocate_threads`: with 2 CPUs the
  aligner gets 1 thread and `samtools sort` no extra workers; otherwise sort gets `max(1, cpus // 3)` workers and
  the aligner `max(1, cpus - 1 - sort)` threads. For example, 8 CPUs give 5 aligner threads and 2 sort workers.
- **`--sort_memory`.** Passed to `samtools sort -m`, which applies it per sort thread, so the sort's total memory
  grows with the thread count. The default is `256M`.
- **BWA-MEM2 indexing.** `BWAMEM2_INDEX` needs several times the genome size in memory. Its 72 GB label request
  is clamped to `--max_memory` (default `32.GB`), and the `docker` profile limits each container to its task's
  memory. Raise `--max_memory` for large genomes.

## Open a bundle in JBrowse Desktop

Keep the completed `<prefix>.jbrowse` directory together. Its `config.json` and all
indexed data locations are relative, so the directory and ZIP can be moved.
Generate a Desktop configuration after every move:

```sh
cd <prefix>.jbrowse
./resolve-local.sh
# If executable permissions were lost on extraction:
bash resolve-local.sh
# Open <prefix>.local.jbrowse in JBrowse Desktop.
```

The shell resolver requires Bash, which is available on macOS and commonly on
Linux; no Python installation is needed. On Windows, `resolve-local.cmd` prefers
PowerShell 7 (`pwsh`) and falls back to Windows PowerShell (`powershell.exe`),
using `-NoProfile` and `-ExecutionPolicy Bypass`. You can also run
`resolve-local.ps1` directly. Browser-downloaded archives or scripts may carry
Windows Mark-of-the-Web; use the file's Properties **Unblock** control when
appropriate. If double-clicking the `.cmd` file is restricted by local policy,
open PowerShell, change into the bundle directory, and run the `.ps1` file.

The initial view shows the reference, annotation, and first BAM on the first
contig, bounded to 100,000 bases. Additional BAM tracks remain available in the
track selector. `local.template.jbrowse` contains a bundle-root token, including
in text-index locations; `config.json` retains relative locations.

The generated `.local.jbrowse` contains absolute paths for its current location
and is deliberately excluded from manifest hashing and ZIP export. Resolvers
write through a temporary file and leave `config.json` unchanged. File sizes and
SHA-256 values in `manifest.json` record creation-time provenance; normal
availability checks do not recompute those hashes. ZIP export remains a separate
disk operation, including ZIP CRC verification.

For an unannotated (`schema_version: 2`) bundle, the initial view shows the reference and first BAM, and there is
no annotation track or text index.

## Differences from quickalign 0.1.0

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

## Testing

The test scripts, what each proves and where its artifacts go are described in [tests/README.md](tests/README.md).
