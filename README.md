# quickalign

> Historical snapshot. See [main](https://github.com/jonjoet/quickalign/tree/main) for the current pipeline.

## Overview

quickalign is a Nextflow DSL2 pipeline. It aligns Illumina and Oxford Nanopore read groups to explicitly
assigned references and publishes **one portable JBrowse 2 Desktop bundle per reference**.

- A read-group samplesheet (`--input`) lists the reads. Its `reference` column assigns each read group to a
  reference, and a read group can be assigned to several references.
- A reference samplesheet (`--references`) lists the references, each with an optional GFF. The single-reference
  shortcut `--fasta` (with an optional `--gff`) replaces it.
- Illumina read groups are aligned with BWA-MEM2 and Nanopore read groups with minimap2 (`map-ont`). Both are
  coordinate-sorted and indexed with samtools. Each read group is aligned only to the references it is assigned to.
- Each reference gets a relocatable bundle, `<outdir>/jbrowse/<prefix>.jbrowse`. It holds:
  - the reference and its annotation (when a GFF was given);
  - per assigned read group: the full BAM, a full-data coverage BigWig, and sampled **display** BAMs that
    JBrowse can draw however deep the data is;
  - a coverage overlay of all read groups;
  - resolver scripts for JBrowse Desktop.
- Every FASTQ, FASTA and GFF is validated before it is aligned or bundled, and any invalid, truncated or corrupt
  input fails the run.

It replaces the quickalign 0.1.0 CLI and Streamlit tool (`jt-dockerfiles/CLI_tools/quickalign` at `d9cea0f`).
It has no UI. Version 0.4.0 preserves default schema 3 and adds schema 4 for optional mixed analysis or display skipping; see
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
| `quay.io/biocontainers/samtools:1.22.1--h96c455f_0` | samtools 1.22.1 | `SAMTOOLS_FAIDX`, `SAMTOOLS_FLAGSTAT`, `SAMTOOLS_DISPLAY`, `SAMTOOLS_CALLING_INPUT`, `SAMTOOLS_COMPOSITION_PILEUP` |
| `quay.io/biocontainers/htslib:1.22.1--h566b1c6_0` | bgzip, tabix 1.22.1 | `TABIX_BGZIPTABIX`, `HTSLIB_CALLED_VARIANTS`, `HTSLIB_COMPOSITION_COUNTS` |
| `quay.io/biocontainers/bwa-mem2:2.3--he70b90d_0` | bwa-mem2 2.3 | `BWAMEM2_INDEX` |
| `quay.io/biocontainers/mulled-v2-e5d375990341c5aef3c9aff74f96f66f65375ef6:8f3ad900103a4eb7fde71bb8b4841b1f18683f3f-0` | bwa-mem2 2.3 + samtools 1.22.1 | `BWAMEM2_MEM` (bwa-mem2 piped into `samtools sort`) |
| `quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:b411340b52d82a9c276d87c7a3dcffc880be762f-0` | minimap2 2.31 + samtools 1.23.1 | `MINIMAP2_ALIGN` (minimap2 piped into `samtools sort`) |
| `quay.io/biocontainers/mosdepth:0.3.14--h87be163_2` | mosdepth 0.3.14 | `MOSDEPTH` |
| `quay.io/biocontainers/ucsc-bedgraphtobigwig:482--hdc0a859_0` | bedGraphToBigWig 482 | `UCSC_BEDGRAPHTOBIGWIG` |
| `quay.io/biocontainers/jbrowse2:4.3.0--hdfd78af_0` | JBrowse CLI 4.3.0 | `JBROWSE_TEXT_INDEX` |
| `quay.io/biocontainers/freebayes:1.3.10--h3752d28_1` | FreeBayes 1.3.10 | `FREEBAYES_CALL` |
| `localhost/quickalign-utils:0.1.0` (local build) | Python 3.12.12 | `PREPARE_REFERENCE`, `DISPLAY_WINDOWS`, `WINDOW_COUNTS`, `DISPLAY_LEVEL`, `DISPLAY_SKIPPED`, `FREEBAYES_SUMMARY`, `FREEBAYES_PRODUCTS`, `COMPOSITION_SUMMARY`, `COMPOSITION_PRODUCTS`, `CHECK_READS`, `JBROWSE_CONFIG`, `JBROWSE_BUNDLE`, `ZIP_BUNDLE`, `MAPPING_SUMMARY`, `DUMP_SOFTWARE_VERSIONS` |

The digests of the BioContainers are in each module's `container` line under `modules/local/`. Each module runs one
tool from one image. Mulled images are used only where an aligner's SAM stream is piped straight into
`samtools sort`. `BWAMEM2_INDEX` and `BWAMEM2_MEM` carry the same bwa-mem2 build, so the index format always
matches. These bwa-mem2 images are labelled build 2.3 but currently self-report 2.2.1;
provenance records the executed version string and the pinned image.

No mulled image pairs minimap2 2.31 with samtools 1.22.1, so Nanopore BAMs are sorted by samtools 1.23.1, and
every other samtools step uses 1.22.1. A bundle's manifest lists the versions of only the tools that touched
its reference. A bundle with Nanopore tracks records `"samtools": "1.22.1, 1.23.1"`; an Illumina-only bundle
records `"1.22.1"`.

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
  score/strand/phase. On a contig with an `Is_circular=true` row (the GFF3 landmark), a feature that crosses the
  origin ends at its end position + the contig length, as the GFF3 spec requires: `1 <= start <= contig length`,
  `start <= end` and `end - start < contig length`. Directives before the first feature are kept, `##FASTA` and everything after it is dropped,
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
- **Optional GFF.** A reference with a GFF gets the annotation track and feature-name search. A reference with
  a blank `gff` (`plasmid` above) gets a bundle without them: no `annotation/` files, no `annotation` track, no
  Trix index, and `"annotation": null` in the manifest.
- **Mapping summary.** `<outdir>/summary/mapping_summary.tsv` has one row per (reference, assigned read group),
  references in reference-sheet order and read groups in samplesheet order. Its columns are `reference`, `bundle`,
  `track_id`, `label`, `technology`, `layout`, `mapped`, `total` and `mapped_percent` (two decimals, or `NA` when
  `total` is 0). Counts come from `samtools flagstat` with the quickalign 0.1.0 rule, the same numbers the bundle
  manifest records.

## Display tracks and coverage

JBrowse 4.3.0 cannot draw an alignment track when too many records fall in view. Its decoder aborts with
`RuntimeError: unreachable`, or the window runs out of memory. In tests on a 12,447 bp plasmid, a BAM failed
at about 3.2–4 million records in view, whatever the zoom. By default each read group gets three kinds of track; independent display skipping is described below.

- **Full** (`<label> (<layout>) · full`) is every alignment, exactly as the aligner wrote it
  (`alignments/<track>.bam`). Where a window holds more than `--display_ceiling` records, its name adds
  "dense regions will not render; use a display track". JBrowse shows an error panel in those regions at
  any zoom, and the track's circular-arrow retry icon restores it after you move elsewhere. Other regions
  of the same track work normally. The file stays complete for downloads and command-line tools.
- **Display** (`<label> (<layout>) · display ~1M/100 kb`) is a sampled copy that JBrowse can draw. Every
  reference is cut into windows: a contig of up to 100 kb is one window, and longer contigs get 110 kb
  windows every 10 kb. The pipeline counts every record overlapping each window, whatever its flags and
  including unmapped mates placed beside their mapped mate: the records `samtools view -c` returns for the
  window, which are the records JBrowse decodes. It does this in one pass over the coordinate-sorted BAM
  (`WINDOW_COUNTS`, `bin/qa_window_counts.py`), and counts each display BAM the same way. For each value of
  `--display_targets` that the track's densest window exceeds, it keeps each read with probability
  `target / densest` (`samtools view --subsample-seed`), so the densest window holds about `target` records.
  - Selection hashes the read name, so a kept read keeps its mate and its other alignments.
  - The same seed always selects the same reads.
  - Levels are nested: every read in the 500k track is also in the 1M track.
  - A target the track is already below produces no display track. The run fails if a sampled track still
    exceeds `--display_ceiling` in any window.
- **Coverage** (`<label> (<layout>) · coverage (all reads)`) is `coverage/<track>.bw` from mosdepth over the
  full BAM. It is per-base depth excluding unmapped, secondary, QC-fail and duplicate records; it counts
  overlapping mates once and does not count deletions (the same as `samtools depth -a -s`). A contig with no
  records has depth 0 throughout. One probability applies to a whole track, so a display track keeps its
  relative depths. To compare depth *between* read groups, use the coverage tracks.

**Coverage (all read groups)** overlays every read group's coverage as one line each, on a linear scale that
rescales to the view. When a very deep contig and ordinary contigs share the view, switch it to a log scale
from the track menu: **Score → Scale type → Log scale**.

**Default view:** the reference, the annotation, the coverage overlay, and the first read group's default
alignment track, at the first contig (up to 100 kb). The default track is the first `--display_targets`
level if it was built, otherwise the full BAM, which is then already below that target. "Max layout height
reached" on a deep alignment track is normal: JBrowse draws the rows that fit.

| Param | Default | Meaning |
|---|---|---|
| `display_targets` | `1000000` | Records per 100 kb window for each display level; comma-separated (or a YAML list) for several levels, e.g. `500000,1000000,2000000`. The first is the default view's level. |
| `display_ceiling` | `2500000` | No display track may exceed this in any window; every target must be below it. Tested safe in JBrowse Web and Desktop 4.3.0. |
| `display_seed` | `42` | Sampling seed. |

Changing only these params under `-resume` re-runs the sampling for new targets and rebuilds the bundles.
Alignments, window counts and coverage are reused.

## Outputs

```text
<outdir>/
  jbrowse/<prefix>.jbrowse/          # one per reference
  jbrowse/<prefix>.jbrowse.zip       # with --zip
  summary/mapping_summary.tsv        # one row per (reference, assigned read group): mapped/total
  pipeline_info/execution_{report,timeline,trace}_<stamp>.*, pipeline_dag_<stamp>.html, software_versions.yml
  intermediates/...                  # only with --save_intermediates (prepared references, BWA index, BAMs, read checks, display)
```

`<stamp>` is `--trace_report_suffix`, by default the launch time. With `--save_intermediates true`, the
intermediates are published as `intermediates/references/<reference id>/` (prepared FASTA, `.fai`,
`contigs.json`, sorted GFF, bgzipped GFF and `.tbi`, and `bwamem2/`), `intermediates/alignments/<reference id>/`
(`<track>.bam`, `.bam.bai` and `.flagstat.txt`) and `intermediates/read_checks/<track>.reads.json`.
`intermediates/display/<reference id>/` holds `<track>.windows.tsv` (contig, start, end and record count per
window), `<track>.<tag>.level.tsv`,
`display/<track>.<tag>.bam(.bai)`, the mosdepth outputs and `<track>.bw`.
`intermediates/references/<reference id>/<reference id>.windows.bed` holds the windows.

Each bundle (schema 3 by default; schema 4 when mixed analysis or display skipping is enabled):

```text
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

`manifest.json` records these shared fields (schema 4 additions are described under mixed observations below):
- the reference;
- the annotation, or `null`;
- the display policy: targets, ceiling, seed and window rules;
- for each read group, its files, its densest window, whether the full track is over the ceiling, the
  coverage semantics, and each display level: `built` (with its probability, record count and densest
  window) or `not_needed`;
- the default track;
- the versions of the tools that touched this reference;
- an inventory of every file with its size and SHA-256.

Every bundle is validated before it is published: `config.json` must be exactly what the manifest implies.
A reference without a GFF has no `annotation/` or `trix/` files, no annotation track and no text search.

**Existing output directories.** If `<outdir>/jbrowse` already holds any entry this run would not produce, the run
stops before any task starts with `ERROR: <outdir>/jbrowse already holds outputs this run would not produce: ...
Use a new --outdir or remove them.` The check does **not** keep different jobs apart. Any bundle (and ZIP) whose
name this run would produce is replaced, whichever run made it. Two experiments that share an outdir and produce
the same prefix (for example the default `--outdir results`, no `--sample_name`, and the same reference id)
therefore overwrite each other's bundles without warning. This is what lets a re-run of the same configuration
(for example with `-resume` after an assignment edit) update its own bundles. Give each experiment its own
`--outdir`, or a distinct `--sample_name`.

**Failed runs.** Each reference's bundle is built and published as soon as its own inputs are ready, so when a run
fails, bundles of references the failure did not touch may already be published. With `--zip`, a bundle directory
may have been replaced while its `.zip` was not: an older ZIP, or none, can sit beside a new directory. Treat every
output of a failed run as incomplete: fix the problem and rerun (for example with `-resume`) before using the
outdir.

## Parameters

Core parameters defined in `nextflow.config` (mixed-analysis and skip parameters are listed in the section below):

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
| `save_intermediates` | `false` | Publish prepared references, BWA indexes, BAMs, read checks and display-track files under `intermediates/`. Must be `true` or `false`. |
| `sort_memory` | `256M` | `samtools sort -m`, memory per sort worker thread. A samtools size: a positive integer with an optional `K`, `M` or `G`. |
| `display_targets` | `1000000` | Records per 100 kb window for each display level; comma-separated (or a YAML list) for several levels, e.g. `500000,1000000,2000000`. The first is the default view's level. Distinct positive integers, each below `display_ceiling`. See [Display tracks and coverage](#display-tracks-and-coverage). |
| `display_ceiling` | `2500000` | No display track may exceed this in any window; every target must be below it. A positive integer. |
| `display_seed` | `42` | Sampling seed (`samtools view --subsample-seed`). A non-negative integer. |
| `max_cpus` | `8` | Ceiling on any task's CPUs (`process.resourceLimits`). An integer `>= 2`. |
| `max_memory` | `32.GB` | Ceiling on any task's memory (`process.resourceLimits`). |
| `max_time` | `72.h` | Ceiling on any task's time (`process.resourceLimits`). |
| `trace_report_suffix` | launch time, `yyyy-MM-dd_HH-mm-ss` | Suffix of the `pipeline_info/` execution report, timeline, trace and DAG files. |

Parameter errors are reported before any task starts, for example `ERROR: --input is required (read-group
samplesheet, .csv or .tsv)`, `ERROR: --references and --fasta/--gff are mutually exclusive` or
`ERROR: --max_cpus must be an integer >= 2 (each aligner runs concurrently with samtools sort)`. The display
params fail with `ERROR: --display_targets must be one or more positive integers, comma-separated (e.g. 1000000 or
500000,1000000)`, `ERROR: --display_targets must not repeat a value`, `ERROR: every --display_targets value must be
below --display_ceiling (<ceiling>): <values>`, `ERROR: --display_ceiling must be a positive integer (records per
window)` or `ERROR: --display_seed must be a non-negative integer`. `--max_memory` and
`--max_time` are the exception, because the config parses them before any check runs. A malformed value such as
`--max_time 72` stops the launch with only `ERROR ~ Unable to parse config file: '.../nextflow.config'`, and the
cause is in `.nextflow.log`. A `--max_memory` without a unit, such as `32`, is read as bytes and leaves the tasks
with no memory limit, so always give a unit (`32.GB`).

## Resources

Each process has a resource label (`conf/base.config`, nf-core shape). The table shows first-attempt requests;
memory and time, and CPUs except for `process_single` and `process_mixed`, are multiplied by the attempt number:

| Label | CPUs | Memory | Time | Processes |
|---|---|---|---|---|
| `process_single` | 1 | 6 GB | 4 h | `PREPARE_REFERENCE`, `SAMTOOLS_FAIDX`, `TABIX_BGZIPTABIX`, `CHECK_READS`, `DISPLAY_WINDOWS`, `WINDOW_COUNTS`, `DISPLAY_LEVEL`, `DISPLAY_SKIPPED`, `FREEBAYES_SUMMARY`, `FREEBAYES_PRODUCTS`, `COMPOSITION_SUMMARY`, `COMPOSITION_PRODUCTS`, `UCSC_BEDGRAPHTOBIGWIG`, `JBROWSE_CONFIG`, `JBROWSE_TEXT_INDEX`, `ZIP_BUNDLE`, `MAPPING_SUMMARY`, `DUMP_SOFTWARE_VERSIONS` |
| `process_low` | 2 | 12 GB | 4 h | `SAMTOOLS_FLAGSTAT`, `SAMTOOLS_DISPLAY`, `MOSDEPTH`, `JBROWSE_BUNDLE` |
| `process_mixed` | 1 | 12 GB | 16 h | `FREEBAYES_CALL`, `SAMTOOLS_COMPOSITION_PILEUP` |
| `process_high` | 12 | 72 GB | 16 h | `BWAMEM2_INDEX`, `BWAMEM2_MEM`, `MINIMAP2_ALIGN` |

- **`resourceLimits`.** Every request is clamped to `--max_cpus`, `--max_memory` and `--max_time`. With the defaults
  (8 CPUs, 32 GB) an alignment task therefore gets 8 CPUs and 32 GB. Set the ceilings to what one task may use on
  your machine.
- **Retries.** A task killed with exit status 130-145, 104 or 175 (typically out of memory or time) is retried
  once with doubled requests (see the table), still clamped by the ceilings. Other failures stop the run after the running tasks
  finish; see [Failed runs](#outputs) for what that leaves in the outdir.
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

The initial view is described under
[Display tracks and coverage](#display-tracks-and-coverage); every other track is in the track selector.
`local.template.jbrowse` contains a bundle-root token, including
in text-index locations; `config.json` retains relative locations.

The generated `.local.jbrowse` contains absolute paths for its current location
and is deliberately excluded from manifest hashing and ZIP export. Resolvers
write through a temporary file and leave `config.json` unchanged. File sizes and
SHA-256 values in `manifest.json` record creation-time provenance; normal
availability checks do not recompute those hashes. ZIP export remains a separate
disk operation, including ZIP CRC verification.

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
| One BAM track per read group, the full data | Full BAM, display BAMs sampled below `--display_ceiling`, a coverage BigWig, and an all-read-group overlay (issue #2) |
| Bundle contract fixed (manifest schema 1) | Manifest schemas 3/4; schemas 1 and 2 are no longer written or validated |

## Testing

The test scripts, what each proves and where its artifacts go are described in [tests/README.md](tests/README.md).

## Optional mixed-population observations (0.4.0)

Enable `--mixed_population true` to analyze **each read-group/reference assignment independently** with
FreeBayes 1.3.10 pooled-continuous calling and a separate full-depth composition branch. Both use the
canonical full BAM; neither reads sampled display BAMs. Illumina single/paired/interleaved and ONT single
layouts are supported. Read groups, technologies and references are never pooled together. The default
is false; no caller or composition processes run while disabled.

`--skip_display_tracks true` independently bypasses SAMTOOLS_DISPLAY and DISPLAY_LEVEL. It retains the
canonical full BAM/index, density windows/counts, coverage, mapping summary and enabled mixed analyses.
DISPLAY_SKIPPED records one explicit skipped level per target. Targets must still be nonempty and below
the ceiling. With skipping false, existing built/not_needed behavior remains. For a dense first group,
skip mode opens reference, optional annotation and coverage initially; the full alignment remains selectable
but dense regions may fail to render. A non-dense first group's full alignment still opens initially.

| Parameter | Default | Accepted values |
|---|---:|---|
| `mixed_population`, `skip_display_tracks` | false | true/false, including explicit CLI false and YAML booleans |
| `mixed_min_mapping_quality` | 20 | integer 0–255 |
| `mixed_min_base_quality` | 20 | integer 1–93; zero would defeat proper-pair overlap suppression |
| `mixed_min_depth` | 20 | integer 1–2147483647 |
| `mixed_min_alt_count` | 5 | integer 1–2147483647 |
| `mixed_min_alt_fraction` | 0.05 | >0 and <=1, at most 12 fractional decimal places after trailing zeros |
| `mixed_min_alt_strand` | 0 | integer 0–2147483647, per ALT per strand; zero disables this acceptance rule |

All public parameters validate eagerly, even when mixed mode is disabled. Fractions accept trimmed decimal
strings or numeric configuration/YAML values: `0.0500`, `.05`, `5e-2` and numeric `0.05` become the canonical
string `"0.05"`; `1.0E-5` becomes `"0.00001"`. At most 64 input characters and exponents -1000..1000 are
accepted; nonfinite values, booleans, zero, values above one and `1e-13` fail. Invalid precision is never
rounded into range. An optional two-strand threshold is exposed because the library's strand balance is
unknown. There is no public arbitrary caller-arguments, maximum-depth, downsampling or skip-high-coverage option.
Conflicting custom `task.ext` overrides fail at module execution, potentially after alignment, rather than
being silently reported as the declared policy.

Both analysis branches exclude flags 1796 (unmapped, secondary, QC-fail, duplicate-marked) and **retain
supplementary alignments**. This retains segments crossing a linearized circular reference's origin.
Overlapping or chimeric segments can contribute more than once. These are alignment observations, not
independent molecule counts, genotype frequencies, or clone/cell abundances. No deduplication, circular
realignment, UMI inference or phasing is added. The canonical BAM is byte-unchanged. Only the derivative
calling BAM gets a safe single read group with ID and SM equal to `track_id`, preserving platform; native
VCF samples therefore use track IDs, with human labels retained in bundle metadata.

FreeBayes runs once per assignment with `--pooled-continuous --use-best-n-alleles 0 --haplotype-length 3`,
the declared MQ/BQ/depth/count/fraction thresholds, and no coverage cap. Derived acceptance requires native
FILTER PASS or dot, sufficient DP/AO, exact decimal AO/DP threshold, and the configured ALT strand counts.
**Filtered alternate-observation fraction (AO/DP); not a genotype frequency or clone abundance.** DP may include
observations of unreported alleles. Native INFO/AF and GT are not relabelled as observation fractions; QUAL
is site context only. The converter requires finite nonnegative decimal QUAL or dot, nonnegative integer
counts, RO+sum(AO)<=DP, and single-group SAF+SAR==AO. Native candidate arithmetic is FreeBayes's own floating
arithmetic; a downstream exact cutoff cannot rescue an allele not emitted natively. Complex event fractions
belong to that event. Their representation is retained, including non-minimal reference context.
**No accepted variants means none passed these calling rules; it does not mean no alternative observations
were present.** Caller mate handling is native FreeBayes behavior and need not equal composition counts.

Composition uses samtools 1.22.1 `mpileup -aa -A -B -d 0 -q MQ -Q BQ --ff 1796 --reverse-del`. BAQ is disabled;
no normal 8,000-depth cap or display sampling applies. `-d 0` removes the configured cap, not finite integer
or memory limits. The pinned htslib proper-pair overlap adjustment remains enabled: agreeing proper mates
sum qualities on a QNAME-hash-selected survivor (cap 200), nullifying the other; disagreeing mates keep the
higher-quality observation at truncated 0.8 times its quality, with hash selection for ties. The survivor
can fail BQ. Only proper pairs with mapped mates are eligible; anomalous pairs admitted by `-A` may count
both observations. Deletion mismatches adjust affected bases; reference skips do not follow that adjustment
path. Strand follows the surviving alignment, not an inferred molecule. See the
[samtools 1.22 manual](https://www.htslib.org/doc/1.22/samtools-mpileup.html) and the
[pinned overlap implementation](https://github.com/samtools/htslib/blob/1.22.1/sam.c#L5910).

**A/C/G/T fractions use the full BAM and the documented composition filters. No usable A/C/G/T observations
means missing composition, not reference-only.** The exact all-position table has 1-based coordinates and
forward/reverse counts for A/C/G/T/N, deletion gaps and reference skips. ACGT depth is the eight A/C/G/T
strand-column sum; N/DEL/SKIP are outside that denominator. Gap observations face BQ at the neighboring query
position, not an indel-event quality model. Insertion/deletion suffixes do not add reference-position counts;
this table is not an indel-frequency catalogue. Zero-coverage rows are explicit. Fractions have no interval
where ACGT depth is zero, while the depth BigWig contains zero there. Counts below caller minimum depth and
at uncalled positions are retained. BigWigs are floating browser summaries; the integer table is authoritative.
An entirely unusable assignment has counts/index and zero depth, no fraction files/track, and
`fraction_status=no_usable_bases`.

Mixed converters currently require DNA-IUPAC reference characters (case-insensitive A/C/G/T and ambiguity
symbols), although baseline structural FASTA validation also accepts characters such as U, X or '-'. Mixed
conversion rejects those other characters without tightening baseline reference preparation. Failure may
occur after alignment/pileup/calling. Separately, pinned FreeBayes source can reject X in the first 100
characters of a contig before summary; that native failure path is source-known, not runtime-tested here.
FreeBayes internally converts non-ACGTN reference symbols to N. An emitted REF containing that N where the
prepared FASTA contains R fails exact REF matching, **with or without a nearby variant**, and prevents that
assignment's reference bundle, including composition, from completing. There is no N wildcard, rewrite,
dropped record, successful skip, or blanket upfront rejection of DNA-IUPAC ambiguity. Literal FASTA N matches
native N: the mandatory native probe observes N>A and, near a variant, CN>TA,CA. Matching records may pass the
observation rules, but they describe unknown reference bases and do not establish mutation or a microbial
mixture. Only R and literal N have these native regression cases; no ambiguity-wide emission guarantee follows.

Both flags false writes the existing schema 3. Either flag true writes schema 4. Mixed-enabled bundles add,
for every group, `mixed/<track>/caller/{analysis.json,native.vcf,native.stderr.log,alleles.tsv.gz,accepted.vcf.gz,accepted.vcf.gz.tbi}`
and `mixed/<track>/composition/{analysis.json,counts.tsv.gz,counts.tsv.gz.tbi,depth.bw}` plus A/C/G/T.bw when
fractions are available. Native VCF/stderr and both metadata files are copied byte-for-byte. Original caller
sample/genotype/context remain available beside the derived sample-free, biallelic accepted VCF (QA_DP,
QA_RO, QA_AO, QA_AF, QA_SAF, QA_SAR and source ordinals). Products, indexes, settings, commands, image pins,
versions, source links and hashes travel in the bundle and ZIP with `save_intermediates=false`.
When true, only final product directories publish under `intermediates/mixed/<reference>/<track>/caller/`
and `.../composition/`; filtered BAMs and compressed pileups stay in work.

Select standard JBrowse tracks `<track>:variants`, `<track>:composition`, and `<track>:composition-depth`
under Mixed population / technology / label. These tracks do not open automatically. The four-line fraction
plot has fixed linear 0–1 scale. Variant labels show `REF→ALT · ALT <percent>%`, rounding the observed
QA_AF (AO/DP) to one decimal place, with `AO/DP <count>/<depth>` below. Literal alleles and IDs remain in
click details alongside all QA fields; long labels may be truncated by the native renderer. This percentage is an ALT
observation fraction, not genotype frequency, confidence or biological abundance. Download exact tables from the bundle;
`tabix -R query.bed mixed/<track>/composition/counts.tsv.gz` queries using a BED file, which also avoids
ambiguous region strings for contig names containing colons. The derived VCF has its own tabix index.
Use the existing resolver scripts after relocating the complete bundle; no custom plugin is required.

Changing display seed/targets/ceiling/skip leaves all analysis tasks cached and products byte-identical.
Changing caller depth/count/fraction leaves composition and the MQ-only caller input filter cached; changing
strand alone also leaves the native call cached. Surviving assignments remain cached after assignment edits.
Disabling mixed mode removes mixed tracks/files from newly published bundles and ZIPs; disabling display
skipping restores ordinary sampled/not-needed behavior. Branch versions stay with their own assignment;
there is no run-wide bundle barrier.

FreeBayes and pileup each request one CPU, 12 GB and 16 h initially (`process_mixed`); converters request one
CPU, 6 GB and 4 h. The existing retry policy and user resource ceilings clamp requests. Full-depth processing
scales with aligned bases and can consume substantial work storage. **Bacterial-genome ONT throughput for
single-threaded FreeBayes within 16 h is unknown.** A synthetic dense plasmid pass does not establish that
limit for whole bacterial genomes or the user's unknown depth. Actual current-SUP chemistry/basecaller,
library, depth and biological calibration remain unknown. Synthetic correctness is not rare-allele detection,
accuracy, calibrated confidence, or clone inference. See the [research decision](docs/research/2026-10-06-mixed-population-callers.md)
and [verification recipes](tests/README.md). Desktop 4.3.0 acceptance is a separate release gate; Web rendering
does not establish Desktop behavior.

## License

[MIT License](LICENSE)
