# quickalign

## Overview

quickalign is a Nextflow DSL2 pipeline. It aligns Illumina and Oxford Nanopore read groups to explicitly
assigned references and publishes **one portable JBrowse 2 Desktop bundle per reference**.

- A read-group samplesheet (`--input`) lists the reads. Its `reference` column assigns each read group to a
  reference, and a read group can be assigned to several references.
- A reference samplesheet (`--references`) lists the references, each with an optional GFF. The single-reference
  shortcut `--fasta` (with an optional `--gff`) replaces it.
- An optional [groups samplesheet](#groups-samplesheet) arranges coverage lines into named overlays so you can
  compare samples across conditions or within a group.
- Coverage can be scaled per million mapped reads, or by your own [scale factors](#supplied-scale-factors) (TMM,
  spike-in or any other method).
- Illumina read groups are aligned with minimap2 (`-x sr -B4`) and Nanopore read groups with minimap2
  (`-x map-ont`). BWA-MEM2 remains available for Illumina with `--illumina_aligner bwa-mem2`; see
  [Illumina aligner](#illumina-aligner). Every BAM is coordinate-sorted and indexed with samtools. Each read
  group is aligned only to the references it is assigned to.
- Each reference gets a relocatable bundle, `<outdir>/jbrowse/<prefix>.jbrowse`. It holds:
  - the reference and its annotation (when a GFF was given);
  - per assigned read group: the full BAM, full-data coverage BigWigs, and sampled **display** BAMs that
    JBrowse can draw however deep the data is;
  - an all-read-groups overlay for each available coverage form and any groups overlays for that reference;
  - resolver scripts for JBrowse Desktop.
- Every FASTQ, FASTA and GFF is validated before it is aligned or bundled, and any invalid, truncated or corrupt
  input fails the run.

It replaces the quickalign 0.1.0 CLI and Streamlit tool (`jt-dockerfiles/CLI_tools/quickalign` at `d9cea0f`).
It has no UI. Version 0.5.0 adds stranded and scaled coverage, grouped overlays and RNA-seq defaults.
Version 0.5.1 adds supplied scale factors and colours GFF features by strand.
The portable bundle uses manifest schema 5. Version 0.4.0 changed the default Illumina aligner from BWA-MEM2
to minimap2 and added `--skip_display_tracks`. See [Differences from quickalign 0.1.0](#differences-from-quickalign-010).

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
| `quay.io/biocontainers/samtools:1.22.1--h96c455f_0` | samtools 1.22.1 | `SAMTOOLS_FAIDX`, `SAMTOOLS_FLAGSTAT`, `SAMTOOLS_DISPLAY` |
| `quay.io/biocontainers/htslib:1.22.1--h566b1c6_0` | bgzip, tabix 1.22.1 | `TABIX_BGZIPTABIX` |
| `quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:b411340b52d82a9c276d87c7a3dcffc880be762f-0` | minimap2 2.31 + samtools 1.23.1 | `MINIMAP2_ALIGN` (minimap2 piped into `samtools sort`; Illumina and Nanopore) |
| `quay.io/biocontainers/bwa-mem2:2.3--he70b90d_0` | bwa-mem2 2.3 | `BWAMEM2_INDEX` (only with `--illumina_aligner bwa-mem2`) |
| `quay.io/biocontainers/mulled-v2-e5d375990341c5aef3c9aff74f96f66f65375ef6:8f3ad900103a4eb7fde71bb8b4841b1f18683f3f-0` | bwa-mem2 2.3 + samtools 1.22.1 | `BWAMEM2_MEM` (bwa-mem2 piped into `samtools sort`; only with `--illumina_aligner bwa-mem2`) |
| `quay.io/biocontainers/mosdepth:0.3.14--h87be163_2` | mosdepth 0.3.14 | `MOSDEPTH`, `MOSDEPTH_STRAND_PASSES` |
| `quay.io/biocontainers/ucsc-bedgraphtobigwig:482--hdc0a859_0` | bedGraphToBigWig 482 | `UCSC_BEDGRAPHTOBIGWIG` for all coverage products |
| `quay.io/biocontainers/jbrowse2:4.3.0--hdfd78af_0` | JBrowse CLI 4.3.0 | `JBROWSE_TEXT_INDEX` |
| `localhost/quickalign-utils:0.1.0` (local build) | Python 3.12.12 | `PREPARE_REFERENCE`, `DISPLAY_WINDOWS`, `WINDOW_COUNTS`, `DISPLAY_LEVEL`, `DISPLAY_SKIPPED`, `CHECK_READS`, `MERGE_STRAND_DEPTH`, `SCALE_COVERAGE`, `JBROWSE_CONFIG`, `JBROWSE_BUNDLE`, `ZIP_BUNDLE`, `MAPPING_SUMMARY`, `DUMP_SOFTWARE_VERSIONS` |

The digests of the BioContainers are in each module's `container` line under `modules/local/`. Each module runs one
tool from one image. Mulled images are used only where an aligner's SAM stream is piped straight into
`samtools sort`. `BWAMEM2_INDEX` and `BWAMEM2_MEM` carry the same bwa-mem2 build, so the index format always
matches. That build is packaged as 2.3 but prints `2.2.1` as its version, so manifests and
`software_versions.yml` record `bwa-mem2: 2.2.1`; the pinned image is what identifies it.

No mulled image pairs minimap2 2.31 with samtools 1.22.1, so BAMs aligned by minimap2 are sorted by samtools
1.23.1, and every other samtools step uses 1.22.1. A bundle's manifest lists the versions of only the tools
that touched its reference. A bundle with a minimap2 track records `"samtools": "1.22.1, 1.23.1"`; a bundle
whose only tracks are Illumina groups aligned with `--illumina_aligner bwa-mem2` records `"1.22.1"`.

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

Paths given as parameters (`--input`, `--references`, `--fasta`, `--gff`, `--groups`, `--scale_factors`, `--outdir`)
resolve against the launch directory. Paths inside a samplesheet resolve against that samplesheet's directory.

The built-in test data runs with `-profile test,docker` (three references) or `-profile test_single_reference,docker`.

**Resuming.** A bare `-resume` resumes the most recent session launched from the current directory. That is
another reason to give each run its own directory: a run launched in between becomes the one that `-resume` picks
up. Under `-resume`, reference preparation, any BWA indexing, read checks and every alignment whose inputs did not
change stay cached, even when read-group assignments change. They also stay cached when `--sample_name` changes,
but only with a new `--outdir`: a new prefix renames every bundle, and in the same outdir the old bundles count as
outputs this run would not produce, so the run stops (see [Existing output directories](#outputs)).
Equivalent explicit coverage settings and the RNA-seq preset share cached tasks. A groups edit rebuilds only
the bundles whose overlay definitions change, reusing alignments and coverage.
Changing an assigned factor rebuilds its scaled streams and the affected reference's bundle. Equivalent
decimal spellings and changes to unused rows reuse the cached results.

**Boolean parameters.** On the command line, Nextflow 26 passes values as strings. quickalign compares `--zip` and
`--save_intermediates` with the text `true`, so all of these work as expected:

| Command line | Meaning |
|---|---|
| `--zip` or `--zip true` | on |
| `--zip false`, or omitted | off |
| `--zip yes` | error: `--zip must be true or false` |

In a parameters file, use YAML booleans (`zip: true`, `save_intermediates: false`).

### RNA-seq coverage with groups

This workflow assumes unspliced transcripts. All alignment is unspliced.

List both references in `references.csv` and use their IDs in `reads.csv` to assign the Illumina and Nanopore
read groups. If your labels are `group1`, `group2` and `ont`, copy [the example groups sheet](assets/samplesheets/groups.csv)
to `groups.csv` in the launch directory. For a forward-stranded Illumina library, run this command.

```bash
nextflow run /path/to/quickalign/main.nf -profile docker \
    --input reads.csv --references references.csv --groups groups.csv \
    --rnaseq true --strandedness forward --zip true --outdir results/rnaseq
```

Or save the same settings in `rnaseq.yaml` and run `/path/to/quickalign/run.sh rnaseq.yaml` from that directory.

```yaml
input: reads.csv
references: references.csv
groups: groups.csv
rnaseq: true
strandedness: 'forward'
zip: true
outdir: results/rnaseq
```

The preset scales each sample by its mapped reads. When a few genes take up much of a library, the other genes then
look lower than they are. To correct for that, add a table of [scale factors](#supplied-scale-factors) with
`--scale_factors scale_factors.csv`, or `scale_factors: scale_factors.csv` in the YAML file.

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
  - `annotation` and `overlay` are reserved for the built-in annotation track and all-samples coverage IDs.
    For example, `Annotation` gets `annotation-2` and `Overlay!` gets `overlay-2`. The same IDs apply to
    every assigned reference.

  A read group therefore has the same track ID and BAM name in every bundle.
- Within a bundle, tracks follow the same first-appearance order, restricted to that reference's read groups.
- Each read group's FASTQ is checked once (`CHECK_READS`), however many references it goes to.
- FASTQ suffixes are `.fastq`, `.fq`, `.fastq.gz` or `.fq.gz`. The two mates must not be the same file.
- A UTF-8 BOM, CRLF line endings and blank lines are tolerated.

### Groups samplesheet

`--groups` takes an optional CSV or TSV with the header `overlay,group,label`. Fill in all three fields on each row. The shipped example uses these rows.

```text
overlay,group,label
Replicates,Illumina,group1
Replicates,Illumina,group2
Comparison,Illumina,group1
Comparison,Nanopore,ont
```

- `overlay` names a coverage track. Overlay order and member order follow first appearance in the sheet.
- `group` sets the hue. Each member gets a shade of that hue. Colours stay the same across overlays and
  references and repeat after eight hues or four shades.
- `label` must match a read-group label from `--input`, including case and surrounding spaces. Quickalign trims
  surrounding spaces from overlay and group names and keeps their case and internal text.
- List a label once per overlay. It can appear in another overlay with the same or a different group. The
  legend uses `label · group`, which must be unique within the overlay.

Each bundle opens the overlays that have members assigned to its reference. Overlays with one member still appear.
When none apply, the bundle opens its all-read-groups overlay.

### Scale-factor table

`--scale_factors` takes an optional CSV or TSV of multipliers, one row per read group. See
[Supplied scale factors](#supplied-scale-factors).

### Paths and quoting

- **Relative paths** in either samplesheet resolve against **that samplesheet's own directory**, as in the old
  tool, not against the launch directory. Absolute paths and URLs (anything containing `://`) are used as given.
  A missing file fails with `ERROR: ... not found or not a regular file: <path> (relative paths resolve against
  <samplesheet directory>)`.
- **CSV quoting.** In any `.csv` sheet, quote a field that contains a comma with `"`, for example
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
  error (`no read groups are assigned to reference(s) ...`). With `--illumina_aligner bwa-mem2`, BWA-MEM2
  indexes only references that receive at least one Illumina read group, so a Nanopore-only reference is never
  BWA-indexed. With the default aligner nothing is BWA-indexed.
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
- **Optional GFF.** A reference with a GFF gets the annotation track and feature-name search. The annotation track shows
  plus-strand features in red, minus-strand features in blue and unstranded features in grey, with JBrowse's default
  colour for UTRs. A reference with a blank `gff` (`plasmid` above) gets a bundle without them: no
  `annotation/` files, no `annotation` track, no Trix index, and `"annotation": null` in the manifest.
- **Groups across references.** The groups sheet refers to labels from the read sheet. An overlay includes the
  members assigned to the bundle's reference, using their colours from the full groups sheet.
- **Mapping summary.** `<outdir>/summary/mapping_summary.tsv` has one row per (reference, assigned read group),
  references in reference-sheet order and read groups in samplesheet order. Its columns are `reference`, `bundle`,
  `track_id`, `label`, `technology`, `layout`, `mapped`, `total` and `mapped_percent` (two decimals, or `NA` when
  `total` is 0). Counts come from `samtools flagstat` with the quickalign 0.1.0 rule, the same numbers the bundle
  manifest records.

## Illumina aligner

| `--illumina_aligner` | Command | When to use it |
|---|---|---|
| `minimap2` (default) | `minimap2 -ax sr -B4` | Always, unless you need BWA-MEM2 output specifically. |
| `bwa-mem2` | `bwa-mem2 mem` after `bwa-mem2 index` | To reproduce 0.3.0 alignments or compare the two. Read the limitation below first. |

Nanopore read groups always use `minimap2 -ax map-ont`; the option does not affect them. Each read group's
manifest entry records what aligned it in `preset` (`minimap2 sr -B4`, `bwa-mem2 mem` or `minimap2 map-ont`).

**How the layouts reach minimap2.**
- `paired`: both files are given, and the reads are paired in file order.
- `interleaved`: the one file is given and minimap2's short-read mode pairs adjacent reads by name.
- `single`: `--frag=no` is added, so two adjacent reads that happen to share a name are not treated as a pair.
- minimap2 groups a fragment by read name, for two files as well. Two consecutive pairs with the same name
  would become one four-read fragment with wrong mate flags, so `CHECK_READS` fails a `paired` or `interleaved`
  read group in which consecutive pairs share a read name (`Read pairs N and N+1 in <track> have the same read
  name`), whichever aligner is selected. After sorting, both aligners scan each paired or interleaved BAM and
  fail if any record lacks the paired flag or fails to carry exactly one mate flag. This BAM scan also runs
  with stranded coverage off.

**Why BWA-MEM2 is no longer the default.** The pinned BWA-MEM2 build places some reads at the wrong position. A
read whose true start is within the first few bases of a contig, but not at base 1, can be reported at position 1
with a full-length match and mapping quality 60, although it mismatches the reference there almost everywhere.
On the 12,447 bp test plasmid this happens to every forward read starting at bases 2–11. Which starts are
affected depends on the reference, so masking a fixed interval does not fix it. `tests/mapper.sh` reproduces the
defect and checks that the default aligner places the same reads correctly. If you select `bwa-mem2`, expect
false mismatches piled up at the start of each contig, and do not use those alignments to judge variation there.

**Circular references.** Every reference is aligned as a linear sequence. On a circular plasmid or genome, reads
that span the origin are clipped or split at the ends of the contig, and coverage dips there. quickalign is for
quick visualization and accepts this; it does not rotate references or stitch alignments across the origin.

Changing `--illumina_aligner` under `-resume` re-runs the Illumina alignments and everything built from them.
Reference preparation, read checks and Nanopore alignments are reused.

## Display tracks and coverage

JBrowse 4.3.0 cannot draw an alignment track when too many records fall in view. Its decoder aborts with
`RuntimeError: unreachable`, or the window runs out of memory. In tests on a 12,447 bp plasmid, a BAM failed
at about 3.2–4 million records in view, whatever the zoom. So each read group gets three kinds of track
(the display tracks can be left out; see [Skipping display tracks](#skipping-display-tracks)).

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
- **Unstranded coverage** (`<label> (<layout>) · coverage (all reads)`) is `coverage/<track>.bw`.
  Pinned mosdepth counts CIGAR-aligned bases in the full BAM. Mask 1796 excludes unmapped, secondary,
  QC-fail and duplicate records. Eligible supplementary alignments count individually. mosdepth
  corrects overlaps between eligible primary proper mates on the same contig. Nonproper overlaps count
  twice. With contained proper mates, this version can undercount bases beyond the shorter mate. A
  deletion contributes zero aligned bases from its read, and the other mate can still cover those
  bases. A contig with no records has depth zero. The pipeline fixture cross-checks its unstranded
  BigWigs with `samtools depth -aa -s`.

**Coverage (all read groups)** overlays the unstranded BigWigs when all groups have them. It starts on a
linear scale that rescales to the view. Use **Score → Scale type → Log scale** for raw unstranded depth when
very deep and ordinary contigs share the view.

**Default view.** The first contig opens at up to 100 kb, with the reference, optional annotation, coverage
overlays and the first read group's default alignment track. With a groups sheet, its overlays open in
place of the all-samples overlay. The all-samples overlays stay in the track selector. When the groups
sheet lists no members for a reference or you omit the sheet, that reference opens the first available
all-samples form in this order (raw unstranded, raw stranded, scaled unstranded, scaled stranded).

Each groups overlay prefers scaled coverage when available and uses the stranded form when any of its
members have it. With both modes set to `add`, the no-sheet default opens raw unstranded coverage, while the
groups overlays open scaled coverage, signed where available. A signed overlay labels Illumina lines
with `+` and `−` and same-unit unstranded Nanopore lines with `±`.

The alignment default is the first `--display_targets` level if it was built, or the full BAM when that
BAM is already at or below the target. "Max layout height reached" means JBrowse draws the rows that fit.

| Param | Default | Meaning |
|---|---|---|
| `display_targets` | `1000000` | Records per 100 kb window for each display level; comma-separated (or a YAML list) for several levels, e.g. `500000,1000000,2000000`. The first is the default view's level. |
| `display_ceiling` | `2500000` | No display track may exceed this in any window; every target must be below it. Tested safe in JBrowse Web and Desktop 4.3.0. |
| `display_seed` | `42` | Sampling seed. |
| `skip_display_tracks` | `false` | Build no display tracks; see below. |

Changing only these params under `-resume` re-runs the sampling for new targets and rebuilds the bundles.
Alignments, window counts and coverage are reused.

### Skipping display tracks

`--skip_display_tracks true` builds no sampled display BAMs. `SAMTOOLS_DISPLAY` and `DISPLAY_LEVEL` do not run;
`DISPLAY_SKIPPED` records each `--display_targets` level as `skipped` instead. Everything else is unchanged: the
full BAM of every read group, the window counts, the coverage BigWigs and the coverage overlays are all produced.
Use it when coverage is enough and the sampling time or the extra BAMs are not wanted.

- The bundle has no `alignments/display/` directory, and each read group has only its full and coverage tracks.
- An over-ceiling full track is named "… dense regions will not render; sampled display tracks disabled; use
  coverage". JBrowse still cannot draw it in those regions.
- **Default view.** The first read group's full BAM opens only when its densest window is at or below the first
  `--display_targets` value, which is where a normal run opens the full BAM as well. Above that, the view opens
  with the reference, optional annotation and the selected coverage overlays, and the manifest's `default_track_id` is
  `null`. A dense full BAM is never opened in place of the display track that was not built; it stays available
  in the track selector.
- `--display_targets`, `--display_ceiling` and `--display_seed` are still validated and recorded, so the targets
  must still be given and stay below the ceiling.
- Turning it off again under `-resume` runs the sampling; alignments, window counts and coverage are reused.

### RNA-seq preset

`--rnaseq true` selects scaled coverage in `replace` mode. Set `--strandedness` explicitly to `forward`,
`reverse` or `none`, including for Nanopore-only runs. The preset selects stranded coverage in `replace`
mode for `forward` or `reverse`, and `off` for `none`. Explicit coverage values take precedence, including
`'off'` left over in an older params file. Set `--groups`, `--illumina_aligner` and
`--skip_display_tracks` separately.

The preset assumes unspliced transcripts. All alignment is unspliced.

### Stranded Illumina coverage

Set `--strandedness forward` or `--strandedness reverse` to match the library. Then choose
`--stranded_coverage add` to keep the unstranded BigWig and add a mirrored track, or
`--stranded_coverage replace` to publish the mirrored track for Illumina. With the preset off the defaults are
`--strandedness none --stranded_coverage off`. Use quoted strings in YAML, for example
`stranded_coverage: 'off'`.

| Layout | Forward library | Reverse library |
|---|---|---|
| Single-end | Forward alignments above zero and reverse alignments below zero | Reverse alignments above zero and forward alignments below zero |
| Paired or interleaved | Read 1 forward places a proper pair above zero. Read 1 reverse places it below zero. | Read 1 reverse places a proper pair above zero. Read 1 forward places it below zero. |

A proper read 2 follows the orientation recorded for its mate. For a nonproper read 2, including one
with an unmapped mate, the method uses the opposite of read 2's own orientation. A nonproper read 1
uses its own orientation. Proper-pair correlation assumes mapper-consistent mate flags and a unique
QNAME for each template. Reused template names or contradictory mate flags can change the reported
depths. The current genomic aligner presets are unspliced.

The signed files are `coverage/plus/<track>.bw` and `coverage/minus/<track>.bw`. Both back one
`<track>:coverage-stranded` track with positive plus and negative minus depth on a linear scale.
Local autoscaling can put the largest plateaus on the top or bottom plot border.
**Stranded coverage (all read groups)** overlays plus (+) and minus (−) Illumina depth, with one
unstranded line (±) for each Nanopore group in the overlay's units. Nanopore-only bundles use unstranded coverage.

The paired method (`mosdepth-subtraction-v1`) makes four serial scans of the original BAM in addition
to unstranded depth. The single-end method (`mosdepth-orientation-v1`) uses two additional scans.
At the counting seam, `plus + |minus| = unstranded` always holds in integers. BigWig stores binary32
scores. The equality holds exactly in published raw BigWigs at loci with unstranded depth at most
2^24 (16,777,216). Raw depths above that threshold can round.
The manifest records the method, masks,
arithmetic and selected library. An overlapping read 2 that sorts first or ties its mate can remain
in a component's mate table until the end of its contig.

In the phase 1 baseline, the two four-million-pair fixtures took 4.464× and 3.078× the unstranded scan
time. Peak scan RSS was 54,411,264 and 106,512,384 bytes. The 25-million-row merge pilot processed
318,384 input rows per second with 19,861,504 bytes of peak RSS, projecting about 26 minutes for
500 million input rows.
The reproducible benchmark commands and retained metrics are described in [tests/README.md](tests/README.md).

### Scaled coverage

Set `--scaled_coverage add` to publish scaled copies alongside the selected raw coverage forms, or
`--scaled_coverage replace` to publish only the corresponding scaled forms. The default is
`--scaled_coverage off` with the preset off. The option applies to both technologies and works with every stranded mode.
In YAML, quote values such as `scaled_coverage: 'off'`.

By default each reference and read-group pair has its own denominator `N`. The pipeline reads the QC-passed
**primary mapped** count from samtools flagstat and requires zero QC-passed primary duplicates.
`N` counts primary mapped QC-passing nonduplicate **read records** in that BAM (exclude flags 3844).
A pair with both ends qualifying contributes two. Depth excludes flags 1796 and can include
supplementary alignments. The same `N` serves the total and both signs. At `N=0` every selected scaled
score is zero, including depth from supplementary alignments. The manifest records `n` and an
informational `factor` of `1000000 / n`, or `null` at zero. This scaling does not correct for rRNA or
other composition effects. Use [supplied scale factors](#supplied-scale-factors) for that.

Each stored score is depth x 10^6 / N, rounded to binary64 and then to the binary32 BigWig stores. For N < 2^29 reads this is the binary32 nearest the exact quotient. Scaled plus, minus and unstranded scores are rounded independently, so plus + |minus| matches unstranded only to binary32 precision.

| Form | BigWigs | Individual track ID | Overlay ID |
|---|---|---|---|
| Scaled unstranded | `coverage/scaled/<track>.bw` | `<track>:coverage-scaled` | `overlay:coverage-scaled` |
| Scaled stranded | `coverage/scaled/plus/<track>.bw`, `coverage/scaled/minus/<track>.bw` | `<track>:coverage-stranded-scaled` | `overlay:coverage-stranded-scaled` |

Scaled titles include **depth per million mapped reads** by default and **depth × supplied scale factor** with
a factor table. Keep the signed displays linear to show both signs. An unstranded overlay exists when every
group has an unstranded product in that unit. A signed overlay includes the Illumina signs and one
same-unit unstranded line per Nanopore group.

### Supplied scale factors

Use `--scale_factors` to apply factors computed elsewhere, such as TMM or spike-in factors. Each raw depth is
**multiplied** by its factor. The factor replaces `10^6 / N`, and is not applied on top of it. One factor serves the
total and both signs. A table covers either whole labels or separate references:

```text
label,scale_factor
group1,0.0412
group2,0.0387
ont,1.25
```

```text
reference,label,scale_factor
strainA,group1,0.0412
plasmid,group1,0.0500
strainB,group2,0.0387
strainA,ont,1.25
```

```bash
nextflow run /path/to/quickalign/main.nf -profile docker \
    --input reads.csv --references references.csv --scale_factors scale_factors.csv \
    --rnaseq true --strandedness forward --outdir results/rnaseq
```

Without `--rnaseq`, also set `--scaled_coverage add` or `--scaled_coverage replace`. A table with scaling off is an
error.

| Source of the factors | `scale_factor` for each sample |
|---|---|
| edgeR TMM | `1e6 / (lib.size * norm.factors)`, both from the same `DGEList` |
| DESeq2 | `1 / sizeFactor` |
| Any method that gives a divisor | `1 / divisor` |

quickalign does not check the factors and cannot detect an inverted table. As a check, samples of similar
composition should get smaller factors the deeper they are sequenced. Only the ratios between factors matter when
comparing samples. Multiplying every factor by the same number changes the axis scale.

- The header must be exactly `label,scale_factor` or `reference,label,scale_factor`. From R, write the table with
  `write.csv(table, "scale_factors.csv", row.names = FALSE)`.
- With the two-column header, a factor applies to its label on every reference the label is assigned to.
- Labels must match `--input` exactly, including case and surrounding spaces. Reference IDs must match too.
- Every read group on every reference needs a factor, Nanopore groups included. A missing one stops the run before
  any task starts.
- Rows for labels or references outside the run are ignored, so one table can serve several runs. They must still be
  well formed and unique.
- A factor is a plain or scientific decimal from `1e-12` to `1e12` inclusive.

Scaled titles then read **depth × supplied scale factor**. In JBrowse, **About track** on an individual scaled track shows its
factor, and the manifest records it. Each stored score is depth x the factor, rounded to binary64 and then to the
binary32 BigWig stores. See the [example table](assets/samplesheets/scale_factors.csv).

## Outputs

```text
<outdir>/
  jbrowse/<prefix>.jbrowse/          # one per reference
  jbrowse/<prefix>.jbrowse.zip       # with --zip
  summary/mapping_summary.tsv        # one row per (reference, assigned read group): mapped/total
  pipeline_info/execution_{report,timeline,trace}_<stamp>.*, pipeline_dag_<stamp>.html, software_versions.yml
  intermediates/...                  # only with --save_intermediates (prepared references, any BWA index, BAMs, read checks, display)
```

`<stamp>` is `--trace_report_suffix`, by default the launch time. With `--save_intermediates true`, the
intermediates are published as `intermediates/references/<reference id>/` (prepared FASTA, `.fai`,
`contigs.json`, sorted GFF, bgzipped GFF and `.tbi`, and `bwamem2/` with `--illumina_aligner bwa-mem2`), `intermediates/alignments/<reference id>/`
(`<track>.bam`, `.bam.bai` and `.flagstat.txt`) and `intermediates/read_checks/<track>.reads.json`.
`intermediates/display/<reference id>/` holds `<track>.windows.tsv` (contig, start, end and record count per
window), `<track>.<tag>.level.tsv`,
`display/<track>.<tag>.bam(.bai)`, the unstranded mosdepth outputs and the BigWigs selected for publication.
Raw signed BigWigs are in `plus/` and `minus/` under that display directory. Scaled BigWigs and their
`<track>.bedgraph.gz` inputs are in `scaled/`, `scaled/plus/` or `scaled/minus/`.
`intermediates/references/<reference id>/<reference id>.windows.bed` holds the windows.

Each bundle (manifest schema 5):

```text
<prefix>.jbrowse/
  config.json  local.template.jbrowse  manifest.json  README.txt  README.html
  resolve-local.sh  resolve-local.ps1  resolve-local.cmd
  reference/assembly.fasta  reference/assembly.fasta.fai
  annotation/features.gff3.gz  annotation/features.gff3.gz.tbi       # only with a GFF
  trix/assembly.ix  trix/assembly.ixx  trix/assembly_meta.json        # only with a GFF
  alignments/<track>.bam  alignments/<track>.bam.bai  alignments/<track>.flagstat.txt
  alignments/display/<track>.<tag>.bam  alignments/display/<track>.<tag>.bam.bai   # built levels only; none with --skip_display_tracks
  coverage/<track>.bw                                           # raw unstranded
  coverage/plus/<track>.bw  coverage/minus/<track>.bw            # raw stranded
  coverage/scaled/<track>.bw                                    # scaled unstranded
  coverage/scaled/plus/<track>.bw  coverage/scaled/minus/<track>.bw  # scaled stranded
```

`manifest.json` (`schema_version: 5`) records:
- the reference;
- the annotation, or `null`;
- the display policy: targets, ceiling, seed, `skip_display_tracks` and window rules;
- for each read group, its files, the aligner `preset`, its densest window, whether the full track is over the
  ceiling, the coverage semantics, and each display level: `built` (with its probability, record count and
  densest window), `not_needed`, or `skipped` (every level, with `--skip_display_tracks`);
- the default track (`null` when a skipped bundle's full BAM is too dense to open by default);
- the run parameters, including `illumina_aligner`, `skip_display_tracks`, `strandedness`,
  `stranded_coverage` and `scaled_coverage`;
- the available `coverage_overlay_track_ids`, along with each read group's selected
  `coverage.unstranded`, `coverage.stranded`, `coverage.unstranded_scaled` and `coverage.stranded_scaled`
  records, and a `coverage_scaling` record when scaling is on. The record has `n`, `factor`, `unit`
  and `method` by default. With a factor table it has `source: "supplied"`, `factor`, `unit` and `method`,
  and each individual scaled track carries the factor as `metadata.scaleFactor`;
- `grouped_overlays`, the overlays for this reference in sheet order, with each member's track ID, group
  and colour. An empty list means the all-samples default opens;
- the versions of the tools that touched this reference;
- an inventory of every file with its size and SHA-256.

Every bundle is validated before publication. The validator allows up to 16 MiB each for the manifest,
portable config and localized template, including manifests with multiple coverage forms per group.
It checks the selected coverage inventory,
portable config, localized template and manifest together. It accepts schema 5 and rejects duplicate JSON fields
or track IDs. Keep `coverage/` limited to the selected products. Extra files there, including hidden files,
fail validation.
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

Every parameter defined in `nextflow.config`:

| Parameter | Default | Meaning |
|---|---|---|
| `input` | `null` (required) | Read-group samplesheet (`.csv`, or `.tsv` for tab-separated): `label,technology,layout,read1,read2,reference`. |
| `references` | `null` | Reference samplesheet (`.csv`/`.tsv`): `id,fasta,gff`, `gff` may be blank. One bundle per row. Mutually exclusive with `fasta`/`gff`. |
| `groups` | `null` | Optional groups samplesheet (`.csv`/`.tsv`) with `overlay,group,label`. |
| `fasta` | `null` | Single-reference shortcut: a plain (uncompressed) FASTA. Required when `references` is not given. |
| `gff` | `null` | Optional GFF/GFF3, optionally `.gz`, for `fasta`. |
| `sample_name` | `null` | Optional bundle prefix: bundles are named `<sample_name>_<reference id>.jbrowse`. Must match `^[A-Za-z0-9][A-Za-z0-9_.-]*$`. |
| `outdir` | `results` | Output directory. |
| `publish_dir_mode` | `copy` | Nextflow `publishDir` mode for every published file. Must be `copy`: `move` takes away outputs that later tasks still read, and the link modes publish links into `work/`, so bundles would not be relocatable. |
| `zip` | `false` | Also publish `<prefix>.jbrowse.zip` for each bundle. Must be `true` or `false`. |
| `save_intermediates` | `false` | Publish prepared references, any BWA indexes, BAMs, read checks and display-track files under `intermediates/`. Must be `true` or `false`. |
| `illumina_aligner` | `minimap2` | Aligner for Illumina read groups: `minimap2` (`-x sr -B4`) or `bwa-mem2`. Nanopore always uses minimap2 `-x map-ont`. See [Illumina aligner](#illumina-aligner). |
| `sort_memory` | `256M` | `samtools sort -m`, memory per sort worker thread. A samtools size: a positive integer with an optional `K`, `M` or `G`. |
| `display_targets` | `1000000` | Records per 100 kb window for each display level; comma-separated (or a YAML list) for several levels, e.g. `500000,1000000,2000000`. The first is the default view's level. Distinct positive integers, each below `display_ceiling`. See [Display tracks and coverage](#display-tracks-and-coverage). |
| `display_ceiling` | `2500000` | No display track may exceed this in any window; every target must be below it. A positive integer. |
| `display_seed` | `42` | Sampling seed (`samtools view --subsample-seed`). A non-negative integer. |
| `skip_display_tracks` | `false` | Build no sampled display BAMs; full BAMs and coverage are still produced. Must be `true` or `false`. See [Skipping display tracks](#skipping-display-tracks). |
| `rnaseq` | `false` | Use RNA-seq coverage defaults when true. |
| `strandedness` | `none` with the preset off | Illumina library direction. Set it explicitly when `rnaseq` is `true`. Use `forward` or `reverse` with stranded coverage. |
| `stranded_coverage` | `off` or `replace` with the preset and a stranded library | Use `add` for unstranded and mirrored Illumina coverage or `replace` for mirrored Illumina coverage. Nanopore remains unstranded. |
| `scaled_coverage` | `off` or `replace` with the preset | Use `add` for raw and scaled copies of the selected coverage forms or `replace` for scaled copies only. |
| `scale_factors` | `null` | Optional CSV or TSV of [supplied scale factors](#supplied-scale-factors). Requires resolved `scaled_coverage` of `add` or `replace`. |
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
window)`, `ERROR: --display_seed must be a non-negative integer` or `ERROR: --skip_display_tracks must be true or
false`. A wrong aligner fails with `ERROR: --illumina_aligner must be minimap2 or bwa-mem2`. `--max_memory` and
`--max_time` are the exception, because the config parses them before any check runs. A malformed value such as
`--max_time 72` stops the launch with only `ERROR ~ Unable to parse config file: '.../nextflow.config'`, and the
cause is in `.nextflow.log`. A `--max_memory` without a unit, such as `32`, is read as bytes and leaves the tasks
with no memory limit, so always give a unit (`32.GB`).

## Resources

Each process has a resource label (`conf/base.config`, nf-core shape). The table shows first-attempt requests;
memory and time, and CPUs except for `process_single`, are multiplied by the attempt number:

| Label | CPUs | Memory | Time | Processes |
|---|---|---|---|---|
| `process_single` | 1 | 6 GB | 4 h | `PREPARE_REFERENCE`, `SAMTOOLS_FAIDX`, `TABIX_BGZIPTABIX`, `CHECK_READS`, `DISPLAY_WINDOWS`, `WINDOW_COUNTS`, `DISPLAY_LEVEL`, `DISPLAY_SKIPPED`, `MERGE_STRAND_DEPTH`, `SCALE_COVERAGE`, `UCSC_BEDGRAPHTOBIGWIG`, `JBROWSE_CONFIG`, `JBROWSE_TEXT_INDEX`, `ZIP_BUNDLE`, `MAPPING_SUMMARY`, `DUMP_SOFTWARE_VERSIONS` |
| `process_low` | 2 | 12 GB | 4 h | `SAMTOOLS_FLAGSTAT`, `SAMTOOLS_DISPLAY`, `MOSDEPTH`, `MOSDEPTH_STRAND_PASSES`, `JBROWSE_BUNDLE` |
| `process_high` | 12 | 72 GB | 16 h | `MINIMAP2_ALIGN`, and with `--illumina_aligner bwa-mem2` also `BWAMEM2_INDEX` and `BWAMEM2_MEM` |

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
- **BWA-MEM2 indexing** (only with `--illumina_aligner bwa-mem2`). `BWAMEM2_INDEX` needs several times the genome size in memory. Its 72 GB label request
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

When the session opens, use the legend to identify lines in the groups overlays or the all-samples default.
Use the track selector to open other coverage forms and alignment tracks. The bundle README lists the
overlays in the initial view.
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
| Bundle contract fixed (manifest schema 1) | Manifest schema 5 with raw and scaled coverage products, signed Illumina coverage and optional grouped overlays |
| Illumina reads aligned with BWA-MEM2 | minimap2 `-x sr -B4` by default (0.4.0); BWA-MEM2 with `--illumina_aligner bwa-mem2` |

## Testing

The test scripts, what each proves and where its artifacts go are described in [tests/README.md](tests/README.md).

## License

[MIT License](LICENSE)
