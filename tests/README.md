# quickalign tests

Every test runs in Docker or in Nextflow on the host; nothing is installed on the host. Run the scripts from any
directory: each one locates the repository itself.

## Before you start

- Nextflow `>= 26.04` on `PATH` (or set `NEXTFLOW_BIN`), and Docker.
- The utility image: `docker build -t localhost/quickalign-utils:0.1.0 containers/quickalign-utils`. The unit
  tests and every `check_*.py` script run in it.
- The browser test image, for `tests/pipeline.sh`, `tests/mapper.sh`, `tests/extreme.sh` and `tests/stranded_coverage.sh`:
  `docker build -t localhost/quickalign-browser-test:4.3.0 containers/quickalign-browser-test` (JBrowse Web 4.3.0
  and Playwright 1.55; tests only, never used by the pipeline).

## Built-in examples

With Nextflow, Docker and the utility image, run either command from a scratch directory.
The first uses three references and the second uses one.

```bash
nextflow run /path/to/quickalign/main.nf -profile test,docker
nextflow run /path/to/quickalign/main.nf -profile test_single_reference,docker
```

Each profile uses the files under [tests/fixtures](fixtures/) and writes bundles to `results/jbrowse/`.
Run the two commands in separate directories so their bundle names do not conflict.

## Artifacts

Every script except `tests/lint.sh` creates one preserved run directory:

```text
$HOME/quickalign-runs/<stamp>-<slug>-<pid>/
```

`<stamp>` is the UTC start time (`YYYYMMDDTHHMMSSZ`) and `<pid>` the script's process id. `RUN.txt` is written
first, before any command runs in the directory:

```text
commit:  <git rev-parse HEAD>   dirty: <yes/no>
started: <ISO-8601>
purpose: <what the run is>
```

On success a script writes `RESULTS.txt` (`PASS <time>`), except `tests/unit/run_unit.sh`, whose result is
pytest's summary line in `pytest.log`. Each script prints `Artifacts: <run directory>`. Outputs are not deleted
by the scripts, with one exception: when every check has passed, `tests/extreme.sh` and
`tests/strand_depth.sh --benchmark[-full]` delete their own files over 5 MiB, except `geometry.tsv.gz` and
`source.tar`. `dropped-large-files.tsv` lists them, and `RUN.txt` has a note. A failed run keeps everything. Set
`QA_KEEP_LARGE=1` to keep the files, for example to open the extreme bundle in JBrowse.

**A handoff must cite the exact `Artifacts:` path each script prints**, and only a directory whose `RUN.txt` shows
the commit being reviewed with `dirty: no` counts as evidence for that commit.

`tests/mapper.sh` and `tests/extreme.sh` also snapshot the source they test (`qa_snapshot_source` in
`tests/lib/common.sh`): `source.diff` (the working tree against `HEAD`), `source-files.list`, `source.tar` (every
tracked and untracked file) and `source.sha256`, whose own hash is appended to `RUN.txt` as a `snapshot:` line.
Before writing `RESULTS.txt` they re-check the file list and those hashes (`source-after.log`) and fail if a file
was added, removed or changed while the run was going. A `dirty: yes` run is still not evidence for a commit, but its snapshot says exactly
what was run.

Environment overrides, from `tests/lib/common.sh` and the scripts:

| Variable | Default | Used for |
|---|---|---|
| `QUICKALIGN_RUN_BASE` | `$HOME/quickalign-runs` | absolute parent of the run directories outside the checkout |
| `QUICKALIGN_UTILS_IMAGE` | `localhost/quickalign-utils:0.1.0` | the unit and check-script image |
| `NEXTFLOW_BIN` | `nextflow` | the Nextflow binary |
| `QUICKALIGN_BROWSER_IMAGE` | `localhost/quickalign-browser-test:4.3.0` | the JBrowse Web 4.3.0 render image |
| `EXTREME_PAIRS`, `EXTREME_CPUS`, `EXTREME_MEMORY` | `4000000`, `8`, `12.GB` | `tests/extreme.sh` fixture size and resource ceilings |

## Commands

The full verification runs these in order:

```bash
bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh && bash tests/sampling.sh && \
bash tests/window_counts.sh && bash tests/mapper.sh && bash tests/pipeline.sh && bash tests/negatives.sh && \
bash tests/extreme.sh && bash tests/extreme.sh --skip_display_tracks true && \
bash tests/strand_depth.sh && bash tests/strand_depth.sh --benchmark && bash tests/stranded_coverage.sh
```

### `tests/lint.sh`

Runs `nextflow lint .` from the repository root. **Proves** every `.nf` and `.config` file passes the strict
(v2) syntax parser with no errors. It writes no run directory; the result is Nextflow's summary on the console.

### `tests/unit/run_unit.sh [pytest targets]`

Runs pytest (default target `tests/unit`) in `localhost/quickalign-utils:0.1.0` as the calling user.
**Proves** the `bin/` scripts: shared helpers, the track-ID rule and display level tags (`test_common.py`), density
windows at the 100 kb boundaries (`test_windows.py`), the one-pass window counter against a brute-force count
(window edges, every flag, reference spans, the long-CIGAR placeholder), its fail-closed BAM reading and the
display level record and ceiling message (`test_window_counts.py`), reference preparation (`test_prepare_reference.py`), the
fail-closed FASTQ and mate-pairing check, including consecutive pairs that share a read name
(`test_check_reads.py`), the skipped level records (`test_display_skipped.py`), the schema-5 bundle builder, level
records, config and manifest shape, the aligner presets, the default-track and too-dense naming rules, bundles
built with `--skip_display_tracks` (no display files, the default-view rule, the README), unsafe or incomplete
bundle inputs, and validator tamper detection, including a `run` record that contradicts the presets or the
display policy and duplicate JSON fields (`test_build_bundle.py`). Bundle tests also cover 256- and
416-group cohorts, the 16 MiB manifest bound, numeric factor spellings, flagstat rederivation,
and the raw and scaled precision statements in the manifest and generated README. Supplied-factor tests cover
the form matrix, grouped titles, invalid and mixed records, and flagstat reports with primary duplicates.
Scaler tests cover the terminal BGZF marker, newline-terminated depth rows, plain gzip signed inputs and
supplied factor bounds and arithmetic
(`test_scale_coverage.py`). Other checks cover ZIP and mapping summary
(`test_zip_and_summary.py`), versions merging (`test_versions.py`), the committed fixture (`test_fixtures.py`), and
that the utility image is Python 3.12.12 with no bioinformatics tools (`test_image.py`).
**Artifacts:** `<stamp>-unit-<pid>/` with `RUN.txt`, `pytest.log` and `pytest/` (pytest's `--basetemp` trees).

### `tests/functions.sh`

Runs the samplesheet planner (`subworkflows/local/utils_quickalign/main.nf`) through `tests/nf/functions.nf`. No
process or container runs, apart from the check script in the utility image.
**Proves:**

- `check_functions.py`: the Groovy track IDs equal the Python `qa_common.track_ids` for awkward labels (including
  the reserved `annotation`); the multi-reference plan (assignments, bundle prefixes, per-reference track counts,
  track order restored after shuffling); no reference needs a BWA-MEM2 index by default, and
  `--illumina_aligner bwa-mem2` marks exactly the references that receive Illumina reads while leaving every
  process input unchanged; process meta maps hold only the pinned key sets; a changed assignment and
  `--sample_name` leave the process inputs unchanged; the single-reference, no-GFF and Excel-style (BOM, CRLF,
  trailing blank line) sheets; the Groovy `levelTag` equals the Python `qa_common.level_tag`; `displayPolicy()`
  parses `--display_targets` from a comma-separated string and from a `-params-file` YAML list; and
  `skip_display_tracks` is read correctly from a YAML boolean, a bare flag and the string `false`.
- Nine preset cases cover explicit directions, preset false, independent strand and scale overrides,
  quoted YAML `'off'`, CLI-over-file precedence and values supplied through a profile and config.
- The quoted BOM/CRLF palette fixture pins the ordered 32 colours, contrast of at least 3:1 on white,
  both palette wrap points, singleton overlays, different colours for a shared label in two groups
  and colour stability across references with different members.
- 31 fail-closed cases, each of which must fail with its specific console message: bad header, duplicate
  assignment, a relabelled read group, missing `read2`, unsupported technology, a missing file (with the
  relative-path hint), identical mates, a bad FASTQ suffix, the legacy sheet with several references, blank and
  unknown references, an unassigned reference, a compressed FASTA, a duplicate or invalid reference id, a bad GFF
  suffix, and an output directory holding a foreign bundle. The 14 groups cases cover a blank path, a
  missing file, wrong header, excess fields, zero data rows, each field empty or containing solely a
  no-break space, an unknown label, a repeated overlay/label, and an ambiguous composed legend.
- Supplied-factor cases cover both table headers, factors shared across references, a BOM/CRLF TSV, quoted
  labels, unused rows, preset defaults and overrides, and eager errors for malformed or incomplete tables.

**Artifacts:** `<stamp>-functions-<pid>/` with `RUN.txt`, one `<case>.json` and `<case>.log` per case, and
`RESULTS.txt`. The palette inputs are `palette-reads.csv` and `palette.tsv`, with the projections in `palette.json`.

### `tests/run_stage.sh references check_references.py`

### `tests/run_stage.sh alignments check_alignments.py`

Usage: `tests/run_stage.sh SLUG CHECK.py [nextflow args]`, for example
`tests/run_stage.sh references check_references.py --illumina_aligner bwa-mem2`. Runs the full pipeline with
`-profile test,docker --save_intermediates true` into `$RUN/results`, then runs `tests/integration/CHECK.py` on
it in the utility image. These are stage checks from development; `tests/pipeline.sh` covers the published
outputs.

- **`references` / `check_references.py` proves** the published reference intermediates: the prepared FASTA equals
  the input (including a source FASTA literally named `assembly.fasta`), `contigs.json` matches the `.fai`, no BWA
  index exists by default, and with `--illumina_aligner bwa-mem2` one exists only for the references that receive
  Illumina reads (refA and refC, not the Nanopore-only refB; the check reads the aligner from a bundle manifest),
  the bgzipped GFF is sorted and has no `##FASTA` section, and the unannotated refC has no annotation files.
- **`alignments` / `check_alignments.py` proves** each reference has BAMs for its assigned read groups only; every
  BAM is coordinate-sorted, has the expected `@RG ID/SM/PL` line (labels with quotes, `$` and parentheses intact)
  and no host paths in its header, with either Illumina aligner; the expected read groups have zero mapped reads; and the read-check reports
  match the fixture (including same-basename mates in different directories).

**Artifacts:** `<stamp>-references-<pid>/` or `<stamp>-alignments-<pid>/` with `RUN.txt`, `nextflow.log`,
`results/`, `work/`, `check.log` and `RESULTS.txt`.

### `tests/sampling.sh`

Samples a synthetic 20,000-template BAM that includes secondary and supplementary records, with
`samtools view --subsample-seed 42` at 0.10, 0.20 and 0.40, in the pinned samtools 1.22.1 image. **Proves**
(`check_sampling.py`) that every sampled template keeps all of its records of every class, and that the three
levels are nested. This is the behaviour the display tracks rely on.
**Artifacts:** `<stamp>-sampling-<pid>/` with `RUN.txt`, `source.sam`, `source.bam`, `p*.bam`, `*.tsv`,
`check_sampling.log` and `RESULTS.txt`.

### `tests/window_counts.sh`

Writes a synthetic SAM on three contigs (one named `chr1:alt{1}`) with every flag class, placed and unplaced
unmapped records, a CIGAR with reference length 0, D/N ops and a 65,536-op CIGAR, then sorts and indexes it in
the pinned samtools 1.22.1 image. **Proves** (`check_window_counts.py`) that `qa_window_counts.py`'s count for
every window equals `samtools view -c -L <that window>`, and its total equals `samtools view -c`. Takes seconds.
**Artifacts:** `<stamp>-window-counts-<pid>/` with `RUN.txt`, `reads.sam`, `reads.bam(.bai)`, `windows.bed`,
`expected.tsv`, `total.txt`, `check_window_counts.log` and `RESULTS.txt`.

### `tests/pipeline.sh`

The capstone. In one run directory it runs:

1. `multi`: `-profile test,docker`, three references (refC without a GFF), four read groups with explicit
   many-to-many assignment, `--sample_name fixture`, `--zip`, `--save_intermediates true` and
   `display_targets '1,2'` with `display_ceiling 1000` (from `conf/test.config`), so the 2–4-record fixture
   tracks build some display levels and skip others.
2. `rerun`: a copy of `multi`'s outdir, re-run with `-resume` and `tests/fixtures/reads-reduced.csv`, which removes
   one assignment. It runs straight after `multi`, because a bare `-resume` resumes the most recent session
   launched from the directory.
3. `retarget`: a copy of `rerun`'s outdir, re-run straight after it with `-resume` and `--display_targets 1`.
4. `skip`: a copy of `retarget`'s outdir, re-run straight after it with `-resume` and `--skip_display_tracks true`.
5. `single`: `-profile test_single_reference,docker`, the legacy 5-column sheet with `--fasta`/`--gff` and the
   default display policy.

**Proves:**

- `check_bundles.py`: the published bundle and ZIP names; each bundle passes the schema-5 validator; both version
  fields are `0.5.1`; track lists
  (annotation, overlay, then each read group's full, built display and coverage tracks) and default views; which
  levels are built; every read group's aligner preset (`minimap2 sr -B4` or `minimap2 map-ont`); BigWig files;
  executable resolver, no symlinks, no host paths in BAM headers; each bundle's
  full BAM is byte-identical to the aligner's output in `intermediates/`; the zero-mapped tracks; each manifest
  lists only the tools that touched its reference (#1 M1) and never bwa-mem2; ZIP contents; `mapping_summary.tsv` rows;
  `software_versions.yml` tools; the single-reference bundle is `refa.jbrowse` with the full BAM as every default
  track; and a relocated annotated and unannotated bundle resolves every location, including the overlay's nested
  BigWig locations, with `resolve-local.sh` from a path containing shell metacharacters.
- `check_rerun.py`: no stale track remains in the re-run's bundles or ZIPs; the trace shows every preparation,
  indexing, read-check, alignment, flagstat, window, window-count, display, display-level and coverage task `CACHED`; only refA's
  `JBROWSE_CONFIG`, whose track list changed, re-runs; and refB's and refC's `JBROWSE_BUNDLE` and `ZIP_BUNDLE`
  stay `CACHED` (#1 M2).
- `check_retarget.py`: after the targets edit, every task up to and including the target-1 display levels is
  `CACHED`, and every bundle is rebuilt with `display_policy.targets == [1]`.
- `check_skip.py`: after `--skip_display_tracks true`, no `SAMTOOLS_DISPLAY` or `DISPLAY_LEVEL` task ran and one
  `DISPLAY_SKIPPED` per track did; every preparation, alignment, window-count and coverage task is `CACHED`; every
  level is `skipped`; no display BAM remains in a bundle, its manifest or its ZIP, although the outdir started as
  a copy of the sampled run; each full BAM, its index and its coverage BigWig are byte-identical to the sampled
  run's; and a read group's full BAM is the default track only when its densest window is at or below the target.
- `check_display.py`: the window BEDs, window counts, level records (status, probability, ceiling, seed) and
  display BAMs in `multi/intermediates/display/`, including a built level that kept zero records.
- `check_coverage.py`: the fixture’s unstranded BigWigs match `samtools depth -aa -s` of the corresponding BAMs.
- The browser step: each bundle's default view renders every track without error in pinned JBrowse Web 4.3.0
  (`tests/browser/render_bundle.mjs`).

**Artifacts:** `<stamp>-capstone-<pid>/` with `RUN.txt`, `multi/`, `rerun/`, `retarget/`, `skip/`, `single/` (each a
full `--outdir`), `multi.log`, `rerun.log`, `retarget.log`, `skip.log`, `single.log`, `check_*.log`, `coverage/` (the BigWig and
depth dumps), `browser/<run>-<bundle>/` (`default.json`, `default.png`) and `browser.log`, `relocation*/`, `work/`
and `RESULTS.txt`. The re-runs' traces are `rerun/pipeline_info/execution_trace_rerun.txt`,
`retarget/pipeline_info/execution_trace_retarget.txt` and `skip/pipeline_info/execution_trace_skip.txt`.

### `tests/negatives.sh`

Runs `main.nf -profile docker` on invalid inputs. **Proves** 60 cases:

- 54 must fail with their specific console message: missing `--input`; `--references` with `--fasta`; `--gff`
  alone; bad `--sample_name`, `--sort_memory` and `--max_cpus`; `--zip yes`; `--publish_dir_mode symlink`; a
  non-integer, repeated, too-high or empty `--display_targets`; `--display_ceiling 0`; `--display_seed x`;
  `--illumina_aligner bwa`; `--skip_display_tracks yes` and a non-boolean YAML value for it; an empty
  `display_targets` list with skipping off and on; a GFF seqid missing from the FASTA; a duplicate FASTA contig;
  paired files with unequal record counts; incompatible mate names; paired and interleaved input in which
  consecutive pairs share a read name; conflicting mate designators in a single-end header; a truncated
  `.fastq.gz`; and an outdir holding a foreign bundle. The eight stranded-coverage checks cover a missing
  library direction, a bare flag for either enum, an unknown direction, and YAML boolean, numeric, list
  and empty coverage modes. Scaling rejects a bare flag, an unknown value and non-string YAML enums. The
  preset rejects invalid text, null, an empty string, a number, a list, a mapping, missing direction
  in a Nanopore-only run, and `none` with signed coverage. The two groups cases check an unknown label
  and a no-break-space group name, each with zero task rows in the trace.
  Two supplied-factor cases check scaling off and an invalid number, also with zero task rows.
- 6 edge positives must succeed: a Nanopore-only run builds no BWA index even with `--illumina_aligner bwa-mem2`
  (`ontonly`); an Illumina run with the default aligner runs `MINIMAP2_ALIGN` and no BWA-MEM2 task
  (`default_aligner`); a contig named
  `chr1:alt{1}` gets its records counted, because counting never builds a region string (`colon_contig`); labels
  `rep` and `rep.1` with `--display_targets 1200000,2000000` get four distinct level records (`rep.1200k`,
  `rep.2M`, `rep.1.1200k`, `rep.1.2M`) and a bundle, because level tags never contain a dot (`tag_collision`);
  `--zip` with `--save_intermediates false` zips and publishes no intermediates (`cli_flags`); labels `Annotation`
  and `Annotation-2` get `annotation-2` and `annotation-2-2`. In the same sheet, `Overlay!` and
  `Overlay-2` get `overlay-2` and `overlay-2-2` and keep both all-samples coverage IDs unique (`reserved`).

**Artifacts:** `<stamp>-negatives-<pid>/` with `RUN.txt`, one `<case>.log` and `<case>-out/` per case, the
generated inputs under `in/`, `work/` and `RESULTS.txt`.

### `tests/extreme.sh [--skip_display_tracks true]`

A few minutes (about 3 on a 20-core host; allow up to 30 on a small machine). It generates a 12,447 bp plasmid
with `EXTREME_PAIRS` (default 4,000,000) 2×150 read pairs (`tests/lib/make_extreme.py`) and runs the pipeline
with the default display policy. `EXTREME_CPUS` and `EXTREME_MEMORY` set the resource ceilings. **Proves:**
- `check_extreme.py`: the bundle validates, the read group was aligned by `minimap2 sr -B4`, the full track is
  over the ceiling, and the 1M display level is built at about 1M records per window, under the ceiling, as the
  default track;
- in pinned JBrowse Web 4.3.0, the default view and the densest window render, and the full BAM alone at the
  densest window fails, which shows the fixture reproduces the original failure.

With `--skip_display_tracks true` it runs the same data without sampling (each run aligns the reads itself; no
run reuses another's work directory). **Proves:** the level is `skipped`; one `DISPLAY_SKIPPED` task and no
`SAMTOOLS_DISPLAY` or `DISPLAY_LEVEL` task ran; the bundle has no display BAM but has the full BAM and the
coverage BigWig; `default_track_id` is `null` and the default view holds only the reference and the coverage
overlay; that view and the densest window render; and the full BAM alone at the densest window still fails.

**Artifacts:** `<stamp>-extreme-<pid>/` with `RUN.txt`, the source snapshot (see [Artifacts](#artifacts)),
`input/`, `results/`, `work/`, `nextflow.log`, `check_extreme.log`, `browser/` (`<case>.json`, `<case>.png`),
`browser.log` and `RESULTS.txt`. `RUN.txt`'s purpose line says which variant ran.

### `tests/mapper.sh`

The raw-alignment truth regression for the Illumina aligner. `tests/lib/make_mapper_panel.py` writes exact reads
at known positions of the 12,447 bp test plasmid, concentrated on the first 30 bases of the contig, plus interior
and right-edge loci, on both strands: a `single` group (74 reads, three names repeated on adjacent records), a
`paired` and an `interleaved` group (66 pairs each, with each mate in turn at the contig start) and a Nanopore
group (8 reads of 3 kb), with `truth.json`.

First it checks `MINIMAP2_ALIGN`'s paired-BAM guard on its own: the samtools filter and the image are read from
the module, and of synthetic records flagged 0, 1, 65, 129, 193, 99, 147, 77 and 141 the filter must select
exactly 0, 1 and 193 (unpaired, paired with neither mate bit, paired with both). Then two pipeline runs in one
directory:

1. `minimap2`: the default aligner. **Proves** (`check_mapper.py`, on `samtools view` text of every full BAM):
   each BAM holds exactly the panel's records, all primary and mapped, in coordinate order, each at its true
   position and strand; single and Nanopore records carry no pair flags, and paired and interleaved records are
   read 1 or read 2 of a pair whose mate position is right; the only `@RG` is `ID:<track> SM:<label>` with
   `PL:ILLUMINA` (`PL:ONT` for Nanopore) and every record carries that `RG` tag; `@PG` shows
   `minimap2 -ax sr -B4`, with `--frag=no` only for the single group, and `minimap2 -ax map-ont` for Nanopore; no
   host path is in a header; an indexed region query returns the expected count; the bundle validates with the
   presets `minimap2 sr -B4` and `minimap2 map-ont`, lists no bwa-mem2 version, and renders in JBrowse Web 4.3.0;
   and no BWA-MEM2 task or index exists.
2. `bwa-mem2`: `-resume --illumina_aligner bwa-mem2`. **Proves** `BWAMEM2_INDEX` ran once and `BWAMEM2_MEM` three
   times; reference preparation, the read checks and the Nanopore alignment with everything built from it are
   `CACHED`; the Illumina BAMs carry the same read groups and a `bwa-mem2 mem` `@PG` (`-p` only for interleaved);
   the presets say `bwa-mem2 mem`; and the panel still shows the pinned build's defect, and only that: in each
   Illumina group some forward reads starting at bases 2–11 are reported at position 1, and every other read is
   at its true position. This is a sensitivity check. If it fails because nothing is misplaced, the BWA-MEM2
   build changed and the README's caveat needs revisiting.

**Artifacts:** `<stamp>-mapper-<pid>/` with `RUN.txt`, the source snapshot, `guard/` (`flags.sam`, `minimap2.filter.txt`,
`minimap2.selected.txt`, `bwamem2.filter.txt`, `bwamem2.selected.txt`, and the rendered guard checks under
`minimap2-{paired,interleaved}/` and `bwa-mem2-{paired,interleaved}/`), `input/` (FASTA, FASTQs, `reads.csv`, `truth.json`), `minimap2/` and `bwa-mem2/` (each a full `--outdir` with intermediates), `minimap2.log`,
`bwa-mem2.log`, `sam/<run>/<track>.sam` and `.region_count`, `check_minimap2.log`, `check_bwa-mem2.log`,
`browser/<run>/`, `browser.log`, `work/` and `RESULTS.txt`.

### `tests/strand_depth.sh`

Runs the actual `MOSDEPTH` and `STRAND_DEPTH` modules in Docker. Tests compare each signed bedGraph and
the total with the pinned split-BAM mosdepth oracle on both library directions. The panel covers layout,
orientation, CIGAR, overlapping and contained mates, the zero-mapped case, half-mapped production flags
and equal starts. It records the expected reused-QNAME and contradictory-mate discrepancies.

**Artifacts.** The `strand-depth` run contains `RUN.txt`, the inputs and split oracle BAMs, Nextflow traces
and task scripts under `work/`, `panel/align/bams.tsv`, and `check.log`.

### `tests/strand_depth.sh --benchmark` and `--benchmark-full`

The routine benchmark measures the warm U and five-pass scan wall times, absolute RSS and overlapping-pair
retention candidates on two four-million-pair BAMs. It also measures the 25-million-input-row merge pilot.
Use `--benchmark-full` once at acceptance to measure 500 million input rows over a 3.1 Gb dictionary. The
scan gates are 5.5× the U scan time and peak or projected RSS below 80% of the effective allocation.
The full merge gate is two hours and the same RSS limit on a 6 GiB task.

**Artifacts.** The `strand-benchmark` run contains `RUN.txt`, `RESULTS.txt`, `scan.log` and `merge.log`
as applicable. It retains the production scan commands and per-pass timings, and scan BAM checksums.
`merge.log` records throughput and projections, row and byte counts, peak RSS and output checksums. The merge outputs are checked against independent piecewise truth.

The phase 1 pilot and separate 500-million-row baseline ran at `e2929e8`.
The full benchmark wrapper was interrupted during the final output check, whose replay is recorded in
`verification-recovery.log`.

### `tests/stranded_coverage.sh`

Runs the option transitions `none/off → forward/off → forward/add → reverse/add → reverse/replace → reverse/off`
under `-resume`. It checks the exact scientific tasks and cached statuses, directory and ZIP product removal,
nested resolver paths and signed intermediate overwrites. A mixed reference and a Nanopore-only reference
exercise both default overlays. The independent oracle compares the published signed BigWigs with split mosdepth
from the published full BAMs, in both library directions and on a BWA-MEM2 run. It checks the stored
binary32 scores directly and pins rounding around 2^24 with the production converter image.

The scaling chain starts cold in `scaled-cache/`. With `forward` library direction, the strand/scale
pairs are `off/off → off/add → off/replace → add/off → add/add → replace/replace → replace/add →
replace/off → add/replace`. The last run flips `add/replace` to `reverse`. The checker pins the
exact product tasks, tags, cache statuses and per-reference version fragments. The run-wide report
must list the strand-pass process whenever it runs and contain no stray heredoc delimiter. The check also compares reused
scaled BigWigs byte for byte, confirms the two published signs swap on reversal, and checks legacy
mapping summaries.

The add/add checks use the pinned samtools BAM count to verify every denominator for both Illumina
aligners and Nanopore. The ONT reads include a chimera with a supplementary alignment and one unmapped
read. The scaler oracle compares every stored interval to the binary32 result from the corresponding
raw score. A separate `plus` and `minus` run checks for truncated staged inputs. The `reads.csv` run
checks the different denominators on refA and refC for `interleaved-reads`, including zero scores and
a null factor on refC.

The grouped chain runs seven states in `grouped-launch/`. It changes explicit settings to the equivalent
preset, adds the sheet, switches back to explicit settings, adds one member, keeps only Illumina members,
and removes the sheet. The checker pins task tags, hashes and cache statuses, compares BigWig bytes and
checks republished bundle and ZIP contents.
Bundle unit tests cover all nine form combinations, the 8- and 9-member height boundary, manifest validation,
and sampled and skipped bundle READMEs with and without groups.

The supplied-factor chain runs six states in `factors-launch/`. It adds a label table, respells equal
numbers, edits one label's factor, switches to a reference-specific table with one changed assignment, and
removes the table. The checker pins task hashes and cache statuses across those transitions and compares
each scaled BigWig interval to raw integer depth times the supplied factor rounded to binary32.

**Artifacts.** The `stranded-coverage` run contains `RUN.txt`, published directories and ZIPs, their traces,
`readback/`, `coverage-precision/`, `precision.log`, `bundle.log`, `rerun.log`, `rerun-grouped.log`,
`rerun-factors.log` and `oracle.log`.
`browser/stranded.json` records both raw signed displays' domains, source names and loaded values.
`browser-scaled/scaled.json` records the scaled titles and plateau scores for the signed track, mixed
overlay and individual quantitative track. The corresponding PNGs show the same locus.
`browser-long-labels-1366/` and `browser-long-labels-1600/` record the existing signed displays at two viewport
widths. `browser-grouped-mixed/` and `browser-grouped-ont-only/` record the actual default IDs, SVG text
bounds, swatches and the loaded scores after changing only the locus. `browser-grouped-wide/` verifies all
18 visible lines for a nine-member overlay.

## Fixtures

`tests/fixtures/` is committed and generated deterministically by `tests/fixtures/make_fixtures.py`. It holds three
references (refA and refB annotated, refC without a GFF, refB's files named `assembly.fasta` and
`annotation.gff3.gz`), four read groups (single, paired with same-basename mates, interleaved, Nanopore), the
multi-reference sheets `reads.csv`, `reads-reduced.csv` and `references.csv`, and the legacy 5-column
`read-groups.tsv` used by the single-reference profile. refA reproduces the quickalign 0.1.0
fixture sequences exactly. `tests/integration/fixture_expectations.py` records the expected results.
