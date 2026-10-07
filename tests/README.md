# quickalign tests

Every test runs in Docker or in Nextflow on the host; nothing is installed on the host. Run the scripts from any
directory: each one locates the repository itself.

## Before you start

- Nextflow `>= 26.04` on `PATH` (or set `NEXTFLOW_BIN`), and Docker.
- The utility image: `docker build -t localhost/quickalign-utils:0.1.0 containers/quickalign-utils`. The unit
  tests and every `check_*.py` script run in it.
- The browser test image, for `tests/pipeline.sh` and `tests/extreme.sh`:
  `docker build -t localhost/quickalign-browser-test:4.3.0 containers/quickalign-browser-test` (JBrowse Web 4.3.0
  and Playwright 1.55; tests only, never used by the pipeline).

## Artifacts

Every script except `tests/lint.sh` creates one preserved run directory:

```text
~/qbk-code/tmp/quickalign/<stamp>-<slug>-<pid>/
```

`<stamp>` is the UTC start time (`YYYYMMDDTHHMMSSZ`) and `<pid>` the script's process id. `RUN.txt` is written
first, before any command runs in the directory:

```text
commit:  <git rev-parse HEAD>   dirty: <yes/no>
started: <ISO-8601>
purpose: <what the run is>
```

On success a script writes `RESULTS.txt` (`PASS <time>`), except `tests/unit/run_unit.sh`, whose result is
pytest's summary line in `pytest.log`. Each script prints `Artifacts: <run directory>`. Outputs are never deleted
by the scripts.

**A handoff must cite the exact `Artifacts:` path each script prints**, and only a directory whose `RUN.txt` shows
the commit being reviewed with `dirty: no` counts as evidence for that commit.

Environment overrides, from `tests/lib/common.sh` and the scripts:

| Variable | Default | Used for |
|---|---|---|
| `QUICKALIGN_RUN_BASE` | `~/qbk-code/tmp/quickalign` | parent of the run directories |
| `QUICKALIGN_UTILS_IMAGE` | `localhost/quickalign-utils:0.1.0` | the unit and check-script image |
| `NEXTFLOW_BIN` | `nextflow` | the Nextflow binary |
| `QUICKALIGN_BROWSER_IMAGE` | `localhost/quickalign-browser-test:4.3.0` | the JBrowse Web 4.3.0 render image |
| `EXTREME_PAIRS`, `EXTREME_CPUS`, `EXTREME_MEMORY` | `4000000`, `8`, `12.GB` | `tests/extreme.sh` fixture size and resource ceilings |

## Commands

The full verification runs these in order:

```bash
bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh && bash tests/sampling.sh && \
bash tests/window_counts.sh && bash tests/pipeline.sh && bash tests/negatives.sh && bash tests/extreme.sh
```

### `tests/lint.sh`

Runs `nextflow lint .` from the repository root. **Proves** every `.nf` and `.config` file passes the strict
(v2) syntax parser with no errors. It writes no run directory; the result is Nextflow's summary on the console.

### `tests/unit/run_unit.sh [pytest targets]`

Runs pytest (default target `tests/unit`, 156 tests) in `localhost/quickalign-utils:0.1.0` as the calling user.
**Proves** the `bin/` scripts: shared helpers, the track-ID rule and display level tags (`test_common.py`), density
windows at the 100 kb boundaries (`test_windows.py`), the one-pass window counter against a brute-force count
(window edges, every flag, reference spans, the long-CIGAR placeholder), its fail-closed BAM reading and the
display level record and ceiling message (`test_window_counts.py`), reference preparation (`test_prepare_reference.py`), the
fail-closed FASTQ and mate-pairing check (`test_check_reads.py`), the schema-3 bundle builder, level records,
config and manifest shape, the default-track and too-dense naming rules, and validator tamper detection
(`test_build_bundle.py`), ZIP and mapping summary
(`test_zip_and_summary.py`), versions merging (`test_versions.py`), the committed fixture (`test_fixtures.py`), and
that the utility image is Python 3.12.12 with no bioinformatics tools (`test_image.py`).
**Artifacts:** `<stamp>-unit-<pid>/` with `RUN.txt`, `pytest.log` and `pytest/` (pytest's `--basetemp` trees).

### `tests/functions.sh`

Runs the samplesheet planner (`subworkflows/local/utils_quickalign/main.nf`) through `tests/nf/functions.nf`. No
process or container runs, apart from the check script in the utility image.
**Proves:**

- `check_functions.py`: the Groovy track IDs equal the Python `qa_common.track_ids` for awkward labels (including
  the reserved `annotation`); the multi-reference plan (assignments, bundle prefixes, per-reference track counts,
  BWA need, track order restored after shuffling); process meta maps hold only the pinned key sets; a changed
  assignment and `--sample_name` leave the process inputs unchanged; the single-reference, no-GFF and Excel-style
  (BOM, CRLF, trailing blank line) sheets; the Groovy `levelTag` equals the Python `qa_common.level_tag`; and
  `displayPolicy()` parses `--display_targets` from a comma-separated string and from a `-params-file` YAML list.
- 17 fail-closed cases, each of which must fail with its specific console message: bad header, duplicate
  assignment, a relabelled read group, missing `read2`, unsupported technology, a missing file (with the
  relative-path hint), identical mates, a bad FASTQ suffix, the legacy sheet with several references, blank and
  unknown references, an unassigned reference, a compressed FASTA, a duplicate or invalid reference id, a bad GFF
  suffix, and an output directory holding a foreign bundle.

**Artifacts:** `<stamp>-functions-<pid>/` with `RUN.txt`, one `<case>.json` and `<case>.log` per case, and
`RESULTS.txt`.

### `tests/run_stage.sh references check_references.py`

### `tests/run_stage.sh alignments check_alignments.py`

Usage: `tests/run_stage.sh SLUG CHECK.py [nextflow args]`. Runs the full pipeline with
`-profile test,docker --save_intermediates true` into `$RUN/results`, then runs `tests/integration/CHECK.py` on
it in the utility image. These are stage checks from development; `tests/pipeline.sh` covers the published
outputs.

- **`references` / `check_references.py` proves** the published reference intermediates: the prepared FASTA equals
  the input (including a source FASTA literally named `assembly.fasta`), `contigs.json` matches the `.fai`, a BWA
  index exists only for the references that receive Illumina reads (refA and refC, not the Nanopore-only refB),
  the bgzipped GFF is sorted and has no `##FASTA` section, and the unannotated refC has no annotation files.
- **`alignments` / `check_alignments.py` proves** each reference has BAMs for its assigned read groups only; every
  BAM is coordinate-sorted, has the expected `@RG ID/SM/PL` line (labels with quotes, `$` and parentheses intact)
  and no host paths in its header; the expected read groups have zero mapped reads; and the read-check reports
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
4. `single`: `-profile test_single_reference,docker`, the legacy 5-column sheet with `--fasta`/`--gff` and the
   default display policy.

**Proves:**

- `check_bundles.py`: the published bundle and ZIP names; each bundle passes the schema-3 validator; track lists
  (annotation, overlay, then each read group's full, built display and coverage tracks) and default views; which
  levels are built; BigWig files; executable resolver, no symlinks, no host paths in BAM headers; each bundle's
  full BAM is byte-identical to the aligner's output in `intermediates/`; the zero-mapped tracks; each manifest
  lists only the tools that touched its reference (#1 M1); ZIP contents; `mapping_summary.tsv` rows;
  `software_versions.yml` tools; the single-reference bundle is `refa.jbrowse` with the full BAM as every default
  track; and a relocated annotated and unannotated bundle resolves every location, including the overlay's nested
  BigWig locations, with `resolve-local.sh` from a path containing shell metacharacters.
- `check_rerun.py`: no stale track remains in the re-run's bundles or ZIPs; the trace shows every preparation,
  indexing, read-check, alignment, flagstat, window, window-count, display, display-level and coverage task `CACHED`; only refA's
  `JBROWSE_CONFIG`, whose track list changed, re-runs; and refB's and refC's `JBROWSE_BUNDLE` and `ZIP_BUNDLE`
  stay `CACHED` (#1 M2).
- `check_retarget.py`: after the targets edit, every task up to and including the target-1 display levels is
  `CACHED`, and every bundle is rebuilt with `display_policy.targets == [1]`.
- `check_display.py`: the window BEDs, window counts, level records (status, probability, ceiling, seed) and
  display BAMs in `multi/intermediates/display/`, including a built level that kept zero records.
- `check_coverage.py`: every BigWig (read back with `bigWigToBedGraph`) equals `samtools depth -aa -s` of its BAM.
- The browser step: each bundle's default view renders every track without error in pinned JBrowse Web 4.3.0
  (`tests/browser/render_bundle.mjs`).

**Artifacts:** `<stamp>-capstone-<pid>/` with `RUN.txt`, `multi/`, `rerun/`, `retarget/`, `single/` (each a full
`--outdir`), `multi.log`, `rerun.log`, `retarget.log`, `single.log`, `check_*.log`, `coverage/` (the BigWig and
depth dumps), `browser/<run>-<bundle>/` (`default.json`, `default.png`) and `browser.log`, `relocation*/`, `work/`
and `RESULTS.txt`. The re-runs' traces are `rerun/pipeline_info/execution_trace_rerun.txt` and
`retarget/pipeline_info/execution_trace_retarget.txt`.

### `tests/negatives.sh`

Runs `main.nf -profile docker` on invalid inputs. **Proves** 26 cases:

- 21 must fail with their specific console message: missing `--input`; `--references` with `--fasta`; `--gff`
  alone; bad `--sample_name`, `--sort_memory` and `--max_cpus`; `--zip yes`; `--publish_dir_mode symlink`; a
  non-integer, repeated, too-high or empty `--display_targets`; `--display_ceiling 0`; `--display_seed x`; a GFF
  seqid missing from the FASTA; a duplicate FASTA contig; paired files with unequal record counts; incompatible
  mate names; conflicting mate designators in a single-end header; a truncated `.fastq.gz`; and an outdir holding
  a foreign bundle.
- 5 edge positives must succeed: a Nanopore-only run builds no BWA index (`ontonly`); a contig named
  `chr1:alt{1}` gets its records counted, because counting never builds a region string (`colon_contig`); labels
  `rep` and `rep.1` with `--display_targets 1200000,2000000` get four distinct level records (`rep.1200k`,
  `rep.2M`, `rep.1.1200k`, `rep.1.2M`) and a bundle, because level tags never contain a dot (`tag_collision`);
  `--zip` with `--save_intermediates false` zips and publishes no intermediates (`cli_flags`); labels `Annotation`
  and `Annotation-2` get the track IDs `annotation-2` and `annotation-2-2` (`reserved`).

**Artifacts:** `<stamp>-negatives-<pid>/` with `RUN.txt`, one `<case>.log` and `<case>-out/` per case, the
generated inputs under `in/`, `work/` and `RESULTS.txt`.

### `tests/extreme.sh`

A few minutes (about 3 on a 20-core host; allow up to 30 on a small machine). It generates a 12,447 bp plasmid
with `EXTREME_PAIRS` (default 4,000,000) 2×150 read pairs (`tests/lib/make_extreme.py`) and runs the pipeline
with the default display policy. `EXTREME_CPUS` and `EXTREME_MEMORY` set the resource ceilings. **Proves:**
- `check_extreme.py`: the bundle validates, the full track is over the ceiling, and the 1M display level is
  built at about 1M records per window, under the ceiling, as the default track;
- in pinned JBrowse Web 4.3.0, the default view and the densest window render, and the full BAM alone at the
  densest window fails, which shows the fixture reproduces the original failure.

**Artifacts:** `<stamp>-extreme-<pid>/` with `RUN.txt`, `input/`, `results/`, `work/`, `nextflow.log`,
`check_extreme.log`, `browser/` (`<case>.json`, `<case>.png`), `browser.log` and `RESULTS.txt`.

### `tests/mixed_dense_source.sh --base-repo PATH --expected-commit FULL_SHA`

Produces the shared baseline input for early mixed-population feasibility gates. Both arguments are required:
`--base-repo` identifies a separate, clean source checkout and `--expected-commit` is its independently supplied
full commit SHA (never inferred from that checkout). For the approved initial baseline:

```bash
bash tests/mixed_dense_source.sh --base-repo /absolute/path/to/clean/base-checkout \
    --expected-commit a2863b5d0aa40b66bff768b80437be6f173d09a6
```

**Proves:** source HEAD and cleanliness before/after production; one invocation of that checkout's unmodified
`tests/extreme.sh`, at its default 4,000,000 pairs and 8 CPU / 12.GB / 4.h ceilings; the complete baseline
bundle/render acceptance, including the expected full-BAM renderer failure. Nondefault fixture/resource/image
environment overrides are rejected. It stops on failure without retries or a smaller fixture.

**Artifacts:** `<stamp>-mixed-dense-source-<pid>/` contains the wrapper `RUN.txt`, `wrapper-source.sh`,
`snapshot-before/` and `snapshot-after/` (HEAD, status, binary diff, untracked archive and SHA256SUMS),
`wrapper.log`, `source-command.txt`, `source.log`, `source-exit-code.txt`, `source-elapsed-seconds.txt`,
image identities/resource snapshots and `manifest-validation.log`. `source-run.txt` and the wrapper RUN identify
the exact nested `source/<stamp>-extreme-<pid>/`: its own baseline `RUN.txt`, complete input/work/results,
Nextflow trace/logs and browser JSON/screenshots remain preserved. Both artifact paths print even on baseline
failure. `dense-input.json`, its checksum and wrapper `RESULTS.txt` are written only on success.

The exchange manifest has schema `quickalign-dense-input`, schema_version 1, `source_commit`, `source_run`,
`reference_id`, `track_id`, `technology`, `layout`, and `bam`, `bai`, `fasta`, `fai` objects containing absolute
`path`, integer `size`, and `sha256`. Identities and canonical files come from the actual validated bundle;
the four payload hashes are recomputed and checked against its inventory. Consumers validate this manifest
and mount its source evidence read-only. These absolute paths are test evidence, not portable product metadata.
The wrapper RUN attributes the implementation snapshot, including dirty diff/untracked hashes when applicable;
the nested producer RUN attributes the baseline commit. A dirty wrapper's later commit requires explicit
snapshot-equivalence evidence. This baseline is not a feature regression or a final feature resume destination.

## Fixtures

`tests/fixtures/` is committed and generated deterministically by `tests/fixtures/make_fixtures.py`. It holds three
references (refA and refB annotated, refC without a GFF, refB's files named `assembly.fasta` and
`annotation.gff3.gz`), four read groups (single, paired with same-basename mates, interleaved, Nanopore), the
multi-reference sheets `reads.csv`, `reads-reduced.csv` and `references.csv`, and the legacy 5-column
`read-groups.tsv` used by the single-reference profile. refA reproduces the quickalign 0.1.0
fixture sequences exactly. `tests/integration/fixture_expectations.py` records the expected results.
