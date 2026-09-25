# quickalign tests

Every test runs in Docker or in Nextflow on the host; nothing is installed on the host. Run the scripts from any
directory: each one locates the repository itself.

## Before you start

- Nextflow `>= 26.04` on `PATH` (or set `NEXTFLOW_BIN`), and Docker.
- The utility image: `docker build -t localhost/quickalign-utils:0.1.0 containers/quickalign-utils`. The unit
  tests and every `check_*.py` script run in it.
- `tests/parity.sh` also needs a `jt-dockerfiles` checkout containing commit `d9cea0f` (see below).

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
| `JT_DOCKERFILES` | `~/qbk-code/jt-dockerfiles` | the quickalign 0.1.0 source for `tests/parity.sh` |

## Commands

The full verification runs these in order:

```bash
bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh && \
bash tests/pipeline.sh && bash tests/negatives.sh && bash tests/parity.sh
```

### `tests/lint.sh`

Runs `nextflow lint .` from the repository root. **Proves** every `.nf` and `.config` file passes the strict
(v2) syntax parser with no errors. It writes no run directory; the result is Nextflow's summary on the console.

### `tests/unit/run_unit.sh [pytest targets]`

Runs pytest (default target `tests/unit`, 75 tests) in `localhost/quickalign-utils:0.1.0` as the calling user.
**Proves** the `bin/` scripts: shared helpers and the track-ID rule (`test_common.py`), reference preparation
(`test_prepare_reference.py`), the fail-closed FASTQ and mate-pairing check (`test_check_reads.py`), the bundle
builder, both manifest schemas and the validator (`test_build_bundle.py`), ZIP and mapping summary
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
  (BOM, CRLF, trailing blank line) sheets.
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

### `tests/pipeline.sh`

The capstone. In one run directory it runs:

1. `multi`: `-profile test,docker`, three references (refC without a GFF), four read groups with explicit
   many-to-many assignment, `--sample_name fixture` and `--zip`.
2. `rerun`: a copy of `multi`'s outdir, re-run with `-resume` and `tests/fixtures/reads-reduced.csv`, which removes
   one assignment. It runs straight after `multi`, because a bare `-resume` resumes the most recent session
   launched from the directory.
3. `single`: `-profile test_single_reference,docker`, the legacy 5-column sheet with `--fasta`/`--gff`.

**Proves:**

- `check_bundles.py`: the published bundle and ZIP names; each bundle passes the pipeline's validator, with
  schema 1 for the annotated refA and refB and schema 2 for refC; track lists and default views per reference;
  executable resolver, no symlinks, no host paths in BAM headers; the zero-mapped tracks; ZIP contents;
  `mapping_summary.tsv` rows; `software_versions.yml` tools; the single-reference bundle is `refa.jbrowse`; and a
  relocated annotated and unannotated bundle resolves with `resolve-local.sh` from a path containing shell
  metacharacters.
- `check_rerun.py`: no stale track remains in the re-run's bundles or ZIPs; the trace shows every preparation,
  indexing, read-check, alignment and flagstat task `CACHED`; and only refA's `JBROWSE_CONFIG`, whose track list
  changed, re-runs.

**Artifacts:** `<stamp>-capstone-<pid>/` with `RUN.txt`, `multi/`, `rerun/`, `single/` (each a full `--outdir`),
`multi.log`, `rerun.log`, `single.log`, `check_bundles.log`, `check_rerun.log`, `relocation*/`, `work/` and
`RESULTS.txt`. The re-run's trace is `rerun/pipeline_info/execution_trace_rerun.txt`.

### `tests/negatives.sh`

Runs `main.nf -profile docker` on invalid inputs. **Proves** 18 cases:

- 15 must fail with their specific console message: missing `--input`; `--references` with `--fasta`; `--gff`
  alone; bad `--sample_name`, `--sort_memory` and `--max_cpus`; `--zip yes`; `--publish_dir_mode symlink`; a GFF
  seqid missing from the FASTA; a duplicate FASTA contig; paired files with unequal record counts; incompatible
  mate names; conflicting mate designators in a single-end header; a truncated `.fastq.gz`; and an outdir holding
  a foreign bundle.
- 3 edge positives must succeed: a Nanopore-only run builds no BWA index (`ontonly`); `--zip` with
  `--save_intermediates false` zips and publishes no intermediates (`cli_flags`); labels `Annotation` and
  `Annotation-2` get the track IDs `annotation-2` and `annotation-2-2` (`reserved`).

**Artifacts:** `<stamp>-negatives-<pid>/` with `RUN.txt`, one `<case>.log` and `<case>-out/` per case, the
generated inputs under `in/`, `work/` and `RESULTS.txt`.

### `tests/parity.sh`

Builds quickalign 0.1.0 from `jt-dockerfiles` commit `d9cea0f` as the image `quickalign:parity-d9cea0f` (only if
that image does not exist), runs it and `-profile test_single_reference,docker` on the same fixture, and compares
the two `refa.jbrowse` bundles. **Proves:**

- `compare_bundles.py`: the same file inventory; identical `config.json`, `local.template.jbrowse`, READMEs,
  resolvers, reference files, flagstat files and Trix index (`assembly_meta.json` minus `dateCreated`); identical
  decompressed GFF; identical BAM records and `@HD`/`@SQ`/`@RG` lines; the same manifest apart from provenance
  fields. Byte equality of the `.gz`/`.tbi`/`.bam`/`.bai` files is reported in `parity.json` but not required,
  because `@PG` lines differ by design.
- The old tool's own `quickalign.bundle.validate_bundle` accepts the new bundle.

SAM text for the comparison comes from the pinned samtools BioContainer.
**Artifacts:** `<stamp>-parity-<pid>/` with `RUN.txt`, `old-image.txt`, `old-run.log`, `new-run.log`, `old/`
and `new/` (both tools' outputs), `dumps/`, `parity.json`, `old-validator.log`, `work/` and `RESULTS.txt`, plus
`old-src/` and `old-build.log` when the old image was built.

## Fixtures

`tests/fixtures/` is committed and generated deterministically by `tests/fixtures/make_fixtures.py`. It holds three
references (refA and refB annotated, refC without a GFF, refB's files named `assembly.fasta` and
`annotation.gff3.gz`), four read groups (single, paired with same-basename mates, interleaved, Nanopore), the
multi-reference sheets `reads.csv`, `reads-reduced.csv` and `references.csv`, and the legacy 5-column
`read-groups.tsv` used by the single-reference profile and the parity gate. refA reproduces the quickalign 0.1.0
fixture sequences exactly. `tests/integration/fixture_expectations.py` records the expected results.
