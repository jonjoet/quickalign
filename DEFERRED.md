# Deferred work

This file lists the review findings that were deliberately left unfixed before merging `implement/nextflow`; it
is the source text for the repository's first GitHub issue, to be filed once the repository is pushed.

Finding ids (I1, M5, ...) refer to the final whole-branch review of commit `952f051`
(`final-review-952f051.md`). The first fix pass after that review addressed I3 (README only), M3, M4 and M9.

## I1. Default resource ceilings exceed small hosts

**Problem.** The default ceilings (`max_cpus 8`, `max_memory '32.GB'` in `nextflow.config`) and the example
file's (`max_cpus: 16`, `max_memory: 64.GB` in `assets/params.example.yaml`) are larger than many machines. The
`docker` profile uses Nextflow's local executor, which refuses, before it starts, any task that asks for more
memory or CPUs than the host has. The resource labels in `conf/base.config` (`process_high` 12 CPUs and 72 GB)
are clamped to the ceilings, so every alignment and indexing task asks for the full ceiling.

**Failure scenario.** On a laptop or a 16 GB workstation, the quick-start command from the README, or
`run.sh assets/params.example.yaml`, fails at the first BWA-MEM2 index with
`Process requirement exceeds available memory -- req: 32 GB; avail: 14.8 GB`. The message does not mention
`--max_memory`, and no test runs the defaults, because every test passes `-profile test*` or `--max_memory 6.GB`.

**Decision so far.** The user kept the defaults, because the production host has more than 400 GB of RAM and 48
CPUs, where they fit.

**Suggested fix.** A launch-time resource checker in `validateParams()` for the local executor. It would read the
host's limits with fully qualified calls, which strict syntax allows (`Runtime.runtime.availableProcessors()` and
`java.lang.management.ManagementFactory.operatingSystemMXBean.totalMemorySize`), and fail with a message such as
`ERROR: --max_memory 32.GB exceeds this host's 14.8 GB; lower --max_memory`. Related, smaller items from the
review: `BWAMEM2_INDEX` is single-threaded but labelled `process_high`, so it holds 8 CPUs for the whole indexing
run; `SAMTOOLS_FLAGSTAT` and `JBROWSE_BUNDLE` each ask for 12 GB (`process_low`).

## I2. `--max_memory` and `--max_time` are not validated

**Problem.** `conf/base.config` converts the values with `params.max_memory as nextflow.util.MemoryUnit` and
`params.max_time as nextflow.util.Duration`, and `validateParams()` checks neither. A number without a unit is
accepted as bytes. Other malformed values abort while the config is parsed, before any quickalign check runs.

**Failure scenario.**

- `--max_memory 32`, meant as 32 GB, parses as 32 bytes. The wrapper passes `docker run ... --memory 0m`, which
  Docker treats as no limit, and the local executor counts each task as needing almost no memory, so it starts
  as many high-memory tasks at once as the CPUs allow. The run succeeds with no memory ceiling at all and can
  exhaust the host's memory.
- `--max_memory 1.MB` fails at the first task with Docker's `Minimum memory limit allowed is 6MB` (exit 125).
- `--max_memory lots`, `--max_time 72` or `--max_time lots` stop the launch with only
  `ERROR ~ Unable to parse config file: '.../nextflow.config'`. The real cause (`Not a valid duration value: 72`)
  is only in `.nextflow.log`.

The README now describes this behaviour (fix pass for M9); nothing prevents it.

**Suggested fix.** Validate in `validateParams()`: require a unit
(`params.max_memory.toString() ==~ /^\s*\d+(\.\d+)?\s*\.?\s*(KB|MB|GB|TB)\s*$/`) and a floor
(`(params.max_memory as nextflow.util.MemoryUnit) >= 6.MB`), failing with
`ERROR: --max_memory must be a size with a unit such as 32.GB`. Format-check `--max_time` too, although the config
parser usually fails first. Add a `max_memory_unit` case to `tests/negatives.sh`.

## I3 (reconsider). A same-prefix bundle from a different job is overwritten

**Problem.** Bundles and ZIPs are published with `overwrite: true` (`conf/modules.config`), and the outdir guard
(`checkOutdir` in `subworkflows/local/utils_quickalign/main.nf`) lets through any name the current run would
produce. It cannot tell a re-run of the same job from a different job that happens to produce the same prefix.
quickalign 0.1.0 refused in this case (`jobs.py`: "Final bundle already exists"). The plan accepted overwriting
so that a re-run with an edited assignment works (plan Review Focus 4).

**Failure scenario.** Two unrelated experiments are run into the default `--outdir results`, without
`--sample_name`, against the same `genome.fasta` (reference id `genome`). The second run replaces
`results/jbrowse/genome.jbrowse` and its ZIP without warning. The same happens with two `--references` sheets
that share a reference id.

**Status.** The README used to say the guard keeps bundles from different jobs apart. The fix pass corrected it:
it now says that bundles whose names this run would produce are replaced, whichever run made them, and
recommends a distinct `--outdir` or `--sample_name` per experiment. The design question stays open.

**Suggested fix (the review's run-marker idea).** Write a small `<outdir>/jbrowse/.quickalign-run.json` that
holds the resolved `--input` and `--references` paths. Refuse to overwrite when the marker names a different
input sheet, unless `-resume` is in effect.

## M1 and M2. Run-wide tool versions, and bundles that are never cached

These two findings have one cause. `subworkflows/local/build_bundles.nf` collates every upstream `versions.yml`,
from all references, into a single run-wide file with `collectFile(...).first()`, and every `JBROWSE_BUNDLE`
task takes that file as an input.

- The file's content covers the whole run, so each bundle records every tool the run used (M1).
- The file is created fresh on every run, so `JBROWSE_BUNDLE`'s inputs never match the cache, and it is a single
  barrier that every bundle waits for (M2).

**M1 (accepted as-is by the user).** A bundle's manifest `tool_versions` and `jbrowse.cli_version` may list tools
that never touched it. In the capstone, the unannotated, Illumina-only `fixture_refC` records
`jbrowse.cli_version: "4.3.0"` (the `"not used"` branch in `qa_bundle.make_manifest` never fires in a mixed run),
`minimap2`, and `samtools: "1.22.1, 1.23.1"`; the Nanopore-only `fixture_refB` lists `bwa-mem2`. The README
sentence "records both versions ... when both were used" is true only run-wide.

**M2 (deferred).** Every `-resume` rebuilds, re-copies and re-zips every bundle, even the unchanged ones, and no
bundle starts until every alignment of every reference has finished.

- Failure scenario: after a run with real BAMs, a no-op `-resume` (or one that edits one reference's
  assignments) copies every BAM into a new bundle again, publishes another copy and re-zips it. The capstone
  re-run trace shows refB's and refC's `JBROWSE_BUNDLE` and `ZIP_BUNDLE` `COMPLETED`, although their inputs did
  not change. On a large run, one slow alignment for one reference also holds back every other reference's
  bundle.
- The plan accepted the re-run ("as intended"), so the cost is time and disk only.

**Suggested fix.** Build a per-reference versions file with deterministic content (keyed by `meta.reference` /
`meta.id`, adding `JBROWSE_TEXT_INDEX` only for annotated references), or pass the versions to `JBROWSE_BUNDLE`
as a `val` string. Either makes the bundle inputs stable, which fixes M2. Making the content per reference would
fix M1 at the same time; that part is optional, since the user accepts M1.

## M5. Edge cases in the outdir guard

**Problem.** `checkOutdir` (`subworkflows/local/utils_quickalign/main.nf`) treats every entry of
`<outdir>/jbrowse` that this run would not produce as foreign.

**Failure scenarios.**

- `dir.listFiles()` includes hidden entries, so a Finder `.DS_Store` in `<outdir>/jbrowse` blocks every re-run.
- Turning `--zip` off after a zipped run is refused, because the old `.zip` counts as foreign. The message is
  clear, but the README does not mention this case.
- Stale intermediates, for example a removed track's BAM under `intermediates/alignments/refA/`, are neither
  guarded nor removed, so `intermediates/` can hold files from earlier configurations.

**Suggested fix.** Skip dot-files in the guard, document the ZIP case, and note in the README that
`intermediates/` is not cleaned.

## M6. An input failure does not fail fast

**Problem.** `conf/base.config` sets `errorStrategy 'finish'`, which waits for every submitted task before it
stops the run.

**Failure scenario.** A truncated FASTQ caught by `CHECK_READS` is reported only after a concurrently running
`BWAMEM2_INDEX` finishes, which can take hours on a large genome. The run still fails closed and publishes no
bundle, because bundles wait on the versions barrier (see M2).

**Suggested fix.** Either document this (it does let `-resume` reuse the index once the input is fixed), or use
`'terminate'` for exit status 1, which is how `ValidationError` exits.

## M7. No end-of-run check that every planned bundle exists

**Problem.** `groupTuple` with `groupKey` sizes drops incomplete groups when the channel closes, and the
`combine`/`join` steps in `subworkflows/local/align_reads.nf` and `subworkflows/local/build_bundles.nf` drop
unmatched items silently. `planRun()` keeps them consistent by construction today (`needs_bwa`, every reference
has at least one track).

**Failure scenario.** A future edit breaks that invariant, for example by changing how `needs_bwa` is computed.
A reference's tracks then never meet their index, its bundle is never built, and the run still reports success
with one bundle missing.

**Suggested fix (defence in depth).** Add `failOnMismatch: true, failOnDuplicate: true` to the `join`s, or have
`MAPPING_SUMMARY` compare the references in its counts with the planned ids, passed as a `val`.

## M8. Test gaps

**Problem.** Some behaviour is covered only at the unit level, or only by small fixtures:

- A file name with glob characters (`r[1].fastq`) goes only through the planner (`tests/functions.sh`, the `crlf`
  case), never through a staged task.
- A truncated *plain* FASTQ, and truncation of a paired R2, are covered only by unit tests; the pipeline negative
  uses a truncated `.gz`.
- The `orderedTracks` shuffle case is a single reversal.
- No test runs the default resource ceilings (see I1).
- The minimap2 / samtools 1.23.1 parity rests on a two-read Nanopore fixture, which cannot exercise tie-ordering
  among records with equal coordinates.

**Failure scenario.** A staging or quoting regression for glob characters, or a samtools 1.23.1 sort-order
difference on real Nanopore data, would pass every current test.

**Suggested fix.** Add pipeline-level cases for the glob file name, a truncated plain FASTQ and a truncated R2,
and a multi-permutation shuffle case. Before retiring quickalign 0.1.0 (plan Decision 5), run one real-data
Nanopore parity comparison.

## M10. Nits

- **Locale-dependent ids.** Groovy `safeId` (`subworkflows/local/utils_quickalign/main.nf`) calls
  `toLowerCase()` with the JVM default locale. Under a Turkish locale, `I` becomes a dotless `ı`, so track and
  reference ids diverge from Python's `track_ids`. Fix: `toLowerCase(java.util.Locale.ROOT)`, written fully
  qualified for strict syntax.
- **Bare `--sample_name`.** A bare `--sample_name` arrives as the string `'true'`, passes the regex, and names
  every bundle `true_<id>`. Fix: reject the value `true` (as the boolean params are handled).
- **Track IDs can shift.** A read group's track ID can change when an earlier label that slugged to the same base
  is removed (for example `A b` and `a-b` give `a-b` and `a-b-2`; removing `A b` turns `a-b-2` into `a-b`). Its
  checks and alignments then re-run and its BAM is renamed. This follows from the 0.1.0 slug rule and is not
  documented. Fix: document it in the README's track-ID section.

## `qa_start_run` can silently reuse a run directory

**Problem.** `qa_start_run` in `tests/lib/common.sh` names each run directory
`<UTC stamp to the second>-<slug>-<pid>` and creates it with `mkdir -p`, which succeeds when the directory
already exists. (This was a deferred minor from Task 1 of the implementation.)

**Failure scenario.** Two runs with the same slug start in the same second with the same PID, for example in
separate sandboxes or PID namespaces that both report PID 2. The second run silently reuses the first run's
directory and overwrites its `RUN.txt`, which is the provenance record the host rules rely on, and the two runs'
outputs mix.

**Suggested fix.** Use plain `mkdir` (or `mktemp -d`), so that a collision fails loudly instead.

## Found during the fix pass

- **The example parameters file still suggests launching from the repository.** The header comment of
  `assets/params.example.yaml` says `Copy, edit, then:  ./run.sh my_run.yaml`, which implies running from the
  repository root. The README (fix pass for M9) now says to launch from a scratch directory, because Nextflow
  writes `work/`, `.nextflow/` and `.nextflow.log` into the current directory. Suggested fix: change the comment
  to `/path/to/quickalign/run.sh my_run.yaml`, run from a scratch directory.
