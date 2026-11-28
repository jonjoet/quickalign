# RNA-seq coverage options: settled spec (phase 0)

Settled with the user on 2026-11-26. Source brief: `261126_JT_quickalign-jbrowse-additions-brief.md` (hand-built
additions to a bundle for an RNA-seq review). Issue #23 (stranded option, plus/minus coverage) is part of this work.
Integration branch: `feature/rnaseq-coverage`, cut from `main` at `c3b0aa5`. It is merged to `main` once at the end,
as 0.5.0. Phase plans are separate files next to this one.

This file is the spec that every phase plans against. Phase planners and implementers do not change its decisions.
Anything it leaves open is listed under "Open for the phase planner", or must be brought back to the user.

## Amendments

**2026-11-28, user decision (supersedes the flag table in Feature 1).** The four-pass mosdepth flag table below
double-counts overlapping mates, because it puts the two mates of a pair in different passes. A probe showed depth 2
where the existing coverage is 1. Fragment-filtered `samtools depth -s` fixed that but differs from mosdepth on
non-proper overlaps and on a deletion inside an overlap. The user chose the **mosdepth subtraction** method from field
research: the existing total `U` plus four passes on the original BAM, `X2 = -i 144 -F 1796`, `Y2 = -i 128 -F 1828`,
`A = -i 128 -F 1814`, `B = -i 32 -F 1862`, with `R = X2 - Y2 + A - B` (nonproper R2s assigned by their own
orientation). Forward library: plus = `U - R`, minus = `-R`; reverse: plus = `R`, minus = `-(U - R)`. This
reproduces the pinned mosdepth total exactly, with no temporary BAMs. X2/Y2 replace the first-proposed
`X = -i 96`, `Y = -i 64 -F 1812`, which select the same reads but hold overlapping mates in memory (plan review r1, M1).
The user requires the method to be **revertible**: one seam (`STRAND_DEPTH`), the method named in the manifest, method
tests separate from contract tests, and the method in its own commits. Details, evidence and fallbacks are in
`2026-11-28-rnaseq-phase1-stranded-coverage.md`.

## Shape

- Each feature is a separate option that can be turned on by itself.
- `--rnaseq` only sets defaults for those options. An option the user sets explicitly always wins.
- Everything is computed from the inputs quickalign already receives. No external count matrices, no TMM, and no
  scale-factor tables.
- New tracks go through `make_config` and the manifest, like the existing ones. `config.json` still equals
  `make_config()` of the manifest, and `local.template.jbrowse` (Desktop) is generated from it. Desktop parity
  needs no separate work.
- The manifest goes to **schema 5**. Schema 4 is skipped: it was used by the unmerged PR17 branch
  (`preserve/pr17-mixed-population-for-schav`). Phases 2 and 3 extend schema 5 before it is released.
- The existing rules in `CLAUDE.md` still apply: one container per tool, stdlib-only `bin/` scripts,
  cache-stable meta maps, eager-only samplesheet errors, strict syntax, and string-safe boolean params.

## Options

| Option | Values | Default | `--rnaseq` sets |
|---|---|---|---|
| `--strandedness` | `none`, `forward`, `reverse` | `none` | Required: the user must set it explicitly. Fail if it is missing. |
| `--stranded_coverage` | `off`, `add`, `replace` | `off` | `replace`. If `--strandedness none`, then `off`. |
| `--scaled_coverage` | `off`, `add`, `replace` | `off` | `replace` |
| `--groups` | path to a sheet (the fourth input) | unset | nothing (the user supplies it or not) |
| `--rnaseq` | `true`, `false` | `false` | — |

- `--strandedness` applies to the whole run and to **Illumina read groups only**. Nanopore groups always keep
  unstranded coverage.
- `--stranded_coverage add|replace` with `--strandedness none` is an error, raised in `validateParams()`.
- `add` produces both forms. `replace` produces only the new form.
- `--rnaseq` does not touch `--skip_display_tracks`, the aligner or any other option.
- The option names may change later if they turn out to be awkward. Keep their parsing in one place
  (`validateParams()` and its helpers), so a rename stays small.

## Feature 1: stranded coverage (phase 1)

- **Align once.** Strandedness does not change alignment. The aligner's BAM is used for both unstranded and
  stranded coverage.
- No spliced alignment. RNA-seq mode assumes unspliced transcripts, and the README says so. A later version may
  add `minimap2 -x splice:sr` with `-u f`. The pinned minimap2 2.31 has both (checked on 2026-11-26). The
  strandedness option added here is the input that mode would need.
- **No temporary BAMs** unless the flag route below turns out to be impossible. If so, stop and bring it back to the
  user before using temporary BAMs.
- Flag route: `MOSDEPTH` passes, each selecting one set of reads with `-i`/`-F`, then a stdlib sum where a strand
  needs two sets. In mosdepth 0.3.14, `-i` keeps reads with *any* of the given bits and `-F` drops reads with *any*
  (checked from `mosdepth --help` in the pinned image on 2026-11-26). Each `-F` below is the coverage contract's 1796
  plus the bit that excludes the other set.

  | Reads | mosdepth | Reverse library | Forward library |
  |---|---|---|---|
  | paired, R1 reverse | `-i 16 -F 1924` | plus | minus |
  | paired, R2 forward | `-i 128 -F 1812` | plus | minus |
  | paired, R1 forward | `-i 64 -F 1812` | minus | plus |
  | paired, R2 reverse | `-i 16 -F 1860` | minus | plus |
  | single, reverse | `-i 16 -F 1796` | plus | minus |
  | single, forward | `-F 1812` | minus | plus |

- **Invariant:** plus + minus = unstranded at every base. Paired BAMs hold only records that are exactly read 1 or
  read 2 (the existing `MINIMAP2_ALIGN` guard), so the sets partition the counted reads. Tests must check this
  invariant.
- The minus strand is stored as **negative** values, so a track can show it as a mirror image.
- Display: **mirrored first.** Each Illumina read group gets one track, plus above zero and minus below. The
  all-samples overlay gets a stranded form as well. If the browser test shows that JBrowse 4.3.0 does not render
  negative values correctly in these tracks, fall back to a multi-row line track. This is decided by browser
  evidence within phase 1. Record the evidence in the phase plan or its handoff.
- Log scale does not work with negative values, so the README tells users to keep these tracks linear.

## Feature 2: scaled coverage (phase 2)

- Scale = 10^6 / N. N is the number of primary, mapped, not QC-failed, not duplicate reads in that reference's BAM,
  taken from the existing `SAMTOOLS_FLAGSTAT` output. The unit is depth per million mapped reads.
- Scale factors are per (reference, read group). A read group assigned to two references gets two factors.
- Scaling applies to every coverage form produced (unstranded and stranded) in the step before
  `bedGraphToBigWig`. It is a stdlib Python step in the utility image; no pyBigWig or numpy.
- The manifest records each factor, N, and a plain statement of the method. That statement includes that it does
  not correct for rRNA or other composition effects.

## Feature 3: groups sheet and grouped overlays (phase 3)

- The fourth input: `--groups`, a sheet with the columns `overlay,group,label`.
- Each `overlay` becomes one multi-line coverage track. Its lines are the read groups listed for it.
- `group` sets the colour. Each group gets one hue, the same in every overlay. Each member gets a shade of that hue.
- Each `label` must be a read-group label from `--input`. Errors are raised eagerly, like the other samplesheet
  errors.
- The overlays use the coverage form that the options select (stranded and/or scaled, where on).

## Default view (phase 3)

- The rule depends on the groups sheet, not on `--rnaseq`.
- With a groups sheet, its overlays open in place of the all-samples overlay. The all-samples overlay stays in the
  config.
- Without one, the all-samples overlay opens in the form the coverage options produce.
- The default alignment track keeps its current rule.
- No per-run choice of tracks or starting locus.

## Out of scope (deferred)

- Spliced alignment (see feature 1).
- Gene-list tracks and bookmarks built from the GFF. The GFF is used only for the bundle (validation, sorting,
  indexing, text search). Building feature lists from it would be annotation analysis. A plain BED pass-through
  may be added later.
- TMM or any normalisation that needs an external count matrix.
- Nanopore strandedness (direct RNA, cDNA kits).
- Serving the bundle with nginx/JBrowse Web, and the Share-button warning.

## Phases

Each phase has a fresh team: a Focused Astra Planner writes the phase plan, a fresh Opus reviewer reviews it, the
Sol implementer (xhigh, fast) implements it in its own worktree, and the Opus reviewer and the planner review the
code. The coordinating agent makes the final assessment and merges the phase into the integration branch. The
final merge to `main` is the user's.

1. **Stranded coverage:** `--strandedness`, `--stranded_coverage`, mosdepth flag passes and the stdlib sum,
   negative minus strand, mirrored tracks (per read group and in the all-samples overlay), schema 5, and the
   browser rendering test. Ends with the full verify chain from `CLAUDE.md` passing, plus the new tests.
2. **Scaled coverage:** `--scaled_coverage`, flagstat-derived factors, and scaling of both forms.
3. **Groups and RNA-seq mode:** `--groups`, grouped overlays with automatic colours, the default-view rule,
   `--rnaseq`, version 0.5.0, README and `assets/params.example.yaml`.

Cache expectations for every phase, checked with `tests/integration/check_rerun.py` under `-resume`:

- Changing `--strandedness` or `--stranded_coverage` re-runs only the stranded coverage tasks and the bundle stage.
- Changing `--scaled_coverage` re-runs only the scaling tasks and the bundle stage.
- Adding or editing `--groups` re-runs only the bundle stage.
- Alignment and reference preparation stay `CACHED` throughout.

## Open for the phase planner

1. File names and track IDs for the new products. Proposal, unverified: `coverage/<track>.plus.bw` and
   `coverage/<track>.minus.bw`, scaled forms under a `.scaled` infix, and overlay IDs in the existing `overlay:`
   form.
2. With `add` on both coverage options there are four forms. Which overlays exist, and which form each uses.
   Recommendation: the all-samples overlay exists for every form produced, and the groups overlays use the
   preferred form only (stranded over unstranded, scaled over raw).
3. How `--rnaseq` tells "set by the user" from "default" in Nextflow 26.04 params.
4. The exact flagstat lines that give N, and what a zero N does (fail, or an all-zero track with a null factor).
5. Stdlib summing of per-base bedGraphs: correctness at interval boundaries, and run time on a deep sample.
6. Groups sheet edge cases: a listed label not assigned to a bundle's reference, an overlay with no members in a
   bundle, duplicate rows, the palette size limit.
7. Mixed bundles (Illumina stranded plus Nanopore unstranded): how the stranded all-samples overlay presents them.
