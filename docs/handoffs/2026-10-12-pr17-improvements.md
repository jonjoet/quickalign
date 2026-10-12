# Handoff: quickalign improvements separated from PR17

Prepared 2026-10-12 by GPT-6 Astra (`gpt-6-astra`).

## Task and authority

The user requested a new quickalign branch that incorporates independent improvements
from PR17, retains display-BAM skipping, and corrects Illumina mapping, while excluding
mixed-analysis features. Preserve the full feature code for later SCHAV reuse.
This handoff prepares that work; no extraction has been implemented yet.

Work from current main in a new branch/worktree, suggested name
`improve/pr17-mapper-and-display`. Do not start from PR17 and attempt to
subtract its features, or start from the documentation branch holding this file.
First produce a concise classification of the diff: independent improvements,
feature-dependent work, and scope decisions needing clarification.

The user's final clarification supersedes the earlier "only improvements already
in PR17" limit: **include the Illumina switch to minimap2 `-x sr -B4` and retain
the ability to skip display BAMs entirely; exclude mixed analysis and circular-
reference support.** ONT retains `-x map-ont`. These choices are authorized; do not
ask the user to reconfirm them.

Reasoning: quickalign is for quick visualization. The user accepts some alignment
artifacts at a circular reference's origin for that purpose. Do not add reference
rotation, dual-frame ownership, topology inputs or circular BAM reconstruction.
This tolerance does not excuse the independently diagnosed BWA-MEM2 linear-placement
defect, which the mapper correction addresses. SCHAV's analytical requirements remain
a separate discussion.

## Verified state and preservation

Checked 2026-10-12:

| Reference | Commit |
| --- | --- |
| quickalign main and origin/main | `a2863b5d0aa40b66bff768b80437be6f173d09a6` |
| PR17 head, local and remote `qbk-polly/feature/mixed-population` | `426a4fd8e8a72556868fd9bb67f3999ab9c55cdb` |
| Dedicated remote preservation branch `preserve/pr17-mixed-population-for-schav` | `426a4fd8e8a72556868fd9bb67f3999ab9c55cdb` |
| Documentation branch before this handoff, `docs/sequence-analysis-scope-2026-10-12` | `ec3da007eb8b7e0b174383b2faf149d46defb577` |

[PR17](https://github.com/jonjoet/quickalign/pull/17) is open and draft.
The preservation branch was created and its remote SHA verified during this handoff.
Keep it unchanged; use other branches for new work. Do not delete or rewrite the
existing feature branch, close PR17, merge, or push main under this authorization.
Recheck refs before starting; report if the baseline has advanced.

The feature checkout is
`/home/qbk/qbk-code/quickalign/.worktrees/qbk-polly/mixed-population/feature`.
It was clean when inspected. Preserve its files and other task worktrees.
Main already has the narrower alignment-and-tracks scope; there is no merged
mixed-analysis implementation to revert.

## Read these exact files

In `/home/qbk/qbk-code/quickalign`:

- `AGENTS.md` (and applicable inherited instructions), `README.md`, `tests/README.md`.
- This file: `docs/handoffs/2026-10-12-pr17-improvements.md`.
- Existing immutable specifications in `docs/superpowers/plans/`: read, do not edit.

In `/home/qbk/qbk-code/schav`:

- `docs/discussions/sequence-analysis-scope.md` — maintained product boundaries.
- `docs/research/2026-10-10-circular-reference-findings.md` — findings and limits.
- `docs/handoffs/2026-10-12-design-continuation.md` — parallel discussion task.

Historical local sources, only if investigating circular work:

- `/home/qbk/qbk-code/quickalign/.polly/pr17-circular-implementation-handoff-2026-10-11.txt`
- `/home/qbk/qbk-code/quickalign/.polly/circle-detection-frequency-2026-10-10/REPORT.txt`
- `/home/qbk/qbk-code/quickalign/.polly/circle-detection-frequency-2026-10-10/OPUS_FINAL_REVIEW.txt`

The old handoff's instructions to implement on PR17 and integrate calling are
superseded by this scope. Its scientific evidence remains useful. These ignored
local files are not guaranteed to exist in a fresh clone; the tracked research
summary preserves their key findings and provenance.

## Extraction map and cautions

Inspect `git diff main...426a4fd8e8a72556868fd9bb67f3999ab9c55cdb`.
The feature branch contains 15 commits and intertwined integration changes;
whole-commit cherry-picking is not an adequate separation strategy.

| Area | Treatment |
| --- | --- |
| Duplicate JSON-field rejection in `bin/qa_bundle.py` | Candidate independent hardening; establish which main-path defect it prevents and port focused validation. |
| Test source/provenance and reproducibility improvements | Candidate independent maintenance; retain useful safeguards without importing mixed-analysis test dependencies or extra infrastructure. |
| `--skip_display_tracks` | Explicitly retain. True skips all sampled/display BAM production while preserving full BAMs and coverage; false retains normal display generation. |
| FreeBayes, mixed-population options, VCF generation, accepted-variant browser labels | Exclude from this branch; preserve for SCHAV. |
| Full-depth A/C/G/T composition machinery | Preserve for SCHAV. Whether some composition belongs among quickalign's basic tracks remains open; do not infer permission to port it. |
| Circular mapping | Excluded: not implemented in PR17 and outside the requested extraction. |
| Illumina mapper replacement | Explicitly include minimap2 `-x sr -B4` despite its absence from PR17. Preserve ONT `-x map-ont`. |

Relevant PR17 source paths (read at the feature SHA, not main):

- `bin/qa_display_skipped.py`, `modules/local/display_skipped/main.nf`,
  `subworkflows/local/display_tracks.nf`: independent skip mechanism.
- `bin/qa_bundle.py`: skip handling is intertwined with schema 4 mixed-analysis
  assets, validation, warnings and default views. Do not copy it wholesale.
- `subworkflows/local/utils_quickalign/main.nf`, `workflows/quickalign.nf`,
  `subworkflows/local/build_bundles.nf`, `conf/modules.config`,
  `nextflow.config`, `assets/params.example.yaml`: routing and interface coupling.
- `tests/unit/test_display_skipped.py`: focused skip tests; integration assertions
  also live in mixed-analysis tests and would need independent extraction.
- `tests/extreme.sh`, `tests/mixed_dense_source.sh`: provenance patterns worth
  assessing. Dense-source commit `4dac6e705bdd05580f1405544d6364c1b3fd4e38`
  is an early reference, not a blanket recommendation to cherry-pick.

Retain main's schema 3 contract unless a separately justified change requires
otherwise. Do not carry schema 4 merely because PR17 uses it. Preserve full BAMs,
coverage, cache-stable metadata, strict samplesheet validation and per-bundle
software-version ownership. Test skip enabled and disabled without any mixed-analysis
outputs or dependencies. Skipping display BAMs does not mean skipping full alignments
or coverage, and should not silently load a potentially huge full BAM as a replacement
default display track.

## Mapper correction and verification

Use the existing pinned minimap2 tool where appropriate. Implement the Illumina
`-x sr -B4` route for paired, single and interleaved inputs with correct `PL:ILLUMINA`,
read-group/sample handling and sorting. The current ONT module hardcodes `map-ont`
and `PL:ONT`; appending flags alone is insufficient. For declared single reads,
preserve the researched `--frag=no` protection against adjacent duplicate read names
being inferred as fragments. Keep ONT behavior unchanged.

Inspect `subworkflows/local/align_reads.nf`,
`modules/local/minimap2/align/main.nf`, `modules/local/bwamem2/{index,mem}/main.nf`,
`subworkflows/local/prepare_references.nf`, planning utilities and version ownership.
Update BWA indexing/`needs_bwa` decisions, cache inputs and version cardinalities
consistently with the new route. Check the actual paths before editing.

Add direct raw-alignment truth regressions for the known linear-edge placement
failure and all three Illumina layouts, including single inputs with adjacent duplicate
names. Verify the final `sr -B4` commands, read groups, sort/index/browser compatibility,
coverage and an unchanged ONT route. Historical `sr` recovery is not acceptance of
the new production path. Update mapper documentation, examples and relevant pinned
expectations without weakening assertions. Document the accepted circular-origin
limitation; do not implement circular correction to make a fixture pass.

## Research boundary

Do not mistake absence from PR17 for an undecided mapper choice. The saved research
diagnosed wrong linear placements in the pinned BWA-MEM2 2.3 binary; minimap2 `sr`
recovered the frozen placement panel. The user had already selected switching
Illumina to minimap2, with the later setting `-x sr -B4`. On 2026-10-12 the user
explicitly recalled that decision and then included the correction in this task,
independently of circular support. See the maintained SCHAV
research note's section "Separate linear-placement defect and selected mapper
direction" for the diagnosis, exact source paths and limits of the comparison.

Circular research remains relevant to later architecture discussions, but is not
part of this implementation task. It used one error-free, repeat-free 4096-base
circle, one seed and planted substitutions; it selected count rows from two
mapping frames. It did not stitch BAMs, generalize circular coordinates, or run
FreeBayes. Read the maintained research summary for details rather than treating
the old implementation handoff as a current instruction.

## Execution and acceptance

1. Read applicable instructions, check current Git state and Paseo agents, and obtain
   an isolated worktree/branch from main. Do not disturb the documentation checkout.
2. Verify the preservation ref above before modifying anything. Keep the feature
   branch's full history accessible to the later SCHAV implementation.
3. Record a reviewed scope table: what is being extracted, what is excluded, and why.
   Include the authorized mapper correction and display skipping; exclude mixed
   analysis and circular-reference support. Other independent maintenance candidates
   still require an audit of their value and dependencies.
4. Implement the agreed improvements with relevant README/example updates and focused
   regression coverage. Avoid feature-dependent defaults, assets or containers.
5. Run required checks appropriate to the actual changes. Follow repository Docker
   and Nextflow instructions; baseline entry points include lint, unit, functions,
   sampling, window_counts, pipeline, negatives and extreme. Explain any check not
   applicable to the scoped work; historical PR17 results do not validate a new tree.
6. Put test/probe output under `~/qbk-code/tmp/quickalign/<run>/`, write `RUN.txt`
   before the first command, and preserve results. Report exact artifact paths,
   tested commit and dirty state, outcomes, remaining limitations and branch SHA.

Success is a reviewable branch containing only agreed quickalign improvements,
with the excluded features still preserved remotely for SCHAV. Do not merge it.
Follow the repository's model-attribution rule when committing.

