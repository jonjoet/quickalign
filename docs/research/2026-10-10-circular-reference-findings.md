# Circular reference findings informing sequence verification

> **Superseded on 2026-10-12.** The maintained research note is
> [Circular-reference findings in SCHAV](https://github.com/jonjoet/schav/blob/main/docs/research/2026-10-10-circular-reference-findings.md).
> The contents below are preserved as a historical snapshot. Continue research
> updates in the private SCHAV repository; original evidence paths remain historical.

Research completed 2026-10-10; implementation handoff prepared 2026-10-11;
discussion summary recorded 2026-10-12 by GPT-6 Astra (`gpt-6-astra`).
Original analysis: GPT-6 Astra; independent research review: Claude Opus 5.5.

This is a summary of saved research, not a new experiment or verification of new
product code. Its scope implications are recorded in the
[suite discussion](../discussions/sequence-analysis-scope.md).

## Findings and limits

The fixture used one error-free, repeat-free 4,096-base circle, one seed and planted
substitutions only. There were 54 distinct site/ALT entries at 42 positions. It did
not establish performance on real sequencing errors, true indels or varied circles.

Mapping the complete reads to original and half-rotated references, then selecting
one frame's complete count row per original position using fixed quarter ownership,
improved per-position fidelity over either frame alone. The selected prior direction
was minimap2 `sr -B4` for Illumina and standard `map-ont` for ONT.

With an exploratory screen of at least three observations and 1% support, Illumina
supported all 54 exact site/ALT entries. ONT supported 50 exactly; the remaining four
clustered substitutions were represented through an insertion, a shifted mismatch
and a deletion. Those signals came from the same passages and were not additive
mutant populations. At one position, excluding deletions from the A/C/G/T denominator
made the reference fraction appear 100% despite deletion evidence.

In both `sr -B4` layouts, the 46 ALT entries outside the two four-base clusters had
exact frequencies in this fixture, and all eight multiallelic sites had exact REF/ALT
counts. Worst per-base frequency error was about 1.03 percentage points at the difficult
clusters. Good results on this fixture are not a universal accuracy claim.

The five nominal-2% alleles had observable support, but PR17's default 5% reporting
threshold excluded them. Even perfect finite Illumina truth passed only 41 of 54
entries at that screen. Visibility, configured reporting and biological detection
limits are different questions. No decision was made to lower the default.

Truth-located local reconstruction recovered all 36 known local ALT sequences, but
excluded reads without suitable anchors. It was a diagnostic analysis, not blind
variant discovery, and did not erase per-base read-end losses. **FreeBayes was not
run in this circular experiment.** Caller-native representation and frequencies
remain an empirical question for any later implementation.

## Prior implementation direction and unresolved work

Before this scope reconsideration, the user accepted caller-native indel/complex
representations rather than requiring custom reconstruction into the planted SNPs.
That earlier direction does not authorize implementation during the current discussion.

PR17 already retains literal SNV/MNP/insertion/deletion/complex alleles, native caller
outputs and per-ALT `AO/DP`. Its composition denominator and caller denominator differ.
Neither is automatically clone abundance, and ONT multi-lap passages are correlated.

The experiment selected count rows; it did not stitch BAM records or call/merge
two frame-specific VCFs. General odd/tiny contig lengths, event ownership at boundaries,
VCF lifting/anchoring and browser representation still require a defined contract.
The exact tested 4,096-base case used shift 2,048 and native zero-based half-open owned
interval `[1023,3071)` in each frame. Do not generalize that arithmetic without proof.

The useful architectural lesson is to keep alignment representation, count policy,
variant inference and evidence display distinguishable. Circular support can matter
to quickalign's coverage and viewing even if calling moves to the gcev successor.

## Source snapshots and original evidence locations

The research handoff examined quickalign main
`a2863b5d0aa40b66bff768b80437be6f173d09a6` and PR17 feature
`426a4fd8e8a72556868fd9bb67f3999ab9c55cdb`.
The current documentation work did not rerun experiments or independently revalidate
the raw artifacts; quantitative statements above are attributed to those saved reports.

Exact local durable source paths, read during this discussion:

- `/home/qbk/qbk-code/quickalign/.polly/pr17-circular-implementation-handoff-2026-10-11.txt`
- `/home/qbk/qbk-code/quickalign/.polly/circle-detection-frequency-2026-10-10/REPORT.txt`
- `/home/qbk/qbk-code/quickalign/.polly/circle-detection-frequency-2026-10-10/OPUS_FINAL_REVIEW.txt`

The same local evidence directory contains `PROVENANCE.json`, `SHA256SUMS`,
`calculate.py`, `supplement.py`, `verify_reconstruction.py` and compact supporting
tables. These ignored `.polly` files are not shipped by Git. This tracked summary
preserves the discussion-relevant findings, not the complete reproducibility packet.

Original retained output locations named in the handoff:

- `/home/qbk/qbk-code/tmp/quickalign/20261010T110629Z-circle-execution-readiness-2172049/tester/execution-01/`
- `/home/qbk/qbk-code/tmp/quickalign/20261010T195042Z-detection-frequency/v2/`
- `/home/qbk/qbk-code/tmp/quickalign/20261010T195042Z-detection-frequency/anchor10/`

Before reusing raw outputs as verification evidence, check their enclosing `RUN.txt`,
commit, dirty state and provenance. These paths may be swept or absent on another host.
Do not mistake historical reports for acceptance of later pipeline changes.
