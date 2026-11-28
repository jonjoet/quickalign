# Stranded coverage: how the mosdepth subtraction method works, and how we got there

Written 2026-11-28 by the coordinating agent (Claude Opus 5.5) at the end of phase 1, as a starting point for
understanding the method. It explains *why* the shipped method is correct and records the decisions behind it.
The authoritative specification is elsewhere:

| What | Where |
|---|---|
| Recipe the code executes (masks, formula, library assignment, sign) | `bin/qa_strand_methods.json` |
| User-facing rules and limits | `README.md`, "Stranded coverage" |
| Settled decision and amendment | `docs/superpowers/plans/2026-11-26-rnaseq-coverage.md`, "Amendments" |
| Approved implementation plan, fallbacks, evidence index | `docs/superpowers/plans/2026-11-28-rnaseq-phase1-stranded-coverage.md` (§1, §8, §9) |
| What the review fix round changed | commits `7f19bee`..`b817633`, merge `002f8e2` |

## 1. The problem

Stranded RNA-seq coverage needs, at every base, the depth of fragments from plus-strand transcripts and the depth
from minus-strand transcripts. For paired reads the strand belongs to the **fragment**, read from read 1's
orientation: in a reverse (dUTP) library a pair whose read 1 maps reverse came from a plus-strand transcript.

Two constraints made this hard:

1. quickalign's existing unstranded coverage is `mosdepth --flag 1796`, which counts the overlapping bases of a
   proper pair **once**. We wanted plus + |minus| to equal that existing track exactly.
2. The user wanted no temporary filtered BAMs, and mosdepth needs an indexed file, so it cannot read a filtered
   stream. Each mosdepth pass can only select reads by flags: `-i` keeps a read with **any** of the given bits,
   `-F` drops a read with **any** of them.

mosdepth only counts an overlap once when **both mates are in the same pass**. Any method that puts the two mates of
one fragment into different passes and adds the results counts the overlap twice.

## 2. The idea

No single `-i`/`-F` pass can select "both mates of every reverse-R1 fragment and nothing else". Plus-strand mates
of a forward-library FR pair carry R1 {0x40, 0x20} and R2 {0x80, 0x10}; minus-strand mates carry R1 {0x40, 0x10}
and R2 {0x80, 0x20}. `-F` cannot use any of those four bits without dropping a wanted record, and then `-i` cannot
hit both wanted records without hitting an unwanted one.

Subtraction gets around this. Take a pass that keeps **both mates** of every reverse-R1 fragment (so mosdepth
corrects their overlap) plus some extra reads that are **alone** in the pass (so they need no correction). Then
subtract a second pass that keeps exactly those extra reads. What remains is the reverse-R1 fragments, overlap
counted once.

Shipped passes on the original BAM (`mosdepth-subtraction-v1`):

| Pass | mosdepth flags | Reads kept |
|---|---|---|
| U | `-F 1796` | everything eligible (the existing unstranded track, reused) |
| X2 | `-i 144 -F 1796` | every R2 (0x80) and every reverse read (0x10) |
| Y2 | `-i 128 -F 1828` | R2s whose mate is forward (1828 = 1796 + 0x20) |
| A | `-i 128 -F 1814` | nonproper R2s mapped forward (1814 = 1796 + 0x10 + 0x2) |
| B | `-i 32 -F 1862` | nonproper R2s whose mate is reverse (1862 = 1796 + 0x40 + 0x2) |

`R = X2 - Y2 + A - B`. Forward library: plus = `U - R`, minus = `-R`. Reverse library: plus = `R`,
minus = `-(U - R)`. Minus is stored negative for the mirrored display.

**Why X2 - Y2 is the reverse-R1 fragments.** X2 holds both mates of a reverse-R1 pair: R1 because it is reverse,
R2 because it is R2. For a forward-R1 pair, X2 holds only the R2, alone. Y2 holds exactly those lone R2s, plus R2s
whose R1 is unmapped, which X2 also holds. They cancel. So X2 - Y2 = R1-reverse fragments, with their overlap
corrected inside X2.

**Why A and B.** For proper pairs, read 2 follows its mate's flag. For a **nonproper** read 2, including one whose
read 1 is unmapped, that mate flag may be missing or meaningless. minimap2 2.31 leaves 0x20 unset on an R2 whose R1
is unmapped. So B removes the mate-flag-based assignment of nonproper R2s, and A adds them back by their own
orientation (forward R2 = reverse fragment). A nonproper R1 already uses its own orientation.

Every part of U lands on exactly one strand, so plus + |minus| = U exactly, in integers, at every base. The merge
(`bin/qa_strand_depth.py`) fails closed if `0 <= R <= U` is ever violated.

## 3. Worked example (measured, not illustrated)

Four fragments, by Astra (gpt-6.2-astra), verified with pinned mosdepth 0.3.14 and an independent split-BAM check.
The original drawing used the first masks, X and Y (section 4). The X2 and Y2 rows below were measured on the same
fixture for this note. R is identical at every base.

```text
Four fragments on one reference (one character per base, coordinates 1-based)
F = proper, R1 forward       P = proper, R1 reverse
D = discordant, both reverse  S = singleton, only R2 mapped

Record   FLAG               1         2
                   123456789012345678901234
F1  R1    99            ------>
F2  R2   147                     <------
P1  R1    83                 <-------
P2  R2   163             ------->
D1  R1   113          <-------
D2  R2   177                <---
S1  R1    69       (unmapped)
S2  R2   137                  ---->

Which records each pass keeps (x = kept). All passes exclude mask 1796.

Pass   -i     -F    F1 F2 P1 P2 D1 D2 S1 S2
U       .   1796    x  x  x  x  x  x     x
X2    144   1796       x  x  x  x  x     x     R2, or reverse
Y2    128   1828       x                 x     R2 with forward (or unset) mate flag
A     128   1814                         x     nonproper forward R2
B      32   1862                   x           nonproper R2 with mate-reverse
(first masks: X = -i 96 kept F1 P1 P2 D1 D2; Y = -i 64 -F 1812 kept F1)

P1 and P2 are both in X2, so mosdepth counts their overlap (bases 11-14) once.
F2 and S2 are alone in X2 and are removed by Y2. D2 is removed by B; S2 is added back by A.

Base                          9  10  11  12  13  14  15  16  17
U                             3   4   4   4   3   2   3   3   2
X2                            2   3   3   3   3   2   3   3   2
Y2                            0   0   0   1   1   1   2   2   1
A                             0   0   0   1   1   1   1   1   0
B                             0   1   1   1   1   0   0   0   0
R = X2 - Y2 + A - B           2   2   2   2   2   2   2   2   1

Forward plus   = U - R        1   2   2   2   1   0   1   1   1
Forward minus  = -R          -2  -2  -2  -2  -2  -2  -2  -2  -1
Reverse plus   = R            2   2   2   2   2   2   2   2   1
Reverse minus  = -(U - R)    -1  -2  -2  -2  -1   0  -1  -1  -1
plus + |minus|, either lib    3   4   4   4   3   2   3   3   2
```

At base 13: R = 3 - 1 + 1 - 1 = 2. A forward library stores (+1, -2), a reverse library (+2, -1); both recover
U = 3. With the first masks the same base was 2 - 0 + 1 - 1 = 2.

## 4. Decision timeline

| Date | Step | Outcome and reason |
|---|---|---|
| 2026-11-26 | Spec: four mosdepth flag passes (R1 rev, R2 fwd, R1 fwd, R2 rev), summed per strand | **Wrong.** The planner's first probe: a proper overlapping pair gave depth 2 where U is 1, because the mates were in different passes. |
| 2026-11-26 | `samtools depth -aa -s` with an htslib filter, fragment strand from read 1 | Fixed that case and matched U on a 25,000-pair alignment, but differed from mosdepth in two edge classes: nonproper overlapping mates (mosdepth counts twice, samtools once), and a deletion inside an overlap (samtools undercounts). |
| 2026-11-27 | Field research (Opus and Astra, independently) | Section 5. Astra found the subtraction route: exact mosdepth parity, no temporary BAMs. Opus found the minimap2 0x20 singleton issue. |
| 2026-11-28 | User chose subtraction with X = `-i 96`, Y = `-i 64 -F 1812`, own orientation for nonproper R2s; required revertibility | Revertibility: one seam (`STRAND_DEPTH`), the method named in the manifest, method tests separate from contract tests, method in its own commits, fallbacks documented. |
| 2026-11-28 | Plan review r1 (Opus), M1 | X and Y keep each overlapping forward-R1 pair's R1 alone in the pass, and mosdepth stores the leftmost mate waiting for a partner that never comes: about 296 MB per pass on 1M overlapping pairs, versus 7 MB for U. **X2/Y2** select the same difference, but the lone record is the right-hand R2, which mosdepth never stores: about 8 MB. Same R on every valid fixture. |
| 2026-11-28 | Implementation (Sol) | Benchmarks at `b817633`: five passes 4.5x U (standard panel) and 3.0x U (99.6% overlapping), peak 55 MB and 105 MB; merge about 340k rows/s, 500M rows in 24 min. |
| 2026-11-28 | Code review fix round | Merge binds passes by **name**, not position. The active method ID is selected once inside the seam (a second, older recipe can stay readable). `overlay` reserved as a track ID. Tail validation no longer relies on `assert`. |
| 2026-11-28 | Coordinator ruling on binary32 | BigWig stores 32-bit floats. plus + |minus| = U is exact in integers at the seam always, and in published BigWigs up to 2^24 per base. Documented, not fail-closed. |

## 5. What the field does, and where we differ

From the two independent field-research reports (2026-11-27):

- **Overlapping mates count twice almost everywhere:** nf-core/rnaseq (`bedtools genomecov -split -du -strand ±`,
  no scaling), ENCODE long-RNA (STAR `--outWigStrand Stranded`), deepTools `bamCoverage --filterRNAstrand`,
  RSeQC `bam2wig.py`, STAR, igvtools. Only mosdepth and megadepth (recount3) correct proper-pair overlaps, and
  neither splits by strand. **We count once** to keep parity with quickalign's existing unstranded track.
- **Strand rules** agree on normal FR pairs and differ on improper pairs and singletons: read 1's orientation
  (bedtools `-du`, igvtools), read 2's (deepTools), or each mate's own (STAR, RSeQC). **Ours is a hybrid:** proper
  pairs by read 1, nonproper R2s by their own orientation.
- **D and N** are not counted as coverage by any of them by default. Neither are they here.
- **Display:** two positive tracks is the norm (nf-core, ENCODE). RSeQC and nascent-RNA pipelines store minus
  negative; UCSC can negate on display. JBrowse 4.3.0 has no negate setting, so **we store minus negative** in its
  own file, which keeps both depths where both strands are transcribed.
- **Scaling** (phase 2): deepTools scales each strand by its own read count, which puts the strands on different
  scales. We will use one factor per library for all forms.

## 6. Known limits

- **Assumptions:** mapper-consistent mate flags and a unique QNAME per template. Reused names and contradictory
  mate flags change the result; both are pinned as known limitations in the tests.
- **Paired-record guard:** the method relies on every record in a paired BAM being exactly read 1 or read 2. Both
  aligner routes enforce it (BWA-MEM2 since phase 1).
- **mosdepth 0.3.14 contained-mate undercount:** a proper mate lying wholly inside its longer mate loses depth after
  the short mate ends. U already has it; the strand tracks reproduce it exactly. Issue draft:
  `~/qbk-code/tmp/quickalign/20261126-205833-stranded-coverage-field-research-3401347/issue-draft-mosdepth-contained-mate.md`.
- **Residual mate-table retention:** an overlapping R2 that sorts first or ties its mate can stay in a pass's mate
  table until the end of its contig.
- **Merge speed on large genomes:** worst case (depth changes at every base of a 3.1 Gb genome) extrapolates to
  about 12.5 h per track.

## 7. Fallbacks, if the method is reverted

From the plan, §8:

- **`samtools depth -aa -s` with a fragment filter:** no temporary BAMs. Differs from mosdepth on nonproper
  overlaps and on deletions inside overlaps, so either U is recomputed by samtools too (changing existing tracks), or
  plus + |minus| = U becomes inexact.
- **Split-BAM then mosdepth** (today's test oracle promoted to production): exact and simplest to explain, but writes
  two filtered BAMs and indexes per track. Needs the user's approval.

## 8. Evidence (host tmp, marked `.nosweep`; not part of the repo)

All under `~/qbk-code/tmp/quickalign/`:

| Directory | Contents |
|---|---|
| `20261126-202908-phase1-plan-3380444/scratch/paired-flags/` | the double-count failure of the first flag table |
| `20261126-202908-phase1-plan-3380444/scratch/fragment-depth/` | samtools route and its 11 differing bases |
| `20261126-205833-stranded-coverage-field-research-3401347/{astra,opus}/report.md` | the two field-research reports |
| `20261126-205833-stranded-coverage-field-research-3401347/astra/schematic.md`, `astra/scratch/four-fragment-schematic/` | original schematic (X/Y masks) and its measured run |
| `20261128-173943-schematic-x2y2-1384089/` | the X2/Y2 rows in section 3 (`commands.txt`, `depths.tsv`) |
| `20261126-202908-phase1-plan-3380444/review-opus/` | plan reviews r1/r2, mate-table memory and alternative-mask probes |
| `20261128-070229-phase1-code-review-541595/{opus,astra}/` | code reviews and their probes |
| `20261128T072041Z-strand-benchmark-706805/`, `20261128T081853Z-stranded-coverage-1010157/` | final full benchmark; capstone with oracle, cache and browser evidence |

These directories will not survive a fresh clone or host migration. Sections 2-3 above, the tests in
`tests/strand_depth.sh` and `tests/unit/test_strand_depth.py`, and the fixtures under `tests/` are the durable
record.
