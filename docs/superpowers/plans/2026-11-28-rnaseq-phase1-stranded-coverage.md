<!--
Approved phase 1 plan (revision r2), copied verbatim from the planner's run directory below.
Planner: Focused Astra Planner (gpt-6.2-astra). Plan review: Opus reviewer (claude-opus-5-5), r1 "approve with changes",
r2 "approve". Planned against d32c9af on feature/rnaseq-coverage.
Source: ~/qbk-code/tmp/quickalign/20261126-202908-phase1-plan-3380444/plan-phase1-stranded-coverage.md
Reviews: ~/qbk-code/tmp/quickalign/20261126-202908-phase1-plan-3380444/review-opus/plan-review-r{1,2}.md

Items from review r2 for the implementer (coordinator: take all of them):
- N1: keep the full 500M-row merge benchmark out of the routine Verify line; routine `--benchmark` runs a pilot and
  extrapolates; the full run is required once at acceptance, with a time limit above the 2 h gate so a slow merge is
  measured, not killed.
- N2: the BWAMEM2_MEM paired-record guard goes in its own commit, separate from the method commits; document it in the
  README; restrict it to paired and interleaved groups; `tests/mapper.sh` takes the guard expression from module source.
- Nits: skip the two-size memory calibration unless a target fixture shows retained records; extract the guard
  expression from source in the mixed-layout fixture; read the method descriptor JSON in an eager helper.
-->

# Phase 1 implementation plan — stranded Illumina coverage

Reuse the existing mosdepth total and derive two signed bedGraphs from the original indexed BAM. On paired libraries, four additional filtered passes preserve the pinned total and handle nonproper R2s by their observed orientation.  
Put that calculation behind `STRAND_DEPTH`. Its callers consume plus and minus depth, and each bundle records which method produced them.  
Use one mirrored track per eligible group and one stranded all-samples overlay. JBrowse Web 4.3.0 rendered both signs at the same locus in both track types.  
Ship manifest schema 5 in this phase. Scaling, grouped overlays, RNA-seq defaults, the application version bump, spliced alignment, Nanopore strandedness and new GFF products belong outside it.

**Planning baseline.** Clean `feature/rnaseq-coverage` at `d32c9af170117c4959ded27af86e1d0210b55be3`. Apply the 2026-11-28 user decision in place of the paired flag table in `docs/superpowers/plans/2026-11-26-rnaseq-coverage.md`. Preserve the historical plans.

**Names.** Existing names below were checked against this commit or the pinned renderer source. Names in the **proposed names** table, new schema keys, and test command options marked **proposed** are implementation decisions, unverified until implemented. Milestone commands using them are acceptance commands for the implementer.

## Revision r2

| Review ID | Change |
|---|---|
| M1 | Adopted `X2/Y2`, verified both strand magnitudes, extended the paired guard to cover the BWA route in the plan, and recalibrated time and absolute memory gates on overlapping inserts. |
| M2 | Added a genome-scale merge benchmark with measured input-row throughput and a per-track time gate. |
| M3 | Required real Nextflow module executions and a split-oracle comparison against the pipeline’s own published BigWigs and BAM. |
| m1 | Settled the default all-samples overlay for `add` and `replace`; phase 3 layers group selection on top. |
| m2 | Measured and pinned both repeated-QNAME and contradictory-mate failures; documented input assumptions. |
| m3 | Isolated U, component and FAI staging paths and added a basename-collision regression. |
| m4 | Required complete tiling for present contigs and BGZF end-of-file validation. |
| m5 | Required overwrite on signed-intermediate publication and a numerical sense-flip readback. |
| m6 | Assigned IDs and masks to one method descriptor table; the merge emits the selected ID. |
| Nit 1 | Specified canonical integer zero in both output streams. |
| Nit 2 | Centralized strand eligibility before branching and strict joins. |
| Nit 3 | Documented the within-pass retention risk that remains with serial scans. |
| Nit 4 | Made display domain and per-source observations the primary browser assertions. |
| Nit 5 | Added all three new verification invocations to the repo developer-notes update. |
| Nit 6 | Documented the nested mosdepth module layout and its existing precedent. |
| Nit 7 | Specified and validated the empty method sentinel. |

## 1. Evidence and design decisions

### Verified facts

1. `DISPLAY_TRACKS` currently calls `MOSDEPTH` once per aligned group/reference and passes its compressed bedGraph to `UCSC_BEDGRAPHTOBIGWIG` with the reference FAI. The converter sorts intervals and supplies a zero interval for each absent contig. Both process names and their existing unstranded task inputs can be retained.
2. The first four-pass proposal gave depth 2 at `ctg:10–14` of a proper overlapping pair whose mosdepth total was 1. A direct samtools fragment filter fixed that pair but disagreed with mosdepth at eleven positions of the edge panel. Section 9 gives both records.
3. The accepted calculation matched independent split-BAM mosdepth on the original overlap, indel and nonproper cases, the contained-pair control and a 25,000-pair minimap2 alignment. With the revised masks the schematic at base 13 has `U,X2,Y2,A,B = 3,3,1,1,1`, hence forward `(+1,−2)` and reverse `(+2,−1)`.
4. A fresh minimap2 probe checked all 100 aligned positions of each half-mapped case. Both R2-only mapped flags (137 forward, 153 reverse) enter `X2` and `Y2`, whose contributions cancel. Only 137 enters `A` and neither enters `B`, giving unsigned `R` of 1 and 0 respectively.
5. In the pinned browser, `MultiQuantitativeTrack` with `MultiWiggleAdapter` and `MultiLinearWiggleDisplay` rendered simultaneous positive and negative BigWigs with `defaultRendering="multiline"` and `scaleType="linear"`. The per-group view and the mixed overlay showed a shared zero within each track. The third, unstranded series appeared once above zero.

6. I recomputed both magnitudes against the split oracle from the reviewer's nine depth streams at every header-declared base of eleven BAMs, checking the prior recipe in the same comparison. In `edges` and `panel`, only `single:11–20` differed, where `singleR` is unpaired flag 16 in a mixed-layout test BAM. The production minimap2 guard selected that record; all paired-only fixtures agreed, including both million-pair BAMs.
7. Algebra on an eligible record carrying exactly one mate bit gives `X2 − Y2 = 1` for a reverse R1 or an R2 with the mate-reverse bit. Both ends of a coherent reverse-R1 proper pair remain together in `X2`, so mosdepth applies its overlap correction. The extra R2 from a forward-R1 pair appears alone in both passes and cancels, assuming consistent flags and distinguishable QNAMEs.

### Inferences and choices

1. Keep the four extra paired scans sequential within one mosdepth task per group. Serial execution avoids four simultaneous mate tables. Within either `X2` or `Y2`, an unmatched overlapping R2 from an R1-forward pair can remain until contig end when R2 sorts first or at the same start; this includes equal-start, dovetailed and contained geometries meeting that predicate.
2. Keep the breakpoint merge in the Python utility image. The inputs already carry run lengths, so a per-base text conversion or a per-base Python array would consume unnecessary I/O or memory. Keep integer depth through the merge.
3. Store the two signed products in separate directories. Track IDs can contain dots, so `coverage/<track>.plus.bw` would collide with the existing unstranded product of a group whose ID is `<track>.plus`.
4. Use the unstranded Nanopore series once in the stranded all-samples overlay, with an explicit “unstranded” label. This keeps every assigned group represented even when Illumina unstranded BigWigs are omitted.

## 2. Interface, products and dependencies

**Proposed names** (new and unverified unless noted).

| Boundary or product | Chosen name and shape |
|---|---|
| Replaceable calculation | `STRAND_DEPTH` in `subworkflows/local/strand_depth.nf`. Input per eligible track is `[tmeta, bam, bai, U, fai]` plus a validated scalar library direction. Output data port `depth` is exactly `[tmeta, plus_bedgraph, minus_bedgraph]`, with task-local `plus.bedgraph.gz` and `minus.bedgraph.gz`, both zero-based, half-open integer bedGraphs. |
| Method-private tasks | `MOSDEPTH_STRAND_PASSES` in `modules/local/mosdepth/strand_passes/main.nf` and `MERGE_STRAND_DEPTH` in `modules/local/merge_strand_depth/main.nf`. The Python entry point is `bin/qa_strand_depth.py`. |
| Provenance | Companion ports `method` and `versions` keyed by the same `tmeta`. `method` carries one versioned string for the executed layout. `versions` carries only the tool-version files for this track. Neither alters `depth` or the BigWig converter's inputs. |
| Method descriptions | `mosdepth-subtraction-v1` for paired and interleaved, `mosdepth-orientation-v1` for single. Use a single proposed method-owned data file, `bin/qa_strand_methods.json`, keyed by these IDs, with applicable layouts, ordered pass names and integer include/exclude masks, formula and convention. The baseline U pass stays owned by existing `MOSDEPTH`; test its pinned mask against the descriptor. |
| Unstranded product | Existing `coverage/<track>.bw`, `<track>:coverage` and `overlay:coverage`. |
| Stranded products | `coverage/plus/<track>.bw` and `coverage/minus/<track>.bw`, backing one `<track>:coverage-stranded`; all-samples track `overlay:coverage-stranded`. These IDs use the existing generated-ID delimiter. |
| Durable test drivers | `tests/strand_depth.sh` for the method, including proposed `--benchmark`; `tests/stranded_coverage.sh` for pipeline, cache and browser contracts. |
| Stage before BigWig | The unstranded route has `[tmeta, U, fai]` and each signed route has `[tmeta, bedgraph, fai]`. Phase 2 can transform each selected stream at this boundary using the same per-reference/group factor. |

**Order.** Start with milestone 1, then benchmark the method in milestone 2. Milestone 3 may be developed independently of the counting implementation. Integration in milestone 4 needs milestones 1 and 3; milestone 5 exercises the integrated bundle. End with milestone 6.

## 3. Milestone 1 — implement the method and its independent oracle

1. Implement `MOSDEPTH_STRAND_PASSES` with the same pinned mosdepth image, threading convention and `process_low` label as `modules/local/mosdepth/main.nf`. Read the method descriptor once at workflow setup, select by layout and give the process its ordered additional-pass arguments as a `val` input; render the executable masks from those values. Stage the original coordinate-sorted BAM/BAI together and emit the named compressed per-base streams plus one `versions.yml`.
2. Reuse `MOSDEPTH.out.bedgraph` as `U` for every track, including Illumina in `replace`. Make this existing task the only producer of `U`. Route its summary and version as today.

| Layout | Stream | Pinned mosdepth flags | Records counted after base exclusions |
|---|---|---|---|
| All | `U` | `-F 1796` | Eligible unstranded records |
| Paired/interleaved | `X2` | `-i 144 -F 1796` | R2 **or** reverse alignment; the include mask matches any bit |
| Paired/interleaved | `Y2` | `-i 128 -F 1828` | R2 with the mate-reverse bit clear |
| Paired/interleaved | `A` | `-i 128 -F 1814` | Nonproper forward R2 |
| Paired/interleaved | `B` | `-i 32 -F 1862` | Nonproper mate-reverse record excluding R1, hence R2 in a paired group |
| Single | `F` | `-F 1812` | Forward alignment |
| Single | `V` | `-i 16 -F 1796` | Reverse alignment |

3. Implement a merge over sorted interval boundaries in `qa_strand_depth.py`. Use FAI order and lengths, keep one lookahead per input and synthesize zero only for a wholly absent contig in that input. Advance to the next start, end or contig boundary and coalesce adjacent equal values per output within each contig. Memory is proportional to the contig dictionary plus the fixed number of streams, independently of read depth and contig length.
4. Validate input rows before using them. For each **present** contig require first start 0, every subsequent start equal to the preceding end, and final end equal to the FAI length, also at stream EOF. Require known contigs in FAI order, positive-width bounded intervals and integer depth ≥ 0.

   Check the pinned mosdepth inputs for the canonical 28-byte BGZF EOF marker and verify gzip members as they are read. This detects a block-aligned truncation, including loss of a trailing whole contig and marker. Report `qa_common.ValidationError` with track, stream and coordinate/context for format, tiling or arithmetic failures; a failed task emits no products.
5. Apply the arithmetic below once per merged interval. Emit a complete zero contig as one zero interval and serialize integer zero as `0` in both outputs. Compare coalesced run text in tests, including zero on the minus stream.

| Layout and library | Intermediate check | Stored plus | Stored minus |
|---|---|---|---|
| Paired/interleaved forward | `R = X2 - Y2 + A - B` and `0 <= R <= U` | `U - R` | `-R` |
| Paired/interleaved reverse | Same unsigned `R` and bound | `R` | `-(U - R)` |
| Single forward | `F + V == U` | `F` | `-V` |
| Single reverse | `F + V == U` | `V` | `-F` |

6. Wire the private tasks into `STRAND_DEPTH`. Pass library sense only to the signed merge, keep `off/add/replace` outside the seam, and return the original `tmeta`. Stage merge inputs using `stageAs: 'total/*'`, `stageAs: 'passes/*'` and `stageAs: 'input/assembly.fasta.fai'`; bind streams by descriptor role, never by enumeration/completion order. Keep signed outputs in the task root. Return the merge’s method port, proposed `tuple val(meta), val(method_id), emit: method`, from the validated descriptor ID supplied to that task.
7. Add small stdlib merge tests for shared and staggered boundaries, a rejected leading, internal or trailing gap in one present contig, valid wholly missing first/middle/last contigs, an empty strand, non-lexical FAI order, adjacent equal values, large integers and the failure cases in steps 4–5. Include a case with different plus/minus depths on the same interval, which catches sign swaps that preserve the sum. Include a valid BGZF truncated exactly at a member boundary, a complete member with a partial-contig tail followed by an EOF marker, and an empty input containing only the marker. Use the actual pinned BGZF format for these seam tests. Pin the executed pass names/flags against the declared recipe.
8. Run a tiny proposed `tests/nf/strand_depth.nf` entry from the retained run directory with Docker enabled and the repository’s process labels/images. Import real `MOSDEPTH` and `STRAND_DEPTH`, stage FAI and the original BAM/BAI, and collect their actual outputs, trace and task `.command.sh` files. Exercise this entry in `tests/strand_depth.sh` for both directions; test code may inspect provenance but must never issue its own copy of the component commands.
9. Add the independent oracle to `tests/strand_depth.sh`. Use pinned samtools in tests to split one sorted group with `samtools view -b -e "$expr" -o R.bam -U other.bam input.bam`; index both and run pinned mosdepth `-F 1796` on each. For paired/interleaved use the following expression, and for single-end use `flag.reverse`. The predicate partitions records; the common exclusion mask is applied by mosdepth.

```text
(flag.read1 && flag.reverse) ||
(flag.read2 && ((flag.proper_pair && flag.mreverse) ||
                (!flag.proper_pair && !flag.reverse)))
```

10. Compare **each** signed output against its oracle at every reference base in both library senses, using zero on wholly absent contigs and rejecting partial input tilings. Separately assert `plus >= 0`, `minus <= 0` and `plus + abs(minus) == U`. Comparing with the original unfiltered `U` catches baseline changes; the split comparison catches strand errors the sum cannot detect.

| Required method fixture | Acceptance detail |
|---|---|
| Original proper pair and four-fragment field schematic | At the original overlap the total is 1; pin both signed magnitudes at schematic base 13. |
| Forward/reverse single-end, FR/RF proper pairs, separated pairs, two distinct overlapping fragments | Assert known orientations independently of the oracle expression; include both `paired` and `interleaved` routing. |
| Proper and nonproper FF/RR; contained `20M`/`5M` proper mates | Nonproper FF overlap has forward `(+1,−1)`. Keep pinned `U=0` at contained-pair base 17 even though the longer read extends past it. Check all positions and the split oracle on both strand classes. |
| Half-mapped pairs | Recreate the mapper fixture for R2 flags 137 and 153 and R1 flags 73 and 89, pin the mapped flags and 100 aligned bases. For a forward library, R2-only forward contributes minus and R2-only reverse contributes plus. |
| CIGAR and flag edges | Place `D` and `I` in each overlapping mate; include a solitary `D`, a skipped `N`, supplementary alignments, unmapped/secondary/QC-fail/duplicate records, an empty contig and a zero-mapped group. Pin `D_left:11` at `(+1,0)` for the forward pair. |
| Mapper-generated BAM | Include the 25,000-pair fixture or a deterministically regenerated equivalent, plus a group with both strands present. Exercise both supported Illumina aligners in integration; the method assumes unambiguous R1/R2 flags. |
| Mixed-layout negative and filename collision | Feed a flag-16 unpaired record to the real paired-output guard; assert rejection before counting for paired and interleaved groups. Use the normalized ID `x2` and private basename `x2.per-base.bed.gz` so U and X2 genuinely collide before role-specific staging. Assert the two distinct sentinel profiles arrive intact. |
| Reused QNAME across distinct proper templates | Port `scratch/r2-masks/assumptions/input.sam`. At `collision:10` the observed `(R,U−R)` is `(0,2)` and the split oracle gives `(1,1)`; pin the discrepancy across bases 10–14 as a known limitation. |
| Contradictory mate flags | In the same SAM, R1 reverse (83) and R2 omitting mate-reverse (131) give `(R,U−R)=(0,1)` versus oracle `(1,1)` at bases 10–14 of `contradiction`. The numeric bound passes. Pin this limitation and document it in the README and method assumptions. |

11. Enforce the method's paired-layout precondition on both alignment routes. `MINIMAP2_ALIGN` already rejects `!flag.paired || (!flag.read1 == !flag.read2)`; `BWAMEM2_MEM` at the planning SHA lacks that check. Apply the equivalent post-sort guard on the BWA paired/interleaved route in its existing image, including under `off` so policy flips never change alignment hashes. Reuse the guard assertion in `tests/mapper.sh` and include the exact invalid flag-16 record on both routes. Disclose the extra BWA guard scan separately from the five mosdepth passes.
12. Cover the method's proper-pair assumptions with equal-start mates in both record orders, both supported mappers, and a supplementary alignment whose orientation differs from its primary. Record any oracle discrepancy even if the range check passes. The algorithm relies on the flags and mate identities used by the pinned mosdepth implementation.
13. Port fixture generators and truth expectations into the repo tests. Use the evidence paths in section 9 for reconstruction, never as runtime dependencies. Keep all oracle BAMs under a test run with its own `RUN.txt`.

**Proof.** `bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/strand_depth.sh` must have zero oracle/total discrepancies for valid inputs, exact expected results for the two assumption-violation fixtures, and rejection of the mixed-layout fixture. Retain the first unexpected differing interval on failure. Commit this milestone as the counting implementation and method-specific tests, separate from public options, schema and browser changes.

## 4. Milestone 2 — measure dense-input cost

1. Benchmark the default `tests/lib/make_extreme.py` fixture (4,000,000 pairs of 2×150 bp, insert distribution N(350,50), 12,447 bp reference) **and** a matched short-insert panel (same pair count/read length, inserts N(220,30), both R1 orientations). Report each input’s observed overlap fraction. Store SHA/dirty state, seed, BAM checksum, image, threads and resolved task memory in the run evidence.
2. Time warm-cache U alone and the serial `U,X2,Y2,A,B` route on each BAM with identical threads and storage. Use a warm-up plus three interleaved measured rounds of actual production invocations; retain per-pass and total elapsed times, incremental four-pass cost, compressed sizes and the median within-round ratio to U. Measure the BGZF merge separately.
3. Record per-pass peak RSS in bytes inside the container using actual child resource usage (e.g. `wait4`) or a task-level peak measurement. Record maximum serial peak, ratio to U and the per-contig count of candidates retained without a passing mate in each scan; report the maximum contig separately. Use generator truth or a test-only flag/CIGAR/position audit, counting the qualifying same-contig proper, nonsupplementary overlapping records at/before mate start.
4. Calibrate a conservative bytes-per-retained-record estimate from two sizes of a stress fixture biased toward R2-first/equal-start geometry. Include matched ordinary-order controls to separate baseline depth-array memory from retention; project baseline plus conservative slope times the largest retained count in each target fixture. Report the observed and projected peak in bytes alongside the effective allocation.
5. Escalate before acceptance on OOM, or if measured/projected peak reaches **80% of the effective task memory in bytes**. This gives 4.8 GiB on a 6 GiB test task and 9.6 GiB on a 12 GiB `process_low` task; apply the lower effective limit wherever clamped. RSS/U is diagnostic only.
6. Escalate if either four-million-pair fixture exceeds **5.5×** U wall time for the full five passes. The independent million-pair measurements gave 3.05× for N(220,30) and 4.28× for N(400,30); 25% headroom on the slower ratio gives 5.35×, rounded up to 5.5×. These are proposed acceptance thresholds, distinct from measured limits.

### Merge throughput

1. Generate a deterministic 3.1-billion-base reference dictionary split into contigs of at most 250 Mb. The README shows genome-scale input and gives no finite maximum; this human-scale workload is a benchmark envelope. Use a 5-million-row-per-stream pilot and a full **100 million rows per stream** (500 million input rows across five streams, mean run about 31 bp in the full run).
2. Generate valid tiled BGZF inputs in FAI order with staggered boundaries, varying integer values satisfying the formula, and two nontrivial signed outputs. Stream generation and compression to the evidence filesystem; check available space first. Keep generation outside the timer and run the production merge on its normal inputs with normal output compression.
3. Record input and output row counts/bytes, elapsed time, peak RSS, output checksums, aggregate input rows/s and the per-track projection in `RESULTS.txt`. Validate output tilings and values against the generator's independent piecewise truth, including contig transitions. State the worst-case projection for five dense one-base streams across 3.1 Gb separately from the measured 500-million-row case.
4. Escalate if the full run takes over **2 hours per track** (about 69,445 aggregate input rows/s required) or crosses the task memory gate. Two hours leaves margin within the default four-hour `process_single` request and matches the test profile’s time ceiling. Report insufficient disk or a failed gate with the measurements before proposing a different implementation.

**Proof.** Proposed `bash tests/strand_depth.sh --benchmark` prints its exact evidence directory and PASS/escalation decisions for both scan fixtures, retained-record projection and full merge. Keep timings, RSS, rates, commands, `RUN.txt` and `RESULTS.txt`; include the benchmark with the method-specific commits.

## 5. Milestone 3 — options and schema 5

1. Add `strandedness = 'none'` and `stranded_coverage = 'off'` to `nextflow.config`. Centralize parsing in `subworkflows/local/utils_quickalign/main.nf` alongside `validateParams()` and `displayPolicy()`; use validated strings in routing and bundle inputs. Quote YAML enum values such as `'off'` in examples to avoid YAML boolean coercion.
2. Validate eagerly before channel construction. Keep existing boolean parsing and tests for bare flags and literal `'false'`. The new parameters are enums; require strings and reject bare flags, Boolean values, numeric values, lists and empty strings with parameter-specific diagnostics. For a YAML Boolean supplied to an enum, show the quoted spelling (for example `'off'`).

| Input | Required behavior |
|---|---|
| `--strandedness none\|forward\|reverse` with `--stranded_coverage off` | Accept; run only the existing unstranded coverage route. |
| `forward\|reverse` with `add\|replace` | Accept; enable strands for Illumina groups only. A Nanopore-only run is valid. |
| `none` with `add\|replace` | Fail in `validateParams()` with both parameter names and the required direction. |
| Any other type/value | Fail in `validateParams()` with the option name and its accepted values. |

3. Define one coverage-product representation alongside `BundleTrack` in `bin/qa_bundle.py`. Derive permitted forms from technology and the run options; use the same representation for `BundleTrack.files`, input reconstruction, manifest serialization, config generation and validation.

| Source | Schema 5 output (new structures proposed) | Contract |
|---|---|---|
| Validated choices | `run.strandedness`, `run.stranded_coverage` | Record actual validated strings, including on Nanopore-only references. |
| Raw product if selected | `read_groups[].coverage.unstranded` | Existing fields `track_id`, `file`, `tool`, `flag_filter` and corrected `semantics`. |
| Signed products if selected | `read_groups[].coverage.stranded` | `track_id`, `plus_file`, `minus_file`, `strand_method`, `strand_recipe`; paths and IDs from section 2. The recipe records masks, unsigned formula, assignment by library, stored minus sign, and assumptions of mapper-consistent mate flags and unique template QNAMEs for proper-pair correlation. |
| Method output ID | `strand_method` | The merge emits its selected descriptor ID. The contract layer reads only the descriptor table packaged alongside its Python scripts. Assert the table is available inside the pinned utility container when validating a relocated bundle; the validator has no dependency on the merge code. A replacement gets a new ID. |
| Available all-samples overlays | `coverage_overlay_track_ids` | Map of present form names (`unstranded`, `stranded`) to their canonical IDs. This replaces the singular `coverage_overlay_track_id`. |
| Selected files | `read_groups[].files` and manifest `files` | Include precisely the selected coverage payloads, plus the existing noncoverage products. An unavailable form's key is absent. |

4. Set `SCHEMA_VERSION = 5`. Update `tracks_from_inputs`, `tracks_from_manifest`, `_read_group_record`, `_check_run`, `check_inputs`, `make_manifest`, `make_config` and `validate_bundle` together; accept only schema 5 in this writer/validator. Reject schemas 3 and 4 explicitly in tests. Retain the existing duplicate-key, inventory safety, size and resolver checks.
5. Check the expected form set, exact files/IDs, allowed method for layout, and declared recipe on reconstruction. Cross-check the actual `coverage/` product tree and its manifest inventory against derived paths, rejecting stale or missing coverage BigWigs. Preserve existing handling of unrelated user files outside the managed products.
6. Correct `COVERAGE_SEMANTICS` in `bin/qa_bundle.py` and all current user-facing copies. Describe CIGAR aligned bases, exclusions 1796, eligible supplementary reads counted individually, correction for overlapping eligible primary proper mates on the same contig, nonproper overlaps counted twice, and the contained-mate limitation of the pinned version. Explain that a deletion contributes no aligned base from that read; the other mate can still cover it. Qualify the existing `samtools depth -aa -s` comparison as a fixture check.
7. Update `tests/unit/test_build_bundle.py` with small staged raw and strand products for off, add, replace, mixed and Nanopore-only bundles. Tamper with paths, inventory, missing/extra signs, method ID/recipe, run policy, overlay members, local template and default overlay. Contract tests take the method field from the declared descriptor and exercise provenance validation without reimplementing masks.

**Proof.** `bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh`. Mirror the new enum defaults in the standalone `tests/nf/nextflow.config`. Add the new invalid-parameter cases to `tests/negatives.sh` for the integrated run in milestone 4. Extend `tests/nf/functions.nf` and `tests/integration/check_functions.py` to pin the same `planRun()` groups, references, assignments and key sets across the options. Keep the public options/schema changes in commits distinct from milestone 1.

## 6. Milestone 4 — route, convert and publish

1. Resolve the options once in `workflows/quickalign.nf` and supply them to `DISPLAY_TRACKS` for routing and `BUILD_BUNDLES` for provenance. Keep the existing raw `MOSDEPTH` call and converter identity. Define proposed `strandEligible(tmeta, policy)` in `subworkflows/local/utils_quickalign/main.nf` as Illumina with mode `add` or `replace`. Partition once from this predicate and reuse the subsets for every strict join; leave `gmeta`, `rmeta`, `tmeta` and display-level metas free of coverage policy.
2. Build raw and signed conversion branches in `subworkflows/local/display_tracks.nf`. Invoke the existing `UCSC_BEDGRAPHTOBIGWIG` unmodified on U only for tracks needing a raw BigWig. Use two include aliases (proposed `UCSC_BEDGRAPHTOBIGWIG_PLUS` and `UCSC_BEDGRAPHTOBIGWIG_MINUS`) of that same module for positive and negative streams; each keeps `meta.track_id` and emits `<track>.bw` in its own task directory.
3. Route published intermediates in `conf/modules.config`. Keep the existing raw paths and stage/publish the signed converters in distinct `plus/` and `minus/` directories under the reference's display intermediates. Set `overwrite: true` on both signed aliases’ `publishDir` selectors; the existing raw selector does not cover the new alias names. Keep method-private pass files in work unless explicitly needed by the method driver.
4. Reassemble the per-track tuple with three file slots (`raw`, `plus`, `minus`; `[]` for a missing form), the method ID for signed tracks or exactly `''` for raw-only tracks, and per-track versions. Require the correct ID or empty string in `check_inputs` for the selected forms and reject null/unknown/inconsistent values. Omit the stranded manifest record for raw-only tracks. Join branches only against matching eligibility subsets with `failOnMismatch: true, failOnDuplicate: true`, then mix complete track tuples. A required raw join against every track would drop or reject Illumina in `replace`. Use stable track/reference keys; never zip by task completion order.
5. Route the method and converter versions with the reference's own tracks for the bundle and with executed versions to `DUMP_SOFTWARE_VERSIONS`. Preserve the existing `groupKey` count and samplesheet ordering in `subworkflows/local/build_bundles.nf`. Flatten each file role separately after grouping; carry method IDs alongside ordered track inputs.
6. Extend `modules/local/jbrowse_bundle/main.nf` and `bin/qa_build_bundle.py::build` to stage raw under `inputs/coverage/*` and the two signed roles under `inputs/coverage/plus/*` and `inputs/coverage/minus/*`. Compare full **relative paths** with expected coverage paths before copying. Build from the exact staged products in a fresh task directory.
7. Generate the config/manifest overlay and session entries from this table. Keep per-group alignment defaults, annotation order and starting locus. The coordinator settled the no-groups default: `add` opens unstranded and `replace` opens stranded when available; Nanopore-only retains unstranded. Phase 3 adds groups-sheet precedence on top of this rule. Within every overlay keep samplesheet order and list plus before minus for an Illumina group.

| Bundle and mode | Per Illumina group | Per Nanopore group | All-samples overlays in config | Default coverage overlay |
|---|---|---|---|---|
| Any, `off` | Raw | Raw | Unstranded, all groups | Unstranded |
| Contains Illumina, `add` | Raw and one mirrored track | Raw | Unstranded all groups; stranded all groups using signed pairs and one explicitly unstranded series per Nanopore group | Unstranded |
| Contains Illumina, `replace` | One mirrored track | Raw | Stranded all groups using the same mixed rule | Stranded |
| Nanopore only, `add` or `replace` | — | Raw | Unstranded, all groups | Unstranded |

8. Give each signed `MultiWiggleAdapter` subadapter its own `BigWigAdapter`, unique series name and portable `bigWigLocation`. Label the two series with sample and strand and each Nanopore series with sample and “unstranded.” Use `defaultRendering="multiline"`, `scaleType="linear"` and autoscaling that includes negative values; omit fixed `minScore`. Preserve the tested option for per-source `color` and use distinguishable series in the rendering fixture.
9. Exercise `add → replace → off` into copies of a previously populated output directory under `-resume`. Validate the published directory, ZIP, nested config URIs and localized template after each transition, including dotted IDs such as `rep` and `rep.plus`. Check that removed products have disappeared from the bundle and ZIP. Treat optional intermediates as diagnostic outputs, separately from the bundle inventory.
10. Extend `tests/integration/check_rerun.py` with a stranded mode using the trace, retaining its existing assignment-edit test. Assert task names, tags, counts and statuses outside the seam, and identify the seam in this checker by its qualified workflow prefix. Put the method-private mask/merge cache assertions in a method-owned checker over the same traces. Test unchanged assignment caching on a mixed reference and a reference whose assigned groups are all Nanopore.

| Single change across `-resume` runs | Required evidence |
|---|---|
| `none/off → forward/off` | Same scientific task set and all unchanged upstream tasks cached. Run provenance can change bundle-stage tasks. |
| `forward/off → forward/add` | Original preparation, check, alignment, flagstat, density/display, U and existing raw BigWig tasks cached. Only eligible strand tasks/conversions newly scheduled, plus affected bundle/provenance work. |
| `forward/add → reverse/add` | Masks, U and raw conversions cached. Signed merge and signed products can rerun; aligned BAMs and Nanopore raw coverage remain byte-identical. With `--save_intermediates true` in the populated outdir, read back each overwritten signed intermediate; verify its magnitudes swapped with the previous opposite strand, including an asymmetric locus. |
| `reverse/add → reverse/replace` | Same signed products cached. Illumina raw conversion is absent; U is still present and cached. Nanopore raw conversion remains cached. |
| `reverse/replace → reverse/off` | No mask, merge or signed conversion tasks. Previously computed raw conversions eligible for reuse from the same session; the directory and ZIP contain no signed files. |

11. From `tests/stranded_coverage.sh` call the method-owned oracle check on the pipeline’s **published** full BAM for each selected single, paired and interleaved group, both library directions, including a BWA-MEM2 run. Read the corresponding two **published bundle BigWigs** with the pinned `bigWigToBedGraph` image, compare every base of each sign to split-BAM mosdepth and check their sum against pinned U on that BAM. Keep this check replaceable with the method, alongside separate method-independent bundle/config/browser assertions.

**Proof.** `bash tests/negatives.sh && bash tests/stranded_coverage.sh` (new driver proposed). Drive actual Nextflow entry points with single, paired, interleaved and Nanopore groups; verify track lists, ZIPs, method-independent file contents/signs and `check_relocation`. Include at least one BWA-MEM2 stranded run and confirm its expected signed depths against the method oracle in the method layer.

## 7. Milestone 5 — pin rendering and document behavior

1. Extend `tests/browser/render_bundle.mjs` with a proposed `--stranded` case using the existing `withView` and `serve` functions. Run the normal `qa_in_browser` helper from `tests/stranded_coverage.sh` against a genuine output bundle with a known common interval of both signs. Open the per-group track and stranded all-samples overlay explicitly, including one Nanopore unstranded series in the latter.
2. Assert that both expected track IDs, all intended series, and filled/error-free blocks are present. Read the loaded `MultiLinearWiggleDisplay` state via the existing browser probe; assert finite domain endpoints straddle zero on each display and check the exact distinct `sources` names/count, including the single Nanopore series. At the known mixed plateau check each intended source's signed signal using loaded features or rendered line coordinates; keep JSON observations and a PNG. Use calibrated plot-region pixels only if the loaded model cannot expose the needed observations, and avoid fixed RGB/screen-position snapshots.
3. Use the mirrored config demonstrated in `scratch/mirrored/bundle/config.json`. If the **generated** bundle fails to show either sign, first verify signed values with pinned `bigWigToBedGraph`, correct URIs, track selection and the scale. Only a reproduced 4.3.0 renderer failure on correct inputs justifies switching the affected stranded display to `defaultRendering="multirowline"`; verify signed values and both rows with the same browser harness and retain before/after screenshots. If neither display passes, report the failure before release.
4. Update `README.md`, `tests/README.md`, current repo developer notes in `CLAUDE.md` and generated `README.txt`/`README.html` through `write_readmes`. Include exact options/defaults, single/paired conventions, replace behavior, Nanopore legend, no splice-aware alignment, linear scale for signed tracks, signed layout/paths, method provenance, benchmark results and evidence recipes. Restrict the generated log-scale suggestion to raw tracks. Preserve historical design documents and leave phase 3's RNA-seq example/preset for that phase.
5. Add `bash tests/strand_depth.sh`, `bash tests/strand_depth.sh --benchmark` and `bash tests/stranded_coverage.sh` to `CLAUDE.md` under `Verify`. In its module-conventions note, show `modules/local/mosdepth/strand_passes/main.nf` alongside `modules/local/mosdepth/main.nf`, following the existing `modules/local/samtools/display/main.nf` layout.
6. Update schema assertions in `tests/integration/check_bundles.py`, `tests/integration/check_skip.py` and the unit validator cases. Review `tests/integration/check_coverage.py`, `tests/pipeline.sh` and fixture comments for universal samtools-equivalence or obsolete schema wording. Preserve the existing fixture cross-check and distinguish it from the stricter split-BAM method tests.

**Proof.** `bash tests/stranded_coverage.sh` passes its browser assertions, signed BigWig readbacks and relocation checks and reports exact JSON/PNG locations. Commit browser/docs and end-to-end acceptance independently of the subtraction implementation.

## 8. Milestone 6 — acceptance, later phases and reversibility

1. Build both prescribed local images and run the full verification chain below. Tests launch Nextflow from their retained scratch runs under `~/qbk-code/tmp/quickalign`. Run the dense benchmark on this final tree or cite its existing run only if its source evidence matches this tree.

```bash
docker build -t localhost/quickalign-utils:0.1.0 containers/quickalign-utils &&
docker build -t localhost/quickalign-browser-test:4.3.0 containers/quickalign-browser-test &&
bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh &&
bash tests/sampling.sh && bash tests/window_counts.sh && bash tests/mapper.sh &&
bash tests/pipeline.sh && bash tests/negatives.sh && bash tests/extreme.sh &&
bash tests/extreme.sh --skip_display_tracks true &&
bash tests/strand_depth.sh && bash tests/strand_depth.sh --benchmark &&
bash tests/stranded_coverage.sh
```

2. Hand off final commit, clean status, exact artifact paths and matching `RUN.txt` for each test, including the oracle comparison, benchmark raw metrics, cache traces and browser JSON/PNG. Keep implementation commits for method plus its oracle/benchmark, public options plus contract, workflow routing and browser acceptance distinguishable; put model attribution in each commit body.
3. To disable the feature immediately, run `--stranded_coverage off`. To replace its engine, retain `STRAND_DEPTH.depth` and the companion provenance interface, replace its private tasks and method tests, and add a new versioned method descriptor. Keep earlier descriptors readable for bundles using them. The BigWig converters, coverage forms, renderer, tests of downstream behavior and later scaling/grouping consume the same contract.
4. Keep scaling after signed integer depth and before conversion in phase 2. Reserve `--rnaseq` explicit/default detection, flagstat denominator/zero policy and group-sheet membership/color rules for their assigned phases. No phase 1 option, placeholder product or denominator computation is needed for them.

| Fallback requiring a new decision | What it would change |
|---|---|
| Original subtraction masks | `X = -i 96 -F 1796` and `Y = -i 64 -F 1812` with `R = X - Y + A - B` give the same signed results on supported inputs. Their measured peak RSS was roughly 295,000 KiB per X/Y pass in the reviewer’s short-insert case versus 8,160/7,088 KiB with X2/Y2. Keep as an evidence-backed alternative with a distinct recipe/ID if selected later. |
| Fragment-filtered `samtools depth -aa -s` in pinned samtools 1.22.1 | Two passes on the original BAM can retain complementary strand sets; the direct htslib filter and same-tool pipe worked. This engine can count discordant overlaps once and drop a base covered only by the second mate inside a left-mate deletion. Keeping mosdepth U breaks exact equality on those cases. Changing every mode to a samtools baseline changes raw products, cache, method ID and documented semantics. Revalidate the selected nonproper R2 rule and supplementary cases if reconsidered. |
| Test oracle promoted to production: split-BAM mosdepth | Preserves the tested signed magnitudes on the edge panel with a simpler explanation. Requires a partitioning/indexing stage, two compressed BAMs and indexes on disk, mosdepth on each and a new method ID. Mosdepth requires an indexed file; piping filtered BAM into it cannot replace that storage. Production temporary BAMs require explicit user approval. |

## 9. Probe evidence

All evidence below has `commit: d32c9af170117c4959ded27af86e1d0210b55be3` and `dirty: no` in its matching `RUN.txt`. Paths following each absolute directory are relative to that directory. Retain the recipes in the eventual repo tests because host scratch is swept by age.

| Exact probe directory | Files to inspect |
|---|---|
| `/home/qbk/qbk-code/tmp/quickalign/20261126-202908-phase1-plan-3380444/scratch/r2-masks/` | `RUN.txt`, `comparison.tsv`, `guard-rejections.sam`, `assumptions/input.sam`, `examples.tsv`, `timing.tsv`, `medians.txt`, `images.txt`, `compare.py`, `reproduce.sh`. Full-reference equivalence, two limitation fixtures and warm all-pass timings. In `examples.tsv` the numeric columns after dataset, contig and base are U, X2, Y2, A, B, computed R, U−R, oracle R and oracle complement. |
| `/home/qbk/qbk-code/tmp/quickalign/20261126-202908-phase1-plan-3380444/review-opus/scratch/alt-masks/` | `RUN.txt`, `datasets.tsv`, `rss.log`, `compare.log`. Pinned pass outputs and independent split-BAM oracle inputs for the replay. |
| `/home/qbk/qbk-code/tmp/quickalign/20261126-202908-phase1-plan-3380444/review-opus/scratch/mate-table-rss/` | `RUN.txt`, `timing.log`, `measure.log`, `bin/make_sam.py`. Synthetic insert distributions, per-pass time and RSS. |
| `/home/qbk/qbk-code/tmp/quickalign/20261126-202908-phase1-plan-3380444/scratch/paired-flags/` | `RUN.txt`, `fixture.sam`, `comparison.tsv`, `reproduce.sh`. Five double-counted bases in the superseded four-pass sum. |
| `/home/qbk/qbk-code/tmp/quickalign/20261126-202908-phase1-plan-3380444/scratch/fragment-depth/` | `RUN.txt`, `edges/mismatch.tsv`, `controls.log`, `measure.sh`, `samtools-help.txt`. Eleven baseline differences, direct vs streamed counts and timing on the smaller aligned fixture. |
| `/home/qbk/qbk-code/tmp/quickalign/20261126-205833-stranded-coverage-field-research-3401347/astra/` | `RUN.txt`, `report.md` (“The no-BAM calculation”), `schematic.md`. |
| `/home/qbk/qbk-code/tmp/quickalign/20261126-205833-stranded-coverage-field-research-3401347/astra/scratch/four-fragment-schematic/` | `RUN.txt`, `fixture.sam`, `depths.tsv`, `verify.py`, `probe.log`. |
| `/home/qbk/qbk-code/tmp/quickalign/20261126-205833-stranded-coverage-field-research-3401347/astra/scratch/improper-mates/` | `RUN.txt`, `reproduce.sh`, `check.py`, `probe.log`. Split expression and independent magnitude checks. |
| `/home/qbk/qbk-code/tmp/quickalign/20261126-205833-stranded-coverage-field-research-3401347/astra/scratch/contained-pair/` | `RUN.txt`, `fixture.sam`, `probe.log`. |
| `/home/qbk/qbk-code/tmp/quickalign/20261126-205833-stranded-coverage-field-research-3401347/opus/` | `RUN.txt`, `report.md`; `scratch/probe-singleton/RUN.txt` and `scratch/probe-singleton/flags.tsv` give actual minimap2 flags. |
| `/home/qbk/qbk-code/tmp/quickalign/20261126-202908-phase1-plan-3380444/scratch/singleton-subtraction/` | `RUN.txt`, `flags.tsv`, `results.tsv`, `reproduce.sh` and `images.txt`. Signed singleton measurements from the earlier X/Y recipe; revised X2/Y2 intermediates are in `scratch/r2-masks/examples.tsv` relative to the planning run root. |
| `/home/qbk/qbk-code/tmp/quickalign/20261126-202908-phase1-plan-3380444/scratch/mirrored/` | `RUN.txt`, `bundle/config.json`, `bundle/plus.bedgraph`, `bundle/minus.bedgraph`, `bundle/ont.bedgraph`, `browser/default.png`, `browser/default.json`, `versions.txt`, `images.txt`, `browser-build.txt`, `reproduce.sh`, `cleanup.log`. Representative synthetic config rendered with the repo harness in the already installed `schav/browser-test:4.3.0` image, verified JBrowse Web 4.3.0 and Playwright 1.55.0. The full-pipeline milestone uses the repo's own built image. |
| `/home/qbk/qbk-code/tmp/quickalign/20261126-205833-stranded-coverage-field-research-3401347/opus/scratch/src/` | `RUN.txt`, `jb-SharedWiggleConfigSchema.ts` and `jbrowse-wiggle/GMOD-jbrowse-components-edd92e8/plugins/wiggle/src/MultiLinearWiggleDisplay/configSchema.ts` verify scale and renderer slot names. |

## 10. Open questions

1. Do both four-million-pair fixtures and the 500-million-input-row merge fit their budgets? **Recommendation.** Apply the measured time, absolute/projected RSS and genome-scale merge gates in milestone 2 before acceptance.
2. Does the pipeline-generated bundle reproduce the observed mirrored display and cleanly replace its published inventory under `-resume`? **Recommendation.** Retain the demonstrated mirrored rendering and directory layout; decide from the generated-bundle and published-ZIP checks in milestones 4–5.
3. How should an unexpected range failure or mismatch with the independent strand oracle on additional aligner edge cases be handled? **Recommendation.** Preserve the BAM and first inconsistent interval, stop that method's acceptance, and bring the case back to the coordinator. Never clamp a negative result, substitute samtools semantics, or enable production strand BAMs automatically.
