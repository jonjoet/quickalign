# One-pass window counts (issue #12)

Supersedes the counting method and rule of `2026-09-25-display-density.md` ("Density windows and counts"). The
windows themselves, the targets, the ceiling and the sampling are unchanged.

## Problem

`SAMTOOLS_DENSITY` ran `samtools bedcov -c -g 0x704` over the density windows. `bedcov` runs a full per-base
pileup for each BED line, even with `-c`, and the windows overlap about 11×, so every aligned base was piled up
about 11 times on one thread. For 12M short-read records on a 3 Mb reference that is about 2×10¹⁰ pileup steps per
read group.

## Design

- `bin/qa_window_counts.py counts` (`WINDOW_COUNTS`, utility image, `process_single`) reads the coordinate-sorted
  BAM once with `zlib` (BGZF blocks, CRC and size checked, EOF marker required), parses each record's core and
  CIGAR, and adds the record to its run of windows with a difference array: window `k` of a contig longer than
  `WINDOW_BP` is `[k·S, min(k·S + W + S, L))`, so the run is `k_lo = ⌊(pos − W − S)/S⌋ + 1` to
  `k_hi = ⌊(end − 1)/S⌋`, clamped. Output is unchanged: `contig, start, end, count` in BED order.
- The BED is not recomputed but must equal `qa_windows.windows()` of the BAM header's contigs.
- Fails closed (one line, exit 1) on: no EOF marker, truncated or corrupt BGZF, bad magic, a truncated record,
  records not sorted by (tid, pos) or placed after unplaced ones, a BED contig missing from the header, or a BED
  that differs from the header's windows.
- `SAMTOOLS_DISPLAY` now only samples and indexes, writing a partial `<track>.<tag>.sampled.tsv` (not published).
  `DISPLAY_LEVEL` (`qa_window_counts.py level`, utility image) counts the built display BAM the same way,
  enforces `--display_ceiling` with the same message as before, and appends `display_records` (every record,
  unplaced included, as `samtools view -c`) and the densest display window. A `not_needed` level is copied
  unchanged, so every (track, target) still yields exactly one level record and the regroup is unchanged.
- Density and display counts share one rule and one code path.

## Counting rule (decision)

A record counts in a window when its tid matches, `pos < window end` and `bam_endpos > window start`, whatever its
flags. `bam_endpos` is `pos + reference length`, or `pos + 1` for an unmapped record or a reference length of 0.
This is what `samtools view -c` returns for the window and what JBrowse fetches and decodes, and what the manifest
already claimed. `bedcov` silently dropped placed unmapped records (its pileup discards `BAM_FUNMAP`), so on paired
Illumina data with unmapped mates the counts rise slightly; a densest window near a target or the ceiling can
change status. Accepted as a correctness fix. The manifest's `display_policy.count` string says so; it is a
description, so the schema stays 3.

A CIGAR over 65,535 ops is stored as `<l_seq>S<rlen>N` with the real CIGAR in `CG`; summing the placeholder gives
the true reference length, so `CG` is not read.

## Tests

- `tests/unit/test_window_counts.py`: counts equal a brute-force overlap count at the window-boundary contig
  lengths (99,999 to 234,567) with records on window edges and records longer than a window; every flag class;
  reference spans (D/N count, S/H/I/P do not, length 0 → 1); the long-CIGAR placeholder; damaged and unsorted
  input; BED mismatch; the level record and the exact ceiling message. The BAMs are written by a small stdlib
  writer in the test.
- `tests/window_counts.sh`: on a samtools-sorted synthetic BAM with every flag class, placed unmapped mates and a
  65,536-op CIGAR, every window's count equals `samtools view -c -L <window>` (samtools 1.22.1).
- `check_rerun.py` / `check_retarget.py` name `WINDOW_COUNTS` and `DISPLAY_LEVEL`.

## Benchmark

On a synthetic 2M-record, one-contig 3 Mb BAM (291 windows) the counter took 2.2 s, about 1.1 µs per record, on
one core. Real reads carry sequence and quality, so inflating them adds time; a comparison with the old `bedcov`
step on a real 12M-record BAM is still to be recorded on the issue.
