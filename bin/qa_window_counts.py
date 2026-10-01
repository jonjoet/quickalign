#!/usr/bin/env python3
"""Count BAM records per density window in one pass, and finish a display level record.

`counts` (WINDOW_COUNTS) reads a coordinate-sorted BAM once and adds each record to every window it overlaps.
`level` (DISPLAY_LEVEL) completes a SAMTOOLS_DISPLAY level record: for a built level it counts the display BAM the
same way, enforces --display_ceiling and appends the display facts; a not_needed level is copied unchanged.

A record counts in a window when its tid matches, pos < window end and bam_endpos > window start, whatever its
flags: the records `samtools view -c` returns for the window, which are the records JBrowse decodes. That includes
placed unmapped records (bam_endpos = pos + 1, as for a record whose reference length is 0). Unplaced records
(tid -1) are in no window but count toward a display BAM's total. The windows are bin/qa_windows.py's; the BED is
checked against them for the BAM's contigs. BGZF is read with zlib, so no samtools is needed.
"""
from __future__ import annotations

import argparse
import struct
import sys
import zlib
from pathlib import Path

from qa_common import WINDOW_BP, WINDOW_STEP_BP, ValidationError, run_cli
from qa_windows import windows

BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
BGZF_HEADER = struct.Struct("<4BI2BH")   # ID1 ID2 CM FLG MTIME XFL OS XLEN
CORE = struct.Struct("<iiiBBHHHI")       # block_size refID pos l_read_name mapq bin n_cigar_op flag l_seq
UINT32 = struct.Struct("<I")
CONSUMES_REF = (1 << 0) | (1 << 2) | (1 << 3) | (1 << 7) | (1 << 8)   # CIGAR ops M D N = X
FLAG_UNMAPPED = 0x4
BATCH_BYTES = 4 << 20


def _blocks(path: Path):
    """Yield each BGZF block's inflated payload; fail closed on anything that is not complete BGZF."""
    with path.open("rb") as handle:
        handle.seek(0, 2)
        size = handle.tell()
        if size < len(BGZF_EOF):
            raise ValidationError(f"{path.name} is not a BAM file (too short)")
        handle.seek(size - len(BGZF_EOF))
        if handle.read(len(BGZF_EOF)) != BGZF_EOF:
            raise ValidationError(f"{path.name} is truncated: no BGZF end-of-file marker")
        handle.seek(0)
        while True:
            head = handle.read(BGZF_HEADER.size)
            if not head:
                return
            if len(head) < BGZF_HEADER.size:
                raise ValidationError(f"{path.name} is truncated inside a BGZF block header")
            id1, id2, cm, flg, _mtime, _xfl, _os, xlen = BGZF_HEADER.unpack(head)
            if (id1, id2, cm, flg) != (31, 139, 8, 4):
                raise ValidationError(f"{path.name} is not BGZF-compressed")
            extra = handle.read(xlen)
            bsize = None
            offset = 0
            while offset + 4 <= len(extra):
                si1, si2, slen = extra[offset], extra[offset + 1], int.from_bytes(extra[offset + 2:offset + 4], "little")
                if (si1, si2, slen) == (66, 67, 2):
                    bsize = int.from_bytes(extra[offset + 4:offset + 6], "little")
                offset += 4 + slen
            if len(extra) < xlen or bsize is None:
                raise ValidationError(f"{path.name} is not BGZF-compressed (no BC block size)")
            rest = handle.read(bsize - xlen - BGZF_HEADER.size + 1)
            if len(rest) != bsize - xlen - BGZF_HEADER.size + 1 or len(rest) < 8:
                raise ValidationError(f"{path.name} is truncated inside a BGZF block")
            try:
                data = zlib.decompress(rest[:-8], -15)
            except zlib.error as exc:
                raise ValidationError(f"{path.name} has a corrupt BGZF block: {exc}") from exc
            crc, isize = struct.unpack("<II", rest[-8:])
            if len(data) != isize or zlib.crc32(data) != crc:
                raise ValidationError(f"{path.name} has a corrupt BGZF block (size or CRC mismatch)")
            if data:
                yield data


class _Stream:
    """Inflated BAM bytes, refilled in batches of blocks."""

    def __init__(self, path: Path):
        self.path = path
        self.blocks = _blocks(path)
        self.buf = b""
        self.pos = 0

    def fill(self, need: int) -> bool:
        """Make at least `need` bytes available from self.pos; False if the file ends first."""
        parts = [self.buf[self.pos:]]
        have = len(parts[0])
        while have < max(need, BATCH_BYTES):
            block = next(self.blocks, None)
            if block is None:
                break
            parts.append(block)
            have += len(block)
        self.buf, self.pos = b"".join(parts), 0
        return have >= need

    def read(self, n: int) -> bytes:
        if len(self.buf) - self.pos < n and not self.fill(n):
            raise ValidationError(f"{self.path.name} is truncated inside the BAM header")
        out = self.buf[self.pos:self.pos + n]
        self.pos += n
        return out


def _read_header(stream: _Stream) -> list[tuple[str, int]]:
    if stream.read(4) != b"BAM\1":
        raise ValidationError(f"{stream.path.name} is not a BAM file (bad magic)")
    (l_text,) = struct.unpack("<i", stream.read(4))
    stream.read(l_text)
    (n_ref,) = struct.unpack("<i", stream.read(4))
    refs = []
    for _ in range(n_ref):
        (l_name,) = struct.unpack("<i", stream.read(4))
        name = stream.read(l_name).rstrip(b"\0").decode("utf-8", "replace")
        (length,) = struct.unpack("<i", stream.read(4))
        refs.append((name, length))
    return refs


def count_records(bam: Path) -> tuple[list[tuple[str, int]], list[list[int]], int]:
    """One pass over a coordinate-sorted BAM: (header contigs, per-contig window counts, total records)."""
    stream = _Stream(bam)
    refs = _read_header(stream)
    n_windows = [1 if length <= WINDOW_BP else (length - WINDOW_BP) // WINDOW_STEP_BP + 1 for _, length in refs]
    diffs = [[0] * (n + 1) for n in n_windows]
    cigar_structs: dict[int, struct.Struct] = {}
    unpack_core, unpack_uint = CORE.unpack_from, UINT32.unpack_from
    big, step = WINDOW_BP + WINDOW_STEP_BP, WINDOW_STEP_BP
    total, last_tid, last_pos, unplaced = 0, -1, -1, False
    length = last = 0
    diff: list[int] = []
    buf, off, n = stream.buf, stream.pos, len(stream.buf)
    while True:
        if off + CORE.size > n:
            stream.pos = off
            stream.fill(CORE.size)
            buf, off, n = stream.buf, 0, len(stream.buf)
            if n == 0:
                break
            if n < CORE.size:
                raise ValidationError(f"{bam.name} is truncated inside a BAM record")
        block_size, tid, pos, l_read_name, _mapq, _bin, n_cigar, flag, _l_seq = unpack_core(buf, off)
        if block_size < CORE.size - 4:
            raise ValidationError(f"{bam.name} record {total + 1} is malformed (block_size {block_size})")
        if off + 4 + block_size > n:
            stream.pos = off
            if not stream.fill(4 + block_size):
                raise ValidationError(f"{bam.name} is truncated inside a BAM record")
            buf, off, n = stream.buf, 0, len(stream.buf)
        total += 1
        if tid < 0:
            unplaced = True
            off += 4 + block_size
            continue
        if unplaced or tid < last_tid or (tid == last_tid and pos < last_pos):
            raise ValidationError(f"{bam.name} is not coordinate-sorted (record {total})")
        if tid >= len(refs):
            raise ValidationError(f"{bam.name} record {total} has a reference id outside the header")
        if tid != last_tid:
            length, diff = refs[tid][1], diffs[tid]
            last = n_windows[tid] - 1
        last_tid, last_pos = tid, pos
        rlen = 0
        if n_cigar and not flag & FLAG_UNMAPPED:
            start = off + 36 + l_read_name
            if n_cigar == 1:
                op = unpack_uint(buf, start)[0]
                if CONSUMES_REF >> (op & 15) & 1:
                    rlen = op >> 4
            else:
                unpack = cigar_structs.get(n_cigar)
                if unpack is None:
                    unpack = cigar_structs[n_cigar] = struct.Struct(f"<{n_cigar}I")
                for op in unpack.unpack_from(buf, start):
                    if CONSUMES_REF >> (op & 15) & 1:
                        rlen += op >> 4
        end = pos + (rlen or 1)
        off += 4 + block_size
        if pos >= length or end <= 0:
            continue
        if last == 0:
            diff[0] += 1
            diff[1] -= 1
            continue
        # Window k is [k*S, min(k*S + W + S, length)). As pos < length, it overlaps [pos, end) when
        # k*S < end and k*S + W + S > pos; add the record to that run of windows in a difference array.
        lo = (pos - big) // step + 1
        hi = (end - 1) // step
        diff[lo if lo > 0 else 0] += 1
        diff[(hi if hi < last else last) + 1] -= 1
    counts = []
    for diff in diffs:
        running, row = 0, []
        for delta in diff[:-1]:
            running += delta
            row.append(running)
        counts.append(row)
    return refs, counts, total


def read_bed(path: Path) -> list[tuple[str, int, int]]:
    rows = []
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        fields = line.split("\t")
        try:
            rows.append((fields[0], int(fields[1]), int(fields[2])))
        except (IndexError, ValueError) as exc:
            raise ValidationError(f"Window BED line {number} is malformed: {line!r}") from exc
    return rows


def window_counts(bam: Path, bed: Path) -> tuple[list[tuple[str, int, int, int]], int]:
    """Rows (contig, start, end, count) in BED order, and the BAM's total record count."""
    refs, counts, total = count_records(bam)
    rows = read_bed(bed)
    lengths = dict(refs)
    for name in dict.fromkeys(row[0] for row in rows):
        if name not in lengths:
            raise ValidationError(f"Window contig {name!r} is not in the header of {bam.name}")
    expected = windows(refs)
    if rows != expected:
        raise ValidationError(f"The window BED does not match the contigs of {bam.name} "
                              f"(names, lengths or order differ from qa_windows)")
    flat = [count for row in counts for count in row]
    return [(name, start, end, count) for (name, start, end), count in zip(rows, flat)], total


def densest(rows: list[tuple[str, int, int, int]]) -> tuple[str, int, int, int]:
    """The first row with the largest count, so ties break in BED order."""
    best = rows[0]
    for row in rows[1:]:
        if row[3] > best[3]:
            best = row
    return best


def write_rows(rows: list[tuple[str, int, int, int]], out: Path) -> None:
    out.write_text("".join(f"{c}\t{s}\t{e}\t{n}\n" for c, s, e, n in rows), encoding="utf-8")


def finish_level(sampled: str, display_bams: list[Path], bed: Path, tag: str, reference: str) -> str:
    """Complete a SAMTOOLS_DISPLAY record: copy a not_needed level; count, check and extend a built one."""
    fields = dict(line.split("\t", 1) for line in sampled.splitlines())
    status = fields.get("status")
    if status == "not_needed":
        if display_bams:
            raise ValidationError(f"Display level {tag} of {fields.get('track_id')} is not_needed but has a BAM")
        return sampled
    if status != "built" or len(display_bams) != 1:
        raise ValidationError(f"Display level {tag} of {fields.get('track_id')} needs status built and one BAM "
                              f"(status {status!r}, {len(display_bams)} BAMs)")
    rows, total = window_counts(display_bams[0], bed)
    contig, start, end, count = densest(rows)
    ceiling = int(fields["ceiling"])
    if count > ceiling:
        raise ValidationError(
            f"display level {tag} of {fields['track_id']} (reference {reference}) has {count} records in "
            f"{contig}:{start + 1}-{end}, above --display_ceiling {ceiling}; lower --display_targets")
    extra = (f"display_records\t{total}\ndisplay_contig\t{contig}\ndisplay_start\t{start}\n"
             f"display_end\t{end}\ndisplay_count\t{count}\n")
    return sampled + ("" if sampled.endswith("\n") else "\n") + extra


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    counts = commands.add_parser("counts", help="window counts of one BAM (WINDOW_COUNTS)")
    counts.add_argument("--bam", type=Path, required=True)
    counts.add_argument("--windows", type=Path, required=True, help="the reference's windows.bed (DISPLAY_WINDOWS)")
    counts.add_argument("--out", type=Path, required=True)
    level = commands.add_parser("level", help="finish a display level record (DISPLAY_LEVEL)")
    level.add_argument("--sampled", type=Path, required=True, help="SAMTOOLS_DISPLAY's partial level record")
    level.add_argument("--display-dir", type=Path, required=True, help="directory holding the display BAM, if built")
    level.add_argument("--windows", type=Path, required=True)
    level.add_argument("--tag", required=True)
    level.add_argument("--reference", required=True)
    level.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)

    if args.command == "counts":
        rows, total = window_counts(args.bam, args.windows)
        write_rows(rows, args.out)
        print(f"qa_window_counts: {total} records, {len(rows)} windows", file=sys.stderr)
        return 0
    bams = sorted(args.display_dir.glob("*.bam")) if args.display_dir.is_dir() else []
    text = finish_level(args.sampled.read_text(encoding="utf-8"), bams, args.windows, args.tag, args.reference)
    args.out.write_text(text, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
