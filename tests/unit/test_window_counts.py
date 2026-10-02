import struct
import zlib

import pytest

from qa_common import ValidationError
from qa_window_counts import BGZF_EOF, finish_level, window_counts
from qa_windows import windows

OPS = "MIDNSHP=X"


def bgzf(payload: bytes) -> bytes:
    out = []
    for i in range(0, len(payload), 0xFF00):
        chunk = payload[i:i + 0xFF00]
        comp = zlib.compressobj(6, zlib.DEFLATED, -15)
        cdata = comp.compress(chunk) + comp.flush()
        out.append(struct.pack("<4BI2BH", 31, 139, 8, 4, 0, 0, 255, 6) + b"BC" + struct.pack("<HH", 2, len(cdata) + 25)
                   + cdata + struct.pack("<II", zlib.crc32(chunk), len(chunk)))
    return b"".join(out) + BGZF_EOF


def bam(contigs, records) -> bytes:
    """records: (tid, pos, flag, cigar like [(10, 'M')]); a tiny but valid BAM."""
    text = b"@HD\tVN:1.6\tSO:coordinate\n" + b"".join(f"@SQ\tSN:{n}\tLN:{l}\n".encode() for n, l in contigs)
    out = [b"BAM\1", struct.pack("<i", len(text)), text, struct.pack("<i", len(contigs))]
    for name, length in contigs:
        out += [struct.pack("<i", len(name) + 1), name.encode() + b"\0", struct.pack("<i", length)]
    for i, (tid, pos, flag, cigar) in enumerate(records):
        read_name = f"r{i}".encode() + b"\0"
        l_seq = 4
        body = (struct.pack("<iiBBHHHIiii", tid, pos, len(read_name), 60, 4680, len(cigar), flag, l_seq, -1, -1, 0)
                + read_name + b"".join(struct.pack("<I", n << 4 | OPS.index(op)) for n, op in cigar)
                + b"\x11" * ((l_seq + 1) // 2) + b"\x1e" * l_seq)
        out += [struct.pack("<i", len(body)), body]
    return bgzf(b"".join(out))


def write(tmp_path, contigs, records, name="x.bam"):
    path = tmp_path / name
    path.write_bytes(bam(contigs, records))
    bed = tmp_path / "w.bed"
    bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in windows(contigs)))
    return path, bed


def endpos(pos, flag, cigar):
    rlen = 0 if flag & 4 else sum(n for n, op in cigar if op in "MDN=X")
    return pos + (rlen or 1)


def brute(contigs, records):
    rows = []
    for name, start, end in windows(contigs):
        tid = [n for n, _ in contigs].index(name)
        rows.append((name, start, end, sum(1 for t, p, f, c in records if t == tid and p < end and endpos(p, f, c) > start)))
    return rows


@pytest.mark.parametrize("length", [50, 99_999, 100_000, 100_001, 110_000, 110_001, 200_000, 234_567])
def test_counts_equal_brute_force_at_window_edges(tmp_path, length):
    edges = sorted({p for p in (0, 1, 9_999, 10_000, 10_001, 99_999, 100_000, 109_999, 110_000, 110_001,
                                length - 10_000, length - 1) if 0 <= p < length})
    records = [(0, p, 0, [(span, "M")]) for p in edges for span in (1, 150, 10_000, 150_000)]
    records += [(0, p, 4, [(150, "M")]) for p in edges]          # placed unmapped mates
    contigs = [("chr1:alt{1}", length)]
    path, bed = write(tmp_path, contigs, sorted(records, key=lambda r: r[1]))
    rows, total = window_counts(path, bed)
    assert rows == brute(contigs, records) and total == len(records)


def test_every_flag_counts_and_unplaced_records_count_only_in_the_total(tmp_path):
    flags = [0, 0x4, 0x100, 0x200, 0x400, 0x800, 0x1 | 0x8]
    records = [(0, 100, f, [(50, "M")]) for f in flags] + [(-1, -1, 0x4, [])] * 3
    path, bed = write(tmp_path, [("a", 1000)], records)
    assert window_counts(path, bed) == ([("a", 0, 1000, len(flags))], len(flags) + 3)


@pytest.mark.parametrize("cigar, end", [
    ([(5, "S"), (10, "M"), (3, "D"), (4, "N"), (2, "I"), (1, "P"), (7, "H")], 100 + 17),
    ([(5, "S"), (10, "I"), (3, "H")], 101),                              # reference length 0
    ([(3, "="), (2, "X")], 105),
    ([(150_000, "S"), (120_000, "N")], 100 + 120_000),                   # long-CIGAR placeholder: kS mN
])
def test_reference_span(tmp_path, cigar, end):
    length = 300_000
    path, bed = write(tmp_path, [("c", length)], [(0, 100, 0, cigar)])
    rows, _ = window_counts(path, bed)
    assert rows == brute([("c", length)], [(0, 100, 0, cigar)])
    assert endpos(100, 0, cigar) == end


def test_multiple_contigs_in_header_order(tmp_path):
    contigs = [("a", 250_000), ("b", 30), ("c", 120_000)]
    records = [(0, 5, 0, [(10, "M")]), (0, 240_000, 0, [(20_000, "M")]), (2, 115_000, 0, [(10, "M")])]
    path, bed = write(tmp_path, contigs, records)
    assert window_counts(path, bed)[0] == brute(contigs, records)


@pytest.mark.parametrize("damage, message", [
    (lambda b: b[:-len(BGZF_EOF)], "no BGZF end-of-file marker"),
    (lambda b: b[:40] + BGZF_EOF, "truncated"),
    (lambda b: b"x" * 100, "no BGZF end-of-file marker"),
])
def test_damaged_files_fail_closed(tmp_path, damage, message):
    path, bed = write(tmp_path, [("a", 1000)], [(0, i, 0, [(10, "M")]) for i in range(50)])
    path.write_bytes(damage(path.read_bytes()))
    with pytest.raises(ValidationError, match=message):
        window_counts(path, bed)


def test_bad_magic(tmp_path):
    path = tmp_path / "x.bam"
    path.write_bytes(bgzf(b"BAI\1" + b"\0" * 8))
    bed = tmp_path / "w.bed"
    bed.write_text("a\t0\t10\n")
    with pytest.raises(ValidationError, match="bad magic"):
        window_counts(path, bed)


def test_truncated_record(tmp_path):
    path = tmp_path / "x.bam"
    whole = zlib.decompress(bam([("a", 1000)], [(0, 1, 0, [(10, "M")])])[18:], -15)
    path.write_bytes(bgzf(whole[:-5]))
    bed = tmp_path / "w.bed"
    bed.write_text("a\t0\t1000\n")
    with pytest.raises(ValidationError, match="truncated inside a BAM record"):
        window_counts(path, bed)


@pytest.mark.parametrize("records", [
    [(0, 50, 0, [(10, "M")]), (0, 40, 0, [(10, "M")])],
    [(1, 5, 0, [(10, "M")]), (0, 5, 0, [(10, "M")])],
    [(-1, -1, 4, []), (0, 5, 0, [(10, "M")])],
])
def test_unsorted_input_fails(tmp_path, records):
    path, bed = write(tmp_path, [("a", 1000), ("b", 1000)], records)
    with pytest.raises(ValidationError, match="not coordinate-sorted"):
        window_counts(path, bed)


def test_bed_must_match_the_bam_contigs(tmp_path):
    path, bed = write(tmp_path, [("a", 1000)], [])
    bed.write_text("z\t0\t1000\n")
    with pytest.raises(ValidationError, match="'z' is not in the header"):
        window_counts(path, bed)
    bed.write_text("a\t0\t999\n")
    with pytest.raises(ValidationError, match="does not match the contigs"):
        window_counts(path, bed)


SAMPLED = ("track_id\tlr\ntarget\t2\nceiling\t5\nseed\t42\nsource_contig\ta\nsource_start\t0\nsource_end\t1000\n"
           "source_count\t9\n")


def test_level_not_needed_is_copied(tmp_path):
    text = SAMPLED + "status\tnot_needed\n"
    assert finish_level(text, [], tmp_path / "unused.bed", "2", "refa") == text


def test_level_built_appends_display_facts(tmp_path):
    contigs = [("a", 250_000)]
    records = [(0, 1000, 0, [(10, "M")]), (0, 1000, 0, [(10, "M")]), (0, 200_000, 0, [(10, "M")]), (-1, -1, 4, [])]
    path, bed = write(tmp_path, contigs, records)
    text = SAMPLED + "status\tbuilt\nprobability\t0.2222222222\n"
    out = finish_level(text, [path], bed, "2", "refa")
    assert out == text + "display_records\t4\ndisplay_contig\ta\ndisplay_start\t0\ndisplay_end\t110000\ndisplay_count\t2\n"


def test_level_over_the_ceiling_fails_with_the_documented_message(tmp_path):
    path, bed = write(tmp_path, [("a", 1000)], [(0, i, 0, [(10, "M")]) for i in range(6)])
    with pytest.raises(ValidationError) as err:
        finish_level(SAMPLED + "status\tbuilt\nprobability\t0.5\n", [path], bed, "2", "refa")
    assert str(err.value) == ("display level 2 of lr (reference refa) has 6 records in a:1-1000, above "
                              "--display_ceiling 5; lower --display_targets")


def test_level_status_and_files_must_agree(tmp_path):
    path, bed = write(tmp_path, [("a", 1000)], [])
    with pytest.raises(ValidationError, match="not_needed but has a BAM"):
        finish_level(SAMPLED + "status\tnot_needed\n", [path], bed, "2", "refa")
    with pytest.raises(ValidationError, match="needs status built and one BAM"):
        finish_level(SAMPLED + "status\tbuilt\nprobability\t0.5\n", [], bed, "2", "refa")
