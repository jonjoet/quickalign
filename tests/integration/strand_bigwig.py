"""Read the primary bedGraph sections of the pinned converter's one-contig test fixtures."""
import struct
import zlib


def binary32(value):
    return struct.unpack("<f", struct.pack("<f", value))[0]


def rows(path, contig):
    # bigWigToBedGraph's text output rounds to six significant digits. Decode the stored scores.
    with path.open("rb") as stream:
        header = stream.read(64)
        magic, version, _, _, data_start, index_start = struct.unpack_from("<IHHQQQ", header)
        assert (magic, version) == (0x888FFC26, 4), path
        assert struct.unpack_from("<I", header, 52)[0] > 0, path  # compressed data blocks
        stream.seek(data_start)
        sections, = struct.unpack("<Q", stream.read(8))
        data = stream.read(index_start - stream.tell())
    seen = 0
    while data:
        inflater = zlib.decompressobj()
        block = inflater.decompress(data)
        assert inflater.eof, path
        data = inflater.unused_data
        offset = 0
        while offset < len(block):
            chrom, _, _, _, _, kind, _, count = struct.unpack_from("<IIIIIBBH", block, offset)
            assert chrom == 0 and kind == 1, path
            offset += 24
            for _ in range(count):
                first, last, value = struct.unpack_from("<IIf", block, offset)
                yield contig, first, last, value
                offset += 12
            seen += 1
    assert seen == sections, (path, seen, sections)
