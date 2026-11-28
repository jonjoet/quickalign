"""Minimal BGZF writer for method fixtures and benchmarks."""
import struct
import zlib

from qa_strand_depth import BGZF_EOF


def block(data):
    compressor = zlib.compressobj(level=1, wbits=-15)
    payload = compressor.compress(data) + compressor.flush()
    header = bytes.fromhex("1f8b08040000000000ff060042430200")
    return (header + struct.pack("<H", len(payload) + 25) + payload
            + struct.pack("<II", zlib.crc32(data), len(data)))


def write_bgzf(path, chunks, *, eof=True):
    with path.open("wb") as output:
        for data in chunks:
            for start in range(0, len(data), 60_000):
                output.write(block(data[start:start + 60_000]))
        if eof:
            output.write(BGZF_EOF)
