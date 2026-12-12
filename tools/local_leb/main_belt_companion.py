# SPDX-License-Identifier: AGPL-3.0
"""Assemble an opt-in review image, preserving the released Chiron polynomials.

This recipe accepts only the data-v4 companion and a separately qualified
four-channel image identified by its recorded digest. No registry update.
"""
import argparse
import hashlib
from pathlib import Path
import shutil
import tempfile

from tools.leb_generation import compression, format as wire
from tools.leb_generation.read import read_body_index
from tools.leb_generation.writer import BodyData, write_leb2

RELEASED = '2c9c9f999e22857bc24c0bbfd55e95192739f4984da56a8d19156d8c03e6907c'


def checked_index(path, expected, bodies):
    with path.open('rb') as stream:
        if hashlib.file_digest(stream, 'sha256').hexdigest() != expected:
            raise ValueError('input does not match the recorded digest')
    header, entries = read_body_index(path)
    if ((header.magic, header.version, header.section_count) != (b'LEB2', 2, 2)
            or {e.body_id for e in entries} != bodies or header.body_count != len(bodies)):
        raise ValueError('expected an auxiliary-free companion with the exact body inventory')
    return header, entries


def coefficients(path, entry, directory):
    """Decode one chunk at a time; the existing writer checks lossless re-encoding."""
    out = directory / f'{entry.body_id}.f64'
    with path.open('rb') as source, out.open('xb') as target:
        source.seek(entry.data_offset)
        n, _ = wire.read_chunk_index_header(source.read(wire.CHUNK_INDEX_HEADER_SIZE), 0)
        wire.validate_entry_count(n, wire.CHUNK_ENTRY_SIZE,
                                  entry.compressed_size-wire.CHUNK_INDEX_HEADER_SIZE, 'chunks')
        rows = [wire.read_chunk_entry(source.read(wire.CHUNK_ENTRY_SIZE), 0) for _ in range(n)]
        next_segment = 0
        payload_start = source.tell()
        for row in rows:
            length = row.segment_count * wire.segment_byte_size(entry.degree, entry.components)
            if (row.segment_count < 1 or row.segment_start != next_segment or
                    length != row.uncompressed_size or row.blob_offset < payload_start or
                    row.blob_offset + row.compressed_size > entry.data_offset + entry.compressed_size):
                raise ValueError('invalid coefficient extent')
            source.seek(row.blob_offset)
            target.write(compression.decompress_body(source.read(row.compressed_size), length,
                                                     row.segment_count, entry.degree, entry.components))
            next_segment += row.segment_count
        if next_segment != entry.segment_count or target.tell() != entry.uncompressed_size:
            raise ValueError('incomplete coefficient axis')
    meta = wire.BodyEntry(entry.body_id, entry.coord_type, entry.segment_count, entry.jd_start,
                          entry.jd_end, entry.interval_days, entry.degree, entry.components, 0)
    return BodyData(meta, path=out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--released', type=Path, required=True)
    p.add_argument('--qualified-four', type=Path, required=True)
    p.add_argument('--qualified-sha256', required=True)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    with tempfile.TemporaryDirectory() as tmp:
        workspace = Path(tmp)
        # Index validation and coefficient streaming open each image separately.
        # Verify private snapshots so a later input replacement cannot change
        # which polynomial bytes the release and qualification digests attest.
        released = workspace / 'released.leb2'
        qualified = workspace / 'qualified.leb2'
        shutil.copyfile(args.released, released)
        shutil.copyfile(args.qualified_four, qualified)
        header, old = checked_index(released, RELEASED, {15, 17, 18, 19, 20})
        _, new = checked_index(qualified, args.qualified_sha256, {17, 18, 19, 20})
        for e in new:
            if (e.jd_start, e.jd_end, e.coord_type, e.components) != (1721424.5, 2817154.5, 0, 3):
                raise ValueError('unexpected main-belt coordinate type or domain')
        kept = coefficients(released, next(e for e in old if e.body_id == 15), workspace)
        bodies = [kept] + [coefficients(qualified, e, workspace) for e in new]
        write_leb2(args.output, bodies, header, lossless=True)


if __name__ == '__main__':
    main()
