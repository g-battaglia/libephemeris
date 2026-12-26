//! Lossless retained form of one decompressed LEB2 frame.
//!
//! A frame stores every coefficient of all its segments as eight byte lanes.
//! The encoder clears the low bits it does not need, so most of those runs
//! repeat one byte, and sign or exponent runs use only a few. A repeated byte
//! is kept once; a run of up to 2, 4 or 16 distinct bytes becomes a table and
//! 1, 2 or 4-bit codes. The bundled image takes 8.7 MiB instead of 42.5, close
//! to its 7.8 MiB of zstd frames, and any row is still read directly.

use super::{Result, SHUFFLE_LANES, resources::Reservation};

/// Frames of many sizes come and go under the cache budget. Equal blocks let
/// the allocator reuse evicted memory instead of leaving unusable gaps.
const BLOCK_BYTES: usize = 2048;

/// One coefficient of every segment: the lanes shared by all segments, and
/// how the other lanes are stored.
#[derive(Debug, Clone, Copy)]
struct Column {
    shared_bits: u64,
    /// Bits per code, four bits for each lane (lane 0 lowest): 0 for a shared
    /// lane, 1, 2 or 4 for a table of `1 << bits` bytes, 8 for plain bytes.
    code_bits: u32,
}

/// Distinct bytes of a run in first-seen order, or `None` beyond 16.
fn distinct_bytes(run: &[u8]) -> Option<([u8; 16], usize)> {
    let mut seen = [false; 256];
    let (mut table, mut count) = ([0; 16], 0);
    for &byte in run {
        if !seen[usize::from(byte)] {
            if count == table.len() {
                return None;
            }
            seen[usize::from(byte)] = true;
            table[count] = byte;
            count += 1;
        }
    }
    Some((table, count))
}

/// Append the table index of every byte, `PER_BYTE` codes to a byte, the first
/// in the lowest bits. Unused table entries repeat byte 0 and are never coded.
fn push_codes<const PER_BYTE: usize>(runs: &mut Vec<u8>, run: &[u8], table: &[u8]) {
    let mut code_of = [0_u8; 256];
    for (code, &byte) in table.iter().enumerate().rev() {
        code_of[usize::from(byte)] = code as u8;
    }
    let pack = |group: &[u8]| {
        group.iter().rev().fold(0_u8, |packed, &byte| {
            packed << (8 / PER_BYTE) | code_of[usize::from(byte)]
        })
    };
    let groups = run.chunks_exact(PER_BYTE);
    let tail = groups.remainder();
    runs.extend(groups.map(|group| {
        let group: &[u8; PER_BYTE] = group.try_into().expect("exact group");
        pack(group)
    }));
    if !tail.is_empty() {
        runs.push(pack(tail));
    }
}

/// Bytes of one stored run, table included.
fn stored_bytes(code_bits: usize, segments: usize) -> usize {
    match code_bits {
        0 => 0,
        8 => segments,
        bits => (1 << bits) + (segments * bits).div_ceil(8),
    }
}

#[derive(Debug)]
pub(super) struct CompactFrame {
    columns: Box<[Column]>,
    /// Stored runs by column and then by lane, see [`Column::code_bits`], cut
    /// into [`BLOCK_BYTES`] blocks (the last one shorter).
    blocks: Box<[Box<[u8]>]>,
    segments: usize,
    /// Working lease of an indexed image, released by the last reader.
    _allocation: Option<Reservation>,
}

impl CompactFrame {
    /// Compact validated shuffled bytes. `None` when the geometry is not a
    /// whole number of columns; the caller proved it, so this is only a guard.
    pub(super) fn new(decoded: &[u8], segments: usize) -> Option<Self> {
        if segments == 0 || decoded.len() % SHUFFLE_LANES != 0 {
            return None;
        }
        let words = decoded.len() / SHUFFLE_LANES;
        if words % segments != 0 {
            return None;
        }
        let run_of = |column: usize, lane: usize| {
            let start = lane * words + column * segments;
            &decoded[start..start + segments]
        };
        let mut columns = Vec::with_capacity(words / segments);
        let runs = &mut Vec::new();
        let mut blocks: Vec<Box<[u8]>> = Vec::new();
        for column in 0..words / segments {
            let mut shape = Column {
                shared_bits: 0,
                code_bits: 0,
            };
            for lane in 0..SHUFFLE_LANES {
                let run = run_of(column, lane);
                // Equal to itself shifted by one byte: one repeated byte.
                if run[1..] == run[..segments - 1] {
                    shape.shared_bits |= u64::from(run[0]) << (8 * lane);
                    continue;
                }
                let coded = distinct_bytes(run).and_then(|(table, count)| {
                    let bits = match count {
                        0..=2 => 1,
                        3..=4 => 2,
                        _ => 4,
                    };
                    (stored_bytes(bits, segments) < segments).then_some((table, bits))
                });
                let Some((table, bits)) = coded else {
                    shape.code_bits |= 8 << (4 * lane);
                    runs.extend_from_slice(run);
                    continue;
                };
                shape.code_bits |= (bits as u32) << (4 * lane);
                let table = &table[..1 << bits];
                runs.extend_from_slice(table);
                match bits {
                    1 => push_codes::<8>(runs, run, table),
                    2 => push_codes::<4>(runs, run, table),
                    _ => push_codes::<2>(runs, run, table),
                }
            }
            columns.push(shape);
            // Hand over full blocks, so the scratch never holds a whole frame.
            let full = runs.len() - runs.len() % BLOCK_BYTES;
            blocks.extend(runs[..full].chunks(BLOCK_BYTES).map(Box::from));
            runs.drain(..full);
        }
        if !runs.is_empty() {
            blocks.push(runs.as_slice().into());
        }
        Some(Self {
            columns: columns.into_boxed_slice(),
            blocks: blocks.into_boxed_slice(),
            segments,
            _allocation: None,
        })
    }

    /// Reduce a decode reservation to the bytes this frame keeps alive.
    pub(super) fn holding(mut self, decode_lease: Option<Reservation>) -> Result<Self> {
        let kept_bytes = self.heap_bytes();
        self._allocation = decode_lease
            .map(|lease| lease.retain(kept_bytes))
            .transpose()?;
        Ok(self)
    }

    pub(super) fn heap_bytes(&self) -> usize {
        self.blocks.iter().map(|block| block.len()).sum::<usize>()
            + std::mem::size_of_val(&self.blocks[..])
            + std::mem::size_of_val(&self.columns[..])
    }

    pub(super) fn word_count(&self) -> usize {
        self.columns.len() * self.segments
    }

    fn stored_byte(&self, index: usize) -> u8 {
        self.blocks[index / BLOCK_BYTES][index % BLOCK_BYTES]
    }

    /// Rebuild one segment's coefficients. The caller has checked `segment`
    /// and that `row` holds one word per column. No arithmetic touches the
    /// words: every byte comes from the decompressed frame.
    pub(super) fn assemble_row(&self, segment: usize, row: &mut [f64]) {
        debug_assert!(segment < self.segments && row.len() == self.columns.len());
        let mut run_start = 0;
        for (column, value) in self.columns.iter().zip(row) {
            let mut bits = column.shared_bits;
            let mut unread = column.code_bits;
            while unread != 0 {
                // Every code width is one set bit, so it also names its lane.
                let place = unread.trailing_zeros();
                unread &= unread - 1;
                let (lane, code_bits) = (place / 4, 1_usize << (place % 4));
                let byte = if code_bits == 8 {
                    self.stored_byte(run_start + segment)
                } else {
                    let codes = run_start + (1 << code_bits);
                    let packed = self.stored_byte(codes + segment * code_bits / 8);
                    let code = packed >> (segment * code_bits % 8) & ((1 << code_bits) - 1) as u8;
                    self.stored_byte(run_start + usize::from(code))
                };
                bits |= u64::from(byte) << (8 * lane);
                run_start += stored_bytes(code_bits, self.segments);
            }
            *value = f64::from_bits(bits);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn shuffled(words: &[u64], segments: usize) -> Vec<u8> {
        let columns = words.len() / segments;
        let mut bytes = Vec::with_capacity(words.len() * 8);
        for lane in 0..8 {
            for column in 0..columns {
                for segment in 0..segments {
                    bytes.push(words[segment * columns + column].to_le_bytes()[lane]);
                }
            }
        }
        bytes
    }

    #[test]
    fn every_row_keeps_its_bits_for_constant_varying_and_special_words() {
        for segments in [1, 2, 3, 7, 37, 884] {
            let columns = 10;
            let words: Vec<u64> = (0..segments * columns)
                .map(|index| {
                    let (segment, column) = ((index / columns) as u64, index % columns);
                    match column {
                        0 => 0,
                        1 => (-0.0_f64).to_bits(),
                        // Only the last segment differs.
                        2 => u64::from(segment + 1 == segments as u64) << 56,
                        3 => segment.wrapping_mul(0x9E37_79B9_7F4A_7C15),
                        4 => f64::NAN.to_bits() ^ segment,
                        5 => 0x3FF0_0000_0000_0000 | ((segment & 0xFF) << 24),
                        // Exactly 2, 4, 16 and 17 distinct bytes, zero included
                        // or not, in several lanes at once.
                        6 => 0xBE00_0000_0000_0000 ^ ((segment % 2) << 63 | (segment % 2) << 3),
                        7 => 0x0102_0304_0506_0708 * (segment * 7 % 4),
                        8 => 0x0101_0101_0101_0101 * (240 + segment * 5 % 16),
                        _ => 0x0101_0101_0101_0101 * (segment * 5 % 17),
                    }
                })
                .collect();
            let decoded = shuffled(&words, segments);
            let frame = CompactFrame::new(&decoded, segments).unwrap();
            assert_eq!(frame.word_count(), words.len());
            for (segment, expected) in words.chunks_exact(columns).enumerate() {
                let mut row = [0.0; 10];
                frame.assemble_row(segment, &mut row);
                assert_eq!(row.map(f64::to_bits), expected);
            }
        }
        assert!(CompactFrame::new(&[0; 24], 2).is_none());
        assert!(CompactFrame::new(&[0; 7], 1).is_none());
        assert!(CompactFrame::new(&[], 0).is_none());
    }
}
