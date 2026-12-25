//! Lossless retained form of one decompressed LEB2 frame.
//!
//! A frame stores every coefficient of all its segments as eight byte lanes.
//! The encoder clears the low bits it does not need, so most of those runs
//! repeat one byte. Keeping the byte once instead of the run takes about 28%
//! of the bundled image's decoded size, and a row reads only varying runs.

use super::{Result, SHUFFLE_LANES, resources::Reservation};

/// One coefficient of every segment: the lanes shared by all segments, and
/// which lanes (bit = byte index of the little-endian word) vary instead.
#[derive(Debug, Clone, Copy)]
struct Column {
    shared_bits: u64,
    varying_lanes: u8,
}

#[derive(Debug)]
pub(super) struct CompactFrame {
    columns: Box<[Column]>,
    /// Varying runs only, `segments` bytes each, by column and then by lane.
    runs: Box<[u8]>,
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
        let columns: Box<[Column]> = (0..words / segments)
            .map(|column| {
                let mut shape = Column {
                    shared_bits: 0,
                    varying_lanes: 0,
                };
                for lane in 0..SHUFFLE_LANES {
                    let run = run_of(column, lane);
                    // Equal to itself shifted by one byte: one repeated byte.
                    if run[1..] == run[..segments - 1] {
                        shape.shared_bits |= u64::from(run[0]) << (8 * lane);
                    } else {
                        shape.varying_lanes |= 1 << lane;
                    }
                }
                shape
            })
            .collect();
        let varying_runs: usize = columns
            .iter()
            .map(|column| column.varying_lanes.count_ones() as usize)
            .sum();
        let mut runs = Vec::with_capacity(varying_runs * segments);
        for (column, shape) in columns.iter().enumerate() {
            for lane in (0..SHUFFLE_LANES).filter(|lane| shape.varying_lanes & (1 << lane) != 0) {
                runs.extend_from_slice(run_of(column, lane));
            }
        }
        Some(Self {
            columns,
            runs: runs.into_boxed_slice(),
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
        self.runs.len() + std::mem::size_of_val(&self.columns[..])
    }

    pub(super) fn word_count(&self) -> usize {
        self.columns.len() * self.segments
    }

    /// Rebuild one segment's coefficients. The caller has checked `segment`
    /// and that `row` holds one word per column. No arithmetic touches the
    /// words: every byte comes from the decompressed frame.
    pub(super) fn assemble_row(&self, segment: usize, row: &mut [f64]) {
        debug_assert!(segment < self.segments && row.len() == self.columns.len());
        let mut run_start = 0;
        for (column, value) in self.columns.iter().zip(row) {
            let mut bits = column.shared_bits;
            let mut lanes = column.varying_lanes;
            while lanes != 0 {
                bits |= u64::from(self.runs[run_start + segment]) << (8 * lanes.trailing_zeros());
                run_start += self.segments;
                lanes &= lanes - 1;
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
        for segments in [1, 2, 3, 7, 884] {
            let columns = 6;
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
                        _ => 0x3FF0_0000_0000_0000 | ((segment & 0xFF) << 24),
                    }
                })
                .collect();
            let decoded = shuffled(&words, segments);
            let frame = CompactFrame::new(&decoded, segments).unwrap();
            assert_eq!(frame.word_count(), words.len());
            for (segment, expected) in words.chunks_exact(columns).enumerate() {
                let mut row = [0.0; 6];
                frame.assemble_row(segment, &mut row);
                assert_eq!(row.map(f64::to_bits), expected);
            }
        }
        assert!(CompactFrame::new(&[0; 24], 2).is_none());
        assert!(CompactFrame::new(&[0; 7], 1).is_none());
        assert!(CompactFrame::new(&[], 0).is_none());
    }
}
