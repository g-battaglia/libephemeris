//! This thread's last assembled coefficient row of each body.
//!
//! One position reads the same few rows 15 to 30 times (light time, rates,
//! frames). Rows here skip the shared cache lock, key hash and reassembly.
//! The memo is a fixed 7 KiB per thread and holds rows of retained frames only.

use std::cell::RefCell;
use std::sync::atomic::{AtomicU64, Ordering};

/// Three components up to degree 15; wider rows keep the ordinary path.
const ROW_WORDS: usize = 48;
/// One slot per core body; colliding bodies simply replace each other.
const SLOTS: usize = 16;

/// Which row, of which contents of which cache. `owner` is never reissued,
/// so another image, or this cache after a clear, can never match.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct RowKey {
    pub(super) owner: u64,
    pub(super) body: i32,
    pub(super) chunk: u32,
    pub(super) segment: usize,
}

#[derive(Clone, Copy)]
struct Slot {
    key: Option<RowKey>,
    length: usize,
    words: [f64; ROW_WORDS],
}

thread_local! {
    static ROWS: RefCell<[Slot; SLOTS]> = const {
        RefCell::new([Slot { key: None, length: 0, words: [0.0; ROW_WORDS] }; SLOTS])
    };
}

/// A process-unique owner value for one cache between two clears.
pub(super) fn new_owner() -> u64 {
    static NEXT: AtomicU64 = AtomicU64::new(0);
    NEXT.fetch_add(1, Ordering::Relaxed)
}

fn slot_of(key: &RowKey) -> usize {
    key.body as usize % SLOTS
}

/// Copy of a row, so no borrow is held while the caller evaluates it (a row
/// consumer may read another body).
pub(super) struct Row {
    words: [f64; ROW_WORDS],
    length: usize,
}

impl Row {
    pub(super) fn words(&self) -> &[f64] {
        &self.words[..self.length]
    }
}

pub(super) fn find(key: &RowKey) -> Option<Row> {
    ROWS.with_borrow(|rows| {
        let slot = &rows[slot_of(key)];
        (slot.key.as_ref() == Some(key)).then_some(Row {
            words: slot.words,
            length: slot.length,
        })
    })
}

pub(super) fn keep(key: RowKey, row: &[f64]) {
    if row.len() > ROW_WORDS {
        return;
    }
    ROWS.with_borrow_mut(|rows| {
        let slot = &mut rows[slot_of(&key)];
        slot.words[..row.len()].copy_from_slice(row);
        slot.length = row.len();
        slot.key = Some(key);
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_the_exact_row_of_the_same_owner_is_found() {
        let key = RowKey {
            owner: new_owner(),
            body: 1,
            chunk: 2,
            segment: 3,
        };
        let row = [f64::NAN, -0.0, 1.5];
        keep(key, &row);
        let found = find(&key).unwrap();
        assert_eq!(
            found
                .words()
                .iter()
                .map(|word| word.to_bits())
                .collect::<Vec<_>>(),
            row.map(f64::to_bits)
        );
        for other in [
            RowKey {
                owner: new_owner(),
                ..key
            },
            RowKey { body: 17, ..key },
            RowKey { chunk: 3, ..key },
            RowKey { segment: 4, ..key },
        ] {
            assert!(find(&other).is_none());
        }
        // A wide row is not kept and leaves the slot as it was.
        keep(RowKey { segment: 9, ..key }, &[0.0; ROW_WORDS + 1]);
        assert!(find(&key).is_some());
        // Same slot, another body: replaced, never mixed.
        let colliding = RowKey { body: 17, ..key };
        keep(colliding, &[2.0]);
        assert!(find(&key).is_none());
        assert_eq!(find(&colliding).unwrap().words(), [2.0]);
        std::thread::spawn(move || assert!(find(&colliding).is_none()))
            .join()
            .unwrap();
    }
}
