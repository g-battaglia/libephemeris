//! Bound on frames decompressed at the same time in the whole process.
//!
//! Each decode needs about 0.5 MiB of scratch for a few hundred microseconds.
//! Without a bound, threads starting together would each hold one, and would
//! decompress the same frame more than once.

use std::sync::{Condvar, Mutex, PoisonError};

const MAX_CONCURRENT_DECODES: usize = 4;

static ACTIVE: Mutex<usize> = Mutex::new(0);
static RELEASED: Condvar = Condvar::new();

/// Released on drop, also after an error or a panic in the decoder.
pub(super) struct DecodePermit(());

/// Wait for a free permit. The holder must not acquire another one.
pub(super) fn acquire() -> DecodePermit {
    let active = ACTIVE.lock().unwrap_or_else(PoisonError::into_inner);
    let mut active = RELEASED
        .wait_while(active, |active| *active >= MAX_CONCURRENT_DECODES)
        .unwrap_or_else(PoisonError::into_inner);
    *active += 1;
    DecodePermit(())
}

impl Drop for DecodePermit {
    fn drop(&mut self) {
        *ACTIVE.lock().unwrap_or_else(PoisonError::into_inner) -= 1;
        RELEASED.notify_one();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    #[test]
    fn concurrent_decodes_stay_within_the_bound_and_panics_release() {
        let (running, highest) = (AtomicUsize::new(0), AtomicUsize::new(0));
        std::thread::scope(|scope| {
            for thread in 0..12 {
                let (running, highest) = (&running, &highest);
                scope.spawn(move || {
                    let _ = std::panic::catch_unwind(|| {
                        let _permit = acquire();
                        let now = running.fetch_add(1, Ordering::SeqCst) + 1;
                        highest.fetch_max(now, Ordering::SeqCst);
                        std::thread::sleep(std::time::Duration::from_millis(2));
                        running.fetch_sub(1, Ordering::SeqCst);
                        assert!(thread % 3 != 0, "decoder panic");
                    });
                });
            }
        });
        assert!(highest.load(Ordering::SeqCst) <= MAX_CONCURRENT_DECODES);
        drop(acquire());
    }
}
