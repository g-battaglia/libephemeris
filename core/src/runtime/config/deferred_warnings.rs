//! Emit acquisition warnings only after the runtime locks are released.
//!
//! A host logger can call back into the same runtime, or wait for a lock held
//! by another calling thread (the Python interpreter lock). Emitting a warning
//! while the configuration lock is held can therefore deadlock the process.
//!
//! A logger that acquires the same data again meets the same failure. Its
//! warning is already being delivered, so it is not delivered again from inside
//! that delivery: the recursion would never end.

use std::cell::{Cell, RefCell};

/// One rendered warning, and the function that logs it under the target and
/// module path of its own module.
struct Warning {
    /// Rendered text, also used to detect reentrant delivery.
    message: String,
    /// Original logging site, preserving the host's target filters.
    log: fn(&str),
}

thread_local! {
    /// Whether this thread only looks at the available data.
    static INSPECTING: Cell<bool> = const { Cell::new(false) };
    /// Messages that this thread is delivering to the logger, outermost first.
    static DELIVERING: RefCell<Vec<String>> = const { RefCell::new(Vec::new()) };
    /// `None` outside a scope: warnings are then emitted immediately.
    static PENDING: RefCell<Option<Vec<Warning>>> = const { RefCell::new(None) };
}

/// Hold back this thread's acquisition warnings until the scope ends.
///
/// Declare it before taking a lock: locals drop in reverse order, so the
/// guards are released first. A nested scope leaves emission to the outer one.
#[must_use = "warnings are emitted as soon as the scope is dropped"]
pub(crate) struct DeferredWarnings {
    /// Only the outermost scope drains this thread's queue.
    owns_queue: bool,
}

impl DeferredWarnings {
    /// Start a queue or join the one already active on this thread.
    pub(crate) fn begin() -> Self {
        let owns_queue = PENDING.with_borrow_mut(|pending| {
            let is_outermost = pending.is_none();
            pending.get_or_insert_with(Vec::new);
            is_outermost
        });
        Self { owns_queue }
    }
}

impl Drop for DeferredWarnings {
    fn drop(&mut self) {
        if !self.owns_queue {
            return;
        }
        // Close the scope before emitting: a logger may acquire data itself.
        let warnings = PENDING.take().unwrap_or_default();
        if std::thread::panicking() {
            return;
        }
        for warning in warnings {
            warning.deliver();
        }
    }
}

impl Warning {
    /// Log the message, unless this thread is already delivering the same one.
    fn deliver(self) {
        /// Ends the delivery, also when the logger panics.
        struct Delivery;
        impl Drop for Delivery {
            fn drop(&mut self) {
                DELIVERING.with_borrow_mut(|messages| messages.pop());
            }
        }
        let repeated = DELIVERING.with_borrow_mut(|messages| {
            let repeated = messages.contains(&self.message);
            if !repeated {
                messages.push(self.message.clone());
            }
            repeated
        });
        if !repeated {
            let _delivery = Delivery;
            (self.log)(&self.message);
        }
    }
}

/// Run `inspect` as a look at the available data, also when it panics or nests.
pub(super) fn while_inspecting<T>(inspect: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            INSPECTING.set(self.0);
        }
    }
    let _restore = Restore(INSPECTING.replace(true));
    inspect()
}

/// Whether [`while_inspecting`] is running on this thread.
pub(super) fn is_inspecting() -> bool {
    INSPECTING.get()
}

/// Log `message` now, or when the active scope ends. Order is preserved.
pub(crate) fn warn_or_defer(message: String, log: fn(&str)) {
    let warning = Warning { message, log };
    let immediate = PENDING.with_borrow_mut(|pending| match pending {
        Some(warnings) => {
            warnings.push(warning);
            None
        }
        None => Some(warning),
    });
    if let Some(warning) = immediate {
        warning.deliver();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    thread_local! {
        static LOGGED: RefCell<Vec<String>> = const { RefCell::new(Vec::new()) };
    }

    /// Record a delivered warning without installing a process-wide logger.
    fn record(message: &str) {
        LOGGED.with_borrow_mut(|logged| logged.push(message.into()));
    }

    #[test]
    fn an_inspection_ends_with_its_closure() {
        assert!(!is_inspecting());
        while_inspecting(|| {
            while_inspecting(|| assert!(is_inspecting()));
            assert!(is_inspecting());
        });
        assert!(std::panic::catch_unwind(|| while_inspecting(|| panic!("inspection"))).is_err());
        assert!(!is_inspecting());
    }

    #[test]
    fn warnings_wait_for_the_outermost_scope_and_keep_their_order() {
        let warn = |message: &str| warn_or_defer(message.into(), record);
        warn("first");
        assert_eq!(LOGGED.take(), ["first"]);
        {
            let _outer = DeferredWarnings::begin();
            warn("second");
            {
                let _inner = DeferredWarnings::begin();
                warn("third");
            }
            assert!(LOGGED.take().is_empty());
        }
        assert_eq!(LOGGED.take(), ["second", "third"]);
    }

    /// The public adapter scope delays delivery even on an acquisition error.
    #[test]
    fn adapter_lock_is_released_before_reporting_an_error() {
        static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
        let result = crate::config::with_deferred_warnings(|| {
            let _guard = LOCK.lock().unwrap();
            crate::config::with_deferred_warnings(|| {
                warn_or_defer("optional".into(), |message| {
                    let _reentered = LOCK.try_lock().expect("adapter still locked");
                    record(message);
                });
            });
            assert!(LOGGED.take().is_empty());
            Err::<(), _>("unavailable")
        });
        assert_eq!(result, Err("unavailable"));
        assert_eq!(LOGGED.take(), ["optional"]);
    }

    #[test]
    fn locks_declared_after_the_scope_are_free_during_emission() {
        static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
        {
            let _warnings = DeferredWarnings::begin();
            let _guard = LOCK.lock().unwrap();
            warn_or_defer("lock".into(), |_| {
                record(if LOCK.try_lock().is_ok() {
                    "free"
                } else {
                    "held"
                });
            });
        }
        assert_eq!(LOGGED.take(), ["free"]);
    }

    #[test]
    fn a_logger_that_fails_again_receives_each_distinct_warning_once() {
        fn acquire_again(message: &str) {
            record(message);
            let _scope = DeferredWarnings::begin();
            for message in ["broken file", "other file"] {
                warn_or_defer(message.into(), acquire_again);
            }
        }
        warn_or_defer("broken file".into(), acquire_again);
        assert_eq!(LOGGED.take(), ["broken file", "other file"]);
        // The delivery has ended: a later failure is reported again.
        warn_or_defer("broken file".into(), record);
        assert_eq!(LOGGED.take(), ["broken file"]);
    }
}
