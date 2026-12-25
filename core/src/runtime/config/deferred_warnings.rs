//! Emit acquisition warnings only after the runtime locks are released.
//!
//! A host logger can call back into the same runtime, or wait for a lock held
//! by another calling thread (the Python interpreter lock). Emitting a warning
//! while the configuration lock is held can therefore deadlock the process.

use std::cell::RefCell;

type Emission = Box<dyn FnOnce()>;

thread_local! {
    /// `None` outside a scope: warnings are then emitted immediately.
    static PENDING: RefCell<Option<Vec<Emission>>> = const { RefCell::new(None) };
}

/// Hold back this thread's acquisition warnings until the scope ends.
///
/// Declare it before taking a lock: locals drop in reverse order, so the
/// guards are released first. A nested scope leaves emission to the outer one.
#[must_use = "warnings are emitted as soon as the scope is dropped"]
pub(crate) struct DeferredWarnings {
    owns_queue: bool,
}

impl DeferredWarnings {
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
        let emissions = PENDING.take().unwrap_or_default();
        if std::thread::panicking() {
            return;
        }
        for emit in emissions {
            emit();
        }
    }
}

/// Run `emit` now, or when the active scope ends. Order is preserved.
/// The closure keeps the caller's own logger target and module path.
pub(crate) fn emit_or_defer(emit: impl FnOnce() + 'static) {
    let immediate = PENDING.with_borrow_mut(|pending| match pending {
        Some(emissions) => {
            emissions.push(Box::new(emit));
            None
        }
        None => Some(emit),
    });
    if let Some(emit) = immediate {
        emit();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::rc::Rc;

    #[test]
    fn warnings_wait_for_the_outermost_scope_and_keep_their_order() {
        let emitted = Rc::new(RefCell::new(Vec::new()));
        let warn = |number: i32| {
            let emitted = Rc::clone(&emitted);
            emit_or_defer(move || emitted.borrow_mut().push(number));
        };
        warn(1);
        assert_eq!(*emitted.borrow(), [1]);
        {
            let _outer = DeferredWarnings::begin();
            warn(2);
            {
                let _inner = DeferredWarnings::begin();
                warn(3);
            }
            assert_eq!(*emitted.borrow(), [1]);
        }
        assert_eq!(*emitted.borrow(), [1, 2, 3]);
    }

    #[test]
    fn locks_declared_after_the_scope_are_free_during_emission() {
        let lock = Rc::new(std::sync::Mutex::new(()));
        let was_free = Rc::new(std::cell::Cell::new(false));
        {
            let _warnings = DeferredWarnings::begin();
            let _guard = lock.lock().unwrap();
            let (lock, was_free) = (Rc::clone(&lock), Rc::clone(&was_free));
            emit_or_defer(move || was_free.set(lock.try_lock().is_ok()));
        }
        assert!(was_free.get());
    }
}
