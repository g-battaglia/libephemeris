//! Private read contracts for already selected apparent-place inputs.
//!
//! These interfaces deliberately expose neither provider policy nor storage
//! capabilities. Eligibility, acceleration admission, source selection and
//! publication remain in the serving coordinator. Borrowing a view performs no
//! lookup and never certifies that analytical motion is physically admissible.

use super::{CartesianWordParts, GeometricState, StateProvider};
use crate::constants::{EARTH, JUPITER, SATURN, SUN};
use crate::errors::Result;
use crate::types::TwoPartEpoch;
use std::num::NonZeroU64;

/// State reads consumed by the existing deflection/aberration differential.
///
/// Inputs retain their supplied TT epoch representation. Results retain the
/// producer's existing position/frame and raw velocity-clock conventions; this
/// boundary does not normalize epochs, compose centers or convert derivatives.
pub(super) trait CorrectionStateReads {
    fn geometric_state(&self, body: i32, jd_tt: f64) -> Result<GeometricState>;

    fn geometric_state_word_parts_two_part(
        &self,
        body: i32,
        epoch: TwoPartEpoch,
    ) -> Result<CartesianWordParts>;
}

/// Additional reads needed after the coordinator admits analytical motion.
///
/// Read errors propagate at the original lookup point. This interface supplies
/// no alternative algorithm and cannot query analytical eligibility.
pub(super) trait ApparentRateReads: CorrectionStateReads {
    fn geometric_state_two_part(&self, body: i32, epoch: TwoPartEpoch) -> Result<GeometricState>;

    /// Joint relative velocity, or `Ok(None)` without one. The expanded states
    /// supersede its value; a source that can refuse it is still asked first.
    fn eval_relative_velocity_two_part(
        &self,
        target: i32,
        target_epoch: TwoPartEpoch,
        center: i32,
        center_epoch: TwoPartEpoch,
    ) -> Result<Option<[f64; 3]>>;
}

/// Reference-only adapter over the public provider contract.
///
/// Only this adapter implements the private contracts for a public provider:
/// there is no blanket implementation on downstream types, no `Deref`, retained
/// owner, capability query or constructor-time work.
pub(super) struct ProviderReads<'a, P: ?Sized> {
    provider: &'a P,
    /// Token of an immutable native Session and its observation epoch.
    shared: Option<(NonZeroU64, TwoPartEpoch)>,
}

impl<'a, P: ?Sized> ProviderReads<'a, P> {
    #[cfg(test)]
    pub(super) fn new(provider: &'a P) -> Self {
        Self {
            provider,
            shared: None,
        }
    }

    /// Also reuse the Earth and deflector words read at `observation`, which
    /// every target of a chart needs, when a native Session lends its token.
    /// Emission epochs belong to one target and always reach the provider.
    pub(super) fn sharing_observation(
        provider: &'a P,
        producer: Option<NonZeroU64>,
        observation: TwoPartEpoch,
    ) -> Self {
        Self {
            provider,
            shared: producer.map(|producer| (producer, observation)),
        }
    }
}

impl<P: StateProvider + ?Sized> CorrectionStateReads for ProviderReads<'_, P> {
    fn geometric_state(&self, body: i32, jd_tt: f64) -> Result<GeometricState> {
        StateProvider::geometric_state(self.provider, body, jd_tt)
    }

    fn geometric_state_word_parts_two_part(
        &self,
        body: i32,
        epoch: TwoPartEpoch,
    ) -> Result<CartesianWordParts> {
        let bits = |epoch: TwoPartEpoch| [epoch.hi.to_bits(), epoch.lo.to_bits()];
        let key = self
            .shared
            .filter(|(_, observation)| {
                matches!(body, SUN | EARTH | JUPITER | SATURN) && bits(epoch) == bits(*observation)
            })
            .map(|(producer, _)| {
                let [hi, lo] = bits(epoch);
                [producer.get(), u64::from(body as u32), hi, lo]
            });
        if let Some(words) = key.and_then(crate::pure_cache::support_words) {
            return Ok(words);
        }
        let words = StateProvider::geometric_state_word_parts_two_part(self.provider, body, epoch)?;
        if let Some(key) = key {
            crate::pure_cache::retain_support_words(key, words);
        }
        Ok(words)
    }
}

impl<P: StateProvider + ?Sized> ApparentRateReads for ProviderReads<'_, P> {
    fn geometric_state_two_part(&self, body: i32, epoch: TwoPartEpoch) -> Result<GeometricState> {
        StateProvider::geometric_state_two_part(self.provider, body, epoch)
    }

    /// A native Session skips the read: the expanded states read next come from
    /// the same stored records and report the same failures.
    fn eval_relative_velocity_two_part(
        &self,
        target: i32,
        target_epoch: TwoPartEpoch,
        center: i32,
        center_epoch: TwoPartEpoch,
    ) -> Result<Option<[f64; 3]>> {
        if self.shared.is_some() {
            return Ok(None);
        }
        StateProvider::eval_relative_velocity_two_part(
            self.provider,
            target,
            target_epoch,
            center,
            center_epoch,
        )
    }
}

#[cfg(test)]
mod tests;
