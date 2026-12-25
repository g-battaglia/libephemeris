//! Apparent places already computed by one event search.
//!
//! Bracket ends, a converged syzygy and the refined maximum are read again by
//! the following stage of the same search. An immutable image returns the same
//! words for the same request, so the search keeps its latest places by exact
//! epoch bits. Errors are never kept, and a replaceable provider or an active
//! operation observer still receives every request.

use super::*;
use crate::positions::{PositionResult, StateProvider};
use std::cell::{Cell, RefCell};

/// Longitude, latitude and height of an explicit site.
type Site = (f64, f64, f64);

/// Exact words of one request. A geocentric place has no site clock.
#[derive(Clone, Copy, PartialEq, Eq)]
struct PlaceRequest {
    jd_tt: u64,
    body_id: i32,
    calc_flags: i32,
    cartesian: bool,
    site: Option<[u64; 4]>,
}

/// Position words and flags returned by the serving.
type Place = (PositionResult, i32);

/// Most recent places of one search, replaced in arrival order.
#[derive(Default)]
pub(super) struct PlaceMemo {
    places: RefCell<Vec<(PlaceRequest, Place)>>,
    oldest: Cell<usize>,
    /// TT days between two epochs that both serve nutation.
    nutation_served: Cell<Option<(f64, f64)>>,
}

impl PlaceMemo {
    /// Enough for every place shared by consecutive stages of a search.
    const CAPACITY: usize = 32;

    /// [`crate::positions::serving_compute_tt`], computed once per request.
    pub(super) fn geocentric<P: StateProvider>(
        &self,
        serving: &SealedServing<'_, P>,
        jd_tt: f64,
        body_id: i32,
        calc_flags: i32,
    ) -> Result<Place> {
        let request = PlaceRequest {
            jd_tt: jd_tt.to_bits(),
            body_id,
            calc_flags,
            cartesian: false,
            site: None,
        };
        self.place(serving, request, || {
            crate::positions::serving_compute_tt(serving, jd_tt, body_id, calc_flags)
        })
    }

    /// [`Self::geocentric`] for a caller that reads only the position words.
    ///
    /// The position is complete before any rate is differentiated. Where a
    /// rate sample could fail, and so end the search, the rate is still asked.
    pub(super) fn geocentric_position<P: StateProvider>(
        &self,
        serving: &SealedServing<'_, P>,
        jd_tt: f64,
        body_id: i32,
        calc_flags: i32,
    ) -> Result<Place> {
        let calc_flags = if self.rate_samples_cannot_fail(serving, jd_tt) {
            crate::positions::position_only_flags(serving, jd_tt, body_id, calc_flags)
        } else {
            calc_flags | crate::constants::FLG_SPEED
        };
        self.geocentric(serving, jd_tt, body_id, calc_flags)
    }

    /// Apparent ecliptic Sun and Moon with zero rates, or `None` where only the
    /// complete request is known to give the same outcome.
    pub(super) fn sun_moon_positions<P: StateProvider>(
        &self,
        serving: &SealedServing<'_, P>,
        jd_tt: f64,
        calc_flags: i32,
    ) -> Option<SunMoonState> {
        use crate::constants::{FLG_SPEED, MOON, SUN};
        if !self.rate_samples_cannot_fail(serving, jd_tt) {
            return None;
        }
        let position = |body: i32| {
            let flags = crate::positions::position_only_flags(serving, jd_tt, body, calc_flags);
            if flags & FLG_SPEED != 0 {
                return None;
            }
            self.geocentric(serving, jd_tt, body, flags).ok()
        };
        let (sun, _) = position(SUN)?;
        let (moon, _) = position(MOON)?;
        SunMoonState::try_new(sun[0], sun[1], sun[2], 0.0, moon[0], moon[1], moon[2], 0.0).ok()
    }

    /// Whether the immutable serving has nutation throughout one day
    /// around `jd_tt`.
    /// Stored nutation is one contiguous span, so two served epochs vouch for
    /// everything between them and one probe covers a whole lunation.
    fn rate_samples_cannot_fail<P: StateProvider>(
        &self,
        serving: &SealedServing<'_, P>,
        jd_tt: f64,
    ) -> bool {
        const MARGIN_DAYS: f64 = 1.0;
        if !serving.repeated_requests_are_identical() {
            return false;
        }
        let covers =
            |(start, end): (f64, f64)| jd_tt - MARGIN_DAYS >= start && jd_tt + MARGIN_DAYS <= end;
        if self.nutation_served.get().is_some_and(covers) {
            return true;
        }
        [40.0, MARGIN_DAYS].into_iter().any(|reach| {
            let span = (jd_tt - reach, jd_tt + reach);
            let served = serving.serves_nutation_at(span.0) && serving.serves_nutation_at(span.1);
            if served {
                self.nutation_served.set(Some(span));
            }
            served
        })
    }

    /// [`crate::positions::serving_compute_xyz_tt`], computed once per request.
    pub(super) fn geocentric_xyz<P: StateProvider>(
        &self,
        serving: &SealedServing<'_, P>,
        jd_tt: f64,
        body_id: i32,
        calc_flags: i32,
    ) -> Result<Place> {
        let request = PlaceRequest {
            jd_tt: jd_tt.to_bits(),
            body_id,
            calc_flags,
            cartesian: true,
            site: None,
        };
        self.place(serving, request, || {
            crate::positions::serving_compute_xyz_tt(serving, jd_tt, body_id, calc_flags)
        })
    }

    /// Position seen from a WGS84 `site` at paired TT and UT1 epochs, computed
    /// once per request. Rate words are not part of the result contract.
    pub(super) fn topocentric<P: StateProvider>(
        &self,
        serving: &SealedServing<'_, P>,
        (jd_tt, jd_ut): (f64, f64),
        body_id: i32,
        calc_flags: i32,
        site: Site,
    ) -> Result<Place> {
        let calc_flags = calc_flags | crate::constants::FLG_TOPOCTR;
        let request = PlaceRequest {
            jd_tt: jd_tt.to_bits(),
            body_id,
            calc_flags,
            cartesian: false,
            site: Some([jd_ut, site.0, site.1, site.2].map(f64::to_bits)),
        };
        self.place(serving, request, || {
            crate::positions::serving_compute_tt_topocentric(
                serving,
                jd_tt,
                jd_ut,
                body_id,
                crate::positions::position_only_flags(serving, jd_tt, body_id, calc_flags),
                site,
                &|tt, ut1| crate::erfa::c2t06a(tt, ut1, 0.0, 0.0),
                false,
                crate::positions::SiteEllipsoid::Wgs84,
            )
        })
    }

    fn place<P: StateProvider>(
        &self,
        serving: &SealedServing<'_, P>,
        request: PlaceRequest,
        compute: impl FnOnce() -> Result<Place>,
    ) -> Result<Place> {
        if !serving.repeated_requests_are_identical() {
            return compute();
        }
        let retained = self
            .places
            .borrow()
            .iter()
            .find(|(known, _)| *known == request)
            .map(|(_, place)| *place);
        if let Some(place) = retained {
            return Ok(place);
        }
        let place = compute()?;
        let mut places = self.places.borrow_mut();
        if places.len() < Self::CAPACITY {
            places.push((request, place));
        } else {
            let slot = self.oldest.get();
            places[slot] = (request, place);
            self.oldest.set((slot + 1) % Self::CAPACITY);
        }
        Ok(place)
    }
}

#[cfg(all(test, feature = "analytical"))]
mod tests {
    use super::*;

    #[test]
    fn retains_only_successes_of_an_immutable_serving() {
        let nutation = |_: f64| Ok((0.0, 0.0));
        let calls = Cell::new(0);
        let count = |outcome: Result<Place>| {
            calls.set(calls.get() + 1);
            outcome
        };
        let at = |epoch: f64| PlaceRequest {
            jd_tt: epoch.to_bits(),
            body_id: 0,
            calc_flags: 0,
            cartesian: false,
            site: None,
        };
        let place: Place = ([2.0; 6], 7);
        let immutable = SealedServing::new_stored(&crate::analytical::Harmonics, &nutation);
        let memo = PlaceMemo::default();
        let refused = Error::NonFiniteArgument { value: 1.0 };
        assert!(
            memo.place(&immutable, at(1.0), || count(Err(refused)))
                .is_err()
        );
        for _ in 0..2 {
            let served = memo.place(&immutable, at(1.0), || count(Ok(place)));
            assert_eq!(served.unwrap(), place);
        }
        assert_eq!(calls.get(), 2);
        // Every word of the request selects its own place.
        for other in [
            at(3.0),
            PlaceRequest {
                body_id: 1,
                ..at(1.0)
            },
            PlaceRequest {
                calc_flags: 2,
                ..at(1.0)
            },
            PlaceRequest {
                cartesian: true,
                ..at(1.0)
            },
            PlaceRequest {
                site: Some([0; 4]),
                ..at(1.0)
            },
            PlaceRequest {
                site: Some([1, 0, 0, 0]),
                ..at(1.0)
            },
        ] {
            memo.place(&immutable, other, || count(Ok(([4.0; 6], 0))))
                .unwrap();
        }
        assert_eq!(calls.get(), 8);
        // Old places leave, and are computed again on demand.
        for epoch in 0..PlaceMemo::CAPACITY {
            memo.place(&immutable, at(10.0 + epoch as f64), || Ok(place))
                .unwrap();
        }
        memo.place(&immutable, at(1.0), || count(Ok(place)))
            .unwrap();
        assert_eq!(calls.get(), 9);
        // A replaceable provider and an operation observer see every request.
        let replaceable = SealedServing::new(&crate::analytical::Harmonics, &nutation);
        for _ in 0..2 {
            memo.place(&replaceable, at(1.0), || count(Ok(place)))
                .unwrap();
        }
        crate::trace::capture_events(|| memo.place(&immutable, at(1.0), || count(Ok(place))))
            .0
            .unwrap();
        assert_eq!(calls.get(), 12);
    }
}
