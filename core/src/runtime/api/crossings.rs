//! Longitude and lunar-node searches over the session's explicit provider.
//! Every search consumes the Session's public positions, retaining its
//! observer, sidereal frame, data ownership and input clock. Stored searches
//! require spherical ecliptic degrees.
use super::*;
pub use crate::events::SearchDirection;
#[path = "native_crossings.rs"]
pub(super) mod native;

/// Longitude crossing time in the input time scale, with any advisory.
#[derive(Debug, Clone, PartialEq)]
pub struct LongitudeCrossing {
    /// Julian Day, UT or TT according to the called entry.
    pub time: f64,
    /// Session configuration advisories, or empty.
    pub diagnostic: String,
}
/// Moon's ecliptic latitude-zero crossing with its actual coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct NodeCrossing {
    /// Crossing Julian Day in the input time scale.
    pub time: f64,
    /// Moon component zero; normally ecliptic longitude in degrees.
    /// Native node-search coordinate flags retain the selected output units.
    pub longitude: f64,
    /// Moon component one; normally ecliptic latitude in degrees.
    /// Native node-search coordinate flags retain the selected output units.
    pub latitude: f64,
    /// Session configuration advisories, or empty.
    pub diagnostic: String,
}
/// Restrict stored searches to spherical ecliptic components in degrees.
/// This guard runs before stored provider acquisition. Native searches instead
/// preserve the public position flags and normalize only longitude targets.
fn check_crossing_shape(flags: i32) -> Result<(), Error> {
    if flags & (FLG_RADIANS | FLG_XYZ | FLG_EQUATORIAL) != 0 {
        return Err(Error::UnsupportedFlagCombination {
            entry: "api crossing angular shape",
            flags,
        });
    }
    Ok(())
}
/// Convert a scalar longitude target to degrees and remove its radians flag.
/// Other bits remain available to the public position calculation. The node
/// search consumes its own coordinate components and does not use this helper.
fn cross_target(target: f64, flags: i32) -> (f64, i32) {
    let target = if flags & FLG_RADIANS != 0 {
        target.to_degrees()
    } else {
        target
    };
    (native::normalize_target(target), flags & !FLG_RADIANS)
}

/// Station motion catch: acquired range/ValueError constructors first, then
/// known numerical ValueError and calculation/range producer roles. Search
/// failures, loader I/O/corruption, lookup and unclassified errors do not fold.
pub(super) fn station_position_error(error: &Error) -> bool {
    native::input_failure(error)
        || matches!(
            error.primary_error(),
            Error::EphemerisRange { .. }
                | Error::LebOutOfRange { .. }
                | Error::SpkOutOfRange { .. }
                | Error::EpochOutOfSegment { .. }
                | Error::PolarCircle { .. }
                | Error::ConvergenceFailed { .. }
        )
}
/// Public Error/RuntimeError station recovery. An acquired closed public class
/// determines its hierarchy. Without one, only known public constructor roles
/// are caught; raw I/O, malformed providers, model lookup, builtin arithmetic
/// and unclassified errors remain terminal. Unknown backend class correspondence
/// requires acquisition at its actual producer, not inference from Display.
pub(super) fn station_recoverable(error: &Error) -> bool {
    matches!(
        error.primary_error(),
        Error::EphemerisRange { .. }
            | Error::LebOutOfRange { .. }
            | Error::SpkOutOfRange { .. }
            | Error::EpochOutOfSegment { .. }
            | Error::ConvergenceFailed { .. }
            | Error::ConfigurationMissing { .. }
            | Error::UnknownBody { .. }
            | Error::LebBodyNotFound { .. }
            | Error::NetworkSealed { .. }
            | Error::NoStationInInterval { .. }
    )
}

impl Session {
    /// Next forward longitude crossing for a selected body at UT1.
    ///
    /// Native positions retain the scalar UT1 query and independent position
    /// clock at every sample; radians targets are converted to degrees before
    /// the search. The adaptive solver uses longitude and its daily speed,
    /// scans retrograde/station branches and refines the first crossing.
    /// Stored providers require degree spherical ecliptic flags. Native flags
    /// select the public coordinate components consumed by the search, so
    /// ordinary ecliptic flags should be used for physical longitude events.
    /// Entry and Newton calculation/range/value failures become `PublicCrossing`
    /// with stage text and their owned cause. Raw scan failures propagate. Only
    /// a Newton public range failure initiates range recovery, whose new range
    /// failure is retained. Other lookup, configuration and I/O failures retain
    /// their types. The captured initial iteration cap does not grow.
    pub fn cross_ut(
        &self,
        body: i32,
        target: f64,
        start: f64,
        flags: i32,
    ) -> Result<LongitudeCrossing, Error> {
        if self.ctx.mode() != ProviderMode::NativeJpl {
            check_crossing_shape(flags)?;
        }
        let (target, flags) = cross_target(target, flags);
        let mut sample = |jd, sample_flags| {
            self.calc_ut(jd, body, sample_flags)
                .map(|position| position.values)
        };
        let time = native::planet(&mut sample, body, target, start, flags)?;
        Ok(LongitudeCrossing {
            time,
            diagnostic: self.diagnostics.join("; "),
        })
    }

    /// Acquire a public six-component position in the search's input scale.
    /// The orchestration supplies exact sample flags, including SPEED only
    /// where consumed. UT1 is preserved on the UT branch; TT is passed unchanged
    /// on the TT branch. This acquisition helper does not wrap failures.
    fn crossing_position(
        &self,
        jd: f64,
        body: i32,
        flags: i32,
        is_ut: bool,
    ) -> Result<Position, Error> {
        if is_ut {
            self.calc_ut(jd, body, flags)
        } else {
            self.calc(jd, body, flags)
        }
    }
    /// Next Sun longitude crossing at UT, using the existing Newton/search
    /// contract. Native radians targets are converted to degrees; public
    /// scalar UT1 position samples supply longitude and daily speed. Stored
    /// RADIANS/XYZ/EQUATORIAL shapes remain unsupported. Native flags select
    /// the actual position components, with ordinary ecliptic flags appropriate
    /// for physical longitude events. Entry and Newton calculation/range/value
    /// failures become `PublicCrossing` with their stage and owned cause;
    /// unrelated failures propagate. Exhaustion performs no extra sample.
    pub fn solcross_ut(
        &self,
        target: f64,
        start: f64,
        flags: i32,
    ) -> Result<LongitudeCrossing, Error> {
        self.solcross_ut_direction(target, start, flags, SearchDirection::Forward)
    }
    /// Next Sun crossing at TT; TT is passed unchanged to the stored provider.
    pub fn solcross(
        &self,
        target: f64,
        start: f64,
        flags: i32,
    ) -> Result<LongitudeCrossing, Error> {
        self.solcross_direction(target, start, flags, SearchDirection::Forward)
    }
    /// Next Moon longitude crossing at UT, with the same units/error policy.
    pub fn mooncross_ut(
        &self,
        target: f64,
        start: f64,
        flags: i32,
    ) -> Result<LongitudeCrossing, Error> {
        self.mooncross_ut_direction(target, start, flags, SearchDirection::Forward)
    }
    /// Next Moon crossing at TT, without an approximate UT round trip.
    pub fn mooncross(
        &self,
        target: f64,
        start: f64,
        flags: i32,
    ) -> Result<LongitudeCrossing, Error> {
        self.mooncross_direction(target, start, flags, SearchDirection::Forward)
    }
    /// Sun longitude crossing in either direction at UT1. Native acquisitions
    /// retain each scalar UT1 and its independent position clocks. Backward
    /// searches exclude an at-start crossing; forward searches include it.
    pub fn solcross_ut_direction(
        &self,
        target: f64,
        start: f64,
        flags: i32,
        direction: SearchDirection,
    ) -> Result<LongitudeCrossing, Error> {
        self.longitude_crossing(SUN, target, start, flags, direction, true)
    }
    /// Sun component-zero crossing in either direction at TT.
    /// The input and every position sample remain scalar TT. Targets are degrees
    /// or radians according to RADIANS; the solver works in degrees after
    /// stripping that bit. Backward searches seed the preceding cycle at an
    /// at-start crossing. Fifty Newton samples use the component-three daily
    /// rate and a one-milliarcsecond residual tolerance. Selected position
    /// failures become `PublicCrossing` with an owned cause; unrelated failures
    /// remain unchanged. Stored searches retain their angular-shape guards.
    pub fn solcross_direction(
        &self,
        target: f64,
        start: f64,
        flags: i32,
        direction: SearchDirection,
    ) -> Result<LongitudeCrossing, Error> {
        self.longitude_crossing(SUN, target, start, flags, direction, false)
    }
    /// Moon component-zero crossing in either direction at TT, with scalar TT
    /// retained at every sample. Units, direction and error ownership follow
    /// `solcross_direction`; the Moon uses a 13.176 deg/day seed and 0.1 deg/day
    /// Newton-rate floor, with a 31-day divergence envelope about its seed.
    pub fn mooncross_direction(
        &self,
        target: f64,
        start: f64,
        flags: i32,
        direction: SearchDirection,
    ) -> Result<LongitudeCrossing, Error> {
        self.longitude_crossing(MOON, target, start, flags, direction, false)
    }
    /// Moon longitude crossing in either direction at UT1, retaining scalar UT1 samples.
    pub fn mooncross_ut_direction(
        &self,
        target: f64,
        start: f64,
        flags: i32,
        direction: SearchDirection,
    ) -> Result<LongitudeCrossing, Error> {
        self.longitude_crossing(MOON, target, start, flags, direction, true)
    }
    /// Next Moon latitude-zero crossing at UT, with its actual coordinates.
    /// Native UT uses independent bundled UT1-to-TT and TT-to-UT1 conversions
    /// around the TT search. Native coordinate flags select the retained
    /// components and their rate; ordinary ecliptic flags identify lunar nodes.
    /// Stored serving retains its configured-clock angular domain.
    pub fn mooncross_node_ut(&self, start: f64, flags: i32) -> Result<NodeCrossing, Error> {
        self.mooncross_node_ut_direction(start, flags, SearchDirection::Forward)
    }
    /// Next Moon latitude-zero crossing at TT, with the same coordinate layout.
    pub fn mooncross_node(&self, start: f64, flags: i32) -> Result<NodeCrossing, Error> {
        self.mooncross_node_direction(start, flags, SearchDirection::Forward)
    }
    /// Moon latitude-zero crossing in either direction at UT1. Independent bundled
    /// UT1/TT conversions surround the scalar TT node search.
    pub fn mooncross_node_ut_direction(
        &self,
        start: f64,
        flags: i32,
        direction: SearchDirection,
    ) -> Result<NodeCrossing, Error> {
        self.node_crossing(start, flags, direction, true)
    }
    /// Moon component-one zero in either direction at TT. The returned TT,
    /// component zero and component one are from the accepted sample. Native
    /// samples add SPEED and use component four directly as the daily latitude
    /// derivative. Two-day scanning and sixty midpoint refinements select the
    /// first root; fifty Newton acquisitions enforce the requested direction.
    /// At-start roots are excluded by a day-scale epsilon. Stored searches keep
    /// their distinct configured-clock and latitude-stencil contract. Selected
    /// position failures own their public crossing stage and original cause.
    pub fn mooncross_node_direction(
        &self,
        start: f64,
        flags: i32,
        direction: SearchDirection,
    ) -> Result<NodeCrossing, Error> {
        self.node_crossing(start, flags, direction, false)
    }
    /// Search from the scalar TT acquired by an independent Time object.
    ///
    /// Native positions retain that scalar's Time provenance in their public
    /// range/error constructors. The returned epoch is TT: the owner of the
    /// original Time performs any inverse conversion after a successful search.
    /// No configured Delta-T, UT1-to-TT refinement or inverse clock is consumed
    /// here. Flags, direction, sampling and solver limits are unchanged. Stored
    /// providers retain the ordinary TT node-search contract.
    pub fn mooncross_node_from_time_direction(
        &self,
        start_tt: f64,
        flags: i32,
        direction: SearchDirection,
    ) -> Result<NodeCrossing, Error> {
        if self.ctx.mode() == ProviderMode::NativeJpl {
            self.native_node_from_tt(start_tt, flags, direction, true)
        } else {
            self.node_crossing(start_tt, flags, direction, false)
        }
    }
    /// Heliocentric crossing at UT; negative `dir` searches backward, otherwise
    /// forward. Native targets follow the radians flag and public scalar UT1
    /// sampling; stored non-angular/radian shapes refuse. Mean-rate seeds and
    /// bracket refinement retain nearest-past/first-forward semantics. Selected
    /// entry and Newton failures own a public crossing stage and cause.
    pub fn helio_cross_ut(
        &self,
        body: i32,
        target: f64,
        start: f64,
        flags: i32,
        dir: i32,
    ) -> Result<LongitudeCrossing, Error> {
        self.helio_crossing(body, target, start, flags, dir, true)
    }
    /// Heliocentric crossing at TT; no model-clock conversion of input samples.
    pub fn helio_cross(
        &self,
        body: i32,
        target: f64,
        start: f64,
        flags: i32,
        dir: i32,
    ) -> Result<LongitudeCrossing, Error> {
        self.helio_crossing(body, target, start, flags, dir, false)
    }
    /// Search Sun or Moon component zero using its daily component-three rate.
    /// Native UT samples retain their original UT1 clock acquisition; native TT
    /// samples remain scalar TT. Radians targets become degrees before native
    /// sampling. Stored acquisition keeps its configured Delta-T/identity-TT
    /// serving and angular-shape guards. No coordinate result is cached or
    /// substituted. Selected entry/iteration failures become public crossing
    /// errors with owned causes; unlisted failures propagate unchanged.
    fn longitude_crossing(
        &self,
        body: i32,
        target: f64,
        start: f64,
        flags: i32,
        direction: SearchDirection,
        is_ut: bool,
    ) -> Result<LongitudeCrossing, Error> {
        if self.ctx.mode() != ProviderMode::NativeJpl {
            check_crossing_shape(flags)?;
        }
        let (target, flags) = cross_target(target, flags);
        let mut sample = |jd, sample_flags| {
            self.crossing_position(jd, body, sample_flags, is_ut)
                .map(|position| position.values)
        };
        let time = native::luminary(&mut sample, body, target, start, flags, direction)?;
        Ok(LongitudeCrossing {
            time,
            diagnostic: self.diagnostics.join("; "),
        })
    }
    /// Search the Moon's component-one zero and retain components zero and one
    /// at the resulting sample. Native UT converts once to independent bundled
    /// TT, searches through scalar public TT positions and converts the final
    /// epoch back to bundled UT1. The Newton derivative is the actual public
    /// component-four rate; output coordinate flags remain intact. Stored
    /// acquisition samples the public configured-clock positions directly. Domain, data and solver failures remain typed errors.
    fn node_crossing(
        &self,
        start: f64,
        flags: i32,
        direction: SearchDirection,
        is_ut: bool,
    ) -> Result<NodeCrossing, Error> {
        if self.ctx.mode() == ProviderMode::NativeJpl {
            let start_tt = if is_ut {
                crate::smh2016::source_time_scalar_tt_from_ut1(start)
            } else {
                start
            };
            let mut hit = self.native_node_from_tt(start_tt, flags, direction, is_ut)?;
            if is_ut {
                hit.time = crate::time::default_timescale_ut1_from_tt(hit.time)?;
            }
            return Ok(hit);
        }
        check_crossing_shape(flags)?;
        let mut sample = |jd, sample_flags| {
            self.crossing_position(jd, MOON, sample_flags, is_ut)
                .map(|position| position.values)
        };
        let hit = native::node(&mut sample, start, flags, direction)?;
        Ok(NodeCrossing {
            time: hit.time,
            longitude: hit.longitude,
            latitude: hit.latitude,
            diagnostic: self.diagnostics.join("; "),
        })
    }
    /// Native TT node loop with its consumed scalar-constructor origin.
    /// The sampling callback is the only distinction between a public float
    /// and a scalar acquired from Time. Search arithmetic, coordinate words,
    /// flags and error wrapping share the same native implementation.
    fn native_node_from_tt(
        &self,
        start_tt: f64,
        flags: i32,
        direction: SearchDirection,
        from_time: bool,
    ) -> Result<NodeCrossing, Error> {
        let mut sample = |jd, sample_flags| {
            let result = if from_time {
                self.calc_from_native_time_scalar(jd, MOON, sample_flags)
            } else {
                self.calc(jd, MOON, sample_flags)
            };
            result.map(|position| position.values)
        };
        let hit = native::node(&mut sample, start_tt, flags, direction)?;
        Ok(NodeCrossing {
            time: hit.time,
            longitude: hit.longitude,
            latitude: hit.latitude,
            diagnostic: self.diagnostics.join("; "),
        })
    }
    /// Search a heliocentric component-zero crossing in the input time scale.
    /// Native sampling adds HELCTR and SPEED to public scalar UT1/TT positions
    /// after converting radians targets to degrees. Direction is backward for
    /// negative `dir`, forward otherwise. The existing eccentric-orbit seed,
    /// nearest-past/first-forward repair and numerical stopping rules remain
    /// in Native orchestration. Stored serving keeps its strict angular-shape domain;
    /// selected entry/iteration calculation/range/value failures retain their
    /// public crossing stage and cause. Bracket recovery catches only its
    /// designated public Error branch; other failures remain visible.
    fn helio_crossing(
        &self,
        body: i32,
        target: f64,
        start: f64,
        flags: i32,
        dir: i32,
        is_ut: bool,
    ) -> Result<LongitudeCrossing, Error> {
        if self.ctx.mode() != ProviderMode::NativeJpl {
            check_crossing_shape(flags)?;
        }
        let direction = if dir < 0 {
            SearchDirection::Backward
        } else {
            SearchDirection::Forward
        };
        let (target, flags) = cross_target(target, flags);
        // Use the canonical body for both speed seeds and stored coverage,
        // but retain the requested spelling for public calculation/tracing.
        let canonical = crate::positions::remap_ast_offset(body);
        // Use the bound provider's union of eligible coverage, not the first
        // image's interval. Individual samples still use date-selected serving.
        // Auto may continue on another provider; remote/native modes ignore LEB.
        let bounds = if self.ctx.mode() == ProviderMode::SealedLeb
            && crate::minor_bodies::minor_body_elements(canonical).is_some()
            && !self.ctx.leb_files().is_empty()
        {
            use crate::positions::StateProvider;
            self.ctx.leb_provider(false)?.body_coverage(canonical)
        } else {
            None
        };
        let delta_cfg = self
            .ctx
            .delta_t_config(self.delta_t_model(), self.ctx.effective_iers_delta_t());
        let check_observer = crate::trace::watch_refusals();
        let mut sample = |jd, sample_flags| {
            check_observer()?;
            if bounds.is_some() {
                // Request the stored route directly. Its emission read can
                // fail even for a covered reception. Preserve the actual TT
                // failure and deliver each trace event to the sink just once.
                self.with_serving_stack(|stack| {
                    super::positions::curated_entry_core_prepared(
                        stack,
                        &self.ctx,
                        jd,
                        body,
                        sample_flags,
                        is_ut,
                        None,
                        false,
                        None,
                    )
                    .map(|(value, _)| value)
                })
            } else {
                self.crossing_position(jd, body, sample_flags, is_ut)
                    .map(|position| position.values)
            }
        };
        let verify = |time, sample: &mut dyn FnMut(f64, i32) -> Result<[f64; 6], Error>| {
            let actual = sample(time, flags | FLG_HELCTR | FLG_SPEED)?[0];
            let residual = (actual - target + 180.0).rem_euclid(360.0) - 180.0;
            if !residual.is_finite() || residual.abs() > native::TOLERANCE {
                return Err(Error::CrossingNotConverged {
                    best: time,
                    residual,
                });
            }
            Ok(time)
        };
        let attempt = native::helio(&mut sample, canonical, target, start, flags, direction)
            .and_then(|time| verify(time, &mut sample))
            .map_err(|error| match error {
                Error::PublicCrossing {
                    cause: Some(cause), ..
                } if bounds.is_some() => *cause,
                other => other,
            });
        check_observer()?;
        let time = match (attempt, bounds) {
            (Ok(time), _) => time,
            (Err(error), Some((lower, upper)))
                if native::is_range_error(&error)
                    || matches!(error.primary_error(), Error::CrossingNotConverged { .. }) =>
            {
                // Convert the actual TT edges to the request's time scale.
                // Iterate the same configured clock as the sampler, then
                // round inwards to avoid an outside-domain endpoint read.
                let edge = |tt: f64, is_lower: bool| -> Result<f64, Error> {
                    if !is_ut {
                        return Ok(tt);
                    }
                    let mut ut = tt;
                    for _ in 0..12 {
                        ut = tt - crate::time::deltat_with_config(ut, &delta_cfg)?;
                    }
                    for _ in 0..8 {
                        let mapped = ut + crate::time::deltat_with_config(ut, &delta_cfg)?;
                        if (is_lower && mapped >= tt) || (!is_lower && mapped <= tt) {
                            return Ok(ut);
                        }
                        ut = if is_lower {
                            ut.next_up()
                        } else {
                            ut.next_down()
                        };
                    }
                    Err(Error::MathDomain { value: ut })
                };
                let available = (edge(lower, true)?, edge(upper, false)?);
                if !(available.0..=available.1).contains(&start) {
                    return Err(error);
                }
                let recovery = native::helio_within(
                    &mut sample,
                    canonical,
                    target,
                    start,
                    flags,
                    direction,
                    available,
                );
                check_observer()?;
                match recovery? {
                    Some(time) => verify(time, &mut sample)?,
                    None => return Err(error),
                }
            }
            (Err(error), _) => return Err(error),
        };
        Ok(LongitudeCrossing {
            time,
            diagnostic: self.diagnostics.join("; "),
        })
    }
}

#[cfg(test)]
mod native_public_crossing_routes {
    use super::*;
    use std::fs::OpenOptions;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicUsize, Ordering};

    static COUNTER: AtomicUsize = AtomicUsize::new(0);

    #[test]
    #[ignore = "requires data-v4 base asteroid and core images"]
    fn stored_crossing_forwards_each_observer_call_once() {
        use crate::constants::{CERES, FLG_HELCTR, FLG_SPEED, J2000};
        use crate::trace;
        use std::sync::atomic::{AtomicUsize, Ordering};
        let root = PathBuf::from(std::env::var_os("LIBEPHEMERIS_TEST_DATA_DIR").unwrap());
        let mut ctx = EphemerisContext::new().with_mode(ProviderMode::SealedLeb);
        for name in ["base_core.leb2", "base_asteroids.leb2"] {
            ctx.attach_leb_file(crate::leb::LebFile::open(&root.join("leb").join(name)).unwrap());
        }
        let session = Session::from_context(ctx);
        let flags = FLG_HELCTR | FLG_SPEED;
        let target = session.calc(J2000, CERES, flags).unwrap().values[0];
        let search = || session.helio_cross(CERES, target, J2000, flags, 1);
        let token = trace::start_session();
        trace::record(1, "parent");
        let (hit, events) = trace::capture_events(search);
        assert_eq!(hit.unwrap().time, J2000);
        // Compare against the solver's actual number of acquisitions.
        let mut calls = 0;
        let mut sample = |jd, f| {
            calls += 1;
            session.calc(jd, CERES, f).map(|p| p.values)
        };
        super::native::helio(
            &mut sample,
            CERES,
            target,
            J2000,
            flags,
            crate::events::SearchDirection::Forward,
        )
        .unwrap();
        assert_eq!(events.len(), calls + 1); // includes final residual check
        assert_eq!(trace::get_trace_results()[&1], "parent");
        assert!(token.reset());
        for refused in [
            Error::MathDomain { value: 123. },
            Error::LebOutOfRange {
                body_id: CERES,
                jd: J2000,
                start: 0.,
                end: 1.,
            },
            Error::CrossingNotConverged {
                best: J2000,
                residual: 1.,
            },
        ] {
            for at in 0..events.len() {
                let seen = AtomicUsize::new(0);
                let error = refused.clone();
                let (failure, delivered) = trace::capture_events_with_fallible_sink(
                    search,
                    std::sync::Arc::new(move |_, _| {
                        if seen.fetch_add(1, Ordering::Relaxed) == at {
                            Err(error.clone())
                        } else {
                            Ok(())
                        }
                    }),
                );
                assert_eq!(failure.unwrap_err(), refused);
                assert_eq!(delivered.len(), at + 1);
            }
        }
    }

    struct OwnedRootFile(PathBuf);

    impl OwnedRootFile {
        fn new() -> Self {
            let path = std::env::temp_dir().join(format!(
                "libephemeris-native-crossing-root-{}-{}",
                std::process::id(),
                COUNTER.fetch_add(1, Ordering::Relaxed)
            ));
            OpenOptions::new()
                .create_new(true)
                .write(true)
                .open(&path)
                .unwrap();
            Self(path)
        }
    }

    impl Drop for OwnedRootFile {
        fn drop(&mut self) {
            std::fs::remove_file(&self.0).unwrap();
        }
    }

    fn assert_actual_main_root_failure<T>(result: Result<T, Error>, root: &OwnedRootFile) {
        match result {
            Err(Error::EphemerisLoaderIo {
                path, kind, errno, ..
            }) => {
                assert_eq!(path, root.0.to_string_lossy());
                assert_eq!(kind, std::io::ErrorKind::AlreadyExists);
                assert!(errno.is_some());
            }
            Err(other) => panic!("unexpected error {other:?}"),
            Ok(_) => panic!("configured regular-file main root was accepted"),
        }
    }

    #[test]
    fn native_longitude_methods_enter_actual_owned_main_loader() {
        let root = OwnedRootFile::new();
        let ctx = EphemerisContext::new()
            .with_mode(ProviderMode::NativeJpl)
            .with_network_policy(Some(NetworkPolicy::Sealed))
            .with_jpl_data_dir(Some(root.0.clone()));
        let session = SessionBuilder::from_context(ctx).build().unwrap();
        let flags = FLG_SWIEPH | FLG_RADIANS;
        assert_actual_main_root_failure(session.solcross_ut(0.0, 2451545.125, flags), &root);
        assert_actual_main_root_failure(session.solcross(0.0, 2451545.125, flags), &root);
        assert_actual_main_root_failure(
            session.solcross_direction(0.0, 2451545.125, flags, SearchDirection::Backward),
            &root,
        );
        assert_actual_main_root_failure(session.mooncross_ut(0.0, 2451545.125, flags), &root);
        assert_actual_main_root_failure(session.mooncross(0.0, 2451545.125, flags), &root);
        assert_actual_main_root_failure(
            session.mooncross_direction(0.0, 2451545.125, flags, SearchDirection::Backward),
            &root,
        );
        assert_actual_main_root_failure(session.cross_ut(MARS, 0.0, 2451545.125, flags), &root);
        assert_actual_main_root_failure(
            session.helio_cross_ut(MARS, 0.0, 2451545.125, flags, -1),
            &root,
        );
        assert_actual_main_root_failure(
            session.helio_cross(MARS, 0.0, 2451545.125, flags, 1),
            &root,
        );
    }

    #[test]
    fn native_node_methods_enter_public_tt_main_loader() {
        let root = OwnedRootFile::new();
        let ctx = EphemerisContext::new()
            .with_mode(ProviderMode::NativeJpl)
            .with_network_policy(Some(NetworkPolicy::Sealed))
            .with_user_delta_t(Some(100.0))
            .with_jpl_data_dir(Some(root.0.clone()));
        let session = SessionBuilder::from_context(ctx).build().unwrap();
        assert_actual_main_root_failure(session.mooncross_node_ut(2451545.125, FLG_SWIEPH), &root);
        assert_actual_main_root_failure(session.mooncross_node(2451545.125, FLG_SWIEPH), &root);
        assert_actual_main_root_failure(
            session.mooncross_node_from_time_direction(
                2451545.125,
                FLG_SWIEPH,
                SearchDirection::Backward,
            ),
            &root,
        );
        assert_actual_main_root_failure(
            session.mooncross_node_direction(2451545.125, FLG_SWIEPH, SearchDirection::Backward),
            &root,
        );
    }

    #[test]
    fn stored_provider_angular_guards_remain_before_acquisition() {
        let session = SessionBuilder::new().build().unwrap();
        for flag in [FLG_RADIANS, FLG_XYZ, FLG_EQUATORIAL] {
            assert!(matches!(
                session.solcross_ut(0.0, 2451545.125, flag),
                Err(Error::UnsupportedFlagCombination { .. })
            ));
            assert!(matches!(
                session.cross_ut(MARS, 0.0, 2451545.125, flag),
                Err(Error::UnsupportedFlagCombination { .. })
            ));
            assert!(matches!(
                session.mooncross_node_ut(2451545.125, flag),
                Err(Error::UnsupportedFlagCombination { .. })
            ));
        }
    }
}
