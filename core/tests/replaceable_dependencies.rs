//! Searches may omit work only when every omitted dependency is native.
//!
//! A clock, rotation, provider or trace observer supplied by the caller can
//! refuse or count any request, so each one must receive all of them.
use libephemeris_core::{
    config::Runtime,
    constants::*,
    context::{EphemerisContext, ProviderMode},
    erfa,
    errors::Error,
    events::*,
    leb::{CompositeIndex, FileIndex, IndexedLimits, LebFile},
    positions::*,
    time::DeltaTModel,
    trace,
};
use std::cell::Cell;
use std::path::{Path, PathBuf};
use std::sync::{
    Arc,
    atomic::{AtomicUsize, Ordering},
};

fn leb_path() -> PathBuf {
    std::env::var_os("LIBEPHEMERIS_TEST_LEB2")
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            PathBuf::from(std::env::var_os("HOME").unwrap())
                .join(".libephemeris/leb/base_core.leb2")
        })
}

fn sealed_runtime() -> Runtime {
    let runtime = Runtime::from_context(EphemerisContext::new().with_mode(ProviderMode::SealedLeb));
    runtime.set_leb_file(Some(leb_path()));
    runtime.set_iers_delta_t_enabled(Some(false));
    runtime
}

fn refusal(jd: f64) -> Error {
    Error::NonFiniteArgument { value: jd }
}

const ECLIPSE: f64 = 2_460_400.0;
const DELTA_T_DAYS: f64 = 69.0 / 86_400.0;

#[test]
fn public_local_serving_reports_every_global_contact() {
    let runtime = sealed_runtime();
    let session = runtime.session().unwrap();
    with_sealed_serving_stack(
        session.context(),
        DeltaTModel::EspenakMeeus,
        false,
        false,
        |stack| {
            let clock = |_| Ok(DELTA_T_DAYS);
            let local = SealedSolarLocalServing::try_new(
                stack.serving,
                &clock,
                FLG_SWIEPH,
                -96.8,
                32.78,
                0.0,
            )?;
            let global = SealedSolarGlobalServing::try_new(stack.serving, &clock, FLG_SWIEPH)?;
            let forward = EclipseSearchDirection::Forward;
            let (kind, times) = sol_eclipse_when_glob_via(&local, ECLIPSE, 0, forward)?;
            assert!(times[..8].iter().all(|time| *time != 0.0), "{times:?}");
            assert_eq!(
                (kind, times.map(f64::to_bits)),
                sol_eclipse_when_glob_via(&global, ECLIPSE, 0, forward)
                    .map(|(kind, times)| (kind, times.map(f64::to_bits)))?
            );
            Ok(())
        },
    )
    .unwrap();
}

#[test]
fn supplied_clock_rotation_and_observer_receive_every_request() {
    let runtime = sealed_runtime();
    let session = runtime.session().unwrap();
    with_sealed_serving_stack(
        session.context(),
        DeltaTModel::EspenakMeeus,
        false,
        false,
        |stack| {
            let clock_calls = Cell::new(0);
            let clock = |jd| {
                if jd == ECLIPSE {
                    clock_calls.set(clock_calls.get() + 1);
                    if clock_calls.get() == 1 {
                        return Err(refusal(jd));
                    }
                }
                Ok(DELTA_T_DAYS)
            };
            let global = SealedSolarGlobalServing::try_new(stack.serving, &clock, FLG_SWIEPH)?;
            assert!(global.shadow_limits_er(ECLIPSE).is_err());
            assert_eq!(clock_calls.get(), 1);

            let epoch = 2_451_545.0;
            let flags = FLG_SWIEPH | FLG_SPEED | FLG_J2000 | FLG_TRUEPOS;
            let central_calls = Cell::new(0);
            let rotation = |tt: f64, ut| {
                if tt == epoch {
                    central_calls.set(central_calls.get() + 1);
                    if central_calls.get() == 2 {
                        return Err(refusal(tt));
                    }
                }
                erfa::c2t06a(tt, ut, 0.0, 0.0)
            };
            let place = serving_compute_tt_topocentric_direct(
                stack.serving,
                epoch,
                epoch,
                MERCURY,
                flags | FLG_TOPOCTR,
                (12.0, 41.0, 0.0),
                &rotation,
                false,
                SiteEllipsoid::Wgs84,
                None,
            );
            assert!(place.is_err());
            assert_eq!(central_calls.get(), 2);

            // An observer can refuse any of the samples behind a rate.
            let mut refused_event = 0;
            loop {
                let events = AtomicUsize::new(0);
                let (place, _) = trace::capture_events_with_fallible_sink(
                    || serving_compute_tt_direct(stack.serving, epoch, MERCURY, flags, None),
                    Arc::new(move |_, _| {
                        if events.fetch_add(1, Ordering::Relaxed) == refused_event {
                            Err(refusal(epoch))
                        } else {
                            Ok(())
                        }
                    }),
                );
                if place.is_ok() {
                    break;
                }
                refused_event += 1;
            }
            assert!(refused_event > 2, "{refused_event}");

            // A place retained before a trace session still reports its source.
            let steady = |_| Ok(DELTA_T_DAYS);
            let global = SealedSolarGlobalServing::try_new(stack.serving, &steady, FLG_SWIEPH)?;
            global.sun_moon_state(ECLIPSE)?;
            let token = trace::start_session();
            global.sun_moon_state(ECLIPSE)?;
            let sources = trace::get_trace_results();
            token.reset();
            assert!(sources.contains_key(&SUN) && sources.contains_key(&MOON));
            Ok(())
        },
    )
    .unwrap();
}

#[test]
fn supplied_nutation_keeps_the_rate_samples_of_a_position() {
    let bytes = std::fs::read(leb_path()).unwrap();
    let index = FileIndex::decode(&bytes).unwrap();
    let provider = SingleLeb::new(&index, &bytes);
    let only_central = |jd: f64| {
        if jd == ECLIPSE {
            index.eval_nutation(&bytes, jd)
        } else {
            Err(refusal(jd))
        }
    };
    let serving = SealedServing::new(&provider, &only_central);
    let local =
        SealedSolarLocalServing::try_new(&serving, &|_| Ok(0.0), FLG_SWIEPH, -96.8, 32.78, 0.0)
            .unwrap();
    assert!(sol_eclipse_magnitude_at_loc_sealed(&local, ECLIPSE).is_err());
}

/// Uniform motion with a full Moon at [`FULL_MOON`]; the node read refuses.
struct RefusingNode;
const FULL_MOON: f64 = 2_451_545.0;
impl LunarGlobalEphemeris for RefusingNode {
    fn sun_moon_state(&self, jd: f64) -> Result<SunMoonState, Error> {
        let days = jd - FULL_MOON;
        SunMoonState::try_new(
            days.rem_euclid(360.0),
            0.0,
            1.0,
            1.0,
            (180.0 + 13.0 * days).rem_euclid(360.0),
            0.0,
            0.0026,
            13.0,
        )
    }
    fn mean_node_lon_deg(&self, jd: f64) -> Result<f64, Error> {
        Err(refusal(jd))
    }
    fn geocentric_xyz_au(&self, _: f64) -> Result<MoonSunXyzAu, Error> {
        unreachable!("the node read refuses first")
    }
    fn lun_shadow(&self, _: f64) -> Result<(i32, LunarShadowDcore), Error> {
        unreachable!("the node read refuses first")
    }
}

#[test]
fn generic_ephemeris_receives_the_previous_full_moon_probe() {
    match lun_eclipse_when_via(&RefusingNode, FULL_MOON + 1.0, 0, false) {
        Err(Error::NonFiniteArgument { value }) => {
            assert!((value - FULL_MOON).abs() < 1e-3, "{value}")
        }
        outcome => panic!("{outcome:?}"),
    }
}

#[test]
fn heliacal_details_follow_a_distant_clock() {
    let runtime = sealed_runtime();
    // Words of the search that evaluates every detail altitude.
    let expected = [
        2_451_757.692_587_36,
        2_451_757.698_761_219,
        2_451_757.706_209_492,
    ];
    runtime.set_delta_t_userdef(Some(15.0));
    let times = runtime
        .session()
        .unwrap()
        .native_heliacal_ut(
            2_451_545.0,
            [12.5, 41.9, 30.0],
            [1013.25, 15.0, 40.0, 0.0],
            &[],
            "Sirius",
            1,
            FLG_SWIEPH,
        )
        .unwrap();
    for (time, expected) in times.iter().zip(expected) {
        assert!((time - expected).abs() < 1e-7, "{times:?}");
    }
}

#[test]
fn zero_retention_ceiling_is_never_exceeded_by_the_image_budget() {
    let limits = IndexedLimits {
        cache_bytes: 0,
        ..Default::default()
    };
    let file = LebFile::open_indexed(&leb_path(), limits).unwrap();
    file.set_chunk_cache_byte_budget(384 * 1024).unwrap();
    for _ in 0..3 {
        file.eval_body_any(MERCURY, 2_451_545.0).unwrap();
    }
    let (hits, misses, entries) = file.chunk_cache_stats().unwrap();
    assert_eq!((hits, entries), (0, 0));
    assert!(misses >= 3);
}

/// Rows of 6,144 words: two bodies, one frame each, read inside each other.
#[test]
fn wide_rows_stay_within_an_explicit_working_budget() {
    let limits = IndexedLimits {
        cache_bytes: 384 * 1024,
        frame_bytes: 384 * 1024,
        working_bytes: 2_491_393,
        compressed_bytes: 1024,
        window_log_max: 19,
        ..Default::default()
    };
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/wide_rows.leb2");
    let file = LebFile::open_indexed(&path, limits).unwrap();
    let index = CompositeIndex::from_files([&file]).unwrap();
    for (target, observer) in [(2, 4), (4, 2), (2, 4)] {
        let relative = index.eval_relative_icrs(target, observer, 0.5).unwrap();
        assert_eq!(relative, Some(([0.0; 3], [0.0; 3])));
    }
}

/// One 9 MiB frame per body, above the default positional limit of 8 MiB.
#[test]
fn frames_above_the_positional_limits_are_reported_before_a_read() {
    let indexed = |path: &Path| LebFile::open_indexed(path, IndexedLimits::default()).unwrap();
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    let large = fixtures.join("large_frames.leb2");
    assert!(!indexed(&large).frames_fit_limits().unwrap());
    assert!(indexed(&large).eval_body_any(MERCURY, 1.25).is_err());
    let owned = LebFile::open(&large).unwrap();
    assert!(owned.frames_fit_limits().unwrap());
    owned.eval_body_any(MERCURY, 1.25).unwrap();
    for path in [fixtures.join("wide_rows.leb2"), leb_path()] {
        assert!(indexed(&path).frames_fit_limits().unwrap());
    }
}
