//! Searches may omit work only when every omitted dependency is native.
//!
//! A clock, rotation, provider or trace observer supplied by the caller can
//! refuse or count any request, so each one must receive all of them.
use libephemeris_core::{
    config::Runtime,
    constants::*,
    context::{EphemerisContext, ProviderMode, Tier},
    erfa,
    errors::Error,
    events::{self, *},
    iers::{IersAcquisitionRequest, ResolvedIersAcquisition},
    leb::{
        CompositeIndex, FileIndex, IndexedLimits, LebFile, LebReadPolicy, SECTION_NUTATION,
        decode_chunk_index,
    },
    positions::{context_serving::with_sealed_serving_stack, *},
    stars::SealedStarServing,
    time::DeltaTModel,
    trace,
    types::TwoPartEpoch,
};
use std::cell::Cell;
use std::path::{Path, PathBuf};
use std::sync::{
    Arc,
    atomic::{AtomicUsize, Ordering},
};

fn leb_path() -> PathBuf {
    if let Some(file) = std::env::var_os("LIBEPHEMERIS_TEST_LEB2") {
        return file.into();
    }
    let root = std::env::var_os("LIBEPHEMERIS_TEST_DATA_DIR").map_or_else(
        || PathBuf::from(std::env::var_os("HOME").unwrap()).join(".libephemeris"),
        PathBuf::from,
    );
    root.join("leb/base_core.leb2")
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

/// Little-endian LEB1 image, or LEB2 v1 when `frame` holds the compressed body,
/// of zero coefficients for Mercury in two one-day segments.
fn mercury_image(degree: u32, frame: Option<&[u8]>) -> Vec<u8> {
    let decoded = 2 * u64::from(degree + 1) * 3 * 8;
    let (magic, entry_bytes) = match frame {
        Some(_) => (b"LEB2", 68_u64),
        None => (b"LEB1", 52),
    };
    let blocks = 64 + 24 + entry_bytes;
    let mut image = magic.to_vec();
    let words = |values: &[u32]| {
        values
            .iter()
            .flat_map(|v| v.to_le_bytes())
            .collect::<Vec<_>>()
    };
    let days = |values: &[f64]| {
        values
            .iter()
            .flat_map(|v| v.to_le_bytes())
            .collect::<Vec<_>>()
    };
    let sizes = |values: &[u64]| {
        values
            .iter()
            .flat_map(|v| v.to_le_bytes())
            .collect::<Vec<_>>()
    };
    let sections = if frame.is_some() { 2_u64 } else { 1 };
    let blocks = blocks + (sections - 1) * 24;
    image.extend(words(&[1, sections as u32, 1]));
    image.extend(days(&[0.0, 2.0, 0.0]));
    image.extend(words(&[u32::from(frame.is_some())]));
    image.resize(64, 0);
    image.extend(words(&[0, 0]));
    image.extend(sizes(&[64 + sections * 24, entry_bytes]));
    if let Some(frame) = frame {
        image.extend(words(&[6, 0]));
        image.extend(sizes(&[blocks, frame.len() as u64]));
    }
    image.extend(words(&[MERCURY as u32, 0, 2]));
    image.extend(days(&[0.0, 2.0, 1.0]));
    image.extend(words(&[degree, 3]));
    match frame {
        Some(frame) => {
            image.extend(sizes(&[blocks, frame.len() as u64, decoded]));
            image.extend(frame);
        }
        None => {
            image.extend(sizes(&[blocks]));
            image.resize(image.len() + decoded as usize, 0);
        }
    }
    image
}

/// One zstd frame of `decoded` zero bytes that advertises a window of
/// `1 << window_log` bytes, with or without its content size.
fn zero_frame(decoded: u32, window_log: u8, declares_size: bool) -> Vec<u8> {
    let mut frame = vec![0x28, 0xb5, 0x2f, 0xfd];
    frame.push(if declares_size { 0x80 } else { 0 });
    frame.push((window_log - 10) << 3);
    if declares_size {
        frame.extend(decoded.to_le_bytes());
    }
    let last_run_block = 1 | 1 << 1 | decoded << 3;
    frame.extend(&last_run_block.to_le_bytes()[..3]);
    frame.push(0);
    frame
}

/// The complete frame of [`mercury_image`] of degree 15, then an empty frame.
fn with_empty_frame(window_log: u8) -> Vec<u8> {
    let mut frames = zero_frame(2 * 16 * 3 * 8, 10, true);
    frames.extend(zero_frame(0, window_log, false));
    frames
}

/// `image` with a nutation table of zeros over the same two days.
fn with_nutation(mut image: Vec<u8>) -> Vec<u8> {
    const SECTION_BYTES: u64 = 24;
    const DIRECTORY_END: usize = 64 + 2 * SECTION_BYTES as usize;
    image[8..12].copy_from_slice(&3_u32.to_le_bytes());
    // Both section offsets and the frame offset follow the larger directory.
    for at in [72, 96, 156] {
        let offset = u64::from_le_bytes(image[at..at + 8].try_into().unwrap());
        image[at..at + 8].copy_from_slice(&(offset + SECTION_BYTES).to_le_bytes());
    }
    let table = image.len() as u64 + SECTION_BYTES;
    let section = [u64::from(SECTION_NUTATION), table, 72].map(u64::to_le_bytes);
    image.splice(DIRECTORY_END..DIRECTORY_END, section.concat());
    image.extend([0.0_f64, 2.0, 1.0].map(f64::to_le_bytes).concat());
    image.extend([0_u32, 2, 2, 0].map(u32::to_le_bytes).concat());
    image.resize(image.len() + 32, 0);
    image
}

#[test]
fn a_nutation_header_above_the_limits_is_reported() {
    let path = std::env::temp_dir().join(format!("leb-nutation-{}", std::process::id()));
    let frame = zero_frame(2 * 16 * 3 * 8, 10, true);
    std::fs::write(&path, with_nutation(mercury_image(15, Some(&frame)))).unwrap();
    for (compressed_bytes, fits) in [(39, false), (40, true)] {
        let limits = IndexedLimits {
            compressed_bytes,
            ..Default::default()
        };
        let file = LebFile::open_indexed(&path, limits).unwrap();
        assert_eq!(file.frames_fit_limits().unwrap(), fits);
        file.eval_body_any(MERCURY, 1.25).unwrap();
        assert_eq!(file.eval_nutation(1.25).is_ok(), fits);
    }
    std::fs::remove_file(path).unwrap();
}

/// The coefficients cancel in the split evaluation and overflow in the scalar one.
#[test]
fn extreme_coefficients_report_the_scalar_overflow() {
    const FIRST_COEFFICIENT: usize = 64 + 24 + 52;
    let mut image = mercury_image(4, None);
    for axis in 0..3 {
        for (order, value) in [(0, -f64::MAX / 4.0), (4, f64::MAX / 4.0)] {
            let at = FIRST_COEFFICIENT + (axis * 5 + order) * 8;
            image[at..at + 8].copy_from_slice(&value.to_le_bytes());
        }
    }
    let path = std::env::temp_dir().join(format!("leb-extreme-{}", std::process::id()));
    std::fs::write(&path, image).unwrap();
    let epoch = TwoPartEpoch::split(0.5).unwrap();
    for file in [
        LebFile::open(&path).unwrap(),
        LebFile::open_indexed(&path, IndexedLimits::default()).unwrap(),
    ] {
        let provider = CompositeIndex::from_files([&file]).unwrap();
        let state = provider.geometric_state_word_parts_two_part(MERCURY, epoch);
        assert!(
            matches!(state, Err(Error::NonFiniteArgument { value }) if value.is_infinite()),
            "{state:?}"
        );
    }
    std::fs::remove_file(path).unwrap();
}

#[test]
fn an_accepted_image_serves_every_positional_read() {
    let directory = std::env::temp_dir().join(format!("leb-limits-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let limits = IndexedLimits::default();
    let small = IndexedLimits {
        frame_bytes: 700,
        ..limits
    };
    let decoded = 2 * 16 * 3 * 8;
    let cases = [
        // Name, image, limits, fits, and whether each read then succeeds.
        ("row", mercury_image(15, None), limits, true, true),
        (
            "wide-row",
            mercury_image(400_000, None),
            limits,
            false,
            false,
        ),
        (
            "small-frame",
            mercury_image(15, Some(&zero_frame(decoded, 10, true))),
            small,
            false,
            false,
        ),
        (
            "frame",
            mercury_image(15, Some(&zero_frame(decoded, 23, true))),
            limits,
            true,
            true,
        ),
        (
            "window",
            mercury_image(15, Some(&zero_frame(decoded, 24, true))),
            limits,
            false,
            false,
        ),
        (
            "unsized",
            mercury_image(15, Some(&zero_frame(decoded, 23, false))),
            limits,
            false,
            true,
        ),
        // Later frames add no output, but each one has its own window.
        (
            "wide-second-frame",
            mercury_image(15, Some(&with_empty_frame(24))),
            limits,
            false,
            false,
        ),
        (
            "narrow-second-frame",
            mercury_image(15, Some(&with_empty_frame(10))),
            limits,
            false,
            true,
        ),
    ];
    for (name, image, limits, fits, served) in cases {
        let path = directory.join(name);
        std::fs::write(&path, image).unwrap();
        let indexed = LebFile::open_indexed(&path, limits).unwrap();
        assert_eq!(indexed.frames_fit_limits().unwrap(), fits, "{name}");
        assert_eq!(
            indexed.eval_body_any(MERCURY, 1.25).is_ok(),
            served,
            "{name}"
        );
        let owned = LebFile::open(&path).unwrap();
        assert!(owned.frames_fit_limits().unwrap(), "{name}");
        assert_eq!(
            owned.eval_body_any(MERCURY, 1.25).unwrap(),
            (vec![0.0; 3], vec![0.0; 3])
        );
    }
    std::fs::remove_dir_all(directory).unwrap();
}

#[test]
fn accepted_directories_fit_together() {
    let bodies = FileIndex::read_from_file(&mut std::fs::File::open(leb_path()).unwrap()).unwrap();
    let mut accepted = 0;
    for metadata_bytes in (4_000..60_000).step_by(1_000) {
        let limits = IndexedLimits {
            metadata_bytes,
            ..IndexedLimits::default()
        };
        let Ok(image) = LebFile::open_indexed(&leb_path(), limits) else {
            continue;
        };
        if !image.frames_fit_limits().unwrap() {
            continue;
        }
        accepted += 1;
        for body in bodies.bodies() {
            image.eval_body_any(body.body_id(), 2_451_545.0).unwrap();
        }
    }
    assert!((1..56).contains(&accepted), "{accepted}");
}

/// Real stored states, with a relative velocity that the caller supplies.
struct SuppliedVelocity<'a> {
    stored: SingleLeb<'a>,
    refuses: bool,
    requests: Cell<u32>,
}

impl StateProvider for SuppliedVelocity<'_> {
    fn provider_name(&self) -> &'static str {
        "stored states with a supplied relative velocity"
    }
    fn has_body(&self, body: i32) -> bool {
        self.stored.has_body(body)
    }
    fn body_coverage(&self, body: i32) -> Option<(f64, f64)> {
        self.stored.body_coverage(body)
    }
    fn serving_coord_type(&self, body: i32) -> Option<u32> {
        self.stored.serving_coord_type(body)
    }
    fn eval_raw(&self, body: i32, jd: f64) -> Result<(Vec<f64>, Vec<f64>), Error> {
        self.stored.eval_raw(body, jd)
    }
    fn eval_raw_two_part(
        &self,
        body: i32,
        epoch: TwoPartEpoch,
    ) -> Result<(Vec<f64>, Vec<f64>), Error> {
        self.stored.eval_raw_two_part(body, epoch)
    }
    fn serving_entry_snapshot(&self, body: i32) -> Result<EntrySnapshot, Error> {
        self.stored.serving_entry_snapshot(body)
    }
    fn has_analytic_kinematics(&self) -> bool {
        self.stored.has_analytic_kinematics()
    }
    fn geometric_acceleration_tt(&self, body: i32, jd: f64) -> Result<Option<[f64; 3]>, Error> {
        self.stored.geometric_acceleration_tt(body, jd)
    }
    fn geometric_state_word_parts_two_part(
        &self,
        body: i32,
        epoch: TwoPartEpoch,
    ) -> Result<([[f64; 2]; 3], [[f64; 2]; 3]), Error> {
        self.stored.geometric_state_word_parts_two_part(body, epoch)
    }
    fn eval_relative_velocity_two_part(
        &self,
        _target: i32,
        _target_epoch: TwoPartEpoch,
        _center: i32,
        _center_epoch: TwoPartEpoch,
    ) -> Result<Option<[f64; 3]>, Error> {
        self.requests.set(self.requests.get() + 1);
        if self.refuses {
            Err(Error::MathDomain { value: 61.0 })
        } else {
            Ok(None)
        }
    }
}

#[test]
fn a_supplied_relative_velocity_is_requested_and_can_refuse() {
    let file = LebFile::open(&leb_path()).unwrap();
    for refuses in [false, true] {
        let provider = SuppliedVelocity {
            stored: SingleLeb::from_file(&file).unwrap(),
            refuses,
            requests: Cell::new(0),
        };
        let serving = SealedServing::new(&provider, &erfa::nut06a);
        for (flags, requests) in [
            (FLG_SWIEPH, 0),
            (FLG_SWIEPH | FLG_SPEED, 1),
            (FLG_SWIEPH | FLG_SPEED | FLG_J2000, 1),
            // Seen from the Sun or the barycenter no light deflection applies.
            (FLG_SWIEPH | FLG_BARYCTR, 0),
        ] {
            provider.requests.set(0);
            let served = serving_compute_tt(&serving, 2_451_545.0, MERCURY, flags);
            assert_eq!(provider.requests.get(), requests, "{flags}");
            assert_eq!(served.is_err(), refuses && requests > 0, "{flags}");
        }
    }
}

#[test]
fn only_published_files_within_their_limits_serve_every_read() {
    let open = |limits| LebFile::open_indexed(&leb_path(), limits).unwrap();
    let default = IndexedLimits::default();
    #[cfg(feature = "bundled-data")]
    {
        let bundled = libephemeris_core::leb::bundled_base_core().unwrap();
        assert!(bundled.serves_every_read(0));
    }
    // The file is hashed once its callers asked for more work than that.
    let indexed = open(default);
    let enough = indexed.len() / (32 * 1024);
    assert!(!indexed.serves_every_read(enough - 1));
    assert!(indexed.serves_every_read(1));
    assert!(indexed.serves_every_read(0));
    let other = LebFile::from_bytes("base_core.leb2".into(), mercury_image(15, None)).unwrap();
    assert!(!other.serves_every_read(usize::MAX));
    // The size of the cache cannot refuse a read, every other limit can.
    let limited = |change: fn(&mut IndexedLimits)| {
        let mut limits = default;
        change(&mut limits);
        open(limits).serves_every_read(usize::MAX)
    };
    assert!(limited(|limits| limits.cache_bytes = 0));
    assert!(limited(|limits| limits.compressed_bytes *= 2));
    assert!(!limited(|limits| limits.metadata_bytes -= 1));
    assert!(!limited(|limits| limits.working_bytes -= 1));
    assert!(!limited(|limits| limits.compressed_bytes = 64_900));
    assert!(!limited(|limits| limits.frame_bytes -= 1));
    assert!(!limited(|limits| limits.window_log_max -= 1));
}

/// This search needs a frame that the limit refuses. Leaving out its reads would
/// report the end of the data instead.
#[test]
fn an_eclipse_search_reports_a_frame_above_the_limits() {
    let limited = |limits| {
        let mut context = EphemerisContext::new().with_mode(ProviderMode::SealedLeb);
        context.set_leb_file(Some(leb_path()));
        context
            .set_leb_read_policy(Some(LebReadPolicy::Indexed(limits)))
            .unwrap();
        let session = Runtime::from_context(context).session().unwrap();
        session
            .lun_eclipse_when_loc(2_506_331.5, [12.5, 41.9, 50.0], 0, false)
            .unwrap_err()
    };
    let default = IndexedLimits::default();
    let complete = limited(default);
    assert!(
        matches!(
            complete.primary_error(),
            Error::EclipseSearchExhausted { .. }
        ),
        "{complete:?}"
    );
    let refused = limited(IndexedLimits {
        compressed_bytes: 64_900,
        ..default
    });
    assert!(
        matches!(
            refused.primary_error(),
            Error::ResourceLimit {
                required: 85_694,
                ..
            }
        ),
        "{refused:?}"
    );
}

#[test]
fn observation_covers_tracing_and_sinks() {
    assert!(!trace::records_operations());
    let (observed, _) = trace::capture_events(trace::records_operations);
    assert!(observed && !trace::records_operations());
    trace::start_tracing();
    assert!(trace::records_operations());
}

fn heliacal_rising(runtime: &Runtime, name: &str) -> Result<[f64; 3], Error> {
    let (site, atmosphere) = ([12.5, 41.9, 30.0], [1013.25, 15.0, 40.0, 0.0]);
    let session = runtime.session()?;
    session.native_heliacal_ut(J2000, site, atmosphere, &[], name, 1, 2)
}

const J2000: f64 = 2_451_545.0;

/// The complete sequences for a planet and a star, counted on the original search.
const HELIACAL_OPERATIONS: [(&str, usize); 2] = [("Venus", 54_124), ("Sirius", 27_293)];

#[test]
fn a_recorded_heliacal_search_performs_every_operation() {
    let runtime = sealed_runtime();
    for (name, operations) in HELIACAL_OPERATIONS {
        let plain = heliacal_rising(&runtime, name).unwrap();
        let (recorded, events) = trace::capture_events(|| heliacal_rising(&runtime, name));
        assert_eq!(recorded.unwrap(), plain, "{name}");
        assert_eq!(events.len(), operations, "{name}");
    }
}

#[test]
fn a_recorded_solar_eclipse_search_performs_every_operation() {
    let runtime = sealed_runtime();
    let session = runtime.session().unwrap();
    let global = || session.sol_eclipse_when_glob(J2000, FLG_SWIEPH, 0, true);
    let (recorded, events) = trace::capture_events(global);
    assert_eq!(recorded.unwrap(), global().unwrap());
    assert_eq!(events.len(), 572);
    let local = || session.sol_eclipse_when_loc(J2000, [12.5, 41.9, 30.0], FLG_SWIEPH, true);
    let (recorded, events) = trace::capture_events(local);
    assert_eq!(recorded.unwrap(), local().unwrap());
    assert_eq!(events.len(), 7_006);
}

#[test]
fn a_refused_operation_ends_the_heliacal_search() {
    let runtime = sealed_runtime();
    for (name, _) in HELIACAL_OPERATIONS {
        let calls = AtomicUsize::new(0);
        let sink = move |_: &trace::TraceEvent, _: Option<&Error>| {
            if calls.fetch_add(1, Ordering::Relaxed) < 20_000 {
                Ok(())
            } else {
                Err(refusal(123.0))
            }
        };
        let (outcome, _) = trace::capture_events_with_fallible_sink(
            || heliacal_rising(&runtime, name),
            Arc::new(sink),
        );
        assert!(
            matches!(outcome, Err(Error::NonFiniteArgument { value: 123.0 })),
            "{name}: {outcome:?}"
        );
    }
}

/// The resolver may succeed at any later attempt, so each read asks again.
#[test]
fn a_heliacal_search_repeats_every_attempt_to_acquire_the_clock() {
    static ATTEMPTS: AtomicUsize = AtomicUsize::new(0);
    fn unavailable(_: &IersAcquisitionRequest) -> Result<ResolvedIersAcquisition, Error> {
        ATTEMPTS.fetch_add(1, Ordering::Relaxed);
        Err(Error::ConfigurationMissing {
            missing_config: "test_iers_directory",
            suggestion: "Supply a directory.",
        })
    }
    let mut context = EphemerisContext::new().with_mode(ProviderMode::SealedLeb);
    context.set_leb_file(Some(leb_path()));
    context.set_iers_boundary_resolver(Some(unavailable));
    let runtime = Runtime::from_context(context);
    runtime.set_iers_delta_t_enabled(Some(true));
    for (name, attempts) in [("Venus", 74_279), ("Sirius", 39_702)] {
        ATTEMPTS.store(0, Ordering::Relaxed);
        heliacal_rising(&runtime, name).unwrap();
        assert_eq!(ATTEMPTS.load(Ordering::Relaxed), attempts, "{name}");
    }
}

/// Two images whose stored nutation leaves a gap between them, both ends served.
fn context_with_nutation_gap(gap: [f64; 2]) -> EphemerisContext {
    let image = std::fs::read(leb_path()).unwrap();
    let mut context = EphemerisContext::new()
        .with_mode(ProviderMode::SealedLeb)
        .with_tier(Tier::Medium)
        .with_user_delta_t(Some(0.0));
    // The last day of the first header, then the first day of the second one.
    for (label, offset, day) in [
        ("base_core.leb2", 24, gap[0]),
        ("medium_core.leb2", 16, gap[1]),
    ] {
        let mut bytes = image.clone();
        bytes[offset..offset + 8].copy_from_slice(&day.to_le_bytes());
        context.attach_leb_file(LebFile::from_bytes(label.into(), bytes).unwrap());
    }
    context
}

/// A rate sample in the gap fails although every position outside it is served.
#[test]
fn a_gap_between_two_nutation_tables_is_reported() {
    let clock = |_| Ok(0.0);
    let flags = FLG_SWIEPH | FLG_NOABERR;
    let is_gap = |error: &Error| matches!(error, Error::LebCorrupt { what, .. } if what.contains("nutation"));

    let context = context_with_nutation_gap([2_460_405.0000001, 2_460_405.5]);
    let occultation =
        with_sealed_serving_stack(&context, DeltaTModel::Smh2016, false, false, |stack| {
            let (selection, _) =
                libephemeris_core::houses::sidereal_selection_for_context(&context);
            let provider = stack.serving.provider();
            let stars = SealedStarServing::new(provider, stack.nutation_at, &clock, selection);
            let bound = events::SealedOccultGlobalServing::try_new_planet(
                stack.serving,
                &stars,
                &clock,
                flags,
                MERCURY,
            )?;
            let start = 2_460_405.0;
            events::lun_occult_when_glob_via(
                &bound,
                start,
                Some(MERCURY),
                0,
                false,
                "Mercury",
                false,
                true,
            )
        });
    assert!(is_gap(&occultation.unwrap_err()));

    let mut failures = 0;
    for step in 0..40 {
        let start = 2_460_405.0 + f64::from(step) * 0.026;
        let context = context_with_nutation_gap([start, start + 0.005]);
        let request = events::RiseSetRequest {
            jd_start_ut: 2_460_404.9,
            lon_deg_east: 12.5,
            lat_deg: 41.9,
            height_m: 50.0,
            atpress_mbar: 1013.25,
            attemp_c: 15.0,
            horhgt_deg: 0.0,
            rsmi: 1,
        };
        let rise =
            with_sealed_serving_stack(&context, DeltaTModel::Smh2016, false, false, |stack| {
                let serving =
                    events::SealedTransitServing::try_new(stack.serving, &clock, SUN, flags)?;
                events::rise_set_ut_serving(&serving, &request)
            });
        failures += usize::from(rise.is_err_and(|error| is_gap(&error)));
    }
    // As many as when every position asks for its rates.
    assert_eq!(failures, 25);
}

/// A file without bodies can still be the one whose nutation is read.
#[test]
fn a_short_nutation_table_before_the_core_file_is_reported() {
    const TABLE_END: f64 = 2_460_409.3;
    let core = std::fs::read(leb_path()).unwrap();
    let index = FileIndex::decode(&core).unwrap();
    let table = index.section(SECTION_NUTATION).unwrap().offset() as usize;
    let mut nutation_only = core.clone();
    nutation_only[12..16].copy_from_slice(&0_u32.to_le_bytes());
    nutation_only[table + 8..table + 16].copy_from_slice(&TABLE_END.to_le_bytes());
    let mut context = EphemerisContext::new().with_mode(ProviderMode::SealedLeb);
    for (label, bytes) in [("nutation", nutation_only), ("core", core)] {
        context.attach_leb_file(LebFile::from_bytes(label.into(), bytes).unwrap());
    }
    let runtime = Runtime::from_context(context);
    runtime.set_iers_delta_t_enabled(Some(false));
    let session = runtime.session().unwrap();
    let site = [-96.8, 32.8, 0.0];

    // The Moon of the last contact lies after the end of the table.
    let search = || session.sol_eclipse_when_loc(2_460_400.0, site, FLG_SWIEPH, false);
    let error = search().unwrap_err();
    assert!(
        matches!(error, Error::EclipseSearchExhausted { .. }),
        "{error:?}"
    );
    // A recorded calculation leaves nothing out, so it gives the reference.
    assert_eq!(trace::capture_events(search).0.unwrap_err(), error);
    for days_before_end in [0.0009, 0.004, 0.1] {
        let circumstances =
            || session.sol_eclipse_how(TABLE_END - days_before_end, site, FLG_SWIEPH);
        let (complete, _) = trace::capture_events(circumstances);
        assert_eq!(circumstances().unwrap(), complete.unwrap());
    }
}

/// Retained rows stay in the working budget while the next one is read.
#[test]
fn an_accepted_image_leaves_room_for_the_retained_rows() {
    const ROW_BYTES: usize = 16 * 3 * 8;
    let path = std::env::temp_dir().join(format!("leb-retained-{}", std::process::id()));
    std::fs::write(&path, mercury_image(15, None)).unwrap();
    for (rows_of_work, rows_of_cache, fits) in
        [(2, 1, false), (3, 1, true), (2, 0, true), (4, 2, true)]
    {
        let limits = IndexedLimits {
            working_bytes: rows_of_work * ROW_BYTES,
            cache_bytes: rows_of_cache * ROW_BYTES,
            ..Default::default()
        };
        let file = LebFile::open_indexed(&path, limits).unwrap();
        assert_eq!(file.frames_fit_limits().unwrap(), fits);
        let served = [0.25, 1.25, 0.25, 1.25, 1.25]
            .into_iter()
            .all(|jd| file.eval_body_any(MERCURY, jd).is_ok());
        assert_eq!(served, fits, "{rows_of_work} {rows_of_cache}");
    }
    std::fs::remove_file(path).unwrap();
}

/// A frame above a fixed limit fails the same way with an empty cache.
#[test]
fn a_frame_that_can_never_fit_leaves_the_cache_alone() {
    let largest_frame = |body: i32| {
        let bytes = std::fs::read(leb_path()).unwrap();
        let index = FileIndex::decode(&bytes).unwrap();
        let entry = index.bodies().iter().find(|entry| entry.body_id() == body);
        let (_, chunks) = decode_chunk_index(&bytes, entry.unwrap().data_offset(), body).unwrap();
        chunks
            .iter()
            .map(|chunk| chunk.uncompressed_size())
            .max()
            .unwrap() as usize
    };
    let (small, large) = (largest_frame(SATURN), largest_frame(MOON));
    assert!(small < large);
    let limits = IndexedLimits {
        frame_bytes: small,
        ..Default::default()
    };
    let file = LebFile::open_indexed(&leb_path(), limits).unwrap();
    let day = 2_451_545.0;
    file.eval_body_any(SATURN, day).unwrap();
    let (_, misses, entries) = file.chunk_cache_stats().unwrap();
    assert!(entries > 0);
    let refused = file.eval_body_any(MOON, day).unwrap_err();
    assert!(
        matches!(refused, Error::ResourceLimit { required, limit, .. } if required > limit && limit == small),
        "{refused:?}"
    );
    let (_, after_refusal, retained) = file.chunk_cache_stats().unwrap();
    assert_eq!(retained, entries);
    file.eval_body_any(SATURN, day).unwrap();
    assert_eq!(file.chunk_cache_stats().unwrap().1, after_refusal);
    assert!(after_refusal > misses);
}
