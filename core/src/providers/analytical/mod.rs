//! DE441-H1: finite trigonometric series for local planetary positions.
//!
//! The integration is not repeated at runtime. The basis is evaluated in TDB
//! with analytic first and second derivatives; the geometric adapter converts
//! these to TT before the existing apparent-place and frame kernels run.

use crate::constants::{EARTH, MARS, MERCURY, MOON, PLUTO, SUN, VENUS};
use crate::errors::{Error, Result};
use crate::leb::{COORD_ICRS_BARY, COORD_ICRS_BARY_SYSTEM, CartesianState};
use crate::positions::{EntrySnapshot, StateProvider};
use crate::types::TwoPartEpoch;
use std::cell::RefCell;
use std::f64::consts::TAU;

/// First public JD TT, matching the extended core.
pub(crate) const START: f64 = -3_100_015.5;
/// Last public JD TT, inclusive.
pub(crate) const END: f64 = 8_000_016.5;
/// Private support for light-time and derivative samples, in TT days.
const SAMPLE_MARGIN: f64 = 1.0;
/// Distinguish the harmonic trajectory from legacy analytical point models.
pub(crate) const SOURCE: &str = "DE441-H1";
/// One full-period series followed by twelve pairs of end windows.
const LEVELS: usize = 13;
/// Fraction of the Earth–Moon system mass contributed by the Moon.
const LUNAR_FRACTION: f64 = 1.0 / (1.0 + 81.300_568_221_497_22);

/// Cartesian ICRS state in AU; derivatives use TDB days until clock conversion.
#[derive(Clone, Copy, Default)]
struct Motion {
    position: [f64; 3],
    velocity: [f64; 3],
    acceleration: [f64; 3],
}

impl Motion {
    /// Compose an origin and a relative trajectory with the same clock.
    fn add_scaled(mut self, other: Self, weight: f64) -> Self {
        for axis in 0..3 {
            self.position[axis] += weight * other.position[axis];
            self.velocity[axis] += weight * other.velocity[axis];
            self.acceleration[axis] += weight * other.acceleration[axis];
        }
        self
    }
}

/// Select an immutable series via the little-endian byte offsets before the payload.
fn layer(data: &[u8], index: usize) -> &[u8] {
    let header = (2 * LEVELS + 2) * 4;
    let offset =
        |i: usize| header + u32::from_le_bytes(data[i * 4..][..4].try_into().unwrap()) as usize;
    &data[offset(index)..offset(index + 1)]
}

/// Evaluate the last eight-day Chebyshev fit, retaining both derivatives.
/// The half-width is four days. Only internal light-time and rate samples
/// may use a short continuation beyond the public interval.
fn endpoint(bytes: &[u8], x: f64) -> Motion {
    let mut result = Motion::default();
    let mut previous = (1., 0., 0.);
    let mut current = (x, 0.25, 0.);
    for row in bytes.chunks_exact(24) {
        for (i, word) in row.chunks_exact(8).enumerate() {
            let c = f64::from_le_bytes(word.try_into().unwrap());
            result.position[i] += c * previous.0;
            result.velocity[i] += c * previous.1;
            result.acceleration[i] += c * previous.2;
        }
        let next = (
            2. * x * current.0 - previous.0,
            2. * x * current.1 + 0.5 * current.0 - previous.1,
            2. * x * current.2 + current.1 - previous.2,
        );
        previous = current;
        current = next;
    }
    result
}

/// Blend the position functions, not the three state components independently.
/// The quintic and its first two derivatives join exactly at both boundaries.
fn blend(inner: Motion, outer: Motion, x: f64, dx: f64) -> Motion {
    let weight = x.powi(3) * (10. + x * (6. * x - 15.));
    let first = 30. * x.powi(2) * (1. - x).powi(2) * dx;
    let second = 60. * x * (1. - x) * (1. - 2. * x) * dx * dx;
    let diff = outer.add_scaled(inner, -1.);
    let mut result = inner.add_scaled(diff, weight);
    for i in 0..3 {
        result.velocity[i] += first * diff.position[i];
        result.acceleration[i] += second * diff.position[i] + 2. * first * diff.velocity[i];
    }
    result
}

/// Stream a fixed-width run directly from read-only pages. Adjacent harmonics
/// share a rotation; restart periodically to limit propagation of roundoff.
fn accumulate<const WIDTH: usize>(
    state: &mut Motion,
    records: &[u8],
    phase: f64,
    ds: f64,
    dc: f64,
) {
    let mut previous = u32::MAX;
    let (mut sin, mut cos) = (0.0, 0.0);
    for row in records.chunks_exact(4 + WIDTH * 6) {
        let header = u32::from_le_bytes(row[..4].try_into().unwrap());
        let bin = header & 0x00ff_ffff;
        let k = f64::from(bin);
        if bin % 64 != 0 && previous == bin - 1 {
            (sin, cos) = (sin * dc + cos * ds, cos * dc - sin * ds);
        } else {
            (sin, cos) = (phase * k).sin_cos();
        }
        previous = bin;
        let scale = f64::from_bits((u64::from(header >> 24) + 1023 - 128) << 52);
        let word = |i: usize| {
            let bytes = &row[4 + i * WIDTH..];
            // WIDTH is constant for the entire loop; no per-term tag branch.
            if WIDTH == 2 {
                scale * f64::from(i16::from_le_bytes(bytes[..2].try_into().unwrap()))
            } else {
                scale * f64::from(i32::from_le_bytes(bytes[..4].try_into().unwrap()))
            }
        };
        for axis in 0..3 {
            let c = word(axis);
            let s = word(3 + axis);
            let offset = c * cos + s * sin;
            state.position[axis] += offset;
            state.velocity[axis] += k * (s * cos - c * sin);
            state.acceleration[axis] -= k * k * offset;
        }
    }
}

/// Recover the position function and both derivatives from one tapered fit.
fn fourier(records: &[u8], phase: f64, omega: f64) -> Motion {
    let wide_bytes = u32::from_le_bytes(records[..4].try_into().unwrap()) as usize;
    let (wide, narrow) = records[4..].split_at(wide_bytes);
    let (ds, dc) = phase.sin_cos();
    let mut state = Motion::default();
    accumulate::<4>(&mut state, wide, phase, ds, dc);
    accumulate::<2>(&mut state, narrow, phase, ds, dc);
    // Undo the product w * r before changing the derivative clock. Using
    // r'' = ((wr)'' - 2w'r' - w''r) / w avoids numerical differentiation.
    let u = (1. + dc) * 0.5;
    let w = u.powi(3);
    let dw = -1.5 * u * u * ds;
    let ddw = 1.5 * u * (ds * ds - u * dc);
    for axis in 0..3 {
        let r = state.position[axis] / w;
        let dr = (state.velocity[axis] - dw * r) / w;
        let ddr = (state.acceleration[axis] - 2.0 * dw * dr - ddw * r) / w;
        state.position[axis] = r;
        state.velocity[axis] = dr * omega;
        state.acceleration[axis] = ddr * omega * omega;
    }
    state
}

/// Evaluate at most two series. Every nested interval shares the nearest
/// endpoint, so only level zero can cross the midpoint of the full domain.
fn evaluate(data: &[u8], tt: TwoPartEpoch) -> Result<Motion> {
    let tdb = crate::time::tt_to_tdb_two_part(tt)?;
    let right = tdb.hi > (START + END) * 0.5;
    let direction = if right { -1. } else { 1. };
    let edge = if right { END } else { START };
    let distance = ((tdb.hi - edge) + tdb.lo) * direction;
    let at = |level: usize| {
        let index = (2 * level).saturating_sub(usize::from(!right));
        let bytes = layer(data, index);
        if level == LEVELS {
            return endpoint(bytes, direction * (distance / 4. - 1.));
        }
        let period = (END - START) / 3_usize.pow(level as u32) as f64;
        let phase = direction * TAU * (distance / period - 0.5);
        fourier(bytes, phase, TAU / period)
    };
    let mut level = 0;
    let mut period = END - START;
    while level < LEVELS && distance < 0.22 * period {
        level += 1;
        period /= 3.;
    }
    let mut state = at(level);
    if level < LEVELS && distance < 0.25 * period {
        let width = 0.03 * period;
        let x = (distance - 0.22 * period) / width;
        state = blend(at(level + 1), state, x, direction / width);
    }
    let rate = crate::time::source_tdb_rate(tt.hi, tt.lo);
    let curvature = crate::time::tdb_acceleration(tt);
    for axis in 0..3 {
        state.acceleration[axis] =
            state.acceleration[axis] * rate * rate + state.velocity[axis] * curvature;
        state.velocity[axis] *= rate;
    }
    Ok(state)
}

/// Small per-thread cache of *uncomposed* harmonics. The immutable series
/// depend solely on channel and exact epoch, never site, flags or session.
/// Threads which never leave the stored coverage allocate nothing.
struct Samples {
    slots: Vec<(TwoPartEpoch, Motion)>,
    /// Circular replacement index; no growing date map.
    next: usize,
}

thread_local! {
    static CACHE: RefCell<[Samples; 11]> =
        const { RefCell::new([const { Samples { slots: Vec::new(), next: 0 } }; 11]) };
}

/// Samples retained for one channel, independently of the number of dates,
/// sessions or charts. One chart reads the shared Sun and Earth channels at
/// reception and at the retarded epochs of several bodies; a planet needs
/// reception, two light-time updates and one recent supporting sample.
const fn retained_samples(index: usize) -> usize {
    match index {
        0 | 3 | 10 => 8,
        _ => 4,
    }
}

/// Reuse common solar, barycentric and lunar states in multi-body requests.
fn channel(index: usize, tt: TwoPartEpoch) -> Result<Motion> {
    CACHE.with(|cache| {
        let samples = &mut cache.borrow_mut()[index];
        if let Some((_, motion)) = samples.slots.iter().find(|(key, _)| *key == tt) {
            return Ok(*motion);
        }
        let motion = evaluate(libephemeris_harmonics::CHANNELS[index], tt)?;
        let limit = retained_samples(index);
        if samples.slots.len() < limit {
            samples.slots.reserve_exact(limit - samples.slots.len());
            samples.slots.push((tt, motion));
        } else {
            samples.slots[samples.next] = (tt, motion);
        }
        samples.next = (samples.next + 1) % limit;
        Ok(motion)
    })
}

/// Enforce the calendar domain independently of the padded fit interval.
pub(crate) fn check_epoch(body: i32, tt: f64, margin: f64) -> Result<()> {
    if !tt.is_finite() {
        return Err(Error::NonFiniteArgument { value: tt });
    }
    if !(START - margin..=END + margin).contains(&tt) {
        return Err(Error::EphemerisRange {
            requested_jd: tt,
            start_jd: START,
            end_jd: END,
            body: Some(body),
        });
    }
    Ok(())
}

/// Combine heliocentric and geocentric channels only at the requested TT.
fn motion(body: i32, tt: TwoPartEpoch) -> Result<Motion> {
    check_epoch(body, tt.value(), SAMPLE_MARGIN)?;
    let sun = channel(0, tt)?;
    match body {
        SUN => Ok(sun),
        EARTH | MOON => {
            let emb = sun.add_scaled(channel(3, tt)?, 1.0);
            let weight = if body == EARTH {
                -LUNAR_FRACTION
            } else {
                1.0 - LUNAR_FRACTION
            };
            Ok(emb.add_scaled(channel(10, tt)?, weight))
        }
        MERCURY | VENUS => Ok(sun.add_scaled(channel((body - 1) as usize, tt)?, 1.0)),
        MARS..=PLUTO => Ok(sun.add_scaled(channel(body as usize, tt)?, 1.0)),
        body_id => Err(Error::UnknownBody { body_id }),
    }
}

/// Stateless adapter onto the shared light-time, site and frame pipeline.
pub(crate) struct Harmonics;

impl StateProvider for Harmonics {
    fn provider_name(&self) -> &'static str {
        SOURCE
    }

    fn has_body(&self, body: i32) -> bool {
        matches!(body, SUN..=PLUTO | EARTH)
    }

    fn body_coverage(&self, body: i32) -> Option<(f64, f64)> {
        self.has_body(body).then_some((START, END))
    }

    /// Retarded samples may use the fit padding, unlike observing epochs.
    fn emission_coverage(&self, body: i32) -> Option<(f64, f64)> {
        self.has_body(body)
            .then_some((START - SAMPLE_MARGIN, END + SAMPLE_MARGIN))
    }

    fn serving_coord_type(&self, body: i32) -> Option<u32> {
        match body {
            MARS..=PLUTO => Some(COORD_ICRS_BARY_SYSTEM),
            SUN | MOON | MERCURY | VENUS | EARTH => Some(COORD_ICRS_BARY),
            _ => None,
        }
    }

    fn serving_entry_snapshot(&self, body_id: i32) -> Result<EntrySnapshot> {
        let coord_type = self
            .serving_coord_type(body_id)
            .ok_or(Error::UnknownBody { body_id })?;
        Ok(EntrySnapshot { coord_type })
    }

    fn has_analytic_kinematics(&self) -> bool {
        true
    }

    fn geometric_acceleration_tt(&self, body: i32, tt: f64) -> Result<Option<[f64; 3]>> {
        Ok(Some(motion(body, TwoPartEpoch::split(tt)?)?.acceleration))
    }

    fn eval_raw_inline_two_part(
        &self,
        body: i32,
        tt: TwoPartEpoch,
    ) -> Result<Option<CartesianState>> {
        let state = motion(body, tt)?;
        Ok(Some((state.position, state.velocity)))
    }

    fn eval_raw_inline(&self, body: i32, tt: f64) -> Result<Option<CartesianState>> {
        self.eval_raw_inline_two_part(body, TwoPartEpoch::split(tt)?)
    }

    fn eval_raw_two_part(&self, body: i32, tt: TwoPartEpoch) -> Result<(Vec<f64>, Vec<f64>)> {
        let state = motion(body, tt)?;
        Ok((state.position.to_vec(), state.velocity.to_vec()))
    }

    fn eval_raw(&self, body: i32, tt: f64) -> Result<(Vec<f64>, Vec<f64>)> {
        self.eval_raw_two_part(body, TwoPartEpoch::split(tt)?)
    }
}
