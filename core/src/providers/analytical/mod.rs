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

/// The public interval is strictly interior to the Fourier continuation.
/// Allow a day of support for emission and stencil samples at either edge.
pub(crate) const START: f64 = 625_332.5;
pub(crate) const END: f64 = 2_817_152.5;
pub(crate) const SOURCE: &str = "DE441-H1";
const ORIGIN: f64 = 1_721_425.5;
const OMEGA: f64 = TAU / 4_400_000.0;
const LUNAR_FRACTION: f64 = 1.0 / (1.0 + 81.300_568_221_497_22);

/// Cartesian ICRS position, velocity and acceleration in AU and TT days.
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

/// Calculate the taper and two derivatives with respect to the fundamental
/// phase. For s=sin²(phase/2), dw/ds = -140 s³ (1-s)³.
fn taper(phase: f64) -> (f64, f64, f64) {
    let (sin, cos) = phase.sin_cos();
    let s = 0.5 * (1.0 - cos);
    let value = (1.0 - s).powi(4) * (1.0 + s * (4.0 + s * (10.0 + 20.0 * s)));
    let product = s * (1.0 - s);
    let first = -140.0 * product.powi(3);
    let second = -420.0 * product.powi(2) * cos;
    (
        value,
        first * sin * 0.5,
        second * sin * sin * 0.25 + first * cos * 0.5,
    )
}

/// Evaluate the windowed vector and its phase derivatives in one pass.
/// Adjacent retained harmonics share a rotation; restart periodically to
/// avoid propagating roundoff across long contiguous runs.
fn evaluate(records: &[u8], tt: TwoPartEpoch) -> Result<Motion> {
    let tdb = crate::time::tt_to_tdb_two_part(tt)?;
    let phase = ((tdb.hi - ORIGIN) + tdb.lo) * OMEGA;
    let (ds, dc) = phase.sin_cos();
    let mut previous = u32::MAX;
    let (mut sin, mut cos) = (0.0, 0.0);
    let mut state = Motion::default();
    for row in records.chunks_exact(36) {
        let bin = u32::from_le_bytes(row[..4].try_into().unwrap());
        let k = f64::from(bin);
        if bin % 64 != 0 && previous == bin - 1 {
            (sin, cos) = (sin * dc + cos * ds, cos * dc - sin * ds);
        } else {
            (sin, cos) = (phase * k).sin_cos();
        }
        previous = bin;
        let scale = f64::from_le_bytes(row[4..12].try_into().unwrap());
        let word = |start: usize| {
            scale
                * f64::from(i32::from_le_bytes(
                    row[start..start + 4].try_into().unwrap(),
                ))
        };
        for axis in 0..3 {
            let c = word(12 + axis * 4);
            let s = word(24 + axis * 4);
            let offset = c * cos + s * sin;
            state.position[axis] += offset;
            state.velocity[axis] += k * (s * cos - c * sin);
            state.acceleration[axis] -= k * k * offset;
        }
    }
    // Undo the product w * r before changing the derivative clock. Using
    // r'' = ((wr)'' - 2w'r' - w''r) / w avoids numerical differentiation.
    let (w, dw, ddw) = taper(phase);
    let rate = OMEGA * crate::time::source_tdb_rate(tt.hi, tt.lo);
    let curvature = OMEGA * crate::time::tdb_acceleration(tt);
    for axis in 0..3 {
        let r = state.position[axis] / w;
        let dr = (state.velocity[axis] - dw * r) / w;
        let ddr = (state.acceleration[axis] - 2.0 * dw * dr - ddw * r) / w;
        state.position[axis] = r;
        state.velocity[axis] = dr * rate;
        state.acceleration[axis] = ddr * rate * rate + dr * curvature;
    }
    Ok(state)
}

/// Small per-thread cache of *uncomposed* harmonics. The immutable series
/// depend solely on channel and exact epoch, never site, flags or session.
#[derive(Default)]
struct Samples {
    slots: [Option<(TwoPartEpoch, Motion)>; 8],
    next: usize,
}

thread_local! {
    static CACHE: RefCell<[Samples; 11]> = RefCell::new(std::array::from_fn(|_| Samples::default()));
}

/// Reuse common solar, barycentric and lunar states in multi-body requests.
fn channel(index: usize, tt: TwoPartEpoch) -> Result<Motion> {
    CACHE.with(|cache| {
        let slot = &mut cache.borrow_mut()[index];
        if let Some((_, motion)) = slot.slots.iter().flatten().find(|(key, _)| *key == tt) {
            return Ok(*motion);
        }
        let motion = evaluate(libephemeris_harmonics::CHANNELS[index], tt)?;
        slot.slots[slot.next] = Some((tt, motion));
        slot.next = (slot.next + 1) % slot.slots.len();
        Ok(motion)
    })
}

/// Enforce the calendar domain independently of the padded fit interval.
pub(crate) fn check_epoch(body: i32, tt: f64, margin: f64) -> Result<()> {
    if !tt.is_finite() {
        return Err(Error::NonFiniteArgument { value: tt });
    }
    if !(START - margin..END + margin).contains(&tt) {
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
    check_epoch(body, tt.value(), 1.0)?;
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
        self.has_body(body)
            .then_some((START, f64::from_bits(END.to_bits() - 1)))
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
