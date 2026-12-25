//! Known comparisons for the golden-section search of a smooth minimum.
//!
//! A golden-section step consumes only which of its two samples is lower.
//! Around one event the squared separation is almost a parabola, so its lower
//! sample is the one nearer to the minimum. Once the minimum is located, a
//! step needs its two samples only when they lie almost equally far from it,
//! or when the bracket is so short that rounding decides. The bracket sequence,
//! and therefore the returned instant, is that of the complete search.

use super::Result;

/// Bracket length, days, below which every comparison is evaluated. Above it,
/// samples told apart by their distances also differ far beyond rounding.
const EVALUATED_BRACKET_DAYS: f64 = 5e-5;
/// Least difference between the two distances, as a share of the bracket. It
/// covers the drift of the separation rate and the error of the located minimum.
const DISTANCE_MARGIN: f64 = 0.03;

/// Half-width, days, kept free of polynomial joints around the minimum.
/// Samples straddling a farther joint differ by far more than its size.
const JOINT_WIDTH_DAYS: f64 = 6e-3;

/// [`super::golden_section_min`] of an objective that is smooth, served and
/// unobserved throughout the bracket.
///
/// `offset_at` gives what the objective subtracts from a separation, so that
/// their sum squared is smooth even for a central passage. `None` is returned
/// when the minimum cannot be located or lies near a joint of two stored
/// polynomials, as told by `has_no_joint_near(instant, half_width)`: the complete search then decides.
pub(super) fn golden_section_min_near(
    objective: &mut impl FnMut(f64) -> Result<f64>,
    offset_at: &mut impl FnMut(f64) -> Option<f64>,
    has_no_joint_near: impl FnOnce(f64, f64) -> bool,
    (mut lo, mut hi): (f64, f64),
    tolerance_days: f64,
    max_iter: usize,
) -> Option<f64> {
    let minimum = locate_minimum(objective, offset_at, lo, hi)?;
    if !has_no_joint_near(minimum, JOINT_WIDTH_DAYS) {
        return None;
    }
    let phi = (1.0 + 5.0f64.sqrt()) / 2.0;
    let mut jd_a = hi - (hi - lo) / phi;
    let mut jd_b = lo + (hi - lo) / phi;
    let (mut f_a, mut f_b) = (None, None);
    for _ in 0..max_iter {
        let excess = (minimum - jd_a) - (jd_b - minimum);
        let bracket = hi - lo;
        let a_is_lower =
            if bracket > EVALUATED_BRACKET_DAYS && excess.abs() > DISTANCE_MARGIN * bracket {
                excess < 0.0
            } else {
                let mut value = |known: &mut Option<f64>, jd: f64| -> Option<f64> {
                    if known.is_none() {
                        *known = Some(objective(jd).ok()?);
                    }
                    *known
                };
                value(&mut f_a, jd_a)? < value(&mut f_b, jd_b)?
            };
        if a_is_lower {
            hi = jd_b;
            (jd_b, f_b) = (jd_a, f_a.take());
            jd_a = hi - (hi - lo) / phi;
        } else {
            lo = jd_a;
            (jd_a, f_a) = (jd_b, f_b.take());
            jd_b = lo + (hi - lo) / phi;
        }
        if hi - lo < tolerance_days {
            break;
        }
    }
    Some((lo + hi) / 2.0)
}

/// Epoch around which the squared separation is symmetric.
fn locate_minimum(
    objective: &mut impl FnMut(f64) -> Result<f64>,
    offset_at: &mut impl FnMut(f64) -> Option<f64>,
    lo: f64,
    hi: f64,
) -> Option<f64> {
    const COARSE_STEP_DAYS: f64 = 0.05;
    const FINE_STEP_DAYS: f64 = 1e-3;
    const ROUNDS: usize = 5;
    let mut center = 0.5 * (lo + hi);
    let mut step = COARSE_STEP_DAYS;
    for _ in 0..ROUNDS {
        let offset = offset_at(center)?;
        let mut square = |jd: f64| Some((objective(jd).ok()? + offset).powi(2));
        let (before, middle, after) = (
            square(center - step)?,
            square(center)?,
            square(center + step)?,
        );
        let bend = (after - middle) + (before - middle);
        let shift = -0.5 * step * (after - before) / bend;
        if !(bend > 0.0 && shift.is_finite()) {
            return None;
        }
        let is_settled = step == FINE_STEP_DAYS && shift.abs() < 0.5 * FINE_STEP_DAYS;
        center += shift;
        if !(center - COARSE_STEP_DAYS > lo && center + COARSE_STEP_DAYS < hi) {
            return None;
        }
        if is_settled {
            return Some(center);
        }
        step = FINE_STEP_DAYS;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::super::golden_section_min;
    use super::*;
    use std::cell::Cell;

    #[test]
    fn known_comparisons_keep_the_searched_instant() {
        let (mut complete, mut guided) = (0, 0);
        for step in 0..3000 {
            let center = 2_451_545.0 + f64::from(step) * 0.377;
            let minimum = center + 0.05 * (f64::from(step) * 1.7).sin();
            // From a central passage to a miss, with a drifting rate.
            let closest = 1.6 * f64::from(step % 50) / 49.0;
            let radii = |jd: f64| 0.27 + 0.01 * (jd - center);
            let calls = Cell::new(0);
            let mut depth = |jd: f64| {
                calls.set(calls.get() + 1);
                let run = 12.2 * (jd - minimum) * (1.0 + 0.015 * (jd - minimum));
                Ok(closest.hypot(run) - radii(jd))
            };
            for (range, tolerance) in [(0.125, 1e-8), (0.3, 1e-7), (1.0, 1e-7)] {
                let bounds = (center - range, center + range);
                let expected =
                    golden_section_min(&mut depth, bounds.0, bounds.1, tolerance, 60).unwrap();
                complete += calls.replace(0);
                let instant = golden_section_min_near(
                    &mut depth,
                    &mut |jd| Some(radii(jd)),
                    |_, _| true,
                    bounds,
                    tolerance,
                    60,
                )
                .expect("a smooth minimum is located");
                guided += calls.replace(0);
                assert_eq!(instant.to_bits(), expected.to_bits(), "{center} {range}");
            }
        }
        assert!(guided * 4 < complete * 3, "{guided} of {complete}");
    }

    #[test]
    fn an_unlocated_minimum_leaves_the_complete_search() {
        let bounds = (-1.0, 1.0);
        let mut offset = |_: f64| Some(0.0);
        let mut run = |objective: &mut dyn FnMut(f64) -> Result<f64>| {
            golden_section_min_near(
                &mut |jd| objective(jd),
                &mut offset,
                |_, _| true,
                bounds,
                1e-7,
                60,
            )
        };
        assert!(run(&mut |jd| Ok((jd - 0.1).hypot(0.3))).is_some());
        // Outside the bracket, a maximum, not finite, or failing.
        assert_eq!(run(&mut |jd| Ok((jd - 3.0).hypot(0.3))), None);
        assert_eq!(run(&mut |jd| Ok(2.0 - jd * jd)), None);
        assert_eq!(run(&mut |_| Ok(f64::NAN)), None);
        assert_eq!(
            run(&mut |jd| Err(crate::errors::Error::NonFiniteArgument { value: jd })),
            None
        );
        let mut squared = |jd: f64| Ok(jd * jd);
        assert_eq!(
            golden_section_min_near(&mut squared, &mut |_| None, |_, _| true, bounds, 1e-7, 60),
            None
        );
        assert_eq!(
            golden_section_min_near(&mut squared, &mut offset, |_, _| false, bounds, 1e-7, 60),
            None
        );
    }
}
