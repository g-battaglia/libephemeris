//! Known signs for the bisection of a smooth contact residual.
//!
//! A contact bisection consumes only the sign of its midpoints. Around one
//! event the residual is convex or monotone, so two evaluations on opposite
//! sides of the root fix the sign of every midpoint outside them. The search
//! keeps its exact midpoint sequence, and therefore its exact instant, while
//! only the midpoints next to the root are evaluated.
//!
//! This needs a residual that cannot fail inside the bracket and that nobody
//! observes. The ephemeris says so; a replaceable provider never does.

use super::Result;

/// What an ephemeris declares about a contact residual around one maximum.
#[derive(Clone, Copy)]
pub(super) struct SmoothResidual<'a> {
    /// Residual size far above rounding, in the units of the residual.
    pub(super) floor: f64,
    /// Whether one stored polynomial serves the places around an instant. Two
    /// polynomials can disagree by a metre or so where they join.
    pub(super) has_no_joint_near: &'a dyn Fn(f64) -> bool,
}

/// Instants on either side of the root whose residuals have opposite signs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct SmoothRoot {
    before: f64,
    after: f64,
}

impl SmoothRoot {
    /// Least half-width of the final bracket, days. The residuals there stay
    /// far above rounding, and a few halvings remain for the bisection itself.
    const GUARD_DAYS: f64 = 3e-8;
    /// Two parabolas agreeing this closely place the root within the guard.
    const SETTLED_DAYS: f64 = 1e-4;
    /// Beyond this many evaluations plain bisection costs no more.
    const MAX_EVALUATIONS: usize = 14;

    /// Bracket the root between `lo` and `hi`, whose residuals are known.
    ///
    /// `None`, when the ephemeris declares nothing or any residual there is
    /// unavailable or too small, means that every midpoint must be evaluated.
    pub(super) fn locate(
        residual: &mut impl FnMut(f64) -> Result<Option<f64>>,
        (mut lo, mut f_lo): (f64, f64),
        (mut hi, mut f_hi): (f64, f64),
        smooth: Option<SmoothResidual<'_>>,
    ) -> Option<Self> {
        let SmoothResidual {
            floor,
            has_no_joint_near,
        } = smooth?;
        let clear = |value: f64| value.is_finite() && value.abs() >= floor;
        if !(lo < hi && clear(f_lo) && clear(f_hi)) || (f_lo > 0.0) == (f_hi > 0.0) {
            return None;
        }
        let lo_is_positive = f_lo > 0.0;
        // The endpoint replaced last keeps the third interpolation sample.
        let mut third = None;
        let mut previous_root = f64::NAN;
        let mut evaluations = 0;
        while evaluations < Self::MAX_EVALUATIONS {
            let (root, slope) = interpolated_root((lo, f_lo), (hi, f_hi), third);
            // Near a tangent contact the residual needs longer to clear the
            // floor, at the price of a few more halvings.
            let guard = (2.0 * floor / slope).max(Self::GUARD_DAYS);
            let settled = (root - previous_root).abs() < Self::SETTLED_DAYS;
            previous_root = root;
            let samples: &[f64] = if settled {
                &[root - guard, root + guard]
            } else {
                &[root]
            };
            for &epoch in samples {
                if !(epoch > lo && epoch < hi) {
                    continue;
                }
                evaluations += 1;
                let value = residual(epoch).ok()??;
                if !value.is_finite() || value == 0.0 {
                    return None;
                }
                if (value > 0.0) == lo_is_positive {
                    third = Some((lo, f_lo));
                    (lo, f_lo) = (epoch, value);
                } else {
                    third = Some((hi, f_hi));
                    (hi, f_hi) = (epoch, value);
                }
            }
            if hi - lo <= 4.0 * guard {
                return (clear(f_lo) && clear(f_hi) && has_no_joint_near(lo)).then_some(Self {
                    before: lo,
                    after: hi,
                });
            }
        }
        None
    }

    /// Whether the residual at `epoch` has the sign of the lower endpoint, or
    /// `None` next to the root, where only an evaluation can tell.
    pub(super) fn has_sign_of_start(self, epoch: f64) -> Option<bool> {
        if epoch <= self.before {
            Some(true)
        } else if epoch >= self.after {
            Some(false)
        } else {
            None
        }
    }
}

/// Zero, inside the bracket, of the parabola through its ends and a third
/// sample: a contact residual is nearly parabolic around the maximum. The size
/// of its slope there comes with it. The middle of the bracket stands in until
/// three samples exist.
fn interpolated_root(
    (lo, f_lo): (f64, f64),
    (hi, f_hi): (f64, f64),
    third: Option<(f64, f64)>,
) -> (f64, f64) {
    let middle = 0.5 * (lo + hi);
    let slope = (f_hi - f_lo) / (hi - lo);
    let Some((other, f_other)) = third else {
        return (middle, slope.abs());
    };
    let bend = ((f_other - f_hi) / (other - hi) - slope) / (other - lo);
    // f = f_lo + linear * x + bend * x^2, with x counted from `lo`.
    let linear = slope - bend * (hi - lo);
    let discriminant = linear * linear - 4.0 * bend * f_lo;
    if discriminant < 0.0 {
        return (middle, slope.abs());
    }
    let sum = -0.5 * (linear + discriminant.sqrt().copysign(linear));
    let root = [f_lo / sum, sum / bend]
        .into_iter()
        .map(|offset| lo + offset)
        .find(|root| *root > lo && *root < hi)
        .unwrap_or(middle);
    (root, discriminant.sqrt())
}

#[cfg(test)]
mod tests {
    use super::super::solar_eclipses::bisect_sign_change_near_root;
    use super::*;
    use std::cell::Cell;

    fn smooth(floor: f64) -> Option<SmoothResidual<'static>> {
        Some(SmoothResidual {
            floor,
            has_no_joint_near: &|_| true,
        })
    }

    /// Shadow-axis distance minus a limb, km, for a passage at 0.5 km/s.
    fn axis_residual(jd: f64, maximum: f64, closest: f64, limb: f64) -> f64 {
        closest.hypot((jd - maximum) * 43_200.0) - limb
    }

    #[test]
    fn known_signs_keep_the_bisected_instant() {
        let (mut plain, mut guided) = (0, 0);
        for step in 0..4000 {
            let maximum = 2_451_545.0 + f64::from(step) * 0.377;
            // Deep passages, then ever closer to a tangent one.
            let depth = 10f64.powf(3.8 - f64::from(step % 40) * 0.35);
            let closest = (6378.0 - depth).max(0.0);
            for (lo, hi) in [(maximum - 0.21, maximum), (maximum, maximum + 0.21)] {
                let calls = Cell::new(0);
                let mut residual = |jd: f64| {
                    calls.set(calls.get() + 1);
                    Ok(axis_residual(jd, maximum, closest, 6378.0))
                };
                let expected = bisect_sign_change_near_root(&mut residual, lo, hi, None).unwrap();
                let plain_calls = calls.replace(0);
                let instant =
                    bisect_sign_change_near_root(&mut residual, lo, hi, smooth(1e-4)).unwrap();
                if depth > 10.0 {
                    plain += plain_calls;
                    guided += calls.get();
                }
                assert_eq!(instant.to_bits(), expected.to_bits(), "{maximum} {depth}");
            }
        }
        assert!(guided * 3 < plain * 2, "{guided} of {plain}");
    }

    #[test]
    fn unusable_residuals_leave_every_midpoint_to_the_bisection() {
        let line = |jd: f64| Ok(Some(jd * (1.0 + 0.1 * jd * jd)));
        assert!(
            SmoothRoot::locate(&mut { line }, (-1.0, -1.0), (2.0, 2.0), smooth(1e-9)).is_some()
        );
        // Same sign, too small, reversed, unavailable, failing or not finite.
        assert_eq!(
            SmoothRoot::locate(&mut { line }, (1.0, 1.0), (2.0, 2.0), smooth(1e-9)),
            None
        );
        assert_eq!(
            SmoothRoot::locate(&mut { line }, (-1.0, -1.0), (2.0, 2.0), smooth(1.5)),
            None
        );
        assert_eq!(
            SmoothRoot::locate(&mut { line }, (2.0, 2.0), (-1.0, -1.0), smooth(1e-9)),
            None
        );
        // Undeclared, or two polynomials join there.
        let joined = Some(SmoothResidual {
            floor: 1e-9,
            has_no_joint_near: &|_| false,
        });
        for smooth in [None, joined] {
            assert_eq!(
                SmoothRoot::locate(&mut { line }, (-1.0, -1.0), (2.0, 2.0), smooth),
                None
            );
        }
        for refused in [
            Ok(None),
            Ok(Some(f64::NAN)),
            Err(crate::errors::Error::NonFiniteArgument { value: 0.0 }),
        ] {
            let mut residual = |_: f64| refused.clone();
            assert_eq!(
                SmoothRoot::locate(&mut residual, (-1.0, -1.0), (2.0, 2.0), smooth(1e-9)),
                None
            );
        }
    }

    #[test]
    fn signs_are_known_only_outside_the_bracket() {
        let root = SmoothRoot {
            before: 1.0,
            after: 2.0,
        };
        for (epoch, known) in [
            (0.5, Some(true)),
            (1.0, Some(true)),
            (1.5, None),
            (2.0, Some(false)),
            (9.0, Some(false)),
        ] {
            assert_eq!(root.has_sign_of_start(epoch), known);
        }
    }
}
