//! One complete analytical position attempt. Never combines support states
//! from a failed stored or native request with harmonic states.

use super::{PositionRequest, Session};
use crate::errors::Error;

impl Session {
    /// Reject requests for the unavailable optional data without falling
    /// through to an implicit kernel or network provider.
    #[cfg(not(feature = "analytical"))]
    pub(super) fn analytical_position(&self, _: PositionRequest) -> Result<([f64; 6], i32), Error> {
        Err(Error::ConfigurationMissing {
            missing_config: "analytical",
            suggestion: "enable the analytical feature of libephemeris-core or select another mode",
        })
    }

    /// Project the embedded DE441-H1 series through the ordinary apparent
    /// and sidereal engines, keeping even dynamic anchors on this provider.
    #[cfg(feature = "analytical")]
    pub(super) fn analytical_position(
        &self,
        request: PositionRequest,
    ) -> Result<([f64; 6], i32), Error> {
        use super::{ServingStack, provider_state_with_clock, serving};
        use crate::analytical::{self, Harmonics};
        use crate::constants::{FLG_CENTER_BODY, FLG_SIDEREAL, MARS, PLUTO};
        use crate::positions::{self, StateProvider};

        let PositionRequest {
            epoch,
            body,
            input_flags: flags,
        } = request;
        let (jd, is_ut) = epoch.into_entry();
        let entry = if is_ut { "calc_ut" } else { "calc" };
        positions::validate_barycentric_moseph(flags, entry)?;
        if !Harmonics.has_body(body) {
            return Err(Error::UnknownBody { body_id: body });
        }
        if flags & FLG_CENTER_BODY != 0 && (MARS..=PLUTO).contains(&body) {
            return Err(Error::UnsupportedFlagCombination { entry, flags });
        }
        let delta = |ut| self.deltat(ut);
        let to_tt = |ut| Ok(ut + delta(ut)?);
        analytical::check_epoch(body, if is_ut { to_tt(jd)? } else { jd }, 0.0)?;
        let clock = |tt| positions::configured_site_ut1_partner(tt, is_ut.then_some(jd), &delta);
        let cfg = self
            .ctx
            .delta_t_config(self.delta_t_model(), self.ctx.effective_iers_delta_t());
        let serving = positions::SealedServing::new(&Harmonics, &crate::erfa::nut06a);
        let stack = ServingStack::analytical(&serving, &cfg);
        let tropical = |tt, id, bits| {
            provider_state_with_clock(&stack, &self.ctx, tt, id, bits, false, &clock)
        };
        positions::with_serving_trace_source(body, analytical::SOURCE, true, || {
            if flags & FLG_SIDEREAL != 0 {
                let anchors = crate::stars::SealedAnchorProvider::new(&Harmonics);
                return serving::with_fixed_epoch_engine_with_native_motion(
                    &stack,
                    &self.ctx,
                    &tropical,
                    Some(&anchors),
                    Some(&anchors),
                    |engine| {
                        if is_ut {
                            positions::calc_ut(engine, jd, body, flags)
                        } else {
                            positions::calc(engine, jd, body, flags)
                        }
                    },
                );
            }
            let engine = positions::CalcEngine {
                ut1_to_tt_jd: &to_tt,
                compute_tt: &tropical,
                nutation_obliquity_ut: &positions::ecl_nut_result_ut,
                nutation_obliquity_tt: &|tt, bits| {
                    positions::ecl_nut_result(tt, bits, &crate::erfa::nut06a)
                },
                jpl_fallback_active: false,
            };
            let cartesian = |tt, id, bits| {
                provider_state_with_clock(&stack, &self.ctx, tt, id, bits, true, &clock).map(Some)
            };
            if is_ut {
                positions::calc_ut_with_cartesian(&engine, &cartesian, jd, body, flags)
            } else {
                positions::calc_with_cartesian(&engine, &cartesian, jd, body, flags)
            }
        })
    }
}
