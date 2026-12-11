//! Borrowed ASSIST minor-body fallback and its scalar-TT projection.
//!
//! Public suppliers return one checked heliocentric ecliptic-J2000 state in
//! AU and AU/day; their projection retains that held state for speed samples.
//! The concrete native owner instead evaluates its numerical trajectory at the
//! finite emission epochs and speed samples, retaining the simulation and its
//! force ephemeris together. Geocentric observers use the retained main SPK
//! image. Neither route substitutes analytical elements for an unavailable
//! numerical backend.

use super::Session;
use crate::constants::{
    EARTH, FLG_BARYCTR, FLG_EQUATORIAL, FLG_HELCTR, FLG_J2000, FLG_NOABERR, FLG_NONUT,
    FLG_SIDEREAL, FLG_SPEED, FLG_TRUEPOS, J2000, SUN,
};
use crate::errors::{Error, Result};
use crate::nbody::{CartesianState, PropagationResult};
use crate::positions::{C_LIGHT_AU_DAY, LocalSpkStateProvider};
use crate::types::TwoPartEpoch;

/// Native minor-body numerical provider consulted after registered-SPK coverage declines.
/// Availability false preserves the configured analytical or strict-precision policy.
pub trait MinorAssistAcquisition: Send + Sync {
    /// Retain a newly provisioned minor-body SPK after a registered-source miss.
    /// The caller merges only these resources into its immutable configuration
    /// snapshot. This hook runs only on the native branch after a LEB miss;
    /// the default performs no download or registry mutation.
    fn refreshed_spk(
        &self,
        _body: i32,
        _tt: f64,
        _context: &crate::context::EphemerisContext,
    ) -> Result<Option<crate::spk::SpkRegistry>> {
        Ok(None)
    }

    /// Whether the body has an orbital-elements record for numerical integration.
    fn contains(&self, body: i32) -> Result<bool>;
    /// Whether the numerical backend and required ephemeris data are available.
    fn available(&self) -> Result<bool>;
    /// Acquire the curated body's checked heliocentric state at scalar TT.
    fn state_at(&self, body: i32, tt: f64) -> Result<PropagationResult>;

    /// Acquire the same central PV plus an optional heliocentric acceleration
    /// in fixed ecliptic J2000 AU/day². Apparent SPEED differentiates both the
    /// position and velocity parameters of its light-time model. None explicitly
    /// retains a supplier's existing constant-velocity model; it is not an error
    /// retry. For integrated trajectories the native N-body supplier returns
    /// its actual retained force acceleration. A selected stored trajectory
    /// retains its original PV without inventing that force channel.
    /// Provider/state/force errors propagate without substituting another model.
    fn state_with_acceleration_at(
        &self,
        body: i32,
        tt: f64,
    ) -> Result<(PropagationResult, Option<[f64; 3]>)> {
        self.state_at(body, tt).map(|state| (state, None))
    }
}

/// Geometric observer states for one TT sample, in SSB ICRS AU and AU/day.
pub trait AssistMinorEphemeris {
    /// Geometric Earth position at the TT Julian day.
    fn earth_position(&self, tt: f64) -> Result<[f64; 3]>;
    /// Geometric Sun position at the TT Julian day.
    fn sun_position(&self, tt: f64) -> Result<[f64; 3]>;
    /// Barycentric Earth velocity for the aberration calculation, AU/day.
    fn earth_velocity(&self, tt: f64) -> Result<[f64; 3]>;
}

struct Main<'a> {
    session: &'a Session,
    limb_branch: std::cell::Cell<Option<bool>>,
    // Keep coverage and mathematical branch identities per deflector.
    deflector_support: std::cell::Cell<[u8; crate::positions::DEFLECTORS.len()]>,
}

impl<'a> Main<'a> {
    fn new(session: &'a Session) -> Self {
        Self {
            session,
            limb_branch: std::cell::Cell::new(None),
            deflector_support: std::cell::Cell::new([0; crate::positions::DEFLECTORS.len()]),
        }
    }
}

impl Main<'_> {
    /// Reception-site displacement in the same inertial axes as the main SPK.
    fn site(&self, tt: f64, flags: i32) -> Result<Option<CartesianState>> {
        use crate::constants::{FLG_BARYCTR, FLG_TOPOCTR};
        if flags & FLG_TOPOCTR == 0 || flags & (FLG_HELCTR | FLG_BARYCTR) != 0 {
            return Ok(None);
        }
        let site = self
            .session
            .ctx
            .observer()
            .ok_or(Error::ConfigurationMissing {
                missing_config: "observer_location",
                suggestion: "FLG_TOPOCTR requires a configured observer site",
            })?;
        let epoch = scalar_time(tt);
        let (position, velocity) = crate::positions::local_jpl_topo(
            epoch.hi,
            epoch.lo,
            (site.lon_deg(), site.lat_deg(), site.height_m()),
        )?;
        Ok(Some(CartesianState { position, velocity }))
    }

    /// TT derivative of the site position used by the light-time model.
    /// The nominal rotation velocity from `site` is still used for aberration.
    fn site_rate(&self, tt: f64) -> Result<[f64; 3]> {
        let site = self
            .session
            .ctx
            .observer()
            .ok_or(Error::ConfigurationMissing {
                missing_config: "observer_location",
                suggestion: "FLG_TOPOCTR requires a configured observer site",
            })?;
        let epoch = scalar_time(tt);
        crate::positions::local_jpl_topo_velocity_tt(
            epoch.hi,
            epoch.lo,
            (site.lon_deg(), site.lat_deg(), site.height_m()),
        )
    }

    fn bend(
        &self,
        ray: [f64; 3],
        observer: [f64; 3],
        site: Option<CartesianState>,
        flags: i32,
        body: i32,
        tt: f64,
    ) -> Result<[f64; 3]> {
        self.deflector_support
            .set([0; crate::positions::DEFLECTORS.len()]);
        if flags & FLG_TRUEPOS != 0 {
            return Ok(ray);
        }
        let delay = magnitude(ray) / C_LIGHT_AU_DAY;
        // NOGDEFL disables the external planetary deflectors, not the
        // independent Earth-surface term on an apparent topocentric ray.
        // Match the ordinary vector-provider correction order.
        let bent = if crate::positions::wants_deflection(flags, body, delay) {
            let ctx = &self.session.ctx;
            let main = LocalSpkStateProvider::new(ctx.spk_registry(), ctx.mode())?;
            let (bent, branches) = crate::positions::apply_gravitational_deflection_with_branches(
                ray,
                observer,
                tt,
                delay,
                |id, epoch| main.nodaps_deflector_position(id, epoch),
            )?;
            self.deflector_support.set(branches);
            bent
        } else {
            ray
        };
        match site {
            Some(site) => {
                let mut branch = self.limb_branch.get();
                let result = crate::positions::apply_earth_deflection_on_branch(
                    bent,
                    site.position,
                    &mut branch,
                )?;
                self.limb_branch.set(branch);
                Ok(result)
            }
            None => Ok(bent),
        }
    }
}

fn scalar_time(tt: f64) -> TwoPartEpoch {
    let whole = tt.floor();
    TwoPartEpoch {
        hi: whole,
        lo: tt - whole,
    }
}

impl AssistMinorEphemeris for Main<'_> {
    fn earth_position(&self, tt: f64) -> Result<[f64; 3]> {
        #[cfg(test)]
        let observation = crate::positions::context_serving::hypothetical_support_observations::ObservationGuard::enter(None, Vec::new());
        let result =
            LocalSpkStateProvider::new(self.session.ctx.spk_registry(), self.session.ctx.mode())?
                .nodaps_state_two_part(EARTH, scalar_time(tt));
        #[cfg(test)]
        crate::nbody::owned_input_observations::note(|| {
            serde_json::json!({
                "kind":"main_read", "role":"earth_position", "tt":tt,
                "spk_reads":observation.finish(),
                "result":match &result { Ok(s) => serde_json::json!({"Ok":crate::nbody::owned_input_observations::pv(CartesianState{position:s.pos(),velocity:s.vel()})}), Err(e) => serde_json::json!({"Err":format!("{e:?}")}) }
            })
        });
        result.map(|s| s.pos())
    }
    fn sun_position(&self, tt: f64) -> Result<[f64; 3]> {
        #[cfg(test)]
        let observation = crate::positions::context_serving::hypothetical_support_observations::ObservationGuard::enter(None, Vec::new());
        let result =
            LocalSpkStateProvider::new(self.session.ctx.spk_registry(), self.session.ctx.mode())?
                .nodaps_state_two_part(SUN, scalar_time(tt));
        #[cfg(test)]
        crate::nbody::owned_input_observations::note(|| {
            serde_json::json!({
                "kind":"main_read", "role":"sun_position", "tt":tt,
                "spk_reads":observation.finish(),
                "result":match &result { Ok(s) => serde_json::json!({"Ok":crate::nbody::owned_input_observations::pv(CartesianState{position:s.pos(),velocity:s.vel()})}), Err(e) => serde_json::json!({"Err":format!("{e:?}")}) }
            })
        });
        result.map(|s| s.pos())
    }
    fn earth_velocity(&self, tt: f64) -> Result<[f64; 3]> {
        #[cfg(test)]
        let observation = crate::positions::context_serving::hypothetical_support_observations::ObservationGuard::enter(None, Vec::new());
        let result =
            LocalSpkStateProvider::new(self.session.ctx.spk_registry(), self.session.ctx.mode())?
                .nodaps_state_two_part(EARTH, scalar_time(tt));
        #[cfg(test)]
        crate::nbody::owned_input_observations::note(|| {
            serde_json::json!({
                "kind":"main_read", "role":"earth_velocity", "tt":tt,
                "spk_reads":observation.finish(),
                "result":match &result { Ok(s) => serde_json::json!({"Ok":crate::nbody::owned_input_observations::pv(CartesianState{position:s.pos(),velocity:s.vel()})}), Err(e) => serde_json::json!({"Err":format!("{e:?}")}) }
            })
        });
        result.map(|s| s.vel())
    }
}

impl Session {
    /// Project one acquired ASSIST state at scalar TT JD using this Session's
    /// already acquired main image. Returns true/mean ecliptic-of-date longitude
    /// and latitude in degrees and distance AU. Two constant-velocity light-time
    /// iterations precede Bradley aberration, Vondrák precession and conditional
    /// longitude nutation. HELCTR consumes no main provider: its held linear
    /// model treats the heliocentric origin as fixed during the light delay.
    /// Owned numerical trajectories instead subtract the reception Sun from
    /// the barycentric emitter at emission. BARYCTR lifts the
    /// held heliocentric state with the main Sun at each sampled epoch and
    /// uses no Earth observer or aberration. TRUEPOS suppresses light time and
    /// aberration. SIDEREAL+EQUATORIAL suppresses this nutation.
    ///
    /// This primitive does not apply the final output-frame/sidereal tail,
    /// topocentric parallax or surface bending. Center bits still resolve
    /// TOPOCTR before BARYCTR and HELCTR; without an explicit site in this
    /// primitive, the resolved surface option uses the geocentric observer.
    /// Numerical state, SPK, time and frame errors propagate; no file
    /// acquisition or fallback is performed here.
    pub fn assist_minor_position_from_state(
        &self,
        state: &PropagationResult,
        tt: f64,
        flags: i32,
    ) -> Result<[f64; 3]> {
        let main = Main::new(self);
        assist_minor_sample(state, tt, flags, &main)
    }

    /// Acquire one central numerical state and its local derivative samples.
    /// TT is JD; six output components are degrees/degrees/AU and daily rates. SPEED
    /// uses a bounded, converging fourth-order derivative over local kinematic
    /// states, with dyadic TT spacing and same-branch symmetric or one-sided
    /// samples. Native apparent samples include the
    /// acquired force acceleration in the changing velocity parameter of light
    /// time; suppliers without acceleration retain their declared linear model.
    /// Geocentric range uses the same
    /// already acquired samples, avoiding one-second norm cancellation and
    /// inexact full-JD spacing. Heliocentric radial velocity is the analytic
    /// derivative of the Cartesian norm, including both light-time iterations
    /// and the velocity parameter's derivative when acceleration is supplied.
    /// Only the central state invokes the integrator. Longitude increments take the short arc;
    /// absent SPEED retains three positive zeros.
    /// Availability, exception fallback and final output frames belong to the
    /// enclosing public branch and are deliberately not repeated by this method.
    pub fn assist_minor_ecliptic(
        &self,
        supplier: &dyn MinorAssistAcquisition,
        body: i32,
        tt: f64,
        flags: i32,
    ) -> Result<[f64; 6]> {
        self.assist_minor_in_frame(supplier, body, tt, flags, false)
    }

    /// ASSIST position and rates in the final equatorial output frame.
    ///
    /// Arguments and units match [`Self::assist_minor_ecliptic`], with
    /// `FLG_EQUATORIAL` selected. One central integration is retained; the
    /// local same-branch samples pass through the complete time-dependent
    /// position transformation before the angular derivative is formed.
    /// This includes the obliquity derivative, J2000 precession and the
    /// mean-obliquity choice under NONUT/SIDEREAL. Radial rates use the same
    /// rotation-invariant model as the ecliptic entry. The caller must not
    /// apply a second equatorial/precession conversion to this result.
    /// Underlying provider, epoch and coordinate errors propagate unchanged.
    pub fn assist_minor_equatorial(
        &self,
        supplier: &dyn MinorAssistAcquisition,
        body: i32,
        tt: f64,
        flags: i32,
    ) -> Result<[f64; 6]> {
        self.assist_minor_in_frame(supplier, body, tt, flags | FLG_EQUATORIAL, true)
    }

    /// Final nonsidereal J2000-ecliptic state and rates from one held PV.
    ///
    /// Apply the complete requested frame to each position sample before its
    /// derivative. Differentiating an of-date rate and then using a separate
    /// half-day frame stencil loses the mixed motion/frame terms for fast arcs.
    /// The public of-date helper retains its existing contract; the caller must
    /// not precess this completed J2000 state a second time.
    pub(crate) fn assist_minor_inertial_ecliptic(
        &self,
        supplier: &dyn MinorAssistAcquisition,
        body: i32,
        tt: f64,
        flags: i32,
    ) -> Result<[f64; 6]> {
        debug_assert!(flags & FLG_J2000 != 0 && flags & (FLG_EQUATORIAL | FLG_SIDEREAL) == 0);
        self.assist_minor_in_frame(supplier, body, tt, flags, true)
    }

    /// Shared held-state calculation; the selected frame is applied to every
    /// position sample, so angular rates differentiate that actual frame.
    fn assist_minor_in_frame(
        &self,
        supplier: &dyn MinorAssistAcquisition,
        body: i32,
        tt: f64,
        flags: i32,
        apply_output_frame: bool,
    ) -> Result<[f64; 6]> {
        let flags = crate::positions::resolve_center_flags(flags);
        let (central, acceleration) = if flags & FLG_SPEED != 0 && flags & FLG_TRUEPOS == 0 {
            supplier.state_with_acceleration_at(body, tt)?
        } else {
            (supplier.state_at(body, tt)?, None)
        };
        if let Some(acceleration) = acceleration {
            for value in acceleration {
                if !value.is_finite() {
                    return Err(Error::NonFiniteArgument { value });
                }
            }
        }
        let main = Main::new(self);
        let frame = |position: [f64; 3], epoch: f64| -> Result<[f64; 3]> {
            if !apply_output_frame {
                return Ok(position);
            }
            let value = crate::positions::horizons_output::local_convert(
                [position[0], position[1], position[2], 0.0, 0.0, 0.0],
                epoch,
                flags & !FLG_SPEED,
                false,
            )?;
            Ok([value[0], value[1], value[2]])
        };
        let project = |state: &PropagationResult, epoch: f64| -> Result<[f64; 3]> {
            frame(
                held_sample(state, epoch, flags, &main, Some((&main, body)))?,
                epoch,
            )
        };
        let [lon, lat, distance] = project(&central, tt)?;
        let mut rates = [0.0; 3];
        if flags & FLG_SPEED != 0 && flags & FLG_TRUEPOS != 0 {
            // Preserve the historical central TRUEPOS place, but differentiate
            // the relative geometric ray directly rather than subtracting
            // AU-scale absolute positions at each fine stencil epoch.
            let ray = true_held_ray(&central, tt, flags, &main)?;
            let angular = support_aware_rates([lon, lat, distance], false, |offset| {
                let local = std::array::from_fn(|i| ray.position[i] + offset * ray.velocity[i]);
                frame(orbital_ray_place(local, tt + offset, flags)?, tt + offset).map(Some)
            })?;
            rates[..2].copy_from_slice(&angular[..2]);
            rates[2] = ray
                .position
                .iter()
                .zip(ray.velocity)
                .map(|(p, v)| p * v / magnitude(ray.position))
                .sum();
        } else if flags & FLG_SPEED != 0 {
            let sample = |offset| {
                let epoch = tt + offset;
                project(
                    &shifted_kinematic_state(central, acceleration, epoch)?,
                    epoch,
                )
            };
            let support = main.deflector_support.get();
            rates = support_aware_rates([lon, lat, distance], flags & FLG_HELCTR == 0, |offset| {
                let value = sample(offset)?;
                Ok((main.deflector_support.get() == support).then_some(value))
            })?;
            if flags & FLG_HELCTR != 0 {
                rates[2] = heliocentric_radial_velocity_with_acceleration(
                    &central,
                    acceleration,
                    flags & FLG_TRUEPOS == 0,
                )?;
            }
        }
        Ok([lon, lat, distance, rates[0], rates[1], rates[2]])
    }

    /// Finish the legacy sidereal-of-date to J2000 ordering for an owned
    /// apparent trajectory without a half-day angular extrapolation. The
    /// scalar center is unchanged; only the local tangent is transformed.
    pub(crate) fn assist_minor_finish_sidereal_j2000(
        mut value: [f64; 6],
        tt: f64,
        flags: i32,
    ) -> Result<[f64; 6]> {
        let map = |offset: f64| -> Result<[f64; 3]> {
            let (lon, lat) = crate::hypothetical::precess_ecliptic(
                value[0] + value[3] * offset,
                value[1] + value[4] * offset,
                tt + offset,
                J2000,
            )?;
            Ok([lon, lat, value[2]])
        };
        let center = map(0.0)?;
        if flags & FLG_SPEED != 0 {
            let rates = support_aware_rates(center, false, |offset| map(offset).map(Some))?;
            value[3..5].copy_from_slice(&rates[..2]);
        }
        value[..3].copy_from_slice(&center);
        Ok(value)
    }

    /// Actual owned numerical trajectory at the finite emission epochs.
    /// The opaque public supplier entry above deliberately retains its held PV.
    pub(crate) fn assist_minor_owned_position(
        &self,
        supplier: &super::NativeMinorAssist<'_>,
        body: i32,
        tt: f64,
        flags: i32,
    ) -> std::result::Result<[f64; 6], crate::nbody::OwnedTrajectoryError> {
        let flags = crate::positions::resolve_center_flags(flags);
        if flags & FLG_TRUEPOS != 0 {
            let result = if flags & FLG_EQUATORIAL != 0 {
                self.assist_minor_equatorial(supplier, body, tt, flags)
            } else {
                self.assist_minor_ecliptic(supplier, body, tt, flags)
            };
            return result.map_err(crate::nbody::OwnedTrajectoryError::Initial);
        }
        supplier.with_native_trajectory(body, tt, |central, target, sun| {
            // Original state validation precedes every observer acquisition.
            crate::positions::cartesian_to_spherical_deg([central.x, central.y, central.z])?;
            let main = Main::new(self);
            let mut project = |offset: f64,
                               want_rate: bool,
                               tangent: Option<CartesianState>|
             -> Result<([f64; 3], f64, CartesianState)> {
                let epoch = tt + offset;
                #[cfg(test)]
                crate::nbody::owned_input_observations::note(|| {
                    serde_json::json!({
                        "kind":"project_start","offset":offset,"reception_tt":epoch,
                        "want_rate":want_rate,"flags":flags
                    })
                });
                if offset != 0.0 && (epoch == tt || epoch - tt != offset) {
                    return Err(Error::MathDomain { value: offset });
                }
                let central = if tangent.is_none() {
                    Some(target(offset)?)
                } else {
                    None
                };
                let mut earth_velocity = None;
                let site = main.site(epoch, flags)?;
                let observer = if flags & FLG_BARYCTR != 0 {
                    // The SSB is the fixed origin of the retained trajectory.
                    // No Earth reception state or aberration belongs here.
                    CartesianState {
                        position: [0.0; 3],
                        velocity: [0.0; 3],
                    }
                } else if flags & FLG_HELCTR != 0 {
                    // Same force-file Sun and TT-as-TDB clock as the orbit.
                    sun(offset)?
                } else {
                    let position = main.earth_position(epoch)?;
                    // Preserve this original acquisition/error contract. The
                    // barycentric emitter subtracts Earth SSB directly: mixing
                    // a force-Sun clock with this main Sun would shift origins.
                    main.sun_position(epoch)?;
                    if flags & FLG_NOABERR == 0 {
                        earth_velocity = Some(main.earth_velocity(epoch)?);
                    }
                    let velocity = if want_rate {
                        super::NativeMinorAssist::earth_position_tt_rate(
                            &self.ctx, epoch, position,
                        )?
                    } else {
                        [0.0; 3]
                    };
                    if let Some(site) = site {
                        if let Some(v) = &mut earth_velocity {
                            *v = std::array::from_fn(|i| v[i] + site.velocity[i]);
                        }
                        let site_rate = if want_rate {
                            main.site_rate(epoch)?
                        } else {
                            [0.0; 3]
                        };
                        CartesianState {
                            position: std::array::from_fn(|i| position[i] + site.position[i]),
                            velocity: std::array::from_fn(|i| velocity[i] + site_rate[i]),
                        }
                    } else {
                        CartesianState { position, velocity }
                    }
                };
                #[cfg(test)]
                crate::nbody::owned_input_observations::note(|| {
                    serde_json::json!({
                        "kind":"observer","reception_tt":epoch,
                        "ssb_icrf":crate::nbody::owned_input_observations::pv(observer),
                        "physical_earth_velocity":earth_velocity
                    })
                });
                let ray = if let Some(tangent) = tangent {
                    // The finite-emission derivative already includes both
                    // source and reception-observer motion. Differentiate
                    // bending, aberration and the output frame along that
                    // local tangent, not by subtracting independently rounded
                    // emission epochs/trajectory evaluations. The local
                    // linear ray has the same value and first derivative at
                    // reception as the full geometric ray.
                    CartesianState {
                        position: std::array::from_fn(|i| {
                            tangent.position[i] + offset * tangent.velocity[i]
                        }),
                        velocity: tangent.velocity,
                    }
                } else {
                    let mut emission = |delay_offset| target(offset + delay_offset);
                    finite_emission_ray(
                        central.expect("central trajectory state"),
                        observer,
                        &mut emission,
                        want_rate,
                    )?
                };
                let radius = magnitude(ray.position);
                let radial_rate = if want_rate {
                    ray.position
                        .iter()
                        .zip(ray.velocity)
                        .map(|(p, v)| p / radius * v)
                        .sum()
                } else {
                    0.0
                };
                let bent = main.bend(ray.position, observer.position, site, flags, body, epoch)?;
                let apparent = if let Some(velocity) = earth_velocity {
                    bradley_aberration(bent, velocity)
                } else {
                    bent
                };
                #[cfg(test)]
                crate::nbody::owned_input_observations::note(|| {
                    serde_json::json!({
                        "kind":"apparent_ray","reception_tt":epoch,
                        "geometric_icrf":crate::nbody::owned_input_observations::pv(ray),
                        "apparent_icrf":apparent,"physical_earth_velocity":earth_velocity
                    })
                });
                let orbital = crate::spk::icrs_to_ecliptic_j2000(apparent);
                let mut position = orbital_ray_place(orbital, epoch, flags)?;
                // Complete the fixed J2000 ecliptic frame before measuring
                // its tangent, just as for equatorial output. Sidereal
                // ecliptic output retains its later ayanamsha/frame ordering.
                if flags & FLG_EQUATORIAL != 0
                    || (flags & FLG_J2000 != 0 && flags & FLG_SIDEREAL == 0)
                {
                    let value = crate::positions::horizons_output::local_convert(
                        [position[0], position[1], position[2], 0.0, 0.0, 0.0],
                        epoch,
                        flags & !FLG_SPEED,
                        false,
                    )?;
                    position = [value[0], value[1], value[2]];
                }
                #[cfg(test)]
                crate::nbody::owned_input_observations::note(|| {
                    serde_json::json!({
                        "kind":"project_finish","reception_tt":epoch,
                        "position":position,"radial_rate":radial_rate
                    })
                });
                Ok((position, radial_rate, ray))
            };
            let (position, radial, tangent) = project(0.0, flags & FLG_SPEED != 0, None)?;
            let mut rates = [0.0; 3];
            if flags & FLG_SPEED != 0 {
                let support = main.deflector_support.get();
                let angular = support_aware_rates(position, false, |offset| {
                    let value = project(offset, false, Some(tangent))?.0;
                    Ok((main.deflector_support.get() == support).then_some(value))
                })?;
                rates[..2].copy_from_slice(&angular[..2]);
                rates[2] = radial;
            }
            Ok([
                position[0],
                position[1],
                position[2],
                rates[0],
                rates[1],
                rates[2],
            ])
        })
    }
}

/// Local Taylor state whose first derivatives are the acquired v and a.
/// The public constant-velocity shift remains unchanged for linear suppliers.
fn shifted_kinematic_state(
    state: PropagationResult,
    acceleration: Option<[f64; 3]>,
    epoch: f64,
) -> Result<PropagationResult> {
    let Some(acceleration) = acceleration else {
        return state.shifted(epoch);
    };
    let dt = epoch - state.jd_tt;
    let position = [state.x, state.y, state.z];
    let velocity = [state.vx, state.vy, state.vz];
    PropagationResult::from_state(
        crate::nbody::CartesianState {
            position: std::array::from_fn(|axis| {
                position[axis] + velocity[axis] * dt + 0.5 * acceleration[axis] * dt * dt
            }),
            velocity: std::array::from_fn(|axis| velocity[axis] + acceleration[axis] * dt),
        },
        epoch,
    )
}

/// TT-day spacing shared by the fourth-order local position derivatives.
/// The dyadic offset is exact throughout the supported Julian-day interval.
const POSITION_RATE_STEP_DAYS: f64 = 1.0 / 64.0;

/// Compare successive fourth-order estimates, not merely the identity of
/// their mathematical branch. Rapid flybys and smooth bending near conjunction
/// can have large truncation error even without a coverage or clamp change.
/// The angular budget is 0.0009 arcsec/TT day. A held range is checked too;
/// owned trajectories and HELCTR held states have separate radial derivatives.
fn rates_converged(coarse: [f64; 3], fine: [f64; 3], range: bool, radius: f64, h: f64) -> bool {
    let angular = (0..2).all(|i| (coarse[i] - fine[i]).abs() <= 2.5e-7);
    angular
        && (!range
            || (coarse[2] - fine[2]).abs()
                <= (1e-7 * fine[2].abs()).max(1e-12) + 16.0 * f64::EPSILON * radius / h)
}

/// Use nested, same-branch symmetric stencils, or a convergent one-sided
/// stencil at a branch boundary. Reuse the inner pair as the next outer pair.
/// A finite budget avoids claiming an unverified derivative at a singularity
/// or below the useful resolution of the sampled position model.
fn support_aware_rates(
    center: [f64; 3],
    check_range: bool,
    mut sample: impl FnMut(f64) -> Result<Option<[f64; 3]>>,
) -> Result<[f64; 3]> {
    // The central place was already acquired successfully. A side-epoch
    // coverage miss means that stencil is unavailable, not that the central
    // request is out of range. Other calculation/I/O failures still propagate.
    let mut sample = |offset| match sample(offset) {
        Err(error)
            if matches!(
                error.primary_error(),
                Error::EphemerisRange { .. }
                    | Error::SpkOutOfRange { .. }
                    | Error::EpochOutOfSegment { .. }
                    | Error::LebOutOfRange { .. }
            ) =>
        {
            Ok(None)
        }
        result => result,
    };
    let h = POSITION_RATE_STEP_DAYS;
    let mut best_ratio = f64::INFINITY;
    let mut converged = |coarse: [f64; 3], fine: [f64; 3], step: f64| {
        // Diagnostic only: the existing component-wise acceptance budget
        // remains the decision rule. A missing stencil has no finite ratio.
        let angular =
            ((coarse[0] - fine[0]).abs() / 2.5e-7).max((coarse[1] - fine[1]).abs() / 2.5e-7);
        let radial = if check_range {
            (coarse[2] - fine[2]).abs()
                / ((1e-7 * fine[2].abs()).max(1e-12) + 16.0 * f64::EPSILON * center[2] / step)
        } else {
            0.0
        };
        let ratio = angular.max(radial);
        if coarse.iter().chain(fine.iter()).all(|x| x.is_finite()) && ratio.is_finite() {
            best_ratio = best_ratio.min(ratio);
        }
        rates_converged(coarse, fine, check_range, center[2], step)
    };
    let mut outer = (sample(-2.0 * h)?, sample(2.0 * h)?);
    let mut previous = None;
    for level in 0..=10 {
        let step = h / (1u32 << level) as f64;
        let inner = (sample(-step)?, sample(step)?);
        if let (Some(a), Some(b), Some(c), Some(d)) = (inner.0, inner.1, outer.0, outer.1) {
            let fine = fourth_order_position_rates_at_step(a, b, c, d, step);
            if previous.is_some_and(|coarse| converged(coarse, fine, step)) {
                return Ok(fine);
            }
            previous = Some(fine);
        } else {
            previous = None;
        }
        outer = inner;
    }
    // At a boundary, compare two estimates on the same side and same branch.
    // Never use a broad one-sided stencil solely because its support exists.
    for sign in [-1.0, 1.0] {
        let mut previous = None;
        for level in 1..=10 {
            let step = h / (1u32 << level) as f64;
            let d = step * sign;
            if let (Some(a), Some(b), Some(c), Some(e)) = (
                sample(d)?,
                sample(2.0 * d)?,
                sample(3.0 * d)?,
                sample(4.0 * d)?,
            ) {
                let delta = |p: [f64; 3], i: usize| {
                    let value = p[i] - center[i];
                    if i == 0 {
                        (value + 180.0).rem_euclid(360.0) - 180.0
                    } else {
                        value
                    }
                };
                let fine = std::array::from_fn(|i| {
                    (48.0 * delta(a, i) - 36.0 * delta(b, i) + 16.0 * delta(c, i)
                        - 3.0 * delta(e, i))
                        / (12.0 * d)
                });
                if previous.is_some_and(|coarse| converged(coarse, fine, step)) {
                    return Ok(fine);
                }
                previous = Some(fine);
            } else {
                previous = None;
            }
        }
    }
    Err(Error::ConvergenceFailed {
        algorithm: "ASSIST angular-rate stencil (normalized residual)",
        iterations: 31,
        max_iterations: 31,
        tolerance: 1.0,
        last_value: best_ratio,
    })
}

/// Differentiate the same local position model without amplifying one-second
/// rounding or full-JD sample-spacing error. Units are deg/day, deg/day, AU/day.
#[cfg(test)]
fn fourth_order_position_rates(
    before: [f64; 3],
    after: [f64; 3],
    before2: [f64; 3],
    after2: [f64; 3],
) -> [f64; 3] {
    fourth_order_position_rates_at_step(before, after, before2, after2, POSITION_RATE_STEP_DAYS)
}

fn fourth_order_position_rates_at_step(
    before: [f64; 3],
    after: [f64; 3],
    before2: [f64; 3],
    after2: [f64; 3],
    h: f64,
) -> [f64; 3] {
    let longitude_delta = |next: f64, previous: f64| {
        let delta = next - previous;
        if delta > 180.0 {
            delta - 360.0
        } else if delta < -180.0 {
            delta + 360.0
        } else {
            delta
        }
    };
    [
        (8.0 * longitude_delta(after[0], before[0]) - longitude_delta(after2[0], before2[0]))
            / (12.0 * h),
        (8.0 * (after[1] - before[1]) - (after2[1] - before2[1])) / (12.0 * h),
        (8.0 * (after[2] - before[2]) - (after2[2] - before2[2])) / (12.0 * h),
    ]
}

/// Project an owned numerical state through a geometric observer.
/// See [`Session::assist_minor_position_from_state`] for units, corrections and limits.
pub fn assist_minor_sample(
    state: &PropagationResult,
    tt: f64,
    flags: i32,
    ephemeris: &dyn AssistMinorEphemeris,
) -> Result<[f64; 3]> {
    held_sample(state, tt, flags, ephemeris, None)
}

/// Geometric held-state ray and its TT tangent in the fixed orbital axes.
/// The central subtraction/rotation follows `held_sample` exactly.
fn true_held_ray(
    state: &PropagationResult,
    tt: f64,
    flags: i32,
    main: &Main<'_>,
) -> Result<CartesianState> {
    let mut position = [state.x, state.y, state.z];
    let mut velocity = [state.vx, state.vy, state.vz];
    if flags & FLG_HELCTR != 0 {
        return Ok(CartesianState { position, velocity });
    }
    let sun = main.sun_position(tt)?;
    let sun_rate =
        super::NativeMinorAssist::main_position_tt_rate(&main.session.ctx, SUN, tt, sun)?;
    if flags & FLG_BARYCTR != 0 {
        let shift = crate::spk::icrs_to_ecliptic_j2000(sun);
        let rate = crate::spk::icrs_to_ecliptic_j2000(sun_rate);
        for i in 0..3 {
            position[i] += shift[i];
            velocity[i] += rate[i];
        }
    } else {
        let earth = main.earth_position(tt)?;
        let earth_rate =
            super::NativeMinorAssist::earth_position_tt_rate(&main.session.ctx, tt, earth)?;
        let site = main.site(tt, flags)?;
        let earth = if let Some(site) = site {
            std::array::from_fn(|i| earth[i] + site.position[i])
        } else {
            earth
        };
        let site_rate = if site.is_some() {
            main.site_rate(tt)?
        } else {
            [0.0; 3]
        };
        let observer =
            crate::spk::icrs_to_ecliptic_j2000(std::array::from_fn(|i| earth[i] - sun[i]));
        let observer_rate = crate::spk::icrs_to_ecliptic_j2000(std::array::from_fn(|i| {
            earth_rate[i] + site_rate[i] - sun_rate[i]
        }));
        for i in 0..3 {
            position[i] -= observer[i];
            velocity[i] -= observer_rate[i];
        }
    }
    Ok(CartesianState { position, velocity })
}

// The standalone low-level projection has no site or deflector directory.
// A session's complete position path supplies both at each derivative sample.
fn held_sample(
    state: &PropagationResult,
    tt: f64,
    flags: i32,
    ephemeris: &dyn AssistMinorEphemeris,
    support: Option<(&Main<'_>, i32)>,
) -> Result<[f64; 3]> {
    let flags = crate::positions::resolve_center_flags(flags);
    let initial = [state.x, state.y, state.z];
    // Preserve state validation before any observer acquisition. All geometry
    // below stays in the orbital frame until the complete ray is available.
    crate::positions::cartesian_to_spherical_deg(initial)?;
    let mut ray = initial;
    if flags & FLG_BARYCTR != 0 {
        // The held state is heliocentric. For each emission sample lift it
        // to the SSB with the main Sun at that sample, in the same axes.
        let emission = |delay: f64| -> Result<[f64; 3]> {
            let sun = crate::spk::icrs_to_ecliptic_j2000(ephemeris.sun_position(tt - delay)?);
            let velocity = [state.vx, state.vy, state.vz];
            Ok(std::array::from_fn(|i| {
                (initial[i] - velocity[i] * delay) + sun[i]
            }))
        };
        ray = emission(0.0)?;
        if flags & FLG_TRUEPOS == 0 {
            for _ in 0..2 {
                ray = emission(magnitude(ray) / C_LIGHT_AU_DAY)?;
            }
        }
    } else if flags & FLG_HELCTR != 0 {
        if flags & FLG_TRUEPOS == 0 {
            let velocity = [state.vx, state.vy, state.vz];
            let mut light_time = 0.0;
            for _ in 0..2 {
                let delayed = std::array::from_fn(|i| initial[i] - velocity[i] * light_time);
                light_time = magnitude(delayed) / C_LIGHT_AU_DAY;
            }
            ray = std::array::from_fn(|i| initial[i] - velocity[i] * light_time);
        }
    } else {
        let velocity = [state.vx, state.vy, state.vz];
        let earth = ephemeris.earth_position(tt)?;
        let sun = ephemeris.sun_position(tt)?;
        let site = match support {
            Some((main, _)) => main.site(tt, flags)?,
            None => None,
        };
        let earth = if let Some(site) = site {
            std::array::from_fn(|i| earth[i] + site.position[i])
        } else {
            earth
        };
        let observer =
            crate::spk::icrs_to_ecliptic_j2000(std::array::from_fn(|i| earth[i] - sun[i]));
        ray = std::array::from_fn(|i| initial[i] - observer[i]);
        if flags & FLG_TRUEPOS == 0 {
            for _ in 0..2 {
                let light_time = magnitude(ray) / C_LIGHT_AU_DAY;
                let emission_sun = ephemeris.sun_position(tt - light_time)?;
                let displacement = crate::spk::icrs_to_ecliptic_j2000(std::array::from_fn(|i| {
                    emission_sun[i] - sun[i]
                }));
                ray = std::array::from_fn(|i| {
                    (initial[i] - velocity[i] * light_time) - observer[i] + displacement[i]
                });
            }
        }
        if let Some((main, body)) = support {
            if crate::positions::wants_deflection(flags, body, magnitude(ray) / C_LIGHT_AU_DAY)
                || (site.is_some() && flags & FLG_TRUEPOS == 0)
            {
                let inertial = crate::nbody::ecliptic_to_equatorial(ray);
                ray = crate::spk::icrs_to_ecliptic_j2000(
                    main.bend(inertial, earth, site, flags, body, tt)?,
                );
            }
        }
        if flags & (FLG_TRUEPOS | FLG_NOABERR) == 0 {
            let velocity = ephemeris.earth_velocity(tt)?;
            let velocity = if let Some(site) = site {
                std::array::from_fn(|i| velocity[i] + site.velocity[i])
            } else {
                velocity
            };
            let earth_velocity = crate::spk::icrs_to_ecliptic_j2000(velocity);
            ray = bradley_aberration(ray, earth_velocity);
        }
    }
    orbital_ray_place(ray, tt, flags)
}

/// Shared numerical-source frame boundary; the geometry has already finished.
fn orbital_ray_place(ray: [f64; 3], tt: f64, flags: i32) -> Result<[f64; 3]> {
    let [longitude, latitude, distance] =
        crate::positions::cartesian_to_spherical_deg(orbital_ray_in_engine_j2000(ray)?)?;
    let (mut longitude, latitude) =
        crate::hypothetical::precess_ecliptic_source_angles(longitude, latitude, J2000, tt)?;
    let sidereal_equatorial = flags & FLG_SIDEREAL != 0 && flags & FLG_EQUATORIAL != 0;
    if flags & (FLG_NONUT | FLG_J2000) == 0 && !sidereal_equatorial {
        longitude = (longitude + crate::erfa::nut06a(tt)?.0.to_degrees()).rem_euclid(360.0);
    }
    Ok([longitude, latitude, distance])
}

/// Re-express the complete orbital-frame ray in the output engine's J2000 basis.
///
/// PropagationResult uses the fixed orbital obliquity, while the frame tail
/// uses IAU 2006 J2000 obliquity. Their connecting rotation is mandatory for
/// every output frame. Applying it after geometry preserves the exact light-
/// time and aberration acquisitions; rotating only the target would mix bases.
fn orbital_ray_in_engine_j2000([x, y, z]: [f64; 3]) -> Result<[f64; 3]> {
    let orbital_obliquity = crate::nbody::ECLIPTIC_J2000_OBLIQUITY_DEG;
    let engine_obliquity = crate::positions::mean_obliquity_iau2006_deg(J2000)?;
    let (sin_delta, cos_delta) = (orbital_obliquity - engine_obliquity)
        .to_radians()
        .sin_cos();
    Ok([
        x,
        y * cos_delta - z * sin_delta,
        y * sin_delta + z * cos_delta,
    ])
}

/// Two finite light-time updates on a barycentric trajectory, in AU/TT day.
/// Source offsets are relative to reception, avoiding a rounded full-JD delay.
/// The observer stays at reception; its velocity is its actual TT derivative.
fn finite_emission_ray(
    central: CartesianState,
    observer: CartesianState,
    emission: &mut dyn FnMut(f64) -> Result<CartesianState>,
    want_rate: bool,
) -> Result<CartesianState> {
    let mut delay = 0.0;
    let mut delay_rate = 0.0;
    let mut ray = CartesianState {
        position: [0.0; 3],
        velocity: [0.0; 3],
    };
    for step in 0..=2 {
        let target = if step == 0 {
            central
        } else {
            emission(-delay)?
        };
        ray.position = std::array::from_fn(|i| target.position[i] - observer.position[i]);
        for value in ray.position {
            if !value.is_finite() {
                return Err(Error::NonFiniteArgument { value });
            }
        }
        if want_rate {
            ray.velocity = std::array::from_fn(|i| {
                target.velocity[i] * (1.0 - delay_rate) - observer.velocity[i]
            });
            for value in ray.velocity {
                if !value.is_finite() {
                    return Err(Error::NonFiniteArgument { value });
                }
            }
        }
        #[cfg(test)]
        crate::nbody::owned_input_observations::note(|| {
            serde_json::json!({
                "kind":"finite_iterate","step":step,"delay":delay,"delay_rate":delay_rate,
                "target":crate::nbody::owned_input_observations::pv(target),
                "observer":crate::nbody::owned_input_observations::pv(observer),
                "ray":crate::nbody::owned_input_observations::pv(ray),"want_rate":want_rate
            })
        });
        let radius = magnitude(ray.position);
        if want_rate && radius == 0.0 {
            return Err(Error::MathDomain { value: radius });
        }
        if step < 2 {
            delay = radius / C_LIGHT_AU_DAY;
            if want_rate {
                delay_rate = ray
                    .position
                    .iter()
                    .zip(ray.velocity)
                    .map(|(p, v)| p / radius * v)
                    .sum::<f64>()
                    / C_LIGHT_AU_DAY;
            }
        }
    }
    Ok(ray)
}

fn magnitude([x, y, z]: [f64; 3]) -> f64 {
    (x * x + y * y + z * z).sqrt()
}

/// Derivative of the heliocentric range, AU/day, under the local linear state.
///
/// For a light-time iterate `L`, the ray is `q = p - v L` and its derivative
/// is `q' = v (1 - L')`. Thus the next delay satisfies
/// `L_next' = (q · q') / (c |q|)`. The same two delay updates used by the
/// position calculation are differentiated here. Precession and nutation are
/// rotations and do not change range. A moving state at the origin has no
/// defined norm derivative; the stationary origin has derivative zero.
#[cfg(test)]
fn heliocentric_radial_velocity(state: &PropagationResult, apparent: bool) -> Result<f64> {
    heliocentric_radial_velocity_with_acceleration(state, None, apparent)
}

/// Differentiate q=p-vL as q'=v-aL-vL', including the changing target velocity.
/// Zero acceleration retains the declared linear model and its old arithmetic.
fn heliocentric_radial_velocity_with_acceleration(
    state: &PropagationResult,
    acceleration: Option<[f64; 3]>,
    apparent: bool,
) -> Result<f64> {
    let position = [state.x, state.y, state.z];
    let velocity = [state.vx, state.vy, state.vz];
    let mut delay = 0.0;
    let mut delay_rate = 0.0;
    let iterations = if apparent { 2 } else { 0 };
    for step in 0..=iterations {
        let ray: [f64; 3] = std::array::from_fn(|i| position[i] - velocity[i] * delay);
        let radius = magnitude(ray);
        if radius == 0.0 {
            return if velocity == [0.0; 3] {
                Ok(0.0)
            } else {
                Err(Error::ZeroVectorToSpherical)
            };
        }
        let numerator = (ray[0] * velocity[0] + ray[1] * velocity[1] + ray[2] * velocity[2])
            * (1.0 - delay_rate);
        let numerator = if let Some(acceleration) = acceleration {
            numerator
                - (ray[0] * acceleration[0] + ray[1] * acceleration[1] + ray[2] * acceleration[2])
                    * delay
        } else {
            numerator
        };
        let radial = numerator / radius;
        if step == iterations {
            return Ok(radial);
        }
        delay = radius / C_LIGHT_AU_DAY;
        delay_rate = radial / C_LIGHT_AU_DAY;
    }
    unreachable!("the last delay iteration returns its derivative")
}

/// First-order Bradley aberration, with velocities in AU/day.
fn bradley_aberration(position: [f64; 3], velocity: [f64; 3]) -> [f64; 3] {
    let distance = magnitude(position);
    if distance < 1e-30 {
        return position;
    }
    let direction = position.map(|v| v / distance);
    let norm = magnitude(direction);
    let displacement = if norm < 1e-30 {
        [0.0; 3]
    } else {
        let unit = direction.map(|v| v / norm);
        let beta = velocity.map(|v| v / C_LIGHT_AU_DAY);
        let dot = unit[0] * beta[0] + unit[1] * beta[1] + unit[2] * beta[2];
        std::array::from_fn(|i| beta[i] - dot * unit[i])
    };
    let adjusted: [f64; 3] = std::array::from_fn(|i| direction[i] + displacement[i]);
    let norm = magnitude(adjusted);
    if norm < 1e-30 {
        return position;
    }
    adjusted.map(|v| v / norm * distance)
}

#[cfg(test)]
#[path = "assist_minor_data_tests.rs"]
mod data_tests;

#[cfg(test)]
#[path = "fast_arc_projection_capture.rs"]
mod fast_arc_projection_capture;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::nbody::CartesianState;
    use std::cell::RefCell;
    use std::sync::atomic::{AtomicUsize, Ordering};
    // This optional capture records Unix inode/time fingerprints. Portable
    // integration and numerical contract tests remain enabled on every OS.
    #[cfg(unix)]
    #[test]
    #[ignore = "three actual owned ASSIST requests; explicit immutable inputs/output required"]
    fn capture_runtime_n16_owned_inputs() {
        use serde_json::{Value, json};
        use sha2::{Digest, Sha256};
        use std::collections::BTreeMap;
        use std::io::{Read, Write};
        use std::path::{Path, PathBuf};

        fn fingerprint(path: &Path) -> Value {
            use std::os::unix::fs::MetadataExt;
            let stat = || {
                let m = std::fs::metadata(path).unwrap();
                json!([
                    m.dev(),
                    m.ino(),
                    m.len(),
                    m.mtime(),
                    m.mtime_nsec(),
                    m.ctime(),
                    m.ctime_nsec()
                ])
            };
            let before = stat();
            let mut file = std::fs::File::open(path).unwrap();
            let mut digest = Sha256::new();
            let mut buffer = [0_u8; 65536];
            loop {
                let count = file.read(&mut buffer).unwrap();
                if count == 0 {
                    break;
                }
                digest.update(&buffer[..count]);
            }
            assert_eq!(before, stat());
            json!({"sha256":digest.finalize().iter().map(|byte|format!("{byte:02x}")).collect::<String>(),"stat":before})
        }
        fn word(value: &Value) -> String {
            format!("{:016x}", value.as_f64().unwrap().to_bits())
        }
        let current_input = std::env::var_os("LIBEPHEMERIS_ERIS_CURRENT_INPUT")
            .map(|input| (input, 0))
            .or_else(|| {
                std::env::var_os("LIBEPHEMERIS_CURATED_CURRENT_INPUT").map(|input| (input, 1))
            })
            .or_else(|| {
                std::env::var_os("LIBEPHEMERIS_BENNU_CURRENT_INPUT").map(|input| (input, 2))
            });
        if let Some((current_input, scope_kind)) = current_input {
            let curated = scope_kind == 1;
            let bennu = scope_kind == 2;
            // A separate current four-request scope. The historical three-call
            // input and every original word guard below remain unchanged.
            let input = PathBuf::from(current_input);
            let identity = fingerprint(&input);
            assert_eq!(
                identity["sha256"].as_str().unwrap(),
                std::env::var(match scope_kind {
                    1 => "LIBEPHEMERIS_CURATED_CURRENT_SHA256",
                    2 => "LIBEPHEMERIS_BENNU_CURRENT_SHA256",
                    _ => "LIBEPHEMERIS_ERIS_CURRENT_SHA256",
                })
                .unwrap()
            );
            let packet: Value =
                serde_json::from_reader(std::fs::File::open(&input).unwrap()).unwrap();
            let selected = packet["rows"].as_array().unwrap();
            let expected_calls = match scope_kind {
                1 => 25,
                2 => 2,
                _ => 4,
            };
            assert_eq!(selected.len(), expected_calls);
            let config = &selected[0]["request"]["config"];
            assert!(
                selected
                    .iter()
                    .all(|row| row["request"]["config"] == *config)
            );
            assert_eq!(
                std::env::var_os("ASSIST_DIR").map(PathBuf::from),
                Some(PathBuf::from(config["assist_dir"].as_str().unwrap()))
            );
            assert_eq!(
                std::env::var_os("HOME").map(PathBuf::from),
                Some(PathBuf::from(config["assist_home"].as_str().unwrap()))
            );
            let scope: std::collections::BTreeSet<_> = selected
                .iter()
                .map(|row| {
                    let request = &row["request"];
                    assert_eq!(request["kwargs"], json!({}));
                    assert_eq!(request["args"][0], 2451545.0);
                    let body = request["args"][1].as_i64().unwrap();
                    if curated {
                        assert!(matches!(
                            body,
                            18 | 19
                                | 146472
                                | 100482
                                | 60000
                                | 109942
                                | 10704
                                | 10052
                                | 10016
                                | 11221
                                | 11566
                                | 11685
                                | 10055
                                | 35143
                                | 172173
                        ));
                        assert_eq!(request["function"], "calc");
                        assert!(matches!(request["args"][2].as_i64().unwrap(), 258 | 266));
                    } else if bennu {
                        assert_eq!(body, 111955);
                        assert_eq!(request["function"], "calc");
                        assert!(matches!(request["args"][2].as_i64().unwrap(), 258 | 266));
                    } else {
                        assert_eq!(body, 146199);
                    }
                    (
                        request["function"].as_str().unwrap(),
                        body,
                        request["args"][2].as_i64().unwrap(),
                    )
                })
                .collect();
            assert_eq!(scope.len(), expected_calls);
            if !curated && !bennu {
                assert_eq!(
                    scope,
                    [
                        ("calc", 146199, 258),
                        ("calc", 146199, 266),
                        ("calc_ut", 146199, 258),
                        ("calc_ut", 146199, 266)
                    ]
                    .into_iter()
                    .collect()
                );
            }
            let mut paths = BTreeMap::new();
            for source in packet["inputs"].as_object().unwrap().values() {
                let path = PathBuf::from(source["path"].as_str().unwrap());
                let actual = fingerprint(&path);
                assert_eq!(actual["sha256"], source["sha256"]);
                assert_eq!(actual["stat"][2], source["bytes"]);
                paths.insert(path, actual);
            }
            let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
            let mut source_paths: Vec<_> = [
                "src/runtime/api/assist_minor.rs",
                "src/runtime/api/nbody_minor.rs",
                "src/bodies/nbody.rs",
                "src/bodies/nbody/source.rs",
                "src/positions/main_owner.rs",
                "src/providers/spk/reader.rs",
                "src/providers/spk/positional.rs",
                "src/providers/spk/evaluation.rs",
                "src/providers/spk/mod.rs",
            ]
            .map(|path| root.join(path))
            .into_iter()
            .collect();
            source_paths.push(std::env::current_exe().unwrap());
            let sources: BTreeMap<_, _> = source_paths
                .iter()
                .map(|path| (path.clone(), fingerprint(path)))
                .collect();
            let runtime = crate::config::Runtime::default();
            runtime.set_network_policy(Some("sealed")).unwrap();
            runtime.set_auto_spk_download(Some(false));
            runtime.set_iers_auto_download(Some(false));
            runtime
                .set_precision_tier(config["tier"].as_str().unwrap())
                .unwrap();
            runtime.set_calc_mode(config["mode"].as_str()).unwrap();
            runtime.set_iers_delta_t_enabled(config["iers_delta_t_enabled"].as_bool());
            runtime.set_delta_t_userdef(config["delta_t_userdef"].as_f64());
            runtime.set_strict_precision(config["strict_precision"].as_bool());
            runtime.set_ephe_path(Some(PathBuf::from(config["ephe_path"].as_str().unwrap())));
            runtime.set_ephemeris_file(config["ephemeris_file"].as_str().unwrap());
            let mut rows = Vec::new();
            for saved in selected {
                let request = &saved["request"];
                let args = request["args"].as_array().unwrap();
                let observation = crate::nbody::owned_input_observations::Scope::enter();
                let spk_scope = crate::positions::context_serving::hypothetical_support_observations::ObservationGuard::enter(None, Vec::new());
                let trace = crate::trace::start_session();
                let call = if request["function"] == "calc" {
                    runtime.calc(
                        args[0].as_f64().unwrap(),
                        args[1].as_i64().unwrap() as i32,
                        args[2].as_i64().unwrap() as i32,
                    )
                } else {
                    runtime.calc_ut(
                        args[0].as_f64().unwrap(),
                        args[1].as_i64().unwrap() as i32,
                        args[2].as_i64().unwrap() as i32,
                    )
                };
                let providers = crate::trace::get_trace_results();
                let trace_reset = trace.reset();
                let events = observation.finish();
                let auxiliary_spk_reads = spk_scope.finish();
                let mut row = saved.clone();
                row["events"] = json!(events);
                row["auxiliary_spk_reads"] = json!(auxiliary_spk_reads);
                row["providers"] = json!(providers);
                row["trace_reset"] = json!(trace_reset);
                match call {
                    Ok(value) => {
                        let actual = value.values.map(|v| format!("{:016x}", v.to_bits()));
                        let expected: Vec<_> = saved["native_result"][0]
                            .as_array()
                            .unwrap()
                            .iter()
                            .map(word)
                            .collect();
                        row["result"] = json!([value.values, value.returned_flags]);
                        row["actual_words"] = json!(actual);
                        row["expected_words"] = json!(expected);
                        row["exact_public_result"] = json!(
                            actual.as_slice() == expected.as_slice()
                                && value.returned_flags as i64
                                    == saved["native_result"][1].as_i64().unwrap()
                        );
                    }
                    Err(error) => {
                        row["error"] = json!(format!("{error:?}"));
                        row["exact_public_result"] = json!(false);
                    }
                }
                rows.push(row);
            }
            let after: BTreeMap<_, _> = paths
                .keys()
                .map(|path| (path.clone(), fingerprint(path)))
                .collect();
            let sources_after: BTreeMap<_, _> = source_paths
                .iter()
                .map(|path| (path.clone(), fingerprint(path)))
                .collect();
            let complete = paths == after
                && sources == sources_after
                && fingerprint(&input) == identity
                && rows
                    .iter()
                    .all(|row| row["exact_public_result"] == true && row["trace_reset"] == true);
            let result = json!({"complete":complete,"actual_calls":expected_calls,"rows":rows,
                "input":input,"input_identity":identity,"inputs_before":paths,"inputs_after":after,
                "sources_before":sources,"sources_after":sources_after,
                "ordinary_native_binary_sha256":packet["ordinary_native_binary_sha256"],
                "clock_probe_binary_sha256":packet["clock_probe_binary_sha256"],
                "public_qualified":false});
            let output = std::env::var_os("LIBEPHEMERIS_N16_OWNED_CAPTURE").unwrap();
            let mut file = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(output)
                .unwrap();
            serde_json::to_writer_pretty(&mut file, &result).unwrap();
            file.write_all(b"\n").unwrap();
            assert!(
                complete,
                "four current Eris requests failed original full-word/input guards"
            );
            return;
        }
        let input = PathBuf::from(
            std::env::var_os("LIBEPHEMERIS_N16_OWNED_SERIAL").expect("serial capture"),
        );
        let output =
            PathBuf::from(std::env::var_os("LIBEPHEMERIS_N16_OWNED_CAPTURE").expect("new output"));
        let serial_identity = fingerprint(&input);
        assert_eq!(
            serial_identity["sha256"],
            "dae2e1f86a0c6113d28e488ea977234f74fcc05b7e310c12e8f1872cba81e9b2"
        );
        let serial: Value = serde_json::from_reader(std::fs::File::open(&input).unwrap()).unwrap();
        assert_eq!(serial["complete"], true);
        assert_eq!(serial["calls"], 7);
        assert_eq!(serial["identities_before"], serial["identities_after"]);
        assert_eq!(
            serial["extension_after"]["sha256"],
            "38770e88e60eab058c890a3a18fe9a40aab5996b221635eee6ad197ac5ba232a"
        );
        let selected: Vec<_> = serial["rows"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|row| {
                let args = row["args"].as_array().unwrap();
                matches!(
                    (args[1].as_i64().unwrap(), args[2].as_i64().unwrap()),
                    (19, 266) | (10016, 258) | (10016, 266)
                )
            })
            .collect();
        assert_eq!(selected.len(), 3);
        let config = &selected[0]["config"];
        assert!(selected.iter().all(|r| r["config"] == *config
            && r["function"] == "calc"
            && r["kwargs"] == json!({})));
        assert_eq!(
            std::env::var_os("ASSIST_DIR").map(PathBuf::from),
            Some(PathBuf::from(config["assist_dir"].as_str().unwrap()))
        );
        let mut paths = BTreeMap::new();
        for source in selected[0]["inputs"].as_object().unwrap().values() {
            let path = PathBuf::from(source["path"].as_str().unwrap());
            let identity = fingerprint(&path);
            assert_eq!(identity["sha256"], source["sha256"]);
            paths.insert(path, identity);
        }
        let runtime = crate::config::Runtime::default();
        runtime.set_network_policy(Some("sealed")).unwrap();
        runtime.set_auto_spk_download(Some(false));
        runtime.set_iers_auto_download(Some(false));
        runtime
            .set_precision_tier(config["tier"].as_str().unwrap())
            .unwrap();
        runtime.set_calc_mode(config["mode"].as_str()).unwrap();
        runtime.set_iers_delta_t_enabled(config["iers_delta_t_enabled"].as_bool());
        runtime.set_delta_t_userdef(config["delta_t_userdef"].as_f64());
        runtime.set_strict_precision(config["strict_precision"].as_bool());
        runtime.set_ephe_path(Some(PathBuf::from(config["ephe_path"].as_str().unwrap())));
        runtime.set_ephemeris_file(config["ephemeris_file"].as_str().unwrap());
        let mut rows = Vec::new();
        for saved in selected {
            let args = saved["args"].as_array().unwrap();
            let scope = crate::nbody::owned_input_observations::Scope::enter();
            let spk_scope = crate::positions::context_serving::hypothetical_support_observations::ObservationGuard::enter(None, Vec::new());
            let trace = crate::trace::start_session();
            let result = runtime.calc(
                args[0].as_f64().unwrap(),
                args[1].as_i64().unwrap() as i32,
                args[2].as_i64().unwrap() as i32,
            );
            let providers = crate::trace::get_trace_results();
            let trace_reset = trace.reset();
            let events = scope.finish();
            let auxiliary_spk_reads = spk_scope.finish();
            let mut row = json!({"id":saved["id"],"function":"calc","args":args,"events":events,
                             "auxiliary_spk_reads":auxiliary_spk_reads,"providers":providers,"trace_reset":trace_reset});
            match result {
                Ok(value) => {
                    let actual = value.values.map(|v| format!("{:016x}", v.to_bits()));
                    let expected: Vec<_> = saved["result"][0]
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(word)
                        .collect();
                    row["result"] = json!([value.values, value.returned_flags]);
                    row["actual_words"] = json!(actual);
                    row["expected_words"] = json!(expected);
                    row["exact_public_result"] = json!(
                        actual.as_slice() == expected.as_slice()
                            && value.returned_flags as i64 == saved["result"][1].as_i64().unwrap()
                    );
                }
                Err(error) => {
                    row["error"] = json!(format!("{error:?}"));
                    row["exact_public_result"] = json!(false);
                }
            }
            rows.push(row);
        }
        let after: BTreeMap<_, _> = paths
            .keys()
            .map(|path| (path.clone(), fingerprint(path)))
            .collect();
        let complete = paths == after
            && fingerprint(&input) == serial_identity
            && rows
                .iter()
                .all(|r| r["exact_public_result"] == true && r["trace_reset"] == true);
        let result = json!({"complete":complete,"actual_calls":3,"rows":rows,
                        "serial_capture":input,"serial_identity":serial_identity,
                        "inputs_before":paths,"inputs_after":after,
                        "public_qualified":false,"rigorous_error_bound":null});
        let mut file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(output)
            .unwrap();
        serde_json::to_writer_pretty(&mut file, &result).unwrap();
        file.write_all(b"\n").unwrap();
        assert!(
            complete,
            "preserved output does not match original 387 serial capture"
        );
    }

    fn state() -> PropagationResult {
        PropagationResult::from_state(
            CartesianState {
                position: [2.0, 0.0, 0.0],
                velocity: [0.0, 0.01, 0.0],
            },
            J2000,
        )
        .unwrap()
    }
    #[test]
    fn complete_j2000_frame_preserves_fast_arc_kinematic_derivative() {
        struct Supplier(PropagationResult);
        impl MinorAssistAcquisition for Supplier {
            fn contains(&self, _: i32) -> Result<bool> {
                Ok(true)
            }
            fn available(&self) -> Result<bool> {
                Ok(true)
            }
            fn state_at(&self, _: i32, _: f64) -> Result<PropagationResult> {
                Ok(self.0)
            }
        }
        // Raw heliocentric PV from the observed fast-arc failure. Its fixed
        // orbital ecliptic differs from the output's IAU 2006 J2000 ecliptic.
        // Apply the constant basis change to both P and V before evaluating
        // the exact Cartesian-to-spherical kinematic identity. No neighbouring
        // epoch or fitted correction participates in this reference.
        let epoch = 2460311.5;
        let position = [-1.0517507657155696, 0.40478519300293, 0.03189628032597022];
        let velocity = [
            -0.0021599040146951477,
            -0.01722746538710307,
            -0.00011703341743518007,
        ];
        let supplier = Supplier(
            PropagationResult::from_state(CartesianState { position, velocity }, epoch).unwrap(),
        );
        let session = Session::from_context(crate::context::EphemerisContext::new());
        let flags = FLG_HELCTR | FLG_TRUEPOS | FLG_J2000 | FLG_NONUT | FLG_SPEED;
        let output = session
            .assist_minor_inertial_ecliptic(&supplier, 35143, epoch, flags)
            .unwrap();
        let (sin_orbital, cos_orbital) = crate::nbody::ECLIPTIC_J2000_OBLIQUITY_DEG
            .to_radians()
            .sin_cos();
        let (sin_output, cos_output) = crate::positions::mean_obliquity_iau2006_deg(J2000)
            .unwrap()
            .to_radians()
            .sin_cos();
        // Independently compose orbital ecliptic -> ICRF -> output ecliptic,
        // rather than reusing the production complete-ray bridge.
        let in_output_basis = |[x, y, z]: [f64; 3]| {
            let equatorial_y = y * cos_orbital - z * sin_orbital;
            let equatorial_z = y * sin_orbital + z * cos_orbital;
            [
                x,
                equatorial_y * cos_output + equatorial_z * sin_output,
                -equatorial_y * sin_output + equatorial_z * cos_output,
            ]
        };
        let [x, y, z] = in_output_basis(position);
        let [vx, vy, vz] = in_output_basis(velocity);
        let rho = x.hypot(y);
        let latitude_rate =
            ((rho * vz - z * (x * vx + y * vy) / rho) / (rho * rho + z * z)).to_degrees();
        let bound = latitude_rate.abs() * 1e-6;
        assert!(
            (output[4] - latitude_rate).abs() <= bound,
            "output latitude rate={} deg/day, invariant={latitude_rate} deg/day, bound={bound}",
            output[4]
        );
        let old = session
            .assist_minor_ecliptic(&supplier, 35143, epoch, flags)
            .unwrap();
        let old =
            crate::positions::horizons_output::local_convert(old, epoch, flags, false).unwrap();
        assert!((old[4] - latitude_rate).abs() > bound);
        assert_eq!(output[..3], old[..3]);
        let no_speed = session
            .assist_minor_inertial_ecliptic(&supplier, 35143, epoch, flags & !FLG_SPEED)
            .unwrap();
        assert_eq!(no_speed[..3], output[..3]);
        assert!(no_speed[3..].iter().all(|rate| rate.to_bits() == 0));
    }

    #[test]
    fn apparent_kinematics_are_acquired_once_and_not_requested_for_geometric_positions() {
        struct Supplier {
            pv: AtomicUsize,
            kinematics: AtomicUsize,
        }
        impl MinorAssistAcquisition for Supplier {
            fn contains(&self, _: i32) -> Result<bool> {
                Ok(true)
            }
            fn available(&self) -> Result<bool> {
                Ok(true)
            }
            fn state_at(&self, _: i32, _: f64) -> Result<PropagationResult> {
                self.pv.fetch_add(1, Ordering::Relaxed);
                Ok(state())
            }
            fn state_with_acceleration_at(
                &self,
                _: i32,
                _: f64,
            ) -> Result<(PropagationResult, Option<[f64; 3]>)> {
                self.kinematics.fetch_add(1, Ordering::Relaxed);
                Ok((state(), Some([0.0; 3])))
            }
        }
        let supplier = Supplier {
            pv: AtomicUsize::new(0),
            kinematics: AtomicUsize::new(0),
        };
        let session = Session::from_context(crate::context::EphemerisContext::new());
        for flags in [
            FLG_HELCTR | FLG_SPEED,
            FLG_HELCTR,
            FLG_HELCTR | FLG_TRUEPOS | FLG_SPEED,
        ] {
            session
                .assist_minor_ecliptic(&supplier, 17, J2000, flags)
                .unwrap();
        }
        assert_eq!(supplier.kinematics.load(Ordering::Relaxed), 1);
        assert_eq!(supplier.pv.load(Ordering::Relaxed), 2);
    }

    #[test]
    fn invalid_supplied_acceleration_is_an_error_not_a_linear_model_retry() {
        struct Supplier;
        impl MinorAssistAcquisition for Supplier {
            fn contains(&self, _: i32) -> Result<bool> {
                Ok(true)
            }
            fn available(&self) -> Result<bool> {
                Ok(true)
            }
            fn state_at(&self, _: i32, _: f64) -> Result<PropagationResult> {
                Ok(state())
            }
            fn state_with_acceleration_at(
                &self,
                _: i32,
                _: f64,
            ) -> Result<(PropagationResult, Option<[f64; 3]>)> {
                Ok((state(), Some([f64::NAN, 0.0, 0.0])))
            }
        }
        let session = Session::from_context(crate::context::EphemerisContext::new());
        assert!(matches!(
            session.assist_minor_ecliptic(&Supplier, 17, J2000, FLG_HELCTR | FLG_SPEED),
            Err(Error::NonFiniteArgument { .. })
        ));
    }

    #[test]
    fn circular_apparent_range_has_exactly_zero_derivative_with_its_acceleration() {
        let epoch = J2000;
        let state = PropagationResult::from_state(
            CartesianState {
                position: [1.0, 0.0, 0.0],
                velocity: [0.0, 1.0, 0.0],
            },
            epoch,
        )
        .unwrap();
        // p(t)=(cos t,sin t,0), v(t)=(-sin t,cos t,0). Both
        // light-time updates have constant norm, so the apparent range is
        // constant too. Holding v fixed instead introduces a false range rate.
        let acceleration = Some([-1.0, 0.0, 0.0]);
        assert_eq!(
            heliocentric_radial_velocity_with_acceleration(&state, acceleration, true).unwrap(),
            0.0
        );
        assert_ne!(heliocentric_radial_velocity(&state, true).unwrap(), 0.0);
        let local = shifted_kinematic_state(state, acceleration, epoch + 0.125).unwrap();
        assert_eq!(
            [local.x, local.y, local.z],
            [1.0 - 0.5 * 0.125 * 0.125, 0.125, 0.0]
        );
        assert_eq!([local.vx, local.vy, local.vz], [-0.125, 1.0, 0.0]);
        assert_eq!(
            shifted_kinematic_state(state, None, epoch + 0.125).unwrap(),
            state.shifted(epoch + 0.125).unwrap()
        );
    }

    #[test]
    fn analytic_range_derivative_has_radial_and_tangent_invariants() {
        let radial = PropagationResult::from_state(
            CartesianState {
                position: [3.0, 4.0, 12.0],
                velocity: [0.3, 0.4, 1.2],
            },
            J2000,
        )
        .unwrap();
        assert!((heliocentric_radial_velocity(&radial, false).unwrap() - 1.3).abs() < 1e-14);
        let tangent = state();
        assert_eq!(heliocentric_radial_velocity(&tangent, false).unwrap(), 0.0);
        let speed = 1.3;
        let beta = speed / C_LIGHT_AU_DAY;
        let delayed = speed * (1.0 - beta + beta * beta);
        assert!((heliocentric_radial_velocity(&radial, true).unwrap() - delayed).abs() < 1e-14);
    }
    struct Observer;
    impl AssistMinorEphemeris for Observer {
        fn earth_position(&self, _: f64) -> Result<[f64; 3]> {
            Ok([1.0, 0.0, 0.0])
        }
        fn sun_position(&self, _: f64) -> Result<[f64; 3]> {
            Ok([0.0; 3])
        }
        fn earth_velocity(&self, _: f64) -> Result<[f64; 3]> {
            Ok([0.0, 0.01, 0.0])
        }
    }

    #[derive(Default)]
    struct RecordingObserver {
        reads: RefCell<Vec<(&'static str, f64)>>,
        fail: Option<&'static str>,
    }

    impl RecordingObserver {
        fn read(&self, kind: &'static str, tt: f64, value: [f64; 3]) -> Result<[f64; 3]> {
            self.reads.borrow_mut().push((kind, tt));
            if self.fail == Some(kind) {
                return Err(Error::SpkBodyNotFound { target: 399 });
            }
            Ok(value)
        }
    }

    impl AssistMinorEphemeris for RecordingObserver {
        fn earth_position(&self, tt: f64) -> Result<[f64; 3]> {
            self.read("earth", tt, [0.0, 1.0, 0.0])
        }
        fn sun_position(&self, tt: f64) -> Result<[f64; 3]> {
            self.read("sun", tt, [0.0; 3])
        }
        fn earth_velocity(&self, tt: f64) -> Result<[f64; 3]> {
            self.read("velocity", tt, [0.0; 3])
        }
    }

    #[test]
    fn true_position_uses_the_geometric_earth_minus_sun_observer() {
        let value =
            assist_minor_sample(&state(), J2000, FLG_TRUEPOS | FLG_NONUT, &Observer).unwrap();
        assert!(
            value[0].abs() < 1e-10 && value[1].abs() < 1e-10,
            "{value:?}"
        );
        assert!((value[2] - 1.0).abs() < 1e-14, "{value:?}");
    }
    #[test]
    fn barycentric_held_state_uses_only_sun_at_emission() {
        struct SunOnly {
            reads: RefCell<Vec<f64>>,
        }
        impl AssistMinorEphemeris for SunOnly {
            fn earth_position(&self, _: f64) -> Result<[f64; 3]> {
                panic!("SSB has no Earth observer")
            }
            fn earth_velocity(&self, _: f64) -> Result<[f64; 3]> {
                panic!("SSB has no annual aberration")
            }
            fn sun_position(&self, tt: f64) -> Result<[f64; 3]> {
                self.reads.borrow_mut().push(tt);
                Ok([0.5 + 0.003 * (tt - J2000), 0.0, 0.0])
            }
        }
        let observer = SunOnly {
            reads: RefCell::new(Vec::new()),
        };
        let state = PropagationResult::from_state(
            CartesianState {
                position: [2.0, 0.0, 0.0],
                velocity: [0.01, 0.0, 0.0],
            },
            J2000,
        )
        .unwrap();
        let flags = FLG_BARYCTR | FLG_NONUT;
        let geometric = assist_minor_sample(&state, J2000, flags | FLG_TRUEPOS, &observer).unwrap();
        assert!((geometric[2] - 2.5).abs() < 1e-14);
        assert_eq!(*observer.reads.borrow(), vec![J2000]);
        observer.reads.borrow_mut().clear();
        let apparent = assist_minor_sample(&state, J2000, flags, &observer).unwrap();
        let beta = 0.013 / C_LIGHT_AU_DAY;
        assert!((apparent[2] - 2.5 * (1.0 - beta + beta * beta)).abs() < 3e-12);
        let reads = observer.reads.borrow();
        assert_eq!(reads.len(), 3);
        assert_eq!(reads[0], J2000);
        assert!(reads[1] < reads[2] && reads[2] < J2000);
    }

    #[test]
    fn coincident_observers_share_retarded_barycentric_ray() {
        struct MovingSun;
        impl AssistMinorEphemeris for MovingSun {
            fn earth_position(&self, _: f64) -> Result<[f64; 3]> {
                Ok([0.0; 3])
            }
            fn earth_velocity(&self, _: f64) -> Result<[f64; 3]> {
                Ok([0.0; 3])
            }
            fn sun_position(&self, tt: f64) -> Result<[f64; 3]> {
                Ok([(tt - J2000) * 1e-5, 0.0, 0.0])
            }
        }
        let state = PropagationResult::from_state(
            CartesianState {
                position: [10.0, 0.0, 0.0],
                velocity: [0.0; 3],
            },
            J2000,
        )
        .unwrap();
        for flags in [FLG_NOABERR, FLG_TRUEPOS] {
            let a = assist_minor_sample(&state, J2000, flags, &MovingSun).unwrap();
            let b = assist_minor_sample(&state, J2000, flags | FLG_BARYCTR, &MovingSun).unwrap();
            assert_eq!(a, b);
        }
    }

    #[test]
    fn heliocentric_true_position_keeps_the_initial_geometric_radius() {
        let value = assist_minor_sample(
            &state(),
            J2000,
            FLG_HELCTR | FLG_TRUEPOS | FLG_NONUT,
            &Observer,
        )
        .unwrap();
        assert!(
            value[0].abs() < 1e-10 && value[1].abs() < 1e-10,
            "{value:?}"
        );
        assert!((value[2] - 2.0).abs() < 1e-14, "{value:?}");
    }

    #[test]
    fn orbital_basis_roundtrip_recovers_closed_icrf_position_and_velocity() {
        struct Supplier(AtomicUsize);
        impl MinorAssistAcquisition for Supplier {
            fn contains(&self, _: i32) -> Result<bool> {
                Ok(true)
            }
            fn available(&self) -> Result<bool> {
                Ok(true)
            }
            fn state_at(&self, _: i32, tt: f64) -> Result<PropagationResult> {
                self.0.fetch_add(1, Ordering::Relaxed);
                // A known ICRF state expressed in the documented public
                // orbital frame, independently of the output-frame helper.
                PropagationResult::from_state(
                    CartesianState {
                        position: crate::spk::icrs_to_ecliptic_j2000([0.0, 2.0, 0.0]),
                        velocity: crate::spk::icrs_to_ecliptic_j2000([0.01, 0.02, 0.03]),
                    },
                    tt,
                )
            }
        }
        let session = Session::from_context(crate::context::EphemerisContext::new());
        let supplier = Supplier(AtomicUsize::new(0));
        let value = session
            .assist_minor_equatorial(
                &supplier,
                crate::constants::CERES,
                J2000,
                FLG_HELCTR | FLG_TRUEPOS | FLG_J2000 | FLG_SPEED | crate::constants::FLG_ICRS,
            )
            .unwrap();
        assert_eq!(supplier.0.load(Ordering::Relaxed), 1);
        assert!((value[0] - 90.0).abs() < 1e-10, "{value:?}");
        assert!(value[1].abs() < 1e-10, "{value:?}");
        assert!((value[2] - 2.0).abs() < 1e-14, "{value:?}");
        // At p=(0,2,0), dRA=-vx/2, dDec=vz/2, dr=vy.
        for (actual, expected) in
            value[3..]
                .iter()
                .zip([(-0.005_f64).to_degrees(), 0.015_f64.to_degrees(), 0.02])
        {
            assert!((actual - expected).abs() <= expected.abs() * 1e-6);
        }
    }

    #[test]
    fn complete_ray_bridge_covers_true_apparent_ecliptic_and_equatorial_frames() {
        let central = PropagationResult::from_state(
            CartesianState {
                position: crate::spk::icrs_to_ecliptic_j2000([0.0, 2.0, 0.0]),
                velocity: crate::spk::icrs_to_ecliptic_j2000([0.0, 0.02, 0.0]),
            },
            J2000,
        )
        .unwrap();
        let engine_obliquity = crate::positions::mean_obliquity_iau2006_deg(J2000).unwrap();
        let angular_limit = 0.001 / 3600.0;
        for modifiers in [
            FLG_HELCTR | FLG_TRUEPOS,
            FLG_HELCTR,
            FLG_TRUEPOS,
            0,
            FLG_NOABERR,
        ] {
            for frame in [0, FLG_J2000, FLG_EQUATORIAL, FLG_J2000 | FLG_EQUATORIAL] {
                let observer = RecordingObserver::default();
                let flags = modifiers | frame | FLG_NONUT;
                let sample = assist_minor_sample(&central, J2000, flags, &observer).unwrap();
                assert!(
                    (sample[0] - 90.0).abs() <= angular_limit,
                    "{flags}: {sample:?}"
                );
                assert!(
                    (sample[1] + engine_obliquity).abs() <= angular_limit,
                    "{flags}: {sample:?}"
                );
                let radius = if modifiers & FLG_HELCTR != 0 {
                    2.0
                } else {
                    1.0
                };
                // For this radial constant-velocity state, the two held-state
                // delay updates have the closed result r*(1-beta+beta²).
                let beta = 0.02 / C_LIGHT_AU_DAY;
                let expected_radius = if modifiers & FLG_TRUEPOS != 0 {
                    radius
                } else {
                    radius * (1.0 - beta + beta * beta)
                };
                assert!(
                    (sample[2] - expected_radius).abs() < 1e-13,
                    "{flags}: {sample:?}"
                );
                let output = crate::positions::horizons_output::local_convert(
                    [sample[0], sample[1], sample[2], 0.0, 0.0, 0.0],
                    J2000,
                    flags,
                    false,
                )
                .unwrap();
                if frame & FLG_EQUATORIAL != 0 {
                    assert!(
                        (output[0] - 90.0).abs() <= angular_limit,
                        "{flags}: {output:?}"
                    );
                    assert!(output[1].abs() <= angular_limit, "{flags}: {output:?}");
                }
                let mut expected_reads = vec![];
                if modifiers & FLG_HELCTR == 0 {
                    expected_reads.extend([("earth", J2000), ("sun", J2000)]);
                    if modifiers & FLG_TRUEPOS == 0 {
                        expected_reads.extend([
                            ("sun", J2000 - 1.0 / C_LIGHT_AU_DAY),
                            ("sun", J2000 - (1.0 - beta) / C_LIGHT_AU_DAY),
                        ]);
                        if modifiers & FLG_NOABERR == 0 {
                            expected_reads.push(("velocity", J2000));
                        }
                    }
                }
                assert_eq!(*observer.reads.borrow(), expected_reads);
            }
        }
    }

    #[test]
    fn basis_bridge_preserves_initial_validation_and_observer_error_order() {
        let observer = RecordingObserver {
            fail: Some("earth"),
            ..Default::default()
        };
        let mut invalid = state();
        invalid.x = f64::NAN;
        assert!(matches!(
            assist_minor_sample(&invalid, J2000, FLG_TRUEPOS, &observer),
            Err(Error::NonFiniteArgument { .. })
        ));
        assert!(observer.reads.borrow().is_empty());
        for (failure, expected_reads) in [
            ("earth", vec!["earth"]),
            ("sun", vec!["earth", "sun"]),
            ("velocity", vec!["earth", "sun", "sun", "sun", "velocity"]),
        ] {
            let observer = RecordingObserver {
                fail: Some(failure),
                ..Default::default()
            };
            assert!(matches!(
                assist_minor_sample(&state(), J2000, 0, &observer),
                Err(Error::SpkBodyNotFound { target: 399 })
            ));
            let reads = observer.reads.borrow();
            assert_eq!(
                reads.iter().map(|r| r.0).collect::<Vec<_>>(),
                expected_reads
            );
            if failure == "velocity" {
                assert!(reads[2].1 < J2000 && reads[3].1 < J2000);
            }
        }
    }

    #[test]
    fn owned_emission_samples_curvature_and_moving_sun_finite_updates() {
        let radius = 2.0;
        let acceleration = 0.001;
        let sun_speed = 0.005;
        let central = CartesianState {
            position: [radius, 0.0, 0.0],
            velocity: [0.0; 3],
        };
        let observer = CartesianState {
            position: [0.0; 3],
            velocity: [sun_speed, 0.0, 0.0],
        };
        let mut offsets = Vec::new();
        let mut source = |offset: f64| {
            offsets.push(offset);
            Ok(CartesianState {
                position: [radius, 0.0, acceleration * offset * offset / 2.0],
                velocity: [0.0, 0.0, acceleration * offset],
            })
        };
        let output = finite_emission_ray(central, observer, &mut source, true).unwrap();
        let first_delay = radius / C_LIGHT_AU_DAY;
        let first_z = acceleration * first_delay * first_delay / 2.0;
        let first_radius = radius.hypot(first_z);
        let second_delay = first_radius / C_LIGHT_AU_DAY;
        let first_delay_rate = -sun_speed / C_LIGHT_AU_DAY;
        let first_z_rate = -acceleration * first_delay * (1.0 - first_delay_rate);
        let second_delay_rate =
            (-radius * sun_speed + first_z * first_z_rate) / first_radius / C_LIGHT_AU_DAY;
        let expected_z = acceleration * second_delay * second_delay / 2.0;
        let expected_z_rate = -acceleration * second_delay * (1.0 - second_delay_rate);
        assert_eq!(output.position, [radius, 0.0, expected_z]);
        assert_eq!(offsets, [-first_delay, -second_delay]);
        assert!((output.velocity[0] + sun_speed).abs() < 1e-16);
        assert!((output.velocity[2] - expected_z_rate).abs() < 1e-16);
    }

    #[test]
    fn owned_emission_domain_failure_stops_before_another_source_read() {
        let central = CartesianState {
            position: [2.0, 0.0, 0.0],
            velocity: [0.0; 3],
        };
        let observer = CartesianState {
            position: [0.0; 3],
            velocity: [0.0; 3],
        };
        let first_delay = 2.0 / C_LIGHT_AU_DAY;
        for fail_at_first in [true, false] {
            let mut reads = 0;
            let start = if fail_at_first {
                -first_delay / 2.0
            } else {
                -first_delay
            };
            let mut source = |offset: f64| {
                reads += 1;
                if offset < start {
                    return Err(Error::SpkOutOfRange {
                        target: 999,
                        et: offset * 86400.0,
                        start: start * 86400.0,
                        end: 0.0,
                    });
                }
                Ok(CartesianState {
                    position: [2.0, 0.0, offset * offset / 2.0],
                    velocity: [0.0, 0.0, offset],
                })
            };
            assert!(matches!(
                finite_emission_ray(central, observer, &mut source, true),
                Err(Error::SpkOutOfRange { target: 999, .. })
            ));
            assert_eq!(reads, if fail_at_first { 1 } else { 2 });
        }
    }

    #[test]
    fn owned_finite_delay_derivative_carries_source_and_observer_clock_rates() {
        let source_rate = 1.002;
        let observer_rate = 0.999;
        let speed = 0.02;
        let observer_speed = 0.005;
        let central = CartesianState {
            position: [2.0, 0.0, 0.0],
            velocity: [speed * source_rate, 0.0, 0.0],
        };
        let observer = CartesianState {
            position: [0.0; 3],
            velocity: [observer_speed * observer_rate, 0.0, 0.0],
        };
        let mut source = |offset: f64| {
            Ok(CartesianState {
                position: [2.0 + speed * source_rate * offset, 0.0, 0.0],
                velocity: central.velocity,
            })
        };
        let value = finite_emission_ray(central, observer, &mut source, true).unwrap();
        let beta = speed * source_rate / C_LIGHT_AU_DAY;
        let relative = speed * source_rate - observer_speed * observer_rate;
        let expected = relative * (1.0 - beta + beta * beta);
        assert!((value.velocity[0] - expected).abs() < 1e-16);
        let implicit = relative / (1.0 + beta);
        assert_ne!(value.velocity[0].to_bits(), implicit.to_bits());
    }

    #[test]
    fn one_integration_supplies_the_tangent_velocity_stencil() {
        struct Supplier(AtomicUsize);
        impl MinorAssistAcquisition for Supplier {
            fn contains(&self, _: i32) -> Result<bool> {
                Ok(true)
            }
            fn available(&self) -> Result<bool> {
                Ok(true)
            }
            fn state_at(&self, _: i32, _: f64) -> Result<PropagationResult> {
                self.0.fetch_add(1, Ordering::Relaxed);
                Ok(state())
            }
        }
        let supplier = Supplier(AtomicUsize::new(0));
        let session = Session::from_context(crate::context::EphemerisContext::new());
        let value = session
            .assist_minor_ecliptic(
                &supplier,
                crate::constants::CERES,
                J2000,
                FLG_HELCTR | FLG_TRUEPOS | FLG_NONUT | FLG_SPEED,
            )
            .unwrap();
        // The result uses the ecliptic of date, whose precession contributes
        // to angular speed independently of the body's Cartesian motion.
        let dt = 0.5;
        let before = J2000 - dt;
        let after = J2000 + dt;
        let frame_before =
            crate::hypothetical::precess_ecliptic_source_angles(0.0, 0.0, J2000, before)
                .unwrap()
                .0;
        let frame_after =
            crate::hypothetical::precess_ecliptic_source_angles(0.0, 0.0, J2000, after)
                .unwrap()
                .0;
        let frame_rate =
            ((frame_after - frame_before + 180.0).rem_euclid(360.0) - 180.0) / (2.0 * dt);
        let angular_speed = (0.01_f64 / 2.0).to_degrees() + frame_rate;
        assert!((value[3] - angular_speed).abs() < 1e-6, "{value:?}");
        assert!(value[4].abs() < 1e-6 && value[5].abs() < 1e-10, "{value:?}");
        assert_eq!(supplier.0.load(Ordering::Relaxed), 1);
    }

    #[test]
    fn equatorial_rates_include_the_time_dependent_obliquity() {
        struct Supplier(AtomicUsize);
        impl MinorAssistAcquisition for Supplier {
            fn contains(&self, _: i32) -> Result<bool> {
                Ok(true)
            }
            fn available(&self) -> Result<bool> {
                Ok(true)
            }
            fn state_at(&self, _: i32, tt: f64) -> Result<PropagationResult> {
                self.0.fetch_add(1, Ordering::Relaxed);
                PropagationResult::from_state(
                    CartesianState {
                        position: [1.5, 1.0, 0.7],
                        velocity: [0.002, -0.003, 0.004],
                    },
                    tt,
                )
            }
        }
        let session = Session::from_context(crate::context::EphemerisContext::new());
        let epoch = 2460310.5;
        for modifiers in [0, FLG_NONUT, FLG_J2000, FLG_SIDEREAL] {
            let supplier = Supplier(AtomicUsize::new(0));
            let flags = FLG_HELCTR | FLG_TRUEPOS | FLG_EQUATORIAL | FLG_SPEED | modifiers;
            let output = session
                .assist_minor_equatorial(&supplier, 17, epoch, flags)
                .unwrap();
            assert_eq!(supplier.0.load(Ordering::Relaxed), 1);
            let central = supplier.state_at(17, epoch).unwrap();
            let position = |offset| {
                let tt = epoch + offset;
                let state = central.shifted(tt).unwrap();
                let value = session
                    .assist_minor_position_from_state(&state, tt, flags)
                    .unwrap();
                crate::positions::horizons_output::local_convert(
                    [value[0], value[1], value[2], 0.0, 0.0, 0.0],
                    tt,
                    flags & !FLG_SPEED,
                    false,
                )
                .unwrap()
            };
            let h = 1.0 / 32.0;
            let before = position(-h);
            let after = position(h);
            let before2 = position(-2.0 * h);
            let after2 = position(2.0 * h);
            let before3 = position(-3.0 * h);
            let after3 = position(3.0 * h);
            for component in 0..2 {
                let sixth = (45.0 * (after[component] - before[component])
                    - 9.0 * (after2[component] - before2[component])
                    + after3[component]
                    - before3[component])
                    / (60.0 * h);
                // Fixed PLAN speed bound against an independent higher-order
                // position derivative, rather than a self-derived expected value.
                let limit = if sixth.abs() <= 1e-6 {
                    1e-6
                } else {
                    sixth.abs() * 1e-6
                };
                assert!(
                    (output[component + 3] - sixth).abs() <= limit,
                    "flags={flags}, slot={component}: {} vs {sixth}",
                    output[component + 3]
                );
            }
        }
    }

    #[test]
    fn projected_range_retains_a_small_radial_component_without_one_second_cancellation() {
        struct LinearObserver;
        impl AssistMinorEphemeris for LinearObserver {
            fn earth_position(&self, tt: f64) -> Result<[f64; 3]> {
                // ICRF and ecliptic-J2000 share the x axis, so the
                // independently stated relative-state invariant needs no
                // obliquity conversion in its expected vector.
                Ok([1.0 + 0.01 * (tt - J2000), 0.0, 0.0])
            }
            fn sun_position(&self, _: f64) -> Result<[f64; 3]> {
                Ok([0.0; 3])
            }
            fn earth_velocity(&self, _: f64) -> Result<[f64; 3]> {
                Ok([0.01, 0.0, 0.0])
            }
        }
        let central = PropagationResult::from_state(
            CartesianState {
                position: [31.0, 40.0, 0.0],
                velocity: [0.00206, 0.00608, 0.0],
            },
            J2000,
        )
        .unwrap();
        let sample = |offset| {
            let tt = J2000 + offset;
            assist_minor_sample(
                &central.shifted(tt).unwrap(),
                tt,
                FLG_TRUEPOS | FLG_NONUT,
                &LinearObserver,
            )
            .unwrap()
        };
        let h = POSITION_RATE_STEP_DAYS;
        let radial =
            fourth_order_position_rates(sample(-h), sample(h), sample(-2.0 * h), sample(2.0 * h))
                [2];
        // Independently, q=(30,40,0), q'=(-0.00794,0.00608,0),
        // so d|q|/dt=q·q'/|q|=0.0001 AU/day. Keep the PLAN 1e-6
        // relative speed budget, not a norm-only substitute for this component.
        assert!((radial - 1e-4).abs() <= 1e-10, "{radial:.17e}");
    }

    #[test]
    fn nogdefl_keeps_earth_surface_position_and_rate() {
        use crate::constants::{FLG_NOGDEFL, FLG_TOPOCTR};
        // No planetary kernel: an apparent NOGDEFL request must still
        // bend the surface ray using only the supplied site. Choose a
        // moving site on a smooth nonzero near-limb branch.
        let session = Session::from_context(crate::context::EphemerisContext::new());
        let main = Main::new(&session);
        let ray = [0.0001, 0.001, 0.0002];
        let flags = FLG_TOPOCTR | FLG_NOGDEFL;
        let site_at = |t: f64| CartesianState {
            position: [4.27e-5 * (6.0 * t).cos(), 4.27e-5 * (6.0 * t).sin(), 0.0],
            velocity: [0.0; 3],
        };
        let sampled = |t: f64| {
            main.bend(
                ray,
                [0.0; 3],
                Some(site_at(t)),
                flags,
                crate::constants::CERES,
                J2000 + t,
            )
            .and_then(crate::positions::cartesian_to_spherical_deg)
        };
        let reference = |t: f64| {
            crate::positions::apply_earth_deflection(ray, site_at(t).position)
                .and_then(crate::positions::cartesian_to_spherical_deg)
                .unwrap()
        };
        let central = sampled(0.0).unwrap();
        assert_eq!(central, reference(0.0));
        assert_ne!(
            central,
            crate::positions::cartesian_to_spherical_deg(ray).unwrap()
        );
        assert_eq!(
            main.bend(
                ray,
                [0.0; 3],
                Some(site_at(0.0)),
                flags | FLG_TRUEPOS,
                crate::constants::CERES,
                J2000
            )
            .unwrap(),
            ray
        );
        let actual = support_aware_rates(central, false, |t| sampled(t).map(Some)).unwrap();
        let h = 1.0 / 1024.0;
        let expected = fourth_order_position_rates_at_step(
            reference(-h),
            reference(h),
            reference(-2.0 * h),
            reference(2.0 * h),
            h,
        );
        assert!(expected[0].abs().max(expected[1].abs()) > 1e-8);
        for i in 0..2 {
            assert!(
                (actual[i] - expected[i]).abs() < 2.5e-7,
                "rate {actual:?} vs {expected:?}"
            );
        }
    }

    #[test]
    fn rate_stencil_does_not_cross_optional_deflector_coverage_jump() {
        for limit in [-1.0, 1.0] {
            // Central branch smooth cubic. On the other branch the missing
            // deflector produces a discontinuity, not a physical angular rate.
            let sample = |t: f64| {
                let present = t * limit <= POSITION_RATE_STEP_DAYS / 2.0;
                Ok(present.then_some([
                    (359.999 + 0.3 * t + 0.2 * t.powi(3)).rem_euclid(360.0),
                    0.4 * t,
                    1.0 + 0.01 * t,
                ]))
            };
            let rates = support_aware_rates([359.999, 0.0, 1.0], true, sample).unwrap();
            for (actual, expected) in rates.into_iter().zip([0.3, 0.4, 0.01]) {
                assert!((actual - expected).abs() < 1e-9, "{rates:?}");
            }
        }
        assert!(support_aware_rates([0.0, 0.0, 1.0], true, |_| Ok(None)).is_err());
    }

    #[test]
    fn rate_stencil_refines_smooth_curvature_even_on_one_branch() {
        for edge in [false, true] {
            let sample = |t: f64| {
                Ok((!edge || t >= 0.0).then_some([
                    (359.999 + 2.0 * t + 1e6 * t.powi(5)).rem_euclid(360.0),
                    -0.1 * t - 1e6 * t.powi(5),
                    1.0 + 0.01 * t,
                ]))
            };
            let rates = support_aware_rates([359.999, 0.0, 1.0], true, sample).unwrap();
            assert!((rates[0] - 2.0).abs() < 2.5e-7, "{rates:?}");
            assert!((rates[1] + 0.1).abs() < 2.5e-7, "{rates:?}");
            assert!((rates[2] - 0.01).abs() < 1e-10, "{rates:?}");
        }
    }

    #[test]
    fn rate_stencil_uses_available_side_at_kernel_edge() {
        for sign in [-1.0, 1.0] {
            let rates = support_aware_rates([10.0, 0.0, 1.0], true, |t| {
                if t * sign < 0.0 {
                    return Err(Error::LebOutOfRange {
                        body_id: 17,
                        jd: J2000 + t,
                        start: J2000,
                        end: J2000 + 1.0,
                    });
                }
                Ok(Some([10.0 + 0.2 * t, -0.3 * t, 1.0 + 0.01 * t]))
            })
            .unwrap();
            for (actual, expected) in rates.into_iter().zip([0.2, -0.3, 0.01]) {
                assert!((actual - expected).abs() < 1e-9, "{rates:?}");
            }
        }
    }

    #[test]
    fn rate_stencil_refuses_nonconvergent_samples() {
        // Same support at every scale, but no derivative at the center.
        let sample = |t: f64| {
            let oscillation =
                (std::f64::consts::PI * (t.abs() / POSITION_RATE_STEP_DAYS).log2()).cos();
            Ok(Some([0.0, t * oscillation, 1.0]))
        };
        assert!(support_aware_rates([0.0, 0.0, 1.0], false, sample).is_err());
    }

    #[test]
    fn fourth_order_position_rates_recover_cubic_drift_and_exact_constant_range() {
        let sample = |t: f64| {
            [
                (0.005 + 0.5 * t + 0.1 * t.powi(2) + 0.01 * t.powi(3)).rem_euclid(360.0),
                0.0002 - 4e-6 * t + 0.1 * t.powi(2) - 0.2 * t.powi(3),
                1.0,
            ]
        };
        let h = POSITION_RATE_STEP_DAYS;
        let rates =
            fourth_order_position_rates(sample(-h), sample(h), sample(-2.0 * h), sample(2.0 * h));
        assert!((rates[0] - 0.5).abs() < 1e-11);
        assert!((rates[1] - -4e-6).abs() < 1e-17);
        assert_eq!(rates[2], 0.0);
        for jd in [-1_000_000.5_f64, J2000, 8_000_000.5] {
            assert_eq!((jd + h) - (jd - h), 2.0 * h);
        }
    }
}
