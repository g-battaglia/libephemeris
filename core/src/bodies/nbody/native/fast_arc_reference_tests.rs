// SPDX-License-Identifier: AGPL-3.0
//! Model-relative IVP diagnostic, independent RK4 discretization of
//! the existing force evaluator. The reception anchor is deliberately shared;
//! this tests local propagation rather than independent catalogue orbit fits.
use super::super::*;
use super::verified_force_data;
use serde_json::json;

// Preserve the two-part TDB origin and the local displacement in TDB days.
fn source_time(tt: f64) -> f64 {
    (tt - 2451545.0) + crate::time::tt_to_tdb_fraction(tt, 0.0).unwrap()
}

fn poles(epoch: [f64; 2]) -> Result<HarmonicPoles, Error> {
    super::super::super::poles::PoleModel::IcrfTerrestrialIauSolar.at(epoch)
}

fn rk4_displacement(
    anchor: State,
    epoch: [f64; 2],
    offset: f64,
    steps: usize,
    evaluator: &mut Evaluator,
) -> [f64; 6] {
    // Integrate small relative displacements rather than repeatedly adding
    // sub-micrometre increments to AU-scale absolute coordinates.
    let h = offset / steps as f64;
    let mut y = [0.0; 6];
    let mut derivative = |t: f64, delta: [f64; 6]| {
        let state = State {
            position: std::array::from_fn(|i| anchor.position[i] + delta[i]),
            velocity: std::array::from_fn(|i| anchor.velocity[i] + delta[i + 3]),
        };
        let at = [epoch[0], epoch[1] + t];
        let a = evaluator
            .acceleration(at, state, poles(at).unwrap())
            .unwrap();
        std::array::from_fn::<_, 6, _>(|i| if i < 3 { state.velocity[i] } else { a[i - 3] })
    };
    for n in 0..steps {
        let t = n as f64 * h;
        let k1 = derivative(t, y);
        let k2 = derivative(t + h / 2.0, std::array::from_fn(|i| y[i] + h * k1[i] / 2.0));
        let k3 = derivative(t + h / 2.0, std::array::from_fn(|i| y[i] + h * k2[i] / 2.0));
        let k4 = derivative(t + h, std::array::from_fn(|i| y[i] + h * k3[i]));
        for i in 0..6 {
            y[i] += h * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0;
        }
    }
    y
}

#[test]
#[ignore = "authenticated local force data; scratch scientific diagnostic"]
fn fast_arc_relative_ivp_reference() {
    let output = std::env::var_os("LIBEPHEMERIS_FAST_ARC_REFERENCE")
        .expect("set LIBEPHEMERIS_FAST_ARC_REFERENCE for this diagnostic");
    assert!(
        !std::path::Path::new(&output).exists(),
        "capture must not overwrite a receipt"
    );
    let data = verified_force_data();
    let body = crate::constants::APOPHIS;
    let elements = crate::minor_bodies::minor_body_elements(body).unwrap();
    let origin = elements.epoch();
    let pv = crate::nbody::rotated(
        crate::nbody::assist_element_state(&elements, origin).unwrap(),
        true,
    );
    let sun = data.particle(0, [2451545.0, source_time(origin)]).unwrap();
    let initial = State {
        position: std::array::from_fn(|i| pv.position[i] + sun.point.position[i]),
        velocity: std::array::from_fn(|i| pv.velocity[i] + sun.velocity[i]),
    };
    let target = crate::constants::get_spk_body_info_from_map(body).map(|(_, id)| id);
    let fresh_orbit = || {
        ForcedTrajectory::new(
            Arc::clone(&data),
            initial,
            [2451545.0, source_time(origin)],
            None,
            None,
            target,
            poles,
        )
        .unwrap()
    };
    let mut records = Vec::new();
    let mut epochs = vec![2462240.45_f64, 2462240.4534800546];
    if std::env::var_os("LIBEPHEMERIS_FAST_ARC_HOLDOUT").is_some() {
        epochs = (0..81).map(|i| 2462240.0 + i as f64 / 80.0).collect();
    } else if std::env::var_os("LIBEPHEMERIS_FAST_ARC_GRID").is_some() {
        epochs.extend((0..81).map(|i| 2462240.25 + i as f64 / 160.0));
    }
    for epoch in epochs {
        let anchor = fresh_orbit()
            .advance(source_time(epoch) - source_time(origin))
            .unwrap();
        // Compare two independent local discretizations, using exactly the
        // selected physical force terms. No served angular speed enters.
        let mut evaluator = Evaluator::new(
            Arc::clone(&data),
            poles([2451545.0, source_time(epoch)]).unwrap(),
            None,
            target,
        )
        .unwrap();
        let mut samples = Vec::new();
        for n in [-16, -8, -4, -2, -1, 1, 2, 4, 8, 16] {
            let offset = n as f64 / 8192.0;
            let coarse = rk4_displacement(
                anchor,
                [2451545.0, source_time(epoch)],
                crate::time::tt_to_tdb_fraction(epoch, offset).unwrap()
                    - crate::time::tt_to_tdb_fraction(epoch, 0.0).unwrap(),
                64,
                &mut evaluator,
            );
            let fine = rk4_displacement(
                anchor,
                [2451545.0, source_time(epoch)],
                crate::time::tt_to_tdb_fraction(epoch, offset).unwrap()
                    - crate::time::tt_to_tdb_fraction(epoch, 0.0).unwrap(),
                128,
                &mut evaluator,
            );
            let fresh = fresh_orbit()
                .advance(source_time(epoch + offset) - source_time(origin))
                .unwrap();
            let position_error = std::array::from_fn::<_, 3, _>(|i| {
                (fresh.position[i] - anchor.position[i]) - fine[i]
            });
            let velocity_error = std::array::from_fn::<_, 3, _>(|i| {
                (fresh.velocity[i] - anchor.velocity[i]) - fine[i + 3]
            });
            samples.push(json!({"offset":offset,"coarse":coarse,"fine":fine,"fresh_position":fresh.position,"fresh_velocity":fresh.velocity,"fresh_minus_local_position_au":position_error,"fresh_minus_local_velocity_au_day":velocity_error}));
        }
        records.push(json!({"tt":epoch,"anchor_position_au":anchor.position,"anchor_velocity_au_day":anchor.velocity,"samples":samples}));
    }
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)
        .unwrap();
    serde_json::to_writer_pretty(file, &json!({"scope":"local IVP, shared central orbit anchor, independent RK4 discretization of selected force model","body":body,"initial_epoch":origin,"initial_position":initial.position,"initial_velocity":initial.velocity,"records":records})).unwrap();
}

// In contrast to the projection test, integrate from the catalogue epoch,
// never reanchoring to the production trajectory. Extrapolate relative RK4
// increments, so subtraction is not performed on AU-sized positions.
fn extrapolated_step(
    anchor: State,
    epoch: [f64; 2],
    h: f64,
    evaluator: &mut Evaluator,
) -> [f64; 6] {
    let mut previous = Vec::<[f64; 6]>::new();
    for i in 0..5 {
        let mut row = vec![rk4_displacement(anchor, epoch, h, 1 << i, evaluator)];
        for j in 1..=i {
            let denom = 2_f64.powi(3 + j as i32) - 1.0;
            row.push(std::array::from_fn(|k| {
                row[j - 1][k] + (row[j - 1][k] - previous[j - 1][k]) / denom
            }));
        }
        previous = row;
    }
    previous[4]
}

#[test]
#[ignore = "catalogue epoch independent-orbit discretization study"]
fn fast_arc_catalogue_orbit_reference() {
    let output = std::env::var_os("LIBEPHEMERIS_ORBIT_REFERENCE")
        .expect("set LIBEPHEMERIS_ORBIT_REFERENCE for this diagnostic");
    assert!(
        !std::path::Path::new(&output).exists(),
        "capture must not overwrite a receipt"
    );
    let data = verified_force_data();
    let body = crate::constants::APOPHIS;
    let elements = crate::minor_bodies::minor_body_elements(body).unwrap();
    let origin = elements.epoch();
    let pv = crate::nbody::rotated(
        crate::nbody::assist_element_state(&elements, origin).unwrap(),
        true,
    );
    let sun = data.particle(0, [2451545.0, source_time(origin)]).unwrap();
    let initial = State {
        position: std::array::from_fn(|i| pv.position[i] + sun.point.position[i]),
        velocity: std::array::from_fn(|i| pv.velocity[i] + sun.velocity[i]),
    };
    let target = crate::constants::get_spk_body_info_from_map(body).map(|(_, id)| id);
    let epochs = [2462240.0, 2462240.45, 2462240.4534800546, 2462241.0];
    let mut results = Vec::new();
    for scale in [1.0_f64, 0.5, 0.25] {
        let mut evaluator = Evaluator::new(
            Arc::clone(&data),
            poles([2451545.0, source_time(origin)]).unwrap(),
            None,
            target,
        )
        .unwrap();
        let mut state = initial;
        let mut t = 0.0;
        let mut loss = [0.0; 6];
        let mut steps = 0;
        let mut records = Vec::new();
        for epoch in epochs {
            let end = source_time(epoch) - source_time(origin);
            while t < end {
                // Resolve the encounter separately from the years-long orbit.
                let nominal = if t < 2462239.0 - origin {
                    1.0
                } else {
                    1.0 / 128.0
                };
                let h = (nominal * scale).min(end - t);
                let delta = extrapolated_step(
                    state,
                    [2451545.0, source_time(origin) + t],
                    h,
                    &mut evaluator,
                );
                for i in 0..6 {
                    let value = if i < 3 {
                        &mut state.position[i]
                    } else {
                        &mut state.velocity[i - 3]
                    };
                    let step = delta[i] - loss[i];
                    let next = *value + step;
                    loss[i] = (next - *value) - step;
                    *value = next;
                }
                t = if h == end - t { end } else { t + h };
                steps += 1;
            }
            let reference = ForcedTrajectory::new(
                Arc::clone(&data),
                initial,
                [2451545.0, source_time(origin)],
                None,
                None,
                target,
                poles,
            )
            .unwrap()
            .advance(end)
            .unwrap();
            records.push(json!({"tt":epoch,"position":state.position,"velocity":state.velocity,"production_position":reference.position,"production_velocity":reference.velocity,"steps":steps}));
        }
        results.push(json!({"scale":scale,"records":records}));
    }
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)
        .unwrap();
    serde_json::to_writer_pretty(file,&json!({"scope":"independent initial-value discretization, shared force evaluator and initial elements","origin":origin,"results":results})).unwrap();
}
