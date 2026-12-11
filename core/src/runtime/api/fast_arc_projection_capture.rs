// SPDX-License-Identifier: AGPL-3.0
//! Scratch input capture for a separate relative-trajectory projection oracle.
use super::data_tests::authenticated_supplier;
use super::*;
use crate::constants::{APOPHIS, FLG_EQUATORIAL, FLG_J2000, FLG_NOGDEFL, FLG_SPEED, FLG_TOPOCTR};
use serde_json::json;

#[test]
#[ignore = "explicit authenticated force and main image inputs"]
fn capture_fast_arc_projection_inputs() {
    let Some(out) = std::env::var_os("LIBEPHEMERIS_FAST_ARC_PROJECTION") else {
        eprintln!("capture disabled: set LIBEPHEMERIS_FAST_ARC_PROJECTION");
        return;
    };
    assert!(
        !std::path::Path::new(&out).exists(),
        "capture must not overwrite a receipt"
    );
    let (context, supplier) = authenticated_supplier();
    let holdout = std::env::var_os("LIBEPHEMERIS_FAST_ARC_HOLDOUT").is_some();
    let site = if holdout {
        (151.2, -33.9, 42.0)
    } else {
        (12.5, 41.9, 50.0)
    };
    let session = Session::from_context(
        context.with_observer(crate::context::Observer::new(site.0, site.1, site.2).unwrap()),
    );
    let flags = FLG_TOPOCTR
        | FLG_EQUATORIAL
        | FLG_J2000
        | if std::env::var_os("LIBEPHEMERIS_FAST_ARC_NOGDEFL").is_some() {
            FLG_NOGDEFL
        } else {
            0
        };
    let mut records = Vec::new();
    let mut epochs = vec![2462240.45_f64, 2462240.4534800546];
    if holdout {
        epochs = (0..81).map(|i| 2462240.0 + i as f64 / 80.0).collect();
    } else if std::env::var_os("LIBEPHEMERIS_FAST_ARC_GRID").is_some() {
        epochs.extend((0..81).map(|i| 2462240.25 + i as f64 / 160.0));
    }
    for tt in epochs {
        let scope = crate::nbody::owned_input_observations::Scope::enter();
        let value = session
            .assist_minor_owned_position(&supplier, APOPHIS, tt, flags | FLG_SPEED)
            .unwrap();
        let events = scope.finish();
        let main = Main::new(&session);
        let mut grid = Vec::new();
        // All offsets are exactly representable at these Julian dates. Export
        // raw observer inputs, not the apparent projection or its derivative.
        for n in -16..=16 {
            let offset = n as f64 / 8192.0;
            let epoch = tt + offset;
            let (position, velocity) =
                crate::positions::local_jpl_topo(tt.floor(), tt.fract() + offset, site).unwrap();
            let earth = main.earth_position(epoch).unwrap();
            let earth_velocity = main.earth_velocity(epoch).unwrap();
            grid.push(json!({"offset":offset,"site_position":position,"site_velocity":velocity,"earth_position":earth,"earth_velocity":earth_velocity}));
        }
        records.push(
            json!({"tt":tt,"flags":flags,"original":value,"events":events,"observer_inputs":grid}),
        );
    }
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out)
        .unwrap();
    serde_json::to_writer_pretty(file,&json!({"scope":"raw input capture; independent projection and accuracy acceptance external","records":records})).unwrap();
}
