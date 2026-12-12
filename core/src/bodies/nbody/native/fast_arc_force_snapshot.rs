// SPDX-License-Identifier: AGPL-3.0
//! Export authenticated model inputs at exact fast-arc reception states.
use super::super::super::forces::ForceModel;
use super::super::super::poles::PoleModel;
use super::super::*;
use super::verified_force_data;
use serde_json::json;

#[test]
#[ignore = "authenticated fast-arc force snapshot for an independent equation check"]
fn fast_arc_force_snapshot() {
    let output = std::env::var_os("LIBEPHEMERIS_FAST_ARC_FORCE_OUTPUT")
        .expect("set LIBEPHEMERIS_FAST_ARC_FORCE_OUTPUT for this diagnostic");
    assert!(
        !std::path::Path::new(&output).exists(),
        "capture must not overwrite a receipt"
    );
    let input =
        std::env::var_os("LIBEPHEMERIS_FAST_ARC_REFERENCE").expect("provide input IVP receipt");
    let data = verified_force_data();
    let packet: serde_json::Value =
        serde_json::from_reader(std::fs::File::open(input).unwrap()).unwrap();
    let mut records = Vec::new();
    for row in packet["records"].as_array().unwrap().iter().take(2) {
        let tt = row["tt"].as_f64().unwrap();
        let epoch = [
            tt.floor(),
            crate::time::tt_to_tdb_fraction(tt.floor(), tt.fract()).unwrap(),
        ];
        let vector = |name: &str| std::array::from_fn(|i| row[name][i].as_f64().unwrap());
        let state = State {
            position: vector("anchor_position_au"),
            velocity: vector("anchor_velocity_au_day"),
        };
        let poles = PoleModel::IcrfTerrestrialIauSolar.at(epoch).unwrap();
        let force = data.catalogue.force_model(poles, None).unwrap();
        let mut sources = Vec::new();
        data.frame(epoch, &mut sources).unwrap();
        let raw:Vec<_>=sources.iter().map(|s|json!({"body":s.point.body,"gm":s.point.gravitational_parameter,"position":s.point.position,"velocity":s.velocity,"acceleration":s.post_newtonian_acceleration})).collect();
        let mut families = Vec::new();
        for (name, model) in [
            (
                "newton",
                ForceModel {
                    relativity: None,
                    zonals: vec![],
                    nongravitational: None,
                },
            ),
            (
                "eih",
                ForceModel {
                    relativity: force.relativity,
                    zonals: vec![],
                    nongravitational: None,
                },
            ),
            (
                "sun_zonal",
                ForceModel {
                    relativity: None,
                    zonals: vec![force.zonals[0]],
                    nongravitational: None,
                },
            ),
            (
                "earth_zonal",
                ForceModel {
                    relativity: None,
                    zonals: vec![force.zonals[1]],
                    nongravitational: None,
                },
            ),
            ("total", force.clone()),
        ] {
            families.push(json!({"family":name,"acceleration":model.acceleration(state,&sources,None).unwrap()}));
        }
        records.push(json!({"tt":tt,"position":state.position,"velocity":state.velocity,"sources":raw,"c":data.catalogue.speed_of_light_au_day,"zonals":force.zonals.iter().map(|z|z.diagnostic_parameters()).collect::<Vec<_>>(),"families":families}));
    }
    assert_eq!(records.len(), 2);
    let out = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)
        .unwrap();
    serde_json::to_writer_pretty(out,&json!({"records":records,"scope":"exact retained force inputs, common states, independently reduce force equations"})).unwrap();
}
