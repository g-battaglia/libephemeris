//! IERS 2010 complementary equation-of-the-equinoxes regression.
//!
//! The reference angles were evaluated independently using ERFA 2.0.1.5
//! `eect00(2451545.0, jd_tt - 2451545.0)` and converted to degrees.
use libephemeris_core::positions::reference_frames::equinoxes_complimentary_terms_radians;
use libephemeris_core::time::{
    SiderealDeltaT, apparent_sidereal_time_deg, greenwich_apparent_sidereal_time_hours,
    house_armc_obliquity_deg, local_apparent_sidereal_time_hours, mean_sidereal_time_deg,
};

fn angle_difference(a: f64, b: f64) -> f64 {
    (a - b + 180.0).rem_euclid(360.0) - 180.0
}

/// Explicit mean obliquity and nutation in degrees from PyERFA 2.0.1.5
/// obl06/nut06a at TT=UT1+64s. Expected angles are gst06a(UT1, TT),
/// not another evaluation of mean + principal + complementary terms.
#[test]
fn explicit_angles_track_modern_gast_on_aligned_clocks() {
    let dt = SiderealDeltaT::try_new(64.0 / 86400.0, 0.0, 0.0).unwrap();
    let rows = [
        (
            2415020.5,
            23.45228887220682,
            0.004842727945968419,
            100.1882976169074,
        ),
        (
            2437665.0,
            23.44422346556526,
            -0.0030528697585018006,
            279.67246291881156,
        ),
        (
            2451545.0,
            23.439279444180595,
            -0.003869999283419042,
            280.45707236045797,
        ),
        (
            2451668.5,
            23.439235453450916,
            -0.004650189303713974,
            222.1838060706144,
        ),
        (
            2469806.5,
            23.432774750402096,
            0.004225958751806151,
            99.86393701732993,
        ),
    ];
    for (ut, eps, psi, expected) in rows {
        let actual = greenwich_apparent_sidereal_time_hours(ut, eps, psi, &dt).unwrap() * 15.0;
        // Includes the model difference in mean angle, not just series roundoff.
        assert!(
            angle_difference(actual, expected).abs() * 3600.0 < 0.00030,
            "UT1 {ut}"
        );
    }
}

#[test]
fn independent_iers_series_and_apparent_time_paths() {
    let offset = 0.0007392804723490653;
    let dt = SiderealDeltaT::try_new(offset, 0.0, 0.0).unwrap();
    let cases = [
        (2396758.0, 3.94716426527401e-7),
        (2451545.0, 5.851794008410479e-7),
        (2460000.5, 4.581840199277108e-7),
        (2460400.0, 2.1510920055269557e-7),
        (2469808.0, -6.03992706391052e-7),
        (2816787.5, -4.898892800408985e-7),
    ];
    for (ut, reference) in cases {
        let tt = ut + offset;
        let series = equinoxes_complimentary_terms_radians(tt)
            .unwrap()
            .to_degrees();
        assert!((series - reference).abs() < 1e-12, "TT {tt}");
        let mean = mean_sidereal_time_deg(ut, &dt).unwrap();
        for (nut, eps) in [(0.0, 23.44), (-0.003, 23.4), (0.004, 23.5)] {
            let principal = nut * f64::to_radians(eps).cos();
            let expected = mean + principal + reference;
            let apparent = apparent_sidereal_time_deg(ut, 0.0, &dt, nut, eps).unwrap();
            let greenwich = greenwich_apparent_sidereal_time_hours(ut, eps, nut, &dt).unwrap();
            let local = local_apparent_sidereal_time_hours(ut, -175.0, eps, nut, &dt).unwrap();
            assert!(angle_difference(apparent, expected).abs() < 1e-11);
            assert!(angle_difference(greenwich * 15.0, expected).abs() < 1e-11);
            assert!(angle_difference(local * 15.0, expected - 175.0).abs() < 1e-11);
        }
        let (armc, eps) = house_armc_obliquity_deg(ut, &dt, -0.003, 0.002).unwrap();
        let expected = mean - 0.003 * eps.to_radians().cos() + reference;
        assert!(angle_difference(armc, expected).abs() < 1e-11);
    }
}
