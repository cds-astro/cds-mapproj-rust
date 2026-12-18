use mapproj::{cylindrical::car::Car, zenithal::tan::Tan, CenteredProjection, LonLat, ProjXY, Projection};

// Rotating a unit vector can round a component to 1 + 2^-52. Projecting the
// projection centre itself must still give (0, 0), also in debug builds.
#[test]
fn project_center_after_rotation() {
  let center = LonLat::new(266.41500889_f64.to_radians(), (-29.00611111_f64).to_radians());
  for gamma in [0.0, 1.0, std::f64::consts::PI] {
    let mut car = CenteredProjection::new(Car::new());
    car.set_proj_center_from_lonlat_and_positional_angle(&center, gamma);
    let xy = car.proj_lonlat(&center).unwrap();
    assert!(xy.x().abs() < 1e-12 && xy.y().abs() < 1e-12, "{xy:?}");

    let mut tan = CenteredProjection::new(Tan::new());
    tan.set_proj_center_from_lonlat_and_positional_angle(&center, gamma);
    let xy = tan.proj_lonlat(&center).unwrap();
    assert!(xy.x().abs() < 1e-12 && xy.y().abs() < 1e-12, "{xy:?}");
    let back = tan.unproj_lonlat(&ProjXY::new(0.0, 0.0)).unwrap();
    assert!((back.lon() - center.lon()).abs() < 1e-12 && (back.lat() - center.lat()).abs() < 1e-12);
  }
}

// Deprojecting and rotating rounds as well: here x^2 + y^2 + z^2 of the
// rotated vector, computed as `XYZ::new` does, is 1 + 5 * 2^-52 (exactly
// 1 + 4.4 * 2^-52), which the former tolerance of 1e-15 rejected in debug
// builds. The input was found with the sin/cos of macOS arm64; another
// libm may round differently.
#[test]
fn unproj_after_rotation() {
  let mut tan = CenteredProjection::new(Tan::new());
  tan.set_proj_center_from_lonlat(&LonLat::new(141.71_f64.to_radians(), 6.31_f64.to_radians()));
  let lonlat = tan.unproj_lonlat(&ProjXY::new(0.03_f64.to_radians(), (-0.28_f64).to_radians())).unwrap();
  // Exact values (computed with 50 digits) for the same binary64 inputs
  assert!((lonlat.lon() - 2.473_832_588_619_157).abs() < 1e-15, "{lonlat:?}");
  assert!((lonlat.lat() - 0.105_243_378_318_177_54).abs() < 1e-15, "{lonlat:?}");
}
