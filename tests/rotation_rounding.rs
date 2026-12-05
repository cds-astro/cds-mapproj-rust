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
