use mapproj::{zenithal::air::Air, LonLat, ProjXY, Projection};

// Reference values from wcslib 8.4 (via Astropy 7.2.0) for CTYPE = RA---AIR/DEC--AIR with
// CRVAL = (0, 0) and CDELT = 1: the intermediate world coordinates (in degrees) are the
// projection plane coordinates. ((lon, lat), (x, y)), all in degrees.
type Points = [((f64, f64), (f64, f64)); 3];

// No PV2_1: theta_b = 90 deg, i.e. rho_b = 0
const DEFAULT: Points = [
  ((30.0, 20.0), (28.970409539240524, 21.088733493570388)),
  ((-100.0, -35.0), (-88.14287077279393, -62.670406854310755)),
  ((150.0, 10.0), (231.48604625051223, 81.63447122298582)),
];
// PV2_1 = 30: theta_b = 30 deg, i.e. rho_b = 60 deg
const THETA_B_30: Points = [
  ((30.0, 20.0), (26.937754679275546, 19.609081762442813)),
  ((-100.0, -35.0), (-80.76299570884045, -57.4232465481286)),
  ((150.0, 10.0), (205.22496766348345, 72.37339782818881)),
];

fn check(proj: &Air, points: &Points) {
  for &((lon, lat), (x, y)) in points {
    let xy = proj
      .proj_lonlat(&LonLat::new(lon.to_radians(), lat.to_radians()))
      .unwrap();
    assert!((xy.x().to_degrees() - x).abs() < 1e-9, "x {} != {x}", xy.x().to_degrees());
    assert!((xy.y().to_degrees() - y).abs() < 1e-9, "y {} != {y}", xy.y().to_degrees());
    let back = proj
      .unproj_lonlat(&ProjXY::new(x.to_radians(), y.to_radians()))
      .unwrap();
    assert!((back.lon().to_degrees() - lon.rem_euclid(360.0)).abs() < 1e-6);
    assert!((back.lat().to_degrees() - lat).abs() < 1e-6);
  }
}

#[test]
fn test_air_fits_default() {
  check(&Air::from_param(0.0), &DEFAULT);
  // Continuous at rho_b = 0
  check(&Air::from_param(1e-9), &DEFAULT);
}

#[test]
fn test_air_theta_b() {
  check(&Air::from_param((90.0_f64 - 30.0).to_radians()), &THETA_B_30);
  // Only cos(rho_b) enters: a negative rho_b is still accepted
  check(&Air::from_param((30.0_f64 - 90.0).to_radians()), &THETA_B_30);
}
