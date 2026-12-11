use mapproj::{pseudocyl::par::Par, LonLat, ProjXY, Projection};

// Reference values from wcslib 8.4 (via Astropy 7.2.0) for CTYPE = RA---PAR/DEC--PAR with
// CRVAL = (0, 0) and CDELT = 1: the intermediate world coordinates (in degrees) are the
// projection plane coordinates. ((lon, lat), (x, y)), all in degrees.
const POINTS: [((f64, f64), (f64, f64)); 3] = [
  ((30.0, 60.0), (15.962666587138685, 61.56362579862037)),
  ((-120.0, -45.0), (-87.84609690826528, -46.58742811845373)),
  ((179.0, 89.0), (3.5952471361117277, 89.09158235094975)),
];

#[test]
fn test_par_vs_wcslib() {
  let proj = Par::new();
  for ((lon, lat), (x, y)) in POINTS {
    let xy = proj
      .proj_lonlat(&LonLat::new(lon.to_radians(), lat.to_radians()))
      .unwrap();
    assert!((xy.x().to_degrees() - x).abs() < 1e-9, "x {} != {x}", xy.x().to_degrees());
    assert!((xy.y().to_degrees() - y).abs() < 1e-9, "y {} != {y}", xy.y().to_degrees());
    let back = proj
      .unproj_lonlat(&ProjXY::new(x.to_radians(), y.to_radians()))
      .unwrap();
    assert!((back.lon().to_degrees() - lon.rem_euclid(360.0)).abs() < 1e-9);
    assert!((back.lat().to_degrees() - lat).abs() < 1e-9);
  }
}

#[test]
fn test_par_bounds() {
  // The poles map to y = +-90 deg, the upper bound of y.
  let proj = Par::new();
  let y_max = proj.bounds().y_bounds().clone().unwrap().into_inner().1;
  let pole = proj.proj_lonlat(&LonLat::new(0.0, 90_f64.to_radians())).unwrap();
  assert!((pole.y() - y_max).abs() < 1e-15);
  assert!((y_max.to_degrees() - 90.0).abs() < 1e-12);
}
