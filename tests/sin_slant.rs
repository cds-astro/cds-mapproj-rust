use mapproj::{zenithal::sin::SinSlant, LonLat, ProjXY, Projection};

// Reference values from wcslib 8.4 (via Astropy 7.2.0) for CTYPE = RA---SIN/DEC--SIN with
// CRVAL = (0, 0), CDELT = 1 and PV2_1 = xi, PV2_2 = eta: the intermediate world coordinates
// (in degrees) are the projection plane coordinates.
// (xi, eta, [((lon, lat), (x, y))]), all angles in degrees.
type Points = [((f64, f64), (f64, f64)); 2];
const CASES: [(f64, f64, Points); 2] = [
  (0.2, -0.3, [
    ((77.37981531, -64.95630564), (34.067186119467756, -67.50811924377257)),
    ((-50.0, 10.0), (-39.01905329720556, 3.64142433653451)),
  ]),
  (0.0, 0.5, [
    ((70.0, -30.0), (46.62717251885134, -8.48545145242848)),
    ((-20.0, 35.0), (-16.052357987646094, 39.459653237580355)),
  ]),
];

fn ang_dist_deg(a: &LonLat, b: &LonLat) -> f64 {
  let (xa, xb) = (a.to_xyz(), b.to_xyz());
  let cross = [
    xa.y() * xb.z() - xa.z() * xb.y(),
    xa.z() * xb.x() - xa.x() * xb.z(),
    xa.x() * xb.y() - xa.y() * xb.x(),
  ];
  let s = (cross[0].powi(2) + cross[1].powi(2) + cross[2].powi(2)).sqrt();
  s.atan2(xa.scalar(&xb)).to_degrees()
}

#[test]
fn test_sin_slant_vs_wcslib() {
  for (xi, eta, points) in CASES {
    let proj = SinSlant::new(xi, eta);
    for ((lon, lat), (x, y)) in points {
      let lonlat = LonLat::new(lon.to_radians(), lat.to_radians());
      let xy = proj.proj_lonlat(&lonlat).unwrap();
      assert!((xy.x().to_degrees() - x).abs() < 1e-9, "xi={xi}, eta={eta}: x {} != {x}", xy.x().to_degrees());
      assert!((xy.y().to_degrees() - y).abs() < 1e-9, "xi={xi}, eta={eta}: y {} != {y}", xy.y().to_degrees());
      let back = proj
        .unproj_lonlat(&ProjXY::new(x.to_radians(), y.to_radians()))
        .unwrap_or_else(|| panic!("xi={xi}, eta={eta}: unproj({x}, {y}) returned None"));
      assert!(ang_dist_deg(&back, &lonlat) < 1e-9);
    }
  }
}

#[test]
fn test_sin_slant_round_trip() {
  // Every position that `proj` maps to the plane must come back from `unproj`.
  let proj = SinSlant::new(0.2, -0.3);
  let n = 90;
  for i in 0..=n {
    let lat = (-90.0 + 180.0 * i as f64 / n as f64).to_radians();
    for j in 0..(2 * n) {
      let lon = (360.0 * j as f64 / (2 * n) as f64).to_radians();
      let lonlat = LonLat::new(lon, lat);
      if let Some(xy) = proj.proj_lonlat(&lonlat) {
        let back = proj
          .unproj_lonlat(&xy)
          .unwrap_or_else(|| panic!("unproj returned None for proj({lon}, {lat}) = ({}, {})", xy.x(), xy.y()));
        assert!(ang_dist_deg(&back, &lonlat) < 1e-9);
      }
    }
  }
}

#[test]
fn test_sin_slant_unproj_large_eta() {
  // NCP is the slant SIN with xi = 0 and eta = cot(dec0). For such large eta the inverse must
  // still return a unit vector (`XYZ::new` asserts it in debug builds) and the right position.
  for dec0 in [22.0_f64, 10.0, 2.0] {
    let proj = SinSlant::new(0.0, 1.0 / dec0.to_radians().tan());
    // Steps of 0.05 deg around the reference point (all visible: the limb passes through
    // (0, -dec0)), and steps of 10 deg out to 75 deg, where the plane coordinates are large;
    // `proj` skips the hidden positions.
    for (n, step) in [(40, 0.05), (8, 10.0)] {
      for i in -n..n {
        for j in -n..n {
          let (lon, lat) = (step * (i as f64 + 0.5), step * (j as f64 + 0.5));
          let lonlat = LonLat::new(lon.to_radians(), lat.to_radians());
          if let Some(xy) = proj.proj_lonlat(&lonlat) {
            let xyz = mapproj::CanonicalProjection::unproj(&proj, &xy)
              .unwrap_or_else(|| panic!("dec0={dec0}: unproj returned None for proj({lon}, {lat})"));
            let norm2 = xyz.x().powi(2) + xyz.y().powi(2) + xyz.z().powi(2);
            assert!((1.0 - norm2).abs() < 1e-15, "dec0={dec0}, ({lon}, {lat}): squared norm {norm2}");
            let back = proj.unproj_lonlat(&xy).unwrap();
            assert!(ang_dist_deg(&back, &lonlat) < 1e-9, "dec0={dec0}, ({lon}, {lat})");
          }
        }
      }
    }
  }
}

#[test]
fn test_sin_slant_unproj_limb_not_nan() {
  // A position on the limb that the domain test accepts
  let proj = SinSlant::new(3.0, -4.0);
  let xy = ProjXY::new(4.997069206015921, -5.146264749296874);
  let xyz = mapproj::CanonicalProjection::unproj(&proj, &xy).unwrap();
  assert!(xyz.x().is_finite() && xyz.y().is_finite() && xyz.z().is_finite(), "{xyz:?}");
}

#[test]
fn test_sin_slant_bounds() {
  // The images of the visible positions lie inside `bounds()` and reach it (at the limb).
  for (xi, eta) in [(0.2, -0.3), (-0.4, 0.15), (0.0, 0.5)] {
    let proj = SinSlant::new(xi, eta);
    let b = proj.bounds();
    let (bx, by) = (b.x_bounds().as_ref().unwrap(), b.y_bounds().as_ref().unwrap());
    let (mut x0, mut x1, mut y0, mut y1) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
    let n = 360;
    for i in 0..=n {
      let lat = (-90.0 + 180.0 * i as f64 / n as f64).to_radians();
      for j in 0..(2 * n) {
        let lon = (360.0 * j as f64 / (2 * n) as f64).to_radians();
        if let Some(xy) = proj.proj_lonlat(&LonLat::new(lon, lat)) {
          (x0, x1, y0, y1) = (x0.min(xy.x()), x1.max(xy.x()), y0.min(xy.y()), y1.max(xy.y()));
        }
      }
    }
    for (name, (lo, hi), r) in [("x", (x0, x1), bx), ("y", (y0, y1), by)] {
      let (start, end) = (*r.start(), *r.end());
      assert!(start - 1e-12 <= lo && hi <= end + 1e-12, "({xi}, {eta}): {name} images {lo}..{hi} outside bounds {r:?}");
      assert!(lo - start < 1e-3 && end - hi < 1e-3, "({xi}, {eta}): {name} images {lo}..{hi} far inside bounds {r:?}");
    }
  }
}
