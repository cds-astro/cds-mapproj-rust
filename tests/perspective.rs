use mapproj::{
  zenithal::{azp::Azp, szp::Szp},
  LonLat, ProjXY, Projection,
};

// Reference values from wcslib 8.4 (via Astropy 7.2.0) for CTYPE = RA---AZP/DEC--AZP and
// RA---SZP/DEC--SZP with CRVAL = (0, 0), CDELT = 1 and the given PV2_m: the intermediate world
// coordinates (in degrees) are the projection plane coordinates.
// ((lon, lat), (x, y)), all in degrees.
type Points = [((f64, f64), (f64, f64)); 2];

// (mu, phi_c, theta_c)
const SZP_CASES: [((f64, f64, f64), Points); 3] = [
  ((0.5, 120.0, 45.0), [
    ((30.0, 20.0), (34.0124952294747, 24.337677490744564)),
    ((-40.0, 50.0), (-27.351428336315013, 76.30430646919874)),
  ]),
  ((2.0, 30.0, 60.0), [
    ((10.0, 30.0), (10.737403067603708, 27.454197344201855)),
    ((-20.0, -10.0), (-19.03620524886172, -11.621144963512922)),
  ]),
  ((-0.5, 40.0, 30.0), [
    ((20.0, 40.0), (14.453666170232664, 70.12122427261171)),
    ((-15.0, 25.0), (-19.293286516947, 32.82283895513774)),
  ]),
];

// (mu, gamma)
const AZP_CASES: [((f64, f64), Points); 2] = [
  ((-0.5, 20.0), [
    ((5.0, 10.0), (5.884531722375709, 12.669190155917331)),
    ((-10.0, 5.0), (-11.028940260331693, 5.913294655967358)),
  ]),
  ((-2.0, 10.0), [
    ((5.0, 20.0), (4.17411603960457, 17.700393409053525)),
    ((-10.0, -15.0), (-9.580479034388608, -15.011289074417917)),
  ]),
];

// ((mu, gamma), (x, y)): plane points beyond the limb, where wcslib returns no position.
const AZP_BEYOND_LIMB: [((f64, f64), (f64, f64)); 2] = [
  ((2.0, 70.0), (5.0, -570.0)),
  ((-1.2, 75.0), (15.0, 460.0)),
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

fn check<P: Projection>(name: &str, proj: &P, points: &Points) {
  for &((lon, lat), (x, y)) in points {
    let lonlat = LonLat::new(lon.to_radians(), lat.to_radians());
    let xy = proj
      .proj_lonlat(&lonlat)
      .unwrap_or_else(|| panic!("{name}: proj({lon}, {lat}) returned None"));
    assert!((xy.x().to_degrees() - x).abs() < 1e-9, "{name}: x {} != {x}", xy.x().to_degrees());
    assert!((xy.y().to_degrees() - y).abs() < 1e-9, "{name}: y {} != {y}", xy.y().to_degrees());
    let back = proj
      .unproj_lonlat(&ProjXY::new(x.to_radians(), y.to_radians()))
      .unwrap_or_else(|| panic!("{name}: unproj({x}, {y}) returned None"));
    assert!(ang_dist_deg(&back, &lonlat) < 1e-9, "{name}: unproj({x}, {y}) is {:?}", back);
  }
}

#[test]
fn test_szp_vs_wcslib() {
  for ((mu, phi_c, theta_c), points) in SZP_CASES {
    let proj = Szp::from_params(mu, phi_c.to_radians(), theta_c.to_radians());
    check(&format!("SZP({mu}, {phi_c}, {theta_c})"), &proj, &points);
  }
}

#[test]
fn test_azp_vs_wcslib() {
  for ((mu, gamma), points) in AZP_CASES {
    let proj = Azp::from_params(mu, gamma.to_radians());
    check(&format!("AZP({mu}, {gamma})"), &proj, &points);
  }
}

#[test]
fn test_azp_beyond_limb() {
  for ((mu, gamma), (x, y)) in AZP_BEYOND_LIMB {
    let proj = Azp::from_params(mu, gamma.to_radians());
    let back = proj.unproj_lonlat(&ProjXY::new(x.to_radians(), y.to_radians()));
    assert!(back.is_none(), "AZP({mu}, {gamma}): unproj({x}, {y}) is {:?}", back);
  }
}

#[test]
fn test_szp_round_trip() {
  // |mu| < 1: every position that `proj` maps to the plane must come back from `unproj`.
  for (mu, phi_c, theta_c) in [(0.5, 120.0, 45.0), (-0.5, 40.0, 30.0), (0.3, 210.0, 20.0)] {
    let proj = Szp::from_params(mu, f64::to_radians(phi_c), f64::to_radians(theta_c));
    let n = 60;
    for i in 0..=n {
      let lat = (-90.0 + 180.0 * i as f64 / n as f64).to_radians();
      for j in 0..(2 * n) {
        let lon = (360.0 * j as f64 / (2 * n) as f64).to_radians();
        let lonlat = LonLat::new(lon, lat);
        if let Some(xy) = proj.proj_lonlat(&lonlat) {
          let back = proj.unproj_lonlat(&xy).unwrap();
          assert!(ang_dist_deg(&back, &lonlat) < 1e-7, "SZP({mu}, {phi_c}, {theta_c}) at ({lon}, {lat})");
        }
      }
    }
  }
}
