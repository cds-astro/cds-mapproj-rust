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

// Largest r such that `r * (cos(t), sin(t))` is in the valid projection area (assumed to be
// star-shaped around the origin, inside the radius `r_max`).
fn limb_radius<P: Projection>(proj: &P, t: f64, r_max: f64) -> f64 {
  let (s, c) = t.sin_cos();
  let (mut lo, mut hi) = (0.0, r_max);
  for _ in 0..100 {
    let r = 0.5 * (lo + hi);
    if proj.is_in_valid_proj_area(&ProjXY::new(r * c, r * s)) { lo = r } else { hi = r }
  }
  lo
}

// Largest value of `f(t)`, `t` in `[0, 2pi]`: coarse scan, then golden section search.
fn max_over_angle(f: impl Fn(f64) -> f64) -> f64 {
  let n = 720;
  let step = std::f64::consts::TAU / n as f64;
  let i = (0..n).max_by(|&i, &j| f(i as f64 * step).total_cmp(&f(j as f64 * step))).unwrap();
  let (mut a, mut b) = ((i as f64 - 1.0) * step, (i as f64 + 1.0) * step);
  let g = 0.5 * (5f64.sqrt() - 1.0);
  for _ in 0..100 {
    let (c, d) = (b - g * (b - a), a + g * (b - a));
    if f(c) > f(d) { b = d } else { a = c }
  }
  f(0.5 * (a + b))
}

// The images of the sampled positions lie inside `bounds()`, and the extreme points of the valid
// projection area (on the image of the limb) reach `bounds()`.
fn check_bounds<P: Projection>(name: &str, proj: &P) {
  let b = proj.bounds();
  let (bx, by) = (b.x_bounds().as_ref().unwrap(), b.y_bounds().as_ref().unwrap());
  let n = 360;
  for i in 0..=n {
    let lat = (-90.0 + 180.0 * i as f64 / n as f64).to_radians();
    for j in 0..(2 * n) {
      let lon = (360.0 * j as f64 / (2 * n) as f64).to_radians();
      if let Some(xy) = proj.proj_lonlat(&LonLat::new(lon, lat)) {
        assert!(bx.start() - 1e-12 <= xy.x() && xy.x() <= bx.end() + 1e-12, "{name}: x = {} outside {bx:?}", xy.x());
        assert!(by.start() - 1e-12 <= xy.y() && xy.y() <= by.end() + 1e-12, "{name}: y = {} outside {by:?}", xy.y());
      }
    }
  }
  let r_max = 2.0 * [bx.start(), bx.end(), by.start(), by.end()].iter().fold(0.0, |m: f64, v| m.max(v.abs()));
  let x1 = max_over_angle(|t| limb_radius(proj, t, r_max) * t.cos());
  let x0 = -max_over_angle(|t| -limb_radius(proj, t, r_max) * t.cos());
  let y1 = max_over_angle(|t| limb_radius(proj, t, r_max) * t.sin());
  let y0 = -max_over_angle(|t| -limb_radius(proj, t, r_max) * t.sin());
  for (v, bound) in [(x0, bx.start()), (x1, bx.end()), (y0, by.start()), (y1, by.end())] {
    assert!((v - bound).abs() < 1e-9, "{name}: valid area {x0}..{x1}, {y0}..{y1} != bounds {bx:?}, {by:?}");
  }
}

#[test]
fn test_azp_bounds() {
  check_bounds("AZP()", &Azp::new());
  for (mu, gamma) in [(2.0, 30.0), (2.0, -30.0), (-2.0, 10.0), (-1.5, -20.0), (5.0, 75.0), (-3.0, 60.0)] {
    check_bounds(&format!("AZP({mu}, {gamma})"), &Azp::from_params(mu, f64::to_radians(gamma)));
  }
  // |mu cos(gamma)| <= 1: unbounded image
  for (mu, gamma) in [(2.0, 70.0), (0.5, 0.0), (-0.5, 20.0), (1.0, 0.0)] {
    let b = Azp::from_params(mu, f64::to_radians(gamma));
    assert!(b.bounds().x_bounds().is_none() && b.bounds().y_bounds().is_none(), "AZP({mu}, {gamma})");
  }
}

#[test]
fn test_szp_bounds() {
  for (mu, phi_c, theta_c) in [(2.0, 30.0, 60.0), (-2.0, 200.0, 45.0), (3.0, 120.0, -40.0), (1.5, 300.0, 90.0), (-4.0, 10.0, -20.0)] {
    let proj = Szp::from_params(mu, f64::to_radians(phi_c), f64::to_radians(theta_c));
    check_bounds(&format!("SZP({mu}, {phi_c}, {theta_c})"), &proj);
  }
  // |mu sin(theta_c)| <= 1: unbounded image
  for (mu, phi_c, theta_c) in [(0.0, 0.0, 90.0), (2.0, 30.0, 20.0), (0.5, 120.0, 45.0)] {
    let b = Szp::from_params(mu, f64::to_radians(phi_c), f64::to_radians(theta_c));
    assert!(b.bounds().x_bounds().is_none() && b.bounds().y_bounds().is_none(), "SZP({mu}, {phi_c}, {theta_c})");
  }
}
