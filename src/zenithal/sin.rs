//! Orthographic projections.

use crate::{CanonicalProjection, CustomFloat, ProjBounds, ProjXY, XYZ};

/// Orthographic projection.
pub struct Sin;

impl Default for Sin {
  fn default() -> Self {
    Self::new()
  }
}

impl Sin {
  pub fn new() -> Self {
    Self
  }
}

impl CanonicalProjection for Sin {
  
  const NAME: &'static str = "Orthographic";
  const WCS_NAME: &'static str = "SIN";

  fn bounds(&self) -> &ProjBounds {
    const PROJ_BOUNDS: ProjBounds = ProjBounds::new(
      Some(-1.0..=1.0),
      Some(-1.0..=1.0)
    );
    &PROJ_BOUNDS
  }
  
  fn proj(&self, xyz: &XYZ) -> Option<ProjXY> {
    if xyz.x >= 0.0 {
      Some(ProjXY::new(xyz.y, xyz.z))
    } else { // Back hemisphere
      None
    }
  }

  fn unproj(&self, xy: &ProjXY) -> Option<XYZ> {
    let r2 = xy.x.pow2() + xy.y.pow2();
    if r2 <= 1.0 {
      let x = (1.0 - r2).sqrt(); //  since x^2 + y^2 + z^2 = 1
      Some(XYZ::new(x, xy.x, xy.y))
    } else {
      None
    }
  }
}

/// Slant Orthographic projection.
pub struct SinSlant {
  xi: f64,
  eta: f64,
  xp: f64,
  yp: f64,
  zp: f64,
  proj_bounds: ProjBounds,
}

impl SinSlant {
  
  /// # Params
  /// * `xi`: corresponds to `PVi_1a` in WCS
  /// * `eta`: corresponds to `PVi_2a` in WCS
  /// # Remark
  /// if `xi = eta = 0`, use `Sin` instead of `SinSlant` 
  pub fn new(xi: f64, eta: f64) -> Self {
    let tg2 = xi.pow2() + eta.pow2();
    let tmp = (1.0 + tg2).sqrt();
    // The image of the visible hemisphere is bounded by the limb, the great circle perpendicular
    // to the projection direction (1, xi, eta): X in xi -/+ sqrt(1 + xi^2), likewise for Y.
    let (dx, dy) = ((1.0 + xi.pow2()).sqrt(), (1.0 + eta.pow2()).sqrt());
    Self {
      xi, eta,
      xp: -1.0 / tmp,
      yp: -xi / tmp,
      zp: -eta / tmp,
      proj_bounds: ProjBounds::new(
        Some((xi - dx)..=(xi + dx)),
        Some((eta - dy)..=(eta + dy))
      )
    }
  }
}

impl CanonicalProjection for SinSlant {

  const NAME: &'static str = "Slant orthographic";
  const WCS_NAME: &'static str = "SIN";

  fn bounds(&self) -> &ProjBounds {
    &self.proj_bounds
  }
  
  fn proj(&self, xyz: &XYZ) -> Option<ProjXY> {
    let s = xyz.x * self.xp + xyz.y * self.yp + xyz.z * self.zp;
    if s <= 0.0 {
      let s = 1.0 - xyz.x;
      Some(ProjXY::new(xyz.y + self.xi * s, xyz.z + self.eta * s))
    } else {
      None
    }
  }

  fn unproj(&self, pos: &ProjXY) -> Option<XYZ> {
    let x2d = pos.x;
    let y2d = pos.y;
    let r2 = x2d.pow2() + y2d.pow2();
    let s = self.xp + x2d * self.yp + y2d * self.zp;
    let v = (1.0 - self.xp * s).pow2()
      + (x2d - self.yp * s).pow2()
      + (y2d - self.zp * s).pow2();
    if v < 1.0 {
      // The line through M = (1, X, Y) along P = (xp, yp, zp) meets the unit sphere at M + t P with
      // t = -s -/+ sqrt(1 - v), first on the visible side. That difference cancels around the
      // reference point, so t comes from the product of the two roots, X^2 + Y^2 (s < 0 here).
      let t = r2 / ((1.0 - v).sqrt() - s);
      let (x, y, z) = (1.0 + self.xp * t, x2d + self.yp * t, y2d + self.zp * t);
      // A unit vector up to rounding, which the norm removes
      let n = (x.pow2() + y.pow2() + z.pow2()).sqrt();
      Some(XYZ::new(x / n, y / n, z / n))
    } else {
      None
    }
  }
}
