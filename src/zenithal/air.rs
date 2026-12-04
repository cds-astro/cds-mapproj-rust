//! Airy projection.

use std::f64::consts::PI;

use crate::{CanonicalProjection, CustomFloat, ProjBounds, ProjXY, XYZ};

static HALF_PI: f64 = 0.5 * PI;

/// Airy projection.
pub struct Air {
  /// Angular distance (in radians) from the proj center at which error is minimized
  rho_b: f64,
  /// Precomputed constant deriving from `rho_b`
  cte_b: f64,
  /// Max number of iteration for the Newton-Raphson iterative method.
  n_iter: u8,
  /// Precision for the Newton-Raphson iterative method
  eps: f64,
}

impl Default for Air {
  fn default() -> Self {
    Self::new()
  }
}

impl Air {
  
  /// AIR with `rho_b = pi/2`, i.e. `theta_b = 0`; the FITS default `theta_b = 90 deg` is
  /// `from_param(0.0)`.
  pub fn new() -> Self {
    Self::from_param(HALF_PI)
  }
  
  /// # Params
  /// * `rho_b`: angular distance (in radians) from the proj center within which the error is
  ///   minimized, i.e. `90 deg - theta_b` with `theta_b` the WCS parameter `PVi_1a` (whose
  ///   default, 90 deg, means `rho_b = 0`)
  /// # Panics
  /// * if `cos(rho_b) = -1`, i.e. `rho_b = pi`
  pub fn from_param(rho_b: f64) -> Self {
    assert!(rho_b.cos() > -1.0, "In AIR, rho_b must not be pi");
    // cte_b = 2 ln(cos(rho_b / 2)) / tan^2(rho_b / 2) = ln(c2) c2 / s2 with c2 = cos^2(rho_b / 2)
    // and s2 = sin^2(rho_b / 2); ln(c2) is computed as ln_1p(-s2) for small rho_b (where cte_b
    // tends to -1) and as ln(c2) near pi, to stay accurate in both cases.
    let (s, c) = (0.5 * rho_b).sin_cos();
    let (s2, c2) = (s.pow2(), c.pow2());
    let ln_c2 = if s2 < 0.5 { (-s2).ln_1p() } else { c2.ln() };
    let cte_b = if s2 == 0.0 { -1.0 } else { ln_c2 * c2 / s2 };
    Self {
      rho_b,
      cte_b,
      n_iter: 100,
      eps: (1.0_f64 / (2.0_f64 * 60.0 * 60.0 * 1000.0 * 2000.0)).to_radians() / PI // <=> max error of 1 mas (at b = PI)
    }
  }
  
  /// Get the value of the `rho_b` parameter.
  pub fn rho_b(&self) -> f64 {
    self.rho_b
  }
  
  /// Set the max number of iteration for the Newton-Raphson iterative method.
  pub fn set_n_iter(&mut self, n_iter: u8) {
    self.n_iter = n_iter;
  }

  /// Set precision for the Newton-Raphson iterative method
  pub fn set_eps(&mut self, eps: f64) {
    self.eps = eps;
  }

  fn newton_solve(&self, big_r: f64) -> f64 {
    let mut x = 0.0_f64;
    let mut x_p_1 = 1.0 + x;
    let mut x_m_1 = 1.0 - x;
    let mut ln = (0.5 * x_p_1).ln();
    let mut sqrt_1_p_x = x_p_1.sqrt();
    let mut sqrt_1_m_x = x_m_1.sqrt();
    let mut sqrt_1p_1m = -sqrt_1_p_x / sqrt_1_m_x;
    let mut i = 0_u8;
    let mut f = sqrt_1p_1m * ln + (self.cte_b / sqrt_1p_1m) - big_r;
    while i < self.n_iter && f.abs() > self.eps {
      x -= -sqrt_1_p_x * sqrt_1_m_x * f / (1.0 + ln / x_m_1 - self.cte_b / x_p_1);
      if x <= -1.0 {
        x = -1.0 + 1e-14;
      } else if x >= 1.0 {
        x =  1.0 - 1e-14;
      }
      x_p_1 = 1.0 + x;
      x_m_1 = 1.0 - x;
      ln = (0.5 * x_p_1).ln();
      sqrt_1_p_x = x_p_1.sqrt();
      sqrt_1_m_x = x_m_1.sqrt();
      sqrt_1p_1m = -sqrt_1_p_x / sqrt_1_m_x;
      i += 1;
      f = sqrt_1p_1m * ln + (self.cte_b / sqrt_1p_1m) - big_r
    }
    x
  }
}



impl CanonicalProjection for Air {

  const NAME: &'static str = "Airy";
  const WCS_NAME: &'static str = "AIR";

  fn bounds(&self) -> &ProjBounds {
    const PROJ_BOUNDS: ProjBounds = ProjBounds::new(
      None,
      None
    );
    &PROJ_BOUNDS
  }
  
  fn proj(&self, xyz: &XYZ) -> Option<ProjXY> {
    let x_p_1 = xyz.x + 1.0;
    if xyz.x == 1.0 { // rho = 0
      Some(ProjXY::new(0.0, 0.0))
    } else if x_p_1 == 0.0 { // rho = PI
      debug_assert!(xyz.x == -1.0);
      None
    } else {
      // Compute R/sin(rho): r over sin rho
      debug_assert!(1.0 - xyz.x > 0.0, "1 - x must be > 0");
      let r_o_sr = (0.5 * x_p_1).ln() / (xyz.x - 1.0) - (self.cte_b / x_p_1);
      debug_assert!(r_o_sr >= 0.0, "r: {} < 0", r_o_sr);
      Some(ProjXY::new(xyz.y * r_o_sr, xyz.z * r_o_sr))
    }
  }

  fn unproj(&self, pos: &ProjXY) -> Option<XYZ> {
    let big_r = (pos.x.pow2() + pos.y.pow2()).sqrt();
    if big_r == 0.0 {
      Some(XYZ::new(1.0, 0.0, 0.0))
    } else {
      let x = self.newton_solve(big_r);
      let w = (1.0 - x.pow2()).sqrt() / big_r;
      Some(XYZ::new(x, pos.x * w, pos.y * w))
    }
  }
}

   

