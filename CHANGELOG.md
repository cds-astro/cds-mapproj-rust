# `mapproj` Change Log

## 0.4.1

### Add

* `Air::from_param` accepts `rho_b = 0`, the FITS default `theta_b = 90 deg`

### Fix

* Fix SIP support
* `XYZ::new` debug assertions failed on rotated vectors with a component of 1 + 2^-52
* `XYZ::new` debug assertion failed on deprojected and rotated vectors whose squared norm, as
  computed there, differs from 1 by 5 * 2^-52 (the tolerance was 1e-15, now 1e-14)
* `WcsImgXY2ProjXY::inverse` transposed the off-diagonal terms of the inverse CD matrix
* `WcsImgXY2ProjXY::from_cr` built the transpose of the CDELTi + CROTA2 matrix
* `SinSlant::unproj` used `yp` instead of `zp` in its domain test, rejecting valid positions;
  the doc of `SinSlant::new` now says that `xi` is `PVi_1a` (not `-PVi_1a`)
* `SinSlant::bounds()` was `-1..=1 + 2 xi` (operator precedence) instead of the image extent
  `xi -/+ sqrt(1 + xi^2)`, likewise for `eta`
* `SinSlant::unproj` lost precision for large `xi` or `eta` (cancellation in the discriminant of
  its quadratic), its result failed the unit-norm debug assertion of `XYZ::new`, and on the limb
  it could have NaN components
* `Szp`: wrong point of projection (`phi_c` acted as `-phi_c` for `mu > 0` and as
  `180 deg - phi_c` for `mu < 0`), wrong deprojection whenever `mu * sin(theta_c) != 0`
* `Azp`: projection rejected every position for `-1 < mu < 0`, deprojection rejected every
  position for `mu < -1`
* `Azp::bounds()` enclosed only the image of the hemisphere `theta >= 0` (for `gamma = 0`), not
  the whole image up to the limb; `Szp::bounds()` was unbounded also when the image is bounded
  (`|mu sin(theta_c)| > 1`)
* `Par`: the `y` coordinate lacked the factor `pi` of FITS WCS (`y = 180 deg * sin(theta / 3)`)

## 0.4.0

Released 2025-02-10

### Add

* Add a constructor for defining a rotation matrix from a lonlat + position angle


## 0.3.0

Released 2022-12-13

### Fix

* Conic COE proj (x instead of z in projection) 
* Conic unproj arctan (`r` parameter was important because of possible negative sign)

### Changed

* Add `bounds` and  `is_in_valid_proj_area` methods projections
* In `unproj` check if the (X, Y) cooridnates are in the projection plane valid area
* `ProjXY2ImgXY` now an trait with implementations.
* Support SIP in a different struct implementing `ProjXY2ImgXY`
* Add `BasicImgXY2ProjXY` and `ReversedEastPngImgXY2ProjXY`
* Conic proj default parameters

--------------------------------------------------------------------------------


## 0.2.0

Released 2022-11-18

### Changed

* rename `Img2LonLat` in `Img2Celestial` and add the `XYZ` in input/output
  in addition to `LonLat`

### Add

* Add `sin` example in test and in README
* Add public method `x()`, `y()`, `z()`
* Add `set_proj_center_from_xx` in `Img2Celestial`

--------------------------------------------------------------------------------


## 0.1.0

Released 2022-11-18


