/*~--------------------------------------------------------------------------~*
 * Copyright (c) 2017 Triad National Security, LLC
 * All rights reserved.
 *~--------------------------------------------------------------------------~*/

/*~--------------------------------------------------------------------------~*
 *
 * /@@@@@@@@  @@           @@@@@@   @@@@@@@@ @@@@@@@  @@      @@
 * /@@/////  /@@          @@////@@ @@////// /@@////@@/@@     /@@
 * /@@       /@@  @@@@@  @@    // /@@       /@@   /@@/@@     /@@
 * /@@@@@@@  /@@ @@///@@/@@       /@@@@@@@@@/@@@@@@@ /@@@@@@@@@@
 * /@@////   /@@/@@@@@@@/@@       ////////@@/@@////  /@@//////@@
 * /@@       /@@/@@//// //@@    @@       /@@/@@      /@@     /@@
 * /@@       @@@//@@@@@@ //@@@@@@  @@@@@@@@ /@@      /@@     /@@
 * //       ///  //////   //////  ////////  //       //      //
 *
 *~--------------------------------------------------------------------------~*/

/**
 * @file density_profiles.h
 * @author Oleg Korobkin
 * @date January 2019
 * @brief Interface to select various density profiles
 *
 * Notes:
 *  - all spherical density profiles have support with radius R = 1;
 *  - all profiles are normalized to total mass M = 1.
 */

#ifndef DENSITY_PROFILES_H
#define DENSITY_PROFILES_H

#include "params.h"
#include "tree.h"
#include "user.h"
#include "math_utils.h"
#include <boost/algorithm/string.hpp>
#include <algorithm>
#include <math.h>
#include <stdlib.h>
#include "lane_emden.h"
#include "h5aux.h"

namespace density_profiles {

// spherical density profile function
typedef double (*radial_function_t)(const double);
static radial_function_t spherical_density_profile = NULL;
static radial_function_t spherical_mass_profile = NULL;
static radial_function_t spherical_drho_dr = NULL;
static radial_function_t spherical_density_scale = NULL;
static radial_function_t spherical_alpha2 = NULL;
static radial_function_t spherical_dalpha2_dr = NULL;
static radial_function_t spherical_beta2 = NULL;
static radial_function_t spherical_dbeta2_dr = NULL;

// N-dimensional (N=2,3) density profile function and its gradient
typedef double (*function_ndim_t)(const point_t &);
typedef point_t (*grad_function_ndim_t)(const point_t &);
static function_ndim_t density_ndim = NULL;
static grad_function_ndim_t grad_density_ndim = NULL;

// constants for the mesa density
static double mesa_rho0;
static double mesa_q;     // ratio of the slope width to the radius

// constants for the shell profile density
static double shell_rho0;
static double shell_h;    // if >0: fraction of the radius for the hole
static double shell_q1;   // inner rim width wrt the radius
static double shell_q2;   // outer rim width wrt the radius
static double shell_al;   // power-law index in the body of the shell
static double shell_am, shell_bm; // inner rim parabola coefficients
static double shell_ap, shell_bp; // outer rim parabola coefficients
static double shell_ma, shell_mb; // enclosed mass at the rim joints
static double shell_gmq;          // outer rim mass antiderivative at r = 1-q2

// constants for the "parker_shell" profile (see rho_parker_shell_density)
static double pshell_rho0;           // normalization to unit mass
static double pshell_h, pshell_xp;   // hole edge, inner end of Parker segment
static double pshell_xb, pshell_q2;  // body joint (= R_b/R), outer rim width
static double pshell_al;             // power-law index in the body
static double pshell_sb, pshell_ub;  // R_b/r_c and v(R_b)/v_c of the wind
static double pshell_am, pshell_bm;  // inner buffer parabola coefficients
static double pshell_ap, pshell_bp;  // outer rim parabola coefficients
static double pshell_ma, pshell_mb, pshell_mc; // enclosed mass at x_p, x_b, 1-q2
static double pshell_gmq;            // outer rim mass antiderivative at 1-q2
static std::vector<double> pshell_xgrid, pshell_mgrid; // mass of the Parker segment

// tabulated density profiles
static std::vector<double> rad_grid;
static std::vector<double> rho_grid;
static std::vector<double> mass_grid;
static std::vector<double> drhodr_grid;
static std::vector<double> alpha2_grid;
static std::vector<double> dalpha2dr_grid;
static std::vector<double> beta2_grid;
static std::vector<double> dbeta2dr_grid;

static std::vector<double> theta_grid;
static std::vector<double> phi_grid;
static double phi_grid_min;

static std::vector<double> p_grid;
static std::vector<double> ie_grid;
static std::vector<double> eps_grid;
static std::vector<double> ye_grid;
static std::vector<double> temp_grid;
static std::vector<double> vr_grid;
static std::vector<double> vt_grid;
static std::vector<double> vp_grid;

// components of the density gradient in 3D
static std::vector<double> drhodx_grid;
static std::vector<double> drhody_grid;
static std::vector<double> drhodz_grid;

// interpolator objects
//
static interp::linear_interpolator_3d_nug rho_interp;
static interp::linear_interpolator_3d_nug p_interp;
static interp::linear_interpolator_3d_nug ie_interp;
static interp::linear_interpolator_3d_nug eps_interp;
static interp::linear_interpolator_3d_nug temp_interp;
static interp::linear_interpolator_3d_nug ye_interp;
static interp::linear_interpolator_3d_nug vr_interp;
static interp::linear_interpolator_3d_nug vt_interp;
static interp::linear_interpolator_3d_nug vp_interp;
static interp::linear_interpolator_3d_nug drho_dx_interp;
static interp::linear_interpolator_3d_nug drho_dy_interp;
static interp::linear_interpolator_3d_nug drho_dz_interp;

double rho_ndim_from_data_grid(const point_t & rp);
point_t grad_rho_ndim_from_data_grid(const point_t & rp);

/**
 * @brief  constant uniform density in a domain of radius R = 1,
 *         normalized such that the total mass M = 1
 * @param  r     - spherical radius
 */
double
rho_constant_density(const double r) {
  double rho = 0.0;
  if constexpr(gdimension == 1)
    rho = 0.5;

  if constexpr(gdimension == 2)
    rho = 1.0 / M_PI;

  if constexpr(gdimension == 3)
    rho = 0.75 / M_PI;
  return rho;
}

double
mass_constant_density(const double r) {
  double mass = 0.0;
  if constexpr(gdimension == 1)
    mass = r;

  if constexpr(gdimension == 2)
    mass = SQ(r);

  if constexpr(gdimension == 3)
    mass = CU(r);

  return mass;
}

double
drhodr_constant_density(const double r) {
  return 0.;
}

/**
 * @brief  parabolic density
 * @param  r     - spherical radius
 */
double
rho_parabolic_density(const double r) {
  double rho = 0.0;
  if constexpr(gdimension == 1)
    rho = 0.75 * (1. - SQ(r));

  if constexpr(gdimension == 2)
    rho = 2. / M_PI * (1. - SQ(r));

  if constexpr(gdimension == 3)
    rho = 15. / (8. * M_PI) * (1. - SQ(r));

  return rho;
}

double
mass_parabolic_density(const double r) {
  double mass = 0.0;
  if constexpr(gdimension == 1)
    mass = 0.5 * r * (3.0 - SQ(r));

  if constexpr(gdimension == 2)
    mass = SQ(r) * (2. - SQ(r));

  if constexpr(gdimension == 3)
    mass = 0.5 * CU(r) * (5. - 3. * SQ(r));

  return mass;
}

double
drhodr_parabolic_density(const double r) {
  double drhodr = 0.0;
  if constexpr(gdimension == 1)
    drhodr = -1.5 * r;

  if constexpr(gdimension == 2)
    drhodr = -4. / M_PI * r;

  if constexpr(gdimension == 3)
    drhodr = -15. / (4. * M_PI) * r;

  return drhodr;
}

/**
 * @brief  spherical "mesa" density: flat top and steep slopes
 *
 *           / rho0                      if r < r0;
 *           |
 * rho(r) = <  rho0 (1 - (r-r0)^2/dr^2)  if r0 < r < 1;
 *           |
 *           \ 0                         if r > 1.
 *
 * @param  r     - spherical radius
 */
double
mesa_mass_helper(const double r) {
  const double dr = mesa_q, r0 = 1. - mesa_q;
  double mm = 0.0;

  if constexpr(gdimension == 2)
    mm = SQ(r)*(1. - (.5*SQ(r) + SQ(r0))/SQ(dr)) +
         (.5*CU(r0) + 4.*CU(r))*r0/(3.*SQ(dr));

  if constexpr(gdimension == 3)
    mm = CU(r0) / 3. + (CU(r) - CU(r0)) / 3. * (1. - SQ(r0) / SQ(dr)) +
         r0 * (SQ(r) - SQ(r0)) * (SQ(r) + SQ(r0)) / (2. * SQ(dr)) -
         (SQ(r) * CU(r) - SQ(r0) * CU(r0)) / (5 * SQ(dr));
  return mm;
}

double
rho_mesa_density(const double r) {
  double rho = 0.0;
  const double r0 = 1. - mesa_q;
  if(r < 1. - mesa_q)
    rho = mesa_rho0;
  else if(r < .9999)
    rho = mesa_rho0 * (1. - SQ(r - r0) / SQ(mesa_q));
  return rho;
}

double
mass_mesa_density(const double r) {
  const double dr = mesa_q, r0 = 1. - mesa_q;
  double m = 0.0;
  if constexpr(gdimension == 1) {
    if(r < 1. - mesa_q)
      m = 2. * mesa_rho0 * r;
    else if(r - 1. < 1e-12)
      m = 2. * mesa_rho0 * (r - CU(r - r0) / (3. * SQ(dr)));
  }
  if constexpr(gdimension == 2) {
    if(r < 1. - mesa_q)
      m = M_PI * mesa_rho0 * SQ(r);
    else if(r - 1. < 1e-12)
      m = M_PI * mesa_rho0 * mesa_mass_helper(r);
  }
  if constexpr(gdimension == 3) {
    if(r < 1. - mesa_q)
      m = 4. * M_PI / 3. * mesa_rho0 * CU(r);
    else if(r - 1. < 1e-12)
      m = 4. * M_PI * mesa_rho0 * mesa_mass_helper(r);
  }
  return m;
}

double
drhodr_mesa_density(const double r) {
  double drhodr = 0.0;
  const double r0 = 1. - mesa_q;
  if(r > 1. - mesa_q and r < .9999)
    drhodr = -2. * mesa_rho0 * (r - r0) / SQ(mesa_q);
  return drhodr;
}

/**
 * @brief  spherical shell: power-law density with gradual boundaries
 *
 *                / 0                        if r < h;
 *                |
 *                | am*s^2 + bm*s = P-(r)    if h <= r < h+q1,  s = r - h;
 *                |
 *  rho(r) = rho0 <  r^alpha                 if h+q1 <= r < 1 - q2;
 *                |
 *                | ap*t^2 + bp*t = P+(r)    if 1 - q2 <= r < 1, t = r - 1;
 *                |
 *                \ 0                        if 1 <= r.
 *
 * The two rims are the unique parabolas which vanish at the edges of the
 * shell (P-(h) = 0, P+(1) = 0) and join the power law smoothly, i.e. both
 * the value and the derivative are continuous at r = h+q1 and at r = 1-q2.
 * With a = h+q1, b = 1-q2, f(r) = r^alpha this gives:
 *
 *    am = (q1 f'(a) - f(a))/q1^2,    bm = (2 f(a) - q1 f'(a))/q1,
 *    ap = -(f(b) + q2 f'(b))/q2^2,   bp = -(2 f(b) + q2 f'(b))/q2.
 *
 * The widths of the inner (q1) and outer (q2) rims are independent; they are
 * set by shell_inner_rim_width and shell_outer_rim_width, each of which
 * falls back to shell_rim_width if not specified.
 *
 * For alpha = 0 this reduces to the flat-top ("mesa"-like) shell:
 * rho = rho0 (1 - (r-h-q1)^2/q1^2) and rho = rho0 (1 - (r-(1-q2))^2/q2^2).
 * For q1 = 0 (q2 = 0) the inner (outer) rim degenerates into a sharp edge,
 * i.e. the power law extends all the way to r = h (r = 1).
 * The rims stay non-negative as long as alpha*q1 <= 2(h+q1) (inner) and
 * alpha*q2 >= -2(1-q2) (outer). See doc/shell_profile.ipynb.
 */

/**
 * @brief  antiderivative of r^2 P-(r) in the inner rim, s = r - h
 */
double
shell_mass_helper_inner(const double s) {
  const double h = shell_h, am = shell_am, bm = shell_bm;
  return ((am / 5.) * s * SQ(SQ(s)) + ((bm + 2. * h * am) / 4.) * SQ(SQ(s)) +
          ((2. * h * bm + SQ(h) * am) / 3.) * CU(s) + (SQ(h) * bm / 2.) * SQ(s));
}

/**
 * @brief  antiderivative of r^2 P+(r) in the outer rim, t = r - 1
 */
double
shell_mass_helper_outer(const double t) {
  const double ap = shell_ap, bp = shell_bp;
  return ((ap / 5.) * t * SQ(SQ(t)) + ((bp + 2. * ap) / 4.) * SQ(SQ(t)) +
          ((2. * bp + ap) / 3.) * CU(t) + (bp / 2.) * SQ(t));
}

/**
 * @brief  power-law contribution to the mass between two radii:
 *         4pi \int_{r1}^{r2} r^(alpha+2) dr
 */
double
shell_mass_helper_body(const double r1, const double r2) {
  const double p = shell_al + 3.;
  if(fabs(p) < 1e-12) // alpha = -3: logarithmic case
    return 4. * M_PI * log(r2 / r1);
  return 4. * M_PI * (pow(r2, p) - pow(r1, p)) / p;
}

/**
 * @brief  precompute the rim coefficients and the mass integration constants
 *         from shell_h, shell_q1, shell_q2 and shell_al
 */
void
shell_init_coefficients() {
  const double q1 = shell_q1, q2 = shell_q2, al = shell_al;
  const double a = shell_h + q1, b = 1. - q2;
  // tolerance for round-off, e.g. h + q1 = 1 - q2 for a shell without a body
  const double tol = 1e-12;

  // the rims must fit between the hole and the outer edge of the shell
  if(q1 < 0.0 or q2 < 0.0 or shell_h < 0.0 or a > b + tol) {
    log_one(error) << "shell profile: invalid geometry: h = " << shell_h
                   << ", q1 = " << q1 << ", q2 = " << q2
                   << " (need h >= 0, q1 >= 0, q2 >= 0, h + q1 + q2 <= 1)"
                   << std::endl;
    assert(q1 >= 0.0 and q2 >= 0.0 and shell_h >= 0.0 and a <= b + tol);
  }

  // rim parabolas: tangent to r^alpha at the joints, zero at the edges.
  // For zero rim width the rim degenerates into a sharp edge of the shell:
  // its branch of the profile below is then never taken, and vanishing
  // coefficients also make its contribution to the enclosed mass vanish
  shell_am = shell_bm = shell_ap = shell_bp = 0.0;
  if(q1 > 0.0) {
    const double fa = pow(a, al), dfa = al * pow(a, al - 1.);
    shell_am = (q1 * dfa - fa) / SQ(q1);
    shell_bm = (2. * fa - q1 * dfa) / q1;
  }
  if(q2 > 0.0) {
    const double fb = pow(b, al), dfb = al * pow(b, al - 1.);
    shell_ap = -(fb + q2 * dfb) / SQ(q2);
    shell_bp = -(2. * fb + q2 * dfb) / q2;
  }

  // integration constants: mass enclosed at the two joints (for rho0 = 1)
  shell_ma = 4. * M_PI * shell_mass_helper_inner(q1);
  shell_mb = shell_ma + shell_mass_helper_body(a, b);
  shell_gmq = shell_mass_helper_outer(-q2);

  // the rims dip below zero outside of these bounds
  if(al * q1 > 2. * a)
    log_one(warn) << "shell profile: alpha = " << al << " is too steep for "
                  << "h = " << shell_h << ", q1 = " << q1
                  << ": density is negative inside the inner rim" << std::endl;
  if(al * q2 < -2. * b)
    log_one(warn) << "shell profile: alpha = " << al << " is too steep for "
                  << "q2 = " << q2
                  << ": density is negative inside the outer rim" << std::endl;
}

double
drhodr_shell_density(const double r) {
  assert(gdimension == 3);
  double drhodr = 0.0;
  const double small_eps = 1e-4;
  const double q1 = shell_q1, q2 = shell_q2;
  const double h = shell_h;
  if(r < h)
    drhodr = 0.0;
  else if(r < h + q1)
    drhodr = 2. * shell_am * (r - h) + shell_bm;
  else if(r < 1. - q2)
    // the check on alpha keeps 0*pow(0,-1) from turning into a NaN at r = 0,
    // which is reachable when both the hole and the rims have zero width
    drhodr = (shell_al == 0.0) ? 0.0 : shell_al * pow(r, shell_al - 1.);
  else if(r < 1. - small_eps)
    drhodr = 2. * shell_ap * (r - 1.) + shell_bp;
  return drhodr * shell_rho0;
}

double
rho_shell_density(const double r) {
  assert(gdimension == 3);
  double rho = 0.0;
  const double small_eps = 1e-4;
  const double q1 = shell_q1, q2 = shell_q2;
  const double h = shell_h;
  if(r < h)
    rho = 0.0;
  else if(r < h + q1) {
    const double s = r - h;
    rho = shell_am * SQ(s) + shell_bm * s;
  }
  else if(r < 1. - q2)
    rho = pow(r, shell_al);
  else if(r < 1. - small_eps) {
    const double t = r - 1.;
    rho = shell_ap * SQ(t) + shell_bp * t;
  }
  else
    rho = 0.0;
  return rho * shell_rho0;
}

double
mass_shell_density(const double r) {
  assert(gdimension == 3);
  double mass = 0.0;
  const double small_eps = 1e-4;
  const double q1 = shell_q1, q2 = shell_q2;
  const double h = shell_h;

  if(r < h)
    mass = 0.0;
  else if(r < h + q1) // integration constant vanishes: M(h) = 0
    mass = 4. * M_PI * shell_mass_helper_inner(r - h);
  else if(r < 1. - q2)
    mass = shell_ma + shell_mass_helper_body(h + q1, r);
  else {
    const double x = (r > 1. - small_eps) ? (1. - small_eps) : r;
    mass = shell_mb + 4. * M_PI * (shell_mass_helper_outer(x - 1.) - shell_gmq);
  }
  return mass * shell_rho0;
}

double
spherical_density_scale_shell(const double r) {
  assert(gdimension == 3);
  return shell_rho0;
}


/**
 * @brief  "parker_shell": the "shell" profile in which the inner rim is
 *         replaced by an inverted segment of an isothermal Parker wind and a
 *         parabolic buffer. It is the relaxation profile, in the unfolded
 *         radius, for an inflow test in which the steady wind already fills
 *         R_b <= r <= R_p at t = 0 (R_p beyond the sonic point), see
 *         notebooks/density_inversion_parker_wind.ipynb in the kn_ejecta
 *         setup. With x = r/R (R = sphere_radius):
 *
 *                / 0                              if x < h;
 *                | am*s^2 + bm*s                  if h <= x < x_p,  s = x - h;
 *  rho(x) = rho0 <  x_b^alpha (x_b/x)^4 u_b/u(x)  if x_p <= x < x_b;
 *                | x^alpha                        if x_b <= x < 1 - q2;
 *                | ap*t^2 + bp*t                  if 1 - q2 <= x < 1, t = x - 1;
 *                \ 0                              if 1 <= x.
 *
 *  - x_b = h + q1 = R_b/R is the extraction radius (q1 = inner rim width of
 *    the shell parameters, here the inner buffer plus the Parker segment);
 *  - the segment x_p <= x < x_b is the steady Parker wind between R_b and
 *    R_p = k r_c (k = parker_extent_over_sonic), inverted about R_b,
 *    rho~(x) = rho_P(R_b^2/r) (R_b/r)^6, so that x_p = x_b R_b/R_p; with
 *    rho_P ~ 1/(r^2 u) this gives the expression above. u = v/v_c solves
 *       u^2 - ln u^2 = 4 ln s + 4/s - 3,   s = r_wind/r_c = s_b x_b/x,
 *    on the transonic branch (u < 1 for s < 1, u > 1 for s > 1), with
 *    s_b = R_b/r_c and u_b = u(s_b); the sonic radius is r_c = G M/(2 v_c^2),
 *    with G = gravitational_constant, M = extforce_central_mass and the
 *    isothermal v_c^2 = pressure_initial/rho_initial (P = rho v_c^2);
 *  - the value is continuous at x_b, the slope is not (it is the kink of
 *    the Parker wind at R_b, -6 - dln rho_P/dln r vs. alpha);
 *  - the buffer and the outer rim are parabolas tangent to the neighbouring
 *    segment and vanishing at x = h and x = 1 (as for "shell").
 * The Parker segment needs h < x_p < x_b, i.e. R_b < R_p < R_b^2/(h R).
 * rho_initial is the density scale as for "shell": rho = rho_initial x^alpha
 * in the body.
 */

/**
 * @brief  transonic isothermal Parker wind: u = v/v_c at s = r/r_c, and
 *         D = d ln u/d ln s
 */
void
parker_wind_u(const double s, double & u, double & D) {
  assert(s > 0.0);
  if(fabs(s - 1.) < 1e-6) { // sonic point: u = 1, du/ds = 1
    u = 1.;
    D = 1.;
    return;
  }
  const double C = 4. * log(s) + 4. / s - 3.; // >= 1, = 1 at s = 1
  if(s < 1.) {
    // subsonic: g(y) = e^{2y} - 2y - C, y = ln u in [y_lo, 0], decreasing
    double ylo = -0.5 * C, yhi = 0.0, y = ylo;
    for(int it = 0; it < 200; ++it) {
      const double g = exp(2. * y) - 2. * y - C, dg = 2. * exp(2. * y) - 2.;
      if(g > 0.)
        ylo = y;
      else
        yhi = y;
      double yn = y - g / dg;
      if(not(yn > ylo and yn < yhi))
        yn = 0.5 * (ylo + yhi);
      if(fabs(yn - y) < 1e-15 * (1. + fabs(y))) {
        y = yn;
        break;
      }
      y = yn;
    }
    u = exp(y);
  }
  else {
    // supersonic: g(u) = u^2 - 2 ln u - C, u in [1, sqrt(C) + 2], increasing
    double ulo = 1.0, uhi = sqrt(C) + 2., uu = sqrt(C) + 1.;
    for(int it = 0; it < 200; ++it) {
      const double g = SQ(uu) - 2. * log(uu) - C, dg = 2. * uu - 2. / uu;
      if(g < 0.)
        ulo = uu;
      else
        uhi = uu;
      double un = uu - g / dg;
      if(not(un > ulo and un < uhi))
        un = 0.5 * (ulo + uhi);
      if(fabs(un - uu) < 1e-15 * uu) {
        uu = un;
        break;
      }
      uu = un;
    }
    u = uu;
  }
  D = 2. * (1. - 1. / s) / (SQ(u) - 1.);
}

/**
 * @brief  shape of the inverted Parker segment and its derivative (rho0 = 1)
 */
void
pshell_parker_segment(const double x, double & f, double & df) {
  double u, D;
  parker_wind_u(pshell_sb * pshell_xb / x, u, D);
  f = pow(pshell_xb, pshell_al) * SQ(SQ(pshell_xb / x)) * pshell_ub / u;
  df = f * (D - 4.) / x; // d ln u/dx = -D/x
}

/**
 * @brief  mass helpers of the rim parabolas: antiderivatives of
 *         x^2 (a s^2 + b s), s = x - x0, in s
 */
double
pshell_rim_mass(const double x0, const double a, const double b,
  const double s) {
  return ((a / 5.) * s * SQ(SQ(s)) + ((b + 2. * x0 * a) / 4.) * SQ(SQ(s)) +
          ((2. * x0 * b + SQ(x0) * a) / 3.) * CU(s) + (SQ(x0) * b / 2.) * SQ(s));
}

/**
 * @brief  precompute the parker_shell constants from the parameters
 */
void
pshell_init_coefficients() {
  using namespace param;
  const double R = sphere_radius,
               h = shell_inner_radius,
               q1 = shell_inner_rim_width < 0. ? shell_rim_width
                                               : shell_inner_rim_width,
               q2 = shell_outer_rim_width < 0. ? shell_rim_width
                                               : shell_outer_rim_width,
               al = shell_alpha, k = parker_extent_over_sonic;
  pshell_h = h;
  pshell_q2 = q2;
  pshell_al = al;
  pshell_xb = h + q1;

  // sonic radius of the isothermal wind
  const double vc2 = pressure_initial / rho_initial,
               r_c = gravitational_constant * extforce_central_mass / (2. * vc2);
  pshell_sb = pshell_xb * R / r_c;
  double D;
  parker_wind_u(pshell_sb, pshell_ub, D);
  pshell_xp = pshell_xb * pshell_sb / k; // x_b R_b/R_p

  const double b = 1. - q2;
  if(not(h >= 0. and q2 >= 0. and pshell_xb <= b + 1e-12 and r_c > 0.
         and pshell_xp > h and pshell_xp < pshell_xb)) {
    log_one(error) << "parker_shell profile: invalid geometry: h = " << h
                   << ", x_p = " << pshell_xp << ", x_b = h + q1 = "
                   << pshell_xb << ", 1 - q2 = " << b << ", r_c = " << r_c
                   << " cm (need 0 <= h < x_p < x_b <= 1 - q2, i.e. "
                   << "R_b < R_p = parker_extent_over_sonic*r_c < R_b^2/(h R))"
                   << std::endl;
    assert(false);
  }

  // inner buffer: tangent to the Parker segment at x_p, zero at h
  const double w1 = pshell_xp - h;
  double fa, dfa;
  pshell_parker_segment(pshell_xp, fa, dfa);
  pshell_am = (w1 * dfa - fa) / SQ(w1);
  pshell_bm = (2. * fa - w1 * dfa) / w1;

  // outer rim: tangent to x^alpha at 1 - q2, zero at 1
  pshell_ap = pshell_bp = 0.0;
  if(q2 > 0.0) {
    const double fb = pow(b, al), dfb = al * pow(b, al - 1.);
    pshell_ap = -(fb + q2 * dfb) / SQ(q2);
    pshell_bp = -(2. * fb + q2 * dfb) / q2;
  }

  // enclosed mass (rho0 = 1): buffer analytic, Parker segment tabulated
  // (geometric grid, Simpson on each pair of intervals), body and rim analytic
  pshell_ma = 4. * M_PI * pshell_rim_mass(h, pshell_am, pshell_bm, w1);
  const int N = 4000; // even
  pshell_xgrid.resize(N + 1);
  pshell_mgrid.resize(N + 1);
  const double lq = log(pshell_xb / pshell_xp) / N;
  auto dm = [](const double x) {
    double f, df;
    pshell_parker_segment(x, f, df);
    return 4. * M_PI * SQ(x) * f;
  };
  for(int i = 0; i <= N; ++i)
    pshell_xgrid[i] = pshell_xp * exp(lq * i);
  pshell_xgrid[N] = pshell_xb;
  pshell_mgrid[0] = 0.0;
  for(int i = 1; i <= N; ++i) { // Simpson on [x_{i-1}, x_i]
    const double x0 = pshell_xgrid[i - 1], x1 = pshell_xgrid[i],
                 xm = 0.5 * (x0 + x1);
    pshell_mgrid[i] = pshell_mgrid[i - 1]
                    + (x1 - x0) / 6. * (dm(x0) + 4. * dm(xm) + dm(x1));
  }
  pshell_mb = pshell_ma + pshell_mgrid[N];
  const double p = al + 3.;
  pshell_mc = pshell_mb + 4. * M_PI * ((fabs(p) < 1e-12) ? log(b / pshell_xb)
                          : (pow(b, p) - pow(pshell_xb, p)) / p);
  pshell_gmq = pshell_rim_mass(1., pshell_ap, pshell_bp, -q2);

  // report, and compare with the flux velocity at R_b
  const double c_light = 2.99792458e10, // [cm/s]
               v_b = sqrt(vc2) * pshell_ub;
  log_one(info) << "parker_shell: r_c = " << r_c << " cm, v_c = " << sqrt(vc2)
                << " cm/s, R_b = " << pshell_xb * R << " cm (R_b/r_c = "
                << pshell_sb << "), R_p = " << k * r_c << " cm" << std::endl;
  log_one(info) << "parker_shell: x_hole = " << h << ", x_p = " << pshell_xp
                << ", x_b = " << pshell_xb << ", 1 - q2 = " << b
                << "; v(R_b) = " << v_b << " cm/s = " << v_b / c_light
                << " c (Mach " << pshell_ub << ")" << std::endl;
  if(fabs(v_b / (flow_velocity * c_light) - 1.) > 1e-2)
    log_one(warn) << "parker_shell: the Parker velocity at R_b, "
                  << v_b / c_light << " c, differs from flow_velocity = "
                  << flow_velocity << " c" << std::endl;
}

double
rho_parker_shell_density(const double x) {
  assert(gdimension == 3);
  const double small_eps = 1e-4;
  double rho = 0.0;
  if(x < pshell_h)
    rho = 0.0;
  else if(x < pshell_xp) {
    const double s = x - pshell_h;
    rho = pshell_am * SQ(s) + pshell_bm * s;
  }
  else if(x < pshell_xb) {
    double df;
    pshell_parker_segment(x, rho, df);
  }
  else if(x < 1. - pshell_q2)
    rho = pow(x, pshell_al);
  else if(x < 1. - small_eps) {
    const double t = x - 1.;
    rho = pshell_ap * SQ(t) + pshell_bp * t;
  }
  return rho * pshell_rho0;
}

double
drhodr_parker_shell_density(const double x) {
  assert(gdimension == 3);
  const double small_eps = 1e-4;
  double drhodr = 0.0;
  if(x < pshell_h)
    drhodr = 0.0;
  else if(x < pshell_xp)
    drhodr = 2. * pshell_am * (x - pshell_h) + pshell_bm;
  else if(x < pshell_xb) {
    double f;
    pshell_parker_segment(x, f, drhodr);
  }
  else if(x < 1. - pshell_q2)
    drhodr = (pshell_al == 0.0) ? 0.0 : pshell_al * pow(x, pshell_al - 1.);
  else if(x < 1. - small_eps)
    drhodr = 2. * pshell_ap * (x - 1.) + pshell_bp;
  return drhodr * pshell_rho0;
}

double
mass_parker_shell_density(const double x) {
  assert(gdimension == 3);
  const double small_eps = 1e-4;
  double mass = 0.0;
  if(x < pshell_h)
    mass = 0.0;
  else if(x < pshell_xp)
    mass = 4. * M_PI * pshell_rim_mass(pshell_h, pshell_am, pshell_bm,
                                       x - pshell_h);
  else if(x < pshell_xb) { // linear interpolation in the tabulated mass
    const auto & xg = pshell_xgrid;
    const int i = std::min<int>(
      std::upper_bound(xg.begin(), xg.end(), x) - xg.begin(), xg.size() - 1);
    const double w = (x - xg[i - 1]) / (xg[i] - xg[i - 1]);
    mass = pshell_ma + (1. - w) * pshell_mgrid[i - 1] + w * pshell_mgrid[i];
  }
  else if(x < 1. - pshell_q2) {
    const double p = pshell_al + 3.;
    mass = pshell_mb + 4. * M_PI * ((fabs(p) < 1e-12) ? log(x / pshell_xb)
                       : (pow(x, p) - pow(pshell_xb, p)) / p);
  }
  else {
    const double xx = (x > 1. - small_eps) ? (1. - small_eps) : x;
    mass = pshell_mc + 4. * M_PI
         * (pshell_rim_mass(1., pshell_ap, pshell_bp, xx - 1.) - pshell_gmq);
  }
  return mass * pshell_rho0;
}

double
spherical_density_scale_parker_shell(const double x) {
  assert(gdimension == 3);
  return pshell_rho0;
}


/**
 * @brief  kilonova spherical-ejecta density
 * @param  r     - spherical radius
 */
double
rho_kn_ejecta(const double r) {
  double z = 1. - r*r;
  double rho = z*z*z;
  if constexpr(gdimension == 1)
    rho *= 35./32.;

  if constexpr(gdimension == 2)
    rho *= 4. / M_PI;

  if constexpr(gdimension == 3)
    rho *= 315. / (64. * M_PI);

  return rho;
}

double
mass_kn_ejecta(const double r) {
  double r2 = r*r;
  double mass = 0.;
  if constexpr(gdimension == 1)
    mass = 35./16.*r*(1. - r2*(1. - r2*(.6 - r2/7.)));

  if constexpr(gdimension == 2)
    mass = 4.*r2*(1 - r2*(1.5 - r2*(1 - .25*r2)));

  if constexpr(gdimension == 3)
    mass = 315./16.*r*r2*(1./3. - r2*(.6 - r2*(3./7. - r2/9.)));

  return mass;
}

double
drhodr_kn_ejecta(const double r) {
  double z = 1. - r*r;
  double drhodr = -6.*r*z*z;
  if constexpr(gdimension == 1)
    drhodr *= 35./32.;

  if constexpr(gdimension == 2)
    drhodr *= 4. / M_PI;

  if constexpr(gdimension == 3)
    drhodr *= 315. / (64. * M_PI);

  return drhodr;
}

double
rho_ndim_kn_ejecta(const point_t & rp) {
  using namespace param;
  const double x = flecsph::magnitude(rp) / sphere_radius,
             rho = rho_initial*rho_kn_ejecta(x)/rho_kn_ejecta(0.);
  return rho;
}

point_t
grad_rho_kn_ejecta(const point_t & rp) {
  using namespace param;
  const double x = flecsph::magnitude(rp) / sphere_radius,
          drhodr = drhodr_kn_ejecta(x)*rho_initial/rho_kn_ejecta(0.)
                 / sphere_radius;
  point_t nr{0};
  nr = rp / (flecsph::magnitude(rp) + 1e-16);
  return drhodr * nr;
}

/**
 * @brief  Sharp density profile
 * @param  r     - spherical radius
 * @reference Simialar as Rosswog 1911.13093 Sec.3.1
 */
double
rho_sharp_spherical(const double r) {
  double rho = 0.0;
  double rho0 = 0.2;
  double drho = 0.8;
  if (r < 0.5){
    rho = rho0 + drho;
  } else {
    rho = rho0;
  }
  return rho;
}

double
mass_sharp_spherical(const double r) {
  double r2 = r*r;
  double mass = 0.;
  if constexpr(gdimension == 1)
    mass = r;

  if constexpr(gdimension == 2)
    mass = SQ(r)*M_PI;

  if constexpr(gdimension == 3)
    mass = 4./3.*CU(r)*M_PI;

  return mass;
}

double
drhodr_sharp_spherical(const double r) {
  return 0.;
}


/**
 * @brief  read the density input file
 * @param  ifname - 4-column ASCII file: 1:r 2:rho 3:m 4:drho/dr
 *                  possibly with a header with lines starting with '#';
 *                  further columns are ignored. Radii are in units of
 *                  sphere_radius; the ID generators and the icosahedral
 *                  lattice assume unit total mass, m(1) = 1, and the
 *                  density scale is max(rho) (rho_initial = maximal density)
 */
void
read_input_density_file(const char * ifname) {
  using namespace std;
  ifstream infile;
  string line;
  int ln, Nr;
  std::string::size_type sz1, sz2;
  double rad, rho, mass, drhodr;

  // attempt to open the file
  infile.open(ifname);
  if(!infile) {
    cerr << "ERROR: Unable to open density profile '" << ifname << "'" << endl;
    exit(1);
  }

  // count the number of lines, skipping the header
  Nr = 0;
  while(std::getline(infile, line)) {
    if(line.find("#") != string::npos or
       line.find_first_not_of(' ') == string::npos)
      continue;
    ++Nr;
  }
  cout << "Read density profile " << ifname << " with " << Nr << " data points."
       << endl;

  // allocate arrays
  rad_grid.resize(Nr);
  rho_grid.resize(Nr);
  mass_grid.resize(Nr);
  drhodr_grid.resize(Nr);

  // read in the values
  infile.clear();
  infile.seekg(0, ios::beg);
  for(ln = 0; std::getline(infile, line);) {
    if(line.find("#") != string::npos or
       line.find_first_not_of(' ') == string::npos)
      continue;
    rad_grid[ln] = std::stod(line, &sz1);
    rho_grid[ln] = std::stod(line.substr(sz1), &sz2);
    sz1 += sz2;
    mass_grid[ln] = std::stod(line.substr(sz1), &sz2);
    sz1 += sz2;
    drhodr_grid[ln] = std::stod(line.substr(sz1));

    ln++;
  }
}


/**
 * @brief  read the density input file
 * @param  ifname - hdf5 file: 3 dimensional array with density field
 *             and spherical grid coordinates
 */
void
read_input_density_h5file(const char * ifname) {
   static bool called_once = false;
   if (called_once) return;
   called_once = true;

   //step 0: open file
   hid_t file_id = h5aux::H5P_openFile( ifname, H5F_ACC_RDONLY);
   //step 1: read meta data in file, group density
   hsize_t dims[3];
   int ndims;
   h5aux::H5D_getDimensions(file_id, "density", &ndims, dims);
   //step 2: read coordinate grid data
   rad_grid.resize(dims[2]);
   h5aux::H5D_readDataset(file_id, "r",&(rad_grid[0]));

   theta_grid.resize(dims[0] + 2);
   h5aux::H5D_readDataset(file_id, "theta",&(theta_grid[1]));

   phi_grid.resize(dims[1] + 1);
   h5aux::H5D_readDataset(file_id, "phi",&(phi_grid[0]));
   phi_grid_min = phi_grid[0];
   //step 3: allocate memory for density
   std::vector<double> rho_tmp;
   std::vector<double> p_tmp;
   std::vector<double> ie_tmp;
   std::vector<double> eps_tmp;
   std::vector<double> temp_tmp;
   std::vector<double> ye_tmp;
   std::vector<double> vr_tmp;
   std::vector<double> vt_tmp;
   std::vector<double> vp_tmp;
   rho_tmp.resize(dims[0]*dims[1]*dims[2]);
   h5aux::H5D_read3DDataset(file_id, "density",&(rho_tmp[0]));

   p_tmp.resize(dims[0]*dims[1]*dims[2]);
   h5aux::H5D_read3DDataset(file_id, "pressure",&(p_tmp[0]));

   ie_tmp.resize(dims[0]*dims[1]*dims[2]);
   h5aux::H5D_read3DDataset(file_id, "int_energy",&(ie_tmp[0]));

   eps_tmp.resize(dims[0]*dims[1]*dims[2]);
   h5aux::H5D_read3DDataset(file_id, "eps",&(eps_tmp[0]));

   temp_tmp.resize(dims[0]*dims[1]*dims[2]);
   h5aux::H5D_read3DDataset(file_id, "temperature",&(temp_tmp[0]));

   ye_tmp.resize(dims[0]*dims[1]*dims[2]);
   h5aux::H5D_read3DDataset(file_id, "y_e",&(ye_tmp[0]));

   vr_tmp.resize(dims[0]*dims[1]*dims[2]);
   h5aux::H5D_read3DDataset(file_id, "radial_vel",&(vr_tmp[0]));

   vt_tmp.resize(dims[0]*dims[1]*dims[2]);
   h5aux::H5D_read3DDataset(file_id, "theta_vel",&(vt_tmp[0]));

   vp_tmp.resize(dims[0]*dims[1]*dims[2]);
   h5aux::H5D_read3DDataset(file_id, "phi_vel",&(vp_tmp[0]));

   //step 4: read density field
   rho_grid.resize((dims[0] + 2)*(dims[1] + 1)*dims[2]);
   p_grid.resize((dims[0] + 2)*(dims[1] + 1)*dims[2]);
   ie_grid.resize((dims[0] + 2)*(dims[1] + 1)*dims[2]);
   eps_grid.resize((dims[0] + 2)*(dims[1] + 1)*dims[2]);
   temp_grid.resize((dims[0] + 2)*(dims[1] + 1)*dims[2]);
   ye_grid.resize((dims[0] + 2)*(dims[1] + 1)*dims[2]);
   vr_grid.resize((dims[0] + 2)*(dims[1] + 1)*dims[2]);
   vt_grid.resize((dims[0] + 2)*(dims[1] + 1)*dims[2]);
   vp_grid.resize((dims[0] + 2)*(dims[1] + 1)*dims[2]);
   for (int kth = 0; kth < dims[0]; kth++) {
       for (int ir = 0; ir < dims[2]; ir++) {
           for (int jph = 0; jph < dims[1]; jph++) {
               int ijk  = ir + dims[2]*(jph + dims[1]*kth);
               int ijk1 = ir + dims[2]*(jph + (dims[1] + 1)*(kth + 1));
               rho_grid[ijk1] = rho_tmp[ijk];
               p_grid[ijk1] = p_tmp[ijk];
               ie_grid[ijk1] = ie_tmp[ijk];
               eps_grid[ijk1] = eps_tmp[ijk];
               temp_grid[ijk1] = temp_tmp[ijk];
               ye_grid[ijk1] = ye_tmp[ijk];
               vr_grid[ijk1] = vr_tmp[ijk];
               vt_grid[ijk1] = vt_tmp[ijk];
               vp_grid[ijk1] = vp_tmp[ijk];
           }
           int ijk1 = ir + dims[2]*(dims[1] + (dims[1] + 1)*(kth + 1));
           int ijk0 = ir + dims[2]*(0       + (dims[1] + 1)*(kth + 1));
           rho_grid[ijk1] = rho_grid[ijk0];
           p_grid[ijk1] = p_grid[ijk0];
           ie_grid[ijk1] = ie_grid[ijk0];
           eps_grid[ijk1] = eps_grid[ijk0];
           temp_grid[ijk1] = temp_grid[ijk0];
           ye_grid[ijk1] = ye_grid[ijk0];
           vr_grid[ijk1] = vr_grid[ijk0];
           vt_grid[ijk1] = vt_grid[ijk0];
           vp_grid[ijk1] = vp_grid[ijk0];
       }
   }

   for (int ir = 0; ir < dims[2]; ir++) {
       for (int jph = 0; jph < dims[1] + 1; jph++) {
           int jpha = (jph + dims[1]/2) % dims[1];
           int ijk1 = ir + dims[2]*(jpha + (dims[1] + 1)*1);
           int ijk0 = ir + dims[2]*(jph  + (dims[1] + 1)*0);
           rho_grid[ijk0] = rho_grid[ijk1];
           p_grid[ijk0] = p_grid[ijk1];
           ie_grid[ijk0] = ie_grid[ijk1];
           eps_grid[ijk0] = eps_grid[ijk1];
           temp_grid[ijk0] = temp_grid[ijk1];
           ye_grid[ijk0] = ye_grid[ijk1];
           vr_grid[ijk0] = vr_grid[ijk1];
           vt_grid[ijk0] = vt_grid[ijk1];
           vp_grid[ijk0] = vp_grid[ijk1];

           ijk1 = ir + dims[2]*(jpha + (dims[1] + 1)*(dims[0]));
           ijk0 = ir + dims[2]*(jph  + (dims[1] + 1)*(dims[0] + 1));
           rho_grid[ijk0] = rho_grid[ijk1];
           p_grid[ijk0] = p_grid[ijk1];
           ie_grid[ijk0] = ie_grid[ijk1];
           eps_grid[ijk0] = eps_grid[ijk1];
           temp_grid[ijk0] = temp_grid[ijk1];
           ye_grid[ijk0] = ye_grid[ijk1];
           vr_grid[ijk0] = vr_grid[ijk1];
           vt_grid[ijk0] = vt_grid[ijk1];
           vp_grid[ijk0] = vp_grid[ijk1];
       }
   }
   phi_grid[dims[1]++] = phi_grid[0] + 2*M_PI;
   theta_grid[0] = -theta_grid[1];
   theta_grid[dims[0] + 1] = 2*M_PI - theta_grid[dims[0]];
   dims[0] += 2;

   //for (int kth = 0; kth < dims[0]; kth++) {
   //   for (int ir = 0; ir < dims[2]; ir++) {
   //      int ijk  = ir + dims[2]*(32 + (dims[1])*kth);
   //      printf("%e  %e  %e  %e\n", rad_grid[ir], theta_grid[kth], rho_grid[ijk], vr_grid[ijk]);
   //    }
   //}
   //for (int jph = 0; jph < dims[1]; jph++) {
   //   for (int ir = 0; ir < dims[2]; ir++) {
   //      int ijk  = ir + dims[2]*(jph + (dims[1])*(0));
   //      printf("%e  %e  %e  %e\n", rad_grid[ir], phi_grid[jph], rho_grid[ijk], vr_grid[ijk]);
   //    }
   //}
  // printf("the first  element of the theta grid is %e \n", theta_grid[0] * 180 / M_PI);
  // printf("the second element of the theta grid is %e \n", theta_grid[1] * 180 / M_PI);
  // printf("the last element of the theta grid is %e \n", theta_grid[dims[0] - 1] * 180 / M_PI);

   // initialize our interpolators
   rho_interp.set_data(&(rad_grid[0]),&(phi_grid[0]),&(theta_grid[0]),
           &(rho_grid[0]),dims[2],dims[1],dims[0]);

   p_interp.set_data(&(rad_grid[0]),&(phi_grid[0]),&(theta_grid[0]),
           &(p_grid[0]),dims[2],dims[1],dims[0]);
   ie_interp.set_data(&(rad_grid[0]),&(phi_grid[0]),&(theta_grid[0]),
           &(ie_grid[0]),dims[2],dims[1],dims[0]);
   eps_interp.set_data(&(rad_grid[0]),&(phi_grid[0]),&(theta_grid[0]),
           &(eps_grid[0]),dims[2],dims[1],dims[0]);
   temp_interp.set_data(&(rad_grid[0]),&(phi_grid[0]),&(theta_grid[0]),
           &(temp_grid[0]),dims[2],dims[1],dims[0]);
   ye_interp.set_data(&(rad_grid[0]),&(phi_grid[0]),&(theta_grid[0]),
           &(ye_grid[0]),dims[2],dims[1],dims[0]);
   vr_interp.set_data(&(rad_grid[0]),&(phi_grid[0]),&(theta_grid[0]),
           &(vr_grid[0]),dims[2],dims[1],dims[0]);
   vt_interp.set_data(&(rad_grid[0]),&(phi_grid[0]),&(theta_grid[0]),
           &(vt_grid[0]),dims[2],dims[1],dims[0]);
   vp_interp.set_data(&(rad_grid[0]),&(phi_grid[0]),&(theta_grid[0]),
           &(vp_grid[0]),dims[2],dims[1],dims[0]);

//for (double rr=2.5e8; rr<5e8; rr+=1e7) {
//printf("%e  %e  %e  %e  %e\n",
//    rr,
//    vr_interp(rr,phi_grid[15],theta_grid[0]),
//    vr_interp(rr,phi_grid[15],theta_grid[1]),
//    vr_interp(rr,phi_grid[15],theta_grid[dims[0]]),
//    vr_interp(rr,phi_grid[15],theta_grid[dims[0]+1])
//    );
//}
//for (double th=0; th<M_PI+0.1; th+=M_PI/400) {
//printf("%f  %e  %e\n",
//    th,
//    vr_interp(rad_grid[200],phi_grid[1],th),
//    vr_interp(rad_grid[200],phi_grid[dims[1]-1],th)
//    );
//}
   //point_t rp {2e9,2e9,3e9};
   //printf("rho_ndim_from_data_grid()=%e \n", rho_ndim_from_data_grid(rp));

   //step 6: compute density gradients in spherical coords
   //        we need to know the index order
   //        example: datasets have shape {128, 66, 999}
   //                 - index for theta runs from 0 .. 127
   //                 - index for phi   runs from 0 .. 65
   //                 - index for r     runs from 0 .. 998;
   //        index for r is the fastest-changing index
   //

   std::vector<double> drhodtheta_grid;
   std::vector<double> drhodphi_grid;

   drhodr_grid.resize(dims[0]*dims[1]*dims[2]);
   drhodtheta_grid.resize(dims[0]*dims[1]*dims[2]);
   drhodphi_grid.resize(dims[0]*dims[1]*dims[2]);

   std::vector<double> xp, yp, zp;
   xp.resize(dims[0]*dims[1]*dims[2]);
   yp.resize(dims[0]*dims[1]*dims[2]);
   zp.resize(dims[0]*dims[1]*dims[2]);

   for (int kth = 0; kth < dims[0]; kth++) {
       int kp = std::min(kth + 1, (int)(dims[0]-1));
       int km = std::max(kth - 1, 0);
       double dtheta = theta_grid[kp] - theta_grid[km];
       for (int jph = 0; jph < dims[1]; jph++) {
           const int nphi = dims[1] - 1; // excluding periodic ghost

           int jp = (jph == nphi) ? 1 : jph + 1;
           int jm = (jph == 0) ? nphi - 1 : jph - 1;

           double dphi = phi_grid[jp] - phi_grid[jm];

           if (jph == 0 || jph == nphi)
               dphi += 2*M_PI;
           for (int ir = 0; ir < dims[2]; ir++) {
               int ijk = ir + dims[2]*(jph + dims[1]*kth);
               int ip  = std::min(ir + 1, (int)(dims[2]-1));
               int im  = std::max(ir - 1, 0);
               double dr = rad_grid[ip] - rad_grid[im];

               int ijkp = ip + dims[2]*(jph + dims[1]*kth);
               int ijkm = im + dims[2]*(jph + dims[1]*kth);
               drhodr_grid[ijk] = (rho_grid[ijkp] - rho_grid[ijkm])/dr;

               ijkp = ir + dims[2]*(jph + dims[1]*kp);
               ijkm = ir + dims[2]*(jph + dims[1]*km);
               drhodtheta_grid[ijk] = (rho_grid[ijkp] - rho_grid[ijkm])/dtheta;

               ijkp = ir + dims[2]*(jp + dims[1]*kth);
               ijkm = ir + dims[2]*(jm + dims[1]*kth);
               drhodphi_grid[ijk] = (rho_grid[ijkp] - rho_grid[ijkm])/dphi;
//if (jph == 30 && kth == 68) {
//printf("%d  %d  %12.5f  %14.7e %14.7e\n", kth, ir, rad_grid[ir], rho_grid[ijk],  vr_grid[ijk]);
//}
//if (jph == 30 && kth == 0) {
//printf("%d  %d  %12.5f  %14.7e %14.7e\n", kth, ir, rad_grid[ir], rho_grid[ijk],  drhodr_grid[ijk]);
//}
           }
       }
   }

   for (int ir = 0; ir < dims[2]; ir++) {
       for (int jph = 0; jph < dims[1]; jph++) {
           int jpha = (jph + dims[1]/2) % dims[1];
           int ijk1 = ir + dims[2]*(jpha + dims[1]*1);
           int ijk0 = ir + dims[2]*(jph  + dims[1]*0);
           drhodr_grid[ijk0]     = drhodr_grid[ijk1];
           drhodtheta_grid[ijk0] = drhodtheta_grid[ijk1];
           drhodphi_grid[ijk0]   = drhodphi_grid[ijk1];

           ijk1 = ir + dims[2]*(jpha + dims[1]*(dims[0]-2));
           ijk0 = ir + dims[2]*(jph  + dims[1]*(dims[0]-1));
           drhodr_grid[ijk0]     = drhodr_grid[ijk1];
           drhodtheta_grid[ijk0] = drhodtheta_grid[ijk1];
           drhodphi_grid[ijk0]   = drhodphi_grid[ijk1];
       }
   }


   //step 7: transform these gradients to cartesian frame
   drhodx_grid.resize(dims[0]*dims[1]*dims[2]);
   drhody_grid.resize(dims[0]*dims[1]*dims[2]);
   drhodz_grid.resize(dims[0]*dims[1]*dims[2]);
   for (int kth = 0; kth < dims[0]; kth++) {
       double th = theta_grid[kth],
           costh = cos(th),
           sinth = sin(th);
       for (int jph = 0; jph < dims[1]; jph++) {
           double phi = phi_grid[jph],
               cosphi = cos(phi),
               sinphi = sin(phi);
           for (int ir = 0; ir < dims[2]; ir++) {
               int ijk = ir + dims[2]*(jph + dims[1]*kth);
               double eps = 1e-15*param::sphere_radius;
               double r = rad_grid[ir];
               double z = r*costh;
               double R = r*sinth;
               double x = R*cosphi;
               double y = R*sinphi;

               xp[ijk] = x;
               yp[ijk] = y;
               zp[ijk] = z;

               // do the transformation!
               double drho_dr_pt = drhodr_grid[ijk];
               double drho_dph_pt = drhodphi_grid[ijk];
               double drho_dth_pt = drhodtheta_grid[ijk];

               // drhodx = drdx*drhodr + dthdx*drhodth + dphidx*drhodphi
               drhodx_grid[ijk] = x/(r + eps)       *drho_dr_pt
                                + x*z/(r*r*R + eps) *drho_dth_pt
                                - y/(R*R + eps)     *drho_dph_pt;

               // drhody = drdy*drhodr + dthdy*drhodth + dphidy*drhodphi
               drhody_grid[ijk] = y/(r + eps)       *drho_dr_pt
                                + y*z/(r*r*R + eps) *drho_dth_pt
                                + x/(R*R + eps)     *drho_dph_pt;

               // drhodz = drdz*drhodr + dthdz*drhodth + dphidz*drhodphi
               drhodz_grid[ijk] = z/(r + eps)       *drho_dr_pt
                                - R/(r*r + eps)     *drho_dth_pt;

//if (jph == 30 && kth == 20) {
//printf("%d  %12.5f  %14.7e %14.7e\n", ir, rad_grid[ir], rho_grid[ijk],  drhodz_grid[ijk]);
//}
           }
       }
   }

   // setup the interpolators for grad_rho
   drho_dx_interp.set_data(&(rad_grid[0]),&(phi_grid[0]),&(theta_grid[0]),
           &(drhodx_grid[0]),dims[2],dims[1],dims[0]);
   drho_dy_interp.set_data(&(rad_grid[0]),&(phi_grid[0]),&(theta_grid[0]),
           &(drhody_grid[0]),dims[2],dims[1],dims[0]);
   drho_dz_interp.set_data(&(rad_grid[0]),&(phi_grid[0]),&(theta_grid[0]),
           &(drhodz_grid[0]),dims[2],dims[1],dims[0]);

   //step 8: close group and close file
   H5Fclose(file_id);

   //step 9: create file to test gradient computations
   // Reusing code from app/id_generators/regrid/main.cc
   file_id = H5Fcreate("gradient_test.h5", H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
   hid_t     dataset_id, dataspace_id, status;
   // create dataspace / dataset

   // record the coordinates
   dataspace_id = H5Screate_simple(3, dims, NULL);

   // x
   dataset_id = H5Dcreate(file_id, "x", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, xp.data());
   status = H5Dclose(dataset_id);

   // y
   dataset_id = H5Dcreate(file_id, "y", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, yp.data());
   status = H5Dclose(dataset_id);

   // z
   dataset_id = H5Dcreate(file_id, "z", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, zp.data());
   status = H5Dclose(dataset_id);

   // record the density
   dataset_id = H5Dcreate(file_id, "rho", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, rho_grid.data());
   status = H5Dclose(dataset_id);

   // record the gradients
   dataset_id = H5Dcreate(file_id, "grad_x", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, drhodx_grid.data());
   status = H5Dclose(dataset_id);

   dataset_id = H5Dcreate(file_id, "grad_y", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, drhody_grid.data());
   status = H5Dclose(dataset_id);

   dataset_id = H5Dcreate(file_id, "grad_z", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, drhodz_grid.data());
   status = H5Dclose(dataset_id);

   status = H5Sclose(dataspace_id);
   status = H5Fclose(file_id);

   // Test gradient interpolation
   dims[0] = 140;
   dims[1] = 140;
   dims[2] = 140;
   double cube_side = param::sphere_radius;
   double dx = 2*cube_side / dims[0];
   static std::vector<double> rho_gr, drhodx_gr, drhody_gr, drhodz_gr;

   xp.resize(dims[0]*dims[1]*dims[2]);
   yp.resize(dims[0]*dims[1]*dims[2]);
   zp.resize(dims[0]*dims[1]*dims[2]);

   rho_gr.resize(dims[0]*dims[1]*dims[2]);
   drhodx_gr.resize(dims[0]*dims[1]*dims[2]);
   drhody_gr.resize(dims[0]*dims[1]*dims[2]);
   drhodz_gr.resize(dims[0]*dims[1]*dims[2]);

   for (int k = 0; k < dims[0]; k++) {
       double z = -cube_side + dx*k;
       for (int j = 0; j < dims[1]; j++) {
           double y = -cube_side + dx*j;
           for (int i = 0; i < dims[2]; i++) {
               double x = -cube_side + dx*i;
               int ijk = i + dims[2]*(j + dims[1]*k);

               xp[ijk] = x;
               yp[ijk] = y;
               zp[ijk] = z;

               point_t rp{0}, grad_rho{0};
               rp[0] = x;
               rp[1] = y;
               rp[2] = z;
               grad_rho = grad_rho_ndim_from_data_grid(rp);

               rho_gr[ijk]    = rho_ndim_from_data_grid(rp);
               drhodx_gr[ijk] = grad_rho[0];
               drhody_gr[ijk] = grad_rho[1];
               drhodz_gr[ijk] = grad_rho[2];
           }
       }
   }

   // Reusing code from app/id_generators/regrid/main.cc
   file_id = H5Fcreate("interp_gradient_test.h5", H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
   // create dataspace / dataset

   // record the coordinates
   dataspace_id = H5Screate_simple(3, dims, NULL);

   // x
   dataset_id = H5Dcreate(file_id, "x", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, xp.data());
   status = H5Dclose(dataset_id);

   // y
   dataset_id = H5Dcreate(file_id, "y", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, yp.data());
   status = H5Dclose(dataset_id);

   // z
   dataset_id = H5Dcreate(file_id, "z", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, zp.data());
   status = H5Dclose(dataset_id);

   // record the density
   dataset_id = H5Dcreate(file_id, "rho", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, rho_gr.data());
   status = H5Dclose(dataset_id);

   // record the gradients
   dataset_id = H5Dcreate(file_id, "grad_x", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, drhodx_gr.data());
   status = H5Dclose(dataset_id);

   dataset_id = H5Dcreate(file_id, "grad_y", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, drhody_gr.data());
   status = H5Dclose(dataset_id);

   dataset_id = H5Dcreate(file_id, "grad_z", H5T_NATIVE_DOUBLE,
                          dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
   status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL,
                     H5S_ALL, H5P_DEFAULT, drhodz_gr.data());
   status = H5Dclose(dataset_id);

   status = H5Sclose(dataspace_id);
   status = H5Fclose(file_id);
}


/**
 * @brief   get index i such that xp[i] < x < xp[i+1] (binary search)
 * @param   x     - the value to localize;
 * @param   xp    - array of increasing values where to localize x.
 * @return  index i of an interval containing point x;
 *          '-1'   if x < x[0];
 *          'N-1'  if x > x[N-1] (N is the vector size).
 */
int
get_interval_index(const double x, const std::vector<double> & xp) {
  const int N = xp.size();
  if(x * (1 + 1e-15) < xp[0])
    return -1;
  if(x * (1 - 1e-15) > xp[N - 1])
    return N - 1;
  int i, i1 = 0, i2 = N - 1;
  while(i2 - i1 > 1) {
    i = (i1 + i2) / 2;
    if(x < xp[i])
      i2 = i;
    else
      i1 = i;
  }
  return i;
}

/**
 * @brief   cubic interpolation
 * @param   x        - the x-coordinate location where to interpolate
 * @param   xp       - the x-coordinates of data points: increasing
 * @param   yp       - the y-coordinates of data points
 * @return  if x is inside the range of xp, returns interpolated value;
 *          if x is outside the range of xp: returns zero
 */
double
cubic_interp(const double x,
  const std::vector<double> & xp,
  const std::vector<double> & yp) {
  int i2 = get_interval_index(x, xp);
  const int N = xp.size();
  if(i2 == 0)
    i2 = 1;
  if(i2 > N - 3)
    i2 = N - 3;
  int i1 = i2 - 1, i3 = i2 + 1, i4 = i2 + 2;

  double xx1 = x - xp[i1], xx2 = x - xp[i2], xx3 = x - xp[i3], xx4 = x - xp[i4];

  return yp[i1] * xx2 / (xx2 - xx1) * xx3 / (xx3 - xx1) * xx4 / (xx4 - xx1) +
         yp[i2] * xx1 / (xx1 - xx2) * xx3 / (xx3 - xx2) * xx4 / (xx4 - xx2) +
         yp[i3] * xx1 / (xx1 - xx3) * xx2 / (xx2 - xx3) * xx4 / (xx4 - xx3) +
         yp[i4] * xx1 / (xx1 - xx4) * xx2 / (xx2 - xx4) * xx3 / (xx3 - xx4);
}

/**
 * @brief  density profile from file, specified by
 *         the parameter density_profile_input
 * @param  r     - spherical radius
 */
double
rho_from_data_grid(const double r) {
  return cubic_interp(r, rad_grid, rho_grid);
}

double
mass_from_data_grid(const double r) {
  return cubic_interp(r, rad_grid, mass_grid);
}

double
drhodr_from_data_grid(const double r) {
  return cubic_interp(r, rad_grid, drhodr_grid);
}

double
alpha2_from_data_grid(const double r) {
  return cubic_interp(r,rad_grid, alpha2_grid);
}

double
dalpha2dr_from_data_grid(const double r) {
  return cubic_interp(r,rad_grid, dalpha2dr_grid);
}

double
beta2_from_data_grid(const double r) {
  return cubic_interp(r,rad_grid, beta2_grid);
}

double
dbeta2dr_from_data_grid(const double r) {
  return cubic_interp(r,rad_grid, dbeta2dr_grid);
}

double
rho_ndim_from_data_grid(const point_t & rp) {
  //
  double x=rp[0], y=rp[1], z=rp[2];
  double r = sqrt(x*x + y*y + z*z);
  double theta = atan2(sqrt(x*x+y*y),z);
  double phi = atan2(y,x);
  if (phi < phi_grid_min) phi += 2*M_PI;

  double rho = rho_interp(r, phi, theta);

  return rho;
}

double
Q_ndim_from_data_grid(const point_t & rp, interp::linear_interpolator_3d_nug& Q_interp) {
  //
  double x=rp[0], y=rp[1], z=rp[2];
  double r = sqrt(x*x + y*y + z*z);
  double theta = atan2(sqrt(x*x+y*y),z);
  double phi = atan2(y,x);
  if (phi < phi_grid_min) phi += 2*M_PI;

  return Q_interp(r, phi, theta);
}

point_t
grad_rho_ndim_from_data_grid(const point_t & rp) {
  //
  point_t grad{0};

  double x=rp[0], y=rp[1], z=rp[2];
  double r = sqrt(x*x + y*y + z*z);
  double theta = atan2(sqrt(x*x+y*y),z);
  double phi = atan2(y,x);
  if (phi < phi_grid_min) phi += 2*M_PI;

  grad[0] = drho_dx_interp(r,phi,theta);
  grad[1] = drho_dy_interp(r,phi,theta);
  grad[2] = drho_dz_interp(r,phi,theta);

  return grad;
}

double
spherical_density_scale_default(double r) {
  return spherical_density_profile(0.);;
}

/**
 * @brief  density scale of a tabulated 1D profile: the maximum of the table.
 *         The default, rho(0), vanishes for a profile with a hole (e.g. a
 *         shell), and the scale divides the profile in the density support
 *         and in the ID generators. For a star, max(rho) = rho(0) as before.
 *         With a unit-mass table, rho_initial is the maximal density.
 */
double
spherical_density_scale_data_grid(double r) {
  return *std::max_element(rho_grid.begin(), rho_grid.end());
}

/**
 * @brief      Density profile selector
 */
void
select() {
  using namespace param;
  std::string str_profile{density_profile};
  for(int c = 0; c < str_profile.length(); ++c)
    if(str_profile[c] == ' ')
      str_profile[c] = '_';
    else if(str_profile[c] == '-')
      str_profile[c] = '_';

  spherical_density_scale = spherical_density_scale_default;
  if(boost::iequals(str_profile, "constant")) {
    spherical_density_profile = rho_constant_density;
    spherical_mass_profile = mass_constant_density;
    spherical_drho_dr = drhodr_constant_density;
  }
  else if(boost::iequals(str_profile, "parabolic")) {
    spherical_density_profile = rho_parabolic_density;
    spherical_mass_profile = mass_parabolic_density;
    spherical_drho_dr = drhodr_parabolic_density;
  }
  else if(boost::iequals(str_profile, "mesa")) {
    spherical_density_profile = rho_mesa_density;
    spherical_mass_profile = mass_mesa_density;
    spherical_drho_dr = drhodr_mesa_density;
    mesa_q = mesa_rim_width;
    if constexpr(gdimension == 1)
      mesa_rho0 = .5 / (1. - mesa_q / 3.);

    if constexpr(gdimension == 2)
      mesa_rho0 = 1. / (M_PI * mesa_mass_helper(1.));

    if constexpr(gdimension == 3)
      mesa_rho0 = 1. / (4. * M_PI * mesa_mass_helper(1.));
    log_one(info) << "mesa_rho0 = " << mesa_rho0 << std::endl;
    log_one(info) << "supported mass = "
                  << rho_initial/mesa_rho0*CU(sphere_radius) << std::endl;
  }
  else if(boost::iequals(str_profile, "shell")) {
    spherical_density_profile = rho_shell_density;
    spherical_mass_profile = mass_shell_density;
    spherical_drho_dr = drhodr_shell_density;
    spherical_density_scale = spherical_density_scale_shell;
    // a negative value means "not specified": use the common rim width
    shell_q1 = shell_inner_rim_width < 0. ? shell_rim_width
                                          : shell_inner_rim_width;
    shell_q2 = shell_outer_rim_width < 0. ? shell_rim_width
                                          : shell_outer_rim_width;
    shell_h = shell_inner_radius;
    shell_al = shell_alpha;
    shell_init_coefficients();
    shell_rho0 = 1.;
    shell_rho0 = 1./spherical_mass_profile(1.); // normalize to unit mass
    log_one(info) << "shell_rho0 = " << shell_rho0 << std::endl;
    log_one(info) << "supported mass = "
                  << rho_initial/shell_rho0*CU(sphere_radius) << std::endl;
  }
  else if(boost::iequals(str_profile, "parker_shell")) {
    spherical_density_profile = rho_parker_shell_density;
    spherical_mass_profile = mass_parker_shell_density;
    spherical_drho_dr = drhodr_parker_shell_density;
    spherical_density_scale = spherical_density_scale_parker_shell;
    pshell_init_coefficients();
    pshell_rho0 = 1.;
    pshell_rho0 = 1./spherical_mass_profile(1.); // normalize to unit mass
    const double M_tot = rho_initial/pshell_rho0*CU(sphere_radius);
    log_one(info) << "parker_shell: rho0 = " << pshell_rho0
                  << ", supported mass = " << M_tot << std::endl;
    log_one(info) << "parker_shell: mass of buffer, Parker segment, body, "
                  << "outer rim = " << pshell_ma*pshell_rho0*M_tot << ", "
                  << (pshell_mb - pshell_ma)*pshell_rho0*M_tot << ", "
                  << (pshell_mc - pshell_mb)*pshell_rho0*M_tot << ", "
                  << (1. - pshell_mc*pshell_rho0)*M_tot << std::endl;
  }
  else if(boost::iequals(str_profile, "kn_ejecta")) {
    spherical_density_profile = rho_kn_ejecta;
    spherical_mass_profile = mass_kn_ejecta;
    spherical_drho_dr = drhodr_kn_ejecta;
/*
for (double x = 0; x < 1.0; x += 0.01) {
  printf ("%6.2f  %13.7e  %13.7e  %14.7e\n", x,
      spherical_density_profile(x),
      spherical_mass_profile(x),
      spherical_drho_dr(x));
}
exit(0);
*/
  }
  else if(boost::iequals(str_profile, "kn_ejecta_3d")) {
    density_ndim = rho_ndim_kn_ejecta;
    grad_density_ndim = grad_rho_kn_ejecta;
  }
  else if(boost::iequals(str_profile, "sharp_spherical")) {
    spherical_density_profile = rho_sharp_spherical;
    spherical_mass_profile = mass_sharp_spherical;
    spherical_drho_dr = drhodr_sharp_spherical;
  }
  else if(boost::iequals(str_profile, "from_file")) {
    // read rho input file
    // - if the file is a text file (*.dat), assume it's 1D;
    // - if it's *.h5, assume it's a 3D density
    int l = strlen(input_density_file);
    if(input_density_file[l-2]=='h' && input_density_file[l-1]=='5') {
        read_input_density_h5file(input_density_file);
        density_ndim = rho_ndim_from_data_grid;
        grad_density_ndim = grad_rho_ndim_from_data_grid;
    }
    else {
        read_input_density_file(input_density_file);
        spherical_density_profile = rho_from_data_grid;
        spherical_mass_profile = mass_from_data_grid;
        spherical_drho_dr = drhodr_from_data_grid;
        spherical_density_scale = spherical_density_scale_data_grid;
    }
//for (double x = 0; x < 1.0; x += 0.01) {
//  printf ("%6.2f  %13.7e  %13.7e  %14.7e\n", x,
//      density_ndim(x),
//      grad_density_ndim(x));
//}
//exit(0);
  }
  else if(boost::iequals(str_profile, "lane_emden")) {
    int N_r = lane_emden_radial_N;
    // invoke Lane-Emden solver to compute the profile on the fly
    lane_emden::solve(N_r, rad_grid, rho_grid, mass_grid, drhodr_grid,
                      alpha2_grid, dalpha2dr_grid, beta2_grid, dbeta2dr_grid);
    spherical_density_profile = rho_from_data_grid;
    spherical_mass_profile = mass_from_data_grid;
    spherical_drho_dr = drhodr_from_data_grid;
    spherical_alpha2 = alpha2_from_data_grid;
    spherical_dalpha2_dr = dalpha2dr_from_data_grid;
    spherical_beta2 = beta2_from_data_grid;
    spherical_dbeta2_dr = dbeta2dr_from_data_grid;
  }
  else {
    logm(error) << "ERROR: wrong parameter in density_profiles";
    exit(2);
  }

  // Output the 1D spherical density profile against radius into the file
  // "output_density_profile".
  // If string is empty (zero length), do not output profile
  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if(rank == 0 && strlen(output_density_profile) > 0
               && spherical_density_profile != nullptr
               && spherical_mass_profile != nullptr
               && spherical_drho_dr != nullptr) {

    log_one(info) << "Generating output density profile in "
                  << output_density_profile << std::endl;

    // if the file already exists, issue a warning and overwrite it
    if(access(output_density_profile, F_OK ) != -1) {
      log_one(warn) << "File exists: overwriting "
                    << output_density_profile << std::endl;
    }

    // create header
    std::ostringstream oss_header;
    oss_header << "# Density profile: " << density_profile << "\n"
               << "# 1:r[cm]  2:rho[g/cm^3]  3:mass[g]  4:drho/dr[g/cm^4]\n";

    std::ofstream out(output_density_profile);
    out << oss_header.str();

    // output the profile data using format below
    const int Nr = 10000; // HARDCODED: number of points in the output profile
    for(int i = 0; i < Nr; i++) {
      double r = (double)i/(double)(Nr - 1);
      double rho = spherical_density_profile(r);
      double mass = spherical_mass_profile(r);
      double drhodr = spherical_drho_dr(r);
      out << std::scientific << std::setprecision(12)
          << r << " " << rho << " "
          << mass << " " << drhodr << "\n";
    }
    out << std::flush;
    out.close();

    // check that the file has been written; if not: complain and exit
    if(access(output_density_profile, F_OK ) == -1) {
      log_one(error) << "\n Density profile cannot be created" << std::endl;
      MPI_Abort (MPI_COMM_WORLD, -1);
    }
  }

} // select()

} // namespace density_profiles

#endif // DENSITY_PROFILES_H
