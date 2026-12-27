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
 * @file integration.h
 * @author Julien Loiseau
 * @date October 2018
 * @brief Integration methods
 */

#ifndef _integration_h_
#define _integration_h_

#include <vector>

#include "default_physics.h"
#include "params.h"
#include "influx.h"

namespace integration {
using namespace param;

/**
 * @brief      v -> v12
 *
 * @param      srch  The source's body holder
 */
void
save_velocityhalf(body & source) {
  if (source.state() == STATIC) return;
  source.setVelocityhalf(source.getVelocity());
}

/**
 * @brief      Leapfrog: kick velocity
 *             v^{n+1/2} = v^{n} + (dv/dt)^n * dt/2
 *             or
 *             v^{n+1} = v^{n+1/2} + (dv/dt)^n * dt/2
 *
 * @param      srch  The source's body holder
 */
void
leapfrog_kick_v(body & source) {
  if (enable_inflow and source.state() == INACTIVE) return;
  if (source.state() == STATIC) return;
  source.setVelocity(
    source.getVelocity() +
    0.5 * physics::dt * (source.getAcceleration() + source.getGAcceleration()));
}

/**
 * @brief      Leapfrog: kick internal energy
 *             u^{n+1/2} = u^{n} + (du/dt)^n * dt/2
 *             or
 *             u^{n+1} = u^{n+1/2} + (du/dt)^n * dt/2
 *
 * @param      particle
 */
void
leapfrog_kick_u(body & particle) {
  if (enable_inflow and particle.state() == INACTIVE) return;
  if (particle.state() == STATIC) return;
  const double du = 0.5 * physics::dt * particle.getDudt();
  const double eint = particle.getInternalenergy();

  if (eint + du < 0.0)
    particle.setInternalenergy(eint*exp(du/eint));
  else
    particle.setInternalenergy(eint + du);
    
}

/**
 * @brief      Leapfrog: kick thermokinetic or total energy
 *             e^{n+1/2} = e^{n} + (de/dt)^n * dt/2
 *             or
 *             e^{n+1} = e^{n+1/2} + (de/dt)^n * dt/2
 *
 * @param      srch  The source's body holder
 */
void
leapfrog_kick_e(body & source) {
  if (enable_inflow and source.state() == INACTIVE) return;
  if (source.state() == STATIC) return;
  source.setTotalenergy(
    source.getTotalenergy() + 0.5 * physics::dt * source.getDedt());
}

/**
 * @brief      Cartesian velocity of a particle at pos activated with the
 *             spherical components (vr, vth, vphi) of the inflow
 *             (INACTIVE particles store them in the velocity slots)
 *             TODO: the vphi terms (as in the original activation) are to
 *             be revisited: the azimuthal unit vector is (-sin phi, cos phi, 0)
 */
inline point_t
inactive_velocity(const point_t & pos, const double vr, const double vth,
                  const double vphi) {
  const double
    R2 = pos[0]*pos[0] + pos[1]*pos[1],
    R = sqrt(R2 + 1e-12),
    r = sqrt(R2 + pos[2]*pos[2] + 1e-12),
    cos_phi = pos[0]/R,    sin_phi = pos[1]/R,
    cos_tht = pos[2]/r,    sin_tht = R/r;
  return point_t{vr*sin_tht*cos_phi + vth*cos_tht*cos_phi + vphi*cos_phi,
                 vr*sin_tht*sin_phi + vth*cos_tht*sin_phi + vphi*sin_phi,
                 vr*cos_tht - vth*sin_tht};
}

/**
 * @brief      Lid method (lid_method = yes, see params.h): at t_L, move an
 *             INACTIVE particle from r' to its continuation radius
 *             r_g = 2 R_b - R_b^2/r' and activate it with the interior state
 *             of the lid data at r_g. The density is a first guess for the
 *             smoothing length; the driver recomputes it.
 *
 * @return     true if the particle was activated
 */
bool
lid_activate(body & source) {
  if (source.state() != INACTIVE) return false;
  if constexpr (gdimension != 3) {
    log_one(error) << "lid method: only in 3D" << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
    return false;
  }
  else {
  const double R_b = influx::extraction_radius;
  const point_t pos = source.coordinates();
  const double r_p = flecsph::magnitude(pos),
               r_g = std::max(2.*R_b - R_b*R_b/r_p, 0.);
  const point_t n = (r_p > 0.) ? point_t(pos/r_p) : point_t{0., 0., 1.},
                pos_g = r_g*n;
  const double theta = acos(std::max(-1., std::min(1., n[2]))),
               phi = atan2(n[1], n[0]);
  const auto gp = influx::lid_interpolator(r_g, theta, phi);

  source.set_coordinates(pos_g);
  const point_t vel = inactive_velocity(pos_g, gp.vr*C_LIGHT_CGS,
                        gp.vth*C_LIGHT_CGS, gp.vphi*C_LIGHT_CGS);
  source.setVelocity(vel);
  source.setVelocityhalf(vel);
  source.setDensity(gp.rho);
  source.setPressure(gp.pres);
  source.setInternalenergy(gp.uint);
  eos::compute_entropy(source);
  source.set_radius(cbrt(source.mass()/gp.rho)*sph_eta*kernels::kernel_width);
  source.set_state(NONE);
  return true;
  }
}

/**
 * @brief      Leapfrog: drift
 *             r^{n+1} = r^{n} + v^{n+1/2} * dt
 *
 * @param      srch  The source's body holder
 */
void
leapfrog_drift(body & source) {
  if (source.state() == STATIC) return;
  if (enable_inflow and (source.state() == INACTIVE)) {
    point_t pos = source.coordinates();
    point_t vel = source.getVelocity();
    double rp = flecsph::magnitude(pos);
    double vr = vel[0];
    double t1 = physics::totaltime_prev + influx::extraction_radius
              / vr*(influx::extraction_radius/rp - 1.);
    double rn = influx::extraction_radius
              / (1. - vr*(physics::totaltime - t1)/influx::extraction_radius);
    pos *= rn/rp;
    source.set_coordinates(pos);
    if (rn > influx::extraction_radius) {
      // Set up particles for hydro evolution once past the extraction sphere
      //printf("for particle %08d t1=%12.5f, totaltime=%12.5f, and totaltime_prev=%12.5f\n",source.id(),t1,physics::totaltime,physics::totaltime_prev);
      source.set_state(NONE);
      const double psi = 1 - (rn - influx::extraction_radius)/(rn-rp);
      double dt = psi*physics::dt;
      //double dt1 = physics::totaltime + physics::dt - t1;
      if (rn < influx::extraction_radius + param::flow_velocity*physics::dt*C_LIGHT_CGS) {
        pos *= influx::extraction_radius/rn;
      }
      const double
        R2 = pos[0]*pos[0] + pos[1]*pos[1],
        R = sqrt(R2 + 1e-12),
        r2 = R2 + pos[2]*pos[2],
        r = sqrt(r2 + 1e-12),
        cos_phi = pos[0]/R,    sin_phi = pos[1]/R,
        cos_tht = pos[2]/r,    sin_tht = R/r,
        vth = vel[1],          vphi = vel[2];
      double phi = atan2(sin_phi, cos_phi);
      if(phi < 0){phi += 2*M_PI;}
      if (rn < influx::extraction_radius + param::flow_velocity*physics::dt*C_LIGHT_CGS) {
        influx::grid_data_point_t gp = influx::linear_interpolator(physics::totaltime_prev + dt, atan2(sin_tht,cos_tht), phi);
        //printf("for particle %08d dt=%12.5f, dt1=%12.5f, totaltime=%12.5f, and totaltime_prev=%12.5f\n",source.id(),dt,dt1,physics::totaltime,physics::totaltime_prev);
        vr = gp.vr*C_LIGHT_CGS;
      }
      //printf("for particle %08d vr_old=%12.5e, vr_new=%12.5e\n",source.id(),vr/C_LIGHT_CGS, gp.vr*C_LIGHT_CGS);
      vel = inactive_velocity(pos, vr, vth, vphi);
      source.setVelocity(vel);
      source.setVelocityhalf(vel);
      // take step with proper velocities for remainder of time step
      if (rn < influx::extraction_radius + param::flow_velocity*physics::dt*C_LIGHT_CGS) {
        pos[0] += vel[0]*dt;
        pos[1] += vel[1]*dt;
        pos[2] += vel[2]*dt;
      }
      //printf("for particle %08d rn/Rex=%12.5e, rp=%12.5e, r_n=%12.5e, r=%12.5e\n",source.id(),rn/influx::extraction_radius, rp, rn, r);
      //printf("%08d %12.5e %12.5e %12.5e\n",source.id(),sqrt(pos[0]*pos[0]+pos[1]*pos[1]+pos[2]*pos[2]),gp.rho,vr/C_LIGHT_CGS);
      double rr = sqrt(pos[0]*pos[0]+pos[1]*pos[1]+pos[2]*pos[2]);
      //vr = (pos[0]*vel[0]+pos[1]*vel[1]+pos[2]*vel[2])/rr;
      point_t a = source.getAcceleration();
      double ar = sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]);
      //printf("%08d %12.5e %12.5e\n",source.id(),rr,ar);
      
      //printf("%08d %12.5e %12.5e %12.5e\n",source.id(),rr,source.getDensity(),vr);
      //printf("for particle %08d vr_diff=%12.5e\n",source.id(), vr/C_LIGHT_CGS - gp.vr);
      // TODO:: Add a flag here to only run this when using input flux or when we want this calculated
      // Calculate difference in flux and gradient of flux at the boundary
     }
  }
  else if (use_spherical_reflective_walls
       and physics::iteration <= relaxation_steps
       and (inner_spherical_reflective_wall > 0.
         or outer_spherical_reflective_wall > 0.)) {
    // relaxation: reflect the particle from the spherical walls if the
    // drift takes it beyond them. Also in the last drift, iteration =
    // relaxation_steps (= final_iteration of a relaxation run), which has
    // no relaxation terms: its output is the relaxed configuration
    const double r_in = inner_spherical_reflective_wall,
                r_out = outer_spherical_reflective_wall;
    point_t vel = source.getVelocity();
    point_t pos = source.coordinates() + physics::dt * vel;
    const double r = flecsph::magnitude(pos);
    const bool beyond_inner = (r_in > 0. and r < r_in),
               beyond_outer = (r_out > 0. and r > r_out);
    if ((beyond_inner or beyond_outer) and r > 0.) {
      // mirror the radius with respect to the wall; if the particle went
      // too far, do not let it get beyond the opposite wall (or the origin)
      double r_new = 2.*(beyond_inner ? r_in : r_out) - r;
      if (beyond_inner and r_out > 0.)
        r_new = std::min(r_new, r_out);
      if (beyond_outer)
        r_new = std::max(r_new, r_in);
      const point_t n = pos / r; // unit radial vector
      pos = r_new * n;

      // reverse radial velocity if it is directed into the wall
      const double v_r = flecsph::dot(vel, n);
      if ((beyond_inner and v_r < 0.) or (beyond_outer and v_r > 0.)) {
        vel -= 2.*v_r * n;
        source.setVelocity(vel);
        source.setVelocityhalf(vel);
      }
    }
    source.set_coordinates(pos);
  }
  else {
    source.set_coordinates(
        source.coordinates() + physics::dt * source.getVelocity());
  }
}

}; // namespace integration

#endif // _integration_h_
