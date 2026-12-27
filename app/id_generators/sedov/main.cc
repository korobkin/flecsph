/*~--------------------------------------------------------------------------~*
 * Copyright (c) 2017 Triad National Security, LLC
 * All rights reserved.
 *~--------------------------------------------------------------------------~*/

#include <algorithm>
#include <cassert>
#include <iostream>
#include <math.h>
#include <random>
#include "density_profiles.h"
#include "io.h"
#include "kernels.h"
#include "lattice.h"
#include "params.h"
#include "sedov.h"
#include "user.h"
#include "eos.h"
using namespace io;
#include "bodies_system.h"
#include "influx.h"

#define SQ(x) ((x) * (x))
#define CU(x) ((x) * (x) * (x))

/*
The Sedov test is set up with uniform density and vanishingly small pressure.
An explosion is initialized via a point-like deposition of energy E_blast in
the center of the simulation space. The resulting spherically symmetric shock
waves moves outwards with a radial distance given by

r_shock = (E_blast * t^2 / (alpha * n_0))^(1/(2*d))

where alpha is a constant of the order one with its exact value given by the
adiabatic index gamma. The peak density of the shock is given by:

n_shock = n_0 ((gamma + 1)/(gamma -1))

The velocity of shocked matter has a radial dependence approximately ~ r/t.
As the shock wave moves away from the center it leaves behind matter at
vanishingly low density. With the pressure staying finite for r=0, the
temperature grows and becomes infinitely large at the origin of the blast wave .

Reference:
G.  Taylor, “The Formation of a Blast Wave by a Very Intense Explosion.
I.  Theoretical  Discussion,” Royal Society of London Proceedings Series A
, vol. 201, pp. 159–174, Mar. 1950.
*/

//
// derived parameters
//
static double timestep = 1.0; // Recommended timestep
static double total_mass = 1.; // total mass of the fluid
static double mass_particle = 1.; // mass of an individual particle
static point_t bbox_max, bbox_min; // bounding box of the domain
static char initial_data_file[256]; // = initial_data_prefix[_XXXXX].h5part"

void
set_derived_params() {
  using namespace param;

  eos::select();
  density_profiles::select();
  particle_lattice::select();

  // The value for constant timestep
  timestep = initial_dt;

  // Bounding box of the domain
  if(domain_type == 0) { // box
    bbox_min[0] = -box_length / 2.;
    bbox_max[0] = box_length / 2.;
    if constexpr(gdimension > 1) {
      bbox_min[1] = -box_width / 2.;
      bbox_max[1] = box_width / 2.;
    }
    if constexpr(gdimension > 2) {
      bbox_min[2] = -box_height / 2.;
      bbox_max[2] = box_height / 2.;
    }
  }
  else if(domain_type == 1) { // sphere or circle
    bbox_min = -sphere_radius;
    bbox_max = sphere_radius;
  }

  // particle separation
  if(domain_type == 0) {
    SET_PARAM(sph_separation, (box_length / (lattice_nx - 1)));
  }
  else if(domain_type == 1) {
    SET_PARAM(sph_separation, (2. * sphere_radius / (lattice_nx - 1)));
  }

  // Count number of particles
  int64_t tparticles = particle_lattice::count(
    lattice_type, domain_type, bbox_min, bbox_max, sph_separation, 0);
  SET_PARAM(nparticles, tparticles);

  // total mass
  if constexpr(gdimension == 1) {
    total_mass = rho_initial * box_length;
  }
  if constexpr(gdimension == 2) {
    if(domain_type == 0) // a box
      total_mass = rho_initial * box_length * box_width;
    else if(domain_type == 1) // a circle
      total_mass = rho_initial * M_PI * SQ(sphere_radius);
  }
  if constexpr(gdimension == 3) {
    if(domain_type == 0) { // a box
      assert(boost::iequals(density_profile, "constant"));
      total_mass = rho_initial * box_length * box_width * box_height;
    }
    else if(domain_type == 1) { // a sphere
      // normalize mass such that characteristic density is rho_initial
      total_mass = rho_initial * CU(sphere_radius) /
                   density_profiles::spherical_density_scale(0.);
    }
  }

  // single particle mass
  assert(equal_mass);
  mass_particle = total_mass / nparticles;

  // set kernel
  kernels::select();

  // smoothing length
  const double sph_h = sph_eta * kernels::kernel_width *
                       pow(mass_particle / rho_initial, 1. / gdimension);
  SET_PARAM(sph_smoothing_length, sph_h);

  // Filename to be generated
  bool input_single_file = H5P_fileExists(initial_data_prefix);
  if(input_single_file or initial_iteration == 0)
    sprintf(initial_data_file, "%s.h5part", initial_data_prefix);
  else {

    // find the file with initial_iteration
    int step =
      H5P_findIterationSnapshot(initial_data_prefix, param::initial_iteration);
    // file doesn't exist: complain and exit
    if(step < 0) {
      log_one(error) << "Cannot find iteration " << param::initial_iteration
                     << " in prefix " << initial_data_prefix << std::endl;
      exit(MPI_Barrier(MPI_COMM_WORLD) && MPI_Finalize());
    }
    sprintf(initial_data_file, "%s_%05d.h5part", initial_data_prefix, step);
  }
}

//
// lid method (lid_outer_wall_file, see params.h): add the relaxed interior
// (lid) particles as a STATIC wall beyond the end of the unfolded flux r_L.
// A lid particle at r < R_b, direction n, leaves R_b at
// t_exit = t_L + (R_b - r)/w (influx::lid_particle), which is the radius
// r_w = R_b + v_u t_exit = r_L + v_u (R_b - r)/w of the unfolded flux
// (v_u = flow_velocity c), with the density rho_w = rho_L (r/r_w)^2 w/v_u
// (mass conservation; at R_b, this continues the unfolded flux density).
// Only a layer of one smoothing length h_L (at the wall density at r_L: lid
// data at R_b, same direction) is kept, r_w - r_L < h_L: it covers the kernel
// of a flux particle at r_L. The deeper particles, from near the center of
// the lid, have a very low density and huge smoothing lengths: they would
// reach across the whole flux, with a net push from their few, uneven
// positions. Those at r >= R_b (the rim of the lid relaxation) are cut.
//
void
add_lid_outer_wall(std::vector<body> & bodies, const double K0) {
  using namespace param;
  if constexpr (gdimension != 3) {
    log_one(error) << "lid_outer_wall_file: only in 3D" << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
  influx::read_lid(input_flux_files);
  const double R_b = influx::lid_extraction_radius,
               v_u = flow_velocity*C_LIGHT_CGS,
               r_L = R_b + v_u*influx::lid_time;
  if (std::abs(r_L/sphere_radius - 1.) > 1e-8) {
    log_one(error) << "lid: the end of the flux r_L = " << r_L
                   << " cm differs from sphere_radius = " << sphere_radius
                   << " cm" << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
  }

  // the last step of the lid file
  std::string prefix(lid_outer_wall_file);
  const std::string ext = ".h5part";
  if (prefix.size() <= ext.size()
      or prefix.compare(prefix.size() - ext.size(), ext.size(), ext) != 0) {
    log_one(error) << "lid_outer_wall_file must be a *.h5part file"
                   << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
  hid_t file_id = H5P_openFile(lid_outer_wall_file, H5F_ACC_RDONLY);
  int64_t last = -1;
  for (int64_t step = 0; H5P_hasStep(file_id, step); ++step) last = step;
  int64_t iteration = 0;
  if (last < 0 or (H5P_setStep(file_id, last),
      H5P_readAttributeStep(file_id, "iteration", &iteration) != 0)) {
    log_one(error) << "lid: no steps in " << lid_outer_wall_file << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
  H5Fclose(file_id);
  prefix.resize(prefix.size() - ext.size());
  body_system<double, gdimension> bs_lid;
  bs_lid.read_bodies(prefix.c_str(), "", iteration);

  int64_t id_shift = 0;
  for (const auto & pt : bodies)
    id_shift = std::max(id_shift, (int64_t)pt.id() + 1);
  size_t n_wall = 0, n_cut = 0;
  double r_max = r_L, rho_in = 0., r_in = 2.*r_L;
  const point_t zero = 0.;
  for (auto pt : bs_lid.getLocalbodies()) {
    influx::lid_particle_t lp;
    if (not influx::lid_particle(pt.coordinates(), lp)) { ++n_cut; continue; }
    const double r_w = r_L + v_u*(R_b - lp.r)/lp.w,
               rho_w = lp.gp.rho*SQ(lp.r/r_w)*lp.w/v_u,
                 h_w = sph_eta*kernels::kernel_width*std::cbrt(pt.mass()/rho_w);
    const double rho_L = lp.gb.rho*SQ(R_b/r_L)*lp.w/v_u,
                   h_L = sph_eta*kernels::kernel_width*std::cbrt(pt.mass()/rho_L);
    if (r_w - r_L >= h_L) continue;
    pt.set_coordinates(r_w*lp.n);
    pt.setVelocity(zero);
    pt.setVelocityhalf(zero);
    pt.setAcceleration(zero);
    pt.setDensity(rho_w);
    pt.set_radius(h_w);
    pt.set_id(pt.id() + id_shift);
    pt.set_state(STATIC);
    pt.setAbar(initial_abar);
    pt.setElectronfraction(initial_zbar/initial_abar);
    pt.setTemperature(initial_temp);
    pt.setEntropy(K0);
    eos::compute_internal_energy(pt);
    eos::compute_pressure(pt);
    pt.setDt(initial_dt);
    bodies.push_back(pt);
    ++n_wall;
    r_max = std::max(r_max, r_w);
    if (r_w < r_in) { r_in = r_w; rho_in = rho_w; }
  }
  SET_PARAM(nparticles, (int64_t)bodies.size());
  log_one(info) << "lid wall: " << n_wall << " STATIC particles from "
                << lid_outer_wall_file << " (iteration " << iteration
                << "), r_L .. " << r_max << " cm, ids from " << id_shift
                << "; cut " << n_cut << " rim particles r >= R_b" << std::endl;
  const double rho_flux = rho_initial/density_profiles::spherical_density_scale(0.)
                        * density_profiles::spherical_density_profile(1.);
  log_one(info) << "lid wall: innermost density " << rho_in << " g/cm^3 at "
                << r_in << " cm; flux profile at r_L " << rho_flux << " g/cm^3"
                << std::endl;
}

int
main(int argc, char * argv[]) {
  using namespace param;

  MPI_Init(&argc, &argv);
  if(argc < 2) {
    std::cerr << "Usage: " << argv[0] << " <parameters.par>" << std::endl;
    MPI_Finalize();
    return 1;
  }
  std::string pf(argv[1]);
  int rank, size;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  assert(size == 1); // parallel ID generator not implemented yet
  log_set_output_rank(0);

  // set simulation parameters
  param::mpi_read_params(pf);
  set_derived_params();
  body_system<double, gdimension> bs;
  if(modify_initial_data) {
    bs.read_bodies(initial_data_prefix, "", initial_iteration);
    SET_PARAM(nparticles, bs.getNBodies());
  }
  else {
    bs.getLocalbodies().clear();
    bs.getLocalbodies().resize(nparticles);
  }
  auto & bodies = bs.getLocalbodies();

  // Declare coordinate arrays
  double * x = new double[nparticles]();
  double * y = new double[nparticles]();
  double * z = new double[nparticles]();

  if(not modify_initial_data) {
    // Generate the lattice
    auto _np = particle_lattice::generate(lattice_type, domain_type, bbox_min,
      bbox_max, sph_separation, 0, x, y, z);
    assert(nparticles == _np);

    for(int64_t a = 0L; a < nparticles; ++a) {
      body & particle = bodies[a];
      if constexpr(gdimension == 1) {
        point_t pos = {x[a]};
        particle.set_coordinates(pos);
      }

      if constexpr(gdimension == 2) {
        point_t pos = {x[a], y[a]};
        particle.set_coordinates(pos);
      }

      if constexpr(gdimension == 3) {
        point_t pos = {x[a], y[a], z[a]};
        particle.set_coordinates(pos);
      }
    }
  }

  // Number of particles in the blast zone
  int64_t particles_blast = 0;

  // Total mass of particles in the blast zone
  double mass_blast = 0;

  // Count the number of particles and mass in the blast zone
  // The blast is centered at the origin ({0,0} or {0,0,0})
  for(int64_t a = 0L; a < nparticles; ++a) {
    body & particle = bodies[a];
    double r = magnitude(particle.coordinates());
    if(r < sedov_blast_radius) {
      particles_blast++;
      mass_blast += mass_particle;
    }
  }

  // Assign density, pressure and specific internal energy to particles,
  // including the particles in the blast zone
  const double rho0 = density_profiles::spherical_density_scale(0.);
  //const double K0 = pressure_initial // polytropic constant
  //                  / pow(rho_initial, poly_gamma);

  // For given initial pressure and density, compute adiabatic invariant;
  // this adiabatic invariant is used in the loop below to set up all
  // other thermodynamic quantities ("constant entropy" setup).
  body pt0;
  pt0.setPressure(pressure_initial);
  pt0.setDensity(rho_initial);
  pt0.setAbar(initial_abar);
  pt0.setElectronfraction(initial_zbar/initial_abar);
  pt0.setTemperature(initial_temp);
  eos::compute_entropy(pt0);
  double K0 = pt0.getEntropy();

  // Main loop: assign quantities on particles
  std::default_random_engine generator;
  for(int64_t a = 0; a < nparticles; ++a) {
    body & particle = bodies[a];

    // zero velocity for this test
    point_t zero = 0;
    particle.setVelocity(zero);
    particle.setAcceleration(zero);

    // radial distance from the origin
    point_t rp(particle.coordinates());
    double r = magnitude(rp);

    // set density, particle mass, smoothing length and id
    double rho_a, m_a, h_a;
    if(modify_initial_data) {
      rho_a = particle.getDensity();
      m_a = particle.mass();
      h_a = sph_eta*kernels::kernel_width*pow(m_a/rho_a, 1./gdimension);
    }
    else {
      rho_a = rho_initial / rho0 // renormalize density profile
              * density_profiles::spherical_density_profile(r / sphere_radius);
      m_a = mass_particle;
      h_a = sph_eta * kernels::kernel_width *
            pow(mass_particle / rho_a, 1. / gdimension);
      particle.setDensity(rho_a);
      particle.set_mass(m_a);
      particle.set_radius(h_a);
      particle.set_id(a);
    }

    if(lattice_perturbation_amplitude > 0.0) {
      // add lattice perturbation
      std::normal_distribution<double> distribution(
        0., h_a * lattice_perturbation_amplitude);
      for(unsigned short k = 0; k < gdimension; ++k) {
        rp[k] += distribution(generator);
      }
      particle.set_coordinates(rp);
    }

    // set uniform composition
    particle.setAbar(initial_abar);
    particle.setElectronfraction(initial_zbar/initial_abar);
    particle.setTemperature(initial_temp);

    // Blast energy in input file is given as total energy.
    // FleCSPH uses specific internal energy.
    // Convert blast energy in specific internal energy:
    double u_blast = sedov_blast_energy / mass_blast;

    // set internal energy
    particle.setEntropy(K0);
    eos::compute_internal_energy(particle);
    double u_a = particle.getInternalenergy();
    if(r < sedov_blast_radius)
      u_a += u_blast;
    particle.setInternalenergy(u_a);

    // set pressure (a function of density and internal energy)
    eos::compute_pressure(particle);

    // set timestep
    particle.setDt(initial_dt);
  }

  if (strlen(lid_outer_wall_file) > 0) add_lid_outer_wall(bodies, K0);

  log_one(info) << "Number of particles: " << nparticles << std::endl;
  log_one(info) << "Total number of seeded blast particles: " << particles_blast
                << std::endl;
  log_one(info) << "Mass of seeded blast particles: " << mass_blast
                << std::endl;
  log_one(info) << "Total blast energy: " << sedov_blast_energy << std::endl;

  // remove the previous file
  remove(initial_data_file);
  delete[] x;
  delete[] y;
  delete[] z;

  // write the file; iteration for initial data MUST BE zero!!
  bs.write_bodies(initial_data_prefix, 0, 0.0);
  MPI_Finalize();
  return 0;
}
