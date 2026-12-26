/*~--------------------------------------------------------------------------~*
 * Copyright (c) 2025 Triad National Security, LLC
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
#include "analysis.h"

#define SQ(x) ((x) * (x))
#define CU(x) ((x) * (x) * (x))
#define QU(x) ((x) * (x) * (x) * (x))

/*
  Create a 3D compactified distribution from an existing particle
  input data.
*/

//
// help message
//
void
print_usage() {
  std::cout << "\"Invert\" particle configuration to create a compactified\n"
            << "initial data (such as the one made by Brendan); with\n"
            << "lid_initial_data_prefix, also add the relaxed interior (lid)\n"
            << "particles (lid_method, see params.h)\n"
            << "Usage: ./kn_ejecta_3d_generator <parameter-file.par>"
            << std::endl;
}

//
// mass [g] of the flux data for r >= R_b (trapezoidal rule in r, cell
// values in theta and phi, as tools/make_flux_file.py)
//
double
flux_mass(const char * fname, const double R_b) {
  hid_t file_id = h5aux::H5P_openFile(fname, H5F_ACC_RDONLY);
  hsize_t dims[3];
  int ndims;
  h5aux::H5D_getDimensions(file_id, "density", &ndims, dims);
  const size_t NTH = dims[0], NPH = dims[1], NR = dims[2];
  std::vector<double> r(NR), theta(NTH), rho(NTH*NPH*NR);
  h5aux::H5D_readDataset(file_id, "r", r.data());
  h5aux::H5D_readDataset(file_id, "theta", theta.data());
  h5aux::H5D_read3DDataset(file_id, "density", rho.data());
  H5Fclose(file_id);

  const size_t ib = std::lower_bound(r.begin(), r.end(), R_b*(1. - 1e-12))
                  - r.begin();
  const double dphi = 2.*M_PI/NPH;
  double mass = 0.0;
  for (size_t j = 0; j < NTH; ++j) {
    const double th0 = (j == 0) ? 0. : .5*(theta[j-1] + theta[j]),
                 th1 = (j == NTH-1) ? M_PI : .5*(theta[j] + theta[j+1]),
                 dmu = cos(th0) - cos(th1);
    for (size_t k = 0; k < NPH; ++k)
    for (size_t i = ib + 1; i < NR; ++i) {
      const size_t i0 = i - 1 + NR*(k + NPH*j), i1 = i0 + 1;
      mass += .5*(r[i-1]*r[i-1]*rho[i0] + r[i]*r[i]*rho[i1])
            * (r[i] - r[i-1])*dmu*dphi;
    }
  }
  return mass;
}

//
// derived parameters
//
static double timestep = 1.0; // recommended timestep
static double total_mass = 1.; // total mass of the fluid
static double mass_particle = 1.; // mass of an individual particle
static point_t bbox_max, bbox_min; // bounding box of the domain
static char initial_data_file[256]; // = initial_data_prefix[_XXXXX].h5part"
static const double domain_type_sphere = 1;
static double rho_c = 1.; // central density

void
set_derived_params() {
  using namespace param;

  if constexpr (gdimension != 3) {
    log_one(error) << "this initial data only works in 3D" << std::endl;
    MPI_Abort(MPI_COMM_WORLD, -1);
  }

  // set kernel
  kernels::select();

  // analysis: set output times
  analysis::set_initial_time_iteration();

  // set equation of state
  eos::select();

  // set density profile
  density_profiles::select();

  // set external force
  external_force::select(external_force_type);

  if (enable_inflow) {
    // initialize the input flux
    influx::init();
  }

}

//
// lid method: add the relaxed interior (lid) particles. A lid particle at
// r_rel < R_b (direction n) drifts INACTIVE with the constant speed
// w = v_r(R_b, t_L, n) of the flux at its end t_L. Its mirror radius
// r~(t) = 2 R_b - r_rel + w (t_L - t), at r' = R_b^2/r~, maps to the ghost
// radius r_g = 2 R_b - R_b^2/r' = r_rel at t_L, where the driver activates
// it with the lid data. Lid ids follow the flux ids. Aborts if the mean
// particle masses or the particle and data totals of the flux and of the
// lid differ by more than lid_method_particle_mass_mismatch.
//
template <class THERMO>
void
add_lid_particles(const std::vector<body> & flux_particles,
                  std::vector<body> & new_particles,
                  THERMO set_thermo) {
  using namespace param;
  const double R_b = sphere_radius, c = C_LIGHT_CGS;

  const double t_L = influx::lid_time;   // read in main()
  if (std::abs(influx::lid_extraction_radius/R_b - 1.) > 1e-8) {
    log_one(error) << "lid: R_b = " << influx::lid_extraction_radius
                   << " cm of the lid data differs from sphere_radius = "
                   << R_b << " cm" << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
  }

  int64_t id_shift = 0;
  for (const auto & pt : flux_particles)
    id_shift = std::max(id_shift, (int64_t)pt.id() + 1);
  double m_flux = 0.0;
  for (const auto & pt : new_particles) m_flux += pt.mass();
  const size_t n_flux = new_particles.size();

  body_system<double, gdimension> bs_lid;
  bs_lid.read_bodies(lid_initial_data_prefix, "", lid_initial_iteration);
  double m_lid = 0.0;
  size_t n_lid = 0;
  for (auto pt : bs_lid.getLocalbodies()) {
    const point_t rp = pt.coordinates();
    const double r_rel = flecsph::magnitude(rp);
    if (not (r_rel < R_b)) {
      log_one(error) << "lid: particle " << pt.id() << " at r = " << r_rel
                     << " cm is outside R_b = " << R_b << " cm" << std::endl;
      MPI_Abort(MPI_COMM_WORLD, 1);
    }
    const point_t n = (r_rel > 0.) ? point_t(rp/r_rel) : point_t{0., 0., 1.};
    const double theta = acos(std::max(-1., std::min(1., n[2]))),
                 phi = atan2(n[1], n[0]);

    // drift speed: the flux velocity at R_b at t_L (end of the flux data)
    const point_t r_end = (R_b + flow_velocity*c*t_L*(1. - 1e-12))*n;
    const double w =
      density_profiles::Q_ndim_from_data_grid(r_end, density_profiles::vr_interp)*c;
    if (not (w > 0.)) {
      log_one(error) << "lid: no outflow at the end of the flux (v_r = "
                     << w/c << " c) at theta = " << theta << ", phi = "
                     << phi << std::endl;
      MPI_Abort(MPI_COMM_WORLD, 1);
    }
    const double r_mir = 2.*R_b - r_rel + w*t_L,   // r~ at t = 0
                 r_inv = R_b*R_b/r_mir;
    pt.set_coordinates(r_inv*n);
    pt.setVelocity(point_t{w, 0., 0.});
    pt.set_state(INACTIVE);
    pt.set_id(pt.id() + id_shift);

    // inverted density: the shift and reflection r_rel -> r~ keep the
    // radial mass distribution, rho~ = rho_L (r_rel/r~)^2; the inversion
    // multiplies by (R_b/r')^6
    const auto gp = influx::lid_interpolator(r_rel, theta, phi);
    set_thermo(pt, gp.rho*SQ(r_rel/r_mir)*std::pow(R_b/r_inv, 6), gp.uint);
    m_lid += pt.mass();
    ++n_lid;
    new_particles.push_back(pt);
  }

  // mass checks
  const double tol = lid_method_particle_mass_mismatch,
               M_flux = flux_mass(input_density_file, R_b),
               M_lid = influx::lid_mass(),
               mbar_flux = m_flux/n_flux, mbar_lid = m_lid/n_lid;
  log_one(info) << "lid: " << n_lid << " particles, ids from " << id_shift
                << "; mean particle mass lid/flux = " << mbar_lid/mbar_flux
                << std::endl;
  log_one(info) << "lid: mass [Msun] flux " << m_flux/M_SUN_CGS
                << " (data " << M_flux/M_SUN_CGS << "), lid "
                << m_lid/M_SUN_CGS << " (data " << M_lid/M_SUN_CGS
                << "), total " << (m_flux + m_lid)/M_SUN_CGS << std::endl;
  bool ok = true;
  auto check = [&](const char * what, const double a, const double b) {
    if (std::abs(a/b - 1.) > tol) {
      log_one(error) << "lid: " << what << " mismatch " << a/b - 1.
                     << " exceeds lid_method_particle_mass_mismatch = "
                     << tol << std::endl;
      ok = false;
    }
  };
  check("mean particle mass (lid/flux)", mbar_lid, mbar_flux);
  check("flux mass (particles/data)", m_flux, M_flux);
  check("lid mass (particles/data)", m_lid, M_lid);
  if (not ok) MPI_Abort(MPI_COMM_WORLD, 1);
}

int
main(int argc, char * argv[]) {
  using namespace param;
  using namespace influx;

  // check options list: exactly one option is allowed
  if(argc != 2) {
    std::cerr << "ERROR: parameter file not specified!" << std::endl;
    print_usage();
    exit(0);
  }

  // launch MPI
  int rank, size;
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  assert(size == 1); // parallel ID generator not implemented yet
  log_set_output_rank(0);

  // set simulation parameters
  param::mpi_read_params(argv[1]);
  set_derived_params();
  body_system<double, gdimension> bs;
  assert(modify_initial_data); // this is a modifier, so "modify_initial_data" must be "yes"
  bs.read_bodies(initial_data_prefix, "", initial_iteration);
  const bool with_lid = strlen(lid_initial_data_prefix) > 0;
  if (with_lid) influx::read_lid(input_density_file);
  // with the lid, the flux ends at t_L: r_L = R_b + flow_velocity t_L
  const double r_L = sphere_radius + flow_velocity*C_LIGHT_CGS*influx::lid_time;
  auto & particles = bs.getLocalbodies();
  std::vector<body> new_particles{};


  // density, specific internal energy, EOS and smoothing length
  auto set_thermo = [](body & pt, const double rho, const double eps) {
    if (eos_type == eos_polytropic) {
      pt.setDensity(rho_initial);
      pt.setPressure(pressure_initial);
      eos::compute_entropy(pt);
    }
    pt.setDensity(rho);
    pt.setInternalenergy(eps);
    pt.setAbar(initial_abar);
    pt.setElectronfraction(initial_zbar/initial_abar);
    eos::compute_pressure(pt);
    eos::compute_temperature(pt);
    pt.set_radius(std::cbrt(pt.mass()/rho)*param::sph_eta*kernels::kernel_width);
    if (eos_type == eos_polytropic) eos::compute_internal_energy(pt);
  };

  //printf("initial iteration passed to id generator is: %5d\n",initial_iteration);
  // go through the particles and set interpolated quantities
  for(auto & pt : particles) {
     // grabbing particle coords
     point_t rp = pt.coordinates();
     //step 2: get relevant field info for particle
     if (with_lid and flecsph::magnitude(rp) > r_L*(1. + 1e-10)) {
       log_one(error) << "lid: flux particle " << pt.id() << " at r = "
                      << flecsph::magnitude(rp) << " cm is beyond the end of "
                      << "the flux r_L = " << r_L << " cm" << std::endl;
       MPI_Abort(MPI_COMM_WORLD, 1);
     }
     double vr = density_profiles::Q_ndim_from_data_grid(rp, density_profiles::vr_interp)*C_LIGHT_CGS;
     if (std::abs(vr)<1e-15*C_LIGHT_CGS) continue;

     double vt = density_profiles::Q_ndim_from_data_grid(rp, density_profiles::vt_interp)*C_LIGHT_CGS;
     double vp = density_profiles::Q_ndim_from_data_grid(rp, density_profiles::vp_interp)*C_LIGHT_CGS;
     // printf("the expansion radial velocity is: %12.5e \n", flow_velocity*C_LIGHT_CGS);
     // printf("the correct radial velocity is: %12.5e \n", vr);

     // code for other fields
     // write interpolated values for other fields

     //step 3: readjust position for correct for real radial velocity
     // calc spherical coords for particle
     double x=rp[0], y=rp[1], z=rp[2];
     double r = sqrt(x*x + y*y + z*z);
    //  printf("the radius before inversion: %12.5e \n",r);
     double theta = atan2(sqrt(x*x+y*y),z);
     double phi = atan2(y,x);
     // new radial coord: the inflow (r > R_b) is laid out with the constant
     // flow_velocity, so a parcel at r crosses R_b after (r - R_b)/v_flow and
     // has to start at R_b + vr (r - R_b)/v_flow to cross it at that time with
     // its own velocity vr. For r <= R_b (matter outside R_b after the
     // inversion, e.g. an inverted Parker-wind segment) the relaxed radius
     // already is the inverse of the physical position: no remap. Both
     // branches give R_b at r = R_b.
     double r_dag = (r > sphere_radius)
       ? sphere_radius + ((r-sphere_radius)/(flow_velocity*C_LIGHT_CGS))*vr
       : r;
     // printf("the adjusted radius before inversion: %12.5e \n",r_dag);

     //step 4: perform spherical inversion
     // only radial position changes
     double r_inv = sphere_radius*sphere_radius/r_dag;
     //if (r_inv > sphere_radius) continue;
     // printf("the radius after inversion: %12.5e \n",r_inv);
     // write new value to point
     double x_inv = r_inv*sin(theta)*cos(phi);
     double y_inv = r_inv*sin(theta)*sin(phi);
     double z_inv = r_inv*cos(theta);
     point_t pt_inv{x_inv,y_inv,z_inv};
     // printf("the inverted point is: %12.5e %12.5e %12.5e \n", pt_inv[0], pt_inv[1], pt_inv[2]);
     pt.set_coordinates(pt_inv);
     point_t rp_inv = pt.coordinates();
     // printf("the new coordinates stored in the particle are: %12.5e %12.5e %12.5e \n", rp_inv[0], rp_inv[1], rp_inv[2]);

     //step 5: Set radial velocity such that particle will cross extraction sphere at appropriate time
     //double v_cross = (flow_velocity*C_LIGHT_CGS)*((sphere_radius - r_inv)/(r_dag - sphere_radius)); 

     // Particles inside the extraction sphere (r_inv <= R_b) are INACTIVE:
     // the driver moves them along inverted worldlines and uses the
     // velocity slots as temporary storage for spherical components
     // (v_r, v_theta, v_phi). Particles that land outside the sphere are
     // activated right away and get Cartesian velocities.
     const bool outside = (r_inv > sphere_radius);
     if (outside) {
       const double st = sin(theta), ct = cos(theta),
                    sp = sin(phi),   cp = cos(phi);
       point_t newvel{vr*st*cp + vt*ct*cp - vp*sp,
                      vr*st*sp + vt*ct*sp + vp*cp,
                      vr*ct    - vt*st};
       pt.setVelocity(newvel);
       pt.setVelocityhalf(newvel);
     }
     else {
       point_t newvel{vr,vt,vp};
       pt.setVelocity(newvel);
     }

     pt.set_state(outside ? NONE : INACTIVE);
     const double inv_corr = std::pow(sphere_radius/r_inv, 6);
     set_thermo(pt,
       inv_corr*density_profiles::Q_ndim_from_data_grid(rp, density_profiles::rho_interp),
       density_profiles::Q_ndim_from_data_grid(rp, density_profiles::eps_interp));
     new_particles.push_back(pt);
  }

  if (with_lid)
    add_lid_particles(particles, new_particles, set_thermo);

  SET_PARAM(nparticles, new_particles.size());
  log_one(info) << "Number of particles: " << nparticles << std::endl;

  // write the file; iteration for initial data MUST BE zero!!
  //bs.write_bodies(output_h5data_prefix, 0, 0.0);
  // remove the previous file

  char output_h5data_file[256];
  physics::totaltime = param::initial_time;
  sprintf(output_h5data_file, "%s.h5part", output_h5data_prefix);
  remove(output_h5data_file);
  io::outputDataHDF5(new_particles, output_h5data_prefix, 0, 0.0);
  MPI_Finalize();
  return 0;
}
