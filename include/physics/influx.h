/*~--------------------------------------------------------------------------~*
 * Copyright (c) 2020 Triad National Security, LLC
 * All rights reserved.
 * --------------------------------------------------------------------------~*/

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
 * @file influx.h
 * @brief Routines for flux injection, specifically for kilonova ejecta
 *
 * This file contains a set of tools to read and interpolate input flux from
 * other codes, particularly from nubhlight.
 *
 * @author Oleg Korobkin, Hyun Lim
 * @date March 2021
 */
#pragma once

#include <iostream>
#include <cmath>
#include <vector>
#include <boost/algorithm/string.hpp>
#include <fstream>
#include <cstdio>
#include "eos.h"
#include "body.h"
#include "params.h"
#include <hdf5.h>
#include "h5aux.h"

#include <glob.h>

namespace influx {

static std::vector<std::string> input_filenames;

// handy index macro (defined only inside this namespace)
#define IND2(IT,JTH) ((JTH)+INFLX_NTHETA*(IT))
#define IND3(IT,JTH,KPHI) ((KPHI)+INFLX_NPHI*((JTH)+INFLX_NTHETA*(IT)))

template <typename T>
struct grid_data_point_u {
  // fields with units as they appear in flux data files
  T   rho,
       vr,
      vth,
     vphi,
     uint,
     pres,
     temp,
       ye;


  //! Default constructor.
  grid_data_point_u() : rho(0.), vr(0.), vth(0.), vphi(0.),
      uint(0.), pres(0.), temp(0.), ye(0.) {}

  //! Default copy constructor.
  grid_data_point_u(grid_data_point_u const &) = default;

  //! Assignment operator.
  grid_data_point_u & operator=(grid_data_point_u const & rhs) {
    if(this != &rhs) {
      rho = rhs.rho;
      vr = rhs.vr;
      vth = rhs.vth;
      vphi = rhs.vphi;
      uint = rhs.uint;
      pres = rhs.pres;
      temp = rhs.temp;
      ye = rhs.ye;
    } // if

    return *this;
  } // operator =

  //--------------------------------------------------------------------------//
  // Macro to avoid code replication.
  //--------------------------------------------------------------------------//

#define def_operator(op)                                                       \
  grid_data_point_u & operator op(grid_data_point_u const & rhs) {             \
    rho op rhs.rho;                                                            \
    vr op rhs.vr;                                                              \
    vth op rhs.vth;                                                            \
    vphi op rhs.vphi;                                                          \
    uint op rhs.uint;                                                          \
    pres op rhs.pres;                                                          \
    temp op rhs.temp;                                                          \
    ye op rhs.ye;                                                              \
    return *this;                                                              \
  }

  def_operator(+=)
  def_operator(-=)
  def_operator(*=)
  def_operator(/=)

#define def_operator_type(op)                                                  \
  grid_data_point_u & operator op(T val) {                                     \
    rho op val;                                                                \
    vr op val;                                                                 \
    vth op val;                                                                \
    vphi op val;                                                               \
    uint op val;                                                               \
    pres op val;                                                               \
    temp op val;                                                               \
    ye op val;                                                                 \
    return *this;                                                              \
  }
  def_operator_type(+=)
  def_operator_type(-=)
  def_operator_type(*=)
  def_operator_type(/=)

};

/*!
  \function      operator+(grid_data_point_u, grid_data_point_u)
  \brief         Addition operator between two grid points

  \tparam T      Data type
 */
template<typename T>
grid_data_point_u<T>
operator+(const grid_data_point_u<T> & a, const grid_data_point_u<T> & b) {
  grid_data_point_u<T> tmp(a);
  tmp += b;
  return tmp;
} // operator +

/*!
  \function      operator-(grid_data_point_u, grid_data_point_u)
  \brief         Subtraction operator between two grid points

  \tparam T      Data type
 */
template<typename T>
grid_data_point_u<T>
operator-(const grid_data_point_u<T> & a, const grid_data_point_u<T> & b) {
  grid_data_point_u<T> tmp(a);
  tmp -= b;
  return tmp;
} // operator -

/*!
  \function      operator*(grid_data_point_u, T)
  \brief         Multiplication by a scalar

  \tparam T      Data type
 */
template<typename T>
grid_data_point_u<T>
operator*(const grid_data_point_u<T> & a, const T & b) {
  grid_data_point_u<T> tmp(a);
  tmp *= b;
  return tmp;
} // operator *

/*!
  \function      operator*(grid_data_point_u, T)
  \brief         Multiplication by a scalar

  \tparam T      Data type
 */
template<typename T>
grid_data_point_u<T>
operator*(const T & b, const grid_data_point_u<T> & a) {
  grid_data_point_u<T> tmp(a);
  tmp *= b;
  return tmp;
} // operator *

using grid_data_point_t = grid_data_point_u<double>;


static std::vector<double> grid_times;  // 1D grid of all timesteps
static size_t INFLX_NT = 0;             // total number of timesteps
static size_t INFLX_NTHETA = 0;         // number of grid points in theta-direction
static size_t INFLX_NPHI = 0;           // number of grid points in phi-direction
static double extraction_radius = 0.0;  // [cm] extraction radius (read from the files)
static double total_ejecta_mass = 0.0;  // [Msun] total mass
static bool input_flux_unfolded_in_hdf5 = false; // did the user provided the flux in HDF5 unfolded form?

static std::vector<grid_data_point_t> grid3d_data;
static std::vector<double> grid2d_theta, grid2d_dth;
static hsize_t grid3d_dims[3];

// The first quantity records partially summed mass for each cell of the grid
// and the second one is a 1D array of partially summed mass up time step
static std::vector<double> grid3d_cumulative_mass, grid1d_cumulative_mass;

/**
* @brief   Returns a list of file names matching the pattern
*
* From stackoverflow:
* https://stackoverflow.com/questions/8401777/simple-glob-in-c-on-unix-system
*/
void
glob_input_filenames(const std::string& pattern) {
  using namespace std;

  // glob result
  glob_t glob_result;

  // wipe out before use
  memset(&glob_result, 0, sizeof(glob_t));

  // do the glob
  int retval = glob(pattern.c_str(), GLOB_TILDE, NULL, &glob_result);
  if (retval != 0) {
    globfree(&glob_result);
    cerr << "ERROR: unable to expand pattern " << pattern << "!" << endl;
    exit(1);
  }

  // collect all the filenames
  input_filenames.empty();
  for (size_t i = 0; i < glob_result.gl_pathc; ++i) {
    input_filenames.push_back(string(glob_result.gl_pathv[i]));
  }

}

/**
* @brief   Reads a time stamp from a single flux file
*
* The time stamp is in the 4th line, looking e.g. like this:
* # Time [s]: t= 0.15889199090321768
*/
double
read_time_stamp(const std::string & filename) {
  using namespace std;
  ifstream infile;
  string line;

  // attempt to open the file
  infile.open(filename.c_str());
  if(!infile) {
    cerr << "ERROR: Unable to open file '" << filename << "'" << endl;
    exit(1);
  }

  // read 4th line
  for(int ln = 1; ln<=4; ++ln) {
    std::getline(infile, line);
  }
  infile.close();

  size_t eqpos = line.find("=");
  if (eqpos == string::npos) {
    cerr << "ERROR: cannot find time stamp in 4th line of '"
         << filename << "'" << endl;
    exit(1);
  }
  istringstream iss(line.substr(eqpos + 1));
  double t = 0.0;
  iss >> t;
  return t;

}

/**
* @brief   Reads all time stamps
*
* Uses: grid_times
*/
void
read_time_stamps() {
  using namespace std;
  grid_times.empty();

  double t = 0.0;
  for (size_t i = 0; i < input_filenames.size(); ++i) {
    string fname = input_filenames[i];
    double tm = read_time_stamp(fname);
    if (tm < t) {
      cerr << "ERROR: flux files not in order for files "
           << "'" << input_filenames[i-1] << "', "
           << "'" << fname << endl;
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
    grid_times.push_back(tm);
    t= tm;
  }
}

/**
* @brief   Reads an extraction radius from a single flux file
*
* The extraction radius is in the 5th line:
* # Extraction radius [cm]: R= 349828765.9436025
*/
double
read_extraction_radius(const std::string & filename) {
  using namespace std;
  ifstream infile;
  string line;

  // attempt to open the file
  infile.open(filename.c_str());
  if(!infile) {
    cerr << "ERROR: Unable to open file '" << filename << "'" << endl;
    exit(1);
  }

  // read 5th line
  for(int ln = 1; ln<=5; ++ln) {
    std::getline(infile, line);
  }
  infile.close();

  size_t eqpos = line.find("R=");
  if (eqpos == string::npos) {
    cerr << "ERROR: cannot find time stamp in 5th line of '"
         << filename << "'" << endl;
    exit(1);
  }
  istringstream iss(line.substr(eqpos + 2));
  double R_ext = 0.0;
  iss >> R_ext;
  return R_ext;

} // read_extraction_radius

/**
* @brief   Reads spherical grid from a file
*
* Expects a file in ASCII format (gnuplot 2D data format),
* with several lines of comments/ metadata in the header
* (starting with '#' symbol). The data is organized in several
* columns (at least three), separated by spaces, and in blocks,
* separateb by an empty line:
*
* -- >>> flux input file example >>> ---------------------------
* # commment comment
* # metadata
* # 1:theta 2:phi      3:rho[g/cm3]   4:v_r[c]
* 0.000     0.000      0.000e+00      0.000e+00
* 0.000     0.100      0.000e+00      0.000e+00
* 0.000     0.200      0.000e+00      0.000e+00
* 0.000     0.300      0.000e+00      0.000e+00
*
* 1.000     0.000      0.000e+00      0.000e+00
* 1.000     0.100      0.000e+00      0.000e+00
* 1.000     0.200      0.000e+00      0.000e+00
* 1.000     0.300      0.000e+00      0.000e+00
*
* 2.000     0.000      0.000e+00      0.000e+00
* 2.000     0.100      0.000e+00      0.000e+00
* 2.000     0.200      0.000e+00      0.000e+00
* 2.000     0.300      0.000e+00      0.000e+00
* -- <<< -------------------------------------------------------
*
* Returns: a pair [Ntheta, Nphi] of dimensions
*
*/
std::pair<size_t, size_t>
read_spherical_grid_dimensions(const std::string & filename) {
  using namespace std;
  ifstream infile;
  string line;

  // attempt to open the file
  infile.open(filename.c_str());
  if(!infile) {
    cerr << "ERROR: Unable to open file '" << filename << "'" << endl;
    exit(1);
  }

  // skip the header or blank lines
  double theta = -1.0;
  double phi = -1.0;

  size_t N_theta, N_phi;
  N_theta = N_phi = 0;
  for(int ln = 1; std::getline(infile, line); ++ln) {

    // skip comments (lines starting with '#' at any position)
    // and blank lines
    bool is_blank = true, is_comment = false;
    for(size_t i = 0; i < line.length(); i++) {
      char c = line[i];
      is_comment = (c == '#');
      is_blank = (c == ' ' || c == '\t');
      if(is_comment or not is_blank)
        break;
    }
    if(is_comment or is_blank)
      continue;

    // read two values from line, add to phi/theta grids if new
    istringstream iss(line);
    double theta_next, phi_next;
    iss >> theta_next;
    iss >> phi_next;
    if (theta_next > theta) {
      theta = theta_next;
      N_theta++;
    }
    if (phi_next > phi) {
      phi = phi_next;
      N_phi++;
    }

  }
  infile.close();

  return {N_theta, N_phi};

} // read_spherical_grid_dimensions()

/**
* @brief   Reads the density and velocity from a single flux file
*
* See flux input file format in 'read_spherical_grid' function
* Parameters:
*  - filename:   file to read
*  - it:         time index in data arrays where to store the data
*  - all_vars:   read all variables (otherwise, only rho, v and theta)
*/
void
read_single_snap(const std::string & filename,
    const int it, const bool all_vars) {
  using namespace std;
  ifstream infile;
  string line;

  // attempt to open the file
  infile.open(filename.c_str());
  if(!infile) {
    cerr << "ERROR: Unable to open file '" << filename << "'" << endl;
    exit(1);
  }

  // skip the header or blank lines
  double theta = -1.0;
  double phi = -1.0;
  int n = 0, ith, jphi;
  for(int ln = 1; std::getline(infile, line); ++ln) {

    // skip comments (lines starting with '#' at any position)
    // and blank lines
    bool is_blank = true, is_comment = false;
    for(size_t i = 0; i < line.length(); i++) {
      char c = line[i];
      is_comment = (c == '#');
      is_blank = (c == ' ' || c == '\t');
      if(is_comment or not is_blank)
        break;
    }
    if(is_comment or is_blank)
      continue;

    ith  = n / INFLX_NPHI;
    jphi = n % INFLX_NPHI;

    // read theta, phi, rho and vr
    auto & gp = grid3d_data[IND3(it,ith,jphi)]; // gp - grid point
    istringstream iss(line);
    double phi; // dummy
    iss >> grid2d_theta[IND2(it,ith)] >> phi >> gp.rho >> gp.vr;
    gp.vr *= C_LIGHT_CGS;

    if (all_vars) {
      iss >> gp.vth >> gp.vphi >> gp.uint >> gp.pres >> gp.temp >> gp.ye;
      gp.vth  *= C_LIGHT_CGS;
      gp.vphi *= C_LIGHT_CGS;
    }
    ++n;

  }
  infile.close();

  // shift the theta array to span from 0 to PI-dth:
  size_t ij = IND2(it,INFLX_NTHETA-1);
  for (ith=INFLX_NTHETA-1; ith>0; --ith, --ij) {
    grid2d_theta[ij] *= 0.5;
    grid2d_theta[ij] += 0.5*grid2d_theta[ij-1];
  }
  grid2d_theta[IND2(it,0)] = 0.0;

  // fill array dtheta:
  ij = IND2(it,1);
  for (ith=0; ith<INFLX_NTHETA-1; ++ith,++ij) {
    grid2d_dth[ij] = grid2d_theta[ij+1] - grid2d_theta[ij];
  }
  ij = IND2(it,INFLX_NTHETA-1);
  grid2d_dth[ij] = M_PI - grid2d_theta[ij];
  grid2d_dth[IND2(it,0)] = grid2d_dth[ij];

} // read_single_snap

/**
* @brief   Integrates the ejected mass over all timesteps
*/
double
compute_total_mass(const double flux_velocity) {
  using namespace std;
  double mass = 0.0;
  const double dphi = 2.0*M_PI/(double)INFLX_NPHI;

  for (int it=1; it<INFLX_NT; ++it) {
    double dt = grid_times[it] - grid_times[it-1];
    double R = extraction_radius;
    if (flux_velocity > 0)
       R += flux_velocity*C_LIGHT_CGS*grid_times[it];
    double d3 = R*dphi;
    for (int ith = 0; ith < INFLX_NTHETA; ++ith) {
      double d2 = R*grid2d_dth[IND2(it,ith)];
      double sin_th = sin(grid2d_theta[IND2(it,ith)]);
      for (int jphi = 0; jphi < INFLX_NPHI; ++jphi) {
        auto gp = grid3d_data[IND3(it,ith,jphi)];
        double d1;
        if (flux_velocity > 0)
            d1 = C_LIGHT_CGS*flux_velocity*dt;
        else
            d1 = (gp.vr > 0) ? gp.vr*dt : 0.0;
        mass += gp.rho*d1*d2*d3*sin_th/M_SUN_CGS;
        grid3d_cumulative_mass[IND3(it-1,ith,jphi)] = mass;
       }
    }
    grid1d_cumulative_mass[it-1] = mass;
  }
  return mass;

} // compute_total_mass



/**
* @brief   Outputs interpolated value for grid3d_data
*
* VS:  template parameter must be a 'vector space', with
*      the addition and multiplication by scalar operations
*/
grid_data_point_t
linear_interpolator(const double tm, const double theta,
    const double phi) {
  const size_t it  = interp::get_index(tm, grid_times);
  double * theta_it = grid2d_theta.data() + it*INFLX_NTHETA;
  double * dth_it = grid2d_dth.data() + it*INFLX_NTHETA;
  const size_t jth = interp::get_index(theta, theta_it, INFLX_NTHETA);
  const double dphi = 2.*M_PI/(double)INFLX_NPHI;
  const size_t kphi = int(phi/dphi);

  grid_data_point_t retval;
  if (0 <= it && it < INFLX_NT-1) { // otherwise, return 0

    const size_t
      it1 = it + 1,
      jth1 = jth + 1,
      kphi1 = kphi + 1;

    const double
      theta_i = theta_it[jth],
      phi_i = kphi*dphi,
      tm_i = grid_times[it];

    const double
      f1 = (tm - tm_i)/(grid_times[it1] - tm_i),
      f0 = 1. - f1;

    const double
      g1 = (theta - theta_i)/dth_it[jth],
      g0 = 1. - g1;

    const double
      h1 = (phi - phi_i)/dphi,
      h0 = 1. - h1;

    grid_data_point_t
      x000 = grid3d_data[IND3(it,jth,kphi)],
      x001 = grid3d_data[IND3(it,jth,kphi1)],
      x010 = grid3d_data[IND3(it,jth1,kphi)],
      x011 = grid3d_data[IND3(it,jth1,kphi1)],
      x100 = grid3d_data[IND3(it1,jth,kphi)],
      x101 = grid3d_data[IND3(it1,jth,kphi1)],
      x110 = grid3d_data[IND3(it1,jth1,kphi)],
      x111 = grid3d_data[IND3(it1,jth1,kphi1)];

    retval = f0*g0*h0*x000
           + f0*g0*h1*x001
           + f0*g1*h0*x010
           + f0*g1*h1*x011
           + f1*g0*h0*x100
           + f1*g0*h1*x101
           + f1*g1*h0*x110
           + f1*g1*h1*x111;

/*
if (retval.rho < 0) {
  using namespace std;
  log_one(error) << "internal: negative density!" << endl;
  cout << "negative density ("<< retval.rho << ")at:" << endl;
  cout << " - t     = " << tm    << ", t_i     = " << tm_i << endl;
  cout << " - theta = " << theta << ", theta_i = " << theta_i << endl;
  cout << " - phi   = " << phi   << ", phi_i   = " << phi_i << endl;
  cout << " - {it, jth, kphi} = " << it <<","<< jth<<","<< kphi << endl;
  cout << "x000: " << x000.rho << endl;
  cout << "x001: " << x001.rho << endl;
  cout << "x010: " << x010.rho << endl;
  cout << "x011: " << x011.rho << endl;
  cout << "x100: " << x100.rho << endl;
  cout << "x101: " << x101.rho << endl;
  cout << "x110: " << x110.rho << endl;
  cout << "x111: " << x111.rho << endl;
  exit (0);
}
*/

  }

  return retval;
}

grid_data_point_t
surface_flux(const double tm, const double theta,
    const double phi) {
  const size_t it  = interp::get_index(tm, grid_times);
  double * theta_it = grid2d_theta.data() + it*INFLX_NTHETA;
  double * dth_it = grid2d_dth.data() + it*INFLX_NTHETA;
  const size_t jth = interp::get_index(theta, theta_it, INFLX_NTHETA);
  const double dphi = 2.*M_PI/(double)INFLX_NPHI;
  const size_t kphi = int(phi/dphi);

  grid_data_point_t retval;
  if (0 <= it && it < INFLX_NT-1) { // otherwise, return 0

    const size_t
      it1 = it + 1,
      jth1 = jth + 1,
      kphi1 = kphi + 1;

    const double
      theta_i = theta_it[jth],
      phi_i = kphi*dphi,
      tm_i = grid_times[it];

    const double
      f1 = (tm - tm_i)/(grid_times[it1] - tm_i),
      f0 = 1. - f1;

    const double
      g1 = (theta - theta_i)/dth_it[jth],
      g0 = 1. - g1;

    const double
      h1 = (phi - phi_i)/dphi,
      h0 = 1. - h1;

    grid_data_point_t
      x000 = grid3d_data[IND3(it,jth,kphi)],
      x001 = grid3d_data[IND3(it,jth,kphi1)],
      x010 = grid3d_data[IND3(it,jth1,kphi)],
      x011 = grid3d_data[IND3(it,jth1,kphi1)],
      x100 = grid3d_data[IND3(it1,jth,kphi)],
      x101 = grid3d_data[IND3(it1,jth,kphi1)],
      x110 = grid3d_data[IND3(it1,jth1,kphi)],
      x111 = grid3d_data[IND3(it1,jth1,kphi1)];

    retval = f0*g0*h0*x000
           + f0*g0*h1*x001
           + f0*g1*h0*x010
           + f0*g1*h1*x011
           + f1*g0*h0*x100
           + f1*g0*h1*x101
           + f1*g1*h0*x110
           + f1*g1*h1*x111;

/*
if (retval.rho < 0) {
  using namespace std;
  log_one(error) << "internal: negative density!" << endl;
  cout << "negative density ("<< retval.rho << ")at:" << endl;
  cout << " - t     = " << tm    << ", t_i     = " << tm_i << endl;
  cout << " - theta = " << theta << ", theta_i = " << theta_i << endl;
  cout << " - phi   = " << phi   << ", phi_i   = " << phi_i << endl;
  cout << " - {it, jth, kphi} = " << it <<","<< jth<<","<< kphi << endl;
  cout << "x000: " << x000.rho << endl;
  cout << "x001: " << x001.rho << endl;
  cout << "x010: " << x010.rho << endl;
  cout << "x011: " << x011.rho << endl;
  cout << "x100: " << x100.rho << endl;
  cout << "x101: " << x101.rho << endl;
  cout << "x110: " << x110.rho << endl;
  cout << "x111: " << x111.rho << endl;
  exit (0);
}
*/

  }

  return retval;
}

/**
* @brief   Initial scan of the flux data and parameter setup
*
*/
void
init_read_ascii_flux_files() {
  using namespace std;
  using namespace param;
  string line;

  log_one(info) << "reading flux files at '"
                << input_flux_files << "'" << endl;
  glob_input_filenames(input_flux_files);
  sort(input_filenames.begin(), input_filenames.end());
  read_time_stamps();

  // consistency check: see that all extraction radii are identical
  extraction_radius = read_extraction_radius(input_filenames[0]);
  for(auto fname : input_filenames) {
    double R_ext = read_extraction_radius(fname);
    mpi_assert(R_ext == extraction_radius);
  }
  log_one(info) << "extraction radius: "
                << extraction_radius << " [cm]" << endl;

  // set grid size
  INFLX_NT = grid_times.size();
  auto [Nth, Nph] = read_spherical_grid_dimensions(input_filenames[0]);
  INFLX_NTHETA = Nth;
  INFLX_NPHI = Nph;

  // resize data arrays
  grid2d_theta.resize(INFLX_NT*INFLX_NTHETA);
  grid2d_dth.resize(INFLX_NT*INFLX_NTHETA);
  grid3d_data.resize(INFLX_NT*INFLX_NPHI*INFLX_NTHETA);
  grid3d_cumulative_mass.resize(INFLX_NT*INFLX_NPHI*INFLX_NTHETA);
  grid1d_cumulative_mass.resize(INFLX_NT);

  // read all the snapshots
  for (int it=0; it<INFLX_NT; ++it)
    read_single_snap(input_filenames[it], it, true);

  total_ejecta_mass = compute_total_mass(-1);

  log_one(info) << "total mass of the injected flux: "
                << total_ejecta_mass << " [Msun]" << endl;

/*
// output cumulative mass and mass loss rate as a function of time
// TODO: output by request in a user-specified output file
for (int i = 1; i<INFLX_NT-1; ++i) {
  double t = 0.5*(grid_times[i] + grid_times[i-1]);
  double dt = grid_times[i] - grid_times[i-1];
  double m1 = grid1d_cumulative_mass[i-1];
  double m2 = grid1d_cumulative_mass[i];
  printf("%12.5e  %12.5e  %12.5e\n", t, m2, (m2-m1)/dt);
}
*/

//cout << "total mass: " << (mass/M_SUN_CGS) << endl;
//auto x = linear_interpolator(0.3, M_PI/2., M_PI);
//cout << "density: " << x.rho << endl;
//exit(0);
} // init_read_ascii_flux_files

/**
* @brief   Reads the HDF5 flux file (which is actually a ballistically-expanded
*          density)
*
*/
void
init_read_hdf5_flux_file() {
   //step 0: open file
   hid_t file_id = h5aux::H5P_openFile(param::input_flux_files, H5F_ACC_RDONLY);
   //step 1: read meta data in file, group density
   hsize_t dims[3];
   int ndims;
   h5aux::H5D_getDimensions(file_id, "density", &ndims, dims);

   INFLX_NTHETA = dims[0];
   INFLX_NPHI = dims[1];
   INFLX_NT = dims[2];
   log_one(info) << "Dimensions of the 'density' dataset: ["
             << "Ntheta = " << INFLX_NTHETA <<", "
             << "Nphi = " << INFLX_NPHI <<", "
             << "Nr = " << INFLX_NT << "]"<< std::endl;


   //step 2: read coordinate grid data
   grid_times.resize(INFLX_NT);
   h5aux::H5D_readDataset(file_id, "r", &(grid_times[0]));

   extraction_radius = param::sphere_radius; // set variable extraciton radius
   //step 2a: convert radii into times
   for(int ir=0; ir<INFLX_NT; ir++) {
       grid_times[ir] = (grid_times[ir] - extraction_radius)
                        /(param::flow_velocity*C_LIGHT_CGS);
   }

   std::vector<double> grid_theta(INFLX_NTHETA);  // 1D grid of theta: varies with t!
   h5aux::H5D_readDataset(file_id, "theta",&(grid_theta[0]));

   //step 3: allocate memory for density
   size_t N_total = INFLX_NTHETA*INFLX_NPHI*INFLX_NT;
   std::vector<double> rho_tmp(N_total);
   std::vector<double> p_tmp(N_total);
   std::vector<double> ie_tmp(N_total);
   std::vector<double> temp_tmp(N_total);
   std::vector<double> ye_tmp(N_total);
   std::vector<double> vr_tmp(N_total);
   std::vector<double> vt_tmp(N_total);
   std::vector<double> vp_tmp(N_total);

   // step 4: read in data into temporary arrays
   h5aux::H5D_read3DDataset(file_id, "density",&(rho_tmp[0]));
   h5aux::H5D_read3DDataset(file_id, "pressure",&(p_tmp[0]));
   h5aux::H5D_read3DDataset(file_id, "int_energy",&(ie_tmp[0]));
   h5aux::H5D_read3DDataset(file_id, "temperature",&(temp_tmp[0]));
   h5aux::H5D_read3DDataset(file_id, "y_e",&(ye_tmp[0]));
   h5aux::H5D_read3DDataset(file_id, "radial_vel",&(vr_tmp[0]));
   h5aux::H5D_read3DDataset(file_id, "theta_vel",&(vt_tmp[0]));
   h5aux::H5D_read3DDataset(file_id, "phi_vel",&(vp_tmp[0]));
   H5Fclose(file_id);

   // step 5: populate the grid points with data read in from file
   // 5a. shift the theta array to span from 0 to PI - dtheta[last]:
   size_t ij = IND2(0,INFLX_NTHETA-1);
   for (int ith=INFLX_NTHETA-1; ith>0; --ith) {
       grid_theta[ith] = 0.5*(grid_theta[ith] + grid_theta[ith-1]);
   }
   grid_theta[0] = 0.0;

   // 5b. compute dtheta
   std::vector<double> grid_dth(INFLX_NTHETA);  // 1D grid of theta: varies with t!
   for (int ith=0; ith<INFLX_NTHETA-1; ++ith) {
       grid_dth[ith] = grid_theta[ith+1] - grid_theta[ith];
   }
   grid_dth[INFLX_NTHETA-1] = M_PI - grid_theta[INFLX_NTHETA-1];
   grid_dth[0] = grid_dth[INFLX_NTHETA-1];

   // 5c. resize 2D coordinate arrays theta and dth and fill them with values (TODO: this is time-independent!!!)
   grid2d_theta.resize(INFLX_NT*INFLX_NTHETA);
   grid2d_dth.resize(INFLX_NT*INFLX_NTHETA);

   for (int it=0; it<INFLX_NT; it++) for (int ith=0; ith<INFLX_NTHETA; ++ith) {
       int ij = IND2(it,ith);
       grid2d_theta[ij] = grid_theta[ith];
       grid2d_dth[ij]   = grid_dth[ith];
   }


   // 6. copy 3D data from temporary arrays into the influx::grid3d_data
   grid3d_data.resize(N_total);
   for (int kth = 0; kth < INFLX_NTHETA; kth++)
   for (int ir = 0; ir < INFLX_NT; ir++)
   for (int jph = 0; jph < INFLX_NPHI; jph++) {
       int ijk_from = ir + INFLX_NT*(jph + INFLX_NPHI*kth);
       int ijk_to   = IND3(ir,kth,jph);
       auto & gp = grid3d_data[ijk_to];

       gp.rho  = rho_tmp[ijk_from];
       gp.pres = p_tmp[ijk_from];
       gp.uint = ie_tmp[ijk_from];
       gp.temp = temp_tmp[ijk_from];
       gp.ye   = ye_tmp[ijk_from];
       gp.vr   = vr_tmp[ijk_from]; // assumes that velocities are in CGS units
       gp.vth  = vt_tmp[ijk_from];
       gp.vphi = vp_tmp[ijk_from];
   }

   // 7. call compute total mass to populate cumulative mass arrays
   grid3d_cumulative_mass.resize(N_total);
   grid1d_cumulative_mass.resize(INFLX_NT);

   // NOTE: we supply "flow_velocity" parameter to indicate that it should
   // be used when computing the total mass instead of the local v_r (for
   // unfolded fluxes where the local vr doesn't match the unfolding velocity)
   total_ejecta_mass = compute_total_mass(param::flow_velocity);
   log_one(info) << "total mass of the injected flux: "
                 << total_ejecta_mass << " [Msun]" << std::endl;

   return;

} // init_read_hdf5_flux_file()

/**
* Lid of the inflow boundary (lid_method = yes, see params.h): the interior
* r < R_b at the end of the flux t_L, from the group "lid" of the HDF5 flux
* file (written by tools/make_flux_file.py --lid), with the attributes "time"
* (t_L [s], on the clock of the flux file) and "extraction_radius" (R_b [cm]).
* The 3D datasets have the shape (Ntheta, Nphi, Nr), velocities in units of c,
* on the radial grid "r" [cm] and the cell centers theta_j = (j + 1/2) pi/Ntheta,
* phi_k = (k + 1/2) 2 pi/Nphi. The interpolation is trilinear: constant beyond
* the outermost nodes in r and theta, periodic in phi.
*/
static double lid_time = -1.0;              // t_L [s]; < 0: no lid data
static double lid_extraction_radius = 0.0;  // R_b of the lid [cm]
static bool lid_applied = false;            // set when the lid is applied
static std::vector<double> lid_r, lid_theta;
static size_t LID_NR = 0, LID_NTHETA = 0, LID_NPHI = 0;
static std::vector<grid_data_point_t> lid_data;

inline size_t
lid_index(const size_t ir, const size_t jth, const size_t kphi) {
  return kphi + LID_NPHI*(jth + LID_NTHETA*ir);
}

/**
* @brief   Reads a scalar double attribute of an HDF5 object
*/
inline double
read_double_attribute(const hid_t file_id, const char * obj, const char * name) {
  double val = 0.0;
  const hid_t attr = H5Aopen_by_name(file_id, obj, name, H5P_DEFAULT, H5P_DEFAULT);
  if (attr < 0 or H5Aread(attr, H5T_NATIVE_DOUBLE, &val) < 0) {
    log_one(error) << "cannot read the attribute '" << name << "' of '"
                   << obj << "'" << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
  H5Aclose(attr);
  return val;
}

/**
* @brief   Mass [g] of the lid data: trapezoidal rule in r, the cell values
*          in theta and phi (solid angle of the cell j: cos(j pi/Ntheta) -
*          cos((j+1) pi/Ntheta), exact for a spherically symmetric profile)
*/
double
lid_mass() {
  const double dphi = 2.*M_PI/LID_NPHI;
  double mass = 0.0;
  for (size_t ir = 1; ir < LID_NR; ++ir) {
    const double r0 = lid_r[ir-1], r1 = lid_r[ir];
    for (size_t jth = 0; jth < LID_NTHETA; ++jth) {
      const double dmu = cos(jth*M_PI/LID_NTHETA) - cos((jth + 1)*M_PI/LID_NTHETA);
      for (size_t kphi = 0; kphi < LID_NPHI; ++kphi)
        mass += 0.5*(r0*r0*lid_data[lid_index(ir-1,jth,kphi)].rho
                   + r1*r1*lid_data[lid_index(ir,jth,kphi)].rho)
              * (r1 - r0)*dmu*dphi;
    }
  }
  return mass;
}

/**
* @brief   Reads the group "lid" of the HDF5 flux file fname
*/
void
read_lid(const char * fname) {
  hid_t file_id = h5aux::H5P_openFile(fname, H5F_ACC_RDONLY);
  if (H5Lexists(file_id, "lid", H5P_DEFAULT) <= 0) {
    log_one(error) << "no group 'lid' in the flux file '" << fname
                   << "' (make_flux_file.py --lid)" << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
  lid_time = read_double_attribute(file_id, "lid", "time");
  lid_extraction_radius = read_double_attribute(file_id, "lid", "extraction_radius");

  hsize_t dims[3];
  int ndims;
  h5aux::H5D_getDimensions(file_id, "lid/density", &ndims, dims);
  LID_NTHETA = dims[0];
  LID_NPHI = dims[1];
  LID_NR = dims[2];
  if (ndims != 3 or LID_NR < 2 or LID_NTHETA < 1 or LID_NPHI < 1) {
    log_one(error) << "lid: invalid dimensions of 'lid/density'" << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
  lid_r.resize(LID_NR);
  lid_theta.resize(LID_NTHETA);
  h5aux::H5D_readDataset(file_id, "lid/r", lid_r.data());
  h5aux::H5D_readDataset(file_id, "lid/theta", lid_theta.data());

  const size_t N = LID_NR*LID_NTHETA*LID_NPHI;
  std::vector<double> rho(N), p(N), ie(N), temp(N), ye(N), vr(N), vt(N), vp(N);
  h5aux::H5D_read3DDataset(file_id, "lid/density", rho.data());
  h5aux::H5D_read3DDataset(file_id, "lid/pressure", p.data());
  h5aux::H5D_read3DDataset(file_id, "lid/int_energy", ie.data());
  h5aux::H5D_read3DDataset(file_id, "lid/temperature", temp.data());
  h5aux::H5D_read3DDataset(file_id, "lid/y_e", ye.data());
  h5aux::H5D_read3DDataset(file_id, "lid/radial_vel", vr.data());
  h5aux::H5D_read3DDataset(file_id, "lid/theta_vel", vt.data());
  h5aux::H5D_read3DDataset(file_id, "lid/phi_vel", vp.data());
  H5Fclose(file_id);

  lid_data.resize(N);
  for (size_t jth = 0; jth < LID_NTHETA; ++jth)
  for (size_t kphi = 0; kphi < LID_NPHI; ++kphi)
  for (size_t ir = 0; ir < LID_NR; ++ir) {
    const size_t from = ir + LID_NR*(kphi + LID_NPHI*jth);
    auto & gp = lid_data[lid_index(ir,jth,kphi)];
    gp.rho  = rho[from];
    gp.pres = p[from];
    gp.uint = ie[from];
    gp.temp = temp[from];
    gp.ye   = ye[from];
    gp.vr   = vr[from];
    gp.vth  = vt[from];
    gp.vphi = vp[from];
  }

  log_one(info) << "lid: t_L = " << lid_time << " s, R_b = "
                << lid_extraction_radius << " cm, (Ntheta, Nphi, Nr) = ("
                << LID_NTHETA << ", " << LID_NPHI << ", " << LID_NR
                << "), mass " << lid_mass()/M_SUN_CGS << " [Msun]" << std::endl;
}

/**
* @brief   Interpolates the lid data at (r, theta, phi)
*/
grid_data_point_t
lid_interpolator(const double r, const double theta, const double phi) {
  // bracket x in the nodes v[0..n-1] (clamped): v[i] <= x <= v[i+1], weight f
  auto bracket = [](const double x, const std::vector<double> & v,
                    size_t & i, double & f) {
    const size_t n = v.size();
    if (n == 1 or x <= v[0]) { i = 0; f = 0.0; return; }
    if (x >= v[n-1]) { i = n - 2; f = 1.0; return; }
    i = interp::get_index(x, v);
    if (i > n - 2) i = n - 2;
    f = (x - v[i])/(v[i+1] - v[i]);
  };
  size_t ir, jth;
  double f1, g1;
  bracket(r, lid_r, ir, f1);
  bracket(theta, lid_theta, jth, g1);
  const size_t ir1 = std::min(ir + 1, LID_NR - 1),
              jth1 = std::min(jth + 1, LID_NTHETA - 1);

  const double dphi = 2.*M_PI/LID_NPHI;
  double ph = fmod(phi, 2.*M_PI);
  if (ph < 0) ph += 2.*M_PI;
  const double u = ph/dphi - 0.5;
  const double kf = floor(u), h1 = u - kf;
  const size_t kphi = ((long)kf % (long)LID_NPHI + LID_NPHI) % LID_NPHI,
              kphi1 = (kphi + 1) % LID_NPHI;

  const double f0 = 1. - f1, g0 = 1. - g1, h0 = 1. - h1;
  return f0*g0*h0*lid_data[lid_index(ir, jth, kphi)]
       + f0*g0*h1*lid_data[lid_index(ir, jth, kphi1)]
       + f0*g1*h0*lid_data[lid_index(ir, jth1,kphi)]
       + f0*g1*h1*lid_data[lid_index(ir, jth1,kphi1)]
       + f1*g0*h0*lid_data[lid_index(ir1,jth, kphi)]
       + f1*g0*h1*lid_data[lid_index(ir1,jth, kphi1)]
       + f1*g1*h0*lid_data[lid_index(ir1,jth1,kphi)]
       + f1*g1*h1*lid_data[lid_index(ir1,jth1,kphi1)];
}

/**
* @brief   A relaxed lid particle at rp, r = |rp| < R_b, direction n, leaves
*          the lid through R_b with the constant speed w = v_r of the lid
*          data at (R_b, n), at the time t_L + (R_b - r)/w. This defines its
*          INACTIVE worldline in the evolution (kn_ejecta_inversion) and its
*          place in the unfolded flux, r_rel = R_b + flow_velocity c t_exit,
*          as a STATIC wall of the flux relaxation (lid_outer_wall_file).
*          Lid particles at r >= R_b, in the rim of the lid relaxation, are
*          cut: then it returns false.
*/
struct lid_particle_t {
  point_t n;            // unit radial vector
  double r, w;          // radius [cm], exit speed w [cm/s]
  grid_data_point_t gp; // lid data at r n
  grid_data_point_t gb; // lid data at R_b n
};

bool
lid_particle(const point_t & rp, lid_particle_t & lp) {
  if constexpr (gdimension != 3) {
    log_one(error) << "lid method: only in 3D" << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
    return false;
  }
  else {
  const double R_b = lid_extraction_radius;
  lp.r = flecsph::magnitude(rp);
  if (not (lp.r < R_b)) return false;
  lp.n = (lp.r > 0.) ? point_t(rp/lp.r) : point_t{0., 0., 1.};
  const double theta = acos(std::max(-1., std::min(1., lp.n[2]))),
               phi = atan2(lp.n[1], lp.n[0]);
  lp.gb = lid_interpolator(R_b, theta, phi);
  lp.w = lp.gb.vr*C_LIGHT_CGS;
  if (not (lp.w > 0.)) {
    log_one(error) << "lid: no outflow at R_b (v_r = " << lp.w/C_LIGHT_CGS
                   << " c) at theta = " << theta << ", phi = " << phi
                   << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
  lp.gp = lid_interpolator(lp.r, theta, phi);
  return true;
  }
}

/**
* @brief   Initialize the influx namespace
*
*/
void
init() {
  using namespace param;

  // If the last two characters of the `input_flux_files` is `*.h5`,
  // read a single HDF5 file; otherwise, read bunch of files
  size_t inpflen = strlen(input_flux_files);
  input_flux_unfolded_in_hdf5 = (input_flux_files[inpflen-2] == 'h'
                              && input_flux_files[inpflen-1] == '5');
  if (input_flux_unfolded_in_hdf5) {
      log_one(info) << "reading HDF5 flux file at '"
                << input_flux_files << "'" << std::endl;
      init_read_hdf5_flux_file();
  }
  else {
      log_one(info) << "reading ASCII flux files at '"
                << input_flux_files << "'" << std::endl;
      init_read_ascii_flux_files();
  }

  if (lid_method) {
    if (not input_flux_unfolded_in_hdf5) {
      log_one(error) << "lid_method needs an HDF5 flux file with the group "
                        "'lid'" << std::endl;
      MPI_Abort(MPI_COMM_WORLD, 1);
    }
    if (not adaptive_timestep) { // the timestep lands on t_L
      log_one(error) << "lid_method needs adaptive_timestep" << std::endl;
      MPI_Abort(MPI_COMM_WORLD, 1);
    }
    read_lid(input_flux_files);
    // the lid must close the flux: same R_b, t_L = end of the flux
    const double t_end = grid_times.back();
    if (std::abs(lid_extraction_radius/extraction_radius - 1.) > 1e-8
        or std::abs(lid_time - t_end) > 1e-8*std::abs(t_end)) {
      log_one(error) << "lid: R_b = " << lid_extraction_radius << " cm, t_L = "
                     << lid_time << " s do not match the flux: R_b = "
                     << extraction_radius << " cm, end of the flux "
                     << t_end << " s" << std::endl;
      MPI_Abort(MPI_COMM_WORLD, 1);
    }
  }

  //exit(0); // DEBUG
}

#undef IND3
#undef IND2

} // namespace influx

