#!/usr/bin/env python3
"""
Create an HDF5 flux file (unfolded, spherically symmetric, constant flux
velocity) from a FleCSPH parameter file.

Usage:  make_flux_file.py <parameter-file.par> [--force]

The density is the "shell" profile of include/physics/density_profiles.h
(see doc/shell_profile.ipynb), normalized in the same way as in the ID
generator: rho(r) = rho_initial (r/R)^shell_alpha in the body of the shell,
with R = sphere_radius. Therefore the parameter file must be the one which
describes the shell itself (used for the initial data and relaxation), where
sphere_radius is the OUTER radius of the shell, not the extraction radius.

Parameters used:
  input_flux_files    name of the output file (*.h5), required
  density_profile     must be "shell", required
  sphere_radius       outer radius R of the shell [cm], required
  rho_initial         density normalization [g/cm^3], required
  flow_velocity       radial velocity of the flux [c], required
  eos_type            must be "polytropic", required
  shell_alpha, shell_inner_radius, shell_rim_width,
  shell_inner_rim_width, shell_outer_rim_width
                      geometry of the shell; same defaults as in params.h
  poly_gamma, pressure_initial, initial_abar
                      equation of state; same defaults as in params.h

Thermodynamics follow the polytropic EoS of FleCSPH (eos.h):
  K = pressure_initial / rho_initial^poly_gamma,   P = K rho^poly_gamma,
  eps = int_energy = P / ((poly_gamma - 1) rho)    [erg/g],
  temperature = amu abar (poly_gamma - 1) eps / kB [K].

Layout of the output: 3D datasets with shape (Ntheta, Nphi, Nr) and 1D grids
"theta", "phi", "r" [cm]; velocities are in units of c.
"""
import argparse
import os
import sys

import h5py
import numpy as np

C_LIGHT = 2.99792458e10  # [cm/s]
M_SUN = 1.989e33         # [g]

# grid resolution. The profile is spherically symmetric, so a coarse angular
# grid suffices (Nphi must be even: the C++ reader relies on it at the poles)
NTHETA = 16
NPHI = 16
DR_TARGET = 1.0e6        # radial grid spacing [cm]
NR_MIN_SEGMENT = 20      # minimal number of intervals per rim / body

AMU = 1.66053878e-24     # [g], as in physics/units.h
K_B = 1.3806505e-16      # [erg/K]

# fields which are constant in space
CONSTANTS = {
    "y_e": 0.23,
}

# defaults for the shell geometry, as in include/params.h
DEFAULTS = {
    "shell_alpha": 0.0,
    "shell_inner_radius": 0.2,
    "shell_rim_width": 0.25,
    "shell_inner_rim_width": -1.0,
    "shell_outer_rim_width": -1.0,
    "poly_gamma": 1.4,
    "pressure_initial": 1.0,
    "initial_abar": 12.0,
}


def read_parameter_file(fname):
    """Parse 'name = value  # comment' lines into a dictionary of strings"""
    params = {}
    with open(fname) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            key, value = (s.strip() for s in line.split("=", 1))
            if value[:1] in ('"', "'"):
                value = value[1:].split(value[0], 1)[0]
            else:
                value = value.split("#", 1)[0].strip()
            params[key] = value
    return params


class Shell:
    """Dimensionless shell profile: 0 | parabola | x^alpha | parabola | 0"""

    def __init__(self, h, q1, q2, alpha):
        if h < 0 or q1 < 0 or q2 < 0 or h + q1 > 1 - q2 + 1e-12:
            sys.exit(f"ERROR: invalid shell geometry h={h}, q1={q1}, q2={q2} "
                     "(need h >= 0, q1 >= 0, q2 >= 0, h + q1 + q2 <= 1)")
        self.h, self.q1, self.q2, self.alpha = h, q1, q2, alpha
        a, b = h + q1, 1.0 - q2
        self.a, self.b = a, b
        self.am = self.bm = self.ap = self.bp = 0.0
        if q1 > 0:
            f, df = a**alpha, alpha * a**(alpha - 1)
            self.am = (q1 * df - f) / q1**2
            self.bm = (2 * f - q1 * df) / q1
        if q2 > 0:
            f, df = b**alpha, alpha * b**(alpha - 1)
            self.ap = -(f + q2 * df) / q2**2
            self.bp = -(2 * f + q2 * df) / q2
        if alpha * q1 > 2 * a or alpha * q2 < -2 * b:
            print("WARNING: density is negative inside the rims; "
                  "negative values are set to zero")

    def __call__(self, x):
        rho = np.zeros_like(x)
        inner = (x >= self.h) & (x < self.a)
        body = (x >= self.a) & (x <= self.b)
        outer = (x > self.b) & (x < 1.0)
        s = x[inner] - self.h
        rho[inner] = self.am * s**2 + self.bm * s
        rho[body] = x[body]**self.alpha
        t = x[outer] - 1.0
        rho[outer] = self.ap * t**2 + self.bp * t
        return np.clip(rho, 0.0, None)


def radial_grid(R, shell):
    """Piecewise-uniform grid with nodes exactly at the edges and joints"""
    edges = [shell.h, shell.a, shell.b, 1.0]
    pieces = [np.array([shell.h * R])]
    for x0, x1 in zip(edges[:-1], edges[1:]):
        if x1 - x0 > 1e-12:
            n = max(NR_MIN_SEGMENT, int(np.ceil((x1 - x0) * R / DR_TARGET)))
            pieces.append(np.linspace(x0 * R, x1 * R, n + 1)[1:])
    return np.concatenate(pieces)


def shell_mass(R, rho0, shell, x0, x1, n=20000):
    """Mass [g] between the dimensionless radii x0 and x1"""
    if x1 - x0 <= 1e-12:
        return 0.0
    x = np.linspace(x0, x1, n + 1)
    x = 0.5 * (x[1:] + x[:-1])  # midpoint rule
    return 4 * np.pi * rho0 * R**3 * np.sum(x**2 * shell(x)) * (x1 - x0) / n


def main():
    ap = argparse.ArgumentParser(
        description="Create an HDF5 flux file from a FleCSPH parameter file")
    ap.add_argument("parfile", help="FleCSPH parameter file (*.par)")
    ap.add_argument("-f", "--force", action="store_true",
                    help="overwrite the output file if it exists")
    args = ap.parse_args()

    par = read_parameter_file(args.parfile)
    required = ["input_flux_files", "density_profile", "sphere_radius",
                "rho_initial", "flow_velocity", "eos_type"]
    missing = [k for k in required if k not in par]
    if missing:
        sys.exit(f"ERROR: missing in {args.parfile}: {', '.join(missing)}")
    if par["density_profile"].lower() != "shell":
        sys.exit('ERROR: only density_profile = "shell" is supported')
    if par["eos_type"].lower() != "polytropic":
        sys.exit('ERROR: only eos_type = "polytropic" is supported')

    output = par["input_flux_files"]
    if not output.endswith(".h5"):
        sys.exit("ERROR: input_flux_files must be a single *.h5 file name")
    if os.path.exists(output) and not args.force:
        sys.exit(f"ERROR: {output} exists; use --force to overwrite it")

    def num(key):
        return float(par.get(key, DEFAULTS.get(key)))

    R, rho0, v = num("sphere_radius"), num("rho_initial"), num("flow_velocity")
    if R <= 0 or rho0 <= 0 or v <= 0:
        sys.exit("ERROR: sphere_radius, rho_initial and flow_velocity "
                 "must be positive")
    q = num("shell_rim_width")
    q1, q2 = num("shell_inner_rim_width"), num("shell_outer_rim_width")
    gamma, P0 = num("poly_gamma"), num("pressure_initial")
    if gamma <= 1.0 or P0 <= 0:
        sys.exit("ERROR: need poly_gamma > 1 and pressure_initial > 0")
    K = P0 / rho0**gamma  # polytropic constant, as in FleCSPH
    shell = Shell(num("shell_inner_radius"),
                  q if q1 < 0 else q1,
                  q if q2 < 0 else q2,
                  num("shell_alpha"))

    r = radial_grid(R, shell)
    theta = (np.arange(NTHETA) + 0.5) * np.pi / NTHETA
    phi = (np.arange(NPHI) + 0.5) * 2 * np.pi / NPHI
    shape = (NTHETA, NPHI, r.size)

    x = r / R
    x[0], x[-1] = shell.h, 1.0  # guard against round-off at the edges
    rho = rho0 * shell(x)
    pressure = K * rho**gamma
    eps = K * rho**(gamma - 1) / (gamma - 1)
    fields = {
        "density": rho,
        "pressure": pressure,
        "int_energy": eps,
        "eps": eps,
        "temperature": AMU * num("initial_abar") * (gamma - 1) * eps / K_B,
        "radial_vel": np.full(r.size, v),
        "theta_vel": np.zeros(r.size),
        "phi_vel": np.zeros(r.size),
    }
    fields.update({k: np.full(r.size, c) for k, c in CONSTANTS.items()})

    with h5py.File(output, "w") as f:
        f.create_dataset("r", data=r)
        f.create_dataset("theta", data=theta)
        f.create_dataset("phi", data=phi)
        for name, profile in fields.items():
            f.create_dataset(name, data=np.broadcast_to(profile, shape))

    masses = [shell_mass(R, rho0, shell, x0, x1) / M_SUN for x0, x1 in
              [(shell.h, shell.a), (shell.a, shell.b), (shell.b, 1.0)]]
    R_b, R_max = shell.a * R, shell.b * R
    print(f"written: {output}  (Ntheta, Nphi, Nr) = {shape}")
    print(f"  hole radius           : {shell.h * R:.7e} cm")
    print(f"  body (r^alpha)        : {R_b:.7e} .. {R_max:.7e} cm")
    print(f"  outer radius          : {R:.7e} cm")
    if shell.a > 0:
        print(f"  density at inner joint: {rho0 * shell.a**shell.alpha:.6g}"
              " g/cm^3")
        print(f"  pressure at inner joint: {K * (rho0 * shell.a**shell.alpha)**gamma:.6g}"
              " erg/cm^3")
    print(f"  EoS: polytropic, gamma = {gamma:g}, K = {K:.6g} (cgs), "
          f"P/rho = {P0 / rho0:.6g} cm^2/s^2 at rho_initial")
    print(f"  flux duration of body : {(R_max - R_b) / (v * C_LIGHT):.6g} s")
    print("  mass [Msun]           : inner rim {:.6g}, body {:.6g}, "
          "outer rim {:.6g}, total {:.6g}".format(*masses, sum(masses)))
    print("For inversion/evolution, sphere_radius there should be the "
          f"extraction radius, {R_b:.7e} cm")


if __name__ == "__main__":
    main()
