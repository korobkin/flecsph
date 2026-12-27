#!/usr/bin/env python3
"""
Create an HDF5 flux file (unfolded, spherically symmetric, constant flux
velocity) from a FleCSPH parameter file.

Usage:  make_flux_file.py <parameter-file.par> [--lid <lid-parameter-file.par>] [--force]

The density is the "shell" profile of include/physics/density_profiles.h
(see doc/shell_profile.ipynb), normalized in the same way as in the ID
generator: rho(r) = rho_initial (r/R)^shell_alpha in the body of the shell,
with R = sphere_radius. Therefore the parameter file must be the one which
describes the shell itself (used for the initial data and relaxation), where
sphere_radius is the OUTER radius of the shell, not the extraction radius.

Parameters used:
  input_flux_files    name of the output file (*.h5), required
  density_profile     "shell", "parker_shell" or "from_file" (see below)
  input_density_file  1D table (*.dat), required for "from_file"
  sphere_radius       outer radius R of the shell [cm], required
  rho_initial         density normalization [g/cm^3], required
  flow_velocity       radial velocity of the flux [c], required
  eos_type            must be "polytropic", required
  shell_alpha, shell_inner_radius, shell_rim_width,
  shell_inner_rim_width, shell_outer_rim_width
                      geometry of the shell; same defaults as in params.h
  poly_gamma, pressure_initial, initial_abar
                      equation of state; same defaults as in params.h
  parker_extent_over_sonic, gravitational_constant, extforce_central_mass
                      Parker segment of "parker_shell"; defaults as in params.h

density_profile = "parker_shell" is the "shell" profile with the inner rim
replaced by an inverted isothermal Parker-wind segment and a parabolic buffer
(see rho_parker_shell_density in density_profiles.h): the extraction radius is
R_b = (h + q1) R, the wind segment extends to R_p = parker_extent_over_sonic
r_c, with r_c = G M/(2 v_c^2), G = gravitational_constant,
M = extforce_central_mass and v_c^2 = pressure_initial/rho_initial. Below R_b,
the radial velocity is the Parker velocity at the inverted radius R_b^2/r.

Alternatively, density_profile = "from_file" with input_density_file = a 1D
table (*.dat) as read by FleCSPH (density_profiles.h): columns
  1:x = r/R  2:rho  3:m  4:drho/dx  [5:v_r/c]
normalized to unit mass. The physical density is rho_initial*rho/max(rho),
i.e. rho_initial is the maximal density (as in FleCSPH for a 1D table). The
optional 5th column gives the radial velocity [c]; without it, v_r is
flow_velocity everywhere. The radial grid of the flux file is the grid of
the table, so a node at the extraction radius has to be in the table. This
is used for the relaxation profile with an inverted Parker-wind segment
(notebooks/density_inversion_parker_wind.ipynb), where v_r below the
extraction radius is the Parker velocity at the inverted radius.

Thermodynamics follow the polytropic EoS of FleCSPH (eos.h):
  K = pressure_initial / rho_initial^poly_gamma,   P = K rho^poly_gamma,
  eps = int_energy = P / ((poly_gamma - 1) rho)    [erg/g],
  temperature = amu abar (poly_gamma - 1) eps / kB [K].

Layout of the output: 3D datasets with shape (Ntheta, Nphi, Nr) and 1D grids
"theta", "phi", "r" [cm]; velocities are in units of c.

Lid (--lid, for lid_method = yes): the flux ends at the lid time t_L, and the
interior r < R_b at t_L is written to the group "lid", with the same angular
grid and dataset names as the flux, the radial grid "r" [cm] of the physical
radius inside R_b, and the attributes
  time               t_L = (R - R_b)/(flow_velocity c) [s]: the end of the
                     flux, on the clock of the flux file (zero at the start
                     of the evolution); R = sphere_radius
  extraction_radius  R_b [cm]
The lid parameter file is the one of the interior (lid) relaxation, which is
done in a sphere with an outer rim beyond R_b (no wall at R_b; the particles
beyond R_b are cut in the inversion):
  density_profile     "from_file", required
  input_density_file  1D table of the interior at t_L with the rim, x =
                      r/sphere_radius, with the radial velocity [c] in column
                      5 and a node at x = 1 - q (required; made by
                      add_outer_rim_to_density_profile.py)
  sphere_radius       outer radius of the rim R_b/(1 - q) [cm], required
  shell_outer_rim_width
                      the rim width q in units of sphere_radius, or
                      shell_rim_width if it is not set; one is required
  rho_initial         maximal density of the table [g/cm^3], required
  eos_type, poly_gamma, pressure_initial, initial_abar
                      the same polytrope as the flux (same gamma and K)
Only the table up to R_b = (1 - q) sphere_radius is written to the group
"lid". The flux must be "from_file" and start at R_b (the hole of the table
ends at x = R_b/R, with a node there); if the flux parameter file has
spherical reflective walls, they must be at R_b and R. The masses of the flux
(r >= R_b), of the lid, their sum, and the mass of the rim are reported.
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
    "parker_extent_over_sonic": 2.0,
    "gravitational_constant": 1.0,
    "extforce_central_mass": 2e33,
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


def parker_wind_u(s):
    """Transonic isothermal Parker wind: u = v/v_c at s = r/r_c, solving
    u^2 - ln u^2 = 4 ln s + 4/s - 3 (u < 1 for s < 1, u > 1 for s > 1)"""
    s = np.atleast_1d(np.asarray(s, dtype=float))
    C = 4 * np.log(s) + 4 / s - 3
    u = np.ones_like(s)
    sub, sup = s < 1 - 1e-6, s > 1 + 1e-6
    # subsonic: y = ln u in [-C/2, 0]; supersonic: u in [1, sqrt(C) + 2]
    lo = np.where(sub, -0.5 * C, 1.0)
    hi = np.where(sub, 0.0, np.sqrt(C) + 2)
    for _ in range(200):  # bisection: monotone g on the bracket
        mid = 0.5 * (lo + hi)
        g_sub = np.exp(2 * mid) - 2 * mid - C            # decreasing in y
        g_sup = mid**2 - 2 * np.log(np.maximum(mid, 1e-300)) - C  # increasing
        go_up = np.where(sub, g_sub > 0, g_sup < 0)
        lo, hi = np.where(go_up, mid, lo), np.where(go_up, hi, mid)
    mid = 0.5 * (lo + hi)
    u[sub] = np.exp(mid[sub])
    u[sup] = mid[sup]
    return u


class ParkerShell:
    """Dimensionless "parker_shell" profile, as in density_profiles.h:
    0 | parabola | inverted Parker wind | x^alpha | parabola | 0"""

    def __init__(self, h, q1, q2, alpha, R, r_c, k):
        self.h, self.q2, self.alpha = h, q2, alpha
        self.xb = h + q1                       # R_b/R
        self.b = 1.0 - q2
        self.sb = self.xb * R / r_c            # R_b/r_c
        self.ub = parker_wind_u(self.sb)[0]
        self.xp = self.xb * self.sb / k        # x_b R_b/R_p
        if not (0 <= h < self.xp < self.xb <= self.b + 1e-12):
            sys.exit(f"ERROR: invalid parker_shell geometry: h = {h}, "
                     f"x_p = {self.xp}, x_b = {self.xb}, 1 - q2 = {self.b} "
                     "(need 0 <= h < x_p < x_b <= 1 - q2)")
        w1 = self.xp - h
        f, df = self.parker(np.array([self.xp]))
        self.am = (w1 * df[0] - f[0]) / w1**2
        self.bm = (2 * f[0] - w1 * df[0]) / w1
        self.ap = self.bp = 0.0
        if q2 > 0:
            fb, dfb = self.b**alpha, alpha * self.b**(alpha - 1)
            self.ap = -(fb + q2 * dfb) / q2**2
            self.bp = -(2 * fb + q2 * dfb) / q2
        self.edges = [h, self.xp, self.xb, self.b, 1.0]

    def parker(self, x):
        """inverted Parker segment and its derivative"""
        s = self.sb * self.xb / x
        u = parker_wind_u(s)
        f = self.xb**self.alpha * (self.xb / x)**4 * self.ub / u
        D = np.where(np.abs(s - 1) < 1e-6, 1.0,
                     2 * (1 - 1 / s) / np.where(np.abs(u**2 - 1) > 0, u**2 - 1, 1))
        return f, f * (D - 4) / x

    def __call__(self, x):
        x = np.asarray(x, dtype=float)
        rho = np.zeros_like(x)
        a = (x >= self.h) & (x < self.xp)
        p = (x >= self.xp) & (x < self.xb)
        body = (x >= self.xb) & (x <= self.b)
        outer = (x > self.b) & (x < 1.0)
        s = x[a] - self.h
        rho[a] = self.am * s**2 + self.bm * s
        rho[p] = self.parker(x[p])[0]
        rho[body] = x[body]**self.alpha
        t = x[outer] - 1.0
        rho[outer] = self.ap * t**2 + self.bp * t
        return np.clip(rho, 0.0, None)

    def u(self, x):
        """v/v_c of the wind at the inverted radius, for x < x_b"""
        return parker_wind_u(self.sb * self.xb / np.asarray(x, dtype=float))


class Table:
    """Tabulated 1D profile (density_profile = "from_file"), see above"""

    def __init__(self, fname):
        try:
            data = np.loadtxt(fname, comments="#", ndmin=2)
        except OSError as e:
            sys.exit(f"ERROR: cannot read {fname}: {e}")
        if data.shape[1] < 4:
            sys.exit(f"ERROR: {fname}: need at least 4 columns (x, rho, m, drho/dx)")
        self.x, self.rho = data[:, 0], np.clip(data[:, 1], 0.0, None)
        self.vr = data[:, 4] if data.shape[1] > 4 else None
        if np.any(np.diff(self.x) <= 0):
            sys.exit(f"ERROR: {fname}: x must be strictly increasing")
        if self.x[-1] > 1.0 + 1e-12:
            sys.exit(f"ERROR: {fname}: x must not exceed 1 (x = r/sphere_radius)")
        if not self.rho.max() > 0:
            sys.exit(f"ERROR: {fname}: the density is zero everywhere")
        self.scale = self.rho.max()  # density scale, as in FleCSPH


def thermo(rho, gamma, K, abar, vr):
    """Datasets of a polytropic profile (see above); vr in units of c"""
    eps = K * rho**(gamma - 1) / (gamma - 1)
    fields = {
        "density": rho,
        "pressure": K * rho**gamma,
        "int_energy": eps,
        "eps": eps,
        "temperature": AMU * abar * (gamma - 1) * eps / K_B,
        "radial_vel": vr,
        "theta_vel": np.zeros(rho.size),
        "phi_vel": np.zeros(rho.size),
    }
    fields.update({k: np.full(rho.size, c) for k, c in CONSTANTS.items()})
    return fields


def shell_mass_tab(r, rho):
    """Mass [g] of a tabulated profile rho(r) (trapezoidal rule)"""
    return np.sum(4 * np.pi * 0.5 * (r[1:]**2 * rho[1:] + r[:-1]**2 * rho[:-1])
                  * np.diff(r))


def outer_rim_width(par, fname):
    """Rim width q = shell_outer_rim_width, or shell_rim_width if it is not
    set (as in FleCSPH); one of them is required"""
    for key in ("shell_outer_rim_width", "shell_rim_width"):
        if key in par and float(par[key]) >= 0:
            q = float(par[key])
            if not 0 < q < 1:
                sys.exit(f"ERROR: {fname}: need 0 < {key} = {q:g} < 1")
            return q
    sys.exit(f"ERROR: {fname}: the rim needs shell_outer_rim_width "
             "(or shell_rim_width)")


def read_lid(fname, R, v, gamma, K, par):
    """Interior (lid) profile from the lid parameter file (see above)"""
    lp = read_parameter_file(fname)
    required = ["density_profile", "input_density_file", "sphere_radius",
                "rho_initial", "eos_type"]
    missing = [k for k in required if k not in lp]
    if missing:
        sys.exit(f"ERROR: missing in {fname}: {', '.join(missing)}")
    if lp["density_profile"].lower().replace(" ", "_") != "from_file":
        sys.exit(f'ERROR: {fname}: the lid needs density_profile = "from_file"')
    if lp["eos_type"].lower() != "polytropic":
        sys.exit(f'ERROR: {fname}: only eos_type = "polytropic" is supported')

    def num(key):
        return float(lp.get(key, DEFAULTS.get(key)))

    R_rim, rho0 = num("sphere_radius"), num("rho_initial")
    q = outer_rim_width(lp, fname)
    R_b = (1 - q) * R_rim
    if not 0 < R_b < R:
        sys.exit(f"ERROR: {fname}: need 0 < R_b = (1 - q) sphere_radius < "
                 f"{R:.7e} cm (the outer radius of the flux)")
    g_lid, P_lid = num("poly_gamma"), num("pressure_initial")
    K_lid = P_lid / rho0**g_lid
    if abs(g_lid - gamma) > 1e-12 or abs(K_lid / K - 1) > 1e-8:
        sys.exit(f"ERROR: {fname}: the lid polytrope (gamma = {g_lid:g}, "
                 f"K = {K_lid:.10g}) differs from the flux one (gamma = "
                 f"{gamma:g}, K = {K:.10g})")
    # the flux relaxation walls, if any, must be at R_b and R
    if par.get("use_spherical_reflective_walls", "no").lower() == "yes":
        for key, val in (("inner_spherical_reflective_wall", R_b),
                         ("outer_spherical_reflective_wall", R)):
            w = float(par.get(key, 0.0))
            if w > 0 and abs(w / val - 1) > 1e-8:
                sys.exit(f"ERROR: {key} = {w:.10e} cm, expected {val:.10e} cm "
                         "(R_b of the lid and the end of the flux)")
    table = Table(lp["input_density_file"])
    if table.vr is None:
        sys.exit(f"ERROR: {lp['input_density_file']}: the lid table needs the "
                 "radial velocity [c] in column 5")
    if abs(table.x[0]) > 1e-12 or abs(table.x[-1] - 1) > 1e-12:
        sys.exit(f"ERROR: {lp['input_density_file']}: the lid table must span "
                 "x = r/sphere_radius = 0..1")
    # the lid data is the table up to R_b; the rim is for the relaxation only
    ib = int(np.argmin(np.abs(table.x - (1 - q))))
    if abs(table.x[ib] - (1 - q)) > 1e-12:
        sys.exit(f"ERROR: {lp['input_density_file']}: the lid table needs a node "
                 f"at the edge of the rim x = 1 - q = {1 - q:g} "
                 "(see add_outer_rim_to_density_profile.py)")
    keep = slice(0, ib + 1)
    r = table.x[keep] * R_rim
    r[-1] = R_b
    rho = rho0 * table.rho / table.scale     # density scale of the whole table
    return {"R_b": R_b, "R_rim": R_rim, "q": q, "r": r, "rho": rho[keep],
            "vr": table.vr[keep].copy(),
            "M_rim": shell_mass_tab(table.x[ib:] * R_rim, rho[ib:]),
            "abar": num("initial_abar"), "time": (R - R_b) / (v * C_LIGHT)}


def radial_grid(R, shell):
    """Piecewise-uniform grid with nodes exactly at the edges and joints"""
    edges = (shell.edges if hasattr(shell, "edges")
             else [shell.h, shell.a, shell.b, 1.0])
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
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("parfile", help="FleCSPH parameter file (*.par)")
    ap.add_argument("--lid", metavar="LIDPAR",
                    help="parameter file of the interior (lid) relaxation: "
                         "write the group \"lid\" with the interior at the "
                         "end of the flux t_L (see above)")
    ap.add_argument("-f", "--force", action="store_true",
                    help="overwrite the output file if it exists")
    if len(sys.argv) == 1:
        print(__doc__.strip().split("\n\n")[0] + "\n")
        ap.print_usage()
        print("Run with -h for the full description.")
        sys.exit(0)
    args = ap.parse_args()

    par = read_parameter_file(args.parfile)
    required = ["input_flux_files", "density_profile", "sphere_radius",
                "rho_initial", "flow_velocity", "eos_type"]
    missing = [k for k in required if k not in par]
    if missing:
        sys.exit(f"ERROR: missing in {args.parfile}: {', '.join(missing)}")
    profile = par["density_profile"].lower().replace(" ", "_").replace("-", "_")
    if profile not in ("shell", "parker_shell", "from_file"):
        sys.exit('ERROR: only density_profile = "shell", "parker_shell" or '
                 '"from_file" is supported')
    if profile == "from_file" and "input_density_file" not in par:
        sys.exit(f"ERROR: missing in {args.parfile}: input_density_file")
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
    gamma, P0 = num("poly_gamma"), num("pressure_initial")
    if gamma <= 1.0 or P0 <= 0:
        sys.exit("ERROR: need poly_gamma > 1 and pressure_initial > 0")
    K = P0 / rho0**gamma  # polytropic constant, as in FleCSPH

    if profile == "shell":
        q = num("shell_rim_width")
        q1, q2 = num("shell_inner_rim_width"), num("shell_outer_rim_width")
        shell = Shell(num("shell_inner_radius"),
                      q if q1 < 0 else q1,
                      q if q2 < 0 else q2,
                      num("shell_alpha"))
        r = radial_grid(R, shell)
        x = r / R
        x[0], x[-1] = shell.h, 1.0  # guard against round-off at the edges
        rho = rho0 * shell(x)
        vr = np.full(r.size, v)
    elif profile == "parker_shell":
        q = num("shell_rim_width")
        q1, q2 = num("shell_inner_rim_width"), num("shell_outer_rim_width")
        v_c = np.sqrt(P0 / rho0)  # isothermal sound speed, P = rho v_c^2
        r_c = num("gravitational_constant") * num("extforce_central_mass") \
            / (2 * v_c**2)
        shell = ParkerShell(num("shell_inner_radius"),
                            q if q1 < 0 else q1,
                            q if q2 < 0 else q2,
                            num("shell_alpha"), R, r_c,
                            num("parker_extent_over_sonic"))
        r = radial_grid(R, shell)
        x = r / R
        x[0], x[-1] = shell.h, 1.0
        rho = rho0 * shell(x)
        # below R_b: Parker velocity at the inverted radius; above: the flux
        below = x < shell.xb
        vr = np.full(r.size, v)
        vr[below] = v_c * shell.u(x[below]) / C_LIGHT
    else:
        table = Table(par["input_density_file"])
        r = table.x * R
        rho = rho0 * table.rho / table.scale
        vr = np.full(r.size, v) if table.vr is None else table.vr.copy()

    theta = (np.arange(NTHETA) + 0.5) * np.pi / NTHETA
    phi = (np.arange(NPHI) + 0.5) * 2 * np.pi / NPHI
    shape = (NTHETA, NPHI, r.size)

    fields = thermo(rho, gamma, K, num("initial_abar"), vr)

    lid = None
    if args.lid:
        if profile != "from_file":
            sys.exit('ERROR: --lid needs the flux density_profile = "from_file"')
        lid = read_lid(args.lid, R, v, gamma, K, par)
        jb = int(np.argmin(np.abs(r - lid["R_b"])))
        if (np.any(rho[r < lid["R_b"] * (1 - 1e-9)] > 0)
                or abs(r[jb] / lid["R_b"] - 1) > 1e-9):
            sys.exit("ERROR: the hole of the flux table must end at R_b = "
                     f"{lid['R_b']:.7e} cm (R_b = (1 - q) sphere_radius of the "
                     "lid): no mass inside, and a node at R_b")
        lid_fields = thermo(lid["rho"], gamma, K, lid["abar"], lid["vr"])

    with h5py.File(output, "w") as f:
        f.create_dataset("r", data=r)
        f.create_dataset("theta", data=theta)
        f.create_dataset("phi", data=phi)
        for name, prof in fields.items():
            f.create_dataset(name, data=np.broadcast_to(prof, shape))
        if lid is not None:
            g = f.create_group("lid")
            g.attrs["time"] = lid["time"]
            g.attrs["extraction_radius"] = lid["R_b"]
            g.create_dataset("r", data=lid["r"])
            g.create_dataset("theta", data=theta)
            g.create_dataset("phi", data=phi)
            lid_shape = (NTHETA, NPHI, lid["r"].size)
            for name, prof in lid_fields.items():
                g.create_dataset(name, data=np.broadcast_to(prof, lid_shape))

    print(f"written: {output}  (Ntheta, Nphi, Nr) = {shape}")
    print(f"  EoS: polytropic, gamma = {gamma:g}, K = {K:.6g} (cgs), "
          f"P/rho = {P0 / rho0:.6g} cm^2/s^2 at rho_initial")
    if profile == "shell":
        masses = [shell_mass(R, rho0, shell, x0, x1) / M_SUN for x0, x1 in
                  [(shell.h, shell.a), (shell.a, shell.b), (shell.b, 1.0)]]
        R_b, R_max = shell.a * R, shell.b * R
        print(f"  hole radius           : {shell.h * R:.7e} cm")
        print(f"  body (r^alpha)        : {R_b:.7e} .. {R_max:.7e} cm")
        print(f"  outer radius          : {R:.7e} cm")
        if shell.a > 0:
            print(f"  density at inner joint: {rho0 * shell.a**shell.alpha:.6g}"
                  " g/cm^3")
            print(f"  pressure at inner joint: "
                  f"{K * (rho0 * shell.a**shell.alpha)**gamma:.6g} erg/cm^3")
        print(f"  flux duration of body : {(R_max - R_b) / (v * C_LIGHT):.6g} s")
        print("  mass [Msun]           : inner rim {:.6g}, body {:.6g}, "
              "outer rim {:.6g}, total {:.6g}".format(*masses, sum(masses)))
        print("For inversion/evolution, sphere_radius there should be the "
              f"extraction radius, {R_b:.7e} cm")
    elif profile == "parker_shell":
        sh = shell
        names = ["inner buffer", "Parker segment", "body", "outer rim"]
        masses = [shell_mass(R, rho0, sh, x0, x1) / M_SUN
                  for x0, x1 in zip(sh.edges[:-1], sh.edges[1:])]
        R_b, R_p = sh.xb * R, R * sh.xb / sh.xp * sh.xb
        v_b = v_c * sh.ub
        print(f"  sonic radius r_c      : {r_c:.7e} cm, v_c = {v_c:.6e} cm/s")
        print(f"  extraction radius R_b : {R_b:.7e} cm (R_b/r_c = {sh.sb:.6g}), "
              f"Mach {sh.ub:.6g}")
        print(f"  Parker segment        : R_b .. R_p = {R_p:.7e} cm "
              f"(unfolded {sh.xp * R:.7e} .. {R_b:.7e} cm)")
        print(f"  hole radius           : {sh.h * R:.7e} cm; buffer after the "
              f"inversion: {R_p:.7e} .. {R_b**2 / (sh.h * R):.7e} cm")
        print(f"  body (r^alpha)        : {R_b:.7e} .. {sh.b * R:.7e} cm, "
              f"flux duration {(sh.b - sh.xb) * R / (v * C_LIGHT):.6g} s")
        print(f"  at R_b                : rho = {rho0 * sh.xb**sh.alpha:.6g} g/cm^3, "
              f"v_P = {v_b / C_LIGHT:.8f} c (flow_velocity = {v:.8f} c)")
        if abs(v_b / (v * C_LIGHT) - 1) > 1e-2:
            print("WARNING: the Parker velocity at R_b differs from "
                  "flow_velocity by more than 1%")
        print("  mass [Msun]           : " + ", ".join(
            f"{n} {m:.6g}" for n, m in zip(names, masses))
            + f", total {sum(masses):.6g}")
        print("For inversion/evolution, sphere_radius there should be the "
              f"extraction radius, {R_b:.7e} cm")
    else:
        dm = 4 * np.pi * 0.5 * (r[1:]**2 * rho[1:] + r[:-1]**2 * rho[:-1]) * np.diff(r)
        nz = np.nonzero(rho > 0)[0]
        print(f"  table                 : {par['input_density_file']}, "
              f"{r.size} nodes, v_r from "
              f"{'column 5' if table.vr is not None else 'flow_velocity'}")
        print(f"  support               : {r[max(nz[0] - 1, 0)]:.7e} .. "
              f"{r[min(nz[-1] + 1, r.size - 1)]:.7e} cm, "
              f"max density {rho.max():.6g} g/cm^3")
        print(f"  total mass            : {dm.sum() / M_SUN:.6g} Msun")
        if lid is not None:
            ib = np.searchsorted(r, lid["R_b"] * (1 - 1e-12))
            M_flux = shell_mass_tab(r[ib:], rho[ib:])
            M_int = shell_mass_tab(lid["r"], lid["rho"])
            print(f"  lid                   : {args.lid}, R_b = {lid['R_b']:.7e} cm, "
                  f"t_L = {lid['time']:.7e} s, {lid['r'].size} nodes, "
                  f"max density {lid['rho'].max():.6g} g/cm^3")
            print(f"  lid relaxation rim    : q = {lid['q']:g}, R_b .. "
                  f"{lid['R_rim']:.7e} cm, mass {lid['M_rim'] / M_SUN:.6g} Msun "
                  "(cut in the inversion)")
            print(f"  mass [Msun]           : flux (r >= R_b) {M_flux / M_SUN:.6g}, "
                  f"lid {M_int / M_SUN:.6g}, total {(M_flux + M_int) / M_SUN:.6g}")


if __name__ == "__main__":
    main()
