#!/usr/bin/env python3
"""
Animated density vs radius for an evolution with the inflow boundary
(constant-velocity flux emerging from the extraction sphere R_b), compared
with the exact kinematic (pressureless) expectation.

Usage:  influx_bc_movie.py <evolve.par> <shell.par> [-o movie.gif] [options]

The two parameter files may be given in any order; they are recognized by
their content:
  evolution file  enable_inflow = yes; provides sphere_radius (= R_b),
                  flow_velocity and output_h5data_prefix (the particle data,
                  <prefix>.h5part, is looked up next to this file)
  shell file      density_profile = "shell"; provides the unfolded density
                  (sphere_radius = outer radius R, shell geometry, rho_initial)

Every frame shows
  - particle densities rho(r), r = |x|;
  - the expected profile (dashed), from mapping each unfolded radius r~ of
    the shell to its current position:
      not emerged yet (s = r~ - v t > R_b): r = R_b^2/s,
          rho = rho~(r~) (r~/s)^2 (R_b/r)^6
      emerged at t > 0 (r~ >= R_b >= s):    r = 2 R_b - s,
          rho = rho~(r~) (r~/r)^2
      outside R_b at t = 0 (r~ < R_b):      r = R_b^2/r~ + v t,
          rho = rho~(r~) (R_b/r0)^6 (r0/r)^2,  r0 = R_b^2/r~
  - the body of the shell (r^alpha zone, h+q1 <= r~/R <= 1-q2) shaded gray
    under the expected profile;
  - a vertical line at R_b.
"""
import argparse
import os
import sys

import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_flux_file import C_LIGHT, DEFAULTS, Shell, read_parameter_file


def is_yes(value):
    return str(value).strip().lower() in ("yes", "true", "1", "on")


def classify(parfiles):
    """Return (evolve_par, evolve_path, shell_par) from two parameter files"""
    evolve = shell = None
    for fname in parfiles:
        par = read_parameter_file(fname)
        if par.get("density_profile", "").lower() == "shell":
            if shell is not None:
                sys.exit("ERROR: more than one shell parameter file given")
            shell = par
        elif is_yes(par.get("enable_inflow", "no")):
            if evolve is not None:
                sys.exit("ERROR: more than one evolution parameter file given")
            evolve, evolve_path = par, fname
        else:
            sys.exit(f"ERROR: {fname} is neither a shell parameter file "
                     '(density_profile = "shell") nor an evolution file '
                     "(enable_inflow = yes)")
    if evolve is None or shell is None:
        sys.exit("ERROR: need one evolution and one shell parameter file")
    return evolve, evolve_path, shell


def make_shell(par):
    def num(key):
        return float(par.get(key, DEFAULTS.get(key)))
    q = num("shell_rim_width")
    q1, q2 = num("shell_inner_rim_width"), num("shell_outer_rim_width")
    shell = Shell(num("shell_inner_radius"), q if q1 < 0 else q1,
                  q if q2 < 0 else q2, num("shell_alpha"))
    return shell, num("sphere_radius"), num("rho_initial")


class Expected:
    """Kinematic expectation for the inverted shell with the inflow boundary"""

    def __init__(self, shell, R, rho0, R_b, v):
        self.shell, self.R, self.rho0, self.R_b, self.v = shell, R, rho0, R_b, v

    def map(self, rt, t):
        """Position r and density rho at time t of unfolded radii rt"""
        R_b, rho_t = self.R_b, self.rho0 * self.shell(rt / self.R)
        s = rt - self.v * t
        r, rho = np.empty_like(rt), np.empty_like(rt)
        inside = s > R_b                              # not emerged yet
        emerged = ~inside & (rt >= R_b)               # emerged at t > 0
        initial = rt < R_b                            # outside R_b at t = 0
        r[inside] = R_b**2 / s[inside]
        rho[inside] = (rho_t[inside] * (rt[inside] / s[inside])**2
                       * (R_b / r[inside])**6)
        r[emerged] = 2 * R_b - s[emerged]
        rho[emerged] = rho_t[emerged] * (rt[emerged] / r[emerged])**2
        r0 = R_b**2 / rt[initial]
        r[initial] = r0 + self.v * t
        rho[initial] = rho_t[initial] * (R_b / r0)**6 * (r0 / r[initial])**2
        return r, rho

    def curve(self, x0, x1, t, n=4000):
        """Expected profile for dimensionless unfolded radii x0..x1"""
        rt = self.R * np.linspace(x0, x1, n)
        if self.shell.h * self.R < self.R_b < x1 * self.R:
            rt = np.sort(np.append(rt, self.R_b))     # node at the kink
        r, rho = self.map(rt, t)
        order = np.argsort(r)
        return r[order], rho[order]


def read_steps(fname):
    with h5py.File(fname, "r") as f:
        names = sorted((k for k in f if k.startswith("Step#")),
                       key=lambda k: int(k.split("#")[1]))
        for name in names:
            g = f[name]
            r = np.sqrt(g["x"][:]**2 + g["y"][:]**2 + g["z"][:]**2)
            yield (float(g.attrs["time"][0]), int(g.attrs["iteration"][0]),
                   r, g["rho"][:])


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("parfiles", nargs=2,
                    help="evolution and shell parameter files (any order)")
    ap.add_argument("-o", "--output",
                    help="output GIF (default: <output_h5data_prefix>_rho_r.gif)")
    ap.add_argument("-i", "--input", help="particle data (default: "
                    "<output_h5data_prefix>.h5part next to the evolution file)")
    ap.add_argument("--fps", type=float, default=2.0, help="frames per second")
    ap.add_argument("--rmax", type=float,
                    help="maximal radius [cm] (default: from the data)")
    ap.add_argument("--ymin", type=float, help="minimal density [g/cm^3]")
    ap.add_argument("--ymax", type=float, help="maximal density [g/cm^3]")
    ap.add_argument("--dpi", type=int, default=100, help="resolution of the frames")
    if len(sys.argv) == 1:
        print(__doc__.strip().split("\n\n")[0] + "\n")
        ap.print_usage()
        print("Run with -h for the full description.")
        sys.exit(0)
    args = ap.parse_args()

    evolve, evolve_path, shell_par = classify(args.parfiles)
    for key in ("sphere_radius", "flow_velocity", "output_h5data_prefix"):
        if key not in evolve:
            sys.exit(f"ERROR: {key} is missing in {evolve_path}")
    R_b = float(evolve["sphere_radius"])
    v = float(evolve["flow_velocity"]) * C_LIGHT
    shell, R, rho0 = make_shell(shell_par)
    exp = Expected(shell, R, rho0, R_b, v)

    prefix = evolve["output_h5data_prefix"]
    data_file = args.input or os.path.join(
        os.path.dirname(os.path.abspath(evolve_path)), prefix + ".h5part")
    output = args.output or prefix + "_rho_r.gif"
    if not os.path.exists(data_file):
        sys.exit(f"ERROR: {data_file} not found")
    frames = list(read_steps(data_file))
    if not frames:
        sys.exit(f"ERROR: no Step#* groups in {data_file}")

    a, b = shell.a * R, shell.b * R
    t_a, t_b = (a - R_b) / v, (b - R_b) / v
    if abs(a - R_b) > 1e-3 * R_b:
        print(f"WARNING: inner joint of the shell (h+q1) R = {a:.6e} cm "
              f"differs from R_b = {R_b:.6e} cm")
    print(f"R_b = {R_b:.6e} cm, v = {v:.6e} cm/s; body r~ = {a:.6e} .. "
          f"{b:.6e} cm emerges during t = {t_a:.6g} .. {t_b:.6g} s")

    rmax = args.rmax or 1.05 * max(fr[2].max() for fr in frames)
    rho_all = np.concatenate([fr[3] for fr in frames])
    rho_all = rho_all[rho_all > 0]
    ymin = args.ymin or 0.5 * rho_all.min()
    ymax = args.ymax or 2.0 * rho_all.max()

    fig, ax = plt.subplots(figsize=(8, 5), dpi=args.dpi)
    pts, = ax.plot([], [], ".", ms=1.5, color="C0", label="particles")
    ref, = ax.plot([], [], "--", color="0.35", lw=1, label="expected")
    ax.axvline(R_b, color="C3", lw=1.2,
               label=rf"$R_b = {R_b:.4g}$ cm".replace("e+0", r"\times10^"))
    ax.fill_between([], [], color="0.6", alpha=0.35, lw=0,
                    label=rf"$r^{{{shell.alpha:g}}}$ zone")
    zone = [ax.fill_between([], [], [])]
    ax.set_xlim(0, rmax)
    ax.set_ylim(ymin, ymax)
    ax.set_yscale("log")
    ax.set_xlabel("r [cm]")
    ax.set_ylabel(r"$\rho$ [g/cm$^3$]")
    ax.legend(loc="upper right")
    title = ax.set_title("")

    def update(i):
        t, it, r, rho = frames[i]
        pts.set_data(r, rho)
        ref.set_data(*exp.curve(shell.h, 1.0, t))
        zone[0].remove()
        rz, rhoz = exp.curve(shell.a, shell.b, t)
        zone[0] = ax.fill_between(rz, ymin, rhoz, color="0.6", alpha=0.35,
                                  lw=0, zorder=0)
        title.set_text(f"iteration {it}   t = {t:.3f} s")
        return pts, ref, zone[0], title

    anim = FuncAnimation(fig, update, frames=len(frames), blit=False)
    anim.save(output, writer=PillowWriter(fps=args.fps))
    print(f"written: {output} ({len(frames)} frames from {data_file})")


if __name__ == "__main__":
    main()
