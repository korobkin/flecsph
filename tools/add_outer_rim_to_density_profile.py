#!/usr/bin/env python3
"""
Add an outer parabolic rim to a 1D density profile table.

Usage:  add_outer_rim_to_density_profile.py <input-table.dat> <parameter-file.par> [--force]

The input is a table as read by FleCSPH for density_profile = "from_file"
(density_profiles.h), with the columns
  1:x = r/R_b  2:rho  3:m  4:drho/dx  [5:v_r/c]
ending at the edge x = 1 (r = R_b), where the density is nonzero. The output
is the same profile extended by an outer rim to R = R_b/(1 - q), as a table
in x = r/R:
  rho(x) = rho_in(x/(1 - q))       for x <= 1 - q,
  rho(x) = ap t^2 + bp t,  t = x-1  for 1 - q < x <= 1,
i.e. the parabola which vanishes at x = 1 and joins the profile with a
continuous value and derivative at x = 1 - q (the outer rim of the "shell"
profile, see density_profiles.h):
  ap = -(f + q f')/q^2,  bp = -(2 f + q f')/q,
with f, f' the density and its derivative (column 4) at the edge. The output
is normalized to unit mass, as FleCSPH expects; the radial velocity (column
5), if present, is continued as a constant through the rim. There is a node
exactly at x = 1 - q.

This is used for the relaxation of a profile with an open edge at R_b (e.g.
the interior of the lid method, see make_flux_file.py): the particles are
relaxed in the sphere R with the rim, without a wall at R_b, and those beyond
R_b are cut afterwards.

Parameters used (from the parameter file of that relaxation):
  input_density_file     name of the output table, required
  shell_outer_rim_width  q, the rim width in units of R = sphere_radius;
                         falls back to shell_rim_width (as in FleCSPH); one
                         of them is required

The density must stay positive in the rim and not exceed the maximum of the
input (rho_initial is the maximal density of a table in FleCSPH).
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_flux_file import (NR_MIN_SEGMENT, Table, outer_rim_width,  # noqa: E402
                            read_parameter_file)


def add_outer_rim(x, rho, drho, vr, q):
    """Profile with the rim (see above), normalized to unit mass:
    returns x, rho, m, drho/dx, vr (vr is None if the input has none)"""
    f, df = rho[-1], drho[-1] / (1 - q)      # at the edge, d/dx in units of R
    ap, bp = -(f + q * df) / q**2, -(2 * f + q * df) / q
    n = max(NR_MIN_SEGMENT, int(np.ceil(q / ((1 - q) * (x[-1] - x[-2])))))
    t = np.linspace(-q, 0.0, n + 1)[1:]      # rim nodes, t = x - 1
    rim = ap * t**2 + bp * t
    tt = np.linspace(-q, 0.0, 100 * n + 1)[1:-1]
    if np.any(ap * tt**2 + bp * tt <= 0):
        sys.exit(f"ERROR: the rim density is negative for q = {q:g} "
                 f"(f = {f:.6g}, f' = {df:.6g}); use a narrower rim")
    if np.max(ap * tt**2 + bp * tt) > rho.max() * (1 + 1e-12):
        sys.exit(f"ERROR: the rim density exceeds the maximum of the profile "
                 f"for q = {q:g}; use a narrower rim")
    xo = np.concatenate([(1 - q) * x, 1 + t])
    xo[len(x) - 1] = 1 - q                   # exact joint
    ro = np.concatenate([rho, rim])
    do = np.concatenate([drho / (1 - q), 2 * ap * t + bp])
    dm = 4 * np.pi * 0.5 * (xo[1:]**2 * ro[1:] + xo[:-1]**2 * ro[:-1]) * np.diff(xo)
    m = np.concatenate([[0.0], np.cumsum(dm)])
    norm = m[-1]
    vo = None if vr is None else np.concatenate([vr, np.full(n, vr[-1])])
    return xo, ro / norm, m / norm, do / norm, vo


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("table", help="input 1D density table (*.dat), x = r/R_b")
    ap.add_argument("parfile", help="FleCSPH parameter file of the relaxation (*.par)")
    ap.add_argument("-f", "--force", action="store_true",
                    help="overwrite the output table if it exists")
    if len(sys.argv) == 1:
        print(__doc__.strip().split("\n\n")[0] + "\n")
        ap.print_usage()
        print("Run with -h for the full description.")
        sys.exit(0)
    args = ap.parse_args()

    par = read_parameter_file(args.parfile)
    if "input_density_file" not in par:
        sys.exit(f"ERROR: missing in {args.parfile}: input_density_file")
    output = par["input_density_file"]
    if os.path.abspath(output) == os.path.abspath(args.table):
        sys.exit("ERROR: the output table (input_density_file) is the input table")
    if os.path.exists(output) and not args.force:
        sys.exit(f"ERROR: {output} exists; use --force to overwrite it")
    q = outer_rim_width(par, args.parfile)

    data = np.loadtxt(args.table, comments="#", ndmin=2)
    table = Table(args.table)                # checks the columns and x
    if abs(table.x[-1] - 1) > 1e-12:
        sys.exit(f"ERROR: {args.table}: the table must end at x = r/R_b = 1")
    if not table.rho[-1] > 0:
        sys.exit(f"ERROR: {args.table}: the density at the edge x = 1 is zero: "
                 "no rim is needed")
    x, rho, m, drho, vr = add_outer_rim(table.x, table.rho, data[:, 3], table.vr, q)

    header = [line.rstrip("\n") for line in open(args.table) if line.startswith("#")]
    cols = "# 1:x=r/R  2:rho  3:m  4:drho/dx" + ("  5:v_r/c" if vr is not None else "")
    with open(output, "w") as f:
        f.write("\n".join([l for l in header if not l.startswith("# 1:")] + [
            f"# outer rim added by add_outer_rim_to_density_profile.py: {args.table}, "
            f"q = {q:g}, edge R_b = (1 - q) R", cols + "   (unit mass)"]) + "\n")
        for i in range(x.size):
            row = [x[i], rho[i], m[i], drho[i]] + ([vr[i]] if vr is not None else [])
            f.write(" ".join(f"{v:.12e}" for v in row) + "\n")
    i_b = table.x.size - 1
    print(f"written: {output}  ({x.size} nodes, {x.size - 1 - i_b} in the rim)")
    print(f"  rim: q = {q:g}, R_b/R = {1 - q:g}; mass fraction inside R_b "
          f"{m[i_b]:.6f}, in the rim {1 - m[i_b]:.6f}")


if __name__ == "__main__":
    main()
