#!/usr/bin/env python3
"""
Movie of the radial density profile rho(r) of a Parker-wind evolution with
the inflow boundary, zoomed on the region R_b < r < r_h between the inflow
boundary and the rarefaction head, with the error rho - rho_P (particle minus
the steady isothermal Parker wind) in a panel below.

With --velocity: the radial velocity v_r and the error v_r - v_P instead
(default output vel_error_r_parker; v_r read as in rho_r_parker_movie.py).

Usage:  rho_error_r_parker_movie.py <evolve.par> <shell.par> [--velocity] [-o rho_error_r_parker] [options]

This is rho_r_parker_movie.py with these changes:
  - the radius axis is linear and the same for all frames, from R_b to the
    position of the rarefaction head at the last frame (needs the
    "parker_shell" relaxation file; otherwise, or with --rmin/--rmax, the
    given range). The head keeps moving after the inflow has ended, so for a
    long run limit the movie with --max-output (or set --rmax);
  - the density axis is fitted to the Parker wind in that range (or --ymin,
    --ymax);
  - the lower panel (1/3 of the height of the upper one) shows
    rho - rho_P(r) for the particles at r >= R_b (--relative: (rho - rho_P)/rho_P),
    zoomed in: its range is fixed for all frames from the 5th and 95th
    percentiles (--percentile) of the error of the particles between R_b
    and the head over all frames (or --emax: range -emax..emax); larger
    errors run off the panel.
  - the expected convergence region is shaded in light gray: under the
    Parker curve in the upper panel; in the lower one, a box spanning the
    mean -+ one standard deviation of the error of the particles in the
    region, with the mean as a gray line. The region extends
    from the outer rim edge particle (the end of the Parker inflow; R_b
    while that particle is still inside R_b) out to the C- characteristic
    from R_p (needs the relaxation file).

The two parameter files may be given in any order; they are recognized by
their content (enable_inflow = yes: evolution; density_profile = "shell" or
"parker_shell": relaxation). The relaxation file is optional: it gives the
rim zones, whose edge particles are traced (see below).

Input: the particle data <output_h5data_prefix>.h5part next to the parameter
file (or -i). For every step, the radial slice is extracted with the FleCSPH
tool h5part_ascii_slicer.py into a temporary folder, which is deleted after
the movie is made:
  h5part_ascii_slicer.py -s <step> -r <prefix>.h5part > <tmp>/rho.NNNN.dat
The slicer is looked up next to the parameter file, next to this script, on
the PATH, and in ~/num/flecsph/tools (or give it with --slicer).
Alternatively, -d <dir> uses existing slices <dir>/rho.NNNN.dat
(columns 1:r [cm]  2:rho [g/cm^3]; a "#" header line holds "time= <t>").

Parameters read from the evolution parameter file:
  sphere_radius               R_b, the extraction (inversion) radius [cm]
  flow_velocity               flux velocity at R_b [c]
  rho_initial, pressure_initial
                              rho and P at R_b; isothermal sound speed
                              v_c^2 = P/rho (poly_gamma ~ 1)
  extforce_central_mass, gravitational_constant
                              central mass M and G; sonic radius r_c = GM/(2 v_c^2)

Parameters read from the relaxation parameter file (unfolded radius rt):
  sphere_radius, shell_inner_radius, shell_inner_rim_width,
  shell_outer_rim_width (or shell_rim_width), parker_extent_over_sonic,
  gravitational_constant, extforce_central_mass, rho_initial, pressure_initial

Every frame shows the particles (gray inside R_b, blue outside), the steady
Parker profile rho = Mdot/(4 pi r^2 v), Mdot = 4 pi R_b^2 rho(R_b) v(R_b),
a red dashed line at R_b and a solid navy line at the sonic point r_c
(labeled "subsonic | supersonic" in the upper panel).
With the relaxation file, two particles are traced (marker and a vertical
line from the axis), picked at the first output as the closest ones to
  - the edge of the inner rim zone: R_p = parker_extent_over_sonic r_c for
    "parker_shell" (inner buffer | Parker wind), R_b for "shell";
  - the edge of the outer rim zone: R_b^2/((1 - q2) R) (inside R_b at t = 0,
    i.e. the end of the flux body).
With a "parker_shell" relaxation file, two backward (C-) characteristics of
the steady wind are also marked, dr/dt = v_P(r) - c_s, c_s = sqrt(gamma) v_c
(see notebooks/density_inversion_parker_wind.ipynb):
  - the head of the rarefaction from the vacuum edge, starting at
    R_b^2/r_hole (outer edge of the inverted buffer);
  - the edge of the domain of dependence of the Parker segment, starting at
    R_p: inside of it, the flow is exactly the steady wind.
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

C_LIGHT = 2.99792458e10
OUT_SUFFIX = "_error_r_parker"


def read_par(fname):
    """key = value pairs of a FleCSPH parameter file (comments stripped)"""
    par = {}
    for line in open(fname):
        line = line.split("#")[0].strip()
        if "=" in line:
            k, v = line.split("=", 1)
            par[k.strip()] = v.strip().strip('"')
    return par


def parker_u(r, r_c):
    """v/v_c of the transonic Parker wind (k = 0 branch for r <= r_c)"""
    from scipy.special import lambertw
    r = np.atleast_1d(r).astype(float)
    D = -(r_c / r)**4 * np.exp(3 - 4 * r_c / r)
    return np.sqrt(-np.array([lambertw(x, 0 if ri <= r_c else -1).real
                              for x, ri in zip(D, r)]))


def c_minus(r0, times, v_c, r_c, c_s):
    """radius of the C- characteristic dr/dt = v_c u(r/r_c) - c_s of the
    steady wind, starting at r0 at t = 0, at the given (increasing) times"""
    out, r, t = [], r0, 0.0
    for t_end in times:
        while t < t_end:  # RK4 with steps of at most 1e-3 s
            dt = min(1e-3, t_end - t)
            f = lambda x: v_c * parker_u(x, r_c)[0] - c_s
            k1 = f(r); k2 = f(r + .5 * dt * k1); k3 = f(r + .5 * dt * k2)
            k4 = f(r + dt * k3)
            r += dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
            t += dt
        out.append(r)
    return np.array(out)


def parker_rho(r, R_b, rho_b, v_b, v_c, r_c):
    """steady isothermal Parker wind through (R_b, rho_b, v_b) (vectorized)"""
    from scipy.special import lambertw
    r = np.asarray(r, dtype=float)
    Mdot = 4 * np.pi * R_b**2 * rho_b * v_b
    D = np.maximum(-(r_c / r)**4 * np.exp(3 - 4 * r_c / r), -np.exp(-1.))
    w = np.where(r <= r_c, lambertw(D, 0).real, lambertw(D, -1).real)
    return Mdot / (4 * np.pi * r**2 * v_c * np.sqrt(-w))


def parker_v(r, v_c, r_c):
    """radial velocity of the transonic Parker wind (vectorized)"""
    from scipy.special import lambertw
    r = np.asarray(r, dtype=float)
    D = np.maximum(-(r_c / r)**4 * np.exp(3 - 4 * r_c / r), -np.exp(-1.))
    w = np.where(r <= r_c, lambertw(D, 0).real, lambertw(D, -1).real)
    return v_c * np.sqrt(-w)


def radial_velocity(s):
    """r and v_r of the particles of an h5part step; INACTIVE particles
    (state = 4) keep the spherical components (v_r, v_theta, v_phi) in
    (vx, vy, vz), the others the Cartesian ones"""
    x, y, z = s["x"][:], s["y"][:], s["z"][:]
    vx = s["vx"][:]
    r = np.sqrt(x**2 + y**2 + z**2)
    vr = (x * vx + y * s["vy"][:] + z * s["vz"][:]) / np.maximum(r, 1e-300)
    if "state" in s:
        m = s["state"][:] == 4
        vr[m] = vx[m]
    return r, vr


def load_velocity(h5part, max_output=None):
    """frames (time, step, r, v_r), read directly from the particle data
    (the slicer has no radial velocity)"""
    import h5py
    with h5py.File(h5part, "r") as f:
        steps = sorted(int(k.split("#")[1]) for k in f if k.startswith("Step#"))
        if not steps:
            sys.exit(f"no steps in {h5part}")
        frames = []
        for st in steps[:max_output]:
            s = f[f"Step#{st}"]
            r, vr = radial_velocity(s)
            frames.append((float(np.ravel(s.attrs["time"])[0]), st, r, vr))
    print(f"read {len(frames)} steps from {h5part}")
    return frames


def vel_range(frames, ref, rlo, rhi):
    """linear range of v_r for the particles in [rlo, rhi] over all frames
    (0.2 and 99.8 percentiles) and of the Parker velocity ref; rhi may be
    an array (one upper radius per frame)"""
    rhi = np.broadcast_to(np.asarray(rhi, dtype=float), (len(frames),))
    v = [fr[3][(fr[2] >= rlo) & (fr[2] <= rh)] for fr, rh in zip(frames, rhi)]
    v = np.concatenate(v + [ref])
    lo, hi = np.percentile(v, [0.2, 99.8])
    lo, hi = min(lo, ref.min()), max(hi, ref.max())
    return min(0., lo - 0.05 * (hi - lo)), hi + 0.05 * (hi - lo)


def find_slicer(given, base):
    """path of h5part_ascii_slicer.py"""
    name = "h5part_ascii_slicer.py"
    cands = [given] if given else [
        os.path.join(base, name),
        os.path.join(os.path.dirname(os.path.abspath(__file__)), name),
        shutil.which(name),
        os.path.expanduser(os.path.join("~/num/flecsph/tools", name))]
    for c in cands:
        if c and os.path.isfile(c):
            return c
    sys.exit(f"cannot find {name}; give it with --slicer")


def extract_slices(h5part, slicer, outdir, jobs, max_output=None):
    """run the slicer for every step of h5part (the first max_output steps
    if given), into outdir/rho.NNNN.dat"""
    import h5py
    with h5py.File(h5part, "r") as f:
        steps = sorted(int(k.split("#")[1]) for k in f if k.startswith("Step#"))
    if not steps:
        sys.exit(f"no steps in {h5part}")
    steps = steps[:max_output]

    def one(s):
        out = os.path.join(outdir, f"rho.{s:04d}.dat")
        with open(out, "w") as fo:
            subprocess.run([sys.executable, slicer, "-s", str(s), "-r", h5part],
                           stdout=fo, check=True)
        return out

    print(f"extracting {len(steps)} steps from {h5part} with {slicer}")
    with ThreadPoolExecutor(max_workers=jobs) as ex:
        return list(ex.map(one, steps))


def load(fname):
    """time, step, r, rho of a slice (step from the "step=" header, or None)"""
    t = step = None
    with open(fname) as f:
        for line in f:
            if not line.startswith("#"):
                break
            m = re.search(r"time=\s*(\S+)", line)
            if m:
                t = float(m.group(1))
            m = re.search(r"step=\s*(\d+)", line)
            if m:
                step = int(m.group(1))
    if t is None:
        sys.exit(f"no 'time=' in the header of {fname}")
    a = np.loadtxt(fname)
    return t, step, a[:, 0], a[:, 1]


def classify(parfiles):
    """(evolution parameters, its directory, relaxation parameters or None)"""
    evolve = shell = None
    for fname in parfiles:
        par = read_par(fname)
        if par.get("enable_inflow", "no").lower() == "yes":
            evolve = (par, os.path.dirname(os.path.abspath(fname)))
        elif par.get("density_profile", "").lower() in ("shell", "parker_shell"):
            shell = par
        else:
            sys.exit(f"{fname}: neither an evolution file (enable_inflow = yes) "
                     'nor a relaxation file (density_profile = "shell" or '
                     '"parker_shell")')
    if evolve is None:
        sys.exit("no evolution parameter file (enable_inflow = yes) given")
    return evolve[0], evolve[1], shell


def rim_edges(shell, R_b):
    """physical radii at t = 0 of the edges of the inner and outer rim zones"""
    def num(key, default):
        return float(shell.get(key, default))
    R = num("sphere_radius", 1.0)
    q = num("shell_rim_width", 0.25)
    q2 = num("shell_outer_rim_width", -1.0)
    q2 = q if q2 < 0 else q2
    outer = R_b**2 / ((1. - q2) * R)
    if shell["density_profile"].lower() == "parker_shell":
        v_c2 = num("pressure_initial", 1.0) / num("rho_initial", 1.0)
        r_c = num("gravitational_constant", 1.0) \
            * num("extforce_central_mass", 2e33) / (2. * v_c2)
        inner = num("parker_extent_over_sonic", 2.0) * r_c
    else:
        inner = R_b
    return inner, outer


def trace(h5part, steps, targets, velocity=False):
    """ids of the particles closest to the target radii at the first step,
    and their (r, rho) (or (r, v_r) with velocity) at every step"""
    import h5py
    with h5py.File(h5part, "r") as f:
        def get(step):
            s = f[f"Step#{step}"]
            if velocity:
                r, q = radial_velocity(s)
            else:
                r = np.sqrt(s["x"][:]**2 + s["y"][:]**2 + s["z"][:]**2)
                q = s["rho"][:]
            return s["id"][:], r, q
        ids, r, _ = get(steps[0])
        picked = [ids[np.argmin(np.abs(r - rt))] for rt in targets]
        tracks = np.full((len(steps), len(targets), 2), np.nan)
        for i, step in enumerate(steps):
            ids, r, rho = get(step)
            for j, pid in enumerate(picked):
                k = np.nonzero(ids == pid)[0]
                if k.size:
                    tracks[i, j] = r[k[0]], rho[k[0]]
    return picked, tracks


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("parfiles", nargs="+", metavar="parfile",
                    help="evolution parameter file, and optionally the "
                         "relaxation parameter file (any order)")
    ap.add_argument("-i", "--input",
                    help="particle data (default: <output_h5data_prefix>.h5part "
                         "next to the parameter file)")
    ap.add_argument("-d", "--dir",
                    help="use existing slices <dir>/rho.NNNN.dat instead of "
                         "extracting them")
    ap.add_argument("--slicer", help="path to h5part_ascii_slicer.py")
    ap.add_argument("--max-output", type=int, metavar="N",
                    help="use only the first N outputs (default: all)")
    ap.add_argument("-j", "--jobs", type=int, default=8,
                    help="parallel slicer processes (default: 8)")
    ap.add_argument("-o", "--output",
                    help="output name without extension (default: "
                         "rho_error_r_parker, vel_error_r_parker with "
                         "--velocity; next to the parameter file)")
    ap.add_argument("-f", "--format", choices=["gif", "mp4", "both"],
                    default="both", help="movie format (default: both)")
    ap.add_argument("--fps", type=float, default=8, help="frames per second")
    ap.add_argument("--rmin", type=float,
                    help="minimal radius [cm] (default: R_b)")
    ap.add_argument("--rmax", type=float,
                    help="maximal radius [cm] (default: rarefaction head at "
                         "the last frame; 2e9 without a parker_shell file)")
    ap.add_argument("--ymin", type=float,
                    help="minimal density [g/cm^3] or velocity [cm/s] "
                         "(default: from the Parker wind / the data)")
    ap.add_argument("--ymax", type=float,
                    help="maximal density [g/cm^3] or velocity [cm/s] "
                         "(default: from the Parker wind / the data)")
    ap.add_argument("--relative", action="store_true",
                    help="lower panel: relative error (rho - rho_P)/rho_P "
                         "(default: rho - rho_P in g/cm^3; same for v_r)")
    ap.add_argument("--percentile", type=float, default=5., metavar="P",
                    help="lower panel range from the P-th and (100-P)-th "
                         "percentiles of the error (default: 5)")
    ap.add_argument("--emax", type=float,
                    help="lower panel range -emax..emax (default: from the "
                         "percentiles of the error)")
    ap.add_argument("--velocity", action="store_true",
                    help="radial velocity v_r instead of the density (linear "
                         "axis; read directly from the particle data)")
    ap.add_argument("--dpi", type=int, default=110, help="resolution of the frames")
    if len(sys.argv) == 1:
        print(__doc__.strip().split("\n\n")[0] + "\n")
        ap.print_usage()
        print("Run with -h for the full description.")
        sys.exit(0)
    args = ap.parse_args()
    if args.output is None:
        args.output = ("vel" if args.velocity else "rho") + OUT_SUFFIX
    if args.max_output is not None and args.max_output < 1:
        sys.exit("--max-output must be at least 1")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, FFMpegWriter, PillowWriter

    if len(args.parfiles) > 2:
        sys.exit("give at most two parameter files")
    par, base, shell = classify(args.parfiles)
    R_b = float(par["sphere_radius"])
    v_b = float(par["flow_velocity"]) * C_LIGHT
    rho_b, P_b = float(par["rho_initial"]), float(par["pressure_initial"])
    M = float(par["extforce_central_mass"])
    G = float(par.get("gravitational_constant", 6.67430e-8))
    v_c = np.sqrt(P_b / rho_b)
    r_c = G * M / (2 * v_c**2)

    h5part = args.input or os.path.join(
        base, par["output_h5data_prefix"] + ".h5part")
    if args.velocity:
        if args.dir:
            sys.exit("--velocity reads the particle data directly: no -d")
        if not os.path.isfile(h5part):
            sys.exit(f"particle data not found: {h5part}")
        frames = load_velocity(h5part, args.max_output)
    elif args.dir:
        files = sorted(glob.glob(os.path.join(args.dir, "rho.????.dat")))
        if not files:
            sys.exit(f"no rho.NNNN.dat files in {args.dir}")
        frames = [load(f) for f in files[:args.max_output]]
    else:
        if not os.path.isfile(h5part):
            sys.exit(f"particle data not found: {h5part}")
        slicer = find_slicer(args.slicer, base)
        with tempfile.TemporaryDirectory(prefix="rho_r_") as tmp:
            files = extract_slices(h5part, slicer, tmp, args.jobs,
                                   args.max_output)
            frames = [load(f) for f in files]

    # backward characteristics: rarefaction head and Parker domain of dependence
    times = [fr[0] for fr in frames]
    fronts_r = []
    if shell is not None and shell["density_profile"].lower() == "parker_shell":
        c_s = np.sqrt(float(par.get("poly_gamma", 1.0))) * v_c
        r_hole = float(shell["shell_inner_radius"]) * float(shell["sphere_radius"])
        R_p = rim_edges(shell, R_b)[0]
        for r0, col, name in [(R_b**2 / r_hole, "m", "rarefaction head"),
                              (R_p, "c", r"edge of the Parker domain")]:
            rf = c_minus(r0, times, v_c, r_c, c_s)
            fronts_r.append((rf, r0, col, name))
            print(f"C- characteristic from {r0:.4e} cm ({name}): "
                  f"{rf[-1]:.4e} cm at t = {times[-1]:.3f} s")
    else:
        print("WARNING: no parker_shell relaxation file: no rarefaction head; "
              "the radius range is --rmin..--rmax")
    # one radius range for all frames: R_b .. farthest head position, the head
    # being capped at the outermost particle (after the gas has passed, the
    # characteristic runs on through vacuum)
    r_head = fronts_r[0][0] if fronts_r else None
    if r_head is not None:
        r_head = np.minimum(r_head, [fr[2].max() for fr in frames])
    rmin = args.rmin if args.rmin is not None else R_b
    rmax = args.rmax if args.rmax is not None else (
        r_head.max() if r_head is not None else 2e9)
    pad = 0.02 * (rmax - rmin)
    xlo, xhi = rmin - pad, rmax + pad
    r_ref = np.linspace(max(R_b, xlo), xhi, 800)
    def reference(r):
        return (parker_v(r, v_c, r_c) if args.velocity
                else parker_rho(r, R_b, rho_b, v_b, v_c, r_c))
    rho_ref = reference(r_ref)
    if args.velocity:
        vlo, vhi = vel_range(frames, rho_ref, rmin, rmax if r_head is None
                             else np.minimum(r_head, rmax))
        ymin = args.ymin if args.ymin is not None else vlo
        ymax = args.ymax if args.ymax is not None else vhi
    else:
        ymin = args.ymin if args.ymin is not None else 0.5 * rho_ref.min()
        ymax = args.ymax if args.ymax is not None else 2.0 * rho_ref.max()

    # error of the particles at r >= R_b, and its (fixed) zoomed range
    def error(r, q):
        qp = reference(r)
        return (q - qp) / qp if args.relative else q - qp
    errs, sample = [], []
    for i, (t, step, r, rho) in enumerate(frames):
        m = r >= R_b
        e = error(r[m], rho[m])
        errs.append((r[m], e))
        r_hi = r_head[i] if r_head is not None else rmax
        sel = (r[m] <= min(r_hi, rmax)) & (r[m] >= rmin)
        sample.append(e[sel])
    sample = np.concatenate(sample) if sample else np.zeros(1)
    if args.emax is not None:
        elo, ehi = -args.emax, args.emax
    elif sample.size:
        p_lo, p_hi = np.percentile(sample, [args.percentile, 100 - args.percentile])
        lo, hi = min(p_lo, 0.), max(p_hi, 0.)
        span = hi - lo if hi > lo else (abs(hi) or 1.)
        elo, ehi = lo - 0.15 * span, hi + 0.15 * span
    else:
        elo, ehi = -1., 1.
    print(f"error range: {elo:.4g} .. {ehi:.4g}"
          + ("" if args.relative else " cm/s" if args.velocity else " g/cm^3"))

    # upper panel keeps the size of the single-panel movie; the lower one is 1/3
    fig, (ax, ax2) = plt.subplots(
        2, 1, sharex=True, figsize=(8, 5.5 * 4 / 3), dpi=args.dpi,
        gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05})
    ax.set_xscale("linear"); ax.set_yscale("linear" if args.velocity else "log")
    ax.set_xlim(xlo, xhi); ax.set_ylim(ymin, ymax)
    ax.set_ylabel(r"$v_r$ [cm/s]" if args.velocity else r"$\rho$ [g/cm$^3$]")
    ax2.set_ylim(elo, ehi); ax2.set_xlabel("r [cm]")
    q, qP, unit = ((r"v_r", r"v_P", "cm/s") if args.velocity
                   else (r"\rho", r"\rho_P", "g/cm$^3$"))
    ax2.set_ylabel(f"$({q} - {qP})/{qP}$" if args.relative
                   else f"${q} - {qP}$ [{unit}]")
    ax2.axhline(0., color="k", lw=0.8, alpha=0.6)
    ax2.grid(True, alpha=0.3)
    for a in (ax, ax2):
        a.axvline(R_b, color="r", lw=1.2, ls="--",
                  label=r"$R_{\rm b}$ = %.3g cm" % R_b)
        a.axvline(r_c, color="navy", lw=1.5, ls="-",
                  label=r"sonic point $r_c$ = %.3g cm" % r_c)
    # "subsonic | supersonic" along the sonic line, at the bottom of the upper
    # panel, or at the top if fewer particles come there (over all frames)
    def axes_frac(y):
        if args.velocity:
            return (y - ymin) / (ymax - ymin)
        return np.log(np.maximum(y, 1e-300) / ymin) / np.log(ymax / ymin)
    dr = 0.04 * (xhi - xlo)
    near = np.concatenate([axes_frac(fr[3][np.abs(fr[2] - r_c) < dr])
                           for fr in frames])
    n_bot = np.count_nonzero((near > 0.) & (near < 0.3))
    n_top = np.count_nonzero((near > 0.7) & (near < 1.))
    at_top = n_top < n_bot
    for side, text, ha in ((-1, "subsonic", "right"), (1, "supersonic", "left")):
        ax.annotate(text, xy=(r_c, 0.98 if at_top else 0.02),
                    xycoords=ax.get_xaxis_transform(),
                    xytext=(side * 3, 0), textcoords="offset points",
                    rotation=90, ha=ha, va="top" if at_top else "bottom",
                    color="navy", fontsize=9, zorder=5,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none",
                              alpha=0.7))
    ax.plot(r_ref, rho_ref, "k-", lw=1, alpha=0.6, label="steady Parker wind")
    pin = ax.plot([], [], ",", color="0.55", label=r"$r < R_{\rm b}$")[0]
    pout = ax.plot([], [], ",", color="C0", label=r"$r > R_{\rm b}$")[0]
    perr = ax2.plot([], [], ",", color="C0")[0]
    # traced particles at the edges of the rim zones
    tracers = []
    if shell is not None:
        steps = [fr[1] for fr in frames]
        if None in steps or not os.path.isfile(h5part):
            print("WARNING: no step numbers in the slices or no particle data: "
                  "no traced particles")
        else:
            inner, outer = rim_edges(shell, R_b)
            picked, tracks = trace(h5part, steps, [inner, outer], args.velocity)
            for j, (col, name, rt) in enumerate(
                    [("C1", "inner rim edge", inner), ("C2", "outer rim edge", outer)]):
                print(f"traced: {name}, target r = {rt:.4e} cm: particle id "
                      f"{picked[j]} at r = {tracks[0, j, 0]:.4e} cm")
                line = ax.plot([], [], "-", color=col, lw=1.2)[0]
                mark = ax.plot([], [], "o", color=col, ms=5,
                               label=name)[0]
                mark2 = ax2.plot([], [], "o", color=col, ms=5)[0]
                tracers.append((tracks[:, j], line, mark, mark2))
    # moving lines of the C- characteristics, in both panels
    fronts = []
    for rf, r0, col, name in fronts_r:
        ln = ax.axvline(r0, color=col, lw=1.2, ls="-.",
                        label=name)
        ln2 = ax2.axvline(r0, color=col, lw=1.2, ls="-.")
        fronts.append((rf, ln, ln2))
    # expected convergence region: from the outer rim edge particle (end of
    # the Parker inflow; R_b while it is still inside) to the C- line from R_p
    conv = None
    if len(tracers) == 2 and len(fronts_r) == 2:
        conv_lo = np.where(np.isfinite(tracers[1][0][:, 0]),
                           np.maximum(tracers[1][0][:, 0], R_b), R_b)
        conv_hi = fronts_r[1][0]
        conv = [conv_lo, conv_hi, None, None, None]
        ax.fill_between([], [], color="0.85", lw=0, zorder=0,
                        label="expected convergence region")
    title = ax.set_title("")
    # legend: visible proxies for the pixel-sized particle markers
    from matplotlib.lines import Line2D
    handles, labels = ax.get_legend_handles_labels()
    handles = [Line2D([], [], ls="", marker="s", ms=4, color=h.get_color())
               if h in (pin, pout) else h for h in handles]
    ax.legend(handles, labels, loc="upper right", fontsize=8)
    ax.grid(True, which="major", alpha=0.3)
    fig.subplots_adjust(left=0.11, right=0.97, top=0.95, bottom=0.07, hspace=0.05)
    run = os.path.basename(base)

    def update(i):
        t, step, r, rho = frames[i]
        m = r < R_b
        pin.set_data(r[m], rho[m]); pout.set_data(r[~m], rho[~m])
        perr.set_data(*errs[i])
        for track, line, mark, mark2 in tracers:
            rp, rhop = track[i]
            if np.isfinite(rp):
                line.set_data([rp, rp], [ymin, rhop])
                mark.set_data([rp], [rhop])
            else:
                line.set_data([], []); mark.set_data([], [])
            if np.isfinite(rp) and rp >= R_b:
                mark2.set_data([rp], [error(np.array([rp]), rhop)[0]])
            else:
                mark2.set_data([], [])
        for rf, ln, ln2 in fronts:
            ln.set_xdata([rf[i], rf[i]]); ln2.set_xdata([rf[i], rf[i]])
        if conv is not None:
            for art in conv[2:]:
                if art is not None:
                    art.remove()
            conv[2] = conv[3] = conv[4] = None
            lo, hi = conv[0][i], conv[1][i]
            if hi > lo:
                rr = np.linspace(lo, hi, 200)
                conv[2] = ax.fill_between(rr, ymin, reference(rr), color="0.85",
                                          lw=0, zorder=0)
                # lower panel: mean of the error over the region (line) and
                # mean -+ standard deviation (box)
                re, e = errs[i]
                e = e[(re >= lo) & (re <= hi)]
                if e.size:
                    mu, sd = e.mean(), e.std()
                    conv[3] = ax2.fill_between([lo, hi], mu - sd, mu + sd,
                                               color="0.85", lw=0, zorder=0)
                    conv[4] = ax2.plot([lo, hi], [mu, mu], color="0.35", lw=1.5,
                                       zorder=3)[0]
        title.set_text(f"Parker wind, {run}:  t = {t:.3f} s  (output {i})")
        return pin, pout, perr, title

    anim = FuncAnimation(fig, update, frames=len(frames), blit=False)
    out = os.path.join(base, args.output)
    if args.format in ("mp4", "both"):
        anim.save(out + ".mp4",
                  writer=FFMpegWriter(fps=args.fps, codec="mpeg4", bitrate=4000))
        print("written:", out + ".mp4")
    if args.format in ("gif", "both"):
        anim.save(out + ".gif", writer=PillowWriter(fps=args.fps))
        print("written:", out + ".gif")


if __name__ == "__main__":
    main()
