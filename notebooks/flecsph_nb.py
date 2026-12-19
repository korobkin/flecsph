#!/usr/bin/env python3
"""
Helpers for the FleCSPH notebooks in flecsph/notebooks/.

The notebooks run FleCSPH simulations in flecsph/simulations/<name>/ and
then visualize them. This module provides:

  Setup(...)            paths (FleCSPH root, build and simulations
                        directories), creates simulations/ and the
                        machine-specific simulations/env_setup.sh
  Setup.run_simulation  runs a simulation only if it is missing or stale
                        (or always with regenerate_all), with the
                        environment of env_setup.sh sourced
  read_h5part           reads the snapshots of an H5Part file
  read_scalars          reads scalar_reductions.dat (energies, momenta, ...)
  read_profile          reads a radial profile written by FleCSPH (e.g. the
                        Lane-Emden solution, lane_emden_output_profile)
  riemann_exact         exact solution of the Riemann problem for an ideal
                        gas (Toro, "Riemann Solvers and Numerical Methods
                        for Fluid Dynamics", ch. 4)
  sodtube_exact         exact solution of the FleCSPH 1D shock tube setup
                        (a slab |x| < x_int between two side states)

Usage (from a notebook in flecsph/notebooks/):
  import flecsph_nb as fnb
  fs = fnb.Setup(regenerate_all=False, regenerate_missing=True)
  sim = fs.run_simulation("sodtube_1d_t1", par_text, steps, outputs)
  snaps = fnb.read_h5part(sim / "sod_evolution.h5part")

A simulation is "fresh" if its directory holds a completed run with the
same parameter file and commands, and all expected outputs exist; it is
"missing" if it was never run, and "stale" if the parameter file or the
commands changed, the run did not complete, or outputs are missing.
Missing and stale simulations are rerun when regenerate_missing is set;
regenerate_all reruns everything.
"""
import hashlib
import json
import os
import re
import shlex
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

MARKER = ".flecsph_run.json"

ENV_SETUP_HEADER = """\
# FleCSPH environment for this machine: SOURCE this file, do not run it:
#   source {path}
# Created by notebooks/00-Getting_started.ipynb; edit it to match your machine
# (compilers, MPI, HDF5, GSL, ...). The notebooks source it before running
# FleCSPH executables.
(return 0 2>/dev/null) || {{ echo "env_setup.sh must be sourced: source $0"; exit 1; }}

# make the 'module' command available in non-interactive shells
if ! command -v module >/dev/null 2>&1 && [ -n "$MODULESHOME" ]; then
  _sh=bash; [ -n "$ZSH_VERSION" ] && _sh=zsh
  [ -f "$MODULESHOME/init/$_sh" ] && . "$MODULESHOME/init/$_sh"
  unset _sh
fi

"""


def find_flecsph_root(start=None):
    """the FleCSPH source directory: first parent of start (default: the
    current directory) that contains include/params.h and CMakeLists.txt"""
    p = Path(start or os.getcwd()).resolve()
    for d in [p, *p.parents]:
        if (d / "include" / "params.h").is_file() and (d / "CMakeLists.txt").is_file():
            return d
    raise RuntimeError(f"no FleCSPH source tree above {p}")


def modules_available():
    """True if environment modules (Lmod or Tcl modules) are installed"""
    if os.environ.get("MODULESHOME") or os.environ.get("LMOD_CMD"):
        return True
    r = subprocess.run(["bash", "-lc", "type module"], capture_output=True)
    return r.returncode == 0


class Setup:
    """paths and run control for the notebooks

    regenerate_all      rerun every simulation
    regenerate_missing  run simulations that are missing or stale
    root                FleCSPH source directory (default: found from cwd)
    build_dir           build directory (default: <root>/build)
    env_setup_commands  shell commands for a new simulations/env_setup.sh
                        (None: 'module load openmpi hdf5 gsl' if environment
                        modules exist, nothing otherwise); an existing
                        env_setup.sh is never overwritten
    mpirun              MPI launcher, '{n}' is the number of ranks
    """

    def __init__(self, regenerate_all=False, regenerate_missing=True,
                 root=None, build_dir=None, env_setup_commands=None,
                 mpirun="mpirun -np {n}"):
        self.regenerate_all = regenerate_all
        self.regenerate_missing = regenerate_missing
        self.root = Path(root).resolve() if root else find_flecsph_root()
        self.build = Path(build_dir).resolve() if build_dir else self.root / "build"
        self.mpirun = mpirun
        self.sims = self._simulations_dir()
        self.env_setup = self.sims / "env_setup.sh"
        self._write_env_setup(env_setup_commands)

    # -- directories and environment ---------------------------------------
    def _simulations_dir(self):
        """<root>/simulations: created if missing; may be a symlink to
        another partition (e.g. scratch), whose target is created if needed"""
        link = self.root / "simulations"
        if link.is_symlink():
            target = Path(os.path.realpath(link))
            if not target.exists():
                try:
                    target.mkdir(parents=True)
                except OSError as e:
                    raise RuntimeError(
                        f"{link} -> {os.readlink(link)}: cannot create the "
                        f"target ({e}); fix or remove the symlink") from None
            return target
        link.mkdir(exist_ok=True)
        return link.resolve()

    def _write_env_setup(self, commands):
        if self.env_setup.exists():
            return
        if commands is None:
            commands = ("module load openmpi hdf5 gsl" if modules_available()
                        else "# nothing needed: libraries from the system / "
                             "package manager")
        self.env_setup.write_text(
            ENV_SETUP_HEADER.format(path=self.env_setup) + commands.strip() + "\n")
        print(f"created {self.env_setup}")

    def describe(self):
        """print the paths and the content of env_setup.sh"""
        link = self.root / "simulations"
        where = (f"{link} -> {self.sims}" if link.is_symlink() else str(self.sims))
        print(f"FleCSPH source : {self.root}")
        print(f"build directory: {self.build}")
        print(f"simulations    : {where}")
        print(f"regenerate_all = {self.regenerate_all}, "
              f"regenerate_missing = {self.regenerate_missing}")
        print(f"\n--- {self.env_setup} ---")
        print(self.env_setup.read_text().rstrip())

    def shell(self, command, cwd=None, log=None, timeout=None):
        """run a shell command with env_setup.sh sourced; output appended to
        log (a path) if given; after timeout seconds the command and all its
        children (e.g. mpirun and the ranks) are killed. Raises with the end
        of the output on failure or timeout."""
        import signal
        full = f"source {shlex.quote(str(self.env_setup))} && {command}"
        p = subprocess.Popen(["bash", "-c", full], cwd=cwd, text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             start_new_session=True)
        try:
            out, _ = p.communicate(timeout=timeout)
            why = None if p.returncode == 0 else f"exit code {p.returncode}"
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)
            out, _ = p.communicate()
            why = f"timeout after {timeout} s"
        if log is not None:
            with open(log, "a") as f:
                f.write(f"$ {command}\n{out}\n")
        if why:
            tail = "\n".join(out.splitlines()[-25:])
            raise RuntimeError(f"command failed ({why}): {command}\n"
                               f"in {cwd}\n{tail}")
        return out

    # -- executables ---------------------------------------------------------
    def executable(self, name, build_if_missing=True):
        """path of a FleCSPH executable (e.g. 'hydro_1d',
        'sodtube_1d_generator'); built with make if missing and the build
        directory is configured"""
        def find():
            for sub in ("app/drivers", "app/id_generators", "tests"):
                p = self.build / sub / name
                if p.is_file() and os.access(p, os.X_OK):
                    return p
            return None
        p = find()
        if p is None and build_if_missing and (self.build / "Makefile").is_file():
            print(f"building {name} in {self.build} ...")
            self.shell(f"make -j{os.cpu_count() or 2} {name}", cwd=self.build)
            p = find()
        if p is None:
            raise RuntimeError(
                f"{name} not found in {self.build}. Build FleCSPH first:\n"
                f"  source {self.env_setup}\n"
                f"  mkdir -p {self.build} && cd {self.build}\n"
                f"  cmake {self.root} -DCMAKE_BUILD_TYPE=Release -DLOG_STRIP_LEVEL=1\n"
                f"  make -j")
        return p

    def mpi(self, n, exe):
        """command line for exe on n MPI ranks (plain exe for n <= 1)"""
        return str(exe) if n <= 1 else f"{self.mpirun.format(n=n)} {exe}"

    # -- simulations ---------------------------------------------------------
    def status(self, name, par_text, commands, outputs):
        """('fresh' | 'missing' | 'stale', reason) of simulation <name>"""
        d = self.sims / name
        m = d / MARKER
        if not m.exists():
            return "missing", "never run"
        info = json.loads(m.read_text())
        if info.get("par_sha") != _par_sha(par_text):
            return "stale", "parameter file changed"
        if info.get("commands") != list(commands):
            return "stale", "commands changed"
        if not info.get("completed"):
            return "stale", "previous run did not complete"
        lost = [o for o in outputs if not (d / o).exists()]
        if lost:
            return "stale", f"missing output {lost[0]}"
        return "fresh", f"completed {info.get('finished', '?')}"

    def run_simulation(self, name, par_text, commands, outputs,
                       par_name="run.par", timeout=None):
        """make sure simulation <name> exists and is up to date

        par_text   content of the parameter file (written to <dir>/par_name),
                   or a dict {file name: content} for several parameter files
        commands   shell commands run in order in <dir>, with env_setup.sh
                   sourced (e.g. generator and driver command lines)
        outputs    files the run must produce (relative to <dir>)
        timeout    seconds allowed for each command (None: no limit)
        Returns the simulation directory."""
        d = self.sims / name
        state, why = self.status(name, par_text, commands, outputs)
        rerun = self.regenerate_all or (state != "fresh" and self.regenerate_missing)
        if not rerun:
            print(f"{name:32s} {state:8s} ({why}){'' if state == 'fresh' else ': NOT rerun'}")
            return d
        print(f"{name:32s} {state:8s} ({why}{', regenerate_all' if state == 'fresh' else ''}): running ...",
              end=" ", flush=True)
        d.mkdir(parents=True, exist_ok=True)
        for o in outputs:  # no leftovers from earlier runs
            (d / o).unlink(missing_ok=True)
        files = par_text if isinstance(par_text, dict) else {par_name: par_text}
        for fname, text in files.items():
            (d / fname).write_text(text)
        info = {"par_sha": _par_sha(par_text), "commands": list(commands),
                "started": _now(), "completed": False}
        (d / MARKER).write_text(json.dumps(info, indent=1))
        log = d / "run.log"
        log.write_text("")
        t0 = time.time()
        for c in commands:
            self.shell(c, cwd=d, log=log, timeout=timeout)
        info.update(completed=True, finished=_now(),
                    seconds=round(time.time() - t0, 2))
        (d / MARKER).write_text(json.dumps(info, indent=1))
        print(f"done in {info['seconds']} s")
        return d


def _sha(text):
    return hashlib.sha256(text.encode()).hexdigest()


def _par_sha(par_text):
    """hash of one parameter file (str) or several ({name: content})"""
    if isinstance(par_text, dict):
        return _sha(json.dumps(sorted(par_text.items())))
    return _sha(par_text)


def _now():
    return time.strftime("%Y-%m-%d %H:%M:%S")


# -- data ----------------------------------------------------------------------
def read_h5part(fname, fields=("x", "vx", "rho", "P", "u", "h", "m", "id", "rank")):
    """snapshots of an H5Part file, sorted by step: list of dicts with
    'step', 'time', 'iteration' and the requested fields (those present);
    particles are sorted by x. A step without a time stamp (initial data
    written by a generator) gets time 0."""
    import h5py
    out = []
    with h5py.File(fname, "r") as f:
        keys = sorted((k for k in f if k.startswith("Step#")),
                      key=lambda k: int(k.split("#")[1]))
        for k in keys:
            g = f[k]
            s = {"step": int(k.split("#")[1]),
                 # initial data files have no time stamp: t = 0
                 "time": float(np.ravel(g.attrs.get("time", [0.0]))[0]),
                 "iteration": int(np.ravel(g.attrs.get("iteration", [-1]))[0])}
            for name in fields:
                if name in g:
                    s[name] = g[name][:]
            if "x" in s:  # sort particles by position
                o = np.argsort(s["x"])
                for name in fields:
                    if name in s:
                        s[name] = s[name][o]
            out.append(s)
    return out


def read_scalars(fname):
    """scalar_reductions.dat as a dict of arrays: 'iteration', 'time', 'dt',
    'mass', 'etot' (total energy), 'ekin', 'eint', and, for drivers with
    self-gravity, 'epot' = etot - ekin - eint; columns are named from the
    file header"""
    names = {"iteration": "iteration", "time": "time", "timestep": "dt",
             "total_mass": "mass", "total_energy": "etot",
             "kinetic_energy": "ekin", "internal_energy": "eint"}
    cols = {}
    with open(fname) as f:
        for line in f:
            if not line.startswith("#"):
                break
            for k, v in re.findall(r"(\d+):\s*(\w+)", line):
                cols[v] = int(k) - 1
    data = np.loadtxt(fname, ndmin=2)
    out = {names.get(v, v): data[:, i] for v, i in cols.items() if i < data.shape[1]}
    if {"etot", "ekin", "eint"} <= out.keys():
        out["epot"] = out["etot"] - out["ekin"] - out["eint"]
    return out


def read_profile(fname):
    """radial profile written by FleCSPH (lane_emden_output_profile or
    output_density_profile): dict with 'r', 'rho', 'mass', 'drhodr' (in
    units of the stellar radius and mass, as written) and 'header', the
    comment lines"""
    header = []
    with open(fname) as f:
        for line in f:
            if not line.startswith("#"):
                break
            header.append(line[1:].rstrip())
    d = np.loadtxt(fname, ndmin=2)
    return {"r": d[:, 0], "rho": d[:, 1], "mass": d[:, 2], "drhodr": d[:, 3],
            "header": header}


# -- exact Riemann solver (ideal gas) --------------------------------------
def _star_state(WL, WR, g, tol=1e-12):
    """pressure and velocity in the star region (Toro sec. 4.3)"""
    rL, uL, pL = WL
    rR, uR, pR = WR
    cL, cR = np.sqrt(g * pL / rL), np.sqrt(g * pR / rR)
    if 2 / (g - 1) * (cL + cR) <= uR - uL:
        raise ValueError("the initial states generate vacuum")

    def f(p, r, pk, ck):
        if p > pk:  # shock
            A, B = 2 / ((g + 1) * r), (g - 1) / (g + 1) * pk
            q = np.sqrt(A / (p + B))
            return (p - pk) * q, q * (1 - (p - pk) / (2 * (B + p)))
        e = (g - 1) / (2 * g)  # rarefaction
        return (2 * ck / (g - 1) * ((p / pk)**e - 1),
                (p / pk)**(-(g + 1) / (2 * g)) / (r * ck))

    p = max(tol, 0.5 * (pL + pR) - 0.125 * (uR - uL) * (rL + rR) * (cL + cR))
    for _ in range(100):
        fL, dL = f(p, rL, pL, cL)
        fR, dR = f(p, rR, pR, cR)
        dp = (fL + fR + uR - uL) / (dL + dR)
        pn = max(tol * p, p - dp)
        if abs(pn - p) <= tol * 0.5 * (pn + p):
            p = pn
            break
        p = pn
    fL, _ = f(p, rL, pL, cL)
    fR, _ = f(p, rR, pR, cR)
    return p, 0.5 * (uL + uR) + 0.5 * (fR - fL)


def riemann_exact(WL, WR, gamma, xi):
    """exact solution of the Riemann problem with left/right states
    W = (rho, u, p) at self-similar coordinates xi = (x - x0)/t.
    Returns (rho, u, p, waves) with waves a dict of wave speeds:
    left/right waves as ('shock', S) or ('rarefaction', head, tail), and
    'contact'."""
    g = gamma
    rL, uL, pL = WL
    rR, uR, pR = WR
    cL, cR = np.sqrt(g * pL / rL), np.sqrt(g * pR / rR)
    ps, us = _star_state(WL, WR, g)
    G6 = (g - 1) / (g + 1)
    waves = {"contact": us}
    # left wave
    if ps > pL:
        SL = uL - cL * np.sqrt((g + 1) / (2 * g) * ps / pL + (g - 1) / (2 * g))
        rsL = rL * (ps / pL + G6) / (G6 * ps / pL + 1)
        waves["left"] = ("shock", SL)
    else:
        rsL = rL * (ps / pL)**(1 / g)
        waves["left"] = ("rarefaction", uL - cL, us - cL * (ps / pL)**((g - 1) / (2 * g)))
    # right wave
    if ps > pR:
        SR = uR + cR * np.sqrt((g + 1) / (2 * g) * ps / pR + (g - 1) / (2 * g))
        rsR = rR * (ps / pR + G6) / (G6 * ps / pR + 1)
        waves["right"] = ("shock", SR)
    else:
        rsR = rR * (ps / pR)**(1 / g)
        waves["right"] = ("rarefaction", uR + cR, us + cR * (ps / pR)**((g - 1) / (2 * g)))

    xi = np.atleast_1d(np.asarray(xi, dtype=float))
    rho, u, p = np.empty_like(xi), np.empty_like(xi), np.empty_like(xi)
    for n, s in enumerate(xi):
        if s <= us:  # left of the contact
            w = waves["left"]
            if w[0] == "shock":
                W = (rL, uL, pL) if s <= w[1] else (rsL, us, ps)
            elif s <= w[1]:
                W = (rL, uL, pL)
            elif s >= w[2]:
                W = (rsL, us, ps)
            else:  # inside the left fan
                c = 2 / (g + 1) * (cL + (g - 1) / 2 * (uL - s))
                W = (rL * (c / cL)**(2 / (g - 1)), 2 / (g + 1) * (cL + (g - 1) / 2 * uL + s),
                     pL * (c / cL)**(2 * g / (g - 1)))
        else:  # right of the contact
            w = waves["right"]
            if w[0] == "shock":
                W = (rR, uR, pR) if s >= w[1] else (rsR, us, ps)
            elif s >= w[1]:
                W = (rR, uR, pR)
            elif s <= w[2]:
                W = (rsR, us, ps)
            else:  # inside the right fan
                c = 2 / (g + 1) * (cR - (g - 1) / 2 * (uR - s))
                W = (rR * (c / cR)**(2 / (g - 1)), 2 / (g + 1) * (-cR + (g - 1) / 2 * uR + s),
                     pR * (c / cR)**(2 * g / (g - 1)))
        rho[n], u[n], p[n] = W
    return rho, u, p, waves


# states of the FleCSPH shock tube tests (app/id_generators/sodtube/main.cc):
# (rho, vx, P) in the middle slab |x| < x_int and on both sides
SODTUBE_TESTS = {
    1: ((1.0, 0.0, 1.0), (0.125, 0.0, 0.1)),
    2: ((1.0, -2.0, 0.4), (1.0, 2.0, 0.4)),
    3: ((1.0, 0.0, 1000.0), (1.0, 0.0, 0.01)),
    4: ((1.0, 0.0, 0.01), (1.0, 0.0, 100.0)),
    5: ((5.99924, 19.5975, 460.894), (5.99242, -6.19633, 46.0950)),
}


def sodtube_exact(test, x, t, gamma=1.4, x_int=0.5):
    """exact solution (rho, vx, P, u) of the FleCSPH shock tube: a slab
    |x| < x_int (state 'middle') between two side states, i.e. two Riemann
    problems at x = -x_int and x = +x_int. Valid while the waves of the two
    problems do not meet (t_valid in the returned dict) and away from the
    free outer ends of the particle domain."""
    mid, side = SODTUBE_TESTS[test]
    x = np.asarray(x, dtype=float)
    rho, v, p = np.empty_like(x), np.empty_like(x), np.empty_like(x)
    info = {}
    t = max(t, 1e-300)
    for sign, WL, WR in ((+1, mid, side), (-1, side, mid)):
        sel = x >= 0 if sign > 0 else x < 0
        r_, u_, p_, waves = riemann_exact(WL, WR, gamma, (x[sel] - sign * x_int) / t)
        rho[sel], v[sel], p[sel] = r_, u_, p_
        info["right" if sign > 0 else "left"] = waves
    # the problems interact once a wave of one reaches x = 0
    def speeds(waves):
        return [s for w in waves.values()
                for s in (w[1:] if isinstance(w, tuple) else (w,))]
    s_in_r, s_in_l = min(speeds(info["right"])), max(speeds(info["left"]))
    tv = [x_int / -s_in_r if s_in_r < 0 else np.inf, x_int / s_in_l if s_in_l > 0 else np.inf]
    info["t_valid"] = min(tv)
    return rho, v, p, p / ((gamma - 1) * rho), info


if __name__ == "__main__":
    print(__doc__.strip().split("\n\n")[0])
    print("\nThis is a module for the notebooks: import flecsph_nb "
          "(see the docstring: python3 -c 'import flecsph_nb; help(flecsph_nb)').")
