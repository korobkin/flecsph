![logo](doc/flecsph_logo_bg.png)

# Introduction 

FleCSPH is a multi-physics compact application for tree-based particle methods. In particular, FleCSPH implements a smoothed-particle hydrodynamics (SPH) solver for the solution of Lagrangian problems in astrophysics and cosmology. FleCSPH includes support for gravitational forces using the fast multipole method (FMM). It uses MPI for distributed-memory parallelism and an internal octree data structure for neighbor finding and gravity.


We provide several examples of physics problems in 1D, 2D and 3D:

- Sod shock tubes;
- Noh implosion test;
- Sedov blast wave;
- single and binary stars with Newtonian gravity in 3D;
- Kelvin-Helmholtz instability setup;
- Rayleigh-Taylor instability setup;
- airfoil flow in a wind tunnel.

# Installation

FleCSPH builds with CMake against a handful of standard libraries
(this is based on the noflecsi branch).

## Prerequisites

- C++17 compiler with OpenMP (a recent GCC or Clang);
- CMake >= 3.15;
- MPI (OpenMPI or MPICH);
- HDF5 **built with MPI** (parallel HDF5): FleCSPH writes its output with MPI-IO;
- GSL;
- Boost (headers, plus `program_options`, `atomic`, `filesystem`, `regex`, `system`);
- GoogleTest (only for the unit tests, `-DENABLE_UNIT_TESTS=ON`, the default);
- Python 3 with `numpy`, `h5py`, `scipy` and `matplotlib` for the tools in `tools/`.

On Ubuntu / Debian all of these come from the package manager:
```sh
sudo apt install build-essential cmake git \
    libopenmpi-dev openmpi-bin libhdf5-openmpi-dev libgsl-dev \
    libboost-program-options-dev libboost-atomic-dev libboost-filesystem-dev \
    libboost-regex-dev libboost-system-dev libgtest-dev \
    python3-numpy python3-h5py python3-scipy python3-matplotlib
```

On macOS, install the Xcode command line tools and [Homebrew](https://brew.sh),
then the dependencies:
```sh
xcode-select --install
/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
brew install cmake git open-mpi hdf5-mpi gsl boost googletest libomp
```
Apple's Clang has no OpenMP of its own: it uses `libomp` from Homebrew, which
has to be pointed to when configuring (see [Building](#building)):
```sh
cmake .. -DCMAKE_BUILD_TYPE=Release -DLOG_STRIP_LEVEL=1 \
         -DOpenMP_ROOT=$(brew --prefix libomp)
```
Note that `hdf5-mpi` replaces the serial `hdf5` formula; uninstall `hdf5` first
if it is present. The Homebrew Python is externally managed, so install the
Python packages for the tools in a virtual environment:
```sh
python3 -m venv ~/venv/flecsph && source ~/venv/flecsph/bin/activate
pip install numpy h5py scipy matplotlib
```

If some libraries are installed elsewhere (e.g. your own parallel HDF5 build
or environment modules), add their prefixes to `CMAKE_PREFIX_PATH`:
```sh
export CMAKE_PREFIX_PATH=$HOME/local/hdf5:$HOME/local/gsl:$CMAKE_PREFIX_PATH
```

## Building

```sh
git clone git@github.com:laristra/flecsph.git
cd flecsph
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release -DLOG_STRIP_LEVEL=1
make -j
make test        # optional; needs GoogleTest
```
Useful CMake options:
- `-DCMAKE_BUILD_TYPE=Release|Debug` (default `Release`);
- `-DENABLE_UNIT_TESTS=OFF` to skip the tests and the GoogleTest dependency;
- `-DLOG_STRIP_LEVEL=N` to compile out log messages below level N (see [Logs](#logs)).

The executables are placed in `build/app/id_generators/` (initial data
generators, `*_[123]d_generator`) and `build/app/drivers/` (evolution drivers
`hydro_[123]d`, `newtonian_3d`, `wvt_[23]d`, ...). `make install` copies them
to `${CMAKE_INSTALL_PREFIX}/bin`.

# Running FleCSPH applications
FleCSPH contains several initial data generators and evolution drivers.
Initial data generators are located in `app/id_generators/`:

- `sodtube`: 1D/2D/3D Sod shock tube;
- `sedov`: 1D/2D/3D Sedov blast wave;
- `noh`: 1D/2D/3D Noh implosion test;
- etc.

Evolution drivers are located in `app/drivers/`:

- `hydro`: 1D/2D/3D hydro evolution (optionally with an external force);
- `newtonian`: 3D hydro evolution with self-gravity;
- `wvt`, `tree`, `minkowski`, `fixedGR`: weighted Voronoi tessellation
  relaxation, tree tests, special and fixed-background general relativistic
  hydro.

To run a test, you also need an input parameter file, specifying parameters of the
problem. Parameter files are located in `data/` subdirectory. Running an
application consists of two steps:

- generating initial data;
- running evolution code.

For instance, to run a `sodtube` 1D shock test, do the following (assuming
you are in your build directory after having successfully built FleCSPH):
```sh
cp ../data/sodtube_t1_n100.par sodtube.par
# edit the file sodtube.par to adjust the number of particles etc.
app/id_generators/sodtube_1d_generator sodtube.par
app/drivers/hydro_1d sodtube.par
```
For parallel runs, start the executables with `mpirun -np <N>`. The output is
written in the H5Part format (`*.h5part`); see `tools/` for scripts to slice
and plot it (every script prints its usage when run without arguments).

# Creating your own initial data or drivers
You can add your own initial data generator or a new evolution module under
`app/id_generators` or `app/drivers` directories. Create a directory with
unique name for your project and modify `CMakeLists.txt` to inform the cmake
system that your project needs to be built.

A new initial data generator usually has a single `main.cc` file and an optional
include file. You can use existing interfaces for lattice generators or equations
of state in the `include/` directory.
The file `app/drivers/include/user.h` defines the dimensions of your problem, both
for initial data generators and for the evolution drivers.
This is done via a compile-time macro `EXT_GDIMENSION`, which allows users to have
the same source code for different problem dimensions. The CMake functions
`add_generator` and `add_driver` build one executable per dimension and set
`EXT_GDIMENSION` for each, e.g. in `app/id_generators/CMakeLists.txt`:
```cmake
add_generator(sodtube "1;2;3")   # sodtube_1d_generator, sodtube_2d_generator, ...
```

A new evolution driver must have a `main_driver.cc` file. It is easier to start
by copying existing files to your folder under `app/drivers` and adding an
`add_driver(...)` line to `app/drivers/CMakeLists.txt`.

Make sure to document your subproject in a corresponding `README.md` file
that describes the problem you want to run. In order to get all files easily and
correctly, you can copy them from other subprojects such as `sodtube` or `hydro`.

# For developers
Please refer to the [Development Guidelines](doc/development.md).

# Logs

In the code, you can set the level of output from trace(0) and info(1) to warn(2), error(3) and fatal(4).
You can then control the level of output at compile time by setting the flag `LOG_STRIP_LEVEL`:
by default it is set to 0 (trace), but for simulations it is preferable to set it to 1 (info).
```cpp
log_one(trace) << "This is verbose output  (level 0)" << std::endl;
log_one(info) << "This is essential output (level 1)" << std::endl;
log_one(warn) << "This is a warning output (level 2)" << std::endl;
log_one(fatal) << "Farewell!" << std::endl;
```

The logging facility is implemented in `include/log.h`.

# Contacts

If you have any questions or concerns regarding FleCSPH, please contact Julien Loiseau (jloiseau@lanl.gov), 
Oleg Korobkin (korobkin@lanl.gov) and/or Hyun Lim (hyunlim@lanl.gov)
