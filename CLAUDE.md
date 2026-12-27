# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## ⚠️ MANDATORY REQUIREMENTS ⚠️

**🚨 CRITICAL: ALWAYS RUN FROM PROJECT ROOT 🚨**

- Always run all commands from the repository root
- **Use `make test`** - Never run test executables directly or use ctest manually
- **Use relative paths** - All paths should be relative to project root (e.g., `./build/simple.x`)
- **Build system is CMake via `make`** (CMake + Ninja in `build/`)
- **Do not use `fpm`** - `fpm` support is experimental and must not be used for development, testing, or performance work
- **No data in Git**: never commit equilibria, run output, logs, images, archives or build
  products, also not for a while on a branch. Published data go to Zenodo or a release and
  are downloaded with a checksum (`cmake/TestData.cmake`), benchmark results go to the
  benchmark repositories, and scratch files stay outside the checkout. Stage explicit
  paths, never `git add -A` or `git add .`
- **Never bypass `tools/check_repo_files.py`** (`--no-verify`, a renamed file, a raised
  limit). It runs before each commit and on each pull request, and a pull request is
  merged only after it passed. A new entry in its `ALLOWED` table needs the user's
  approval

## Build System and Commands

### Building
- **Primary build**: `make` - Uses CMake with Ninja generator to build in `build/` directory
- **Python package**: Build via scikit-build-core (see pyproject.toml)
- **Clean build**: `make clean` - Removes build directory
- **Reconfigure**: `make reconfigure` - Forces CMake reconfiguration

### Testing
- **Run tests**: `make test` - Runs all tests including slow ones (excludes regression tests)
- **Fast tests only**: `make test-fast` - Excludes slow and regression tests
- **All tests**: `make test-regression` - Includes all tests including regression tests
- **Python tests**: Located in `test/python/` directory
- **Golden records**: `test/golden_record/`, run by `make test-regression`
- **Review evidence**: Nontrivial pull requests must fill `.github/pull_request_template.md`; see `CONTRIBUTING.md` for risk tiers, correctness contracts, and golden-record rules
- **PR labels**: Every pull request needs exactly one `tier/T0` through `tier/T4` label and one size label. Size labels use changed lines: `size/XS` <= 10, `size/S` <= 100, `size/M` <= 300, `size/L` <= 1000, `size/XL` > 1000
- **Verbose output**: Now default for all test targets. Use `VERBOSE=0` to disable
- **Single test**: `make test TEST=test_name` - Run specific test by name

### Build Configuration
- Preferred build for normal development, tests, and physics runs: `make CONFIG=Fast`
- Use plain Release (`-DCMAKE_BUILD_TYPE=Release`) only when you need the portable non-native profile for bug triage or compatibility checks
- Available types: Release, Debug, Profile, Fast
- Change config: `make CONFIG=Debug`
- Prefer `Fast` unless you are deliberately switching to `Release`, `Debug`, or `Profile` for a specific debugging task.

### Dependencies
- Build tools: CMake (>= 3.22), Ninja, git
- Compiler: GNU Fortran (gfortran)
- Required libraries: LAPACK/BLAS. NetCDF and HDF5 files are read and written through Fortio, fetched with the build; no NetCDF or HDF5 library is needed.
- Auto-fetched: libneo, fortplot (via FetchContent)
- Optional: OpenMP (enabled by default), CGAL (off by default)
- Python interface: numpy, f90wrap (for building pysimple)

### GVEC Input
- SIMPLE links no GVEC library at runtime
- Convert GVEC output with `tools/gvec_to_boozer_chartmap.py` to an extended Boozer chartmap NetCDF (schema: `docs/boozer-chartmap-schema.rst`), then set it as `field_input`/`refcoord_input`

## Architecture Overview

SIMPLE is a symplectic particle orbit tracer for fusion plasma physics, designed for stellarator optimization with VMEC equilibria.

### Core Module Structure

**Main Components:**
- `simple_main.f90`: Sequence of a run. Its parts are in `run_*.f90`, `step_*.f90`, `scalar_trace.f90` and `vector_trace.f90` (see `docs/development/architecture.rst`)
- `simple.f90`: Core `Tracer` type and orbit integration interfaces
- `params.f90`: Centralized configuration via namelist input

**Field System** (`src/field/`):
- Abstract `magnetic_field_t` base class in `field_base.f90`
- VMEC implementation in `field_vmec.f90`
- Canonical coordinates: Boozer, flux, Meiss, Albert variants
- Runtime field selection via function pointers
- **Detailed documentation**: See `docs/development/design/coordinates-and-fields.md` for comprehensive coverage of coordinate systems, field representations, magfie interface, splined fields, canonical coordinates, and libneo integration

**⚠️ MAINTENANCE REQUIREMENT**: When changing or refactoring ANY code related to coordinates or fields, you MUST revise `docs/development/design/coordinates-and-fields.md` to reflect the current reality. This includes changes to:
- Coordinate system implementations (VMEC, chartmap, Cartesian)
- Magnetic field classes and their evaluation
- magfie interface modes and procedure pointers
- Splined field construction or evaluation
- Canonical coordinate transformations
- libneo coordinate API usage

**Integration System:**
- `orbit_symplectic_base.f90`: Base integrator types and RK coefficients
- `orbit_symplectic.f90`: Symplectic methods (Euler, midpoint, Gauss, Lobatto)
- `orbit_symplectic_quasi.f90`: Quasi-symplectic and RK45 methods

**Coordinate Transformations** (`coordinates/`):
- VMEC ↔ Cylindrical ↔ Cartesian transformations
- Extensible via function pointers

**Particle Management:**
- `samplers.f90`: Surface/volume/file-based particle initialization
- `classification.f90`: Trapped/passing and regular/chaotic orbit classification

### Key Design Patterns

- **Strategy Pattern**: Field evaluation with runtime method selection
- **Template Method**: Common integration interface with specialized implementations
- **Abstract Base**: Extensible field representations

### Data Flow
1. Load VMEC equilibrium and configuration from `simple.in`
2. Initialize particles via selected sampling method
3. Parallel orbit integration (one particle per OpenMP thread)
4. Output confinement statistics and trajectories

### Main Executable
- `simple.x`: Primary executable requiring `simple.in` and VMEC file
- Example inputs in `examples/simple.in` and downloadable `wout.nc`

### Library and Python Interface
- `src/simple_api.f90`: Fortran library interface (configuration, sampling, tracing, single-orbit diagnostics); `simple.x` runs the same phases from `simple_main::main`
- `pysimple` (`python/pysimple/`): thin wrapper of `simple_api` and `params`; `pysimple.init(config="simple.in")` reproduces `simple.x`. Guide: `python/README.rst`
- `examples/simple_full.in`: every `&config`/`&profiles` key at its default; `test_config_reference` keeps it in sync

### Output Files
- `confined_fraction.dat`: Main confinement statistics over time
- `times_lost.dat`: Individual particle loss times and classification
- `start.dat`: Initial conditions (input/output depending on `start`)
- `fort.6601`: Newton iteration convergence diagnostics

### Example Usage
- Download test VMEC file: `wget https://raw.githubusercontent.com/hiddenSymmetries/simsopt/912bdcc729d95433518c71df82b8cc45287908b3/tests/test_files/wout_LandremanPaul2021_QA_reactorScale_lowres_reference.nc -O wout.nc`
- Run with example input: `./build/simple.x` (requires `simple.in` in working directory)

- Some important routines on fields and splines and ode integrators are found in ../libneo which is built and linked as a dependency in our build process

## CRITICAL: Angle Conventions

**ALL angles in SIMPLE are ALWAYS in RADIANS** - both theta (poloidal) and zeta (toroidal).

Large angle values (e.g., 697 rad, 1310 rad) are normal and expected! They represent:
- Multiple toroidal/poloidal turns from field line following
- Angles are NOT wrapped to [0, 2π] during integration
- 697 radians ≈ 111 toroidal turns

**NEVER assume large angle values are in degrees!**

This applies to:
- start.dat files (input)
- times_lost.dat files (output)
- All internal coordinate representations
