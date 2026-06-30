# Tech Stack & Build System

## Language & Standard
- **C++23** — all library and executable code (`-std=c++23 -pedantic`)
- **Python 3** — build system, scripting utilities, and the `hexedpy` wrapper package

## Key Libraries
| Library | Version | Role |
|---------|---------|------|
| Eigen | 3.4.0 | Linear algebra (vectors, matrices, dense solvers) |
| HDF5 | 1.14.4.3 | Mesh and state file I/O (native format) |
| XDMF / libxml2 | master / 2.12.7 | Optional visualization format wrapper |
| Catch2 | 3.6.0 | C++ unit test framework |
| OpenMPI | system | MPI parallelism (`mpicc`/`mpic++` compiler wrapper) |
| Boost | 1.85.0 | Required by XDMF (chrono library only) |

All dependencies are **downloaded and built from source** into the build directory by the build system — no system-wide installation of C++ deps is required (except a C++ compiler and Python 3).

## Build System
The build system is a **custom Python framework** (`python/hexedpy/build_utils.py`) — not CMake or Make at the top level. It manages dependency resolution, incremental rebuilds, and configuration.

Entry point:
```bash
python3 build.py [options]
```

Options are specified in the form `--option_name=value`.
Option values are cached in the build directory, so recompiling from an existing build directory will remember the options from the previous build, except for any that you explicitly override.
Changing options that affect the compiler commands (including `build_mode` and `compiler`) will require all files to be recompiled, which can take a long time.
Usually, you should use the build directory `build_debug`.
If you want to use specific compile options you want to use, first check if there is an existing build directory that has suitable options cached, and if there isn't, ask the user for guidance.
Beware of any really old build directories, as they may have been created with an older version of the build system.

### Common Build Options
| Option | Default | Description |
|--------|---------|-------------|
| `build_dir` | `build` | Directory to in which to build the code (must start with `build`, created if not found) |
| `build_mode` | `release` | `release` or `debug` |
| `compiler` | `gcc` | `gcc`, `clang`, or `mpicc` (enables MPI) |
| `max_row_size` | `8` | Maximum polynomial row size compiled in |
| `threaded` | `true` | Enable OpenMP threading |
| `n_threads` | CPU count | Number of OpenMP threads |
| `sanitize` | `false` (release) / `true` (debug) | Enable ASan/UBSan/LSan |
| `build_tests` | `true` | Build unit test binary |
| `run_tests` | `false` (release) / `true` (debug) | Run tests after build |
| `build_docs` | `false` | Build Doxygen documentation |
| `build_wheel` | `true` (release) | Build Python wheel |
| `mpi_command` | `mpirun -np 4` | Command used to launch MPI tests |
| `architecture` | `native` | `-march` target; use `any` for portable builds |
| `test_args` | (empty) | Arguments to pass to Catch2 framework, usually test filters |

### Common Build Commands
```bash
# Release build with no tests
python3 build.py --run_tests=false

# Debug build with sanitizers and tests
python3 build.py --build_dir=build_debug
```

## Testing
- Framework: **Catch2 v3** (`catch2/catch_all.hpp`)
- Test binary: `{build_dir}/bin/hexed_test`
- Test sources: `test/test_*.cpp`
- Sanitizers (ASan, UBSan, LSan) are enabled by default in debug mode
- Command: **Run tests using the build script! Do not attempt to run the test binary directly.**
  Depending on the cached option values, you may need to pass `--run_tests=true` to the build script.
  If you want to run the tests with only 1 MPI rank, use `--mpi_command="mpirun -np 1"`.
- Filters: Some of the unit tests are slow, so if you're testing a change with narrow scope, you should use test filters to speed it up.
  Filters are passed with the `--test_args` build option.
  For example, to run the test case `Tree`, you could do `python3 build.py --build_dir=build_debug --test_args=Tree`.
  If you want to run ALL the unit tests for some reason, explicitly passing `--test_args=` (note empty argument value) will clear any filters cached from the previous build.

## Documentation
- **Doxygen** — C++ API docs generated from `.dox` files in `doc/` and inline comments
- Build with `python3 build.py` (the default build directory `build` should always have `--build_docs=true` cached).
- Output: `{build_dir}/doc/html/index.html`

## Compiler Requirements
- GCC or Clang with C++23 support
- `mpicc`/`mpic++` for MPI builds (package: `libopenmpi-dev`)
- Python 3 with `pip`
