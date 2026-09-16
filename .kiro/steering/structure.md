# Project Structure

## Source Directories

```
hexed/
├── include/          # Public C++ headers (.hpp) — all library API lives here
├── libhexed/         # C++ implementation files (.cpp) for the library
├── execs/            # C++ entry points: hil.cpp, hexecute.cpp, test.cpp
├── test/             # Catch2 unit tests — one file per class (test_ClassName.cpp)
├── test_assets/      # Static test input files (IGES, STEP, CSV geometry)
├── hil/              # HIL preload scripts (.hil) that are executed before user scripts to define some of the builtin variables
│   ├── hexed.hil             # Top-level: sources input/output/macro files
│   ├── input_parameters.hil  # All solver input parameter defaults + docs
│   ├── output_parameters.hil # Output/post-processing parameter defaults
│   ├── solver_macros.hil     # High-level simulation macros
│   └── builtin.hil           # Built-in HIL language primitives
├── python/
│   └── hexedpy/      # Python package
│       ├── _build.py         # Top-level build script (defines Hexed C_project)
│       ├── build_utils.py    # Custom build framework (Buildable, Compiler, etc.)
│       ├── _wrappers.py      # Python wrappers around hexecute/HIL
│       ├── _fit_geom.py      # Geometry fitting utilities
│       └── utils.py          # General Python utilities
├── doc/              # Doxygen source (.dox files, images, config)
├── samples/          # Complete HIL simulation setups (one subdirectory per case)
├── regression_tests/ # Regression test scripts
├── script/           # Developer/utility scripts (benchmarking, post-processing, install)
│   └── install/      # Auto-generated source files and install helper scripts
└── build*/           # Build output directories (not source — never edit these)
```

## Build Output Layout (inside each `build*/`)

```
{build_dir}/
├── bin/              # Compiled executables: hil, hexecute, hexed_test
├── lib/              # Shared libraries: libhexed.so and dependencies
├── include/hexed/    # Copied + configured headers (used during compilation)
├── object/           # Compiled .o files (mirrors source tree structure)
├── libhexed/         # Auto-generated .cpp files (Gauss quadrature, config)
├── python_package/   # Assembled hexedpy package ready for wheel build
└── cache/            # Build option cache files (one file per option)
```

## File Conventions

- **Headers**: `include/Class_name.hpp` — one class per file, named after the class
- **Sources**: `libhexed/Class_name.cpp` — mirrors include/ naming
- **Tests**: `test/test_Class_name.cpp` — mirrors include/ naming
- **Config templates**: files ending in `.in` are processed by the build system to substitute options (e.g. `config.hpp.in` → `config.hpp`)
- **Swap files**: Ignore any `.*.swp` files. These are temporary files created by the Vim editor.
- **Function/Namespace files**: Although files usually contain one class, sometimes instead they contain one function or namespace.
  In this case, the file names and locations should follow the same pattern as for classes, but with the name of the function or namespace instead.

## C++ Namespace & Header Guard Pattern

Use the following header guard macro: `HEXED_<FILENAME_UPPERCASE>_HPP_`
```cpp
#ifndef HEXED_<FILENAME_UPPERCASE>_HPP_
#define HEXED_<FILENAME_UPPERCASE>_HPP_

namespace hexed {
// all library code lives in the hexed namespace
}
#endif
```

- Everything in `libhexed` must be in the `hexed` namespace
- Macros must be prefixed `HEXED_` or `#undef`'d after use
- No `using namespace` anywhere

## Code Style Summary

- **Indentation**: 2 spaces (C++), 4 spaces (Python). Access control specifiers (`public`, `private`, `protected`) shall have the same indentation level as member declarations.
- **Line length**: 120 characters max
- **Brace style**: One True Brace Style — opening brace on same line as control clause. This should be true even for function and class definitions.
- **Naming**: `snake_case` for everything except classes and macros.
  Classes shall use snake case but with the first letter capitalized (e.g., `Accessible_mesh`).
  Macros shall be all caps.
- **Private members**: prefixed with single underscore (`_member`)
- **No tabs**, no trailing spaces
- **Abbreviations** encouraged in local scope (see `doc/conventions.dox` for the canonical list)
- **Line breaks**: Each line shall have only one code statement.
  If a statement exceeds the line length, first try to break it into two statements.
  If the result is ugly or risks performance overhead, then break the statement into multiple lines.
  In markdown, docstrings, or other text formats, each line shall contain only one sentence, and sentences should be broken as necessary to satisfy the line length.
- **One-liner blocks**: If exactly one statement is guarded by a loops or an `if` statements without an `else`, that statement may be placed on the same line as the loop if doing so does not exceed the max line length.
  Multiple loop declarations and/or `if`s may be combined this way as well.
  Do this if and only if it does not make the code less readable.
- **Legacy code**: I have changed the style over time, so you may encounter code that does not conform to the latest style specifications.
  If that happens, make incremental improvements to any code segments you are directly working with to avoid propagating non-conforming style.

## HIL File Conventions

HIL (Hexed Interface Language) files configure and drive simulations:
- Consult `doc/hil.dox` for the syntax.
- Most simulation parameters with defaults live in `hil/input_parameters.hil`, whereas some are defined by `Case` or `Input`. Consult these before adding new parameters.
