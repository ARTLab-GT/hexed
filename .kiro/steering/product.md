# Hexed — Product Overview

Hexed is an open-source **Discontinuous Galerkin (DG) CFD solver** with automated, unstructured quad/hex meshing. It targets compressible flow simulations (Euler, Navier-Stokes, RANS k-ω) in 2D and 3D.

## Core Capabilities
- **Automated meshing**: Octree/quadtree base mesh with adaptive mesh refinement (AMR), geometry extrusion, and surface snapping from IGES geometry files.
- **DG discretization**: High-order nodal DG on quad/hex elements. Row size (polynomial degree + 1) is a key runtime parameter.
- **Physics**: Inviscid (Euler), laminar viscous (Navier-Stokes), and turbulent (RANS k-ω) compressible flow.
- **Parallelism**: Shared-memory via OpenMP threads and distributed-memory via MPI.
- **HIL scripting**: Hexed Input Language (HIL) — a domain-specific expression language used to configure and drive simulations.
- **Python API**: `hexedpy` package wraps the C++ library and build system.

## Primary Interfaces
- `hil` — Basic HIL interpreter for demonstrating the input scripting language
- `hexecute` — Full HIL interpreter that can run the solver. It primarily uses input scripts, but can also be used interactively.
- `libhexed` — C++ shared library for implementing alternative frontends.
- `hexedpy` — Python package which installs `hexecute` and the HIL runtime and also includes Python utilities for pre/post processing.

## Domain Terminology
- **Row size**: polynomial degree + 1 (e.g. row size 4 = 3rd-order DG)
- **Kernel**: performance-critical low-level numerical routine
- **Node / vertex**: "node" = quadrature/interpolation point inside an element; "vertex" = shared corner between elements
- **State vector**: `[momentum_0, ..., momentum_{n-1}, density, total_energy, (TKE, Bassi_dissipation)]` (nonstandard order)
- **Bassi dissipation**: `ρ ln ω` — log-transformed turbulence variable used for numerical stability
- All quantities are SI unless stated otherwise; angles in radians.
