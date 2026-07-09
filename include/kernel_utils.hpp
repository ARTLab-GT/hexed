#ifndef HEXED_KERNEL_UTILS_HPP_
#define HEXED_KERNEL_UTILS_HPP_

#include <kernels.hpp>
#include <Spatial.hpp>

#if HEXED_OBSESSIVE_TIMING
  #define STOPWATCH(name, ...) , opts.stopwatch[name] __VA_OPT__(,) __VA_ARGS__
#else
  #define STOPWATCH(name, ...)
#endif

#if HEXED_USE_MPI && HEXED_OBSESSIVE_TIMING
  #define SYNCH_TIMING(i) { \
    opts.stopwatch["barrier" #i].start(); \
    MPI_Barrier(MPI_COMM_WORLD); \
    opts.stopwatch["barrier" #i].pause(); \
    ++opts.stopwatch["barrier" #i].work_units_completed; \
  }
#else
  #define SYNCH_TIMING(i)
#endif

#define SETUP \
  Vector_view<Hard_kernel_connection> car_cons(mesh.car_connections); \
  Vector_view<Hard_kernel_connection> def_cons(mesh.def_connections); \
  Vector_view<std::vector<Kernel_face_refinement>&, std::vector<Kernel_face_refinement>> face_refs(mesh.face_refinements); \
  Empty_sequence<int> empty_seq; \

#define COMPUTE_CONVECTION(Pde_templ, ...) { \
  SETUP \
  (*kernel_factory<Spatial<Pde_templ, false>::Neighbor>(mesh.n_dim, mesh.row_size, opts.i_stage, mesh.mask_level, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(car_cons STOPWATCH("cartesian", "neighbor")); \
  (*kernel_factory<Spatial<Pde_templ,  true>::Neighbor>(mesh.n_dim, mesh.row_size, opts.i_stage, mesh.mask_level, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(def_cons STOPWATCH("deformed" , "neighbor")); \
  (*kernel_factory<Spatial<Pde_templ, false>::Restrict_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var))(face_refs STOPWATCH("prolong/restrict")); \
  SYNCH_TIMING(0) \
  if (mesh.is_distributed) (*kernel_factory<Spatial<Pde_templ, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 1, 1, 0, false, mesh.n_var, mesh.remote_face_data, mesh.requests))(empty_seq STOPWATCH("transfer")); \
  (*kernel_factory<Spatial<Pde_templ, false>::Local>(mesh.n_dim, mesh.row_size, mesh.basis, opts.dt, opts.i_stage, opts.compute_residual, false, opts.mask, opts.conv_substep, opts.implicit_opts, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.car_elems STOPWATCH("cartesian", "local")); \
  (*kernel_factory<Spatial<Pde_templ,  true>::Local>(mesh.n_dim, mesh.row_size, mesh.basis, opts.dt, opts.i_stage, opts.compute_residual, false, opts.mask, opts.conv_substep, opts.implicit_opts, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.def_elems STOPWATCH("deformed" , "local")); \
  SYNCH_TIMING(1) \
  constexpr bool has_grad = Pde_templ<3, 2>::has_gradient && HEXED_EXTRAP_GRAD_VARS; \
  if (mesh.is_distributed) (*kernel_factory<Spatial<Pde_templ, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 0, 1, has_grad, false, mesh.n_var, mesh.remote_face_data, mesh.requests))(empty_seq STOPWATCH("transfer")); \
  (*kernel_factory<Spatial<Pde_templ, false>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var))(face_refs STOPWATCH("prolong/restrict")); \
  if constexpr (has_grad && HEXED_EXTRAP_GRAD_VARS) (*kernel_factory<Spatial<Pde_templ,  true>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var, false, true))(face_refs STOPWATCH("prolong/restrict")); \
}

#define COMPUTE_DIFFUSION(Pde_templ, ...) { \
  SETUP \
  (*kernel_factory<Spatial<Pde_templ, false>::Neighbor>(mesh.n_dim, mesh.row_size, opts.i_stage, mesh.mask_level, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(car_cons STOPWATCH("cartesian", "neighbor")); \
  (*kernel_factory<Spatial<Pde_templ,  true>::Neighbor>(mesh.n_dim, mesh.row_size, opts.i_stage, mesh.mask_level, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(def_cons STOPWATCH("deformed" , "neighbor")); \
  (*kernel_factory<Spatial<Pde_templ, false>::Restrict_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var))(face_refs STOPWATCH("prolong/restrict")); \
  (*kernel_factory<Spatial<Pde_templ, false>::Restrict_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var, false, true))(face_refs STOPWATCH("prolong/restrict")); \
  SYNCH_TIMING(2) \
  if (mesh.is_distributed) (*kernel_factory<Spatial<Pde_templ, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 1, 1, 1, false, mesh.n_var, mesh.remote_face_data, mesh.requests))(empty_seq STOPWATCH("transfer")); \
  (*kernel_factory<Spatial<Pde_templ, false>::Local>(mesh.n_dim, mesh.row_size, mesh.basis, opts.dt, opts.i_stage, opts.compute_residual, false, opts.mask, opts.conv_substep, opts.implicit_opts, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.car_elems STOPWATCH("cartesian", "local")); \
  (*kernel_factory<Spatial<Pde_templ,  true>::Local>(mesh.n_dim, mesh.row_size, mesh.basis, opts.dt, opts.i_stage, opts.compute_residual, false, opts.mask, opts.conv_substep, opts.implicit_opts, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.def_elems STOPWATCH("deformed" , "local")); \
  if (!opts.i_stage) { \
    SYNCH_TIMING(4) \
    if (mesh.is_distributed) (*kernel_factory<Spatial<Pde_templ, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 0, 0, 1, false, mesh.n_var, mesh.remote_face_data, mesh.requests))(empty_seq STOPWATCH("transfer")); \
    (*kernel_factory<Spatial<Pde_templ, false>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var, true, true))(face_refs STOPWATCH("prolong/restrict")); \
    flux_bc(); \
    (*kernel_factory<Spatial<Pde_templ, false>::Neighbor_reconcile>(mesh.n_dim, mesh.row_size, mesh.mask_level))(car_cons STOPWATCH("cartesian", "neighbor")); \
    (*kernel_factory<Spatial<Pde_templ,  true>::Neighbor_reconcile>(mesh.n_dim, mesh.row_size, mesh.mask_level))(def_cons STOPWATCH("deformed" , "neighbor")); \
    (*kernel_factory<Spatial<Pde_templ, false>::Restrict_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var, true, true))(face_refs STOPWATCH("prolong/restrict")); \
    SYNCH_TIMING(5) \
    if (mesh.is_distributed) (*kernel_factory<Spatial<Pde_templ, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 1, 0, 1, false, mesh.n_var, mesh.remote_face_data, mesh.requests))(empty_seq STOPWATCH("transfer")); \
    (*kernel_factory<Spatial<Pde_templ, false>::Reconcile_ldg_flux>(mesh.n_dim, mesh.row_size, mesh.basis, opts.dt, opts.i_stage, opts.compute_residual, false, opts.mask, opts.conv_substep, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.car_elems STOPWATCH("cartesian", "reconcile LDG flux")); \
    (*kernel_factory<Spatial<Pde_templ,  true>::Reconcile_ldg_flux>(mesh.n_dim, mesh.row_size, mesh.basis, opts.dt, opts.i_stage, opts.compute_residual, false, opts.mask, opts.conv_substep, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.def_elems STOPWATCH("deformed" , "reconcile LDG flux")); \
  } \
  SYNCH_TIMING(6) \
  if (mesh.is_distributed) (*kernel_factory<Spatial<Pde_templ, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 0, 1, HEXED_EXTRAP_GRAD_VARS, false, mesh.n_var, mesh.remote_face_data, mesh.requests))(empty_seq STOPWATCH("transfer")); \
  (*kernel_factory<Spatial<Pde_templ,  true>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var))(face_refs STOPWATCH("prolong/restrict")); \
  if constexpr (HEXED_EXTRAP_GRAD_VARS) (*kernel_factory<Spatial<Pde_templ,  true>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var, false, true))(face_refs STOPWATCH("prolong/restrict")); \
}

#define COMPUTE_MAX_DT(Pde_templ, ...) { \
  return std::min((*kernel_factory<Spatial<Pde_templ, false>::Max_dt>(mesh.n_dim, mesh.row_size, mesh.basis, local_time, false, msc, msd, calc_ts_ratio, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.car_elems STOPWATCH("cartesian", "compute time step")), \
                  (*kernel_factory<Spatial<Pde_templ,  true>::Max_dt>(mesh.n_dim, mesh.row_size, mesh.basis, local_time, false, msc, msd, calc_ts_ratio, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.def_elems STOPWATCH("deformed" , "compute time step"))); \
}

#endif
