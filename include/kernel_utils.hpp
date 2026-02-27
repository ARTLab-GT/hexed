#ifndef HEXED_KERNEL_UTILS_HPP_
#define HEXED_KERNEL_UTILS_HPP_

#include <kernels.hpp>
#include <Spatial.hpp>

#define COMPUTE_CONVECTION(Pde_templ, ...) { \
  Vector_view<Hard_kernel_connection> car_cons(mesh.car_connections); \
  Vector_view<Hard_kernel_connection> def_cons(mesh.def_connections); \
  Vector_view<std::vector<Kernel_face_refinement>&, std::vector<Kernel_face_refinement>> face_refs(mesh.face_refinements); \
  Vector_view<std::array<std::vector<double*>, 2>&, std::array<std::vector<double*>, 2>> remote_faces(mesh.remote_faces); \
  (*kernel_factory<Spatial<Pde_templ, false>::Neighbor>(mesh.n_dim, mesh.row_size, opts.i_stage, mesh.mask_level, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(car_cons, opts.stopwatch["cartesian"], "neighbor"); \
  (*kernel_factory<Spatial<Pde_templ,  true>::Neighbor>(mesh.n_dim, mesh.row_size, opts.i_stage, mesh.mask_level, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(def_cons, opts.stopwatch["deformed" ], "neighbor"); \
  (*kernel_factory<Spatial<Pde_templ, false>::Restrict_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var))(face_refs, opts.stopwatch["prolong/restrict"]); \
  (*kernel_factory<Spatial<Pde_templ, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 1, 0, mesh.n_var))(remote_faces, opts.stopwatch["transfer"]); \
  (*kernel_factory<Spatial<Pde_templ, false>::Local>(mesh.n_dim, mesh.row_size, mesh.basis, opts.dt, opts.i_stage, opts.compute_residual, opts.use_filter, opts.mask, opts.conv_substep, opts.implicit_opts, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.car_elems, opts.stopwatch["cartesian"], "local"); \
  (*kernel_factory<Spatial<Pde_templ,  true>::Local>(mesh.n_dim, mesh.row_size, mesh.basis, opts.dt, opts.i_stage, opts.compute_residual, opts.use_filter, opts.mask, opts.conv_substep, opts.implicit_opts, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.def_elems, opts.stopwatch["deformed" ], "local"); \
  (*kernel_factory<Spatial<Pde_templ, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 0, 0, mesh.n_var))(remote_faces, opts.stopwatch["transfer"]); \
  (*kernel_factory<Spatial<Pde_templ, false>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var))(face_refs, opts.stopwatch["prolong/restrict"]); \
  ++opts.stopwatch["prolong/restrict"].work_units_completed; \
}

#define COMPUTE_DIFFUSION(Pde_templ, ...) { \
  Vector_view<Hard_kernel_connection> car_cons(mesh.car_connections); \
  Vector_view<Hard_kernel_connection> def_cons(mesh.def_connections); \
  Vector_view<std::vector<Kernel_face_refinement>&, std::vector<Kernel_face_refinement>> face_refs(mesh.face_refinements); \
  Vector_view<std::array<std::vector<double*>, 2>&, std::array<std::vector<double*>, 2>> remote_faces(mesh.remote_faces); \
  (*kernel_factory<Spatial<Pde_templ, false>::Neighbor>(mesh.n_dim, mesh.row_size, opts.i_stage, mesh.mask_level, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(car_cons, opts.stopwatch["cartesian"], "neighbor"); \
  (*kernel_factory<Spatial<Pde_templ,  true>::Neighbor>(mesh.n_dim, mesh.row_size, opts.i_stage, mesh.mask_level, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(def_cons, opts.stopwatch["deformed" ], "neighbor"); \
  (*kernel_factory<Spatial<Pde_templ, false>::Restrict_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var))(face_refs, opts.stopwatch["prolong/restrict"]); \
  (*kernel_factory<Spatial<Pde_templ, false>::Restrict_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var, false, true))(face_refs, opts.stopwatch["prolong/restrict"]); \
  (*kernel_factory<Spatial<Pde_templ, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 1, 0, mesh.n_var))(remote_faces, opts.stopwatch["transfer"]); \
  (*kernel_factory<Spatial<Pde_templ, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 1, 1, mesh.n_var))(remote_faces, opts.stopwatch["transfer"]); \
  (*kernel_factory<Spatial<Pde_templ, false>::Local>(mesh.n_dim, mesh.row_size, mesh.basis, opts.dt, opts.i_stage, opts.compute_residual, opts.use_filter, opts.mask, opts.conv_substep, opts.implicit_opts, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.car_elems, opts.stopwatch["cartesian"], "local"); \
  (*kernel_factory<Spatial<Pde_templ,  true>::Local>(mesh.n_dim, mesh.row_size, mesh.basis, opts.dt, opts.i_stage, opts.compute_residual, opts.use_filter, opts.mask, opts.conv_substep, opts.implicit_opts, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.def_elems, opts.stopwatch["deformed" ], "local"); \
  if (!opts.i_stage) { \
    (*kernel_factory<Spatial<Pde_templ, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 0, 1, mesh.n_var))(remote_faces, opts.stopwatch["transfer"]); \
    (*kernel_factory<Spatial<Pde_templ, false>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var, true, true))(face_refs, opts.stopwatch["prolong/restrict"]); \
    flux_bc(); \
    (*kernel_factory<Spatial<Pde_templ, false>::Neighbor_reconcile>(mesh.n_dim, mesh.row_size, mesh.mask_level))(car_cons, opts.stopwatch["cartesian"], "neighbor"); \
    (*kernel_factory<Spatial<Pde_templ,  true>::Neighbor_reconcile>(mesh.n_dim, mesh.row_size, mesh.mask_level))(def_cons, opts.stopwatch["deformed" ], "neighbor"); \
    (*kernel_factory<Spatial<Pde_templ, false>::Restrict_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var, true, true))(face_refs, opts.stopwatch["prolong/restrict"]); \
    (*kernel_factory<Spatial<Pde_templ, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 1, 1, mesh.n_var))(remote_faces, opts.stopwatch["transfer"]); \
    (*kernel_factory<Spatial<Pde_templ, false>::Reconcile_ldg_flux>(mesh.n_dim, mesh.row_size, mesh.basis, opts.dt, opts.i_stage, opts.compute_residual, opts.use_filter, opts.mask, opts.conv_substep, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.car_elems, opts.stopwatch["cartesian"], "reconcile LDG flux"); \
    (*kernel_factory<Spatial<Pde_templ,  true>::Reconcile_ldg_flux>(mesh.n_dim, mesh.row_size, mesh.basis, opts.dt, opts.i_stage, opts.compute_residual, opts.use_filter, opts.mask, opts.conv_substep, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.def_elems, opts.stopwatch["deformed" ], "reconcile LDG flux"); \
  } \
  (*kernel_factory<Spatial<Pde_templ, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 0, 0, mesh.n_var))(remote_faces, opts.stopwatch["transfer"]); \
  (*kernel_factory<Spatial<Pde_templ,  true>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var))(face_refs, opts.stopwatch["prolong/restrict"]); \
}

#define COMPUTE_MAX_DT(Pde_templ, ...) { \
  return std::min((*kernel_factory<Spatial<Pde_templ, false>::Max_dt>(mesh.n_dim, mesh.row_size, mesh.basis, local_time, opts.use_filter, msc, msd, calc_ts_ratio, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.car_elems, opts.stopwatch["cartesian"], "compute time step"), \
                  (*kernel_factory<Spatial<Pde_templ,  true>::Max_dt>(mesh.n_dim, mesh.row_size, mesh.basis, local_time, opts.use_filter, msc, msd, calc_ts_ratio, mesh.n_var __VA_OPT__(,) __VA_ARGS__))(mesh.def_elems, opts.stopwatch["deformed" ], "compute time step")); \
}

#endif
