#include <fstream>
#include <iostream>
#include <H5Cpp.h>

#include <hexed/config.hpp>
#include <hexed/Solver.hpp>
#include <hexed/Tecplot_file.hpp>
#include <hexed/Vis_data.hpp>
#include <hexed/Xdmf_wrapper.hpp>
#include <hexed/iterative.hpp>
#include <hexed/Gauss_lobatto.hpp>
#include <hexed/Face_permutation.hpp>
#include <hexed/Row_index.hpp>
#include <hexed/stabilizing_art_visc.hpp>
#include <hexed/Array.hpp>
#include <hexed/vis_variables.hpp>
#include <hexed/Printer.hpp>

namespace hexed {

const double dirk2_gamma = 1 - std::sqrt(.5);

Kernel_mesh& Solver::_kernel_mesh() {
  return _preti_masks[0]->kernel_mesh;
}

void Solver::_put_cache() {
  auto& elems = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    double* state = elems[i_elem].state();
    double* cache = elems[i_elem].residual_cache();
    for (int i_dof = 0; i_dof < params.n_dof(); ++i_dof) cache[i_dof] = state[i_dof];
  }
}

void Solver::_get_cache() {
  auto& elems = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    double* state = elems[i_elem].state();
    double* cache = elems[i_elem].residual_cache();
    for (int i_dof = 0; i_dof < params.n_dof(); ++i_dof) state[i_dof] = cache[i_dof];
  }
}

double Solver::_max_roughness() {
  double relative = _namespace->get<double>("max_roughness_relative")*_namespace->get<double>("reference_length");
  return std::min(_namespace->get<double>("max_roughness_absolute"), relative);
}

double max_fun(double x, double y) {return std::max(x, y);}
double min_fun(double x, double y) {return std::min(x, y);}

void Solver::share_vertex_data(std::function<double&(Element&, int i_vertex)> access_fun, bool minmax) {
  share_vertex_data(access_fun, access_fun, minmax);
}

void Solver::share_vertex_data(std::function<double(Element&, int i_vertex)> get,
                               std::function<double&(Element&, int i_vertex)> set,
                               bool minmax) {
  int nv = params.n_vertices();
  auto verts = acc_mesh->shape_vertices();
  auto& elements = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_vert = 0; i_vert < (Int)verts.size(); ++i_vert) {
    next::Vertex::Shared_value(verts[i_vert]).set(minmax ? -huge : huge);
  }
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    auto& elem = elements[i_elem];
    auto& shape = elem.shape();
    for (int i_vert = 0; i_vert < nv; ++i_vert) {
      next::Vertex::Shared_value shared(shape.vertex(i_vert));
      shared.set(get(elem, i_vert), minmax);
    }
  }
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    auto& elem = elements[i_elem];
    auto& shape = elem.shape();
    for (int i_vert = 0; i_vert < nv; ++i_vert) {
      next::Vertex::Shared_value shared(shape.vertex(i_vert));
      set(elem, i_vert) = shared.get();
    }
  }
}

void Solver::apply_state_bcs() {
  stopwatch["boundary conditions"].stopwatch.start();
  auto bc_cons {_preti_masks[_preti_level]->bound_cons};
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
    int bc_sn = bc_cons[i_con]->boundary_condition();
    acc_mesh->boundary_condition(bc_sn).apply_state(*bc_cons[i_con]);
    Array<double> ghost = bc_cons[i_con]->ghost().flow_state()(0);
    Array<double> inside = bc_cons[i_con]->inside().flow_state()(0);
    for (int i_var = 0; i_var < params.n_var; ++i_var) {
      for (int i_qpoint = 0; i_qpoint < params.n_face_qpoint(); ++i_qpoint) {
        if (!(std::abs(ghost(i_var)[i_qpoint]) < 1e10)) ghost(i_var)[i_qpoint] = inside(i_var)[i_qpoint];
      }
    }
  }
  stopwatch["boundary conditions"].stopwatch.pause();
  stopwatch["boundary conditions"].work_units_completed += bc_cons.size();
}

void Solver::apply_flux_bcs() {
  stopwatch["boundary conditions"].stopwatch.start();
  auto bc_cons {_preti_masks[_preti_level]->bound_cons};
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
    Boundary_connection* con = bc_cons[i_con];
    con->flux_cache() = con->inside().flow_state()(1);
    int bc_sn = con->boundary_condition();
    acc_mesh->boundary_condition(bc_sn).apply_flux(*con);
    Array<double> ghost = bc_cons[i_con]->ghost().flow_state()(1);
    for (int i_var = 0; i_var < params.n_var; ++i_var) {
      for (int i_qpoint = 0; i_qpoint < params.n_face_qpoint(); ++i_qpoint) {
        if (!(std::abs(ghost(i_var)[i_qpoint]) < 1e10)) ghost(i_var)[i_qpoint] = 0.;
      }
    }
  }
  stopwatch["boundary conditions"].stopwatch.pause();
  stopwatch["boundary conditions"].work_units_completed += bc_cons.size();
}

void Solver::apply_avc_diff_bcs() {
  stopwatch["boundary conditions"].stopwatch.start();
  auto bc_cons {acc_mesh->boundary_connections()};
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
    int bc_sn = bc_cons[i_con].boundary_condition();
    acc_mesh->boundary_condition(bc_sn).apply_diffusion(bc_cons[i_con]);
  }
  stopwatch["boundary conditions"].stopwatch.pause();
  stopwatch["boundary conditions"].work_units_completed += bc_cons.size();
}

void Solver::apply_avc_diff_flux_bcs() {
  stopwatch["boundary conditions"].stopwatch.start();
  auto bc_cons {acc_mesh->boundary_connections()};
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_con = 0; i_con < bc_cons.size(); ++i_con) {
    int bc_sn = bc_cons[i_con].boundary_condition();
    acc_mesh->boundary_condition(bc_sn).flux_diffusion(bc_cons[i_con]);
  }
  stopwatch["boundary conditions"].stopwatch.pause();
  stopwatch["boundary conditions"].work_units_completed += bc_cons.size();
}

void Solver::apply_fta_flux_bcs() {
  auto bc_cons {acc_mesh->boundary_connections()};
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
    bc_cons[i_con].ghost().flow_state()(1) = -bc_cons[i_con].inside().flow_state()(1);
  }
}

bool Solver::use_ldg() {
  return visc.is_viscous || therm_cond.is_viscous || use_art_visc;
}

double Solver::max_dt(double msc, double msd) {
  Kernel_options opts {
    stopwatch["cartesian"],
    stopwatch["deformed"],
    stopwatch["prolong/restrict"],
    0, 0, bool(_namespace->get<int>("use_filter")),
  };
  bool local_time = _time_scheme != explicit_unsteady;
  double stke_amb = _namespace->get<double>("freestream_specific_turbulent_kinetic_energy");
  double std_amb = _namespace->get<double>("freestream_specific_turbulent_dissipation");
  if (use_ldg()) {
    return max_dt_navier_stokes(_kernel_mesh(), opts, msc, msd, local_time, visc, therm_cond, stke_amb, std_amb);
  } else {
    return max_dt_euler(_kernel_mesh(), opts, msc, msd, local_time);
  }
}

void Solver::_init_face_state() {
  compute_write_face(_kernel_mesh());
  acc_mesh->transfer_face_data(0, 0, end);
  compute_prolong(_kernel_mesh());
  auto bc_cons {acc_mesh->boundary_connections()};
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
    int bc_sn = bc_cons[i_con].boundary_condition();
    acc_mesh->boundary_condition(bc_sn).init_cache(bc_cons[i_con]);
  }
  update_bound_conds();
}

Interpreter Solver::_interpreter() {
  Interpreter inter(std::vector<std::string>{});
  inter.variables = _namespace;
  return inter;
}

Solver::Solver(int n_dim, int row_size, Time_scheme time_scheme,
               Transport_model viscosity_model, Transport_model thermal_conductivity_model,
               Turbulence_model turbulence_model,
               std::shared_ptr<Namespace> space)
: params{2 + n_extra_stage(time_scheme), n_dim + 2 + 2*(turbulence_model == k_omega), n_dim, row_size}
, acc_mesh{new Accessible_mesh(params, turbulence_model)}
, basis{row_size}
, stopwatch{"(element*update)"}
, use_art_visc{false}
, fix_nonphys{false}
, av_rs{row_size}
, visc{viscosity_model}
, therm_cond{thermal_conductivity_model}
, turb{turbulence_model}
, _namespace{space}
, _implicit{false}
, _preti_level{0}
, _time_scheme{time_scheme}
, _iter{0}
{
  _namespace->assign_default("max_time_step", huge); // maximum allowed time step
  _namespace->assign_default("fix_nonphys_max_safety", .2); // staility ratio for fixing nonphysical state
  _namespace->assign_default("av_diff_ratio", .3); // ratio of diffusion time to advection width
  // final scaling parameter applied to artificial viscosity coefficient
  _namespace->assign_default("av_visc_mult", 1e2);
  // maximum artificial viscosity coefficient before scaling (i.e. nondimensional)
  _namespace->assign_default("av_unscaled_max", 5.);
  _namespace->assign_default("av_advect_max_safety", .7); // stability ratio for advection
  _namespace->assign_default("av_diff_max_safety", .7); // stability ratio for diffusion
  _namespace->assign_default("vis_art_visc_vars", 0);
  _namespace->assign_default("n_cheby_bl", 1);
  _namespace->assign_default("n_cheby_flow", 1);
  _namespace->assign_default("max_conv_sub_iters", 1);
  _namespace->assign_default("n_cheby_av", 1);
  _namespace->assign_default("cheby_safety", .9); // safety factor to apply to Chebyshev-acceleration
  _namespace->assign_default("bl_multirate", 0);
  _namespace->assign_default("bl_iters", 1);
  _namespace->assign_default("fix_iters", 0);
  _namespace->assign_default("use_filter", 0); // whether to use modal filter acceleration
  _namespace->assign_default<std::string>("working_dir", ".");
  _namespace->assign_default("iteration", 0);
  _namespace->assign_default("pseudotime_iteration", 0);
  _namespace->assign_default("flow_time", 0.);
  _namespace->assign("time_stage", 0);
  _namespace->assign("n_time_stages", n_total_stage(_time_scheme));
  _namespace->assign_default("art_visc_residual", 0.);
  status.set_time();
  // setup categories for performance reporting
  std::string unit = "(element*(time integration stage))";
  stopwatch.emplace("prolong/restrict", unit);
  stopwatch.emplace("fix nonphysical", "(element*(fix nonphysical iter))");
  stopwatch["fix nonphysical"].emplace("check nonphysical", "(element*update)");
  stopwatch.emplace("set art visc", stopwatch.work_unit_name);
  stopwatch["set art visc"].emplace("initialize", stopwatch.work_unit_name);
  stopwatch["set art visc"].emplace("advection", stopwatch.work_unit_name);
  stopwatch["set art visc"]["advection"].emplace("update", unit);
  stopwatch["set art visc"]["advection"].emplace("setup", stopwatch.work_unit_name);
  stopwatch["set art visc"]["advection"].emplace("BCs", unit);
  stopwatch["set art visc"].emplace("diffusion", stopwatch.work_unit_name);
  stopwatch.emplace("compute wall distance", "solution");
  stopwatch["compute wall distance"].emplace("prolong/restrict", "(element*update)");
  for (std::string type : {"cartesian", "deformed"}) {
    for (auto* sw : {
      &stopwatch,
      &stopwatch["set art visc"]["advection"],
      &stopwatch["set art visc"]["diffusion"],
      &stopwatch["fix nonphysical"],
      &stopwatch["compute wall distance"],
    }) {
      sw->emplace(type, stopwatch.work_unit_name);
      (*sw)[type].emplace("compute time step", stopwatch.work_unit_name);
      (*sw)[type].emplace("neighbor", "(connection*(time integration stage))");
      (*sw)[type].emplace("local", unit);
    }
    for (auto* sw : {
      &stopwatch,
      &stopwatch["fix nonphysical"],
      &stopwatch["set art visc"]["diffusion"],
      &stopwatch["compute wall distance"],
    }) {
      (*sw)[type].emplace("reconcile LDG flux", unit);
    }
  }
  stopwatch.emplace("boundary conditions", "(boundary connection)*(time integration stage)");
  stopwatch.emplace("visualization", "file");
  stopwatch["visualization"].emplace("field", "element");
  stopwatch["visualization"].emplace("field wireframe", "element");
  stopwatch["visualization"].emplace("surface", "surface face");
  stopwatch["visualization"].emplace("surface wireframe", "surface face");
  stopwatch["visualization"].emplace("contour", "element");
  stopwatch.emplace("integrals", "integral");
  stopwatch["integrals"].emplace("field", "integral");
  stopwatch["integrals"].emplace("surface", "integral");
  // initialize advection state to 1
  auto& elements = acc_mesh->elements();
  const int nq = params.n_qpoint();
  const int rs = params.row_size;
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    double* adv = elements[i_elem].advection_state();
    for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
      for (int i_adv = 0; i_adv < rs; ++i_adv) adv[i_adv*nq + i_qpoint] = 1.;
    }
  }
}

Namespace& Solver::nspace() {return *_namespace;}

Mesh& Solver::mesh() {return *acc_mesh;}
Storage_params Solver::storage_params() {return params;}
const Stopwatch_tree& Solver::stopwatch_tree() {return stopwatch;}

void Solver::read_mesh(std::string file_name, std::vector<std::shared_ptr<Flow_bc>> extremal_bcs,
                       std::shared_ptr<Surface_geom> geom, std::shared_ptr<Flow_bc> surface_bc) {
  acc_mesh = std::make_unique<Accessible_mesh>(file_name, extremal_bcs, turb, geom, surface_bc);
  HEXED_ASSERT(acc_mesh->storage_params().n_stage == params.n_stage,
               "attempt to read a mesh file with a different `n_stage`");
  HEXED_ASSERT(acc_mesh->storage_params().n_var == params.n_var,
               "attempt to read a mesh file with a different `n_var`");
  HEXED_ASSERT(acc_mesh->storage_params().n_dim == params.n_dim,
               "attempt to read a mesh file with a different `n_dim`");
  HEXED_ASSERT(acc_mesh->storage_params().row_size == params.row_size,
               "attempt to read a mesh file with a different `row_size`");
  HEXED_ASSERT(acc_mesh->storage_params().n_forcing == params.n_forcing,
               "attempt to read a mesh file with a different `n_forcing`");
  calc_jacobian();
}

void Solver::read_state(std::string file_name) {
  auto& elems = acc_mesh->elements();
  H5::H5File file(file_name + ".state.h5", H5F_ACC_RDONLY);
  hsize_t n_elem = elems.size();
  hsize_t n_var = params.n_var_numeric();
  hsize_t n_qpoint = params.n_qpoint();
  auto dset = file.openDataSet("state");
  for (hsize_t i_elem = 0; i_elem < n_elem; ++i_elem) {
    hsize_t elem_dims [3] {1, n_var, n_qpoint};
    H5::DataSpace mspace (3, elem_dims, nullptr);
    hsize_t offset [3] {i_elem, 0, 0};
    hsize_t stride [3] {1, 1, 1};
    hsize_t block [3] {1, 1, 1};
    auto dspace = dset.getSpace();
    dspace.selectHyperslab(H5S_SELECT_SET, elem_dims, offset, stride, block);
    dset.read(elems[i_elem].state(), dset.getDataType(), mspace, dspace);
  }
  _init_face_state();
}

void Solver::write_state(std::string file_name) {
  auto& elems = acc_mesh->elements();
  H5::H5File file(file_name + ".state.h5", H5F_ACC_TRUNC);
  hsize_t n_elem = elems.size();
  hsize_t n_var = params.n_var_numeric();
  hsize_t n_qpoint = params.n_qpoint();
  hsize_t dims [3] {n_elem, n_var, n_qpoint};
  H5::DataSpace dspace(3, dims);
  auto dset = file.createDataSet("state", H5::PredType::NATIVE_DOUBLE, dspace);
  for (hsize_t i_elem = 0; i_elem < n_elem; ++i_elem) {
    hsize_t elem_dims [3] {1, n_var, n_qpoint};
    H5::DataSpace mspace (3, elem_dims, nullptr);
    hsize_t offset [3] {i_elem, 0, 0};
    hsize_t stride [3] {1, 1, 1};
    hsize_t block [3] {1, 1, 1};
    dspace.selectHyperslab(H5S_SELECT_SET, elem_dims, offset, stride, block);
    dset.write(elems[i_elem].state(), H5::PredType::NATIVE_DOUBLE, mspace, dspace);
  }
}

void Solver::calc_jacobian() {
  _preti_masks = acc_mesh->preti_masks(basis, _namespace->get<int>("preti"));
  // compute element jacobians
  auto& elements = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    elements[i_elem].set_jacobian(basis);
    for (int i_qpoint = 0; i_qpoint < params.n_qpoint(); ++i_qpoint) {
      double det = elements[i_elem].jacobian_determinant(i_qpoint);
      if (!(det > 0. && std::isfinite(det))) {
        std::string message = "Nonpositive Jacobian (" + to_string(det) + "). Node positions:\n";
        for (int i_row = 0; i_row < params.row_size; ++i_row) {
          for (int j_row = 0; j_row < params.row_size; ++j_row) {
            for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
              message += to_string(elements[i_elem].position(basis)(i_dim)[i_row*params.row_size + j_row]) + ",";
            }
            message += "  ";
          }
          message += "\n";
        }
        elements[i_elem].shape().visualize("default", "bad_element");
        HEXED_THROW(message)
      }
    }
  }
  int offset = params.face_normal_offset(params.n_dim, params.n_var, params.row_size);
  // note that for Cartesian faces, the indices are out of bounds so the transfer does nothing
  acc_mesh->transfer_face_data(false, offset, offset + params.n_dim);
  // do some extra work to make sure each face knows its normal vectors
  auto face_refs = acc_mesh->face_refinements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (auto& vec : face_refs) {
    for (auto& ref : vec) if (ref.is_deformed()) {
      ref.coarse().flow_state()(1)(0, params.n_dim) = ref.coarse().normal();
    }
  }
  compute_prolong(_preti_masks[0]->kernel_mesh, 0, 1);
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (auto& vec : face_refs) {
    for (auto& ref : vec) if (ref.is_deformed()) {
      for (int i_fine = 0; i_fine < 2; ++i_fine) {
        ref.fine()[i_fine]->normal() = ref.fine()[i_fine]->flow_state()(1)(0, params.n_dim);
      }
    }
  }
  // set position at boundary faces
  auto bc_cons = acc_mesh->boundary_connections();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
    auto& con = bc_cons[i_con];
    HEXED_ASSERT(con.inside().element(), "connection has no element")
    Element& elem = *con.inside().element();
    con.position() = elem.face_position(basis)(con.inside().i_dim())(con.inside().sign());
    if (con.inside().is_deformed()) con.ghost().normal() = con.inside().normal();
  }
  share_vertex_data(&Element::vertex_time_step_scale, false);
  // check that all the normals agree on both faces of every connection
  for (Neighbor_connection& con : acc_mesh->neighbor_connections(1)) {
    auto dir = con.get_direction();
    Array<double> temp_storage = Array<double>::make_uniform({params.n_var, params.n_face_qpoint()}, 0.);
    temp_storage(0, params.n_dim) = con.face(1).normal();
    auto perm = compute_face_permutation(params.n_dim, params.row_size, dir, temp_storage.data(), turb);
    perm->match_faces();
    Array<double> nrml0 = con.face(0).normal()*(con.face(0).nominal_area()*math::sign(!dir.flip_normal(0)));
    Array<double> nrml1 = temp_storage(0, params.n_dim)*(con.face(1).nominal_area()*math::sign(!dir.flip_normal(1)));
    HEXED_ASSERT((nrml0 - nrml1).norm() < 1e-3*con.face(0).nominal_area(),
                 str_cat("normal mismatch: ", dir, "\n", nrml0, nrml1, "nominal area = ", con.face(0).nominal_area()))
  }
  _preti_masks[0]->desired_iters = 1;
  _preti_masks[0]->repeat = true;
  _init_face_state();
}

void Solver::init_wall_dist() {
  auto& elems = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    Array<double>({params.n_qpoint()}, elems[i_elem].laplacian_av_coef()) = 0.;
    Array<double>({params.n_var, params.n_qpoint()}, elems[i_elem].residual_cache()) = 0.;
  }
}

void Solver::update_wall_dist(Int n_iter) {
  printers::info("  Updating wall distance estimate...\n");
  auto state_bc = [&]() {
    auto bc_cons {_preti_masks[0]->bound_cons};
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
      Array<double> ghost = bc_cons[i_con]->ghost().flow_state()(0);
      Array<double> inside = bc_cons[i_con]->inside().flow_state()(0);
      ghost = double(math::sign(bc_cons[i_con]->boundary_condition() < 2*params.n_dim))*inside;
    }
  };
  auto flux_bc = [&]() {
    auto bc_cons {_preti_masks[0]->bound_cons};
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
      Array<double> ghost = bc_cons[i_con]->ghost().flow_state()(1);
      Array<double> inside = bc_cons[i_con]->inside().flow_state()(1);
      ghost = double(math::sign(bc_cons[i_con]->boundary_condition() == 2*params.n_dim))*inside;
    }
  };
  Kernel_options opts {
    .sw_car = stopwatch["compute wall distance"]["cartesian"],
    .sw_def = stopwatch["compute wall distance"]["deformed"],
    .sw_pr = stopwatch["compute wall distance"]["prolong/restrict"],
    .dt = 1.,
    .i_stage = 0,
  };
  Int n_cheby = _namespace->get<int>("n_cheby_wall_dist");
  double cheby_safety = _namespace->get<double>("cheby_safety");
  int n_inner = _namespace->get<int>("n_wall_dist_inner_iters");
  for (Int i_iter = 0; i_iter < n_iter; ++i_iter) {
    printers::info(str_cat("    Iteration ", i_iter, "\n"));
    compute_gradient(_preti_masks[0]->kernel_mesh, opts, state_bc, flux_bc,
                     Storage_params::laplacian_av_offset(params.n_var),
                     Storage_params::residual_cache_offset(params.n_var, params.row_size) + 1);
    for (int j_iter = 0; j_iter < n_inner; ++j_iter) {
      for (int i_cheby = 0; i_cheby < n_cheby; ++i_cheby) {
        opts.dt = math::chebyshev_step(n_cheby, i_cheby, cheby_safety);
        compute_eikonal(_preti_masks[0]->kernel_mesh, opts, .7, .7, state_bc, flux_bc, .1, 3., .0);
      }
    }
  }
  printers::info(" done.\n");
}

void Solver::initialize(std::string(expr)) {
  std::vector<std::string> state_vars;
  for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) state_vars.push_back("momentum" + std::to_string(i_dim));
  state_vars.push_back("density");
  state_vars.push_back("energy");
  if (turb == k_omega) {
    state_vars.push_back("turbulent_kinetic_energy");
    state_vars.push_back("turbulent_dissipation_bassi");
  }
  HEXED_ASSERT(params.n_var == (Int)state_vars.size(), "wrong number of state variables")
  int nq = params.n_qpoint();
  auto& elements = acc_mesh->elements();
  auto inter = _interpreter();
  _namespace->assign("hexed_max_roughness", _max_roughness());
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    auto& elem = elements[i_elem];
    auto sub = inter.make_sub();
    vis_variables::element(*sub.variables, elem);
    vis_variables::position(*sub.variables, elem, basis);
    sub.exec(expr);
    Array<double> state = elem.flow_state();
    for (int i_var = 0; i_var < params.n_var; ++i_var) {
      sub.variables->assign_array(state(i_var), state_vars[i_var]);
    }
    for (int i_adv = 0; i_adv < params.n_offset*params.n_advection(params.row_size); ++i_adv) {
      for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
        elem.advection_state()[i_adv*nq + i_qpoint] = 1.;
      }
    }
    Array<double>({params.n_var, nq}, elem.residual_cache()) = 0;
    if (_time_scheme != explicit_unsteady) {
      Array<double>({params.n_var, nq}, elem.stage(2 + elem.deformed())) = state;
    }
  }
  if (is_implicit(_time_scheme)) _init_stage_storage(0);
  auto& elems = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) {
      elems[i_elem].face(i_face).flow_state()(1) = 0; // initialize face flux to 0
    }
  }
  _init_face_state();
}

bool Solver::using_art_visc() {
  return use_art_visc;
}

void Solver::set_art_visc_off() {
  use_art_visc = false;
}

void Solver::set_art_visc_constant(double value) {
  use_art_visc = true;
  auto& elements = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    double* av = elements[i_elem].bulk_av_coef();
    for (int i_qpoint = 0; i_qpoint < params.n_qpoint(); ++i_qpoint) {
     av[i_qpoint] = value;
    }
  }
}

void Solver::diffuse_art_visc(double diff_time) {
  // evaluate CFL condition
  double diff_safety = _namespace->get<double>("av_diff_max_safety");
  double n_cheby = _namespace->get<double>("n_cheby_av");
  double cheby_safety = _namespace->get<double>("cheby_safety");
  Kernel_options opts {
    stopwatch["set art visc"]["diffusion"]["cartesian"],
    stopwatch["set art visc"]["diffusion"]["deformed"],
    stopwatch["prolong/restrict"],
    0.,
    0,
    false,
    false,
  };
  double wall_shock_width = _namespace->get<double>("wall_shock_width");
  double shock_width_growth = _namespace->get<double>("shock_width_growth");
  max_dt_smooth_av(_kernel_mesh(), opts, 1., diff_safety, true);
  // initialize residual to zero (will compute RMS over all real time steps)
  compute_write_face_smooth_av(_kernel_mesh());
  compute_prolong(_kernel_mesh());
  // perform pseudotime iteration
  for (int i_iter = 0; i_iter < _namespace->get<int>("av_diff_iters"); ++i_iter) {
    HEXED_ASSERT(_preti_masks.size(), "meshing mask list is empty");
    int n_preti = (_namespace->get<int>("bl_multirate") && !i_iter) ? _preti_masks.size() : 1;
    for (int i_preti = 0; i_preti < n_preti; ++i_preti) {
      _preti_level = i_preti;
      int n_bl = i_preti ? _namespace->get<int>("bl_iters") : 1;
      Kernel_mesh& km = _preti_masks[_preti_level]->kernel_mesh;
      opts.mask = i_preti;
      for (int i_bl = 0; i_bl < n_bl; ++i_bl) {
        for (int i_cheby = 0; i_cheby < n_cheby; ++i_cheby) {
          double s = math::chebyshev_step(n_cheby, i_cheby, cheby_safety);
          apply_avc_diff_bcs();
          opts.dt = s;
          compute_smooth_av(km, opts, [this](){apply_avc_diff_flux_bcs();}, diff_time, s, wall_shock_width,
                            shock_width_growth);
        }
      }
    }
  }
}

void Solver::update_art_visc_smoothness() {
  stopwatch.stopwatch.start();
  stopwatch["set art visc"].stopwatch.start();
  use_art_visc = true;
  const int nq = params.n_qpoint();
  const int nd = params.n_dim;
  const int rs = params.row_size;
  auto& elements = acc_mesh->elements();

  stopwatch["set art visc"]["initialize"].stopwatch.start();
  // set advection velocity
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    double* state = elements[i_elem].state();
    for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
      double scale = sqrt(2*state[nd*nq + i_qpoint]*state[(nd + 1)*nq + i_qpoint]);
      for (int i_dim = 0; i_dim < nd; ++i_dim) {
        state[i_dim*nq + i_qpoint] /= scale;
      }
    }
  }
  stopwatch["set art visc"]["initialize"].stopwatch.pause();
  stopwatch["set art visc"]["initialize"].work_units_completed += elements.size();
  // enforce CFL condition
  auto& sw_adv = stopwatch["set art visc"]["advection"];
  sw_adv.stopwatch.start();
  compute_write_face(_kernel_mesh());
  compute_prolong(_kernel_mesh());
  double adv_safety = _namespace->get<double>("av_advect_max_safety");
  Kernel_options opts {
    sw_adv["cartesian"],
    sw_adv["deformed"],
    stopwatch["prolong/restrict"],
    1.,
    0,
    false,
    false,
  };

  // begin estimation of high-order derivative in the style of the Cauchy-Kovalevskaya theorem
  // using a linear advection equation.

  double wall_shock_width = _namespace->get<double>("wall_shock_width");
  double shock_width_growth = _namespace->get<double>("shock_width_growth");
  max_dt_advection(_kernel_mesh(), opts, adv_safety, 1., true);
  for (int i_offset : {0, 1}) {
    compute_write_face_advection(_kernel_mesh(), i_offset);
    compute_prolong_advection(_kernel_mesh());
    // perform pseudotime iteration
    for (int iter = 0; iter < _namespace->get<int>("av_advect_iters"); ++iter) {
      HEXED_ASSERT(_preti_masks.size(), "meshing mask list is empty");
      int n_preti = (_namespace->get<int>("bl_multirate") && !iter) ? _preti_masks.size() : 1;
      for (int i_preti = 0; i_preti < n_preti; ++i_preti) {
        _preti_level = i_preti;
        int n_bl = i_preti ? _namespace->get<int>("bl_iters") : 1;
        Kernel_mesh& km = _preti_masks[_preti_level]->kernel_mesh;
        opts.mask = i_preti;
        for (int i_bl = 0; i_bl < n_bl; ++i_bl) {
          sw_adv["setup"].stopwatch.start();
          // evaluate advection operator
          sw_adv["setup"].stopwatch.pause();
          for (int i = 0; i < 2; ++i) {
            sw_adv["BCs"].stopwatch.start();
            auto bc_cons {acc_mesh->boundary_connections()};
            #if !HEXED_USE_MPI
            #pragma omp parallel for
            #endif
            for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
              int bc_sn = bc_cons[i_con].boundary_condition();
              acc_mesh->boundary_condition(bc_sn).apply_advection(bc_cons[i_con]);
            }
            sw_adv["BCs"].stopwatch.pause();
            sw_adv["BCs"].work_units_completed += acc_mesh->elements().size();
            opts.i_stage = i;
            compute_advection(km, opts, wall_shock_width, shock_width_growth, i_offset);
          }
        }
      }
      sw_adv["cartesian"].work_units_completed += acc_mesh->categorized_elements(0).size();
      sw_adv["deformed" ].work_units_completed += acc_mesh->categorized_elements(1).size();
    }
  }
  sw_adv["setup"].work_units_completed += elements.size();
  sw_adv["update"].work_units_completed += elements.size();
  stopwatch["set art visc"]["advection"].stopwatch.pause();
  stopwatch["set art visc"]["advection"].work_units_completed += elements.size();
  // compute projection onto Legendre polynomial
  Eigen::VectorXd weights = basis.node_weights();
  Eigen::VectorXd orth = basis.orthogonal(av_rs - 1);
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    double* forcing = elements[i_elem].art_visc_forcing();
    double* adv = elements[i_elem].advection_state();
    double* state = elements[i_elem].state();
    double* wall_dist = elements[i_elem].laplacian_av_coef();
    for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) forcing[i_qpoint] = 0;
    for (int i_offset : {0, 1}) {
      for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
        double proj = 0;
        for (int i_proj = 0; i_proj < rs; ++i_proj) {
          double& a = adv[(i_proj + i_offset*rs)*nq + i_qpoint];
          // try to recover from any blow-ups in the advection equation
          if (!std::isfinite(a)) a = 0;
          a = std::max(-100., std::min(100., a));
          proj += a*weights(i_proj)*orth(i_proj);
        }
        double f = proj*proj;
        double l = wall_shock_width + wall_dist[i_qpoint]*shock_width_growth;
        forcing[i_qpoint] += std::isfinite(f) ? std::max(0., std::min(f, 1e10*l*l)) : 0.;
      }
    }
    double has_shock = false;
    for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
      double l = wall_shock_width + wall_dist[i_qpoint]*shock_width_growth;
      has_shock = has_shock || forcing[i_qpoint] > 1e-8;
      double speed_sq = 2*state[(nd + 1)*nq + i_qpoint]/state[nd*nq + i_qpoint];
      forcing[i_qpoint] = l*std::sqrt(forcing[i_qpoint]*std::abs(speed_sq));
    }
    elements[i_elem].has_shock = has_shock;
    elements[i_elem].spread_shock = false;
  } // Cauchy-Kovalevskaya-style derivative estimate complete!

  for (int spread_iter = 0; spread_iter < 0; ++spread_iter) {
    for (bool is_def : {0, 1}) {
      #if !HEXED_USE_MPI
      #pragma omp parallel for
      #endif
      for (Neighbor_connection& con : acc_mesh->neighbor_connections(is_def)) {
        bool shock = false;
        bool has_elems = true;
        for (int i_side = 0; i_side < 2; ++i_side) {
          Element* elem = con.face(i_side).find_element();
          has_elems = has_elems && elem;
          if (elem) shock = shock || elem->has_shock;
        }
        if (!shock || !has_elems) continue;
        for (int i_side = 0; i_side < 2; ++i_side) {
          #pragma omp atomic write
          con.face(i_side).find_element()->spread_shock = true;
        }
      }
    }
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
      auto& elem = elements[i_elem];
      elem.has_shock = elem.has_shock || elem.spread_shock;
    }
  }

  // begin root-smear-square operation
  double diff_ratio = _namespace->get<double>("av_diff_ratio");
  stopwatch["set art visc"]["diffusion"].stopwatch.start();
  diffuse_art_visc(diff_ratio);
  stopwatch["set art visc"]["diffusion"].stopwatch.pause();
  stopwatch["set art visc"]["diffusion"].work_units_completed += elements.size();

  // clean up
  double mult = _namespace->get<double>("av_visc_mult");
  double us_max = _namespace->get<double>("av_unscaled_max")
                  *std::sqrt(2*_namespace->get<double>("freestream" + std::to_string(nd + 1))
                  /_namespace->get<double>("freestream" + std::to_string(nd)));
  double resid = 0;
  Mat<> qpoint_weights = math::pow_outer(basis.node_weights(), nd);
  #if !HEXED_USE_MPI
  #pragma omp parallel for reduction(+:resid)
  #endif
  for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    double* state = elements[i_elem].state();
    double* av = elements[i_elem].bulk_av_coef();
    double* forcing = elements[i_elem].art_visc_forcing();
    double* wall_dist = elements[i_elem].laplacian_av_coef();
    double volume = math::pow(elements[i_elem].nominal_size(), nd);
    for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
      double l = wall_shock_width + wall_dist[i_qpoint]*shock_width_growth;
      double f = mult*forcing[nq + i_qpoint];
      double new_av = l*us_max*f/(l*us_max + f);
      resid += math::pow(av[i_qpoint] - new_av, 2)*qpoint_weights(i_qpoint)*volume;
      av[i_qpoint] = new_av;
      // put the flow state back how we found it
      double scale = sqrt(2*state[nd*nq + i_qpoint]*state[(nd + 1)*nq + i_qpoint]);
      for (int i_dim = 0; i_dim < nd; ++i_dim) {
        state[i_dim*nq + i_qpoint] *= scale;
      }
    }
  }
  _namespace->assign("art_visc_residual", std::sqrt(resid));
  // update the face state
  compute_write_face(_kernel_mesh());
  compute_prolong(_kernel_mesh());
  stopwatch["set art visc"].stopwatch.pause();
  stopwatch["set art visc"].work_units_completed += elements.size();
  stopwatch.stopwatch.pause();
}

void Solver::_init_stage_storage(int stage) {
  int n_var = params.n_var;
  int nq = params.n_qpoint();
  double time_step = _namespace->get<double>("time_step");
  auto& elems = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& elem = elems[i_elem];
    Array<double> state({n_var, nq}, elem.state());
    int n_res_cache = 1 + elem.deformed() + n_extra_stage(_time_scheme);
    Array<double> res_cache({n_res_cache, n_var, nq}, elem.residual_cache());
    Array<double> tss({nq}, elem.time_step_scale());
    if (_time_scheme == backward_euler) {
      res_cache(1 + elem.deformed()) = state/time_step;
    } else if (_time_scheme == crank_nicolson) {
      for (int i_var = 0; i_var < n_var; ++i_var) {
        res_cache(1 + elem.deformed())(i_var) = res_cache(0)(i_var)/tss + state(i_var)/(.5*time_step);
      }
    } else if (_time_scheme == dirk2) {
      if (stage) {
        for (int i_var = 0; i_var < n_var; ++i_var) {
          res_cache(1 + elem.deformed())(i_var) += res_cache(0)(i_var)/tss*(1 - dirk2_gamma)/dirk2_gamma;
        }
      } else {
        res_cache(1 + elem.deformed()) = state/(dirk2_gamma*time_step);
      }
    }
  }
}

int Solver::next_time_stage() {
  HEXED_ASSERT(is_implicit(_time_scheme), "This function is only for implicit time integration.")
  int stage = (_namespace->get<int>("time_stage") + 1)%n_total_stage(_time_scheme);
  if (_time_scheme != backward_euler) compute_residual(false);
  _init_stage_storage(stage);
  return stage;
}

void Solver::update_art_visc_elwise(double width, bool pde_based) {
  use_art_visc = true;
  Mass mass;
  set_uncertainty(Normalized_nonsmooth(mass));
  auto& elems = acc_mesh->elements();
  double scale = width/(basis.row_size - 1)*(_namespace->get<double>("freestream_speed") + _namespace->get<double>("freestream_sound_speed"));
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    double& u = elems[i_elem].uncertainty;
    u = 2*std::log(u)/std::log(10);
    double ramp_center = -4 - 4.25*std::log(basis.row_size - 1)/std::log(10);
    double half_width = 0.5;
    if (!(u > ramp_center - half_width)) u = 0;
    else if (u >= ramp_center + half_width) u = 1;
    else u = .5*(1 + std::sin(constants::pi*(u - ramp_center)/2/half_width));
    u *= scale;
  }
  if (pde_based) {
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      double elem_av = elems[i_elem].uncertainty;
      double* av = elems[i_elem].laplacian_av_coef();
      double* forcing = elems[i_elem].art_visc_forcing();
      for (int i_qpoint = 0; i_qpoint < params.n_qpoint(); ++i_qpoint) {
        forcing[i_qpoint] = elem_av;
        forcing[params.n_qpoint() + i_qpoint] = av[i_qpoint];
      }
    }
    diffuse_art_visc(_namespace->get<double>("elementwise_art_visc_diff_ratio")*width*width);
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      double* av = elems[i_elem].laplacian_av_coef();
      double* forcing = elems[i_elem].art_visc_forcing();
      for (int i_qpoint = 0; i_qpoint < params.n_qpoint(); ++i_qpoint) av[i_qpoint] = forcing[params.n_qpoint() + i_qpoint];
    }
    compute_write_face(_kernel_mesh());
    compute_prolong(_kernel_mesh());
  } else {
    share_vertex_data([](Element& elem, int){return elem.uncertainty;},
                      [](Element& elem, int i_vert)->double&{return elem.vertex_elwise_av(i_vert);},
                      true);
    Mat<dyn, dyn> interp = Gauss_lobatto(2).interpolate(basis.nodes());
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      Eigen::Map<Mat<>> qpoint_av(elems[i_elem].laplacian_av_coef(), params.n_qpoint());
      Eigen::Map<Mat<>> vert_av(&elems[i_elem].vertex_elwise_av(0), params.n_vertices());
      qpoint_av = math::hypercube_matvec(interp, vert_av);
    }
  }
}

void Solver::set_art_visc_row_size(int row_size) {
  HEXED_ASSERT(row_size >= 2, "`row_size` must be >= 2");
  HEXED_ASSERT(row_size <= basis.row_size, "`row_size` must be <= discretization row size");
  av_rs = row_size;
}

void Solver::set_fix_nonphysical(bool value) {
  fix_nonphys = value;
}

void Solver::set_uncertainty(const Element_func& func) {
  auto& elems = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    elems[i_elem].uncertainty = func(elems[i_elem], basis, _namespace->get<double>("flow_time"))[0];
  }
}

void Solver::set_uncertainty(double value) {
  auto& elems = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    elems[i_elem].uncertainty = value;
  }
}

void Solver::set_uncert_surface_rep(int bc_sn) {
  const int nd = params.n_dim;
  Mat<> orth = basis.orthogonal(basis.row_size - 2).cwiseProduct(basis.node_weights());
  Mat<> weights = math::pow_outer(basis.node_weights(), nd - 1);
  auto& elems = acc_mesh->elements();
  #if !HEXED_USE_MPI
  //#pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    Element& elem = elems[i_elem];
    elem.uncertainty = 0;
    Array<double> pos = elem.position(basis);
    for (int i_dim = 0; i_dim < nd; ++i_dim) {
      for (int j_dim = 0; j_dim < nd; ++j_dim) {
        Mat<> ho_component = math::dimension_matvec(orth.transpose(), pos(i_dim).vector(), j_dim);
        elem.uncertainty += ho_component.dot(weights.cwiseProduct(ho_component))/(nd*nd);
      }
    }
    elem.uncertainty = std::sqrt(elem.uncertainty);
  }
}

void Solver::_update_recursive(int preti_level, double safety) {
  double stke_amb = _namespace->get<double>("freestream_specific_turbulent_kinetic_energy");
  double std_amb = _namespace->get<double>("freestream_specific_turbulent_dissipation");
  if (preti_level + 1 < (int)_preti_masks.size()) _update_recursive(preti_level + 1, safety);
  if (_preti_masks[preti_level]->repeat) {
    Kernel_mesh& km = _preti_masks[preti_level]->kernel_mesh;
    double dt = std::min(max_dt(safety, safety), _namespace->get<double>("max_time_step"));
    HEXED_ASSERT(!std::isnan(dt), "time step is NaN", assert::Numerical_exception);
    bool fixed = false;
    // compute inviscid update
    for (int i = 0; i < 2; ++i) {
      Kernel_options opts {
        .sw_car = stopwatch["cartesian"],
        .sw_def = stopwatch["deformed"],
        .sw_pr = stopwatch["prolong/restrict"],
        .dt = dt,
        .i_stage = i,
        .compute_residual = false,
        .use_filter = bool(_namespace->get<int>("use_filter")),
        .mask = preti_level,
        .conv_substep = false,
      };
      apply_state_bcs();
      if (use_ldg() && !i) {
        compute_navier_stokes(km, opts, [this](){apply_flux_bcs();}, visc, therm_cond, stke_amb, std_amb);
      } else {
        compute_euler(km, opts);
      }
      // note that function call must come first to ensure it is evaluated despite short-circuiting
      fixed = fix_nonphysical(_namespace->get<double>("fix_nonphys_max_safety"), 0) || fixed;
      stopwatch.work_units_completed += km.elems.size();
      stopwatch["cartesian"].work_units_completed += km.car_elems.size();
      stopwatch["deformed" ].work_units_completed += km.def_elems.size();
    }
    // update status for reporting
    _namespace->assign<double>("time_step", dt);
    _namespace->assign<double>("flow_time", _namespace->get<double>("flow_time") + dt);
    status.time_step = dt;
    status.flow_time += dt;
  }
}

void Solver::update() {
  stopwatch.stopwatch.start();
  double safety = _namespace->get<double>("max_safety");
  double cheby_safety = _namespace->get<double>("cheby_safety");
  int inner = 0;
  double stke_amb = _namespace->get<double>("freestream_specific_turbulent_kinetic_energy");
  double std_amb = _namespace->get<double>("freestream_specific_turbulent_dissipation");
  std::vector<double> normalization(params.n_var);
  double mmtm = _namespace->get<double>("freestream_speed")*_namespace->get<double>("freestream_density");
  for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) normalization[i_dim] = 1e-2*mmtm;
  normalization[params.n_dim] = 1e-2*_namespace->get<double>("freestream_density");
  normalization[params.n_dim + 1] = 1e-2*_namespace->get<double>("freestream_energy");
  if (turb == k_omega) {
    normalization[params.n_dim + 2] = 1e-2*normalization[params.n_dim + 1];
    normalization[params.n_dim + 3] = 0.1*_namespace->get<double>("freestream_density");
  }
  auto& elems = acc_mesh->elements();
  for (int i_flow = 0; i_flow < _namespace->get<int>("flow_iters"); ++i_flow) {
    if (_namespace->get<int>("preti")) {
      _update_recursive(0, safety);
    } else {
      // compute time step
      double dt = 0;
      HEXED_ASSERT(_preti_masks.size(), "meshing mask list is empty");
      int n_preti = (_namespace->get<int>("bl_multirate") && !i_flow) ? _preti_masks.size() : 1;
      for (int i_preti = 0; i_preti < n_preti; ++i_preti) {
        int n_bl = i_preti ? _namespace->get<int>("bl_iters") : 1;
        for (int i_bl = 0; i_bl < n_bl; ++i_bl) {
          int n_cheby = i_preti ? _namespace->get<int>("n_cheby_bl") :
                          (i_flow ? 1 : _namespace->get<int>("n_cheby_flow"));
          int max_sub_iters = i_preti ? _namespace->get<int>("max_conv_sub_iters") : 1;
          double max_cheby = math::chebyshev_step(n_cheby, n_cheby - 1, cheby_safety);
          // run chebyshev iterations
          for (int i_cheby = 0; i_cheby < n_cheby; ++i_cheby) {
            _preti_level = i_preti;
            Kernel_mesh& km = _preti_masks[_preti_level]->kernel_mesh;
            double cheby_step = math::chebyshev_step(n_cheby, i_cheby, cheby_safety);
            int sub_iters = std::ceil(max_sub_iters*cheby_step/max_cheby - 1e-6);
            double nominal_dt = std::min(max_dt(safety/max_cheby*sub_iters, safety),
                                         _namespace->get<double>("max_time_step"));
            dt = nominal_dt*cheby_step;
            HEXED_ASSERT(!std::isnan(dt), "time step is NaN", assert::Numerical_exception);
            bool fixed = false;
            Implicit_options implicit_opts;
            if (is_implicit(_time_scheme)) {
              implicit_opts.is_implicit = true;
              implicit_opts.time_step = _namespace->get<double>("time_step");
              if (_time_scheme == crank_nicolson) implicit_opts.time_step *= .5;
              if (_time_scheme == dirk2) implicit_opts.time_step *= dirk2_gamma;
            }
            for (int i_sub = 0; i_sub < sub_iters; ++i_sub) {
              if (_time_scheme == explicit_steady) {
                #if !HEXED_USE_MPI
                #pragma omp parallel for
                #endif
                for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
                  Array<double> res_cache({params.n_var, params.n_qpoint()},
                                          elems[i_elem].stage(2 + elems[i_elem].deformed()));
                  Array<double> state({params.n_var, params.n_qpoint()}, elems[i_elem].state());
                  res_cache = state;
                }
              }
              // compute inviscid update
              for (int i = 0; i < 2; ++i) {
                Kernel_options opts {
                  .sw_car = stopwatch["cartesian"],
                  .sw_def = stopwatch["deformed"],
                  .sw_pr = stopwatch["prolong/restrict"],
                  .dt = dt/sub_iters,
                  .i_stage = i,
                  .compute_residual = false,
                  .use_filter = bool(_namespace->get<int>("use_filter")),
                  .mask = i_preti,
                  .conv_substep = (sub_iters > 1) && use_ldg(),
                  .implicit_opts = implicit_opts,
                };
                apply_state_bcs();
                if (use_ldg() && !i && !i_sub) {
                  compute_navier_stokes(km, opts, [this](){apply_flux_bcs();}, visc, therm_cond, stke_amb, std_amb);
                } else {
                  compute_euler(km, opts);
                }
                ++inner;
              }
              if (_time_scheme == explicit_steady) {
                #if !HEXED_USE_MPI
                #pragma omp parallel for
                #endif
                for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
                  Array<double> res_cache({params.n_var, params.n_qpoint()},
                                          elems[i_elem].stage(2 + elems[i_elem].deformed()));
                  Array<double> state({params.n_var, params.n_qpoint()}, elems[i_elem].state());
                  for (int i_var = 0; i_var < params.n_var; ++i_var) {
                    double n = normalization[i_var];
                    for (int i_qpoint = 0; i_qpoint < params.n_qpoint(); ++i_qpoint) {
                      double diff = math::smooth_limit_abs(state(i_var)[i_qpoint] - res_cache(i_var)[i_qpoint], n);
                      state(i_var)[i_qpoint] = res_cache(i_var)[i_qpoint] + diff;
                    }
                  }
                }
              }
              // note that function call must come first to ensure it is evaluated despite short-circuiting
              bool f = fix_nonphysical(_namespace->get<double>("fix_nonphys_max_safety"), inner);
              fixed = f || fixed;
              stopwatch.work_units_completed += km.elems.size();
              stopwatch["cartesian"].work_units_completed += km.car_elems.size();
              stopwatch["deformed" ].work_units_completed += km.def_elems.size();
              if (f) break;
            }
            // update status for reporting
            if (!is_implicit(_time_scheme)) {
              _namespace->assign<double>("time_step", dt);
              _namespace->assign<double>("flow_time", _namespace->get<double>("flow_time") + dt);
              status.time_step = dt;
              status.flow_time += dt;
            }
          }
        }
      }
    }
    ++_iter;
  }
  #if 0
  auto& elems = acc_mesh->elements();
  if (_time_scheme == explicit_steady) {
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      auto& elem = elems[i_elem];
      Array<double> curr_state = elem.flow_state();
      Array<double> lagged_state({params.n_var, params.n_qpoint()}, elem.stage(2 + elem.deformed()));
      curr_state += 1e-4*(lagged_state - curr_state);
      lagged_state += 1e-4*(curr_state - lagged_state);
    }
  }
  #endif
  ++status.iteration;
  stopwatch.stopwatch.pause();
}

void Solver::smooth_init_cond(Int n_iter) {
  printers::info("Smoothing initial state...");
  auto km = _kernel_mesh();
  Kernel_options opts {
    stopwatch["fix nonphysical"]["cartesian"],
    stopwatch["fix nonphysical"]["deformed"],
    stopwatch["prolong/restrict"],
    1.,
    0,
  };
  max_dt_fix_nonphysical(km, opts, 1., _namespace->get<double>("fix_nonphys_max_safety"), true);
  for (Int iter = 0; iter < n_iter; ++iter) {
    apply_state_bcs();
    compute_fix_nonphysical(km, opts, [this](){apply_flux_bcs();});
  }
  printers::info(" done.\n");
}

void Solver::compute_residual(bool unsteady_implicit) {
  double stke_amb = _namespace->get<double>("freestream_specific_turbulent_kinetic_energy");
  double std_amb = _namespace->get<double>("freestream_specific_turbulent_dissipation");
  Kernel_options opts {
    .sw_car = stopwatch["cartesian"],
    .sw_def = stopwatch["deformed"],
    .sw_pr = stopwatch["prolong/restrict"],
    .dt = 1.,
    .i_stage = 0,
    .compute_residual = true,
    .use_filter = false,
  };
  if (unsteady_implicit) {
    HEXED_ASSERT(is_implicit(_time_scheme), "Time scheme is incompatible with `unsteady_implicit = true`.")
    opts.implicit_opts.is_implicit = true;
    opts.implicit_opts.time_step = _namespace->get<double>("time_step");
    if (_time_scheme == crank_nicolson) opts.implicit_opts.time_step *= .5;
    if (_time_scheme == dirk2) opts.implicit_opts.time_step *= dirk2_gamma;
  }
  if (use_ldg()) {
    compute_navier_stokes(_kernel_mesh(), opts, [this](){apply_flux_bcs();}, visc, therm_cond, stke_amb, std_amb);
  } else {
    compute_euler(_kernel_mesh(), opts);
  }
}

void Solver::update_preti_iters() {
  #if 0
  compute_residual(is_implicit(_time_scheme));
  // update PRETI schedule
  auto& elems = acc_mesh->elements();
  Mat<> weights_1d = basis.node_weights();
  Mat<> weights = math::pow_outer(weights_1d, params.n_dim);
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    double* res = elems[i_elem].residual_cache();
    elems[i_elem].residual = 0;
    for (int i_var = 0; i_var < params.n_var; ++i_var) {
      double mean_sq = 0;
      for (int i_qpoint = 0; i_qpoint < params.n_qpoint(); ++i_qpoint) {
        double r = res[i_var*params.n_qpoint() + i_qpoint];
        mean_sq += r*r*weights(i_qpoint);
      }
      elems[i_elem].residual += std::sqrt(mean_sq);
    }
  }
  double cumulative_max = 0;
  int min_level = 5;
  for (int level = 0; level < (int)_preti_masks.size(); ++level) {
    double max_res = 0;
    auto km = _preti_masks[level]->kernel_mesh;
    #if !HEXED_USE_MPI
    #pragma omp parallel for reduction(max:max_res)
    #endif
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      if (elems[i_elem].mask() == level) max_res = std::max(max_res, elems[i_elem].residual);
    }
    _preti_masks[level]->max_residual = max_res;
    cumulative_max = std::max(cumulative_max, max_res);
    _preti_masks[level]->repeat = !level;
  }
  for (int level = min_level; level < (int)_preti_masks.size(); ++level) {
    int desired = 10*_preti_masks[level]->max_residual/cumulative_max;
    _preti_masks[level]->desired_iters = desired;
    for (int add_at = level; add_at >= min_level && _effective_preti_iters(level) < desired; --add_at) {
      _preti_masks[add_at]->repeat = true;
    }
  }
  #else
  _preti_masks[0]->repeat = true;
  Int n = acc_mesh->elements().size();
  for (int level = 1; level < (int)_preti_masks.size(); ++level) {
    if ((Int)_preti_masks[level]->kernel_mesh.elems.size() <= n/2) {
      _preti_masks[level]->repeat = true;
      n /= 2;
    }
  }
  #endif
}

Int Solver::_effective_preti_iters(int level) {
  Int iters = 1;
  for (int l = 1; l <= level; ++l) {
    if (_preti_masks[l]->repeat) iters *= 2;
  }
  return iters;
}

void Solver::print_preti_iters() {
  if (!_namespace->get<int>("preti")) return;
  printers::info("PRETI sub-iterations (" + to_string((Int)_preti_masks.size()) + " levels total):\n");
  std::string line0 = "repeat?:                   ";
  std::string line1 = "total effective iterations:";
  std::string line2 = "desired iterations:        ";
  std::string line3 = "level max residual:        ";
  for (Int i_preti = 0; i_preti < (Int)_preti_masks.size(); ++i_preti) {
    line0 += format_str(" %8li", (Int)_preti_masks[i_preti]->repeat);
    line1 += format_str(" %8li", _effective_preti_iters(i_preti));
    line2 += format_str(" %8li", _preti_masks[i_preti]->desired_iters);
    line3 += format_str(" %8.1e", _preti_masks[i_preti]->max_residual);
  }
  printers::info(line0 + "\n" + line1 + "\n" + line2 + "\n" + line3 + "\n");
}


void Solver::compute_spectral_uncertainty() {
  double stke_amb = _namespace->get<double>("freestream_specific_turbulent_kinetic_energy");
  double std_amb = _namespace->get<double>("freestream_specific_turbulent_dissipation");
  std::vector<int> vars;
  for (int i_var = 0; i_var < params.n_dim + 2; ++i_var) vars.push_back(i_var);
  int nv = vars.size();
  Array<double> state_min = Array<double>::make_uniform({nv}, huge);
  Array<double> state_max = Array<double>::make_uniform({nv}, -huge);
  auto& elems = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for reduction(min:state_min) reduction(max:state_max)
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    Array<double> state = elems[i_elem].numeric_state();
    for (int i_var = 0; i_var < nv; ++i_var) {
      state_min[i_var] = std::min(state_min[i_var], state(vars[i_var]).extreme(0));
      state_max[i_var] = std::max(state_min[i_var], state(vars[i_var]).extreme(1));
    }
  }
  Mat<dyn, dyn> orth = basis.orthogonal(params.row_size - 1).transpose()*basis.node_weights().asDiagonal();
  Mat<> weights = math::pow_outer(basis.node_weights(), params.n_dim - 1);
  #pragma omp parallel
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& elem = elems[i_elem];
    Array<double> state = elem.numeric_state();
    elem.spectral_uncert() = 0;
    elem.flux_uncert = 0;
    for (int i_var = 0; i_var < nv; ++i_var) {
      for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
        Mat<> proj = math::dimension_matvec(orth, state(vars[i_var]).vector(), i_dim);
        double normalize = state_max[i_var] - state_min[i_var];
        double& elem_uncert = elem.spectral_uncert()[i_dim];
        elem_uncert = std::max(elem_uncert, std::sqrt(proj.dot(proj.cwiseProduct(weights)))/normalize);
      }
    }
  }
  double total_sq_flux = 1;
  double total_area = 1;
  if (visc.is_viscous) {
    total_sq_flux = 0;
    total_area = 0;
    auto bc_fun = [this, &total_sq_flux, &total_area, &weights]() {
      apply_flux_bcs();
      Array<double> face_weights(math::pow_outer(basis.node_weights(), params.n_dim - 1));
      #if !HEXED_USE_MPI
      #pragma omp parallel for reduction(+:total_sq_flux,total_area)
      #endif
      for (auto& con : acc_mesh->neighbor_connections(true)) {
        auto dir = con.get_direction();
        if (!con.has_elements() || dir.i_dim[0] != dir.i_dim[1] || dir.rotate) continue;
        if (!con.face(0).element()->is_extruded() || !con.face(1).element()->is_extruded()) continue;
        if (dir.i_dim[0] != con.face(0).element()->wall_dimension()) continue;
        Array<double> flux_diff = con.face(0).flow_state()(1) - con.face(1).flow_state()(1);
        Array<double> flux_avg  = con.face(0).flow_state()(1) + con.face(1).flow_state()(1);
        Array<double> nrml = con.face(0).normal();
        Array<double> area = Array<double>::make_uniform({params.n_face_qpoint()}, 0.);
        for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
          area += nrml(i_dim)*nrml(i_dim);
        }
        area.sqrt(true);
        area *= con.face(0).nominal_area();
        double uncert = 0;
        double total = 0;
        for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
          uncert += (flux_diff(i_dim)*flux_diff(i_dim)*face_weights/(area*area)).sum();
          total += (flux_avg(i_dim)*flux_avg(i_dim)*face_weights/area).sum();
        }
        for (int i_side = 0; i_side < 2; ++i_side) {
          con.face(i_side).element()->flux_uncert += std::sqrt(uncert);
        }
        if (con.face(0).element()->has_wall() || con.face(1).element()->has_wall()) {
          total_sq_flux += total;
          total_area += (area*face_weights).sum();
        }
      }
    };
    Kernel_options opts {
      .sw_car = stopwatch["cartesian"],
      .sw_def = stopwatch["deformed"],
      .sw_pr = stopwatch["prolong/restrict"],
      .dt = 1.,
      .i_stage = 0,
      .compute_residual = true,
      .use_filter = bool(_namespace->get<int>("use_filter")),
    };
    compute_navier_stokes(_kernel_mesh(), opts, bc_fun, visc, therm_cond, stke_amb, std_amb);
  }
  _namespace->assign("rms_flux", std::sqrt(total_sq_flux/total_area));
}

void Solver::update_bound_conds() {
  double max_rough = _max_roughness();
  if (_namespace->get<int>("local_roughness")) {
    _namespace->assign("hexed_max_roughness", max_rough);
  } else {
    std::string expr = "temperature = energy*(heat_rat - 1)/specific_gas_air; $transport_expr;"
                       "inv_roughness = sqrt(sqrt(visc_stress0^2 + visc_stress1^2 + visc_stress2^2)/density)*density"
                       "/(dynamic_viscosity*max_roughness_plus);";
    bounds_surface(expr, 2*params.n_dim, 20);
    if (_namespace->exists("max_surface_inv_roughness")) {
      double rough = std::min(1./_namespace->get<double>("max_surface_inv_roughness"), max_rough);
      _namespace->assign("hexed_surface_roughness", rough);
    }
  }
  auto inter {_interpreter()};
  auto bc_cons {acc_mesh->boundary_connections()};
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
    auto& con = bc_cons[i_con];
    int bc_sn = con.boundary_condition();
    acc_mesh->boundary_condition(bc_sn).set_prescribed(inter, con);
  }
}

void Solver::compute_lts_constraints() {
  auto& elems = acc_mesh->categorized_elements(1);
  int nd = params.n_dim;
  int nq = params.n_qpoint();
  int n_cheby = _namespace->get<int>("n_cheby_bl");
  double cheby_safety = _namespace->get<double>("cheby_safety");
  double max_cheby = math::chebyshev_step(n_cheby, n_cheby - 1, cheby_safety);
  // write local time steps for convection and diffusion to the mass and energy of the reference state.
  // Reference state is used for storage because `Element::time_step_scale` only has space for one scalar
  for (int i_term = 0; i_term < 2; ++i_term) {
    double safeties [] {1., huge};
    max_dt(safeties[i_term]/max_cheby, safeties[!i_term]);
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      Eigen::Map<Mat<>>(elems[i_elem].residual_cache() + (params.n_dim + i_term)*nq, nq) = Eigen::Map<Mat<>>(elems[i_elem].time_step_scale(), nq);
    }
  }
  double min_ratio = huge;
  #if !HEXED_USE_MPI
  #pragma omp parallel for reduction(min:min_ratio)
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    double* cache = elems[i_elem].residual_cache();
    for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
      min_ratio = std::min(min_ratio, cache[(nd + 1)*nq + i_qpoint]/cache[nd*nq + i_qpoint]);
    }
  }
  _namespace->assign("min_lts_dc_ratio", min_ratio);
}

Iteration_status Solver::iteration_status() {
  Iteration_status stat = status;
  return stat;
}

Is_physical_result Solver::is_physical() {
  auto& sw = stopwatch["fix nonphysical"]["check nonphysical"];
  sw.stopwatch.start();
  auto& elems = _preti_masks[_preti_level]->kernel_mesh.elems;
  const int nd = params.n_dim;
  const int nq = params.n_qpoint();
  const int rs = params.row_size;
  Is_physical_result result;
  bool finite = true;
  std::string message;
  auto check_phys = [&](double* data, int n_qpoint, int n_var) {
    double extreme_diss [2] {huge, -huge};
    for (int i_qpoint = 0; i_qpoint < n_qpoint; ++i_qpoint) {
      result.min_density = std::min(result.min_density, data[nd*n_qpoint + i_qpoint]);
      result.min_energy = std::min(result.min_energy, data[(nd + 1)*n_qpoint + i_qpoint]);
      for (int i_var = 0; i_var < n_var; ++i_var) {
        if (!std::isfinite(data[i_var*n_qpoint + i_qpoint])) {
          finite = false;
          #pragma omp critical
          message = format_str("variable %i = %e has non-finite value.", i_var, data[i_var*n_qpoint + i_qpoint]);
        }
      }
      if (turb == k_omega) {
        for (int i = 0; i < 2; ++i) {
          double log_diss = data[(nd + 2)*n_qpoint + i_qpoint]/data[nd*n_qpoint + i_qpoint];
          extreme_diss[i] = math::extreme(i, extreme_diss[i], log_diss);
        }
      }
    }
    result.max_dissipation_diff = std::max(result.max_dissipation_diff, extreme_diss[1] - extreme_diss[0]);
  };
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    elems[i_elem].record = 0;
  }
  #if !HEXED_USE_MPI
  #pragma omp parallel for reduction(&&:result,finite)
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& elem = elems[i_elem];
    check_phys(elem.state(), nq, params.n_var);
    for (int i_face = 0; i_face < params.n_dim*2; ++i_face) {
      check_phys(elem.face(i_face, false), nq/rs, nd + 2);
    }
  }
  auto& face_refs = _preti_masks[_preti_level]->kernel_mesh.face_refinements;
  #if !HEXED_USE_MPI
  #pragma omp parallel for reduction (&&:result,finite)
  #endif
  for (auto& vec : face_refs) {
    for (auto& ref : vec) {
      for (int i_fine = 0; i_fine < 2; ++i_fine) {
        check_phys(ref.fine[i_fine][0], nq/rs, nd + 2);
      }
    }
  }
  HEXED_ASSERT(finite, message, assert::Numerical_exception)
  sw.work_units_completed += acc_mesh->elements().size();
  sw.stopwatch.pause();
  return result;
}

bool Solver::fix_nonphysical(double stability_ratio, int sub_iter) {
  if (!fix_nonphys) return false;
  auto& sw_fix = stopwatch["fix nonphysical"];
  sw_fix.stopwatch.start();
  std::string wd = _namespace->get<std::string>("working_dir");
  std::string vis_expr = _namespace->get<std::string>("vis_field_vars");
  std::vector<double> freestream(params.n_var);
  for (int i_var = 0; i_var < params.n_var; ++i_var) {
    freestream[i_var] = _namespace->get<double>(str_cat("freestream", i_var));
  }
  std::vector<double> sanity_interval(params.n_var, huge);
  for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
    double stag_enthalpy = freestream[params.n_dim + 1] + _namespace->get<double>("freestream_pressure");
    sanity_interval[i_dim] = 1e3*std::sqrt(freestream[params.n_dim]*stag_enthalpy);
  }
  for (int i_var : {params.n_dim, params.n_dim + 1}) sanity_interval[i_var] = 1e3*freestream[i_var];
  if (turb == k_omega) {
    // TKE should be less than total energy
    sanity_interval[params.n_dim + 2] = freestream[params.n_dim + 1];
    // the specific turbulent dissipation varying by a factor of more than exp(1e3) would be implausible
    sanity_interval[params.n_dim + 3] = freestream[params.n_dim]*1e3;
  }
  int nq = params.n_qpoint();
  auto& elems = _preti_masks[_preti_level]->kernel_mesh.elems;
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    double* state = elems[i_elem].state();
    for (int i_var = 0; i_var < params.n_var; ++i_var) {
      for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
        double& s = state[i_var*nq + i_qpoint];
        if (!std::isfinite(s)) {
          s = freestream[i_var];
        } else if (s > freestream[i_var] + sanity_interval[i_var]) {
          s = freestream[i_var] + sanity_interval[i_var];
        } else if (s < freestream[i_var] - sanity_interval[i_var]) {
          s = freestream[i_var] - sanity_interval[i_var];
        }
      }
    }
  }
  compute_write_face(_kernel_mesh());
  compute_prolong(_kernel_mesh());
  int iter = 0;
  int n_iters = std::numeric_limits<int>::max();
  for (; iter < n_iters;) {
    HEXED_ASSERT(iter < 100'000, format_str("failed to fix nonphysical state in %i iterations", iter),
                 assert::Numerical_exception)
    auto is_phys = is_physical();
    if (is_phys) {
      if (iter) {
        n_iters = std::min(n_iters, 2*iter);
      } else {
        break;
      }
    } else {
      n_iters = std::numeric_limits<int>::max();
    }
    for (int i_vis = 0; i_vis < 2; ++i_vis) {
      if (iter == (i_vis + 1)*1000) {
        double ft = _namespace->get<double>("flow_time");
        _namespace->assign<double>("flow_time", i_vis);
        visualize_field("default", str_cat(wd, "severe_nonphysical", status.iteration, "_", sub_iter, "_", i_vis),
                        vis_expr);
        _namespace->assign("flow_time", ft);
      }
    }
    if (iter == 0) {
      printers::warn("Warning: ", true);
      printers::warn(str_cat("Nonphysical flow state detected (solver iteration ", status.iteration,
                             " sub-iteration ", sub_iter, ").\n", is_phys, "\n", "Attempting to fix...\n"));
      if (_namespace->get<int>("vis_field")) {
        visualize_field("default", str_cat(wd, "nonphysical", status.iteration, "_", sub_iter), vis_expr);
      }
    }
    printers::warn(format_str("    nonphysical iteration %i\n", iter));
    for (int inner = 0; inner < 100; ++inner, ++iter) {
      double dt = stability_ratio;
      Kernel_options opts {
        stopwatch["fix nonphysical"]["cartesian"],
        stopwatch["fix nonphysical"]["deformed"],
        stopwatch["prolong/restrict"],
        0.,
        0,
        false,
        false,
      };
      max_dt_fix_nonphysical(_kernel_mesh(), opts, dt, dt, true);
      auto bc_cons {acc_mesh->boundary_connections()};
      #if !HEXED_USE_MPI
      #pragma omp parallel for
      #endif
      for (int i_con = 0; i_con < bc_cons.size(); ++i_con) {
        bc_cons[i_con].ghost().flow_state()(0) = bc_cons[i_con].inside().flow_state()(0);
      }
      opts.dt = 1.;
      compute_fix_nonphysical(_kernel_mesh(), opts, [this](){apply_fta_flux_bcs();});
    }
  }
  if (iter) printers::warn("done\n");
  status.fix_nonphys_iters += iter;
  _namespace->assign("fix_iters", _namespace->get<int>("fix_iters") + iter);
  sw_fix.work_units_completed += acc_mesh->elements().size()*iter;
  sw_fix.stopwatch.pause();
  return iter;
}

void Solver::reset_counters() {
  status.fix_nonphys_iters = 0;
  _namespace->assign("fix_iters", 0);
}

std::vector<double> Solver::integral_field(const Qpoint_func& integrand) {
  Stopwatch_tree::Starter sw_starter(stopwatch["integrals"]["field"]);
  // compute `n_dim`-dimensional quadrature weights from 1D weights
  Eigen::VectorXd weights = math::pow_outer(basis.node_weights(), params.n_dim);
  // now compute the integral with the above quadrature weights
  Mat<dyn, dyn> integral = Mat<dyn, dyn>::Zero(integrand.n_var(params.n_dim), 1);
  auto& elements = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for reduction(+:integral)
  #endif
  for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    Element& element {elements[i_elem]};
    double volume = element.nominal_volume();
    for (int i_qpoint = 0; i_qpoint < params.n_qpoint(); ++i_qpoint) {
      auto qpoint_integrand {integrand(element, basis, i_qpoint, _namespace->get<double>("flow_time"))};
      for (unsigned i_var = 0; i_var < qpoint_integrand.size(); ++i_var) {
        integral(i_var) += weights[i_qpoint]*volume*qpoint_integrand[i_var]*element.jacobian_determinant(i_qpoint);
      }
    }
  }
  stopwatch["integrals"]["field"].work_units_completed += 1;
  stopwatch["integrals"].work_units_completed += 1;
  return {integral.data(), integral.data() + integral.size()};
}

//! \cond
template <typename T>
class Vis_evaluator {
  public:
  Vis_evaluator(Interpreter&& inter, std::function<void(Namespace&, T&)> assign, std::string expr, T& t,
                int n_dim_topo)
  : _inter{inter}, _assign{assign}, _expr{expr}, _n_dim_topo{n_dim_topo}
  {
    Storage_params params = t.storage_params();
    _n_dim = params.n_dim;
    auto sub = _inter.make_sub();
    _assign(*sub.variables, t);
    sub.subspace();
    sub.exec(_expr);
    _var_names = sub.variables->names();
    std::erase_if(_var_names, [&sub](std::string name) {
      return !sub.variables->lookup<double>(name) && !sub.variables->lookup<Array<double>>(name);
    });
    _n_var = _var_names.size();
    _shape = hypercubes(_n_dim + _n_var, _n_dim_topo, params.row_size);
  }

  Array<double> evaluate(T& t) {
    Array<double> qpoints(_shape);
    auto sub = _inter.make_sub();
    _assign(*sub.variables, t);
    sub.exec(_expr);
    for (int i_dim = 0; i_dim < _n_dim; ++i_dim) {
      qpoints(i_dim) = sub.variables->template get<Array<double>>("pos" + std::to_string(i_dim));
    }
    for (int i_var = 0; i_var < _n_var; ++i_var) {
      sub.variables->assign_array(qpoints(_n_dim + i_var), _var_names[i_var]);
    }
    return qpoints;
  }
  std::vector<std::string> var_names() {return _var_names;}

  void visualize(std::string format, std::string name, int n_sample, bool wireframe, next::Sequence<T&> seq,
                 double time, const Basis& basis, std::function<bool(T&)> mask) {
    auto visualizer = Visualizer::create(format, _n_dim, wireframe ? 1 : _n_dim_topo, name, _var_names,
                                         time, Visualizer::block);
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (Int i = 0; i < seq.size(); ++i) if (mask(seq[i])) {
      Array<double> qpoints {evaluate(seq[i])};
      Vis_data vis_dat(qpoints, basis);
      if (wireframe) {
        Array<double> edges {vis_dat.edges(n_sample)};
        for (int i_dim = 0; i_dim < _n_dim_topo; ++i_dim) {
          for (int i_edge = 0; i_edge < edges(i_dim).shape()[0]; ++i_edge) {
            #pragma omp critical
            visualizer->write_block(edges(i_dim)(i_edge)(0, _n_dim),
                                    edges(i_dim)(i_edge)(_n_dim, _n_dim + _n_var));
          }
        }
      } else {
        Array<double> interior {vis_dat.interior(n_sample)};
        #pragma omp critical
        visualizer->write_block(interior(0, _n_dim), interior(_n_dim, _n_dim + _n_var));
      }
    }
  }

  private:
  Interpreter _inter;
  std::function<void(Namespace&, T&)> _assign;
  std::string _expr;
  Int _n_var;
  Int _n_dim;
  Int _n_dim_topo;
  std::vector<Int> _shape;
  std::vector<std::string> _var_names;
};
//! \endcond

void Solver::bounds_surface(std::string expr, int bc_sn, int n_sample = 20) {
  // setup
  const int nd = params.n_dim;
  auto bc_cons {acc_mesh->boundary_connections()};
  Boundary_connection* reference_con = nullptr;
  for (auto& con : bc_cons) {
    if (con.boundary_condition() == bc_sn) reference_con = &con;
  }
  if (!reference_con) return;
  Vis_evaluator<Boundary_connection> evaluator(
    _interpreter(),
    [&](Namespace& space, Boundary_connection& con){vis_variables::surface(space, con);},
    expr, *reference_con, params.n_dim - 1
  );
  std::vector<std::string> var_names = evaluator.var_names();
  Int n_var = var_names.size();
  Mat<> weights = math::pow_outer(basis.node_weights(), params.n_dim - 1);
  // write the state to the faces so that the BCs can access it
  compute_write_face(_kernel_mesh());
  // compute the integral
  Array<double> bounds({2, n_var});
  for (int i_var = 0; i_var < n_var; ++i_var) {
    bounds(0)[i_var] = huge;
    bounds(1)[i_var] = -huge;
  }
  #if !HEXED_USE_MPI
  //#pragma omp parallel for reduction(+:integral)
  #endif
  for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
    auto& con {bc_cons[i_con]};
    if (con.boundary_condition() != bc_sn) continue;
    Array<double> qpoints{evaluator.evaluate(con)};
    Vis_data vis_dat(qpoints(nd, end), basis);
    Array<double> interior = vis_dat.interior(n_sample);
    for (int i_var = 0; i_var < n_var; ++i_var) {
      for (int i_point = 0; i_point < interior(i_var).size(); ++i_point) {
        bounds(0)[i_var] = std::min(bounds(0)[i_var], interior(i_var)[i_point]);
        bounds(1)[i_var] = std::max(bounds(1)[i_var], interior(i_var)[i_point]);
      }
    }
  }
  for (int i_var = 0; i_var < n_var; ++i_var) {
    _namespace->assign("min_surface_" + var_names[i_var], bounds(0)[i_var]);
    _namespace->assign("max_surface_" + var_names[i_var], bounds(1)[i_var]);
  }
}

void Solver::integrate_field(std::string expr) {
  Stopwatch_tree::Starter sw_starter(stopwatch["integrals"]["field"]);
  // setup
  const int nd = params.n_dim;
  auto& elems {acc_mesh->elements()};
  if (!elems.size()) return;
  Vis_evaluator<Element> evaluator(
    _interpreter(),
    [&](Namespace& space, Element& elem) {vis_variables::field(space, elem, basis);},
    expr, elems[0], params.n_dim
  );
  std::vector<std::string> var_names = evaluator.var_names();
  Mat<> weights = math::pow_outer(basis.node_weights(), params.n_dim);
  // compute the integral
  Mat<dyn, dyn> integral = Mat<dyn, dyn>::Zero(var_names.size(), 1);
  #if !HEXED_USE_MPI
  #pragma omp parallel for reduction(+:integral)
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& elem = elems[i_elem];
    double volume = math::pow(elem.nominal_size(), params.n_dim);
    Array<double> qpoints{evaluator.evaluate(elem)};
    for (int i_var = 0; i_var < (int)var_names.size(); ++i_var) {
      integral(i_var) += volume*weights.dot(qpoints(nd + i_var).vector());
    }
  }
  for (int i_var = 0; i_var < (int)var_names.size(); ++i_var) {
    _namespace->assign("integral_field_" + var_names[i_var], integral(i_var));
  }
  ++stopwatch["integrals"]["field"].work_units_completed;
  ++stopwatch["integrals"].work_units_completed;
};

void Solver::integrate_surface(std::string expr, int bc_sn) {
  Stopwatch_tree::Starter sw_starter(stopwatch["integrals"]["surface"]);
  // setup
  const int nd = params.n_dim;
  const int nq = params.n_qpoint();
  const int nfq = nq/basis.row_size;
  auto bc_cons {acc_mesh->boundary_connections()};
  Tree dummy_tree(nd, 1);
  Element dummy_elem(params, dummy_tree, true);
  next::Mesh_blocks dummy_blocks(nd, basis);
  dummy_elem.create_shape(dummy_blocks);
  Boundary_connection dummy_con(dummy_elem.face(0), bc_sn, params.n_dim);
  Vis_evaluator<Boundary_connection> evaluator(
    _interpreter(),
    [&](Namespace& space, Boundary_connection& con){vis_variables::surface(space, con);},
    expr, dummy_con, params.n_dim - 1
  );
  std::vector<std::string> var_names = evaluator.var_names();
  Mat<> weights = math::pow_outer(basis.node_weights(), params.n_dim - 1);
  // write the state to the faces so that the BCs can access it
  compute_write_face(_kernel_mesh());
  // compute the integral
  Mat<dyn, dyn> integral = Mat<dyn, dyn>::Zero(var_names.size(), 1);
  #if !HEXED_USE_MPI
  #pragma omp parallel for reduction(+:integral)
  #endif
  for (int i_con = 0; i_con < bc_cons.size(); ++i_con) {
    auto& con {bc_cons[i_con]};
    if (con.boundary_condition() != bc_sn) continue;
    double area = con.inside().nominal_area();
    Array<double> qpoints{evaluator.evaluate(con)};
    Array<double> nrml = con.normal().copy();
    for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
      double nrml_mag = 0;
      for (int i_dim = 0; i_dim < nd; ++i_dim) {
        nrml_mag += math::pow(nrml(i_dim)[i_qpoint], 2);
      }
      nrml_mag = std::sqrt(nrml_mag);
      for (int i_var = 0; i_var < (int)var_names.size(); ++i_var) {
        integral(i_var) += nrml_mag*weights(i_qpoint)*area*qpoints(nd + i_var)[i_qpoint];
      }
    }
  }
  for (int i_var = 0; i_var < (int)var_names.size(); ++i_var) {
    _namespace->assign("integral_surface_" + var_names[i_var], integral(i_var));
  }
  ++stopwatch["integrals"]["surface"].work_units_completed;
  ++stopwatch["integrals"].work_units_completed;
};

void Solver::visualize_field(std::string format, std::string name, std::string expr, int n_sample, bool wireframe) {
  std::string sw_name = "field";
  if (wireframe) sw_name = sw_name + " wireframe";
  Stopwatch_tree::Starter sw_starter(stopwatch["visualization"][sw_name]);
  HEXED_ASSERT(params.n_dim > wireframe, "can only visualize field wireframes in > 1D");
  auto& elems = acc_mesh->elements();
  if (!elems.size()) return;
  Vis_evaluator<Element> evaluator(
    _interpreter(),
    [&](Namespace& space, Element& elem) {vis_variables::field(space, elem, basis);},
    expr, elems[0], params.n_dim
  );
  next::Sequence<Element&> elem_seq = {
    [&elems](Int index)->Element& {return elems[index];},
    [&elems]()->Int {return elems.size();},
  };
  evaluator.visualize(format, name, n_sample, wireframe, elem_seq,
                      _namespace->get<double>("flow_time"), basis, [](Element&){return true;});
  ++stopwatch["visualization"].work_units_completed;
  stopwatch["visualization"][sw_name].work_units_completed += elems.size();
}

void Solver::visualize_surface(std::string format, std::string name, int bc_sn, std::string expr,
                               int n_sample, bool wireframe) {
  std::string sw_name = "surface";
  if (wireframe) sw_name = sw_name + " wireframe";
  Stopwatch_tree::Starter sw_starter(stopwatch["visualization"][sw_name]);
  HEXED_ASSERT(params.n_dim > 1, "cannot visualize surfaces in 1D");
  HEXED_ASSERT(params.n_dim > 1 + wireframe, "can only visualize surface wireframes in 3D");
  auto bc_cons {acc_mesh->boundary_connections()};
  Boundary_connection* reference_con = nullptr;
  for (auto& con : bc_cons) {
    if (con.boundary_condition() == bc_sn) reference_con = &con;
  }
  if (!reference_con) return;
  Vis_evaluator<Boundary_connection> evaluator(
    _interpreter(),
    [&](Namespace& space, Boundary_connection& con){vis_variables::surface(space, con);},
    expr, *reference_con, params.n_dim - 1
  );
  evaluator.visualize(format, name, n_sample, wireframe, bc_cons,
                      _namespace->get<double>("flow_time"), basis,
                      [bc_sn](Boundary_connection& con){return con.boundary_condition() == bc_sn;});
  ++stopwatch["visualization"].work_units_completed;
  stopwatch["visualization"][sw_name].work_units_completed += bc_cons.size();
}

void Solver::visualize_contour(std::string format, std::string name, std::string contour_expr,
                               std::string vis_expr, double const_tol, int n_sample) {
  Stopwatch_tree::Starter sw_starter(stopwatch["visualization"]["contour"]);
  HEXED_ASSERT(params.n_dim > 1, "cannot visualize surfaces in 1D");
  auto& elems = acc_mesh->elements();
  if (!elems.size()) return;
  vis_expr = vis_expr + ";hexed_contour = " + contour_expr + ";";
  Vis_evaluator<Element> evaluator(
    _interpreter(),
    [&](Namespace& space, Element& elem) {vis_variables::field(space, elem, basis);},
    vis_expr, elems[0], params.n_dim
  );
  auto var_names = evaluator.var_names();
  int i_contour = std::find(var_names.begin(), var_names.end(), "hexed_contour") - var_names.begin();
  auto visualizer = Visualizer::create(format, params.n_dim, params.n_dim - 1, name, var_names,
                                       _namespace->get<double>("flow_time"), Visualizer::block);
  Int n_write = 0;
  #if !HEXED_USE_MPI
  #pragma omp parallel for reduction(+:n_write)
  #endif
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    Array<double> qpoints {evaluator.evaluate(elems[i_elem])};
    Vis_data data(qpoints, basis);
    auto contour = data.compute_contour(params.n_dim + i_contour, 0., n_sample/2, 4, const_tol);
    if (contour.elem_vert_inds.size()) {
      ++n_write;
      Array<double> values = data.sample(contour.vert_ref_coords);
      #pragma omp critical
      visualizer->write_unstruct(contour.elem_vert_inds, values(0, params.n_dim), values(params.n_dim, end));
    }
  }
  if (!n_write) {
    printers::warn("Warning: ", true);
    printers::warn("Contour is empty. You won't be able to open it in Paraview. ");
  }
  ++stopwatch["visualization"].work_units_completed;
  stopwatch["visualization"]["contour"].work_units_completed += n_write;
}

void Solver::vis_lts_constraints(std::string format, std::string name, int n_sample) {
  auto& elems = acc_mesh->elements();
  int nq = params.n_qpoint();
  // write local time steps for convection and diffusion to the mass and energy of the reference state.
  // Reference state is used for storage because `Element::time_step_scale` only has space for one scalar
  for (int i_term = 0; i_term < 2; ++i_term) {
    double safeties [] {1., huge};
    max_dt(safeties[i_term], safeties[!i_term]);
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      Array<double> res_cache({params.n_var, nq}, elems[i_elem].residual_cache());
      res_cache(params.n_dim + i_term) = elems[i_elem].time_step_scale();
    }
  }
  std::string expr {"lts_convective = residual_density; lts_diffusive = residual_energy;"
                    "lts_ratio = lts_diffusive/lts_convective;"};
  visualize_field(format, name, expr, n_sample);
}

Array<double> Solver::skews() {
  auto& elems = acc_mesh->elements();
  Array<double> s({elems.size()});
  Equiangle_skewness equi;
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    s[i_elem] = equi(elems[i_elem], basis, _namespace->get<double>("flow_time"))[0];
  }
  return s;
}

}
