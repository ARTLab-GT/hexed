#include <fstream>
#include <iostream>
#include <hdf5.h>

#include <hexed/config.hpp>
#include <hexed/Solver.hpp>
#include <hexed/Tecplot_file.hpp>
#include <hexed/Vis_data.hpp>
#include <hexed/Xdmf_wrapper.hpp>
#include <hexed/Gauss_lobatto.hpp>
#include <hexed/Face_permutation.hpp>
#include <hexed/Row_index.hpp>
#include <hexed/stabilizing_art_visc.hpp>
#include <hexed/Array.hpp>
#include <hexed/vis_variables.hpp>
#include <hexed/Printer.hpp>
#include <hexed/Navier_stokes.hpp>
#include <hexed/Spatial.hpp>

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

void Solver::_synch_timing() {
  #if HEXED_USE_MPI && HEXED_OBSESSIVE_TIMING
  Stopwatch_tree::Starter starter(stopwatch["synchronization"]);
  MPI_Barrier(MPI_COMM_WORLD);
  ++stopwatch["synchronization"].work_units_completed;
  #endif
}

double Solver::_max_roughness() {
  double relative = _namespace->get<double>("max_roughness_reynolds")/_namespace->get<double>("reynolds_per_length");
  return std::min(_namespace->get<double>("max_roughness_absolute"), relative);
}

std::vector<std::string> Solver::_state_var_names() {
  std::vector<std::string> state_vars;
  for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) state_vars.push_back("momentum" + std::to_string(i_dim));
  state_vars.push_back("density");
  state_vars.push_back("energy");
  if (turb == k_omega) {
    state_vars.push_back("turbulent_kinetic_energy");
    state_vars.push_back("turbulent_dissipation_bassi");
  }
  HEXED_ASSERT(params.n_var == (Int)state_vars.size(), "wrong number of state variables")
  return state_vars;
}

Navier_stokes_options Solver::_get_ns_opts() {
  bool use_sust = _namespace->get<int>("use_sustaining_terms");
  return {
    .visc = visc,
    .therm_cond = therm_cond,
    .spec_turb_kin_ener_ambient = use_sust*_namespace->get<double>("freestream_specific_turbulent_kinetic_energy"),
    .spec_turb_diss_ambient = use_sust*_namespace->get<double>("freestream_specific_turbulent_dissipation"),
  };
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
  auto& bc_cons {_preti_masks[_preti_level]->bound_cons};
  #if HEXED_OBSESSIVE_TIMING
  Stopwatch_tree::Starter starter(stopwatch["flow equations"]["boundary conditions"]);
  stopwatch["flow equations"]["boundary conditions"].work_units_completed += bc_cons.size();
  #endif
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
        if (!std::isfinite(ghost(i_var)[i_qpoint])) ghost(i_var)[i_qpoint] = inside(i_var)[i_qpoint];
      }
    }
    #if HEXED_EXTRAP_GRAD_VARS
    Array<double> ghost_gv = bc_cons[i_con]->ghost().flow_state()(1);
    #if HEXED_LAMINAR_CONSERVED_GRAD
    ghost_gv = ghost;
    #else
    Array<double> kin_ener({params.n_qpoint()});
    kin_ener = 0.;
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      ghost_gv(i_dim) = ghost(i_dim)/ghost(params.n_dim);
      kin_ener += .5*ghost_gv(i_dim)*ghost_gv(i_dim);
    }
    ghost_gv(params.n_dim) = ghost(params.n_dim);
    for (int i_var = params.n_dim + 1; i_var < params.n_var; ++i_var) {
      ghost_gv(i_var) = ghost(i_var)/ghost(params.n_dim);
    }
    ghost_gv(params.n_dim + 1) -= kin_ener;
    #endif
    #endif
  }
}

void Solver::apply_flux_bcs() {
  auto& bc_cons {_preti_masks[_preti_level]->bound_cons};
  #if HEXED_OBSESSIVE_TIMING
  Stopwatch_tree::Starter starter(stopwatch["flow equations"]["boundary conditions"]);
  stopwatch["flow equations"]["boundary conditions"].work_units_completed += bc_cons.size();
  #endif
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
        if (!std::isfinite(ghost(i_var)[i_qpoint])) ghost(i_var)[i_qpoint] = 0.;
      }
    }
  }
}

void Solver::apply_state_smear_bcs() {
  auto& bc_cons {_preti_masks[_preti_level]->bound_cons};
  #if HEXED_OBSESSIVE_TIMING
  Stopwatch_tree::Starter starter(stopwatch["fix nonphysical"]["boundary conditions"]);
  stopwatch["fix nonphysical"]["boundary conditions"].work_units_completed += bc_cons.size();
  #endif
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
    int bc_sn = bc_cons[i_con]->boundary_condition();
    acc_mesh->boundary_condition(bc_sn).apply_state_smear(*bc_cons[i_con]);
    Array<double> ghost = bc_cons[i_con]->ghost().flow_state()(0);
    Array<double> inside = bc_cons[i_con]->inside().flow_state()(0);
    for (int i_var = 0; i_var < params.n_var; ++i_var) {
      for (int i_qpoint = 0; i_qpoint < params.n_face_qpoint(); ++i_qpoint) {
        if (!std::isfinite(ghost(i_var)[i_qpoint])) ghost(i_var)[i_qpoint] = inside(i_var)[i_qpoint];
      }
    }
    #if HEXED_EXTRAP_GRAD_VARS
    bc_cons[i_con]->ghost().flow_state()(1) = bc_cons[i_con]->ghost().flow_state()(0);
    #endif
  }
}

void Solver::apply_flux_smear_bcs() {
  auto& bc_cons {_preti_masks[_preti_level]->bound_cons};
  #if HEXED_OBSESSIVE_TIMING
  Stopwatch_tree::Starter starter(stopwatch["fix nonphysical"]["boundary conditions"]);
  stopwatch["fix nonphysical"]["boundary conditions"].work_units_completed += bc_cons.size();
  #endif
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
    Boundary_connection* con = bc_cons[i_con];
    con->flux_cache() = con->inside().flow_state()(1);
    int bc_sn = con->boundary_condition();
    acc_mesh->boundary_condition(bc_sn).apply_flux_smear(*con);
    Array<double> ghost = bc_cons[i_con]->ghost().flow_state()(1);
    for (int i_var = 0; i_var < params.n_var; ++i_var) {
      for (int i_qpoint = 0; i_qpoint < params.n_face_qpoint(); ++i_qpoint) {
        if (!std::isfinite(ghost(i_var)[i_qpoint])) ghost(i_var)[i_qpoint] = 0.;
      }
    }
  }
}

void Solver::apply_avc_diff_bcs() {
  auto bc_cons {acc_mesh->boundary_connections()};
  #if HEXED_OBSESSIVE_TIMING
  Stopwatch_tree::Starter starter(stopwatch["artificial viscosity equations"]["diffusion"]["boundary conditions"]);
  stopwatch["artificial viscosity equations"]["diffusion"]["boundary conditions"].work_units_completed
    += bc_cons.size();
  #endif
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
    int bc_sn = bc_cons[i_con].boundary_condition();
    acc_mesh->boundary_condition(bc_sn).apply_diffusion(bc_cons[i_con]);
    #if HEXED_EXTRAP_GRAD_VARS
    bc_cons[i_con].ghost().flow_state()(1) = bc_cons[i_con].ghost().flow_state()(0);
    #endif
  }
}

void Solver::apply_avc_diff_flux_bcs() {
  auto bc_cons {acc_mesh->boundary_connections()};
  #if HEXED_OBSESSIVE_TIMING
  Stopwatch_tree::Starter starter(stopwatch["artificial viscosity equations"]["diffusion"]["boundary conditions"]);
  stopwatch["artificial viscosity equations"]["diffusion"]["boundary conditions"].work_units_completed
    += bc_cons.size();
  #endif
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_con = 0; i_con < bc_cons.size(); ++i_con) {
    int bc_sn = bc_cons[i_con].boundary_condition();
    acc_mesh->boundary_condition(bc_sn).flux_diffusion(bc_cons[i_con]);
  }
}

void Solver::apply_fta_flux_bcs() {
  auto bc_cons {acc_mesh->boundary_connections()};
  #if HEXED_OBSESSIVE_TIMING
  Stopwatch_tree::Starter starter(stopwatch["fix nonphysical"]["boundary conditions"]);
  stopwatch["fix nonphysical"]["boundary conditions"].work_units_completed += bc_cons.size();
  #endif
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

double Solver::max_dt(double msc, double msd, Navier_stokes_options ns_opts, Stopwatch_tree& sw) {
  Kernel_options opts {
    .stopwatch = sw,
    .dt = 0,
    .i_stage = 0,
  };
  bool local_time = _time_scheme != explicit_unsteady;
  local_time = local_time && !_namespace->get<int>("force_global_time");
  if (use_ldg()) {
    return max_dt_navier_stokes(_kernel_mesh(), opts, msc, msd, local_time, ns_opts);
  } else {
    return max_dt_euler(_kernel_mesh(), opts, msc, msd, local_time, ns_opts);
  }
}

void Solver::_init_face_state() {
  compute_write_face(_kernel_mesh(), _get_ns_opts());
  auto bc_cons {acc_mesh->boundary_connections()};
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
    int bc_sn = bc_cons[i_con].boundary_condition();
    acc_mesh->boundary_condition(bc_sn).init_cache(bc_cons[i_con]);
  }
  update_bound_conds();
  for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) {
    std::string var_name = str_cat("extremal_bc_is_smooth", i_face/2, i_face%2);
    _namespace->assign<int>(var_name, acc_mesh->boundary_condition(i_face).smooth());
  }
}

Interpreter Solver::_interpreter() {
  Interpreter inter(std::vector<std::string>{});
  inter.variables = _namespace;
  return inter;
}

void add_equation(Stopwatch_tree& sw_tree, std::string name, bool has_diffusion) {
  std::string unit = "(element*(time integration stage))";
  sw_tree.emplace(name, unit);
  #if HEXED_OBSESSIVE_TIMING
  sw_tree[name].emplace("prolong/restrict", unit, false);
  sw_tree[name].emplace("transfer", "((remote face)*(time integration stage))", false);
  sw_tree[name].emplace("boundary conditions", "((boundary face)*(time integration stage))", false);
  sw_tree[name].emplace("barrier0", "(time integration stages)", false);
  sw_tree[name].emplace("barrier1", "(time integration stages)", false);
  sw_tree[name].emplace("barrier2", "(time integration stages)", false);
  sw_tree[name].emplace("barrier3", "(time integration stages)", false);
  sw_tree[name].emplace("barrier4", "(time integration stages)", false);
  sw_tree[name].emplace("barrier5", "(time integration stages)", false);
  sw_tree[name].emplace("barrier6", "(time integration stages)", false);
  for (std::string type : {"cartesian", "deformed"}) {
    sw_tree[name].emplace(type, unit, false);
    sw_tree[name][type].emplace("compute time step", unit, false);
    sw_tree[name][type].emplace("neighbor", "(connection*(time integration stage))", false);
    sw_tree[name][type].emplace("local", unit, false);
    if (has_diffusion) sw_tree[name][type].emplace("reconcile LDG flux", unit, false);
  }
  #endif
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
, _preti_level{0}
, _time_scheme{time_scheme}
, _shock_width_growth{0}
, _shock_width_growth_far{0}
, _shock_width_far_dist{0}
{
  add_equation(stopwatch, "flow equations", use_ldg());
  stopwatch.emplace("artificial viscosity equations", "(element*(nominal iteration))");
  stopwatch["artificial viscosity equations"].emplace("initialize", "(element*initialization)", false);
  add_equation(stopwatch["artificial viscosity equations"], "advection", false);
  add_equation(stopwatch["artificial viscosity equations"], "diffusion", true);
  add_equation(stopwatch, "fix nonphysical", true);
  add_equation(stopwatch, "compute wall distance", true);
  add_equation(stopwatch, "residual computation", use_ldg());
  stopwatch["fix nonphysical"].emplace("check", "(element check)", false);
  #if HEXED_OBSESSIVE_TIMING
  stopwatch["flow equations"].emplace("difference limiting initial", "(element*(time integration stage))", false);
  stopwatch["flow equations"].emplace("difference limiting final", "(element*(time integration stage))", false);
  stopwatch["flow equations"].emplace("setup", "(element*(time integration stage))", false);
  stopwatch["compute wall distance"].emplace("write face", "(element*(time integration stage))", false);
  #endif
  stopwatch.emplace("visualization", "file");
  stopwatch["visualization"].emplace("field", "element");
  stopwatch["visualization"].emplace("field wireframe", "element");
  stopwatch["visualization"].emplace("surface", "surface face");
  stopwatch["visualization"].emplace("surface wireframe", "surface face");
  stopwatch["visualization"].emplace("contour", "element");
  stopwatch["visualization"].emplace("barrier", "barrier");
  stopwatch.emplace("write restart", "restart file");
  stopwatch.emplace("jacobian calculation", "update");
  stopwatch["jacobian calculation"].emplace("local", "(element*update)");
  stopwatch["jacobian calculation"].emplace("barrier", "barrier");
  stopwatch["jacobian calculation"].emplace("transfer", "update");
  stopwatch["jacobian calculation"].emplace("prolong/restrict", "update");
  stopwatch["jacobian calculation"].emplace("boundary", "update");
  stopwatch["jacobian calculation"].emplace("neighbor", "update");
  stopwatch["jacobian calculation"].emplace("masking", "update");
  stopwatch.emplace("integrals", "integral");
  stopwatch["integrals"].emplace("field", "integral");
  stopwatch["integrals"]["field"].emplace("reduction", "integral");
  stopwatch["integrals"].emplace("surface", "integral");
  stopwatch["integrals"]["surface"].emplace("reduction", "integral");
  stopwatch.emplace("uncertainty estimation", "(element*estimate)");
  stopwatch["uncertainty estimation"].emplace("bounds", "unspecified");
  stopwatch["uncertainty estimation"].emplace("smoothness", "unspecified");
  #if HEXED_USE_MPI && HEXED_OBSESSIVE_TIMING
  stopwatch.emplace("synchronization", "barrier");
  #endif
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

Accessible_mesh& Solver::mesh() {return *acc_mesh;}
Storage_params Solver::storage_params() {return params;}
const Stopwatch_tree& Solver::stopwatch_tree() {return stopwatch;}

void Solver::read_mesh(std::string file_name, std::vector<std::shared_ptr<Flow_bc>> bcs) {
  acc_mesh = std::make_unique<Accessible_mesh>(params, file_name, bcs, turb);
  calc_jacobian();
}

void Solver::read_state(std::string file_name) {
  auto& elems = acc_mesh->elements();
  file_name = str_cat(file_name, ".rank", world_rank(), ".state.h5");
  if (acc_mesh->elements().size()) {
    HEXED_ASSERT(std::filesystem::exists(file_name), str_cat("State file `", file_name, "` not found."))
    hid_t file = H5Fopen(file_name.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    hsize_t n_elem = elems.size();
    HEXED_ASSERT(Int(n_elem) == acc_mesh->elements().size(), "File contains wrong number of elements.")
    hsize_t n_var_numeric = params.n_var_numeric();
    hsize_t n_var = params.n_var;
    hsize_t n_qpoint = params.n_qpoint();
    hsize_t n_fqpoint = params.n_face_qpoint();
    hid_t state_dset = H5Dopen(file, "state", H5P_DEFAULT);
    hid_t flux_dset = H5Dopen(file, "face_flux", H5P_DEFAULT);
    hsize_t state_dims [3] {1, n_var_numeric, n_qpoint};
    hsize_t flux_dims [4] {1, 1, n_var, n_fqpoint};
    for (hsize_t i_elem = 0; i_elem < n_elem; ++i_elem) {
      auto& elem = elems[i_elem];
      hid_t mspace = H5Screate_simple(3, state_dims, nullptr);
      hsize_t offset [3] {i_elem, 0, 0};
      hsize_t stride [3] {1, 1, 1};
      hid_t dspace = H5Dget_space(state_dset);
      H5Sselect_hyperslab(dspace, H5S_SELECT_SET, offset, stride, state_dims, nullptr);
      H5Dread(state_dset, H5T_NATIVE_DOUBLE, mspace, dspace, H5P_DEFAULT, elem.state());
      H5Sclose(dspace);
      H5Sclose(mspace);
      for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) {
        hid_t mspace = H5Screate_simple(4, flux_dims, nullptr);
        hsize_t offset [4] {i_elem, hsize_t(i_face), 0, 0};
        hsize_t stride [4] {1, 1, 1, 1};
        hid_t dspace = H5Dget_space(flux_dset);
        H5Sselect_hyperslab(dspace, H5S_SELECT_SET, offset, stride, flux_dims, nullptr);
        H5Dread(flux_dset, H5T_NATIVE_DOUBLE, mspace, dspace, H5P_DEFAULT, elem.face(i_face, 1));
        H5Sclose(dspace);
        H5Sclose(mspace);
      }
    }
    H5Dclose(state_dset);
    H5Dclose(flux_dset);
    H5Fclose(file);
  }
  _init_face_state();
}

void Solver::write_state(std::string file_name) {
  Stopwatch_tree::Starter starter(stopwatch["write restart"]);
  auto& elems = acc_mesh->elements();
  if (elems.size()) {
    file_name = str_cat(file_name, ".rank", world_rank(), ".state.h5");
    hid_t file = H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    hsize_t n_elem = elems.size();
    hsize_t n_var_numeric = params.n_var_numeric();
    hsize_t n_var = params.n_var;
    hsize_t n_qpoint = params.n_qpoint();
    hsize_t n_fqpoint = params.n_face_qpoint();
    hsize_t state_dims [3] {n_elem, n_var_numeric, n_qpoint};
    hsize_t flux_dims [4] {n_elem, hsize_t(2*params.n_dim), n_var, n_fqpoint};
    hid_t fspace = H5Screate_simple(3, state_dims, nullptr);
    hid_t state_dset = H5Dcreate(file, "state", H5T_NATIVE_DOUBLE, fspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Sclose(fspace);
    fspace = H5Screate_simple(4, flux_dims, nullptr);
    hid_t flux_dset = H5Dcreate(file, "face_flux", H5T_NATIVE_DOUBLE, fspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Sclose(fspace);
    state_dims[0] = 1;
    flux_dims[0] = 1;
    flux_dims[1] = 1;
    for (hsize_t i_elem = 0; i_elem < n_elem; ++i_elem) {
      auto& elem = elems[i_elem];
      hid_t mspace = H5Screate_simple(3, state_dims, nullptr);
      hsize_t offset [3] {i_elem, 0, 0};
      hsize_t stride [3] {1, 1, 1};
      hid_t dspace = H5Dget_space(state_dset);
      H5Sselect_hyperslab(dspace, H5S_SELECT_SET, offset, stride, state_dims, nullptr);
      H5Dwrite(state_dset, H5T_NATIVE_DOUBLE, mspace, dspace, H5P_DEFAULT, elem.state());
      H5Sclose(dspace);
      H5Sclose(mspace);
      for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) {
        hid_t mspace = H5Screate_simple(4, flux_dims, nullptr);
        hsize_t offset [4] {i_elem, hsize_t(i_face), 0, 0};
        hsize_t stride [4] {1, 1, 1, 1};
        hid_t dspace = H5Dget_space(flux_dset);
        H5Sselect_hyperslab(dspace, H5S_SELECT_SET, offset, stride, flux_dims, nullptr);
        H5Dwrite(flux_dset, H5T_NATIVE_DOUBLE, mspace, dspace, H5P_DEFAULT, elem.face(i_face, 1));
        H5Sclose(dspace);
        H5Sclose(mspace);
      }
    }
    H5Dclose(state_dset);
    H5Dclose(flux_dset);
    H5Fclose(file);
  }
  ++stopwatch["write restart"].work_units_completed;
}

void Solver::calc_jacobian() {
  Stopwatch_tree::Starter starter(stopwatch["jacobian calculation"]);
  _preti_masks = acc_mesh->preti_masks(basis, _namespace->get<int>("preti"));
  // compute element jacobians and face normal vectors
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
  // transfer normal data for remote faces
  int offset = params.face_normal_offset(params.n_dim, params.n_var, params.row_size);
  // transfer face jacobian data for remote faces that are also coarse faces for face refinements
  acc_mesh->transfer_face_data(false, offset, offset + params.n_dim);
  acc_mesh->transfer_face_data(false, 0, 2*params.n_var);
  // prolong face jacobian data for refined faces
  compute_prolong(_preti_masks[0]->kernel_mesh, 0, 0);
  compute_prolong(_preti_masks[0]->kernel_mesh, 0, 1);
  // for refined faces, compute normals from prolonged face jacobians,
  // because jacobians can be prolonged exactly whereas normal may have errors
  auto face_refs = acc_mesh->face_refinements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (auto& vec : face_refs) {
    for (auto& ref : vec) if (ref.is_deformed()) {
      for (int i_fine = 0; i_fine < 2; ++i_fine) {
        Face* fine = ref.fine()[i_fine];
        for (int i_qpoint = 0; i_qpoint < params.n_face_qpoint(); ++i_qpoint) {
          if (params.n_dim == 2) {
            fine->normal()( fine->i_dim())[i_qpoint] =  fine->flow_state()(0)(!fine->i_dim())[i_qpoint];
            fine->normal()(!fine->i_dim())[i_qpoint] = -fine->flow_state()(0)( fine->i_dim())[i_qpoint];
          }
          if (params.n_dim == 3) {
            Mat<3> vec0 = fine->flow_state()(0)(0, 3).column(i_qpoint).vector();
            Mat<3> vec1 = fine->flow_state()(1)(0, 3).column(i_qpoint).vector();
            fine->normal().column(i_qpoint).vector() = vec0.cross(vec1);
          }
        }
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
  // check that all the normals agree on both faces of every connection
  bool bad = false;
  for (Neighbor_connection& con : acc_mesh->neighbor_connections(1)) {
    auto dir = con.get_direction();
    Array<double> temp_storage = Array<double>::make_uniform({params.n_var, params.n_face_qpoint()}, 0.);
    temp_storage(0, params.n_dim) = con.face(1).normal();
    auto perm = compute_face_permutation(params.n_dim, params.row_size, dir, temp_storage.data(), turb);
    perm->match_faces();
    Array<double> nrml0 = con.face(0).normal()*(con.face(0).nominal_area()*math::sign(!dir.flip_normal(0)));
    Array<double> nrml1 = temp_storage(0, params.n_dim)*(con.face(1).nominal_area()*math::sign(!dir.flip_normal(1)));
    double error = (nrml0 - nrml1).norm()/con.face(0).nominal_area();
    if (!(error < 1e-8)) {
      std::string message = str_cat("normal mismatch (error = ", error, "): ", dir, "\n", nrml0, nrml1,
                                    "nominal area = ", con.face(0).nominal_area(),
                                    "\nface0 associated with ", con.face(0).association_descript(),
                                    "\nface1 associated with ", con.face(1).association_descript(),
                                    "\nrank ", world_rank(),
                                    "\n");
      if (!bad) {
        for (int i_side = 0; i_side < 2; ++i_side) {
          Element* elem = con.face(i_side).find_element();
          if (elem) elem->shape().visualize("default", str_cat("bad_elem", i_side, "_rank", world_rank()));
          message += str_cat(elem, " ");
        }
      }
      printers::error(message, "\n\n");
      bad = true;
    }
  }
  _preti_masks[0]->desired_iters = 1;
  _preti_masks[0]->repeat = true;
  _init_face_state();
  if (bad) {
    acc_mesh->visualize("default", _namespace->get<std::string>("working_dir") + "bad_mesh");
    HEXED_THROW("Face normal mismatch.")
  }
  Interpreter inter = _interpreter();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    auto& elem = elements[i_elem];
    auto sub = inter.make_sub();
    vis_variables::element(*sub.variables, elem);
    sub.exec("hexed_is_target = " + _namespace->get<std::string>("target_element_if"));
    elem.is_target = sub.variables->get<int>("hexed_is_target");
  }
}

void Solver::init_wall_dist() {
  printers::log("start init_wall_dist\n");
  auto& elems = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    Array<double>({params.n_qpoint()}, elems[i_elem].qpoint_wall_dist()) = 0.;
    Array<double>({params.n_var, params.n_qpoint()}, elems[i_elem].residual_cache()) = 0.;
  }
  printers::log("end init_wall_dist\n");
}

void Solver::update_wall_dist(Int n_iter) {
  printers::log("start update_wall_dist\n");
  if (world_rank() == 0) printers::info("\n  Updating wall distance estimate...\n");
  Stopwatch_tree::Starter starter(stopwatch["compute wall distance"]);
  auto state_bc = [&]() {
    auto bc_cons {_preti_masks[0]->bound_cons};
    #if HEXED_OBSESSIVE_TIMING
    Stopwatch_tree::Starter starter(stopwatch["compute wall distance"]["boundary conditions"]);
    stopwatch["compute wall distance"]["boundary conditions"].work_units_completed += bc_cons.size();
    #endif
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
      Array<double> ghost = bc_cons[i_con]->ghost().flow_state(); // note that we send both inviscid and viscous
      Array<double> inside = bc_cons[i_con]->inside().flow_state()(0);
      ghost(0) = double(math::sign(bc_cons[i_con]->boundary_condition() < 2*params.n_dim))*inside;
      ghost(1) = ghost(0);
    }
  };
  auto flux_bc = [&]() {
    auto bc_cons {_preti_masks[0]->bound_cons};
    #if HEXED_OBSESSIVE_TIMING
    Stopwatch_tree::Starter starter(stopwatch["compute wall distance"]["boundary conditions"]);
    stopwatch["compute wall distance"]["boundary conditions"].work_units_completed += bc_cons.size();
    #endif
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
    .stopwatch = stopwatch["compute wall distance"],
    .dt = 1.,
    .i_stage = 0,
  };
  auto& elems = acc_mesh->elements();
  std::vector<Element*> sharp_elems;
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& elem = elems[i_elem];
    bool is_sharp = false;
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) is_sharp = is_sharp || elem.is_sharp(i_dim);
    if (is_sharp) sharp_elems.push_back(&elem);
  }
  Int n_cheby = _namespace->get<int>("n_cheby_wall_dist");
  double cheby_safety = _namespace->get<double>("cheby_safety");
  int n_inner = _namespace->get<int>("n_wall_dist_inner_iters");
  double safety = _namespace->get<double>("wall_dist_max_safety");
  Mat<dyn, dyn> interp_mat(params.row_size, 2);
  interp_mat(all, 0) = Mat<>::Ones(basis.row_size) - basis.nodes();
  interp_mat(all, 1) = basis.nodes();
  for (Int i_iter = 0; i_iter < n_iter; ++i_iter) {
    if (world_rank() == 0) printers::info("    Iteration ", i_iter, "\n");
    compute_gradient(_preti_masks[0]->kernel_mesh, opts, state_bc, flux_bc,
                     Storage_params::qpoint_wall_dist_offset(params.n_var),
                     Storage_params::residual_cache_offset(params.n_var, params.row_size) + 1);
    for (int j_iter = 0; j_iter < n_inner; ++j_iter) {
      for (int i_cheby = 0; i_cheby < n_cheby; ++i_cheby) {
        opts.dt = math::chebyshev_step(n_cheby, i_cheby, cheby_safety);
        compute_eikonal(_preti_masks[0]->kernel_mesh, opts, safety, safety, state_bc, flux_bc, .1, 3., 0.);
        for (Element* elem : sharp_elems) {
          Mat<> vert_dist(params.n_vertices());
          for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
            vert_dist(i_vert) = elem->vertex_wall_distance(i_vert);
          }
          Array<double> qpoint_dist({params.n_qpoint()}, elem->qpoint_wall_dist());
          qpoint_dist.vector() = math::hypercube_matvec(interp_mat, vert_dist);
        }
        Int i = i_iter*n_inner*n_cheby + j_iter*n_cheby + i_cheby;
        _namespace->assign<double>("flow_time", i);
      }
    }
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      double norm_sq = Array<double>({params.n_qpoint()}, elems[i_elem].qpoint_wall_dist()).norm_squared();
      HEXED_ASSERT(std::isfinite(norm_sq), "Wall distance equations exploded.", assert::Numerical_exception)
    }
  }
  if (world_rank() == 0) printers::info("  done.\n");
  printers::log("end update_wall_dist\n");
}

void Solver::initialize(std::string(expr)) {
  auto state_vars = _state_var_names();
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
    Array<double>({params.n_var, nq}, elem.residual_cache()) = 0;
    if (_time_scheme != explicit_unsteady) {
      Array<double>({params.n_var, nq}, elem.stage(2 + elem.deformed())) = state;
    }
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      elem.resolution_drl()[i_dim] = elem.tree->anisotropic_refinement_level()[i_dim];
    }
  }
  init_art_visc();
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

void Solver::init_art_visc() {
  int nq = params.n_qpoint();
  auto& elements = acc_mesh->elements();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    auto& elem = elements[i_elem];
    for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
      for (int i_adv = 0; i_adv < params.n_offset*params.n_advection(params.row_size); ++i_adv) {
        elem.advection_state()[i_adv*nq + i_qpoint] = 1.;
      }
      for (int i_forcing = 0; i_forcing < params.n_forcing; ++i_forcing) {
        elem.art_visc_forcing()[i_forcing*nq + i_qpoint] = 0.;
      }
      elem.bulk_av_coef()[i_qpoint] = 0.;
    }
  }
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
  double diff_safety = _namespace->get<double>("av_diff_max_safety")*_namespace->get<double>("max_safety");
  double n_cheby = _namespace->get<double>("n_cheby_av");
  double cheby_safety = _namespace->get<double>("cheby_safety");
  Kernel_options opts {
    .stopwatch = stopwatch["artificial viscosity equations"]["diffusion"],
    .dt = 0.,
    .i_stage = 0,
  };
  max_dt_smooth_av(_kernel_mesh(), opts, diff_safety, diff_safety, true);
  // initialize residual to zero (will compute RMS over all real time steps)
  compute_write_face_smooth_av(_kernel_mesh());
  // perform pseudotime iteration
  for (int i_iter = 0; i_iter < _namespace->get<int>("av_diff_iters"); ++i_iter) {
    HEXED_ASSERT(_preti_masks.size(), "meshing mask list is empty");
    Kernel_mesh& km = _preti_masks[0]->kernel_mesh;
    for (int i_cheby = 0; i_cheby < n_cheby; ++i_cheby) {
      double s = math::chebyshev_step(n_cheby, i_cheby, cheby_safety);
      apply_avc_diff_bcs();
      opts.dt = s;
      compute_smooth_av(km, opts, [this](){apply_avc_diff_flux_bcs();}, diff_time, s,
                        _shock_width_far_dist, _shock_width_growth, _shock_width_growth_far);
    }
  }
}

bool Solver::update_art_visc_smoothness() {
  Stopwatch_tree::Starter starter(stopwatch["artificial viscosity equations"]);
  use_art_visc = true;
  const int nq = params.n_qpoint();
  const int nd = params.n_dim;
  const int rs = params.row_size;
  auto& elements = acc_mesh->elements();

  // enforce CFL condition
  auto& sw_adv = stopwatch["artificial viscosity equations"]["advection"];
  sw_adv.start();
  compute_write_face(_kernel_mesh(), _get_ns_opts());
  double adv_safety = _namespace->get<double>("av_advect_max_safety")*_namespace->get<double>("max_safety");
  Kernel_options opts {
    .stopwatch = stopwatch["artificial viscosity equations"]["advection"],
    .dt = 1.,
    .i_stage = 0,
  };

  // begin estimation of high-order derivative in the style of the Cauchy-Kovalevskaya theorem
  // using a linear advection equation.

  _shock_width_growth = _namespace->get<double>("shock_width_growth");
  _shock_width_growth_far = _namespace->get<double>("shock_width_growth_far");
  _shock_width_far_dist = _namespace->get<double>("shock_width_far_dist")*_namespace->get<double>("reference_length");
  max_dt_advection(_kernel_mesh(), opts, adv_safety, 1., true);
  for (int i_offset : {0, 1}) {
    HEXED_ASSERT(_preti_masks.size(), "meshing mask list is empty");
    Kernel_mesh& km = _kernel_mesh();
    compute_write_face_advection(km, i_offset);
    // perform pseudotime iteration
    for (int iter = 0; iter < _namespace->get<int>("av_advect_iters"); ++iter) {
      // evaluate advection operator
      for (int i = 0; i < 2; ++i) {
        #if HEXED_OBSESSIVE_TIMING
        sw_adv["boundary conditions"].start();
        #endif
        auto bc_cons {acc_mesh->boundary_connections()};
        #if !HEXED_USE_MPI
        #pragma omp parallel for
        #endif
        for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
          int bc_sn = bc_cons[i_con].boundary_condition();
          acc_mesh->boundary_condition(bc_sn).apply_advection(bc_cons[i_con], i_offset);
        }
        #if HEXED_OBSESSIVE_TIMING
        sw_adv["boundary conditions"].pause();
        sw_adv["boundary conditions"].work_units_completed += acc_mesh->elements().size();
        #endif
        opts.i_stage = i;
        compute_advection(km, opts, _shock_width_far_dist, _shock_width_growth, _shock_width_growth_far, i_offset);
      }
      #if HEXED_OBSESSIVE_TIMING
      sw_adv["cartesian"].work_units_completed += acc_mesh->categorized_elements(0).size();
      sw_adv["deformed" ].work_units_completed += acc_mesh->categorized_elements(1).size();
      #endif
    }
  }
  sw_adv.pause();
  sw_adv.work_units_completed += elements.size();
  // compute projection onto Legendre polynomial
  Mat<> weights = basis.node_weights();
  Mat<> orth = basis.orthogonal(av_rs - 1);
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    double* forcing = elements[i_elem].residual_cache();
    double* adv = elements[i_elem].advection_state();
    double* state = elements[i_elem].state();
    double* wall_dist = elements[i_elem].qpoint_wall_dist();
    for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) forcing[i_qpoint] = 0;
    bool sharp_face [6] {};
    for (int i_face = 0; i_face < 2*nd; ++i_face) {
      auto& face = elements[i_elem].face(i_face);
      if (face.neighbor_connection()) {
        auto& opposite = face.neighbor_connection()->opposite_face(face);
        if (opposite.boundary_connection()) {
          auto& bc = acc_mesh->boundary_condition(opposite.boundary_connection()->boundary_condition());
          sharp_face[i_face] = sharp_face[i_face] || !bc.smooth();
        }
      }
    }
    for (int i_offset : {0, 1}) {
      for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
        double proj = 0;
        for (int i_proj = 0; i_proj < rs; ++i_proj) {
          proj += adv[(i_proj + i_offset*rs)*nq + i_qpoint]*weights(i_proj)*orth(i_proj);
        }
        forcing[i_qpoint] += proj*proj;
      }
    }
    for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
      double l = shock_width(wall_dist[i_qpoint]);
      double speed_sq = 2*state[(nd + 1)*nq + i_qpoint]/state[nd*nq + i_qpoint];
      forcing[i_qpoint] = l*std::sqrt(forcing[i_qpoint]*std::abs(speed_sq))*state[nd*nq + i_qpoint];
      for (int i_face = 0; i_face < 2*nd; ++i_face) if (sharp_face[i_face]) {
        double node = basis.node(math::row_coordinate(nd, rs, i_face/2, i_qpoint));
        forcing[i_qpoint] *= i_face%2 ? 1 - node : node;
      }
    }
  } // Cauchy-Kovalevskaya-style derivative estimate complete!

  // begin root-smear-square operation
  double diff_ratio = _namespace->get<double>("av_diff_ratio");
  stopwatch["artificial viscosity equations"]["diffusion"].start();
  diffuse_art_visc(diff_ratio);
  stopwatch["artificial viscosity equations"]["diffusion"].pause();
  stopwatch["artificial viscosity equations"]["diffusion"].work_units_completed += elements.size();

  // clean up
  double mult = _namespace->get<double>("av_visc_mult");
  double us_max = _namespace->get<double>("av_unscaled_max")
                  *std::sqrt(2*_namespace->get<double>("freestream" + std::to_string(nd + 1))
                             *_namespace->get<double>("freestream" + std::to_string(nd)));
  double resid = 0;
  Mat<> qpoint_weights = math::pow_outer(basis.node_weights(), nd);
  int is_ok = true;
  #if !HEXED_USE_MPI
  #pragma omp parallel for reduction(+:resid) reduction(&:is_ok)
  #endif
  for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
    double* av = elements[i_elem].bulk_av_coef();
    double* forcing = elements[i_elem].art_visc_forcing();
    double* wall_dist = elements[i_elem].qpoint_wall_dist();
    double volume = math::pow(elements[i_elem].nominal_size(), nd);
    for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
      double l = shock_width(wall_dist[i_qpoint]);
      double f = mult*forcing[i_qpoint];
      double new_av = std::abs(l*us_max*f/(l*us_max + f));
      resid += math::pow(av[i_qpoint] - new_av, 2)*qpoint_weights(i_qpoint)*volume;
      av[i_qpoint] = new_av < 1e3*us_max ? new_av : l*us_max;
      is_ok = is_ok && new_av < 1e3*us_max;
    }
  }
  _namespace->assign("art_visc_residual", std::sqrt(resid));
  // update the face state
  compute_write_face(_kernel_mesh(), _get_ns_opts());
  #if HEXED_USE_MPI
  int ok_buf = is_ok;
  MPI_Allreduce(&ok_buf, &is_ok, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
  double resid_buf = resid;
  MPI_Allreduce(&resid_buf, &resid, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  #endif
  return is_ok;
}

void Solver::update_adjoint() {
  int nv = params.n_var;
  int nd = params.n_dim;
  double max_safety = _namespace->get<double>("max_safety_adjoint");
  auto& elems = acc_mesh->elements();
  // propagate adjoint values to faces
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& elem = elems[i_elem];
    Array<double> adj = elem.adjoint();
    for (int i_face = 0; i_face < 2*nd; ++i_face) {
      elem.face(i_face).adjoint() = adj;
    }
  }
  Empty_sequence<int> empty_seq;
  auto& km = _kernel_mesh();
  using euler_t = Navier_stokes<false, laminar>;
  using k_omega_t = Navier_stokes<false, k_omega>;
  #define COMPUTE_TRANSFER(direction) \
    if (km.is_distributed) { \
      if (turb == k_omega) { \
        (*kernel_factory<Spatial<k_omega_t::Pde, false>::Transfer_face_data>( \
           km.n_dim, km.row_size, direction, 0, 0, 1, km.n_var, km.remote_face_data, km.requests) \
        )(empty_seq); \
      } else { \
        (*kernel_factory<Spatial<euler_t::Pde, false>::Transfer_face_data>( \
          km.n_dim, km.row_size, direction, 0, 0, 1, km.n_var, km.remote_face_data, km.requests) \
        )(empty_seq); \
      } \
    }
  COMPUTE_TRANSFER(0);
  // prolong refined face adjoints
  auto face_refs = acc_mesh->face_refinements();
  for (auto& vec : face_refs) {
    for (auto& ref : vec) {
      Array<double> adj = ref.coarse().adjoint();
      for (int i_fine = 0; i_fine < 2; ++i_fine) {
        ref.fine()[i_fine]->adjoint() = adj;
      }
    }
  }
  // set boundary conditions
  auto bc_cons = acc_mesh->boundary_connections();
  for (Int i_con = 0; i_con < (Int)bc_cons.size(); ++i_con) {
    int bc_sn = bc_cons[i_con].boundary_condition();
    acc_mesh->boundary_condition(bc_sn).apply_adjoint(bc_cons[i_con]);
  }
  // swap neighbor faces
  Array<double> temp({nv});
  for (bool is_def : {0, 1}) {
    for (Neighbor_connection& con : acc_mesh->neighbor_connections(is_def)) {
      temp = con.face(1).adjoint();
      con.face(1).adjoint() = con.face(0).adjoint();
      con.face(0).adjoint() = temp;
    }
  }
  // restrict refined face adjoints
  for (auto& vec : face_refs) {
    for (int i_ref = vec.size() - 1; i_ref >= 0; --i_ref) {
      Array<double> adj = vec[i_ref].coarse().adjoint();
      adj = 0;
      for (int i_fine = 0; i_fine < 2; ++i_fine) {
        adj += .5*vec[i_ref].fine()[i_fine]->adjoint();
      }
    }
  }
  COMPUTE_TRANSFER(1);
  #undef COMPUTE_TRANSFER
  // compute element updates
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& elem = elems[i_elem];
    Array<double> adj = elem.adjoint();
    if (elem.is_target) {
      adj = 0;
      adj[nd + 1] = 1.;
    } else {
      Array<double> face_avg = Array<double>::make_uniform({nv}, 0.);
      for (int i_face = 0; i_face < 2*nd; ++i_face) {
        face_avg += elem.face(i_face).adjoint()/(2.*nd);
      }
      adj += max_safety*(face_avg - adj);
    }
  }
}

double Solver::shock_width(double wall_distance) const {
  double l = wall_distance*_shock_width_growth;
  double max_width = _shock_width_growth_far*(_shock_width_far_dist + wall_distance);
  return l*max_width/(l + max_width);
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

void Solver::set_art_visc_row_size(int row_size) {
  HEXED_ASSERT(row_size >= 2, "`row_size` must be >= 2");
  HEXED_ASSERT(row_size <= basis.row_size, "`row_size` must be <= discretization row size");
  av_rs = row_size;
}

void Solver::set_fix_nonphysical(bool value) {
  fix_nonphys = value;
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
  auto ns_opts = _get_ns_opts();
  if (preti_level + 1 < (int)_preti_masks.size()) _update_recursive(preti_level + 1, safety);
  if (_preti_masks[preti_level]->repeat) {
    Kernel_mesh& km = _preti_masks[preti_level]->kernel_mesh;
    double safety_dt = max_dt(safety, safety, ns_opts, stopwatch["flow equations"]);
    double dt = std::min(safety_dt, _namespace->get<double>("max_time_step"));
    HEXED_ASSERT(!std::isnan(dt), "time step is NaN", assert::Numerical_exception);
    bool fixed = false;
    // compute inviscid update
    for (int i = 0; i < 2; ++i) {
      Kernel_options opts {
        .stopwatch = stopwatch["flow equations"],
        .dt = dt,
        .i_stage = i,
        .compute_residual = false,
        .mask = preti_level,
        .conv_substep = false,
      };
      apply_state_bcs();
      if (use_ldg() && !i) {
        compute_navier_stokes(km, opts, [this](){apply_flux_bcs();}, ns_opts);
      } else {
        compute_euler(km, opts, ns_opts);
      }
      // note that function call must come first to ensure it is evaluated despite short-circuiting
      stopwatch["flow equations"].pause();
      fixed = fix_nonphysical() || fixed;
      stopwatch["flow equations"].start();
      stopwatch.work_units_completed += km.elems.size();
      #if HEXED_OBSESSIVE_TIMING
      stopwatch["flow equations"]["cartesian"].work_units_completed += km.car_elems.size();
      stopwatch["flow equations"]["deformed" ].work_units_completed += km.def_elems.size();
      #endif
    }
    _namespace->assign<double>("time_step", dt);
    _namespace->assign<double>("flow_time", _namespace->get<double>("flow_time") + dt);
  }
}

void Solver::update() {
  // don't use a Starter because we have to pause stopwatch["flow equations"] below
  // which would compromise exception safety
  stopwatch.start();
  stopwatch["flow equations"].start();
  #if HEXED_OBSESSIVE_TIMING
  stopwatch["flow equations"]["setup"].start();
  #endif
  double safety = _namespace->get<double>("max_safety");
  double cheby_safety = _namespace->get<double>("cheby_safety");
  auto ns_opts = _get_ns_opts();
  std::vector<double> normalization(params.n_var);
  double mmtm = _namespace->get<double>("freestream_speed")*_namespace->get<double>("freestream_density");
  for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) normalization[i_dim] = 1e-2*mmtm;
  normalization[params.n_dim] = 1e-2*_namespace->get<double>("freestream_density");
  normalization[params.n_dim + 1] = 1e-2*_namespace->get<double>("freestream_energy");
  if (turb == k_omega) {
    normalization[params.n_dim + 2] = 1e-2*normalization[params.n_dim + 1];
    normalization[params.n_dim + 3] = 0.1*_namespace->get<double>("freestream_density");
  }
  int flow_iters = _namespace->get<int>("flow_iters");
  bool preti = _namespace->get<int>("preti");
  int n_cheby_flow = _namespace->get<int>("n_cheby_flow");
  double max_time_step = _namespace->get<double>("max_time_step");
  Implicit_options implicit_opts;
  if (is_implicit(_time_scheme)) {
    double unsteady_time_step = _namespace->get<double>("time_step");
    implicit_opts.is_implicit = true;
    implicit_opts.time_step = unsteady_time_step;
    if (_time_scheme == crank_nicolson) implicit_opts.time_step *= .5;
    if (_time_scheme == dirk2) implicit_opts.time_step *= dirk2_gamma;
  }
  double total_dt = 0;
  const int n_qpoint = params.n_qpoint();
  const int n_var = params.n_var;
  const int n_dof = n_var*n_qpoint;
  const int row_size = params.row_size;
  #if HEXED_OBSESSIVE_TIMING
  stopwatch["flow equations"]["setup"].pause();
  stopwatch["flow equations"].work_units_completed += acc_mesh->elements().size();
  #endif
  auto& elems = acc_mesh->elements();
  for (int i_flow = 0; i_flow < flow_iters; ++i_flow) {
    if (preti) {
      HEXED_ASSERT(!acc_mesh->is_distributed(),
                   "PRETI is not supported with MPI. "
                   "(`Kernel_mesh::remote_face_data` needs to be updated to only include the relevant faces.)",
                   assert::Not_implemented_error)
      _update_recursive(0, safety);
    } else {
      Kernel_mesh& km = _preti_masks[0]->kernel_mesh;
      if (_time_scheme == explicit_steady) {
        #if HEXED_OBSESSIVE_TIMING
        Stopwatch_tree::Starter starter(stopwatch["flow equations"]["difference limiting initial"]);
        stopwatch["flow equations"]["difference limiting initial"].work_units_completed += elems.size();
        #endif
        #if !HEXED_USE_MPI
        #pragma omp parallel for
        #endif
        for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
          double* data = elems[i_elem].state();
          int offset = Storage_params::residual_cache_offset(n_var, row_size)*n_qpoint
                       + (2 + elems[i_elem].deformed())*n_dof;
          std::memcpy(data + offset, data, n_dof*sizeof(double));
        }
      }
      // compute time step
      int n_cheby = i_flow ? 1 : n_cheby_flow;
      double max_cheby = math::chebyshev_step(n_cheby, n_cheby - 1, cheby_safety);
      // run chebyshev iterations
      for (int i_cheby = 0; i_cheby < n_cheby; ++i_cheby) {
        double cheby_step = math::chebyshev_step(n_cheby, i_cheby, cheby_safety);
        double safety_dt = max_dt(safety/max_cheby, safety, ns_opts, stopwatch["flow equations"]);
        double dt = std::min(safety_dt, max_time_step)*cheby_step;
        total_dt += dt;
        // compute inviscid update
        for (int i = 0; i < 2; ++i) {
          Kernel_options opts {
            .stopwatch = stopwatch["flow equations"],
            .dt = dt,
            .i_stage = i,
            .implicit_opts = implicit_opts,
          };
          apply_state_bcs();
          if (use_ldg() && !i) {
            compute_navier_stokes(km, opts, [this](){apply_flux_bcs();}, ns_opts);
          } else {
            compute_euler(km, opts, ns_opts);
          }
        }
      }
      if (_time_scheme == explicit_steady) {
        #if HEXED_OBSESSIVE_TIMING
        Stopwatch_tree::Starter starter(stopwatch["flow equations"]["difference limiting final"]);
        stopwatch["flow equations"]["difference limiting final"].work_units_completed += elems.size();
        #endif
        int changed = 0;
        #if !HEXED_USE_MPI
        #pragma omp parallel for reduction(||:changed)
        #endif
        for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
          double* data = elems[i_elem].state();
          int offset = Storage_params::residual_cache_offset(n_var, row_size)*n_qpoint
                       + (2 + elems[i_elem].deformed())*n_dof;
          double max_diff = 0;
          for (int i_var = 0; i_var < n_var; ++i_var) {
            double n = normalization[i_var];
            for (int i_qpoint = 0; i_qpoint < n_qpoint; ++i_qpoint) {
              double& state = data[i_var*n_qpoint + i_qpoint];
              double old = data[offset + i_var*n_qpoint + i_qpoint];
              max_diff = math::max(max_diff, std::abs(state - old)/n);
            }
          }
          if (!(max_diff < 1.)) {
            changed = true;
            if (std::isfinite(max_diff)) {
              double scale = 1./max_diff;
              for (int i_dof = 0; i_dof < n_var*n_qpoint; ++i_dof) {
                data[i_dof] = data[offset + i_dof] + scale*(data[i_dof] - data[offset + i_dof]);
              }
            } else {
              for (int i_dof = 0; i_dof < n_var*n_qpoint; ++i_dof) data[i_dof] = data[offset + i_dof];
            }
          }
        }
        #if HEXED_USE_MPI
        int send_buf = changed;
        MPI_Allreduce(&send_buf, &changed, 1,  MPI_INT, MPI_LOR, MPI_COMM_WORLD);
        #endif
        if (changed) compute_write_face(km, ns_opts);
      }
      stopwatch["flow equations"].pause();
      fix_nonphysical();
      stopwatch["flow equations"].start();
      stopwatch.work_units_completed += km.elems.size();
      stopwatch["flow equations"].work_units_completed += km.elems.size();
      #if HEXED_OBSESSIVE_TIMING
      stopwatch["flow equations"]["cartesian"].work_units_completed += km.car_elems.size();
      stopwatch["flow equations"]["deformed" ].work_units_completed += km.def_elems.size();
      #endif
    }
    _namespace->assign("total_iteration", _namespace->get<int>("total_iteration") + 1);
  }
  if (!is_implicit(_time_scheme)) {
    _namespace->assign("flow_time", _namespace->get<double>("flow_time") + total_dt);
    _namespace->assign("time_step", total_dt);
  }
  stopwatch["flow equations"].pause();
  stopwatch.pause();
}

void Solver::compute_residual(bool unsteady_implicit) {
  Stopwatch_tree::Starter starter(stopwatch["residual computation"]);
  Kernel_options opts {
    .stopwatch = stopwatch["residual computation"],
    .dt = 1.,
    .i_stage = 0,
    .compute_residual = true,
  };
  if (unsteady_implicit) {
    HEXED_ASSERT(is_implicit(_time_scheme), "Time scheme is incompatible with `unsteady_implicit = true`.")
    opts.implicit_opts.is_implicit = true;
    opts.implicit_opts.time_step = _namespace->get<double>("time_step");
    if (_time_scheme == crank_nicolson) opts.implicit_opts.time_step *= .5;
    if (_time_scheme == dirk2) opts.implicit_opts.time_step *= dirk2_gamma;
  }
  auto ns_opts = _get_ns_opts();
  max_dt(1., 1., ns_opts, stopwatch["residual computation"]);
  apply_state_bcs();
  if (use_ldg()) {
    compute_navier_stokes(_kernel_mesh(), opts, [this](){apply_flux_bcs();}, ns_opts);
  } else {
    compute_euler(_kernel_mesh(), opts, _get_ns_opts());
  }
  auto& elems = acc_mesh->elements();
  int nv = params.n_var;
  int nq = params.n_qpoint();
  Mat<> weights = math::pow_outer(basis.node_weights(), params.n_dim);
  Mat<dyn, dyn> residual_sq = Mat<dyn, dyn>::Zero(nv, 1);
  #if !HEXED_USE_MPI
  #pragma omp parallel for reduction(+:residual_sq)
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    double* res = elems[i_elem].residual_cache();
    double vol = elems[i_elem].nominal_volume();
    for (int i_var = 0; i_var < nv; ++i_var) {
      for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
        residual_sq(i_var) += weights(i_qpoint)*math::pow(res[i_var*nq + i_qpoint], 2)*vol;
      }
    }
  }
  #if HEXED_USE_MPI
  Mat<> send_buf = residual_sq;
  MPI_Reduce(send_buf.data(), residual_sq.data(), nv, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  #endif
  if (world_rank() == 0) {
    auto state_vars = _state_var_names();
    for (int i_var = 0; i_var < nv; ++i_var) {
      std::string name = "l2_residual_" + state_vars[i_var];
      if (unsteady_implicit) name = "unsteady_" + name;
      _namespace->assign(name, std::sqrt(residual_sq(i_var)));
    }
    _namespace->assign("l2_residual_momentum", std::sqrt(residual_sq(Eigen::seqN(0, params.n_dim), all).sum()));
  }
  stopwatch["residual computation"].work_units_completed += _kernel_mesh().elems.size();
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
  printers::info("PRETI sub-iterations (", (Int)_preti_masks.size(), " levels total):\n");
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
  Stopwatch_tree::Starter starter(stopwatch["uncertainty estimation"]);
  std::vector<int> vars;
  for (int i_var = 0; i_var < params.n_dim + 2; ++i_var) vars.push_back(i_var);
  int nv = vars.size();
  Array<double> state_min = Array<double>::make_uniform({nv}, huge);
  Array<double> state_max = Array<double>::make_uniform({nv}, -huge);
  auto& elems = acc_mesh->elements();
  stopwatch["uncertainty estimation"]["bounds"].start();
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
  #if HEXED_USE_MPI
  Array<double> send_buf = state_min.copy();
  MPI_Allreduce(send_buf.data(), state_min.data(), nv, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  send_buf = state_max;
  MPI_Allreduce(send_buf.data(), state_max.data(), nv, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  #endif
  stopwatch["uncertainty estimation"]["bounds"].pause();
  stopwatch["uncertainty estimation"]["smoothness"].start();
  Mat<dyn, dyn> orth = basis.orthogonal(params.row_size - 1).transpose()*basis.node_weights().asDiagonal();
  Mat<> weights = math::pow_outer(basis.node_weights(), params.n_dim - 1);
  Mat<dyn, dyn> diff_mat = basis.diff_mat();
  Mat<dyn, dyn> avg_diff = basis.node_weights().transpose()*basis.diff_mat();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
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
    // detect shocks
    Mat<> shock_direction(params.n_dim);
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      shock_direction(i_dim) = math::dimension_matvec(avg_diff, state(params.n_dim).vector(), i_dim).dot(weights);
    }
    shock_direction.normalize();
    Array<double> normal_mach({params.n_qpoint()});
    double* ref_level_normals = elem.reference_level_normals();
    for (int i_qpoint = 0; i_qpoint < params.n_qpoint(); ++i_qpoint) {
      Mat<> momentum = state(0, params.n_dim).column(i_qpoint).vector();
      double density = state(params.n_dim)[i_qpoint];
      double energy = state(params.n_dim + 1)[i_qpoint] - .5*momentum.squaredNorm()/density;
      const double heat_rat = 1.4;
      Mat<dyn, dyn> rln(params.n_dim, params.n_dim);
      if (elem.deformed()) {
        for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
          for (int j_dim = 0; j_dim < params.n_dim; ++j_dim) {
            rln(i_dim, j_dim) = ref_level_normals[(i_dim*params.n_dim + j_dim)*params.n_qpoint() + i_qpoint];
          }
        }
      } else {
        rln.setIdentity();
      }
      // determinant factor doesn't matter because of normalization
      Mat<> shock_dir = (rln.transpose()*shock_direction).normalized();
      normal_mach[i_qpoint] = momentum.dot(shock_dir)/std::sqrt(density*heat_rat*(heat_rat - 1)*energy);
    }
    Array<double> mach_grad = Array<double>::make_uniform({params.n_qpoint()}, 0.);
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      mach_grad.vector() += math::dimension_matvec(diff_mat, normal_mach.vector(), i_dim)*shock_direction(i_dim);
    }
    elem.has_shock = false;
    elem.has_no_shock = false;
    for (int i_qpoint = 0; i_qpoint < params.n_qpoint(); ++i_qpoint) {
      elem.has_shock = elem.has_shock || mach_grad[i_qpoint] < -2*std::abs(normal_mach[i_qpoint] - 1.);
      elem.has_no_shock = elem.has_no_shock && mach_grad[i_qpoint] > -std::abs(normal_mach[i_qpoint] - 1.);
    }
  }
  stopwatch["uncertainty estimation"]["smoothness"].pause();
  double total_sq_flux = 1;
  double total_area = 1;
  if (visc.is_viscous) {
    stopwatch["uncertainty estimation"].pause();
    Stopwatch_tree::Starter starter(stopwatch["residual computation"]);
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
        con.face(0).w_f = con.face(1).w_f = 0;
        if (!con.has_elements() || dir.i_dim[0] != dir.i_dim[1] || dir.rotate) continue;
        if (!con.face(0).element()->is_extruded() || !con.face(1).element()->is_extruded()) continue;
        if (dir.i_dim[0] != con.face(0).element()->wall_dimension()) continue;
        con.face(0).w_f = con.face(1).w_f = 1;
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
      .stopwatch = stopwatch["residual computation"],
      .dt = 1.,
      .i_stage = 0,
      .compute_residual = true,
    };
    apply_state_bcs();
    compute_navier_stokes(_kernel_mesh(), opts, bc_fun, _get_ns_opts());
    #if HEXED_USE_MPI
    double send_buf = total_sq_flux;
    MPI_Allreduce(&send_buf, &total_sq_flux, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    #endif
    double rms_flux = std::sqrt(total_sq_flux/total_area);
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      auto& elem = elems[i_elem];
      elem.flux_uncert = elem.flux_uncert/rms_flux;
    }
    stopwatch["residual computation"].work_units_completed += elems.size();
    stopwatch["uncertainty estimation"].start();
  }
  std::string crit_names [2] {"coarsen", "refine"};
  bool allow_ref = _namespace->get<int>("hexed_resolution_refinement_allowed");
  Interpreter inter = _interpreter();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    Element& elem = elems[i_elem];
    Array<int> drl = elem.resolution_drl();
    Array<int> arl = elem.tree->anisotropic_refinement_level();
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      auto sub = inter.make_sub();
      vis_variables::element(*sub.variables, elem);
      sub.variables->assign("i_dim", i_dim);
      for (int i_coarsen_refine = 0; i_coarsen_refine < 1 + allow_ref; ++i_coarsen_refine) {
        sub.exec(str_cat("return = ($resolution_", crit_names[i_coarsen_refine], "_if)"));
        if (sub.variables->get<int>("return")) {
          drl[i_dim] = math::extreme(i_coarsen_refine, drl[i_dim], arl[i_dim] + math::sign(i_coarsen_refine));
        }
      }
    }
  }
  stopwatch["uncertainty estimation"].work_units_completed += elems.size();
}

void Solver::update_bound_conds() {
  _namespace->assign("hexed_max_roughness", std::nan(""));
  _namespace->assign("hexed_surface_roughness", std::nan(""));
  double max_rough = _max_roughness();
  if (_namespace->get<int>("adaptive_roughness")) {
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
  } else {
    _namespace->assign("hexed_surface_roughness", _namespace->get<double>("surface_roughness"));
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
    max_dt(safeties[i_term]/max_cheby, safeties[!i_term], _get_ns_opts(), stopwatch["residual computation"]);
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

Solver::Is_physical_result Solver::is_physical() {
  Stopwatch_tree::Starter starter(stopwatch["fix nonphysical"]["check"]);
  auto& km = _preti_masks[_preti_level]->kernel_mesh;
  auto& elems = acc_mesh->elements();
  const int nd = params.n_dim;
  const int nq = params.n_qpoint();
  const int nfq = params.n_face_qpoint();
  Is_physical_result result;
  // note: comparisons below must ensure that NaNs are propagated into the result
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& elem = elems[i_elem];
    double* data = elem.state();
    double diss_extreme [2] {huge/2, -huge};
    double max_density = 0;
    for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
      result.min_mass = math::min(result.min_mass, data[nd*nq + i_qpoint]);
      result.min_energy = math::min(result.min_energy, data[(nd + 1)*nq + i_qpoint]);
      if (turb == k_omega) {
        double energy_ratio = std::abs(data[(nd + 2)*nq + i_qpoint])/data[(nd + 1)*nq + i_qpoint];
        result.max_energy_ratio = math::max(result.max_energy_ratio, energy_ratio);
        max_density = math::max(max_density, data[nd*nq + i_qpoint]);
        for (int minmax : {0, 1}) {
          diss_extreme[minmax] = math::extreme(minmax, diss_extreme[minmax], data[(nd + 3)*nq + i_qpoint]);
        }
      }
    }
    for (int i_face = 0; i_face < 2*nd; ++i_face) {
      double* data = elem.face(i_face, false);
      for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
        result.min_mass = math::min(result.min_mass, data[nd*nfq + i_qpoint]);
        result.min_energy = math::min(result.min_energy, data[(nd + 1)*nfq + i_qpoint]);
        if (turb == k_omega) {
          double energy_ratio = std::abs(data[(nd + 2)*nfq + i_qpoint])/data[(nd + 1)*nfq + i_qpoint];
          result.max_energy_ratio = math::max(result.max_energy_ratio, energy_ratio);
          max_density = math::max(max_density, data[nd*nfq + i_qpoint]);
          for (int minmax : {0, 1}) {
            diss_extreme[minmax] = math::extreme(minmax, diss_extreme[minmax], data[(nd + 3)*nfq + i_qpoint]);
          }
        }
      }
    }
    result.max_diss_diff = math::max(result.max_diss_diff, diss_extreme[1] - diss_extreme[0]);
  }
  for (auto& vec : km.face_refinements) {
    for (Kernel_face_refinement ref : vec) {
      for (int i_fine : {0, 1}) {
        double* data = ref.fine[i_fine][0];
        for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
          result.min_mass = math::min(result.min_mass, data[nd*nfq + i_qpoint]);
          result.min_energy = math::min(result.min_energy, data[(nd + 1)*nfq + i_qpoint]);
          if (turb == k_omega) {
            double energy_ratio = std::abs(data[(nd + 2)*nfq + i_qpoint])/data[(nd + 1)*nfq + i_qpoint];
            result.max_energy_ratio = math::max(result.max_energy_ratio, energy_ratio);
          }
        }
      }
    }
  }
  result.min_mass = math::replace_nan(result.min_mass, -huge);
  result.min_energy = math::replace_nan(result.min_energy, -huge);
  result.max_energy_ratio = math::replace_nan(result.max_energy_ratio, huge);
  result.max_diss_diff = math::replace_nan(result.max_diss_diff, huge);
  #if HEXED_USE_MPI
  double send_buf [4] {result.min_mass, result.min_energy, -result.max_energy_ratio, -result.max_diss_diff};
  double recv_buf [4] {};
  MPI_Allreduce(send_buf, recv_buf, 4, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  result = {recv_buf[0], recv_buf[1], -recv_buf[2], -recv_buf[3]};
  #endif
  stopwatch["fix nonphysical"]["check"].work_units_completed += elems.size();
  return result;
}

bool Solver::fix_nonphysical() {
  if (!fix_nonphys) return false;
  Stopwatch_tree::Starter starter(stopwatch["fix nonphysical"]);
  if (is_physical().is_physical()) return false;
  int total_iter = _namespace->get<int>("total_iteration");
  if (world_rank() == 0) {
    printers::warn.print(true, false, "Warning: ");
    printers::warn("Nonphysical flow state detected (solver iteration ", total_iter, "). Attempting to repair...\n");
  }
  bool need_write = false;
  std::string wd = _namespace->get<std::string>("working_dir");
  std::string vis_expr = _namespace->get<std::string>("vis_field_vars");
  if (_namespace->get<int>("vis_field")) {
    stopwatch["fix nonphysical"].pause();
    if (total_iter > _last_fix_write_iter + _namespace->get<int>("vis_freq")) {
      need_write = true;
      std::string file_name = str_cat(wd, "nonphysical_iter", total_iter, "before_after0");
      if (world_rank() == 0) printers::warn("    Saving state to `", file_name, ".*`...");
      write_state(file_name);
      acc_mesh->write(file_name);
      _last_fix_write_iter = total_iter;
      if (world_rank() == 0) printers::warn(" done\n");
    }
    stopwatch["fix nonphysical"].start();
  }
  if (world_rank() == 0) {
    std::string message = "    Iteration, min density, min energy";
    if (turb == k_omega) message += ", max TKE/energy, log max omega ratio";
    printers::warn(message, "\n");
  }
  compute_write_face(_kernel_mesh(), _get_ns_opts());
  int n_inner = 100;
  for (int iter = 0, n_iters = std::numeric_limits<int>::max(); iter < n_iters; iter += n_inner) {
    if (iter >= 100'000) {
      HEXED_THROW(str_cat("Failed to fix nonphysical state in ", iter, " iterations."), assert::Numerical_exception)
    }
    auto is_phys = is_physical();
    if (iter && is_phys.is_physical()) n_iters = std::min(n_iters, 2*iter);
    else n_iters = std::numeric_limits<int>::max(); // need this again in case the flow was physical before
    if (world_rank() == 0) {
      std::string message = str_cat(format_str("    %5i ", iter), " ", is_phys.min_mass, " ", is_phys.min_energy);
      if (turb == k_omega) message += str_cat(" ", is_phys.max_energy_ratio, " ", is_phys.max_diss_diff);
      printers::warn(message, "\n");
    }
    smear(n_inner);
  }
  if (need_write) {
    std::string file_name = str_cat(wd, "nonphysical_iter", total_iter, "before_after1");
    if (world_rank() == 0) printers::info("    Saving state to `", file_name, ".*`...");
    write_state(file_name);
    acc_mesh->write(file_name);
    if (world_rank() == 0) printers::info(" done\n");
  }
  _namespace->assign<int>("last_fix_nonphysical_iter", total_iter);
  if (world_rank() == 0) printers::warn("Successfully repaired nonphysical state.\n");
  return true;
}

void Solver::smear(int n_iter) {
  double max_safety = _namespace->get<double>("fix_nonphysical_max_safety");
  Kernel_options opts {
    .stopwatch = stopwatch["fix nonphysical"],
    .dt = 1.,
    .i_stage = 0,
  };
  compute_write_face_fix_nonphysical(_kernel_mesh());
  max_dt_fix_nonphysical(_kernel_mesh(), opts, max_safety, max_safety, true);
  for (int i_iter = 0; i_iter < n_iter; ++i_iter) {
    apply_state_smear_bcs();
    compute_fix_nonphysical(_kernel_mesh(), opts, [this](){apply_flux_smear_bcs();}, 0., 0.);
  }
  compute_write_face(_kernel_mesh(), _get_ns_opts());
  stopwatch["fix nonphysical"].work_units_completed += n_iter*acc_mesh->elements().size();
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
                 double time, const Basis& basis, std::function<bool(T&)> mask, bool parallel = false) {
    // count masked elements to compute n_block
    printers::log("start visualize ", name, "\n");
    Int n_masked = 0;
    for (Int i = 0; i < seq.size(); ++i) if (mask(seq[i])) ++n_masked;
    Int blocks_per_elem = wireframe ? _n_dim_topo*math::pow(2, _n_dim_topo - 1) : 1;
    Int n_block = n_masked*blocks_per_elem;
    auto visualizer = Visualizer::create(format, _n_dim, wireframe ? 1 : _n_dim_topo, name, _var_names,
                                         time, Visualizer::block, parallel, n_block, n_sample, 0, 0);
    printers::log(visualizer->file_description(), "\n");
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
            edges(i_dim)(i_edge) = _face_wf(seq[i], i_dim, i_edge);
            #pragma omp critical(hexed_visualize)
            visualizer->write_block(edges(i_dim)(i_edge)(0, _n_dim),
                                    edges(i_dim)(i_edge)(_n_dim, _n_dim + _n_var));
          }
        }
      } else {
        Array<double> interior {vis_dat.interior(n_sample)};
        #pragma omp critical(hexed_visualize)
        visualizer->write_block(interior(0, _n_dim), interior(_n_dim, _n_dim + _n_var));
      }
    }
    printers::log("end visualize ", name, "\n");
    // synchronize before destroying `visualizer`: with MPIO, H5Fclose is collective and will
    // deadlock if fast ranks (few elements) reach it while slow ranks are still in write_block
    #if HEXED_USE_MPI
    if (parallel) MPI_Barrier(MPI_COMM_WORLD);
    #endif
  }

  private:
  template <typename U>
  int _face_wf(U&, int i_dim, int i_edge) {return false;}
  Interpreter _inter;
  std::function<void(Namespace&, T&)> _assign;
  std::string _expr;
  Int _n_var;
  Int _n_dim;
  Int _n_dim_topo;
  std::vector<Int> _shape;
  std::vector<std::string> _var_names;
};

template<> int Visualizer::_face_wf<Element>(Element& elem, int i_dim, int i_edge) {
  return elem.face(2*i_dim + i_edge).w_f;
}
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
  compute_write_face(_kernel_mesh(), _get_ns_opts());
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
  if (!elems.size()) return; //! \todo fix the case where `elems.size() == 0` for MPI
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
  Mat<> reduced(var_names.size());
  #if HEXED_USE_MPI
  stopwatch["integrals"]["field"]["reduction"].start();
  MPI_Reduce(integral.data(), reduced.data(), var_names.size(), MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  stopwatch["integrals"]["field"]["reduction"].pause();
  ++stopwatch["integrals"]["field"]["reduction"].work_units_completed;
  #else
  reduced = integral;
  #endif
  if (world_rank() == 0) {
    for (int i_var = 0; i_var < (int)var_names.size(); ++i_var) {
      _namespace->assign("integral_field_" + var_names[i_var], reduced(i_var));
    }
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
  Tree::Container dummy_container(nd);
  Tree& dummy_tree = dummy_container.create(1);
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
  compute_write_face(_kernel_mesh(), _get_ns_opts());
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
  Mat<> reduced(var_names.size());
  #if HEXED_USE_MPI
  stopwatch["integrals"]["surface"]["reduction"].start();
  MPI_Reduce(integral.data(), reduced.data(), var_names.size(), MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  stopwatch["integrals"]["surface"]["reduction"].pause();
  ++stopwatch["integrals"]["surface"]["reduction"].work_units_completed;
  #else
  reduced = integral;
  #endif
  if (world_rank() == 0) {
    for (int i_var = 0; i_var < (int)var_names.size(); ++i_var) {
      _namespace->assign("integral_surface_" + var_names[i_var], reduced(i_var));
    }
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
  int nd = params.n_dim;
  Tree::Container dummy_container(nd);
  Tree& dummy_tree = dummy_container.create(1);
  Element dummy_elem(params, dummy_tree, true);
  next::Mesh_blocks dummy_blocks(nd, basis);
  dummy_elem.create_shape(dummy_blocks);
  Vis_evaluator<Element> evaluator(
    _interpreter(),
    [&](Namespace& space, Element& elem) {vis_variables::field(space, elem, basis);},
    expr, dummy_elem, params.n_dim
  );
  next::Sequence<Element&> elem_seq = {
    [&elems](Int index)->Element& {return elems[index];},
    [&elems]()->Int {return elems.size();},
  };
  evaluator.visualize(format, name, n_sample, wireframe, elem_seq,
                      _namespace->get<double>("flow_time"), basis, [](Element&){return true;},
                      acc_mesh->is_distributed());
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
  int nd = params.n_dim;
  Tree::Container dummy_container(nd);
  Tree& dummy_tree = dummy_container.create(1);
  Element dummy_elem(params, dummy_tree, true);
  next::Mesh_blocks dummy_blocks(nd, basis);
  dummy_elem.create_shape(dummy_blocks);
  Boundary_connection dummy_con(dummy_elem.face(0), bc_sn, params.n_dim);
  {
    Vis_evaluator<Boundary_connection> evaluator(
      _interpreter(),
      [&](Namespace& space, Boundary_connection& con){vis_variables::surface(space, con);},
      expr, dummy_con, params.n_dim - 1
    );
    evaluator.visualize(format, name, n_sample, wireframe, bc_cons,
                        _namespace->get<double>("flow_time"), basis,
                        [bc_sn](Boundary_connection& con){return con.boundary_condition() == bc_sn;},
                        acc_mesh->is_distributed());
  }
  ++stopwatch["visualization"].work_units_completed;
  stopwatch["visualization"][sw_name].work_units_completed += bc_cons.size();
}

void Solver::visualize_contour(std::string format, std::string name, std::string contour_expr,
                               std::string vis_expr, double const_tol, int n_sample, std::string edge_name) {
  Stopwatch_tree::Starter sw_starter(stopwatch["visualization"]["contour"]);
  int nd = params.n_dim;
  HEXED_ASSERT(nd > 1, "cannot visualize surfaces in 1D");
  auto& elems = acc_mesh->elements();
  Tree::Container dummy_container(nd);
  Tree& dummy_tree = dummy_container.create(1);
  Element dummy_elem(params, dummy_tree, true);
  next::Mesh_blocks dummy_blocks(nd, basis);
  dummy_elem.create_shape(dummy_blocks);
  vis_expr = vis_expr + ";hexed_contour = " + contour_expr + ";";
  Vis_evaluator<Element> evaluator(
    _interpreter(),
    [&](Namespace& space, Element& elem) {vis_variables::field(space, elem, basis);},
    vis_expr, dummy_elem, params.n_dim
  );
  auto var_names = evaluator.var_names();
  int i_contour = std::find(var_names.begin(), var_names.end(), "hexed_contour") - var_names.begin();
  // buffer all contour data first so we know the sizes before creating the Visualizer
  struct Contour_piece { Vis_data::Contour contour; Array<double> values; };
  std::vector<Contour_piece> pieces [2];
  Int total_verts [2] {};
  Int total_elems [2] {};
  Int n_global_pieces [2] {};
  auto add_contour = [&](Vis_data data, int i_var, int i)->bool {
    auto contour = data.compute_contour(i_var, 0., n_sample/2, 4, const_tol);
    if (contour.elem_vert_inds.size()) {
      Array<double> values = data.sample(contour.vert_ref_coords);
      total_verts[i] += contour.vert_ref_coords.shape()[1];
      total_elems[i] += contour.elem_vert_inds.shape()[0];
      pieces[i].push_back({std::move(contour), std::move(values)});
      ++n_global_pieces[i];
      return true;
    }
    return false;
  };
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    Array<double> qpoints {evaluator.evaluate(elems[i_elem])};
    Vis_data data(qpoints.copy(), basis);
    bool added = add_contour(data, params.n_dim + i_contour, 0);
    if (params.n_dim == 3 && added && edge_name.size()) {
      for (int i_dim = 0; i_dim < 3; ++i_dim) {
        for (int i_sign : {0, 1}) {
          Array<double> face_qpoints({4, params.row_size, params.row_size});
          for (int i_var = 0; i_var < 4; ++i_var) {
            Mat<dyn, dyn> bound_mat = basis.boundary()(i_sign, all);
            Array<double> interior = qpoints(i_var == 3 ? 3 + i_contour : i_var);
            face_qpoints(i_var).vector() = math::dimension_matvec(bound_mat, interior.vector(), i_dim);
          }
          Vis_data face_data(face_qpoints, basis);
          add_contour(face_data, 3, 1);
        }
      }
    }
  }
  #if HEXED_USE_MPI
  if (acc_mesh->is_distributed()) {
    Int send_buf [2] {n_global_pieces[0], n_global_pieces[1]};
    MPI_Allreduce(send_buf, n_global_pieces, 2, mpi_Int, MPI_SUM, MPI_COMM_WORLD);
  }
  #endif
  if (n_global_pieces[0]) {
    auto visualizer = Visualizer::create(format, params.n_dim, params.n_dim - 1, name, var_names,
                                         _namespace->get<double>("flow_time"), Visualizer::block,
                                         acc_mesh->is_distributed(), 0, 0, total_verts[0], total_elems[0]);
    for (auto& p : pieces[0]) {
      visualizer->write_unstruct(p.contour.elem_vert_inds, p.values(0, params.n_dim), p.values(params.n_dim, end));
    }
  }
  if (n_global_pieces[1]) {
    auto visualizer = Visualizer::create(format, 3, 1, edge_name, {},
                                         _namespace->get<double>("flow_time"), Visualizer::block,
                                         acc_mesh->is_distributed(), 0, 0, total_verts[1], total_elems[1]);
    for (auto& p : pieces[1]) {
      visualizer->write_unstruct(p.contour.elem_vert_inds, p.values(0, params.n_dim), Array<double>({}));
    }
  }
  ++stopwatch["visualization"].work_units_completed;
  stopwatch["visualization"]["contour"].work_units_completed += pieces[0].size();
}

void Solver::vis_lts_constraints(std::string format, std::string name, int n_sample) {
  auto& elems = acc_mesh->elements();
  int nq = params.n_qpoint();
  // write local time steps for convection and diffusion to the mass and energy of the reference state.
  // Reference state is used for storage because `Element::time_step_scale` only has space for one scalar
  for (int i_term = 0; i_term < 2; ++i_term) {
    double safeties [] {1., huge};
    max_dt(safeties[i_term], safeties[!i_term], _get_ns_opts(), stopwatch["residual computation"]);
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

}
