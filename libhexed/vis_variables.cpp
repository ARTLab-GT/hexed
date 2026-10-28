#include <hexed/vis_variables.hpp>
#include <hexed/Tree.hpp>
#include <Gauss_legendre.hpp>

namespace hexed::vis_variables {

void element(Namespace& space, Element& elem) {
  space.assign("is_extruded", int(elem.is_extruded()));
  space.assign("ref_level", elem.refinement_level());
  space.assign("mask", elem.mask());
  space.assign("tree_index", int(elem.tree->element_index()));
  space.assign("nominal_size", elem.nominal_size());
  space.assign("farthest_vert", elem.wall_distance());
  space.assign("wall_dimension", elem.wall_dimension());
  space.assign("has_wall", int(elem.has_wall()));
  space.assign("uncertainty", elem.uncertainty);
  space.assign("snapping_problem", int(elem.active_shape().snapping_problem));
  space.assign("is_deformed", int(elem.deformed()));
  space.assign("rms_residual", elem.residual);
  space.assign("tree_status", elem.tree->get_status());
  space.assign("has_surface", int(elem.has_surface));
  space.assign("is_target_element", int(elem.is_target));
  auto params = elem.storage_params();
  Mat<3> center;
  center.setZero();
  for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
    center += elem.shape().vertex(i_vert).point({});
  }
  center /= params.n_vertices();
  Gauss_legendre basis(params.row_size);
  Array<double> mean_shape = elem.mean_shape(basis);
  Array<double> bbox({2, 3});
  bbox(0) = huge;
  bbox(1) = -huge;
  double sum_wd = 0;
  double min_wd = huge;
  for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
    Mat<3> pos = elem.shape().vertex(i_vert).point({});
    for (int minmax : {0, 1}) {
      for (int i_dim = 0; i_dim < 3; ++i_dim) {
        bbox(minmax)[i_dim] = math::extreme(minmax, bbox(minmax)[i_dim], pos(i_dim));
      }
    }
    double wall_dist = elem.shape().vertex(i_vert).wall_distance;
    sum_wd += wall_dist;
    min_wd = std::min(min_wd, wall_dist);
  }
  space.assign("average_wd", sum_wd/params.n_vertices());
  space.assign("nearest_vert", min_wd);
  for (int i_dim = 0; i_dim < 3; ++i_dim) {
    space.assign(str_cat("center", i_dim), center(i_dim));
    for (int minmax : {0, 1}) {
      space.assign(str_cat("bounding_box", i_dim, minmax), bbox(minmax)[i_dim]);
    }
    space.assign(str_cat("aniso_ref_level", i_dim),
                 i_dim < params.n_dim ? elem.tree.value().anisotropic_refinement_level()[i_dim] : 0);
    space.assign(str_cat("nominal_shape", i_dim), i_dim < params.n_dim ? elem.nominal_shape(i_dim) : 0.);
    space.assign(str_cat("spectral_uncertainty", i_dim), i_dim < params.n_dim ? elem.spectral_uncert()[i_dim] : 0);
    space.assign("flux_uncertainty", elem.flux_uncert);
    space.assign<int>(str_cat("sharp", i_dim), elem.is_sharp(i_dim));
    space.assign(str_cat("mean_shape", i_dim), i_dim < params.n_dim ? mean_shape[i_dim] : 0.);
    space.assign(str_cat("resolution_drl", i_dim), i_dim < params.n_dim ? elem.resolution_drl()[i_dim] : 0);
  }
  space.assign("max_bulk_art_visc", Array<double>({params.n_qpoint()}, elem.bulk_av_coef()).extreme(1));
  space.assign<int>("has_shock", elem.has_shock);
  space.assign<int>("time_step_ratio_diffusion", elem.ts_ratio_diffusion);
  space.assign<int>("time_step_ratio_decay", elem.ts_ratio_decay);
  int has_sharp_boundary = 0;
  for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) {
    Face& face = elem.face(i_face);
    Neighbor_connection* neighb = face.neighbor_connection();
    if (neighb) {
      Boundary_connection* bound_con = neighb->opposite_face(face).boundary_connection();
      if (bound_con) {
        int bc = bound_con->boundary_condition();
        if (bc < 2*params.n_dim) {
          int is_smooth = space.get<int>(str_cat("extremal_bc_is_smooth", bc/2, bc%2));
          has_sharp_boundary = has_sharp_boundary || !is_smooth;
        }
      }
    }
  }
  space.assign("has_sharp_extremal_bc", has_sharp_boundary);
}

void position(Namespace& space, Element& elem, const Basis& basis) {
  Array<double> pos {elem.position(basis)};
  for (int i_dim = 0; i_dim < pos.shape()[0]; ++i_dim) {
    space.assign(str_cat("pos", i_dim), pos(i_dim).copy());
  }
  for (int i_dim = pos.shape()[0]; i_dim < 3; ++i_dim) {
    space.assign(str_cat("pos", i_dim), 0.);
  }
  double* jac = elem.jacobian_determinant();
  int nq = elem.storage_params().n_qpoint();
  if (jac) {
    space.assign("jacobian_det", Array<double>({nq}, jac));
  } else {
    space.assign("jacobian_det", 1);
  }
  space.assign("wall_distance", Array<double>({nq}, elem.qpoint_wall_dist()));
}

void state(Namespace& space, Element& elem) {
  auto params = elem.storage_params();
  int nq = params.n_qpoint();
  auto assign_state = [&](std::string name, int i_var) {
    space.assign(name, Array<double>({nq}, elem.state() + i_var*nq).copy());
    space.assign("residual_" + name, Array<double>({nq}, elem.residual_cache() + i_var*nq).copy());
  };
  for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) assign_state("momentum" + std::to_string(i_dim), i_dim);
  for (int i_dim = params.n_dim; i_dim < 3; ++i_dim) {
    space.assign("momentum" + std::to_string(i_dim), 0.);
    space.assign("residual_momentum" + std::to_string(i_dim), 0.);
  }
  assign_state("density", params.n_dim);
  assign_state("energy", params.n_dim + 1);
  if (params.n_var == params.n_dim + 4) {
    assign_state("turbulent_kinetic_energy", params.n_dim + 2);
    assign_state("turbulent_dissipation_bassi", params.n_dim + 3);
  }
  space.assign("bulk_art_visc", Array<double>({nq}, elem.bulk_av_coef()));
  space.assign("tss", Array<double>({nq}, elem.time_step_scale()));
  for (int i_var = 0; i_var < config::debug_variables; ++i_var) {
    Array<double> data({nq}, elem.debug_variables() + i_var*params.n_qpoint());
    space.assign("debug_var" + std::to_string(i_var), data());
  }
  int n_adv = params.n_advection(params.row_size);
  Array<double> advection({n_adv, nq}, elem.advection_state());
  for (int i_offset = 0; i_offset < params.n_offset; ++i_offset) {
    for (int i_adv = 0; i_adv < n_adv; ++i_adv) {
      space.assign(str_cat("av_advection", i_offset, i_adv), advection(i_adv).copy());
    }
    for (int i_adv = n_adv; i_adv < params.n_advection(config::max_row_size); ++i_adv) {
      space.assign(str_cat("av_advection", i_offset, i_adv), 0.);
    }
  }
  Array<double> forcing({params.n_forcing, nq}, elem.art_visc_forcing());
  for (int i_force = 0; i_force < params.n_forcing; ++i_force) {
    space.assign("av_forcing" + to_string(i_force), forcing(i_force).copy());
  }
  Array<double> adj = elem.adjoint();
  for (int i_var = 0; i_var < params.n_var; ++i_var) space.assign(str_cat("adjoint", i_var), adj[i_var]);
}

void field(Namespace& space, Element& elem, const Basis& b) {
  element(space, elem);
  position(space, elem, b);
  state(space, elem);
}

void surface(Namespace& space, Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  int nfq = params.n_qpoint()/params.row_size;
  // fetch surface data
  int nrml_sign = 1 - 2*con.inside().sign();
  // copying prevents these things from being inadvertently modified
  Array<double> nrml = con.normal().copy();
  Array<double> pos = con.position().copy();
  Array<double> state = con.inside().flow_state()(0).copy();
  Array<double> flux = con.inside().flow_state()(1).copy();
  Array<double> ref_flux = con.flux_cache().copy();
  double area = con.inside().nominal_area();
  // compute normals and fluxes
  for (int i_fqpoint = 0; i_fqpoint < nfq; ++i_fqpoint) {
    double norm = 0;
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) norm += math::pow(nrml(i_dim)[i_fqpoint], 2);
    norm = std::sqrt(norm);
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) nrml(i_dim)[i_fqpoint] /= nrml_sign*norm;
    for (int i_var = 0; i_var < params.n_var; ++i_var) {
      flux(i_var)[i_fqpoint] = norm > 1e-6 ? -ref_flux(i_var)[i_fqpoint]*nrml_sign/norm/area : 0;
    }
  }
  // assign variables
  for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
    space.assign(str_cat("pos", i_dim), pos(i_dim).copy());
    space.assign(str_cat("normal", i_dim), nrml(i_dim).copy());
    space.assign(str_cat("visc_stress", i_dim), flux(i_dim).copy());
    space.assign(str_cat("momentum", i_dim), state(i_dim).copy());
  }
  for (int i_dim = params.n_dim; i_dim < 3; ++i_dim) {
    space.assign(str_cat("pos", i_dim), 0.);
    space.assign(str_cat("normal", i_dim), 0.);
    space.assign(str_cat("visc_stress", i_dim), 0.);
    space.assign(str_cat("momentum", i_dim), 0.);
  }
  space.assign("density", state(params.n_dim).copy());
  space.assign("energy", state(params.n_dim + 1).copy());
  space.assign("mass_flux", flux(params.n_dim).copy());
  space.assign("heat_flux", flux(params.n_dim + 1).copy());
  if (params.n_var >= params.n_dim + 4) {
    space.assign("turbulent_kinetic_energy", state(params.n_dim + 2).copy());
    space.assign("turbulent_dissipation_bassi", state(params.n_dim + 3).copy());
    space.assign("roughness_height", con.prescribed_data()(params.n_dim).copy());
  } else {
    space.assign("roughness_height", 0.);
  }
  Element* elem = con.inside().element();
  HEXED_ASSERT(elem, "Boundary face has no element.")
  element(space, *elem);
  space.assign("wall_spacing", space.get<double>("farthest_vert"));
}

}
