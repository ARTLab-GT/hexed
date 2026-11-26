#include <hexed/Element.hpp>
#include <hexed/math.hpp>
#include <hexed/Face.hpp>
#include <hexed/Tree.hpp>
#include <hexed/Printer.hpp>

namespace hexed {

Element::Element(Storage_params params_arg, Tree& t, bool is_def)
: params(params_arg)
, n_dim(params.n_dim)
, n_dof(params.n_dof())
, n_vert(params.n_vertices())
, _interior_size{params.n_dof_numeric() + (config::debug_variables + is_def*(n_dim*n_dim + 1))*params.n_qpoint()
                 + n_dim}
, _face_size{(is_def*params.n_dim +
             std::max(2*params.n_var, params.n_dim + params.n_advection(params.row_size)))*params.n_face_qpoint()
             + params.n_var}
, _adjoint_size{params.n_var}
, data{Eigen::VectorXd::Zero(_interior_size + 2*n_dim*_face_size + _adjoint_size)}
, _vertex_data({3, params.n_vertices()})
, _mask{0}
, _is_def{is_def}
, _refinement_data{Array<int>::make_uniform({params.n_dim}, 0)}
, tree(this)
, residual{0.}
, flux_uncert{0.}
, has_shock{false}
, has_no_shock{false}
, is_target{false}
, has_surface{false}
{
  tree.pair(t.elem);
  for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
    for (int sign = 0; sign < 2; ++sign) {
      _faces.emplace_back(params, i_dim, sign, is_def, data.data() + _interior_size + (2*i_dim + sign)*_face_size);
      _faces.back().associate(*this);
    }
  }
  face_record.fill(0);
  // initialize local time step scaling to 1.
  for (int i_qpoint = 0; i_qpoint < params.n_qpoint(); ++i_qpoint) time_step_scale()[i_qpoint] = 1.;
  _vertex_data(0) = 0;
  for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) _vertex_data(0) += 1./nominal_shape(i_dim);
  _vertex_data(0) = 1./_vertex_data(0);
  _is_extruded = tree->is_graft();
}

bool Element::is_extruded() {
  return _is_extruded;
}

Storage_params Element::storage_params() const {return params;}

Array<double> Element::position(const Basis& basis) const {
  HEXED_ASSERT(_shape, "Shape does not exist. Call `create_shape` first.");
  Array<double> pos({3, (Int)params.n_qpoint()});
  for (int i_qpoint = 0; i_qpoint < params.n_qpoint(); ++i_qpoint) {
    std::vector<double> coords(params.n_dim);
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      coords[i_dim] = basis.node(math::row_coordinate(params.n_dim, params.row_size, i_dim, i_qpoint));
    }
    pos.column(i_qpoint).vector() = _shape->interpolate(coords);
  }
  return pos;
}

Array<double> Element::mean_shape(const Basis& basis) const {
  Array<double> shape({params.n_dim});
  shape = 0;
  Mat<> node_weights = basis.node_weights();
  for (int i_qpoint = 0; i_qpoint < params.n_qpoint(); ++i_qpoint) {
    double w = 1.;
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      w *= node_weights(math::row_coordinate(params.n_dim, params.row_size, i_dim, i_qpoint));
    }
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      Mat<> col(params.n_dim);
      for (int j_dim = 0; j_dim < params.n_dim; ++j_dim) col(j_dim) = jacobian(j_dim, i_dim, i_qpoint);
      shape[i_dim] += w*col.norm();
    }
  }
  for (int i_dim = 0; i_dim < n_dim; ++i_dim) shape[i_dim] *= nominal_shape(i_dim);
  return shape;
}

Array<double> Element::face_position(const Basis& basis) const {
  HEXED_ASSERT(_shape, "Shape does not exist. Call `create_shape` first.");
  Array<double> shape_pos = _shape->points();
  int nd = params.n_dim;
  std::vector<Int> shape {nd, 2, nd};
  for (int i_dim = 0; i_dim < nd - 1; ++i_dim) shape.push_back(params.row_size);
  Array<double> face_pos(shape);
  Mat<dyn, dyn> boundary = _shape->basis().boundary();
  Mat<dyn, dyn> interp = _shape->basis().interpolate(basis.nodes());
  for (int i_dim = 0; i_dim < nd; ++i_dim) {
    for (int sign = 0; sign < 2; ++sign) {
      for (int j_dim = 0; j_dim < nd; ++j_dim) {
        face_pos(i_dim)(sign)(j_dim).vector() = math::hypercube_matvec(
          interp,
          math::dimension_matvec(boundary(sign, all), shape_pos(j_dim).vector(), i_dim)
        );
      }
    }
  }
  return face_pos;
}

void Element::set_jacobian(const Basis& basis) {
  if (!_is_def) return;
  const int n_qpoint = params.n_qpoint();
  // compute jacobian
  next::Element_shape& act_shape = active_shape();
  Array<double> jac({n_dim, n_dim, n_qpoint});
  auto diff_mat = act_shape.basis().diff_mat();
  Array<double> shape_pos = act_shape.points();
  for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
    for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
      auto jac_entry = jac(i_dim)(j_dim).vector();
      jac_entry = math::dimension_matvec(diff_mat, shape_pos(i_dim).vector(), j_dim)/act_shape.nominal_shape()(j_dim);
      for (int k_dim = 0; k_dim < n_dim; ++k_dim) {
        Mat<> sample = basis.nodes();
        next::Element_shape& s = shape();
        if (s.glued()) {
          auto coords = s.glued_corners();
          sample = Mat<>::Constant(params.row_size, coords[0][k_dim]) + (coords[1][k_dim] - coords[0][k_dim])*sample;
        }
        jac_entry = math::dimension_matvec(act_shape.basis().interpolate(sample), jac_entry, k_dim);
      }
    }
  }
  // compute interior normals
  for (int i_qpoint = 0; i_qpoint < n_qpoint; ++i_qpoint) {
    Eigen::MatrixXd qpoint_jac(n_dim, n_dim);
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
      for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
        qpoint_jac(i_dim, j_dim) = jac(i_dim)(j_dim)[i_qpoint];
      }
    }
    reference_level_normals()[n_dim*n_dim*n_qpoint + i_qpoint] = qpoint_jac.determinant();
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
      Eigen::MatrixXd copy = qpoint_jac;
      for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
        copy(Eigen::all, i_dim).setUnit(j_dim);
        reference_level_normals()[(i_dim*n_dim + j_dim)*n_qpoint + i_qpoint] = copy.determinant();
      }
    }
  }
  // write surface normals to faces
  int nfq = n_qpoint/params.row_size;
  for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
    for (int sign = 0; sign < 2; ++sign) {
      Eigen::MatrixXd bound_mat = basis.boundary()(sign, Eigen::all);
      Eigen::MatrixXd face_jac(nfq, n_dim*n_dim);
      for (int i_jac = 0; i_jac < n_dim*n_dim; ++i_jac) {
        face_jac(Eigen::all, i_jac)
          = math::dimension_matvec(bound_mat, jac(i_jac/n_dim)(i_jac%n_dim).vector(), i_dim);
      }
      for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
        Eigen::MatrixXd qpoint_jac(n_dim, n_dim);
        for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
          for (int k_dim = 0; k_dim < n_dim; ++k_dim) {
            qpoint_jac(j_dim, k_dim) = face_jac(i_qpoint, j_dim*n_dim + k_dim);
          }
        }
        auto& f = face(2*i_dim + sign);
        for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
          qpoint_jac(all, i_dim).setUnit(j_dim);
          HEXED_ASSERT(face(2*i_dim + sign).normal().shape()[0] == n_dim, "normal has wrong size")
          f.normal()(j_dim)[i_qpoint] = qpoint_jac.determinant();
          HEXED_ASSERT(std::isfinite(face(2*i_dim + sign).normal()(j_dim)[i_qpoint]), "non-finite normal")
        }
        // for faces that might have hanging nodes, write the actual jacobian so that it can be interpolated exactly
        if (f.face_ref_fine() || f.remote_face_connected()) {
          if (n_dim >= 2) f.flow_state()(0)(0, n_dim).column(i_qpoint).vector() = qpoint_jac(all, (i_dim + 1)%n_dim);
          if (n_dim == 3) f.flow_state()(1)(0, n_dim).column(i_qpoint).vector() = qpoint_jac(all, (i_dim + 2)%n_dim);
        }
      }
    }
  }
  // set local TSS
  auto bound_mat = basis.boundary();
  Eigen::MatrixXd vertex_nrml (params.n_vertices(), n_dim*n_dim);
  for (int i_jac = 0; i_jac < n_dim*n_dim; ++i_jac) {
    // extrapolate one entry of the Jacobian to the vertex
    Eigen::Map<Mat<>> rln(reference_level_normals() + i_jac*params.n_qpoint(), n_qpoint);
    vertex_nrml.col(i_jac) = math::hypercube_matvec(bound_mat, rln);
  }
  Eigen::Map<Mat<>> jac_det(jacobian_determinant(), n_qpoint);
  Eigen::VectorXd vertex_det = math::hypercube_matvec(bound_mat, jac_det);
  for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
    double norm_sum = 0.;
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
      double norm_sq = 0.;
      for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
        double coef = vertex_nrml(i_vert, i_dim*n_dim + j_dim);
        norm_sq += coef*coef;
      }
      norm_sum += std::sqrt(norm_sq)/nominal_shape(i_dim);
    }
    // for deformed elements this is a essentially a measure of the amount of stretching in each dimension
    vertex_time_step_scale(i_vert) = vertex_det(i_vert)/norm_sum;
  }
}

double Element::nominal_size() const {return tree.value().nominal_size();}
double Element::nominal_shape(int i_dim) const {return tree.value().nominal_shape()[i_dim];}
double Element::nominal_volume() const {return tree.value().nominal_shape().prod();}
int Element::refinement_level() {return tree.value().refinement_level();}
Array<int> Element::resolution_drl() {return _refinement_data();}
Array<Int> Element::nominal_position() {return tree.value().coordinates();}

double Element::wall_distance(bool farthest) const {
  if (_fake_shape.use_count() == 0) return std::nan("");
  int nv = params.n_vertices();
  Mat<> vert_wall_dist(nv);
  for (int i_vert = 0; i_vert < nv; ++i_vert) vert_wall_dist(i_vert) = _fake_shape->vertex(i_vert).wall_distance;
  double dist = -math::sign(farthest)*huge;
  for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
    Mat<> coords(params.n_dim);
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      coords(i_dim) = shape().glued_corners()[math::row_coordinate(params.n_dim, 2, i_dim, i_vert)][i_dim];
    }
    dist = math::extreme(farthest, dist, math::interp(vert_wall_dist, coords));
  }
  return dist;
}

double Element::vertex_wall_distance(int i_vert) const {
  if (_fake_shape.use_count() == 0) return std::nan("");
  int nv = params.n_vertices();
  Mat<> vert_wall_dist(nv);
  for (int j_vert = 0; j_vert < nv; ++j_vert) vert_wall_dist(j_vert) = _fake_shape->vertex(j_vert).wall_distance;
  Mat<> coords(params.n_dim);
  for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
    coords(i_dim) = shape().glued_corners()[math::row_coordinate(params.n_dim, 2, i_dim, i_vert)][i_dim];
  }
  return math::interp(vert_wall_dist, coords);
}

int Element::wall_dimension() {
  if (!is_extruded()) return -1;
  int i_bf = _get_i_bf();
  if (i_bf == next::Mesh_blocks::no_face) return -1;
  return i_bf/2;
}

int Element::_get_i_bf() {
  HEXED_ASSERT(_fake_shape.use_count(), "no fake shape")
  return _fake_shape->boundary_face();
}

int Element::boundary_face() {
  if (!_fake_shape.use_count()) return -1;
  int i_bf = _get_i_bf();
  if (i_bf >= 0) if (_shape->glued_to_face(i_bf)) return i_bf;
  return -1;
}

bool Element::has_wall() {return boundary_face() >= 0;}

bool Element::is_sharp(int i_dim) {
  if (i_dim >= params.n_dim) return false;
  if (!has_wall()) return false;
  if (i_dim == wall_dimension()) return false;
  HEXED_ASSERT(_fake_shape.use_count(), "no fake shape")
  if (_fake_shape->snapping_problem) {
    for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) {
      if (_shape->glued_to_face(i_face)) return true;
    }
  }
  for (int sign = 0; sign < 2; ++sign) {
    auto& f = face(2*i_dim + sign);
    if (f.neighbor_connection()) if (f.neighbor_connection()->opposite_face(f).boundary_connection()) return false;
  }
  int j_dim = i_dim - (i_dim > wall_dimension());
  auto f = _fake_shape->boundary_face_3d();
  if (f) {
    for (int sign = 0; sign < 2; ++sign) {
      if (_shape->glued_to_face(2*i_dim + sign) && f->edge(2*j_dim + sign).snapped_edge >= 0) return true;
    }
  }
  for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
    auto& v = _fake_shape->vertex(i_vert);
    bool sharp_corner = v.snapped_point >= 0 || v.snapped_endpoint >= 0;
    for (int k_dim = 0; k_dim < params.n_dim; ++k_dim) {
      int row_coord = math::row_coordinate(params.n_dim, 2, k_dim, i_vert);
      sharp_corner = sharp_corner && _shape->glued_to_face(2*k_dim + row_coord);
    }
    if (sharp_corner) return true;
  }
  return false;
}

double* Element::stage(int i_stage) {
  if (i_stage == 0) {
    return state();
  } else {
    return residual_cache() + i_stage*params.n_dof();
  }
}

Array<double> Element::flow_state() {
  return {{params.n_var, params.n_qpoint()}, stage(0)};
}

Array<double> Element::numeric_state() {
  return {{params.n_var_numeric(), params.n_qpoint()}, state()};
}

Array<double> Element::adjoint() {
  return {{params.n_var}, adjoint_data()};
}

double* Element::time_step_scale() {
  return data.data() + params.n_dof();
}

double* Element::bulk_av_coef() {
  return time_step_scale() + params.n_qpoint();
}

double* Element::qpoint_wall_dist() {
  return bulk_av_coef() + params.n_qpoint();
}

double* Element::art_visc_forcing() {
  return qpoint_wall_dist() + params.n_qpoint();
}

double* Element::advection_state() {
  return art_visc_forcing() + params.n_forcing*params.n_qpoint();
}

void Element::set_mask(int m) {
  _mask = m;
}

double Element::jacobian(int i_dim, int j_dim, int i_qpoint) const {
  if (_is_def) {
    Mat<dyn, dyn> inv(n_dim, n_dim);
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
      for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
        inv(i_dim, j_dim) = reference_level_normals()[(i_dim*n_dim + j_dim)*params.n_qpoint() + i_qpoint];
      }
    }
    return inv.inverse()(i_dim, j_dim)*jacobian_determinant(i_qpoint);
  } else {
    return (i_dim == j_dim) ? 1. : 0.;
  }
}

double Element::jacobian_determinant(int i_qpoint) const {
  if (_is_def) {
    return jacobian_determinant()[i_qpoint];
  } else {
    return 1.;
  }
}

double& Element::vertex_time_step_scale(int i_vertex) {
  return _vertex_data(0)[i_vertex];
}

double& Element::vertex_elwise_av(int i_vertex) {
  return _vertex_data(1)[i_vertex];
}

double& Element::vertex_fix_admis_coef(int i_vertex) {
  return _vertex_data(2)[i_vertex];
}

Array<double> Element::spectral_uncert() {
  int offset = params.n_dof_numeric()
               + (config::debug_variables + _is_def*(params.n_dim*params.n_dim + 1))*params.n_qpoint();
  return Array<double>({params.n_dim}, data.data() + offset);
}

bool Element::is_connected(int i_face) {return _faces[i_face].connected();}

void Element::create_shape(next::Mesh_blocks& blocks, int boundary_face) {
  HEXED_ASSERT(blocks.n_dim == params.n_dim, "Dimensionality of `this` and `blocks` does not match.");
  _fake_shape.reset();
  _shape = std::make_unique<next::Element_shape>(blocks.create_element(resize(tree.value().nominal_position(), 3),
                                                                       resize(tree.value().nominal_shape(), 3),
                                                                       boundary_face));
  _shape->deformed = deformed();
}

void Element::create_fake(next::Mesh_blocks& blocks) {
  HEXED_ASSERT(_shape, "Must have a shape before creating a fake shape.")
  _fake_shape.reset(_shape.release());
  _shape = std::make_unique<next::Element_shape>(blocks.create_element(resize(tree.value().nominal_position(), 3),
                                                                       resize(tree.value().nominal_shape(), 3)));
  _shape->glue(*_fake_shape, {std::vector<double>(params.n_dim, 0.), std::vector<double>(params.n_dim, 1.)});
  _shape->deformed = deformed();
}

bool Element::shared_fake() const {
  return _fake_shape.use_count() > 1;
}

void Element::remember_pos() {
  for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
    std::vector<double> coords(params.n_dim);
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
      coords[i_dim] = math::row_coordinate(params.n_dim, 2, i_dim, i_vert);
    }
    _shape->vertex(i_vert).set_pos(_shape->interpolate(coords));
    if (_fake_shape.use_count()) {
      Lock::Set set(_fake_shape->lock);
      _fake_shape->vertex(i_vert).set_pos(_fake_shape->interpolate(coords));
    }
  }
}

void Element::split_shape(Element& split_from, double at, int from_face) {
  HEXED_ASSERT(split_from._fake_shape.use_count(),
               "Can only create a split shape from an element that already has a fake shape.");
  HEXED_ASSERT(_shape, "Must `create_shape` before `split_shape`.");
  _fake_shape = split_from._fake_shape;
  auto corners = split_from.shape().glued_corners();
  auto split_corners = corners;
  double diff = corners[1 - from_face%2][from_face/2] - corners[from_face%2][from_face/2];
  corners[from_face%2][from_face/2] += at*diff;
  split_corners[1 - from_face%2][from_face/2] = corners[from_face%2][from_face/2];
  for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
    HEXED_ASSERT(corners[0][i_dim] < corners[1][i_dim], "Corner coordinates must be increasing.")
  }
  split_from.shape().set_glued_corners(corners);
  for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
    HEXED_ASSERT(split_corners[0][i_dim] < split_corners[1][i_dim], "Corner coordinates must be increasing.")
  }
  _shape->glue(*_fake_shape, split_corners);
  remember_pos();
  split_from.remember_pos();
}

void Element::glue_shape(std::shared_ptr<next::Element_shape> shape, std::array<std::vector<double>, 2> glue_corners) {
  HEXED_ASSERT(_shape, "Must `create_shape` before `glue_shape`.")
  _fake_shape = shape;
  _shape->glue(*shape, glue_corners);
  remember_pos();
}

void Element::glue_shape(Element& glue_to, std::array<std::vector<double>, 2> glue_corners) {
  HEXED_ASSERT(_shape, "Must `create_shape` before `glue_shape`.")
  HEXED_ASSERT(glue_to._fake_shape.use_count(), "Cannot glue to an element that does not have a fake shape.")
  _fake_shape = glue_to._fake_shape;
  auto corners = glue_to.shape().glued_corners();
  for (int i = 0; i < 2; ++i) {
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      double gc = glue_corners[i][i_dim];
      glue_corners[i][i_dim] = (1. - gc)*corners[0][i_dim] + gc*corners[1][i_dim];
      HEXED_ASSERT(-1e-12 < glue_corners[i][i_dim] && glue_corners[i][i_dim] < 1 + 1e-12, "Invalid `glue_corners`.")
    }
  }
  _shape->glue(glue_to.active_shape(), glue_corners);
  remember_pos();
}

void Element::destroy_shape() {
  _shape.reset();
  _fake_shape.reset();
}

void Element::destroy_fake() {
  _fake_shape.reset();
}

next::Element_shape& Element::shape() {
  HEXED_ASSERT(_shape, "Shape does not exist. Call `create_shape` first.")
  return *_shape;
}

const next::Element_shape& Element::shape() const {
  HEXED_ASSERT(_shape, "Shape does not exist. Call `create_shape` first.")
  return *_shape;
}

next::Element_shape& Element::active_shape() {
  if (fake_shape()) return *fake_shape();
  return shape();
}

double* Element::state() {return data.data();}

double* Element::residual_cache() {
  int n = params.n_var + 3 + params.n_forcing + params.n_offset*params.n_advection(params.row_size);
  return data.data() + n*params.n_qpoint();
}

double* Element::face(int i_face, bool is_ldg) {
  return data.data() + _interior_size + i_face*_face_size + is_ldg*params.n_var*params.n_face_qpoint();
}

double* Element::adjoint_data() {
  return data.data() + _interior_size + 2*n_dim*_face_size;
}

bool Element::deformed() const {return _is_def;}

double* Element::reference_level_normals() {
  return _is_def ? data.data() + params.n_dof_numeric() + config::debug_variables*params.n_qpoint() : nullptr;
}

const double* Element::reference_level_normals() const {
  return _is_def ? data.data() + params.n_dof_numeric() + config::debug_variables*params.n_qpoint() : nullptr;
}

double* Element::jacobian_determinant() {
  return _is_def ? reference_level_normals() + params.n_dim*params.n_dim*params.n_qpoint() : nullptr;
}

const double* Element::jacobian_determinant() const {
  return _is_def ? reference_level_normals() + params.n_dim*params.n_dim*params.n_qpoint() : nullptr;
}

double* Element::kernel_face_normal(int i_face) {
  Array<double> nrml = _faces[i_face].normal();
  return nrml.size() == 0 ? nullptr : nrml.data();
}

double* Element::debug_variables() {
  HEXED_ASSERT(config::debug_variables, "Attempt to access nonexistant dummy variables.");
  return data.data() + params.n_dof_numeric();
}

double& Element::uncert() {return uncertainty;}

}
