#include <hexed/Block.hpp>
#include <hexed/Visualizer.hpp>
#include <hexed/vertex_inds.hpp>
#include <hexed/Mesh_assessment.hpp>
#include <hexed/Printer.hpp>
#include <hexed/Gauss_lobatto.hpp>
#include <hexed/Gauss_legendre.hpp>
#include <hexed/Row_index.hpp>
#include <hexed/kernel_factory.hpp>

namespace hexed::next {

int vstride(int n_dim, int i_dim) {return math::pow(2, n_dim - 1 - i_dim);}

Array<double> Block::points() const {
  // construct an Array with the correct shape
  std::vector<Int> shape {3};
  for (int i_dim = 0; i_dim < _n_dim; ++i_dim) shape.push_back(_row_size);
  Array<double> pts(shape);
  // populate array
  std::vector<int> inds(_n_dim);
  for (int i_point = 0; i_point < pts.stride(0); ++i_point) {
    for (int i_dim = 0; i_dim < _n_dim; ++i_dim) inds[i_dim] = (i_point/pts.stride(1 + i_dim))%_row_size;
    auto pt = point(inds);
    for (int i_dim = 0; i_dim < 3; ++i_dim) pts(i_dim)[i_point] = pt(i_dim);
  }
  return pts;
}

void Block::visualize(std::string format, std::string file_name, Mat<dyn, dyn> transform, double time) const {
  Sequence<const Block&> seq([this](std::size_t)->const Block& {return *this;}, []()->std::size_t{return 1;});
  visualize(format, file_name, seq, transform, time);
}

void Block::visualize(std::string format, std::string file_name, double time) const {
  visualize(format, file_name, Mat<dyn, dyn>::Identity(row_size(), row_size()), time);
}

void Block::visualize(std::string format, std::string file_name, next::Sequence<const Block&> blocks,
                      Mat<dyn, dyn> transform, double time) {
  #pragma omp critical(hexed_block_visualize)
  {
    // construct the Visualizer
    int block_dim = blocks.empty() ? 1 : blocks[0]._n_dim;
    std::vector<std::string> vars;
    for (int i_dim = 0; i_dim < 3; ++i_dim) {
      for (int sign : {0, 1}) vars.push_back(str_cat("bounding_box", i_dim, sign));
    }
    auto visualizer = Visualizer::create(format, 3, block_dim, file_name, vars, time, Visualizer::block,
                                         false, (Int)blocks.size(), transform.rows(), 0, 0);
    std::vector<Int> shape(block_dim, transform.rows());
    shape.insert(shape.begin(), 3);
    Array<double> pts(shape);
    shape[0] = 6;
    Array<double> bbox(shape);
    // write each block via the Visualizer
    for (const Block& block : blocks) {
      Array<double> block_points = block.points();
      for (int i_dim = 0; i_dim < 3; ++i_dim) {
        pts(i_dim).vector() = math::hypercube_matvec(transform, block_points(i_dim).vector());
        for (int sign : {0, 1}) bbox(2*i_dim + sign) = pts(i_dim).extreme(sign);
      }
      visualizer->write_block(pts(), bbox());
    }
  }
}

void Block::visualize(std::string format, std::string file_name, next::Sequence<const Block&> blocks, double time) {
  int rs = blocks.empty() ? 0 : blocks[0]._row_size;
  visualize(format, file_name, blocks, Mat<dyn, dyn>::Identity(rs, rs), time);
}

Mat<3> Block::point(const std::vector<int>& node_coords, Int recursion_depth) const {
  #ifdef DEBUG
  HEXED_ASSERT(int(node_coords.size()) == _n_dim, "wrong number of node coordinates");
  for (int coord : node_coords) {
    HEXED_ASSERT(0 <= coord && coord < _row_size, format_str(1000, "node index %i is out of bounds", coord));
  }
  #endif
  HEXED_ASSERT(recursion_depth <= max_recursion_depth, "Max recursion depth exceeded.", assert::Overflow_error);
  return _point(node_coords, recursion_depth);
}

Mat<3> Block::point(int i_point, Int recursion_depth) const {
  #ifdef DEBUG
  HEXED_ASSERT(0 <= i_point && i_point < math::pow(_row_size, _n_dim),
               format_str(1000, "node index %i is out of bounds", i_point));
  #endif
  std::vector<int> node_coords(_n_dim);
  for (int i_dim = _n_dim - 1, stride = 1; i_dim >= 0; --i_dim, stride *= _row_size) {
    node_coords[i_dim] = (i_point/stride)%_row_size;
  }
  return point(node_coords, recursion_depth);
}

double skip_tol = 1e-12;

Vertex::Vertex(Mat<3> pos, int row_size)
: Block(0, row_size)
, snapped_point{-1}
, snapped_edge{-1}
, snapped_endpoint{-1}
, snapping_problem{false}
, incompatible_snap{false}
, wall_distance{0.}
, _pos{pos}
, _orig_pos{Mat<3>::Zero()}
, _step{Mat<3>::Zero()}
, _target{Mat<3>::Zero()}
, _orig_target{Mat<3>::Zero()}
, _orig_dist{0.}
, _target_dist{0.}
, _step_sz{0.}
, _improve_failed{false}
, _improve_done{true}
, _last_step_rejected{false}
, _last_improve_iters{0}
, _last_grad{Mat<3>::Zero()}
, _edges(this)
, _elems(this)
, _glued_to(this)
, _shared_value{0}
, _last_snap_failed{false}
, _sz_constraint{huge}
{}

Vertex::~Vertex() {}

double Vertex::nominal_size() const {
  double nom_sz = _sz_constraint;
  for (auto elem : _elems.theirs()) {
    HEXED_ASSERT(elem, "element is null")
    nom_sz = std::min(nom_sz, elem->nominal_size());
  }
  return nom_sz;
}

void Vertex::eat(Vertex& that) {
  HEXED_ASSERT(alive() && that.alive(), "both vertices must be alive (at least at the start)")
  if (&that == this) return;
  // compute averaged position
  Int sz [2] {_elems.partners().size(), that._elems.partners().size()};
  // if this line throws an Overflow_error, it exits `eat` safely and there is not harm done
  set_pos((sz[0]*point({}) + sz[1]*that.point({}))/(sz[0] + sz[1]));
  // steal pointers
  for (Int i = that._edges.partners().size() - 1; i >= 0; --i) pair(that._edges.partners()[i]);
  for (Int i = that._elems.partners().size() - 1; i >= 0; --i) pair(that._elems.partners()[i]);
  if (!glued() && that.glued()) glue(*that._glued_to.get(), that._glued_coords);
  record.insert(record.end(), that.record.begin(), that.record.end());
  if ((that.snapped_endpoint >= 0 && snapped_endpoint < 0) || (that.snapped_edge >= 0 && snapped_edge < 0)) {
    snapped_edge = that.snapped_edge;
    snapped_endpoint = that.snapped_endpoint;
  }
  if (that.snapped_point >= 0 && snapped_point < 0) snapped_point = that.snapped_point;
  _sz_constraint = std::min(_sz_constraint, that._sz_constraint);
}

void Vertex::glue(Element_shape& to, std::vector<double> coords) {
  HEXED_ASSERT(std::size_t(to.n_dim()) == coords.size(), "wrong number of glued coordinates");
  for (auto& elem : elements()) {
    HEXED_ASSERT(&elem != _glued_to.get(),
                 "Gluing to an element this vertex is already a part of would create infinite recursion.")
  }
  _glued_to.pair(to._glued_verts);
  _glued_coords = coords;
}

void Vertex::unglue() {
  _glued_to.unpair();
  _glued_coords.clear();
}

void Vertex::set_pos(Mat<3> p) {
  for (int i_dim = 0; i_dim < 3; ++i_dim) {
    #pragma omp atomic write
    _pos(i_dim) = p(i_dim);
  }
}

void Vertex::remember_pos() {
  Mat<3> p = point({});
  for (int i_dim = 0; i_dim < 3; ++i_dim) {
    #pragma omp atomic write
    _pos(i_dim) = p(i_dim);
  }
}

void Vertex::add_size_constraint(double sz) {
  Lock::Set s(_shared_value_lock);
  _sz_constraint = std::min(_sz_constraint, sz);
}

void Vertex::remove_size_constraints() {
  Lock::Set s(_shared_value_lock);
  _sz_constraint = huge;
}

Mat<3> Vertex::nominal_position() const {
  Mat<3> p = Mat<3>::Zero();
  int n = 0;
  for (auto elem : _elems.theirs()) if (elem) if (!elem->glued()) {
    p += elem->nominal_position(get_index(*elem));
    ++n;
  }
  if (n) return p/n;
  return point({});
}

bool Vertex::mobile() const {
  bool has_unglued = false;
  bool has_cartesian = false;
  for (auto elem : _elems.theirs()) if (elem) {
    has_unglued = has_unglued || !elem->glued();
    has_cartesian = has_cartesian || !(elem->glued() || elem->deformed);
  }
  return has_unglued && !has_cartesian && !glued();
}

Vertex::Optimization_state Vertex::_compute_state(Vertex::Smooth_options smooth_opts, bool include_neighbors,
                                                   bool ignore, bool ignore_neighb, double extra_tol) {
  Optimization_state state;
  _compute_state_recursive(smooth_opts, state, include_neighbors, this, ignore, ignore_neighb, extra_tol);
  return state;
}

void Vertex::_compute_state_recursive(Vertex::Smooth_options smooth_opts, Optimization_state& state,
                                      bool include_neighbors, Vertex* ignore, bool ignore_orig, bool ignore_neighb,
                                      double extra_tol) {
  for (Element_shape* elem : _elems.theirs()) {
    HEXED_ASSERT(elem, "element is null");
    if (elem->glued() || !elem->deformed) continue;
    _compute_element_state(smooth_opts, state, elem, ignore, ignore_neighb, ignore_neighb);
    if (include_neighbors) {
      int nd = elem->n_dim();
      int i_this = get_index(*elem);
      for (auto& vert : elem->glued_verts()) {
        bool dependent = true;
        for (int i_dim = 0; i_dim < nd; ++i_dim) {
          double diff = std::abs(vert._glued_coords[i_dim] - math::row_coordinate(nd, 2, i_dim, i_this));
          dependent = dependent && std::abs(diff - 1.) > skip_tol;
        }
        if (dependent) {
          vert._compute_state_recursive(smooth_opts, state, true, ignore, ignore_orig, ignore_neighb, extra_tol);
        }
      }
    }
  }
}

class Quality_computation_general {
  public:
  struct Result {
    double objective = 0;
    double worst_ortho = 1;
    double worst_edge = 1;
    double worst_wall_edge = 1;
    double min_abs_spacing = huge;
  };
  virtual Result compute(double* vertex_pos, Mat<3> nominal_size, int wall_face, Vertex::Smooth_options) = 0;
  static Result compute_point(Vertex::Smooth_options smooth_opts, Mat<3, 3> point_jac, int n_dim, Mat<3> nom_shape,
                              int wall_face) {
    Result result {0., 1., 1., huge};
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
      bool is_wall_dim = wall_face >= 0 && i_dim == wall_face/2;
      Mat<3> nrml = point_jac(all, (i_dim + 1)%3).cross(point_jac(all, (i_dim + 2)%3)).normalized();
      double edge = point_jac(all, i_dim).norm();
      double spacing = point_jac(all, i_dim).dot(nrml);
      double orth = spacing/edge;
      result.worst_ortho = std::min(result.worst_ortho, orth);
      if (is_wall_dim) {
        result.worst_wall_edge = std::min(result.worst_wall_edge, edge);
      } else {
        result.worst_edge = std::min(result.worst_edge, edge);
      }
      result.min_abs_spacing = std::min(result.min_abs_spacing, spacing*nom_shape(i_dim));
      double edge_tol = is_wall_dim ? smooth_opts.wall_normal_edge_tol : smooth_opts.edge_tol;
      double point_obj = 1/math::pow(orth - smooth_opts.ortho_tol, 2)
                         + edge*edge + math::pow(.1/(edge - edge_tol), 2);
      result.objective += point_obj*nom_shape.maxCoeff();
    }
    return result;
  }
};

template <int n_dim, int row_size>
class Quality_computation : public Quality_computation_general {
  public:
  typedef std::unique_ptr<Quality_computation_general> ptr_t;
  Result compute(double* vertex_pos, Mat<3> nominal_shape, int wall_face,
                 Vertex::Smooth_options smooth_opts) override {
    constexpr int nv = math::pow(2, n_dim);
    double jacobian [n_dim][n_dim][nv];
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
      double* component = vertex_pos + i_dim*nv;
      for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
        for (Row_index ind(n_dim, 2, j_dim); ind; ++ind) {
          double diff = component[ind.i_qpoint(1)] - component[ind.i_qpoint(0)];
          for (int i_node = 0; i_node < 2; ++i_node) {
            jacobian[i_dim][j_dim][ind.i_qpoint(i_node)] = diff/nominal_shape(j_dim);
          }
        }
      }
    }
    Gauss_legendre check_basis(row_size);
    Mat<row_size> weights = check_basis.node_weights();
    Result result {0., 1., 1., huge};
    constexpr int n_qpoint = math::pow(row_size, n_dim);
    for (int i_qpoint = 0; i_qpoint < n_qpoint; ++i_qpoint) {
      double weight = 1;
      for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
        weight *= weights(math::row_coordinate(n_dim, row_size, i_dim, i_qpoint));
      }
      Mat<3, 3> point_jac = Mat<3, 3>::Zero();
      for (int i_vert = 0; i_vert < nv; ++i_vert) {
        double interp = 1;
        for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
          double node = check_basis.node(math::row_coordinate(n_dim, row_size, i_dim, i_qpoint));
          interp *= math::row_coordinate(n_dim, 2, i_dim, i_vert) ? node : 1. - node;
        }
        for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
          for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
            point_jac(i_dim, j_dim) += interp*jacobian[i_dim][j_dim][i_vert];
          }
        }
      }
      for (int i_dim = n_dim; i_dim < 3; ++i_dim) point_jac(i_dim, i_dim) = 1;
      auto r = compute_point(smooth_opts, point_jac, n_dim, nominal_shape, wall_face);
      result.objective += 0.1*weight*r.objective;
      result.worst_ortho = std::min(result.worst_ortho, r.worst_ortho);
      result.worst_edge = std::min(result.worst_edge, r.worst_edge);
      result.worst_wall_edge = std::min(result.worst_wall_edge, r.worst_wall_edge);
      result.min_abs_spacing = std::min(result.min_abs_spacing, r.min_abs_spacing);
    }
    for (int i_vert = 0; i_vert < nv; ++i_vert) {
      Mat<3, 3> point_jac = Mat<3, 3>::Identity();
      for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
        for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
          point_jac(i_dim, j_dim) = jacobian[i_dim][j_dim][i_vert];
        }
      }
      auto r = compute_point(smooth_opts, point_jac, n_dim, nominal_shape, wall_face);
      result.objective += r.objective/nv;
      result.worst_ortho = std::min(result.worst_ortho, r.worst_ortho);
      result.worst_edge = std::min(result.worst_edge, r.worst_edge);
      result.worst_wall_edge = std::min(result.worst_wall_edge, r.worst_wall_edge);
      result.min_abs_spacing = std::min(result.min_abs_spacing, r.min_abs_spacing);
    }
    return result;
  }
};

void Vertex::_compute_element_state(Vertex::Smooth_options smooth_opts, Optimization_state& state,
                                    Element_shape* elem, Vertex* orig,
                                    bool ignore_neighb, bool compute) {
  Stopwatch_tree::Thread_starter starter (*smooth_opts.stopwatch, 1);
  if (compute) {
    int nd = elem->n_dim();
    int nv = math::pow(2, nd);
    Array<double> pos({3, nv});
    for (int i_vert = 0; i_vert < nv; ++i_vert) {
      pos.column(i_vert).vector() = elem->vertex(i_vert)._unwarped_point(orig, false, ignore_neighb, 100);
    }
    auto comp = kernel_factory<Quality_computation>(nd, elem->row_size());
    auto result = comp->compute(pos.data(), elem->nominal_shape(), elem->boundary_face(), smooth_opts);
    state.objective += result.objective;
    state.worst_ortho = std::min(state.worst_ortho, result.worst_ortho);
    state.worst_edge = std::min(state.worst_edge, result.worst_edge);
    state.worst_wall_edge = std::min(state.worst_wall_edge, result.worst_wall_edge);
    state.min_abs_spacing = std::min(state.min_abs_spacing, result.min_abs_spacing);
  } else {
    state.objective += elem->_cached_state.objective;
    state.worst_ortho = std::min(state.worst_ortho, elem->_cached_state.worst_ortho);
    state.worst_edge = std::min(state.worst_edge, elem->_cached_state.worst_edge);
    state.worst_wall_edge = std::min(state.worst_wall_edge, elem->_cached_state.worst_wall_edge);
    state.min_abs_spacing = std::min(state.min_abs_spacing, elem->_cached_state.min_abs_spacing);
  }
  state.feasible = state.feasible && state.worst_ortho > smooth_opts.ortho_tol + 1e-10 &&
                   state.worst_wall_edge > smooth_opts.wall_normal_edge_tol + 1e-10 &&
                   state.worst_edge > smooth_opts.edge_tol + 1e-10;
}

void Vertex::Optimization_state::assert_feasible() {
  HEXED_ASSERT(feasible, str_cat("Quality criteria violated: worst orthogonality = ", worst_ortho,
                                 "; worst relative edge length = ", worst_edge,
                                 "; worst wall-normal edge length = ", worst_wall_edge));
}

Vertex::Optimization_state Vertex::unwarped_quality(Element_shape& elem, Smooth_options smooth_opts) {
  elem._cached_state = {};
  _compute_element_state(smooth_opts, elem._cached_state, &elem, nullptr, false, true);
  return elem._cached_state;
}

void Vertex::init_smoothing(std::function<Mat<3>(Mat<3>)> get_target) {
  _target = get_target(unwarped_point());
}

void Vertex::init_improve() {
  HEXED_ASSERT(mobile(), "Only mobile vertices can be improved.")
  Mat<3> p = unwarped_point();
  set_pos(p);
  _orig_pos = p;
  HEXED_ASSERT(std::isfinite(_get_pos().squaredNorm()), "Position is not finite.")
  _last_improve_iters = 0;
  _last_snap_failed = false;
}

const double min_step_sz = 1e-4;

void Vertex::compute_gradient(std::function<Mat<3>(Mat<3>)> get_target, Smooth_options smooth_opts) {
  HEXED_ASSERT(std::isfinite(_get_pos().squaredNorm()), "Position is not finite.")
  auto state = _compute_state(smooth_opts, true, false, true, 0.);
  state.assert_feasible();
  _orig_obj = state.objective;
  int nd = _elems.theirs()[0]->n_dim();
  double ns = nominal_size();
  _orig_dist = (_pos - _target).norm();
  _orig_target = _target;
  _step_sz = .1;
  _improve_done = false;
  _improve_failed = false;
  _last_step_rejected = false;
  Mat<3> nom_pos = nominal_position();
  const double diff_sz = 1e-5*ns;
  // zero-initialize so that unused components (e.g. the 3rd component when `nd == 2`)
  // do not leak garbage into `_step` via `normalized()` below
  _last_grad.setZero();
  for (int i_dim = 0; i_dim < nd; ++i_dim) {
    double step = diff_sz*math::sign(nom_pos(i_dim) >= 0);
    _pos(i_dim) += step;
    auto incr_state = _compute_state(smooth_opts, true, false, true, 0.);
    _pos(i_dim) = _orig_pos(i_dim);
    if (!incr_state.feasible) {
      _step.setZero();
      _last_grad.setZero();
      _improve_done = _improve_failed = _last_step_rejected = true;
      return;
    }
    _last_grad(i_dim) = (incr_state.objective - _orig_obj)/step;
  }
  _step = -ns*_last_grad.normalized();
}

void Vertex::compute_target_dist(Smooth_options smooth_opts) {
  auto state = _compute_state(smooth_opts, true, false, true, 0.);
  double max_dist = 0;
  for (Vertex* n : neighbors()) {
    max_dist = std::max(max_dist, n->_orig_dist);
  }
  _target_dist = max_dist - state.min_abs_spacing;
}


void Vertex::compute_improve(std::function<Mat<3>(Mat<3>)> get_target, std::function<Mat<3>(Mat<3>)> de_intersect,
                             Smooth_options smooth_opts) {
  HEXED_ASSERT(mobile(), "Only mobile vertices can be improved.")
  if (_improve_done || _improve_failed) return;
  ++_last_improve_iters;
  _pos = de_intersect(_orig_pos + _step_sz*_step);
  _target = get_target(_pos);
  double target_dist = std::max(_orig_dist, _target_dist);
  double ns = nominal_size();
  if (target_dist < 1e-6*ns) {
    _pos = _target;
  } else {
    Mat<3> diff = _target - _pos;
    double dist = diff.norm();
    if (dist > target_dist) {
      diff *= (dist - target_dist)/dist;
      _pos += diff;
    }
  }
  if (_step_sz < min_step_sz) {
    _pos = _orig_pos;
    _target = _orig_target;
    _improve_failed = true;
    _last_step_rejected = true;
  }
  _step_sz /= 3;
}

void Vertex::force_continue_improve() {
  _improve_done = false;
}

bool Vertex::check_improve(bool updated_neighbors, Smooth_options smooth_opts) {
  HEXED_ASSERT(mobile(), "Only mobile vertices can be improved.")
  if (_improve_failed || (_improve_done && !updated_neighbors)) return true;
  auto state1 = _compute_state(smooth_opts, true, false, !updated_neighbors, 0.);
  _improve_done = state1.objective < _orig_obj && state1.feasible;
  return _improve_done || _improve_failed;
}

const double surface_tol = 1e-6;

void Vertex::init_snap(std::function<Mat<3>(Mat<3>)> get_target, Smooth_options smooth_opts) {
  _orig_pos = _get_pos();
  if (glued()) {
    _orig_dist = 0;
    for (Edge& edge : edges()) if (edge.glued()) {
      for (int i_vert = 0; i_vert < 2; ++i_vert) {
        _orig_dist = std::max(_orig_dist, edge.glued_to()->vertex(i_vert)._orig_dist);
      }
    }
  } else {
    _step = _target - _orig_pos;
    _orig_dist = _step.norm();
    HEXED_ASSERT(std::isfinite(_orig_dist),
                 str_cat("Distance to target is not finite. Position = ", _orig_pos, "; Target = ", _target))
    _improve_done = false;
    auto state = _compute_state(smooth_opts, true, false, false, 0.);
    _orig_obj = state.objective;
    _last_snap_failed = false;
    _improve_failed = false;
    _step_sz = 1.;
    _last_improve_iters = 0;
  }
}

void Vertex::compute_snap() {
  if (_improve_done || _improve_failed) return;
  _pos = _orig_pos + _step_sz*_step;
  if (_step_sz < 1e-2) {
    _improve_failed = true;
    _step_sz = 0;
    _pos = _orig_pos;
  }
  ++_last_improve_iters;
}

Vertex::Snap_result Vertex::check_snap(bool updated_neighbors, Smooth_options smooth_opts) {
  double new_dist = _orig_dist - _step_sz*_step.norm();
  if (!_improve_failed && (!_improve_done || updated_neighbors)) {
    auto state = _compute_state(smooth_opts, true, false, !updated_neighbors, 0.);
    _improve_done = state.feasible && state.objective < std::min(10*_orig_obj, 1e10);
    _improve_done = _improve_done && new_dist > _target_dist;
    if (!_improve_done) {
      _step_sz /= 3;
      _last_snap_failed = true;
    }
  }
  return {_improve_done || _improve_failed, _last_snap_failed, !_improve_failed, new_dist};
}

int Vertex::n_elements() const {
  int n = 0;
  for (auto elem : _elems.theirs()) n += bool(elem);
  return n;
}

#define NEIGHBORS(CONST) \
  std::vector<CONST Vertex*> Vertex::neighbors() CONST { \
    std::vector<CONST Vertex*> n; \
    for (auto elem : _elems.theirs()) { \
      HEXED_ASSERT(_elems.theirs()[0], "element is null"); \
      int nv = math::pow(2, elem->n_dim()); \
      int i_this = get_index(*elem); \
      for (int i_vert = 0; i_vert < nv; ++i_vert) { \
        CONST Vertex* vert = &elem->vertex(i_vert); \
        for (int stride = 1; stride < nv; stride *= 2) { \
          if (i_this - i_vert == stride*(2*(i_this/stride%2) - 1) \
              && std::find(n.begin(), n.end(), vert) == n.end()) { \
            n.push_back(vert); \
          } \
        } \
      } \
    } \
    return n; \
  }
NEIGHBORS()
NEIGHBORS(const)
#undef NEIGHBORS

Vertex::Shared_value::Shared_value(Vertex& vert) : _vert{vert} {
  _set.emplace(_vert._shared_value_lock);
}

double Vertex::Shared_value::get(int recursion_depth) const {
  if (!_vert.glued()) return _vert._shared_value; // equivalent to checking if vertex is glued
  HEXED_ASSERT(recursion_depth > 0, "Max recursion depth exceeded.", assert::Overflow_error)
  double value = 0;
  for (int i_vert = 0; i_vert < math::pow(2, _vert._glued_to->n_dim()); ++i_vert) {
    double interp = 1.;
    bool skip = false;
    for (int i_dim = 0; i_dim < _vert._glued_to->n_dim(); ++i_dim) {
      int sign = i_vert/vstride(_vert._glued_to->n_dim(), i_dim)%2;
      skip = skip || (std::abs(_vert._glued_coords[i_dim] - !sign) < 1e-12);
      interp *= !sign + math::sign(sign)*_vert._glued_coords[i_dim];
    }
    if (!skip) value += interp*Shared_value(_vert._glued_to->vertex(i_vert)).get(recursion_depth - 1);
  }
  return value;
}

void Vertex::Shared_value::set(double value) {
  _vert._shared_value = value;
}

void Vertex::Shared_value::set(double value, bool minmax, int recursion_depth) {
  _vert._shared_value = math::extreme(minmax, _vert._shared_value, value);
  if (_vert.glued()) {
    HEXED_ASSERT(recursion_depth > 0, "Max recursion depth exceeded.", assert::Overflow_error)
    for (int i_vert = 0; i_vert < math::pow(2, _vert._glued_to->n_dim()); ++i_vert) {
      bool skip = false;
      for (int i_dim = 0; i_dim < _vert._glued_to->n_dim(); ++i_dim) {
        int sign = i_vert/vstride(_vert._glued_to->n_dim(), i_dim)%2;
        skip = skip || (std::abs(_vert._glued_coords[i_dim] - !sign) < 1e-12);
      }
      if (!skip) Shared_value(_vert._glued_to->vertex(i_vert)).set(value, minmax, recursion_depth - 1);
    }
  }
}

Mat<3> Vertex::_get_pos() const {
  Mat<3> p;
  for (int i_dim = 0; i_dim < 3; ++i_dim) {
    #pragma omp atomic read
    p(i_dim) = _pos(i_dim);
  }
  return p;
}

Mat<3> Vertex::_point(const std::vector<int>&, Int recursion_depth) const {
  // usually, the vertex will not be glued and we can just return the `_pos`
  if (!_glued_to) return _get_pos();
  return _glued_to.value().interpolate(_glued_coords, recursion_depth + 1);
}

Mat<3> Vertex::unwarped_point(bool orig) const {
  return _unwarped_point(nullptr, orig, orig, 100);
}

Mat<3> Vertex::_unwarped_point(Vertex* ignore, bool ignore_given, bool ignore_others, int max_depth) const {
  HEXED_ASSERT(max_depth, "Max recursion depth exceeded.", assert::Overflow_error)
  if (!_glued_to) {
    bool ig = (this == ignore) ? ignore_given : ignore_others;
    return (ig && mobile()) ? _orig_pos : _get_pos();
  }
  int nd = _glued_to->n_dim();
  int nv = math::pow(2, nd);
  int nc = _glued_coords.size();
  Mat<8, 3> vert_pos = Mat<8, 3>::Zero(); // if nd < 3, extra entries will simply have no effect
  for (int i_vert = 0; i_vert < nv; ++i_vert) {
    bool skip = false;
    for (int i_dim = 0; i_dim < nc; ++i_dim) {
      skip = skip || std::abs(_glued_coords[i_dim] - !math::row_coordinate(nd, 2, i_dim, i_vert)) < 1e-12;
    }
    if (!skip) {
      auto& v = _glued_to->vertex(i_vert);
      vert_pos(i_vert, all) = v._unwarped_point(ignore, ignore_given, ignore_others, max_depth - 1).transpose();
    }
  }
  Mat<3> coords = Mat<3>::Zero();
  for (int i_dim = 0; i_dim < nc; ++i_dim) coords(3 - nc + i_dim) = _glued_coords[i_dim];
  Mat<3> p;
  for (int i_dim = 0; i_dim < 3; ++i_dim) p(i_dim) = math::interp(vert_pos(all, i_dim), coords);
  return p;
}

int Vertex::get_index(const Element_shape& elem) const {
  int i_this = -1;
  int nv = math::pow(2, elem.n_dim());
  for (int i_vert = 0; i_vert < nv; ++i_vert) {
    if (&elem.vertex(i_vert) == this) i_this = i_vert;
  }
  HEXED_ASSERT(i_this >= 0, "`this` is not a vertex of `elem`");
  return i_this;
}

std::vector<Int> interior_dims(int n_dim, int row_size) {
  std::vector<Int> dims(n_dim, row_size - 2);
  dims.push_back(3);
  return dims;
}

Boundary_block::Boundary_block(int n_dim, const Basis& b)
: Block(n_dim, b.row_size)
, snapping_problem{false}
, _interior(interior_dims(n_dim, b.row_size))
, _basis{&b}
, _elem(this)
{}

Mat<3> Edge::_point(const std::vector<int>& coords, Int recursion_depth) const {
  int coord = coords[0];
  if (glued()) {
    if (_glued_reverse) {
      coord = row_size() - 1 - coord;
    }
    if (_half == no) {
      return _glued_to.value()._point({coord}, recursion_depth + 1);
    } else {
      Mat<3, dyn> pts(3, row_size());
      for (int c = 0; c < row_size(); ++c) pts(all, c) = _glued_to.value().point(std::vector<int>{c},
                                                                                 recursion_depth + 1);
      return pts*basis().prolong(_half)(coord, all).transpose();
    }
  }
  if (coord ==              0) return _verts[0].value().point({}, recursion_depth + 1);
  if (coord == row_size() - 1) return _verts[1].value().point({}, recursion_depth + 1);
  return _interior(coord - 1).vector();
}

Edge::Edge(Vertex& vertex0, Vertex& vertex1, const Basis& b)
: Boundary_block(1, b)
, snapped_edge{-1}
, _verts{this, this}
, _glued_to(this)
, _glued(this)
, _half{no}
, _glued_reverse{false}
{
  vertex0.pair(_verts[0]);
  vertex1.pair(_verts[1]);
  reset();
}

std::vector<Element_shape*> Edge::dependent_elements() {
  std::vector<Element_shape*> depend;
  // add `this`'s own element
  if (alive() && !glued()) depend.push_back(element());
  // add elements of edges glued to `this`
  for (Edge* e : _glued.theirs()) if (e) if (e->alive()) depend.push_back(e->element());
  // add elements with a vertex glued to `this`'s element
  for (Vertex& v : element()->glued_verts()) {
    for (Element_shape& elem : v.elements()) {
      if (std::none_of(depend.begin(), depend.end(), [&elem](Element_shape* e){return e == &elem;})) {
        depend.push_back(&elem);
      }
    }
  }
  return depend;
}

std::vector<int> Edge::element_coords(std::vector<int> coords) const {
  HEXED_ASSERT(element(), "must have an `element()` to call `element_coords`");
  HEXED_ASSERT(coords.size() == 1, "wrong number of edge coordinates");
  int nd = element()->n_dim();
  if (nd == 2) {
    int i_face = element()->boundary_face();
    coords.insert(coords.begin() + i_face/2, i_face%2*(row_size() - 1));
  } else if (nd == 3) {
    const Surface_face* face = element()->boundary_face_3d();
    HEXED_ASSERT(face, "element has no face");
    for (int i_edge = 0; i_edge < 4; ++i_edge) {
      if (&face->edge(i_edge) == this) {
        coords.insert(coords.begin() + i_edge/2, i_edge%2*(row_size() - 1));
        return face->element_coords(coords);
      }
    }
    HEXED_THROW("`this` doesn't appear to be an edge of `face`");
  } else {
    HEXED_THROW("`n_dim` for an `Edge` must be 2 or 3")
  }
  return coords;
}

std::vector<Vertex*> Edge::vertices() {
  return {&vertex(0), &vertex(1)};
}

void Edge::reset() {
  for (int i = 1; i < row_size() - 1; ++i) {
    double n = basis().node(i);
    _interior(i - 1) = Array<double>(Mat<3>((1 - n)*_verts[0].value().point({}) + n*_verts[1].value().point({})));
  }
}

void Edge::set_points(Array<double> pts) {
  _verts[0]->set_pos(pts.column(0).vector());
  _verts[1]->set_pos(pts.column(row_size() - 1).vector());
  for (int i = 1; i < row_size() - 1; ++i) _interior(i - 1) = pts.column(i);
}

const int Edge::no = -1;

void Edge::glue(Edge& other, int half, bool reverse) {
  HEXED_ASSERT(&other != this, "cannot glue an edge to itself")
  HEXED_ASSERT(!other._glued_to, "Cascading edge gluing is forbidden (in order to catch algorithmic bugs)."
                                 " pos: " + to_string(vertex(0).unwarped_point())
                                          + to_string(vertex(1).unwarped_point()) +
                                 " pos: " + to_string(other.vertex(0).unwarped_point())
                                          + to_string(other.vertex(1).unwarped_point()))
  _glued_to.pair(other._glued);
  _half = half;
  _glued_reverse = reverse;
}

bool Edge::glued() const {
  if (_glued_to) return _glued_to->alive();
  else return false;
}

std::vector<Element_shape*> Edge::contacted_elements() {
  std::vector<Element_shape*> elems;
  if (element()) elems.push_back(element());
  if (glued()) elems.push_back(_glued_to->element());
  for (Edge* edge : _glued.theirs()) if (edge) if (edge->alive()) elems.push_back(edge->element());
  return elems;
}

int Edge::glued_half() const {
  HEXED_ASSERT(glued(), "`glued_half` is only relevant if the edge is glued")
  return _half;
}

bool Edge::any_snapping_problem() const {
  bool sp = glued() ? _glued_to->any_snapping_problem() : false;
  return sp || snapping_problem || _verts[0]->snapping_problem || _verts[1]->snapping_problem;
}

Mat<3> Surface_face::_point(const std::vector<int>& coords, Int recursion_depth) const {
  // if the point is on the boundary of the node array, forward to one of the edges
  for (int i_dim = 0; i_dim < 2; ++i_dim) {
    if (coords[i_dim] ==              0) {
      return _edges[2*i_dim    ].point(std::vector<int>{coords[!i_dim]}, recursion_depth + 1);
    }
    if (coords[i_dim] == row_size() - 1) {
      return _edges[2*i_dim + 1].point(std::vector<int>{coords[!i_dim]}, recursion_depth + 1);
    }
  }
  // otherwise, return an interior node
  return _interior(coords[0] - 1)(coords[1] - 1).vector();
}

Surface_face::Surface_face(std::array<Vertex*, 4> verts, const Basis& b) : Boundary_block(2, b) {
  for (int i_dim = 0; i_dim < 2; ++i_dim) {
    for (int sign = 0; sign < 2; ++sign) {
      _edges.emplace_back(*verts[(2 - i_dim)*sign], *verts[(2 - i_dim)*sign + 1 + i_dim], basis());
    }
  }
  reset();
}

std::vector<Element_shape*> Surface_face::dependent_elements() {
  std::vector<Element_shape*> depend;
  if (alive()) depend.push_back(element());
  return depend;
}

std::vector<int> Surface_face::element_coords(std::vector<int> coords) const {
  HEXED_ASSERT(element(), "must have an `element()` to call `element_coords`");
  HEXED_ASSERT(coords.size() == 2, "wrong number of edge coordinates");
  int i_face = element()->boundary_face();
  coords.insert(coords.begin() + i_face/2, i_face%2*(row_size() - 1));
  return coords;
}

std::vector<Vertex*> Surface_face::vertices() {
  std::vector<Vertex*> verts;
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 2; ++j) {
      verts.push_back(&edge(i).vertex(j));
    }
  }
  return verts;
}

void Surface_face::reset() {
  int rs = row_size();
  for (int i_node = 0; i_node < rs - 2; ++i_node) {
    double n0 = basis().node(i_node + 1);
    for (int j_node = 0; j_node < rs - 2; ++j_node) {
      double n1 = basis().node(j_node + 1);
      auto node = _interior(i_node)(j_node);
      node.vector()  = (1. - n0)*edge(0).point(1 + j_node) + n0*edge(1).point(1 + j_node);
      node.vector() += (1. - n1)*edge(2).point(1 + i_node) + n1*edge(3).point(1 + i_node);
      for (int i_vert = 0; i_vert < 2; ++i_vert) {
        for (int j_vert = 0; j_vert < 2; ++j_vert) {
          double coef = (!i_vert + math::sign(i_vert)*n0)*(!j_vert + math::sign(j_vert)*n1);
          node.vector() -= coef*edge(i_vert).vertex(j_vert).point({});
        }
      }
    }
  }
}

void Surface_face::set_points(Array<double> pts) {
  HEXED_ASSERT(pts.size() == 3*row_size()*row_size(), "Argument has wrong size.")
  pts.reshape({3, row_size(), row_size()});
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 2; ++j) {
      edge(i).vertex(j).set_pos(pts.column(j*(row_size() - 1)).column(i*(row_size() - 1)).vector());
    }
    for (int i_row = 1; i_row < row_size() - 1; ++i_row) {
      edge(    i).interior()(i_row - 1) = pts.column(i_row).column(i*(row_size() - 1));
      edge(2 + i).interior()(i_row - 1) = pts.column(i*(row_size() - 1)).column(i_row);
    }
  }
  for (int i_row = 1; i_row < row_size() - 1; ++i_row) {
    for (int j_row = 1; j_row < row_size() - 1; ++j_row) {
      _interior(i_row - 1)(j_row - 1) = pts.column(j_row).column(i_row);
    }
  }
}

bool Surface_face::any_snapping_problem() const {
  auto pred = [](const Edge& e){return e.any_snapping_problem();};
  return snapping_problem || std::any_of(_edges.begin(), _edges.end(), pred);
}

Mat<3> Element_shape::_vertex_point(const std::vector<double>& coords, Int recursion_depth) const {
  // computes a point via order 1 interpolation between the vertices,
  // without accounting for boundary-side warping
  Mat<3> point = Mat<3>::Zero();
  for (int i_vert = 0; i_vert < math::pow(2, n_dim()); ++i_vert) {
    double weight = 1;
    bool include = true;
    for (int i_dim = 0; i_dim < n_dim(); ++i_dim) {
      bool sign = i_vert/vstride(n_dim(), i_dim)%2;
      double w = !sign + math::sign(sign)*coords[i_dim];
      include = include && std::abs(w) > skip_tol;
      weight *= w;
    }
    if (include) point += weight*_verts[i_vert].value().point({}, recursion_depth);
  }
  return point;
}

Mat<3> Element_shape::_point(const std::vector<int>& coords, Int recursion_depth) const {
  std::vector<double> interp_coords(n_dim());
  for (int i_dim = 0; i_dim < n_dim(); ++i_dim) interp_coords[i_dim] = _basis->node(coords[i_dim]);
  return interpolate(interp_coords, recursion_depth);
}

bool skip(int n_dim, int row_size, double nom_sz, int index, std::vector<double> coords) {
  for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
    double coord = math::row_coordinate(n_dim, row_size, i_dim, index)/(row_size - 1.);
    if (std::min(std::abs(coords[i_dim]), std::abs(coords[i_dim] - 1.)) < skip_tol &&
        std::abs(coord - coords[i_dim]) > skip_tol) return true;
  }
  return false;
}

Mat<3> Element_shape::interpolate(std::vector<double> ref_coords, Int recursion_depth) const {
  if (glued()) {
    Int nc = ref_coords.size();
    std::vector<double> new_coords(nc);
    for (int i_dim = 0; i_dim < nc; ++i_dim) {
      double diff = _glued_corners[1][i_dim] - _glued_corners[0][i_dim];
      new_coords[i_dim] = _glued_corners[0][i_dim] + ref_coords[i_dim]*diff;
    }
    return _glued_to->interpolate(new_coords, recursion_depth + 1);
  }
  // first compute point by interpolating between vertices
  Mat<3> point = _vertex_point(ref_coords, recursion_depth + 1);
  // then, if `this` has a side on the boundary, adjust it to account for the actual position of the boundary nodes
  if (_i_bf != Mesh_blocks::no_face) {
    std::vector<double> c = ref_coords;
    int sign = _i_bf%2;
    int i_dim = _i_bf/2;
    double interp_coef = !sign + math::sign(sign)*c[i_dim];
    if (std::abs(interp_coef) > skip_tol*nominal_size()) {
      c[i_dim] = sign;
      Mat<3> uncorrected = _vertex_point(c, recursion_depth + 1);
      c.erase(c.begin() + i_dim);
      int n_face = math::pow(row_size(), n_dim() - 1);
      Array<double> face_points({3, n_face});
      face_points = 0;
      for (int i_face = 0; i_face < n_face; ++i_face) {
        if (!skip(n_dim() - 1, row_size(), nominal_size(), i_face, c)) {
          face_points.column(i_face).vector() = _bf->point(i_face, recursion_depth);
        }
      }
      for (int j_dim = 0; j_dim < 3; ++j_dim) {
        Mat<> row = face_points(j_dim).vector();
        for (int k_dim = n_dim() - 2; k_dim >= 0; --k_dim) {
          row = math::dimension_matvec(_basis->interpolate(Mat<1>{c[k_dim]}), row, k_dim);
        }
        point(j_dim) += interp_coef*(row(0) - uncorrected(j_dim));
      }
    }
  }
  return point;
}

void Element_shape::_glue_edges(std::vector<Element_shape*> those) {
  if (n_dim() != 3 || !_sf) return;
  for (int i_that = 0; i_that < Int(those.size()); ++i_that) {
    Element_shape* that = those[i_that];
    if (!that->_sf) continue;
    for (int i_edge = 0; i_edge < 4; ++i_edge) {
      auto& edge0 = that->_sf.value().edge(i_edge);
      for (int j_edge = 0; j_edge < 4; ++j_edge) {
        auto& edge1 = _sf.value().edge(j_edge);
        for (bool reverse : {0, 1}) {
          if (&edge0.vertex(reverse) == &edge1.vertex(0) && &edge0.vertex(!reverse) == &edge1.vertex(1)) {
            edge0.glue(edge1, Edge::no, reverse);
          } else {
            for (int j_that = i_that + 1; j_that < Int(those.size()); ++j_that) if (those[j_that]->_sf) {
              Edge* edges [2] {&edge0, &those[j_that]->_sf.value().edge(i_edge)};
              if (   &edges[ reverse]->vertex( reverse) == &edge1.vertex(0)
                  && &edges[!reverse]->vertex(!reverse) == &edge1.vertex(1)) {
                edges[ reverse]->glue(edge1, 0, reverse);
                edges[!reverse]->glue(edge1, 1, reverse);
              }
            }
          }
        }
      }
    }
  }
}

Element_shape::Element_shape(int nd, const Basis& b)
: Block(nd, b.row_size)
, deformed{false}
, for_matching{false}
, extruded_direction{Mesh_blocks::no_face}
, is_new{false}
, record{0}
, uncertainty{0.}
, snapping_problem{false}
, _basis{&b}
, _i_bf{6}
, _bf(this)
, _boundary_edges(this)
, _glued_verts(this)
{
  for (int i_vert = 0; i_vert < math::pow(2, nd); ++i_vert) _verts.emplace_back(this);
}

Mat<3> Element_shape::nominal_position(int i_vert) const {
  Mat<3> pos = _nom_pos;
  for (int i_dim = 0; i_dim < n_dim(); ++i_dim) {
    int sign = i_vert/vstride(n_dim(), i_dim)%2;
    pos(i_dim) += sign*_nom_shape(i_dim);
    if (extruded_direction != Mesh_blocks::no_face && extruded_direction/2 == i_dim && extruded_direction%2 == sign) {
      pos(i_dim) -= math::sign(sign)*_nom_shape(i_dim);
    }
  }
  return pos;
}

Mat<3> Element_shape::nominal_center() const {
  Mat<3> c = _nom_pos + .5*_nom_shape;
  if (extruded_direction != Mesh_blocks::no_face) {
    c(extruded_direction/2) -= math::sign(extruded_direction%2)*.5*_nom_shape(extruded_direction);
  }
  return c;
};

Mat<3> Element_shape::vertex_center() const {
  Mat<3> c = Mat<3>::Zero();
  for (auto& v : _verts) c += v->point({});
  c /= _verts.size();
  return c;
}

void Element_shape::connect(Element_shape& that, Connection_direction dir) {
  HEXED_ASSERT(that._basis == _basis, "attempt to connect elements with different basis");
  if (&that == this) return;
  std::vector<Element_shape*> these(math::pow(2, n_dim() - 1), this);
  std::vector<Element_shape*> those(math::pow(2, n_dim() - 1), &that);
  connect({these, those}, dir);
  _glue_edges({&that});
}

void Element_shape::connect(std::vector<Element_shape*> those, Connection_direction dir) {
  for (Element_shape* that : those) {
    HEXED_ASSERT(that != this, "Self-connections must be conforming.");
  }
  std::vector<Element_shape*> these(math::pow(2, n_dim() - 1), this);
  connect({these, those}, dir);
  _glue_edges(those);
}

void Element_shape::connect(std::array<std::vector<Element_shape*>, 2> elems, Connection_direction dir) {
  int nd = math::log(2, elems[0].size()) + 1;
  int nv = math::pow(2, nd - 1);
  for (int i_side = 0; i_side < 2; ++i_side) {
    HEXED_ASSERT(Int(elems[i_side].size()) == nv, "wrong number of elements supplied");
    for (Element_shape* elem : elems[i_side]) {
      HEXED_ASSERT(elem, "Element pointer is null.");
      HEXED_ASSERT(elem->n_dim() == nd, "Element dimensionality does not match number of elements supplied");
    }
  }
  std::array<std::vector<int>, 2> face_inds;
  std::array<std::vector<int>, 2> inds;
  for (int i_side = 0; i_side < 2; ++i_side) {
    int rotation_sign = math::sign(dir.face_sign[i_side] == dir.face_sign[0]);
    Connection_direction side_dir {{dir.i_dim[i_side], dir.i_dim[!i_side]},
                                   {dir.face_sign[i_side], dir.face_sign[!i_side]},
                                   dir.rotate*rotation_sign};
    face_inds[i_side] = face_vertex_inds(nd, side_dir);
    inds[i_side] = vertex_inds(nd, side_dir)[0];
  }
  for (int i_elem = 0; i_elem < nv; ++i_elem) {
    for (int i_vert = 0; i_vert < nv; ++i_vert) {
      for (int i_side = 0; i_side < 2; ++i_side) {
        bool redundant = false;
        bool glue = false;
        std::vector<double> coords(nd);
        coords[dir.i_dim[i_side]] = dir.face_sign[i_side];
        for (int i_dim = 0; i_dim < nd - 1; ++i_dim) {
          int vert_coord = math::row_coordinate(nd - 1, 2, i_dim, i_vert);
          int elem_coord = math::row_coordinate(nd - 1, 2, i_dim, i_elem);
          int diff = vert_coord - elem_coord;
          int coord_dim = i_dim + (i_dim >= dir.i_dim[i_side]);
          coords[coord_dim] = vert_coord;
          if (diff != 0) {
            if (elems[!i_side][face_inds[i_side][i_elem + diff*math::stride(nd - 1, 2, i_dim)]]
                == elems[!i_side][face_inds[i_side][i_elem]]) {
              redundant = true;
            } else if (elems[i_side][i_elem + diff*math::stride(nd - 1, 2, i_dim)] == elems[i_side][i_elem]) {
              glue = true;
              coords[coord_dim] = .5;
            }
          }
        }
        if (!redundant) {
          Vertex& vert = elems[!i_side][face_inds[i_side][i_elem]]->vertex(inds[!i_side][face_inds[i_side][i_vert]]);
          if (glue) {
            if (!vert.glued()) vert.glue(*elems[i_side][i_elem], coords);
          } else {
            vert.eat(elems[i_side][i_elem]->vertex(inds[i_side][i_vert]));
          }
        }
      }
    }
  }
  for (int i_elem = 0; i_elem < nv; ++i_elem) {
    elems[0][i_elem]->_glue_edges(elems[1]);
  }
}

void Element_shape::glue(Element_shape& that, std::array<std::vector<double>, 2> corners) {
  if (that.glued()) {
    HEXED_ASSERT(that._glued_to.get() != this, "Mutually gluing 2 elements, which would create infinite recursion.");
  }
  for (int i_side : {0, 1}) HEXED_ASSERT(Int(corners[i_side].size()) == n_dim(), "wrong number of corner coordinates")
  for (int i_dim = 0; i_dim < n_dim(); ++i_dim) {
    HEXED_ASSERT(corners[0][i_dim] > -1 - 1e-6, str_cat("Coordinates must be >= 0. Actual: ", corners[0][i_dim]))
    HEXED_ASSERT(corners[1][i_dim] <  2 + 1e-6, str_cat("Coordinates must be <= 1. Actual: ", corners[0][i_dim]))
    HEXED_ASSERT(corners[0][i_dim] < corners[1][i_dim],
                 str_cat("Coordinates must be increasing. Actual: ", corners[0][i_dim], ", ", corners[1][i_dim]))
  }
  _glued_to.set(&that);
  _glued_corners = corners;
}

void Element_shape::destroy_boundary_face() {
  _bf.unpair();
  _boundary_edges.clear();
  _sf.set();
  _i_bf = Mesh_blocks::no_face;
}

bool Element_shape::glued_to_face(int i_face) const {
  if (!glued()) return false;
  double scale = _glued_corners[1][i_face/2] - _glued_corners[0][i_face/2];
  return std::abs(_glued_corners[i_face%2][i_face/2] - i_face%2) < 1e-8*scale;
}

Vertex::Optimization_state Element_shape::quality(Vertex::Smooth_options smooth_opts) const {
  int nd = n_dim();
  int rs = row_size() + 2;
  Gauss_lobatto check_basis(rs);
  Mat<> weights = math::pow_outer(check_basis.node_weights(), nd);
  int np = math::pow(rs, nd);
  Mat<3> ns = nominal_shape();
  Array<double> orig_pts = points().reshaped({3, whatever}).copy();
  Mat<dyn, dyn> interp_mat = basis().interpolate(check_basis.nodes());
  Mat<dyn, dyn> diff_mat = check_basis.diff_mat();
  Array<double> jacobian({nd, nd, np});
  Array<double> check_pts({np});
  for (int i_dim = 0; i_dim < nd; ++i_dim) {
    check_pts.vector() = math::hypercube_matvec(interp_mat, orig_pts(i_dim).vector());
    for (int j_dim = 0; j_dim < nd; ++j_dim) {
      jacobian(i_dim)(j_dim).vector() = math::dimension_matvec(diff_mat, check_pts.vector(), j_dim)/ns(j_dim);
    }
  }
  Vertex::Optimization_state state;
  for (int i_point = 0; i_point < np; ++i_point) {
    Mat<3, 3> point_jac = Mat<3, 3>::Identity();
    for (int i_dim = 0; i_dim < nd; ++i_dim) {
      for (int j_dim = 0; j_dim < nd; ++j_dim) point_jac(i_dim, j_dim) = jacobian(i_dim)(j_dim)[i_point];
    }
    auto result = Quality_computation_general::compute_point(smooth_opts, point_jac, nd, ns, boundary_face());
    state.objective += weights(i_point)*result.objective;
    state.worst_ortho = std::min(state.worst_ortho, result.worst_ortho);
    state.worst_edge = std::min(state.worst_edge, result.worst_edge);
  }
  state.feasible = state.worst_ortho > smooth_opts.ortho_tol && state.worst_edge > smooth_opts.edge_tol;
  return state;
}

const int Mesh_blocks::no_face = -1;

Mesh_blocks::Mesh_blocks(int nd, const Basis& b): n_dim{nd}, basis{b} {}

template <typename T>
Sequence<T&> purge_fetch(std::vector<T>& vec) {
  // purge the dead entries then return the alive ones
  std::erase_if(vec, [](T& t){return !t.alive();});
  return Sequence<T&>::vector_view(vec);
}

Sequence<Vertex&> Mesh_blocks::verts() {return purge_fetch(_verts);}

void Mesh_blocks::_update_verts() {
  purge_fetch(_verts);
  _interior_verts.resize(_verts.size(), -1);
  _boundary_verts.resize(_verts.size(), -1);
  _n_interior_verts = 0;
  _n_boundary_verts = 0;
  for (Int i_vert = 0; i_vert < (Int)_verts.size(); ++i_vert) {
    if (_verts[i_vert].edges().empty()) _interior_verts[_n_interior_verts++] = i_vert;
    else _boundary_verts[_n_boundary_verts++] = i_vert;
  }
}

Sequence<Vertex&> Mesh_blocks::interior_verts() {
  _update_verts();
  return {
    [this](Int index)->Vertex& {return _verts[_interior_verts[index]];},
    [this]() {return _n_interior_verts;},
  };
}

Sequence<Vertex&> Mesh_blocks::boundary_verts() {
  _update_verts();
  return {
    [this](Int index)->Vertex& {return _verts[_boundary_verts[index]];},
    [this]() {return _n_boundary_verts;},
  };
}

Sequence<Edge&> Mesh_blocks::edges_2d() {return purge_fetch(_edges_2d);}
Sequence<Surface_face&> Mesh_blocks::faces_3d() {return purge_fetch(_faces_3d);}

Sequence<Boundary_block&> Mesh_blocks::boundary_sides() {
  if (n_dim == 2) return edges_2d().cast<Boundary_block&>();
  else if (n_dim == 3) {
    faces_3d(); // calling this performs purge
    std::vector<Surface_face>& faces = _faces_3d;
    return {
      [&faces](std::size_t index)->Boundary_block& {
        if (index < 4*faces.size()) return faces[index/4].edge(index%4);
        else return faces[index - 4*faces.size()];
      },
      [&faces](){return 5*faces.size();},
    };
  } else return Sequence<Boundary_block&>();
}

Element_shape Mesh_blocks::create_element(Mat<3> pos, double size, int boundary_face) {
  return create_element(pos, Mat<3>::Constant(size), boundary_face);
}

Element_shape Mesh_blocks::create_element(Mat<3> pos, Mat<3> shape, int boundary_face) {
  // create the element
  Element_shape elem(n_dim, basis);
  elem._nom_shape = shape;
  elem._nom_pos = pos;
  // create vertices for the element and connect the element's vertex pointers to it
  int nv = math::pow(2, n_dim);
  for (int i_vert = 0; i_vert < nv; ++i_vert) {
    _verts.emplace_back(elem.nominal_position(i_vert), basis.row_size);
    _verts.back().pair(elem._verts[i_vert]);
  }
  // if necessary, create a `Boundary_block` and connect the element's boundary side pointer to it
  elem._i_bf = boundary_face;
  if (boundary_face != no_face) {
    int i_dim = boundary_face/2;
    int sign = boundary_face%2;
    if (n_dim == 2) { // if 2D, the `Boundary_block` is an `Edge`
      int vert0 = sign*vstride(2, i_dim);
      _edges_2d.emplace_back(elem.vertex(vert0), elem.vertex(vert0 + vstride(2, !i_dim)), basis);
      _edges_2d.back().pair(elem._bf);
      elem._se.set(&_edges_2d.back());
    } else if (n_dim == 3) { // if 3D, the `Boundary_block` is a `Surface_face`
      std::array<Vertex*, 4> verts;
      for (int i_vert = 0, j_vert = 0; i_vert < 8; ++i_vert) {
        if (math::row_coordinate(3, 2, i_dim, i_vert) == sign) verts[j_vert++] = &_verts.end()[i_vert - 8];
      }
      _faces_3d.emplace_back(verts, basis);
      _faces_3d.back().pair(elem._bf);
      for (int i_edge = 0; i_edge < 4; ++i_edge) _faces_3d.back().edge(i_edge).pair(elem._boundary_edges);
      elem._sf.set(&_faces_3d.back());
    }
  }
  return elem;
}

}
