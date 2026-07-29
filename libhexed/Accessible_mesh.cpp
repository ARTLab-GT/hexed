#include <filesystem>
#include <fstream>
#include <queue>
#include <set>
#include <hexed/Accessible_mesh.hpp>
#include <hexed/math.hpp>
#include <hexed/Row_index.hpp>
#include <hexed/erase_if.hpp>
#include <hexed/utils.hpp>
#include <hexed/Gauss_legendre.hpp>
#include <hexed/Printer.hpp>
#include <hexed/Visualizer.hpp>
#include <hexed/vertex_inds.hpp>
#include <hexed/Gauss_legendre.hpp>
#include <hexed/Convergence_monitor.hpp>
#include <hexed/hdf5_utils.hpp>

namespace hexed {

bool exists(Tree* tree) {
  if (tree) if (tree->elem) {
    int record;
    #pragma omp atomic read
    record = tree->elem->record;
    if (record != 2) return true;
  }
  return false;
}

bool exists(Tree::Address addr) {
  if (!addr) return false;
  return exists(&addr.local()); //! \todo make this work for remote addresses
}

namespace dijkstra {
  struct Node {
    next::Vertex* vert;
    double cost;
    int updates;
  };
  bool compare(Node x, Node y) {
    return x.cost > y.cost;
  }
}

void Accessible_mesh::_reset_for_vis() {
  auto faces_3d = _blocks.faces_3d();
  std::vector<next::Edge*> edges_3d;
  for (auto& face : faces_3d) {
    for (int i_edge = 0; i_edge < 4; ++i_edge) {
      if (!face.edge(i_edge).glued()) edges_3d.push_back(&face.edge(i_edge));
    }
  }
  std::sort(edges_3d.begin(), edges_3d.end(), [](next::Edge* edge0, next::Edge* edge1) {
    return edge0->element()->nominal_size() > edge1->element()->nominal_size();
  });
  for (next::Edge* edge : edges_3d) edge->reset();
  auto blocks = _blocks.boundary_sides();
  #pragma omp parallel for
  for (auto& b : blocks) b.reset();
}

void Accessible_mesh::_offset_vertices(double offset, bool method) {
  #if 1
  printers::info("    Offsetting vertices...");
  const int nd = params.n_dim;
  auto verts = _blocks.verts();
  #pragma omp parallel for
  for (auto& vert : verts) {
    vert.offset.setZero();
    vert.dijkstra_updates = 0;
    vert.dijkstra_dist = 0;
  }
  for (auto& con : _neighbor_cons[1]) {
    auto dir = con.get_direction();
    if (dir.i_dim[0] != dir.i_dim[1]) continue;
    bool is_new [2] {false, false};
    bool has_elements = true;
    for (int i_side = 0; i_side < 2; ++i_side) {
      Element* elem = con.face(i_side).element();
      if (elem) {
        is_new[i_side] = elem->active_shape().is_new;
      } else {
        has_elements = false;
      }
    }
    if (is_new[0] != is_new[1] && has_elements) {
      const int nv = params.n_vertices()/2;
      auto i_verts = vertex_inds(nd, dir)[0];
      if (method) {
        int new_elem = is_new[1];
        auto i_verts = vertex_inds(nd, dir)[0];
        Mat<3, dyn> vert_pos(3, nv);
        std::vector<next::Vertex*> con_verts(nv);
        for (int i_vert = 0; i_vert < nv; ++i_vert) {
          Element* elem = con.face(0).element();
          HEXED_ASSERT(elem, "Element is null.")
          con_verts[i_vert] = &elem->active_shape().vertex(i_verts[i_vert]);
          vert_pos(all, i_vert) = con_verts[i_vert]->unwarped_point();
        }
        for (int i_vert = 0; i_vert < nv; ++i_vert) {
          Mat<3, 2> edges;
          edges(all, 1).setUnit(2);
          for (int i_dim = 0; i_dim < nd - 1; ++i_dim) {
            int stride = math::pow(2, nd - 2 - i_dim);
            int start = i_vert - i_vert/stride%2*stride;
            edges(all, i_dim) = vert_pos(all, start + stride) - vert_pos(all, start);
          }
          Mat<3> nrml = edges(all, 0).cross(edges(all, 1)).normalized()
                        *math::sign(dir.face_sign[0])*math::sign(new_elem)*math::sign(dir.i_dim[0] == 1);
          next::Vertex* vert = con_verts[i_vert];
          // Set the offset to be the sum of the 2 face normal vectors
          // scaled so that its dot product with each is 1.
          vert->offset += nrml;
          ++vert->dijkstra_updates;
        }
      } else {
        for (int i_vert = 0; i_vert < nv; ++i_vert) {
          Element* elem = con.face(0).element();
          HEXED_ASSERT(elem, "Element is null.")
          auto& vert = elem->active_shape().vertex(i_verts[i_vert]);
          for (int i_side = 0; i_side < 2; ++i_side) {
            int i_face = 2*dir.i_dim[i_side] + (dir.face_sign[i_side] == is_new[i_side]);
            // following line sets `i_face`th bit of `vert.dijkstra_updates` to 1
            vert.dijkstra_updates += (1 - vert.dijkstra_updates/math::pow(2, i_face)%2)*math::pow(2, i_face);
            // check that `vert` hasn't already recorded a face facing the exact opposite direction
            int opposite_face = i_face - math::sign(i_face%2);
            if (vert.dijkstra_updates/math::pow(2, opposite_face)%2 != 0) {
              std::string message = str_cat("vertex has opposite faces. i_face = ", i_face, ", other faces = ");
              for (int j_face = 0; j_face < 2*params.n_dim; ++j_face) {
                message += str_cat(vert.dijkstra_updates/math::pow(2, j_face)%2);
              }
              message += str_cat("\ndirection = ", con.get_direction(), "\nis_new[0] = ", is_new[0], "\n");
              auto faces_3d = _blocks.faces_3d();
              std::vector<next::Edge*> edges_3d;
              for (auto& face : faces_3d) {
                for (int i_edge = 0; i_edge < 4; ++i_edge) {
                  if (!face.edge(i_edge).glued()) edges_3d.push_back(&face.edge(i_edge));
                }
              }
              std::sort(edges_3d.begin(), edges_3d.end(), [](next::Edge* edge0, next::Edge* edge1) {
                return edge0->element()->nominal_size() > edge1->element()->nominal_size();
              });
              for (next::Edge* edge : edges_3d) edge->reset();
              auto blocks = _blocks.boundary_sides();
              #pragma omp parallel for
              for (auto& b : blocks) b.reset();
              for (int j_side = 0; j_side < 2; ++j_side) {
                con.face(j_side).element()->active_shape().visualize("default", str_cat("bad_elem", j_side));
              }
              auto vert_elems = vert.elements();
              for (int i_elem = 0; i_elem < vert_elems.size(); ++i_elem) {
                vert_elems[i_elem].visualize("default", str_cat("bad_vertex_element", i_elem));
              }
              message += str_cat("vertex position: ", vert.point({}), "\n");
              visualize("default", "failed_mesh", 0.);
              HEXED_THROW(message)
            }
          }
        }
      }
    }
  }
  #pragma omp parallel for
  for (auto& vert : verts) {
    double scale = offset*vert.nominal_size();
    if (method) {
      if (vert.dijkstra_updates) vert.set_pos(vert.unwarped_point() + scale*vert.offset.normalized());
    } else {
      Mat<3> offset_vec = Mat<3>::Zero();
      for (int i_face = 0; i_face < 2*nd; ++i_face) {
        offset_vec[i_face/2] += scale*math::sign(i_face%2)*(vert.dijkstra_updates/math::pow(2, i_face)%2);
      }
      vert.set_pos(vert.unwarped_point() + offset_vec);
    }
  }
  #pragma omp parallel for
  for (int i_elem = 0; i_elem < _dereferenced_elems[1].size(); ++i_elem) {
    auto& shape = _dereferenced_elems[1][i_elem].active_shape();
    auto obj = next::Vertex::objective(shape, _smooth_opts);
    if (!obj.feasible)
    #pragma omp critical(hexed_offset_vertices)
    {
      _reset_for_vis();
      shape.visualize("default", "bad_elem");
      visualize("default", "bad_mesh");
      HEXED_THROW("Tangled element")
    }
  }

  printers::info(" done\n");
  #elif 0
  printers::info("    Untangling new elements...\n");
  for (int i_elem = 0; i_elem < _dereferenced_elems[1].size(); ++i_elem) {
    next::Element_shape& shape = _dereferenced_elems[1][i_elem].active_shape();
    for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
      next::Vertex* vert = &shape.vertex(i_vert);
      if (vert->mobile()) {
        vert->init_improve(); // make sure all internal variables are up to date
      }
    }
  }
  std::vector<next::Vertex*> mobile_verts;
  for (auto& con : _neighbor_cons[1]) {
    auto dir = con.get_direction();
    if (dir.i_dim[0] != dir.i_dim[1]) continue;
    bool is_new [2] {false, false};
    bool has_elements = true;
    for (int i_side = 0; i_side < 2; ++i_side) {
      Element* elem = con.face(i_side).element();
      if (elem) {
        is_new[i_side] = elem->active_shape().is_new;
      } else {
        has_elements = false;
      }
    }
    if (is_new[0] != is_new[1] && has_elements) {
      auto i_verts = vertex_inds(params.n_dim, dir)[0];
      for (int i_vert = 0; i_vert < params.n_vertices()/2; ++i_vert) {
        next::Vertex& vert = con.face(0).element()->active_shape().vertex(i_verts[i_vert]);
        if (std::none_of(mobile_verts.begin(), mobile_verts.end(), [&vert](next::Vertex* v){return v == &vert;})) {
          mobile_verts.push_back(&vert);
        }
      }
    }
  }
  Int n_tangled = 0;
  double tangledness = 0;
  double old_tangledness = 0;
  auto stop = [&n_tangled, &tangledness, &old_tangledness, this]()->bool {
    n_tangled = 0;
    tangledness = 0;
    #pragma omp parallel for reduction(+:n_tangled,tangledness)
    for (int i_elem = 0; i_elem < _dereferenced_elems[1].size(); ++i_elem) {
      auto quality = next::Vertex::objective(_dereferenced_elems[1][i_elem].active_shape(), _smooth_opts);
      n_tangled += !quality.feasible;
      tangledness += quality.objective;
    }
    return tangledness < old_tangledness || !n_tangled;
  };
  std::vector<next::Vertex*> opt_verts;
  std::vector<next::Element_shape*> opt_elems;
  double old_objective = 0;
  auto stop_feasible = [&opt_elems, &old_objective, this]()->bool {
    double objective = 0;
    #pragma omp parallel for reduction(+:objective)
    for (next::Element_shape* shape : opt_elems) {
      objective += next::Vertex::objective(*shape, _smooth_opts}).objective;
    }
    return objective < old_objective;
  };
  stop(); // evaluate the initial tangledness of the mesh for reference
  for (int i_sweep = 0; n_tangled > 0 || i_sweep < 3; ++i_sweep) {
    old_tangledness = tangledness;
    printers::info("      sweep ", i_sweep, ":");
    try {
      _relax(mobile_verts, stop, true, false);
    } catch (const assert::Internal_error& e) {
      _reset_for_vis();
      for (int i_elem = 0; i_elem < _dereferenced_elems[1].size(); ++i_elem) {
        auto& shape = _dereferenced_elems[1][i_elem].active_shape();
        if (!next::Vertex::objective(shape, _smooth_opts).feasible) {
          shape.visualize("default", str_cat("elem", i_elem));
        }
      }
      throw e;
    }
    #if 1
    #pragma omp parallel for
    for (next::Vertex* vert : mobile_verts) {
      vert->init_improve();
    }
    opt_elems.clear();
    old_objective = 0;
    for (int i_elem = 0; i_elem < _dereferenced_elems[1].size(); ++i_elem) {
      auto& shape = _dereferenced_elems[1][i_elem].active_shape();
      if (next::Vertex::objective(shape, _smooth_opts).feasible) {
        old_objective += next::Vertex::objective(shape, _smooth_opts}).objective;
        opt_elems.push_back(&shape);
      }
    }
    opt_verts.clear();
    for (next::Vertex* vert : mobile_verts) {
      if (vert->eval_quality(_smooth_opts).feasible) opt_verts.push_back(vert);
    }
    _relax(opt_verts, stop_feasible, false, false);
    #endif
    visualize("default", str_cat("offset_sweep", i_sweep), i_sweep);
    printers::info(" ", n_tangled, " tangled elements with total tangledness of ", tangledness, "\n");
  }
  printers::info("    done\n");
  #else
  printers::info("    Untangling new elements...\n");
  for (next::Vertex& vert : _blocks.verts()) {
    vert.dijkstra_updates = 0;
    vert.dijkstra_point.setZero();
    vert.set_pos(vert.unwarped_point());
  }
  for (int i_elem = 0; i_elem < _dereferenced_elems[1].size(); ++i_elem) {
    auto& shape = _dereferenced_elems[1][i_elem].active_shape();
    if (shape.is_new) {
      Mat<3> avg = Mat<3>::Zero();
      for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
        avg += shape.vertex(i_vert).point({});
      }
      for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
        shape.vertex(i_vert).dijkstra_point += avg;
        shape.vertex(i_vert).dijkstra_updates += params.n_vertices();
      }
    }
  }
  for (next::Vertex& vert : _blocks.verts()) if (vert.dijkstra_updates) {
    vert.set_pos(vert.point({}) + .05/vert.dijkstra_updates*vert.dijkstra_point);
    vert.dijkstra_updates = 0;
    vert.dijkstra_point.setZero();
  }
  #endif
  visualize("default", str_cat("after_offset", _n_offsets), _n_offsets);
  ++_n_offsets;
}

Mat<3> Accessible_mesh::_get_snapping_target(next::Vertex& vert, Mat<3> pos, bool snap) {
  HEXED_ASSERT(Int(vert.record.size()) == 2*params.n_dim + 1, "Vertex record has not been set correctly.");
  auto seq = Eigen::seqN(0, params.n_dim);
  double ns = vert.nominal_size();
  if (std::all_of(vert.record.begin(), vert.record.end(), [](int i){return i == 0;})) {
    next::Vertex* surf_vert = nullptr;
    for (auto& n : vert.neighbors()) if (n) if (n->is_surface() && n->mobile()) surf_vert = n;
    if (surf_vert) if (surf_vert->snapped_edge >= 0 && surf_vert->snapped_endpoint == -1) {
      bool failed_neighbor = false;
      for (next::Vertex* n : surf_vert->neighbors()) if (n) {
        failed_neighbor = failed_neighbor || (n->is_surface() && n->mobile() && n->snapped_edge < 0 &&
                                              n->last_snap_failed());
      }
      if (failed_neighbor) {
        Int i_edge = surf_vert->snapped_edge;
        auto& edge = surf_geom->edges()[i_edge];
        double nearest = edge.arg_nearest_point(pos);
        Mat<3> tangent = edge.tangent_average(nearest).normalized();
        double radius = edge.tangent_radius(nearest);
        Mat<3> diff = edge.point(nearest) - pos;
        double dot = diff.dot(tangent);
        Mat<3> orth_diff = diff - dot*tangent;
        if (orth_diff.norm() > radius*dot) {
          pos += (orth_diff.norm() - radius*dot)*orth_diff.normalized();
        }
      }
    }
  } else if (vert.record[2*params.n_dim]) {
    if (vert.snapped_point >= 0) {
      return surf_geom->points()[vert.snapped_point];
    } else if (vert.snapped_edge >= 0) {
      auto& geom_edge = surf_geom->edges()[vert.snapped_edge];
      if (vert.snapped_endpoint == -1) {
        pos = geom_edge.point(geom_edge.arg_nearest_point(pos));
      } else {
        pos = geom_edge.point(vert.snapped_endpoint);
      }
    } else {
      int i_dim = -1;
      int sign = -1;
      for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) {
        if (vert.record[i_face]) {
          i_dim = i_face/2;
          sign = i_face%2;
        }
      }
      if (params.n_dim == 3 && i_dim >= 0) {
        auto edges = surf_geom->edges();
        Nearest_point<3> nearest_on_edge(pos);
        for (auto& edge : edges) {
          Mat<3> nearest = edge.point(edge.arg_nearest_point(pos));
          if (std::abs(nearest(i_dim) - (_tree->origin()(i_dim) + sign*_tree->nominal_size())) < 1e-6*ns) {
            nearest_on_edge.merge(nearest);
          }
        }
        HEXED_ASSERT(!nearest_on_edge.empty(), str_cat("No nearest point found within tolerance. Point = ", pos))
        pos = nearest_on_edge.point();
      } else {
        pos(seq) = surf_geom->nearest_point(pos(seq), huge, ns/2).point();
      }
      pos = _de_intersect(vert, pos);
    }
  } else {
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      for (int sign : {0, 1}) {
        if (vert.record[2*i_dim + sign]) {
          pos(i_dim) = _tree->origin()(i_dim) + sign*_tree->nominal_size();
        }
      }
    }
  }
  return pos;
}

Mat<3> Accessible_mesh::_de_intersect(next::Vertex& vert, Mat<3> pos) {
  Mat<3> p0 = pos;
  bool found = false;
  for (auto& n : vert.neighbors()) if (n) {
    if (!n->is_surface()) {
      p0 = n->unwarped_point(true);
      found = true;
    }
  }
  HEXED_ASSERT(found, "no non-surface neighbor found")
  auto sects = surf_geom->intersections(resize(p0, params.n_dim), resize(pos, params.n_dim), false);
  double best_sect = 1.;
  found = false;
  for (double sect : sects) {
    if (sect > 0 && sect < best_sect) {
      best_sect = sect;
      found = true;
    }
  }
  if (found) pos = best_sect*pos + (1 - best_sect)*p0;
  return pos;
}


bool Accessible_mesh::_dijkstra(std::array<next::Vertex*, 2> start_end,
                                std::function<double(next::Vertex&, next::Vertex&, next::Edge&)> cost,
                                std::function<void(next::Vertex&)> snap) {
  auto verts = _blocks.boundary_verts();
  #pragma omp parallel for
  for (next::Vertex& vert : verts) {
    vert.dijkstra_dist = huge;
    vert.dijkstra_updates = 0;
    vert.dijkstra_prev_vert = nullptr;
    vert.dijkstra_prev_edge = nullptr;
  }
  std::priority_queue<
    dijkstra::Node,
    std::vector<dijkstra::Node>,
    std::function<bool(dijkstra::Node, dijkstra::Node)>
  > unvisited(&dijkstra::compare);
  // Dijkstra's algorithm will start at the second endpoint and go to the first,
  // so that we can traverse the path in reverse via `Vertex::dijkstra_prev`,
  // we will end up with a path from the first endpoint to the second
  unvisited.emplace(start_end[1], 0., 1);
  start_end[1]->dijkstra_dist = 0;
  start_end[1]->dijkstra_updates = 1;
  dijkstra::Node curr {nullptr, 0., 0};
  while (curr.vert != start_end[0] && !unvisited.empty()) {
    curr = unvisited.top();
    unvisited.pop();
    if (curr.updates < curr.vert->dijkstra_updates) continue;
    for (next::Edge& edge : curr.vert->edges()) if (!edge.glued()) {
      next::Vertex* vert = &edge.vertex(&edge.vertex(0) == curr.vert);
      double d = curr.cost + cost(*vert, *curr.vert, edge);
      if (d < vert->dijkstra_dist) {
        vert->dijkstra_dist = d;
        vert->dijkstra_prev_vert = curr.vert;
        vert->dijkstra_prev_edge = &edge;
        ++vert->dijkstra_updates;
        unvisited.emplace(vert, d, vert->dijkstra_updates);
      }
    }
  }
  if (curr.vert == start_end[0]) {
    next::Vertex* vert = curr.vert;
    while (true) {
      snap(*vert);
      vert = vert->dijkstra_prev_vert;
      if (!vert) break;
      if (!vert->dijkstra_prev_edge) break;
    }
    return true;
  } else {
    return false;
  }
}

void Accessible_mesh::_fit_surface() {
  if (!_has_surface) return;
  Stopwatch_tree::Starter sw_fit(_stopwatch["update"]["fit surface"]);
  _blocks.edges_2d();
  _blocks.faces_3d();
  auto all_verts = _blocks.verts();
  auto& elem_view = _dereferenced_elems[1];
  #pragma omp parallel for
  for (Int i_elem = 0; i_elem < elem_view.size(); ++i_elem) {
    elem_view[i_elem].active_shape().is_new = elem_view[i_elem].is_extruded();
  }
  #pragma omp parallel for
  for (auto& vert : all_verts) {
    vert.set_pos(vert.nominal_position());
  }
  #pragma omp parallel for
  for (Int i_elem = 0; i_elem < elem_view.size(); ++i_elem) {
    auto& elem = elem_view[i_elem];
    elem.snapping_problem = false;
  }
  _offset_vertices(.1, false);
  {
    printers::info("    Pre-edge-matching mesh optimization...\n");
    _optimize();
    printers::info("    done\n");
  }
  #pragma omp parallel for
  for (auto& vert : all_verts) {
    vert.record.clear();
  }
  auto verts = _blocks.boundary_verts();
  #pragma omp parallel for
  for (next::Vertex& vert : all_verts) {
    Mat<3> point = vert.unwarped_point();
    vert.dijkstra_point = point;
    vert.snapped_point = -1;
    vert.snapped_edge = -1;
    vert.snapped_endpoint = -1;
    vert.incompatible_snap = false;
  }
  auto faces = _blocks.faces_3d();
  #pragma omp parallel for
  for (next::Surface_face& face : faces) {
    for (int i_edge = 0; i_edge < 4; ++i_edge) {
      face.edge(i_edge).snapped_edge = -1;
    }
  }
  auto edges = surf_geom->edges();

  auto find_nearest_vert = [&](Mat<3> point, int i_geom_edge = -1)->next::Vertex* {
    next::Vertex* nearest_vert = nullptr;
    double dist_sq = huge;
    for (auto& vert : verts) {
      if (!vert.glued()) {
        double ns = vert.nominal_size();
        Mat<3> unwarped = vert.unwarped_point();
        double d = (unwarped - point).squaredNorm();
        d += 1e6*(_de_intersect(vert, point) - point).squaredNorm();
        for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
          for (int sign : {0, 1}) {
            double extreme = _tree->origin()(i_dim) + sign*_tree->nominal_size();
            if ((std::abs(point(i_dim) - extreme) > 3e-2*ns) !=
                (std::abs(unwarped(i_dim) - extreme) > 3e-2*ns)) d = huge;
          }
        }
        // don't bother to account for snapped neighbors unless d is initially < dist_sq
        if (d < std::min(ns, dist_sq)) {
          dist_sq = d;
          nearest_vert = &vert;
        }
      }
    }
    return nearest_vert;
  };

  if (params.n_dim == 3) {
    for (Int i_geom_edge = 0; i_geom_edge < (Int)edges.size(); ++i_geom_edge) {
      auto& geom_edge = edges[i_geom_edge];
      std::array<next::Vertex*, 2> start_end {nullptr, nullptr};
      for (int i_endpoint = 0; i_endpoint < 2; ++i_endpoint) {
        Mat<3> endpoint = geom_edge.point(i_endpoint);
        start_end[i_endpoint] = find_nearest_vert(endpoint, i_geom_edge);
      }
      if (!start_end[0] || !start_end[1] || start_end[0] == start_end[1]) continue;
      for (int i_endpoint = 0; i_endpoint < 2; ++i_endpoint) {
        if (start_end[i_endpoint]) {
          start_end[i_endpoint]->snapped_edge = i_geom_edge;
          start_end[i_endpoint]->snapped_endpoint = i_endpoint;
        }
      }
      #pragma omp parallel for
      for (next::Vertex& vert : verts) {
        double nearest = geom_edge.arg_nearest_point(vert.dijkstra_point);
        Mat<3> edge_point = geom_edge.point(nearest);
        vert.dijkstra_curve_dist_sq = (vert.dijkstra_point - edge_point).squaredNorm();
        vert.dijkstra_curve_dist_sq += 1e6*(_de_intersect(vert, edge_point) - edge_point).squaredNorm();
        vert.dijkstra_arc_len = geom_edge.arc_length(nearest);
      }
      auto cost = [](next::Vertex& vert, next::Vertex& curr_vert, next::Edge& edge) {
        double interval = std::max(edge.element()->nominal_size(),
                                   std::abs(vert.dijkstra_arc_len - curr_vert.dijkstra_arc_len));
        return .5*(curr_vert.dijkstra_curve_dist_sq + vert.dijkstra_curve_dist_sq)*interval;
      };
      auto snap = [&edges, i_geom_edge](next::Vertex& vert) {
        bool snap = false;
        Mat<3> unwarped = vert.unwarped_point();
        Mat<3> edge_point = edges[i_geom_edge].point(edges[i_geom_edge].arg_nearest_point(unwarped));
        if (vert.snapped_edge < 0 || vert.dijkstra_prev_edge->snapped_edge < 0) {
          snap = true;
        } else {
          if ((edge_point - vert.dijkstra_point).norm() > 1e-3*vert.nominal_size()) vert.incompatible_snap = true;
          if ((edge_point - unwarped).squaredNorm() < (vert.dijkstra_point - unwarped).squaredNorm()) {
            snap = true;
          }
        }
        if (snap) {
          vert.dijkstra_prev_edge->snapped_edge = i_geom_edge;
          vert.dijkstra_point = edge_point;
          vert.snapped_edge = i_geom_edge;
        }
      };
      if (!_dijkstra(start_end, cost, snap)) {
        printers::warn.print(true, false, "  Warning: ");
        printers::warn("Skipping an edge because Dijkstra's algorithm failed.\n");
      }
    }
    // deal with edge endpoints that aren't shared with other edges
    for (auto& vert : verts) {
      next::Vertex* v = &vert;
      while (true) {
        int n_snapped_edges = 0;
        next::Edge* snapped_edge = nullptr;
        for (auto& edge : v->edges()) if (!edge.glued()) {
          if (edge.snapped_edge >= 0) {
            ++n_snapped_edges;
            snapped_edge = &edge;
          }
        }
        if (n_snapped_edges == 1) {
          next::Vertex* end_vert = nullptr;
          for (int i_vert = 0; i_vert < 2; ++i_vert) {
            if (&snapped_edge->vertex(i_vert) != v) end_vert = &snapped_edge->vertex(i_vert);
          }
          HEXED_ASSERT(end_vert, "Opposite vertex not found.")
          HEXED_ASSERT(!end_vert->glued(), "Opposite vertex is glued.")
          auto cost = [&snapped_edge](next::Vertex&, next::Vertex&, next::Edge& edge) {
            return &edge == snapped_edge ? huge : 1.;
          };
          auto snap = [](next::Vertex& arg) {
            if (arg.snapped_edge == -1) arg.snapped_edge = -2;
            if (arg.dijkstra_prev_edge->snapped_edge == -1) arg.dijkstra_prev_edge->snapped_edge = -2;
          };
          if (!_dijkstra({v, end_vert}, cost, snap)) {
            v->snapped_edge = v->snapped_endpoint = snapped_edge->snapped_edge = -1;
            v = end_vert;
            printers::warn.print(true, false, "  Retreating from dead end vertex (diagnostic info for developers).\n");
          } else {
            break;
          }
        } else {
          break;
        }
      }
    }
    auto faces = _blocks.faces_3d();
    Int n_edge_blocks = 0;
    for (auto& face : faces) for (int i_edge = 0; i_edge < 4; ++i_edge) if (!face.edge(i_edge).glued()) ++n_edge_blocks;
    auto vis = Visualizer::create("default", 3, 1, "edge_match", {"snapped_edge", "vert_snapped_edge"}, 0., Visualizer::block, false, n_edge_blocks, 2, 0, 0);
    for (auto& face : faces) {
      for (int i_edge = 0; i_edge < 4; ++i_edge) {
        auto& edge = face.edge(i_edge);
        if (edge.glued()) continue;
        Array<double> pos({3, 2});
        Array<double> data({2, 2});
        data(0) = edge.snapped_edge;
        for (int i_vert = 0; i_vert < 2; ++i_vert) {
          auto& vert = edge.vertex(i_vert);
          Mat<3> p = vert.unwarped_point();
          for (int i_dim = 0; i_dim < 3; ++i_dim) pos(i_dim)[i_vert] = p(i_dim);
          data(1)[i_vert] = vert.snapped_edge;
        }
        vis->write_block(pos(), data());
      }
    }
  } else if (params.n_dim == 2) {
    auto points = surf_geom->points();
    for (int i_point = 0; i_point < points.size(); ++i_point) {
      Mat<3> point {points[i_point][0], points[i_point][1], 0.};
      next::Vertex* vert = find_nearest_vert(point);
      if (vert) vert->snapped_point = i_point;
    }
  }

  #pragma omp parallel for
  for (Int i_elem = 0; i_elem < elem_view.size(); ++i_elem) {
    elem_view[i_elem].active_shape().is_new = elem_view[i_elem].is_extruded();
  }
  #pragma omp parallel for
  for (auto& vert : all_verts) {
    vert.set_pos(vert.nominal_position());
  }
  _offset_vertices(.1, false);
  Int elems_sz = elem_view.size();
  #pragma omp parallel for
  for (Int i_elem = 0; i_elem < elems_sz; ++i_elem) {
    elem_view[i_elem].record = 0;
    elem_view[i_elem].active_shape().is_new = false;
  }

  std::vector<Element*> new_elems;
  if (params.n_dim == 3) {
    auto is_matched = [](next::Element_shape& shape) {
      if (!shape.boundary_face_3d()) return false;
      int bf = shape.boundary_face();
      int i_dim = bf/2;
      bool i_sign = bf%2;
      for (int i_vert = 0; i_vert < 8; ++i_vert) if (i_vert/math::pow(2, 2 - i_dim)%2 == i_sign) {
        if (shape.vertex(i_vert).snapped_edge != -1) return true;
      }
      for (int i_edge = 0; i_edge < 4; ++i_edge) {
        if (shape.boundary_face_3d()->edge(i_edge).glued()) {
          for (int i_vert = 0; i_vert < 2; ++i_vert) {
            const auto& edge = shape.boundary_face_3d()->edge(i_edge).glued_to();
            if (edge->vertex(i_vert).snapped_edge != -1) return true;
          }
        }
      }
      return false;
    };
    // propaged "matched" status to hanging vertices to prevent cross-refined (2-on-2) connections
    for (bool changed = true; changed;) {
      changed = false;
      for (Int i_element = 0; i_element < elems_sz; ++i_element) {
        auto& elem = elem_view[i_element];
        if (elem.fake_shape()) if (elem.fake_shape()->boundary_face_3d()) {
          for (int i_vert = 0; i_vert < 8; ++i_vert) {
            auto& vert = elem.fake_shape()->vertex(i_vert);
            if (vert.snapped_edge == -1 && vert.is_surface()) if (vert.glued()) {
              if (is_matched(*vert.element_glued_to())) {
                vert.snapped_edge = -3;
                changed = true;
              }
            }
          }
        }
      }
    }
    for (Int i_element = 0; i_element < elems_sz; ++i_element) {
      auto& elem = elem_view[i_element];
      for (int i_face = 0; i_face < 6; ++i_face) elem.face_record[i_face] = -1;
      if (elem.fake_shape()) {
        if (elem.fake_shape()->boundary_face_3d()) {
          int bf = elem.fake_shape()->boundary_face();
          int i_dim = bf/2;
          bool i_sign = bf%2;
          if (!is_matched(*elem.fake_shape())) continue;
          std::vector<Int> matched_to(4);
          for (int i_edge = 0; i_edge < 4; ++i_edge) {
            auto& edge = elem.fake_shape()->boundary_face_3d()->edge(i_edge);
            if (edge.glued()) {
              matched_to[i_edge] = edge.glued_to()->snapped_edge;
            } else {
              matched_to[i_edge] = edge.snapped_edge;
            }
          }
          auto set_vertices = [&](Element& e) {
            auto& s = e.active_shape();
            for (int i_vert = 0; i_vert < 8; ++i_vert) {
              s.vertex(i_vert).set_pos(elem.fake_shape()->vertex(i_vert).unwarped_point());
            }
            for (int i_face = 0; i_face < 6; ++i_face) e.face_record[i_face] = -1;
            s.extruded_direction = elem.fake_shape()->extruded_direction;
          };
          auto rl = elem.tree->anisotropic_refinement_level().copy();
          rl[i_dim] += 1;
          Array<Int> np = elem.nominal_position().copy();
          np[i_dim] = 2*np[i_dim] + !i_sign;
          Element& inside = _add_element(*elem.tree->graft(rl, np), true);
          set_vertices(inside);
          inside.active_shape().is_new = false;
          inside.active_shape().for_matching = true;
          Int inside_ind = new_elems.size();
          elem.face_record[2*i_dim + !i_sign] = inside_ind;
          new_elems.push_back(&inside);
          np[i_dim] += math::sign(i_sign);
          Element& surface = _add_element(*inside.tree->graft(rl, np), true, bf);
          Int surface_ind = new_elems.size();
          new_elems.push_back(&surface);
          set_vertices(surface);
          surface.active_shape().is_new = false;
          surface.active_shape().for_matching = true;
          _connect({&inside, &surface}, Connection_direction{{i_dim, i_dim}, {i_sign, !i_sign}}, "inside to surface");
          _extrude_cons[1].emplace_back(&_neighbor_cons[1].back());
          elem.record = 2;
          std::vector<Element*> matched_elems(6, nullptr);
          for (int i_vert = 0; i_vert < 8; ++i_vert) {
            HEXED_ASSERT(std::isfinite(inside.active_shape().vertex(i_vert).unwarped_point().squaredNorm()),
                         "Vertex pos is not finite.")
            HEXED_ASSERT(std::isfinite(surface.active_shape().vertex(i_vert).unwarped_point().squaredNorm()),
                         "Vertex pos is not finite.")
            // add size constraints to prevent over-large offsets
            int j_vert = i_vert + (i_sign - math::row_coordinate(3, 2, i_dim, i_vert))*math::pow(2, 2 - i_dim);
            double sz_constraint = elem.active_shape().vertex(j_vert).nominal_size();
            surface.active_shape().vertex(i_vert).add_size_constraint(sz_constraint);
          }
          for (int j_dim = 0; j_dim < 3; ++j_dim) if (j_dim != i_dim) {
            for (bool j_sign : {0, 1}) {
              int k_dim = 3 - j_dim - i_dim;
              int i_edge_matched = 2*(j_dim > k_dim) + j_sign;
              Int m = matched_to[i_edge_matched];
              if (m != -1) {
                Array<Int> np_match = elem.nominal_position().copy();
                Tree* t = inside.tree->graft(elem.tree->anisotropic_refinement_level(), np_match);
                Element& match_elem = _add_element(*t, true, bf);
                set_vertices(match_elem);
                match_elem.active_shape().is_new = true;
                match_elem.active_shape().for_matching = true;
                _connect({&match_elem, &surface}, Connection_direction{{j_dim, j_dim}, {!j_sign, j_sign}},
                         "match to surface");
                _connect({&match_elem, &inside}, Connection_direction{{i_dim, j_dim}, {!i_sign, j_sign}},
                         "match to inside");
                _extrude_cons[1].emplace_back(&_neighbor_cons[1].back());
                matched_elems[2*j_dim + j_sign] = &match_elem;
                elem.face_record[2*j_dim + j_sign] = new_elems.size();
                new_elems.push_back(&match_elem);
                for (bool k_sign : {0, 1}) {
                  int i_vert =   i_sign*math::pow(2, 2 - i_dim)
                               + j_sign*math::pow(2, 2 - j_dim)
                               + k_sign*math::pow(2, 2 - k_dim);
                  auto& elem_vert = elem.fake_shape()->vertex(i_vert);
                  int i_snapped = elem_vert.snapped_edge;
                  HEXED_ASSERT(i_snapped != -1 || elem.fake_shape()->boundary_face_3d()->edge(i_edge_matched).glued(),
                               "vertex and edge do not agree on whether they are snapped")
                  auto& vert = match_elem.active_shape().vertex(i_vert);
                  vert.snapped_edge = i_snapped;
                  vert.snapped_endpoint = elem_vert.snapped_endpoint;
                  vert.incompatible_snap = vert.incompatible_snap || elem_vert.incompatible_snap;
                  // make sure neighboring vertices will agree on their nominal size to avoid quality criterion issues
                  vert.add_size_constraint(surface.active_shape().vertex(i_vert).nominal_size());
                }
                auto& matched_edge = match_elem.active_shape().boundary_face_3d()->edge(i_edge_matched);
                matched_edge.snapped_edge = m;
                for (int i_vert = 0; i_vert < 8; ++i_vert) {
                  HEXED_ASSERT(std::isfinite(match_elem.active_shape().vertex(i_vert).unwarped_point().squaredNorm()),
                               "Vertex pos is not finite.")
                }
              } else {
                elem.face_record[2*j_dim + j_sign] = inside_ind;
                inside.face_record[2*j_dim + j_sign] = surface_ind;
              }
            }
          }
          Mat<3, 8> orig_pos;
          for (int i_vert = 0; i_vert < 8; ++i_vert) {
            orig_pos(all, i_vert) = elem.fake_shape()->vertex(i_vert).unwarped_point();
          }
          for (int i_vert = 0; i_vert < 8; ++i_vert) {
            Mat<3> pos = orig_pos(all, i_vert);
            for (int j_dim = 0; j_dim < 3; ++j_dim) {
              double offset = .0 + .5*(j_dim == i_dim);
              int stride = math::pow(2, 2 - j_dim);
              bool j_sign = i_vert/stride%2;
              if ((j_dim == i_dim && j_sign != i_sign) || matched_elems[2*j_dim + j_sign]) {
                pos += offset*(orig_pos(all, i_vert - math::sign(j_sign)*stride) - orig_pos(all, i_vert));
              }
            }
            surface.active_shape().vertex(i_vert).set_pos(pos);
          }
          for (int j_dim = 0; j_dim < 3; ++j_dim) if (j_dim != i_dim) {
            int k_dim = 3 - j_dim - i_dim;
            for (bool j_sign : {0, 1}) if (matched_elems[2*j_dim + j_sign]) {
              for (bool k_sign : {0, 1}) {
                int i_vert =   i_sign*math::pow(2, 2 - i_dim)
                             + j_sign*math::pow(2, 2 - j_dim)
                             + k_sign*math::pow(2, 2 - k_dim);
                std::vector<Int> record {elem.refinement_level(), elem.face_record[2*j_dim + j_sign], k_dim, k_sign, i_dim, i_sign};
                auto& vert = surface.active_shape().vertex(i_vert);
                vert.record.insert(vert.record.end(), record.begin(), record.end());
              }
            }
          }
          std::vector<Element*> check_elems {&elem, &inside, &surface};
          for (auto p : matched_elems) if (p) check_elems.push_back(p);
          for (auto e : check_elems) {
            for (int i_vert = 0; i_vert < 8; ++i_vert) {
              HEXED_ASSERT(std::isfinite(e->shape().vertex(i_vert).unwarped_point().squaredNorm()),
                           "Vertex pos is not finite.")
            }
          }
        }
      }
    }
    for (int i_element = 0; i_element < elem_view.size(); ++i_element) {
      if (elem_view[i_element].record == 2) continue;
      for (int i_vert = 0; i_vert < 8; ++i_vert) {
        HEXED_ASSERT(std::isfinite(elem_view[i_element].active_shape().vertex(i_vert).unwarped_point().squaredNorm()),
                     "Vertex pos is not finite.")
        if (elem_view[i_element].fake_shape()) {
          HEXED_ASSERT(std::isfinite(elem_view[i_element].fake_shape()->vertex(i_vert).unwarped_point().squaredNorm()),
                       "Vertex pos is not finite.")
        }
      }
    }
    for (Int i_element = 0; i_element < elem_view.size(); ++i_element) {
      if (elem_view[i_element].record == 2) {
        elem_view[i_element].destroy_shape();
        _container.delete_local_graft(*elem_view[i_element].tree);
      } else {
        for (int i_vert = 0; i_vert < 8; ++i_vert) {
          Mat<3> p = elem_view[i_element].active_shape().vertex(i_vert).unwarped_point();
          elem_view[i_element].shape().vertex(i_vert).set_pos(p);
        }
      }
    }
    // purge deleted objects
    _blocks.verts();
    _blocks.boundary_sides();
    Int cons_sz = _neighbor_cons[1].size();
    Int face_refs_sz = _face_refs.size();
    // replace existing connections
    for (Int i_con = 0; i_con < cons_sz; ++i_con) {
      auto& con = _neighbor_cons[1][i_con];
      // skip dead or refined connections
      if (!con.alive()) continue;
      if (!con.face(0).element() || !con.face(1).element()) continue;
      auto dir = con.get_direction();
      bool replace = false;
      std::array<Element*, 2> elem_arr;
      std::array<Element*, 2> surfaces {nullptr, nullptr};
      std::array<std::vector<Element*>, 2> to_connect;
      for (int i_side = 0; i_side < 2; ++i_side) {
        Element& elem = *con.face(i_side).element();
        if (elem.face_record[dir.i_face(i_side)] >= 0) {
          replace = true;
          Element* new_elem = new_elems[elem.face_record[dir.i_face(i_side)]];
          elem_arr[i_side] = new_elem;
          to_connect[i_side] = std::vector<Element*>(4, new_elem);
          if (elem_arr[i_side]->face_record[dir.i_face(i_side)] >= 0) {
            Element* surf_elem = new_elems[elem_arr[i_side]->face_record[dir.i_face(i_side)]];
            surfaces[i_side] = surf_elem;
            for (int i = 0; i < 2; ++i) {
              int i_bf = surf_elem->active_shape().boundary_face();
              HEXED_ASSERT(i_bf >= 0, "Surface element must have a boundary face.")
              int stride = math::pow(2, i_bf/2 < 3 - i_bf/2 - dir.i_dim[i_side]);
              to_connect[i_side][i_bf%2*stride + i*2/stride] = surf_elem;
            }
          }
        } else {
          elem_arr[i_side] = &elem;
          to_connect[i_side] = std::vector<Element*>(4, &elem);
        }
      }
      if (replace) {
        for (int i_face = 0; i_face < 2; ++i_face) con.face(i_face).disconnect();
        if (bool(surfaces[0]) == bool(surfaces[1])) {
          _connect(elem_arr, dir, "neighbor replacement");
          if (surfaces[0]) {
            HEXED_ASSERT(surfaces[1], "Both faces must identify a surface element or neither.")
            _connect(surfaces, dir, "neighbor replacement (surface)");
          } else {
            _extrude_cons[2].emplace_back(&_neighbor_cons[1].back());
          }
        } else {
          _connect(to_connect, dir, "neighbor replacement (refined)");
        }
      }
    }
    // replacing refined connections
    for (int i_ref = 0; i_ref < face_refs_sz; ++i_ref) {
      auto& ref = _face_refs[i_ref][0];
      std::array<std::vector<Element*>, 2> old_elements = ref.elements();
      auto dir = ref.get_direction();
      bool replace = false;
      std::array<std::vector<Element*>, 2> new_elements = old_elements;
      int n_fine = params.n_vertices()/2;
      for (int i_side = 0; i_side < 2; ++i_side) {
        for (int i_elem = 0; i_elem < n_fine; ++i_elem) {
          Int rec = old_elements[i_side][i_elem]->face_record[dir.i_face(i_side)];
          if (rec >= 0 && old_elements[i_side][i_elem]->deformed()) {
            Element& elem = *new_elems[rec];
            new_elements[i_side][i_elem] = &elem;
            replace = true;
            rec = elem.face_record[dir.i_face(i_side)];
            if (rec >= 0) {
              Element& surface = *new_elems[rec];
              int bf = surface.active_shape().boundary_face();
              if (bf >= 0 && math::row_coordinate(2, 2, bf/2 > 3 - bf/2 - dir.i_dim[i_side], i_elem) == bf%2) {
                new_elements[i_side][i_elem] = &surface;
              }
            }
          }
        }
      }
      if (replace) {
        for (int i_side = 0; i_side < 2; ++i_side) {
          for (Element* elem : old_elements[i_side]) elem->face(dir.i_face(i_side)).disconnect();
        }
        _connect(new_elements, dir, "hanging replacement");
      }
    }
    // connect by shared vertices
    for (auto& vert : all_verts) {
      if (vert.record.size() == 12) {
        std::array<Element*, 2> elem_arr;
        std::array<int, 2> dim_arr;
        std::array<bool, 2> sign_arr;
        for (int i_side = 0; i_side < 2; ++i_side) {
          elem_arr[i_side] = new_elems[vert.record[6*i_side + 1]];
          dim_arr[i_side] = vert.record[6*i_side + 2];
          sign_arr[i_side] = vert.record[6*i_side + 3];
          HEXED_ASSERT(elem_arr[i_side]->record != 2, "attempt to connect with doomed element")
        }
        HEXED_ASSERT(dim_arr[0] != dim_arr[1] || sign_arr[0] != sign_arr[1], "cannot connect same faces")
        int rotate = 0;
        for (int r : {-1, 1, 2}) {
          auto inds = vertex_inds(3, {dim_arr, sign_arr, r});
          for (int i_vert = 0; i_vert < 4; ++i_vert) {
            if (   &elem_arr[0]->active_shape().vertex(inds[0][i_vert])
                == &elem_arr[1]->active_shape().vertex(inds[1][i_vert])) {
              rotate = r;
            }
          }
        }
        _connect(elem_arr, {dim_arr, sign_arr, rotate}, "matched to matched");
      } else {
        //HEXED_ASSERT(vert.record.empty(), str_cat("Corrupted vertex record (size = ", vert.record.size(), ")."))
      }
    }
  }
  visualize("default", "test", 0);

  #pragma omp parallel for
  for (auto& vert : all_verts) {
    vert.record.clear();
  }
  purge();
  _offset_vertices(.01, true);

  { // add another layer of extruded elements to improve mesh quality on sharp edges
    auto& elem_list = _dereferenced_elems[1];
    Int elems_sz = elem_list.size();
    new_elems.clear();
    // delete boundary connections so we can add new elements in their place
    erase_if(_bound_cons, [this](Boundary_connection& con){return con.boundary_condition() == 2*params.n_dim;});
    auto& all_elems = elements();
    #pragma omp parallel for
    for (int i_elem = 0; i_elem < all_elems.size(); ++i_elem) {
      for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) all_elems[i_elem].face_record[i_face] = -1;
      all_elems[i_elem].active_shape().is_new = false;
    }
    for (int i_elem = 0; i_elem < elems_sz; ++i_elem) {
      Element& elem = elem_list[i_elem];
      auto i_face = elem.active_shape().boundary_face();
      if (i_face != next::Mesh_blocks::no_face) {
        // undo the extra refinement level added for inside/surface elements
        Array<Int> np = elem.nominal_position();
        np[i_face/2] += math::sign(i_face%2);
        Array<int> arl = elem.tree->anisotropic_refinement_level();
        if (arl[i_face/2] > elem.refinement_level()) {
          arl[i_face/2] -= 1;
          np[i_face/2] -= !(i_face%2);
          HEXED_ASSERT(math::mod<Int>(np[i_face/2], 2) == 0, "Coordinate must be even.")
          np[i_face/2] /= 2;
        }
        Tree* t = elem.tree->graft(arl, np);
        Element& new_elem = _add_element(*t, true, i_face);
        for (int j_face = 0; j_face < 2*params.n_dim; ++j_face) new_elem.face_record[j_face] = -1;
        new_elem.active_shape().extruded_direction = i_face;
        new_elem.active_shape().for_matching = elem.active_shape().for_matching;
        new_elem.active_shape().is_new = true;
        elem.face_record[i_face] = new_elems.size();
        new_elems.push_back(&new_elem);
        HEXED_ASSERT(!elem.is_connected(i_face), "element face is already connected")
        // set the new element to be flattened on the boundary face of the old element
        for (Row_index ind(params.n_dim, 2, i_face/2); ind; ++ind) {
          int face_node = ind.i_qpoint(i_face%2);
          auto& vert0 = elem.active_shape().vertex(face_node);
          Mat<3> pos = vert0.unwarped_point();
          for (int i_node = 0; i_node < 2; ++i_node) {
            new_elem.fake_shape()->vertex(ind.i_qpoint(i_node)).set_pos(pos);
          }
          auto& vert1 = new_elem.active_shape().vertex(face_node);
          vert1.snapped_point = vert0.snapped_point;
          vert1.snapped_edge = vert0.snapped_edge;
          vert1.snapped_endpoint = vert0.snapped_endpoint;
          vert0.snapped_point = vert0.snapped_edge = vert0.snapped_endpoint = -1;
        }
        if (params.n_dim == 3) {
          auto face = new_elem.active_shape().boundary_face_3d();
          auto old_face = elem.active_shape().boundary_face_3d();
          for (int i_edge = 0; i_edge < 4; ++i_edge) {
            next::Edge* old_edge = &old_face->edge(i_edge);
            if (old_edge->glued()) old_edge = old_edge->glued_to();
            face->edge(i_edge).snapped_edge = old_edge->snapped_edge;
          }
        }
        elem.active_shape().destroy_boundary_face();
      }
    }
    auto get_i_face = [this](Element& elem)->int {
      for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) {
        if (elem.face_record[i_face] >= 0) return i_face;
      }
      return -1;
    };
    Int cons_sz = _neighbor_cons[1].size();
    Int face_refs_sz = _face_refs.size();
    for (int i_elem = 0; i_elem < elems_sz; ++i_elem) {
      Element& elem = elem_list[i_elem];
      int i_face = get_i_face(elem);
      if (i_face >= 0) {
        Element& new_elem = *new_elems[elem.face_record[i_face]];
        std::array<Element*, 2> el_arr {&new_elem, &elem};
        _connect(el_arr, {{i_face/2, i_face/2}, {!(i_face%2), bool(i_face%2)}, 0}, "old to new");
        _extrude_cons[0].emplace_back(&_neighbor_cons[1].back());
      }
    }
    for (Int i_con = 0; i_con < cons_sz; ++i_con) {
      auto& con = _neighbor_cons[1][i_con];
      std::array<Element*, 2> el_arr {nullptr, nullptr};
      for (int i_elem = 0; i_elem < 2; ++i_elem) {
        Element* elem = con.face(i_elem).element();
        if (elem) {
          int i_face = get_i_face(*elem);
          if (i_face >= 0) {
            el_arr[i_elem] = new_elems[elem->face_record[i_face]];
          }
        }
      }
      if (el_arr[0] && el_arr[1]) _connect(el_arr, con.get_direction(), "secondary neighbor replacement");
    }
    if (params.n_dim == 3) { // for 2D there will be no face refinements on the surface
      for (int i_ref = 0; i_ref < face_refs_sz; ++i_ref) {
        for (auto& ref : _face_refs[i_ref]) {
          int n_fine = params.n_vertices()/2;
          Connection_direction dir = ref.get_direction();
          auto old_elements = ref.elements();
          bool any_connected = false;
          bool all_connected = true;
          bool has_extrude = false;
          std::array<std::vector<Element*>, 2> new_elements;
          for (int i_side = 0; i_side < 2; ++i_side) {
            new_elements[i_side].resize(n_fine, nullptr);
            for (int i_elem = 0; i_elem < n_fine; ++i_elem) {
              auto& elem = *old_elements[i_side][i_elem];
              int i_face = get_i_face(elem);
              if (i_face >= 0) {
                has_extrude = true;
                new_elements[i_side][i_elem] = new_elems[elem.face_record[i_face]];
                int i_dim = i_face/2 > 3 - i_face/2 - dir.i_dim[i_side];
                int j_elem = i_elem - math::sign(math::row_coordinate(2, 2, i_dim, i_elem))*math::pow(2, 1 - i_dim);
                new_elements[i_side][j_elem] = new_elements[i_side][i_elem];
                any_connected = any_connected || new_elements[i_side][i_elem]->is_connected(dir.i_face(i_side));
                all_connected = all_connected && new_elements[i_side][i_elem]->is_connected(dir.i_face(i_side));
              }
            }
          }
          if (has_extrude) {
            HEXED_ASSERT(any_connected == all_connected,
                         "If any of the elements are already connected then they all must be.")
            if (!any_connected) _connect(new_elements, dir, "secondary hanging replacment");
          }
        }
      }
    }
    for (int i_elem = 0; i_elem < elems_sz; ++i_elem) {
      Element& elem = elem_list[i_elem];
      for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) elem.face_record[i_face] = 0;
    }
    for (Int i_elem = 0; i_elem < elem_list.size(); ++i_elem) {
      auto& elem = elem_list[i_elem];
      for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) {
        if (elem.active_shape().boundary_face() != i_face && !elem.is_connected(i_face)) {
          _connect_boundary(elem, i_face/2, i_face%2, i_face);
        }
      }
    }
    _offset_vertices(.0025, true);
  }
  purge();
  _blocks.verts();
  _blocks.boundary_verts();
  _blocks.boundary_sides();

  {
    auto faces = _blocks.faces_3d();
    #pragma omp parallel for
    for (auto& f : faces) {
      for (int i_edge = 0; i_edge < 4; ++i_edge) f.edge(i_edge).reset();
    }
    auto blocks = _blocks.boundary_sides();
    #pragma omp parallel for
    for (auto& b : blocks) b.reset();
  }
  {
    printers::info("    Post-edge-matching mesh optimization...\n");
    _optimize();
    printers::info("    done\n");
  }
  Int n_failed = 0;
  for (auto& vert : all_verts) {
    bool failed = vert.last_snap_failed();
    if (failed) {
      vert.snapped_edge = -1;
      vert.snapped_endpoint = -1;
      vert.snapped_point = -1;
      for (auto& edge : vert.edges()) {
        edge.snapped_edge = -1;
      }
    }
    n_failed += failed;
  }
  if (n_failed) {
    printers::info("    Snap-failure mitigation optimization...\n");
    _optimize();
    printers::info("    done\n");
  }
  Int n_total_failure = 0;
  for (auto& vert : all_verts) n_total_failure += vert.last_snap_failed();
  if (n_failed) {
    printers::warn.print(true, false, "  Warning: ");
    printers::warn(n_failed, " vertices could not be snapped to their target points.");
    if (n_total_failure) {
      printers::warn("  ", n_total_failure, " vertices could not be snapped to the surface at all.");
    }
    printers::warn("\n");
  }
  #pragma omp parallel for
  for (auto& vert : all_verts) vert.record.clear();

  // snap edges to the surface (regardless of dimensionality)
  #pragma omp parallel for
  for (auto& block : _blocks.boundary_sides()) block.snapping_problem = false;
  auto plain_snap = [this](next::Boundary_block& block) {
    block.reset();
    Array<double> interior {block.interior().reshaped({whatever, 3})};
    const Basis& b = block.basis();
    block.snapping_problem = false;
    int i_face = block.element()->boundary_face();
    Array<double> line_points({2, interior.shape()[0], 3});
    int block_nd = block.n_dim();
    int n_point = interior.shape()[0];
    for (int i_point = 0; i_point < n_point; ++i_point) {
      std::vector<int> coords(block_nd);
      for (int i_dim = 0; i_dim < block_nd; ++i_dim) {
        coords[i_dim] = math::row_coordinate(block_nd, b.row_size - 2, i_dim, i_point) + 1;
      }
      std::vector<int> elem_coords = block.element_coords(coords);
      line_points(1)(i_point).vector() = block.element()->point(elem_coords);
      elem_coords[i_face/2] = b.row_size - 1 - elem_coords[i_face/2];
      line_points(0)(i_point).vector() = block.element()->point(elem_coords);
    }
    Array<double> interp_coefs({n_point});
    interp_coefs = 0;
    for (int i_point = 0; i_point < n_point; ++i_point) {
      Mat<3> p0;
      p0 = line_points(0)(i_point).vector();
      Mat<3> p1;
      p1 = line_points(1)(i_point).vector();
      auto sects = surf_geom->intersections(resize(p0, params.n_dim), resize(p1, params.n_dim));
      double sect = huge;
      for (double s : sects) if (s > 0.) sect = std::min(sect, s);
      if (sect < 2.) {
        interp_coefs[i_point] = sect - 1.;
      } else {
        block.snapping_problem = true;
      }
    }
    for (int i_point = 0; i_point < n_point; ++i_point) {
      double sect = interp_coefs[i_point] + 1.;
      interior(i_point) = line_points(0)(i_point)*(1 - sect) + line_points(1)(i_point)*sect;
    }
  };

  auto edges_2d = _blocks.edges_2d();
  #pragma omp parallel for
  for (auto& edge : edges_2d) {
    plain_snap(edge);
    if (!edge.element()->acceptable_quality(_smooth_opts)) {
      edge.reset();
      edge.snapping_problem = true;
    }
  }
  auto faces_3d = _blocks.faces_3d();
  std::vector<next::Edge*> edges_3d;
  for (auto& face : faces_3d) {
    for (int i_edge = 0; i_edge < 4; ++i_edge) {
      if (!face.edge(i_edge).glued()) edges_3d.push_back(&face.edge(i_edge));
    }
  }
  std::sort(edges_3d.begin(), edges_3d.end(), [](next::Edge* edge0, next::Edge* edge1) {
    return edge0->element()->nominal_size() > edge1->element()->nominal_size();
  });
  for (next::Edge* edge : edges_3d) edge->reset();
  for (auto& face : faces_3d) face.reset();
  next::Vertex::Smooth_options minimum_options {.snap_ortho_tol = 0., .snap_edge_tol = 0.};
  #define CHECK_QUALITY \
    for (int i_elem = 0; i_elem < elem_view.size(); ++i_elem) { \
      auto& elem = elem_view[i_elem]; \
      if (!elem.active_shape().acceptable_quality(minimum_options)) { \
        visualize("default", "failed_mesh", 0.); \
        elem.active_shape().visualize("default", "bad_elem"); \
        HEXED_THROW("Unacceptable quality before surface warping.") \
      } \
    }
  CHECK_QUALITY
  for (next::Edge* edge : edges_3d) {
    if (!edge->glued()) {
      edge->reset();
      edge->snapping_problem = false;
      if (edge->snapped_edge >= 0) {
        HEXED_ASSERT(edge->snapped_edge < edges.size(), "clearly erroneous `snapped_edge` value")
        auto& geom_edge = edges[edge->snapped_edge];
        Array<double> interior = edge->interior();
        Array<double> orig_interior = interior.copy();
        int n_node = interior.shape()[0];
        for (int i_node = 0; i_node < n_node; ++i_node) {
          auto node = interior(i_node);
          auto nearest = geom_edge.arg_nearest_point(node.vector());
          node.vector() = geom_edge.point(nearest);
        }
      } else {
        plain_snap(*edge);
      }
      if (!edge->snapping_problem) {
        for (auto elem : edge->dependent_elements()) {
          auto face = elem->boundary_face_3d();
          HEXED_ASSERT(face, "Dependent element of an edge does not have a boundary face.")
          face->reset();
          if (!elem->acceptable_quality(_smooth_opts)) edge->snapping_problem = true;
        }
      }
      if (edge->snapping_problem) {
        edge->reset();
        for (auto elem : edge->dependent_elements()) elem->boundary_face_3d()->reset();
      }
    }
  }
  CHECK_QUALITY
  // snap face interiors (if 3D) to surface
  #pragma omp parallel for
  for (auto& face : faces_3d) {
    plain_snap(face);
    if (!face.element()->acceptable_quality(_smooth_opts)) {
      face.snapping_problem = true;
      face.reset();
    }
    for (int i_edge = 0; i_edge < 4; ++i_edge) {
      next::Edge* edge = &face.edge(i_edge);
      if (edge->glued()) edge = edge->glued_to();
      face.snapping_problem = face.snapping_problem || edge->snapping_problem;
    }
  }
  ++_stopwatch["update"]["fit surface"].work_units_completed;
  #pragma omp parallel for
  for (Int i_elem = 0; i_elem < elem_view.size(); ++i_elem) {
    auto& elem = elem_view[i_elem];
    if (elem.active_shape().boundary_block()) {
      elem.snapping_problem = elem.snapping_problem || elem.active_shape().boundary_block()->snapping_problem;
    }
    for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
      auto& vert = elem.active_shape().vertex(i_vert);
      elem.snapping_problem = elem.snapping_problem || vert.last_snap_failed() || vert.incompatible_snap;
    }
  }
  #pragma omp parallel for
  for (Int i_elem = 0; i_elem < elem_view.size(); ++i_elem) {
    elem_view[i_elem].active_shape().is_new = false;
    elem_view[i_elem].remember_pos();
    elem_view[i_elem].tree->set_status(1);
  }
  // remember edge positions in case the edges they're glued to get sent to other ranks
  #pragma omp parallel for
  for (auto& face : faces_3d) {
    for (int i_edge = 0; i_edge < 4; ++i_edge) {
      auto& edge = face.edge(i_edge);
      if (edge.glued()) edge.set_points(edge.points());
    }
  }
  {
    auto new_all_verts = _blocks.verts();
    #pragma omp parallel for
    for (auto& vert : new_all_verts) {
      vert.remove_size_constraints();
      vert.wall_distance = (vert.point({}) - resize(surf_geom->nearest_point(vert.point({})).point(), 3)).norm();
    }
  }
  for (int i_elem = 0; i_elem < elem_view.size(); ++i_elem) {
    auto& elem = elem_view[i_elem];
    if (!elem.active_shape().acceptable_quality(minimum_options)) {
      visualize("default", "failed_mesh", 0.);
      elem.active_shape().visualize("default", "bad_elem");
      HEXED_THROW("Unacceptable quality after surface warping.")
    }
  }
  _container.update_indices();
}

std::function<Mat<3>(Mat<3>)> Accessible_mesh::_make_snap_function(next::Vertex* vert) {
  Stopwatch_tree& sw = _stopwatch["update"]["fit surface"]["optimization"]["relaxation"]["nearest point"];
  return [vert, &sw, this](Mat<3> p)->Mat<3>{
    Stopwatch_tree::Thread_starter starter(sw, 1);
    p = _get_snapping_target(*vert, p, true);
    return p;
  };
}

void Accessible_mesh::_relax(std::vector<next::Vertex*>& mobile_verts, std::function<bool()> stop,
                             next::Vertex::Smooth_options opts) {
  Stopwatch_tree::Starter sw_relax(_stopwatch["update"]["fit surface"]["optimization"]["relaxation"]);
  #pragma omp parallel for
  for (next::Vertex* vert : mobile_verts) {
    vert->init_improve();
  }
  #pragma omp parallel for
  for (next::Vertex* vert : mobile_verts) {
    vert->compute_gradient(_make_snap_function(vert), opts);
  }
  for (int subsweep = 0;; ++subsweep) {
    HEXED_ASSERT(subsweep < 100, "Failed to find an update that improves quality.")
    for (bool updated_neighbors : {false, true}) {
      for (bool done = false; !done;) {
        #pragma omp parallel for
        for (next::Vertex* vert : mobile_verts) {
          vert->compute_improve(_make_snap_function(vert), opts);
        }
        done = true;
        #pragma omp parallel for reduction(&&:done)
        for (next::Vertex* vert : mobile_verts) {
          // can't combine these because of short-circuit evaluation
          bool d = vert->check_improve(updated_neighbors, opts);
          done = done && d;
        }
      }
    }
    if (stop()) break;
    for (next::Vertex* vert : mobile_verts) vert->force_continue_improve();
  }
  _stopwatch["update"]["fit surface"]["optimization"]["relaxation"].work_units_completed += mobile_verts.size();
}

void Accessible_mesh::_optimize() {
  Stopwatch_tree::Starter sw_opt(_stopwatch["update"]["fit surface"]["optimization"]);
  auto verts = _blocks.verts();
  auto bverts = _blocks.boundary_verts();
  auto edges = surf_geom->edges();
  // determine which vertices are on extremal boundaries
  #pragma omp parallel for
  for (auto& vert : verts) {
    vert.record.resize(2*params.n_dim + 1);
    for (int i = 0; i < 2*params.n_dim + 1; ++i) vert.record[i] = 0;
  }
  #pragma omp parallel for
  for (auto& con : _bound_cons) {
    int bc_sn = con.boundary_condition();
    if (bc_sn < 2*params.n_dim + 1) {
      Connection_direction dir{{con.inside().i_dim(), con.inside().i_dim()},
                               {(bool)con.inside().sign(), !con.inside().sign()}};
      std::vector<int> inds = vertex_inds(params.n_dim, dir)[0];
      for (int i_vert : inds) {
        Element* elem = con.inside().element();
        HEXED_ASSERT(elem, "Element is null.")
        #pragma omp atomic write
        elem->active_shape().vertex(i_vert).record[bc_sn] = 1;
      }
    }
  }
  // boundary connections haven't been formed yet, so we have to do this manually
  #pragma omp parallel for
  for (auto& vert : bverts) {
    vert.record[2*params.n_dim] = 1;
  }
  std::vector<next::Vertex*> mobile_verts;
  for (auto& vert : verts) if (vert.mobile()) mobile_verts.push_back(&vert);
  // randomize the order of vertices to reduce the probability that one thread gets all the most expensive ones
  std::shuffle(mobile_verts.begin(), mobile_verts.end(), math::global_random_generator);
  Int snaps_failed = mobile_verts.size();
  double total_dist = 0;
  Stopwatch watch;
  watch.start();
  double last_time = 0;
  std::string message;
  auto& def_elems = _dereferenced_elems[1];
  double objective = 0;
  {
    Stopwatch_tree::Starter sw_relax(_stopwatch["update"]["fit surface"]["optimization"]["relaxation"]);
    #pragma omp parallel for reduction(+:objective)
    for (int i_elem = 0; i_elem < def_elems.size(); ++i_elem) {
      auto obj = next::Vertex::objective(def_elems[i_elem].active_shape(), _smooth_opts);
      objective += obj.objective;
    }
  }
  double starting_objective = objective;
  double old_objective;
  for (Int i_relax = 0, last_failed_iter = 0; i_relax < 300; ++i_relax) {
    old_objective = objective;
    //visualize("default", "elem_mesh" + to_string(i_relax), (double)i_relax);
    auto stop = [&]()->bool {
      objective = 0;
      #pragma omp parallel for reduction(+:objective)
      for (int i_elem = 0; i_elem < def_elems.size(); ++i_elem) {
        HEXED_ASSERT(!def_elems[i_elem].active_shape().glued(), "Active shape should never be glued.")
        auto obj = next::Vertex::objective(def_elems[i_elem].active_shape(), _smooth_opts);
        objective += obj.objective;
      }
      return objective < old_objective;
    };
    _relax(mobile_verts, stop, _smooth_opts);
    double total_improve_iters = 0;
    int max_improve_iters = 0;
    #pragma omp parallel for reduction(+:total_improve_iters) reduction(max:max_improve_iters)
    for (auto& vert : verts) {
      total_improve_iters += vert.last_improve_iters();
      max_improve_iters = std::max(max_improve_iters, vert.last_improve_iters());
    }
    #pragma omp parallel for
    for (next::Vertex* vert : mobile_verts) {
      vert->init_snap(_make_snap_function(vert));
    }
    for (bool updated_neighbors : {false, true}) {
      for (bool done = false; !done;) {
        #pragma omp parallel for
        for (next::Vertex* vert : mobile_verts) vert->compute_snap();
        done = true;
        snaps_failed = 0;
        total_dist = 0;
        #pragma omp parallel for reduction(&&:done) reduction(+:snaps_failed,total_dist)
        for (next::Vertex* vert : mobile_verts) {
          // can't combine these because of short-circuit evaluation
          auto result = vert->check_snap(updated_neighbors, _smooth_opts);
          done = done && result.done;
          snaps_failed += result.failed;
          total_dist += result.distance;
        }
      }
    }
    double total_snap_iters = 0;
    int max_snap_iters = 0;
    #pragma omp parallel for reduction(+:total_snap_iters) reduction(max:max_snap_iters)
    for (auto& vert : verts) {
      total_snap_iters += vert.last_improve_iters();
      max_snap_iters = std::max(max_snap_iters, vert.last_improve_iters());
    }
    {
      Stopwatch_tree::Starter sw_assess(_stopwatch["update"]["fit surface"]["optimization"]["relaxation"]);
      objective = 0;
      #pragma omp parallel for reduction(+:objective)
      for (int i_elem = 0; i_elem < def_elems.size(); ++i_elem) {
        auto obj = next::Vertex::objective(def_elems[i_elem].active_shape(), _smooth_opts);
        objective += obj.objective;
      }
      _stopwatch["update"]["fit surface"]["optimization"]["relaxation"].work_units_completed += verts.size();
    }
    message = format_str(
      800,
      "     "
      " Iter = %4li;"
      " Quality (value|diff) = %.5e|%+.5e;"
      " Snaps failed = %li;"
      " Dist from surface = %.5e;"
      " Backtracking iters (avg|max) = %.3e|%i improve + %.3e|%i snap;"
      , i_relax, objective, objective - starting_objective, snaps_failed, total_dist
      , total_improve_iters/mobile_verts.size(), max_improve_iters
      , total_snap_iters/mobile_verts.size(), max_snap_iters
    );
    if (watch.time() > last_time) {
      last_time += .1;
      printers::info.print(false, true, message);
    }
    if (snaps_failed) last_failed_iter = i_relax;
    if (i_relax >= last_failed_iter + 50) break;
  }
  printers::info.print(false, true, message);
  printers::info("\n");
  ++_stopwatch["update"]["fit surface"]["optimization"].work_units_completed;
}

Storage_params incr_res_cache(Storage_params params) {
  params.n_stage += 1;
  return params;
}

Accessible_mesh::Accessible_mesh(Storage_params params_arg, Turbulence_model turb)
: params{params_arg}
, _def_params(incr_res_cache(params_arg))
, n_vert{math::pow(2, params.n_dim)}
, _dereferenced_elems{_elements[0], _elements[1]}
, elems{_dereferenced_elems[0], _dereferenced_elems[1]}
, kernel_elems{elems}
, _has_surface{false}
, _container(params.n_dim)
, _tree{nullptr}
, _mask_levels{0}
, _basis(params.row_size)
, _blocks(params.n_dim, _basis)
, _n_verts{0}
, _stopwatch("mesh")
, _turb{turb}
, _is_distributed{false}
, buffer_dist{std::sqrt(params.n_dim)/2} // if you're getting snapping problems, try multiplying this by 2
{
  _stopwatch.emplace("adapt", "adaptation");
  _stopwatch["adapt"].emplace("plan", "adaptation");
  _stopwatch["adapt"].emplace("execute", "adaptation");
  _stopwatch["adapt"]["plan"].emplace("smooth", "cycles");
  _stopwatch["adapt"]["plan"].emplace("criteria", "(element*evaluation)");
  _stopwatch["adapt"]["plan"].emplace("reduction", "reduction");
  _stopwatch.emplace("update", "update");
  _stopwatch["update"].emplace("refinement", "refinement");
  _stopwatch["update"].emplace("extrusion", "extrusion");
  _stopwatch["update"].emplace("fit surface", "fit");
  _stopwatch["update"]["fit surface"].emplace("optimization", "optimization");
  _stopwatch["update"]["fit surface"]["optimization"].emplace("relaxation", "vertex update");
  Stopwatch_tree& opt_sw = _stopwatch["update"]["fit surface"]["optimization"]["relaxation"];
  opt_sw.emplace("objective", "element evaluation", false);
  opt_sw.emplace("nearest point", "point projection", false);
  _smooth_opts.stopwatch = &opt_sw["objective"];
  _stopwatch["update"]["fit surface"]["optimization"].emplace("assessment", "vertex assessment");
  _stopwatch.work_units_completed = 1;
}

Accessible_mesh::~Accessible_mesh() {}

double Accessible_mesh::root_size() const {
  HEXED_ASSERT(_tree, "`add_tree` must be called before `root_size`.")
  return _tree->nominal_size();
}

bool Accessible_mesh::is_distributed() const {return _is_distributed;}

Element& Accessible_mesh::_add_element(Tree& t, bool is_deformed, int surface_face) {
  Storage_params p = is_deformed ? _def_params : params;
  _elements[is_deformed].push_back(std::make_unique<Element>(p, t, is_deformed));
  Element& elem = *_elements[is_deformed].back();
  elem.create_shape(_blocks, surface_face);
  if (is_deformed) elem.create_fake(_blocks);
  return elem;
}

bool Accessible_mesh::_connect_faces(std::vector<Mortal_ptr<Face>>& faces, Connection_direction dir,
                                     std::string context) {
  context = "[" + context + "]";
  int nd = params.n_dim;
  int nv = params.n_vertices();
  HEXED_ASSERT(Int(faces.size()) == nv, "wrong number of faces " + context)
  auto pred = [context](auto& f){
    HEXED_ASSERT(f, "face is null " + context)
    return f->connected();
  };
  bool any_faces_connected = std::any_of(faces.begin(), faces.end(), pred);
  bool all_faces_connected = std::all_of(faces.begin(), faces.end(), pred);
  if (any_faces_connected != all_faces_connected) {
    for (int i_side = 0; i_side < 2; ++i_side) {
      for (int i_face = 0; i_face < nv/2; ++i_face) {
        Face& f = *faces[i_side*nv/2 + i_face];
        printers::error("Face ", i_side, i_face, " ", f.connection_descript(), " ");
        Element* elem = f.find_element();
        printers::error(elem);
        if (f.neighbor_connection()) printers::error(" ", f.neighbor_connection()->opposite_face(f).find_element());
        printers::error("\n");
        if (elem) elem->shape().visualize("default", str_cat("connect_faces_bad_elem", i_side, i_face));
      }
    }
    HEXED_THROW("Some faces are connected, but not all. " + context)
  }
  if (all_faces_connected) return false;
  _face_refs.emplace_back();
  std::vector<int> fvi {face_vertex_inds(nd, dir)};
  Array<int> permute_inds({2, nv/2});
  for (int i_face = 0; i_face < nv/2; ++i_face) {
    permute_inds(0)[i_face] = fvi[i_face];
    permute_inds(1)[fvi[i_face]] = i_face;
  }
  for (bool changed = true; changed;) {
    changed = false;
    for (int i_side = 0; i_side < 2; ++i_side) {
      for (int i_face = 0; i_face < nv/2; ++i_face) {
        Mortal_ptr<Face> face(faces[i_side*nv/2 + i_face].get());
        for (int i_dim = 0; i_dim < nd - 1; ++i_dim) {
          bool needs_ref = true;
          for (int j_face = 0; j_face < nv/2; ++j_face) {
            int coord = math::row_coordinate(nd - 1, 2, i_dim, j_face);
            int k_face = j_face - math::sign(coord)*math::stride(nd - 1, 2, i_dim);
            Face* f00 = faces[i_side*nv/2 + j_face].get();
            Face* f01 = faces[i_side*nv/2 + k_face].get();
            Face* f10 = faces[(!i_side)*nv/2 + permute_inds(i_side)[j_face]].get();
            Face* f11 = faces[(!i_side)*nv/2 + permute_inds(i_side)[k_face]].get();
            needs_ref = needs_ref && (f00 != face.get() || (f00 == f01 && f10 != f11));
          }
          if (needs_ref) {
            changed = true;
            _face_refs.back().emplace_back(*face, i_dim);
            for (int j_face = 0; j_face < nv/2; ++j_face) {
              auto& f = faces[i_side*nv/2 + j_face];
              if (f == face) f.set(_face_refs.back().back().fine()[math::row_coordinate(nd - 1, 2, i_dim, j_face)]);
            }
            break;
          }
        }
      }
    }
  }
  if (_face_refs.back().empty()) _face_refs.pop_back();
  std::set<Face*> face_check [2];
  for (int i_side = 0; i_side < 2; ++i_side) {
    for (int i_face = 0; i_face < nv/2; ++i_face) {
      face_check[i_side].insert(faces[i_side*nv/2 + i_face].get());
    }
  }
  HEXED_ASSERT(face_check[0].size() == face_check[1].size(), "Number of unique_faces is not the same.")
  for (int i_face = 0; i_face < nv/2; ++i_face) {
    bool already_connected = false;
    for (int j_face = 0; j_face < i_face; ++j_face) {
      already_connected = already_connected || faces[j_face].get() == faces[i_face].get();
    }
    if (!already_connected) {
      std::array<Face*, 2> face_arr {faces[i_face].get(), faces[nv/2 + fvi[i_face]].get()};
      bool is_deformed = face_arr[0]->is_deformed() && face_arr[1]->is_deformed();
      if (!is_deformed) {
        HEXED_ASSERT(dir.i_dim[0] == dir.i_dim[1] && dir.face_sign[0] != dir.face_sign[1] && dir.rotate == 0,
                     str_cat("Invalid direction [", dir, "] for Cartesian connection. ", context))
        if (!face_arr[0]->sign()) std::swap(face_arr[0], face_arr[1]);
      }
      HEXED_ASSERT(face_arr[0]->connected() == face_arr[1]->connected(),
                   "Exactly one of the faces is already connected. " + context)
      if (!face_arr[0]->connected()) {
        _neighbor_cons[is_deformed].emplace_back(faces[0]->storage_params(), face_arr, dir.rotate);
      }
    }
  }
  return true;
}

void Accessible_mesh::_connect(std::array<std::vector<Element*>, 2> elems,
                               Connection_direction dir, std::string context) {
  context = "[" + context + "]";
  int nv = params.n_vertices();
  std::vector<Mortal_ptr<Face>> faces;
  std::array<std::vector<next::Element_shape*>, 2> shapes;
  std::array<std::vector<next::Element_shape*>, 2> active_shapes;
  bool shared_fake = false;
  bool all_trees_connected = true;
  for (int i_side = 0; i_side < 2; ++i_side) {
    HEXED_ASSERT(Int(elems[i_side].size()) == nv/2, "wrong number of element pointers " + context)
    for (int i_elem = 0; i_elem < nv/2; ++i_elem) {
      HEXED_ASSERT(elems[i_side][i_elem], "null element " + context)
      faces.emplace_back(&elems[i_side][i_elem]->face(dir.i_face(i_side)));
      shapes[i_side].push_back(&elems[i_side][i_elem]->shape());
      active_shapes[i_side].push_back(&elems[i_side][i_elem]->active_shape());
      shared_fake = shared_fake || elems[i_side][i_elem]->shared_fake();
      auto search_dir = Tree::get_direction(dir.i_face(i_side), params.n_dim);
      bool connected = exists(elems[i_side][i_elem]->tree.value().info().find_neighbor(search_dir).address());
      all_trees_connected = all_trees_connected && connected;
    }
  }
  bool connected = false;
  #define TRY_CONNECT(code) \
  try { \
    code; \
  } catch (const assert::Internal_error& e) { \
    printers::error("Bad connection dir: ", dir, "\n"); \
    for (int i_side = 0; i_side < 2; ++i_side) { \
      for (int i_elem = 0; i_elem < nv/2; ++i_elem) { \
        elems[i_side][i_elem]->shape().visualize("default", str_cat("bad_elem", i_side, i_elem)); \
      } \
    } \
    throw e; \
  }
  TRY_CONNECT((connected = _connect_faces(faces, dir, context + "[connect elements]")))
  // the order of the following two line is important to make sure that true vertices are glued to true shapes
  if (connected && !is_distributed()) {
    if (!shared_fake) TRY_CONNECT((next::Element_shape::connect(active_shapes, dir)))
    TRY_CONNECT((next::Element_shape::connect(shapes, dir)))
    if (!all_trees_connected) {
      std::array<std::vector<Tree*>, 2> trees;
      for (int i_side = 0; i_side < 2; ++i_side) {
        for (Element* elem : elems[i_side]) trees[i_side].push_back(elem->tree.get());
      }
      TRY_CONNECT((_tree->connect(trees, dir)))
    }
  }
  #undef TRY_CONNECT
}

void Accessible_mesh::_connect(std::array<Element*, 2> el_ar, Connection_direction direction, std::string context) {
  int n_fine = params.n_vertices()/2;
  std::array<std::vector<Element*>, 2> full_arr {std::vector<Element*>(n_fine, el_ar[0]),
                                                 std::vector<Element*>(n_fine, el_ar[1])};
  _connect(full_arr, direction, context);
}

void Accessible_mesh::_connect(Element* coarse, std::vector<Element*> fine,
                               Connection_direction dir, std::array<bool, 2> stretch, std::string context) {
  int nv = params.n_vertices()/2;
  std::array<std::vector<Element*>, 2> elems;
  elems[0].resize(nv, coarse);
  for (int i = 0; i < 1 + stretch[0]; ++i) {
    for (Element* elem : fine) {
      for (int j = 0; j < 1 + stretch[1]; ++j) {
        elems[1].push_back(elem);
      }
    }
  }
  _connect(elems, dir, context);
}

void Accessible_mesh::_connect_boundary(Element& elem, int i_dim, int face_sign, int bc_serial_n) {
  HEXED_ASSERT(bc_serial_n < int(bound_conds.size()), "demand for non-existent `Boundary_condition`");
  Face& face = elem.face(2*i_dim + face_sign);
  HEXED_ASSERT(!face.connected(), "Face is already connected.")
  _bound_cons.emplace_back(face, bc_serial_n, bound_conds[bc_serial_n]->n_prescribed(params.n_dim));
}


next::Sequence<Neighbor_connection&> Accessible_mesh::neighbor_connections(bool is_deformed) {
  return next::Sequence<Neighbor_connection&>::vector_view(_neighbor_cons[is_deformed]);
}

next::Sequence<std::vector<Face_refinement>&> Accessible_mesh::face_refinements() {
  return next::Sequence<std::vector<Face_refinement>&>::vector_view(_face_refs);
}

//! \cond helper classes and functions for Accessible_mesh::extrude
struct Empty_face {
  Element& elem;
  int i_dim;
  int face_sign;
};
struct Connection_plan {
  int ref_level;
  std::array<Int, 2> elem_indices;
  Connection_direction dir;
};
struct Refined_connection_plan {
  int coarse_ref;
  Int coarse_index;
  std::vector<Int> fine_indices;
  Connection_direction dir;
  std::array<bool, 2> stretch;
};
bool aligned_same_dim(Connection_direction dir, std::array<Int, 2> extrude_dim) {
  return (dir.i_dim[0] == dir.i_dim[1]) && (dir.face_sign[0] != dir.face_sign[1])
         && (extrude_dim[0] == extrude_dim[1]);
}
bool aligned_different_dim(Connection_direction dir, std::array<Int, 2> extrude_dim) {
  return (dir.i_dim[0] == extrude_dim[1]) && (dir.i_dim[1] == extrude_dim[0]);
}
//! \endcond

void request_connection(Element& elem, int n_dim, int i_dim, bool i_sign, int j_dim, bool j_sign) {
  // record data at vertex which is on the face to be connected, on the face which was extruded from,
  // and if applicable has the minimum index to satisfy the above consitions.
  int i_vert =   j_sign*math::pow(2, n_dim - 1 - j_dim)
               + (1 - i_sign)*math::pow(2, n_dim - 1 - i_dim);
  auto& record = elem.shape().vertex(i_vert).record;
  // which element it is
  record.push_back(elem.refinement_level());
  record.push_back(elem.record); // `elem.record` = serial number
  // which face needs to be connected
  record.push_back(2*j_dim + j_sign);
  // extrusion direction for deciding which face connections are valid
  record.push_back(2*i_dim + i_sign);
}

void Accessible_mesh::extrude(bool collapse, bool force) {
  if (!_has_surface) return;
  printers::log("start extrude\n");
  Stopwatch_tree::Starter sw_extrude(_stopwatch["update"]["extrusion"]);
  const int nd = params.n_dim;
  { // initialize vertex records to empty
    auto verts = _blocks.verts();
    for (Int i_vert = 0; i_vert < verts.size(); ++i_vert) {
      verts[i_vert].record.clear();
    }
  }
  {
    auto verts = _blocks.verts();
    for (Int i_vert = 0; i_vert < verts.size(); ++i_vert) {
      HEXED_ASSERT(verts[i_vert].record.size()%4 == 0, "vertex has wrong number of records");
    }
  }

  // decide which faces to extrude from
  std::vector<Empty_face> empty_faces;
  auto& elems = _dereferenced_elems[1];
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    if (!elems[i_elem].is_extruded() || (!_tree || force)) {
      for (int i_dim = 0; i_dim < nd; ++i_dim) {
        for (int face_sign = 0; face_sign < 2; ++face_sign) {
          const int i_face = 2*i_dim + face_sign;
          auto& elem {elems[i_elem]};
          if (!elem.is_connected(i_face)) empty_faces.push_back({elem, i_dim, face_sign});
        }
      }
    }
  }
  // create extruded elements
  const int n_record = 4;
  std::vector<Element*> new_elems;
  for (auto face : empty_faces) {
    auto nom_pos = face.elem.nominal_position();
    nom_pos[face.i_dim] += 2*face.face_sign - 1;
    Tree* t = face.elem.tree->graft(face.elem.tree->anisotropic_refinement_level(), nom_pos);
    auto& elem = _add_element(*t, true, 2*face.i_dim + face.face_sign);
    Connection_direction dir {{face.i_dim, face.i_dim}, {!face.face_sign, bool(face.face_sign)}};
    elem.record = new_elems.size();
    new_elems.push_back(&elem);
    elem.needs_snapping = !force;
    elem.fake_shape()->extruded_direction = 2*face.i_dim + face.face_sign;
    std::array<Element*, 2> el_arr {&elem, &face.elem};
    _connect(el_arr, dir);
    _extrude_cons[2].emplace_back(&_neighbor_cons[1].back());
    for (int j_dim = face.i_dim + 1; j_dim%nd != face.i_dim; ++j_dim) {
      j_dim = j_dim%nd;
      for (int face_sign = 0; face_sign < 2; ++face_sign) {
        auto& f = face.elem.face(2*j_dim + face_sign);
        bool connected_boundary = false;
        if (f.neighbor_connection()) {
          if (f.neighbor_connection()->opposite_face(f).boundary_connection()) {
            int bc_sn = f.neighbor_connection()->opposite_face(f).boundary_connection()->boundary_condition();
            _connect_boundary(elem, j_dim, face_sign, bc_sn);
            connected_boundary = true;
          }
        }
        // record the faces that still need to be connected
        // at a vertex which is guaranteed to be shared with prospective neighbors
        if (!connected_boundary) request_connection(elem, nd, face.i_dim, face.face_sign, j_dim, face_sign);
      }
    }
  }
  {
    auto verts = _blocks.verts();
    for (int i_vert = 0; i_vert < verts.size(); ++i_vert) {
      HEXED_ASSERT(verts[i_vert].record.size()%4 == 0, "vertex has wrong number of records");
    }
  }

  // plan connections to make (don't make them yet, because that could result in `eat`ing vertices which have not been visited,
  // and ultimately dereferencing null pointers)
  std::vector<Connection_plan> con_plans;
  std::vector<Refined_connection_plan> ref_con_plans;

  #define VERTEX_LOOP(code) \
    /* connections without hanging nodes */ \
    for (int i_vert = 0; i_vert < verts.size(); ++i_vert) { \
      auto& vert {verts[i_vert]}; \
      /* first make connections where dimension matches and then make connections among differing dimensions.
         This order prevents incorrect connections where both same-dimension and different-dimension candidates
         are available. */ \
      for (bool (*aligned)(Connection_direction, std::array<Int, 2>) \
           : {&aligned_same_dim, &aligned_different_dim}) { \
        /* iterate through every possible pair of records created by an extruded elements above */ \
        for (int i_record = 0; i_record < int(vert.record.size()); i_record += n_record) { \
          for (int j_record = i_record + n_record; j_record < int(vert.record.size()); j_record += n_record) { \
            int ref_level = vert.record[i_record]; \
            Connection_direction dir{{ int(vert.record[i_record + 2]/2),  int(vert.record[j_record + 2]/2)}, \
                                     {bool(vert.record[i_record + 2]%2), bool(vert.record[j_record + 2]%2)}}; \
            /* only connect elements that are suitably positioned. */ \
            /* This prevents incorrect connections at places like a 3D corner where there are many (incorrect) candidates available */ \
            if (aligned(dir, {vert.record[i_record + 3]/2, vert.record[j_record + 3]/2})) { \
              code \
            } \
          } \
        } \
      } \
    } \

  #define CONNECT_SAME_CONFORMING \
    if (vert.record[j_record] == ref_level) { \
      std::array<Int, 2> inds {vert.record[i_record + 1], vert.record[j_record + 1]}; \
      con_plans.push_back({ref_level, inds, dir}); /* add prospective connection */ \
      /* erase unconnected face record to prevent duplicate connections */ \
      vert.record.erase(vert.record.begin() + j_record, vert.record.begin() + j_record + n_record); \
      vert.record.erase(vert.record.begin() + i_record, vert.record.begin() + i_record + n_record); \
      i_record -= n_record; /* move index to account for erased elements */ \
      break; /* since we found a match, we can move on to the next `i_record` */ \
    } \

  #define CONNECT_HANGING \
    if (vert.record[j_record] != ref_level) { \
      if (std::abs(vert.record[j_record] - ref_level) != 1) { \
        HEXED_THROW("Ref levels of neighboring extrusion faces differ by > 1.") \
      } \
      int which_fine = vert.record[j_record] > vert.record[i_record]; \
      int rec [] {i_record, j_record}; \
      /* ref_level, inds, i_face, extrude_dim */ \
      std::vector<Int> inds(n_vert/4); \
      Int* vert_rec = vert.record.data() + rec[which_fine]; \
      inds[0] = vert_rec[1]; \
      int stretch_dim = 0; \
      int face_dim = vert_rec[2]/2; \
      int face_sign = vert_rec[2]%2; \
      int extr_dim = vert_rec[3]/2; \
      int extr_sign = vert_rec[3]%2; \
      if (nd == 3) { \
        auto& elem = *new_elems[inds[0]]; \
        int free_dim = 3 - face_dim - extr_dim; \
        int iv = face_sign*math::pow(2, nd - 1 - face_dim) \
                 + (1 - extr_sign)*math::pow(2, nd - 1 - extr_dim) \
                 + math::pow(2, nd - 1 - free_dim); \
        next::Vertex& fine_vert = elem.shape().vertex(iv); \
        /* vertex should have exactly one record */ \
        HEXED_ASSERT(fine_vert.record.size() == n_record, \
                     format_str(1000, "`fine_vert.record.size() == %li != n_record == %li` (position = [%e, %e, %e])", \
                                fine_vert.record.size(), n_record, \
                                fine_vert.point({})[0], fine_vert.point({})[1], fine_vert.point({})[2]).c_str()); \
        inds[1] = fine_vert.record[1]; \
        stretch_dim = extr_dim > free_dim; \
        fine_vert.record.erase(fine_vert.record.begin(), fine_vert.record.begin() + n_record); \
      } \
      std::array<bool, 2> stretch {false, false}; \
      stretch[stretch_dim] = true; \
      Int* coarse_rec = vert.record.data() + rec[!which_fine]; \
      ref_con_plans.push_back({(int)coarse_rec[0], coarse_rec[1], inds, \
                               {{(int)coarse_rec[2]/2, face_dim}, \
                                {bool(coarse_rec[2]%2), bool(face_sign)}}, stretch}); \
      /* erase unconnected face record to prevent duplicate connections */ \
      vert.record.erase(vert.record.begin() + j_record, vert.record.begin() + j_record + n_record); \
      vert.record.erase(vert.record.begin() + i_record, vert.record.begin() + i_record + n_record); \
      i_record -= n_record; /* move index to account for erased elements */ \
      break; /* since we found a match, we can move on to the next `i_record` */ \
    } \

  {
    auto verts = _blocks.verts();
    VERTEX_LOOP(CONNECT_SAME_CONFORMING)
    VERTEX_LOOP(CONNECT_HANGING)
  }
  // create the planned connections
  for (auto con_plan : con_plans) {
    _connect({new_elems[con_plan.elem_indices[0]], new_elems[con_plan.elem_indices[1]]}, con_plan.dir);
  }
  for (auto ref_plan : ref_con_plans) {
    std::vector<Element*> fine;
    for (int i_fine = 0; i_fine < (int)ref_plan.fine_indices.size(); ++i_fine) {
      fine.push_back(new_elems[ref_plan.fine_indices[i_fine]]);
    }
    _connect(new_elems[ref_plan.coarse_index], fine, ref_plan.dir, ref_plan.stretch);
  }
  con_plans.clear();
  {
    auto verts = _blocks.verts(); // note: need to rebuild vertex vector because face connections above have `eat`en vertices
    VERTEX_LOOP(CONNECT_SAME_CONFORMING)
    for (int i_vert = 0; i_vert < verts.size(); ++i_vert) {
      HEXED_ASSERT(verts[i_vert].record.empty(), str_cat("Vertex detected with ",
                                                         Int(verts[i_vert].record.size()/n_record),
                                                         " unprocessed connection requests."))
    }
  }
  for (auto con_plan : con_plans) {
    _connect({new_elems[con_plan.elem_indices[0]], new_elems[con_plan.elem_indices[1]]}, con_plan.dir);
  }
  auto verts = _blocks.verts();
  _n_verts = verts.size();
  #pragma omp parallel for
  for (auto& vert : verts) {
    vert.wall_distance = (vert.point({}) - resize(surf_geom->nearest_point(vert.point({})).point(), 3)).norm();
  }
  #pragma omp parallel for
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    elems[i_elem].record = 0;
  }
  ++_stopwatch["update"]["extrusion"].work_units_completed;
  printers::log("end extrude\n");
}

void Accessible_mesh::connect_rest(int bc_sn) {
  auto& elems = elements();
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& elem = elems[i_elem];
    for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) {
      if (!elem.is_connected(i_face)) _connect_boundary(elem, i_face/2, i_face%2, bc_sn);
    }
  }
}

void Accessible_mesh::add_tree(std::vector<std::shared_ptr<Flow_bc>> extremal_bcs, double root_size, Mat<> origin) {
  HEXED_ASSERT(!_tree, "Each `Mesh` may only contain one tree.")
  HEXED_ASSERT(int(extremal_bcs.size()) == 2*params.n_dim, "`extremal_bcs` has wrong number of elements.")
  bound_conds = extremal_bcs;
  _tree = &_container.create(root_size, origin);
  _container.update_indices();
  auto& elem = _add_element(*_tree, false);
  for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
    for (int sign = 0; sign < 2; ++sign) {
      _connect_boundary(elem, i_dim, sign, 2*i_dim + sign);
    }
  }
  _n_verts = _blocks.verts().size();
}

void Accessible_mesh::set_supporting_bcs(std::vector<std::shared_ptr<Flow_bc>> bcs) {
  HEXED_ASSERT(world_rank() > 0, "`set_supporting_bcs` is only for meshes on a supporting process.")
  HEXED_ASSERT(!_tree, "Supporting processes shouldn't have a tree.")
  bound_conds = bcs;
}

bool Accessible_mesh::intersects_surface(Tree* t) {
  if (!_has_surface) return false;
  return !surf_geom->nearest_point(t->center(), buffer_dist*t->nominal_size()).empty();
}

bool Accessible_mesh::is_surface(Tree* t) {
  return t->get_status() == 0;
}

void Accessible_mesh::set_geometry(std::shared_ptr<Surface_geom> geometry) {
  surf_geom = geometry;
}

void Accessible_mesh::set_surface(std::shared_ptr<Flow_bc> surface_bc,
                                  Eigen::VectorXd flood_fill_start) {
  if (world_rank() == 0) printers::info("  Incorporating surface geometry...\n");
  // take ownership of the surface geometries (do this first to avoid memory leak)
  HEXED_ASSERT(surf_geom, "No surface geometry has been added (use `set_geometry`)")
  bound_conds.push_back(surface_bc);
  _has_surface = true;
  if (!_tree) return;
  // identify surface elements
  auto& elems = elements();
  {
    if (world_rank() == 0) printers::info("    Determining inside/outside...");
    #pragma omp parallel for
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      auto& elem = elems[i_elem];
      if (elem.tree) {
        if (intersects_surface(elem.tree.get())) {
          elem.tree->set_status(0);
        } else {
          elem.tree->set_status(Tree::unprocessed);
        }
      }
    }
      // pefrorm flood fill
    Tree* leaf = _tree->find_leaf(flood_fill_start);
    HEXED_ASSERT(leaf, "Flood fill start location is not inside the domain.")
    leaf->flood_fill(1);
    // delete stuff
    #pragma omp parallel for
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      auto& elem = elems[i_elem];
      elem.record = 0;
      if (elem.tree) if (elem.tree->get_status() != 1) elem.record = 2;
    }
    if (world_rank() == 0) printers::info(" done.\n");
  }
  delete_bad_extrusions();
  deform();
  purge();
  _container.update_indices();
  connect_new();
  extrude(true);
  connect_rest(2*params.n_dim);
  _fit_surface();
  purge();
  _container.update_indices();
  connect_rest(2*params.n_dim);
  _n_verts = _blocks.verts().size();
  if (world_rank() == 0) printers::info("  done.\n");
}

// forms connections for new tree elements of type `element_t` starting with the `starting_at`th one
void Accessible_mesh::connect_new() {
  printers::log("start connect new\n");
  for (bool is_def : {0, 1}) _neighbor_cons[is_def].clear();
  _face_refs.clear();
  _bound_cons.clear();
  _remote_faces.clear();
  std::vector<Tree::Connection_neighbors> remote_con_plans;
  std::vector<Tree::Connection_neighbors> local_con_plans;
  int max_face_ref_level = 0;
  std::map<int, Int> n_remote;

  bool bad = false;
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& t = *elems[i_elem].tree;
    for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) {
      auto t_info = t.info();
      if (t_info.find_neighbor(i_face)) {
        Tree::Connection_neighbors neighbs;
        try {
          neighbs = t_info.find_connection_neighbors(i_face);
        } catch (const assert::Exception& e) {
          t_info.visualize("default", str_cat("bad_tree_rank", world_rank(), "index", t_info->element_index()));
          printers::error(e.message(), "\ni_face = ", i_face);
          auto neighb_vec = t_info.find_neighbors(i_face);
          for (int i_neighb = 0; i_neighb < int(neighb_vec.size()); ++i_neighb) {
            auto& n = neighb_vec[i_neighb];
            printers::info("elem index: ", n->element_index(), " ", n->coords(), "\n");
            n.visualize("default", str_cat("bad_neighbor_rank", world_rank(), "_n", i_neighb));
            printers::error("bad_neighbor", i_neighb, ": rank = ", n.address().rank(), "\nref level = ",
                            n->ref_level(), "coords = ", n->coords(), "");
          }
          printers::error("\n");
          _container.visualize("default", str_cat("tree_rank", world_rank()));
          bad = true;
          continue;
        }
        bool valid = true;
        std::multiset<Int> ranks;
        for (int i_side = 0; i_side < 2; ++i_side) {
          for (int i = 0; i < params.n_vertices()/2; ++i) {
            if (neighbs.trees[i_side][i]) {
              valid = valid && neighbs.trees[i_side][i]->element_index() >= 0;
              ranks.insert(neighbs.trees[i_side][i].address().rank());
            } else {
              valid = false;
            }
          }
        }
        if (!valid) continue;
        max_face_ref_level = std::max(max_face_ref_level, neighbs.face_ref_level());
        if (ranks.count(world_rank()) == ranks.size()) {
          local_con_plans.push_back(neighbs);
        } else {
          auto comp = [&ranks](Int r0, Int r1) {return ranks.count(r0) < ranks.count(r1);};
          int host_rank = *std::max_element(ranks.begin(), ranks.end(), comp);
          if (host_rank == world_rank()) {
            remote_con_plans.push_back(neighbs);
            for (int i_side = 0; i_side < 2; ++i_side) {
              for (int i = 0; i < params.n_vertices()/2; ++i) {
                auto pred = [&neighbs, i_side, i](Tree::Info& info){return info == neighbs.trees[i_side][i];};
                if (std::none_of(neighbs.trees[i_side].begin(), neighbs.trees[i_side].begin() + i, pred)) {
                  int rank = neighbs.trees[i_side][i].address().rank();
                  if (rank != world_rank()) ++n_remote[rank];
                }
              }
            }
          }
        }
      } else {
        int bc_sn = t.elem->active_shape().boundary_face() == i_face ? 2*params.n_dim : i_face;
        _connect_boundary(*t.elem, i_face/2, i_face%2, bc_sn);
      }
    }
  }
  if (is_distributed()) world_barrier();
  HEXED_ASSERT(!bad, "At least one neighbor search failed.")

  #if HEXED_USE_MPI
  if (is_distributed()) {
    int send_buf = max_face_ref_level;
    MPI_Allreduce(&send_buf, &max_face_ref_level, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    for (int i : {0, 1}) _kernel_remote_face_data[i].clear();
    for (auto pair : n_remote) {
      _kernel_remote_face_data[0][pair.first] = {.n_faces = 0};
    }
  }
  #endif
  for (int face_ref_level = 0; face_ref_level <= max_face_ref_level; ++face_ref_level) {
    for (Tree::Connection_neighbors& neighbs : local_con_plans) {
      if (neighbs.face_ref_level() == face_ref_level) {
        auto e = neighbs.elements();
        if (!e[0][0]->face(neighbs.direction.i_face(0)).connected()) _connect(e, neighbs.direction, "connect_new");
      }
    }
    #if HEXED_USE_MPI
    for (int send_rank = 0; send_rank < (is_distributed() ? world_size() : 0); ++send_rank) {
      if (world_rank() == send_rank) {
        std::vector<Int> n_cons(world_size(), 0);
        for (Tree::Connection_neighbors& neighbs : remote_con_plans) {
          if (neighbs.face_ref_level() != face_ref_level) continue;
          bool already_done = false;
          for (int i_side : {0, 1}) {
            for (int i = 0; i < params.n_vertices()/2; ++i) {
              if (neighbs.trees[i_side][i].address().is_local()) {
                Face& face = neighbs.trees[i_side][i].address().local().elem->face(neighbs.direction.i_face(i_side));
                already_done = face.connected();
                break;
              }
            }
          }
          if (already_done) continue;
          std::vector<Mortal_ptr<Face>> faces;
          for (int i_side : {0, 1}) {
            for (int i = 0; i < params.n_vertices()/2; ++i) {
              Int index = neighbs.trees[i_side][i]->element_index();
              Int rank = neighbs.trees[i_side][i].address().rank();
              bool repeat = false;
              for (int j = 0; j < i && !repeat; ++j) {
                if (neighbs.trees[i_side][j] == neighbs.trees[i_side][i]) {
                  repeat = true;
                  faces.emplace_back(faces[i_side*params.n_vertices()/2 + j].get());
                }
              }
              if (repeat) continue;
              if (rank == world_rank()) {
                Element& elem = *neighbs.trees[i_side][i].address().local().elem;
                faces.emplace_back(&elem.face(neighbs.direction.i_face(i_side)));
                HEXED_ASSERT(!faces.back()->connected(), "Face already connected.")
              } else {
                int data0 [2] {neighbs.direction.i_face(i_side), world_rank()};
                Mpi_ptr data1 = neighbs.trees[i_side][i].address().remote();
                MPI_Send(data0, 2, MPI_INT, rank, tag::remote_face_plan, MPI_COMM_WORLD);
                MPI_Send(&data1, 1, MPI_AINT, rank, tag::remote_face_plan, MPI_COMM_WORLD);
                _remote_faces.emplace_back(rank, params, index, neighbs.direction.i_face(i_side));
                faces.emplace_back(&_remote_faces.back().face());
                double* d = faces.back()->fqpoint_data().data();
                _kernel_remote_face_data[0][rank].face_data.push_back(d);
                _kernel_remote_face_data[0][rank].face_adjoint_data.push_back(faces.back()->adjoint().data());
                HEXED_ASSERT(!faces.back()->connected(), "Remote face already connected.")
                ++_kernel_remote_face_data[0][rank].n_faces;
                ++n_cons[rank];
              }
            }
          }
          _connect_faces(faces, neighbs.direction, "connect_new (remote)");
        }
        printers::log("start send number\n");
        for (int rank = 0; rank < world_size(); ++rank) if (rank != world_rank()) {
          MPI_Send(&n_cons[rank], 1, mpi_Int, rank, tag::n_cons, MPI_COMM_WORLD);
        }
        printers::log("end send number\n");
      } else {
        printers::log("start receive\n");
        for (Int n_cons = 0, n_sent = std::numeric_limits<Int>::max(); n_cons < n_sent;) {
          MPI_Status status;
          MPI_Probe(send_rank, MPI_ANY_TAG, MPI_COMM_WORLD, &status);
          if (status.MPI_TAG == tag::n_cons) {
            MPI_Recv(&n_sent, 1, mpi_Int, send_rank, tag::n_cons, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            continue;
          } else if (status.MPI_TAG == tag::remote_face_plan) {
            int data0 [2];
            Mpi_ptr data1;
            MPI_Recv(data0, 2, MPI_INT, send_rank, tag::remote_face_plan, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Recv(&data1, 1, MPI_AINT, send_rank, tag::remote_face_plan, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            Element& elem = *Tree::Address(params.n_dim, world_rank(), data1).local().elem;
            int host_rank = data0[1];
            _remote_faces.emplace_back(host_rank, elem.face(data0[0]));
            if (!_kernel_remote_face_data[1].count(send_rank)) {
              _kernel_remote_face_data[1][send_rank] = {.n_faces = 0};
            }
            double* d = _remote_faces.back().face().fqpoint_data().data();
            _kernel_remote_face_data[1][send_rank].face_data.push_back(d);
            double* adj = _remote_faces.back().face().adjoint().data();
            _kernel_remote_face_data[1][send_rank].face_adjoint_data.push_back(adj);
            ++_kernel_remote_face_data[1][send_rank].n_faces;
            ++n_cons;
          } else {
            HEXED_THROW("unrecognized tag")
          }
        }
        printers::log("end receive\n");
      }
    }
    #endif
  }
  // don't need space for normal storage because that won't be sent at the same time as state/flux data
  int face_size = params.n_face_qpoint()*std::max(2*params.n_var, params.n_dim + params.n_advection(params.row_size));
  _remote_face_buffer.resize(_remote_faces.size()*face_size);
  Int buf_start = 0;
  for (int i = 0; i < 2; ++i) {
    for (auto& pair : _kernel_remote_face_data[i]) {
      pair.second.buffer = _remote_face_buffer.data() + buf_start;
      buf_start += pair.second.n_faces*face_size;
    }
  }
  HEXED_ASSERT(buf_start == (Int)_remote_face_buffer.size(), "incorrect buffer size")
  printers::log("end connect new\n");
}

void Accessible_mesh::refine_set_status(Tree* t) {
  t->refine();
  for (Tree* child : t->children()) {
    child->set_status(intersects_surface(child) ? 0 : Tree::unprocessed);
  }
}

// performs the actual refinement for all elements where the record has been set to 1
void Accessible_mesh::refine_by_record(bool is_deformed, int start, int end) {
  for (int i_elem = start; i_elem < end; ++i_elem) {
    auto& elem = _dereferenced_elems[is_deformed][i_elem];
    if (elem.tree) {
      if (elem.record == 1) {
        elem.record = 2;
        refine_set_status(elem.tree.get());
        for (Tree* child : elem.tree->children()) {
          _add_element(*child, is_deformed).record = 0;
        }
      }
    }
  }
}

Array<int> compute_direction(int n_dim, int i_dim, bool is_positive) {
  Array<int> dir({n_dim});
  dir = 0;
  dir[i_dim] = math::sign(is_positive);
  return dir;
}

Array<int> compute_direction(int n_dim, int i_face) {
  return compute_direction(n_dim, i_face/2, i_face%2);
}

// does this tree element need to be refined to satisfy ref level smoothness
bool Accessible_mesh::needs_refine(Tree* t) {
  for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) {
    // if there is a face neighbor with ref level more than 1 greater, need to refine
    auto dir = compute_direction(params.n_dim, i_face);
    auto neighbors = t->info().find_neighbors(dir);
    int rl = t->refinement_level();
    auto too_fine = [rl](Tree::Info info){return info->ref_level().extreme(0) > rl + 1;};
    if (std::any_of(neighbors.begin(), neighbors.end(), too_fine)) return true;
    if (t->elem) {
      // also check the diagonal neighbors since they could be extrusion neighbors
      for (int j_face = 0; j_face < 2*(i_face/2); ++j_face) {
        auto d = dir.copy();
        d[j_face/2] = math::sign(j_face%2);
        neighbors = t->info().find_neighbors(d);
        // again, ref level difference > 1 or partially exposed -> refine
        if (std::any_of(neighbors.begin(), neighbors.end(), too_fine)) return true;
      }
    }
  }
  // otherwise, we're good
  return false;
}

bool has_existent_children(Tree* t) {
  bool has = t->elem;
  for (Tree* child : t->children()) has = has || has_existent_children(child);
  return has;
}

// whether an element is currently set to be deformed at the end of the `update` sweep
bool is_def(Element& elem) {
  Int record;
  #pragma omp atomic read
  record = elem.record;
  return (elem.deformed() && record == 0) || (!elem.deformed() && record == 3);
}

// delete elements that would create pathological extrusion topology
void Accessible_mesh::delete_bad_extrusions() {
  printers::log("start delete_bad_extrusions\n");
  int nd = params.n_dim;
  auto& elems = elements();
  bool changed;
  #pragma omp parallel for
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    if (elems[i_elem].has_shape()) elems[i_elem].active_shape().record = 0;
  }
  do {
    changed = false;
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      auto& elem = elems[i_elem];
      if (!elem.is_extruded() && elem.record != 2) {
        bool exposed [6];
        for (int i_face = 0; i_face < 2*nd; ++i_face) {
          // if any hanging-node face is partially covered by fine elements, delete the fine elements
          auto neighbors = elem.tree->info().find_neighbors(i_face);
          auto ex = [](Tree::Info t){return exists(t.address());};
          bool all_exist = neighbors.size() && std::all_of(neighbors.begin(), neighbors.end(), ex);
          exposed[i_face] = !all_exist && neighbors.size();
          if (neighbors.size() > 1) {
            if (std::any_of(neighbors.begin(), neighbors.end(), ex) && !all_exist) {
              changed = true;
              for (Tree::Info n : neighbors) if (n.address().local().elem) {
                auto& e = *n.address().local().elem;
                e.record = 2;
              }
            }
          }
          // marks whichever of the provided elements is closer to the geometry for deletion
          auto delete_one = [&](Element* elem0, Element* elem1) {
            std::array<Element*, 2> both {elem0, elem1};
            std::array<double, 2> dist;
            for (int i : {0, 1}) {
              Mat<> center = elem.tree->center();
              dist[i] = (center - surf_geom->nearest_point(center, huge, 2*elem.tree->nominal_size()).point()).norm();
            }
            both[dist[1] < dist[0]]->record = 2;
            changed = true;
          };
          // for all faces that share an edge with `i_face`
          // (but only the ones with lower index to avoid redundancy)
          for (int j_face = 0; j_face < 2*(i_face/2); ++j_face) {
            auto dir = compute_direction(nd, i_face);
            dir[j_face/2] = math::sign(j_face%2);
            auto diag_neighbs = elem.tree->info().find_neighbors(dir);
            // if there are elements that are connected diagonally but have no mutual face neighbors,
            // delete at least one of them
            if (exposed[i_face] && exposed[j_face]) {
              for (Tree::Info n : diag_neighbs) if (exists(n.address())) {
                delete_one(&elem, n.address().local().elem.get());
              }
            } else {
              // if the edge is partially covered with fine elements, delete them
              if (  !std::all_of(diag_neighbs.begin(), diag_neighbs.end(), ex)
                  && std::any_of(diag_neighbs.begin(), diag_neighbs.end(), ex)) {
                changed = true;
                for (Tree::Info n : diag_neighbs) {
                  auto& e = n.address().local().elem;
                  if (e) e->record = 2;
                }
              }
            }
            if (elem.record != 2) {
              for (int k_face = 0; k_face < 2*(j_face/2); ++k_face) {
                if (exposed[i_face] || exposed[j_face] || exposed[k_face]) {
                  auto d = dir;
                  d[k_face/2] = math::sign(k_face%2);
                  auto neighbs = elem.tree->info().find_neighbors(d);
                  for (Tree::Info n : neighbs) if (exists(n.address())) {
                    for (int this_face : {i_face, j_face, k_face}) {
                      if (exposed[this_face]) {
                        int that_face = this_face - math::sign(this_face%2);
                        auto those_neighbors = n.find_neighbors(that_face);
                        if (!std::any_of(those_neighbors.begin(), those_neighbors.end(), ex)) {
                          delete_one(&elem, n.address().local().elem.get());
                        }
                      }
                    }
                  }
                }
              }
            }
          }
        }
        // delete elements with exposed faces, edges, or vertices that face away from the surface geometry
        if (_has_surface) {
          bool exp = false;
          for (int i_face = 0; i_face < 2*nd; ++i_face) exp = exp || exposed[i_face];
          if (exp) {
            bool bad = false;
            auto eval = [&](Mat<> direction) {
              Mat<> center = elem.tree->center() + elem.tree->nominal_size()/2*direction;
              Mat<> nearest = surf_geom->nearest_point(center, huge, 2*elem.tree->nominal_size()).point();
              double tol = .3;
              bad = bad || (nearest - center).normalized().dot(direction.normalized()) < -tol;
            };
            for (int i_face = 0; i_face < 2*nd; ++i_face) if (exposed[i_face]) {
              Mat<> direction = Mat<>::Zero(params.n_dim);
              direction(i_face/2) = math::sign(i_face%2);
              eval(direction);
              for (int j_face = 0; j_face < 2*(i_face/2); ++j_face) if (exposed[j_face]) {
                Mat<> dir = direction;
                dir(j_face/2) = math::sign(j_face%2);
                eval(dir);
                for (int k_face = 0; k_face < 2*(j_face/2); ++k_face) if (exposed[k_face]) {
                  dir(k_face/2) = math::sign(k_face%2);
                  eval(dir);
                }
              }
            }
            if (bad) {
              changed = true;
              #pragma omp atomic write
              elem.record = 2;
            }
          }
        }
      }
    }
    // delete elements that would create pathological offset geometry
    auto verts = _blocks.verts();
    for (auto& vert : verts) vert.record.clear();
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      auto& elem = elems[i_elem];
      if (elem.is_extruded() || !elem.has_shape() || elem.record == 2) continue;
      for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
        for (bool sign : {0, 1}) {
          if (!exists(elem.tree->info().find_neighbor(2*i_dim + sign).address())) {
            auto inds = vertex_inds(params.n_dim, {{i_dim, i_dim}, {sign, !sign}})[0];
            for (int i_vert : inds) {
              elem.active_shape().vertex(i_vert).record.push_back(2*i_dim + sign);
            }
          }
        }
      }
    }
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      auto& elem = elems[i_elem];
      if (elem.is_extruded() || !elem.has_shape() || elem.record == 2) continue;
      for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
        auto& vert = elem.active_shape().vertex(i_vert);
        for (Int i = 0; i < Int(vert.record.size()); ++i) {
          for (Int j = i + 1; j < Int(vert.record.size()); ++j) {
            if (vert.record[i]/2 == vert.record[j]/2 && vert.record[i]%2 != vert.record[j]%2) {
              changed = true;
              elem.record = 2;
            }
          }
        }
      }
      // if this element is being deleted, all its vertices should be reassessed in the next sweep
      // and we know there will be another sweep, because if `elem.record == 2` then `changed == true`
      if (elem.record == 2) {
        for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
          elem.active_shape().vertex(i_vert).record.clear();
        }
      }
    }
  } while (changed);
  auto verts = _blocks.verts();
  for (auto& vert : verts) vert.record.clear();
  printers::log("end delete_bad_extrusions\n");
}

void Accessible_mesh::deform() {
  printers::log("start deform\n");
  auto& elems = elements();
  int nd = params.n_dim;
  // start with all elements as cartesian
  #pragma omp parallel for
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& elem = elems[i_elem];
    if (elem.record != 2 && elem.deformed() && !elem.is_extruded()) elem.record = 3;
  }
  // deform all elements that have a vertex on the boundary
  #pragma omp parallel for
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& elem = elems[i_elem];
    if (elem.record != 2 && !elem.is_extruded()) {
      bool def = false;
      for (int i_direction = 1; i_direction < math::pow(3, params.n_dim); ++i_direction) {
        Array<int> direction({params.n_dim});
        for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
          int dir = i_direction/math::pow(3, i_dim)%3;
          direction[i_dim] = (dir == 2) ? -1 : dir;
        }
        auto neighb = elem.tree->info().find_neighbors(direction);
        if (!neighb.empty()) {
          for (auto n : neighb) def = def || !exists(n.address());
        }
      }
      if (def) elem.record = 3*!elem.deformed();
    }
  }
  // if any refined faces have some elements cartesian and some deformed, make them all deformed
  bool changed;
  do {
    changed = false;
    #pragma omp parallel for reduction(||:changed)
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      auto& elem = elems[i_elem];
      if (!elem.is_extruded() && is_def(elem)) {
        auto check_direction = [&](Array<int> dir) {
          auto neighbors = elem.tree->info().find_neighbors(dir);
          bool any_deformed = false;
          bool all_deformed = true;
          for (Tree::Info neighbor : neighbors) {
            auto& e = neighbor.address().local().elem;
            if (e) {
              any_deformed = any_deformed || is_def(*e);
              all_deformed = all_deformed && is_def(*e);
            }
          }
          if (any_deformed && !all_deformed) {
            for (Tree::Info neighbor : neighbors) {
              auto& e = neighbor.address().local().elem;
              if (e) {
                changed = true;
                #pragma omp atomic write
                e->record = 3*!e->deformed();
              }
            }
          }
        };
        for (int i_face = 0; i_face < 2*nd; ++i_face) {
          check_direction(compute_direction(nd, i_face));
        }
        if (nd == 3) { // also check edges
          for (int i_dim = 0; i_dim < 3; ++i_dim) {
            for (int i_sign : {-1, 0, 1}) {
              for (int j_sign : {-1, 0, 1}) {
                if (i_sign != 0 || j_sign != 0) {
                  Array<int> direction = Array<int>::make_uniform({3}, 0);
                  direction[i_dim] = i_sign;
                  direction[(i_dim + 1)%3] = j_sign;
                  check_direction(direction);
                }
              }
            }
          }
        }
      }
    }
  } while (changed);
  // add new elements
  for (bool is_deformed : {0, 1}) {
    auto& elem_view = _dereferenced_elems[is_deformed];
    for (int i_elem = 0; i_elem < elem_view.size(); ++i_elem) {
      auto& elem = elem_view[i_elem];
      if (elem.record == 3) {
        _add_element(*elem.tree, !is_deformed).record = 0;
        elem.record = 2;
        elem.tree.unpair();
      }
    }
  }
  purge();
  printers::log("end deform\n");
}

void Accessible_mesh::purge() {
  printers::log("start purge\n");
  // delete old elements
  for (int is_def : {0, 1}) {
    std::erase_if(_elements[is_def], [](std::unique_ptr<Element>& elem){return elem->record == 2;});
  }
  // delete dangling connections
  for (int is_def : {0, 1}) {
    std::erase_if(_neighbor_cons[is_def], [](Neighbor_connection& con){return !con.alive();});
  }
  std::erase_if(_face_refs, [](std::vector<Face_refinement>& vec) {
    for (Face_refinement& face_ref : vec) {
      if (!(face_ref.alive() && face_ref.fine()[0]->connected() && face_ref.fine()[1]->connected())) return true;
    }
    return false;
  });
  for (int is_def : {0, 1}) {
    std::erase_if(_neighbor_cons[is_def], [](Neighbor_connection& con){return !con.alive();});
  }
  // delete obsolete elements of `_extrude_cons`
  for (int i = 0; i < 3; ++i) {
    erase_if(_extrude_cons[i], [](Mortal_ptr<Neighbor_connection>& ptr){return !ptr;});
  }
  erase_if(_bound_cons, [](Boundary_connection& con){return !con.neighbor_connection().alive();});
  // delete old matched vertices and edges
  _blocks.boundary_verts();
  _blocks.interior_verts();
  _blocks.boundary_sides();
  printers::log("end purge\n");
}

Mesh::Adaptation_result Accessible_mesh::plan_adaptation(std::function<bool(Element&, int)> refine_criterion,
                                                         std::function<bool(Element&, int)> unrefine_criterion,
                                                         bool set_floor, bool force_smooth) {
  Stopwatch_tree::Starter starter(_stopwatch["adapt"]["plan"]);
  ++_stopwatch["adapt"].work_units_completed;
  ++_stopwatch["adapt"]["plan"].work_units_completed;
  printers::log("start plan_adaptation\n");
  int changed = false;
  _stopwatch["adapt"]["plan"]["criteria"].start();
  // decide which elements to (un)refine
  #if !HEXED_USE_MPI
  #pragma omp parallel for reduction(||:changed)
  #endif
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& elem = elems[i_elem];
    elem.record = 0;
    bool any_ref = false;
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) elem.tree->set_desired_refinement(i_dim, 0);
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      bool ref = refine_criterion(elem, i_dim);
      any_ref = any_ref || ref;
      if (ref) elem.tree->set_desired_refinement(i_dim, 1);
    }
    auto arl = elem.tree->anisotropic_refinement_level();
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      if (unrefine_criterion(elem, i_dim) && !any_ref && (set_floor || arl[i_dim] > elem.refinement_floor()[i_dim])) {
        elem.tree->set_desired_refinement(i_dim, -1);
      }
    }
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      changed = changed || elem.tree->info()->desired_refinement(i_dim) != 0;
    }
  }
  _stopwatch["adapt"]["plan"]["criteria"].pause();
  _stopwatch["adapt"]["plan"]["criteria"].work_units_completed += elems.size();
  {
    std::array<Int, 2> recv_buf = {changed, elems.size()};
    #if HEXED_USE_MPI
    if (is_distributed()) {
      Stopwatch_tree::Starter starter(_stopwatch["adapt"]["plan"]["reduction"]);
      ++_stopwatch["adapt"]["plan"]["reduction"].work_units_completed;
      std::array<Int, 2> send_buf = recv_buf;
      MPI_Allreduce(send_buf.data(), recv_buf.data(), 2, mpi_Int, MPI_SUM, MPI_COMM_WORLD);
    }
    #endif
    if (!recv_buf[0] && !force_smooth) return {0, 0, recv_buf[1], !!recv_buf[0]};
  }
  _stopwatch["adapt"]["plan"]["smooth"].start();
  Int sweeps = 0;
  Tree::Info::fetches = 0;
  Tree::Info::misses = 0;
  for (changed = true; changed;) {
    ++sweeps;
    changed = false;
    for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      auto& elem = elems[i_elem];
      auto info = elem.tree->info();
      Array<int> need_ref = info.needs_refine(true);
      for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
        int des_ref = info->desired_refinement(i_dim);
        if (need_ref[i_dim] > 0) {
          HEXED_ASSERT(des_ref < 1, "Element requires refinement by more than 1 level")
          elem.tree->set_desired_refinement(i_dim, des_ref + 1);
          changed = true;
        } else if (des_ref < 0) {
          Tree::Info parent = info.parent().info();
          bool can_unref = false;
          if (parent.address().is_local()) {
            can_unref = parent.is_refined(i_dim) && !parent.needs_refine(true)[i_dim];
            for (int i_face = 0; i_face < 2*params.n_dim; ++i_face) {
              can_unref = can_unref && !info->fake_parent(i_face);
            }
            if (can_unref) {
              for (Tree::Address child_addr : parent.unique_children()) {
                if (!child_addr.is_local()) {
                  can_unref = false;
                  break;
                }
                Tree* child = &child_addr.local();
                if (!child->elem) {
                  can_unref = false;
                } else {
                  can_unref = can_unref && child->elem->deformed() == elem.deformed()
                                        && !child->has_graft_connection()
                                        // make sure we don't coarsen an element with independent vertex locations
                                        && (child->get_status() == Tree::unprocessed || !child->elem->deformed())
                                        && child->info()->desired_refinement(i_dim) < 0;
                  auto child_info = child->info();
                  for (int j_dim = 0; j_dim < params.n_dim; ++j_dim) {
                    can_unref = can_unref && child_info->desired_refinement(j_dim) <= 0;
                  }
                }
              }
            }
          }
          if (!can_unref) {
            elem.tree->set_desired_refinement(i_dim, 0);
            changed = true;
          }
        }
      }
    }
    #if HEXED_USE_MPI
    int send_changed = changed;
    if (is_distributed()) MPI_Allreduce(&send_changed, &changed, 1, MPI_INT, MPI_LOR, MPI_COMM_WORLD);
    #endif
    ++_stopwatch["adapt"]["plan"]["smooth"].work_units_completed;
  }
  printers::log("sweeps: ", sweeps, "; fetches: ", Tree::Info::fetches, "; misses: ", Tree::Info::misses, "\n");
  _stopwatch["adapt"]["plan"]["smooth"].pause();
  double n_refine = 0;
  double n_coarsen = 0;
  changed = false;
  double tot_inv_sz = 0;
  #if !HEXED_USE_MPI
  #pragma omp parallel for reduction(+:n_refine, n_coarsen, tot_inv_sz) reduction(||:changed)
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    // note that no element is allowed to be refined along some dimensions and unrefined along others
    // in the same sweep
    int p = 0;
    double new_inv_sz = 0;
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      auto info = elems[i_elem].tree->info();
      int des_ref = info->desired_refinement(i_dim);
      p += des_ref;
      int arl = info->ref_level()[i_dim];
      new_inv_sz += std::pow(2., arl + des_ref);
      if (set_floor) {
        int& floor = elems[i_elem].refinement_floor()[i_dim];
        if (des_ref > 0) {
          floor = arl + des_ref;
        } else {
          floor = std::min(floor, arl + des_ref);
        }
      }
    }
    if (p < 0) n_coarsen += 1 - math::pow(2., p); // lose this element and add one shared with 2^p siblings
    if (p > 0) n_refine += math::pow(2., p) - 1; // add 2^p elements and lose this one
    changed = changed || (p != 0);
    tot_inv_sz += math::pow(2., p)*new_inv_sz;
  }
  printers::log("end plan_adaptation\n");
  std::array<Int, 4> recv_buf {Int(std::round(n_refine)), Int(std::round(n_coarsen)),
                               Int(std::round(elems.size() + n_refine - n_coarsen)), changed};
  #if HEXED_USE_MPI
  if (is_distributed()) {
    Stopwatch_tree::Starter starter(_stopwatch["adapt"]["plan"]["reduction"]);
    ++_stopwatch["adapt"]["plan"]["reduction"].work_units_completed;
    std::array<Int, 4> send_buf = recv_buf;
    MPI_Allreduce(send_buf.data(), recv_buf.data(), 4, mpi_Int, MPI_SUM, MPI_COMM_WORLD);
  }
  #endif
  return {recv_buf[0], recv_buf[1], recv_buf[2], bool(recv_buf[3])};
}

void Accessible_mesh::execute_adaptation() {
  Stopwatch_tree::Starter starter(_stopwatch["adapt"]["execute"]);
  ++_stopwatch["adapt"].work_units_completed;
  ++_stopwatch["adapt"]["execute"].work_units_completed;
  printers::log("start execute_adaptation\n");
  Gauss_legendre solver_basis(params.row_size);
  _container.update_indices();
  auto populate_elements = [this, &solver_basis](bool is_def, bool ref_unref, std::vector<bool> is_modified,
                                                 std::vector<Element*> orig_elems, std::vector<Tree*> new_leaves) {
    for (int i_leaf = 0; i_leaf < params.n_vertices(); ++i_leaf) {
      HEXED_ASSERT(new_leaves[i_leaf], "null leaf")
      HEXED_ASSERT(orig_elems[i_leaf], "null element")
      Element* new_elem;
      auto& elem = *orig_elems[i_leaf];
      if (new_leaves[i_leaf]->elem) {
        new_elem = new_leaves[i_leaf]->elem.get();
      } else {
        new_elem = &_add_element(*new_leaves[i_leaf], is_def);
        std::array<std::vector<double>, 2> coords;
        for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
          int row_coord = math::row_coordinate(params.n_dim, 2, i_dim, i_leaf);
          int row0 = i_leaf - row_coord*math::stride(params.n_dim, 2, i_dim);
          int row1 = row0 + math::stride(params.n_dim, 2, i_dim);
          for (int i : {0, 1}) {
            if (new_leaves[row0] == new_leaves[row1] && orig_elems[row0] != orig_elems[row1]) {
              coords[i].push_back(2*i);
            } else if (new_leaves[row0] != new_leaves[row1] && orig_elems[row0] == orig_elems[row1]) {
              coords[i].push_back(.5*(row_coord + i));
            } else {
              coords[i].push_back(i);
            }
          }
        }
        if (is_def) new_elem->glue_shape(elem, coords);
      }
      int n_unref = 0;
      if (ref_unref) for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) n_unref += is_modified[i_dim];
      if (new_elem->record != 3 || elem.record != 2) {
        new_elem->record = 3;
        elem.record = 2;
        new_elem->refinement_floor() = elem.refinement_floor();
        new_elem->has_shock = new_elem->has_shock || elem.has_shock;
        new_elem->adjoint() += elem.adjoint()*math::pow(.5, n_unref);
        Array<double> state = elem.numeric_state().copy();
        Array<double> faces({params.n_dim, params.n_var, params.n_face_qpoint()});
        int row_coords [3] {};
        for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
          row_coords[i_dim] = math::row_coordinate(params.n_dim, 2, i_dim, i_leaf);
          faces(i_dim) = elem.face(2*i_dim + row_coords[i_dim]).flow_state()(1);
        }
        for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
          if (is_modified[i_dim]) {
            int rel_pos = row_coords[i_dim];
            Mat<dyn, dyn> matrix = ref_unref ? solver_basis.restrict(rel_pos) : solver_basis.prolong(rel_pos);
            for (int i_var = 0; i_var < state.shape()[0]; ++i_var) {
              Mat<> row = state(i_var).vector();
              state(i_var).vector() = math::dimension_matvec(matrix, row, i_dim);
            }
            for (int i_var = 0; i_var < params.n_var; ++i_var) {
              for (int j_dim = 0; j_dim < params.n_dim; ++j_dim) if (j_dim != i_dim) {
                Array<double> face = faces(j_dim)(i_var);
                double scale = ref_unref ? 2. : .5;
                if (params.n_dim == 3) {
                  Mat<> temp = face.vector();
                  face.vector() = scale*math::dimension_matvec(matrix, temp, i_dim > 3 - i_dim - j_dim);
                } else if (params.n_dim == 2) {
                  face.vector() = scale*matrix*face.vector();
                }
              }
            }
          }
        }
        new_elem->numeric_state() += state;
        for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
          new_elem->face(2*i_dim + row_coords[i_dim]).flow_state()(1) += faces(i_dim);
        }
      }
    }
    for (Tree* leaf : new_leaves) leaf->elem->record = 0;
  };
  for (int i = 0; i < 3; ++i) _extrude_cons[i].clear();
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) elems[i_elem].record = 0;
  // do coarsening first to minimize memory requirements
  for (bool is_deformed : {0, 1}) {
    auto& elem_view = _dereferenced_elems[is_deformed];
    Int n_elem = elem_view.size();
    for (Int i_elem = 0; i_elem < n_elem; ++i_elem) {
      auto& elem = elem_view[i_elem];
      if (elem.tree && elem.record == 0) {
        auto info = elem.tree->info();
        std::vector<bool> coarsen_dims(params.n_dim);
        for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
          coarsen_dims[i_dim] = info->desired_refinement(i_dim) < 0;
        }
        if (std::any_of(coarsen_dims.begin(), coarsen_dims.end(), [](bool b){return b;})) {
          auto parent = info.parent();
          HEXED_ASSERT(parent.is_local(), "needs local parent to coarsen")
          auto uc = parent.info().unique_children();
          if (info != uc[0]) continue;
          std::vector<Element*> orig_elems;
          auto& local_parent = parent.local();
          auto local_children = local_parent.children();
          for (int i_child = 0; i_child < params.n_vertices(); ++i_child) {
            orig_elems.push_back(local_children[i_child]->elem.get());
          }
          auto new_leaves = local_parent.unrefine(coarsen_dims);
          populate_elements(is_deformed, true, coarsen_dims, orig_elems, new_leaves);
        }
      }
    }
  }
  purge();
  for (bool is_deformed : {0, 1}) {
    auto& elem_view = _dereferenced_elems[is_deformed];
    Int n_elem = elem_view.size();
    for (Int i_elem = 0; i_elem < n_elem; ++i_elem) {
      auto& elem = elem_view[i_elem];
      if (elem.tree && elem.record == 0) {
        auto info = elem.tree->info();
        std::vector<bool> ref_dims(params.n_dim);
        for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
          ref_dims[i_dim] = info->desired_refinement(i_dim) > 0;
        }
        if (std::any_of(ref_dims.begin(), ref_dims.end(), [](bool b){return b;})) {
          for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) elem.tree->set_desired_refinement(i_dim, 0);
          auto new_leaves = elem.tree->refine(ref_dims);
          std::vector<Element*> orig_elems(params.n_vertices(), &elem);
          populate_elements(is_deformed, false, ref_dims, orig_elems, new_leaves);
        }
      }
    }
  }
  purge();
  if (is_distributed()) world_barrier();
  //_container.traverse([](Tree&){}, [](Tree& t){t.simplify_aniso_refinement();});
  if (is_distributed()) {
    world_barrier();
    balance_load();
  } else {
    _container.update_indices();
    connect_new();
  }
  if (_has_surface) {
    auto verts = _blocks.verts();
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (auto& vert : verts) {
      vert.wall_distance = (resize(vert.point({}), params.n_dim)
                            - surf_geom->nearest_point(vert.point({})).point()).norm();
    }
  }
  _container.check_tree_pointers();
  printers::log("end execute_adaptation\n");
}

void Accessible_mesh::set_uncert() {
  #pragma omp parallel for
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) elems[i_elem].uncertainty = 0.;
  // determine uncertainty in surface fit
  #pragma omp parallel for
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) elems[i_elem].active_shape().uncertainty = 0;
  if (_has_surface) {
    next::Sequence<next::Boundary_block&> sides = params.n_dim == 3
                                                  ? _blocks.faces_3d().cast<next::Boundary_block&>()
                                                  : _blocks.edges_2d().cast<next::Boundary_block&>();
    #pragma omp parallel for
    for (next::Boundary_block& block : sides) {
      Gauss_legendre sample_basis(params.row_size);
      Mat<dyn, dyn> interp = block.basis().interpolate(sample_basis.nodes());
      Array<double> interp_points = block.points();
      Array<double> sample_points({params.n_dim, params.n_face_qpoint()});
      for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
        sample_points(i_dim).vector() = math::hypercube_matvec(interp, interp_points(i_dim).vector());
      }
      double uncert_sq = 0;
      #if 0
      Mat<> weights = math::pow_outer(sample_basis.node_weights(), params.n_dim - 1);
      for (int i_qpoint = 0; i_qpoint < params.n_face_qpoint(); ++i_qpoint) {
        Mat<3> point = Mat<3>::Zero();
        for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) point(i_dim) = sample_points(i_dim)[i_qpoint];
        Mat<3> nearest = resize(surf_geom->nearest_point(point).point(), 3);
        uncert_sq += weights(i_qpoint)*(point - nearest).squaredNorm();
      }
      block.element()->uncertainty = std::sqrt(uncert_sq);
      #else
      Mat<> orth = sample_basis.orthogonal(params.row_size - 1).cwiseProduct(sample_basis.node_weights());
      Mat<> weights = sample_basis.node_weights();
      for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
        for (int j_dim = 0; j_dim < params.n_dim - 1; ++j_dim) {
          Mat<> prod = math::dimension_matvec(orth.transpose(), sample_points(i_dim).vector(), j_dim);
          if (params.n_dim == 3) {
            uncert_sq += prod.dot(prod.cwiseProduct(weights));
          } else if (params.n_dim == 2) {
            uncert_sq += prod(0)*prod(0);
          }
        }
      }
      block.element()->uncertainty = std::sqrt(uncert_sq)/block.element()->nominal_size();
      #endif
    }
  }
  #pragma omp parallel for
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    elems[i_elem].uncertainty = elems[i_elem].active_shape().uncertainty;
  }
}

bool Accessible_mesh::update(std::function<bool(Element&)> refine_criterion,
                             std::function<bool(Element&)> unrefine_criterion) {
  /* `Element::record` is used to identify which elements are going to be modified.
   * 0 => do nothing
   * 1 => refine
   * -1 => unrefine
   * 2 => delete
   * 3 => toggle deformity
   */
  HEXED_ASSERT(_tree, "need a tree to refine");
  Stopwatch_tree::Starter sw_update(_stopwatch["update"]);
  printers::log("start Accessible_mesh::update\n");
  int nd = params.n_dim;
  auto& elems = elements();
  Int n_before = elems.size();
  {
    Stopwatch_tree::Starter sw_refine(_stopwatch["update"]["refinement"]);
    // decide which elements to (un)refine
    bool action_needed = false;
    #pragma omp parallel for reduction(||:action_needed) // parallelize this part since `predicate` could be expensive
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      auto& elem = elems[i_elem];
      elem.record = 0;
      bool ref = refine_criterion(elem);
      bool unref = unrefine_criterion(elem);
      if (ref && !unref) elem.record = 1;
      else if (unref && !ref) elem.record = -1;
      if (ref != unref) action_needed = true;
    }
    if (!action_needed) {
      printers::log("end Accessible_mesh::update early\n");
      return false;
    }
    for (int i = 0; i < 3; ++i) {
      for (auto& con : _extrude_cons[i]) {
        HEXED_ASSERT(con, "null extruded connection")
        HEXED_ASSERT(con->face(0).element() && con->face(1).element(),
                     "extruded connection is not connected to elements")
        int max_record = std::max(con->face(0).element()->record, con->face(1).element()->record);
        for (int i_side : {0, 1}) con->face(i_side).element()->record = max_record;
      }
    }
    // delete extruded elements
    #pragma omp parallel for
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      if (elems[i_elem].is_extruded()) elems[i_elem].record = 2;
    }
    purge();
    _container.delete_grafts();
    int n_orig [2];
    // count how many elements there are before adding, so we know where the new ones start
    for (bool is_deformed : {0, 1}) n_orig[is_deformed] = _dereferenced_elems[is_deformed].size();
    // refine elements
    for (bool is_deformed : {0, 1}) refine_by_record(is_deformed, 0, n_orig[is_deformed]);
    bool changed;
    // unrefinement
    do {
      changed = false;
      for (bool is_deformed : {0, 1}) {
        auto& elem_view = _dereferenced_elems[is_deformed];
        for (int i_elem = 0; i_elem < n_orig[is_deformed]; ++i_elem) {
          auto& elem = elem_view[i_elem];
          if (elem.record == -1 && !elem.is_extruded()) {
            bool unref = false;
            bool is_def = false; // whether the putative unrefined element will be deformed
            Tree* parent;
            if (!elem.tree->is_root()) { // can't unrefine the root
              unref = true;
              parent = elem.tree->parent();
              // only unrefine if all the existing siblings agree and have the same ref level
              for (Tree* child : parent->children()) {
                if (!child->info().is_leaf() && has_existent_children(child)) unref = false;
                else if (child->elem) if (child->elem->record != 2) {
                  unref = unref && child->elem->record == -1;
                  is_def = is_def || child->elem->deformed();
                }
              }
              // don't unrefine if it would violate ref level smoothness
              if (unref) unref = unref && !needs_refine(parent);
              else elem.record = 0; // if we didn't unrefine because of one of the siblings, set the record to 0 to avoid redundant checks in future sweeps
            }
            // perform unrefinement
            if (unref) {
              changed = true;
              for (Tree* child : parent->children()) {
                if (child->elem) {
                  child->elem->record = 2;
                }
              }
              parent->unrefine();
              _add_element(*parent, is_def).record = 0;
            }
          }
        }
      }
    } while (changed);
    // set the record straight for any elements denied refinement
    #pragma omp parallel for
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      if (elems[i_elem].record == -1) elems[i_elem].record = 0;
    }
    // un-flood-fill any new surface elements
    for (bool is_deformed : {0, 1}) {
      auto& elem_view = _dereferenced_elems[is_deformed];
      #pragma omp parallel for
      for (int i_elem = n_orig[is_deformed]; i_elem < elem_view.size(); ++i_elem) {
        auto& elem = elem_view[i_elem];
        if (!elem.is_extruded() && elem.record != 2) if (is_surface(elem.tree.get())) elem.record = 2;
      }
    }
    // incremental flood fill
    do {
      changed = false;
      // synchronize refinement level of surface elements with their non-surface neighbors
      for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
        auto& elem = elems[i_elem];
        if (exists(elem.tree.get())) {
          elem.tree->set_status(1);
          for (int i_face = 0; i_face < 2*nd; ++i_face) {
            auto neighbor_info = elem.tree->info().find_neighbor(compute_direction(nd, i_face));
            if (neighbor_info) {
              Tree* neighbor = &neighbor_info.address().local();
              if (!exists(neighbor)) {
                if (neighbor->refinement_level() > elem.refinement_level()) {
                  Tree* p = neighbor->parent();
                  bool can_unref = true;
                  for (Tree* child : p->children()) can_unref = can_unref && !exists(child);
                  if (can_unref && !needs_refine(p)) {
                    changed = true;
                    for (Tree* child : p->children()) {
                      if (child->elem) {
                        child->elem->record = 2;
                      }
                    }
                    p->unrefine();
                  }
                } else if (neighbor->refinement_level() < elem.refinement_level() - 1) {
                  changed = true;
                  refine_set_status(neighbor);
                } else if (neighbor->refinement_level() < elem.refinement_level()) {
                  int min_rl = std::numeric_limits<int>::max();
                  for (int j_face = 0; j_face < 2*nd; ++j_face) {
                    auto n = neighbor_info.find_neighbor(compute_direction(nd, j_face));
                    if (exists(n.address())) min_rl = std::min(min_rl, n->ref_level().extreme(0));
                  }
                  if (neighbor->refinement_level() < min_rl) {
                    changed = true;
                    refine_set_status(neighbor);
                  }
                }
              }
            }
          }
        }
      }
      // add new elements
      for (bool is_deformed : {0, 1}) {
        auto& elem_view = _dereferenced_elems[is_deformed];
        int sz = elem_view.size();
        for (int i_elem = 0; i_elem < sz; ++i_elem) {
          auto& elem = elem_view[i_elem];
          if (exists(elem.tree.get())) {
            for (int i_face = 0; i_face < 2*nd; ++i_face) {
              for (Tree::Info neighbor : elem.tree->info().find_neighbors(compute_direction(nd, i_face))) {
                Tree& t = neighbor.address().local();
                if (!exists(&t)) if (!is_surface(&t)) {
                  changed = true;
                  _add_element(t, is_deformed).record = 0;
                  t.set_status(1);
                }
              }
            }
          }
        }
      }
    } while (changed);
    // ref level smoothing: refine elements to satisfy solver requirements on neighbors
    do {
      changed = false;
      auto task = [this, &elems, &changed](Tree& t) {
        if (!t.info().is_leaf()) return;
        if (exists(&t)) {
          auto& elem = *t.elem;
          if (elem.record != 2) {
            if (needs_refine(elem.tree.get())) {
              changed = true;
              elem.record = 1;
            }
          }
        } else {
          if (needs_refine(&t)) {
            changed = true;
            t.refine();
            for (Tree* child : t.children()) child->set_status(t.get_status());
          }
        }
      };
      _container.traverse(task);
      for (bool is_deformed : {0, 1}) refine_by_record(is_deformed, 0, _dereferenced_elems[is_deformed].size());
    } while (changed);
    purge();
    _container.update_indices();
    connect_new();
    delete_bad_extrusions();
    deform();
    purge();
    _container.update_indices();
    connect_new();
    ++_stopwatch["update"]["refinement"].work_units_completed;
  }
  extrude(true);
  if (_has_surface) {
    connect_rest(2*params.n_dim);
    _fit_surface();
    connect_rest(2*params.n_dim);
    _n_verts = _blocks.verts().size();
  }
  purge();
  _container.update_indices();
  _n_verts = _blocks.verts().size();
  _stopwatch["update"].work_units_completed += 1;
  Int n_after = elems.size();
  #pragma omp parallel for
  for (int i_elem = 0; i_elem < n_after; ++i_elem) {
    elems[i_elem].refinement_floor() = elems[i_elem].tree->anisotropic_refinement_level();
    elems[i_elem].has_surface = false;
    if (surf_geom.use_count()) {
      Tree* t = elems[i_elem].tree.get();
      auto nearest = surf_geom->nearest_point(t->center(), 3*buffer_dist*t->nominal_size());
      elems[i_elem].has_surface = !nearest.empty();
    }
  }
  _container.check_tree_pointers();
  printers::log("end Accessible_mesh::update\n");
  return n_after - n_before;
}

void update_pos(next::Vertex& vert, Mat<3> pos) {
  if ((pos - vert.point({})).norm() < vert.nominal_size()) vert.set_pos(pos);
}

Accessible_mesh::Masked_mesh::Masked_mesh(Accessible_mesh& mesh, const Basis& basis,
                                          std::function<bool(Element&)> mask)
: kernel_mesh {
    .n_dim = mesh.params.n_dim,
    .row_size = mesh.params.row_size,
    .n_var = mesh.params.n_var,
    .mask_level = mesh._mask_levels,
    .basis = basis,
    .turb_model = mesh._turb,
    .car_elems = _masked_car_elems.slice,
    .def_elems = _masked_def_elems.slice,
    .elems = _masked_elems.slice,
    .is_distributed = mesh.is_distributed(),
    .remote_face_data = mesh._kernel_remote_face_data,
  }
{
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < mesh.elems.size(); ++i_elem) {
    if (mesh.elems[i_elem].mask() >= mesh._mask_levels - 1 && mask(mesh.elems[i_elem])) {
      mesh.elems[i_elem].set_mask(mesh._mask_levels);
    }
  }
  _masked_elems.populate(mesh.elems, [&](Element& elem){return elem.mask() >= mesh._mask_levels;});
  _masked_car_elems.populate(mesh._dereferenced_elems[0], [&](Element& elem){return elem.mask() >= mesh._mask_levels;});
  _masked_def_elems.populate(mesh._dereferenced_elems[1], [&](Element& elem){return elem.mask() >= mesh._mask_levels;});
  std::vector<Hard_kernel_connection>* vecs [2] {&kernel_mesh.car_connections, &kernel_mesh.def_connections};
  for (bool is_def : {0, 1}) {
    for (Int i_con = 0; i_con < (Int)mesh._neighbor_cons[is_def].size(); ++i_con) {
      Hard_kernel_connection ker_con = mesh._neighbor_cons[is_def][i_con].kernel_connection();
      if (std::max(ker_con.mask[0], ker_con.mask[1]) >= mesh._mask_levels) {
        vecs[is_def]->push_back(ker_con);
      }
    }
  }
  for (auto& con : mesh._bound_cons) if (con.inside().mask() >= mesh._mask_levels) {
    bound_cons.push_back(&con);
    vecs[con.inside().is_deformed()]->push_back(con.neighbor_connection().kernel_connection());
  }
  for (auto& vec : mesh._face_refs) {
    kernel_mesh.face_refinements.emplace_back();
    for (auto& ref : vec) {
      if (ref.mask() >= mesh._mask_levels) kernel_mesh.face_refinements.back().push_back(ref.kernel_face_refinement());
    }
    if (kernel_mesh.face_refinements.back().empty()) kernel_mesh.face_refinements.pop_back();
  }
  kernel_mesh.requests.resize(mesh._kernel_remote_face_data[0].size() + mesh._kernel_remote_face_data[1].size());
  ++mesh._mask_levels;
}

void Accessible_mesh::reset_masks() {
  _mask_levels = 0;
  #if !HEXED_USE_MPI
  #pragma omp parallel for
  #endif
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    elems[i_elem].set_mask(0);
  }
}

std::vector<std::unique_ptr<Accessible_mesh::Masked_mesh>> Accessible_mesh::preti_masks(const Basis& basis, bool iso) {
  reset_masks();
  std::vector<std::unique_ptr<Masked_mesh>> masks;
  masks.push_back(std::make_unique<Masked_mesh>(*this, basis));
  while (masks.back()->kernel_mesh.elems.size()) {
    auto predicate = [this, iso](Element& elem){
      int level;
      if (elem.is_extruded()) {
        Array<int> arl = elem.tree->anisotropic_refinement_level();
        level = params.n_dim*arl.extreme(1) - arl.sum();
      } else {
        level = 0;
      }
      return level >= _mask_levels;
    };
    masks.push_back(std::make_unique<Masked_mesh>(*this, basis, predicate));
  }
  if (masks.size() > 1) masks.pop_back();
  return masks;
}

next::Sequence<Flow_bc&> Accessible_mesh::boundary_conditions() {
  return next::Sequence<std::shared_ptr<Flow_bc>&>::vector_view(bound_conds).dereference<Flow_bc&>();
}

next::Sequence<Boundary_connection&> Accessible_mesh::boundary_connections() {
  return next::Sequence<Boundary_connection&>::vector_view(_bound_cons);
}

void Accessible_mesh::transfer_face_data(bool direction, Int start, Int stop) {
  for (Remote_face& rf : _remote_faces) rf.transfer(direction, start, stop);
}

void Accessible_mesh::write(std::string name) {
  printers::log("start Accessible_mesh::write\n");
  _container.check_tree_pointers();
  _container.write(name, _is_distributed);
  hid_t file = H5Fcreate(str_cat(name, ".rank", world_rank(), ".mesh.h5").c_str(), H5F_ACC_TRUNC, H5P_DEFAULT,
                         H5P_DEFAULT);
  hdf5_utils::add_attr(file, "version_major", config::version_major);
  hdf5_utils::add_attr(file, "version_minor", config::version_minor);
  hdf5_utils::add_attr(file, "version_patch", config::version_patch);
  hdf5_utils::add_attr(file, "n_stage", params.n_stage);
  hdf5_utils::add_attr(file, "n_var", params.n_var);
  hdf5_utils::add_attr(file, "row_size", params.row_size);
  H5Gclose(H5Gcreate(file, "elements", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
  std::string names [2] {"cartesian", "deformed"};
  hsize_t dims[2];
  Int n_shape = 0;
  auto make_2d = [&](const char* name, hid_t dtype) -> hid_t {
    hid_t dsp = H5Screate_simple(2, dims, nullptr);
    hid_t dset = H5Dcreate(file, name, dtype, dsp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Sclose(dsp);
    return dset;
  };
  dims[0] = _dereferenced_elems[1].size();
  dims[1] = 2*params.n_dim;
  hid_t corner_dset = make_2d("elements/glued corners", hdf5_utils::type<double>());
  auto& all_elems = elements();
  #pragma omp parallel for
  for (Int i_elem = 0; i_elem < all_elems.size(); ++i_elem) {
    all_elems[i_elem].active_shape().record = -1;
    all_elems[i_elem].active_shape().is_new = false;
  }
  for (bool is_def : {0, 1}) {
    auto& elem_view = _dereferenced_elems[is_def];
    dims[0] = elem_view.size();
    dims[1] = 1 + params.n_dim + is_def;
    hid_t elem_dset = make_2d(("elements/" + names[is_def]).c_str(), hdf5_utils::type<Int>());
    for (Int i_elem = 0; i_elem < elem_view.size(); ++i_elem) {
      auto& elem = elem_view[i_elem];
      hdf5_utils::write(elem_dset, i_elem, 0, elem.tree->total_index());
      for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
        hdf5_utils::write<Int>(elem_dset, i_elem, 1 + i_dim, elem.refinement_floor()[i_dim]);
      }
      if (is_def) {
        std::array<std::vector<double>, 2> corners;
        if (elem.fake_shape()) {
          if (elem.fake_shape()->record < 0) elem.fake_shape()->record = n_shape++;
          hdf5_utils::write<Int>(elem_dset, i_elem, 1 + params.n_dim, elem.fake_shape()->record);
          corners = elem.shape().glued_corners();
          for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
            HEXED_ASSERT(corners[0][i_dim] < corners[1][i_dim],
                         str_cat("Corners must be increasing. Actual: ", corners[0][i_dim], ", ", corners[1][i_dim]))
          }
        } else {
          hdf5_utils::write<Int>(elem_dset, i_elem, 1 + params.n_dim, -1);
          corners[0] = std::vector<double>(params.n_dim, 0.0);
          corners[1] = std::vector<double>(params.n_dim, 0.0);
        }
        for (int corner_sign : {0, 1}) {
          for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
            hdf5_utils::write(corner_dset, i_elem, params.n_dim*corner_sign + i_dim, corners[corner_sign][i_dim]);
          }
        }
      }
    }
    H5Dclose(elem_dset);
  }
  H5Gclose(H5Gcreate(file, "shapes", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
  dims[0] = n_shape;
  dims[1] = 8 + params.n_vertices()*3;
  hid_t order1_dset = make_2d("shapes/order1", hdf5_utils::type<double>());
  dims[1] = 2;
  hid_t bf_dset = make_2d("shapes/boundary faces", hdf5_utils::type<Int>());
  dims[0] = params.n_dim == 3 ? _blocks.faces_3d().size() : _blocks.edges_2d().size();
  dims[1] = 3*params.n_face_qpoint();
  hid_t bb_dset = make_2d("warping", hdf5_utils::type<double>());
  Int i_bb = 0;
  for (Int i_elem = 0; i_elem < _dereferenced_elems[1].size(); ++i_elem) {
    auto& elem = _dereferenced_elems[1][i_elem];
    if (elem.fake_shape()) if (!elem.fake_shape()->is_new) {
      Int i_shape = elem.fake_shape()->record;
      elem.fake_shape()->is_new = true;
      Int i_bf = elem.fake_shape()->boundary_face();
      hdf5_utils::write(bf_dset, i_shape, 0, i_bf);
      Int j_bb = -1;
      if (i_bf != next::Mesh_blocks::no_face) {
        j_bb = i_bb++;
        Array<double> points = elem.fake_shape()->boundary_block()->points();
        for (int i = 0; i < 3*params.n_face_qpoint(); ++i) {
          hdf5_utils::write(bb_dset, j_bb, i, points[i]);
        }
      }
      hdf5_utils::write(bf_dset, i_shape, 1, j_bb);
      for (int i_dim = 0; i_dim < 3; ++i_dim) {
        hdf5_utils::write(order1_dset, i_shape,     i_dim, elem.fake_shape()->nominal_position()(i_dim));
        hdf5_utils::write(order1_dset, i_shape, 3 + i_dim, elem.fake_shape()->nominal_shape()(i_dim));
      }
      for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
        Mat<3> pos = elem.fake_shape()->vertex(i_vert).point({});
        for (int i_dim = 0; i_dim < 3; ++i_dim) {
          hdf5_utils::write(order1_dset, i_shape, 6 + i_vert*3 + i_dim, pos(i_dim));
        }
      }
    }
  }
  H5Dclose(corner_dset);
  H5Dclose(order1_dset);
  H5Dclose(bf_dset);
  H5Dclose(bb_dset);
  H5Fclose(file);
  #pragma omp parallel for
  for (Int i_elem = 0; i_elem < all_elems.size(); ++i_elem) {
    all_elems[i_elem].active_shape().record = 0;
    all_elems[i_elem].active_shape().is_new = false;
  }
  printers::log("end Accessible_mesh::write\n");
}

Accessible_mesh::Accessible_mesh(Storage_params par, std::string file_name,
                                 std::vector<std::shared_ptr<Flow_bc>> extremal_bcs,
                                 Turbulence_model turb, std::shared_ptr<Surface_geom> geometry,
                                 std::shared_ptr<Flow_bc> surface_bc)
: Accessible_mesh(par, turb) {
  printers::log("start construct mesh from file\n");
  HEXED_ASSERT(int(extremal_bcs.size()) == 2*params.n_dim, "Wrong number of `extremal_bcs`")
  bound_conds = extremal_bcs;
  HEXED_ASSERT(bool(surface_bc) == bool(geometry.use_count()),
               "You must specify both surface geometry and surface boundary condition or neither.");
  if (surface_bc) {
    bound_conds.push_back(surface_bc);
    surf_geom = geometry;
    _has_surface = true;
  }
  _container.read(file_name);
  _container.check_tree_pointers();
  int has_elems = bool(_container.size());
  if (has_elems) {
    _tree = _container.find_index(0); // make `_tree` the root iff we have it
    HEXED_ASSERT(_container.front().n_dim == params.n_dim, "dimensionality mismatch")
    hid_t file = H5Fopen(str_cat(file_name, ".rank", world_rank(), ".mesh.h5").c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    hsize_t dims[2];
    hid_t order1_dset = H5Dopen(file, "shapes/order1", H5P_DEFAULT);
    hid_t bf_dset = H5Dopen(file, "shapes/boundary faces", H5P_DEFAULT);
    {
      hid_t sp = H5Dget_space(order1_dset);
      H5Sget_simple_extent_dims(sp, dims, nullptr);
      H5Sclose(sp);
    }
    hid_t bb_dset = H5Dopen(file, "warping", H5P_DEFAULT);
    std::vector<std::shared_ptr<next::Element_shape>> shapes;
    for (Int i_shape = 0; i_shape < (Int)dims[0]; ++i_shape) {
      Int i_bf = hdf5_utils::read<Int>(bf_dset, i_shape, 0);
      Mat<3> nom_pos;
      Mat<3> nom_shape;
      for (int i_dim = 0; i_dim < 3; ++i_dim) {
        nom_pos(i_dim) = hdf5_utils::read<double>(order1_dset, i_shape, i_dim);
        nom_shape(i_dim) = hdf5_utils::read<double>(order1_dset, i_shape, 3 + i_dim);
      }
      shapes.push_back(std::make_shared<next::Element_shape>(_blocks.create_element(nom_pos, nom_shape, i_bf)));
      auto& shape = *shapes.back();
      for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
        Mat<3> vert_pos;
        for (int i_dim = 0; i_dim < 3; ++i_dim) {
          vert_pos(i_dim) = hdf5_utils::read<double>(order1_dset, i_shape, 6 + i_vert*3 + i_dim);
        }
        shape.vertex(i_vert).set_pos(vert_pos);
      }
      if (i_bf != next::Mesh_blocks::no_face) {
        Int i_bb = hdf5_utils::read<Int>(bf_dset, i_shape, 1);
        std::vector<Int> s(params.n_dim - 1, params.row_size);
        s.insert(s.begin(), 3);
        Array<double> points(s);
        for (int i = 0; i < 3*params.n_face_qpoint(); ++i) {
          points[i] = hdf5_utils::read<double>(bb_dset, i_bb, i);
        }
        shape.boundary_block()->set_points(points);
      }
    }
    std::string names [2] {"cartesian", "deformed"};
    hid_t corner_dset = H5Dopen(file, "elements/glued corners", H5P_DEFAULT);
    for (bool is_def : {0, 1}) {
      hid_t elem_dset = H5Dopen(file, ("elements/" + names[is_def]).c_str(), H5P_DEFAULT);
      {
        hid_t sp = H5Dget_space(elem_dset);
        H5Sget_simple_extent_dims(sp, dims, nullptr);
        H5Sclose(sp);
      }
      for (Int i_elem = 0; i_elem < (Int)dims[0]; ++i_elem) {
        Int index = hdf5_utils::read<Int>(elem_dset, i_elem, 0);
        Tree* t = _container.find_index(index);
        HEXED_ASSERT(t, "Tree index not found.")
        Element& elem = _add_element(*t, is_def);
        elem.create_shape(_blocks);
        elem.record = 0;
        for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
          elem.refinement_floor()[i_dim] = hdf5_utils::read<Int>(elem_dset, i_elem, 1 + i_dim);
        }
        if (is_def) {
          Int fake_shape = hdf5_utils::read<Int>(elem_dset, i_elem, 1 + params.n_dim);
          if (fake_shape >= 0) {
            std::array<std::vector<double>, 2> corners;
            for (int corner_sign : {0, 1}) {
              for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
                double c = hdf5_utils::read<double>(corner_dset, i_elem, params.n_dim*corner_sign + i_dim);
                corners[corner_sign].push_back(c);
              }
            }
            elem.glue_shape(shapes[fake_shape], corners);
          }
        }
      }
      H5Dclose(elem_dset);
    }
    H5Dclose(corner_dset);
    H5Dclose(order1_dset);
    H5Dclose(bf_dset);
    H5Dclose(bb_dset);
    H5Fclose(file);
  }
  #if HEXED_USE_MPI
  int n_proc_with_elem = 0;
  MPI_Allreduce(&has_elems, &n_proc_with_elem, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  _is_distributed = n_proc_with_elem > 1;
  #endif
  purge();
  _container.update_indices();
  connect_new();
  printers::log("end construct mesh from file\n");
}

void write_polymesh_file(std::string dir_name, std::string name, std::string cls, int n_entries,
                         std::function<std::string(int)> entries, std::string note = "") {
  std::ofstream file(dir_name + name);
  file
    << "// this file was generated for OpenFOAM by Hexed, an open-source mesher and CFD solver\n"
    << "// https://github.com/ARTLab-GT/hexed\n\n"
    << "FoamFile\n"
    << "{\n"
    << "    version 2.0;\n"
    << "    format ascii;\n";
  if (!note.empty()) file << "    note \"" << note << "\";\n";
  file
    << "    class " << cls << ";\n"
    << "    location \"constant/polyMesh\";\n"
    << "    object " << name << ";\n"
    << "}\n"
    << "\n" << n_entries << "\n(\n";
  for (int i_entry = 0; i_entry < n_entries; ++i_entry) file << "    " << entries(i_entry) << "\n";
  file << ")\n";
}

void Accessible_mesh::export_polymesh(std::string dir_name) {
  #if 0
  dir_name = dir_name + "polyMesh/";
  if (std::filesystem::exists(dir_name)) std::filesystem::remove_all(dir_name);
  std::filesystem::create_directory(dir_name);
  auto verts = _blocks.verts();
  auto& bound_cons = boundary_connections();
  auto& elems = elements();
  auto& elem_cons = element_connections();
  int n_internal = elem_cons.size();
  int n_faces = n_internal + bound_cons.size();
  std::string face_note = format_str(200, "nPoints:%i nCells:%i nFaces:%i nInternalFaces:%i",
                                     verts.size(), elems.size(), n_faces, n_internal);
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) elems[i_elem].record = i_elem;
  write_polymesh_file(dir_name, "points", "vectorField", verts.size(), [&](int i_vert) {
    next::Vertex& vert = verts[i_vert];
    vert.record.clear();
    vert.record.push_back(i_vert);
    return format_str(100, "(%.20e %.20e %.20e)", vert.point({})[0], vert.point({})[1], vert.point({})[2]);
  });
  std::vector<int> owners(n_faces);
  std::vector<int> neighbors(n_internal);
  std::vector<std::vector<int>> faces(n_faces);
  int i_face = 0;
  auto add_verts = [&](Element& elem, int i_dim, int face_sign, bool flip) {
    auto& verts = faces[i_face++];
    for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
      if ((i_vert/math::pow(2, params.n_dim - i_dim - 1))%2 == face_sign) {
        verts.push_back(elem.shape().vertex(i_vert).record[0]);
      }
    }
    if ((face_sign != i_dim%2) != flip) std::swap(verts[0], verts[1]);
    else std::swap(verts[2], verts[3]);
  };
  for (int i_con = 0; i_con < elem_cons.size(); ++i_con) {
    auto& con = elem_cons[i_con];
    int owner_side = con.element(1).record < con.element(0).record;
    owners[i_face] = con.element(owner_side).record;
    neighbors[i_face] = con.element(!owner_side).record;
    int finer_side = con.element(1).refinement_level() > con.element(0).refinement_level();
    auto dir = con.get_direction();
    add_verts(con.element(finer_side), dir.i_dim[finer_side], dir.face_sign[finer_side], finer_side != owner_side);
  }
  std::vector<int> n_bound_cons(bound_conds.size(), 0);
  std::vector<int> bc_starts(bound_conds.size(), n_internal);
  std::vector<std::string> bc_names(bound_conds.size());
  std::vector<std::string> bc_types(bound_conds.size());
  for (int i_bc = 0; i_bc < int(bound_conds.size()); ++i_bc) {
    for (int i_con = 0; i_con < bound_cons.size(); ++i_con) {
      auto& con = bound_cons[i_con];
      if (con.bound_cond_serial_n() == i_bc) {
        ++n_bound_cons[i_bc];
        owners[i_face] = con.element().record;
        add_verts(con.element(), con.i_dim(), con.inside_face_sign(), false);
      }
    }
    if (i_bc) bc_starts[i_bc] = bc_starts[i_bc - 1] + n_bound_cons[i_bc - 1];
    if (tree) {
      if (i_bc == 2*params.n_dim) {
        bc_names[i_bc] = "surface_bc";
        bc_types[i_bc] = "wall";
      } else {
        bc_names[i_bc] = format_str(100, "extremal_bc%i%i", i_bc/2, i_bc%2);
        bc_types[i_bc] = "patch";
      }
    } else {
      bc_names[i_bc] = format_str(100, "bc%i", i_bc);
      bc_types[i_bc] = "patch";
    }
  }
  write_polymesh_file(dir_name, "faces", "faceList", n_faces, [&](int i_entry) {
    auto& verts = faces[i_entry];
    return format_str(100, "4(%i %i %i %i)", verts[0], verts[1], verts[2], verts[3]);
  });
  write_polymesh_file(dir_name, "boundary", "polyBoundaryMesh", bound_conds.size(), [&](int i_bc) {
    return format_str(200, "%s {type %s; nFaces %i; startFace %i;}", bc_names[i_bc].c_str(), bc_types[i_bc].c_str(), n_bound_cons[i_bc], bc_starts[i_bc]);
  });
  write_polymesh_file(dir_name, "owner",     "labelList", n_faces,    [&](int i_entry){return format_str(100, "%i", owners   [i_entry]);}, face_note);
  write_polymesh_file(dir_name, "neighbour", "labelList", n_internal, [&](int i_entry){return format_str(100, "%i", neighbors[i_entry]);}, face_note);
  #endif
}

void Accessible_mesh::visualize_deformed(std::string format, std::string file_name, double time) {
  int nd = params.n_dim;
  auto& elems = elements();
  Int n_def_blocks = 0;
  file_name = str_cat(file_name, "_rank", world_rank());
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    if (elems[i_elem].deformed()) n_def_blocks += nd * params.n_vertices()/2;
  }
  auto vis_elems = Visualizer::create("default", nd, 1, file_name, {"last_improve_iters"}, time, Visualizer::block,
                                      false, n_def_blocks, 2, 0, 0);
  for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    auto& elem = elems[i_elem];
    if (!elem.deformed()) continue;
    for (int i_dim = 0; i_dim < nd; ++i_dim) {
      for (int i_edge = 0; i_edge < params.n_vertices()/2; ++i_edge) {
        Array<double> pos({3, 2});
        Array<double> data({1, 2});
        for (int i_end = 0; i_end < 2; ++i_end) {
          int i_vert = i_end*math::pow(2, nd - 1 - i_dim);
          for (int j_dim = 0; j_dim < nd - 1; ++j_dim) {
            i_vert += i_edge/math::pow(2, nd - 2 - j_dim)%2*math::pow(2, nd - 1 - j_dim - (j_dim >= i_dim));
          }
          auto& vert = elem.active_shape().vertex(i_vert);
          pos.column(i_end).vector() = vert.unwarped_point();
          data[i_end] = vert.last_improve_iters();
        }
        vis_elems->write_block(pos, data);
      }
    }
  }
}

void Accessible_mesh::visualize(std::string format, std::string file_name, double time) {
  printers::log("start Accessible_mesh::visualize\n");
  if (_is_distributed) file_name = str_cat(file_name, "_rank", world_rank());
  std::vector<next::Element_shape*> shapes;
  auto& elems = elements();
  for (Int i_elem = 0; i_elem < elems.size(); ++i_elem) {
    if (elems[i_elem].has_shape()) shapes.push_back(&elems[i_elem].shape());
  }
  auto seq = next::Sequence<next::Element_shape*>::vector_view(shapes).dereference<const next::Block&>();
  next::Block::visualize(format, file_name, seq, _basis.boundary(), time);
  printers::log("end Accessible_mesh::visualize\n");
}

void Accessible_mesh::balance_load(int n_target_procs) {
  #if HEXED_USE_MPI
  printers::log("start balance_load");
  int ws = world_size();
  if (n_target_procs == 0) n_target_procs = ws;
  printers::log(" for ", n_target_procs, " procs\n");
  HEXED_ASSERT(n_target_procs <= ws, "`n_target_procs` must not exceed `world_size()`");
  int vert_size = 3*params.n_vertices();
  _is_distributed = true;
  _container.update_indices();
  Int n_elem = elems.size();
  {
    Int send_buf = n_elem;
    MPI_Allreduce(&send_buf, &n_elem, 1, mpi_Int, MPI_SUM, MPI_COMM_WORLD);
  }
  Int n_per_proc = (n_elem + n_target_procs - 1)/n_target_procs;
  printers::log("start set_elem_ranks\n");
  auto set_elem_ranks = [n_elem, n_per_proc](Tree& t) {
    Tree::Info info = t.info();
    std::multiset<int> ranks;
    if (!info->any_parent()) return;
    Int i_elem = t.element_index();
    if (i_elem >= 0) t.set_target_rank(i_elem/n_per_proc);
  };
  _container.traverse(set_elem_ranks);
  printers::log("end set_elem_ranks\n");
  for (int changed = true; changed;) {
    changed = false;
    printers::log("start set_parent_ranks\n");
    auto set_parent_ranks = [&changed, n_elem, n_per_proc](Tree& t) {
      Tree::Info info = t.info();
      std::multiset<int> ranks;
      if (!info->any_parent()) return;
      if (info->is_fake()) {
        int rank = info->graft_child().info()->target_rank();
        if (info->target_rank() != rank) {
          t.set_target_rank(rank);
          changed = true;
        }
        return;
      }
      auto children = info.children();
      if (children.empty()) {
        // make sure that any complete set of element siblings is on the same rank to permit coarsening
        auto par_info = info.parent().info();
        if (par_info) {
          std::vector<Tree::Info> siblings;
          for (Tree::Address child : par_info.children()) siblings.push_back(child.info());
          if (std::all_of(siblings.begin(), siblings.end(), [](Tree::Info& i){return i->element_index() >= 0;})) {
            int target_rank = siblings[0]->target_rank();
            if (target_rank != t.get_target_rank()) {
              changed = true;
              t.set_target_rank(target_rank);
            }
          }
        }
      } else {
        for (Tree::Address child : children) ranks.insert(child.info()->target_rank());
        if (ranks.count(world_rank()) < children.size()/2) {
          auto comp = [&ranks](Int r0, Int r1) {return ranks.count(r0) < ranks.count(r1);};
          int target_rank = *std::max_element(ranks.begin(), ranks.end(), comp);
          if (target_rank != t.get_target_rank()) {
            changed = true;
            t.set_target_rank(target_rank);
          }
        }
      }
    };
    _container.traverse([](Tree&){}, set_parent_ranks, true);
    int send_buf = changed;
    MPI_Allreduce(&send_buf, &changed, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    printers::log("end set_parent_ranks\n");
  }
  std::vector<Element*> elem_ptrs;
  auto assign_elems = [&](Tree& t) {
    if (t.elem) elem_ptrs.push_back(t.elem.get());
  };
  _container.traverse(assign_elems);
  for (int send_rank = 0; send_rank < ws; ++send_rank) {
    printers::log("start send from rank ", send_rank, "\n");
    if (world_rank() == send_rank) {
      printers::log("start send leaves\n");
      for (Int i_elem = 0; i_elem < Int(elem_ptrs.size()); ++i_elem) {
        Element& elem = *elem_ptrs[i_elem];
        Tree& t = *elem.tree;
        int rank = t.get_target_rank();
        if (rank == world_rank()) {
          elem.record = 0;
        } else {
          Array<int> data_light({params.n_dim + 4});
          data_light(0, params.n_dim) = elem.refinement_floor();
          data_light[params.n_dim] = elem.deformed();
          data_light[params.n_dim + 1] = elem.mask();
          data_light[params.n_dim + 2] = elem.active_shape().boundary_face();
          data_light[params.n_dim + 3] = elem.has_shock;
          MPI_Send(data_light.data(), data_light.size(), MPI_INT, rank, tag::send_elem, MPI_COMM_WORLD);
          Array<Int> coords = elem.tree->coordinates();
          MPI_Send(coords.data(), coords.size(), mpi_Int, rank, tag::send_elem, MPI_COMM_WORLD);
          _container.send(t, rank);
          MPI_Send(elem.state(), elem.data_size(), MPI_DOUBLE, rank, tag::send_elem, MPI_COMM_WORLD);
          if (elem.deformed()) {
            Array<double> shape_data({vert_size + 6 + 2*params.n_dim});
            auto& ac = elem.active_shape();
            Array<double> vertex_data = shape_data(0, vert_size).reshaped({whatever, 3});
            for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
              auto& vert = ac.vertex(i_vert);
              vertex_data(i_vert).vector() = vert.point({});
            }
            shape_data(vert_size, vert_size + params.n_dim).vector() = ac.nominal_position();
            shape_data(vert_size + params.n_dim, vert_size + 2*params.n_dim).vector() = ac.nominal_shape();
            auto gc = elem.shape().glued_corners();
            for (int sign : {0, 1}) {
              for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
                shape_data[3*params.n_vertices() + 6 + sign*params.n_dim + i_dim] = gc[sign][i_dim];
              }
            }
            MPI_Send(shape_data.data(), shape_data.size(), MPI_DOUBLE, rank, tag::send_shape, MPI_COMM_WORLD);
            if (elem.active_shape().boundary_face() != next::Mesh_blocks::no_face) {
              Array<double> points = elem.active_shape().boundary_block()->points();
              MPI_Send(points.data(), points.size(), MPI_DOUBLE, rank, tag::send_shape, MPI_COMM_WORLD);
            }
          }
          elem.record = 2;
        }
      }
      for (int rank = 0; rank < ws; ++rank) if (rank != world_rank()) {
        std::vector<int> data_light(params.n_dim + 4, -1);
        MPI_Send(data_light.data(), data_light.size(), MPI_INT, rank, tag::send_elem, MPI_COMM_WORLD);
      }
      printers::log("end send leaves. start send parents\n");
      auto after = [ws, this](Tree& t) {
        if (t.get_target_rank() != world_rank()) _container.send(t, t.get_target_rank());
      };
      _container.traverse([](Tree&){}, after, true);
      printers::log("end send parents. start barrier\n");
      MPI_Request request;
      MPI_Ibarrier(MPI_COMM_WORLD, &request);
      MPI_Wait(&request, MPI_STATUS_IGNORE);
      printers::log("end barrier\n");
      #pragma omp critical(hexed_lock)
      {
        Dynamic_window::lock(world_rank(), true);
        Dynamic_window::unlock(world_rank());
      }
      purge();
      for (auto& elem_vector : _elements) {
        auto comp = [](std::unique_ptr<Element>& elem0, std::unique_ptr<Element>& elem1) {
          return elem0->tree->element_index() < elem1->tree->element_index();
        };
        std::sort(elem_vector.begin(), elem_vector.end(), comp);
      }
    } else {
      printers::log("start receive leaves\n");
      while (true) {
        Array<int> data_light({params.n_dim + 4});
        MPI_Recv(data_light.data(), data_light.size(), MPI_INT, send_rank, tag::send_elem, MPI_COMM_WORLD,
                 MPI_STATUS_IGNORE);
        if (data_light[0] == -1) break;
        Array<Int> coords({params.n_dim});
        MPI_Recv(coords.data(), coords.size(), mpi_Int, send_rank, tag::send_elem, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        int bf = data_light[params.n_dim + 2];
        Tree& elem_tree = _container.recv(send_rank);
        Element& elem = _add_element(elem_tree, data_light[params.n_dim]);
        elem.set_mask(data_light[params.n_dim + 1]);
        elem.record = 0;
        elem.refinement_floor() = data_light(0, params.n_dim);
        elem.has_shock = data_light[params.n_dim + 3];
        MPI_Recv(elem.state(), elem.data_size(), MPI_DOUBLE, send_rank, tag::send_elem, MPI_COMM_WORLD,
                 MPI_STATUS_IGNORE);
        if (elem.deformed()) {
          Array<double> shape_data({vert_size + 6 + 2*params.n_dim});
          MPI_Recv(shape_data.data(), shape_data.size(), MPI_DOUBLE, send_rank, tag::send_shape, MPI_COMM_WORLD,
                   MPI_STATUS_IGNORE);
          Mat<3> nom_pos = resize(shape_data(vert_size, vert_size + params.n_dim).vector(), 3);
          Mat<3> nom_shape = resize(shape_data(vert_size + params.n_dim, vert_size + 2*params.n_dim).vector(), 3);
          auto shape = std::make_shared<next::Element_shape>(_blocks.create_element(nom_pos, nom_shape, bf));
          Array<double> vertex_data = shape_data(0, vert_size).reshaped({whatever, 3});
          for (int i_vert = 0; i_vert < params.n_vertices(); ++i_vert) {
            shape->vertex(i_vert).set_pos(vertex_data(i_vert).vector());
          }
          if (bf != next::Mesh_blocks::no_face) {
            Array<double> points({3, math::pow(shape->row_size(), params.n_dim - 1)});
            MPI_Recv(points.data(), points.size(), MPI_DOUBLE, send_rank, tag::send_shape, MPI_COMM_WORLD,
                     MPI_STATUS_IGNORE);
            shape->boundary_block()->set_points(points());
          }
          std::array<std::vector<double>, 2> glued_corners;
          for (int sign : {0, 1}) {
            for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
              glued_corners[sign].push_back(shape_data[3*params.n_vertices() + 6 + sign*params.n_dim + i_dim]);
            }
          }
          elem.glue_shape(shape, glued_corners);
        }
      }
      printers::log("end receive leaves. start receiving parents\n");
      MPI_Request request;
      MPI_Ibarrier(MPI_COMM_WORLD, &request);
      while (true) {
        int flag;
        MPI_Test(&request, &flag, MPI_STATUS_IGNORE);
        if (flag) break;
        MPI_Status status;
        MPI_Iprobe(MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &flag, &status);
        if (flag) {
          HEXED_ASSERT(status.MPI_TAG == tag::container_send, str_cat("unexpected tag ", status.MPI_TAG))
          _container.recv(status.MPI_SOURCE);
        }
      }
      printers::log("end receiving parents. start wait barrier\n");
      MPI_Wait(&request, MPI_STATUS_IGNORE);
      printers::log("end wait barrier\n");
    }
    MPI_Barrier(MPI_COMM_WORLD);
    #pragma omp critical(hexed_lock)
    {
      Dynamic_window::lock(world_rank(), true);
      Dynamic_window::unlock(world_rank());
    }
    printers::log("end send from rank ", send_rank, "\n");
  }
  connect_new();
  if (_has_surface) {
    auto verts = _blocks.verts();
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (auto& vert : verts) {
      vert.wall_distance = (resize(vert.point({}), params.n_dim)
                            - surf_geom->nearest_point(vert.point({})).point()).norm();
    }
  }
  _container.check_tree_pointers();
  _container.update_indices();
  if (is_distributed()) MPI_Barrier(MPI_COMM_WORLD);
  printers::log("end balance_load\n");
  #endif
}

}
