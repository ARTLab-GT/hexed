#include <hexed/Face_refinement.hpp>
#include <hexed/vertex_inds.hpp>

namespace hexed {

Face_refinement::Face_refinement(Face& face, int sdim)
: _coarse{this}
, _split_dim{sdim}
, _fine0{face.storage_params(), face.i_dim(), face.sign(), face.is_deformed()}
, _fine1{face.storage_params(), face.i_dim(), face.sign(), face.is_deformed()}
{
  HEXED_ASSERT(0 <= sdim && sdim < face.storage_params().n_dim - 1, "`split_dim` out of bounds")
  face.connect(_coarse);
  _fine0.associate(*this);
  _fine1.associate(*this);
}

Face& find_terminal_face(Face& face, bool upstream) {
  if (upstream) {
    HEXED_ASSERT(face.associated(), "Face is not associated.")
    if (face.face_ref_coarse()) {
      return find_terminal_face(face.face_ref_coarse()->coarse(), true);
    } else {
      return face;
    }
  } else {
    HEXED_ASSERT(face.connected(), "Face is not connected.")
    if (face.neighbor_connection()) {
      return find_terminal_face(face.neighbor_connection()->opposite_face(face), true);
    } else {
      return find_terminal_face(*face.face_ref_fine()->fine()[0], false);
    }
  }
}

void find_terminal_faces(Face& face, std::vector<Face*>& term, std::vector<int> bounds, bool upstream) {
  if (upstream) {
    HEXED_ASSERT(face.associated(), "Face is not associated.")
    if (face.face_ref_coarse()) {
      find_terminal_faces(face.face_ref_coarse()->coarse(), term, bounds, true);
    } else {
      for (int i = bounds[0]; i < bounds[1]; ++i) {
        for (int j = bounds[2]; j < bounds[3]; ++j) {
          term[2*i + j] = &face;
        }
      }
    }
  } else {
    HEXED_ASSERT(face.connected(), "Face is not connected.")
    if (face.neighbor_connection()) {
      find_terminal_faces(face.neighbor_connection()->opposite_face(face), term, bounds, true);
    } else {
      for (int i_fine = 0; i_fine < 2; ++i_fine) {
        auto& ref = *face.face_ref_fine();
        auto b = bounds;
        b[2*(ref.split_dim() + (ref.coarse().storage_params().n_dim < 3)) + !i_fine] += math::sign(i_fine);
        find_terminal_faces(*ref.fine()[i_fine], term, b, false);
      }
    }
  }
}

std::array<std::vector<Element*>, 2> Face_refinement::elements() {
  auto term = _terminal_faces();
  std::array<std::vector<Element*>, 2> elems;
  for (int i_side : {0, 1}) {
    for (int i_fine = 0; i_fine < (int)term[i_side].size(); ++i_fine) {
      HEXED_ASSERT(term[i_side][i_fine]->element(), "Terminal face has no element.")
      elems[i_side].push_back(term[i_side][i_fine]->element());
    }
  }
  return elems;
}

std::array<std::vector<Face*>, 2> Face_refinement::_terminal_faces() {
  std::array<std::vector<Face*>, 2> term;
  std::array<Face*, 2> start_from {fine()[0], &coarse()};
  auto par = coarse().storage_params();
  int n_fine = par.n_vertices()/2;
  auto dir_rev = _dir_reverse();
  for (int upstream = 0; upstream < 2; ++upstream) {
    int i_side = upstream != dir_rev.second;
    term[i_side].resize(n_fine, nullptr);
    auto& term_face = find_terminal_face(*start_from[upstream], upstream);
    std::vector<int> bounds {0, 1 + (par.n_dim > 2), 0, 1 + (par.n_dim > 1)};
    find_terminal_faces(term_face, term[i_side], bounds, false);
  }
  std::vector<int> fvi = face_vertex_inds(par.n_dim, dir_rev.first);
  std::array<std::vector<Face*>, 2> permuted;
  for (int i_side = 0; i_side < 2; ++i_side) {
    permuted[i_side].resize(n_fine, nullptr);
    for (int i_fine = 0; i_fine < n_fine; ++i_fine) {
      if (dir_rev.second) permuted[i_side][i_fine] = term[i_side][fvi[i_fine]];
      else permuted[i_side][fvi[i_fine]] = term[i_side][i_fine];
    }
    for (Face* p : permuted[i_side]) HEXED_ASSERT(p, "null face")
  }
  return permuted;
}

Connection_direction Face_refinement::get_direction() {
  return _dir_reverse().first;
}

std::pair<Connection_direction, bool> Face_refinement::_dir_reverse() {
  HEXED_ASSERT(_fine0.connected(), "Not connected.")
  if (_fine0.neighbor_connection()) {
    return {_fine0.neighbor_connection()->get_direction(), &_fine0.neighbor_connection()->face(1) == &_fine0};
  }
  return _fine0.face_ref_fine()->_dir_reverse();
}

Kernel_face_refinement Face_refinement::kernel_face_refinement() {
  Kernel_face_refinement kfr;
  for (int is_ldg = 0; is_ldg < 2; ++is_ldg) {
    kfr.coarse[is_ldg] = coarse().flow_state()(is_ldg).data();
    for (int i_fine = 0; i_fine < 2; ++i_fine) {
      kfr.fine[i_fine][is_ldg] = fine()[i_fine]->flow_state()(is_ldg).data();
    }
  }
  kfr.mask = coarse().mask();
  kfr.split_dim = split_dim();
  return kfr;
}

int Face_refinement::mask() {
  int m = -1;
  auto term = _terminal_faces();
  for (int i_side : {0, 1}) {
    auto comp = [](Face* a, Face* b) { return a->mask() < b->mask(); };
    m = std::max(m, (**std::max_element(term[i_side].begin(), term[i_side].end(), comp)).mask());
  }
  return m;
}

}
