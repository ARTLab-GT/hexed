#include <hexed/Face.hpp>

namespace hexed {

Face::Face(Storage_params params, int i_d, int s, bool is_def, double* data)
: w_f{0}
, _params{params}
, _i_dim{i_d}
, _sign{s}
, _is_def{is_def}
, _neighbor_connection(this)
, _face_ref_fine(this)
, _remote_face_con(this)
, _n_face_qpoint{params.n_qpoint()/params.row_size}
, _n_state{std::max(2*params.n_var, params.n_dim + params.n_advection(params.row_size))}
, _n_normal{is_def*params.n_dim}
, _discontinuity({2, params.n_var})
, _storage({(_n_state + _n_normal)*_n_face_qpoint + params.n_var}, data)
, _data{_storage(0, (_n_state + _n_normal)*_n_face_qpoint).reshaped({whatever, _n_face_qpoint})}
, _flow_state{_data(0, 2*_params.n_var).reshaped({2, _params.n_var, _n_face_qpoint})}
, _advection_state{_data(0, _params.n_dim + _params.n_advection(_params.row_size))}
, _full_state{_data(0, _n_state)}
, _normal{_data(_n_state, _n_state + _n_normal)}
, _adjoint{_storage((_n_state + _n_normal)*_n_face_qpoint, end)}
{
  _discontinuity = 0;
  _adjoint = 0;
  _data = 0;
}

// this is a macro rather than a member function so that you can see what `associate` overload it was called from
#define ASSERT_NOT_ASSOCIATED \
  HEXED_ASSERT(!_element, "already associated with an `Element`") \
  HEXED_ASSERT(!_face_ref_coarse, "already associated with a `Face_refinement`") \
  HEXED_ASSERT(!_boundary_connection, "already associated with a `Boundary_connection`") \
  HEXED_ASSERT(!_remote_face_assoc, "already associated with a `Remote_face`") \

void Face::associate(Element& elem) {
  ASSERT_NOT_ASSOCIATED
  _element.set(&elem);
}

void Face::associate(Face_refinement& ref) {
  ASSERT_NOT_ASSOCIATED
  _face_ref_coarse.set(&ref);
}

void Face::associate(Boundary_connection& con) {
  ASSERT_NOT_ASSOCIATED
  _boundary_connection.set(&con);
}

void Face::associate(Remote_face& f) {
  ASSERT_NOT_ASSOCIATED
  _remote_face_assoc.set(&f);
}

#define ASSERT_NOT_CONNECTED \
  HEXED_ASSERT(!_neighbor_connection, "already connected to a `Neighbor_connection`") \
  HEXED_ASSERT(!_face_ref_fine, "already connected to a `Face_refinement`") \
  HEXED_ASSERT(!_remote_face_con, "already connected to a `Remote_face`") \

void Face::connect(Reciprocal_ptr<Neighbor_connection, Face>& con) {
  ASSERT_NOT_CONNECTED
  _neighbor_connection.pair(con);
}

void Face::connect(Reciprocal_ptr<Face_refinement, Face>& ref) {
  ASSERT_NOT_CONNECTED
  _face_ref_fine.pair(ref);
}

void Face::connect(Reciprocal_ptr<Remote_face, Face>& remote) {
  ASSERT_NOT_CONNECTED
  _remote_face_con.pair(remote);
}

void Face::disconnect() {
  _neighbor_connection.unpair();
  _face_ref_fine.unpair();
}

Array<double> Face::discontinuity() {return _discontinuity();}

Array<double> Face::adjoint() {return _adjoint();}

Array<double> Face::flow_state() {
  return _flow_state();
}

Array<double> Face::advection_state() {
  return _advection_state();
}

Array<double> Face::full_state() {
  return _full_state();
}

Array<double> Face::normal() {
  return _normal();
}

Array<double> Face::fqpoint_data() {
  return _data();
}

int Face::mask() const {
  if (_element) {
    return _element->mask();
  } else if (_boundary_connection) {
    return -1;
  } else if (_face_ref_coarse) {
    return _face_ref_coarse->coarse().mask();
  } else if (_remote_face_assoc) {
    return _remote_face_assoc->mask();
  }
  HEXED_THROW("`Face` must be associated to call `mask()`.") throw;
}

double Face::nominal_area() const {
  if (_element) {
    double area = 1;
    for (int i_dim = 0; i_dim < _params.n_dim; ++i_dim) if (i_dim != _i_dim) {
      area *= _element->nominal_shape(i_dim);
    }
    return area;
  } else if (_boundary_connection) {
    return _boundary_connection->inside().nominal_area();
  } else if (_face_ref_coarse) {
    return _face_ref_coarse->coarse().nominal_area()/2;
  } else if (_remote_face_assoc) {
    return _remote_face_assoc->nominal_area();
  }
  HEXED_THROW("`Face` must be associated to call `nominal_area()`.") throw;
}

Element* Face::find_element() {
  if (_element) {
    return _element.get();
  } else if (_boundary_connection || _remote_face_assoc) {
    return nullptr;
  } else if (_face_ref_coarse) {
    return _face_ref_coarse->coarse().find_element();
  }
  HEXED_THROW("`Face` must be associated to call `find_element()`.") throw;
}

std::string Face::connection_descript() const {
  if (_neighbor_connection) return "Connected to a `Neighbor_connection`";
  if (_face_ref_fine) return "Connected to a `Face_refinement`";
  if (_remote_face_con) return "Connected to a `Remote_face`";
  return "Not connected.";
}

std::string Face::association_descript() const {
  if (_element) return "Associated with an `Element`";
  if (_face_ref_coarse) return "Associated with a `Face_refinement`";
  if (_boundary_connection) return "Associated with a `Boundary_connection`";
  if (_remote_face_assoc) return "Associated with a `Remote_face`";
  return "Not associated.";
}

}
