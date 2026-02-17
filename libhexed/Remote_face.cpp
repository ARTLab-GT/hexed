#include <hexed/config.hpp>
#if HEXED_USE_MPI
#include <mpi.h>
#endif
#include <hexed/Remote_face.hpp>

namespace hexed {

Remote_face::Remote_face(int rank, Storage_params params, bool is_def, Int i_elem, int i_face)
: _rank{rank}
, _i_elem{i_elem}
, _is_assoc{true}
, _area{-1.}
, _associated{std::make_unique<Face>(params, i_face/2, i_face%2, is_def)}
, _connected(this)
{
  _associated->associate(*this);
}

Int get_index(Face& f) {
  HEXED_ASSERT(f.element(), "Face is not associated with an element.")
  HEXED_ASSERT(f.element()->tree, "Element does not have a tree.")
  return f.element()->tree->element_index;
}

Remote_face::Remote_face(int rank, Face& f)
: _rank{rank}
, _i_elem{get_index(f)}
, _is_assoc{false}
, _area{f.nominal_area()}
, _connected(this)
{
  f.connect(_connected);
}

int Remote_face::rank() const {return _rank;}
Int Remote_face::element_index() const {return _i_elem;}
Int Remote_face::total_index() {return 2*face().storage_params().n_dim*_i_elem + face().i_face();}

Face& Remote_face::face() {
  HEXED_ASSERT(_associated || _connected, "no face")
  return _associated ?  *_associated : *_connected;
}

double Remote_face::nominal_area() const {return _area;}

#if HEXED_USE_MPI
void Remote_face::transfer(bool direction, std::function<Array<double>(Face&)> access) {
  Int index = 2*face().storage_params().n_dim*_i_elem + face().i_face();
  HEXED_ASSERT(_associated || _connected, "no face")
  if (direction == bool(_associated)) {
    MPI_Send(&index, 1, mpi_Int, _rank, 0, MPI_COMM_WORLD);
    Array<double> arr = access(face());
    MPI_Send(arr.data(), arr.size(), MPI_DOUBLE, _rank, 0, MPI_COMM_WORLD);
  } else {
    Int other_index;
    MPI_Recv(&other_index, 1, mpi_Int, _rank, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    HEXED_ASSERT(other_index == index, "Messages out of order.")
    Array<double> arr = access(face());
    MPI_Recv(arr.data(), arr.size(), MPI_DOUBLE, _rank, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  }
}
#endif

}
