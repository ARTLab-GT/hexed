#include <hexed/config.hpp>
#if HEXED_USE_MPI
#include <mpi.h>
#endif
#include <hexed/Remote_face.hpp>
#include <hexed/Printer.hpp>

namespace hexed {

const int tag_rf_construct = 100;

Remote_face::Remote_face(int rank, Storage_params params, Int i_elem, int i_face, double* data, Int& displacement)
: _rank{rank}
, _i_elem{i_elem}
, _displacement{displacement}
, _is_assoc{true}
, _mask{-1}
, _area{-1.}
, _connected(this)
{
  int is_def = 0;
  #if HEXED_USE_MPI
  Int other_index;
  MPI_Recv(&other_index, 1, mpi_Int, _rank, tag_rf_construct, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  HEXED_ASSERT(other_index == 2*params.n_dim*i_elem + i_face, "`Remote_face`s constructed out of order.")
  MPI_Recv(&_mask, 1, MPI_INT, _rank, tag_rf_construct, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  MPI_Recv(&_area, 1, MPI_DOUBLE, _rank, tag_rf_construct, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  MPI_Recv(&is_def, 1, MPI_INT, _rank, tag_rf_construct, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  MPI_Send(&displacement, 1, mpi_Int, _rank, tag_rf_construct, MPI_COMM_WORLD);
  #endif
  _associated = std::make_unique<Face>(params, i_face/2, i_face%2, is_def, data);
  _associated->associate(*this);
  displacement += _associated->fqpoint_data().size();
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
, _mask(f.mask())
, _area{f.nominal_area()}
, _connected(this)
{
  f.connect(_connected);
  #if HEXED_USE_MPI
  Int index = 2*face().storage_params().n_dim*_i_elem + face().i_face();
  MPI_Send(&index, 1, mpi_Int, _rank, tag_rf_construct, MPI_COMM_WORLD);
  MPI_Send(&_mask, 1, MPI_INT, _rank, tag_rf_construct, MPI_COMM_WORLD);
  MPI_Send(&_area, 1, MPI_DOUBLE, _rank, tag_rf_construct, MPI_COMM_WORLD);
  int is_def = f.is_deformed();
  MPI_Send(&is_def, 1, MPI_INT, _rank, tag_rf_construct, MPI_COMM_WORLD);
  MPI_Recv(&_displacement, 1, mpi_Int, _rank, tag_rf_construct, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  #endif
}

int Remote_face::rank() const {return _rank;}
Int Remote_face::element_index() const {return _i_elem;}
Int Remote_face::total_index() {return 2*face().storage_params().n_dim*_i_elem + face().i_face();}

Face& Remote_face::face() {
  HEXED_ASSERT(_associated || _connected, "no face")
  return _associated ?  *_associated : *_connected;
}

bool Remote_face::is_associated() const {return _is_assoc;}
int Remote_face::mask() const {return _mask;}
double Remote_face::nominal_area() const {return _area;}

#if HEXED_USE_MPI
void Remote_face::transfer(bool direction, Int start, Int stop) {
  Int index = 2*face().storage_params().n_dim*_i_elem + face().i_face();
  HEXED_ASSERT(_associated || _connected, "no face")
  Array<double> arr = face().fqpoint_data()(start, stop);
  if (direction == bool(_associated)) {
    MPI_Send(&index, 1, mpi_Int, _rank, 0, MPI_COMM_WORLD);
    MPI_Send(arr.data(), arr.size(), MPI_DOUBLE, _rank, 0, MPI_COMM_WORLD);
  } else {
    Int other_index;
    MPI_Recv(&other_index, 1, mpi_Int, _rank, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    HEXED_ASSERT(other_index == index, "Messages out of order.")
    MPI_Recv(arr.data(), arr.size(), MPI_DOUBLE, _rank, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  }
}
#endif

}
