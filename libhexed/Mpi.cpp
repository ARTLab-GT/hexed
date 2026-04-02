#include <hexed/Mpi.hpp>
#include <hexed/assert.hpp>

namespace hexed {

Mpi::Mpi(int argc, char** argv) {
  HEXED_ASSERT(!_init, "Multiple instantiation of singleton `Mpi` class.")
  _init = true;
  #if HEXED_USE_MPI
  int requested_threading = HEXED_THREADED ? MPI_THREAD_FUNNELED : MPI_THREAD_SINGLE;
  int provided_threading;
  MPI_Init_thread(&argc, &argv, requested_threading, &provided_threading);
  HEXED_ASSERT(requested_threading <= provided_threading,
               "This MPI implementation does not provide sufficient thread support.")
  #endif
}

Mpi::~Mpi() {
  #if HEXED_USE_MPI
  MPI_Finalize();
  #endif
}

bool Mpi::_init = false;

int world_rank() {
  int r = 0;
  #if HEXED_USE_MPI
  MPI_Comm_rank(MPI_COMM_WORLD, &r);
  #endif
  return r;
}

int world_size() {
  int s = 1;
  #if HEXED_USE_MPI
  MPI_Comm_size(MPI_COMM_WORLD, &s);
  #endif
  return s;
}

}
