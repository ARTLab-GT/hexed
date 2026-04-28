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
               "This MPI implementation does not provide sufficient thread support.", assert::Not_implemented_error)
  MPI_Win_create_dynamic(MPI_INFO_NULL, MPI_COMM_WORLD, &_dyn_win);
  #else
  _dyn_win = 0;
  #endif
}

Window_t Mpi::dynamic_window() {return _dyn_win;}

Mpi::~Mpi() {
  #if HEXED_USE_MPI
  MPI_Win_free(&_dyn_win);
  MPI_Finalize();
  #endif
}

bool Mpi::_init = false;
Window_t Mpi::_dyn_win;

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

void world_barrier() {
  #if HEXED_USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
  #endif
}

Mpi_ptr get_mpi_address(void* ptr) {
  Mpi_ptr mpi_addr;
  #if HEXED_USE_MPI
  MPI_Get_address(ptr, &mpi_addr);
  #else
  mpi_addr = reinterpret_cast<Mpi_ptr>(ptr);
  #endif
  return mpi_addr;
}

}
