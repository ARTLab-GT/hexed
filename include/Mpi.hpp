#ifndef HEXED_MPI_HPP_
#define HEXED_MPI_HPP_
#include "config.hpp"
#if HEXED_USE_MPI
#include <mpi.h>
#endif

namespace hexed {

class Mpi {
  public:
  Mpi(int argc, char** argv);
  virtual ~Mpi();
  private:
  static bool _init;
};

//! \brief If compiled with MPI, returns the process rank in `MPI_COMM_WORLD`. If not, returns 0.
int world_rank();
//! \brief If compiled with MPI, returns the number of processes in `MPI_COMM_WORLD`. If not, returns 1.
int world_size();

#if HEXED_USE_MPI
const MPI_Datatype mpi_Int = MPI_LONG;
typedef MPI_Win Window_t;
#else
typedef int Window_t;
#endif


}
#endif
