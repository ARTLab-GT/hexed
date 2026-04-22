#ifndef HEXED_MPI_HPP_
#define HEXED_MPI_HPP_
#include "config.hpp"
#if HEXED_USE_MPI
#include <mpi.h>
#endif

namespace hexed {

#if HEXED_USE_MPI
const MPI_Datatype mpi_Int = MPI_LONG;
typedef MPI_Win Window_t;
typedef MPI_Aint Mpi_ptr;
const Mpi_ptr Mpi_nullptr = 0;
#else
typedef int Window_t;
typedef std::uintptr_t Mpi_ptr;
const Mpi_ptr Mpi_nullptr = reinterpret_cast<Mpi_ptr>(nullptr);
#endif

class Mpi {
  public:
  Mpi(int argc, char** argv);
  virtual ~Mpi();
  static Window_t dynamic_window();
  private:
  static bool _init;
  static Window_t _dyn_win;
};

//! \brief If compiled with MPI, returns the process rank in `MPI_COMM_WORLD`. If not, returns 0.
int world_rank();
//! \brief If compiled with MPI, returns the number of processes in `MPI_COMM_WORLD`. If not, returns 1.
int world_size();
//! \brief If compiled with MPI, performs a barrier on `MPI_COMM_WORLD`. If not, does nothing.
void world_barrier();

namespace tag {
  const int null /******************************/ = 0;
  const int update_inds_next /******************/ = 1;
  const int update_inds_data /******************/ = 2;
  const int update_inds_result /****************/ = 3;
  const int container_send /********************/ = 4;
  const int send_elem /*************************/ = 5;
  const int send_shape /************************/ = 6;
  const int rf_construct /**********************/ = 7;
  const int n_cons /****************************/ = 8;
  const int remote_face_plan /******************/ = 9;
}

}
#endif
