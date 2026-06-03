#ifndef HEXED_MPI_HPP_
#define HEXED_MPI_HPP_
#include "config.hpp"
#if HEXED_USE_MPI
#include <mpi.h>
#endif

namespace hexed {

#if HEXED_USE_MPI
//! \brief the `MPI_Datatype` for sending a `hexed::Int`
const MPI_Datatype mpi_Int = MPI_LONG;
typedef MPI_Win Window_t;
typedef MPI_Aint Mpi_ptr;
const Mpi_ptr mpi_nullptr = 0;
typedef MPI_Request Request_t;
#else
typedef int Window_t;
typedef std::uintptr_t Mpi_ptr;
const Mpi_ptr mpi_nullptr = reinterpret_cast<Mpi_ptr>(nullptr);
typedef int Request_t;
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
//! \brief Convertes a memory address to an MPI address.
//! \details if compiled with MPI, calls `MPI_Get_address`.
//! Otherwise, just casts the pointer to an `Mpi_ptr`.
Mpi_ptr get_mpi_address(void* ptr);

//! \brief Global list of all tags used in MPI send/receive calls to prevent collisions.
//! \details I originally tried to implement this as an `enum`, but that ended up requiring annoying type conversions.
namespace tag {
  const int null /******************************/ =  0;
  const int update_inds_next /******************/ =  1;
  const int update_inds_data /******************/ =  2;
  const int update_inds_result /****************/ =  3;
  const int container_send /********************/ =  4;
  const int container_read_query /**************/ =  5;
  const int container_read_reply /**************/ =  6;
  const int send_elem /*************************/ =  7;
  const int send_shape /************************/ =  8;
  const int rf_construct /**********************/ =  9;
  const int n_cons /****************************/ = 10;
  const int remote_face_plan /******************/ = 11;
  const int send_face_data /********************/ = 12;
}

}
#endif
