#include <hexed/config.hpp>
#include <hexed/Case.hpp>
#include <hexed/Supporting_process.hpp>
#include <hexed/assert.hpp>
#if HEXED_USE_MPI
#include <mpi.h>
#endif

int main(int argc, char* argv[]) {
  #if HEXED_USE_MPI
  int requested_threading = HEXED_THREADED ? MPI_THREAD_FUNNELED : MPI_THREAD_SINGLE;
  int provided_threading;
  MPI_Init_thread(&argc, &argv, requested_threading, &provided_threading);
  HEXED_ASSERT(requested_threading <= provided_threading,
               "This MPI implementation does not provide sufficient thread support.")
  #endif
  #if HEXED_THREADED
  omp_set_num_threads(omp_get_max_threads() - 2);
  #endif
  if (hexed::world_rank() == 0) {
    if (argc == 1) hexed::Case c("interactive.hil");
    else if (argc == 2) hexed::Case c(argv[1]);
    else HEXED_THROW("`hexecute` accepts exactly 0 or 1 arguments", hexed::assert::User_error);
  } else {
    hexed::Case c;
  }
  #if HEXED_USE_MPI
  MPI_Finalize();
  #endif
  return 0;
}
