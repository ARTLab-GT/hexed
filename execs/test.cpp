#include <catch2/catch_session.hpp>
#include <hexed/Mpi.hpp>
#if HEXED_THREADED
#include <omp.h>
#endif

int main(int argc, char* argv[]) {
  hexed::Mpi mpi(argc, argv);
  #if HEXED_THREADED
  omp_set_num_threads(std::min(omp_get_max_threads(), hexed::config::n_threads));
  #endif
  return Catch::Session().run(argc, argv);
}
