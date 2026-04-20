#include <hexed/config.hpp>
#include <hexed/Case.hpp>
#include <hexed/assert.hpp>
#include <hexed/Mpi.hpp>

int main(int argc, char* argv[]) {
  hexed::Mpi mpi(argc, argv);
  #if HEXED_THREADED
  omp_set_num_threads(std::min(omp_get_max_threads(), hexed::config::n_threads));
  #endif
  if (hexed::world_rank() == 0) {
    if (argc == 1) hexed::Case c("interactive.hil");
    else if (argc == 2) hexed::Case c(argv[1]);
    else HEXED_THROW("`hexecute` accepts exactly 0 or 1 arguments", hexed::assert::User_error);
  } else {
    hexed::Case c;
  }
  return 0;
}
