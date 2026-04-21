#include <fstream>
#include <catch2/catch_session.hpp>
#include <hexed/Mpi.hpp>
#include <hexed/Printer.hpp>
#if HEXED_THREADED
#include <omp.h>
#endif

int main(int argc, char* argv[]) {
  hexed::Mpi mpi(argc, argv);
  #if HEXED_THREADED
  omp_set_num_threads(std::min(omp_get_max_threads(), hexed::config::n_threads));
  #endif
  std::unique_ptr<std::ofstream> log_file = std::make_unique<std::ofstream>(hexed::str_cat("log_rank", hexed::world_rank(), ".txt"));
  hexed::printers::log.printers.push_back(std::make_shared<hexed::Stream_printer>(*log_file));
  return Catch::Session().run(argc, argv);
}
