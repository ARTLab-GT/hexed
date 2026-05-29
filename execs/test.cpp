#include <fstream>
#include <catch2/catch_session.hpp>
#include <hexed/Mpi.hpp>
#include <hexed/Printer.hpp>
#include <hexed/hdf5_utils.hpp>
#if HEXED_THREADED
#include <omp.h>
#endif

int main(int argc, char* argv[]) {
  hexed::Mpi mpi(argc, argv);
  H5Eset_auto2(H5E_DEFAULT, hexed::hdf5_utils::error_handler, nullptr);
  #if HEXED_THREADED
  omp_set_num_threads(std::min(omp_get_max_threads(), hexed::config::n_threads));
  #endif
  std::unique_ptr<std::ofstream> log_file = std::make_unique<std::ofstream>(hexed::str_cat("log_rank", hexed::world_rank(), ".txt"));
  hexed::printers::log.printers.push_back(std::make_shared<hexed::Stream_printer>(*log_file));
  return Catch::Session().run(argc, argv);
}
