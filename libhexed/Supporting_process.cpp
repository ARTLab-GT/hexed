#include <hexed/config.hpp>
#if HEXED_USE_MPI
#include <mpi.h>
#endif

#include <thread>
#include <hexed/Supporting_process.hpp>
#include <hexed/utils.hpp>
#include <hexed/Printer.hpp>

namespace hexed {

Supporting_process::Supporting_process() {
  try {
    _input.synch_variables();
    _input.create_solver();
    _standby();
    _input.solver().mesh().balance_load();
    std::string wd = _input.inter.variables->get<std::string>("working_dir");
    _input.solver().visualize_field("default", str_cat(wd, "/edges_rank", world_rank()), "rank = mpi_rank", 10, true);
    _input.solver().visualize_field("default", str_cat(wd, "/field_rank", world_rank()), "rank = mpi_rank", 10, false);
    _input.solver().mesh().gather_load();
  } catch (const assert::Exception& except) {
    printers::error("\n" + except.name() + ": ", true);
    printers::error(except.message() + "\n");
    #if HEXED_USE_MPI
    MPI_Abort(MPI_COMM_WORLD, 1);
    #endif
  }
}

void Supporting_process::_standby() {
  #if HEXED_USE_MPI
  MPI_Request request;
  int flag = 0;
  int buffer;
  MPI_Ibcast(&buffer, 1, MPI_INT, 0, MPI_COMM_WORLD, &request);
  while (!flag) {
    MPI_Test(&request, &flag, MPI_STATUS_IGNORE);
    if (!flag) std::this_thread::sleep_for(std::chrono::milliseconds(200));
  }
  #endif
}

}
