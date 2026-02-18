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
    auto bcs = _input.make_extremal_bcs();
    bcs.push_back(_input.make_bc(_input.inter.variables->get<std::string>("surface_bc")));
    _input.solver().mesh().set_supporting_bcs(bcs);
    _standby();
    _input.write_performance();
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
  while (true) {
    MPI_Request request;
    int flag = 0;
    Mpi_orders orders;
    MPI_Ibcast(&orders, 1, MPI_INT, 0, MPI_COMM_WORLD, &request);
    while (!flag) {
      MPI_Test(&request, &flag, MPI_STATUS_IGNORE);
      if (!flag) std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    if (orders == Mpi_orders::balance) {
      _input.solver().mesh().balance_load();
      _input.solver().calc_jacobian();
    } else if (orders == Mpi_orders::visualize) {
      _input.visualize("_" + _input.iteration_suffix());
    } else if (orders == Mpi_orders::compute_residuals) {
      bool unsteady_implicit = !_input.inter.variables->get<int>("steady")
                               && _input.inter.variables->get<int>("implicit");
      _input.solver().compute_residual(unsteady_implicit);
    } else if (orders == Mpi_orders::update) {
      _input.update();
    } else if (orders == Mpi_orders::synch) {
      _input.synch_variables();
    } else if (orders == Mpi_orders::proceed) {
      return;
    } else {
      HEXED_THROW("invalid `Mpi_orders`")
    }
  }
  #endif
}

}
