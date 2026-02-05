#include <hexed/config.hpp>
#if HEXED_USE_MPI
#include <mpi.h>
#endif

#include <hexed/Supporting_process.hpp>
#include <hexed/utils.hpp>
#include <hexed/Printer.hpp>

namespace hexed {

Supporting_process::Supporting_process() {
  _input.synch_variables();
  printers::info(str_cat(_input.inter.variables->get<int>("n_dim"), "\n"));
}

}
