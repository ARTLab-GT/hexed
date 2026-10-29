#ifndef HEXED_KERNEL_OPTIONS_HPP_
#define HEXED_KERNEL_OPTIONS_HPP_

#include "Stopwatch_tree.hpp"
#include "Time_scheme.hpp"
#include "Transport_model.hpp"

namespace hexed {

struct Kernel_options {
  Stopwatch_tree& stopwatch;
  double dt;
  int i_stage;
  bool compute_residual = false;
  int mask = 0;
  bool conv_substep = false;
  Implicit_options implicit_opts;
};

struct Navier_stokes_options {
  Transport_model visc;
  Transport_model therm_cond;
  double spec_turb_kin_ener_ambient;
  double spec_turb_diss_ambient;
};

}
#endif
