#include <hexed/kernel_utils.hpp>
#include <hexed/max_dt_navier_stokes.hpp>
#include <hexed/Navier_stokes.hpp>

namespace hexed {

typedef Navier_stokes<true, laminar> ns;
typedef Navier_stokes<true, k_omega> rans;
double max_dt_navier_stokes(Kernel_mesh& mesh, Kernel_options opts, double msc, double msd, bool local_time,
                            Navier_stokes_options ns_opts) {
  bool calc_ts_ratio = true;
  if (mesh.turb_model == k_omega) COMPUTE_MAX_DT(rans::Pde, ns_opts)
  else COMPUTE_MAX_DT(ns::Pde, ns_opts)
}

}
