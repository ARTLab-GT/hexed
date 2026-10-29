#include <hexed/kernel_utils.hpp>
#include <hexed/compute_navier_stokes.hpp>
#include <hexed/Navier_stokes.hpp>

namespace hexed {

typedef Navier_stokes<true, laminar> ns;
typedef Navier_stokes<true, k_omega> rans;
void compute_navier_stokes(Kernel_mesh& mesh, Kernel_options opts, std::function<void()> flux_bc,
                           Navier_stokes_options ns_opts) {
  if (mesh.turb_model == k_omega) COMPUTE_DIFFUSION(rans::Pde, ns_opts)
  else COMPUTE_DIFFUSION(ns::Pde, ns_opts)
}

}
