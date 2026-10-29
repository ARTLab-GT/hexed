#ifndef HEXED_COMPUTE_EULER_HPP_
#define HEXED_COMPUTE_EULER_HPP_

#include "Kernel_mesh.hpp"
#include "Kernel_options.hpp"

namespace hexed {

void compute_euler(Kernel_mesh&, Kernel_options, Navier_stokes_options);

}
#endif

