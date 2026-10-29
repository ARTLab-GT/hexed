#ifndef HEXED_MAX_DT_NAVIER_STOKES_HPP_
#define HEXED_MAX_DT_NAVIER_STOKES_HPP_

#include "Kernel_mesh.hpp"
#include "Kernel_options.hpp"

namespace hexed {

double max_dt_navier_stokes(Kernel_mesh&, Kernel_options, double convective_safety, double diffusive_safety,
                            bool local_time, Navier_stokes_options);

}
#endif
