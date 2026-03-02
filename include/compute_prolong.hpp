#ifndef HEXED_COMPUTE_PROLONG_HPP_
#define HEXED_COMPUTE_PROLONG_HPP_

#include "Kernel_mesh.hpp"

namespace hexed {

void compute_prolong(Kernel_mesh&, bool scale = false, bool offset = false);

}
#endif
