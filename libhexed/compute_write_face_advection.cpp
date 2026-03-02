#include <hexed/kernel_utils.hpp>
#include <hexed/compute_write_face_advection.hpp>
#include <hexed/Advection.hpp>

namespace hexed {

void compute_write_face_advection(Kernel_mesh& mesh, int offset) {
  (*kernel_factory<Spatial<Advection, false>::Write_face>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.n_var, 0., 1.,
                                                          offset))(mesh.elems);
}

}
