#include <hexed/kernel_utils.hpp>
#include <hexed/compute_write_face_advection.hpp>
#include <hexed/Advection.hpp>

namespace hexed {

void compute_write_face_advection(Kernel_mesh& mesh, int offset) {
  SETUP
  (*kernel_factory<Spatial<Advection, false>::Write_face>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.n_var, 0., 1., 1.,
                                                          offset))(mesh.elems);
  if (mesh.is_distributed) {
    (*kernel_factory<Spatial<Advection, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 0, 1, 0, false, mesh.n_var,
                                                                    mesh.remote_face_data, mesh.requests))(empty_seq);
  }
  (*kernel_factory<Spatial<Advection, false>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis,
                                                               mesh.mask_level, mesh.n_var, false, false))
                                                              (face_refs);
}

}
