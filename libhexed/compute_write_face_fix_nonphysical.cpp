#include <hexed/kernel_utils.hpp>
#include <hexed/compute_write_face_fix_nonphysical.hpp>
#include <hexed/Fix_nonphysical.hpp>

namespace hexed {

#define COMPUTE_WF(Pde) { \
  (*kernel_factory<Spatial<Pde, false>::Write_face>(mesh.n_dim, mesh.row_size, mesh.basis, \
                                                    mesh.n_var, 1., 1.))(mesh.elems); \
  if (mesh.is_distributed) { \
    (*kernel_factory<Spatial<Pde, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 0, 1, 1, false, mesh.n_var, \
                                                              mesh.remote_face_data, mesh.requests))(empty_seq); \
  } \
  (*kernel_factory<Spatial<Pde, false>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis, \
                                                         mesh.mask_level, mesh.n_var, false, false)) \
                                                        (face_refs); \
  (*kernel_factory<Spatial<Pde, false>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis, \
                                                         mesh.mask_level, mesh.n_var, false, true)) \
                                                        (face_refs); \
}

void compute_write_face_fix_nonphysical(Kernel_mesh& mesh) {
  SETUP
  if (mesh.turb_model == k_omega) COMPUTE_WF(Fix_nonphysical<4>::Pde)
  else COMPUTE_WF(Fix_nonphysical<2>::Pde)
}

}
