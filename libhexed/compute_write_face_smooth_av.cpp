#include <hexed/kernel_utils.hpp>
#include <hexed/compute_write_face_smooth_av.hpp>
#include <hexed/Smooth_art_visc.hpp>

namespace hexed {

void compute_write_face_smooth_av(Kernel_mesh& mesh) {
  SETUP
  (*kernel_factory<Spatial<Smooth_art_visc, false>::Write_face>(mesh.n_dim, mesh.row_size, mesh.basis,
                                                                mesh.n_var, 1., 1., 0., 1.))(mesh.elems);
  if (mesh.is_distributed) {
    (*kernel_factory<Spatial<Smooth_art_visc, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 0, 0, mesh.n_var,
                                                                          mesh.rf_connected, mesh.rf_associated, mesh.associated_buffer, mesh.requests))(remote_faces);
  }
  (*kernel_factory<Spatial<Smooth_art_visc, false>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis,
                                                                     mesh.mask_level, mesh.n_var, false, false))
                                                                    (face_refs);
}

}
