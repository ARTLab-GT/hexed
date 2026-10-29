#include <hexed/kernel_utils.hpp>
#include <hexed/compute_write_face.hpp>
#include <hexed/Navier_stokes.hpp>

namespace hexed {

typedef Navier_stokes<false, laminar> euler;
typedef Navier_stokes<false, k_omega> k_omega_euler;

void compute_write_face(Kernel_mesh& mesh, Navier_stokes_options ns_opts) {
  #define COMPUTE(pde_class) { \
    SETUP \
    (*kernel_factory<Spatial<pde_class::Pde, false>::Write_face>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.n_var, ns_opts))(mesh.elems); \
    if (mesh.is_distributed) { \
      (*kernel_factory<Spatial<pde_class::Pde, false>::Transfer_face_data>(mesh.n_dim, mesh.row_size, 0, 1, 1, false, mesh.n_var, mesh.remote_face_data, mesh.requests))(empty_seq); \
    } \
    (*kernel_factory<Spatial<pde_class::Pde, false>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var))(face_refs); \
    (*kernel_factory<Spatial<pde_class::Pde, false>::Prolong_refined>(mesh.n_dim, mesh.row_size, mesh.basis, mesh.mask_level, mesh.n_var, false, true))(face_refs); \
  }
  if (mesh.turb_model == k_omega) COMPUTE(k_omega_euler)
  else COMPUTE(euler)
  #undef COMPUTE
}

}
