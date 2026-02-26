#include <stabilizing_art_visc.hpp>
#include <Row_rw.hpp>
#include <constants.hpp>

namespace hexed {

template <int n_dim, int row_size>
class Stab_art_visc : public Kernel<Kernel_element&> {
  static constexpr int n_qpoint = math::pow(row_size, n_dim);
  double _char_speed;
  double _ramp_center;
  double _half_width = 0.5;
  Mat<row_size> _row_weights;
  Mat<n_qpoint> _qpoint_weights;
  Mat<n_qpoint/row_size> _face_weights;
  Mat<row_size> _proj;

  public:
  Stab_art_visc(const Basis& basis, double char_speed) :
    _char_speed{char_speed},
    _ramp_center{-4.25*std::log(row_size - 1)/std::log(10)},
    _row_weights{basis.node_weights()},
    _qpoint_weights{math::pow_outer(_row_weights, n_dim)},
    _face_weights{math::pow_outer(_row_weights, n_dim - 1)},
    _proj{basis.orthogonal(row_size - 1).cwiseProduct(_row_weights)}
  {}

  void operator()(Sequence<Kernel_element&>& elements) {
    #if !HEXED_USE_MPI
    #pragma omp parallel for
    #endif
    for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
      double* state = elements[i_elem].state();
      bool turb = false;
      // compute the indicator variable (specific volume) and it's L^2 norm
      double indicator_var [2][n_qpoint] {};
      double norm_sq [2] {};
      for (int i_qpoint = 0; i_qpoint < n_qpoint; ++i_qpoint) {
        indicator_var[0][i_qpoint] = 1./state[n_dim*n_qpoint + i_qpoint];
        if (turb) {
          indicator_var[1][i_qpoint] += state[(n_dim + 3)*n_qpoint + i_qpoint];
        }
        for (int i_var = 0; i_var < 1 + turb; ++i_var) {
          norm_sq[i_var] += indicator_var[i_var][i_qpoint]*indicator_var[i_var][i_qpoint]*_qpoint_weights(i_qpoint);
        }
      }
      // compute the normalized (non)smoothness indicator
      double nonsmooth = 0;
      for (int i_var = 0; i_var < 1 + turb; ++i_var) {
        double ns = 0;
        for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
          for (Row_index ind(n_dim, row_size, i_dim); ind; ++ind) {
            Mat<row_size> row = Row_rw<1, row_size>::read_row(indicator_var[i_var], ind);
            ns += math::pow(row.dot(_proj), 2)*_face_weights(ind.i_face_qpoint());
          }
        }
        ns /= norm_sq[i_var]*n_dim;
        nonsmooth = math::max(nonsmooth, ns);
      }
      double nom_size = huge;
      for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
        nom_size = std::min(nom_size, elements[i_elem].nominal_shape(i_dim));
      }
      // transform the indicator to [0, 1] by comparing it to a threshold
      double indicator = std::log(nonsmooth)/std::log(10);
      if (indicator <= _ramp_center - _half_width) indicator = 0;
      else if (indicator < _ramp_center + _half_width) indicator = .5*(1 + std::sin(constants::pi*(indicator - _ramp_center)/2/_half_width));
      else indicator = 1;
      // add dimensional scaling and write to the element
      elements[i_elem].uncert() = (row_size - 1)*_char_speed*nom_size*indicator;
    }
  }
};

void stabilizing_art_visc(Kernel_mesh mesh, double char_speed) {
  (*kernel_factory<Stab_art_visc>(mesh.n_dim, mesh.row_size, mesh.basis, char_speed))(mesh.elems);
}

}
