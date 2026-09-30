#ifndef HEXED_ADVECTION_HPP_
#define HEXED_ADVECTION_HPP_

#include "math.hpp"
#include "Storage_params.hpp"
#include "Gauss_legendre.hpp"

namespace hexed {

/*!
 * represents the nonuniform linear advection equation
 * used in the smoothness-based artificial viscosity scheme
 */
template <int n_dim, int row_size>
class Advection {
  const int _n_var;
  static constexpr int _n_adv = row_size;
  Mat<_n_adv> _nodes;
  const double _shock_width_growth;
  const double _shock_width_growth_far;
  const double _shock_width_far_dist;
  int _offset;

  public:
  static constexpr bool limit_aspect_ratio = false;
  static constexpr bool has_diffusion = false;
  static constexpr bool has_convection = true;
  static constexpr bool has_gradient = has_diffusion;
  static constexpr bool has_source = true;
  static constexpr bool needs_size = false;
  static constexpr int n_state = n_dim + _n_adv + 1;
  static constexpr int n_extrap = n_dim + _n_adv;
  static constexpr int n_update = _n_adv;
  static constexpr double regular_scale = .1;

  Advection(int n_var, double wall_shock_width, double shock_width_growth, double max_shock_width, int offset)
  : _n_var{n_var}
  , _shock_width_growth{shock_width_growth}
  , _shock_width_growth_far{max_shock_width}
  , _shock_width_far_dist{wall_shock_width}
  , _offset{offset}
  , _nodes{2*Gauss_legendre(_n_adv).nodes() + Mat<_n_adv>::Constant(math::sign(offset)*.707/_n_adv - 1.)}
  {}

  Mat<n_extrap> fetch_extrap(int stride, const double* data) const {
    Mat<n_extrap> extrap;
    double norm_sq = 0;
    for (int i_var = 0; i_var < n_dim; ++i_var) {
      extrap(i_var) = data[i_var*stride];
      norm_sq += extrap(i_var)*extrap(i_var);
    }
    double scale = std::sqrt(std::max(.5*norm_sq, data[(n_dim + 1)*stride]*data[n_dim*stride]));
    for (int i_var = 0; i_var < n_dim; ++i_var) extrap(i_var) /= scale;
    for (int i_adv = 0; i_adv < _n_adv; ++i_adv) {
      extrap(n_dim + i_adv) = data[(Storage_params::advection_offset(_n_var) + _offset*_n_adv + i_adv)*stride];
    }
    return extrap;
  }

  void write_update(Mat<n_update> update, int stride, double* data, bool is_critical, double dt) const {
    double dt_pseudo = data[Storage_params::tss_offset(_n_var)*stride];
    double denom = 0;
    if (is_critical) {
      double wall_dist = data[Storage_params::qpoint_wall_dist_offset(_n_var)*stride];
      double l = _shock_width_growth*wall_dist;
      double max_width = _shock_width_growth_far*(_shock_width_far_dist + wall_dist);
      l = l*max_width/(l + max_width);
      double dt_real_reciprocal = 2/l;
      denom = 1 + dt_pseudo*dt_real_reciprocal;
    }
    for (int i_adv = 0; i_adv < _n_adv; ++i_adv) {
      double& d = data[(Storage_params::advection_offset(_n_var) + _offset*_n_adv + i_adv)*stride];
      d += update(i_adv);
      if (is_critical) d /= denom;
    }
  }

  template <int n_dim_flux>
  class Computation {
    const Advection& _eq;
    public:
    Mat<config::debug_variables> debug_variables; //!< \brief can be populated at any time
    bool debug_vars_set = false;
    Computation(const Advection& eq) : _eq{eq} {}

    Mat<n_state> state;
    void fetch_state(int stride, const double* data) {
      Mat<n_extrap> extrap;
      double norm_sq = 0;
      for (int i_var = 0; i_var < n_dim; ++i_var) {
        state(i_var) = data[i_var*stride];
        norm_sq += state(i_var)*state(i_var);
      }
      double scale = std::sqrt(std::max(.5*norm_sq, data[(n_dim + 1)*stride]*data[n_dim*stride]));
      for (int i_var = 0; i_var < n_dim; ++i_var) state(i_var) /= scale;
      for (int i_adv = 0; i_adv < _n_adv; ++i_adv) {
        state(n_dim + i_adv) = data[(Storage_params::advection_offset(_eq._n_var) + _eq._offset*_n_adv + i_adv)*stride];
      }
      double wall_dist = data[Storage_params::qpoint_wall_dist_offset(_eq._n_var)*stride];
      double l = _eq._shock_width_growth*wall_dist;
      double max_width = _eq._shock_width_growth_far*(_eq._shock_width_far_dist + wall_dist);
      state(n_dim + _n_adv) = l*max_width/(l + max_width);
    }
    Mat<n_update> update_state;
    void fetch_extrap_state(int stride, const double* data) {
      for (int i_var = 0; i_var < n_extrap; ++i_var) state(i_var) = data[i_var*stride];
      state(n_extrap) = 0.;
      for (int i_adv = 0; i_adv < _n_adv; ++i_adv) update_state(i_adv) = state(n_dim + i_adv);
    }

    Mat<n_dim, n_dim_flux> normal = Mat<n_dim, n_dim_flux>::Identity();
    Mat<n_update, n_dim_flux> flux_conv;
    void compute_flux_conv() {
      for (int i_dim = 0; i_dim < n_dim_flux; ++i_dim) {
        double nrml_veloc = 0;
        for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
          nrml_veloc += state(j_dim)*normal(j_dim, i_dim);
        }
        for (int i_adv = 0; i_adv < _n_adv; ++i_adv) {
          flux_conv(i_adv, i_dim) = _eq._nodes(i_adv)*nrml_veloc*state(n_dim + i_adv);
        }
      }
    }

    Mat<n_update> source;
    void compute_source() {
      double s = 2/state(n_dim + _n_adv);
      for (int i_adv = 0; i_adv < _n_adv; ++i_adv) {
        source(i_adv) = s;
      }
    }

    double char_speed;
    void compute_char_speed() {
      char_speed = (1. + .707/_n_adv)*2;
    }

    double decay;
    void compute_decay() {
      decay = 0;
    }
  };
};

}
#endif
