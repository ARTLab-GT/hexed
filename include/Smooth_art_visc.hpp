#ifndef HEXED_SMOOTH_ART_VISC_HPP_
#define HEXED_SMOOTH_ART_VISC_HPP_

#include "math.hpp"
#include "Storage_params.hpp"

namespace hexed {

/*!
 * represents the uniform linear diffusion equation
 * used in the smoothness-based artificial viscosity scheme
 */
template <int n_dim, int row_size>
class Smooth_art_visc {
  const int _n_var;
  const double _diff_time;
  const double _cheby;
  const double _shock_width_growth;
  const double _shock_width_growth_far;
  const double _shock_width_far_dist;

  public:
  static constexpr bool limit_aspect_ratio = false;
  static constexpr bool has_diffusion = true;
  static constexpr bool has_convection = false;
  static constexpr bool has_gradient = has_diffusion;
  static constexpr bool has_source = true;
  static constexpr bool needs_size = false;
  static constexpr int n_state = 3;
  static constexpr int n_extrap = 1;
  static constexpr int n_update = 1;

  Smooth_art_visc(int n_var, double diff_time, double chebyshev_step, double wall_shock_width,
                  double shock_width_growth, double max_shock_width)
  : _n_var{n_var}
  , _diff_time{diff_time}
  , _cheby{chebyshev_step}
  , _shock_width_growth{shock_width_growth}
  , _shock_width_growth_far{max_shock_width}
  , _shock_width_far_dist{wall_shock_width}
  {}

  Mat<n_extrap> fetch_extrap(int stride, const double* data) const {
    return Mat<1>{data[Storage_params::forcing_offset(_n_var)*stride]};
  }

  void write_update(Mat<n_update> update, int stride, double* data, bool critical, double dt) const {
    double& d = data[Storage_params::forcing_offset(_n_var)*stride];
    d += update(0);
    double wall_dist = data[Storage_params::qpoint_wall_dist_offset(_n_var)*stride];
    double l = _shock_width_growth*wall_dist;
    double max_width = _shock_width_growth_far*(_shock_width_far_dist + wall_dist);
    l = l*max_width/(l + max_width);
    if (critical) d /= 1 + data[Storage_params::tss_offset(_n_var)*stride]*_cheby/(_diff_time*l*l);
  }

  static Mat<n_extrap> grad_vars(Mat<n_extrap> extrap_vars) {
    return extrap_vars;
  }

  template <int n_dim_flux>
  class Computation {
    const Smooth_art_visc& _eq;
    public:
    Mat<config::debug_variables> debug_variables; //!< \brief can be populated at any time
    bool debug_vars_set = false;
    Computation(const Smooth_art_visc& eq) : _eq{eq} {}

    Mat<n_state> state;
    void fetch_state(int stride, const double* data) {
      state(0) = data[Storage_params::forcing_offset(_eq._n_var)*stride];
      state(1) = data[Storage_params::residual_cache_offset(_eq._n_var, row_size)*stride];
      double wall_dist = data[Storage_params::qpoint_wall_dist_offset(_eq._n_var)*stride];
      double l = _eq._shock_width_growth*wall_dist;
      double max_width = _eq._shock_width_growth_far*(_eq._shock_width_far_dist + wall_dist);
      state(2) = l*max_width/(l + max_width);
    }

    Mat<n_dim, n_dim_flux> normal = Mat<n_dim, n_dim_flux>::Identity();
    Mat<n_extrap, n_dim> gradient;
    Mat<n_update, n_dim_flux> flux_diff;
    void compute_flux_diff() {
      flux_diff.noalias() = -gradient*normal;
    }

    double diffusivity;
    void compute_diffusivity() {
      diffusivity = 1;
    }

    Mat<n_update> source;
    void compute_source() {
      source(0) = state(1)/(_eq._diff_time*state(2)*state(2));
    }

    double decay;
    void compute_decay() {
      decay = 0;
    }
  };
};

}
#endif
