#ifndef HEXED_FIX_NONPHYSICAL_HPP_
#define HEXED_FIX_NONPHYSICAL_HPP_

#include "math.hpp"
#include "Storage_params.hpp"

namespace hexed {

/*!
 * represents the uniform linear diffusion equation
 * used for fixing thermodynamic admissibility
 */
template <int n_scalar>
class Fix_nonphysical {
  public:
  template <int n_dim, int row_size>
  class Pde {
    public:
    static constexpr bool has_diffusion = true;
    static constexpr bool has_convection = false;
    static constexpr bool has_source = false;
    static constexpr bool needs_size = false;
    static constexpr int n_state = n_dim + n_scalar;
    static constexpr int n_update = n_state;
    static constexpr int n_extrap = n_state;

    template <int n_dim_flux>
    class Computation {
      const Pde& _eq;
      public:
      Mat<config::debug_variables> debug_variables; //!< \brief can be populated at any time
      bool debug_vars_set = false;
      Computation(const Pde& eq) : _eq{eq} {}

      Mat<n_state> state;
      void fetch_state(int stride, const double* data) {
        for (int i_var = 0; i_var < n_state; ++i_var) state(i_var) = data[i_var*stride];
      }
      Mat<n_update> update_state;
      void fetch_extrap_state(int stride, const double* data) {
        for (int i_var = 0; i_var < n_state; ++i_var) update_state(i_var) = data[i_var*stride];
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
    };

    Pde(int n_var, double wall_shock_width, double shock_width_growth)
    : _n_var{n_var}
    , _wall_shock_width{wall_shock_width}
    , _shock_width_growth{shock_width_growth}
    {}

    Mat<n_extrap> fetch_extrap(int stride, const double* data) const {
      Mat<n_extrap> extrap;
      for (int i_var = 0; i_var < n_extrap; ++i_var) extrap(i_var) = data[i_var*stride];
      return extrap;
    }

    void write_update(Mat<n_update> update, int stride, double* data, bool critical) const {
      double l = _wall_shock_width + _shock_width_growth*data[Storage_params::laplacian_av_offset(_n_var)*stride];
      double ts_ratio = data[Storage_params::tss_offset(_n_var)*stride]/(l*l);
      for (int i_var = 0; i_var < n_update; ++i_var) {
        double& d = data[i_var*stride];
        d += update(i_var);
        if (critical) {
          double prev = data[(Storage_params::residual_cache_offset(_n_var, row_size) + i_var)*stride];
          d = (d + ts_ratio*prev)/(1 + ts_ratio);
        }
      }
    }

    static Mat<n_extrap> grad_vars(Mat<n_extrap> extrap_vars) {
      return extrap_vars;
    }

    private:
    int _n_var;
    double _wall_shock_width;
    double _shock_width_growth;
  };
};

}
#endif
