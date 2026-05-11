#ifndef HEXED_NAVIER_STOKES_HPP_
#define HEXED_NAVIER_STOKES_HPP_

#include "math.hpp"
#include "Storage_params.hpp"
#include "constants.hpp"
#include "Transport_model.hpp"

namespace hexed {

/*!
 * contains a PDE class representing the Naver-Stokes equations
 * with template options to specify the details of the equation set
 */
template <bool visc = false, Turbulence_model turb = laminar>
class Navier_stokes {
  public:
  Navier_stokes() = delete;

  template <int n_dim, int row_size>
  class Pde {
    const int _n_var;
    const double _stke_amb;
    const double _std_amb;
    public:
    static constexpr bool has_diffusion = visc;
    static constexpr bool has_convection = true;
    static constexpr bool has_source = visc && (turb != laminar);
    static constexpr bool needs_size = false;
    static constexpr int n_update = n_dim + 2 + 2*(turb == k_omega);
    static constexpr int n_state = n_dim + 3 + 2*(turb == k_omega);
    static constexpr int n_extrap = n_dim + 2 + 2*(turb == k_omega);
    static constexpr int i_mass = n_dim;
    static constexpr int i_energy = n_dim + 1;
    static constexpr int i_turb_kin_ener = n_dim + 2;
    static constexpr int i_turb_diss = n_dim + 3;
    static constexpr int i_bulk_art_visc = n_update;
    static constexpr double heat_rat = 1.4;
    static constexpr double min_speed = 100.;

    static constexpr double alpha = 13./25.;
    static constexpr double beta_s = 9./100.;
    static constexpr double beta_0 = 0.0708;
    static constexpr double sigma = 1./2.;
    static constexpr double sigma_s = 3./5.;
    static constexpr double sigma_do = 1./8.;
    static constexpr double c_lim = 7./8.;
    static constexpr double turb_prandtl = .9;

    Transport_model dyn_visc;
    Transport_model therm_cond;

    Pde(int n_var, Transport_model dynamic_visc = inviscid, Transport_model thermal_cond = inviscid,
        double stke_amb = 0., double std_amb = 0.)
    : _n_var{n_var}, dyn_visc{dynamic_visc}, therm_cond{thermal_cond}, _stke_amb{stke_amb}, _std_amb{std_amb}
    {}

    Mat<n_extrap> fetch_extrap(int stride, const double* data) const {
      Mat<n_extrap> extrap;
      for (int i_var = 0; i_var < n_extrap; ++i_var) extrap(i_var) = data[i_var*stride];
      return extrap;
    }

    void write_update(Mat<n_update> update, int stride, double* data, bool critical) const {
      for (int i_var = 0; i_var < n_update; ++i_var) {
        if (std::abs(update(i_var)) < 1e60) {
          data[i_var*stride] += update(i_var);
        }
      }
    }

    template <int n_dim_flux>
    class Computation {
      const Pde& _eq;
      public:
      Mat<config::debug_variables> debug_variables; //!< \brief can be populated at any time
      bool debug_vars_set = false;
      Computation(const Pde& eq) : _eq{eq} {}

      Mat<n_state> state;
      void fetch_state(int stride, const double* data) {
        for (int i_var = 0; i_var < n_update; ++i_var) state(i_var) = data[i_var*stride];
        state(i_bulk_art_visc) = data[Storage_params::bulk_av_offset(_eq._n_var)*stride];
      }
      Mat<n_update> update_state;
      void fetch_extrap_state(int stride, const double* data) {
        state.setZero();
        for (int i_var = 0; i_var < n_extrap; ++i_var) state(i_var) = data[i_var*stride];
        update_state = state(Eigen::seqN(0, n_update));
      }

      double mass;
      double kin_ener;
      double pressure;
      void compute_scalars_conv() {
        mass = state(i_mass);
        kin_ener = 0;
        for (int i_dim = 0; i_dim < n_dim; ++i_dim) kin_ener += state(i_dim)*state(i_dim);
        kin_ener *= .5/mass;
        pressure = (heat_rat - 1.)*(state(i_energy) - kin_ener);
      }

      Mat<n_dim, n_dim_flux> normal = Mat<n_dim, n_dim_flux>::Identity();
      Mat<n_update, n_dim_flux> flux_conv;
      void compute_flux_conv() {
        compute_scalars_conv();
        for (int i_dim = 0; i_dim < n_dim_flux; ++i_dim) {
          flux_conv(i_mass, i_dim) = 0;
          for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
            flux_conv(i_mass, i_dim) += state(j_dim)*normal(j_dim, i_dim);
          }
          double vol_flux = flux_conv(i_mass, i_dim)/mass;
          flux_conv(i_energy, i_dim) = (state(i_energy) + pressure)*vol_flux;
          if constexpr (turb == k_omega) {
            // these convective fluxes for the turbulent variables should be correct
            flux_conv(i_turb_kin_ener, i_dim) = state(i_turb_kin_ener)*vol_flux;
            flux_conv(i_turb_diss, i_dim) = state(i_turb_diss)*vol_flux;
          }
          for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
            flux_conv(j_dim, i_dim) = state(j_dim)*vol_flux + pressure*normal(j_dim, i_dim);
          }
        }
      }

      double bulk_av;
      double sqrt_temp;
      double dyn_visc_coef;
      double therm_cond_coef;
      double energy_cond;
      double real_turb_diss;
      double int_ener;
      double k_bar;
      void compute_scalars_diff() {
        bulk_av = std::abs(state(i_bulk_art_visc));
        double spec_heat_v = constants::specific_gas_air/(heat_rat - 1.);
        int_ener = state(i_energy) - kin_ener;
        if constexpr (turb == k_omega) {
          int_ener -= state(i_turb_kin_ener);
          // taking abs ensures that this will never be negative
          // and makes the probability that they are exactly 0 very low, which is good cause we have to divide by them
          real_turb_diss = std::exp(state(i_turb_diss)/mass);
          k_bar = std::abs(state(i_turb_kin_ener)/mass);
        }
        sqrt_temp = std::sqrt(std::max(int_ener/mass, 0.)/spec_heat_v);
        dyn_visc_coef = _eq.dyn_visc.coefficient(sqrt_temp);
        therm_cond_coef = _eq.therm_cond.coefficient(sqrt_temp);
        energy_cond = therm_cond_coef/spec_heat_v;
      }

      Mat<n_extrap, n_dim> gradient;
      Mat<n_update, n_dim_flux> flux_diff;
      Mat<n_update> source;
      void compute_flux_diff() {
        compute_scalars_diff();
        Mat<n_update, n_dim> flux_diff_phys; // flux in physical space
        flux_diff_phys(i_mass, all).setZero();
        source.setZero();

        auto seq = Eigen::seqN(0, n_dim);
        auto mmtm = state(seq);
        Mat<n_dim> veloc = mmtm/mass;
        Mat<n_dim, n_dim> veloc_grad = (gradient(seq, all) - veloc*gradient(i_mass, all))/mass;
        double divergence = veloc_grad.trace();
        Mat<n_dim, n_dim> rotation = .5*(veloc_grad - veloc_grad.transpose());
        Mat<n_dim, n_dim> strain_rate = .5*(veloc_grad + veloc_grad.transpose());
        Mat<n_dim, n_dim> identity = Mat<n_dim, n_dim>::Identity();
        Mat<1, n_dim> int_ener_grad = -int_ener/mass/mass*gradient(i_mass, all)
                                      + gradient(i_energy, all)/mass - veloc.transpose()*veloc_grad;
        Mat<n_dim, n_dim> stress = 2*dyn_visc_coef*strain_rate + (bulk_av - 2./3.*dyn_visc_coef)*divergence*identity;
        double total_conductivity = energy_cond;

        if constexpr (turb == k_omega) {
          int_ener_grad -= gradient(i_turb_kin_ener, all)/mass;
          double strain_term = (strain_rate - 1./3.*divergence*identity).squaredNorm() + (3 - n_dim)*divergence*divergence/9;
          double omega_hat = std::max(real_turb_diss, c_lim*std::sqrt(2*strain_term/beta_s));
          total_conductivity += heat_rat*mass*k_bar/omega_hat/turb_prandtl;
          Mat<n_dim, n_dim> turb_stress_per_k = 2*mass/omega_hat*strain_rate - 2./3.*mass*(1. + divergence/omega_hat)*identity;
          stress += turb_stress_per_k*k_bar;
          Mat<n_dim> grad_k = gradient(i_turb_kin_ener, all)/mass
                              - state(i_turb_kin_ener)/mass/mass*gradient(i_mass, all);
          Mat<n_dim> grad_omega = gradient(i_turb_diss, all)/mass
                                  - state(i_turb_diss)/mass/mass*gradient(i_mass, all);
          // note that unlike in the turbulent viscosity, here we do _not_ use `omega_hat`
          flux_diff_phys(i_turb_kin_ener, all) = -(dyn_visc_coef + sigma_s*mass*k_bar/real_turb_diss)*grad_k;
          flux_diff_phys(i_turb_diss, all) = -(dyn_visc_coef + sigma*mass*k_bar/real_turb_diss)*grad_omega;

          Mat<n_dim, n_dim> S_hat = strain_rate - .5*divergence*identity;
          double sum = 0;
          for (int i = 0; i < n_dim; ++i) {
            for (int j = 0; j < n_dim; ++j) {
              for (int k = 0; k < n_dim; ++k){
                sum += rotation(i, j)*rotation(j, k)*S_hat(k, i);
              }
            }
          }
          double chi_o = std::abs(sum)/math::pow(beta_s*real_turb_diss, 3);
          double f_beta = (1. + 85.*chi_o)/(1. + 100.*chi_o);
          double beta = beta_0*f_beta;

          double prod_per_k = 0.0;
          for (int i = 0; i < n_dim; ++i) {
            for (int j = 0; j < n_dim; ++j) {
              prod_per_k += turb_stress_per_k(i, j)*veloc_grad(i, j);
            }
          }
          debug_variables(0) = mass*k_bar/omega_hat;
          debug_vars_set = true;
          prod_per_k = std::min(prod_per_k, 1e4*mass*real_turb_diss);
          double grad_k_omega_source = std::max(sigma_do*mass/real_turb_diss*grad_k.dot(grad_omega), 0.);
          double grad_omega_source = (dyn_visc_coef + sigma*mass*k_bar/real_turb_diss)*grad_omega.squaredNorm();
          source(i_turb_kin_ener) = prod_per_k*k_bar
                                    + beta_s*(mass*_eq._std_amb*_eq._stke_amb - real_turb_diss*state(i_turb_kin_ener));
          source(i_turb_diss) = alpha*prod_per_k + grad_omega_source + grad_k_omega_source
                                + beta*mass*(_eq._std_amb*_eq._std_amb/real_turb_diss - real_turb_diss);
        }

        flux_diff_phys(seq, all) = -stress;
        flux_diff_phys(i_energy, all) = -veloc.transpose()*stress - total_conductivity*int_ener_grad;
        flux_diff = flux_diff_phys*normal; // flux in reference space
      }

      //! \brief does nothing---source terms are computed in `compute_diffusion`
      //! \details because they need access to gradients
      void compute_source() {}

      double char_speed;
      void compute_char_speed() {
        // numerical estimate (not less than actual speed of sound)
        const double sound_speed = std::sqrt(std::max(min_speed*min_speed,
                                             heat_rat*(heat_rat - 1)*state(i_energy)/state(i_mass)));
        const double speed = state(Eigen::seqN(0, n_dim)).norm()/state(i_mass);
        char_speed = sound_speed + speed;
      }

      double diffusivity;
      void compute_diffusivity() {
        compute_scalars_conv();
        compute_scalars_diff();
        // this is a conservative estimate for `dyn_visc_turb` because `omega_hat` is not available
        double dyn_visc_turb = (turb == k_omega) ? mass*k_bar/real_turb_diss : 0.;
        diffusivity = std::max(
          (dyn_visc_coef + math::max(1, sigma, sigma_s)*dyn_visc_turb),
          std::abs(bulk_av) + (dyn_visc_coef + dyn_visc_turb) + (energy_cond + heat_rat*dyn_visc_turb/turb_prandtl)
        )/mass;
      }

      double decay;
      void compute_decay() {
        decay = 0;
        // note: beta <= beta_s
        if constexpr (turb == k_omega) {
          decay = 2*beta_s*real_turb_diss + beta_s*math::pow(_eq._std_amb/real_turb_diss, 2);
        }
      }
    };

    static Mat<n_update> numerical_flux(Computation<1>* comp) {
      double speed [2];
      for (int i_side = 0; i_side < 2; ++i_side) {
        comp[i_side].compute_flux_conv();
        double sound_speed = std::sqrt(std::max(min_speed*min_speed, heat_rat*comp[i_side].pressure/comp[i_side].mass));
        double n = math::sign(i_side)*comp[i_side].normal.norm();
        speed[i_side] = comp[i_side].flux_conv(n_dim, 0)/comp[i_side].mass + n*sound_speed;
      }
      if (speed[0] > 0. && speed[1] > 0.) {
        return comp[0].flux_conv;
      } else if (speed[1] < 0. && speed[0] < 0.) {
        return comp[1].flux_conv;
      } else {
        // in an ideal world, the following 2 lines should be no-ops,
        // but in a highly discontinous flow they may be necessary
        speed[0] = std::min(0., speed[0]);
        speed[1] = std::max(0., speed[1]);
        return (speed[1]*comp[0].flux_conv - speed[0]*comp[1].flux_conv
                + speed[0]*speed[1]*(comp[1].update_state - comp[0].update_state))
               /std::max(min_speed*comp[0].normal.norm(), speed[1] - speed[0]);
      }
    }
  };
};


}
#endif
