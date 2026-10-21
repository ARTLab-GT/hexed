#ifndef HEXED_BOUNDARY_CONDITION_HPP_
#define HEXED_BOUNDARY_CONDITION_HPP_

#include "Surface_geom.hpp"
#include "Boundary_connection.hpp"
#include "Interpreter.hpp"
#include "Transport_model.hpp"
#include "Boundary_connection.hpp"

namespace hexed {

/*! \brief Abstract class representing an arbitrary flow boundary condition.
 * \details That is, something that computes a ghost state given an state on the boundary (inside state),
 * a face size, and a Jacobian.
 */
class Flow_bc {
  public:
  //! \brief applies boundary condition to state variables (Dirichlet BCs)
  //! \details writes to the first `n_var()*size()` entries of `ghost_state()` (called on the provided `Boundary_face`.)
  virtual void apply_state(Boundary_connection&) = 0;
  //! \brief applies boundary condition to viscous fluxes (if applicable)
  virtual void apply_flux(Boundary_connection&) = 0;
  //! \brief State boundary condition for smearing to fix nonphysical state.
  //! \details Be default, does not constrain any variable values, but can be overriden.
  virtual void apply_state_smear(Boundary_connection&);
  //! \brief Flux boundary condition for smearing to fix nonphysical state.
  //! \details Be default, sets all fluxes to 0, but can be overriden.
  virtual void apply_flux_smear(Boundary_connection&);
  //! applies boundary condition to linear advection equation used to compute nonsmoothness indicator
  virtual void apply_advection(Boundary_connection&, int i_offset);
  virtual void apply_diffusion(Boundary_connection&);
  virtual void flux_diffusion(Boundary_connection&);
  virtual void apply_adjoint(Boundary_connection&);
  virtual void init_cache(Boundary_connection&);
  virtual inline int n_prescribed(int n_dim) const {return 0;}
  virtual inline void set_prescribed(Interpreter&, Boundary_connection&) {}
  /*! \brief Returns `false` if this BC tends to cause the flow not to be smooth.
   * \details Farfield BCs should be expected to cause non-smoothness, especially if they are over-constrained,
   * whereas wall boundary conditions should not.
   * When performing AMR, cells on non-smooth boundaries will receive special treatment to avoid excessive refinement.
   * So, when in doubt, have new boundary conditions return `true` so that they can be refined.
   */
  virtual bool smooth() const = 0;
  virtual ~Flow_bc() = default;
};

/*! \brief Sets the ghost state to the provided freestream state.
 * \details Technically this can result in an ill-posed problem if used
 * in anything other than a supersonic inlet,
 * but in numerical practice it often gets you the right answer anyway, at least for inviscid problems.
 */
class Freestream : public Flow_bc {
  public:
  //! `freestream_state.size()` must equal the `n_var()` of the `Boundary_connection` you apply_state it to
  Freestream(Mat<> freestream_state);
  void apply_state(Boundary_connection&) override;
  void apply_flux(Boundary_connection&) override;
  bool smooth() const override {return false;}
  private:
  Mat<> _state;
};

/*! \brief A freestream boundary condition that sets only the ingoing characteristics.
 * \details Works in almost any situation.
 * Should generally be the default farfield boundary condition.
 */
class Riemann_invariants : public Flow_bc {
  public:
  Riemann_invariants(Mat<> freestream_state, Turbulence_model);
  void apply_state(Boundary_connection&) override;
  void apply_flux(Boundary_connection&) override;
  bool smooth() const override {return false;}
  private:
  Mat<> _state;
  Turbulence_model _turb;
};

/*! \brief sets pressure on outflow boundaries
 * \details
 * - For supersonic outflow, same as `Riemann_invariants`
 * - For subsonic outflow, sets the pressure instead of the incoming characteristic.
 * - Not valid for inflow.
 * This can be less destructive than Riemann invariants for some wakes or boundary layers.
 * \attention Sets all the viscous fluxes to zero regardless of Mach number, which makes it technically ill-posed.
 * Not sure if that matters in practice.
 */
class Pressure_outflow : public Flow_bc {
  public:
  inline Pressure_outflow(double pressure, Turbulence_model turb) : _pres{pressure}, _turb{turb} {}
  void apply_state(Boundary_connection&) override;
  void apply_flux(Boundary_connection&) override;
  void apply_advection(Boundary_connection&, int i_offset) override;
  bool smooth() const override {return false;}
  private:
  double _pres;
  Turbulence_model _turb;
};

//! \brief Copies the inside state and flips the sign of the surface-normal velocity.
//! \details Good for inviscid walls and symmetry planes.
class Nonpenetration : public Flow_bc {
  public:
  void apply_state(Boundary_connection&) override;
  void apply_flux(Boundary_connection&) override;
  void apply_state_smear(Boundary_connection&) override;
  void apply_flux_smear(Boundary_connection&) override;
  void apply_advection(Boundary_connection&, int i_offset) override;
  bool smooth() const override {return true;}
};

//! \brief specifies the thermal component of a `No_slip` wall boundary condition
class Thermal_bc {
  public:
  virtual ~Thermal_bc() = default;
  //! \brief Prescribes the total energy at the wall as a function of the current state.
  //! \details `scalar_state` should include all the state variables from density onwards (skipping the momentum).
  //! \note might give you back the current energy if this is a Neumann BC
  virtual double ghost_energy(Mat<> scalar_state) = 0;
  //! \brief prescribes the wall heat flux as a function of the state and current heat flux
  //! \note might give you back the current heat flux if this is a Dirichlet BC
  virtual double ghost_heat_flux(Mat<> scalar_state, double heat_flux) = 0;
};

//! \brief prescribes the specific energy but doesn't touch the heat flux
//! \details can be used as an isothermal BC
class Prescribed_energy : public Thermal_bc {
  public:
  double energy_per_mass;
  inline Prescribed_energy(double e) : energy_per_mass{e} {}
  inline double ghost_energy(Mat<> scalar_state) override {return energy_per_mass*scalar_state(0);}
  inline double ghost_heat_flux(Mat<>, double heat_flux) override {return heat_flux;}
};

//! \brief prescribes the heat flux but doesn't touch the energy
//! \details setting the heat flux to 0 gives you an adiabatic BC
class Prescribed_heat_flux : public Thermal_bc {
  public:
  double heat_flux;
  Prescribed_heat_flux(double h = 0.) : heat_flux{h} {}
  inline double ghost_energy(Mat<> scalar_state) override {return scalar_state(1);}
  inline double ghost_heat_flux(Mat<>, double) override {return heat_flux;}
};

/*! \brief stipulates that the wall is in thermal equilibrium based on a 1D heat equation
 * \details The default values of all zeros gives you an adiabatic wall.
 * \see \ref thermal_equilibrium_bc "thermal equilibrium BC"
 */
class Thermal_equilibrium : public Thermal_bc {
  public:
  double emissivity = 0.;
  double heat_transfer_coef = 0.;
  double temperature = 0.;
  double heat_rat = std::nan("");
  inline double ghost_energy(Mat<> scalar_state) override {return scalar_state(1);}
  double ghost_heat_flux(Mat<> scalar_state, double) override;
};

/*! \brief No-slip wall boundary condition.
 * \details Flips the sign of the velocity.
 * Depending on the `Thermal_type` provided, will reflect either the heat flux
 * or the internal energy about a given value.
 */
class No_slip : public Flow_bc {
  public:
  No_slip(std::shared_ptr<Thermal_bc>, double heat_rat,
          Transport_model viscosity, Turbulence_model, double heat_flux_coercion = 2.);
  void apply_advection(Boundary_connection&, int i_offset) override;
  //! \note `apply_state` must be called before `apply_flux` to prime `state_cache`
  void apply_state(Boundary_connection&) override;
  void apply_flux(Boundary_connection&) override;
  void apply_state_smear(Boundary_connection&) override;
  void apply_flux_smear(Boundary_connection&) override;
  inline int n_prescribed(int n_dim) const override {return n_dim + 1;}
  void set_prescribed(Interpreter&, Boundary_connection&) override;
  bool smooth() const override {return true;}
  private:
  void _apply_state(Boundary_connection&, bool real_turbulence);
  void _apply_flux(Boundary_connection&, bool real_turbulence);
  double _coercion;
  std::shared_ptr<Thermal_bc> _thermal;
  Transport_model _viscosity;
  Turbulence_model _turb;
  double _heat_rat;
};

//! \brief Mostly used for testing, but you can maybe get away with it for supersonic outlets.
//! \details All members just copy the inside data.
class Copy : public Flow_bc {
  public:
  void apply_state(Boundary_connection&) override;
  void apply_flux(Boundary_connection&) override;
  void apply_advection(Boundary_connection&, int i_offset) override;
  bool smooth() const override {return true;}
};

//! \brief for supersonic outlets
//! \details does not modify state and sets viscous flux to zero
class Outflow : public Flow_bc {
  public:
  //! inverts flux (so that avg is zero)
  void apply_state(Boundary_connection&) override;
  void apply_flux(Boundary_connection&) override;
  bool smooth() const override {return true;}
};

//! \brief Sets the boundary condition explicitly based on a `HIL` expression.
class Expression_bc : public Flow_bc {
  public:
  Expression_bc(Interpreter&, std::string state_expr, std::string flux_expr);
  inline void apply_state(Boundary_connection& bf) override {_apply(bf, 0);}
  inline void apply_flux(Boundary_connection& bf) override {_apply(bf, 1);}
  bool smooth() const override {return true;}
  private:
  void _apply(Boundary_connection&, bool is_flux);
  Interpreter& _inter;
  std::array<std::string, 2> _exprs;
};

}
#endif
