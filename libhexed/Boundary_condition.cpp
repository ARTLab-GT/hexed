#include <hexed/Boundary_condition.hpp>
#include <hexed/math.hpp>
#include <hexed/kernel_factory.hpp>
#include <hexed/constants.hpp>
#include <hexed/Printer.hpp>
#include <hexed/Navier_stokes.hpp>

namespace hexed {

void copy_state(Boundary_connection& con) {
  con.ghost().full_state() = con.inside().full_state();
}

void Flow_bc::apply_advection(Boundary_connection& con) {
  int nd = con.ghost().storage_params().n_dim;
  Array<double> inside_state = con.inside().advection_state();
  Array<double> ghost_state = con.ghost().advection_state();
  ghost_state(0, nd) = inside_state(0, nd);
  ghost_state(nd, end) = 2. - inside_state(nd, end);
}

void Flow_bc::apply_diffusion(Boundary_connection& con) {
  con.ghost().flow_state()(0) = con.inside().flow_state()(0);
}

void Flow_bc::flux_diffusion(Boundary_connection& con) {
  con.ghost().flow_state()(1) = -con.inside().flow_state()(1);
}

void Flow_bc::init_cache(Boundary_connection& con) {
  con.state_cache() = con.inside().flow_state()(0);
  con.flux_cache() = con.inside().flow_state()(1);
}

Freestream::Freestream(Mat<> freestream_state)
: _state{freestream_state}, _noise(10'000)
{
  for (double& n : _noise) n = math::random_normal(1., 1e-10);
}

void Freestream::apply_state(Boundary_connection& con) {
  Array<double> ghost_state = con.ghost().flow_state()(0);
  auto params = con.ghost().storage_params();
  for (int i_var = 0; i_var < params.n_var; ++i_var) ghost_state(i_var) = _state(i_var);
  for (Int i = 0; i < ghost_state.size(); ++i) ghost_state[i] *= _noise[i];
}

Farfield::Farfield(Mat<> state, int n_dim, Turbulence_model turb)
: _n_dim{n_dim}
, _mmtm(n_dim)
, _turb_vars(2)
, _turb{turb}
{
  _mass = state(n_dim);
  _mmtm = state(Eigen::seqN(0, _n_dim));
  double int_ener = state(_n_dim + 1) - .5*_mmtm.squaredNorm()/_mass;
  if (_turb == k_omega) {
    _turb_vars = state(Eigen::seqN(n_dim + 2, 2));
    int_ener -= state(n_dim + 2);
  }
  _pres = (_heat_ratio - 1)*int_ener;
}

void Farfield::apply_state(Boundary_connection& con) {
  auto params = con.inside().storage_params();
  Array<double> ghost = con.ghost().flow_state()(0);
  Array<double> inside = con.inside().flow_state()(0);
  Array<double> normal = con.normal();
  Array<double> cache = con.state_cache();
  int sign = math::sign(con.inside().sign());
  for (int i_qpoint = 0; i_qpoint < params.n_face_qpoint(); ++i_qpoint) {
    double mass = inside(_n_dim)[i_qpoint];
    Mat<> mmtm = inside(0, _n_dim).column(i_qpoint).vector();
    double kin_ener = .5*mmtm.squaredNorm()/mass;
    if (_turb == k_omega) kin_ener += inside(_n_dim + 2)[i_qpoint];
    Mat<> nrml = normal.column(i_qpoint).vector().normalized();
    Mat<> veloc = mmtm/mass;
    double nrml_veloc = veloc.dot(nrml);
    double pres = (_heat_ratio - 1)*(inside(_n_dim + 1)[i_qpoint] - kin_ener);
    // include a minimum value which ensures that `sound_speed` is positive
    // but will never affect whether flow is supersonic
    double sound_speed = std::sqrt(std::max(_heat_ratio*pres/mass, 1e-12*kin_ener));
    double outward_mach = sign*nrml_veloc/sound_speed;
    Mat<> turb_vars = inside(_n_dim + 2, end).column(i_qpoint).vector();
    // the velocity and outward mach number will be necessary for the flux boundary condition
    cache(0, _n_dim).column(i_qpoint).vector() = veloc;
    cache(_n_dim)[i_qpoint] = outward_mach;
    if (outward_mach > 1) { // for supersonic outflow, do nothing
    } else if (outward_mach > 0) { // for subsonic outflow, set pressure
      pres = 2*_pres - pres;
    } else { // inflow, set velocity, density, and turbulence
      mmtm = 2*_mmtm - mmtm;
      mass = 2*_mass - mass;
      if (_turb == k_omega) turb_vars = 2*_turb_vars - turb_vars;
      if (outward_mach <= -1) { // if inflow is supersonic, also set pressure
        pres = 2*_pres - pres;
      }
    }
    ghost(0, _n_dim).column(i_qpoint).vector() = mmtm;
    ghost(_n_dim)[i_qpoint] = mass;
    ghost(_n_dim + 1)[i_qpoint] = pres/(_heat_ratio - 1) + .5*mmtm.squaredNorm()/mass;
    if (_turb == k_omega) {
      ghost(_n_dim + 1)[i_qpoint] += turb_vars(0);
      ghost(_n_dim + 2, end).column(i_qpoint).vector() = turb_vars;
    }
  }
}

void Farfield::apply_flux(Boundary_connection& con) {
  auto params = con.inside().storage_params();
  Array<double> ghost = con.ghost().flow_state()(1);
  Array<double> inside = con.inside().flow_state()(1);
  Array<double> cache = con.state_cache();
  ghost = inside; // start by setting ghost flux equal to inside and then modify as needed
  for (int i_qpoint = 0; i_qpoint < params.n_face_qpoint(); ++i_qpoint) {
    double outward_mach = cache(_n_dim)[i_qpoint];
    Array<double> g = ghost.column(i_qpoint);
    Mat<> stress = -inside(0, _n_dim).column(i_qpoint).vector();
    Mat<> veloc = cache(0, _n_dim).column(i_qpoint).vector();
    if (outward_mach > 1) { // for supersonic outflow, set all fluxes to 0
      g *= -1;
    } else if (outward_mach > 0) { // for subsonic outflow, set stress to 0 but not heat flux
      g(0, _n_dim + 1) *= -1;
      //g(_n_dim + 1) -= -2*veloc.dot(stress);
      //g(_n_dim + 1) *= -1;
      if (_turb == k_omega) {
        g(_n_dim + 2, end) *= -1;
      }
    } else if (outward_mach > -1) { // for subsonic inflow, set heat flux to 0
      #if 0
      g *= -1;
      #else
      g[_n_dim + 1] = -(_mmtm/_mass + veloc).dot(stress) - inside(_n_dim + 1)[i_qpoint];
      #endif
    } // for supersonic inflow, do nothing
  }
}

Riemann_invariants::Riemann_invariants(Mat<> freestream_state)
: fs{freestream_state}, _noise(10'000)
{
  for (double& n : _noise) n = math::random_normal(1., 1e-10);
}

template <int n_dim>
Mat<> apply_char(Mat<> state, Mat<> normal, int sign, bool flip, Mat<> inside, Mat<> outside) {
  // compute characteristics
  typename Navier_stokes<>::Pde<n_dim, 2>::Characteristics ch(state, normal);
  auto eigvals = ch.eigvals();
  auto decomp = ch.decomp(inside);
  auto fs_decomp = ch.decomp(outside);
  // set eigenvectors to inside or outside values depending on sign of eigenvalues
  #if 1
  for (int i_eig = 0; i_eig < 3; ++i_eig) {
    if ((sign*eigvals(i_eig) < -0.1) == flip) decomp(all, i_eig) = 2*fs_decomp(all, i_eig) - decomp(all, i_eig);
  }
  #else
  if (flip) {
    decomp(all, 0) = 2*fs_decomp(all, 0) - decomp(all, 0);
  } else {
    decomp(all, 1) = 2*fs_decomp(all, 1) - decomp(all, 1);
    decomp(all, 2) = 2*fs_decomp(all, 2) - decomp(all, 2);
  }
  #endif
  return decomp.rowwise().sum();
}

void Riemann_invariants::apply_state(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  const int nfq = params.n_qpoint()/params.row_size;
  Array<double> ghost_state = con.ghost().flow_state()(0);
  Array<double> inside_state = con.inside().flow_state()(0);
  Array<double> cache = con.state_cache();
  Array<double> normal = con.normal();
  #if 0
  int sign = 1 - 2*con.inside().sign(); // sign of velocity of incoming characteristics
  for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
    Mat<> state(params.n_var);
    // fetch data
    Mat<> inside(params.n_var);
    for (int i_var = 0; i_var < params.n_var; ++i_var) inside(i_var) = inside_state(i_var)[i_qpoint];
    Mat<> n(params.n_dim);
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) n(i_dim) = normal(i_dim)[i_qpoint];
    // compute characteristics
    switch (params.n_dim) {
      case 1:
        // set incoming characteristics to zero and leave outgoing alone
        state = apply_char<1>(fs, n, sign, false, inside, fs);
        break;
      case 2:
        state = apply_char<2>(fs, n, sign, false, inside, fs);
        break;
      case 3:
        state = apply_char<3>(fs, n, sign, false, inside, fs);
        break;
      default:
        throw std::runtime_error("invalid dimensionality");
    }
    // limit state to ensure thermodynamic admissibility
    state(params.n_dim) = std::max(state(params.n_dim), inside(params.n_dim)/2);
    double kin_ener = .5*state(Eigen::seqN(0, params.n_dim)).squaredNorm()/state(params.n_dim);
    double inside_kin_ener = .5*inside(Eigen::seqN(0, params.n_dim)).squaredNorm()/inside(params.n_dim);
    state(params.n_dim + 1) = std::max(kin_ener + std::max(state(params.n_dim + 1) - kin_ener,
                                                           (inside(params.n_dim + 1) - inside_kin_ener)/2), 0.);
    // write to ghost state
    for (int i_var = 0; i_var < params.n_var; ++i_var) {
      ghost_state(i_var)[i_qpoint] = state(i_var);
    }
  }
  // prime state cache with inside state
  con.state_cache() = inside_state();
  #elif 1
  int sign = math::sign(con.inside().sign());
  int nd = params.n_dim;
  int i = 0;
  for (int i_qpoint = 0; i_qpoint < params.n_face_qpoint(); ++i_qpoint) {
    Array<double> state({2, params.n_var});
    state(0) = inside_state.column(i_qpoint);
    state(1).vector() = fs;
    for (int i_var = 0; i_var < params.n_var; ++i_var) ghost_state[i] *= _noise[i++];
    Array<double> n({nd});
    n = normal.column(i_qpoint);
    n *= sign/n.norm();
    double accoustic [2];
    double entropy = 0;
    Array<double> veloc_tang({nd});
    double nrml_mach;
    for (int i_side = 0; i_side < 2; ++i_side) {
      double mass = state(i_side)[nd];
      Array<double> veloc({nd});
      veloc = state(i_side)(0, nd)/mass;
      double kin_ener = .5*mass*veloc.norm_squared();
      double int_ener = state(i_side)[nd + 1] - kin_ener;
      double sound_speed = std::sqrt(std::max(1e-10*kin_ener, 1.4*0.4*int_ener)/mass);
      double nrml_veloc = (veloc*n).sum();
      if (i_side == 0) nrml_mach = nrml_veloc/sound_speed;
      if ((nrml_mach >  1) != i_side) accoustic[0] = nrml_veloc - 2*sound_speed/0.4;
      if ((nrml_mach < -1) == i_side) accoustic[1] = nrml_veloc + 2*sound_speed/0.4;
      if ((nrml_mach >  0) != i_side) {
        entropy = sound_speed*sound_speed/(1.4*std::pow(mass, 0.4));
        veloc_tang = veloc - nrml_veloc*n;
      }
    }
    cache(0)[i_qpoint] = nrml_mach;
    Array<double> veloc({nd});
    veloc = .5*(accoustic[0] + accoustic[1])*n + veloc_tang;
    double sound_speed = std::max(0., 0.4*(accoustic[1] - accoustic[0])/4);
    double mass = std::pow(sound_speed*sound_speed/(1.4*entropy), 1./0.4);
    double pressure = sound_speed*sound_speed*mass/1.4;
    ghost_state(0, nd).column(i_qpoint) = mass*veloc;
    ghost_state(nd)[i_qpoint] = mass;
    ghost_state(nd + 1)[i_qpoint] = pressure/0.4 + .5*mass*veloc.norm_squared();
  }
  ghost_state = 2.*ghost_state - inside_state;
  #else
  for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
    ghost_state.column(i_qpoint).vector() = inside_state.column(i_qpoint).vector();
  }
  #endif
}

void Riemann_invariants::apply_flux(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  const int nfq = params.n_qpoint()/params.row_size;
  Array<double> ghost_flux = con.ghost().flow_state()(1);
  Array<double> inside_flux = con.inside().flow_state()(1);
  Array<double> cache = con.state_cache();
  #if 0
  Array<double> state_cache = con.state_cache();
  Array<double> normal = con.normal();
  int sign = 1 - 2*con.inside().sign();
  for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
    // fetch data
    Mat<> inside(params.n_var); // flux
    Mat<> cache(params.n_var); // state
    for (int i_var = 0; i_var < params.n_var; ++i_var) {
      inside(i_var) = inside_flux(i_var)[i_qpoint];
      cache(i_var) = state_cache(i_var)[i_qpoint];
    }
    Mat<> n(params.n_dim);
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) n(i_dim) = normal(i_dim)[i_qpoint];
    // compute characteristics
    Mat<> state;
    switch (params.n_dim) {
      case 1:
        // set outgoing characteristic flux to zero and leave incoming alone
        state = apply_char<1>(fs, n, sign, true, inside, Mat<>::Zero(params.n_var));
        break;
      case 2:
        state = apply_char<2>(fs, n, sign, true, inside, Mat<>::Zero(params.n_var));
        break;
      case 3:
        state = apply_char<3>(fs, n, sign, true, inside, Mat<>::Zero(params.n_var));
        break;
      default:
        throw std::runtime_error("invalid dimensionality");
    }
    // write to ghost flux
    for (int i_var = 0; i_var < params.n_var; ++i_var) {
      ghost_flux(i_var)[i_qpoint] = state(i_var);
    }
  }
  #elif 1
  int sign = math::sign(con.inside().sign());
  int nd = params.n_dim;
  ghost_flux = inside_flux;
  for (int i_qpoint = 0; i_qpoint < params.n_face_qpoint(); ++i_qpoint) {
    double nrml_mach = cache(0)[i_qpoint];
    if (nrml_mach < -1) {
    } else if (nrml_mach < 0) {
      ghost_flux(nd + 1)[i_qpoint] *= -1;
    } else if (nrml_mach < 1) {
      ghost_flux(0, nd + 1).column(i_qpoint) *= -1;
    } else {
      ghost_flux.column(i_qpoint) *= -1;
    }
  }
  #else
  ghost_flux = -inside_flux;
  #endif
}

void Pressure_outflow::apply_state(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  const int nfq = params.n_qpoint()/params.row_size;
  Array<double> ghost_state = con.ghost().flow_state()(0);
  Array<double> inside_state = con.inside().flow_state()(0);
  Array<double> state_cache = con.state_cache();
  Array<double> normal = con.normal();
  int sign = 2*con.inside().sign() - 1;
  for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
    // fetch data
    Mat<> inside(params.n_var);
    for (int i_var = 0; i_var < params.n_var; ++i_var) inside(i_var) = inside_state(i_var)[i_qpoint];
    Mat<> n(params.n_dim);
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) n(i_dim) = normal(i_dim)[i_qpoint];
    Mat<> ghost = inside;
    // if subsonic, set pressure to specified value
    Mat<> mmtm = inside(Eigen::seqN(0, params.n_dim));
    double nrml_veloc = mmtm.dot(n)/inside(params.n_dim)/n.norm();
    double kin_ener = .5*mmtm.squaredNorm()/inside(params.n_dim);
    if (_turb == k_omega) kin_ener += inside(params.n_dim + 2)/inside(params.n_dim);
    double pres = std::max(.4*(inside(params.n_dim + 1) - kin_ener), 0.);
    double sound_speed = std::sqrt(1.4*pres/inside(params.n_dim));
    double outflow_mach = nrml_veloc*sign/sound_speed;
    if (!(outflow_mach > 1.)) { // includes case where `outflow_mach` is NaN
      ghost(params.n_dim + 1) = (2*_pres - pres)/.4 + kin_ener;
    }
    if (outflow_mach < 0) ghost(Eigen::seqN(0, params.n_dim)) = -mmtm; // prevent inflow
    state_cache(0)[i_qpoint] = outflow_mach;
    // write to ghost flux
    for (int i_var = 0; i_var < params.n_var; ++i_var) {
      ghost_state(i_var)[i_qpoint] = ghost(i_var);
    }
  }
}

void Pressure_outflow::apply_flux(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  const int nfq = params.n_qpoint()/params.row_size;
  Array<double> state_cache = con.state_cache();
  Array<double> ghost = con.ghost().flow_state()(1);
  Array<double> inside = con.inside().flow_state()(1);
  ghost(0, params.n_dim + 1) = -inside(0, params.n_dim + 1);
  for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
    int s = math::sign(state_cache(0)[i_qpoint] > 1.);
    ghost(params.n_dim + 1)[i_qpoint] = s*inside(params.n_dim + 1)[i_qpoint];
  }
}

void Freestream::apply_flux(Boundary_connection& con) {copy_state(con);}

void reflect_normal(double* gh_f, double* nrml, int nq, int nd) {
  for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
    double dot = 0.;
    double norm_sq = 0.;
    for (int i_dim = 0; i_dim < nd; ++i_dim) {
      double n = nrml[i_dim*nq + i_qpoint];
      dot += gh_f[i_dim*nq + i_qpoint]*n;
      norm_sq += n*n;
    }
    for (int i_dim = 0; i_dim < nd; ++i_dim) {
      gh_f[i_dim*nq + i_qpoint] -= 2*dot*nrml[i_dim*nq + i_qpoint]/norm_sq;
    }
  }
}

void reflect_momentum(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  Array<double> ghost_state = con.ghost().flow_state()(0);
  Array<double> inside_state = con.inside().flow_state()(0);
  ghost_state = inside_state;
  reflect_normal(ghost_state.data(), con.normal().data(), params.n_qpoint()/params.row_size, params.n_dim);
}

void Nonpenetration::apply_state(Boundary_connection& con) {
  reflect_momentum(con);
}

void Nonpenetration::apply_flux(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  Array<double> ghost_state = con.ghost().flow_state()(1);
  Array<double> inside_state = con.inside().flow_state()(1);
  ghost_state = -inside_state;
  reflect_normal(ghost_state.data(), con.normal().data(), params.n_qpoint()/params.row_size, params.n_dim);
}

void Nonpenetration::apply_advection(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  const int nfq = params.n_qpoint()/params.row_size;
  Array<double> ghost_state = con.ghost().advection_state();
  Array<double> inside_state = con.inside().advection_state();
  Array<double> normal = con.normal();
  int nd = params.n_dim;
  for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
    Mat<> veloc(nd);
    Mat<> n(nd);
    for (int i_dim = 0; i_dim < nd; ++i_dim) {
      n(i_dim) = normal(i_dim)[i_qpoint];
      veloc(i_dim) = inside_state(i_dim)[i_qpoint];
    }
    veloc -= 2*veloc.dot(n)*n/n.squaredNorm();
    for (int i_dim = 0; i_dim < nd; ++i_dim) ghost_state(i_dim)[i_qpoint] = veloc(i_dim);
  }
  ghost_state(nd, end) = inside_state(nd, end);
}

No_slip::No_slip(std::shared_ptr<Thermal_bc> thermal, double heat_rat, Transport_model visc,
                 Turbulence_model turb, double coercion)
: _coercion{coercion}
, _thermal{thermal}
, _viscosity{visc}
, _turb{turb}
, _heat_rat{heat_rat}
{}

double Thermal_equilibrium::ghost_heat_flux(Mat<> scalar_state, double) {
  double temp = scalar_state(1)*(heat_rat - 1)/(scalar_state(0)*constants::specific_gas_air);
  double radiative_flux = emissivity*constants::stefan_boltzmann*math::pow(temp, 4);
  double conductive_flux = heat_transfer_coef*(temp - temperature);
  return radiative_flux + conductive_flux;
}

void No_slip::apply_state(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  const int nfq = params.n_qpoint()/params.row_size;
  Array<double> ghost_state = con.ghost().flow_state()(0);
  Array<double> inside_state = con.inside().flow_state()(0);
  Array<double> state_cache = con.state_cache();
  Array<double> presc = con.prescribed_data();
  int nd = params.n_dim;
  // set ghost state
  // momentum
  for (int i_dim = 0; i_dim < nd; ++i_dim) {
    ghost_state(i_dim) = 2.*presc(i_dim)*inside_state(nd) - inside_state(i_dim);
  }
  // density
  ghost_state(nd) = inside_state(nd);
  // energy
  for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
    Mat<> state(params.n_dim + 2); // yes, this should be ignoring turbulence variables
    for (int i_var = 0; i_var < params.n_dim + 2; ++i_var) state(i_var) = inside_state(i_var)[i_qpoint];
    double kin_ener = .5*state(Eigen::seqN(0, nd)).squaredNorm()/state(nd);
    state(nd + 1) -= kin_ener;
    double ghost_energy = _thermal->ghost_energy(state(Eigen::seqN(nd, params.n_var - nd)));
    if (ghost_energy > state(nd + 1)) ghost_energy += ghost_energy - state(nd + 1);
    else ghost_energy *= ghost_energy/state(nd + 1);
    ghost_state(nd + 1)[i_qpoint] = ghost_energy + kin_ener;
  }
  if (_turb == k_omega) {
    ghost_state(nd + 2) = -inside_state(nd + 2); // set turbulent kinetic energy to 0
    for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
      // set dissipation based on wall roughness
      double mass = inside_state(nd)[i_qpoint];
      double energy = inside_state(nd + 1)[i_qpoint]/mass;
      for (int i_dim = 0; i_dim < nd; ++i_dim) {
        energy -= .5*math::pow(inside_state(i_dim)[i_qpoint]/mass, 2);
      }
      double dyn_visc = _viscosity.coefficient(std::sqrt(std::abs(energy*(_heat_rat - 1.)
                                                         /constants::specific_gas_air)));
      double roughness = presc(nd)[i_qpoint];
      double omega_wall = 4e4*dyn_visc/(mass*roughness*roughness);
      ghost_state(nd + 3)[i_qpoint] = 2*std::log(omega_wall)*mass - inside_state(params.n_dim + 3)[i_qpoint];
    }
  }
  // prime `state_cache` with average state for use in emissivity BC
  state_cache = (ghost_state + inside_state)/2.;
}

void No_slip::apply_flux(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  const int nfq = params.n_qpoint()/params.row_size;
  Array<double> ghost_state = con.ghost().flow_state()(1);
  Array<double> inside_state = con.inside().flow_state()(1);
  Array<double> normal = con.normal();
  Array<double> state_cache = con.state_cache();
  // set momentum and mass flux (pretty straightforward)
  ghost_state(0, params.n_dim) = inside_state(0, params.n_dim);
  ghost_state(params.n_dim) = -inside_state(params.n_dim);
  // set energy flux depending on thermal boundary condition
  for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
    double nrml = 0;
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      nrml += normal(i_dim)[i_qpoint]*normal(i_dim)[i_qpoint];
    }
    nrml = std::sqrt(nrml);
    int flux_sign = 2*con.inside().sign() - 1;
    Mat<> state(params.n_var);
    for (int i_var = 0; i_var < params.n_var; ++i_var) state(i_var) = state_cache(i_var)[i_qpoint];
    state(params.n_dim + 1) -= state(Eigen::seqN(0, params.n_dim)).squaredNorm()/(2.*state(params.n_dim));
    double inside_ener = inside_state(params.n_dim + 1)[i_qpoint];
    double ghost_heat = _thermal->ghost_heat_flux(state(Eigen::seqN(params.n_dim, params.n_var - params.n_dim)),
                                                  inside_ener*flux_sign/nrml);
    ghost_state(params.n_dim + 1)[i_qpoint] = _coercion*(nrml*flux_sign*ghost_heat - inside_ener) + inside_ener;
  }
  // set turbulence variables
  ghost_state(params.n_dim + 2, end) = inside_state(params.n_dim + 2, end);
}

void No_slip::apply_advection(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  Array<double> ghost_state = con.ghost().advection_state();
  Array<double> inside_state = con.inside().advection_state();
  // set velocity to 0
  ghost_state(0, params.n_dim) = -inside_state(0, params.n_dim);
  // don't change advected scalar
  ghost_state(params.n_dim, end) = inside_state(params.n_dim, end);
}

void No_slip::set_prescribed(Interpreter& inter, Boundary_connection& con) {
  auto sub = inter.make_sub();
  auto params = con.ghost().storage_params();
  const int nd = params.n_dim;
  const int nq = params.n_qpoint()/params.row_size;
  sub.variables->assign("pos", con.position());
  sub.variables->assign("normal", con.normal());
  auto expr = inter.variables->lookup<std::string>("wall_velocity");
  HEXED_ASSERT(expr, "`wall_velocity` must be specified for `No_slip`");
  sub.exec(expr.value());
  Array<double> data = con.prescribed_data();
  for (int i_dim = 0; i_dim < nd; ++i_dim) {
    sub.variables->assign_array(data(i_dim), "velocity" + std::to_string(i_dim));
  }
  if (_turb == k_omega) {
    Array<double> state = con.state_cache();
    Array<double> flux = con.flux_cache();
    Array<double> normal = con.normal();
    double area = con.inside().nominal_area();
    bool local = inter.variables->get<int>("local_roughness");
    if (local) {
      double max_rough = inter.variables->get<double>("hexed_max_roughness");
      double max_plus = inter.variables->get<double>("max_roughness_plus");
      for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
        double nrml = 0;
        double stress = 0;
        for (int i_dim = 0; i_dim < nd; ++i_dim) {
          stress += math::pow(flux(i_dim)[i_qpoint], 2);
          nrml += math::pow(normal(i_dim)[i_qpoint], 2);
        }
        stress = std::sqrt(stress/nrml)/area;
        double density = state(nd)[i_qpoint];
        double temperature = state(nd + 1)[i_qpoint]*(_heat_rat - 1)/density/constants::specific_gas_air;
        double dyn_visc = _viscosity.coefficient(std::sqrt(temperature));
        double friction_veloc = std::sqrt(stress/density);
        double inv_length = (friction_veloc*density)/dyn_visc;
        data(nd)[i_qpoint] = 1./std::pow(1./math::pow(max_rough, 4) + math::pow(inv_length/max_plus, 4), .25);
      }
    } else {
      data(nd) = inter.variables->get<double>("hexed_surface_roughness");
    }
  }
}

void Copy::apply_state(Boundary_connection& con) {
  copy_state(con);
}

void Copy::apply_flux(Boundary_connection& con) {
  copy_state(con);
}

void Copy::apply_advection(Boundary_connection& con) {
  copy_state(con);
}

void Outflow::apply_state(Boundary_connection& con) {
  copy_state(con);
}

void Outflow::apply_flux(Boundary_connection& con) {
  // set to negative of inside flux
  con.ghost().flow_state()(1) = -con.inside().flow_state()(1);
}

Expression_bc::Expression_bc(Interpreter& inter, std::string state_expr, std::string flux_expr)
: _inter{inter}, _exprs{state_expr, flux_expr}
{}

void Expression_bc::_apply(Boundary_connection& con, bool is_flux) {
  auto sub = _inter.make_sub();
  auto params = con.ghost().storage_params();
  for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
    sub.variables->assign("pos" + to_string(i_dim), con.position()(i_dim));
    sub.variables->assign("normal" + to_string(i_dim), con.normal()(i_dim));
  }
  Array<double> inside = con.inside().flow_state();
  std::array<std::string, 2> names {"state", "flux"};
  for (int i = 0; i < 2; ++i) {
    for (int i_var = 0; i_var < params.n_var; ++i_var) {
      sub.variables->assign(names[i] + to_string(i_var), inside(i)(i_var));
    }
  }
  sub.exec(_exprs[is_flux]);
  Array<double> ghost = con.ghost().flow_state()(is_flux);
  for (int i_var = 0; i_var < params.n_var; ++i_var) {
    sub.variables->assign_array(ghost(i_var), "ghost_" + names[is_flux] + to_string(i_var));
  }
}

}
