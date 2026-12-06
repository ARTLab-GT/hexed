#include <hexed/Boundary_condition.hpp>
#include <hexed/math.hpp>
#include <hexed/kernel_factory.hpp>
#include <hexed/constants.hpp>
#include <hexed/Printer.hpp>
#include <hexed/Gauss_legendre.hpp>

namespace hexed {

void copy_state(Boundary_connection& con) {
  con.ghost().full_state() = con.inside().full_state();
}

void Flow_bc::apply_state_smear(Boundary_connection& con) {
  con.ghost().flow_state()(0) = con.inside().flow_state()(0);
}

void Flow_bc::apply_flux_smear(Boundary_connection& con) {
  con.ghost().flow_state()(1) = -con.inside().flow_state()(1);
}

void Flow_bc::apply_advection(Boundary_connection& con, int i_offset) {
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

void Flow_bc::apply_adjoint(Boundary_connection& con) {
  con.ghost().adjoint() = -con.inside().adjoint();
}

void Flow_bc::init_cache(Boundary_connection& con) {
  con.state_cache() = con.inside().flow_state()(0);
  con.flux_cache() = con.inside().flow_state()(1);
}

Freestream::Freestream(Mat<> freestream_state)
: _state{freestream_state}
{}

void Freestream::apply_state(Boundary_connection& con) {
  Array<double> ghost_state = con.ghost().flow_state()(0);
  auto params = con.ghost().storage_params();
  for (int i_var = 0; i_var < params.n_var; ++i_var) ghost_state(i_var) = _state(i_var);
}

Riemann_invariants::Riemann_invariants(Mat<> freestream_state, Turbulence_model turb)
: _state{freestream_state}, _turb{turb}
{}

void Riemann_invariants::apply_state(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  Array<double> ghost_state = con.ghost().flow_state()(0);
  Array<double> inside_state = con.inside().flow_state()(0);
  Array<double> cache = con.state_cache();
  Array<double> normal = con.normal();
  int sign = math::sign(con.inside().sign());
  int nd = params.n_dim;
  for (int i_qpoint = 0; i_qpoint < params.n_face_qpoint(); ++i_qpoint) {
    Array<double> state({2, params.n_var});
    state(0) = inside_state.column(i_qpoint);
    state(1).vector() = _state;
    Array<double> n({nd});
    n = normal.column(i_qpoint);
    n *= sign/n.norm();
    double accoustic [2] {};
    double entropy = 0;
    Array<double> veloc_tang({nd});
    double nrml_mach = 0.;
    Array<double> turb_vars({2});
    for (int i_side = 0; i_side < 2; ++i_side) {
      double mass = state(i_side)[nd];
      Array<double> veloc({nd});
      veloc = state(i_side)(0, nd)/mass;
      double kin_ener = .5*mass*veloc.norm_squared();
      double int_ener = state(i_side)[nd + 1] - kin_ener;
      double sound_speed = std::sqrt(std::max(1e-10*kin_ener, 1.4*0.4*int_ener)/mass);
      double nrml_veloc = (veloc*n).sum();
      if (i_side == 0) {
        nrml_mach = nrml_veloc/sound_speed;
        cache(0, nd).column(i_qpoint) = veloc;
      }
      if ((nrml_mach >  1) != i_side) accoustic[0] = nrml_veloc - 2*sound_speed/0.4;
      if ((nrml_mach < -1) == i_side) accoustic[1] = nrml_veloc + 2*sound_speed/0.4;
      if ((nrml_mach >  0) != i_side) {
        entropy = sound_speed*sound_speed/(1.4*std::pow(mass, 0.4));
        veloc_tang = veloc - nrml_veloc*n;
        if (_turb == k_omega) turb_vars = state(i_side)(params.n_dim + 2, end);
      }
    }
    cache(nd)[i_qpoint] = nrml_mach;
    Array<double> veloc({nd});
    veloc = .5*(accoustic[0] + accoustic[1])*n + veloc_tang;
    double sound_speed = std::max(0., 0.4*(accoustic[1] - accoustic[0])/4);
    double mass = std::pow(sound_speed*sound_speed/(1.4*entropy), 1./0.4);
    double pressure = sound_speed*sound_speed*mass/1.4;
    ghost_state(0, nd).column(i_qpoint) = 2*mass*veloc - inside_state(0, nd).column(i_qpoint);
    ghost_state(nd)[i_qpoint] = mass*mass/inside_state(nd)[i_qpoint];
    double ener = pressure/0.4 + .5*mass*veloc.norm_squared();
    ghost_state(nd + 1)[i_qpoint] = std::max(0., 2*ener - inside_state(nd + 1)[i_qpoint]);
    if (_turb == k_omega) {
      ghost_state(nd + 2, end).column(i_qpoint) = 2.*turb_vars - inside_state(nd + 2, end).column(i_qpoint);
      ghost_state(nd + 2)[i_qpoint] = std::max(0., ghost_state(nd + 2)[i_qpoint]);
    }
  }
}

void Riemann_invariants::apply_flux(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  Array<double> ghost_flux = con.ghost().flow_state()(1);
  Array<double> inside_flux = con.inside().flow_state()(1);
  Array<double> cache = con.state_cache();
  int nd = params.n_dim;
  ghost_flux = inside_flux;
  for (int i_qpoint = 0; i_qpoint < params.n_face_qpoint(); ++i_qpoint) {
    double nrml_mach = cache(nd)[i_qpoint];
    if (nrml_mach < -1) {
    } else if (nrml_mach < 0) {
      ghost_flux(nd + 1)[i_qpoint] *= -1;
    } else if (nrml_mach < 1) {
      // flip everything except energy
      ghost_flux.column(i_qpoint) *= -1;
      ghost_flux(nd + 1)[i_qpoint] *= -1;
    } else {
      ghost_flux.column(i_qpoint) *= -1;
    }
  }
}

void Pressure_outflow::apply_state(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  const int nfq = params.n_qpoint()/params.row_size;
  Array<double> ghost_state = con.ghost().flow_state();
  Array<double> inside_state = con.inside().flow_state();
  Array<double> state_cache = con.state_cache();
  Array<double> normal = con.normal();
  ghost_state = inside_state;
  int sign = math::sign(con.inside().sign());
  for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
    Mat<> n(params.n_dim);
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) n(i_dim) = normal(i_dim)[i_qpoint];
    // if subsonic, set pressure to specified value
    Mat<> mmtm = inside_state(0)(0, params.n_dim).column(i_qpoint).vector();
    double mass = inside_state(0)(params.n_dim)[i_qpoint];
    double nrml_veloc = mmtm.dot(n)/mass/n.norm();
    double kin_ener = .5*mmtm.squaredNorm()/mass;
    double pres = std::max(.4*(inside_state(0)(params.n_dim + 1)[i_qpoint] - kin_ener), 0.);
    double sound_speed = std::sqrt(1.4*pres/mass);
    double outflow_mach = nrml_veloc*sign/sound_speed;
    if (!(outflow_mach > 1.)) { // includes case where `outflow_mach` is NaN
      ghost_state(0)(params.n_dim + 1)[i_qpoint] += 2*(_pres - pres)/.4;
    }
    if (outflow_mach < 0) {
      ghost_state(0)(0, params.n_dim).column(i_qpoint).vector() *= -1; // prevent inflow
    }
    state_cache(0, params.n_dim).column(i_qpoint).vector() = mmtm/mass;
    state_cache(params.n_dim)[i_qpoint] = outflow_mach;
  }
}

void Pressure_outflow::apply_flux(Boundary_connection& con) {
  auto params = con.ghost().storage_params();
  const int nfq = params.n_qpoint()/params.row_size;
  Array<double> state_cache = con.state_cache();
  Array<double> ghost = con.ghost().flow_state()(1);
  Array<double> inside = con.inside().flow_state()(1);
  ghost = -inside;
  for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
    if (state_cache(params.n_dim)[i_qpoint] < 1.) {
      ghost(params.n_dim + 1)[i_qpoint] *= -1;
    }
  }
}

void Pressure_outflow::apply_advection(Boundary_connection& con, int i_offset) {
  auto params = con.ghost().storage_params();
  const int nd = params.n_dim;
  const int nfq = params.n_face_qpoint();
  const int n_adv = params.n_advection(params.row_size);
  Array<double> inside_state = con.inside().advection_state();
  Array<double> ghost_state = con.ghost().advection_state();
  Array<double> normal = con.normal();
  ghost_state(0, nd) = inside_state(0, nd);
  int sign = math::sign(con.inside().sign());
  Mat<> nodes = 2*Gauss_legendre(n_adv).nodes() + Mat<>::Constant(n_adv, math::sign(i_offset)*.707/n_adv - 1.);
  for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
    Mat<> nrml = normal.column(i_qpoint).vector();
    Mat<> veloc = inside_state(0, nd).column(i_qpoint).vector();
    bool outflow = sign*nrml.dot(veloc) > 0;
    for (int i_adv = 0; i_adv < n_adv; ++i_adv) {
      if (outflow == (nodes(i_adv) > 0)) {
        ghost_state(nd + i_adv)[i_qpoint] = inside_state(nd + i_adv)[i_qpoint];
      } else {
        ghost_state(nd + i_adv)[i_qpoint] = 2. - inside_state(nd + i_adv)[i_qpoint];
      }
    }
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

void Nonpenetration::apply_state_smear(Boundary_connection& con) {apply_state(con);}
void Nonpenetration::apply_flux_smear(Boundary_connection& con) {apply_flux(con);}

void Nonpenetration::apply_advection(Boundary_connection& con, int i_offset) {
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
  double temp = std::max(0., scalar_state(1)*(heat_rat - 1)/(scalar_state(0)*constants::specific_gas_air));
  double radiative_flux = emissivity*constants::stefan_boltzmann*math::pow(temp, 4);
  double conductive_flux = heat_transfer_coef*(temp - temperature);
  double f = radiative_flux + conductive_flux;
  return std::isfinite(f) ? f : 0.;
}

void No_slip::apply_state(Boundary_connection& con) {
  _apply_state(con, true);
}

void No_slip::apply_flux(Boundary_connection& con) {
  _apply_flux(con, true);
}

void No_slip::apply_state_smear(Boundary_connection& con) {
  _apply_state(con, false);
}
void No_slip::apply_flux_smear(Boundary_connection& con) {
  _apply_flux(con, false);
}

void No_slip::apply_advection(Boundary_connection& con, int i_offset) {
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
    double max_rough = inter.variables->get<double>("hexed_max_roughness");
    double max_plus = inter.variables->get<double>("max_roughness_plus");
    // this is overwritten later for local adaptive roughness
    double roughness = inter.variables->get<double>("hexed_surface_roughness");
    double area = con.inside().nominal_area();
    for (int i_qpoint = 0; i_qpoint < nq; ++i_qpoint) {
      double density = state(nd)[i_qpoint];
      double temperature = state(nd + 1)[i_qpoint]*(_heat_rat - 1)/density/constants::specific_gas_air;
      double dyn_visc = _viscosity.coefficient(std::sqrt(temperature));
      if (inter.variables->get<int>("local_roughness") && inter.variables->get<int>("adaptive_roughness")) {
        double nrml = 0;
        double stress = 0;
        for (int i_dim = 0; i_dim < nd; ++i_dim) {
          stress += math::pow(flux(i_dim)[i_qpoint], 2);
          nrml += math::pow(normal(i_dim)[i_qpoint], 2);
        }
        stress = std::sqrt(stress/nrml)/area;
        double friction_veloc = std::sqrt(stress/density);
        double inv_length = (friction_veloc*density)/dyn_visc;
        roughness = 1./std::pow(1./math::pow(max_rough, 4) + math::pow(inv_length/max_plus, 4), .25);
      }
      double omega_wall = 4e4*dyn_visc/(density*roughness*roughness);
      data(nd)[i_qpoint] = std::log(omega_wall)*density;
    }
  }
}

void No_slip::_apply_state(Boundary_connection& con, bool real_turbulence) {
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
  // energy/turbulence
  for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
    double mass = std::abs(inside_state(nd)[i_qpoint]);
    double energy = inside_state(nd + 1)[i_qpoint];
    double ghost_energy = std::max(0., _thermal->ghost_energy(Mat<2>{mass, energy}));
    if (ghost_energy < energy) ghost_energy *= ghost_energy/energy;
    else ghost_energy += ghost_energy - energy;
    ghost_state(nd + 1)[i_qpoint] = ghost_energy;
    if (_turb == k_omega) {
      if (real_turbulence) {
        ghost_state(nd + 2)[i_qpoint] = -inside_state(nd + 2)[i_qpoint]; // set turbulent kinetic energy to 0
        // set turbulent dissipation to precomputed value
        double inside_diss = inside_state(params.n_dim + 3)[i_qpoint];
        ghost_state(nd + 3)[i_qpoint] = 2*presc(nd)[i_qpoint] - inside_diss;
      } else {
        // don't constrain turbulent variables
        ghost_state(nd + 2, end) = inside_state(nd + 2, end);
      }
    }
  }
  // prime `state_cache` with average state for use in emissivity BC
  state_cache = (ghost_state + inside_state)/2.;
}

void No_slip::_apply_flux(Boundary_connection& con, bool real_turbulence) {
  auto params = con.ghost().storage_params();
  const int nfq = params.n_qpoint()/params.row_size;
  Array<double> ghost_flux = con.ghost().flow_state()(1);
  Array<double> inside_flux = con.inside().flow_state()(1);
  Array<double> normal = con.normal();
  Array<double> state_cache = con.state_cache();
  // set momentum and mass flux (pretty straightforward)
  ghost_flux(0, params.n_dim) = inside_flux(0, params.n_dim);
  ghost_flux(params.n_dim) = -inside_flux(params.n_dim);
  // set energy flux depending on thermal boundary condition
  for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
    double nrml = 0;
    for (int i_dim = 0; i_dim < params.n_dim; ++i_dim) {
      nrml += normal(i_dim)[i_qpoint]*normal(i_dim)[i_qpoint];
    }
    nrml = std::sqrt(nrml);
    int flux_sign = 2*con.inside().sign() - 1;
    double inside_ener = inside_flux(params.n_dim + 1)[i_qpoint];
    Mat<2> scalar_state = state_cache(params.n_dim, params.n_dim + 2).column(i_qpoint).vector();
    double ghost_heat = _thermal->ghost_heat_flux(scalar_state, inside_ener*flux_sign/nrml);
    ghost_flux(params.n_dim + 1)[i_qpoint] = _coercion*(nrml*flux_sign*ghost_heat - inside_ener) + inside_ener;
  }
  // Set turbulence variables (if not `real_turbulence`, set flux to 0. Otherwise don't constrain.
  ghost_flux(params.n_dim + 2, end) = double(math::sign(real_turbulence))*inside_flux(params.n_dim + 2, end);
}

void Copy::apply_state(Boundary_connection& con) {
  copy_state(con);
}

void Copy::apply_flux(Boundary_connection& con) {
  copy_state(con);
}

void Copy::apply_advection(Boundary_connection& con, int i_offset) {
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
