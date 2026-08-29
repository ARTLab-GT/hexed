#include <filesystem>
#include <hexed/config.hpp>
#include <hexed/Case.hpp>
#include <hexed/Printer.hpp>
#include <hexed/standard_atmosphere.hpp>
#include <hexed/vis_variables.hpp>
#include <hexed/Csv.hpp>
#include <hexed/Mpi.hpp>

const double heat_rat = 1.4;

void hexed::Case::_create_heisenbergs() {
  _create_heisenberg<std::string>("setup_output", true, [this]() {
    _input.synch_variables();
    std::string fname = _vars("working_dir") + "output" + (HEXED_USE_MPI ? str_cat(world_rank()) : "") + ".txt";
    _output_file = std::make_unique<std::ofstream>(fname);
    for (auto* printer : {&printers::info, &printers::warn, &printers::error}) {
      printer->printers.push_back(std::make_shared<Stream_printer>(*_output_file));
    }
    _log_file = std::make_unique<std::ofstream>(str_cat(_vars("working_dir"), "log_rank", world_rank(), ".txt"));
    printers::log.printers.push_back(std::make_shared<Stream_printer>(*_log_file));
    if (world_rank() == 0) {
      char utc [100];
      std::strftime(utc, 100, "%Y-%m-%d %H:%M:%S", std::gmtime(&_start_time));
      printers::info("Commencing simulation with Hexed version ", config::version_major, ".",
                     config::version_minor, ".", config::version_patch, " (commit ",
                     config::commit, ") at ", utc, " UTC (", _start_time, " Unix Time).\n");
    }
    return "";
  });

  _create_heisenberg<std::string>("compute_freestream", false, [this]() {
    int n_dim = _input.inter.variables->get<int, assert::User_error>("n_dim", "User must define `n_dim`.");
    HEXED_ASSERT((n_dim > 0) && (n_dim <= 3), "`n_dim` must be an integer in [1, 3]", assert::User_error);
    HEXED_ASSERT(_input.inter.variables->exists_recursive("row_size"), "no row size ??");
    int row_size = _input.inter.variables->get<int, assert::User_error>(
      "row_size",
      "`row_size` is not defined as an integer (did you define it as a different type?)"
    );
    HEXED_ASSERT(row_size >= 2 && row_size <= config::max_row_size,
                 str_cat("`row_size` must be between 2 and ", config::max_row_size), assert::User_error)
    int n_var = n_dim + 2 + 2*(_vars("turbulence_model") == "k-omega");
    _input.inter.variables->assign("n_var", n_var);
    _input.inter.variables->get<double, assert::User_error>("reference_length", "Must specify `reference_length`.");
    if (n_dim == 3) {
      _input.inter.variables->get<double, assert::User_error>("reference_area", "Must specify `reference_area`.");
    } else {
      HEXED_ASSERT(!_input.inter.variables->exists_recursive("reference_area"), "Cannot specify `reference_area` in 2D",
                   assert::User_error)
    }
    Mat<> freestream(n_var);
    if (_input.inter.variables->lookup<double>("freestream0")) {
      freestream = _get_vector("freestream", n_dim + 2);
    } else {
      bool reynolds_specified;
      if (_input.inter.variables->lookup<double>("reynolds").has_value()) {
        reynolds_specified = true;
        HEXED_ASSERT(_input.inter.variables->lookup<double>("freestream_temperature"),
                     "Must specify `freestream_temperature` if `reynolds` is specified.", assert::User_error)
        HEXED_ASSERT(!_input.inter.variables->lookup<double>("freestream_pressure"),
                     "Cannot specify both Reynolds number and pressure.", assert::User_error)
        HEXED_ASSERT(!_input.inter.variables->lookup<double>("freestream_density"),
                     "Cannot specify both Reynolds number and density.", assert::User_error)
      } else {
        reynolds_specified = false;
        if (_input.inter.variables->lookup<double>("altitude")) {
          HEXED_ASSERT(!_input.inter.variables->lookup<double>("freestream_temperature"),
                       "Cannot specify both altitude and temperature (consider `temperature_offset`)",
                       assert::User_error)
          HEXED_ASSERT(!_input.inter.variables->lookup<double>("freestream_pressure"),
                       "Cannot specify both altitude and pressure.", assert::User_error)
          HEXED_ASSERT(!_input.inter.variables->lookup<double>("freestream_density"),
                       "Cannot specify both altitude and density.", assert::User_error)
          auto dens_pres = standard_atmosphere(_vard("altitude"), _vard("temperature_offset"));
          _input.inter.variables->assign<double>("freestream_density", dens_pres[0]);
          _input.inter.variables->assign<double>("freestream_pressure", dens_pres[1]);
        }
        HEXED_ASSERT(  _input.inter.variables->lookup<double>("freestream_density").has_value()
                     + _input.inter.variables->lookup<double>("freestream_pressure").has_value()
                     + _input.inter.variables->lookup<double>("freestream_temperature").has_value() == 2,
                     "exactly two of freestream density, pressure, and temperature must be specified",
                     assert::User_error)
        if (_input.inter.variables->lookup<double>("freestream_density")) {
          freestream(n_dim) = _vard("freestream_density");
          if (_input.inter.variables->lookup<double>("freestream_pressure")) {
            _input.inter.variables->assign<double>("freestream_temperature",
              _vard("freestream_pressure")/(constants::specific_gas_air*_vard("freestream_density")));
          } else {
            _input.inter.variables->assign<double>("freestream_pressure",
              _vard("freestream_density")*constants::specific_gas_air*_vard("freestream_temperature"));
          }
        } else {
          _input.inter.variables->assign<double>("freestream_density",
            _vard("freestream_pressure")/(constants::specific_gas_air*_vard("freestream_temperature")));
        }
      }
      HEXED_ASSERT(  _input.inter.variables->lookup<double>("freestream_velocity0").has_value()
                   + _input.inter.variables->lookup<double>("freestream_speed").has_value()
                   + _input.inter.variables->lookup<double>("freestream_mach").has_value() == 1,
                   "exactly one of velocity, speed, and Mach number must be specified", assert::User_error);
      Mat<> veloc;
      Mat<> full_direction = Mat<>::Zero(3);
      auto direction = full_direction(Eigen::seqN(0, n_dim));
      if (_input.inter.variables->lookup<double>("freestream_velocity0")) {
        veloc = _get_vector("freestream_velocity", n_dim);
        direction = veloc.normalized();
      } else {
        double fss = std::sqrt(heat_rat*constants::specific_gas_air*_vard("freestream_temperature"));
        _input.inter.variables->assign<double>("freestream_sound_speed", fss);
        if (_input.inter.variables->lookup<double>("freestream_speed")) {
          _input.inter.variables->assign<double>("freestream_mach", _vard("freestream_speed")
                                                              /_vard("freestream_sound_speed"));
        } else {
          _input.inter.variables->assign<double>("freestream_speed", _vard("freestream_mach")
                                                               *_vard("freestream_sound_speed"));
        }
        if (_input.inter.variables->lookup<double>("freestream_direction0")) {
          direction = _get_vector("freestream_direction", n_dim).normalized();
        } else {
          direction.setUnit(n_dim, 0);
          if (n_dim == 2) {
            direction = Eigen::Rotation2D<double>(_vard("attack"))*direction;
          }
          if (n_dim == 3) {
            direction = Eigen::AngleAxis<double>(-_vard("attack"  ), Eigen::Vector3d::Unit(1))*direction;
            direction = Eigen::AngleAxis<double>( _vard("sideslip"), Eigen::Vector3d::Unit(2))*direction;
          }
        }
        veloc = _vard("freestream_speed")*direction;
        _set_vector("freestream_velocity", veloc);
        for (int i_dim = n_dim; i_dim < 3; ++i_dim) {
          _input.inter.variables->assign("freestream_velocity" + std::to_string(i_dim), 0.);
        }
      }
      double dyn_visc = _input.transport_model("viscosity").coefficient(std::sqrt(_vard("freestream_temperature")));
      _input.inter.variables->assign("freestream_dynamic_viscosity", dyn_visc);
      double therm_cond = _input.transport_model("conductivity").coefficient(std::sqrt(_vard("freestream_temperature")));
      _input.inter.variables->assign("freestream_thermal_conductivity", therm_cond);
      if (reynolds_specified) {
        HEXED_ASSERT(_vard("freestream_dynamic_viscosity") > 0,
                     "Specifying Reynolds number requires positive viscosity.", assert::User_error)
        _input.inter.variables->assign("freestream_density", _vard("reynolds")*_vard("freestream_dynamic_viscosity")
                                                       /(_vard("reference_length")*_vard("freestream_speed")));
        _input.inter.variables->assign("freestream_pressure", _vard("freestream_density")*constants::specific_gas_air
                                                        *_vard("freestream_temperature"));
      }
      _set_vector("freestream_direction", full_direction);
      double density = _vard("freestream_density");
      double ener = _vard("freestream_pressure")/(heat_rat - 1) + .5*density*veloc.squaredNorm();
      _input.inter.variables->assign("freestream_energy", ener);
      freestream(Eigen::seqN(0, n_dim)) = density*veloc;
      freestream(n_dim) = density;
      freestream(n_dim + 1) = ener;
      if (_input.transport_model("viscosity").is_viscous) {
        double rpl = density*_vard("freestream_speed")/dyn_visc;
        _input.inter.variables->assign("reynolds_per_length", rpl);
        double min_shock_width = _vard("min_wall_shock_width_reynolds")/rpl;
        _input.inter.variables->assign("wall_shock_width", std::max(_vard("wall_shock_width"), min_shock_width));
      } else {
        _input.inter.variables->assign("reynolds_per_length", huge);
        _input.inter.variables->assign("reynolds", huge);
      }
      double stke = 0.;
      double turb_diss = 0.;
      double turb_len = 0.;
      if (_vars("turbulence_model") == "k-omega") {
        turb_len = _vard("freestream_turbulence_length");
        if (turb_len < 0) turb_len = _vard("reference_length");
        if (_input.inter.variables->exists_recursive("freestream_specific_turbulent_kinetic_energy")) {
          stke = _vard("freestream_specific_turbulent_kinetic_energy");
        } else {
          stke = 1.5*math::pow(_vard("freestream_turbulence_intensity")*_vard("freestream_speed"), 2);
        }
        if (_input.inter.variables->exists_recursive("freestream_specific_turbulent_dissipation")) {
          turb_diss = _vard("freestream_specific_turbulent_dissipation");
        } else {
          turb_diss = 5.*_vard("freestream_speed")/turb_len;
        }
        freestream(n_dim + 2) = _vard("freestream_density")*stke;
        freestream(n_dim + 3) = _vard("freestream_density")*std::log(turb_diss);
      }
      _input.inter.variables->assign("freestream_specific_turbulent_kinetic_energy", stke);
      _input.inter.variables->assign("freestream_turbulence_length", turb_len);
      _input.inter.variables->assign("freestream_specific_turbulent_dissipation", turb_diss);
      _set_vector("freestream", freestream);
    }
    return "";
  });

  /*"
   * Creates a `hexed::Solver` object.
   * Mesh contains a single element and the flow is uninitialized.
  "*/
  _create_heisenberg<std::string>("create_solver", true, [this]() {
    _input.create_solver();
    double domain_size = _input.inter.variables->get<double>("domain_size");
    if (domain_size <= 0) {
      domain_size = _input.inter.variables->get<double>("domain_size_ratio")
                    *_input.inter.variables->get<double>("reference_length");
    }
    // evaluate dimensions
    int n_dim = _vari("n_dim");
    Mat<dyn> origin(n_dim);
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
      origin(i_dim) = _input.inter.variables->get<double>(str_cat("domain_center", i_dim)) - domain_size/2;
    }
    if (world_rank() == 0) {
      _solver().mesh().add_tree(_input.make_extremal_bcs(), domain_size, origin);
      _input.inter.variables->assign<int>("n_elements", 1);
    } else {
      _input.solver().mesh().set_supporting_bcs(_input.make_extremal_bcs());
    }
    return "";
  });

  /*"
   * First phase of meshing.
   * Creates the mesh, performs initial refinement, and incorporates the surface geometry,
   * but does not perform the final refinement sweeps or initialize wall distance
   * (which is performed by \ref mesh_final).
   * You can define 0 or more string variables named `geom0`, `geom1`, `geom2`, ...
   * containing paths to geometry definition files.
   * Paths can be absolute or relative to execution directory (not \ref working_dir).
   * Geometry variable numbers must start at 0 and be consecutive.
   * E.g., if you define `geom0 = leading.txt`, `geom1 = main.txt`, `geom3 = trailing.txt`, then `geom3` will be ignored.
   * If these geometries split the domain into disjoint regions,
   * then the region containing the \ref flood_fill_startN "flood fill start" shall be meshed.
   * Geometry file format is inferred from the file extension, which is case-insensitive.
   * The following extension/format combinations are supported:
   * - `.csv`: Comma Separated Value format (2D only).
   *   A comma-delimited table with at least 2 columns,
   *   which are interpreted as \f$ x_0 \f$ and \f$ x_1 \f$ coordinates of the nodes of a polygonal curve,
   *   in \ref units "standard units".
   *   Curve is treated as open---if you are trying to model a closed shape,
   *   simply make the first point (approximately) coincident with the last.
   * - `.igs`, `.iges`: [IGES](https://en.wikipedia.org/wiki/IGES) CAD
   *   [format](https://filemonger.com/specs/igs/devdept.com/version6.pdf) (2D or 3D).
   *   For 2D simulations, the model curves/edges will be extracted.
   *   All curves must (approximately) lie in the \f$ (x_0, x_1) \f$ plane,
   *   and any deviation from said plane will be a source of numerical error.
   *   For 3D simulations, the model surfaces will be used.
   *   Units are read from the file and converted.
   *   Files must be in ASCII format (there is also a binary format, although this is less common).
   *   Both GNU/Linux and Windows line endings are accepted.
   * \attention After `mesh_initial`, you must call \ref mesh_final to finish meshing before you can solve.
   * \note `mesh_initial` is benefits significantly from multithreading, but not from MPI.
  "*/
  _create_heisenberg<std::string>("mesh_initial", true, [this]() {
    if (world_rank() == 0) {
      printers::info("Meshing...\n");
      auto refine_isotropic = [&](std::string short_name, std::string long_name, bool bbox, bool newline) {
        std::vector<std::string> crit_names {"_refine_if", "_unrefine_if"};
        std::vector<std::function<bool(Element&)>> crits;
        for (std::string crit : crit_names) {
          crits.emplace_back([this, crit, short_name](Element& elem) {
            auto sub = _input.inter.make_sub();
            vis_variables::element(*sub.variables, elem);
            sub.exec("return = $" + short_name + crit);
            return sub.variables->get<int>("return");
          });
        }
        for (int i_ref = 0, changed = true; i_ref < _vari("max_" + short_name + "_refine_iters") && changed; ++i_ref) {
          printers::info("  ", long_name, " refinement sweep ", i_ref, "...", newline ? "\n" : " ");
          changed = _solver().mesh().update(crits[0], crits[1]);
          _solver().calc_jacobian();
          _solver().mesh().set_uncert();
          printers::info(newline ? "  " : "", "done. Mesh has ", _solver().mesh().n_elements(), " elements.\n");
          _input.inter.variables->assign("flow_time", double(i_ref));
          if (_vari("vis_initial_meshing")) {
            printers::info("    ");
            _input.visualize("_" + short_name + "_ref_sweep" + to_string(i_ref));
          }
        }
      };
      auto geom = _make_geom();
      _solver().mesh().set_geometry(geom);
      refine_isotropic("init", "Initial", false, false);
      if (geom.use_count()) {
        printers::info("  Fitting geometry...\n");
        _input.inter.variables->assign("has_geometry", 1);
        _solver().mesh().set_surface(_input.make_bc(_vars("surface_bc")),
                                     _get_vector("flood_fill_start", _vari("n_dim")));
        _solver().calc_jacobian();
        _solver().mesh().set_uncert();
        printers::info("  done. Mesh has ", _solver().mesh().n_elements(), " elements.\n  ");
        _input.inter.variables->assign("flow_time", 0.);
        if (_vari("vis_initial_meshing")) _input.visualize("_init_geometry_fit");
      }
      refine_isotropic("geom", "Geometry", true, true);
      _input.inter.variables->assign("flow_time", 0.);
    } else {
      _solver().mesh().set_geometry(_make_geom());
      _solver().mesh().set_surface(_input.make_bc(_vars("surface_bc")));
    }
    _cheap_barrier();
    {
      Stopwatch_tree::Starter(_input.stopwatch()["initial load balance"]);
      _solver().mesh().balance_load();
    }
    _solver().calc_jacobian();
    Int n_elem = _solver().mesh().n_elements();
    #if HEXED_USE_MPI
    {
      Int sendbuf = n_elem;
      MPI_Reduce(&sendbuf, &n_elem, 1, mpi_Int, MPI_SUM, 0, MPI_COMM_WORLD);
    }
    #endif
    _input.inter.variables->assign<int>("initial_meshing_done", true);
    return "";
  });

  /*"
   * Performs final refinement sweeps and computes wall distance if necessary.
   * This must be performed after \ref mesh_initial and before \ref update.
   * This benefits significantly from MPI but not from multithreading.
  "*/
  _create_heisenberg<std::string>("mesh_final", true, [this]() {
    world_barrier();
    HEXED_ASSERT(_vari("initial_meshing_done"), "Must complete `mesh_init` before `mesh_final`.")
    if (_vari("capture_shocks")) {
      _solver().init_wall_dist();
      _solver().update_wall_dist(_vari("wall_dist_iters_initial"));
    }
    world_barrier();
    Int n_elem = 0;
    for (int i_ref = 0 - (_vari("n_dim") == 3); i_ref < _vari("max_final_refine_iters"); ++i_ref) {
      // In 3D there will be one smoothing refinement sweep with no refinement criteria
      // before the final refinement sweeps
      // because the initial mesh may trigger the smoothing criteria
      std::vector<std::function<bool(Element&, int)>> crits;
      if (i_ref == -1) {
        if (world_rank() == 0) printers::info("  Smoothing refinement sweep... ");
        crits = {[](Element&, int){return false;}, [](Element&, int){return false;}};
      } else {
        if (world_rank() == 0) printers::info("  Final refinement sweep ", i_ref, "... ");
        crits = {_ref_crit("final_refine_if"), _ref_crit("final_unrefine_if")};
      }
      auto result = _solver().mesh().plan_adaptation(crits[0], crits[1], true, false);
      if (result.changed) _solver().mesh().execute_adaptation();
      _solver().calc_jacobian();
      if (_vari("capture_shocks")) _solver().update_wall_dist(_vari("wall_dist_iters_update"));
      if (world_rank() == 0) printers::info("done. Mesh has ", result.n_elements, " elements.\n");
      _input.inter.variables->assign("flow_time", double(i_ref));
      if (_vari("vis_initial_meshing")) {
        if (world_rank() == 0) printers::info("    ");
        std::string fname = i_ref == -1 ? "_smoothing_ref_sweep" : str_cat("_final_ref_sweep", i_ref);
        _input.visualize(fname);
      }
      n_elem = result.n_elements;
      if (i_ref >= 0 && result.changed == false) break;
    }
    _input.inter.variables->assign<int>("n_elements", n_elem);
    if (world_rank() == 0) {
      printers::info.print(true, false,
                           str_cat("Meshing complete with ", _vari("n_elements"), " elements.\n"));
    }
    _input.synch_variables();
    _solver().update_preti_iters();
    _solver().print_preti_iters();
    _input.inter.variables->assign<int>("final_meshing_done", true);
    return "";
  });

  /*"
   * Performs a solution-based mesh adaptation sweep.
  "*/
  _create_heisenberg<std::string>("adapt", true, [this]() {
    int iter = _vari("iteration");
    if (iter < _vari("adapt_start_iter") || iter > _vari("adapt_stop_iter")
        || iter < _vari("last_fix_nonphysical_iter") + _vari("adapt_freq")) return "";
    bool allow_ref = _vari("allow_refinement");
    if (world_rank() == 0) {
      printers::info("Performing uncertainty-based mesh adaptation (");
      if (allow_ref) {
        printers::info.print(true, false, "refinement allowed");
        _input.inter.variables->assign("next_refine_residual", _vard("normalized_residual")*_vard("adapt_residual_factor"));
        _input.inter.variables->assign("last_refine_iter", iter);
      } else {
        printers::info("only coarsening allowed");
      }
      printers::info(")...");
    }
    _solver().compute_spectral_uncertainty();
    double tol_factor = 1;
    Mesh::Adaptation_result result;
    if (allow_ref) {
      while (true) {
        _input.inter.variables->assign("hexed_tol_factor", tol_factor);
        result = _solver().mesh().plan_adaptation(_ref_crit("adapt_refine_if"), _ref_crit("adapt_unrefine_if"),
                                                  true, false);
        if (tol_factor*_vard("general_tolerance")*std::min(_vard("spectral_tol"), _vard("flux_tol")) > 1e3) {
          printers::warn.print(true, false,
                               "\n  Only coarsening because excessive refinement could not be avoided "
                               "without excessive tolerance.");
          result = _solver().mesh().plan_adaptation([](Element&, int){return false;},
                                                    _ref_crit("adapt_unrefine_if"), true, false);
          break;
        }
        if (result.n_elements < _vard("max_n_elements")) {
          break;
        } else {
          tol_factor *= 1.2;
          printers::warn.print(true, false,
                               "\n  Temporarily increasing refinement tolerance to "
                               + to_string(tol_factor*_vard("general_tolerance"))
                               + " to satisfy refinement constraints.");
        }
      }
    } else {
      result = _solver().mesh().plan_adaptation([](Element&, int){return false;}, _ref_crit("adapt_unrefine_if"),
                                                true, false);
    }
    _input.inter.variables->assign("hexed_tol_factor", tol_factor);
    if (result.changed) {
      _solver().mesh().execute_adaptation();
    }
    _solver().calc_jacobian();
    if (allow_ref) {
      _input.inter.variables->assign<int>("n_refined", result.n_refine);
      if (_vari("capture_shocks")) _solver().update_wall_dist(_vari("wall_dist_iters_update"));
    }
    _solver().compute_residual(false);
    _input.inter.variables->assign<int>("n_elements", result.n_elements);
    if (world_rank() == 0) printers::info(" done. Mesh now has ", result.n_elements, " elements.\n");
    _solver().update_preti_iters();
    _solver().print_preti_iters();
    _input.synch_variables();
    return "";
  });

  _create_heisenberg<std::string>("adapt_shock", true, [this]() {
    if (world_rank() == 0) printers::info("Performing quick-response adaptation (artificial viscosity-based)...");
    double shock_refinement_floor = _vard("shock_refinement_floor");
    double wall_shock_width = _vard("wall_shock_width");
    double shock_width_growth = _vard("shock_width_growth");
    double spectral_tol = _vard("spectral_tol")*_vard("hexed_tol_factor")*_vard("general_tolerance");
    const Basis& basis = _solver().get_basis();
    _solver().compute_spectral_uncertainty();
    auto refine_if = [shock_refinement_floor, wall_shock_width, shock_width_growth, spectral_tol, &basis, this]
                     (Element& elem, int i_dim) {
      bool result = elem.has_shock;
      result = result && elem.mean_shape(basis)[i_dim]
                         > shock_refinement_floor*(wall_shock_width + shock_width_growth*elem.wall_distance());
      return result;
    };
    auto result = _solver().mesh().plan_adaptation(refine_if, [](Element& elem, int){return !elem.has_shock;},
                                                   false, false);
    if (result.changed) {
      _solver().mesh().execute_adaptation();
      _solver().calc_jacobian();
    }
    _solver().compute_residual(false);
    _solver().update_preti_iters();
    _solver().print_preti_iters();
    _input.inter.variables->assign<int>("n_elements", result.n_elements);
    if (world_rank() == 0) printers::info("done. ", result.n_elements, " elements\n");
    return "";
  });

  _create_heisenberg<std::string>("adapt_read", true, [this]() {
    if (world_rank() == 0) printers::info("Adapting mesh to latest refinement smoothing criteria...");
    auto criterion = [](Element&, int){return false;};
    auto result = _solver().mesh().plan_adaptation(criterion, criterion, false, true);
    if (result.changed) {
      _solver().mesh().execute_adaptation();
      _solver().calc_jacobian();
      _solver().compute_residual(false);
      _solver().update_preti_iters();
      _solver().print_preti_iters();
      _input.inter.variables->assign<int>("n_elements", result.n_elements);
    }
    if (world_rank() == 0) {
      printers::info("done. ", result.n_elements, " elements (", result.n_refine - result.n_coarsen, " added)\n");
    }
    return "";
  });

  /*" Initializes the state to \ref init_cond "*/
  _create_heisenberg<std::string>("init_state", true, [this]() {
    printers::log("start init_state\n");
    _solver().initialize(_vars("init_cond"));
    // implicit setup
    bool implicit = !_vari("steady") && _vari("implicit");
    if (implicit) {
      HEXED_ASSERT(_input.inter.variables->lookup<double>("time_step"),
                   "Unsteady implicit time marching requires you to set `time_step` to a floating-point value.",
                   assert::User_error)
      HEXED_ASSERT(_vard("time_step") >= 0, "`time_step` must be nonnegative.", assert::User_error)
      _input.inter.variables->assign("flow_time", _vard("flow_time") + _vard("time_step"));
      _input.inter.variables->assign("hexed_next_flow_time", _vard("flow_time") + _vard("time_step"));
    }
    printers::log("end init_state\n");
    return "";
  });

  _create_heisenberg<std::string>("init_monitors", false, [this]() {
    auto sub = _input.inter.make_sub();
    sub.subspace();
    sub.exec(_vars("monitor_vars"));
    _monitor_vars = sub.variables->names();
    for (std::string name : _monitor_vars) {
      _monitors.emplace_back(_vard("monitor_window"));
      for (std::string suffix : {"_smoothed", "_noise", "_trend", "_curvature", "_noise_trend", "_noise_curvature"}) {
        _input.inter.variables->assign_default(name + suffix, 0.);
      }
    }
    return "";
  });

  /*"
   * Reads the mesh from a Hexed mesh file (which you can create using \ref write_mesh).
   * This can be used in place of \ref mesh_initial and \ref mesh_final,
   * but you will still have to call \ref init_state or \ref read_state to initialize the flow state.
   * The file name of the mesh file given by \ref input_data with `.mesh.h5` appended.
  "*/
  _create_heisenberg<std::string>("read_mesh", true, [this]() {
    auto geom = _make_geom();
    if (world_rank() == 0) printers::info("Reading mesh...");
    _solver().read_mesh(_vars("input_data"), _input.make_extremal_bcs(), geom,
                        geom.use_count() ? _input.make_bc(_vars("surface_bc")) : nullptr);
    _solver().update_preti_iters();
    _solver().print_preti_iters();
    if (world_rank() == 0) printers::info(" done\n");
    return "";
  });

  /*"
   * Reads the flow state from a file created with the \ref write_state command.
   * The file name is given by \ref input_data with `P.state.h5` appended, where `P` is the MPI rank.
   * The state file __must__ have been created for the exact same mesh,
   * meaning that if the state file was not created during the same simulation you're currently running,
   * you need to first use \ref read_mesh to get the mesh.
   * Two meshes that look the same might not actually be the same for a variety of reasons.
   * For example, if elements were refined in a different order, then you cannot use the same state files,
   * even if the mesh is geometrically identical.
   * So, just play it safe and read the mesh first.
   * This command can be used instead of \ref init_state.
   * \ref read_mesh, `read_state`, and \ref read "reading" the status file together
   * (after \ref create_solver) can be used
   * to restart a previous simulation from where it left off, although \ref read_restart does this for you.
  "*/
  _create_heisenberg<std::string>("read_state", true, [this]() {
    if (world_rank() == 0) printers::info("Reading state...");
    _solver().read_state(_vars("input_data"));
    if (world_rank() == 0) printers::info(" done\n");
    return "";
  });

  /*"
   * Writes the mesh to a file in the Hexed mesh format,
   * which can then be used again in a future simulation using \ref read_mesh, or, in theory,
   * imported into another program.
   * The file name will be `iterNNNNNNNNNN.P.mesh.h5` in the working directory,
   * where the `N`s are replaced with the current iteration number and `P` is the MPI rank (0 if not using MPI).
   * Also creates a symlink `latest.P.mesh.h5` pointing to this file for convenience.
  "*/
  _create_heisenberg<std::string>("write_mesh", true, [this]() {
    if (world_rank() == 0) printers::info("Writing mesh...");
    std::string file_name = _vars("working_dir") + _input.iteration_suffix();
    _solver().mesh().write(file_name);
    for (std::string suffix : {".mesh", ".tree"}) {
      std::string source_name = str_cat(_vars("working_dir"), _input.iteration_suffix(), ".rank", world_rank(),
                                        suffix, ".h5");
      std::string link_name = str_cat(_vars("working_dir"), "latest.rank", world_rank(), suffix, ".h5");
      if (_solver().mesh().n_elements() > 0) {
        force_symlink(source_name, link_name);
      } else {
        std::filesystem::remove(link_name);
      }
    }
    if (world_rank() == 0) printers::info("done\n");
    return "";
  });

  /*"
   * Redistributes the element load equally across the first \ref n_target_procs MPI ranks.
   * Note that \ref mesh_initial, \ref mesh_final,  and \ref adapt automatically rebalance the load accross all ranks,
   * so usually you do not need to call this yourself.
   * The use case that motivated `balance_load` is to downsize to a smaller number of ranks before calling \ref write
   * so that you can then restart the simulation with fewer compute nodes.
   * Note that the value of `n_target_procs` will persist accross multiple calls to `balance_load` or restarts,
   * but it will only affect the behavior in explicit evaluations of `balance_load`,
   * not the automatic rebalancing that happens after adaptation sweeps.
   * Must not be called before \ref mesh_initial or \ref read_mesh.
   * Note that if your goal is to run iterations with some ranks idle,
   * you will have to explicitly call `balance_load` after every adaptation sweep.
  "*/
  _create_heisenberg<std::string>("balance_load", true, [this]() {
    #if HEXED_USE_MPI
    int n_target = _vari("n_target_procs");
    MPI_Bcast(&n_target, 1, MPI_INT, 0, MPI_COMM_WORLD);
    _solver().mesh().balance_load(n_target);
    _solver().calc_jacobian();
    #endif
    return "";
  });

  /*"
   * Writes the flow state to a file which can then be used in a future simulation using \ref read_state.
   * The file name will be `iterNNNNNNNNNN.P.state.h5` in the working directory,
   * where the `N`s are replaced with the current iteration number and `P` is the MPI rank.
   * Also creates a symlink `latest.P.state.h5` pointing to this file for convenience.
  "*/
  _create_heisenberg<std::string>("write_state", true, [this]() {
    if (world_rank() == 0) printers::info("Writing state...");
    std::string file_name = _vars("working_dir") + _input.iteration_suffix();
    _solver().write_state(file_name);
    std::string source_name = str_cat(_vars("working_dir"), _input.iteration_suffix(), ".rank", world_rank(),
                                      ".state.h5");
    std::string link_name = str_cat(_vars("working_dir"), "latest.rank", world_rank(), ".state.h5");
    if (_solver().mesh().n_elements() > 0) {
      force_symlink(source_name, link_name);
    } else {
      std::filesystem::remove(link_name);
    }
    if (world_rank() == 0) printers::info(" done\n");
    return "";
  });

  /*"
   * Writes the \ref hil "HIL variables" to a file which can then be used in a future simulation
   * by \ref read "reading" the status file.
   * The file name will be `iterNNNNNNNNNN.status.h5` in the working directory,
   * where the `N`s are replaced with the current iteration number.
   * Also creates a symlink `latest.state.h5` pointing to this file for convenience.
  "*/
  _create_heisenberg<std::string>("write_status", false, [this]() {
    printers::info("Writing status...");
    std::ofstream status_file(_vars("working_dir") + _input.iteration_suffix() + ".status.hil");
    std::vector<std::string> no_write {"working_dir", "input_data"};
    for (std::string name : _input.inter.variables->names()) {
      if (name.substr(0, 6) != "hexed_" &&
          std::none_of(no_write.begin(), no_write.end(), [name](std::string nw){return name == nw;})) {
        status_file << _assignment(name) + "\n";
      }
    }
    status_file.close();
    force_symlink(_vars("working_dir") + _input.iteration_suffix() + ".status.hil",
                  _vars("working_dir") + "latest.status.hil");
    printers::info(" done\n");
    return "";
  });

  /*"
   * Writes performance data to `performance_report.txt`.
   * Previous performance data files will be overwritten.
  "*/
  _create_heisenberg<std::string>("write_performance", true, [this]() {
    _input.write_performance();
    return "";
  });

  /*" Writes visualization files. "*/
  _create_heisenberg<std::string>("visualize", true, [this]() {
    _input.visualize("_" + _input.iteration_suffix());
    return "";
  });

  _create_heisenberg<std::string>("header", false, [this]() {
    std::string header = "";
    auto sub = _input.inter.make_sub();
    sub.subspace();
    std::string print_expr = _vars("print_vars");
    sub.exec(print_expr);
    _print_vars = sub.variables->names();
    std::sort(_print_vars.begin(), _print_vars.end(), [print_expr](std::string s0, std::string s1) {
      return print_expr.find(s0) < print_expr.find(s1);
    });
    for (std::string name : _print_vars) {
      int width = std::max<int>(15, name.size());
      header += format_str(1000, "%*s, ", width, name.c_str());
    }
    header.erase(header.end() - 2, header.end());
    return header;
  });

  /*"
   * Evaluates the residuals and assigns them to float variables
   * \ref l2_residual_momentum, \ref l2_residual_density, \ref l2_residual_energy.
   * Also updates the spectral uncertainty in each element.
  "*/
  _create_heisenberg<std::string>("compute_residuals", true, [this]() {
    _solver().compute_residual(false);
    if (!_vari("steady") && _vari("implicit")) _solver().compute_residual(true);
    if (_vari("iteration") > 0) _solver().compute_spectral_uncertainty();
    return "";
  });

  _create_heisenberg<std::string>("report", false, [this]() {
    std::string report = "";
    auto sub = _input.inter.make_sub();
    sub.exec(_vars("print_vars"));
    for (std::string name : _print_vars) {
      int width = std::max<int>(15, name.size());
      std::optional<int> vali;
      std::optional<double> vald;
      std::optional<std::string> vals;
      if ((vali = sub.variables->lookup<int>(name))) {
        report += format_str(1000, "%*i, ", width, vali.value());
      } else if ((vald = sub.variables->lookup<double>(name))) {
        report += format_str(1000, "%*.8e, ", width, vald.value());
      } else if ((vals = sub.variables->lookup<std::string>(name))) {
        report += format_str(1000, "%*s, ", width, vals.value());
      }
    }
    report.erase(report.end() - 2, report.end());
    return report;
  });

  _create_heisenberg<int>("monitors_converged", false, [this]() {
    bool converged = _monitor_vars.size();
    double trend_tol = _vard("trend_tol")*_vard("general_tolerance");
    double curvature_tol = _vard("curvature_tol")*_vard("general_tolerance");
    double noise_tol = _vard("noise_tol")*_vard("general_tolerance");
    for (unsigned i_monitor = 0; i_monitor < _monitor_vars.size() && converged; ++i_monitor) {
      converged = converged && _monitors[i_monitor].converged({.rel=trend_tol}, {.rel=curvature_tol},
                                                              {.rel=noise_tol});
    }
    return converged;
  });

  /*"
   * Executes \ref print_freq solver iterations and returns an empty string.
   * Each "solver iteration" consists of:
   * -# Calling `hexed::Solver::set_art_visc_constant`, if applicable.
   * -# Calling `hexed::Solver::update_art_visc_smoothness`, if applicable.
   *    This will itself update the artificial viscosity advection equations \ref av_advect_iters times
   *    and the diffusion equations \ref av_diff_iters times.
   * -# Calling `hexed::Solver::update`.
   *    This will itself update the flow equations \ref flow_iters times
   *    (where \ref flow_iters defaults to 1 for simulations without shock-capturing).
  "*/
  _create_heisenberg<std::string>("update", true, [this]() {
    _input.inter.variables->assign("total_smear_iters", 0);
    _input.update();
    bool needs_monitors = _input.inter.variables->get<int>("steady") || !_input.inter.variables->get<int>("implicit");
    if (world_rank() == 0 && needs_monitors) _update_monitors();
    return "";
  });

  /*"
   * Synchronizes the \ref hil "HIL" variables on all MPI processes.
  "*/
  _create_heisenberg<std::string>("synch_variables", true, [this]() {
    _input.synch_variables();
    return "";
  });

  _create_heisenberg<std::string>("next_time_stage", false, [this]() {
    int stage = _solver().next_time_stage();
    _input.inter.variables->assign("pseudotime_iteration", 0);
    _input.inter.variables->assign("time_stage", stage);
    if (!stage) {
      _input.inter.variables->assign("iteration", _vari("iteration") + 1);
      _input.inter.variables->assign("flow_time", _vard("hexed_next_flow_time"));
      _input.inter.variables->assign("hexed_next_flow_time", _vard("hexed_next_flow_time") + _vard("time_step"));
      _update_monitors();
    }
    return "";
  });

  _create_heisenberg<std::string>("update_roughness", false, [this]() {
    _solver().update_bound_conds();
    return "";
  });

  _create_heisenberg<std::string>("bounds_surface", false, [this]() {
    _solver().bounds_surface(_vars("bounds_surface_vars"), 2*_vari("n_dim"), _vari("vis_n_sample"));
    return "";
  });

  /*"
   * Computes integrals of the variables in \ref integrand_field over the domain
   * by the native quadrature rule of the numerical scheme.
   * The integrals of the variables are assigned to float variables named
   * `integral_field_VAR` where `VAR` is the name of the variable.
  "*/
  _create_heisenberg<std::string>("integrate_field", true, [this]() {
    _input.synch_variables();
    _solver().integrate_field(_vars("integrand_field"));
    return "";
  });

  /*"
   * Computes integrals of the variables in \ref integrand_surface over the geometry surface
   * by the native quadrature rule of the numerical scheme.
   * The integrals of the variables are assigned to float variables
   * named `integral_surface_var` where `var` is the name of the variable.
  "*/
  _create_heisenberg<std::string>("integrate_surface", true, [this]() {
    _input.synch_variables();
    _solver().integrate_surface(_vars("integrand_surface"), 2*_vari("n_dim"));
    return "";
  });
}
