#include <filesystem>
#include <hexed/config.hpp>
#if HEXED_USE_MPI
#include <mpi.h>
#endif
#include <hexed/Case.hpp>
#include <hexed/Printer.hpp>
#include <hexed/standard_atmosphere.hpp>
#include <hexed/vis_variables.hpp>
#include <hexed/Csv.hpp>

const double heat_rat = 1.4;

void force_symlink(const std::filesystem::path& target, const std::filesystem::path& link) {
  if (std::filesystem::exists(link)) std::filesystem::remove(link);
  std::filesystem::create_symlink(target, link);
}

void hexed::Case::_create_heisenbergs() {
  _create_heisenberg<std::string>("setup_output", true, [this]() {
    _input.synch_variables();
    std::string fname = _vars("working_dir") + "output" + (HEXED_USE_MPI ? str_cat(world_rank()) : "") + ".txt";
    _output_file = std::make_unique<std::ofstream>(fname);
    for (auto* printer : {&printers::info, &printers::warn, &printers::error}) {
      printer->printers.emplace_back(std::make_shared<Stream_printer>(*_output_file));
    }
    if (world_rank()) return "";
    char utc [100];
    std::strftime(utc, 100, "%Y-%m-%d %H:%M:%S", std::gmtime(&_start_time));
    printers::info(format_str(1000, "Commencing simulation with Hexed version %i.%i.%i (commit %s) at %s UTC (%i Unix Time).\n",
                              config::version_major, config::version_minor, config::version_patch, config::commit.c_str(), utc, _start_time));
    // setup storage parameters
    int n_dim = _input.inter.variables->get<int, assert::User_error>("n_dim", "User must define `n_dim`.");
    HEXED_ASSERT((n_dim > 0) && (n_dim <= 3), "`n_dim` must be an integer in [1, 3]", assert::User_error);
    HEXED_ASSERT(_input.inter.variables->exists_recursive("row_size"), "no row size ??");
    int row_size = _input.inter.variables->get<int, assert::User_error>(
      "row_size",
      "`row_size` is not defined as an integer (did you define it as a different type?)"
    );
    HEXED_ASSERT(row_size >= 2 && row_size <= config::max_row_size,
                 str_cat("`row_size` must be between 2 and ", config::max_row_size), assert::User_error)
    _input.inter.variables->assign("n_var", n_dim + 2 + 2*(_vars("turbulence_model") == "k-omega"));
    _input.inter.variables->get<double, assert::User_error>("reference_length", "Must specify `reference_length`.");
    if (n_dim == 3) {
      _input.inter.variables->get<double, assert::User_error>("reference_area", "Must specify `reference_area`.");
    } else {
      HEXED_ASSERT(!_input.inter.variables->exists_recursive("reference_area"), "Cannot specify `reference_area` in 2D",
                   assert::User_error)
    }
    return "";
  });

  _create_heisenberg<std::string>("compute_freestream", false, [this]() {
    int n_dim = _vari("n_dim");
    int n_var = _vari("n_var");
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
        double speed = _vard("freestream_speed");
        stke = 1.5*math::pow(_vard("freestream_turbulence_intensity")*speed, 2);
        freestream(n_dim + 2) = _vard("freestream_density")*stke;
        turb_len = _vard("freestream_turbulence_length");
        if (turb_len < 0) turb_len = _vard("reference_length");
        turb_diss = 5.*speed/turb_len;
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
    int n_dim = _input.inter.variables->get<int>("n_dim");
    double domain_size = _input.inter.variables->get<double>("domain_size");
    if (domain_size <= 0) {
      domain_size = _input.inter.variables->get<double>("domain_size_ratio")
                    *_input.inter.variables->get<double>("reference_length");
    }
    // evaluate dimensions
    Mat<dyn> origin(n_dim);
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
      origin(i_dim) = _input.inter.variables->get<double>(str_cat("domain_center", i_dim)) - domain_size/2;
    }
    if (world_rank() == 0) {
      _solver().mesh().add_tree(_input.make_extremal_bcs(), domain_size, origin);
    } else {
      auto bcs = _input.make_extremal_bcs();
      bcs.push_back(_input.make_bc(_input.inter.variables->get<std::string>("surface_bc")));
      _input.solver().mesh().set_supporting_bcs(bcs);
    }
    return "";
  });

  /*"
   * Creates the mesh, performs initial refinement, and incorporates the surface geometry.
   * You can define 0 or more string variables named `geom0`, `geom1`, `geom2`, ... containing paths to geometry definition files.
   * Paths can be absolute or relative to execution directory (not \ref working_dir).
   * Geometry variable numbers must start at 0 and be consecutive.
   * E.g., if you define `geom0 = leading.txt`, `geom1 = main.txt`, `geom3 = trailing.txt`, then `geom3` will be ignored.
   * If these geometries split the domain into disjoint regions,
   * then the region containing the \ref flood_fill_startN "flood fill start" shall be meshed.
   * Geometry file format is inferred from the file extension, which is case-insensitive.
   * The following extension/format combinations are supported:
   * - `.csv`: Comma Separated Value format (2D only).
   *   A comma-delimited table with at least 2 columns, which are interpreted as \f$ x_0 \f$ and \f$ x_1 \f$ coordinates of the nodes of a polygonal curve,
   *   in \ref units "standard units".
   *   Curve is treated as open---if you are trying to model a closed shape, simply make the first point (approximately) equal to the last.
   * - `.igs`, `.iges`: [IGES](https://en.wikipedia.org/wiki/IGES) CAD
   *   [format](https://filemonger.com/specs/igs/devdept.com/version6.pdf) (2D or 3D).
   *   For 2D simulations, the model curves/edges will be extracted. All curves must (approximately) lie in the \f$ (x_0, x_1) \f$ plane,
   *   and any deviation from said plane will be a source of numerical error.
   *   For 3D simulations, the model surfaces will be used.
   *   Units are read from the file and converted.
   *   Files must be in ASCII format (there is also a binary format, although this is less common).
   *   Both GNU/Linux and Windows line endings are accepted.
  "*/
  _create_heisenberg<std::string>("mesh", false, [this]() {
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
        printers::info("  " + long_name + " refinement sweep " + to_string(i_ref) + "..." + (newline ? "\n" : " "));
        changed = _solver().mesh().update(crits[0], crits[1]);
        _solver().calc_jacobian();
        printers::info((newline ? "  " : "") + std::string("done. Mesh has ")
                       + to_string(_solver().mesh().n_elements()) + " elements." + (newline ? "\n  " : " "));
        _input.inter.variables->assign("flow_time", double(i_ref));
        _input.visualize("_" + short_name + "_ref_sweep" + to_string(i_ref));
      }
    };
    refine_isotropic("init", "Initial", false, false);
    auto geom = _make_geom();
    if (geom.use_count()) {
      printers::info("  Fitting geometry...\n");
      _input.inter.variables->assign("has_geometry", 1);
      _solver().mesh().set_surface(geom, _input.make_bc(_vars("surface_bc")),
                                   _get_vector("flood_fill_start", _vari("n_dim")));
      _solver().calc_jacobian();
      printers::info("  done. Mesh has " + to_string(_solver().mesh().n_elements()) + " elements.\n  ");
      _input.inter.variables->assign("flow_time", 0.);
      _input.visualize("_init_geometry_fit");
    }
    refine_isotropic("geom", "Geometry", true, true);
    _input.inter.variables->assign("flow_time", 0.);
    if (_vari("capture_shocks")) {
      _solver().init_wall_dist();
      _solver().update_wall_dist(_vari("wall_dist_iters_initial"));
    }
    for (int i_ref = 0; i_ref < _vari("max_final_refine_iters"); ++i_ref) {
      printers::info("  Final refinement sweep " + to_string(i_ref) + "... ");
      std::vector<std::string> crit_names {"_refine_if", "_unrefine_if"};
      std::vector<std::function<bool(Element&, int)>> crits;
      auto result = _solver().mesh().plan_adaptation(_ref_crit("final_refine_if"),
                                                     _ref_crit("final_unrefine_if"), true);
      if (result.changed) _solver().mesh().execute_adaptation();
      _solver().calc_jacobian();
      if (_vari("capture_shocks")) _solver().update_wall_dist(_vari("wall_dist_iters_update"));
      printers::info("done. Mesh has " + to_string(_solver().mesh().n_elements()) + " elements. ("
                     + to_string(result.n_refine) + " new " + to_string(result.n_coarsen) + " lost)");
      _input.inter.variables->assign("flow_time", double(i_ref));
      _input.visualize("_final_ref_sweep" + to_string(i_ref));
      if (!result.changed) break;
    }
    _input.inter.variables->assign("hexed_mesh_init", 1);
    printers::info("Meshing complete with " + to_string(_solver().mesh().n_elements()) + " elements.\n", true);
    _solver().update_preti_iters();
    _solver().print_preti_iters();
    return "";
  });

  _create_heisenberg<int>("refine", false, [this]() {
    std::vector<std::string> crit_code;
    crit_code.push_back("return = " + _vars("refine_if"));
    crit_code.push_back("return = " + _vars("unrefine_if"));
    std::vector<std::function<bool(Element&)>> crits;
    for (std::string code : crit_code) {
      crits.emplace_back([this, code](Element& elem) {
        auto sub = _input.inter.make_sub();
        vis_variables::element(*sub.variables, elem);
        sub.exec(code);
        return sub.variables->get<int>("return");
      });
    }
    bool changed = _solver().mesh().update(crits[0], crits[1]);
    _solver().calc_jacobian();
    _input.visualize("_ref_sweep" + to_string(_vari("i_refinement") + 1));
    return changed;
  });

  _create_heisenberg<std::string>("adapt", false, [this]() {
    int iter = _vari("iteration");
    if (iter < _vari("adapt_start_iter") || iter > _vari("adapt_stop_iter")) return "";
    bool allow_ref = _vari("allow_refinement");
    printers::info("Performing uncertainty-based mesh adaptation (");
    if (allow_ref) {
      printers::info("refinement allowed", true);
      _input.inter.variables->assign("next_refine_residual", _vard("normalized_residual")*_vard("adapt_residual_factor"));
      _input.inter.variables->assign("last_refine_iter", iter);
    } else {
      printers::info("only coarsening allowed");
    }
    printers::info(")...");
    _solver().compute_spectral_uncertainty();
    double tol_factor = 1;
    Mesh::Adaptation_result result;
    if (allow_ref) {
      while (true) {
        _input.inter.variables->assign("hexed_tol_factor", tol_factor);
        result = _solver().mesh().plan_adaptation(_ref_crit("adapt_refine_if"), _ref_crit("adapt_unrefine_if"), true);
        if (tol_factor*_vard("general_tolerance")*std::min(_vard("spectral_tol"), _vard("flux_tol")) > 1e3) {
          printers::warn("\n  Only coarsening because excessive refinement could not be avoided "
                         "without excessive tolerance.", true);
          result = _solver().mesh().plan_adaptation([](Element&, int){return false;},
                                                    _ref_crit("adapt_unrefine_if"), true);
          break;
        }
        if (_solver().mesh().n_elements() + result.n_refine - result.n_coarsen < _vard("max_n_elements")) {
          break;
        } else {
          tol_factor *= 1.2;
          printers::warn("\n  Temporarily increasing refinement tolerance to "
                         + to_string(tol_factor*_vard("general_tolerance"))
                         + " to satisfy refinement constraints.", true);
        }
      }
    } else {
      result = _solver().mesh().plan_adaptation([](Element&, int){return false;}, _ref_crit("adapt_unrefine_if"), true);
    }
    _input.inter.variables->assign("hexed_tol_factor", tol_factor);
    if (result.changed) {
      _solver().mesh().execute_adaptation();
    }
    _solver().calc_jacobian();
    if (_vari("capture_shocks")) _solver().update_wall_dist(_vari("wall_dist_iters_update"));
    _input.inter.variables->assign<int>("adapt_changed", result.changed);
    _solver().compute_residual(false);
    printers::info(" done. Mesh now has " + to_string(_solver().mesh().n_elements()) + " elements.\n");
    _solver().update_preti_iters();
    _solver().print_preti_iters();
    return "";
  });

  _create_heisenberg<std::string>("adapt_shock", false, [this]() {
    printers::info("Performing quick-response adaptation (artificial viscosity-based)...\n");
    for (Int sweep = 0; sweep < _vari("shock_refine_iters"); ++sweep) {
      printers::info("  coarsening sweep " + to_string(sweep) + ":");
      auto result = _solver().mesh().plan_adaptation([](Element&, int){return false;},
                                                     _ref_crit("shock_unrefine_if"), false);
      if (result.changed) _solver().mesh().execute_adaptation();
      printers::info(" " + to_string(_solver().mesh().n_elements()) + " elements\n");
      if (!result.changed) break;
    }
    for (Int sweep = 0; sweep < _vari("shock_refine_iters"); ++sweep) {
      printers::info("  refinement sweep " + to_string(sweep) + ":");
      auto result = _solver().mesh().plan_adaptation(_ref_crit("shock_refine_if"),
                                                     [](Element&, int){return false;}, false);
      if (result.n_elements > _vard("max_n_elements")) {
        printers::error(" aborting refinement to avoid exceeding maximum number of elements!", true);
        break;
      }
      if (result.changed) _solver().mesh().execute_adaptation();
      printers::info(" " + to_string(_solver().mesh().n_elements()) + " elements\n");
      if (!result.changed) break;
    }
    _solver().calc_jacobian();
    _solver().update_preti_iters();
    _solver().print_preti_iters();
    _solver().compute_residual(false);
    printers::info("done\n");
    return "";
  });

  /*" Initializes the state to \ref init_cond "*/
  _create_heisenberg<std::string>("init_state", false, [this]() {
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
    return "";
  });

  /*" Balances the load accross MPI ranks. "*/
  _create_heisenberg<std::string>("balance_load", true, [this]() {
    _solver().mesh().balance_load();
    _solver().calc_jacobian();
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
   * This can be used in place of \ref mesh, but you will still have to call \ref init_state or \ref read_state to initialize the flow state.
   * The file name of the mesh file given by \ref input_data with `.mesh.h5` appended.
  "*/
  _create_heisenberg<std::string>("read_mesh", false, [this]() {
    printers::info("Reading mesh...\n");
    auto geom = _make_geom();
    _solver().read_mesh(_vars("input_data"), _input.make_extremal_bcs(), geom,
                        geom.use_count() ? _input.make_bc(_vars("surface_bc")) : nullptr);
    _solver().update_preti_iters();
    _solver().print_preti_iters();
    printers::info("done\n");
    return "";
  });

  /*"
   * Reads the flow state from a file created with the \ref write_state command.
   * The file name is given by \ref input_data with `.state.h5` appended.
   * The state file __must__ have been created for the exact same mesh,
   * meaning that if the state file was not created during the same simulation you're currently running,
   * you need to first use \ref read_mesh to get the mesh.
   * Two meshes that look the same might not actually be the same for a variety of reasons.
   * For example, if elements were refined in a different order, then you cannot use the same state files,
   * even if the mesh is geometrically identical.
   * So, just play it safe and read the mesh first.
   * This command can be used instead of \ref init_state.
   * `read_mesh` and `read_state` together can be used to restart a previous simulation from where it left off.
  "*/
  _create_heisenberg<std::string>("read_state", false, [this]() {
    Task_message(printers::info, "Reading state...\n");
    _solver().read_state(_vars("input_data"));
    printers::info("done\n");
    return "";
  });

  /*" Reads HIL variables from a file created with the \ref write_status command. "*/
  _create_heisenberg<std::string>("read_status", false, [this]() {
    printers::info("Reading status...\n");
    auto sub = _input.inter.make_sub();
    sub.exec("$read {" + _vars("input_data") + ".status.hil}");
    printers::info("done\n");
    return "";
  });

  /*"
   * Writes the mesh to a file in the Hexed mesh format,
   * which can then be used again in a future simulation using \ref read_mesh, or, in theory, imported into another program.
   * The file name will be `iterXXXXXXXXXX.mesh.h5` in the working directory, where the `X`s are replaced with the current iteration number.
   * Also creates a symlink `latest.mesh.h5` pointing to this file for convenience.
  "*/
  _create_heisenberg<std::string>("write_mesh", false, [this]() {
    Task_message(printers::info, "writing mesh");
    std::string file_name = _vars("working_dir") + _input.iteration_suffix();
    _solver().mesh().write(file_name);
    for (std::string suffix : {"mesh", "tree"}) {
      force_symlink(_input.iteration_suffix() + "." + suffix + ".h5", _vars("working_dir")
                    + "latest." + suffix + ".h5");
    }
    return "";
  });

  /*"
   * Writes the flow state to a file which can then be used in a future simulation using \ref read_state.
   * The file name will be `iterXXXXXXXXXX.state.h5` in the working directory, where the `X`s are replaced with the current iteration number.
   * Also creates a symlink `latest.state.h5` pointing to this file for convenience.
  "*/
  _create_heisenberg<std::string>("write_state", false, [this]() {
    Task_message(printers::info, "writing state");
    std::string file_name = _vars("working_dir") + _input.iteration_suffix();
    _solver().write_state(file_name);
    force_symlink(_input.iteration_suffix() + ".state.h5", _vars("working_dir") + "latest.state.h5");
    return "";
  });

  /*"
   * Writes the flow state to a file which can then be used in a future simulation using \ref read_state.
   * The file name will be `iterXXXXXXXXXX.state.h5` in the working directory, where the `X`s are replaced with the current iteration number.
   * Also creates a symlink `latest.state.h5` pointing to this file for convenience.
  "*/
  _create_heisenberg<std::string>("write_status", false, [this]() {
    Task_message(printers::info, "writing status");
    std::ofstream status_file(_vars("working_dir") + _input.iteration_suffix() + ".status.hil");
    std::vector<std::string> no_write {"working_dir", "input_data"};
    for (std::string name : _input.inter.variables->names()) {
      if (name.substr(0, 6) != "hexed_" &&
          std::none_of(no_write.begin(), no_write.end(), [name](std::string nw){return name == nw;})) {
        status_file << _assignment(name) + "\n";
      }
    }
    status_file.close();
    force_symlink(_input.iteration_suffix() + ".status.hil", _vars("working_dir") + "latest.status.hil");
    return "";
  });

  /*" Writes visualization files. "*/
  _create_heisenberg<std::string>("visualize", true, [this]() {
    _input.visualize("_" + _input.iteration_suffix());
    if (world_rank() == 0) printers::info("Current wall clock time: " + to_string(_vard("wall_time")) + "\n");
    return "";
  });

  _create_heisenberg<std::string>("write_skews", false, [this]() {
    Csv csv(_vars("working_dir") + "skews", 1);
    Array<double> skews(_solver().skews());
    Array<double> reshaped({skews.size(), 1}, skews.data());
    csv.write(reshaped);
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
   * \ref residual_momentum, \ref residual_density, \ref residual_energy.
   * Also updates the spectral uncertainty in each element.
  "*/
  _create_heisenberg<std::string>("compute_residuals", true, [this]() {
    auto compute_res = [&](bool unsteady_implicit, std::string prefix) {
      _solver().compute_residual(unsteady_implicit);
      std::string residual_expr =
        "res_momentum_sq = residual_momentum0^2 + residual_momentum1^2 + residual_momentum2^2;"
        "res_density_sq = residual_density^2;"
        "res_energy_sq = residual_energy^2;"
      ;
      if (_vars("turbulence_model") == "k-omega") {
        residual_expr +=
          "res_turbulent_kinetic_energy_sq = residual_turbulent_kinetic_energy^2;"
          "res_turbulent_dissipation_bassi_sq = residual_turbulent_dissipation_bassi^2;"
        ;
      }
      _solver().integrate_field(residual_expr);
      if (world_rank() == 0) {
        _input.inter.variables->assign<double>(prefix + "residual_momentum",
                                               std::sqrt(_vard("integral_field_res_momentum_sq")));
        _input.inter.variables->assign<double>(prefix + "residual_density",
                                               std::sqrt(_vard("integral_field_res_density_sq")));
        _input.inter.variables->assign<double>(prefix + "residual_energy",
                                               std::sqrt(_vard("integral_field_res_energy_sq")));
        if (_vars("turbulence_model") == "k-omega") {
          _input.inter.variables->assign<double>(prefix + "residual_turbulent_kinetic_energy",
                                                 std::sqrt(_vard("integral_field_res_turbulent_kinetic_energy_sq")));
          _input.inter.variables->assign<double>(prefix + "residual_turbulent_dissipation_bassi",
                                                 std::sqrt(_vard("integral_field_res_turbulent_dissipation_bassi_sq")));
        }
      }
    };
    compute_res(false, "");
    if (!_vari("steady") && _vari("implicit")) compute_res(true, "unsteady_");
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
    _solver().reset_counters();
    return report;
  });

  _create_heisenberg<int>("monitors_converged", false, [this]() {
    bool converged = _monitor_vars.size();
    double trend_tol = _vard("trend_tol")*_vard("general_tolerance");
    double noise_tol = _vard("noise_tol")*_vard("general_tolerance");
    for (unsigned i_monitor = 0; i_monitor < _monitor_vars.size() && converged; ++i_monitor) {
      converged = converged && _monitors[i_monitor].converged({.rel=trend_tol}, {.rel=noise_tol});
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
    HEXED_ASSERT(_vari("hexed_mesh_init"), "attempt to update flow when mesh has not been created", assert::User_error)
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

  _create_heisenberg<int>("n_elements", false, [this]() {
    return _solver().mesh().n_elements();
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
