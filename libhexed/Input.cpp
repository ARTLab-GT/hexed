#include <hexed/config.hpp>
#if HEXED_USE_MPI
#include <mpi.h>
#endif
#include <filesystem>
#include <fstream>

#include <hexed/Input.hpp>
#include <hexed/utils.hpp>
#include <hexed/utils.hpp>
#include <hexed/Visualizer.hpp>
#include <hexed/Printer.hpp>

namespace hexed {

std::string strip_trailing_digits(std::string s) {
  while (std::isdigit(s.back())) s.pop_back();
  return s;
}

Input::Input()
: _stopwatch("simulation")
{
  // build-specific info
  _stopwatch.emplace("cheap barrier", "barrier");
  _stopwatch.emplace("pass instructions", "messages");
  _stopwatch.emplace("initial load balance", "balance");
  inter.variables->assign("version_major", config::version_major);
  inter.variables->assign("version_minor", config::version_minor);
  inter.variables->assign("version_patch", config::version_patch);
  inter.variables->assign<std::string>("commit", config::commit);
  inter.variables->assign("vis_default_format", Visualizer::default_format);
  inter.variables->assign("max_row_size", config::max_row_size);
  // load Hexed-specific HIL code
  inter.exec("$read {hexed.hil}");
}

void Input::subspace() {
  std::shared_ptr<Namespace> space = std::make_shared<Namespace>();
  space->supers.push_back(inter.variables);
  inter.variables = space;
}

void Input::create_solver() {
  // construct molecular transport models
  std::vector<std::string> transport_phenomena {"viscosity", "conductivity"};
  std::vector<Transport_model> transport_models;
  for (std::string name : transport_phenomena) transport_models.push_back(transport_model(name));
  // setup actual solver
  bool steady = inter.variables->get<int>("steady");
  bool implicit = inter.variables->get<int>("implicit");
  std::string ts_str = to_lower(inter.variables->get<std::string>("implicit_scheme"));
  Time_scheme ts;
  if (steady) ts = explicit_steady;
  else if (!implicit) ts = explicit_unsteady;
  else if (ts_str == "backward euler") ts = backward_euler;
  else if (ts_str == "crank-nicolson") ts = crank_nicolson;
  else if (ts_str == "dirk2") ts = dirk2;
  else HEXED_THROW("`" + ts_str + "` is not a supported time integration scheme.", assert::User_error)
  inter.variables->assign("n_time_stages", n_total_stage(ts));
  _solver = std::make_unique<Solver>(inter.variables->get<int>("n_dim"), inter.variables->get<int>("row_size"), ts,
                                     transport_models[0], transport_models[1], turb(), inter.variables);
  _solver->set_fix_nonphysical(inter.variables->get<int>("fix_nonphysical"));
}

Turbulence_model Input::turb() {
  std::string turb = inter.variables->get<std::string>("turbulence_model");
  if      (turb == "") return laminar;
  else if (turb == "k-omega") return k_omega;
  else HEXED_THROW("unrecognized turbulence model `{" + turb + "}`", assert::User_error) throw;
}

Solver& Input::solver() {
  HEXED_ASSERT(_solver, "`Solver` object does not exist")
  return *_solver;
}

std::vector<std::string> parse(std::vector<char> raw) {
  std::vector<std::string> strs;
  char* c = raw.data();
  while (c < raw.data() + raw.size()) {
    strs.emplace_back(c);
    c += strs.back().size() + 1;
  }
  return strs;
}

template <typename T>
void assign(Namespace& space, std::vector<std::string> names, std::vector<T> values) {
  for (int i = 0; i < int(names.size()); ++i) {
    space.assign(names[i], values[i]);
  }
}

Transport_model Input::transport_model(std::string name) {
  auto sub = inter.make_sub();
  std::string model = inter.variables->get<std::string>(name + "_model");
  sub.exec(model);
  if (sub.variables->names().empty()) {
    return inviscid;
  } else if (sub.variables->exists("offset")) {
    return Transport_model::sutherland(sub.variables->get<double>("ref_value"),
                                       sub.variables->get<double>("ref_temperature"),
                                       sub.variables->get<double>("offset"));
  } else if (sub.variables->exists("const_value")) {
    return Transport_model::constant(sub.variables->get<double>("const_value"));
  } else {
    HEXED_THROW(str_cat("invalid transport model specification `{", model, "}` for ", name), assert::User_error)
    throw;
  }
}

void Input::synch_variables() {
  #if HEXED_USE_MPI
  printers::log("start synch_variables\n");
  if (world_rank() == 0) {
    std::vector<std::string> names = inter.variables->names();
    std::vector<int> ints;
    std::vector<double> doubles;
    std::vector<char> strings;
    std::vector<char> int_names;
    std::vector<char> double_names;
    std::vector<char> string_names;
    int n_strings = 0;
    for (std::string name : names) {
      if (inter.variables->lookup<int>(name)) {
        int_names.insert(int_names.end(), name.c_str(), name.c_str() + name.size() + 1);
        ints.push_back(inter.variables->get<int>(name));
      } else if (inter.variables->lookup<double>(name)) {
        double_names.insert(double_names.end(), name.c_str(), name.c_str() + name.size() + 1);
        doubles.push_back(inter.variables->get<double>(name));
      } else if (inter.variables->lookup<std::string>(name)) {
        string_names.insert(string_names.end(), name.c_str(), name.c_str() + name.size() + 1);
        std::string s = inter.variables->get<std::string>(name);
        strings.insert(strings.end(), s.c_str(), s.c_str() + s.size() + 1);
        ++n_strings;
      } else {
        HEXED_THROW(str_cat("Variable `", name, "` is not a sendable type."))
      }
    }
    std::vector<int> counts {int(ints.size()), int(doubles.size()), int(strings.size()),
                             int(int_names.size()), int(double_names.size()), int(string_names.size()),
                             int(n_strings)};
    MPI_Bcast(counts.data(), 7, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(ints.data(), counts[0], MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(doubles.data(), counts[1], MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(strings.data(), counts[2], MPI_CHAR, 0, MPI_COMM_WORLD);
    MPI_Bcast(int_names.data(), counts[3], MPI_CHAR, 0, MPI_COMM_WORLD);
    MPI_Bcast(double_names.data(), counts[4], MPI_CHAR, 0, MPI_COMM_WORLD);
    MPI_Bcast(string_names.data(), counts[5], MPI_CHAR, 0, MPI_COMM_WORLD);
  } else {
    std::vector<int> counts(7);
    MPI_Bcast(counts.data(), 7, MPI_INT, 0, MPI_COMM_WORLD);
    std::vector<int> ints(counts[0]);
    std::vector<double> doubles(counts[1]);
    std::vector<char> strings(counts[2]);
    std::vector<char> int_names(counts[3]);
    std::vector<char> double_names(counts[4]);
    std::vector<char> string_names(counts[5]);
    MPI_Bcast(ints.data(), counts[0], MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(doubles.data(), counts[1], MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(strings.data(), counts[2], MPI_CHAR, 0, MPI_COMM_WORLD);
    MPI_Bcast(int_names.data(), counts[3], MPI_CHAR, 0, MPI_COMM_WORLD);
    MPI_Bcast(double_names.data(), counts[4], MPI_CHAR, 0, MPI_COMM_WORLD);
    MPI_Bcast(string_names.data(), counts[5], MPI_CHAR, 0, MPI_COMM_WORLD);
    assign(*inter.variables, parse(int_names), ints);
    assign(*inter.variables, parse(double_names), doubles);
    assign(*inter.variables, parse(string_names), parse(strings));
  }
  printers::log("end synch_variables\n");
  #endif
}

std::string Input::iteration_suffix() {
  return format_str("iter%.*i", inter.variables->get<int>("iter_width"), inter.variables->get<int>("iteration"));
}

void Input::visualize(std::string suffix) {
  if (world_rank() == 0) printers::info("visualizing...");
  std::string wd = inter.variables->get<std::string>("working_dir");
  int n_sample = inter.variables->get<int>("vis_n_sample");
  std::vector<std::string> vis_objects {"surface", "field"};
  for (int i_contour = 0; ; ++i_contour) {
    std::string name = "contour" + std::to_string(i_contour);
    if (inter.variables->lookup<std::string>(name)) vis_objects.push_back(name);
    else break;
  }
  std::string rank_str = (HEXED_USE_MPI) ? str_cat("_rank", world_rank()) : "";
  for (std::string v : vis_objects) if (inter.variables->get<int>("vis_" + strip_trailing_digits(v))) {
    for (std::string format : {"xdmf", "tecplot", "csv", "vtkhdf"}) if (inter.variables->get<int>("vis_" + format)) {
      // vtkhdf writes a single parallel file; other formats keep per-rank files
      std::string fmt_suffix = suffix + ((format == "vtkhdf") ? "" : rank_str);
      std::string fmt_rank_str = (format == "vtkhdf") ? "" : rank_str;
      for (bool edges : {false, true}) {
        std::string vis_expr;
        std::string edge_str = (edges && strip_trailing_digits(v) != "contour") ? "_edges" : "";
        vis_expr = inter.variables->get<std::string>(str_cat("vis_", strip_trailing_digits(v), edge_str, "_vars"));
        std::string name = v;
        if (edges) name = name + "_edges";
        if (!edges || (inter.variables->get<int>("vis_edges") && inter.variables->get<int>("n_dim")
                                                                 + (v == "field") > 2)) {
          std::string file_name = wd + name + fmt_suffix;
          if (v == "surface") {
            int bc_sn = 2*inter.variables->get<int>("n_dim");
            _solver->visualize_surface(format, file_name, bc_sn, vis_expr, n_sample, edges);
          } else if (v == "field") {
            _solver->visualize_field(format, file_name, vis_expr, n_sample, edges);
            if (inter.variables->get<int>("vis_lts_constraints")) {
              _solver->vis_lts_constraints(format, wd + "lts_constraints" + fmt_suffix, n_sample);
            }
          } else if (!edges) { // vis_type == contour0, contour1, etc
            auto tol = inter.variables->lookup<double>(name + "_tol");
            double const_tol = (tol ? *tol : 1e-10)*inter.variables->get<double>("general_tolerance");
            _solver->visualize_contour(format, file_name, inter.variables->get<std::string>(v),
                                       inter.variables->get<std::string>("vis_contour_vars"), const_tol, n_sample,
                                       wd + name + "_edges" + fmt_suffix);
          }
          if (format == "xdmf") {
            std::string latest = wd + name + "_latest1" + fmt_rank_str + ".xmf";
            if (std::filesystem::exists(latest)) {
              std::filesystem::copy_file(latest, wd + name + "_latest0" + fmt_rank_str + ".xmf",
                                         std::filesystem::copy_options::overwrite_existing);
            }
            if (std::filesystem::exists(file_name + ".xmf")) {
              std::filesystem::copy_file(file_name + ".xmf", latest, std::filesystem::copy_options::overwrite_existing);
            }
          }
          if (format == "vtkhdf" && world_rank() == 0) {
            std::string latest = wd + name + "_latest1" + fmt_rank_str + ".vtkhdf";
            if (std::filesystem::exists(latest)) {
              std::filesystem::rename(latest, wd + name + "_latest0" + fmt_rank_str + ".vtkhdf");
            }
            if (std::filesystem::exists(file_name + ".vtkhdf")) {
              force_symlink(file_name + ".vtkhdf", latest);
            }
          }
        }
      }
    }
  }
  if (world_rank() == 0) printers::info(" done\n");
}

std::shared_ptr<Flow_bc> Input::make_bc(std::string name) {
  std::shared_ptr<Flow_bc> bc;
  int n_var = inter.variables->get<int>("n_var");
  Mat<> freestream(n_var);
  for (int i_var = 0; i_var < n_var; ++i_var) {
    freestream(i_var) = inter.variables->get<double>(str_cat("freestream", i_var));
  }
  double heat_rat = inter.variables->get<double>("heat_rat");
  if (name == "freestream") {
    bc = std::make_shared<Freestream>(freestream);
  } else if (name == "characteristic") {
    bc = std::make_shared<Riemann_invariants>(freestream, turb());
  } else if (name == "pressure_outflow") {
    bc = std::make_shared<Pressure_outflow>(inter.variables->get<double>("freestream_pressure"), turb());
  } else if (name == "outflow") {
    bc = std::make_shared<Outflow>();
  } else if (name == "nonpenetration") {
    bc = std::make_shared<Nonpenetration>();
  } else if (name == "no_slip") {
    auto sub = inter.make_sub();
    sub.exec("$thermal_bc");
    std::shared_ptr<Thermal_bc> thermal;
    if (sub.variables->exists("heat_flux")) { // note not recursive
      thermal = std::make_shared<Prescribed_heat_flux>(sub.variables->get<double>("heat_flux"));
    } else if (sub.variables->exists("emissivity") || sub.variables->exists("heat_transfer_coef")) {
      auto equilibrium = std::make_shared<Thermal_equilibrium>();
      HEXED_ASSERT(sub.variables->exists("heat_transfer_coef") == sub.variables->exists("temperature"),
        "must specify both surface heat_transfer_coef and temperature or neither", assert::User_error);
      if (sub.variables->exists("emissivity")) equilibrium->emissivity = sub.variables->get<double>("emissivity");
      if (sub.variables->exists("heat_transfer_coef")) {
        equilibrium->heat_transfer_coef = sub.variables->get<double>("heat_transfer_coef");
        equilibrium->temperature = sub.variables->get<double>("temperature");
        equilibrium->heat_rat = heat_rat;
      }
      thermal = equilibrium;
    } else if (sub.variables->exists("internal_energy")) { // note not recursive
      thermal = std::make_shared<Prescribed_energy>(sub.variables->get<double>("internal_energy"));
    } else if (sub.variables->exists("temperature")) { // note not recursive
      double energy = sub.variables->get<double>("temperature")*constants::specific_gas_air/(heat_rat - 1.);
      thermal = std::make_shared<Prescribed_energy>(energy);
    }
    HEXED_ASSERT(thermal, "thermal BC specification not understood", assert::User_error)
    bc = std::make_shared<No_slip>(thermal, heat_rat, _solver->viscosity_model(), _solver->turbulence_model(),
                                   inter.variables->get<double>("heat_flux_coercion"));
  } else if (name == "expression") {
    HEXED_ASSERT(inter.variables->lookup<std::string>("bc_state"),
                 "To use the `expression` BC type, you must define `bc_state` as a string.",
                 assert::User_error)
    std::string flux;
    if (inter.variables->lookup<std::string>("bc_flux")) {
      flux = inter.variables->get<std::string>("bc_flux");
    } else {
      for (int i_var = 0; i_var < n_var; ++i_var) {
        flux += format_str("ghost_flux%i = flux%i\n", i_var, i_var);
      }
    }
    bc = std::make_shared<Expression_bc>(inter, inter.variables->get<std::string>("bc_state"), flux);
  } else HEXED_THROW(format_str(1000, "unrecognized boundary condition type `%s`", name.c_str()), assert::User_error);
  return bc;
}

std::vector<std::shared_ptr<Flow_bc>> Input::make_extremal_bcs() {
  std::vector<std::shared_ptr<Flow_bc>> bcs;
  for (int i_dim = 0; i_dim < inter.variables->get<int>("n_dim"); ++i_dim) {
    for (int sign = 0; sign < 2; ++sign) {
      bcs.push_back(make_bc(inter.variables->get<std::string>(str_cat("extremal_bc", i_dim, sign))));
    }
  }
  return bcs;
}

void Input::update() {
  bool avw = inter.variables->get<int>("capture_shocks");
  bool avc = inter.variables->get<double>("art_visc_constant") > 0;
  bool be = !inter.variables->get<int>("steady") && inter.variables->get<int>("implicit");
  int iter = inter.variables->get<int>(be ? "pseudotime_iteration" : "iteration");
  int flow_iters = inter.variables->get<int>("flow_iters");
  int n = std::max(1, inter.variables->get<int>("print_freq")/flow_iters);
  for (int i = 0; i < n; ++i) {
    if (inter.variables->get<int>("elementwise_art_visc")) {
      HEXED_THROW("Elementwise artificial viscosity is no longer supported.", assert::Not_implemented_error)
    } else if (avw) {
      if (avc) {
        _solver->set_art_visc_constant(inter.variables->get<double>("art_visc_constant"));
      } else {
        bool art_visc_ok = _solver->update_art_visc_smoothness();
        if (!art_visc_ok) {
          if (world_rank() == 0) {
            printers::warn.print(true, false, "Warning:");
            printers::warn(" artificial viscosity equations exploded. Recomputing artificial viscisity...");
          }
          _solver->smear(100);
          _solver->init_art_visc();
          for (int i = 0; i < inter.variables->get<int>("fix_art_visc_iters"); ++i) {
            art_visc_ok = _solver->update_art_visc_smoothness();
          }
          if (world_rank() == 0) {
            printers::warn("done\n");
            if (!art_visc_ok) {
              printers::warn.print(true, false, "Warning: ");
              printers::warn(" artificial viscosity equations exploded again. Continuing the simulation anyway.\n");
            }
          }
        }
      }
    } else if (_solver->using_art_visc()) {
      if (world_rank() == 0) printers::info.print(true, false, "Turning off artificial viscosity.\n");
      _solver->set_art_visc_off();
    }
    _solver->update();
    _solver->update_adjoint();
  }
  inter.variables->assign(be ? "pseudotime_iteration" : "iteration", iter + n*flow_iters);
}

void Input::write_performance() {
  if (_solver) {
    printers::log("write performance: evalute cpu time\n");
    double cpu_time = _solver->stopwatch_tree().cpu_time() + _solver->mesh().stopwatch_tree().cpu_time();
    printers::log("done\n");
    if (world_rank() == 0) {
      printers::log("write data\n");
      std::string wd = inter.variables->get<std::string>("working_dir");
      std::ofstream report_file(str_cat(wd, "/performance_report.txt"));
      report_file << str_cat("Total time: [", inter.variables->get<double>("wall_time"), "|", cpu_time, "]\n");
      report_file << "Times are reported as [w|c] where:\n";
      report_file << "- w is the wall-clock time for thread 0 of process 0 in seconds.\n";
      report_file << "  If w is omitted, this indicates that wall-clock time was not recorded for this routine.\n";
      report_file << "- c is the total number of CPU ticks for all threads of all process.\n";
      report_file << "Solver: " << _solver->stopwatch_tree().report();
      report_file << "Mesh: " << _solver->mesh().stopwatch_tree().report();
      report_file << "Misc: " << _stopwatch.report();
    } else {
      printers::log("evaluate other stuff\n");
      _solver->stopwatch_tree().report();
      _solver->mesh().stopwatch_tree().report();
      _stopwatch.report();
    }
    printers::log("done with write_performance.");
  }
}

}
