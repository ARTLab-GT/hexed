#include <cctype>
#include <filesystem>
#include <thread>
#include <hexed/config.hpp>
#include <hexed/Case.hpp>
#include <hexed/Simplex_geom.hpp>
#include <hexed/read_csv.hpp>
#include <hexed/vis_variables.hpp>
#include <hexed/Csv.hpp>
#include <hexed/brep.hpp>
#include <hexed/Printer.hpp>
#include <hexed/Tree_curve_geom.hpp>
#include <hexed/Mpi.hpp>

namespace hexed {

const double heat_rat = 1.4;

Solver& Case::_solver() {return _input.solver();}

        int Case::_vari(std::string name) {return _input.inter.variables->get<        int>(name);}
     double Case::_vard(std::string name) {return _input.inter.variables->get<     double>(name);}
std::string Case::_vars(std::string name) {return _input.inter.variables->get<std::string>(name);}

Mat<> Case::_get_vector(std::string name, int size) {
  Mat<> vec(size);
  for (int i = 0; i < size; ++i) {
    HEXED_ASSERT(_input.inter.variables->lookup<double>(name + std::to_string(i)),
                 "must specify all components of `" + name + "` or none", assert::User_error)
    vec(i) = _vard(name + std::to_string(i));
  }
  return vec;
}
void Case::_set_vector(std::string name, Mat<> vec) {
  for (int i = 0; i < int(vec.size()); ++i) {
    _input.inter.variables->assign<double>(name + std::to_string(i), vec(i));
  }
}

std::shared_ptr<Surface_geom> Case::_make_geom() {
  int nd = _vari("n_dim");
  Int n_div_min = math::pow(Int(2), _vari("min_geom_subdiv_levels"));
  Int n_div_max = math::pow(Int(2), _vari("max_geom_subdiv_levels"));
  std::vector<std::shared_ptr<Surface_geom>> geoms;
  for (int i_geom = 0;; ++i_geom) {
    auto geom = _input.inter.variables->lookup<std::string>("geom" + std::to_string(i_geom));
    if (!geom) break;
    if (geom == "unit ball") {
      geoms.push_back(std::make_shared<Hypersphere>(Mat<>::Zero(nd), 1.));
      break;
    }
    HEXED_ASSERT(std::filesystem::exists(geom.value()),
                 format_str(1000, "geometry file `%s` not found", geom->c_str()), assert::User_error)
    if (world_rank() == 0) printers::info("  reading geometry file `", geom.value(), "`...");
    std::string ext = file_extension(geom.value());
    std::string without_ext(geom->begin(), geom->end() - ext.size() - 1);
    for (char& c : ext) c = tolower(c);
    if (ext == "csv") {
      HEXED_ASSERT(nd == 2, "3D geometry in CSV format is not supported", assert::User_error);
      std::optional<Array<double>> data;
      try {
        data.emplace(read_csv(*geom));
      } catch (const assert::Exception& e) {
        HEXED_THROW("Invalid CSV geometry file: " + e.message(), assert::User_error)
      }
      HEXED_ASSERT(data.value().shape()[1] >= nd,
                   "CSV geometry file must have at least `n_dim` columns", assert::User_error)
      HEXED_ASSERT(data.value().shape()[0] >= 2, "CSV geometry file must have at least 2 rows.", assert::User_error)
      Array<double> data_reshaped({data.value().shape()[0], 3});
      data_reshaped = 0;
      for (int row = 0; row < data.value().shape()[0]; ++row) data_reshaped(row)(0, 2) = data.value()(row)(0, 2);
      if (world_rank() == 0) {
        Int np = data_reshaped.shape()[0];
        Array<double> vis_data({3, np});
        for (int i_point = 0; i_point < np; ++i_point) {
          vis_data.column(i_point) = data_reshaped(i_point);
        }
        auto vis = Visualizer::create("default", 3, 1, str_cat(_vars("working_dir"), without_ext), {}, 0.,
                                      Visualizer::block, false, 1, np);
        vis->write_block(vis_data, Array<double>({}));
      }
      geoms.push_back(std::make_shared<Tree_curve_geom>(std::move(data_reshaped), 4));
    } else if (ext == "igs" || ext == "iges") {
      if (nd == 3) {
        auto ptr = std::make_shared<brep::Geom_3d>(geom.value(), n_div_min, n_div_max, _vard("coincidence_tol_bbox"),
                                                   _vard("coincidence_tol_abs"), _vard("coincidence_tol_subdiv"),
                                                   _vard("tangency_tol_angle"), _vard("tangency_tol_subdiv"));
        if (_vari("vis_geom") && world_rank() == 0) {
          Mat<3, 2> bounds;
          for (int i_dim = 0; i_dim < 3; ++i_dim) {
            for (int sign = 0; sign < 2; ++sign) {
              bounds(i_dim, sign) = _vard("geom_vis_bound" + std::to_string(i_dim) + std::to_string(sign));
            }
          }
          ptr->visualize("default", _vars("working_dir") + without_ext,
                         _vari("geom_vis_subdivisions"), _vari("vis_geom_distance"), bounds);
        }
        geoms.push_back(ptr);
      } else if (nd == 2) {
        auto ptr = std::make_shared<brep::Geom_2d>(geom.value(), n_div_max);
        if (_vari("vis_geom") && world_rank() == 0) {
          ptr->visualize("default", _vars("working_dir") + without_ext, _vari("geom_vis_subdivisions"));
        }
        geoms.push_back(ptr);
      } else HEXED_THROW("BRep geometry must be 2 or 3D", assert::User_error)
    } else {
      HEXED_ASSERT(false, format_str(1000, "file extension `%s` not recognized", ext.c_str()), assert::User_error);
    }
    if (world_rank() == 0) printers::info(" done\n");
  }
  if (geoms.empty()) return {};
  if (geoms.size() == 1) return geoms[0];
  return std::make_shared<Compound_geom>(geoms);
}

std::string Case::_assignment(std::string var_name) {
  std::string statement = var_name + " = ";
  if      (_input.inter.variables->lookup<        int>(var_name)) statement += std::to_string(_vari(var_name));
  else if (_input.inter.variables->lookup<     double>(var_name)) statement += format_str(100, "%.20e", _vard(var_name));
  else if (_input.inter.variables->lookup<std::string>(var_name)) statement += "{" + _vars(var_name) + "}";
  return statement;
}

std::function<bool(Element&, int)> Case::_ref_crit(std::string name) {
  return [this, name](Element& elem, int i_dim)->bool {
    auto sub = _input.inter.make_sub();
    vis_variables::element(*sub.variables, elem);
    sub.variables->assign("i_dim", i_dim);
    sub.exec("return = $" + name);
    return sub.variables->get<int>("return");
  };
}

void Case::_update_monitors() {
  Int iter = _vari("iteration");
  std::ofstream status_data ((_vars("working_dir") + "status_data.txt").c_str());
  auto sub = _input.inter.make_sub();
  sub.exec(_vars("monitor_vars"));
  double norm_res = _vard("normalized_residual");
  _log_residual_hist.add_sample(iter, std::log(norm_res));
  bool allow_ref = iter > _vari("refine_start_iter");
  if (_vari("automate_adapt_schedule")) {
    if (norm_res > _vard("worst_residual") && _vard("last_refine_iter") == 0) {
      _input.inter.variables->assign<double>("worst_residual", norm_res);
      _input.inter.variables->assign<double>("next_refine_residual", norm_res*_vard("first_refine_residual"));
    }
    bool sufficient_drop = norm_res < _vard("next_refine_residual");
    double rst = _vard("residual_stagnation_tol");
    bool stagnated = _log_residual_hist.converged({.rel=rst}, {.rel=10*rst}, {.abs=huge});
    bool converged = _vari("monitors_converged");
    allow_ref = allow_ref && (sufficient_drop || stagnated || converged);
  }
  _input.inter.variables->assign<int>("allow_refinement", allow_ref);
  for (Int i_monitor = -1; i_monitor < Int(_monitor_vars.size()); ++i_monitor) {
    auto& monitor = i_monitor >= 0 ? _monitors[i_monitor] : _log_residual_hist;
    std::string var_name = "log_normalized_residual";
    if (i_monitor >= 0) {
      var_name = _monitor_vars[i_monitor];
      double val = sub.variables->get<double>(var_name);
      monitor.add_sample(iter, val);
    }
    auto assign = [&](std::string suffix, double value) {
      std::string name = var_name + suffix;
      _input.inter.variables->assign(name, value);
      status_data << name << ": " << to_string(value) << "\n";
    };
    assign("_smoothed", monitor.smoothed());
    assign("_trend", monitor.trend());
    assign("_curvature", monitor.curvature());
    assign("_noise", monitor.noise());
    assign("_noise_trend", monitor.noise_trend());
    assign("_noise_curvature", monitor.noise_curvature());
  }
}

void Case::_cheap_barrier() {
  #if HEXED_USE_MPI
  // first poll a non-blocking barrier at regular intervals to keep the CPU free
  Stopwatch_tree::Starter starter(_input.stopwatch()["cheap barrier"]);
  MPI_Request request;
  int flag = 0;
  MPI_Ibarrier(MPI_COMM_WORLD, &request);
  while (!flag) {
    MPI_Test(&request, &flag, MPI_STATUS_IGNORE);
    if (!flag) std::this_thread::sleep_for(std::chrono::milliseconds(100));
  }
  // now call a blocking barrier to make sure all ranks leave `_cheap_barrier` synchronized
  MPI_Barrier(MPI_COMM_WORLD);
  ++_input.stopwatch()["cheap barrier"].work_units_completed;
  #endif
}

void Case::_send_orders(std::string orders) {
  #if HEXED_USE_MPI
  HEXED_ASSERT(world_rank() == 0, "Can only send orders from the root process.")
  Stopwatch_tree::Starter starter(_input.stopwatch()["pass instructions"]);
  Int size = orders.size();
  MPI_Bcast(&size, 1, mpi_Int, 0, MPI_COMM_WORLD);
  MPI_Bcast(orders.data(), size, MPI_CHAR, 0, MPI_COMM_WORLD);
  ++_input.stopwatch()["pass instructions"].work_units_completed;
  #endif
}

void Case::_exec_orders() {
  #if HEXED_USE_MPI
  HEXED_ASSERT(world_rank() > 0, "The root process cannot `_exec_orders()`.")
  while (true) {
    std::string orders;
    {
      Stopwatch_tree::Starter starter(_input.stopwatch()["pass instructions"]);
      Int size;
      MPI_Bcast(&size, 1, mpi_Int, 0, MPI_COMM_WORLD);
      orders = std::string(size, '\0');
      MPI_Bcast(orders.data(), size, MPI_CHAR, 0, MPI_COMM_WORLD);
      ++_input.stopwatch()["pass instructions"].work_units_completed;
      printers::log("executing orders: {", orders, "}\n");
    }
    if (orders == "hexed_mpi_done") break;
    _input.inter.exec(orders);
    printers::log("done executing orders.\n");
  }
  #endif
}

Case::Case(std::string input_script)
: _start_time{std::chrono::system_clock::to_time_t(std::chrono::system_clock::now())}
, _log_residual_hist{.4}
, _can_send_orders{true}
{
  HEXED_ASSERT(world_rank() == 0, "This constructor is for the root process.")
  _input.inter.variables->assign("input_script", input_script);
  _input.inter.variables->assign<int>("start_time", _start_time);
  _create_heisenbergs();
  _input.subspace();
  // execute input file
  try {
    _input.inter.exec(format_str(1000, "$read {%s}", input_script.c_str()));
    _send_orders("hexed_mpi_done");
    _input.write_performance();
  } catch (const assert::Numerical_exception& except) {
    printers::error.print(true, false, "\nTerminating simulation due to numerical exception.\n");
    _input.inter.exec("write_mesh; write_state; write_status; visualize;");
    _input.write_performance();
    _input.inter.variables->assign("hexed_failed", 1);
    throw except;
  }
}

Case::Case()
: _start_time{std::chrono::system_clock::to_time_t(std::chrono::system_clock::now())}
, _log_residual_hist{.4}
, _can_send_orders{false}
{
  HEXED_ASSERT(world_rank() > 0, "This constructor is for non-root processes.")
  _create_heisenbergs();
  _exec_orders();
  _input.write_performance();
}

Case::~Case() {
  if (_output_file) {
    for (auto* printer : {&printers::info, &printers::warn, &printers::error}) {
      printer->printers.pop_back();
    }
  }
  if (_log_file) printers::log.printers.pop_back();
}

}
